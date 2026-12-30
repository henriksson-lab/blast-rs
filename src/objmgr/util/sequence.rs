//! objmgr/util/sequence: `GetTaxId`, `GetId` for the types of ids that BLAST asks for, the search for overlapping features,
//! and the functions of `CSeqTranslator` that translate to a string.
use crate::STR;
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiutil::find_best_choice;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::scope::CScope;
use crate::objmgr::bioseq_handle::EVectorCoding;
use crate::objmgr::seq_vector::CSeqVector;
use crate::corelib::ncbistr::find_str;
use crate::corelib::{NPOS, string};
use crate::objects::seqfeat::{CGen_code_table, CTrans_table};
use crate::objmgr::seqdesc_ci::seqdesc_ci;
use crate::objmgr::tse_info::eFeatId_id;
use super::seq_loc_util::*;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::seq_id::{e_NO, e_YES};
use crate::objects::seqloc::seq_loc::{CSeq_loc_CI, eEmpty_Skip, eOrder_Positional};
use crate::objects::seqloc::*;
use crate::objmgr::annot_collector::stable_sort;
use crate::objmgr::annot_selector::{self, SAnnotSelector, eResolve_TSE};
use crate::objmgr::feat_ci::{CFeat_CI, CMappedFeat};
use crate::util::range::TSeqRange;

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

/// return the tax-id associated with a given sequence: of the first source or organism; 0 if there is none
pub fn get_tax_id(handle: &CBioseq_Handle) -> Result<TTaxId, CException> {
    let descriptions = seqdesc_ci(handle, CSeqdesc_E_Choice::e_not_set, 0)?;
    Ok(descriptions
        .iter()
        .find_map(|desc| match desc {
            CSeqdesc::e_Source(src) => Some(src.org.get_tax_id()),
            CSeqdesc::e_Org(org) => Some(org.get_tax_id()),
            _ => None,
        })
        .unwrap_or(0))
}

/// `GetId(handle, eGetId_Best)`: return the "best" id of a sequence, by `CSeq_id::Score`
pub fn get_id_best(handle: &CBioseq_Handle) -> Option<&CSeq_id> {
    find_best_choice(handle.get_ids(), CSeq_id::text_score)
}

/// `GetId(id, scope, eGetId_Seq_id_BestRank)`; none for unknown sequences
pub fn get_id_best_rank(id: &CSeq_id_Handle, scope: &CScope) -> Option<CSeq_id_Handle> {
    match scope.get_bioseq_handle(id.get_seq_id()) {
        Ok(handle) => handle.and_then(|x| find_best_choice(x.get_ids(), CSeq_id::best_rank_score).map(CSeq_id_Handle::get_handle)),
        Err(e) => {
            err_post(eDiag_Error, &STR!("sequence::GetId(): exception: ", e.what()));
            None
        }
    }
}

/// `GetId(id, scope, eGetId_ForceAcc)`: return only an accession based seq-id
pub fn get_id_force_acc(id: &CSeq_id, scope: &CScope) -> Option<CSeq_id> {
    scope.get_acc_ver(id).unwrap_or_else(|e| {
        err_post(eDiag_Error, &STR!("sequence::GetId(): exception: ", e.what()));
        None
    })
}

/// `CSeqTranslator`
pub struct CSeqTranslator;

/// `CSeqTranslator::ETranslationFlags`
pub type TTranslationFlags = i32;
pub const fDefault: TTranslationFlags = 0;
/// = !include_stop
pub const fNoStop: TTranslationFlags = 1 << 0;
/// = remove_trailing_X
pub const fRemoveTrailingX: TTranslationFlags = 1 << 1;
/// = !is_5prime_complete
pub const fIs5PrimePartial: TTranslationFlags = 1 << 2;
/// = !is_3prime_complete
pub const fIs3PrimePartial: TTranslationFlags = 1 << 3;

impl CSeqTranslator {
    /// `Translate(const string& seq, string& prot, TTranslationFlags flags, code, alt_start)`
    pub fn translate_string(seq: &[u8], prot: &mut string, flags: TTranslationFlags, code: Option<&CGenetic_code>, alt_start: Option<&mut bool>) -> Result<(), CException> {
        x_translate(
            seq.len(),
            seq.iter().map(|c| Ok(*c)),
            prot,
            0,
            code,
            flags & fIs5PrimePartial == 0,
            flags & fIs3PrimePartial == 0,
            flags & fNoStop == 0,
            flags & fRemoveTrailingX != 0,
            alt_start,
        )
    }

    /// `Translate(const CSeq_loc& loc, CScope& scope, string& prot, code, include_stop, remove_trailing_X, alt_start)`
    pub fn translate_loc(loc: &CSeq_loc, scope: &CScope, prot: &mut string, code: Option<&CGenetic_code>, include_stop: bool, remove_trailing_X: bool, alt_start: Option<&mut bool>) -> Result<(), CException> {
        let seq = CSeqVector::from_loc(loc, scope, EVectorCoding::eCoding_Iupac, eNa_strand_unknown)?;
        let size = seq.size() as usize;
        x_translate(
            size,
            (0..size).map(|i| seq.at(i as TSeqPos)),
            prot,
            0,
            code,
            !loc.is_partial_start(eExtreme_Biological)?,
            !loc.is_partial_stop(eExtreme_Biological)?,
            include_stop,
            remove_trailing_X,
            alt_start,
        )
    }
}

/// `x_Translate(const Container& seq, …)`; `seq` are the letters of the container, and `size` is how many it has.
fn x_translate(
    size: usize,
    seq: impl Iterator<Item = Result<u8, CException>>,
    prot: &mut string,
    frame: usize,
    code: Option<&CGenetic_code>,
    is_5prime_complete: bool,
    is_3prime_complete: bool,
    include_stop: bool,
    remove_trailing_X: bool,
    alt_start: Option<&mut bool>,
) -> Result<(), CException> {
    // reserve our space
    let usable_size = size.saturating_sub(frame);
    let r#mod = usable_size % 3;
    prot.clear();
    prot.reserve((usable_size + 2) / 3);

    // get appropriate translation table
    let tbl = match code {
        Some(code) => CGen_code_table::get_trans_table_for(code)?,
        None => CGen_code_table::get_trans_table(1)?,
    };

    let mut aa = 0;
    let mut state = 0;
    let mut start_state = 0;
    let mut main_loop = || -> Result<(), CException> {
        // main loop through bases
        let mut start = seq.skip(frame);
        let mut next = || start.next().expect("the size of the sequence");

        let length = usable_size / 3;
        let check_start = is_5prime_complete && frame == 0;
        let mut first_time = true;

        for _ in 0..length {
            // loop through one codon at a time
            for _ in 0..3 {
                state = CTrans_table::next_codon_state(state, next()?);
            }

            if first_time {
                start_state = state;
            }

            // save translated amino acid
            aa = if first_time && check_start { tbl.get_start_residue(state) } else { tbl.get_codon_residue(state) };
            prot.push(aa);

            first_time = false;
        }

        if r#mod != 0 {
            for _ in 0..r#mod {
                state = CTrans_table::next_codon_state(state, next()?);
            }
            for _ in r#mod..3 {
                state = CTrans_table::next_codon_state(state, b'N');
            }

            if first_time {
                start_state = state;
            }

            // save translated amino acid
            let c = tbl.get_codon_residue(state);
            if first_time && check_start {
                aa = tbl.get_start_residue(state);
                prot.push(aa);
            } else if c != b'X' {
                // if padding was needed, trim ambiguous last residue
                aa = tbl.get_codon_residue(state);
                prot.push(aa);
            }
        }
        Ok(())
    };
    match main_loop() {
        // ran out of sequence
        Err(e) if e.is_a("CSeqVectorException") => {}
        r => r?,
    }

    if aa != b'*' && include_stop && r#mod == 0 && !prot.is_empty() && is_3prime_complete {
        // check for stop codon that normally encodes an amino acid
        aa = tbl.get_stop_residue(state);
        if aa == b'*' {
            *prot.last_mut().expect("not empty") = aa;
        }
    }

    // check for alternative start codon
    if let Some(alt_start) = alt_start {
        if is_5prime_complete {
            *alt_start = tbl.is_alt_start(start_state);
        }
    }

    if !include_stop {
        if let Some(sz) = prot.iter().position(|&c| c == b'*') {
            prot.truncate(sz);
        }
    }

    if remove_trailing_X {
        while prot.last() == Some(&b'X') {
            prot.pop();
        }
    }
    Ok(())
}

/// `CBestFeatOpts`; the others are left out, as nothing here uses them, and so are plug-ins.
pub type TBestFeatOpts = i32;
pub const fBestFeat_Defaults: TBestFeatOpts = 0;
/// Ignore strand when testing for overlap, and topology
pub const fBestFeat_IgnoreStrand: TBestFeatOpts = 0x08;

/// The overlapping features, the closest first. Any error ends the search without a message.
fn get_overlapping_features(loc: &CSeq_loc, feat_type: CSeqFeatData_E_Choice, feat_subtype: CSeqFeatData_ESubtype, overlap_type: EOverlapType, scope: &CScope, opts: TBestFeatOpts) -> Result<Vec<(i64, CMappedFeat)>, CException> {
    let ignore_strand = opts & fBestFeat_IgnoreStrand != 0;
    let revert_locations = !matches!(overlap_type, eOverlap_Simple | eOverlap_Contained | eOverlap_Contains);
    // Require total range overlap, or intervals overlap
    let annot_overlap_type = if revert_locations { annot_selector::eOverlap_Intervals } else { annot_selector::eOverlap_TotalRange };

    let mut bioseq_handle = None;
    let mut range = TSeqRange::get_empty();
    let mut strand = eNa_strand_unknown;
    let is_set_strand = loc.is_set_strand(eIsSetStrand_Any)?;
    match loc {
        CSeq_loc::e_Whole(id) => {
            bioseq_handle = scope.get_bioseq_handle(id)?;
            range = TSeqRange::get_whole();
        }
        CSeq_loc::e_Int(_) | CSeq_loc::e_Pnt(_) | CSeq_loc::e_Packed_int(_) | CSeq_loc::e_Mix(_) | CSeq_loc::e_Packed_pnt(_) => {
            if let Some(id) = loc.get_id() {
                bioseq_handle = scope.get_bioseq_handle(id)?;
                range.set_from(loc.get_start(eExtreme_Positional)?);
                range.set_to(loc.get_stop(eExtreme_Positional)?);
                if is_set_strand {
                    strand = loc.get_strand()?;
                }
            }
        }
        _ => {}
    }

    // Check if the sequence is circular
    let mut circular_length = kInvalidSeqPos;
    let mut circular_id = None;
    if let Some(bioseq_handle) = &bioseq_handle {
        if bioseq_handle.is_circular() {
            circular_length = bioseq_handle.get_bioseq_length()?;
            circular_id = Some(bioseq_handle.get_access_seq_id_handle()?);
        }
    } else {
        circular_id = loc.get_id().cloned();
        if let Some(id) = &circular_id
            && let Ok(Some(bseq_handle)) = scope.get_bioseq_handle(id)
            && bseq_handle.is_circular()
            && let Ok(length) = bseq_handle.get_bioseq_length()
        {
            circular_length = length;
        }
    }

    let mut circular_loc = None;
    if let Some(id) = &circular_id
        && range.get_from() > range.get_to()
    {
        // Circular bioseq, the location crosses zero. Can't use a single total range.
        let strand = if is_set_strand { Some(loc.get_strand()?) } else { None };
        let sub_loc = |from, to| CSeq_interval { id: id.clone(), from, to, strand, ..Default::default() };
        // First interval - no matter front or back
        let mut ints = vec![sub_loc(0, range.get_to())];
        let second = sub_loc(range.get_from(), if circular_length == kInvalidSeqPos { kInvalidSeqPos } else { circular_length.wrapping_sub(1) });
        ints.insert(if strand.is_some_and(is_reverse) { 0 } else { 1 }, second);
        circular_loc = Some(CSeq_loc::e_Packed_int(CPacked_seqint(ints)));
    }

    let mut feats = vec![];
    let mut collect = || -> Result<(), CException> {
        let mut sel = SAnnotSelector::from_feat_type(feat_type);
        if feat_subtype != CSeqFeatData::eSubtype_any {
            sel.set_feat_subtype(feat_subtype);
        }
        sel.set_overlap_type(annot_overlap_type).set_resolve_method(eResolve_TSE);
        if ignore_strand {
            sel.set_ignore_strand(true);
            if circular_id.is_none() && range.get_from() > range.get_to() {
                // switch from and to
                range = TSeqRange::new(range.get_to(), range.get_from());
            }
        }
        if bioseq_handle.is_none() {
            sel.set_search_unresolved();
        }
        let feat_it = match (&circular_loc, &bioseq_handle) {
            (Some(circular_loc), _) => CFeat_CI::from_loc(scope, circular_loc, &sel)?,
            (None, Some(bioseq_handle)) => CFeat_CI::from_range(bioseq_handle, range, strand, &sel)?,
            (None, None) => CFeat_CI::from_loc(scope, loc, &sel)?,
        };
        let x_clean = |loc: &CSeq_loc| {
            let mut cleaned_loc = loc.clone();
            cleaned_loc.set_strand(eNa_strand_plus);
            cleaned_loc
        };
        let plus_loc = ignore_strand.then(|| x_clean(loc));
        let cleaned_loc = plus_loc.as_ref().unwrap_or(loc);
        for feat in feat_it {
            let feat_loc = &feat.get_original_feature().location;
            let plus_feat_loc = ignore_strand.then(|| x_clean(feat_loc));
            let candidate_feat_loc = plus_feat_loc.as_ref().unwrap_or(feat_loc);
            let (loc1, loc2) = if revert_locations { (cleaned_loc, candidate_feat_loc) } else { (candidate_feat_loc, cleaned_loc) };
            let mut test = || -> Result<Option<i64>, CException> {
                let cur_diff = test_for_overlap64(loc1, loc2, overlap_type, if ignore_strand { kInvalidSeqPos } else { circular_length }, Some(scope), ignore_strand)?;
                if cur_diff < 0 {
                    return Ok(None);
                }
                // quick fix for CFeat_CI returning wrong additional features
                if overlap_type == eOverlap_Contained && !matches!(compare(feat.get_location(), loc, Some(scope))?, ECompare::eContains | ECompare::eSame) {
                    return Ok(None);
                }
                Ok(Some(cur_diff))
            };
            match test() {
                Ok(Some(cur_diff)) => feats.push((cur_diff, feat)),
                Ok(None) => {}
                // On TestForOverlap64 error proceed to the next feature.
                Err(e) if e.is_a("CObjmgrUtilException") => {}
                Err(e) => return Err(e),
            }
        }
        Ok(())
    };
    // GetOverlappingFeatures(): error: feature iterator failed
    let _ = collect();

    // COverlapPairLess
    let mut error = None;
    stable_sort(&mut feats, &mut |gene1: &(i64, CMappedFeat), gene2: &(i64, CMappedFeat)| {
        // First, compare by overlap amount
        if gene1.0 != gene2.0 {
            return gene1.0 < gene2.0;
        }
        // If genes are at identical positions, we fall back on the label
        match compare(gene1.1.get_location(), gene2.1.get_location(), Some(scope)) {
            Ok(ECompare::eSame) => {
                if let (CSeqFeatData::e_Gene(g1), CSeqFeatData::e_Gene(g2)) = (gene1.1.get_data(), gene2.1.get_data()) {
                    let (mut gene1_label, mut gene2_label) = (string::new(), string::new());
                    g1.get_label(&mut gene1_label);
                    g2.get_label(&mut gene2_label);
                    return gene1_label < gene2_label;
                }
                false
            }
            Ok(_) => false,
            Err(e) => {
                error.get_or_insert(e);
                false
            }
        }
    });
    error.map_or(Ok(feats), Err)
}

/// `GetBestOverlappingFeat(loc, E_Choice, ..)`
pub fn get_best_overlapping_feat(loc: &CSeq_loc, feat_type: CSeqFeatData_E_Choice, overlap_type: EOverlapType, scope: &CScope) -> Result<Option<CMappedFeat>, CException> {
    let scores = get_overlapping_features(loc, feat_type, CSeqFeatData::eSubtype_any, overlap_type, scope, fBestFeat_Defaults)?;
    Ok(scores.into_iter().next().map(|x| x.1))
}

/// `GetBestOverlappingFeat(loc, ESubtype, ..)`
pub fn get_best_overlapping_feat_subtype(loc: &CSeq_loc, feat_type: CSeqFeatData_ESubtype, overlap_type: EOverlapType, scope: &CScope, opts: TBestFeatOpts) -> Result<Option<CMappedFeat>, CException> {
    let scores = get_overlapping_features(loc, CSeqFeatData::get_type_from_subtype(feat_type), feat_type, overlap_type, scope, opts)?;
    Ok(scores.into_iter().next().map(|x| x.1))
}

/// Get the encoding CDS feature of a given protein sequence.
pub fn get_mapped_cds_for_product(bsh: &CBioseq_Handle) -> Result<Option<CMappedFeat>, CException> {
    // try first in-TSE CDS
    let mut sel = SAnnotSelector::from_feat_type(CSeqFeatData_E_Choice::e_Cdregion);
    sel.set_by_product(true);
    let mut limited = sel.clone();
    limited.set_limit_tse(bsh.get_tse_info());
    let mut fi = CFeat_CI::from_bioseq(bsh, &limited)?;
    if fi.is_empty() {
        // then any other CDS
        fi = CFeat_CI::from_bioseq(bsh, &sel)?;
    }
    // return the first one (should be the one packaged on the nuc-prot set).
    Ok(fi.into_iter().next())
}

/// `ETransSplicing`
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ETransSplicing {
    /// Ignore trans-splicing: genes with several ranges are not looked for
    eTransSplicing_No,
    /// Ignore strands, and only look for genes with several ranges
    eTransSplicing_Yes,
    /// Try both
    eTransSplicing_Auto,
}
pub use ETransSplicing::*;

/// The gene that contains a location
pub fn get_overlapping_gene(loc: &CSeq_loc, scope: &CScope, eTransSplicing: ETransSplicing) -> Result<Option<CSeq_feat>, CException> {
    let multi_range = match eTransSplicing {
        eTransSplicing_Auto => {
            let strand = loc.get_strand()?;
            if strand == eNa_strand_both || strand == eNa_strand_other {
                // Mixed strand indicates trans-splicing must be on.
                return get_overlapping_gene(loc, scope, eTransSplicing_Yes);
            }
            // Try with trans-splicing on first. If it finds nothing, try to turn it off.
            let ret = get_overlapping_gene(loc, scope, eTransSplicing_Yes)?;
            return if ret.is_some() { Ok(ret) } else { get_overlapping_gene(loc, scope, eTransSplicing_No) };
        }
        // If trans-splicing is on, the result must be a multi-range gene.
        eTransSplicing_Yes => true,
        // Multi-range genes assume trans-splicing=on and should not be included when it's off.
        eTransSplicing_No => false,
    };
    let opts = if multi_range { fBestFeat_IgnoreStrand } else { fBestFeat_Defaults };
    let Some(ret) = get_best_overlapping_feat_subtype(loc, CSeqFeatData::eSubtype_gene, eOverlap_Contained, scope, opts)? else { return Ok(None) };
    let is_multi = CSeq_loc_CI::new(ret.get_location(), eEmpty_Skip, eOrder_Positional)?.m_Ranges.len() > 1;
    Ok((is_multi == multi_range).then(|| ret.get_mapped_feature().into_owned()))
}

/// note - even if the exception says "trans-splicing", it isn't really trans-splicing if it's a single interval
pub fn is_trans_spliced(feat: &CSeq_feat) -> bool {
    feat.except_text.as_ref().is_some_and(|x| find_str(x, b"trans-splicing", 0) != NPOS) && !matches!(feat.location, CSeq_loc::e_Int(_))
}

/// `GetParentForPart`: the master sequence of a segment
pub fn get_parent_for_part(part: &CBioseq_Handle) -> Option<CBioseq_Handle> {
    let segset = part.get_exact_complexity_level(CBioseq_set::eClass_segset)?;
    let seq = segset.seq_set.iter().find_map(|it| if let CSeq_entry::e_Seq(seq) = it { Some(seq) } else { None })?;
    part.get_scope().x_get_handle_of(seq)
}

/// `GetBioseqFromSeqLoc(loc, scope, eGetBioseq_Loaded)`: any error gives none
pub fn get_bioseq_from_seq_loc(loc: &CSeq_loc, scope: &CScope) -> Option<CBioseq_Handle> {
    let get = || -> Result<Option<CBioseq_Handle>, CException> {
        if is_one_bioseq(loc, Some(scope))? {
            return Ok(scope.get_loaded_bioseq_handle(get_id(loc, Some(scope))?));
        }
        // assuming location is annotated on parts of a segmented bioseq; check only the first part
        let it = CSeq_loc_CI::new(loc, eEmpty_Skip, eOrder_Positional)?.m_Ranges;
        let part = it.first().and_then(|x| scope.get_loaded_bioseq_handle(x.m_Id));
        // if multiple intervals and not parts, look for the first loaded bioseq
        Ok(part.and_then(|part| get_parent_for_part(&part)).or_else(|| it.iter().find_map(|x| scope.get_loaded_bioseq_handle(x.m_Id))))
    };
    get().unwrap_or_default()
}

/// `p_id->Compare(**id)` for the ids of the sequence, up to the first that is known to be different
fn s_is_id_of(p_id: &CSeq_id, ids: &[CSeq_id]) -> bool {
    ids.iter().map(|id| p_id.compare(id)).find(|cmp| matches!(cmp, e_YES | e_NO)) == Some(e_YES)
}

pub fn get_local_gene_by_locus(locus: &[u8], use_tag: bool, bsh: &CBioseq_Handle) -> Result<Option<CSeq_feat>, CException> {
    let index = bsh.get_tse_info().get_annot_index()?;
    for p in index.x_get_features_by_locus(locus, use_tag, None) {
        let feat = index.m_Infos[p].get_feat();
        // GetLocationId()
        if feat.location.get_id().is_some_and(|p_id| s_is_id_of(p_id, bsh.get_ids())) {
            return Ok(Some(feat.clone()));
        }
    }
    Ok(None)
}

pub fn get_local_gene_by_xref(gene: &CGene_ref, bsh: &CBioseq_Handle) -> Result<Option<CSeq_feat>, CException> {
    for (locus, use_tag) in [(&gene.locus_tag, true), (&gene.locus, false)] {
        if let Some(locus) = locus.as_ref().filter(|x| !x.is_empty())
            && let Some(f) = get_local_gene_by_locus(locus, use_tag, bsh)?
        {
            return Ok(Some(f));
        }
    }
    Ok(None)
}

/// The gene of a feature: the one that it refers to, or the one around it
pub fn get_gene_for_feature(feat: &CSeq_feat, scope: &CScope) -> Result<Option<CSeq_feat>, CException> {
    if let Some(xref) = &feat.xref {
        let Some(bsh) = get_bioseq_from_seq_loc(&feat.location, scope) else { return Ok(None) };
        for xit in xref {
            let gene = if let Some(CSeqFeatData::e_Gene(gene)) = &xit.data { Some(gene) } else { None };
            if gene.is_some_and(|x| x.is_suppressed()) {
                return Ok(None);
            }
            if let Some(CFeat_id::e_Local(feat_id)) = &xit.id
                && (xit.data.is_none() || gene.is_some())
            {
                let index = bsh.get_tse_info().get_annot_index()?;
                let far_feats = index.x_get_features_by_id(CSeqFeatData_E_Choice::e_Gene, CSeqFeatData::eSubtype_gene, feat_id, eFeatId_id, None);
                if let Some(front) = far_feats.first() {
                    return Ok(Some(index.m_Infos[*front].get_feat().clone()));
                }
                // if xref claims to point to gene feature but gene feature does not exist, return NULL
                if gene.is_some() {
                    return Ok(None);
                }
            } else if let Some(gene) = gene {
                return get_local_gene_by_xref(gene, &bsh);
            }
        }
    }

    let trans_splicing = if is_trans_spliced(feat) { eTransSplicing_Yes } else { eTransSplicing_Auto };
    if let Some(gf) = get_overlapping_gene(&feat.location, scope, trans_splicing)?
        && matches!(compare(&gf.location, &feat.location, Some(scope))?, ECompare::eContains | ECompare::eSame)
    {
        return Ok(Some(gf));
    }
    Ok(None)
}
