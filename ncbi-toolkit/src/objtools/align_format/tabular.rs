//! objtools/align_format/tabular: the tabular and comma-separated formats, and IgBLAST's reports.
//!
//! In the AIRR format no aligned subject sequence is set, and the original looks for gaps beyond the end of the empty
//! string (`x_compute_ig_domain`); here there is no gap there.
use super::align_format_util::*;
use super::format_flags::*;
use super::showdefline::CShowBlastDefline;
use crate::STR;
use crate::corelib::ncbidiag::{eDiag_Warning, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::string;
use crate::objects::seqloc::seq_id::*;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::scope::CScope;
use crate::objmgr::seqdesc_ci::seqdesc_ci;
use crate::objmgr::util::seq_loc_util::get_length_id;
use crate::objmgr::util::sequence::get_tax_id;
use crate::objtools::alnmgr::alnvec::CAlnVec;
use crate::objtools::blast::seqdb_reader::seqdb::CSeqDB;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use crate::util::math::matrix::CNcbiMatrix;
use crate::util::range::CRange;
use std::borrow::Cow;
use std::collections::BTreeSet;

pub const NA: &str = "N/A";

/// What type of seq-id to show
#[derive(Clone, Copy, PartialEq)]
pub enum ESeqIdType {
    /// Show full seq-id, with multiple ids concatenated.
    eFullId,
    /// Show only best accession
    eAccession,
    /// Show only best accession.version
    eAccVersion,
    /// Show only gi
    eGi,
}
use ESeqIdType::*;

/// In what form should the fields be separated?
#[derive(Clone, Copy, PartialEq)]
pub enum EFieldDelimiter {
    eTab,
    eSpace,
    eComma,
    eCustom,
}
use EFieldDelimiter::*;

/// Class containing information needed for tabular formatting of BLAST results.
pub struct CBlastTabularInfo {
    /// Stream to write output to
    pub m_Ostream: CNcbiOstream,
    /// Delimiter character for fields to print.
    pub m_FieldDelimiter: string,
    /// Aligned part of the query sequence
    pub m_QuerySeq: string,
    /// Aligned part of the subject sequence
    pub m_SubjectSeq: string,
    pub m_QueryStart: i32,
    pub m_QueryEnd: i32,
    pub m_QueryFrame: i32,
    pub m_SubjectStart: i32,
    pub m_SubjectEnd: i32,
    pub m_SubjectFrame: i32,
    m_NoFetch: bool,
    /// List of query ids for this HSP
    m_QueryId: Vec<CSeq_id>,
    pub m_SubjectId: Vec<CSeq_id>,
    /// All subject sequence ids for this HSP
    m_SubjectIds: Vec<Vec<CSeq_id>>,
    m_QueryLength: TSeqPos,
    pub m_SubjectLength: TSeqPos,
    /// Raw score of this HSP
    m_Score: i32,
    /// Bit score of this HSP, in appropriate format
    m_BitScore: string,
    /// E-value of this HSP, in appropriate format
    m_Evalue: string,
    pub m_AlignLength: i32,
    /// Total number of gaps in this HSP
    pub m_NumGaps: i32,
    /// Number of gap openings in this HSP
    pub m_NumGapOpens: i32,
    pub m_NumIdent: i32,
    pub m_NumPositives: i32,
    /// Which fields to show?
    m_FieldsToShow: Vec<ETabularField>,
    /// Should the query deflines be parsed for local IDs?
    m_ParseLocalIds: bool,
    /// Should subject deflines be parsed for local id
    m_ParseSubjectDefline: bool,
    /// Blast-traceback-operations.
    m_BTOP: string,
    pub m_SubjectTaxIds: BTreeSet<TTaxId>,
    m_SubjectSciNames: Vec<string>,
    m_SubjectCommonNames: Vec<string>,
    m_SubjectBlastNames: BTreeSet<string>,
    m_SubjectSuperKingdoms: BTreeSet<string>,
    m_SubjectTaxId: TTaxId,
    m_SubjectSciName: string,
    m_SubjectCommonName: string,
    m_SubjectBlastName: string,
    m_SubjectSuperKingdom: string,
    pub m_SubjectDefline: Vec<CBlast_def_line>,
    m_SubjectStrand: string,
    m_QueryCovSubject: (string, i32),
    m_QueryCovUniqSubject: (string, i32),
    m_QueryCovSeqalign: i32,
    m_QueryGeneticCode: i32,
    m_DbGeneticCode: i32,
    m_QueryRange: CRange<TSeqPos>,
}

/// Retrieve a string with the specified type of a seq-id
pub fn s_get_seq_id_list_string(id: &[CSeq_id], id_type: ESeqIdType) -> Result<string, CException> {
    let mut id_str = string::new();
    match id_type {
        eFullId => id_str = CShowBlastDefline::get_seq_id_list_string(id, true),
        eAccession | eAccVersion => {
            let accid = deref(find_best_choice(id, |id| id.text_score()))?;
            accid.get_label(&mut id_str, eContent, if id_type == eAccVersion { CSeq_id::fLabel_Version } else { 0 });
        }
        eGi => id_str = find_gi(id).to_string().into_bytes(),
    }
    Ok(if id_str.is_empty() { b"Unknown".to_vec() } else { id_str })
}

fn s_replace_local_id(bh: &CBioseq_Handle, sid_in: &CSeq_id, parse_local: bool) -> Result<CSeq_id, CException> {
    let CSeq_id::e_Local(obj_id) = sid_in else { return Ok(sid_in.clone()) };
    let mut title_tokens = Vec::new();
    NStr::split(&CAlignFormatUtil::get_title(bh)?, b" ", &mut title_tokens, 0)?;
    let mut id_token: string = title_tokens.into_iter().next().unwrap_or_default();
    if id_token.is_empty() || parse_local {
        id_token = match obj_id {
            CObject_id::e_Str(str) => str.clone(),
            CObject_id::e_Id(id) => id.to_string().into_bytes(),
            _ => string::new(),
        };
    }
    Ok(CSeq_id::e_Local(CObject_id::e_Str(id_token)))
}

fn s_is_valid_name(name: &[u8]) -> bool {
    name != b"-" && name != b"unclassified"
}

fn s_join<'a>(names: impl IntoIterator<Item = &'a string>) -> string {
    names.into_iter().map(|n| &n[..]).collect::<Vec<_>>().join(&b";"[..])
}

fn s_field(name: &[u8]) -> Option<ETabularField> {
    sc_FormatSpecifiers.iter().find(|spec| spec.name.as_bytes() == name).map(|spec| spec.field)
}

impl CBlastTabularInfo {
    /// Add a default set of fields to show.
    fn x_add_default_fields_to_show(&mut self) {
        for iter in k_dflt_arg_tabular_output_fmt().split(' ') {
            debug_assert!(s_field(iter.as_bytes()).is_some());
            if let Some(field) = s_field(iter.as_bytes()) {
                self.x_add_field_to_show(field);
            }
        }
    }

    /// Set fields to show, given an output format string.
    fn x_set_fields_to_show(&mut self, format: &[u8]) -> Result<(), CException> {
        let mut format_tokens: Vec<string> = Vec::new();
        NStr::split(format, b" ", &mut format_tokens, 0)?;
        if format_tokens.is_empty() {
            self.x_add_default_fields_to_show();
        }
        for iter in &format_tokens {
            if iter == kDfltArgTabularOutputFmtTag.as_bytes() {
                self.x_add_default_fields_to_show();
            } else if let Some(field) = iter.strip_prefix(b"-") {
                if let Some(field) = s_field(field) {
                    self.m_FieldsToShow.retain(|&f| f != field);
                }
            } else if let Some(field) = s_field(iter) {
                self.x_add_field_to_show(field);
            }
        }
        if self.m_FieldsToShow.is_empty() {
            self.x_add_default_fields_to_show();
        }
        Ok(())
    }

    /// Reset values of all fields.
    fn x_reset_fields(&mut self) {
        self.m_QueryLength = 0;
        self.m_SubjectLength = 0;
        self.m_Score = 0;
        self.set_counts(0, 0, 0, 0, 0, 0, 0);
        self.set_endpoints(0, 0, 0, 0);
        self.m_BitScore.clear();
        self.m_Evalue.clear();
        self.m_QuerySeq.clear();
        self.m_SubjectSeq.clear();
        self.m_BTOP.clear();
        self.m_SubjectStrand.clear();
        self.m_QueryCovSeqalign = -1;
    }

    /// Set the tabular fields delimiter.
    fn x_set_field_delimiter(&mut self, delim: EFieldDelimiter, custom_delim: &[u8]) {
        self.m_FieldDelimiter = match delim {
            eSpace => b" ".to_vec(),
            eComma => b",".to_vec(),
            eCustom => custom_delim.to_vec(),
            eTab => b"\t".to_vec(),
        };
    }

    fn x_check_tax_db(&self) -> Result<(), CException> {
        if self.x_is_any_field_requested(&[eSubjectSciNames, eSubjectCommonNames, eSubjectBlastNames, eSubjectSuperKingdoms]) {
            let resolved = unsafe { seq_db_resolve_db_path(&b"taxdb.bti".to_vec()) }?;
            if resolved.is_empty() {
                err_post(eDiag_Warning, b"Taxonomy name lookup from taxid requires installation of taxdb database with ftp://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz");
            }
        }
        Ok(())
    }

    /// `parse_local_ids`: Should the query deflines be parsed for local IDs?
    pub fn new(ostr: &CNcbiOstream, format: &[u8], delim: EFieldDelimiter, parse_local_ids: bool) -> Result<CBlastTabularInfo, CException> {
        let mut info = CBlastTabularInfo {
            m_Ostream: ostr.clone(),
            m_FieldDelimiter: string::new(),
            m_QuerySeq: string::new(),
            m_SubjectSeq: string::new(),
            m_QueryStart: 0,
            m_QueryEnd: 0,
            m_QueryFrame: 0,
            m_SubjectStart: 0,
            m_SubjectEnd: 0,
            m_SubjectFrame: 0,
            m_NoFetch: false,
            m_QueryId: Vec::new(),
            m_SubjectId: Vec::new(),
            m_SubjectIds: Vec::new(),
            m_QueryLength: 0,
            m_SubjectLength: 0,
            m_Score: 0,
            m_BitScore: string::new(),
            m_Evalue: string::new(),
            m_AlignLength: 0,
            m_NumGaps: 0,
            m_NumGapOpens: 0,
            m_NumIdent: 0,
            m_NumPositives: 0,
            m_FieldsToShow: Vec::new(),
            m_ParseLocalIds: parse_local_ids,
            m_ParseSubjectDefline: false,
            m_BTOP: string::new(),
            m_SubjectTaxIds: BTreeSet::new(),
            m_SubjectSciNames: Vec::new(),
            m_SubjectCommonNames: Vec::new(),
            m_SubjectBlastNames: BTreeSet::new(),
            m_SubjectSuperKingdoms: BTreeSet::new(),
            m_SubjectTaxId: 0,
            m_SubjectSciName: string::new(),
            m_SubjectCommonName: string::new(),
            m_SubjectBlastName: string::new(),
            m_SubjectSuperKingdom: string::new(),
            m_SubjectDefline: Vec::new(),
            m_SubjectStrand: string::new(),
            m_QueryCovSubject: (NA.into(), -1),
            m_QueryCovUniqSubject: (NA.into(), -1),
            m_QueryCovSeqalign: -1,
            m_QueryGeneticCode: 1,
            m_DbGeneticCode: 1,
            m_QueryRange: CRange::get_empty(),
        };
        info.x_set_fields_to_show(format)?;
        info.x_set_field_delimiter(delim, b"");
        info.x_check_tax_db()?;
        Ok(info)
    }

    fn x_all_subject_ids(&self, id_type: ESeqIdType) -> Result<string, CException> {
        let ids = self.m_SubjectIds.iter().map(|ids| s_get_seq_id_list_string(ids, id_type)).collect::<Result<Vec<_>, _>>()?;
        Ok(NStr::join(&ids, b";"))
    }

    fn x_is_csv(&self) -> bool {
        self.m_FieldDelimiter == b","
    }

    /// A taxonomic name, in quotes between commas
    fn x_name(&self, name: &[u8]) -> string {
        if name.is_empty() {
            NA.into()
        } else if self.x_is_csv() {
            NStr::quote(name)
        } else {
            name.to_vec()
        }
    }

    /// Several names. Here a missing one is in quotes too.
    fn x_names<'a>(&self, names: impl IntoIterator<Item = &'a string, IntoIter: ExactSizeIterator>) -> string {
        let names = names.into_iter();
        let output = if names.len() == 0 { NA.into() } else { s_join(names) };
        if self.x_is_csv() { NStr::quote(&output) } else { output }
    }

    /// Set query id from a Bioseq handle
    pub fn set_query_id(&mut self, bh: Option<&CBioseq_Handle>) -> Result<(), CException> {
        self.m_QueryId.clear();
        let bh = deref(bh)?;
        for itr in bh.get_ids() {
            self.m_QueryId.push(s_replace_local_id(bh, itr, self.m_ParseLocalIds)?);
        }
        Ok(())
    }

    pub fn get_query_id(&self) -> &[CSeq_id] {
        &self.m_QueryId
    }

    /// Set subject id from a Bioseq handle
    /// Without a sequence no id is left, and printing it stops with an error.
    pub fn set_subject_id(&mut self, bh: Option<&CBioseq_Handle>) -> Result<(), CException> {
        self.m_SubjectId.clear();
        let bh = deref(bh)?;
        let mut subject_id_list = Vec::new();
        for itr in bh.get_ids() {
            subject_id_list.push(s_replace_local_id(bh, itr, !self.m_ParseSubjectDefline)?);
        }
        self.m_SubjectId = CShowBlastDefline::get_seq_id_list_of(bh, &subject_id_list)?;
        Ok(())
    }

    fn x_set_subject_ids(&mut self, bh: &CBioseq_Handle, bdl: &[CBlast_def_line]) -> Result<(), CException> {
        self.m_SubjectIds.clear();
        for itr in bdl {
            self.m_SubjectIds.push(CShowBlastDefline::get_seq_id_list_of(bh, &itr.seqid)?);
        }
        if bdl.is_empty() {
            let mut subject_id_list = Vec::new();
            for itr in bh.get_ids() {
                subject_id_list.push(s_replace_local_id(bh, itr, self.m_ParseLocalIds)?);
            }
            self.m_SubjectIds.push(subject_id_list);
        }
        Ok(())
    }

    fn x_set_tax_info(&mut self, handle: &CBioseq_Handle, bdl: &[CBlast_def_line]) -> Result<(), CException> {
        self.m_SubjectSciName.clear();
        self.m_SubjectCommonName.clear();
        self.m_SubjectBlastName.clear();
        self.m_SubjectSuperKingdom.clear();
        self.m_SubjectTaxId = bdl.iter().filter_map(|itr| itr.taxid).find(|&taxid| taxid != 0).unwrap_or(0);
        if self.m_SubjectTaxId == 0 {
            self.m_SubjectTaxId = get_tax_id(handle)?;
        }
        if self.m_SubjectTaxId == 0 {
            return Ok(());
        }
        if self.x_is_any_field_requested(&[eSubjectSciName, eSubjectCommonName, eSubjectBlastName, eSubjectSuperKingdom]) {
            let mut taxinfo = SSeqDBTaxInfo::default();
            if CSeqDB::get_tax_info(self.m_SubjectTaxId, &mut taxinfo).is_ok() {
                self.m_SubjectSciName = taxinfo.scientific_name;
                self.m_SubjectCommonName = taxinfo.common_name;
                if s_is_valid_name(&taxinfo.blast_name) {
                    self.m_SubjectBlastName = taxinfo.blast_name;
                }
                if s_is_valid_name(&taxinfo.s_kingdom) {
                    self.m_SubjectSuperKingdom = taxinfo.s_kingdom;
                }
            } else if self.x_is_field_requested(eSubjectTaxIds) {
                // only put fillers in if we are going to show tax id; the fillers makes sense only if the number in the
                // list matches with the tax id list
                self.m_SubjectSciName = NA.into();
                self.m_SubjectCommonName = NA.into();
            }
        }
        Ok(())
    }

    fn x_set_tax_info_all(&mut self, handle: &CBioseq_Handle, bdl: &[CBlast_def_line]) -> Result<(), CException> {
        self.m_SubjectTaxIds.clear();
        self.m_SubjectSciNames.clear();
        self.m_SubjectCommonNames.clear();
        self.m_SubjectBlastNames.clear();
        self.m_SubjectSuperKingdoms.clear();
        for itr in bdl {
            self.m_SubjectTaxIds.extend(itr.get_tax_ids());
        }
        if self.m_SubjectTaxIds.is_empty() {
            for choice in [CSeqdesc_E_Choice::e_Source, CSeqdesc_E_Choice::e_Org] {
                for desc in seqdesc_ci(handle, choice, 0)? {
                    let t = match &desc {
                        CSeqdesc::e_Source(source) => source.org.get_tax_id(),
                        CSeqdesc::e_Org(org) => org.get_tax_id(),
                        _ => 0,
                    };
                    if t != 0 {
                        self.m_SubjectTaxIds.insert(t);
                    }
                }
            }
        }
        if self.m_SubjectTaxIds.is_empty() {
            return Ok(());
        }
        if self.x_is_any_field_requested(&[eSubjectSciNames, eSubjectCommonNames, eSubjectBlastNames, eSubjectSuperKingdoms]) {
            for &itr in &self.m_SubjectTaxIds {
                let mut taxinfo = SSeqDBTaxInfo::default();
                if CSeqDB::get_tax_info(itr, &mut taxinfo).is_ok() {
                    self.m_SubjectSciNames.push(taxinfo.scientific_name);
                    self.m_SubjectCommonNames.push(taxinfo.common_name);
                    if s_is_valid_name(&taxinfo.blast_name) {
                        self.m_SubjectBlastNames.insert(taxinfo.blast_name);
                    }
                    if s_is_valid_name(&taxinfo.s_kingdom) {
                        self.m_SubjectSuperKingdoms.insert(taxinfo.s_kingdom);
                    }
                } else if self.x_is_field_requested(eSubjectTaxIds) {
                    self.m_SubjectSciNames.push(NA.into());
                    self.m_SubjectCommonNames.push(NA.into());
                }
            }
        }
        Ok(())
    }

    fn x_set_query_cov(align: &CSeq_align, score: &[u8], cov: &mut (string, i32)) -> Result<(), CException> {
        if let Some(pct) = align.get_named_score_int(score) {
            *cov = (align.get_seq_id(1)?.as_fasta_string(), pct);
        } else if align.get_seq_id(1)?.as_fasta_string() != cov.0 {
            *cov = (NA.into(), -1);
        }
        Ok(())
    }

    fn x_set_query_cov_seqalign(&mut self, align: &CSeq_align, query_len: i32) -> Result<(), CException> {
        let tmp = match align.get_named_score_real(b"hsp_percent_coverage") {
            Some(tmp) => tmp,
            None => {
                let len = (align.get_seq_stop(0)?.wrapping_sub(align.get_seq_start(0)?) as i32).abs() + 1;
                let tmp = 100.0 * len as f64 / query_len as f64;
                if tmp < 99. { tmp + 0.5 } else { tmp }
            }
        };
        self.m_QueryCovSeqalign = tmp as i32;
        Ok(())
    }

    /// Set all member fields, given a Seq-align; `matrix`: Matrix to calculate positives; None if not applicable.
    /// False if any query or subject was not found.
    pub fn set_fields(&mut self, align: &CSeq_align, scope: &CScope, matrix: Option<&CNcbiMatrix<i32>>) -> Result<bool, CException> {
        const kQueryRow: i32 = 0;
        const kSubjectRow: i32 = 1;
        let mut num_ident = -1;
        let kNoFetchSequence = self.m_NoFetch;

        // First reset all fields.
        self.x_reset_fields();

        if self.x_is_any_field_requested(&[eEvalue, eBitScore, eScore, eNumIdentical, eMismatches, ePercentIdentical]) {
            let s = CAlignFormatUtil::get_aln_scores(align, &mut Vec::new())?;
            num_ident = s.num_ident;
            self.set_scores(s.score, s.bits, s.evalue);
        }

        let mut bioseqs_found = true;
        // Extract the full list of query ids from query bioseq
        if self.x_is_any_field_requested(&[eQuerySeqId, eQueryGi, eQueryAccession, eQueryAccessionVersion, eQueryCovSeqalign]) {
            let mut fill = || -> Result<(), CException> {
                let query_bh = scope.get_bioseq_handle(align.get_seq_id(0)?)?;
                self.set_query_id(query_bh.as_ref())?;
                let query_bh = deref(query_bh)?;
                self.m_QueryLength = if self.m_QueryRange.not_empty() { self.m_QueryRange.get_length() } else { query_bh.get_bioseq_length()? };
                self.x_set_query_cov_seqalign(align, self.m_QueryLength as i32)
            };
            if fill().is_err() {
                self.m_QueryId = vec![align.get_seq_id(0)?.clone()];
                bioseqs_found = false;
            }
        }

        if self.x_is_field_requested(eQueryCovSubject) {
            Self::x_set_query_cov(align, b"seq_percent_coverage", &mut self.m_QueryCovSubject)?;
        }
        if self.x_is_field_requested(eQueryCovUniqSubject) {
            Self::x_set_query_cov(align, b"uniq_seq_percent_coverage", &mut self.m_QueryCovUniqSubject)?;
        }

        let set_subject_ids = self.x_is_any_field_requested(&[eSubjectAllSeqIds, eSubjectAllGis, eSubjectAllAccessions]);
        let set_subject_tax_info = self.x_is_any_field_requested(&[eSubjectTaxId, eSubjectSciName, eSubjectCommonName, eSubjectBlastName, eSubjectSuperKingdom]);
        let set_subject_tax_info_all = self.x_is_any_field_requested(&[eSubjectTaxIds, eSubjectSciNames, eSubjectCommonNames, eSubjectBlastNames, eSubjectSuperKingdoms]);
        let set_subject_title = self.x_is_any_field_requested(&[eSubjectTitle, eSubjectAllTitles]);
        let set_subject_id = self.x_is_any_field_requested(&[eSubjectSeqId, eSubjectGi, eSubjectAccession, eSubjAccessionVersion]);

        if set_subject_ids || set_subject_tax_info || set_subject_tax_info_all || set_subject_title || self.x_is_field_requested(eSubjectStrand) || set_subject_id {
            let mut fill = || -> Result<(), CException> {
                let subject_bh = scope.get_bioseq_handle(align.get_seq_id(1)?)?;
                if set_subject_id {
                    self.set_subject_id(subject_bh.as_ref())?;
                }
                let subject_bh = deref(subject_bh)?;
                self.m_SubjectLength = subject_bh.get_bioseq_length()?;
                if set_subject_ids || set_subject_tax_info || set_subject_title || set_subject_tax_info_all {
                    let bdl = extract_blast_deflines(&subject_bh)?;
                    if set_subject_ids {
                        self.x_set_subject_ids(&subject_bh, &bdl)?;
                    }
                    if set_subject_tax_info_all {
                        self.x_set_tax_info_all(&subject_bh, &bdl)?;
                    }
                    if set_subject_tax_info {
                        self.x_set_tax_info(&subject_bh, &bdl)?;
                    }
                    if set_subject_title {
                        self.m_SubjectDefline = bdl;
                    }
                }
                Ok(())
            };
            if fill().is_err() {
                self.m_SubjectIds.push(vec![align.get_seq_id(1)?.clone()]);
                bioseqs_found = false;
            }
        }

        // If Bioseq has not been found for one or both of the sequences, all subsequent computations cannot proceed.
        // Hence don't set any of the other fields.
        if !bioseqs_found {
            return Ok(false);
        }

        if self.x_is_field_requested(eQueryLength) && self.m_QueryLength == 0 {
            self.m_QueryLength = if self.m_QueryRange.not_empty() { self.m_QueryRange.get_length() } else { get_length_id(align.get_seq_id(0)?, Some(scope))? };
        }
        if self.x_is_field_requested(eSubjectLength) && self.m_SubjectLength == 0 {
            self.m_SubjectLength = get_length_id(align.get_seq_id(1)?, Some(scope))?;
        }

        if !(self.x_is_any_field_requested(&[
            eQueryStart,
            eQueryEnd,
            eSubjectStart,
            eSubjectEnd,
            eAlignmentLength,
            eGaps,
            eGapOpenings,
            eQuerySeq,
            eSubjectSeq,
            ePositives,
            eMismatches,
            ePercentPositives,
            ePercentIdentical,
            eQueryFrame,
            eBTOP,
            eSubjectStrand,
        ]) || (self.x_is_field_requested(eNumIdentical) && num_ident > 0))
        {
            return Ok(true);
        }

        let is_na = |row| -> Result<bool, CException> { Ok(scope.get_bioseq_handle(align.get_seq_id(row)?)?.is_some_and(|bh| bh.is_na())) };
        let kTranslated = matches!(align.segs, CSeq_align_C_Segs::e_Std(_));
        let query_is_na = is_na(0)?;
        let subject_is_na = is_na(1)?;
        // Convert Std-seg and Dense-diag alignments to Dense-seg. Std-segs are produced only for translated searches;
        // Dense-diags only for ungapped, not translated searches.
        let mut final_aln = None;
        if kTranslated {
            let denseg_aln = align.create_denseg_from_stdseg()?;
            // When both query and subject are translated, i.e. tblastx, convert to a special type of Dense-seg.
            final_aln = Some(if query_is_na && subject_is_na { denseg_aln.create_translated_denseg_from_na_denseg()? } else { denseg_aln });
        } else if matches!(align.segs, CSeq_align_C_Segs::e_Dendiag(_)) {
            final_aln = Some(CAlignFormatUtil::create_denseg_from_dendiag(align)?);
        }
        let ds = get_denseg(final_aln.as_ref().unwrap_or(align))?;

        // For non-transalted reverse strand alignments, show plus strand on query and minus strand on subject. To
        // accomplish this, Dense-seg must be reversed.
        let mut aln_vec = if !kTranslated && ds.strands.as_ref().is_some_and(|s| s.first() == Some(&eNa_strand_minus)) {
            let mut reversed_ds = ds.clone();
            reversed_ds.reverse();
            CAlnVec::new(Cow::Owned(reversed_ds), scope)
        } else {
            CAlnVec::new(Cow::Borrowed(ds), scope)
        };
        aln_vec.set_aa_coding(CSeq_data_E_Choice::e_Ncbieaa);

        let (mut align_length, mut num_gaps, mut num_gap_opens) = (0, 0, 0);
        if self.x_is_any_field_requested(&[eAlignmentLength, eGaps, eMismatches, ePercentPositives, ePercentIdentical, eGapOpenings]) {
            (align_length, num_gaps, num_gap_opens) = CAlignFormatUtil::get_align_lengths(&aln_vec)?;
        }

        // Do not trust the identities count in the Seq-align, because if masking was used, then masked residues were not
        // counted as identities. Hence retrieve the sequences present in the alignment and count the identities again.
        let mut num_positives = 0;
        if self.x_is_any_field_requested(&[eQuerySeq, eSubjectSeq, ePositives, ePercentPositives, eBTOP]) || (self.x_is_any_field_requested(&[eNumIdentical, eMismatches, ePercentIdentical]) && !kNoFetchSequence) {
            aln_vec.set_gap_char(b'-');
            aln_vec.set_gen_code(self.m_QueryGeneticCode, 0);
            aln_vec.set_gen_code(self.m_DbGeneticCode, 1);
            aln_vec.get_whole_aln_seq_string(0, &mut self.m_QuerySeq)?;
            aln_vec.get_whole_aln_seq_string(1, &mut self.m_SubjectSeq)?;

            if self.x_is_any_field_requested(&[ePositives, ePercentPositives, eBTOP, eNumIdentical, eMismatches, ePercentIdentical]) {
                let mut btop_string = string::new();
                let mut num_matches = 0;
                num_ident = 0;
                let matrix = matrix.filter(|m| !m.get_data().is_empty());
                // The query and subject sequence strings must be the same size in a correct alignment, but if
                // alignment extends beyond the end of sequence because of a bug, one of the sequence strings may be
                // truncated, hence it is necessary to take a minimum here.
                for (&q, &s) in self.m_QuerySeq.iter().zip(&self.m_SubjectSeq) {
                    if q == s {
                        num_ident += 1;
                        num_positives += 1;
                        num_matches += 1;
                    } else {
                        if num_matches > 0 {
                            btop_string.extend(num_matches.to_string().into_bytes());
                            num_matches = 0;
                        }
                        btop_string.push(q);
                        btop_string.push(s);
                        if matrix.is_some_and(|matrix| matrix[(q as usize, s as usize)] > 0) {
                            num_positives += 1;
                        }
                    }
                }
                if num_matches > 0 {
                    btop_string.extend(num_matches.to_string().into_bytes());
                }
                self.m_BTOP = btop_string;
            }
        }

        let (mut q_start, mut q_end, mut s_start, mut s_end) = (0i32, 0i32, 0i32, 0i32);
        if self.x_is_any_field_requested(&[eQueryStart, eQueryEnd, eQueryFrame, eFrames]) {
            // For translated search, for a negative query frame, reverse its start and end offsets.
            let first = aln_vec.get_seq_start(kQueryRow)? as i32 + 1;
            let last = aln_vec.get_seq_stop(kQueryRow)? as i32 + 1;
            (q_start, q_end) = if kTranslated && ds.get_seq_strand(kQueryRow)? == eNa_strand_minus { (last, first) } else { (first, last) };
        }
        if self.x_is_any_field_requested(&[eSubjectStart, eSubjectEnd, eSubjFrame, eFrames, eSubjectStrand]) {
            // If subject is on a reverse strand, reverse its start and end offsets. Also do that for a nucleotide-
            // nucleotide search, if query is on the reverse strand, because BLAST output always reverses subject, not
            // query.
            let first = aln_vec.get_seq_start(kSubjectRow)? as i32 + 1;
            let last = aln_vec.get_seq_stop(kSubjectRow)? as i32 + 1;
            let reverse = ds.get_seq_strand(kSubjectRow)? == eNa_strand_minus || (!kTranslated && ds.get_seq_strand(kQueryRow)? == eNa_strand_minus);
            (s_start, s_end) = if reverse { (last, first) } else { (first, last) };

            if self.x_is_field_requested(eSubjectStrand) {
                self.m_SubjectStrand = if !subject_is_na {
                    NA
                } else if s_start - s_end > 0 {
                    "minus"
                } else {
                    "plus"
                }
                .into();
            }
        }
        self.set_endpoints(q_start, q_end, s_start, s_end);

        let (mut query_frame, mut subject_frame) = (1, 1);
        if kTranslated {
            let get_frame = |start: i32, row: i32| -> Result<i32, CException> {
                let handle = deref(scope.get_bioseq_handle(align.get_seq_id(row)?)?)?;
                CAlignFormatUtil::get_frame(start - 1, ds.get_seq_strand(row)?, &handle)
            };
            if self.x_is_any_field_requested(&[eQueryFrame, eFrames]) {
                query_frame = get_frame(q_start, kQueryRow)?;
            }
            if self.x_is_any_field_requested(&[eSubjFrame, eFrames]) {
                subject_frame = get_frame(s_start, kSubjectRow)?;
            }
        } else if self.x_is_any_field_requested(&[eSubjFrame, eFrames]) && s_start - s_end > 0 {
            subject_frame = -1;
        }
        self.set_counts(num_ident, align_length, num_gaps, num_gap_opens, num_positives, query_frame, subject_frame);
        Ok(true)
    }

    /// Print one line of tabular output
    pub fn print(&self) -> Result<(), CException> {
        for (i, &iter) in self.m_FieldsToShow.iter().enumerate() {
            if i != 0 {
                self.m_Ostream.write(&self.m_FieldDelimiter);
            }
            self.x_print_field(iter)?;
        }
        self.m_Ostream.write("\n");
        Ok(())
    }

    /// Print the names of all supported fields
    pub fn print_field_names(&self, is_csv: bool) {
        let names: Vec<string> = self.m_FieldsToShow.iter().map(|&f| Self::x_field_name(f).into()).collect();
        self.m_Ostream.write(if is_csv { NStr::join(&names, &self.m_FieldDelimiter) } else { STR!("# Fields: ", NStr::join(&names, b", ")) });
        self.m_Ostream.write("\n");
    }

    fn x_field_name(field: ETabularField) -> &'static str {
        match field {
            eQuerySeqId => "query id",
            eQueryGi => "query gi",
            eQueryAccession => "query acc.",
            eQueryAccessionVersion => "query acc.ver",
            eQueryLength => "query length",
            eSubjectSeqId => "subject id",
            eSubjectAllSeqIds => "subject ids",
            eSubjectGi => "subject gi",
            eSubjectAllGis => "subject gis",
            eSubjectAccession => "subject acc.",
            eSubjAccessionVersion => "subject acc.ver",
            eSubjectAllAccessions => "subject accs.",
            eSubjectLength => "subject length",
            eQueryStart => "q. start",
            eQueryEnd => "q. end",
            eSubjectStart => "s. start",
            eSubjectEnd => "s. end",
            eQuerySeq => "query seq",
            eSubjectSeq => "subject seq",
            eEvalue => "evalue",
            eBitScore => "bit score",
            eScore => "score",
            eAlignmentLength => "alignment length",
            ePercentIdentical => "% identity",
            eNumIdentical => "identical",
            eMismatches => "mismatches",
            ePositives => "positives",
            eGapOpenings => "gap opens",
            eGaps => "gaps",
            ePercentPositives => "% positives",
            eFrames => "query/sbjct frames",
            eQueryFrame => "query frame",
            eSubjFrame => "sbjct frame",
            eBTOP => "BTOP",
            eSubjectTaxIds => "subject tax ids",
            eSubjectSciNames => "subject sci names",
            eSubjectCommonNames => "subject com names",
            eSubjectBlastNames => "subject blast names",
            eSubjectSuperKingdoms => "subject super kingdoms",
            eSubjectTaxId => "subject tax id",
            eSubjectSciName => "subject sci name",
            eSubjectCommonName => "subject com names",
            eSubjectBlastName => "subject blast name",
            eSubjectSuperKingdom => "subject super kingdom",
            eSubjectTitle => "subject title",
            eSubjectAllTitles => "subject titles",
            eSubjectStrand => "subject strand",
            eQueryCovSubject => "% query coverage per subject",
            eQueryCovUniqSubject => "% query coverage per uniq subject",
            eQueryCovSeqalign => "% query coverage per hsp",
            eMaxTabularField => "",
        }
    }

    /// Print the format specifiers of the fields
    pub fn print_field_specs(&self) {
        let names: Vec<string> = self.m_FieldsToShow.iter().map(|&f| sc_FormatSpecifiers.iter().find(|s| s.field == f).map_or("", |s| s.name).into()).collect();
        self.m_Ostream.write(STR!(NStr::join(&names, &self.m_FieldDelimiter), "\n"));
    }

    /// Print the tabular output header. `iteration`: Iteration number (for PSI-BLAST); `subj_bioseq`: subject of a
    /// search without a database
    pub fn print_header(&self, program_version: &[u8], bioseq: &CBioseq, dbname: &[u8], rid: &[u8], iteration: Option<u32>, align_set: Option<&CSeq_align_set>, subj_bioseq: Option<&CBioseq>, is_csv: bool) -> Result<(), CException> {
        self.x_print_query_and_db_names(program_version, bioseq, dbname, rid, iteration, subj_bioseq)?;
        // Print number of alignments found, but only if it has been set.
        if let Some(align_set) = align_set {
            if !align_set.is_empty() {
                self.print_field_names(is_csv);
            }
            self.m_Ostream.write(format!("# {} hits found\n", align_set.len()));
        }
        Ok(())
    }

    pub fn x_print_query_and_db_names(&self, program_version: &[u8], bioseq: &CBioseq, dbname: &[u8], rid: &[u8], iteration: Option<u32>, subj_bioseq: Option<&CBioseq>) -> Result<(), CException> {
        let out = &self.m_Ostream;
        out.write(STR!("# ", program_version, "\n"));
        if let Some(iteration) = iteration {
            out.write(format!("# Iteration: {iteration}\n"));
        }
        // Print the query defline with no html; there is no need to set the line length restriction, since it's ignored
        // for the tabular case.
        const kLineLength: usize = 0;
        CAlignFormatUtil::acknowledge_blast_query(bioseq, kLineLength, out, self.m_ParseLocalIds, false, true, rid)?;
        if !dbname.is_empty() {
            out.write(STR!("\n# Database: ", dbname, "\n"));
        } else {
            out.write("\n");
            CAlignFormatUtil::acknowledge_blast_subject(deref(subj_bioseq)?, kLineLength, out, self.m_ParseLocalIds, false, true)?;
            out.write("\n");
        }
        Ok(())
    }

    /// Prints number of queries processed.
    pub fn print_num_processed(&self, num_queries: i32) {
        self.m_Ostream.write(format!("# BLAST processed {num_queries} queries\n"));
    }

    /// Set the HSP scores
    pub fn set_scores(&mut self, score: i32, bit_score: f64, evalue: f64) {
        self.m_Score = score;
        (self.m_Evalue, self.m_BitScore, _, _) = CAlignFormatUtil::get_score_string(evalue, bit_score, 0., score);
        if (1.0e-180..0.0009).contains(&evalue) {
            self.m_Evalue = snprintf_double(c"%.2e", evalue);
        }
    }

    /// Set the HSP endpoints
    pub fn set_endpoints(&mut self, q_start: i32, q_end: i32, s_start: i32, s_end: i32) {
        self.m_QueryStart = q_start;
        self.m_QueryEnd = q_end;
        self.m_SubjectStart = s_start;
        self.m_SubjectEnd = s_end;
    }

    /// Set various counts/lengths
    pub fn set_counts(&mut self, num_ident: i32, length: i32, gaps: i32, gap_opens: i32, positives: i32, query_frame: i32, subject_frame: i32) {
        self.m_AlignLength = length;
        self.m_NumIdent = num_ident;
        self.m_NumGaps = gaps;
        self.m_NumGapOpens = gap_opens;
        self.m_NumPositives = positives;
        self.m_QueryFrame = query_frame;
        self.m_SubjectFrame = subject_frame;
    }

    /// Set field delimiter to a string of the user
    pub fn set_custom_delim(&mut self, custom_delim: &[u8]) {
        self.x_set_field_delimiter(eCustom, custom_delim);
    }

    /// Should local IDs be parsed or not?
    pub fn set_parse_local_ids(&mut self, val: bool) {
        self.m_ParseLocalIds = val;
    }

    /// Should subject deflines be parsed for id or not?
    pub fn set_parse_subject_defline(&mut self, val: bool) {
        self.m_ParseSubjectDefline = val;
    }

    /// Avoid fetching sequence (if possible) If the sequence is needed (e.g., will be formatted, identities or
    /// positives need to be counted), it is still fetched
    pub fn set_no_fetch(&mut self, nofetch: bool) {
        self.m_NoFetch = nofetch;
    }

    pub fn set_query_genetic_code(&mut self, q_gc: i32) {
        self.m_QueryGeneticCode = q_gc;
    }

    pub fn set_db_genetic_code(&mut self, db_gc: i32) {
        self.m_DbGeneticCode = db_gc;
    }

    /// Set query range for query coverage
    pub fn set_query_range(&mut self, q_range: CRange<TSeqPos>) {
        self.m_QueryRange = q_range;
    }

    pub fn x_is_field_requested(&self, field: ETabularField) -> bool {
        self.m_FieldsToShow.contains(&field)
    }

    fn x_is_any_field_requested(&self, fields: &[ETabularField]) -> bool {
        fields.iter().any(|&f| self.x_is_field_requested(f))
    }

    pub fn x_add_field_to_show(&mut self, field: ETabularField) {
        if !self.x_is_field_requested(field) {
            self.m_FieldsToShow.push(field);
        }
    }

    pub fn x_delete_field_to_show(&mut self, field: ETabularField) {
        self.m_FieldsToShow.retain(|&f| f != field);
    }

    /// Print the value of a given field; the `x_Print...` functions of the original are here.
    fn x_print_field(&self, field: ETabularField) -> Result<(), CException> {
        let number = |n: i64| n.to_string().into_bytes();
        let or_na = |s: string| if s.is_empty() { NA.into() } else { s };
        let percent = |n: i32| if self.m_AlignLength > 0 { n as f64 / self.m_AlignLength as f64 * 100. } else { 0. };
        let coverage = |n: i32| if n < 0 { NA.into() } else { number(n as i64) };
        let title = |bdl: &CBlast_def_line| or_na(bdl.title.clone().unwrap_or_default());
        self.m_Ostream.write(match field {
            eQuerySeqId => s_get_seq_id_list_string(&self.m_QueryId, eFullId)?,
            eQueryGi => s_get_seq_id_list_string(&self.m_QueryId, eGi)?,
            eQueryAccession => s_get_seq_id_list_string(&self.m_QueryId, eAccession)?,
            eQueryAccessionVersion => s_get_seq_id_list_string(&self.m_QueryId, eAccVersion)?,
            eQueryLength => number(self.m_QueryLength as i64),
            eSubjectSeqId => s_get_seq_id_list_string(&self.m_SubjectId, eFullId)?,
            eSubjectAllSeqIds => self.x_all_subject_ids(eFullId)?,
            eSubjectGi => s_get_seq_id_list_string(&self.m_SubjectId, eGi)?,
            eSubjectAllGis => self.x_all_subject_ids(eGi)?,
            eSubjectAccession => s_get_seq_id_list_string(&self.m_SubjectId, eAccession)?,
            eSubjAccessionVersion => s_get_seq_id_list_string(&self.m_SubjectId, eAccVersion)?,
            eSubjectAllAccessions => self.x_all_subject_ids(eAccession)?,
            eSubjectLength => number(self.m_SubjectLength as i64),
            eQueryStart => number(self.m_QueryStart as i64),
            eQueryEnd => number(self.m_QueryEnd as i64),
            eSubjectStart => number(self.m_SubjectStart as i64),
            eSubjectEnd => number(self.m_SubjectEnd as i64),
            eQuerySeq => self.m_QuerySeq.clone(),
            eSubjectSeq => self.m_SubjectSeq.clone(),
            eEvalue => self.m_Evalue.clone(),
            eBitScore => self.m_BitScore.clone(),
            eScore => number(self.m_Score as i64),
            eAlignmentLength => number(self.m_AlignLength as i64),
            ePercentIdentical => snprintf_double(c"%.3f", percent(self.m_NumIdent)),
            eNumIdentical => number(self.m_NumIdent as i64),
            eMismatches => number((self.m_AlignLength - self.m_NumIdent - self.m_NumGaps) as i64),
            ePositives => number(self.m_NumPositives as i64),
            eGapOpenings => number(self.m_NumGapOpens as i64),
            eGaps => number(self.m_NumGaps as i64),
            ePercentPositives => snprintf_double(c"%.2f", percent(self.m_NumPositives)),
            eFrames => STR!(number(self.m_QueryFrame as i64), "/", number(self.m_SubjectFrame as i64)),
            eQueryFrame => number(self.m_QueryFrame as i64),
            eSubjFrame => number(self.m_SubjectFrame as i64),
            eBTOP => self.m_BTOP.clone(),
            eSubjectTaxIds => or_na(NStr::join(&self.m_SubjectTaxIds.iter().map(|t| number(*t as i64)).collect::<Vec<_>>(), b";")),
            eSubjectTaxId => if self.m_SubjectTaxId == 0 { NA.into() } else { number(self.m_SubjectTaxId as i64) },
            eSubjectSciNames => self.x_names(&self.m_SubjectSciNames),
            eSubjectSciName => self.x_name(&self.m_SubjectSciName),
            eSubjectCommonNames => self.x_names(&self.m_SubjectCommonNames),
            eSubjectCommonName => self.x_name(&self.m_SubjectCommonName),
            eSubjectBlastNames => self.x_names(&self.m_SubjectBlastNames),
            eSubjectBlastName => self.x_name(&self.m_SubjectBlastName),
            eSubjectSuperKingdoms => if self.m_SubjectSuperKingdoms.is_empty() { NA.into() } else { s_join(&self.m_SubjectSuperKingdoms) },
            eSubjectSuperKingdom => or_na(self.m_SubjectSuperKingdom.clone()),
            eSubjectTitle => self.m_SubjectDefline.first().map_or(NA.into(), title),
            eSubjectAllTitles => if self.m_SubjectDefline.is_empty() { NA.into() } else { NStr::join(&self.m_SubjectDefline.iter().map(title).collect::<Vec<_>>(), b"<>") },
            eSubjectStrand => or_na(self.m_SubjectStrand.clone()),
            eQueryCovSubject => coverage(self.m_QueryCovSubject.1),
            eQueryCovUniqSubject => coverage(self.m_QueryCovUniqSubject.1),
            eQueryCovSeqalign => coverage(self.m_QueryCovSeqalign),
            eMaxTabularField => string::new(),
        });
        Ok(())
    }
}

impl Drop for CBlastTabularInfo {
    fn drop(&mut self) {
        self.m_Ostream.flush();
    }
}
