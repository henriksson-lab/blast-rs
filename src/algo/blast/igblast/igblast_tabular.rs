//! IgBLAST's part of objtools/align_format/tabular. It is here because it needs the types of IgBLAST.
use ncbi_toolkit::objtools::align_format::tabular::*;
use ncbi_toolkit::objtools::align_format::align_format_util::*;
use ncbi_toolkit::objtools::align_format::format_flags::*;
use crate::algo::blast::igblast::igblast::{CIgAnnotation, CIgBlastOptions};
use ncbi_toolkit::STR;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::ncbiutil::find_best_choice;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seqloc::seq_id::*;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::CBioseq_Handle;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding::eCoding_Iupac;
use ncbi_toolkit::objmgr::util::sequence::{CSeqTranslator, fIs5PrimePartial};
use ncbi_toolkit::objtools::alnmgr::alnmap::ESearchDirection::eRight;
use ncbi_toolkit::objtools::alnmgr::alnmix::*;
use ncbi_toolkit::objtools::alnmgr::alnvec::CAlnVec;
use ncbi_toolkit::util::math::matrix::CNcbiMatrix;
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::ops::{Deref, DerefMut};
use std::sync::Arc;

/// struct containing annotated domain information
pub struct SIgDomain {
    pub name: &'static str,
    pub start: i32,
    /// actual end + 1
    pub end: i32,
    pub s_start: i32,
    /// actual end + 1
    pub s_end: i32,
    pub length: i32,
    pub num_match: i32,
    pub num_mismatch: i32,
    pub num_gap: i32,
}

/// struct containing annotated gene information
#[derive(Default)]
pub struct SIgGene {
    sid: string,
    start: i32,
    end: i32,
}

impl SIgGene {
    fn set(&mut self, id: &string, s: i32, e: i32) {
        self.sid = id.strip_prefix(b"lcl|").unwrap_or(id).to_vec();
        self.start = s;
        self.end = e;
    }

    fn reset(&mut self) {
        *self = SIgGene { sid: string::new(), start: -1, end: -1 };
    }
}

const num_otherinfo: usize = 5;

/// Class containing information needed for tabular formatting of BLAST results: the version for IgBLAST
pub struct CIgBlastTabularInfo {
    m_Base: CBlastTabularInfo,
    m_Query: string,
    m_IsNucl: bool,
    m_IsMinusStrand: bool,
    m_FrameInfo: string,
    m_VFrameShift: string,
    m_ChainType: string,
    m_MasterChainTypeToShow: string,
    m_VGene: SIgGene,
    m_DGene: SIgGene,
    m_JGene: SIgGene,
    m_CGene: SIgGene,
    m_IgDomains: Vec<SIgDomain>,

    // index 0-2, not currently being used
    // index 4, productive/non-productive
    // index 3, stop codon or not
    m_OtherInfo: [string; num_otherinfo],
    m_Cdr3Start: i32,
    m_Cdr3End: i32,
    m_Fwr4Start: i32,
    m_Fwr4End: i32,

    m_Fwr1Seq: string,
    m_Fwr1SeqTrans: string,
    m_Cdr1Seq: string,
    m_Cdr1SeqTrans: string,
    m_Fwr2Seq: string,
    m_Fwr2SeqTrans: string,
    m_Cdr2Seq: string,
    m_Cdr2SeqTrans: string,
    m_Fwr3Seq: string,
    m_Fwr3SeqTrans: string,
    m_Fwr4Seq: string,
    m_Fwr4SeqTrans: string,
    m_Cdr3Seq: string,
    m_Cdr3SeqTrans: string,

    m_AirrCdr3Seq: string,
    m_AirrCdr3SeqTrans: string,
    m_TopAlign_V: Option<Arc<CSeq_align>>,
    m_TopAlign_D: Option<Arc<CSeq_align>>,

    m_QueryVAlign: string,
    m_VAlign: string,
    m_QueryVAlignStart: i32,
    m_VAlignStart: i32,
    m_QueryVAlignEnd: i32,
    m_TopAlign_J: Option<Arc<CSeq_align>>,
    m_TopAlign_C: Option<Arc<CSeq_align>>,
    m_AirrData: BTreeMap<string, string>,
    m_QueryAlignSeqEnd: i32,
}

impl Deref for CIgBlastTabularInfo {
    type Target = CBlastTabularInfo;
    fn deref(&self) -> &CBlastTabularInfo {
        &self.m_Base
    }
}

impl DerefMut for CIgBlastTabularInfo {
    fn deref_mut(&mut self) -> &mut CBlastTabularInfo {
        &mut self.m_Base
    }
}

/// `s.substr(pos, n)`; negative numbers are huge ones, as in the conversion to `size_t`.
fn s_substr(s: &[u8], pos: i32, n: i32) -> Result<string, CException> {
    match s.get(pos as usize..) {
        Some(s) => Ok(s[..s.len().min(n as usize)].to_vec()),
        None => Err(CException::new(file!(), line!(), "out_of_range", 0, b"basic_string".to_vec())),
    }
}

/// `NStr::IntToString`
fn s_int(n: i32) -> string {
    n.to_string().into_bytes()
}

/// `airr_data[key] = value`
fn s_put(airr_data: &mut BTreeMap<string, string>, key: &str, value: string) {
    airr_data.insert(key.into(), value);
}

/// `out << std::setprecision(3) << value`
fn s_percent(num: i32, length: i32) -> string {
    snprintf_double(c"%.3g", num as f64 * 100.0 / length as f64)
}

fn s_fill_junctional_info(left_stop: i32, right_start: i32, junction_len: &mut i32, junction_seq: &mut string, query_seq: &string) -> Result<(), CException> {
    if right_start <= left_stop {
        // overlap junction
        let np_len = left_stop - right_start + 1;
        let np_start = right_start;
        *junction_len = 0;
        *junction_seq = STR!("(", s_substr(query_seq, np_start, np_len)?, ")");
    } else {
        let np_len = right_start - left_stop - 1;
        *junction_len = np_len;
        if np_len >= 1 {
            let np_start = left_stop + 1;
            *junction_seq = s_substr(query_seq, np_start, np_len)?;
        }
    }
    Ok(())
}

fn s_get_cigar_string(align: &CSeq_align, cigar: &mut string, query_len: i32, scope: &CScope) -> Result<(), CException> {
    cigar.clear();
    let mut add = |n: i64, op: u8| {
        cigar.extend(n.to_string().bytes());
        cigar.push(op);
    };

    if let CSeq_align_C_Segs::e_Denseg(denseg) = &align.segs {
        let starts = &denseg.starts;
        let lens = &denseg.lens;
        let qrange = align.get_seq_range(0)?;
        let srange = align.get_seq_range(1)?;
        let (qrange_from, qrange_to_open) = (qrange.get_from() as i32, qrange.get_to_open() as i32);
        let (srange_from, srange_to_open) = (srange.get_from() as i32, srange.get_to_open() as i32);
        let subject_handle = scope.get_bioseq_handle(align.get_seq_id(1)?)?;
        let subject_len = deref(subject_handle.as_ref())?.get_bioseq_length()? as i32;
        // query
        if align.get_seq_strand(0)? == eNa_strand_plus {
            if qrange_from > 0 {
                add(qrange_from as i64, b'S');
            }
        } else if qrange_to_open < query_len {
            add((query_len - qrange_to_open) as i64, b'S');
        }
        // subject
        if align.get_seq_strand(1)? == eNa_strand_plus {
            if srange_from > 0 {
                add(srange_from as i64, b'N');
            }
        } else if srange_to_open < subject_len {
            add((subject_len - srange_to_open) as i64, b'N');
        }
        for i in (0..starts.len()).step_by(2) {
            let len = lens[i / 2];
            let op = if starts[i] >= 0 && starts[i + 1] >= 0 {
                b'M'
            } else if starts[i] < 0 {
                if len < 10 { b'D' } else { b'N' }
            } else {
                b'I'
            };
            add(len as i64, op);
        }
        if align.get_seq_strand(0)? == eNa_strand_plus {
            if qrange_to_open < query_len {
                add((query_len - qrange_to_open) as i64, b'S');
            }
        } else if qrange_from > 0 {
            add(qrange_from as i64, b'S');
        }
        // subject
        if align.get_seq_strand(1)? == eNa_strand_plus {
            if srange_to_open < subject_len {
                add((subject_len - srange_to_open) as i64, b'N');
            }
        } else if srange_from > 0 {
            add(srange_from as i64, b'N');
        }
    }
    Ok(())
}

fn s_insert_gap(nuc_without_gap: &[u8], nuc: &[u8], prot: &[u8], gap_char: u8) -> string {
    let new_prot_size = nuc.len() / 3 + if nuc.len() % 3 == 2 { 1 } else { 0 };
    let mut new_prot = vec![b' '; new_prot_size];
    let mut num_gaps = 0;
    let mut num_bases = 0;
    let mut total_inserted_gap = 0;
    let mut gap_hold = 0;
    for (i, &c) in nuc.iter().enumerate() {
        if c == gap_char {
            num_gaps += 1;
        } else {
            num_bases += 1;
        }
        let mut index_new_prot = (i as i32 + 1) / 3 - 1;
        let index_original_prot = index_new_prot - total_inserted_gap;

        if num_gaps == 3 {
            if index_new_prot < new_prot.len() as i32 {
                total_inserted_gap += 1;
                num_gaps = 0;
                if num_bases == 0 {
                    new_prot[index_new_prot as usize] = gap_char;
                } else {
                    // not add gap yet since it needs to be printed after amino acid is printed
                    gap_hold += 1;
                }
            }
        } else if num_bases == 3 {
            index_new_prot -= gap_hold;
            if index_new_prot < new_prot.len() as i32 && index_original_prot < prot.len() as i32 {
                new_prot[index_new_prot as usize] = prot[index_original_prot as usize];
                num_bases = 0;
                if gap_hold > 0 {
                    for j in 0..gap_hold {
                        let position = index_new_prot + 1 + j;
                        if position < new_prot.len() as i32 {
                            new_prot[position as usize] = gap_char;
                        }
                    }
                    gap_hold = 0;
                }
            }
        }
    }
    if nuc_without_gap.len() % 3 > 0 {
        if prot.len() > nuc_without_gap.len() / 3 {
            // last two partial bases as toolkit Translate may translate partial codon
            if let Some(last) = new_prot.last_mut() {
                *last = prot[prot.len() - 1];
            }
        } else if new_prot.last() == Some(&b' ') {
            new_prot.pop();
        }
    }
    new_prot
}

fn s_get_germline_translation(
    annot: &CIgAnnotation,
    alnvec: &CAlnVec,
    aligned_query_string: &string,
    aligned_germline_string: &string,
    query_translation_string: &mut string,
    germline_translation_string: &mut string,
) -> Result<(), CException> {
    if annot.m_FrameInfo[0] >= 0 {
        let mut aligned_vdj_query = string::new();
        let seq_start = alnvec.get_seq_start(0)?;
        alnvec.get_seq_string(&mut aligned_vdj_query, 0, seq_start, alnvec.get_seq_stop(0)?)?;
        // the numbers of the original are unsigned here
        let query_trans_offset = ((seq_start + 3).wrapping_sub(annot.m_FrameInfo[0] as TSeqPos) % 3) as i32;
        let query_trans_start = if query_trans_offset > 0 { 3 - query_trans_offset } else { 0 };

        let gap_char = alnvec.get_gap_char(0)?;
        let gap_str = [gap_char];
        // make sure both query and germline are non-gaps.
        for i in (query_trans_start..aligned_vdj_query.len() as i32).step_by(3) {
            let query_aln_pos = alnvec.get_aln_pos_from_seq_pos(0, seq_start + i as TSeqPos, eRight, true)?;

            if query_aln_pos < aligned_germline_string.len() as i32
                && query_aln_pos < aligned_query_string.len() as i32
                && aligned_germline_string[query_aln_pos as usize] != gap_char
                && aligned_query_string[query_aln_pos as usize] != gap_char
            {
                let translate = |aligned: &string, translation: &mut string| -> Result<(), CException> {
                    let template = &aligned[query_aln_pos as usize..];
                    // remove internal gap
                    let final_template = NStr::replace(template, &gap_str, b"");
                    CSeqTranslator::translate_string(&final_template, translation, fIs5PrimePartial, None, None)?;
                    *translation = s_insert_gap(&final_template, template, translation, gap_char);
                    Ok(())
                };
                translate(aligned_query_string, query_translation_string)?;
                translate(aligned_germline_string, germline_translation_string)?;
                break;
            }
        }
    }
    Ok(())
}

/// The part of `s_SetAirrAlignmentInfo` that it has for each of the genes: the identity, the aligned sequences and
/// their translations
fn s_set_airr_gene_alignment(align: &CSeq_align, gene: &str, annot: &CIgAnnotation, scope: &CScope, airr_data: &mut BTreeMap<string, string>) -> Result<[string; 3], CException> {
    let mut identity = 0.;
    let mut query = string::new();
    let mut subject = string::new();
    let mut alnvec = CAlnVec::new(Cow::Borrowed(get_denseg(align)?), scope);
    alnvec.set_gap_char(b'-');
    alnvec.get_whole_aln_seq_string(0, &mut query)?;
    alnvec.get_whole_aln_seq_string(1, &mut subject)?;

    let length = query.len().min(subject.len());
    let num_ident = query.iter().zip(&subject).filter(|(q, s)| q == s).count();
    if length > 0 {
        identity = num_ident as f64 / length as f64;
    }
    let identity_str = snprintf_double(c"%.3f", identity * 100.);
    let mut sequence_aa = airr_data.remove(&STR!(gene, "_sequence_alignment_aa")).unwrap_or_default();
    let mut germline_aa = airr_data.remove(&STR!(gene, "_germline_alignment_aa")).unwrap_or_default();
    s_get_germline_translation(annot, &alnvec, &query, &subject, &mut sequence_aa, &mut germline_aa)?;
    airr_data.insert(STR!(gene, "_sequence_alignment_aa"), sequence_aa);
    airr_data.insert(STR!(gene, "_germline_alignment_aa"), germline_aa);
    Ok([identity_str, query, subject])
}

fn s_set_airr_alignment_info(
    align_v: Option<&CSeq_align>,
    align_d: Option<&CSeq_align>,
    align_j: Option<&CSeq_align>,
    align_c: Option<&CSeq_align>,
    annot: &CIgAnnotation,
    scope: &CScope,
    airr_data: &mut BTreeMap<string, string>,
) -> Result<(), CException> {
    const kMergeFlags: TMergeFlags = fMinGap | fQuerySeqMergeOnly | fRemoveLeadTrailGaps | fFillUnalignedRegions;

    let mut mix = CAlnMix::new(scope);

    let mut data: [[string; 3]; 3] = Default::default();
    for (i, (align, gene)) in [(align_v, "v"), (align_d, "d"), (align_j, "j")].into_iter().enumerate() {
        if let Some(align) = align {
            mix.add(get_denseg(align)?, fPreserveRows)?;
            data[i] = s_set_airr_gene_alignment(align, gene, annot, scope, airr_data)?;
        }
    }

    for (gene, [identity_str, query_alignment, germline_alignment]) in ["v", "d", "j"].into_iter().zip(data) {
        airr_data.insert(STR!(gene, "_identity"), identity_str);
        airr_data.insert(STR!(gene, "_sequence_alignment"), query_alignment);
        airr_data.insert(STR!(gene, "_germline_alignment"), germline_alignment);
    }

    // get whole alignment string
    // account for overlapping junction
    let mut whole_query_alignment = string::new();
    let mut whole_v_germline_alignment = string::new();

    mix.merge(kMergeFlags)?;
    let mut alnvec = CAlnVec::new(Cow::Borrowed(mix.get_denseg()?), scope);
    alnvec.set_gap_char(b'-');
    alnvec.get_whole_aln_seq_string(0, &mut whole_query_alignment)?;
    s_put(airr_data, "sequence_alignment", whole_query_alignment);

    alnvec.get_whole_aln_seq_string(1, &mut whole_v_germline_alignment)?;
    let mut germline_alignment = airr_data.remove(&b"germline_alignment"[..]).unwrap_or_default();
    germline_alignment.extend(NStr::truncate_spaces(&whole_v_germline_alignment));

    s_put(airr_data, "v_alignment_start", s_int(alnvec.get_seq_aln_start(1)? + 1));
    s_put(airr_data, "v_alignment_end", s_int(alnvec.get_seq_aln_stop(1)? + 1));

    // adds the gene in `row` to the germline sequence, which has the one in the row before
    let mut add_gene = |row: i32, gene: &str, airr_data: &mut BTreeMap<string, string>| -> Result<(), CException> {
        let mut whole_germline_alignment = string::new();
        alnvec.get_whole_aln_seq_string(row, &mut whole_germline_alignment)?;
        let (start, last_stop) = (alnvec.get_seq_aln_start(row)?, alnvec.get_seq_aln_stop(row - 1)?);
        if start > last_stop {
            for _ in last_stop + 1..start {
                germline_alignment.push(b'N');
            }
            germline_alignment.extend(NStr::truncate_spaces(&whole_germline_alignment));
        } else {
            // v-d, d-j or v-j overlap
            let start_pos = (whole_germline_alignment.len() as i32 - 1).min(last_stop - start + 1);
            let seq = NStr::truncate_spaces(&whole_germline_alignment);
            germline_alignment.extend(s_substr(seq, start_pos, -1)?);
        }
        airr_data.insert(STR!(gene, "_alignment_start"), s_int(start + 1));
        airr_data.insert(STR!(gene, "_alignment_end"), s_int(alnvec.get_seq_aln_stop(row)? + 1));
        Ok(())
    };
    if align_d.is_some() {
        add_gene(2, "d", airr_data)?;
        if align_j.is_some() {
            add_gene(3, "j", airr_data)?;
        }
    } else if align_j.is_some() {
        // light chain
        add_gene(2, "j", airr_data)?;
    }
    s_put(airr_data, "germline_alignment", germline_alignment);

    if let Some(align_c) = align_c {
        let [c_identity_str, c_query_alignment, c_germline_alignment] = s_set_airr_gene_alignment(align_c, "c", annot, scope, airr_data)?;
        s_put(airr_data, "c_identity", c_identity_str);
        s_put(airr_data, "c_sequence_alignment", c_query_alignment);
        s_put(airr_data, "c_germline_alignment", c_germline_alignment);

        let mut mix2 = CAlnMix::new(scope);
        mix2.add(get_denseg(deref(align_v)?)?, fPreserveRows)?;
        if let Some(align_j) = align_j {
            if let Some(align_d) = align_d {
                mix2.add(get_denseg(align_d)?, fPreserveRows)?;
            }
            mix2.add(get_denseg(align_j)?, fPreserveRows)?;
            mix2.add(get_denseg(align_c)?, fPreserveRows)?;
        }
        mix2.merge(kMergeFlags)?;
        let mut alnvec2 = CAlnVec::new(Cow::Borrowed(mix2.get_denseg()?), scope);
        alnvec2.set_gap_char(b'-');
        if align_j.is_some() {
            let row = if align_d.is_some() { 4 } else { 3 };
            s_put(airr_data, "c_alignment_start", s_int(alnvec2.get_seq_aln_start(row)? + 1));
            s_put(airr_data, "c_alignment_end", s_int(alnvec2.get_seq_aln_stop(row)? + 1));
        }
    }

    // query vdj part translation
    let get = |airr_data: &BTreeMap<string, string>, key: &str| airr_data.get(key.as_bytes()).cloned().unwrap_or_default();
    let mut sequence_alignment_aa = get(airr_data, "sequence_alignment_aa");
    let mut germline_alignment_aa = get(airr_data, "germline_alignment_aa");
    s_get_germline_translation(annot, &alnvec, &get(airr_data, "sequence_alignment"), &get(airr_data, "germline_alignment"), &mut sequence_alignment_aa, &mut germline_alignment_aa)?;
    s_put(airr_data, "sequence_alignment_aa", sequence_alignment_aa);
    s_put(airr_data, "germline_alignment_aa", germline_alignment_aa);
    Ok(())
}

/// What goes from one domain to the next in the translation of the domains
#[derive(Default)]
struct SNextTrans {
    addition: string,
    substract: bool,
}

fn set_cdr_fwr_seq(nuc_seq: &string, translated_seq: &mut string, is_first_domain: bool, region_start: i32, frame_start: i32, next_trans: &mut SNextTrans, extra_from_next_region: string) -> Result<(), CException> {
    let mut seq_for_translatioin = string::new();
    if is_first_domain {
        // +3 to avoid negative value but does not affect frame
        let coding_frame_offset = ((region_start % 3 + 3) - frame_start % 3) % 3;
        let start_pos = if coding_frame_offset > 0 { 3 - coding_frame_offset } else { 0 };

        if start_pos < nuc_seq.len() as i32 {
            seq_for_translatioin = nuc_seq[start_pos as usize..].to_vec();
        }
    } else {
        seq_for_translatioin = STR!(&next_trans.addition, nuc_seq);
        next_trans.addition.clear();
    }
    if next_trans.substract {
        seq_for_translatioin.drain(..seq_for_translatioin.len().min(1));
        next_trans.substract = false;
    }
    let next_trans_offset = seq_for_translatioin.len() % 3;
    if next_trans_offset == 2 {
        // take the first base of the next region
        seq_for_translatioin.extend(extra_from_next_region);
        next_trans.substract = true;
    } else if next_trans_offset == 1 {
        // move the last base to next region
        next_trans.addition = seq_for_translatioin.split_off(seq_for_translatioin.len() - next_trans_offset);
    }

    CSeqTranslator::translate_string(&seq_for_translatioin, translated_seq, fIs5PrimePartial, None, None)
}

impl CIgBlastTabularInfo {
    /// `format`: Output format - what fields to include in the output
    pub fn new(ostr: &CNcbiOstream, format: &[u8], delim: EFieldDelimiter) -> Result<Self, CException> {
        Ok(CIgBlastTabularInfo {
            m_Base: CBlastTabularInfo::new(ostr, format, delim, false)?,
            m_Query: string::new(),
            m_IsNucl: false,
            m_IsMinusStrand: false,
            m_FrameInfo: string::new(),
            m_VFrameShift: string::new(),
            m_ChainType: string::new(),
            m_MasterChainTypeToShow: string::new(),
            m_VGene: SIgGene::default(),
            m_DGene: SIgGene::default(),
            m_JGene: SIgGene::default(),
            m_CGene: SIgGene::default(),
            m_IgDomains: Vec::new(),
            m_OtherInfo: Default::default(),
            m_Cdr3Start: 0,
            m_Cdr3End: 0,
            m_Fwr4Start: 0,
            m_Fwr4End: 0,
            m_Fwr1Seq: string::new(),
            m_Fwr1SeqTrans: string::new(),
            m_Cdr1Seq: string::new(),
            m_Cdr1SeqTrans: string::new(),
            m_Fwr2Seq: string::new(),
            m_Fwr2SeqTrans: string::new(),
            m_Cdr2Seq: string::new(),
            m_Cdr2SeqTrans: string::new(),
            m_Fwr3Seq: string::new(),
            m_Fwr3SeqTrans: string::new(),
            m_Fwr4Seq: string::new(),
            m_Fwr4SeqTrans: string::new(),
            m_Cdr3Seq: string::new(),
            m_Cdr3SeqTrans: string::new(),
            m_AirrCdr3Seq: string::new(),
            m_AirrCdr3SeqTrans: string::new(),
            m_TopAlign_V: None,
            m_TopAlign_D: None,
            m_QueryVAlign: string::new(),
            m_VAlign: string::new(),
            m_QueryVAlignStart: 0,
            m_VAlignStart: 0,
            m_QueryVAlignEnd: 0,
            m_TopAlign_J: None,
            m_TopAlign_C: None,
            m_AirrData: BTreeMap::new(),
            m_QueryAlignSeqEnd: 0,
        })
    }

    /// Print the tabular output header, with the summary of the query
    pub fn print_ig_header(
        &self,
        ig_opts: &CIgBlastOptions,
        program_version: &[u8],
        bioseq: &CBioseq,
        dbname: &[u8],
        domain_sys: &[u8],
        rid: &[u8],
        iteration: Option<u32>,
        align_set: Option<&CSeq_align_set>,
        subj_bioseq: Option<&CBioseq>,
    ) -> Result<(), CException> {
        self.x_print_query_and_db_names(program_version, bioseq, dbname, rid, iteration, subj_bioseq)?;
        self.m_Ostream.write(STR!("# Domain classification requested: ", domain_sys, "\n"));
        // Print number of alignments found, but only if it has been set.
        if let Some(align_set) = align_set {
            self.print_master_align(ig_opts, "# ");
            self.m_Ostream.write("# Hit table (the first field indicates the chain type of the hit)\n");
            let num_hits = align_set.len();
            if num_hits != 0 {
                self.print_field_names(false);
            }
            self.m_Ostream.write(format!("# {num_hits} hits found\n"));
        } else {
            self.m_Ostream.write("# 0 hits found\n");
        }
        Ok(())
    }

    /// `annot` is only used if there are alignments.
    pub fn set_airr_format_data(&mut self, scope: &CScope, annot: Option<&CIgAnnotation>, query_handle: &CBioseq_Handle, align_result: Option<&CSeq_align_set>, ig_opts: &CIgBlastOptions) -> Result<(), CException> {
        const locus_name: [(&str, &str); 7] = [("VH", "IGH"), ("VK", "IGK"), ("VL", "IGL"), ("VB", "TRB"), ("VD", "TRD"), ("VA", "TRA"), ("VG", "TRG")];
        let mut index = 1;
        let mut found_v = false;
        let mut found_d = false;
        let mut found_j = false;
        let mut found_c = false;
        self.m_TopAlign_V = None;
        self.m_TopAlign_D = None;
        self.m_TopAlign_J = None;
        self.m_TopAlign_C = None;

        for iter in align_result.into_iter().flat_map(|r| r.iter()) {
            let chain_type = &deref(annot)?.m_ChainType[index][..];
            if chain_type == b"V" && !found_v {
                self.m_TopAlign_V = Some(iter.clone());
                found_v = true;
            }
            if chain_type == b"D" && !found_d {
                if iter.get_seq_strand(0)? == eNa_strand_minus {
                    let mut temp_align = CSeq_align::clone(iter);
                    temp_align.reverse()?;
                    self.m_TopAlign_D = Some(Arc::new(temp_align));
                } else {
                    self.m_TopAlign_D = Some(iter.clone());
                }
                found_d = true;
            }
            if chain_type == b"J" && !found_j {
                self.m_TopAlign_J = Some(iter.clone());
                found_j = true;
            }
            if chain_type == b"C" && !found_c {
                self.m_TopAlign_C = Some(iter.clone());
                found_c = true;
            }
            index += 1;
        }

        // `m_AirrData`, until the end of the function
        let mut data: BTreeMap<string, string> = ig_opts.m_AirrField.iter().map(|f| (f.clone(), string::new())).collect();

        if align_result.is_some_and(|r| !r.is_empty()) {
            let annot = deref(annot)?;
            let mut query_id = string::new();
            let wid = deref(find_best_choice(self.get_query_id(), |id| id.worst_rank_score()))?;
            wid.get_label(&mut query_id, eContent, 0);
            s_put(&mut data, "sequence_id", query_id);
            s_put(&mut data, "sequence", self.m_Query.clone());
            if annot.m_FrameInfo[0] >= 0 {
                let seq_data = s_substr(&self.m_Query, annot.m_FrameInfo[0], (self.m_Query.len() as i32).wrapping_sub(annot.m_FrameInfo[0]))?;
                let mut sequence_aa = string::new();
                CSeqTranslator::translate_string(&seq_data, &mut sequence_aa, fIs5PrimePartial, None, None)?;
                s_put(&mut data, "sequence_aa", sequence_aa);
            }
            if self.m_OtherInfo[4] == b"Yes" {
                s_put(&mut data, "productive", b"T".to_vec());
            } else if self.m_OtherInfo[4] == b"No" {
                s_put(&mut data, "productive", b"F".to_vec());
            }
            let locus = locus_name.iter().find(|l| l.0.as_bytes() == annot.m_ChainTypeToShow);
            s_put(&mut data, "locus", locus.map_or("", |l| l.1).into());

            if self.m_FrameInfo == b"IF" {
                s_put(&mut data, "vj_in_frame", b"T".to_vec());
            } else if self.m_FrameInfo == b"OF" {
                s_put(&mut data, "vj_in_frame", b"F".to_vec());
            } else if self.m_FrameInfo == b"IP" {
                s_put(&mut data, "vj_in_frame", b"T".to_vec());
            }

            if self.m_VFrameShift == b"Yes" {
                s_put(&mut data, "v_frameshift", b"T".to_vec());
            } else if self.m_VFrameShift == b"No" {
                s_put(&mut data, "v_frameshift", b"F".to_vec());
            }

            if self.m_OtherInfo[3] == b"Yes" {
                s_put(&mut data, "stop_codon", b"T".to_vec());
            } else if self.m_OtherInfo[3] == b"No" {
                s_put(&mut data, "stop_codon", b"F".to_vec());
            }

            s_put(&mut data, "rev_comp", if self.m_IsMinusStrand { "T" } else { "F" }.into());
            s_put(&mut data, "v_call", self.m_VGene.sid.clone());
            for (key, gene) in [("d_call", &self.m_DGene), ("j_call", &self.m_JGene), ("c_call", &self.m_CGene)] {
                if gene.sid != NA.as_bytes() {
                    s_put(&mut data, key, gene.sid.clone());
                }
            }

            if !self.m_AirrCdr3Seq.is_empty() {
                s_put(&mut data, "junction", self.m_AirrCdr3Seq.clone());
                s_put(&mut data, "junction_length", s_int(self.m_AirrCdr3Seq.len() as i32));
                s_put(&mut data, "junction_aa", self.m_AirrCdr3SeqTrans.clone());
                s_put(&mut data, "junction_aa_length", s_int(self.m_AirrCdr3SeqTrans.len() as i32));
            }
            for (key, seq) in [
                ("fwr1", &self.m_Fwr1Seq),
                ("fwr1_aa", &self.m_Fwr1SeqTrans),
                ("cdr1", &self.m_Cdr1Seq),
                ("cdr1_aa", &self.m_Cdr1SeqTrans),
                ("fwr2", &self.m_Fwr2Seq),
                ("fwr2_aa", &self.m_Fwr2SeqTrans),
                ("cdr2", &self.m_Cdr2Seq),
                ("cdr2_aa", &self.m_Cdr2SeqTrans),
                ("fwr3", &self.m_Fwr3Seq),
                ("fwr3_aa", &self.m_Fwr3SeqTrans),
                ("cdr3", &self.m_Cdr3Seq),
                ("cdr3_aa", &self.m_Cdr3SeqTrans),
                ("fwr4", &self.m_Fwr4Seq),
                ("fwr4_aa", &self.m_Fwr4SeqTrans),
            ] {
                s_put(&mut data, key, seq.clone());
            }

            s_put(&mut data, "complete_vdj", b"F".to_vec());
            // the scores of V, D and J are set to empty strings if there is no alignment
            for (gene, align) in [("v", &self.m_TopAlign_V), ("d", &self.m_TopAlign_D), ("j", &self.m_TopAlign_J), ("c", &self.m_TopAlign_C)] {
                if let Some(align) = align {
                    let score = align.get_named_score_real(b"bit_score").unwrap_or(0.);
                    let evalue = align.get_named_score_real(b"e_value").unwrap_or(0.);
                    data.insert(STR!(gene, "_score"), snprintf_double(c"%.3f", score));
                    data.insert(STR!(gene, "_support"), snprintf_double(c"%.3e", evalue));
                } else if gene != "c" {
                    data.insert(STR!(gene, "_score"), string::new());
                    data.insert(STR!(gene, "_support"), string::new());
                }
            }

            // the positions of an alignment, 1-based
            let set_range = |data: &mut BTreeMap<string, string>, align: &CSeq_align, row: i32, name: &str| -> Result<(), CException> {
                data.insert(STR!(name, "_start"), s_int(align.get_seq_start(row)? as i32 + 1));
                data.insert(STR!(name, "_end"), s_int(align.get_seq_stop(row)? as i32 + 1));
                Ok(())
            };
            // what is between two genes
            let set_junction = |data: &mut BTreeMap<string, string>, left: &CSeq_align, right: &CSeq_align, name: &str| -> Result<(), CException> {
                let mut np_len = 0;
                let mut np_seq = string::new();
                s_fill_junctional_info(left.get_seq_stop(0)? as i32, right.get_seq_start(0)? as i32, &mut np_len, &mut np_seq, &self.m_Query)?;
                data.insert(STR!(name, "_length"), s_int(np_len));
                data.insert(name.into(), np_seq);
                Ok(())
            };
            let query_length = query_handle.get_bioseq_length()? as i32;
            let mut cigar = string::new();
            if let Some(align_v) = &self.m_TopAlign_V {
                s_get_cigar_string(align_v, &mut cigar, query_length, scope)?;
                s_put(&mut data, "v_cigar", cigar.clone());
                set_range(&mut data, align_v, 0, "v_sequence")?;
                set_range(&mut data, align_v, 1, "v_germline")?;
                if let Some(align_d) = &self.m_TopAlign_D {
                    set_junction(&mut data, align_v, align_d, "np1")?;
                }
            }

            if let Some(align_d) = &self.m_TopAlign_D {
                s_get_cigar_string(align_d, &mut cigar, query_length, scope)?;
                set_range(&mut data, align_d, 0, "d_sequence")?;

                if align_d.get_seq_strand(1)? == eNa_strand_plus {
                    set_range(&mut data, align_d, 1, "d_germline")?;

                    // Compute d Frame info, only for plus strand case as in the condition in this block
                    // at this point V alignment is already flipped to have a positive query strand
                    deref(self.m_TopAlign_V.as_deref())?;

                    if annot.m_DframeStart > 0 && annot.m_FrameInfo[2] > 0 {
                        // frame is 0-based
                        let query_d_start = align_d.get_seq_start(0)? as i32;
                        // query and slave frame is the same; unsigned numbers
                        let query_d_frame_start = ((align_d.get_seq_start(1)? + 3).wrapping_sub(annot.m_DframeStart as TSeqPos) % 3) as i32;

                        if annot.m_FrameInfo[2] >= query_d_start {
                            let d_frame_used = ((annot.m_FrameInfo[2] - query_d_start) % 3 + query_d_frame_start) % 3;
                            s_put(&mut data, "d_frame", s_int(d_frame_used + 1));
                        }
                    }
                } else {
                    s_put(&mut data, "d_germline_start", s_int(align_d.get_seq_stop(1)? as i32 + 1));
                    s_put(&mut data, "d_germline_end", s_int(align_d.get_seq_start(1)? as i32 + 1));
                }

                s_put(&mut data, "d_cigar", cigar.clone());
            }

            if let Some(align_j) = &self.m_TopAlign_J {
                s_get_cigar_string(align_j, &mut cigar, query_length, scope)?;
                let query_J_stop = align_j.get_seq_stop(0)? as i32;
                s_put(&mut data, "j_cigar", cigar.clone());
                set_range(&mut data, align_j, 0, "j_sequence")?;
                set_range(&mut data, align_j, 1, "j_germline")?;
                let germline_j_bh = scope.get_bioseq_handle(align_j.get_seq_id(1)?)?;
                let j_length = deref(germline_j_bh.as_ref())?.get_bioseq_length()? as i32;
                let j_germline_end = align_j.get_seq_stop(1)? as i32 + 1;
                let last_J_codon_end = j_length - annot.m_JDomain[4].max(0);
                if data.get(&b"v_germline_start"[..]).is_some_and(|s| s == b"1")
                    && (j_germline_end >= last_J_codon_end || (j_germline_end >= last_J_codon_end - 1 && query_length > query_J_stop + 1))
                {
                    // -1 to allow J gene missing the last bp but the query must have at least one base past the query j end
                    s_put(&mut data, "complete_vdj", b"T".to_vec());
                }
                if let Some(align_d) = &self.m_TopAlign_D {
                    set_junction(&mut data, align_d, align_j, "np2")?;
                } else if let Some(align_v) = &self.m_TopAlign_V {
                    set_junction(&mut data, align_v, align_j, "np1")?;
                }

                if let Some(align_c) = &self.m_TopAlign_C {
                    s_get_cigar_string(align_c, &mut cigar, query_length, scope)?;
                    s_put(&mut data, "c_cigar", cigar.clone());
                    set_range(&mut data, align_c, 0, "c_sequence")?;
                    set_range(&mut data, align_c, 1, "c_germline")?;
                }
            }

            s_set_airr_alignment_info(self.m_TopAlign_V.as_deref(), self.m_TopAlign_D.as_deref(), self.m_TopAlign_J.as_deref(), self.m_TopAlign_C.as_deref(), annot, scope, &mut data)?;

            for domain in &self.m_IgDomains {
                for (name, key) in [("FR1", "fwr1"), ("CDR1", "cdr1"), ("FR2", "fwr2"), ("CDR2", "cdr2")] {
                    if domain.name.contains(name) {
                        data.insert(STR!(key, "_start"), s_int(domain.start + 1));
                        data.insert(STR!(key, "_end"), s_int(domain.end));
                    }
                }
                if domain.name.contains("FR3") && annot.m_DomainInfo[9] >= 0 {
                    s_put(&mut data, "fwr3_start", s_int(domain.start + 1));
                    s_put(&mut data, "fwr3_end", s_int(self.m_QueryAlignSeqEnd.min(annot.m_DomainInfo[9]) + 1));
                }
            }

            if self.m_Cdr3Start > 0 {
                s_put(&mut data, "cdr3_start", s_int(self.m_Cdr3Start + 1));
                if self.m_Cdr3End > 0 {
                    s_put(&mut data, "cdr3_end", s_int(self.m_Cdr3End + 1));
                }
            }
            if self.m_Fwr4Start > 0 {
                s_put(&mut data, "fwr4_start", s_int(self.m_Fwr4Start + 1));
                if self.m_Cdr3End > 0 {
                    s_put(&mut data, "fwr4_end", s_int(self.m_Fwr4End + 1));
                }
            }
        } else {
            self.set_query_id(Some(query_handle))?;
            let mut query_id = string::new();
            let wid = deref(find_best_choice(self.get_query_id(), |id| id.worst_rank_score()))?;
            wid.get_label(&mut query_id, eContent, 0);
            s_put(&mut data, "sequence_id", query_id);
            let mut query_seq = string::new();
            query_handle.get_seq_vector(eCoding_Iupac, eNa_strand_unknown)?.get_seq_data(0, query_handle.get_bioseq_length()?, &mut query_seq)?;
            let mut sequence_aa = string::new();
            CSeqTranslator::translate_string(&query_seq, &mut sequence_aa, fIs5PrimePartial, None, None)?;
            s_put(&mut data, "sequence", query_seq);
            s_put(&mut data, "sequence_aa", sequence_aa);
            s_put(&mut data, "rev_comp", b"F".to_vec());
        }
        self.m_AirrData = data;
        Ok(())
    }

    /// The original has more parameters, which it does not use.
    pub fn print_airr_rearrangement(&self, print_airr_format_header: bool, ig_opts: &CIgBlastOptions) {
        if print_airr_format_header {
            self.m_Ostream.write(STR!(NStr::join(&ig_opts.m_AirrField, &self.m_FieldDelimiter), "\n"));
        }
        let values: Vec<string> = ig_opts.m_AirrField.iter().map(|f| self.m_AirrData.get(f).cloned().unwrap_or_default()).collect();
        self.m_Ostream.write(STR!(NStr::join(&values, &self.m_FieldDelimiter), "\n"));
    }

    /// Set fields for master alignment
    pub fn set_master_fields(&mut self, align: &CSeq_align, scope: &CScope, chain_type: &string, master_chain_type_to_show: &string, matrix: Option<&CNcbiMatrix<i32>>) -> Result<bool, CException> {
        let hasSeq = self.x_is_field_requested(eQuerySeq);
        let hasQuerySeqId = self.x_is_field_requested(eQuerySeqId);
        let hasQueryStart = self.x_is_field_requested(eQueryStart);

        self.x_reset_ig_fields();

        if !hasSeq {
            self.x_add_field_to_show(eQuerySeq);
        }
        if !hasQuerySeqId {
            self.x_add_field_to_show(eQuerySeqId);
        }
        if !hasQueryStart {
            self.x_add_field_to_show(eQueryStart);
        }
        let retval = self.set_ig_fields(align, scope, chain_type, master_chain_type_to_show, matrix)?;
        if !hasSeq {
            self.x_delete_field_to_show(eQuerySeq);
        }
        if !hasQuerySeqId {
            self.x_delete_field_to_show(eQuerySeqId);
        }
        if !hasQueryStart {
            self.x_delete_field_to_show(eQueryStart);
        }
        Ok(retval)
    }

    /// Set fields for all other alignments
    pub fn set_ig_fields(&mut self, align: &CSeq_align, scope: &CScope, chain_type: &string, master_chain_type_to_show: &string, matrix: Option<&CNcbiMatrix<i32>>) -> Result<bool, CException> {
        self.m_ChainType = chain_type.clone();
        self.m_MasterChainTypeToShow = master_chain_type_to_show.clone();
        if self.m_ChainType == b"NA" {
            self.m_ChainType = NA.into();
        }
        self.m_Base.set_fields(align, scope, matrix)
    }

    /// method to set cdr3 and fwr4 annotation information
    pub fn set_ig_cdr3_fwr4_annotation(&mut self, annot: &CIgAnnotation) -> Result<(), CException> {
        self.m_Fwr4Start = annot.m_JDomain[2];
        self.m_Fwr4End = annot.m_JDomain[3];
        self.m_Cdr3Start = annot.m_JDomain[0];
        self.m_Cdr3End = annot.m_JDomain[1];

        self.m_Fwr4Seq.clear();
        self.m_Fwr4SeqTrans.clear();
        self.m_Cdr3Seq.clear();
        self.m_Cdr3SeqTrans.clear();
        self.m_AirrCdr3Seq.clear();
        self.m_AirrCdr3SeqTrans.clear();

        // translates in the frame of the V gene
        let translate = |seq: &string, coding_frame_offset: i32, trans: &mut string| -> Result<(), CException> {
            if seq.len() >= 3 {
                let seq_for_translatioin = &seq[if coding_frame_offset > 0 { 3 - coding_frame_offset as usize } else { 0 }..];
                CSeqTranslator::translate_string(seq_for_translatioin, trans, fIs5PrimePartial, None, None)?;
            }
            Ok(())
        };
        if self.m_Fwr4Start > 0 && self.m_Fwr4End > self.m_Fwr4Start {
            self.m_Fwr4Seq = s_substr(&self.m_Query, self.m_Fwr4Start, self.m_Fwr4End - self.m_Fwr4Start + 1)?;
            let coding_frame_offset = (self.m_Fwr4Start - annot.m_FrameInfo[0]) % 3;
            translate(&self.m_Fwr4Seq, coding_frame_offset, &mut self.m_Fwr4SeqTrans)?;
        }

        if self.m_Cdr3Start > 0 && self.m_Cdr3End > self.m_Cdr3Start {
            self.m_Cdr3Seq = s_substr(&self.m_Query, self.m_Cdr3Start, self.m_Cdr3End - self.m_Cdr3Start + 1)?;
            let coding_frame_offset = (self.m_Cdr3Start - annot.m_FrameInfo[0]) % 3;
            translate(&self.m_Cdr3Seq, coding_frame_offset, &mut self.m_Cdr3SeqTrans)?;
            let query_length = self.m_Query.len() as i32;
            let airrcdr3start = (self.m_Cdr3Start - 3).max(0);
            self.m_AirrCdr3Seq = s_substr(&self.m_Query, airrcdr3start, (self.m_Cdr3End - self.m_Cdr3Start + 7).min(query_length - airrcdr3start))?;
            translate(&self.m_AirrCdr3Seq, coding_frame_offset, &mut self.m_AirrCdr3SeqTrans)?;
        }
        Ok(())
    }

    /// One method to set all annotation information
    pub fn set_ig_annotation(&mut self, annot: &CIgAnnotation, ig_opts: &CIgBlastOptions, align_result: Option<&CSeq_align_set>, scope: &CScope) -> Result<(), CException> {
        self.m_QueryAlignSeqEnd = 0;
        self.m_QueryVAlign.clear();
        self.m_VAlign.clear();
        let index = 1; // it stays 1 in the original
        for (i, iter) in align_result.into_iter().flat_map(|r| r.iter()).enumerate() {
            if i == 0 {
                let align = iter;
                let query_bh = scope.get_bioseq_handle(align.get_seq_id(0)?)?;
                let query_bh = deref(query_bh.as_ref())?;
                let length = query_bh.get_bioseq_length()?;
                query_bh.get_seq_vector(eCoding_Iupac, eNa_strand_unknown)?.get_seq_data(0, length, &mut self.m_Query)?;
                self.set_query_id(Some(query_bh))?;
                let ds = get_denseg(align)?;
                let mut alnVec = CAlnVec::new(Cow::Borrowed(ds), scope);
                alnVec.set_gap_char(b'-');
                alnVec.get_whole_aln_seq_string(0, &mut self.m_QueryVAlign)?;
                alnVec.get_whole_aln_seq_string(1, &mut self.m_VAlign)?;
                self.m_QueryVAlignStart = alnVec.get_seq_start(0)? as i32 + 1;
                self.m_VAlignStart = alnVec.get_seq_start(1)? as i32 + 1;
                self.m_QueryVAlignEnd = alnVec.get_seq_stop(0)? as i32 + 1;
            }
            if matches!(&annot.m_ChainType[index][..], b"V" | b"D" | b"J") {
                self.m_QueryAlignSeqEnd = self.m_QueryAlignSeqEnd.max(iter.get_seq_stop(0)? as i32);
            }
        }

        let is_protein = ig_opts.m_IsProtein;
        self.set_seq_type(!is_protein);
        self.set_minus_strand(annot.m_MinusStrand);

        // Gene info coordinates are half inclusive
        self.m_VGene.set(&annot.m_TopGeneIds[0], annot.m_GeneInfo[0], annot.m_GeneInfo[1]);
        self.m_DGene.set(&annot.m_TopGeneIds[1], annot.m_GeneInfo[2], annot.m_GeneInfo[3]);
        self.m_JGene.set(&annot.m_TopGeneIds[2], annot.m_GeneInfo[4], annot.m_GeneInfo[5]);
        self.m_CGene.set(&annot.m_TopGeneIds[3], annot.m_GeneInfo[6], annot.m_GeneInfo[7]);

        // Compute v j Frame info
        if annot.m_FrameInfo[1] >= 0 && annot.m_FrameInfo[2] >= 0 {
            let off = annot.m_FrameInfo[1];
            let len = annot.m_FrameInfo[2] - off;

            if annot.m_FrameInfo[0] >= 0 {
                self.m_VFrameShift = if (annot.m_FrameInfo[1] - annot.m_FrameInfo[0]) % 3 == 0 { "No" } else { "Yes" }.into();
            }

            if len % 3 == 0 {
                let mut seq_trans = string::new();
                let seq_data = s_substr(&self.m_Query, off, len)?;
                CSeqTranslator::translate_string(&seq_data, &mut seq_trans, fIs5PrimePartial, None, None)?;
                self.set_frame(if seq_trans.contains(&b'*') { "IP" } else { "IF" });
            } else {
                self.set_frame("OF");
            }
        } else {
            self.set_frame(NA);
        }

        // stop codon anywhere between start of V and end of J
        // This checks for stop codon between start of top matched V and and end of top matched J only
        if annot.m_FrameInfo[0] >= 0 {
            let v_start = annot.m_FrameInfo[0];
            let v_j_length = annot.m_GeneInfo[5].max(annot.m_GeneInfo[3]).max(annot.m_GeneInfo[1]) - annot.m_FrameInfo[0];

            let seq_data = s_substr(&self.m_Query, v_start, v_j_length)?;
            let mut seq_trans = string::new();
            CSeqTranslator::translate_string(&seq_data, &mut seq_trans, fIs5PrimePartial, None, None)?;

            // index 3: stop codon, index 4: productive or not
            if !seq_trans.contains(&b'*') {
                self.m_OtherInfo[3] = b"No".to_vec();
                self.m_OtherInfo[4] = if self.m_FrameInfo == b"IF" || self.m_FrameInfo == b"IP" {
                    if self.m_VFrameShift == b"No" { "Yes" } else { "No" }
                } else if self.m_FrameInfo == b"OF" {
                    "No"
                } else {
                    NA
                }
                .into();
            } else {
                self.m_OtherInfo[3] = b"Yes".to_vec();
                self.m_OtherInfo[4] = b"No".to_vec();
            }
        } else {
            self.m_OtherInfo[3] = NA.into();
            self.m_OtherInfo[4] = NA.into();
        }

        // Domain info coordinates are inclusive (and always on positive strand)
        let kabat = ig_opts.m_DomainSystem == b"kabat";
        let (d, d_s) = (&annot.m_DomainInfo, &annot.m_DomainInfo_S);
        self.add_ig_domain(if kabat { "FR1" } else { "FR1-IMGT" }, d[0], d[1] + 1, d_s[0], d_s[1] + 1);
        self.add_ig_domain(if kabat { "CDR1" } else { "CDR1-IMGT" }, d[2], d[3] + 1, d_s[2], d_s[3] + 1);
        self.add_ig_domain(if kabat { "FR2" } else { "FR2-IMGT" }, d[4], d[5] + 1, d_s[4], d_s[5] + 1);
        self.add_ig_domain(if kabat { "CDR2" } else { "CDR2-IMGT" }, d[6], d[7] + 1, d_s[6], d_s[7] + 1);
        self.add_ig_domain(if kabat { "FR3" } else { "FR3-IMGT" }, d[8], d[9] + 1, d_s[8], d_s[9] + 1);
        self.add_ig_domain(if kabat { "CDR3 (V gene only)" } else { "CDR3-IMGT (germline)" }, d[10], d[11] + 1, -1, -1);

        self.m_Fwr1Seq.clear();
        self.m_Fwr1SeqTrans.clear();
        self.m_Cdr1Seq.clear();
        self.m_Cdr1SeqTrans.clear();
        self.m_Fwr2Seq.clear();
        self.m_Fwr2SeqTrans.clear();
        self.m_Cdr2Seq.clear();
        self.m_Cdr2SeqTrans.clear();
        self.m_Fwr3Seq.clear();
        self.m_Fwr3SeqTrans.clear();

        let mut next_trans = SNextTrans::default();
        let mut is_first_domain = true;

        for i in 0..self.m_IgDomains.len() {
            let domain = &self.m_IgDomains[i];
            for name in ["FR1", "CDR1", "FR2", "CDR2"] {
                if !domain.name.contains(name) {
                    continue;
                }
                let (seq, trans) = match name {
                    "FR1" => (&mut self.m_Fwr1Seq, &mut self.m_Fwr1SeqTrans),
                    "CDR1" => (&mut self.m_Cdr1Seq, &mut self.m_Cdr1SeqTrans),
                    "FR2" => (&mut self.m_Fwr2Seq, &mut self.m_Fwr2SeqTrans),
                    _ => (&mut self.m_Cdr2Seq, &mut self.m_Cdr2SeqTrans),
                };
                *seq = s_substr(&self.m_Query, domain.start, domain.end - domain.start)?;
                let extra_from_next_region = match self.m_IgDomains.get(i + 1) {
                    Some(next) => s_substr(&self.m_Query, next.start, 1)?,
                    None => string::new(),
                };
                set_cdr_fwr_seq(seq, trans, is_first_domain, domain.start, annot.m_FrameInfo[0], &mut next_trans, extra_from_next_region)?;
                is_first_domain = false;
            }
            if domain.name.contains("FR3") && annot.m_DomainInfo[9] >= 0 {
                // fwr3 is special since it may extends past end of v
                self.m_Fwr3Seq = s_substr(&self.m_Query, domain.start, self.m_QueryAlignSeqEnd.min(annot.m_DomainInfo[9]) - domain.start + 1)?;
                set_cdr_fwr_seq(&self.m_Fwr3Seq, &mut self.m_Fwr3SeqTrans, is_first_domain, domain.start, annot.m_FrameInfo[0], &mut next_trans, string::new())?;
            }
        }

        self.set_ig_cdr3_fwr4_annotation(annot)
    }

    /// Override the print method
    pub fn print_ig(&self) -> Result<(), CException> {
        self.m_Ostream.write(STR!(&self.m_ChainType, &self.m_FieldDelimiter));
        self.m_Base.print()
    }

    /// Set out-of-frame information
    pub fn set_frame(&mut self, frame: &str) {
        self.m_FrameInfo = frame.into();
    }

    /// Set strand information
    pub fn set_minus_strand(&mut self, minus: bool) {
        self.m_IsMinusStrand = minus;
    }

    /// Set sequence type
    pub fn set_seq_type(&mut self, isNucl: bool) {
        self.m_IsNucl = isNucl;
    }

    /// Set domain info
    pub fn add_ig_domain(&mut self, name: &'static str, start: i32, end: i32, s_start: i32, s_end: i32) {
        if start < 0 || end <= start {
            return;
        }
        let mut domain = SIgDomain { name, start, end, s_start, s_end, length: 0, num_match: 0, num_mismatch: 0, num_gap: 0 };
        self.x_compute_ig_domain(&mut domain);
        self.m_IgDomains.push(domain);
    }

    /// `GetIgInfo`: v, d, j, c, master_chain_to_show, cdr3_nuc, cdr3_aa, productive
    pub fn get_ig_info(&self) -> [&string; 8] {
        [
            &self.m_VGene.sid,
            &self.m_DGene.sid,
            &self.m_JGene.sid,
            &self.m_CGene.sid,
            &self.m_MasterChainTypeToShow,
            &self.m_Cdr3Seq,
            &self.m_Cdr3SeqTrans,
            &self.m_OtherInfo[4],
        ]
    }

    pub fn get_ig_domains(&self) -> &[SIgDomain] {
        &self.m_IgDomains
    }

    /// The chain types that can have a D gene
    fn x_has_d_gene(&self) -> bool {
        matches!(&self.m_ChainType[..], b"VH" | b"VD" | b"VB")
    }

    /// Print domain information
    pub fn print_master_align(&self, ig_opts: &CIgBlastOptions, header: &str) {
        let out = &self.m_Ostream;
        let delim = &self.m_FieldDelimiter;
        out.write("\n");
        if self.m_IsNucl {
            if self.m_IsMinusStrand {
                out.write(STR!(
                    header,
                    "Note that your query represents the minus strand ",
                    "of a V gene and has been converted to the plus strand. ",
                    "The sequence positions refer to the converted sequence. \n\n"
                ));
            }
            out.write(STR!(header, "V-(D)-J rearrangement summary for query sequence "));
            out.write("(Top V gene match, ");
            if self.x_has_d_gene() {
                out.write("Top D gene match, ");
            }
            out.write("Top J gene match, ");
            if ig_opts.m_Db[4].is_some() {
                out.write("Top C gene match, ");
            }
            out.write("Chain type, stop codon, ");
            out.write("V-J frame, Productive, Strand, V Frame shift).  ");
            out.write("Multiple equivalent top matches, if present, are separated by a comma.\n");
            out.write(STR!(&self.m_VGene.sid, delim));
            if self.x_has_d_gene() {
                out.write(STR!(&self.m_DGene.sid, delim));
            }
            out.write(STR!(&self.m_JGene.sid, delim));
            if ig_opts.m_Db[4].is_some() {
                out.write(STR!(&self.m_CGene.sid, delim));
            }
            out.write(STR!(&self.m_MasterChainTypeToShow, delim));
            out.write(STR!(&self.m_OtherInfo[3], delim));
            out.write(match &self.m_FrameInfo[..] {
                b"IF" | b"IP" => "In-frame",
                b"OF" => "Out-of-frame",
                _ => NA,
            });
            out.write(STR!(delim, &self.m_OtherInfo[4]));
            out.write(STR!(delim, if self.m_IsMinusStrand { "-" } else { "+" }));
            out.write(STR!(delim, &self.m_VFrameShift, "\n\n"));
            self.x_print_ig_genes(false, header);
        }

        let length: i32 = self.m_IgDomains.iter().map(|d| d.length).filter(|l| *l > 0).sum();
        if length == 0 {
            return;
        }

        out.write(STR!(header, "Alignment summary between query and top germline V gene hit "));
        out.write("(from, to, length, matches, mismatches, gaps, percent identity)\n");

        let mut num_match = 0;
        let mut num_mismatch = 0;
        let mut num_gap = 0;
        for domain in &self.m_IgDomains {
            self.x_print_ig_domain(domain);
            out.write("\n");
            if domain.length > 0 {
                num_match += domain.num_match;
                num_mismatch += domain.num_mismatch;
                num_gap += domain.num_gap;
            }
        }
        let fields = [b"Total".to_vec(), NA.into(), NA.into(), s_int(length), s_int(num_match), s_int(num_mismatch), s_int(num_gap), s_percent(num_match, length)];
        out.write(STR!(NStr::join(&fields, delim), "\n\n"));
    }

    /// Print Html style summary
    pub fn print_html_summary(&self, ig_opts: &CIgBlastOptions) {
        let out = &self.m_Ostream;
        if self.m_IsNucl {
            if self.m_IsMinusStrand {
                out.write("<br>Note that your query represents the minus strand ");
                out.write("of a V gene and has been converted to the plus strand. ");
                out.write("The sequence positions refer to the converted sequence.\n\n");
            }
            out.write("<br>V-(D)-J rearrangement summary for query sequence (multiple equivalent top matches, if present, are separated by a comma):\n");
            out.write("<table border=1>\n");
            out.write("<tr><td>Top V gene match</td>");
            if self.x_has_d_gene() {
                out.write("<td>Top D gene match</td>");
            }
            out.write("<td>Top J gene match</td>");
            if ig_opts.m_Db[4].is_some() {
                out.write("<td>Top C gene match</td>");
            }
            out.write("<td>Chain type</td><td>stop codon</td><td>V-J frame</td><td>Productive</td><td>Strand</td><td>V frame shift</td></tr>\n");

            out.write(STR!("<tr><td>", &self.m_VGene.sid));
            if self.x_has_d_gene() {
                out.write(STR!("</td><td>", &self.m_DGene.sid));
            }
            out.write(STR!("</td><td>", &self.m_JGene.sid));
            if ig_opts.m_Db[4].is_some() {
                out.write(STR!("</td><td>", &self.m_CGene.sid));
            }
            out.write(STR!("</td><td>", &self.m_MasterChainTypeToShow, "</td><td>"));
            let or_empty = |s: &string| if s != NA.as_bytes() { s.clone() } else { string::new() };
            out.write(STR!(or_empty(&self.m_OtherInfo[3]), "</td><td>"));
            out.write(match &self.m_FrameInfo[..] {
                b"IF" | b"IP" => "In-frame",
                b"OF" => "Out-of-frame",
                _ => "",
            });
            out.write(STR!("</td><td>", or_empty(&self.m_OtherInfo[4])));
            out.write(STR!("</td><td>", if self.m_IsMinusStrand { "-" } else { "+" }));
            out.write(STR!("</td><td>", &self.m_VFrameShift, "</td></tr></table>\n"));
            self.x_print_ig_genes(true, "");
        }

        let length: i32 = self.m_IgDomains.iter().map(|d| d.length).filter(|l| *l > 0).sum();
        if length == 0 {
            return;
        }

        out.write("<br>Alignment summary between query and top germline V gene hit:\n");
        out.write("<table border=1>");
        out.write("<tr><td> </td><td> from </td><td> to </td><td> length </td><td> matches </td><td> mismatches </td><td> gaps </td><td> identity(%) </td></tr>\n");

        let mut num_match = 0;
        let mut num_mismatch = 0;
        let mut num_gap = 0;
        for domain in &self.m_IgDomains {
            self.x_print_ig_domain_html(domain);
            if domain.length > 0 {
                num_match += domain.num_match;
                num_mismatch += domain.num_mismatch;
                num_gap += domain.num_gap;
            }
        }
        out.write(format!("<tr><td> Total </td><td> </td><td> </td><td> {length} </td><td> {num_match} </td><td> {num_mismatch} </td><td> {num_gap} </td><td> "));
        out.write(STR!(s_percent(num_match, length), " </td></tr>"));
        out.write("</table>\n");
    }

    fn x_reset_ig_fields(&mut self) {
        self.m_IgDomains.clear();
        self.m_FrameInfo = NA.into();
        self.m_VFrameShift = NA.into();
        self.m_ChainType = NA.into();
        self.m_IsMinusStrand = false;
        self.m_VGene.reset();
        self.m_DGene.reset();
        self.m_JGene.reset();
        self.m_CGene.reset();
        self.m_OtherInfo.fill(NA.into());
        self.m_Cdr3Start = -1;
        self.m_Cdr3End = -1;
        self.m_Fwr4Start = -1;
        self.m_Fwr4End = -1;
        self.m_Fwr1Seq.clear();
        self.m_Fwr1SeqTrans.clear();
        self.m_Cdr1Seq.clear();
        self.m_Cdr1SeqTrans.clear();
        self.m_Fwr2Seq.clear();
        self.m_Fwr2SeqTrans.clear();
        self.m_Cdr2Seq.clear();
        self.m_Cdr2SeqTrans.clear();
        self.m_Fwr3Seq.clear();
        self.m_Fwr3SeqTrans.clear();
        self.m_QueryAlignSeqEnd = 0;
        self.m_Cdr3Seq.clear();
        self.m_Cdr3SeqTrans.clear();
        self.m_Fwr4Seq.clear();
        self.m_Fwr4SeqTrans.clear();
    }

    fn x_print_partial_query(&self, mut start: i32, mut end: i32, isHtml: bool) {
        let out = &self.m_Ostream;
        let isOverlap = start > end;

        if start < 0 || end < 0 || start == end {
            out.write(if isHtml { "<td></td>" } else { NA });
            return;
        }

        if isHtml {
            out.write("<td>");
        }
        if isOverlap {
            std::mem::swap(&mut start, &mut end);
            out.write("(");
        }
        out.write(&self.m_Query[start as usize..end as usize]);
        if isOverlap {
            out.write(")");
        }
        if isHtml {
            out.write("</td>");
        }
    }

    fn x_print_ig_genes(&self, isHtml: bool, header: &str) {
        if self.m_VGene.start < 0 {
            return;
        }
        let out = &self.m_Ostream;
        let has_d_gene = self.x_has_d_gene();

        let a1;
        let mut a2 = 0;
        let mut a3 = 0;
        let a4;
        let b0 = self.m_VGene.start;
        let b1 = self.m_VGene.end;
        let mut b2 = self.m_DGene.start;
        let mut b3 = self.m_DGene.end;
        let mut b4 = self.m_JGene.start;
        let mut b5 = self.m_JGene.end;

        if b2 < 0 {
            b2 = b1;
            b3 = b1;
            if b3 > b4 && b4 > 0 && has_d_gene {
                b4 = b3;
            }
        }

        if b4 < 0 {
            b4 = b3;
            b5 = b3;
        }

        if has_d_gene {
            a1 = b1.min(b2);
            a2 = b1.max(b2);
            a3 = b3.min(b4);
            a4 = b3.max(b4);
        } else {
            a1 = b1.min(b4);
            a4 = b1.max(b4);
        }

        if isHtml {
            out.write("<br>V-(D)-J junction details based on top germline gene matches:\n");
            out.write("<table border=1>\n");
            out.write("<tr><td>V region end</td>");
            if has_d_gene {
                out.write("<td>V-D junction*</td><td>D region</td><td>D-J junction*</td>");
            } else {
                out.write("<td>V-J junction*</td>");
            }
            out.write("<td>J region start</td></tr>\n<tr>");
        } else {
            out.write(STR!(header, "V-(D)-J junction details based on top germline gene matches (V end, "));
            out.write(if has_d_gene { "V-D junction, D region, D-J junction, " } else { "V-J junction, " });
            out.write("J start).  Note that possible overlapping nucleotides at VDJ junction (i.e, nucleotides that could be assigned to either rearranging gene) are indicated in parentheses (i.e., (TACT)) but");
            out.write(" are not included under the V, D, or J gene itself\n");
        }

        let print = |start, end| {
            self.x_print_partial_query(start, end, isHtml);
            out.write(&self.m_FieldDelimiter);
        };
        print(b0.max(a1 - 5), a1);
        if has_d_gene {
            print(b1, b2);
            print(a2, a3);
            print(b3, b4);
        } else {
            print(b1, b4);
        }
        print(a4, b5.min(a4 + 5));

        if isHtml {
            out.write("</tr>\n</table>");

            out.write("*: Overlapping nucleotides may exist at V-D-J junction (i.e, nucleotides that could be assigned \nto either rearranging gene). ");
            out.write(" Such nucleotides are indicated inside a parenthesis (i.e., (TACAT))\n but are not included under the V, D or J gene itself.\n");
        }
        out.write("\n\n");

        // cdr3 sequence output
        if !self.m_Cdr3Seq.is_empty() {
            if isHtml {
                out.write("Sub-region sequence details:\n");
                out.write("<table border=1>\n");
                out.write("<tr><td> </td><td>Nucleotide sequence</td>");
                out.write("<td>Translation</td>");
                out.write("<td>Start</td>");
                out.write("<td>End</td>");
            } else {
                out.write(STR!(header, "Sub-region sequence details (nucleotide sequence, translation, start, end)\n"));
            }
            if isHtml {
                out.write("<tr><td>CDR3</td><td>");
            } else {
                out.write(STR!("CDR3", &self.m_FieldDelimiter));
            }
            let fields = [self.m_Cdr3Seq.clone(), self.m_Cdr3SeqTrans.clone(), s_int(self.m_Cdr3Start + 1), s_int(self.m_Cdr3End + 1)];
            for (i, field) in fields.iter().enumerate() {
                if isHtml && i != 0 {
                    out.write("</td><td>");
                }
                out.write(STR!(field, &self.m_FieldDelimiter));
            }
            if isHtml {
                out.write("</td></tr>\n</table>");
            }

            out.write("\n\n");
        }
    }

    fn x_compute_ig_domain(&self, domain: &mut SIgDomain) {
        let (query, subject) = (&self.m_QueryVAlign, &self.m_VAlign);
        // query and subject co-ordinate (translated)
        let mut q_pos = 0;
        let mut s_pos = 0;
        let mut i = 0; // i is the alignment co-ordinate
        // m_QueryStart and m_SubjectStart are 1-based
        if domain.start < self.m_QueryVAlignStart - 1 {
            domain.start = self.m_QueryVAlignStart - 1;
        }
        while (q_pos < domain.start - self.m_QueryVAlignStart + 1 || s_pos < domain.s_start - self.m_VAlignStart + 1) && i < query.len() {
            if query[i] != b'-' {
                q_pos += 1;
            }
            if subject[i] != b'-' {
                s_pos += 1;
            }
            i += 1;
        }
        while (q_pos < domain.end - self.m_QueryVAlignStart + 1 || s_pos < domain.s_end - self.m_VAlignStart + 1) && i < query.len() {
            if query[i] != b'-' {
                q_pos += 1;
                if query[i] == subject[i] {
                    s_pos += 1;
                    domain.num_match += 1;
                } else if self.m_SubjectSeq.get(i) != Some(&b'-') {
                    s_pos += 1;
                    domain.num_mismatch += 1;
                } else {
                    domain.num_gap += 1;
                }
            } else {
                s_pos += 1;
                domain.num_gap += 1;
            }
            domain.length += 1;
            i += 1;
        }
        if domain.end > self.m_QueryVAlignEnd {
            domain.end = self.m_QueryVAlignEnd;
        }
    }

    fn x_print_ig_domain(&self, domain: &SIgDomain) {
        let mut fields = vec![domain.name.into(), s_int(domain.start + 1), s_int(domain.end)];
        if domain.length > 0 {
            fields.extend([domain.length, domain.num_match, domain.num_mismatch, domain.num_gap].map(s_int));
            fields.push(s_percent(domain.num_match, domain.length));
        } else {
            fields.extend(vec![string::from(NA); 7]);
        }
        self.m_Ostream.write(NStr::join(&fields, &self.m_FieldDelimiter));
    }

    fn x_print_ig_domain_html(&self, domain: &SIgDomain) {
        let out = &self.m_Ostream;
        out.write(format!("<tr><td> {} </td><td> {} </td><td> {} </td>", domain.name, domain.start + 1, domain.end));
        if domain.length > 0 {
            out.write(format!("<td> {} </td><td> {} </td><td> {} </td><td> {} </td><td> ", domain.length, domain.num_match, domain.num_mismatch, domain.num_gap));
            out.write(STR!(s_percent(domain.num_match, domain.length), " </td></tr>\n"));
        } else {
            out.write("<td> </td><td> </td><td> </td><td> </td></tr>\n");
        }
    }
}
