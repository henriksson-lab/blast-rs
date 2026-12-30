//! objtools/format/sam_formatter: writes alignments in the SAM format.
//!
//! Left out: finding the query by its id, and ids that are changed to GIs, which BLAST doesn't use.
use super::cigar_formatter::*;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::string;
use crate::objects::*;
use crate::objmgr::bioseq_handle::EVectorCoding::eCoding_Iupac;
use crate::objmgr::scope::CScope;
use crate::objmgr::util::sequence::get_id_force_acc;

pub type TFlags = i32;

/// Program information for @PG tag
#[derive(Clone, Debug, Default)]
pub struct SProgramInfo {
    pub m_id: string,
    pub m_version: string,
    pub m_cmd_line: string,
    pub m_desc: string,
    pub m_name: string,
}

/// Sorting order of alignments
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum ESortOrder {
    eSO_Skip,
    eSO_Unsorted,
    eSO_QueryName,
    eSO_Coordinate,
    eSO_User,
}

/// Grouping of alignments
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum EGroupOrder {
    eGO_Skip,
    eGO_None,
    eGO_Query,
    eGO_Reference,
    eGO_User,
}
use EGroupOrder::*;
use ESortOrder::*;

type TLines = Vec<string>;

#[derive(Default)]
struct CSAM_Headers {
    m_data: Vec<(CSeq_id, string)>,
}

impl CSAM_Headers {
    fn add_sequence(&mut self, id: &CSeq_id, line: string) {
        if !self.m_data.iter().any(|it| it.0 == *id) {
            self.m_data.push((id.clone(), line));
        }
    }
}

struct CSAM_CIGAR_Formatter<'a> {
    m_flags: TFlags,
    m_scope: &'a CScope,
    m_head: &'a mut CSAM_Headers,
    m_rows: &'a mut TLines,
    m_num_dif: i32,
    /// Remember ref-seqs with known headers.
    m_known_ref_seqs: Vec<CSeq_id>,
}

const fRead_Default: u32 = 0x0000;
/// The query is mapped to the reverse strand
const fRead_Reverse: u32 = 0x0010;

fn get_int_score(score: &CScore) -> i32 {
    match score.value {
        CScore_C_Value::e_Int(i) => i,
        CScore_C_Value::e_Real(r) => r as i32,
        _ => 0,
    }
}

fn get_float_score(score: &CScore) -> f64 {
    match score.value {
        CScore_C_Value::e_Int(i) => i as f64,
        CScore_C_Value::e_Real(r) => r,
        _ => 0.,
    }
}

impl CSAM_CIGAR_Formatter<'_> {
    fn x_get_seq_id_string(&self, id: &CSeq_id) -> string {
        if self.m_flags & CSAM_Formatter::fSAM_PlainSeqIds != 0 { id.get_seq_id_string(true) } else { id.as_fasta_string() }
    }

    fn is_set(&self, flag: TFlags) -> bool {
        self.m_flags & flag != 0
    }
}

impl CCIGAR_Handler for CSAM_CIGAR_Formatter<'_> {
    fn start_row(&mut self) {
        self.m_num_dif = 0;
    }

    fn adjust_seq_id_type(&self, id: &mut CSeq_id) {
        if let Some(forced_id) = get_id_force_acc(id, self.m_scope) {
            *id = forced_id;
        }
    }

    fn add_segment(&mut self, cigar: &mut string, seg_type: u8, seg_len: TSeqPos) {
        if seg_type != b'M' {
            self.m_num_dif += seg_len as i32;
        }
        ccigar_formatter_add_segment(cigar, seg_type, seg_len);
    }

    fn add_row(&mut self, state: &CCIGAR_State, aln: &CSeq_align, cigar: &[u8]) -> Result<(), CException> {
        let ref_id_string = self.x_get_seq_id_string(&state.m_ref_id);
        let refseq = self.m_scope.get_bioseq_handle(&state.m_ref_id)?;
        let refseq_id = refseq.as_ref().and_then(|r| r.get_seq_id()).cloned();
        if !refseq_id.as_ref().is_some_and(|id| self.m_known_ref_seqs.contains(id)) {
            let length = deref(refseq.as_ref())?.get_bioseq_length()?;
            self.m_head.add_sequence(&state.m_ref_id, STR!("@SQ\tSN:", ref_id_string, "\tLN:", length.to_string()));
            self.m_known_ref_seqs.extend(refseq_id);
        }
        let id = self.x_get_seq_id_string(&state.m_target_id);

        let mut flags = fRead_Default;
        if state.m_target_sign != state.m_ref_sign {
            flags |= fRead_Reverse;
        }
        let reverse = flags & fRead_Reverse != 0;
        let (ref_rg, tgt_rg) = (&state.m_ref_range, &state.m_target_range);

        let mut clip_front = string::new();
        let mut clip_back = string::new();
        if tgt_rg.get_from() > 0 {
            let clip = STR!(tgt_rg.get_from().to_string(), "H");
            if reverse {
                clip_back = clip;
            } else {
                clip_front = clip;
            }
        }
        // Get the target sequence
        let mut seq_data: string = b"*".to_vec();
        if let Some(h) = self.m_scope.get_bioseq_handle(&state.m_target_id)? {
            let length = h.get_bioseq_length()?;
            let (from, to_open) = (tgt_rg.get_from() as TSeqPos, tgt_rg.get_to_open() as TSeqPos);
            if to_open < length {
                let clip = STR!((length - to_open).to_string(), "H");
                if reverse {
                    clip_front = clip;
                } else {
                    clip_back = clip;
                }
            }
            if self.is_set(CSAM_Formatter::fSAM_SeqData) {
                if reverse {
                    let vect = h.get_seq_vector(eCoding_Iupac, eNa_strand_minus)?;
                    vect.get_seq_data(length.wrapping_sub(to_open), length.wrapping_sub(from), &mut seq_data)?;
                } else {
                    let vect = h.get_seq_vector(eCoding_Iupac, eNa_strand_plus)?;
                    vect.get_seq_data(from, to_open, &mut seq_data)?;
                }
            }
        } else if self.is_set(CSAM_Formatter::fSAM_SeqData) {
            seq_data = vec![b'N'; tgt_rg.get_length() as usize];
        }

        // Add tags
        let mut as_ = string::new(); // alignment score, int
        let mut ev = string::new(); // expectation value, float
        let mut pi = string::new(); // percentage identity, float
        let mut bs = string::new(); // bit-score, int?
        for score in aln.score.iter().flatten() {
            let Some(CObject_id::e_Str(id)) = &score.id else { continue };
            match &id[..] {
                b"score" if self.is_set(CSAM_Formatter::fSAM_AlignmentScore) && as_.is_empty() => {
                    as_ = STR!("\tAS:i:", get_int_score(score).to_string());
                }
                b"e_value" if self.is_set(CSAM_Formatter::fSAM_ExpectationValue) && ev.is_empty() => {
                    ev = STR!("\tEV:f:", NStr::double_to_string(get_float_score(score)));
                }
                b"bit_score" if self.is_set(CSAM_Formatter::fSAM_BitScore) && bs.is_empty() => {
                    bs = STR!("\tBS:f:", NStr::double_to_string(get_float_score(score)));
                }
                b"num_ident" if self.is_set(CSAM_Formatter::fSAM_PercentageIdentity) && pi.is_empty() => {
                    let len = aln.get_align_length(false)? as i32;
                    let ni = get_int_score(score);
                    let mut percent = 100.0;
                    if ni != len {
                        percent = f64::min(99.99, 100.0 * (ni as f64) / (len as f64));
                    }
                    pi = STR!("\tPI:f:", format!("{percent:.2}"));
                }
                _ => {}
            }
        }
        let mut nm = string::new();
        if self.is_set(CSAM_Formatter::fSAM_NumNucDiff) {
            nm = STR!("\tNM:i:", self.m_num_dif.to_string());
        }
        self.m_rows.push(STR!(
            id, "\t", // query name
            flags.to_string(), "\t", // flags
            ref_id_string, "\t", // reference sequence name
            (ref_rg.get_from() + 1).to_string(), "\t", // position, 1-based
            "255\t", // Phred qual. ???
            clip_front, cigar, clip_back, "\t", // CIGAR
            "*\t", // mate reference seq-id ???
            "0\t", // position of the mate, 1-based ???
            "0\t", // inferred insertion size ???
            seq_data, "\t", "*", // quality ???
            as_, ev, nm, pi, bs // tags
        ));
        Ok(())
    }
}

/// Generates SAM output. The lines are collected, and written when the formatter is dropped or flushed.
pub struct CSAM_Formatter {
    m_out: CNcbiOstream,
    m_scope: CScope,
    m_flags: TFlags,
    m_program_info: SProgramInfo,
    m_so: ESortOrder,
    m_so_value: string,
    m_go: EGroupOrder,
    m_go_value: string,
    m_header: CSAM_Headers,
    m_body: TLines,
}

impl CSAM_Formatter {
    /// Include score, tag "AS:i"
    pub const fSAM_AlignmentScore: TFlags = 1 << 0;
    /// Include e-value, tag "EV:f"
    pub const fSAM_ExpectationValue: TFlags = 1 << 1;
    /// Include number of nucleotide differences, tag "NM:i"
    pub const fSAM_NumNucDiff: TFlags = 1 << 2;
    /// Include % identity, tag "PI:f"
    pub const fSAM_PercentageIdentity: TFlags = 1 << 3;
    /// Include bit-score, tag "BS:f"
    pub const fSAM_BitScore: TFlags = 1 << 4;
    /// Remove db-tag from ids, use only accession.version
    pub const fSAM_PlainSeqIds: TFlags = 1 << 5;
    /// Include sequence data
    pub const fSAM_SeqData: TFlags = 1 << 6;
    pub const fSAM_Default: TFlags =
        Self::fSAM_AlignmentScore | Self::fSAM_ExpectationValue | Self::fSAM_NumNucDiff | Self::fSAM_PercentageIdentity | Self::fSAM_BitScore;

    pub fn new(out: &CNcbiOstream, scope: &CScope, flags: TFlags) -> Self {
        CSAM_Formatter {
            m_out: out.clone(),
            m_scope: scope.clone(),
            m_flags: flags,
            m_program_info: SProgramInfo::default(),
            m_so: eSO_Skip,
            m_so_value: string::new(),
            m_go: eGO_Query,
            m_go_value: string::new(),
            m_header: CSAM_Headers::default(),
            m_body: TLines::new(),
        }
    }

    pub fn set_flag(&mut self, flag: TFlags) {
        self.m_flags |= flag;
    }

    pub fn set_program(&mut self, pg: &SProgramInfo) {
        self.m_program_info = pg.clone();
    }

    pub fn set_sort_order(&mut self, so: ESortOrder, so_value: string) {
        self.m_so = so;
        self.m_so_value = so_value;
    }

    pub fn set_group_order(&mut self, go: EGroupOrder, go_value: string) {
        self.m_go = go;
        self.m_go_value = go_value;
    }

    /// `Print(const CSeq_align_set&, TDim query_row)`
    pub fn print(&mut self, aln_set: &CSeq_align_set, query_row: i32) -> Result<(), CException> {
        let disc = CSeq_align { type_: CSeq_align::eType_disc, segs: CSeq_align_C_Segs::e_Disc(aln_set.clone()), ..Default::default() };
        let handler = CSAM_CIGAR_Formatter {
            m_flags: self.m_flags,
            m_scope: &self.m_scope,
            m_head: &mut self.m_header,
            m_rows: &mut self.m_body,
            m_num_dif: 0,
            m_known_ref_seqs: Vec::new(),
        };
        CCIGAR_Formatter::new(&disc, handler).format_by_target_row(query_row)
    }

    fn x_print_so_tag(&self) {
        match self.m_so {
            eSO_Unsorted => self.m_out.write("\tSO:unsorted"),
            eSO_QueryName => self.m_out.write("\tSO:queryname"),
            eSO_Coordinate => self.m_out.write("\tSO:coordinate"),
            eSO_User if !self.m_so_value.is_empty() => self.m_out.write(STR!("\tSO:", self.m_so_value)),
            _ => {}
        }
    }

    fn x_print_go_tag(&self) {
        match self.m_go {
            eGO_None => self.m_out.write("\tGO:none"),
            eGO_Query => self.m_out.write("\tGO:query"),
            eGO_Reference => self.m_out.write("\tGO:reference"),
            eGO_User if !self.m_go_value.is_empty() => self.m_out.write(STR!("\tGO:", self.m_go_value)),
            _ => {}
        }
    }

    pub fn flush(&mut self) {
        let have_data = !self.m_header.m_data.is_empty() || !self.m_body.is_empty();
        let out = &self.m_out;
        if have_data {
            out.write("@HD\tVN:1.2");
            self.x_print_so_tag();
            self.x_print_go_tag();
            out.write("\n");
        }
        for (_, line) in &self.m_header.m_data {
            out.write(line);
            out.write("\n");
        }
        let info = &self.m_program_info;
        if have_data && !info.m_id.is_empty() {
            out.write(STR!("@PG\tID:", info.m_id));
            for (tag, value) in [("\tVN:", &info.m_version), ("\tCL:", &info.m_cmd_line), ("\tDS:", &info.m_desc), ("\tPN:", &info.m_name)] {
                if !value.is_empty() {
                    out.write(STR!(tag, value));
                }
            }
            out.write("\n");
        }
        for line in &self.m_body {
            out.write(line);
            out.write("\n");
        }
        self.m_header.m_data.clear();
        self.m_body.clear();
    }
}

impl Drop for CSAM_Formatter {
    fn drop(&mut self) {
        self.flush();
    }
}
