//! objtools/align_format/showalign: the alignments, one below the other or anchored to the query.
//!
//! Left out are what the BLAST programs never ask for: templates of web pages and links to other databases
//! (`eLinkout`, `eSequenceRetrieval`, `eShowSortControls`, `eShowBl2seqLink`, `eHyperLink…`), features of the subject
//! (`eDynamicFeature`, `eShowCdsFeature`, `eShowGeneFeature`), coloured mismatches, `DisplayPairwiseSeqalign` and the two
//! `PrepareBlastUngappedSeqalignEx`. What IgBLAST adds (domains, translation of local sequences, columns with
//! statistics and labels) is here, but not its links in web pages (`eHyperLinkSlaveSeqid`, `eShowInfoOnMouseOverSeqid`,
//! `SetResultPositionIndex`). The current alignment is given to the functions that read `m_AV`.
use std::sync::Arc;
use super::align_format_util::*;
use super::format_flags::kDfltLineLength;
use crate::NCBI_THROW;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::util::math::matrix::CNcbiMatrix;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbireg::CNcbiRegistry;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::string;
use crate::html::htmlhelper::html_encode;
use crate::objects::seq::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::seq_id::*;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::scope::CScope;
use crate::objmgr::util::create_defline::generate_defline;
use crate::objmgr::util::seq_loc_util::{get_start, get_stop, get_strand};
use crate::objmgr::util::sequence::CSeqTranslator;
use crate::objtools::alnmgr::alnmap::*;
use crate::objtools::alnmgr::alnmix::*;
use crate::objtools::alnmgr::alnvec::*;
use crate::util::range::CRange;
use std::borrow::Cow;
use std::cell::Cell;
use std::collections::BTreeMap;
use std::ffi::CStr;

/// The matrix used by default for calculating positives
pub const BLAST_DEFAULT_MATRIX: &CStr = c"BLOSUM62";

const k_IdentityChar: u8 = b'.';
const k_NumFrame: usize = 6;
const k_FrameConversion: [&str; k_NumFrame] = ["+1", "+2", "+3", "-1", "-2", "-3"];
const color: [&str; 3] = ["#000000", "#808080", "#FF0000"];
/// Margins (in number of characters) between the columns
const k_IdStartMargin: usize = 2;
const k_SeqStopMargin: usize = 2;
const k_StartSequenceMargin: usize = 2;
const k_AlignStatsMargin: usize = 2;
const k_SequencePropertyLabelMargin: usize = 2;
const k_DefaultMaskSeqLocTempl: &str = "<font color=\"<@color@>\"><@alndata@></font>";
const k_MaxDeflinesToShow: i32 = 8;
const k_MinDeflinesToShow: i32 = 3;
const kLengthString: &str = "Length=";
const kQuery: &str = "Query";
const kSubject: &str = "Sbjct";

/// `AlignType`: blast alignment type
#[derive(Clone, Copy, PartialEq)]
pub enum AlignType {
    /// Default
    eNotSet = 0,
    eNuc = 1,
    eProt = 2,
}

/// `MiddleLineStyle`
#[derive(Clone, Copy, PartialEq)]
pub enum MiddleLineStyle {
    /// show character as identity between query and hit
    eChar,
    /// show bar as identity between query and hit
    eBar,
}

/// `SeqLocCharOption`: character display option indicated by m_Seqloc
#[derive(Clone, Copy, PartialEq)]
pub enum SeqLocCharOption {
    /// use X to replace sequence character
    eX,
    /// use n to replace sequence character
    eN,
    /// use lower case of the original sequence letter
    eLowerCase,
}

/// `SeqLocColorOption`: colors for seqloc display
#[derive(Clone, Copy, PartialEq)]
pub enum SeqLocColorOption {
    /// Default
    eBlack,
    eGrey,
    eRed,
}

/// `TranslatedFrameForLocalSeq`
#[derive(Clone, Copy, PartialEq)]
pub enum TranslatedFrameForLocalSeq {
    eFirst = 0,
    eSecond,
    eThird,
}

/// structure for feature display info
pub struct FeatureInfo {
    /// must be seqloc int
    pub seqloc: CSeq_loc,
    /// Character for feature
    pub feature_char: u8,
    /// ID for feature
    pub feature_id: string,
}

/// structure for showing domains on the master sequence
pub struct DomainInfo {
    /// seqloc int only. use seq coodindate
    pub seqloc: CSeq_interval,
    /// domain string to show
    pub domain_name: string,
    /// used only when master has gaps at domain junctions
    pub subject_seqloc: CSeq_interval,
    pub is_subject_start_valid: bool,
    pub is_subject_stop_valid: bool,
}

/// store alnvec and score info
struct SAlnInfo {
    score: i32,
    bits: f64,
    evalue: f64,
    use_this_seqid: Vec<string>,
    comp_adj_method: i32,
    sum_n: i32,
    id_label: string,
    r#match: i32,
    positive: i32,
    gap: i32,
    identity: i32,
}

/// store insert information
#[derive(Clone)]
struct SInsertInformation {
    /// Insert start seqalign position
    aln_start: i32,
    /// Insert start sequence position
    seq_start: i32,
    /// insert length
    insert_len: i32,
}

/// store feature information
struct SAlnFeatureInfo {
    feature_id: string,
    feature_string: string,
    aln_range: TSignedRange,
}

/// store seqloc info
struct SAlnSeqlocInfo<'m> {
    seqloc: &'m CSeqLocInfo,
    aln_range: TSignedRange,
}

/// Store alnRowData
struct SAlnRowInfo<'m> {
    sequence: Vec<string>,
    seqStarts: Vec<TSeqPosList>,
    seqStops: Vec<TSeqPosList>,
    insertStart: Vec<TSeqPosList>,
    insertAlnStart: Vec<TSeqPosList>,
    insertLength: Vec<TSeqPosList>,
    seqidArray: Vec<string>,
    middleLine: string,
    rowRng: Vec<TSignedRange>,
    frame: Vec<i32>,
    bioseqFeature: Vec<Vec<SAlnFeatureInfo>>,
    masked_regions: Vec<Vec<SAlnSeqlocInfo<'m>>>,
    maxIdLen: usize,
    maxStartLen: usize,
    rowNum: i32,
    currPrintSegment: i32,
    currActualLineLen: i32,
    currRange: TSignedRange,
    align_stats: Vec<string>,
    max_align_stats_len: usize,
    seq_property_label: Vec<string>,
    max_seq_property_label: usize,
    show_align_stats: bool,
    show_seq_property_label: bool,
}

impl SAlnRowInfo<'_> {
    /// The width of the columns with statistics and labels, with their margins
    fn extra_columns(&self) -> usize {
        let mut width = 0;
        if self.show_align_stats {
            width += self.max_align_stats_len + k_AlignStatsMargin;
        }
        if self.show_seq_property_label {
            width += self.max_seq_property_label + k_SequencePropertyLabelMargin;
        }
        width
    }
}

/// Structure that contains data for creating subject sequence links
struct SAlnLinksParams {
    /// subject sequnce range
    subjRange: CRange<TSeqPos>,
    /// opposite starnds indicator
    flip: bool,
}

/// store alignment display parameters
struct SAlnDispParams {
    /// gi used in defline
    gi: TGi,
    /// seqID used in defline
    seqID: CSeq_id,
    /// sequence label
    label: string,
    /// entrz, mapview etc id url
    id_url: string,
    /// sequnce title
    title: string,
}

/// This class displays the sequence alignment.
pub struct CDisplaySeqalign<'a> {
    /// reference to seqalign set
    m_SeqalignSetRef: &'a CSeq_align_set,
    /// display character option for list of seqloc
    m_Seqloc: Option<&'a TMaskedQueryRegions>,
    /// external feature such as phiblast
    m_QueryFeature: Option<&'a [FeatureInfo]>,
    m_Scope: CScope,
    /// Masked regions of the subjects
    m_SubjectMasks: BTreeMap<CSeq_id_Handle, TMaskedQueryRegions>,
    /// matrix used to compute the midline
    m_Matrix: CNcbiMatrix<i32>,
    /// Display options
    m_AlignOption: i32,
    m_AlignType: AlignType,
    /// number of alignment to display
    m_NumAlignToShow: i32,
    m_SeqLocChar: SeqLocCharOption,
    m_SeqLocColor: SeqLocColorOption,
    /// number of sequence character per line
    m_LineLen: usize,
    m_IsDbNa: bool,
    m_DbName: string,
    m_Rid: string,
    m_QueryNumber: i32,
    m_MidLineStyle: MiddleLineStyle,
    m_MasterGeneticCode: i32,
    m_SlaveGeneticCode: i32,
    m_UseLongSeqIds: bool,
    m_cur_align: Cell<i32>,
    m_AlnLinksParams: BTreeMap<string, SAlnLinksParams>,
    /// domains to show on the master, for IgBLAST
    m_DomainInfo: Option<&'a [DomainInfo]>,
    /// labels of the rows, the first is that of the master
    m_SeqPropertyLabel: Option<&'a [string]>,
    m_TranslatedFrameForLocalSeq: TranslatedFrameForLocalSeq,
}

/// `<< " "`, `number` times: `CAlignFormatUtil::AddSpace` to a string
fn s_add_space(out: &mut string, number: usize) {
    if number as isize > 0 {
        out.resize(out.len() + number, b' ');
    }
}

fn s_put(out: &mut string, value: impl std::fmt::Display) {
    out.extend(value.to_string().into_bytes());
}

fn s_signed(frame: i32) -> String {
    format!("{}{frame}", if frame > 0 { "+" } else { "" })
}

/// `str.substr(start, len)`
fn s_substr(str: &[u8], start: i32, len: i32) -> &[u8] {
    let start = start as usize;
    &str[start..str.len().min(start.saturating_add(len as usize))]
}

/// output identity info
#[allow(clippy::too_many_arguments)]
fn s_display_identity_info(out: &CNcbiOstream, aln_stop: i32, identity: i32, positive: i32, r#match: i32, gap: i32, master_strand: i32, slave_strand: i32, master_frame: i32, slave_frame: i32, aln_is_prot: bool) {
    let length = aln_stop + 1;
    out.write(format!(" Identities = {}/{length} ({identity}%)", r#match));
    if aln_is_prot {
        let positives = positive + r#match;
        out.write(format!(", Positives = {positives}/{length} ({}%)", CAlignFormatUtil::get_percent_match(positives, length)));
    }
    out.write(format!(", Gaps = {gap}/{length} ({}%)\n", CAlignFormatUtil::get_percent_match(gap, length)));
    if !aln_is_prot {
        let name = |strand: i32| if strand == 1 { "Plus" } else { "Minus" };
        out.write(format!(" Strand={}/{}\n", name(master_strand), name(slave_strand)));
    }
    if master_frame != 0 && slave_frame != 0 {
        out.write(format!(" Frame = {}/{}\n", s_signed(master_frame), s_signed(slave_frame)));
    } else if master_frame != 0 {
        out.write(format!(" Frame = {}\n", s_signed(master_frame)));
    } else if slave_frame != 0 {
        out.write(format!(" Frame = {}\n", s_signed(slave_frame)));
    }
    out.write("\n");
}

/// wrap line
fn s_wrap_output_line(out: &mut string, str: &[u8]) {
    let line_len = 60;
    let mut do_wrap = false;
    if str.len() > line_len {
        for (i, &c) in str.iter().enumerate() {
            if i > 0 && i % line_len == 0 {
                do_wrap = true;
            }
            out.push(c);
            if do_wrap && matches!(c, b' ' | b'\t'..=b'\r') {
                out.push(b'\n');
                do_wrap = false;
            }
        }
    } else {
        out.extend(str);
    }
}

fn s_process_styled_content(seq: &[u8], curr_index: usize, start_styled_output: bool, stop_styled_output: bool, tmpl: &[u8], styled_seq_str: &mut string, out: &mut string) -> bool {
    let mut is_styled = false;
    if start_styled_output || (!styled_seq_str.is_empty() && !stop_styled_output) {
        styled_seq_str.push(seq[curr_index]);
        is_styled = true;
    }
    if !styled_seq_str.is_empty() && (stop_styled_output || curr_index == seq.len() - 1) {
        out.extend(CAlignFormatUtil::map_template(tmpl, "alndata", &styled_seq_str));
        styled_seq_str.clear();
    }
    is_styled
}

/// return the frame for a given strand
/// Note that start is zero bases. It returns frame +/-(1-3). 0 indicates error
fn s_get_frame(start: i32, strand: ENa_strand, id: &CSeq_id, sp: &CScope) -> Result<i32, CException> {
    Ok(if strand == eNa_strand_plus {
        (start % 3) + 1
    } else if strand == eNa_strand_minus {
        let handle = sp.get_bioseq_handle(id)?;
        -((deref(handle.as_ref())?.get_bioseq_length()? as i32 - start - 1) % 3 + 1)
    } else {
        0
    })
}

/// return the frame for master seq in stdseg
fn s_get_stdseg_master_frame(ss: &CStd_seg, scope: &CScope) -> Result<i32, CException> {
    let slc = deref(ss.loc.first())?;
    let id = deref(ss.ids.as_ref().and_then(|ids| ids.first()))?;
    if get_strand(slc, None)? == eNa_strand_plus {
        s_get_frame(get_start(slc, Some(scope), eExtreme_Positional)? as i32, eNa_strand_plus, id, scope)
    } else {
        s_get_frame(get_stop(slc, Some(scope), eExtreme_Positional)? as i32, eNa_strand_minus, id, scope)
    }
}

/// output feature line
fn s_output_feature(feat_line: &[u8], start: i32, len: i32, out: &mut string, is_html: bool) {
    if feat_line.len() as i32 > start {
        let actual_feat = s_substr(feat_line, start, len);
        if is_html {
            out.extend(html_encode(actual_feat));
        } else {
            out.extend(actual_feat);
        }
    }
}

/// To add a "|" at the position of an insert. Returns the number of characters added
fn x_add_bar(seq: &mut string, insert_alnpos: i32, aln_start: i32) -> i32 {
    let end = seq.len() as i32 - 1;
    let bar_pos = insert_alnpos - aln_start + 1;
    if bar_pos - end > 1 {
        s_add_space(seq, (bar_pos - end - 1) as usize);
        seq.push(b'|');
    } else if bar_pos - end == 1 {
        seq.push(b'|');
    }
    (bar_pos - end).max(0)
}

/// Add new insert seq to the current insert seq and return the end position of the latest insert
fn s_adjust_insert(cur_insert: &mut string, new_insert: &[u8], insert_alnpos: i32, aln_start: i32) -> i32 {
    let cur_insert_size = cur_insert.len() as i32;
    // plus2 because insert is put after the position
    let insert_left_space = insert_alnpos - aln_start - cur_insert_size + 2;
    if cur_insert_size > 0 {
        debug_assert!(insert_left_space >= 2);
    }
    let new_insert_size = new_insert.len() as i32;
    if insert_left_space - new_insert_size >= 1 {
        // can insert with the end position right below the bar
        s_add_space(cur_insert, (insert_left_space - new_insert_size) as usize);
    } else if cur_insert_size > 0 {
        // Need to insert beyond the insert postion; can not insert right below the bar
        cur_insert.push(b' ');
    }
    cur_insert.extend(new_insert);
    // assuming aln_start is 0-based
    aln_start + cur_insert.len() as i32 - 1
}

/// `line[index] = c`. An insert right after the last column is written to the place of the final 0 by the original.
fn s_set_char(line: &mut string, index: i32, c: u8) {
    if let Some(place) = line.get_mut(index as usize) {
        *place = c;
    }
}

/// align translation to 2nd base
fn s_get_final_translated_string(first_encoding_base: i32, align_length: i32, translation: &[u8], sequence: &[u8], gap_char: u8) -> string {
    let mut feat = vec![b' '; align_length as usize];
    let mut num_base = 0;
    let mut j = 0;
    let mut i = first_encoding_base;
    while i < feat.len() as i32 && j < translation.len() {
        if sequence[i as usize] != gap_char {
            num_base += 1;
            // aa residue to 2nd nuc position
            if num_base % 3 == 2 {
                feat[i as usize] = translation[j];
                j += 1;
            }
        }
        i += 1;
    }
    feat
}

/// this is a special function to calculate pert_identity between master and a given row for multiple alignment.
/// Excluding leading and trailing gaps. Returns the numbers of matches and of columns.
fn s_calculate_identity(sequence_standard: &[u8], sequence: &[u8], gap_char: u8) -> (i32, i32) {
    let mut r#match = 0;
    let mut align_length = 0;
    let start = sequence.iter().position(|&c| c != gap_char).unwrap_or(0);
    let last = sequence.len() as i32 - 1;
    let end = (1..=last).rev().find(|&i| sequence[i as usize] != gap_char).unwrap_or(last);
    let mut i = start;
    while i as i32 <= end && i < sequence.len() && i < sequence_standard.len() {
        if sequence[i] == gap_char && sequence_standard[i] == gap_char {
            // skip
        } else {
            if sequence_standard[i] == sequence[i] {
                r#match += 1;
            }
            align_length += 1;
        }
        i += 1;
    }
    (r#match, align_length)
}

fn s_make_domain_string(aln_from: i32, aln_to: i32, domain_name: &[u8], final_domain: &mut string) {
    let mut domain_string = vec![b' '; (aln_to - aln_from + 1) as usize];
    let size = domain_string.len();
    if size > 2 {
        domain_string.fill(b'-');
        domain_string[0] = b'<';
        domain_string[size - 1] = b'>';
        // put the domain name in the middle of the string
        let midpoint = size as i32 / 2;
        let first_possible_pos = 1;
        let actual_first_pos = first_possible_pos.max(midpoint - domain_name.len() as i32 / 2) as usize;
        for (i, &c) in (actual_first_pos..size - 1).zip(domain_name) {
            domain_string[i] = c;
        }
    }
    for (i, &c) in domain_string.iter().enumerate() {
        // a domain that begins outside of the alignment has -1 here
        s_set_char(final_domain, i as i32 + aln_from, c);
    }
}

impl<'a> CDisplaySeqalign<'a> {
    // `DisplayOption`: options for display
    /// Html output. Default text.
    pub const eHtml: i32 = 1 << 0;
    /// Merge alignment
    pub const eMergeAlign: i32 = 1 << 3;
    /// Show line that indicates identity between query and hit
    pub const eShowMiddleLine: i32 = 1 << 4;
    pub const eShowGi: i32 = 1 << 6;
    /// Show dot as identity to master
    pub const eShowIdentity: i32 = 1 << 7;
    /// Show defline and score info for blast pairwise alignment
    pub const eShowBlastInfo: i32 = 1 << 8;
    /// Show seqid as "Query" and "Sbjct" respectively for pairwise alignment
    pub const eShowBlastStyleId: i32 = 1 << 9;
    /// Clicking url link will open a new window
    pub const eNewTargetWindow: i32 = 1 << 10;
    /// Query anchored, for multialignment only, default not anchored
    pub const eMasterAnchored: i32 = 1 << 13;
    /// nuecleotide to nucleotide alignment as translated
    pub const eTranslateNucToNucAlignment: i32 = 1 << 15;
    /// Don't show defline when eShowBlastInfo is set
    pub const eShowNoDeflineInfo: i32 = 1 << 18;
    /// if set end gaps will be shown as '-'
    pub const eShowEndGaps: i32 = 1 << 26;
    /// Show lines than contain only gaps
    pub const eShowGapOnlyLines: i32 = 1 << 27;
    /// For RMBLASTN. This disables the bit score and evalue
    pub const eShowRawScoreOnly: i32 = 1 << 28;
    /// Show translation of local sequences, for IgBLAST
    pub const eShowTranslationForLocalSeq: i32 = 1 << 29;
    /// Show the identity of each row, only for multi-align view
    pub const eShowAlignStatsForMultiAlignView: i32 = 1 << 30;
    /// Property label (such as chain type for igblast) only for multi-align view
    pub const eShowSequencePropertyLabel: i32 = 1 << 31;

    pub fn new(seqalign: &'a CSeq_align_set, scope: &CScope, mask_seqloc: Option<&'a TMaskedQueryRegions>, external_feature: Option<&'a [FeatureInfo]>, matrix_name: Option<&CStr>) -> Self {
        let mut mtx = CAlignFormatUtil::get_ascii_protein_matrix(Some(matrix_name.unwrap_or(BLAST_DEFAULT_MATRIX)));
        if mtx.get_data().is_empty() {
            mtx = CAlignFormatUtil::get_ascii_protein_matrix(Some(BLAST_DEFAULT_MATRIX));
        }
        CDisplaySeqalign {
            m_SeqalignSetRef: seqalign,
            m_Seqloc: mask_seqloc,
            m_QueryFeature: external_feature,
            m_Scope: scope.clone(),
            m_SubjectMasks: BTreeMap::new(),
            m_Matrix: mtx,
            m_AlignOption: 0,
            m_AlignType: AlignType::eNotSet,
            m_NumAlignToShow: 1000000,
            m_SeqLocChar: SeqLocCharOption::eX,
            m_SeqLocColor: SeqLocColorOption::eBlack,
            m_LineLen: kDfltLineLength as usize,
            m_IsDbNa: true,
            m_DbName: string::new(),
            m_Rid: b"0".to_vec(),
            m_QueryNumber: 0,
            m_MidLineStyle: MiddleLineStyle::eBar,
            m_MasterGeneticCode: 1,
            m_SlaveGeneticCode: 1,
            m_UseLongSeqIds: false,
            m_cur_align: Cell::new(0),
            m_AlnLinksParams: BTreeMap::new(),
            m_DomainInfo: None,
            m_SeqPropertyLabel: None,
            m_TranslatedFrameForLocalSeq: TranslatedFrameForLocalSeq::eFirst,
        }
    }

    /// Set functions. `option` is made of the DisplayOption constants
    pub fn set_align_option(&mut self, option: i32) {
        self.m_AlignOption = option;
    }

    /// character style for seqloc display such as masked region
    pub fn set_seq_loc_char(&mut self, option: SeqLocCharOption) {
        self.m_SeqLocChar = option;
    }

    /// color for seqloc display such as masked region
    pub fn set_seq_loc_color(&mut self, option: SeqLocColorOption) {
        self.m_SeqLocColor = option;
    }

    /// number of bases or amino acids per line
    pub fn set_line_len(&mut self, len: usize) {
        self.m_LineLen = len;
    }

    /// Display top num seqalign
    pub fn set_num_align_to_show(&mut self, num: i32) {
        self.m_NumAlignToShow = num;
    }

    pub fn set_middle_line_style(&mut self, option: MiddleLineStyle) {
        self.m_MidLineStyle = option;
    }

    pub fn set_master_genetic_code(&mut self, code: i32) {
        self.m_MasterGeneticCode = code;
    }

    pub fn set_slave_genetic_code(&mut self, code: i32) {
        self.m_SlaveGeneticCode = code;
    }

    /// Needed only if you want to display positives and strand
    pub fn set_align_type(&mut self, r#type: AlignType) {
        self.m_AlignType = r#type;
    }

    /// set blast database name
    pub fn set_db_name(&mut self, name: string) {
        self.m_DbName = name;
    }

    /// database type. used for links to entrez
    pub fn set_db_type(&mut self, is_na: bool) {
        self.m_IsDbNa = is_na;
    }

    /// Set masked regions for subjects
    pub fn set_subject_masks(&mut self, masks: &[TMaskedQueryRegions]) {
        for sequence_masks in masks {
            let id = sequence_masks[0].get_seq_id();
            self.m_SubjectMasks.insert(CSeq_id_Handle::get_handle(id), sequence_masks.clone());
        }
    }

    /// set domain info
    pub fn set_master_domain(&mut self, domain: &'a [DomainInfo]) {
        self.m_DomainInfo = Some(domain);
    }

    /// set sequence property label
    pub fn set_sequence_property_label(&mut self, label: &'a [string]) {
        self.m_SeqPropertyLabel = Some(label);
    }

    pub fn set_translated_frame_for_local_seq(&mut self, frame: TranslatedFrameForLocalSeq) {
        self.m_TranslatedFrameForLocalSeq = frame;
    }

    /// Use long sequence ids (with accession type and db_source)
    pub fn use_long_sequence_ids(&mut self) {
        self.m_UseLongSeqIds = true;
    }

    fn opt(&self, flag: i32) -> bool {
        self.m_AlignOption & flag != 0
    }

    fn is_prot(&self) -> bool {
        self.m_AlignType == AlignType::eProt
    }

    /// `CanGetType() && GetType() == eType_global` of the first alignment
    fn is_global(&self) -> bool {
        self.m_SeqalignSetRef[0].type_ == CSeq_align::eType_global
    }

    /// Display features of the row, such as a phiblast pattern
    fn x_print_features(&self, aln_ro_info: &SAlnRowInfo, row: usize, out: &mut string) {
        let feature = &aln_ro_info.bioseqFeature[row];
        let alignment_range = aln_ro_info.currRange;
        let aln_start = aln_ro_info.currPrintSegment;
        let line_length = aln_ro_info.currActualLineLen;
        let start_length = aln_ro_info.maxStartLen;
        let id_length = aln_ro_info.maxIdLen + aln_ro_info.extra_columns();

        for iter in feature {
            // print feature for this row
            if alignment_range.intersecting_with(&iter.aln_range) {
                out.extend(&iter.feature_id);
                s_add_space(out, (id_length + k_IdStartMargin + start_length + k_StartSequenceMargin).wrapping_sub(iter.feature_id.len()));
                s_output_feature(&iter.feature_string, aln_start, line_length, out, self.opt(Self::eHtml));
                out.push(b'\n');
            }
        }
    }

    fn x_init_seq_url(&self, av: &CAlnVec, gi_to_use: TGi, accession: string, taxid: TTaxId, ids: &[CSeq_id]) -> SSeqURLInfo {
        let id_string = av.get_seq_id(1).get_seq_id_string(false);
        let params = self.m_AlnLinksParams.get(&id_string);
        SSeqURLInfo {
            is_db_na: self.m_IsDbNa,
            database: self.m_DbName.clone(),
            rid: self.m_Rid.clone(),
            query_number: self.m_QueryNumber,
            gi: if gi_to_use == ZERO_GI { find_gi(ids) } else { gi_to_use },
            accession,
            blast_rank: self.m_cur_align.get(),
            is_align_link: true,
            new_win: self.opt(Self::eNewTargetWindow),
            seq_range: params.map_or(CRange::new(0, 0), |p| CRange::new(p.subjRange.get_from() + 1, p.subjRange.get_to() + 1)),
            flip: params.is_some_and(|p| p.flip),
            taxid,
            ..Default::default()
        }
    }

    fn x_prepare_row_data(&self, av: &mut CAlnVec) -> Result<SAlnRowInfo<'_>, CException> {
        let row_num = av.get_num_rows() as usize;
        if self.opt(Self::eMasterAnchored) {
            av.set_anchor(0)?;
        }
        av.set_gap_char(b'-');
        if self.opt(Self::eShowEndGaps) {
            av.set_end_char(b'-');
        } else {
            av.set_end_char(b' ');
        }
        let av = &*av;
        let lists = || vec![TSeqPosList::new(); row_num];
        let aln_stop = av.get_aln_stop() as i32;
        let merge = self.opt(Self::eMergeAlign);
        let mut info = SAlnRowInfo {
            sequence: vec![string::new(); row_num],
            seqStarts: lists(),
            seqStops: lists(),
            insertStart: lists(),
            insertAlnStart: lists(),
            insertLength: lists(),
            seqidArray: Vec::with_capacity(row_num),
            middleLine: string::new(),
            rowRng: Vec::with_capacity(row_num),
            frame: Vec::with_capacity(row_num),
            // Add external query feature info such as phi blast pattern
            bioseqFeature: self.x_get_query_feature_list(av, row_num, aln_stop)?,
            // conver to aln coordinates for mask seqloc
            masked_regions: Vec::with_capacity(row_num),
            maxIdLen: 0,
            maxStartLen: 0,
            rowNum: row_num as i32,
            currPrintSegment: 0,
            currActualLineLen: 0,
            currRange: TSignedRange::default(),
            align_stats: vec![string::new(); row_num - 1],
            max_align_stats_len: 0,
            seq_property_label: vec![string::new(); row_num - 1],
            max_seq_property_label: 0,
            show_align_stats: false,
            show_seq_property_label: false,
        };
        self.x_get_domain_info(av, aln_stop, &mut info.bioseqFeature)?;
        for row in 0..row_num {
            let masks = if row == 0 {
                self.m_Seqloc
            } else {
                self.m_SubjectMasks.get(&CSeq_id_Handle::get_handle(av.get_seq_id(row as i32)))
            };
            info.masked_regions.push(self.x_fill_loc_list(av, masks)?);
        }

        // prepare data for each row
        for i in 0..row_num {
            let row = i as i32;
            info.rowRng.push(av.get_seq_aln_range(row)?);
            info.frame.push(if av.get_width(row) == 3 {
                let plus = av.is_positive_strand(row);
                let start = if plus { av.get_seq_start(row)? } else { av.get_seq_stop(row)? };
                s_get_frame(start as i32, if plus { eNa_strand_plus } else { eNa_strand_minus }, av.get_seq_id(row), &self.m_Scope)?
            } else {
                0
            });
            // make sequence
            av.get_whole_aln_seq_string_ex(
                row,
                &mut info.sequence[i],
                Some(SInserts { insert_aln_starts: &mut info.insertAlnStart[i], insert_starts: &mut info.insertStart[i], insert_lens: &mut info.insertLength[i] }),
                Some(SScreenCoords { scrn_width: self.m_LineLen as u32, scrn_lefts: &mut info.seqStarts[i], scrn_rights: &mut info.seqStops[i] }),
            )?;
            if row > 0 && self.opt(Self::eShowAlignStatsForMultiAlignView) && merge && av.get_width(row) != 3 {
                let (r#match, align_length) = s_calculate_identity(&info.sequence[0], &info.sequence[i], av.get_gap_char(row)?);
                info.align_stats[i - 1] = if align_length > 0 {
                    let percent_ident = r#match as f64 / align_length as f64 * 100.0;
                    format!("{percent_ident:.1}% ({match}/{align_length})").into_bytes()
                } else {
                    // something is wrong
                    b"0".to_vec()
                };
                info.max_align_stats_len = info.max_align_stats_len.max(info.align_stats[i - 1].len());
            }
            // seq property label
            if row > 0 && self.opt(Self::eShowSequencePropertyLabel) && merge && av.get_width(row) != 3 {
                // skip the first one which is for query
                info.seq_property_label[i - 1] = deref(self.m_SeqPropertyLabel)?.get(i).cloned().unwrap_or_default();
                info.max_seq_property_label = info.max_seq_property_label.max(info.seq_property_label[i - 1].len());
            }
            if row == 1 && self.opt(Self::eShowTranslationForLocalSeq) && av.get_width(row) != 3 && !self.is_prot() {
                self.x_add_translation_for_local_seq(av, &mut info.bioseqFeature, &info.sequence)?;
            }
            // make id
            let id = self.x_fill_seqid(av, row)?;
            info.maxIdLen = id.len().max(info.maxIdLen);
            info.seqidArray.push(id);
            let max_cood = av.get_seq_start(row)?.max(av.get_seq_stop(row)?);
            info.maxStartLen = max_cood.to_string().len().max(info.maxStartLen);
        }
        for iter in info.bioseqFeature.iter().flatten() {
            info.maxIdLen = iter.feature_id.len().max(info.maxIdLen);
        }
        Ok(info)
    }

    fn x_display_row_data(&self, av: &CAlnVec, aln_ro_info: &mut SAlnRowInfo, out: &CNcbiOstream) -> Result<(), CException> {
        let aln_stop = av.get_aln_stop() as i32;
        let mut prev_stop = vec![0; aln_ro_info.rowNum as usize];
        // only for untranslated alignment
        let untranslated_merge = self.opt(Self::eMergeAlign) && av.get_width(0) != 3 && av.get_width(1) != 3;
        aln_ro_info.show_align_stats = self.opt(Self::eShowAlignStatsForMultiAlignView) && untranslated_merge;
        aln_ro_info.show_seq_property_label = self.opt(Self::eShowSequencePropertyLabel) && untranslated_merge;
        // output rows
        let mut j = 0;
        while j <= aln_stop {
            // output according to aln coordinates
            out.write(self.x_display_row_data_set(av, aln_ro_info, j, &mut prev_stop)?);
            j += self.m_LineLen as i32;
        }
        Ok(())
    }

    fn x_display_row_data_set(&self, av: &CAlnVec, aln_ro_info: &mut SAlnRowInfo, aln_start: i32, prev_stop: &mut [i32]) -> Result<string, CException> {
        let left = av.get_aln_stop() as usize - aln_start as usize + 1;
        let row_num = aln_ro_info.rowNum as usize;
        let mut out = string::new();
        let actual_line_len = left.min(self.m_LineLen) as i32;
        let cur_range = TSignedRange::new(aln_start, aln_start + actual_line_len - 1);
        aln_ro_info.currPrintSegment = aln_start;
        aln_ro_info.currActualLineLen = actual_line_len;
        aln_ro_info.currRange = cur_range;
        // here is each row
        for row in 0..row_num {
            let mut has_sequence = true;
            if !self.opt(Self::eShowGapOnlyLines) {
                has_sequence = cur_range.intersecting_with(&aln_ro_info.rowRng[row]);
            }
            // only output rows that have sequence
            if has_sequence {
                let end = *deref(aln_ro_info.seqStops[row].front())? as i32 + 1;
                if row > 0 && self.opt(Self::eShowIdentity) {
                    let (master, others) = aln_ro_info.sequence.split_at_mut(1);
                    let sequence = &mut others[row - 1];
                    let line_end = (aln_start + actual_line_len) as usize;
                    for index in aln_start as usize..line_end.min(sequence.len()) {
                        if sequence[index] == master[0][index] && sequence[index].is_ascii_alphabetic() {
                            sequence[index] = k_IdentityChar;
                        }
                    }
                }
                // feature for query
                if row == 0 {
                    self.x_print_features(aln_ro_info, row, &mut out);
                }
                // x_DisplaySequenceIDForQueryAnchored, x_DisplaySequenceIDForPairwise
                if aln_ro_info.show_seq_property_label {
                    let label = if row > 0 { &aln_ro_info.seq_property_label[row - 1][..] } else { b"" };
                    out.extend(label);
                    s_add_space(&mut out, aln_ro_info.max_seq_property_label - label.len() + k_SequencePropertyLabelMargin);
                }
                if aln_ro_info.show_align_stats {
                    let stats = if row > 0 { &aln_ro_info.align_stats[row - 1][..] } else { b"" };
                    out.extend(stats);
                    s_add_space(&mut out, aln_ro_info.max_align_stats_len - stats.len() + k_AlignStatsMargin);
                }
                out.extend(&aln_ro_info.seqidArray[row]);
                self.x_display_sequence_line(av, aln_ro_info, row, prev_stop[row], &mut out)?;
                // display inserts for anchored type
                if self.opt(Self::eMasterAnchored) {
                    self.x_display_inserts_for_query_anchored(av, aln_ro_info, row, &mut out)?;
                }
                // display subject sequence feature
                if row > 0 {
                    self.x_print_features(aln_ro_info, row, &mut out);
                }
                // display middle line
                if row == 0 && self.opt(Self::eShowMiddleLine) && !self.opt(Self::eMergeAlign) {
                    self.x_display_midd_line(aln_ro_info, row, &mut out);
                }
                prev_stop[row] = end;
            }
            aln_ro_info.seqStarts[row].pop_front();
            aln_ro_info.seqStops[row].pop_front();
        } // end of displaying rows
        out.push(b'\n');
        Ok(out)
    }

    fn x_display_sequence_line(&self, av: &CAlnVec, aln_ro_info: &SAlnRowInfo, row: usize, prev_stop: i32, out: &mut string) -> Result<(), CException> {
        let start = *deref(aln_ro_info.seqStarts[row].front())? as i32 + 1; // +1 for 1 based
        let end = *deref(aln_ro_info.seqStops[row].front())? as i32 + 1;
        let j = aln_ro_info.currPrintSegment;
        s_add_space(out, aln_ro_info.maxIdLen - aln_ro_info.seqidArray[row].len() + k_IdStartMargin);
        // not to display start and stop number for empty row
        let start_len = if (j > 0 && end == prev_stop) || (j == 0 && start == 1 && end == 1) {
            0
        } else {
            let start = start.to_string();
            out.extend(start.as_bytes());
            start.len()
        };
        s_add_space(out, aln_ro_info.maxStartLen.wrapping_sub(start_len).wrapping_add(k_StartSequenceMargin));
        self.x_output_seq(
            &aln_ro_info.sequence[row],
            Some(av.get_seq_id(row as i32)),
            j,
            aln_ro_info.currActualLineLen,
            aln_ro_info.frame[row],
            &aln_ro_info.masked_regions[row],
            out,
        );
        s_add_space(out, k_SeqStopMargin);
        // not to display stop number for empty row in the middle
        if !(j > 0 && end == prev_stop) && !(j == 0 && start == 1 && end == 1) {
            s_put(out, end);
        }
        out.push(b'\n');
        Ok(())
    }

    fn x_display_inserts_for_query_anchored(&self, av: &CAlnVec, aln_ro_info: &mut SAlnRowInfo, row: usize, out: &mut string) -> Result<(), CException> {
        let mut inserts = Vec::new();
        let j = aln_ro_info.currPrintSegment;
        let cur_range = aln_ro_info.currRange;
        let insert_list = Self::x_get_inserts(
            &mut aln_ro_info.insertAlnStart[row],
            &mut aln_ro_info.insertStart[row],
            &mut aln_ro_info.insertLength[row],
            j + self.m_LineLen as i32,
        )?;
        let insert_pos_string = self.x_fill_inserts(av, row as i32, &cur_range, j, &mut inserts, &insert_list)?;
        let base_margin = aln_ro_info.maxIdLen + k_IdStartMargin + aln_ro_info.maxStartLen + k_StartSequenceMargin + aln_ro_info.extra_columns();
        for (i, iter) in inserts.iter().enumerate() {
            if i == 0 {
                s_add_space(out, base_margin);
                out.extend(&insert_pos_string);
                out.push(b'\n');
            }
            s_add_space(out, base_margin);
            out.extend(iter);
            out.push(b'\n');
        }
        Ok(())
    }

    fn x_display_midd_line(&self, aln_ro_info: &SAlnRowInfo, row: usize, out: &mut string) {
        s_add_space(out, aln_ro_info.maxIdLen + k_IdStartMargin + aln_ro_info.maxStartLen + k_StartSequenceMargin);
        self.x_output_seq(&aln_ro_info.middleLine, None, aln_ro_info.currPrintSegment, aln_ro_info.currActualLineLen, 0, &aln_ro_info.masked_regions[row], out);
        out.push(b'\n');
    }

    fn x_prepare_identity_info(&self, av: &CAlnVec, aln_vec_info: &mut SAlnInfo, row_info: &mut SAlnRowInfo) -> Result<(), CException> {
        let aln_stop = av.get_aln_stop() as i32;
        aln_vec_info.gap = 0;
        aln_vec_info.identity = 0;
        (aln_vec_info.r#match, aln_vec_info.positive) = self.x_fill_identity_info(&row_info.sequence[0], &row_info.sequence[1], &mut row_info.middleLine);
        if self.opt(Self::eShowBlastInfo) {
            aln_vec_info.identity = CAlignFormatUtil::get_percent_match(aln_vec_info.r#match, aln_stop + 1);
            aln_vec_info.gap = self.x_get_num_gaps(av)?;
        }
        Ok(())
    }

    /// Display the current alnvec
    fn x_display_alnvec(&self, av: &mut CAlnVec, out: &CNcbiOstream) -> Result<(), CException> {
        let mut aln_ro_info = self.x_prepare_row_data(av)?;
        self.x_display_row_data(av, &mut aln_ro_info, out)
    }

    /// get aln vector
    fn x_get_aln_vec_for_seqalign<'s>(&self, align: &'s CSeq_align) -> Result<CAlnVec<'s>, CException> {
        // make alnvector
        let translate = self.opt(Self::eTranslateNucToNucAlignment);
        let final_aln = match &align.segs {
            CSeq_align_C_Segs::e_Std(_) => {
                let denseg_aln = align.create_denseg_from_stdseg()?;
                Cow::Owned(if translate { denseg_aln.create_translated_denseg_from_na_denseg()? } else { denseg_aln })
            }
            CSeq_align_C_Segs::e_Denseg(_) => {
                if translate {
                    Cow::Owned(align.create_translated_denseg_from_na_denseg()?)
                } else {
                    Cow::Borrowed(align)
                }
            }
            CSeq_align_C_Segs::e_Dendiag(_) => {
                let denseg_aln = CAlignFormatUtil::create_denseg_from_dendiag(align)?;
                Cow::Owned(if translate { denseg_aln.create_translated_denseg_from_na_denseg()? } else { denseg_aln })
            }
            _ => NCBI_THROW!(CException, eUnknown, "Seq-align should be Denseg, Stdseg or Dendiag!"),
        };
        let mut ds = match final_aln {
            Cow::Borrowed(aln) => Cow::Borrowed(get_denseg(aln)?),
            Cow::Owned(aln) => Cow::Owned(match aln.segs {
                CSeq_align_C_Segs::e_Denseg(ds) => ds,
                _ => get_denseg(&aln)?.clone(),
            }),
        };
        if ds.strands.as_ref().is_some_and(|s| s.first() == Some(&eNa_strand_minus)) && ds.widths.as_ref().is_none_or(|w| w[0] != 3) {
            // show plus strand if master is minus for non-translated case
            ds.to_mut().reverse();
        }
        let mut av_ref = CAlnVec::new(ds, &self.m_Scope);
        av_ref.set_aa_coding(CSeq_data_E_Choice::e_Ncbieaa);
        Ok(av_ref)
    }

    /// `x_InitAlignParams`: reads the configuration file; what it says is only for other options.
    fn x_init_align_params(&self, actual_aln_list: &CSeq_align_set) -> Result<(), CException> {
        CAlignFormatUtil::get_db_type(actual_aln_list, &self.m_Scope)?;
        // set config file
        if self.opt(Self::eHtml) {
            CNcbiRegistry::default().read(&b".ncbirc".to_vec())?;
        }
        Ok(())
    }

    /// call this to display seqalign
    pub fn display_seqalign(&mut self, out: &CNcbiOstream) -> Result<(), CException> {
        let mut actual_aln_list = CSeq_align_set::default();
        CAlignFormatUtil::extract_seqalign_set_from_disc_segs(&mut actual_aln_list, self.m_SeqalignSetRef);
        if actual_aln_list.is_empty() {
            return Ok(());
        }
        // inits configuration file
        self.x_init_align_params(&actual_aln_list)?;
        self.m_cur_align.set(0);
        // get segs first and get hspNumber,segs and subject range - needed for urls
        self.x_pre_process_seq_align(&actual_aln_list)?;
        let shown = self.m_NumAlignToShow.max(0) as usize;
        if !self.opt(Self::eMergeAlign) {
            /* pairwise alignment */
            let mut previous_id: Option<CSeq_id> = None;
            for iter in actual_aln_list.iter().take(shown) {
                // make alnvector
                let mut av = self.x_get_aln_vec_for_seqalign(iter)?;
                av.set_gen_code(self.m_SlaveGeneticCode, -1);
                av.set_gen_code(self.m_MasterGeneticCode, 0);
                if self.x_display_one_pairwise(iter, &mut av, &mut previous_id, out).is_err() {
                    out.write(STR!("Sequence with id ", av.get_seq_id(1).get_seq_id_string(false), " no longer exists in database...alignment skipped\n"));
                }
            }
        } else {
            /* multiple alignment */
            let mut mix: Vec<CAlnMix> = (0..k_NumFrame).map(|_| CAlnMix::new(&self.m_Scope)).collect();
            let mut aln_vector: Vec<Vec<Cow<CSeq_align>>> = vec![Vec::new(); k_NumFrame];
            for aln_iter in actual_aln_list.iter().take(shown) {
                if self.m_Scope.get_bioseq_handle(aln_iter.get_seq_id(1)?)?.is_none() {
                    continue;
                }
                match &aln_iter.segs {
                    CSeq_align_C_Segs::e_Std(ss) => {
                        let converted_ds = aln_iter.create_denseg_from_stdseg()?;
                        let is_translated = get_denseg(&converted_ds)?.widths.as_ref().is_some_and(|w| w[0] == 3);
                        // only do this for translated master
                        let index = if is_translated || self.opt(Self::eTranslateNucToNucAlignment) {
                            match s_get_stdseg_master_frame(deref(ss.first())?, &self.m_Scope)? {
                                frame @ 1..=3 => frame - 1,
                                frame @ -3..=-1 => 2 - frame,
                                _ => continue,
                            }
                        } else {
                            0
                        };
                        aln_vector[index as usize].push(Cow::Owned(converted_ds));
                    }
                    CSeq_align_C_Segs::e_Denseg(_) => aln_vector[0].push(Cow::Borrowed(aln_iter)),
                    CSeq_align_C_Segs::e_Dendiag(_) => aln_vector[0].push(Cow::Owned(CAlignFormatUtil::create_denseg_from_dendiag(aln_iter)?)),
                    _ => NCBI_THROW!(CException, eUnknown, "Input Seq-align should be Denseg, Stdseg or Dendiag!"),
                }
            }
            for (mix, alns) in mix.iter_mut().zip(&aln_vector) {
                let mut has_aln = false;
                for aln_ref in alns {
                    let ds = get_denseg(aln_ref)?;
                    let flags = if self.opt(Self::eTranslateNucToNucAlignment) {
                        fForceTranslation
                    } else if ds.widths.as_ref().is_some_and(|w| w[0] == 3) && ds.strands.as_ref().is_some_and(|s| s.first() == Some(&eNa_strand_minus)) {
                        fNegativeStrand
                    } else {
                        fPreserveRows
                    };
                    if mix.add(ds, flags).is_ok() {
                        has_aln = true;
                    }
                }
                if has_aln {
                    mix.merge(fMinGap | fQuerySeqMergeOnly | fFillUnalignedRegions)?;
                }
            }
            let num_distinct_frames = aln_vector.iter().filter(|alns| !alns.is_empty()).count();
            out.write("\n");
            for (i, mix) in mix.iter().enumerate() {
                // Frames without alignment have no dense seg; they and other failures are passed over.
                let _ = (|| -> Result<(), CException> {
                    let mut av = CAlnVec::new(Cow::Borrowed(mix.get_denseg()?), &self.m_Scope);
                    av.set_aa_coding(CSeq_data_E_Choice::e_Ncbieaa);
                    av.set_gen_code(self.m_SlaveGeneticCode, -1);
                    av.set_gen_code(self.m_MasterGeneticCode, 0);
                    if num_distinct_frames > 1 {
                        out.write(STR!("For reading frame ", k_FrameConversion[i], " of query sequence:\n\n"));
                    }
                    self.x_display_alnvec(&mut av, out)
                })();
            }
        }
        Ok(())
    }

    /// The part of `DisplaySeqalign` whose exceptions are caught for each alignment
    fn x_display_one_pairwise(&self, aln: &CSeq_align, av: &mut CAlnVec, previous_id: &mut Option<CSeq_id>, out: &CNcbiOstream) -> Result<(), CException> {
        av.get_bioseq_handle(1)?;
        // save the current alnment regardless
        let mut use_this_seqid = Vec::new();
        let scores = CAlignFormatUtil::get_aln_scores_seq(aln, &mut use_this_seqid)?;
        let mut alnvec_info = SAlnInfo {
            score: scores.score,
            bits: scores.bits,
            evalue: scores.evalue,
            use_this_seqid,
            comp_adj_method: scores.comp_adj_method,
            sum_n: scores.sum_n,
            id_label: string::new(),
            r#match: 0,
            positive: 0,
            gap: 0,
            identity: 0,
        };
        let subid = av.get_seq_id(1).clone();
        let show_def_line = previous_id.as_ref().is_none_or(|p| !subid.r#match(p));
        self.x_display_alnvec_info(av, out, &mut alnvec_info, show_def_line)?;
        *previous_id = Some(subid);
        Ok(())
    }

    /// Returns the numbers of identical and of positive columns, and makes the middle line
    fn x_fill_identity_info(&self, sequence_standard: &[u8], sequence: &[u8], middle_line: &mut string) -> (i32, i32) {
        let mut r#match = 0;
        let mut positive = 0;
        let show = self.opt(Self::eShowMiddleLine);
        if show {
            *middle_line = sequence.to_vec();
        }
        for (i, (&standard, &c)) in sequence_standard.iter().zip(sequence).enumerate() {
            let mut middle = c;
            if standard == c {
                if self.m_MidLineStyle == MiddleLineStyle::eBar {
                    middle = b'|';
                }
                r#match += 1;
            } else if self.is_prot() && self.m_Matrix[(standard as usize, c as usize)] > 0 {
                positive += 1;
                if self.m_MidLineStyle == MiddleLineStyle::eChar {
                    middle = b'+';
                }
            } else {
                middle = b' ';
            }
            if show {
                middle_line[i] = middle;
            }
        }
        (r#match, positive)
    }

    /// `x_FillAlnDispParams` for one of the deflines. None if this sequence shall not be shown
    fn x_fill_aln_disp_params_bdl(&self, av: &CAlnVec, bdl: &CBlast_def_line, bsp_handle: &CBioseq_Handle, use_this_seqid: &[string]) -> Result<Option<SAlnDispParams>, CException> {
        let ids = &bdl.seqid;
        let gi = find_gi(ids);
        let wid = deref(worst_rank_id(ids))?;
        let (r#match, is_gi_list) = CAlignFormatUtil::match_seq_in_seq_list(gi, wid, use_this_seqid)?;
        let gi_in_use_this_gi = if r#match && is_gi_list { gi } else { ZERO_GI };
        if !(use_this_seqid.is_empty() || r#match) {
            return Ok(None);
        }
        let label = CAlignFormatUtil::get_label(wid, true);
        let mut id_url = string::new();
        if self.opt(Self::eHtml) {
            let mut seq_url_info = self.x_init_seq_url(av, gi_in_use_this_gi, label.clone(), bdl.taxid.unwrap_or(0), ids);
            id_url = CAlignFormatUtil::get_id_url(&mut seq_url_info, ids)?;
        }
        let mut title = bdl.title.clone().unwrap_or_default();
        if title.is_empty() {
            title = generate_defline(bsp_handle, 0)?;
        }
        Ok(Some(SAlnDispParams { gi, seqID: wid.clone(), label, id_url, title }))
    }

    fn x_fill_aln_disp_params(&self, av: &CAlnVec, bsp_handle: &CBioseq_Handle) -> Result<SAlnDispParams, CException> {
        let ids = bsp_handle.get_ids();
        let gi = find_gi(ids);
        let seq_id = deref(worst_rank_id(ids))?.clone();
        let label = CAlignFormatUtil::get_label(&seq_id, true);
        let mut id_url = string::new();
        if self.opt(Self::eHtml) {
            let mut seq_url_info = self.x_init_seq_url(av, gi, label.clone(), 0, ids);
            id_url = CAlignFormatUtil::get_id_url(&mut seq_url_info, ids)?;
        }
        Ok(SAlnDispParams { gi, seqID: seq_id, label, id_url, title: generate_defline(bsp_handle, 0)? })
    }

    /// The id as shown in a defline
    fn x_put_id(&self, params: &SAlnDispParams, out: &mut string) {
        if params.seqID.as_fasta_string().starts_with(b"lcl|") {
            out.extend(&params.label);
        } else if self.m_UseLongSeqIds || (self.opt(Self::eShowGi) && params.gi > ZERO_GI) {
            params.seqID.write_as_fasta(out);
        } else {
            out.extend(CAlignFormatUtil::get_bare_id(&params.seqID));
        }
    }

    /// display defline
    fn x_print_def_line(&self, av: &CAlnVec, bsp_handle: &CBioseq_Handle, aln_vec_info: &mut SAlnInfo) -> Result<string, CException> {
        let mut out = string::new();
        let html = self.opt(Self::eHtml);
        let bdl = extract_blast_deflines(bsp_handle)?;
        let has = |params: &SAlnDispParams, text: &str| crate::corelib::ncbistr::NStr::contains(&params.seqID.as_fasta_string(), text.as_bytes());
        let put_title = |params: &SAlnDispParams, out: &mut string| {
            if html {
                s_wrap_output_line(out, &html_encode(&params.title));
            } else {
                s_wrap_output_line(out, &params.title);
            }
        };

        self.m_cur_align.set(self.m_cur_align.get() + 1);
        if bdl.is_empty() {
            // no blast defline struct, should be no such case now
            // actually not so fast...as we now fetch entries directly from genbank
            let params = self.x_fill_aln_disp_params(av, bsp_handle)?;
            out.push(b'>');
            if html {
                aln_vec_info.id_label = if params.gi != ZERO_GI { params.gi.to_string().into_bytes() } else { params.label.clone() };
                out.extend(&params.id_url);
            }
            if self.opt(Self::eShowGi) && params.gi > ZERO_GI && !params.seqID.is_gi() {
                out.extend(STR!("gi|", params.gi.to_string(), "|"));
            }
            if !(has(&params, "gnl|BL_ORD_ID") || has(&params, "lcl|Subject_")) {
                self.x_put_id(&params, &mut out);
            }
            if html {
                if !params.id_url.is_empty() {
                    out.extend(b"</a>");
                }
                let name = if params.gi != ZERO_GI { params.gi.to_string().into_bytes() } else { params.seqID.get_seq_id_string(false) };
                out.extend(STR!("<a name=", name, "></a>"));
            }
            out.push(b' ');
            put_title(&params, &mut out);
            out.push(b'\n');
        } else {
            // print each defline
            let mut is_first = true;
            let mut multiple_deflines = false;
            let mut num_bdl = 0;
            let max_num_bdl = if aln_vec_info.use_this_seqid.is_empty() { bdl.len() } else { aln_vec_info.use_this_seqid.len() } as i32;
            for iter in &bdl {
                let Some(params) = self.x_fill_aln_disp_params_bdl(av, iter, bsp_handle, &aln_vec_info.use_this_seqid)? else { continue };
                num_bdl += 1;
                if is_first {
                    out.push(b'>');
                } else {
                    out.push(b' ');
                    if html && max_num_bdl > k_MaxDeflinesToShow && num_bdl == k_MinDeflinesToShow + 1 {
                        // Show first 3 deflines out of 8 or more, hide the rest
                        let mdl_tag = &aln_vec_info.id_label;
                        out.extend(STR!(
                            "<a href=\"#\" title=\"Other sequence titles\"  onmouseover=\"showInfo(this)\" class=\"resArrowLinkW mdl hiding\" id=\"",
                            mdl_tag, "\">", (max_num_bdl - k_MinDeflinesToShow).to_string(), " more sequence titles", "</a>\n",
                            " <div id=\"", "info_", mdl_tag, "\" class=\"helpbox mdlbox hidden\">"
                        ));
                        multiple_deflines = true;
                    }
                }
                if html {
                    out.extend(&params.id_url);
                }
                if self.opt(Self::eShowGi) && params.gi > ZERO_GI && !params.seqID.is_gi() {
                    out.extend(STR!("gi|", params.gi.to_string(), "|"));
                }
                if !has(&params, "gnl|BL_ORD_ID") || has(&params, "lcl|Subject_") {
                    self.x_put_id(&params, &mut out);
                }
                if html {
                    if !params.id_url.is_empty() {
                        out.extend(b"</a>");
                    }
                    if params.gi != ZERO_GI {
                        let gi = params.gi.to_string().into_bytes();
                        out.extend(STR!("<a name=", gi, "></a>"));
                        aln_vec_info.id_label = gi;
                    } else {
                        out.extend(STR!("<a name=", params.seqID.get_seq_id_string(true), "></a>"));
                        aln_vec_info.id_label = params.label.clone();
                    }
                }
                if out.len() > 1 {
                    out.push(b' ');
                }
                if !params.title.is_empty() {
                    put_title(&params, &mut out);
                }
                out.push(b'\n');
                is_first = false;
            }
            if html && multiple_deflines {
                out.extend(b"</div>");
            }
        }
        out.extend(STR!(kLengthString, bsp_handle.get_bioseq_length()?.to_string(), "\n"));
        Ok(out)
    }

    /// Output sequence and mask sequences if any. `id`: none for the middle line
    #[allow(clippy::too_many_arguments)]
    fn x_output_seq(&self, sequence: &[u8], id: Option<&CSeq_id>, start: i32, len: i32, frame: i32, loc_list: &[SAlnSeqlocInfo], out: &mut string) {
        debug_assert!(sequence.len() as i32 > start);
        let html = self.opt(Self::eHtml);
        let mut actual_seqloc: Vec<(i32, i32)> = Vec::new();
        let mut actual_seq = s_substr(sequence, start, len).to_vec();

        if let Some(id) = id {
            // go through seqloc containing mask info. Only for acutal sequence
            for iter in loc_list {
                let from = iter.aln_range.get_from();
                let to = iter.aln_range.get_to();
                let loc_frame = iter.seqloc.get_frame();
                if id.r#match(iter.seqloc.get_seq_id()) && loc_frame == frame {
                    let mut is_first_char = true;
                    let mut each_seqloc = (0, 0);
                    // go through each residule and mask it
                    for i in from.max(start)..=to.min(start + len - 1) {
                        // store seqloc start for font tag below
                        if html && is_first_char {
                            is_first_char = false;
                            each_seqloc.0 = i;
                        }
                        let c = &mut actual_seq[(i - start) as usize];
                        match self.m_SeqLocChar {
                            SeqLocCharOption::eX => {
                                if c.is_ascii_alphabetic() {
                                    *c = b'X';
                                }
                            }
                            SeqLocCharOption::eN => *c = b'n',
                            SeqLocCharOption::eLowerCase => c.make_ascii_lowercase(),
                        }
                        // store seqloc start for font tag below
                        if html && i == to.min(start + len) {
                            each_seqloc.1 = i;
                        }
                    }
                    if each_seqloc != (0, 0) {
                        actual_seqloc.push(each_seqloc);
                    }
                }
            }
        }

        if actual_seqloc.is_empty() {
            // no need to add font tag
            out.extend(actual_seq);
        } else {
            // now deal with font tag for mask for html display
            let mut end_tag = false;
            let mut front_tag = false;
            let mut ref_str = string::new();
            let styled_sq_loc_tmpl = CAlignFormatUtil::map_template(k_DefaultMaskSeqLocTempl.as_bytes(), "color", color[self.m_SeqLocColor as usize]);
            for i in 0..actual_seq.len() {
                for iter in &actual_seqloc {
                    let from = iter.0 - start;
                    let to = iter.1 - start;
                    // start tag
                    if from == i as i32 {
                        front_tag = true;
                    }
                    // need to close tag at the end of mask or end of sequence
                    if to == i as i32 && to > 0 {
                        end_tag = true;
                    }
                }
                let is_styled = s_process_styled_content(&actual_seq, i, front_tag, end_tag && front_tag, &styled_sq_loc_tmpl, &mut ref_str, out);
                if !is_styled {
                    out.push(actual_seq[i]);
                }
                if end_tag && front_tag {
                    end_tag = false;
                    front_tag = false;
                }
            }
        }
    }

    /// Count number of total gaps
    fn x_get_num_gaps(&self, av: &CAlnVec) -> Result<i32, CException> {
        let mut gap = 0;
        let is_global = self.is_global();
        for row in 0..av.get_num_rows() {
            let antirow = if !is_global {
                0
            } else if row == 1 {
                0
            } else {
                1
            };
            let chunk_vec = av.get_aln_chunks(row, &av.get_seq_aln_range(antirow)?, 0)?;
            for chunk in chunk_vec.iter() {
                if chunk.is_gap() {
                    gap += chunk.get_aln_range().get_to() - chunk.get_aln_range().get_from() + 1;
                }
            }
        }
        Ok(gap)
    }

    /// Set the database as gi type: makes the feature's line
    fn x_set_feature_info(aln_from: i32, aln_to: i32, aln_stop: i32, pattern_char: u8, pattern_id: &[u8]) -> SAlnFeatureInfo {
        // default feature line
        let mut line = vec![b' '; (aln_stop + 1) as usize];
        for j in aln_from..=aln_to {
            s_set_char(&mut line, j, pattern_char);
        }
        SAlnFeatureInfo { feature_id: pattern_id.to_vec(), feature_string: line, aln_range: TSignedRange::new(aln_from, aln_to) }
    }

    /// recusively fill the insert for anchored view
    fn x_do_fills(&self, av: &CAlnVec, row: i32, aln_range: &TSignedRange, aln_start: i32, insert_list: &[SInsertInformation], inserts: &mut Vec<string>) -> Result<(), CException> {
        if insert_list.is_empty() {
            return Ok(());
        }
        let mut bar = vec![b' '; aln_range.get_length() as usize];
        let mut seq = string::new();
        let mut left_over_insert_list = Vec::new();
        let mut is_first_insert = true;
        let mut prvs_insert_aln_end = 0;
        // go through each insert and fills the seq if it can be filled on the same line. If not, go to the next line
        for iter in insert_list {
            let cur_insert_aln_start = iter.aln_start;
            // always fill the first insert. Also fill if there is enough space
            s_set_char(&mut bar, cur_insert_aln_start - aln_start + 1, b'|');
            if is_first_insert || cur_insert_aln_start - prvs_insert_aln_end >= 1 {
                let seq_start = iter.seq_start;
                let seq_end = seq_start + iter.insert_len - 1;
                let mut new_insert = string::new();
                av.get_seq_string(&mut new_insert, row, seq_start as TSeqPos, seq_end as TSeqPos)?;
                prvs_insert_aln_end = s_adjust_insert(&mut seq, &new_insert, cur_insert_aln_start, aln_start);
                is_first_insert = false;
            } else {
                // if no space, save the chunk and go to next line
                prvs_insert_aln_end += x_add_bar(&mut seq, cur_insert_aln_start, aln_start);
                left_over_insert_list.push(iter.clone());
            }
        }
        // save current insert. Note that each insert has a bar and sequence below it
        inserts.push(bar);
        inserts.push(seq);
        // here recursively fill the chunk that don't have enough space
        self.x_do_fills(av, row, aln_range, aln_start, &left_over_insert_list, inserts)
    }

    /// Fill inserts for anchored view. Returns the line with the positions of the inserts
    fn x_fill_inserts(&self, av: &CAlnVec, row: i32, aln_range: &TSignedRange, aln_start: i32, inserts: &mut Vec<string>, insert_list: &[SInsertInformation]) -> Result<string, CException> {
        let mut line = vec![b' '; aln_range.get_length() as usize];
        for iter in insert_list {
            s_set_char(&mut line, iter.aln_start - aln_start + 1, b'\\');
        }
        // this is the line with "\" right after each insert position. Here fills the insert sequence
        self.x_do_fills(av, row, aln_range, aln_start, insert_list, inserts)?;
        Ok(line)
    }

    /// Segments starts and stops used for map viewer, etc.: takes the inserts up to the end of the line
    fn x_get_inserts(insert_aln_start: &mut TSeqPosList, insert_seq_start: &mut TSeqPosList, insert_length: &mut TSeqPosList, line_aln_stop: i32) -> Result<Vec<SInsertInformation>, CException> {
        let mut insert_list = Vec::new();
        while let Some(&start) = insert_aln_start.front() {
            if start as i32 >= line_aln_stop {
                break;
            }
            insert_list.push(SInsertInformation {
                aln_start: start.wrapping_sub(1) as i32, // Need to minus one as we are inserting after this position
                seq_start: *deref(insert_seq_start.front())? as i32,
                insert_len: *deref(insert_length.front())? as i32,
            });
            insert_aln_start.pop_front();
            insert_seq_start.pop_front();
            insert_length.pop_front();
        }
        Ok(insert_list)
    }

    /// Need to call this if the seqalign is stdseg or dendiag for ungapped blast alignment display as each stdseg
    /// ungapped alignment is not a separate seqalign.
    pub fn prepare_blast_ungapped_seqalign(alnset: &CSeq_align_set) -> CSeq_align_set {
        let mut aln_set_ref = CSeq_align_set::default();
        for iter in alnset.iter() {
            match &iter.segs {
                CSeq_align_C_Segs::e_Std(std) if std.len() > 1 => {
                    for iter_stdseg in std {
                        aln_set_ref.push(Arc::new(CSeq_align {
                            score: iter_stdseg.scores.clone(),
                            segs: CSeq_align_C_Segs::e_Std(vec![iter_stdseg.clone()]),
                            ..Default::default()
                        }));
                    }
                }
                CSeq_align_C_Segs::e_Dendiag(dendiag) if dendiag.len() > 1 => {
                    for iter_dendiag in dendiag {
                        aln_set_ref.push(Arc::new(CSeq_align {
                            type_: iter.type_,
                            score: iter_dendiag.scores.clone(),
                            segs: CSeq_align_C_Segs::e_Dendiag(vec![iter_dendiag.clone()]),
                            ..Default::default()
                        }));
                    }
                }
                _ => aln_set_ref.push(iter.clone()), // Denseg, doing nothing.
            }
        }
        aln_set_ref
    }

    fn x_display_align_info(&self, out: &CNcbiOstream, aln_vec_info: &SAlnInfo) {
        let (evalue_buf, bit_score_buf, _, _) = CAlignFormatUtil::get_score_string(aln_vec_info.evalue, aln_vec_info.bits, 0.0, 0);
        let score = aln_vec_info.score.to_string();
        if self.is_global() {
            out.write(STR!(" NW Score = ", score));
        } else if self.opt(Self::eShowRawScoreOnly) {
            out.write(STR!(" Score = ", score, "\n"));
        } else {
            out.write(STR!(" Score = ", bit_score_buf, " ", "bits (", score, "),", "  ", "Expect"));
            if aln_vec_info.sum_n > 0 {
                out.write(format!("({})", aln_vec_info.sum_n));
            }
            out.write(STR!(" = ", evalue_buf));
            if aln_vec_info.comp_adj_method == 1 {
                out.write(", Method: Composition-based stats.");
            } else if aln_vec_info.comp_adj_method == 2 {
                out.write(", Method: Compositional matrix adjust.");
            }
        }
        out.write("\n");
    }

    fn x_show_alnvec_info(&self, av: &CAlnVec, out: &CNcbiOstream, aln_vec_info: &mut SAlnInfo, row_info: &mut SAlnRowInfo, show_defline: bool) -> Result<(), CException> {
        if show_defline {
            let bsp_handle = av.get_bioseq_handle(1)?;
            if self.opt(Self::eShowBlastInfo) {
                if !self.opt(Self::eShowNoDeflineInfo) {
                    // 1. Display defline(s)
                    out.write(self.x_print_def_line(av, &bsp_handle, aln_vec_info)?);
                }
                out.write("\n");
            }
        }
        // Displays sorting controls, features, Score, Expect, Idnt,Gaps,strand,positives,frames etc
        self.x_display_single_align_params(av, out, aln_vec_info, row_info);
        self.x_display_row_data(av, row_info, out)
    }

    /// display one alignment with its score info
    fn x_display_alnvec_info(&self, av: &mut CAlnVec, out: &CNcbiOstream, aln_vec_info: &mut SAlnInfo, show_defline: bool) -> Result<(), CException> {
        // Calculate Dynamic Features in aln_vec_info; calculate row data for actual alignment display
        let mut row_info = self.x_prepare_row_data(av)?;
        // Calculate indentity data in aln_vec_info
        if self.opt(Self::eShowBlastInfo) || self.opt(Self::eShowMiddleLine) {
            self.x_prepare_identity_info(av, aln_vec_info, &mut row_info)?;
        }
        self.x_show_alnvec_info(av, out, aln_vec_info, &mut row_info, show_defline)?;
        out.write("\n");
        Ok(())
    }

    fn x_display_single_align_params(&self, av: &CAlnVec, out: &CNcbiOstream, aln_vec_info: &SAlnInfo, row_info: &SAlnRowInfo) {
        if self.opt(Self::eShowBlastInfo) {
            // Display Score,Expect etc
            self.x_display_align_info(out, aln_vec_info);
        }
        if self.opt(Self::eShowBlastInfo) || self.opt(Self::eShowMiddleLine) {
            s_display_identity_info(
                out,
                av.get_aln_stop() as i32,
                aln_vec_info.identity,
                aln_vec_info.positive,
                aln_vec_info.r#match,
                aln_vec_info.gap,
                av.strand_sign(0),
                av.strand_sign(1),
                row_info.frame[0],
                row_info.frame[1],
                self.is_prot(),
            );
        }
    }

    /// convert seqloc in seq coordinates to alignment coordinates
    fn x_fill_loc_list<'m>(&self, av: &CAlnVec, masks: Option<&'m TMaskedQueryRegions>) -> Result<Vec<SAlnSeqlocInfo<'m>>, CException> {
        let mut loc_list = Vec::new();
        for iter in masks.into_iter().flat_map(|m| m.iter()) {
            let interval = iter.get_interval();
            let loc_range = CRange::new(interval.from, interval.to);
            for i in 0..av.get_num_rows() {
                if interval.id.r#match(av.get_seq_id(i)) && av.get_seq_range(i)?.intersecting_with(&loc_range) {
                    let (first, last) = if av.is_positive_strand(i) { (interval.from, interval.to) } else { (interval.to, interval.from) };
                    let actual_aln_start = av.get_aln_pos_from_seq_pos(i, first, eBackwards, true)?;
                    let actual_aln_stop = av.get_aln_pos_from_seq_pos(i, last, eBackwards, true)?;
                    loc_list.push(SAlnSeqlocInfo { seqloc: iter, aln_range: TSignedRange::new(actual_aln_start, actual_aln_stop) });
                    break;
                }
            }
        }
        Ok(loc_list)
    }

    /// get external query features
    fn x_get_query_feature_list(&self, av: &CAlnVec, row_num: usize, aln_stop: i32) -> Result<Vec<Vec<SAlnFeatureInfo>>, CException> {
        // list of FeatureInfo for all rows
        let mut retval: Vec<Vec<SAlnFeatureInfo>> = (0..row_num).map(|_| Vec::new()).collect();
        for iter in self.m_QueryFeature.unwrap_or_default() {
            let CSeq_loc::e_Int(int) = &iter.seqloc else { continue };
            for (i, features) in retval.iter_mut().enumerate() {
                let i = i as i32;
                if int.id.r#match(av.get_seq_id(i)) {
                    let seq_start = av.get_seq_start(i)?;
                    let seq_stop = av.get_seq_stop(i)?;
                    let (actual_seq_start, actual_seq_stop) = if av.is_positive_strand(i) {
                        (int.from.max(seq_start), int.to.min(seq_stop))
                    } else {
                        (int.from.min(seq_start), int.to.max(seq_stop))
                    };
                    let aln_from = av.get_aln_pos_from_seq_pos(i, actual_seq_start, eNone, true)?;
                    let aln_to = av.get_aln_pos_from_seq_pos(i, actual_seq_stop, eNone, true)?;
                    // check if there is feature
                    if aln_to - aln_from >= 0 {
                        features.push(Self::x_set_feature_info(aln_from, aln_to, aln_stop, iter.feature_char, &iter.feature_id));
                    }
                }
            }
        }
        Ok(retval)
    }

    /// Translations of the first two rows, aligned to the second base of each codon
    fn x_add_translation_for_local_seq(&self, av: &CAlnVec, retval: &mut [Vec<SAlnFeatureInfo>], sequence: &[string]) -> Result<(), CException> {
        if !(av.is_positive_strand(0) && av.is_positive_strand(1)) {
            return Ok(());
        }
        // find the first aln pos that both seq has no gaps for 3 consecutive pos.
        let mut non_gap_aln_pos = 0;
        let gap_char = av.get_gap_char(0)?;
        let mut num_consecutive = 0;
        for i in 0..sequence[0].len() {
            if sequence[0][i] != gap_char && sequence[1][i] != gap_char {
                num_consecutive += 1;
                if num_consecutive >= 3 {
                    non_gap_aln_pos = i - 2;
                    break;
                }
            } else {
                num_consecutive = 0;
            }
        }
        let aln_stop = av.get_aln_stop() as i32;
        let mut add_row = |row: usize, frame_start: i32| -> Result<(), CException> {
            let limit = |lim| Some(CInt_fuzz::e_Lim(lim));
            // SetPartialStart, SetPartialStop
            let loc = CSeq_loc::e_Int(CSeq_interval {
                id: av.get_seq_id(row as i32).clone(),
                from: frame_start as TSeqPos,
                to: av.get_seq_stop(row as i32)?,
                fuzz_from: limit(CInt_fuzz::eLim_lt),
                fuzz_to: limit(CInt_fuzz::eLim_gt),
                ..Default::default()
            });
            let mut translation = string::new();
            CSeqTranslator::translate_loc(&loc, &self.m_Scope, &mut translation, None, true, false, None)?;
            let first_encoding_base = av.get_aln_pos_from_seq_pos(row as i32, frame_start as TSeqPos, eNone, true)?;
            let feat = s_get_final_translated_string(first_encoding_base, aln_stop + 1, &translation, &sequence[row], gap_char);
            retval[row].push(SAlnFeatureInfo { feature_id: b" ".to_vec(), feature_string: feat, aln_range: TSignedRange::new(0, aln_stop) });
            Ok(())
        };
        // master
        let master_pos = av.get_seq_pos_from_aln_pos(0, non_gap_aln_pos as TSeqPos, eNone, true)?;
        let master_frame_extra = master_pos % 3;
        let master_frame_start = master_pos + (3 - (master_frame_extra - self.m_TranslatedFrameForLocalSeq as i32)) % 3;
        add_row(0, master_frame_start)?;
        // subject
        add_row(1, av.get_seq_pos_from_seq_pos(1, 0, master_frame_start as TSeqPos, eNone, true)?)
    }

    /// The line with the domains above the master
    fn x_get_domain_info(&self, av: &CAlnVec, aln_stop: i32, retval: &mut [Vec<SAlnFeatureInfo>]) -> Result<(), CException> {
        let domains = self.m_DomainInfo.unwrap_or_default();
        if domains.is_empty() {
            return Ok(());
        }
        let aln_pos = |row, pos: i32| av.get_aln_pos_from_seq_pos(row, pos as TSeqPos, eNone, true);
        let mut final_domain = vec![b' '; (aln_stop + 1) as usize];
        let mut last_aln_to = aln_stop;
        for iter in domains {
            // only show domain on positive strand
            if !iter.seqloc.id.r#match(av.get_seq_id(0)) || !av.is_positive_strand(0) {
                continue;
            }
            let seq_stop = av.get_seq_stop(0)? as i32;
            let actual_seq_start = (av.get_seq_start(0)? as i32).max(iter.seqloc.from as i32);
            let actual_seq_stop = seq_stop.min(iter.seqloc.to as i32);
            let mut aln_from = aln_pos(0, actual_seq_start)?;
            // check if there is gap between this and last seq position on master
            if actual_seq_start > 0 && iter.is_subject_start_valid && aln_from - aln_pos(0, actual_seq_start - 1)? > 1 {
                // if so then use subject seq to get domain boundary
                let subj_aln_from = aln_pos(1, iter.subject_seqloc.from as i32)?;
                if subj_aln_from >= 0 {
                    aln_from = subj_aln_from;
                }
            }
            let mut aln_to = aln_pos(0, actual_seq_stop)?;
            // check if there is gap between this and next seq position on master
            if actual_seq_stop < seq_stop && iter.is_subject_stop_valid && aln_pos(0, actual_seq_stop + 1)? - aln_to > 1 {
                // if so then use subject seq to get domain boundary
                let subj_aln_to = aln_pos(1, iter.subject_seqloc.to as i32)?;
                if subj_aln_to >= 0 {
                    aln_to = subj_aln_to;
                }
            }
            let actual_aln_from = aln_from.min(last_aln_to + 1);
            if actual_aln_from > aln_to {
                // domain is not correct, no showing
                return Ok(());
            }
            s_make_domain_string(actual_aln_from, aln_to, &iter.domain_name, &mut final_domain);
            last_aln_to = aln_to;
        }
        retval[0].push(SAlnFeatureInfo { feature_id: b" ".to_vec(), feature_string: final_domain, aln_range: TSignedRange::new(0, aln_stop) });
        Ok(())
    }

    /// The name of a row
    fn x_fill_seqid(&self, av: &CAlnVec, row: i32) -> Result<string, CException> {
        if self.opt(Self::eShowBlastStyleId) {
            if row == 0 {
                return Ok(kQuery.into());
            }
            if !self.opt(Self::eMergeAlign) {
                return Ok(kSubject.into()); // hit
            }
        }
        if self.opt(Self::eShowGi) {
            let mut gi = match av.get_seq_id(row) {
                CSeq_id::e_Gi(gi) => *gi,
                _ => ZERO_GI,
            };
            if gi <= ZERO_GI {
                gi = find_gi(av.get_bioseq_handle(row)?.get_ids());
            }
            if gi > ZERO_GI {
                return Ok(gi.to_string().into_bytes());
            }
        }
        let handle = av.get_bioseq_handle(row)?;
        Ok(CAlignFormatUtil::get_label(deref(worst_rank_id(handle.get_ids()))?, true))
    }

    /// calculate the ranges of the subjects for the links
    fn x_pre_process_seq_align(&mut self, actual_aln_list: &CSeq_align_set) -> Result<(), CException> {
        if self.opt(Self::eMergeAlign) || !self.opt(Self::eHtml) || !self.opt(Self::eShowBlastInfo) {
            return Ok(());
        }
        /* pairwise alignment */
        let mut prev_id_string = string::new();
        let mut prev_id_string_with_version = string::new();
        for iter in actual_aln_list.iter().take(self.m_NumAlignToShow.max(0) as usize) {
            // make alnvector
            let subid = iter.get_seq_id(1)?;
            let id_string = subid.get_seq_id_string(false);
            let id_string_with_version = subid.get_seq_id_string(true);
            if !prev_id_string.is_empty() && !prev_id_string_with_version.is_empty() && prev_id_string == id_string && prev_id_string_with_version != id_string_with_version {
                continue;
            }
            self.x_calc_url_links_params(iter, &id_string)?;
            prev_id_string_with_version = id_string_with_version;
            prev_id_string = id_string;
        }
        Ok(())
    }

    fn x_calc_url_links_params(&mut self, align: &CSeq_align, id_string: &string) -> Result<(), CException> {
        // make alnvector
        let av_ref = self.x_get_aln_vec_for_seqalign(align)?;
        let (start, stop) = (av_ref.get_seq_start(1)?, av_ref.get_seq_stop(1)?);
        let from = start.min(stop);
        let to = start.max(stop);
        match self.m_AlnLinksParams.get_mut(id_string) {
            None => {
                let flip = av_ref.strand_sign(0) != av_ref.strand_sign(1);
                self.m_AlnLinksParams.insert(id_string.clone(), SAlnLinksParams { subjRange: CRange::new(from, to), flip });
            }
            Some(params) => {
                let curr = params.subjRange;
                params.subjRange = CRange::new(from.min(curr.get_from()), to.max(curr.get_to()));
            }
        }
        Ok(())
    }
}
