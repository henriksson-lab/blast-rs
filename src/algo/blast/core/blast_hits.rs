//! Port of `include/algo/blast/core/blast_hits.h` and `src/algo/blast/core/blast_hits.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_dynarray::GenCodeString;
use crate::algo::blast::core::blast_stat::{ScoreRow, karlin_blk_of};
use ncbi_toolkit::c_compat::qsort_slice;
use ncbi_toolkit::c_compat::getenv;
use crate::algo::blast::core::c_array::CArray;
use crate::algo::blast::core::blast_def::{BLAST_CMP, BLAST_SequenceBlk, CODON_LENGTH, SBlastTargetTranslation, SPHIQueryInfo};
use crate::algo::blast::core::blast_encoding::{EBlastEncoding, eBlastEncodingNcbi4na, eBlastEncodingNucleotide};
use crate::algo::blast::core::blast_hits_priv::CONTAINED_IN_HSP;
use crate::algo::blast::core::blast_hspstream::{BlastHSPStream, blast_hsp_stream_read, kBlastHSPStream_Eof};
use crate::algo::blast::core::blast_itree::{blast_interval_tree_add_hsp, blast_interval_tree_init, blast_interval_tree_masks_hsp, blast_interval_tree_reset, eQueryOnlyStrandIndifferent};
use crate::algo::blast::core::blast_options::{BlastExtensionOptions, BlastHSPSubjectBestHitOptions, BlastHitSavingOptions, BlastScoringOptions};
use crate::algo::blast::core::blast_parameters::{BlastHitSavingParameters, BlastInitialWordParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_phi_blast, blast_program_is_rps_blast, blast_query_is_translated, blast_subject_is_nucleotide, blast_subject_is_translated, eBlastTypeBlastn, eBlastTypeRpsTblastn, eBlastTypeTblastn};
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_seqsrc::{BLAST_SEQSRC_EXCLUDED, BlastSeqSrc, BlastSeqSrcGetSeqArg, blast_seq_src_get_sequence, blast_seq_src_release_sequence};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, blast_gap_decay_divisor, blast_karlin_sto_e_simple, blast_spouge_sto_e, score_matrix};
use crate::algo::blast::core::blast_util::{FENCE_SENTRY, MAX_FULL_TRANSLATION, blast_frame_to_context, blast_get_partial_translation, blast_get_translation, blast_target_translation_new, get_reverse_nucl_sequence};
use crate::algo::blast::core::gapinfo::{GapEditScript, eGapAlignDel, eGapAlignDel1, eGapAlignDel2, eGapAlignIns, eGapAlignIns1, eGapAlignIns2, eGapAlignSub, gap_edit_script_dup, gap_edit_script_new, gap_edit_script_partial_copy};
use crate::algo::blast::core::jumper::{JumperEdit, JumperEditsBlock, SequenceOverhangs, jumper_edits_block_dup};
use crate::algo::blast::core::ncbi_std::{ABS, Boolean, FALSE, INT4_MAX, MAX, MIN, NCBIMATH_LN2, TRUE};
use crate::algo::blast::core::pattern::SPHIPatternSearchBlk;
use ncbi_toolkit::c_compat::{exp, log};

// ===== include/algo/blast/core/blast_hits.h =====

/// Keeps prelim_hitlist_size and HitSavingOptions
/// together, mostly for use by hspstream.
#[repr(C)]
#[derive(Clone)]
pub struct SBlastHitsParameters {
    /// number of hits saved during preliminary
    /// part of search.
    pub prelim_hitlist_size: i32,
    /// number of HSPs to save per db sequence.
    pub hsp_num_max: i32,
}

/// One sequence segment within an HSP
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct BlastSeg {
    /// Translation frame
    pub frame: i16,
    /// Start of hsp
    pub offset: i32,
    /// End of hsp
    pub end: i32,
    /// Where the gapped extension started.
    pub gapped_start: i32,
}

/// In PHI BLAST: information about pattern match in a given HSP.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SPHIHspInfo {
    /// Index of query pattern occurrence for this HSP.
    pub index: i32,
    /// Length of this pattern occurrence in subject.
    pub length: i32,
}

/// Mapping information for an HSP
#[repr(C)]
#[derive(Clone, Default)]
pub struct BlastHSPMappingInfo {
    /// Information about mismatches and gaps, used
    /// for mapping short reads
    pub edits: Option<Box<JumperEditsBlock>>,
    /// Two subject bases before the alignment in the four
    /// least significant bits and flags in most significat
    /// bits (for RNA-seq mapping)
    pub left_edge: u8,
    /// < Same as above for subject bases after the alignment
    /// (for RNA-seq mapping)
    pub right_edge: u8,
    /// Additional information about this HSP
    pub flags: i32,
    /// Unaligned subject subsequence
    pub subject_overhangs: Option<Box<SequenceOverhangs>>,
}

/// Structure holding all information about an HSP
#[repr(C)]
#[derive(Clone, Default)]
pub struct BlastHSP {
    /// This HSP's raw score
    pub score: i32,
    /// Number of identical base pairs in this HSP
    pub num_ident: i32,
    /// Bit score, calculated from score
    pub bit_score: f64,
    /// This HSP's e-value
    pub evalue: f64,
    /// Query sequence info.
    pub query: BlastSeg,
    /// Subject sequence info.
    pub subject: BlastSeg,
    /// Context number of query
    pub context: i32,
    /// ALL gapped alignment is here
    pub gap_info: Option<Box<GapEditScript>>,
    /// How many HSP's are linked together for sum
    /// statistics evaluation? If unset (0), this HSP is
    /// not part of a linked set, i.e. value 0 is treated
    /// the same way as 1.
    pub num: i32,
    /// which mode of composition
    /// adjustment was used; relevant
    /// only for blastp and tblastn
    pub comp_adjustment_method: i16,
    /// In PHI BLAST, information about this pattern
    /// match.
    pub pat_info: Option<Box<SPHIHspInfo>>,
    pub num_positives: i32,
    pub map_info: Option<Box<BlastHSPMappingInfo>>,
}

impl BlastHSP {
    /// In Magic-BLAST, where every HSP has one
    pub fn mapping(&self) -> &BlastHSPMappingInfo {
        self.map_info.as_deref().expect("the HSP has no mapping information")
    }

    pub fn mapping_mut(&mut self) -> &mut BlastHSPMappingInfo {
        self.map_info.as_deref_mut().expect("the HSP has no mapping information")
    }

    /// Those of `mapping()`
    pub fn edits(&self) -> &[JumperEdit] {
        self.mapping().edits.as_deref().expect("the HSP has no edits").edits()
    }

    pub fn num_edits(&self) -> i32 {
        self.mapping().edits.as_deref().expect("the HSP has no edits").num_edits
    }

    pub fn edits_mut(&mut self) -> &mut JumperEditsBlock {
        self.mapping_mut().edits.as_deref_mut().expect("the HSP has no edits")
    }

    pub fn overhangs(&self) -> &SequenceOverhangs {
        self.mapping().subject_overhangs.as_deref().expect("the HSP has no overhangs")
    }

    /// In PHI BLAST, where every HSP has one
    pub fn pattern(&self) -> &SPHIHspInfo {
        self.pat_info.as_deref().expect("the HSP has no pattern")
    }

    /// The edit script of an HSP that has one
    pub fn gaps(&self) -> &GapEditScript {
        self.gap_info.as_deref().expect("the HSP has no edit script")
    }

    pub fn gaps_mut(&mut self) -> &mut GapEditScript {
        self.gap_info.as_deref_mut().expect("the HSP has no edit script")
    }
}

/// The structure to hold all HSPs for a given sequence after the gapped
///  alignment.
#[repr(C)]
#[derive(Default)]
pub struct BlastHSPList {
    /// The ordinal id of the subject sequence this HSP list is for
    pub oid: i32,
    /// Index of the query which this HSPList corresponds to.
    /// Set to 0 if not applicable
    pub query_index: i32,
    /// Array of pointers to individual HSPs
    pub hsp_array: Option<CArray<Option<Box<BlastHSP>>>>,
    /// Number of HSPs saved
    pub hspcnt: i32,
    /// The allocated size of the hsp_array
    pub allocated: i32,
    /// The maximal number of HSPs allowed to be saved
    pub hsp_max: i32,
    /// Is reallocation of the hsp_array allowed?
    pub do_not_reallocate: Boolean,
    /// Smallest e-value for HSPs in this list. Filled after
    /// e-values are calculated. Necessary because HSPs are
    /// sorted by score, but highest scoring HSP may not have
    /// the lowest e-value if sum statistics is used.
    pub best_evalue: f64,
}

impl BlastHSPList {
    /// The HSPs saved
    #[inline]
    pub fn hsps(&self) -> &[Option<Box<BlastHSP>>] {
        self.hsp_array.as_ref().map_or(&[], |hsps| &hsps[..self.hspcnt as usize])
    }

    /// The HSPs saved
    pub fn hsps_mut(&mut self) -> &mut [Option<Box<BlastHSP>>] {
        let n = self.hspcnt as usize;
        self.hsp_array.as_mut().map_or(&mut [], |hsps| &mut hsps[..n])
    }

    /// The array, for functions that take pointers
    #[inline]
    pub fn hsps_ptr(&self) -> *mut *mut BlastHSP {
        // Safety: that is what it is in memory, for the HSPs as well
        unsafe { (&raw const self.hsp_array).cast::<*mut *mut BlastHSP>().read() }
    }

    /// Makes room for `allocated` HSPs, as realloc()
    pub fn reallocate(&mut self, allocated: i32) {
        let mut hsps: CArray<Option<Box<BlastHSP>>> = CArray::with_defaults(allocated as usize);
        for (new, old) in hsps.iter_mut().zip(self.hsps_mut()) {
            *new = old.take();
        }
        self.hsp_array = Some(hsps);
        self.allocated = allocated;
    }

    /// Frees the HSPs that aren't to be kept, and moves the others to the front. Says if there were any.
    pub fn retain(&mut self, mut keep: impl FnMut(&BlastHSP) -> bool) -> bool {
        let mut kept = 0;
        let hsps = self.hsps_mut();
        for i in 0..hsps.len() {
            if hsps[i].as_deref().is_some_and(&mut keep) {
                hsps.swap(kept, i);
                kept += 1;
            } else {
                hsps[i] = None;
            }
        }
        let removed = kept < hsps.len();
        self.hspcnt = kept as i32;
        removed
    }

}

/// The structure to contain all BLAST results for one query sequence
#[repr(C)]
#[derive(Default)]
pub struct BlastHitList {
    /// Filled size of the HSP lists array
    pub hsplist_count: i32,
    /// Maximal allowed size of the HSP lists array
    pub hsplist_max: i32,
    /// Highest of the best e-values among the HSP
    /// lists
    pub worst_evalue: f64,
    /// The lowest of the best scores among the HSP lists
    pub low_score: i32,
    /// Is this hit list already heapified?
    pub heapified: Boolean,
    /// Array of HSP lists for individual
    /// database hits
    pub hsplist_array: Option<CArray<Option<Box<BlastHSPList>>>>,
    /// Number of allocated HSP list arrays.
    pub hsplist_current: i32,
    /// Number of similar hits for the query (for mapping)
    pub num_hits: i32,
}

impl BlastHitList {
    /// The lists saved
    #[inline]
    pub fn lists(&self) -> &[Option<Box<BlastHSPList>>] {
        self.hsplist_array.as_ref().map_or(&[], |lists| &lists[..self.hsplist_count as usize])
    }

    /// The lists saved
    pub fn lists_mut(&mut self) -> &mut [Option<Box<BlastHSPList>>] {
        let n = self.hsplist_count as usize;
        self.hsplist_array.as_mut().map_or(&mut [], |lists| &mut lists[..n])
    }

    /// The array, for functions that take pointers
    #[inline]
    pub fn lists_ptr(&self) -> *mut *mut BlastHSPList {
        // Safety: that is what it is in memory, for the lists as well
        unsafe { (&raw const self.hsplist_array).cast::<*mut *mut BlastHSPList>().read() }
    }

    /// Makes room for `allocated` lists, as realloc()
    pub fn reallocate(&mut self, allocated: i32) {
        let mut lists: CArray<Option<Box<BlastHSPList>>> = CArray::with_defaults(allocated as usize);
        for (new, old) in lists.iter_mut().zip(self.lists_mut()) {
            *new = old.take();
        }
        self.hsplist_array = Some(lists);
        self.hsplist_current = allocated;
    }

}

/// The structure to contain all BLAST results, for multiple queries
#[repr(C)]
#[derive(Default)]
pub struct BlastHSPResults {
    /// Number of query sequences
    pub num_queries: i32,
    /// Array of results for individual
    /// query sequences
    pub hitlist_array: Option<CArray<Option<Box<BlastHitList>>>>,
}

impl BlastHSPResults {
    /// The hit list of each query
    #[inline]
    pub fn hit_lists(&self) -> &[Option<Box<BlastHitList>>] {
        self.hitlist_array.as_deref().unwrap_or(&[])
    }

    /// The hit list of each query
    pub fn hit_lists_mut(&mut self) -> &mut [Option<Box<BlastHitList>>] {
        self.hitlist_array.as_deref_mut().unwrap_or(&mut [])
    }

    /// The array, for functions that take pointers
    #[inline]
    pub fn hit_lists_ptr(&self) -> *mut *mut BlastHitList {
        // Safety: that is what it is in memory, for the lists as well
        unsafe { (&raw const self.hitlist_array).cast::<*mut *mut BlastHitList>().read() }
    }
}

/// By how much should the chunks of a subject sequence overlap if it is
/// too long and has to be split
pub const DBSEQ_CHUNK_OVERLAP: i32 = 100;

// ===== src/algo/blast/core/blast_hits.c =====

pub extern "C-unwind" fn get_prelim_hitlist_size(
    hitlist_size: i32,
    composition_based_stats: i32,
    gapped_calculation: Boolean,
) -> i32 {
    let mut prelim_hitlist_size: i32 = hitlist_size;
    let adaptive_cbs_env: bool = getenv("ADAPTIVE_CBS").is_some();
    if composition_based_stats != 0 {
        if adaptive_cbs_env {
            if hitlist_size < 1000 {
                prelim_hitlist_size = MAX(prelim_hitlist_size + 1000, 1500);
            } else {
                prelim_hitlist_size = prelim_hitlist_size * 2 + 50;
            }
        } else {
            if hitlist_size <= 500 {
                prelim_hitlist_size = 1050;
            } else {
                prelim_hitlist_size = prelim_hitlist_size * 2 + 50;
            }
        }
    } else if gapped_calculation != 0 {
        prelim_hitlist_size = MIN(MAX(2 * prelim_hitlist_size, 10), prelim_hitlist_size + 50);
    }
    prelim_hitlist_size
}

/// Sets up small structures used by blast_hit.c for saving HSPs.
/// @param hit_options field hitlist_size and hsp_num_max needed, a pointer to
///      this structure will be stored on resulting structure.[in]
/// @param ext_options field compositionBasedStats needed here. [in]
/// @param scoring_options gapped_calculation needed here. [in]
/// @param retval the allocated SBlastHitsParameters*
/// @return zero on success, 1 on NULL parameter, 2 if calloc fails.
pub extern "C-unwind" fn s_blast_hits_parameters_new(
    hit_options: Option<&BlastHitSavingOptions>,
    ext_options: Option<&BlastExtensionOptions>,
    scoring_options: Option<&BlastScoringOptions>,
    retval: &mut Option<Box<SBlastHitsParameters>>,
) -> i16 {
    *retval = None;

    let (Some(hit_options), Some(ext_options), Some(scoring_options)) = (hit_options, ext_options, scoring_options) else {
        return 1;
    };

    *retval = Some(Box::new(SBlastHitsParameters {
        prelim_hitlist_size: get_prelim_hitlist_size(
            (*hit_options).hitlist_size,
            ext_options.composition_based_stats,
            scoring_options.gapped_calculation,
        ),
        hsp_num_max: blast_hsp_num_max(scoring_options.gapped_calculation, &*hit_options),
    }));

    0
}

/// Functions manipulating BlastHSP's
pub extern "C-unwind" fn blast_hsp_new() -> Box<BlastHSP> {
    Box::default()
}

/// Comments in blast_hits.h
pub extern "C-unwind" fn blast_hsp_init(
    query_start: i32,
    query_end: i32,
    subject_start: i32,
    subject_end: i32,
    query_gapped_start: i32,
    subject_gapped_start: i32,
    query_context: i32,
    query_frame: i16,
    subject_frame: i16,
    score: i32,
    gap_edit: Option<&mut Option<Box<GapEditScript>>>,
    ret_hsp: &mut Option<Box<BlastHSP>>,
) -> i16 {
    let mut new_hsp = blast_hsp_new();

    new_hsp.query.offset = query_start;
    new_hsp.subject.offset = subject_start;
    new_hsp.query.end = query_end;
    new_hsp.subject.end = subject_end;
    new_hsp.query.gapped_start = query_gapped_start;
    new_hsp.subject.gapped_start = subject_gapped_start;
    new_hsp.context = query_context;
    new_hsp.query.frame = query_frame;
    new_hsp.subject.frame = subject_frame;
    new_hsp.score = score;
    if let Some(gap_edit) = gap_edit {
        /* If this is non-NULL transfer ownership. */
        new_hsp.gap_info = gap_edit.take();
    }

    *ret_hsp = Some(new_hsp);

    0
}

pub extern "C-unwind" fn blast_hsp_mapping_info_new() -> Box<BlastHSPMappingInfo> {
    Box::default()
}

/// Calculated the number of HSPs that should be saved.
/// @param gapped_calculation ungapped if false [in]
/// @param options HitSavingoptions object [in]
/// @return number of HSPs to save.
pub extern "C-unwind" fn blast_hsp_num_max(
    _gapped_calculation: Boolean,
    options: &BlastHitSavingOptions,
) -> i32 {
    let mut retval: i32 = 0;

    /* per-subject HSP limits do not apply to gapped searches; JIRA SB-616 */
    if options.hsp_num_max <= 0 {
        retval = INT4_MAX;
    } else {
        retval = options.hsp_num_max;
    }

    retval
}

/// Copies all contents of a BlastHSP structure. Used in PHI BLAST for splitting
/// results corresponding to different pattern occurrences in query.
/// @param hsp Original HSP [in]
/// @return New HSP, copied from the original.
pub extern "C-unwind" fn s_blast_hsp_copy(hsp: &BlastHSP) -> Box<BlastHSP> {
    let mut new_hsp = None;
    /* Do not pass the edit script, because we don't want to tranfer
    ownership. */
    blast_hsp_init(
        hsp.query.offset,
        hsp.query.end,
        hsp.subject.offset,
        hsp.subject.end,
        hsp.query.gapped_start,
        hsp.subject.gapped_start,
        hsp.context,
        hsp.query.frame,
        hsp.subject.frame,
        hsp.score,
        None,
        &mut new_hsp,
    );
    let mut new_hsp = new_hsp.unwrap();
    new_hsp.evalue = hsp.evalue;
    new_hsp.num = hsp.num;
    new_hsp.num_ident = hsp.num_ident;
    new_hsp.bit_score = hsp.bit_score;
    new_hsp.comp_adjustment_method = hsp.comp_adjustment_method;
    if hsp.gap_info.is_some() {
        new_hsp.gap_info = gap_edit_script_dup(hsp.gap_info.as_deref());
    }

    /* Copy this HSP's pattern data. */
    new_hsp.pat_info = (&hsp.pat_info).clone();
    new_hsp
}

/// Make a deep copy of an HSP
pub extern "C-unwind" fn blast_hsp_clone(hsp: Option<&BlastHSP>) -> Option<Box<BlastHSP>> {
    let Some(hsp) = hsp else {
        return None;
    };

    let mut retval = blast_hsp_new();
    retval.score = hsp.score;
    retval.num_ident = hsp.num_ident;
    retval.query = hsp.query;
    retval.subject = hsp.subject;
    retval.context = hsp.context;
    retval.evalue = hsp.evalue;
    retval.bit_score = hsp.bit_score;
    retval.num = hsp.num;
    retval.comp_adjustment_method = hsp.comp_adjustment_method;
    retval.num_positives = hsp.num_positives;

    /* copy gapped traceback */
    if hsp.gap_info.is_some() {
        retval.gap_info = gap_edit_script_dup(hsp.gap_info.as_deref());
        if retval.gap_info.is_none() {
            return None;
        }
    }

    /* copy short read mapping data */
    if let Some(old) = &hsp.map_info {
        let mut info = blast_hsp_mapping_info_new();
        info.edits = jumper_edits_block_dup(old.edits.as_deref());
        if info.edits.is_none() {
            return None;
        }
        info.left_edge = old.left_edge;
        info.right_edge = old.right_edge;

        if let Some(old) = &old.subject_overhangs {
            let mut copy: Box<SequenceOverhangs> = Box::default();

            if old.left.is_some() && old.left_len > 0 {
                copy.left_len = old.left_len;
                copy.left = Some(CArray::from(&old.left()[..old.left_len as usize]));
            }

            if old.right.is_some() && old.right_len > 0 {
                copy.right_len = old.right_len;
                copy.right = Some(CArray::from(&old.right()[..old.right_len as usize]));
            }

            info.subject_overhangs = Some(copy);
        }
        retval.map_info = Some(info);
    }

    /* copy phi-blast pattern data */
    retval.pat_info = (&hsp.pat_info).clone();

    Some(retval)
}

/// Count the number of occurrences of pattern in sequence, which
/// do not overlap by more than half the pattern match length.
/// @param query_info Query information structure, containing pattern info. [in]
pub extern "C-unwind" fn phi_blast_get_effective_number_of_patterns(query_info: &BlastQueryInfo) -> i32 {
    let mut last_effective_occurrence: i32; /*last nonoverlapping occurrence*/
    let mut count: i32; /* Count of effective (nonoverlapping) occurrences */

    let pat_info = query_info.pattern_info.as_ref().unwrap();

    if pat_info.num_patterns <= 1 {
        return pat_info.num_patterns;
    }

    /* Minimal length of a pattern is saved in the length adjustment field. */
    let min_pattern_length: i32 = query_info.contexts()[0].length_adjustment;

    count = 1;
    last_effective_occurrence = pat_info.occurrences[0].offset;
    for occurrence in &pat_info.occurrences[1..pat_info.num_patterns as usize] {
        if (occurrence.offset - last_effective_occurrence) * 2 > min_pattern_length {
            last_effective_occurrence = occurrence.offset;
            count += 1;
        }
    }

    count
}

/// Calculate e-value for an HSP found by PHI BLAST.
/// @param hsp An HSP found by PHI BLAST [in]
/// @param sbp Scoring block with statistical parameters [in]
/// @param query_info Structure containing information about pattern counts [in]
/// @param pattern_blk Structure containing counts of PHI pattern hits [in]
pub extern "C-unwind" fn s_hspphi_get_evalue(
    hsp: &mut BlastHSP,
    sbp: &BlastScoreBlk,
    query_info: &BlastQueryInfo,
    pattern_blk: &SPHIPatternSearchBlk,
) {
    let param_c: f64;
    let lambda: f64;


    let kbp = sbp.kbp().and_then(|kbp| karlin_blk_of(kbp, 0)).expect("a pattern search has statistics");
    param_c = kbp.param_c;
    lambda = kbp.lambda;

    /* We have the actual number of occurrences of pattern in db. */
    hsp.evalue = param_c
        * (1.0 + lambda * hsp.score as f64)
        * phi_blast_get_effective_number_of_patterns(query_info) as f64
        * pattern_blk.num_patterns_db as f64
        * exp(-lambda * hsp.score as f64);
}

/// The residues of a subject, of which there may be only a part: of a long one only the surroundings of a hit are translated.
/// Offsets are those in the whole sequence.
#[derive(Clone, Copy, Default)]
pub struct SubjectPart<'a> {
    residues: &'a [u8],
    /// Offset of the first of them, which is -1 for the sentinel before a sequence
    first: i32,
}

impl<'a> From<&'a [u8]> for SubjectPart<'a> {
    fn from(residues: &'a [u8]) -> Self {
        SubjectPart { residues, first: 0 }
    }
}

impl<'a> SubjectPart<'a> {
    /// What begins at this offset
    pub fn after(self, offset: i32) -> &'a [u8] {
        &self.residues[(offset - self.first) as usize..]
    }

    /// Those of the residues from one offset to before another that the memory has: a translated part of a sequence has a fence where
    /// it ends, and the rest is missing
    pub fn part(self, from: i32, to: i32) -> &'a [u8] {
        let at = |offset: i32| ((offset - self.first).max(0) as usize).min(self.residues.len());
        &self.residues[at(from)..at(to)]
    }

    /// The residue at this offset, which the memory has
    #[inline(always)]
    pub fn at(self, offset: i32) -> u8 {
        self.residues[(offset - self.first) as usize]
    }

    /// The residue at this offset, if the memory has it
    pub fn get(self, offset: i32) -> Option<u8> {
        self.residues.get(usize::try_from(offset - self.first).ok()?).copied()
    }

    /// The same residues with offsets from this one on, which may be after some of them
    pub fn shifted(self, offset: i32) -> Self {
        SubjectPart { residues: self.residues, first: self.first - offset }
    }

    pub fn is_empty(self) -> bool {
        self.residues.is_empty()
    }

    /// Where the sequence would begin, which may be before the memory: for the alignments, which read through raw pointers
    pub fn as_ptr(self) -> *const u8 {
        self.residues.as_ptr().wrapping_offset(-(self.first as isize))
    }
}

/// Update HSP data after reevaluation with ambiguities. In particular this
/// function calculates number of identities and checks if the percent identity
/// criterion is satisfied.
/// @param hsp HSP to update [in] [out]
/// @param gapped Is this a gapped search? [in]
/// @param cutoff_score Cutoff score for saving the HSP [in]
/// @param score New score [in]
/// @param query_start Start of query sequence [in]
/// @param subject_start Start of subject sequence [in]
/// @param best_q_start Pointer to start of the new alignment in query [in]
/// @param best_q_end Pointer to end of the new alignment in query [in]
/// @param best_s_start Pointer to start of the new alignment in subject [in]
/// @param best_s_end Pointer to end of the new alignment in subject [in]
/// @param best_start_esp_index index of the edit script array where the new alignment
///                       starts. [in]
/// @param best_end_esp_index index in the edit script array where the new alignment
///                     ends. [in]
/// @param best_end_esp_num Number of edit operations in the last edit script,
///                         that are included in the alignment. [in]
/// @return TRUE if HSP is scheduled to be deleted.
pub fn s_update_reevaluated_hsp(
    hsp: &mut BlastHSP,
    gapped: Boolean,
    cutoff_score: i32,
    score: i32,
    best_q_start: i32,
    best_q_end: i32,
    best_s_start: i32,
    best_s_end: i32,
    best_start_esp_index: i32,
    best_end_esp_index: i32,
    best_end_esp_num: i32,
) -> Boolean {
    let mut delete_hsp: Boolean = TRUE;

    hsp.score = score;

    if hsp.score >= cutoff_score {
        /* Update all HSP offsets. */
        hsp.query.offset = best_q_start;
        hsp.query.end = best_q_end;
        hsp.subject.offset = best_s_start;
        hsp.subject.end = best_s_end;

        if gapped != 0 {
            let mut last_num: i32 = hsp.gaps().size() - 1;
            if best_end_esp_index != last_num || best_start_esp_index > 0 {
                let mut esp_temp: Option<Box<GapEditScript>> =
                    gap_edit_script_new(best_end_esp_index - best_start_esp_index + 1);
                if let Some(esp_temp) = &mut esp_temp {
                    gap_edit_script_partial_copy(
                        esp_temp,
                        0,
                        hsp.gaps(),
                        best_start_esp_index,
                        best_end_esp_index,
                    );
                }
                hsp.gap_info = esp_temp;
            }
            last_num = hsp.gaps().size() - 1;
            hsp.gaps_mut().num_mut()[last_num as usize] = best_end_esp_num;
            debug_assert!(best_end_esp_num >= 0);
        }
        delete_hsp = FALSE;
    }

    delete_hsp
}

/// Reevaluate the HSP's score and percent identity after taking
/// into account the ambiguity information. Used only for blastn after a greedy
/// gapped extension with traceback. This function can remove part of the
/// alignment at either end, if its score becomes negative after reevaluation.
/// Traceback is also adjusted in that case.
/// @param hsp The HSP structure [in] [out]
/// @param query_start Pointer to the start of the query sequence [in]
/// @param query_length Length of the query sequence [in]
/// @param subject_start Pointer to the start of the subject sequence [in]
/// @param subject_length Length of the subject sequence [in]
/// @param hit_params Hit saving parameters containing score cut-off [in]
/// @param score_params Scoring parameters [in]
/// @param sbp Score block with Karlin-Altschul parameters [in]
/// @return Should this HSP be deleted after the score reevaluation?
pub fn blast_hsp_reevaluate_with_ambiguities_gapped(
    hsp: &mut BlastHSP,
    q: &[u8],
    qlen: i32,
    s: &[u8],
    slen: i32,
    hit_params: &BlastHitSavingParameters,
    score_params: &BlastScoringParameters,
    sbp: &BlastScoreBlk,
) -> Boolean {
    let mut sum: i32;
    let mut score: i32;
    let gap_open: i32;
    let gap_extend: i32;
    let mut index: i32; /* loop index */
    let mut qp: i32;
    let mut sp: i32;
    let mut ext: i32;

    let mut best_start_esp_index: i32 = 0;
    let mut best_end_esp_index: i32 = 0;
    let mut current_start_esp_index: i32 = 0;
    let mut best_end_esp_num: i32 = 0;

    let mut best_q_start: i32; /* Start of the best scoring part in query. */
    let mut best_s_start: i32; /* Start of the best scoring part in subject. */
    let mut best_q_end: i32; /* End of the best scoring part in query. */
    let mut best_s_end: i32; /* End of the best scoring part in subject. */

    /* Start of the current part of the alignment in
    query. */
    let mut current_q_start: i32;
    /* Start of the current part of the alignment in
    subject. */
    let mut current_s_start: i32;

    let mut query: i32;
    let mut subject: i32;
    let matrix: &[ScoreRow];
    let mut factor: i16 = 1;
    let k_residue_mask: u8 = 0x0f;
    let cutoff_score: i32 = (&hit_params.cutoffs)[hsp.context as usize].cutoff_score;

    matrix = &score_matrix(sbp).data;

    /* For a non-affine greedy case, calculate the real value of the gap
    extension penalty. Multiply all scores by 2 if it is not integer. */
    if score_params.gap_open == 0 && score_params.gap_extend == 0 {
        if score_params.reward as i32 % 2 == 1 {
            factor = 2;
        }
        gap_open = 0;
        gap_extend = (score_params.reward as i32 - 2 * score_params.penalty as i32) * factor as i32 / 2;
    } else {
        gap_open = score_params.gap_open;
        gap_extend = score_params.gap_extend;
    }

    query = hsp.query.offset;
    subject = hsp.subject.offset;
    score = 0;
    sum = 0;

    /* Point all pointers to the beginning of the alignment. */
    current_q_start = query;
    best_q_end = current_q_start;
    best_q_start = best_q_end;
    current_s_start = subject;
    best_s_end = current_s_start;
    best_s_start = best_s_end;
    /* There are no previous edit scripts at the beginning. */
    best_end_esp_num = -1;
    let Some(esp) = &mut hsp.gap_info else {
        return TRUE;
    };
    let (op_type, num) = esp.arrays();
    index = 0;
    while index < op_type.len() as i32 {
        let mut op_index: i32 = 0; /* Index of an operation within a single edit script. */
        op_index = 0;
        while op_index < num[index as usize] {
            /* Process substitutions one operation at a time, full gaps in one step. */
            if op_type[index as usize] == eGapAlignSub {
                sum +=
                    factor as i32 * matrix[(q[query as usize] & k_residue_mask) as usize][s[subject as usize] as usize];
                query += 1;
                subject += 1;
                op_index += 1;
            } else if op_type[index as usize] == eGapAlignDel {
                sum -= gap_open + gap_extend * num[index as usize];
                subject += num[index as usize];
                op_index += num[index as usize];
            } else if op_type[index as usize] == eGapAlignIns {
                sum -= gap_open + gap_extend * num[index as usize];
                query += num[index as usize];
                op_index += num[index as usize];
            }

            if sum < 0 {
                /* Point current edit script chain start to the new place.
                If we are in the middle of an edit script, reduce its length and
                point operation index to the beginning of a modified edit script;
                if we are at the end, move to the next edit script. */
                if op_index < num[index as usize] {
                    num[index as usize] -= op_index;
                    current_start_esp_index = index;
                    op_index = 0;
                } else {
                    current_start_esp_index = index + 1;
                }
                /* Set sum to 0, to start a fresh count. */
                sum = 0;
                /* Set current starting positions in sequences to the new start. */
                current_q_start = query;
                current_s_start = subject;

                /* If score has passed the cutoff at some point, leave the best score
                and edit scripts positions information untouched, otherwise reset
                the best score to 0 and point the best edit script positions to
                the new start. */
                if score < cutoff_score {
                    /* Start from new offset; discard all previous information. */
                    best_q_start = query;
                    best_s_start = subject;
                    score = 0;

                    /* Set best start and end edit script pointers to new start. */
                    best_start_esp_index = current_start_esp_index;
                    best_end_esp_index = current_start_esp_index;
                }
            /* break; */
            /* start on next GapEditScript. */
            } else if sum > score {
                /* Remember this point as the best scoring end point, and the current
                start of the alignment as the start of the best alignment. */
                score = sum;

                best_q_start = current_q_start;
                best_s_start = current_s_start;
                best_q_end = query;
                best_s_end = subject;

                best_start_esp_index = current_start_esp_index;
                best_end_esp_index = index;
                best_end_esp_num = op_index;
            }
        }
        index += 1;
    } /* loop on edit scripts */

    score /= factor as i32;

    if best_start_esp_index < op_type.len() as i32 && best_end_esp_index < op_type.len() as i32 {
        /* post processing: try to extend further */
        debug_assert!(op_type[best_start_esp_index as usize] == eGapAlignSub);
        debug_assert!(op_type[best_end_esp_index as usize] == eGapAlignSub);

        qp = best_q_start;
        sp = best_s_start;
        ext = 0;
        while qp > 0
            && sp > 0
            && {
                qp -= 1;
                sp -= 1;
                q[qp as usize] == s[sp as usize]
            }
            && q[qp as usize] < 4
        {
            ext += 1;
        }
        best_q_start -= ext;
        best_s_start -= ext;
        num[best_start_esp_index as usize] += ext;
        if best_end_esp_index == best_start_esp_index {
            best_end_esp_num += ext;
        }
        score += ext * score_params.reward as i32;

        qp = best_q_end;
        sp = best_s_end;
        ext = 0;
        while qp < qlen
            && sp < slen
            && q[qp as usize] < 4
            && q[qp as usize] == s[sp as usize]
        {
            qp += 1;
            sp += 1;
            ext += 1;
        }
        best_q_end += ext;
        best_s_end += ext;
        num[best_end_esp_index as usize] += ext;
        best_end_esp_num += ext;
        score += ext * score_params.reward as i32;
    }

    /* Update HSP data. */
    s_update_reevaluated_hsp(
        hsp,
        TRUE,
        cutoff_score,
        score,
        best_q_start,
        best_q_end,
        best_s_start,
        best_s_end,
        best_start_esp_index,
        best_end_esp_index,
        best_end_esp_num,
    )
}

/// Update HSP data after reevaluation with ambiguities for an ungapped search.
/// In particular this function calculates number of identities and checks if the
/// percent identity criterion is satisfied.
/// @param hsp HSP to update [in] [out]
/// @param cutoff_score Cutoff score for saving the HSP [in]
/// @param score New score [in]
/// @param query_start Start of query sequence [in]
/// @param subject_start Start of subject sequence [in]
/// @param best_q_start Pointer to start of the new alignment in query [in]
/// @param best_q_end Pointer to end of the new alignment in query [in]
/// @param best_s_start Pointer to start of the new alignment in subject [in]
/// @param best_s_end Pointer to end of the new alignment in subject [in]
/// @return TRUE if HSP is scheduled to be deleted.
pub fn s_update_reevaluated_hsp_ungapped(
    hsp: &mut BlastHSP,
    cutoff_score: i32,
    score: i32,
    best_q_start: i32,
    best_q_end: i32,
    best_s_start: i32,
    best_s_end: i32,
) -> Boolean {
    s_update_reevaluated_hsp(
        hsp,
        FALSE,
        cutoff_score,
        score,
        best_q_start,
        best_q_end,
        best_s_start,
        best_s_end,
        0,
        0,
        0,
    )
}

/// Reevaluate the HSP's score and percent identity after taking into
/// account the ambiguity information. Used for ungapped searches with
/// nucleotide database (blastn, tblastn, tblastx).
/// @param hsp The HSP structure [in] [out]
/// @param query_start Pointer to the start of the query sequence [in]
/// @param subject_start Pointer to the start of the subject sequence [in]
/// @param word_params Initial word parameters with ungapped cutoff score [in]
/// @param sbp Score block with Karlin-Altschul parameters [in]
/// @param translated Are sequences protein (with a translated subject)? [in]
/// @return Should this HSP be deleted after the score reevaluation?
pub fn blast_hsp_reevaluate_with_ambiguities_ungapped(
    hsp: &mut BlastHSP,
    query_start: &[u8],
    subject_start: SubjectPart,
    word_params: &BlastInitialWordParameters,
    sbp: &BlastScoreBlk,
    translated: Boolean,
) -> Boolean {
    let mut sum: i32;
    let mut score: i32;
    let matrix: &[ScoreRow];
    let mut query: i32;
    let mut subject: i32;
    let mut best_q_start: i32;
    let mut best_s_start: i32;
    let mut best_q_end: i32;
    let mut best_s_end: i32;
    let mut current_q_start: i32;
    let mut current_s_start: i32;
    let mut index: i32;
    let k_residue_mask: u8 = (if translated != 0 { 0xff } else { 0x0f }) as u8;
    let hsp_length: i32 = hsp.query.end - hsp.query.offset;
    let cutoff_score: i32 = (&word_params.cutoffs)[hsp.context as usize].cutoff_score;

    matrix = &score_matrix(sbp).data;

    query = hsp.query.offset;
    subject = hsp.subject.offset;
    score = 0;
    sum = 0;
    current_q_start = query;
    best_q_end = current_q_start;
    best_q_start = best_q_end;
    current_s_start = subject;
    best_s_end = current_s_start;
    best_s_start = best_s_end;

    let query_residues = &query_start[query as usize..][..hsp_length as usize];
    let subject_residues = &subject_start.after(subject)[..hsp_length as usize];
    index = 0;
    while index < hsp_length {
        sum += matrix[(query_residues[index as usize] & k_residue_mask) as usize][subject_residues[index as usize] as usize];
        query += 1;
        subject += 1;
        if sum < 0 {
            /* Start from new offset */
            sum = 0;
            current_q_start = query;
            current_s_start = subject;
            /* If previous top score never reached the cutoff, discard the front
            part of the alignment completely. Otherwise keep pointer to the
            top-scoring front part. */
            if score < cutoff_score {
                best_q_end = query;
                best_q_start = best_q_end;
                best_s_end = subject;
                best_s_start = best_s_end;
                score = 0;
            }
        } else if sum > score {
            /* Remember this point as the best scoring end point */
            score = sum;
            best_q_end = query;
            best_s_end = subject;
            /* Set start of alignment to the current start, dismissing the
            previous top-scoring piece. */
            best_q_start = current_q_start;
            best_s_start = current_s_start;
        }
        index += 1;
    }

    /* Update HSP data. */
    s_update_reevaluated_hsp_ungapped(
        hsp,
        cutoff_score,
        score,
        best_q_start,
        best_q_end,
        best_s_start,
        best_s_end,
    )
}

/// Calculate number of identities in a regular HSP.
/// @param query The query sequence [in]
/// @param subject The uncompressed subject sequence [in]
/// @param hsp All information about the HSP [in]
/// @param num_ident_ptr Number of identities [out]
/// @param align_length_ptr The alignment length, including gaps [out]
/// @param sbp Blast score blk [in]
/// @param num_pos_ptr Number of Positives [out]
/// @return 0 on success, -1 on invalid parameters or error
pub fn s_blast_hsp_get_num_identities_and_positives(
    query: &[u8],
    subject: SubjectPart,
    hsp: &BlastHSP,
    num_ident_ptr: &mut i32,
    align_length_ptr: Option<&mut i32>,
    sbp: Option<&BlastScoreBlk>,
    num_pos_ptr: Option<&mut i32>,
) -> i16 {
    let mut num_ident: i32;
    let mut align_length: i32;
    let q_off: i32;
    let s_off: i32;
    let mut q: &[u8];
    let mut s: &[u8];
    let q_length: i32 = hsp.query.end - hsp.query.offset;
    let s_length: i32 = hsp.subject.end - hsp.subject.offset;
    let mut matrix: Option<&[ScoreRow]> = None;
    let mut num_pos: i32 = 0;

    q_off = hsp.query.offset;
    s_off = hsp.subject.offset;

    if subject.is_empty() || query.is_empty() {
        return -1;
    }

    q = &query[q_off as usize..];
    s = subject.after(s_off);

    num_ident = 0;
    align_length = 0;

    if let Some(sbp) = sbp {
        if sbp.protein_alphabet != 0 {
            matrix = Some(&score_matrix(sbp).data);
        }
    }

    if let Some(esp) = &hsp.gap_info {
        let mut index: i32;
        let (op_type, num) = (esp.op_type(), esp.num());
        index = 0;
        while index < op_type.len() as i32 {
            align_length += num[index as usize];
            match op_type[index as usize] {
                eGapAlignSub => {
                    let (q_part, s_part): (&[u8], &[u8]);
                    (q_part, q) = q.split_at(num[index as usize] as usize);
                    (s_part, s) = s.split_at(num[index as usize] as usize);
                    for (&q, &s) in q_part.iter().zip(s_part) {
                        if q == s {
                            num_ident += 1;
                        } else if let Some(matrix) = matrix {
                            if matrix[q as usize][s as usize] > 0 {
                                num_pos += 1;
                            }
                        }
                    }
                }
                eGapAlignDel => {
                    s = &s[num[index as usize] as usize..];
                }
                eGapAlignIns => {
                    q = &q[num[index as usize] as usize..];
                }
                _ => {
                    s = &s[num[index as usize] as usize..];
                    q = &q[num[index as usize] as usize..];
                }
            }
            index += 1;
        }
    } else {
        /* Ungapped case. Check that lengths are the same in query and subject,
        then count number of matches. */
        if q_length != s_length {
            return -1;
        }
        align_length = q_length;
        for (&q, &s) in q[..align_length as usize].iter().zip(&s[..align_length as usize]) {
            if q == s {
                num_ident += 1;
            } else if let Some(matrix) = matrix {
                if matrix[q as usize][s as usize] > 0 {
                    num_pos += 1;
                }
            }
        }
    }

    if let Some(align_length_ptr) = align_length_ptr {
        *align_length_ptr = align_length;
    }
    *num_ident_ptr = num_ident;

    if let (Some(_), Some(num_pos_ptr)) = (matrix, num_pos_ptr) {
        *num_pos_ptr = num_pos + num_ident;
    }

    0
}

/// Calculate number of identities in an HSP for an out-of-frame alignment.
/// @param query The query sequence [in]
/// @param subject The uncompressed subject sequence [in]
/// @param hsp All information about the HSP [in]
/// @param program BLAST program (blastx or tblastn) [in]
/// @param num_ident_ptr Number of identities [out]
/// @param align_length_ptr The alignment length, including gaps [out]
/// @param sbp Blast score blk [in]
/// @param num_pos_ptr Number of Positives [out]
/// @return 0 on success, -1 on invalid parameters or error
pub fn s_blast_hsp_get_oof_num_identities_and_positives(
    query: &[u8],
    subject: SubjectPart,
    hsp: &BlastHSP,
    program: EBlastProgramType,
    num_ident_ptr: &mut i32,
    align_length_ptr: Option<&mut i32>,
    sbp: Option<&BlastScoreBlk>,
    num_pos_ptr: Option<&mut i32>,
) -> i16 {
    let mut num_ident: i32;
    let mut align_length: i32;
    let mut index: i32;
    let protein: &[u8];
    /* with offsets from the start of the HSP: a shift of the frame there goes back to before it, which can be the 0 before a sequence */
    let nucleotide: SubjectPart;
    let mut q: i32 = 0; /* in the protein */
    let mut s: i32 = 0; /* in the mixed-frame sequence */
    let mut matrix: Option<&[ScoreRow]> = None;
    let mut num_pos: i32 = 0;

    let Some(esp) = &hsp.gap_info else {
        return -1;
    };
    if subject.is_empty() || query.is_empty() {
        return -1;
    }
    let (op_type, num) = (esp.op_type(), esp.num());

    if let Some(sbp) = sbp {
        if sbp.protein_alphabet != 0 {
            matrix = Some(&score_matrix(sbp).data);
        }
    }

    if program == eBlastTypeTblastn || program == eBlastTypeRpsTblastn {
        protein = &query[hsp.query.offset as usize..];
        nucleotide = subject.shifted(hsp.subject.offset);
    } else {
        nucleotide = SubjectPart::from(query).shifted(hsp.query.offset);
        protein = subject.after(hsp.subject.offset);
    }
    num_ident = 0;
    align_length = 0;

    index = 0;
    while index < op_type.len() as i32 {
        let mut i: i32;
        match op_type[index as usize] {
            eGapAlignSub => {
                /* Substitution */
                align_length += num[index as usize];
                i = 0;
                while i < num[index as usize] {
                    let (q_residue, s_residue) = (protein[q as usize], nucleotide.get(s).unwrap_or(0));
                    if q_residue == s_residue {
                        num_ident += 1;
                    } else if let Some(matrix) = matrix {
                        if matrix[q_residue as usize][s_residue as usize] > 0 {
                            num_pos += 1;
                        }
                    }
                    q += 1;
                    s += CODON_LENGTH;
                    i += 1;
                }
            }
            eGapAlignIns => {
                /* Insertion */
                align_length += num[index as usize];
                s += num[index as usize] * CODON_LENGTH;
            }
            eGapAlignDel => {
                /* Deletion */
                align_length += num[index as usize];
                q += num[index as usize];
            }
            eGapAlignDel2 => {
                /* Gap of two nucleotides. */
                s -= 2;
            }
            eGapAlignDel1 => {
                /* Gap of one nucleotide. */
                s -= 1;
            }
            eGapAlignIns1 => {
                /* Insertion of one nucleotide. */
                s += 1;
            }
            eGapAlignIns2 => {
                /* Insertion of two nucleotides. */
                s += 2;
            }
            _ => {
                s += num[index as usize] * CODON_LENGTH;
                q += num[index as usize];
            }
        }
        index += 1;
    }

    if let Some(align_length_ptr) = align_length_ptr {
        *align_length_ptr = align_length;
    }
    *num_ident_ptr = num_ident;

    if let (Some(_), Some(num_pos_ptr)) = (matrix, num_pos_ptr) {
        *num_pos_ptr = num_pos + num_ident;
    }

    0
}

/// Calculate number of identities in an HSP and set the BlastHSP::num_ident
/// field (unconditionally)
/// @param query The query sequence [in]
/// @param subject The uncompressed subject sequence [in]
/// @param hsp All information about the HSP, the output of this function will
/// be stored in its num_ident field [in|out]
/// @param score_options Scoring options [in]
/// @param align_length_ptr The alignment length, including gaps (optional) [out]
/// @return 0 on success, -1 on invalid parameters or error
pub fn blast_hsp_get_num_identities(
    query: &[u8],
    subject: SubjectPart,
    hsp: &mut BlastHSP,
    score_options: &BlastScoringOptions,
    align_length_ptr: Option<&mut i32>,
) -> i16 {
    let retval: i16;
    let mut num_ident = hsp.num_ident;

    /* Calculate alignment length and number of identical letters.
    Do not get the number of identities if the query is not available */
    if score_options.is_ooframe != 0 {
        retval = s_blast_hsp_get_oof_num_identities_and_positives(
            query,
            subject,
            hsp,
            score_options.program_number,
            &mut num_ident,
            align_length_ptr,
            None,
            None,
        );
    } else {
        retval = s_blast_hsp_get_num_identities_and_positives(
            query,
            subject,
            hsp,
            &mut num_ident,
            align_length_ptr,
            None,
            None,
        );
    }
    hsp.num_ident = num_ident;

    retval
}

/// Calculate number of identities and positives in an HSP and set the
///  BlastHSP::num_ident  and BlastHSP::num_positives fields
/// @param query The query sequence [in]
/// @param subject The uncompressed subject sequence [in]
/// @param hsp All information about the HSP, the output of this function will
/// be stored in its num_ident field [in|out]
/// @param score_options Scoring options [in]
/// @param align_length_ptr The alignment length, including gaps (optional) [out]
/// @param sbp Score blk containing the matrix for counting positives [in]
/// @return 0 on success, -1 on invalid parameters or error
pub fn blast_hsp_get_num_identities_and_positives(
    query: &[u8],
    subject: SubjectPart,
    hsp: &mut BlastHSP,
    score_options: &BlastScoringOptions,
    align_length_ptr: Option<&mut i32>,
    sbp: Option<&BlastScoreBlk>,
) -> i16 {
    let retval: i16;
    let mut num_ident = hsp.num_ident;
    let mut num_positives = hsp.num_positives;

    /* Calculate alignment length and number of identical letters.
    Do not get the number of identities if the query is not available */
    if score_options.is_ooframe != 0 {
        retval = s_blast_hsp_get_oof_num_identities_and_positives(
            query,
            subject,
            hsp,
            score_options.program_number,
            &mut num_ident,
            align_length_ptr,
            sbp,
            Some(&mut num_positives),
        );
    } else {
        retval = s_blast_hsp_get_num_identities_and_positives(
            query,
            subject,
            hsp,
            &mut num_ident,
            align_length_ptr,
            sbp,
            Some(&mut num_positives),
        );
    }
    hsp.num_ident = num_ident;
    hsp.num_positives = num_positives;

    retval
}

pub extern "C-unwind" fn s_hsp_test(
    hsp: &BlastHSP,
    hit_options: &BlastHitSavingOptions,
    align_length: i32,
) -> Boolean {
    (hsp.num_ident as f64 * 100.0 < align_length as f64 * hit_options.percent_identity
        || align_length < hit_options.min_hit_length) as Boolean
}

/// Calculates number of identities and alignment lengths of an HSP via
/// Blast_HSPGetNumIdentities and determines whether this HSP should be kept or
/// deleted.
/// @param program_number Type of BLAST program [in]
/// @param hsp An HSP structure [in] [out]
/// @param query Query sequence [in]
/// @param subject Subject sequence [in]
/// @param score_options Scoring options, needed to distinguish the
///                      out-of-frame case. [in]
/// @param hit_options Hit saving options containing percent identity and
///                    HSP length thresholds.
/// @return FALSE if HSP passes the test, TRUE if it should be deleted.
pub fn blast_hsp_test_identity_and_length(
    _program_number: EBlastProgramType,
    hsp: &mut BlastHSP,
    query: &[u8],
    subject: SubjectPart,
    score_options: &BlastScoringOptions,
    hit_options: &BlastHitSavingOptions,
) -> Boolean {
    let mut align_length: i32 = 0;
    let mut delete_hsp: Boolean = FALSE;
    let mut status: i16 = 0;

    debug_assert!(!query.is_empty() && !subject.is_empty());

    status = blast_hsp_get_num_identities(query, subject, hsp, score_options, Some(&mut align_length));
    debug_assert!(status == 0);
    let _ = status; /* to pacify compiler warning */

    /* Check whether this HSP passes the percent identity and minimal hit
    length criteria, and delete it if it does not. */
    delete_hsp = s_hsp_test(&*hsp, hit_options, align_length);

    delete_hsp
}

/// Determines whether this HSP should be kept or
/// deleted.
/// @param hsp An HSP structure [in] [out]
/// @param hit_options Hit saving options containing percent identity and
///                    HSP length thresholds.
/// @param align_length alignment length including gaps
/// @return FALSE if HSP passes the test, TRUE if it should be deleted.
pub extern "C-unwind" fn blast_hsp_test(
    hsp: &BlastHSP,
    hit_options: &BlastHitSavingOptions,
    align_length: i32,
) -> Boolean {
    s_hsp_test(hsp, hit_options, align_length)
}

/// Calculate query coverage percentage of an hsp
///  @param hsp An HSP structure [in]
///  @param query_length	Length of query [in]
///  @return percentage query coverage of the input hsp
pub extern "C-unwind" fn blast_hsp_get_query_coverage(hsp: &BlastHSP, query_length: i32) -> f64 {
    let mut pct: f64 = 0.0;
    if query_length > 0 {
        pct = 100.0 * (hsp.query.end - hsp.query.offset) as f64 / query_length as f64;
        if pct < 99.0 {
            pct += 0.5;
        }
    }
    pct
}

/// Calculate query coverage percentage of an hsp
///  @param hsp An HSP structure [in]
///  @param min_query_coverage_pct Min query coverage pct for saving the hsp[in]
///  @param query_length	Length of query [in]
///  @return true if hsp's query coverage pct  < min_query_coverage_pct (delete hsp)
pub extern "C-unwind" fn blast_hsp_query_coverage_test(
    hsp: &BlastHSP,
    min_query_coverage_pct: f64,
    query_length: i32,
) -> Boolean {
    let hsp_coverage: f64 = blast_hsp_get_query_coverage(hsp, query_length);
    (hsp_coverage < min_query_coverage_pct) as Boolean
}

/// Calculate length of an HSP as length in query plus length of gaps in
/// query. If gap information is unavailable, return maximum between length in
/// query and in subject.
/// @param hsp An HSP structure [in]
/// @param length Length of this HSP [out]
/// @param gaps Total number of gaps in this HSP [out]
/// @param gap_opens Number of gap openings in this HSP [out]
pub extern "C-unwind" fn blast_hsp_calc_length_and_gaps(
    hsp: &BlastHSP,
    length_out: &mut i32,
    gaps_out: &mut i32,
    gap_opens_out: &mut i32,
) {
    let mut length: i32 = hsp.query.end - hsp.query.offset;
    let s_length: i32 = hsp.subject.end - hsp.subject.offset;
    let mut gap_opens: i32 = 0;
    let mut gaps: i32 = 0;

    if let Some(esp) = &hsp.gap_info {
        let (op_type, num) = (esp.op_type(), esp.num());
        let mut index: i32;
        index = 0;
        while index < op_type.len() as i32 {
            if op_type[index as usize] == eGapAlignDel {
                length += num[index as usize];
                gaps += num[index as usize];
                gap_opens += 1;
            } else if op_type[index as usize] == eGapAlignIns {
                gap_opens += 1;
                gaps += num[index as usize];
            }
            index += 1;
        }
    } else if s_length > length {
        length = s_length;
    }

    *length_out = length;
    *gap_opens_out = gap_opens;
    *gaps_out = gaps;
}

/// Adjust start and end of an HSP in a translated sequence segment.
/// @param segment BlastSeg structure (part of BlastHSP) [in]
/// @param seq_length Length of the full sequence [in]
/// @param start Start of the alignment in this segment in nucleotide
///              coordinates, 1-offset [out]
/// @param end End of the alignment in this segment in nucleotide
///            coordinates, 1-offset [out]
pub extern "C-unwind" fn s_blast_seg_get_translated_offsets(
    segment: &BlastSeg,
    seq_length: i32,
    start: &mut i32,
    end: &mut i32,
) {
    if segment.frame < 0 {
        *start = seq_length - CODON_LENGTH * segment.offset + segment.frame as i32;
        *end = seq_length - CODON_LENGTH * segment.end + segment.frame as i32 + 1;
    } else if segment.frame > 0 {
        *start = CODON_LENGTH * segment.offset + segment.frame as i32 - 1;
        *end = CODON_LENGTH * segment.end + segment.frame as i32 - 2;
    } else {
        *start = segment.offset + 1;
        *end = segment.end;
    }
}

/// Adjust HSP endpoint offsets according to strand/frame; return values in
/// 1-offset coordinates instead of internal 0-offset.
/// @param program Type of BLAST program [in]
/// @param hsp An HSP structure [in]
/// @param query_length Length of query [in]
/// @param subject_length Length of subject [in]
/// @param q_start Start of alignment in query [out]
/// @param q_end End of alignment in query [out]
/// @param s_start Start of alignment in subject [out]
/// @param s_end End of alignment in subject [out]
pub extern "C-unwind" fn blast_hsp_get_adjusted_offsets(
    program: EBlastProgramType,
    hsp: &BlastHSP,
    query_length: i32,
    subject_length: i32,
    q_start: &mut i32,
    q_end: &mut i32,
    s_start: &mut i32,
    s_end: &mut i32,
) {
    if hsp.gap_info.is_none() {
        *q_start = hsp.query.offset + 1;
        *q_end = hsp.query.end;
        *s_start = hsp.subject.offset + 1;
        *s_end = hsp.subject.end;
        return;
    }

    if blast_query_is_translated(program) == 0 && blast_subject_is_translated(program) == 0 {
        if hsp.query.frame != hsp.subject.frame {
            /* Blastn: if different strands, flip offsets in query; leave
            offsets in subject as they are, but change order for correct
            correspondence. */
            *q_end = query_length - hsp.query.offset;
            *q_start = *q_end - hsp.query.end + hsp.query.offset + 1;
            *s_end = hsp.subject.offset + 1;
            *s_start = hsp.subject.end;
        } else {
            *q_start = hsp.query.offset + 1;
            *q_end = hsp.query.end;
            *s_start = hsp.subject.offset + 1;
            *s_end = hsp.subject.end;
        }
    } else {
        s_blast_seg_get_translated_offsets(&hsp.query, query_length, q_start, q_end);
        s_blast_seg_get_translated_offsets(&hsp.subject, subject_length, q_start, s_end);
    }
}

/// Returns a buffer with a protein translated from nucleotide.
/// @param target_t SBlastTargetTranslation* with information about translation [in]
/// @param hsp The hit to work on [in]
/// @param translated_length length of the protein sequence [in]
pub fn blast_hsp_get_target_translation<'a>(
    target_t: &'a mut SBlastTargetTranslation,
    hsp: Option<&BlastHSP>,
    translated_length: Option<&mut i32>,
) -> SubjectPart<'a> {
    let mut context: i32 = -1;
    let start: i32;
    let stop: i32;

    let Some(hsp) = hsp else {
        return SubjectPart::default();
    };

    context = blast_frame_to_context(hsp.subject.frame, target_t.program_number);
    let range = &mut target_t.range.as_mut().unwrap()[2 * context as usize..][..2];
    start = range[0];
    stop = range[1];

    /* skip translation if full translation has already been done */
    if target_t.partial != 0 && (start != 0 || stop < target_t.subject_length / CODON_LENGTH - 3)
    {
        let k_max_translation: i32 = 99; /* Needs to be divisible by three (?) */
        let mut nucl_length: i32 = 0;
        let mut translation_length: i32 = 0;
        let mut nucl_start: i32 = 0;
        let mut nucl_end: i32 = 0;
        let mut nucl_shift: i32 = 0;
        let mut start_shift: i32 = 0;

        /* HSP coordinates are in terms of protein sequences. */
        if hsp.subject.offset < 0 {
            nucl_start = 0;
            nucl_end = target_t.subject_length;
        } else {
            nucl_start = MAX(0, 3 * hsp.subject.offset - k_max_translation);
            nucl_end = MIN(target_t.subject_length, 3 * hsp.subject.end + k_max_translation);
            /* extend to the end of the sequence if close */
            if target_t.subject_length - nucl_end <= 21 {
                nucl_end = target_t.subject_length;
            }
        }

        nucl_length = nucl_end - nucl_start;

        translation_length = 1 + nucl_length / CODON_LENGTH;
        start_shift = nucl_start / CODON_LENGTH;

        if hsp.subject.frame < 0 {
            nucl_shift = target_t.subject_length - nucl_start - nucl_length;
        } else {
            nucl_shift = nucl_start;
        }

        if start_shift < start || start_shift + translation_length > stop {
            /* needs re-translation */
            let mut length: i32 = 0; /* actual translation length */
            let nucl_seq: &[u8] = &target_t.sequence[nucl_shift as usize..][..nucl_length as usize];
            let mut nucl_seq_rev: Vec<u8> = vec![];

            range[0] = start_shift;

            if translation_length > stop - start {
                /* needs re-allocation */
                target_t.translations[context as usize] = Some(CArray::with_defaults((translation_length + 2) as usize));
            }
            let translation = target_t.translations[context as usize].as_mut().unwrap();

            if hsp.subject.frame < 0 {
                /* needs reverse sequence */
                nucl_seq_rev = get_reverse_nucl_sequence(nucl_seq);
            }

            length = blast_get_translation(
                nucl_seq,
                &nucl_seq_rev,
                nucl_length,
                hsp.subject.frame,
                translation,
                target_t.gen_code_string,
            );

            range[1] = start_shift + length;

            /* partial translation needs to be fenced */
            if hsp.subject.offset >= 0 {
                translation[0] = FENCE_SENTRY as u8;
                translation[(length + 1) as usize] = FENCE_SENTRY as u8;
            }
        }
    }
    if let Some(translated_length) = translated_length {
        *translated_length = range[1];
    }

    /* -1 as the first byte is a sentinel. */
    SubjectPart { residues: target_t.translations[context as usize].as_ref().unwrap(), first: range[0] - 1 }
}

/// Performs the translation and coordinates adjustment, if only part of the
/// subject sequence is translated for gapped alignment.
/// @param subject_blk Subject sequence structure [in]
/// @param hsp The HSP information [in] [out]
/// @param is_ooframe Return a mixed-frame sequence if TRUE [in]
/// @param gen_code_string Database genetic code [in]
/// @param translation_buffer_ptr Pointer to buffer holding the translation [out]
/// @param subject_ptr Pointer to sequence to be passed to the gapped
///                    alignment [out]
/// @param subject_length_ptr Length of the translated sequence [out]
/// @param start_shift_ptr How far is the partial sequence shifted w.r.t. the
///                        full sequence. [out]
pub fn blast_hsp_get_partial_subject_translation(
    subject_blk: &BLAST_SequenceBlk,
    hsp: &mut BlastHSP,
    is_ooframe: Boolean,
    gen_code_string: GenCodeString,
    translation_buffer_ptr: &mut Option<CArray<u8>>,
    subject_ptr: &mut *const u8,
    subject_length_ptr: &mut i32,
    start_shift_ptr: &mut i32,
) -> i16 {
    let translation_length: i32;
    let subject: *const u8;
    let mut start_shift: i32;
    let nucl_shift: i32;
    let mut status: i16 = 0;

    *translation_buffer_ptr = None;

    if is_ooframe == 0 {
        start_shift = MAX(0, 3 * hsp.subject.offset - MAX_FULL_TRANSLATION);
        translation_length =
            MIN(3 * hsp.subject.end + MAX_FULL_TRANSLATION, subject_blk.length) - start_shift;
        if hsp.subject.frame > 0 {
            nucl_shift = start_shift;
        } else {
            nucl_shift = subject_blk.length - start_shift - translation_length;
        }
        status = blast_get_partial_translation(
            &subject_blk.sequence_start[nucl_shift as usize..],
            translation_length,
            hsp.subject.frame,
            gen_code_string,
            Some(translation_buffer_ptr),
            Some(subject_length_ptr),
            None,
        ) as i16;
        /* Below, the start_shift will be used for the protein
        coordinates, so need to divide it by 3 */
        start_shift /= CODON_LENGTH;
    } else {
        let oof_end: i32;
        oof_end = subject_blk.length;

        start_shift = MAX(0, hsp.subject.offset - MAX_FULL_TRANSLATION);
        translation_length = MIN(hsp.subject.end + MAX_FULL_TRANSLATION, oof_end) - start_shift;
        if hsp.subject.frame > 0 {
            nucl_shift = start_shift;
        } else {
            nucl_shift = oof_end - start_shift - translation_length;
        }
        status = blast_get_partial_translation(
            &subject_blk.sequence_start[nucl_shift as usize..],
            translation_length,
            hsp.subject.frame,
            gen_code_string,
            None,
            Some(subject_length_ptr),
            Some(translation_buffer_ptr),
        ) as i16;
    }
    hsp.subject.offset -= start_shift;
    hsp.subject.end -= start_shift;
    hsp.subject.gapped_start -= start_shift;
    *start_shift_ptr = start_shift;

    if is_ooframe == 0 {
        subject = translation_buffer_ptr.as_ref().unwrap()[1..].as_ptr();
    } else {
        subject = translation_buffer_ptr.as_ref().unwrap()[CODON_LENGTH as usize..].as_ptr();
    }
    *subject_ptr = subject;

    status
}

/// Adjusts offsets if partial sequence was used for extension.
/// @param hsp The hit to work on [in][out]
/// @param start_shift amount of database sequence not used for extension. [in]
pub extern "C-unwind" fn blast_hsp_adjust_subject_offset(hsp: &mut BlastHSP, start_shift: i32) {
    /* Adjust subject offsets if shifted (partial) sequence was used
    for extension */
    if start_shift > 0 {
        hsp.subject.offset += start_shift;
        hsp.subject.end += start_shift;
        hsp.subject.gapped_start += start_shift;
    }
}

pub fn score_compare_hs_ps(h1: Option<&BlastHSP>, h2: Option<&BlastHSP>) -> i32 {
    /* Null HSPs are "greater" than any non-null ones, so they go to the end
    of a sorted list. */
    let (h1, h2) = match (h1, h2) {
        (Some(h1), Some(h2)) => (h1, h2),
        (None, None) => return 0,
        (None, _) => return 1,
        (_, None) => return -1,
    };

    let mut result: i32 = BLAST_CMP(h2.score, h1.score); /* the result of the comparison */
    if result == 0 {
        result = BLAST_CMP(h1.subject.offset, h2.subject.offset);
    }
    if result == 0 {
        result = BLAST_CMP(h2.subject.end, h1.subject.end);
    }
    if result == 0 {
        result = BLAST_CMP(h1.query.offset, h2.query.offset);
    }
    if result == 0 {
        /* if all other test can't distinguish the HSPs, then the final
        test is the result */
        result = BLAST_CMP(h2.query.end, h1.query.end);
    }
    result
}

/// Check if HSP list is sorted by score.
/// @param hsp_list The list to check [in]
/// @return TRUE if sorted, FALSE if not.
pub extern "C-unwind" fn blast_hsp_list_is_sorted_by_score(hsp_list: Option<&BlastHSPList>) -> Boolean {
    let Some(hsp_list) = hsp_list else {
        return TRUE;
    };
    if hsp_list.hspcnt <= 1 {
        return TRUE;
    }

    let hsps = &(&hsp_list.hsp_array).as_ref().unwrap()[..(*hsp_list).hspcnt as usize];
    hsps.windows(2).all(|pair| score_compare_hs_ps(pair[0].as_deref(), pair[1].as_deref()) <= 0) as Boolean
}

/// Sort the HSPs in an HSP list by score. This type of sorting is done before
/// the e-values are calcaulted, and also at the beginning of the traceback stage,
/// where it is needed to eliminate the effects of wrong score order because of
/// application of sum statistics.
/// Checks if the HSP array is already sorted before proceeding with quicksort.
/// @param hsp_list Structure containing array of HSPs to be sorted. [in] [out]
pub extern "C-unwind" fn blast_hsp_list_sort_by_score(hsp_list: Option<&mut BlastHSPList>) {
    let Some(hsp_list) = hsp_list else {
        return;
    };
    if hsp_list.hspcnt <= 1 {
        return;
    }

    if blast_hsp_list_is_sorted_by_score(Some(hsp_list)) == 0 {
        qsort_slice(hsp_list.hsps_mut(), |a, b| score_compare_hs_ps(a.as_deref(), b.as_deref()));
    }
}

/// Compares 2 evalues, consider them equal if both are close enough to zero.
/// @param evalue1 First evalue [in]
/// @param evalue2 Second evalue [in]
pub extern "C-unwind" fn s_evalue_comp(evalue1: f64, evalue2: f64) -> i32 {
    let epsilon: f64 = 1.0e-180;
    if evalue1 < epsilon && evalue2 < epsilon {
        return 0;
    }

    if evalue1 < evalue2 {
        return -1;
    } else if evalue1 > evalue2 {
        return 1;
    } else {
        return 0;
    }
}

/// Comparison callback function for sorting HSPs by e-value and score, before
/// saving BlastHSPList in a BlastHitList. E-value has priority over score,
/// because lower scoring HSPs might have lower e-values, if they are linked
/// with sum statistics.
/// E-values are compared only up to a certain precision.
/// @param v1 Pointer to first HSP [in]
/// @param v2 Pointer to second HSP [in]
pub fn s_evalue_compare_hs_ps(v1: Option<&BlastHSP>, v2: Option<&BlastHSP>) -> i32 {
    /* Check if one or both of these are null. Those HSPs should go to the end */
    let (h1, h2) = match (v1, v2) {
        (Some(h1), Some(h2)) => (h1, h2),
        (None, None) => return 0,
        (None, _) => return 1,
        (_, None) => return -1,
    };

    let retval: i32 = s_evalue_comp(h1.evalue, h2.evalue);
    if retval != 0 {
        return retval;
    }

    score_compare_hs_ps(v1, v2)
}

/// Sort the HSPs in an HSP list by e-value, with scores and other criteria
/// used to resolve ties. Checks if the HSP array is already sorted before
/// proceeding with quicksort.
/// @param hsp_list Structure containing array of HSPs to be sorted. [in] [out]
pub extern "C-unwind" fn blast_hsp_list_sort_by_evalue(hsp_list: Option<&mut BlastHSPList>) {
    let Some(hsp_list) = hsp_list else {
        return;
    };

    if hsp_list.hspcnt > 1 {
        let hsp_array = hsp_list.hsps_mut();
        /* First check if HSP array is already sorted. */
        /* Sort the HSP array if it is not sorted yet. */
        if hsp_array.windows(2).any(|pair| s_evalue_compare_hs_ps(pair[0].as_deref(), pair[1].as_deref()) > 0) {
            qsort_slice(hsp_array, |a, b| s_evalue_compare_hs_ps(a.as_deref(), b.as_deref()));
        }
    }
}

/// Retrieve the starting diagonal of an HSP
/// @param hsp The target HSP
/// @return The starting diagonal
pub extern "C-unwind" fn s_hsp_start_diag(hsp: &BlastHSP) -> i32 {
    hsp.query.offset - hsp.subject.offset
}

/// Retrieve the ending diagonal of an HSP
/// @param hsp The target HSP
/// @return The ending diagonal
pub extern "C-unwind" fn s_hsp_end_diag(hsp: &BlastHSP) -> i32 {
    hsp.query.end - hsp.subject.end
}

/// Given two hits, check if the hits can be merged and do
/// the merge if so. Hits must not contain traceback
/// @param hsp1 The first hit. If merging happens, this hit is
///             overwritten with the merged version [in][out]
/// @param hsp2 The second hit [in]
/// @return TRUE if a merge was performed, FALSE if not
pub extern "C-unwind" fn s_blast_merge_two_hs_ps(
    hsp1: &mut BlastHSP,
    hsp2: &mut BlastHSP,
    allow_gap: Boolean,
) -> Boolean {
    debug_assert!(hsp1.gap_info.is_none() || hsp2.gap_info.is_none());

    /* do not merge off-diagonal hsps for ungapped search */
    if allow_gap == 0
        && hsp1.subject.offset - hsp2.subject.offset - hsp1.query.offset + hsp2.query.offset != 0
    {
        return FALSE;
    }

    if hsp1.subject.frame != hsp2.subject.frame {
        return FALSE;
    }

    /* combine the boundaries of the two HSPs,
    assuming they intersect at all */
    if CONTAINED_IN_HSP(
        hsp1.query.offset,
        hsp1.query.end,
        hsp2.query.offset,
        hsp1.subject.offset,
        hsp1.subject.end,
        hsp2.subject.offset,
    ) != 0
        || CONTAINED_IN_HSP(
            hsp1.query.offset,
            hsp1.query.end,
            hsp2.query.end,
            hsp1.subject.offset,
            hsp1.subject.end,
            hsp2.subject.end,
        ) != 0
    {
        let score_density: f64 = (hsp1.score + hsp2.score) as f64 * 1.0
            / (hsp1.query.end - hsp1.query.offset + (hsp2.query.end - hsp2.query.offset)) as f64;
        hsp1.query.offset = MIN(hsp1.query.offset, hsp2.query.offset);
        hsp1.subject.offset = MIN(hsp1.subject.offset, hsp2.subject.offset);
        hsp1.query.end = MAX(hsp1.query.end, hsp2.query.end);
        hsp1.subject.end = MAX(hsp1.subject.end, hsp2.subject.end);
        if hsp2.score > hsp1.score {
            hsp1.query.gapped_start = hsp2.query.gapped_start;
            hsp1.subject.gapped_start = hsp2.subject.gapped_start;
            hsp1.score = hsp2.score;
        }

        hsp1.score =
            MAX((score_density * (hsp1.query.end - hsp1.query.offset) as f64) as i32, hsp1.score);
        return TRUE;
    }

    FALSE
}

/// Maximal diagonal distance between HSP starting offsets, within which HSPs
/// from search of different chunks of subject sequence are considered for
/// merging.
pub const OVERLAP_DIAG_CLOSE: i32 = 10;

pub extern "C-unwind" fn blast_hsp_list_new(hsp_max: i32) -> Box<BlastHSPList> {
    let mut hsp_list: Box<BlastHSPList> = Box::default();
    let k_default_allocated: i32 = 100;

    /* hsp_max is max number of HSP's allowed in an HSP list;
    INT4_MAX taken as infinity. */
    hsp_list.hsp_max = INT4_MAX;
    if hsp_max > 0 {
        hsp_list.hsp_max = hsp_max;
    }

    hsp_list.allocated = MIN(k_default_allocated, hsp_list.hsp_max);

    hsp_list.hsp_array = Some(CArray::with_defaults(hsp_list.allocated as usize));

    hsp_list
}

/// Returns true if the BlastHSPList contains no HSPs
/// @param hsp_list list of HSPs to examine [in]
pub extern "C-unwind" fn blast_hsp_list_is_empty(hsp_list: Option<&BlastHSPList>) -> Boolean {
    hsp_list.is_some_and(|hsp_list| hsp_list.hspcnt == 0) as Boolean
}

pub extern "C-unwind" fn blast_hsp_list_dup(hsp_list: Option<&BlastHSPList>) -> Option<Box<BlastHSPList>> {
    let Some(hsp_list) = hsp_list else {
        return None;
    };

    let mut hsp_array: CArray<Option<Box<BlastHSP>>> = CArray::with_defaults(hsp_list.allocated as usize);
    for (new, hsp) in hsp_array.iter_mut().zip(hsp_list.hsps()) {
        /* In the original both share what the HSP points to. There is nothing of that when it is called, before the traceback */
        *new = hsp.clone();
    }

    Some(Box::new(BlastHSPList {
        oid: hsp_list.oid,
        query_index: hsp_list.query_index,
        hsp_array: Some(hsp_array),
        hspcnt: hsp_list.hspcnt,
        allocated: hsp_list.allocated,
        hsp_max: hsp_list.hsp_max,
        do_not_reallocate: hsp_list.do_not_reallocate,
        best_evalue: hsp_list.best_evalue,
    }))
}

/// Swaps the two HSP lists via structure assignment
pub extern "C-unwind" fn blast_hsp_list_swap(list1: &mut BlastHSPList, list2: &mut BlastHSPList) {
    core::mem::swap(list1, list2);
}

/// This is a copy of a static function from ncbimisc.c.
/// Turns array into a heap with respect to a given comparison function.
pub fn s_heapify<T>(
    base0: &mut [T],
    mut base: usize,
    lim: usize,
    last: usize,
    compar: &impl Fn(&T, &T) -> i32,
) {
    let mut left_son: usize = 2 * base + 1;
    while base <= lim {
        let large_son: usize = if left_son == last || compar(&base0[left_son], &base0[left_son + 1]) >= 0 {
            left_son
        } else {
            left_son + 1
        };
        if compar(&base0[base], &base0[large_son]) < 0 {
            base0.swap(base, large_son);
            base = large_son;
            left_son = 2 * base + 1;
        } else {
            break;
        }
    }
}

/// Creates a heap of elements based on a comparison function.
/// @param b An array [in] [out]
/// @param compar Callback to compare two heap elements [in]
pub fn s_create_heap<T>(b: &mut [T], compar: &impl Fn(&T, &T) -> i32) {
    let nel: usize = b.len();
    if nel < 2 {
        return;
    }

    let lim: usize = (nel - 2) / 2;
    let basef: usize = nel - 1;
    for base in (0..nel / 2).rev() {
        s_heapify(b, base, lim, basef, compar);
    }
}

/// Given a BlastHSPList* with a heapified HSP array, check whether the
/// new HSP is better than the worst scoring.  If it is, then remove the
/// worst scoring and insert, otherwise free the new one.
/// HSP and insert the new HSP in the heap.
/// @param hsp_list Contains all HSPs for a given subject. [in] [out]
/// @param hsp A pointer to new HSP to be inserted into the HSP list [in] [out]
pub fn s_blast_hsp_list_insert_hsp_in_heap(hsp_list: &mut BlastHSPList, hsp: Box<BlastHSP>) {
    let hspcnt = hsp_list.hspcnt as usize;
    let hsp_array = hsp_list.hsps_mut();
    if score_compare_hs_ps(Some(&hsp), hsp_array[0].as_deref()) > 0 {
        return;
    }

    hsp_array[0] = Some(hsp);
    if hspcnt >= 2 {
        s_heapify(hsp_array, 0, hspcnt / 2 - 1, hspcnt - 1, &|a, b| score_compare_hs_ps(a.as_deref(), b.as_deref()));
    }
}

/// Gets the best (lowest) evalue from the BlastHSPList.
/// @param hsp_list object containing the evalues [in]
/// @return TRUE if OK, FALSE otherwise.
pub extern "C-unwind" fn s_blast_get_best_evalue(hsp_list: &BlastHSPList) -> f64 {
    let mut best_evalue: f64 = INT4_MAX as f64;

    for hsp in hsp_list.hsps() {
        best_evalue = MIN(hsp.as_ref().unwrap().evalue, best_evalue);
    }

    best_evalue
}

/// Comments in blast_hits.h
pub extern "C-unwind" fn blast_hsp_list_save_hsp(hsp_list: &mut BlastHSPList, new_hsp: Box<BlastHSP>) -> i16 {
    let hspcnt: i32 = hsp_list.hspcnt;
    let status: i16 = 0;

    /* Check if list is already full, then reallocate. */
    if hspcnt >= hsp_list.allocated && hsp_list.do_not_reallocate == FALSE {
        let new_allocated: i32 = MIN(2 * hsp_list.allocated, hsp_list.hsp_max);
        if new_allocated > hsp_list.allocated {
            hsp_list.reallocate(new_allocated);
        } else {
            hsp_list.do_not_reallocate = TRUE;
        }
        /* If it is the first time when the HSP array is filled to capacity,
        create a heap now. */
        if hsp_list.do_not_reallocate != 0 {
            s_create_heap(hsp_list.hsps_mut(), &|a, b| score_compare_hs_ps(a.as_deref(), b.as_deref()));
        }
    }

    /* If there is space in the allocated HSP array, simply save the new HSP.
    Othewise, if the new HSP has lower score than the worst HSP in the heap,
    then delete it, else insert it in the heap. */
    if hspcnt < hsp_list.allocated {
        hsp_list.hsp_array.as_mut().unwrap()[hspcnt as usize] = Some(new_hsp);
        hsp_list.hspcnt += 1;
        return status;
    } else {
        /* Insert the new HSP in heap. */
        s_blast_hsp_list_insert_hsp_in_heap(hsp_list, new_hsp);
    }

    status
}

/// Calculate the expected values for all HSPs in a hit list, without using
/// the sum statistics. In case of multiple queries, the offsets are assumed
/// to be already adjusted to individual query coordinates, and the contexts
/// are set for each HSP.
/// @param program_number Type of BLAST program [in]
/// @param query_info Auxiliary query information - needed only for effective
///                   search space calculation if it is not provided [in]
/// @param subject_length Subject length - needed for Spouge's new FSC [in]
/// @param hsp_list List of HSPs for one subject sequence [in] [out]
/// @param gapped_calculation Is this for a gapped or ungapped search? [in]
/// @param RPS_prelim Is this for a RPS preliminary search? [in]
/// @param sbp Structure containing statistical information [in]
/// @param gap_decay_rate Adjustment parameter to compensate for the effects of
/// performing multiple tests when linking HSPs. No adjustment is made if 0. [in]
/// @param scaling_factor Scaling factor by which Lambda should be divided. Used in
///                       RPS BLAST only; should be set to 1.0 in other cases. [in]
pub extern "C-unwind" fn blast_hsp_list_get_evalues(
    program_number: EBlastProgramType,
    query_info: &BlastQueryInfo,
    subject_length: i32,
    hsp_list: Option<&mut BlastHSPList>,
    gapped_calculation: Boolean,
    rps_prelim: Boolean,
    sbp: &BlastScoreBlk,
    gap_decay_rate: f64,
    scaling_factor: f64,
) -> i16 {
    let mut kbp_context: i32;
    let mut score: i32;
    let mut gap_decay_divisor: f64 = 1.0;
    let is_rps: Boolean = blast_program_is_rps_blast(program_number);

    let Some(hsp_list) = hsp_list else {
        return 0;
    };
    if hsp_list.hspcnt == 0 {
        return 0;
    }

    let kbp_array = sbp.kbp_for(gapped_calculation).unwrap_or_default();

    if gap_decay_rate != 0.0 {
        gap_decay_divisor = blast_gap_decay_divisor(gap_decay_rate, 1);
    }

    for hsp in hsp_list.hsps_mut() {
        let hsp = hsp.as_deref_mut().unwrap();

        debug_assert!(scaling_factor != 0.0);
        /* Divide Lambda by the scaling factor, so e-value is
        calculated correctly from a scaled score. This is needed only
        for RPS BLAST, where scores are scaled, but Lambda is not. */
        kbp_context = hsp.context;
        if rps_prelim != 0 {
            /* All kbp in preliminary stage are equivalent.  However, some
            may be invalid.  Search for the first populated kbp */
            let mut i: i32;
            i = 0;
            while i < sbp.number_of_contexts {
                if karlin_blk_of(kbp_array, i).is_some() {
                    break;
                }
                i += 1;
            }
            kbp_context = i;
        }
        /* C divides the one in the scoring block, and puts it back below, while other threads may read it.
        See `round_lambda_as_scaled()` for the rounding of that. */
        let mut kbp = *karlin_blk_of(kbp_array, kbp_context).expect("contexts with hits have statistics");
        kbp.lambda /= scaling_factor;

        /* Round score down to even number for E-value calculations only. */
        /* Added 2018/5/16 by rackerst, SB-2303 */
        score = hsp.score;
        if gapped_calculation != 0 && sbp.round_down != 0 {
            score &= !1i32;
        }

        if let Some(gbp) = &sbp.gbp {
            /* Only try Spouge's method if gumbel parameters are available */
            if is_rps == 0 {
                hsp.evalue = blast_spouge_sto_e(
                    score,
                    &kbp,
                    gbp,
                    query_info.contexts()[hsp.context as usize].query_length,
                    subject_length,
                );
            } else {
                /* for RPS blast, query and subject is swapped */
                hsp.evalue = blast_spouge_sto_e(
                    score,
                    &kbp,
                    gbp,
                    subject_length,
                    query_info.contexts()[hsp.context as usize].query_length,
                );
            }
        } else {
            /* Get effective search space from the query information block */
            hsp.evalue = blast_karlin_sto_e_simple(
                score,
                &kbp,
                query_info.contexts()[hsp.context as usize].eff_searchsp,
            );
        }

        hsp.evalue /= gap_decay_divisor;
    }

    /* Assign the best e-value field. Here the best e-value will always be
    attained for the first HSP in the list. Check that the incoming
    HSP list is properly sorted by score. */
    debug_assert!(blast_hsp_list_is_sorted_by_score(Some(hsp_list)) != 0);
    hsp_list.best_evalue = s_blast_get_best_evalue(hsp_list);

    0
}

/// Calculate bit scores from raw scores in an HSP list.
/// @param hsp_list List of HSPs [in] [out]
/// @param gapped_calculation Is this a gapped search? [in]
/// @param sbp Scoring block with statistical parameters [in]
pub extern "C-unwind" fn blast_hsp_list_get_bit_scores(
    hsp_list: Option<&mut BlastHSPList>,
    gapped_calculation: Boolean,
    sbp: &BlastScoreBlk,
) -> i16 {
    let Some(hsp_list) = hsp_list else {
        return 1;
    };

    let kbp_array = sbp.kbp_for(gapped_calculation).unwrap_or_default();

    for hsp in hsp_list.hsps_mut().iter_mut().flatten() {
        let kbp = karlin_blk_of(kbp_array, hsp.context).expect("contexts with hits have statistics");
        hsp.bit_score = (hsp.score as f64 * kbp.lambda
            - kbp.log_k)
            / NCBIMATH_LN2;
    }

    0
}

/// Calculate bit scores from raw scores in an HSP list for a PHI BLAST search.
/// @param hsp_list List of HSPs [in] [out]
/// @param sbp Scoring block with statistical parameters [in]
pub extern "C-unwind" fn blast_hsp_list_phi_get_bit_scores(
    hsp_list: &mut BlastHSPList,
    sbp: &BlastScoreBlk,
) {
    let lambda: f64;
    let log_c: f64;

    let kbp = sbp.kbp_gap().and_then(|kbp| karlin_blk_of(kbp, 0)).expect("a pattern search has statistics");

    lambda = kbp.lambda;
    log_c = log(kbp.param_c);

    for hsp in hsp_list.hsps_mut().iter_mut().flatten() {
        hsp.bit_score =
            (hsp.score as f64 * lambda - log_c - log(1.0 + hsp.score as f64 * lambda)) / NCBIMATH_LN2;
    }
}

/// Calculate e-values for a PHI BLAST HSP list.
/// @param hsp_list HSP list found by PHI BLAST [in] [out]
/// @param sbp Scoring block with statistical parameters [in]
/// @param query_info Structure containing information about pattern counts [in]
/// @param pattern_blk Structure containing information about pattern hits in db [in]
pub extern "C-unwind" fn blast_hsp_list_phi_get_evalues(
    hsp_list: Option<&mut BlastHSPList>,
    sbp: &BlastScoreBlk,
    query_info: &BlastQueryInfo,
    pattern_blk: &SPHIPatternSearchBlk,
) {
    let Some(hsp_list) = hsp_list else {
        return;
    };
    if hsp_list.hspcnt == 0 {
        return;
    }

    for hsp in hsp_list.hsps_mut().iter_mut().flatten() {
        s_hspphi_get_evalue(hsp, sbp, query_info, pattern_blk);
    }
    /* The best e-value is the one for the highest scoring HSP, which
    must be the first in the list. Check that HSPs are sorted by score
    to make sure this assumption is correct. */
    debug_assert!(blast_hsp_list_is_sorted_by_score(Some(hsp_list)) != 0);
    hsp_list.best_evalue = s_blast_get_best_evalue(&*hsp_list);
}

/// Discard the HSPs above the e-value threshold from the HSP list
/// @param hsp_list List of HSPs for one subject sequence [in] [out]
/// @param hit_options Options block containing the e-value cut-off [in]
pub extern "C-unwind" fn blast_hsp_list_reap_by_evalue(
    hsp_list: Option<&mut BlastHSPList>,
    hit_options: &BlastHitSavingOptions,
) -> i16 {
    let Some(hsp_list) = hsp_list else {
        return 0;
    };

    let cutoff: f64 = hit_options.expect_value;
    hsp_list.retain(|hsp| !(hsp.evalue > cutoff));

    0
}

/// Discard the HSPs below the min query coverage pct from the HSP list
/// @param hsp_list List of HSPs for one subject sequence [in] [out]
/// @param hit_options Options block containing the min query coverage pct [in]
/// @param query_info Structure containing information about the queries  [in]
/// @param program_number Type of BLAST program.
pub extern "C-unwind" fn blast_hsp_list_reap_by_query_coverage(
    hsp_list: Option<&mut BlastHSPList>,
    hit_options: &BlastHitSavingOptions,
    query_info: &BlastQueryInfo,
    _program_number: EBlastProgramType,
) -> i16 {
    let Some(hsp_list) = hsp_list else {
        return 0;
    };
    if hsp_list.hspcnt == 0 || hit_options.query_cov_hsp_perc == 0.0 {
        return 0;
    }

    let removed = hsp_list.retain(|hsp| {
        blast_hsp_query_coverage_test(
            hsp,
            hit_options.query_cov_hsp_perc,
            query_info.contexts()[hsp.context as usize].query_length,
        ) == 0
    });

    if removed {
        hsp_list.best_evalue = s_blast_get_best_evalue(&*hsp_list);
    }

    0
}

pub extern "C-unwind" fn blast_trim_hsp_list_by_max_hsps(
    hsp_list: Option<&mut BlastHSPList>,
    hit_options: &BlastHitSavingOptions,
) -> i16 {
    let hsp_max: i32;

    let Some(hsp_list) = hsp_list else {
        return 0;
    };
    if hit_options.max_hsps_per_subject == 0 || hsp_list.hspcnt <= hit_options.max_hsps_per_subject {
        return 0;
    }

    hsp_max = hit_options.max_hsps_per_subject;
    hsp_list.hsps_mut()[hsp_max as usize..].fill_with(|| None);

    hsp_list.hspcnt = hsp_max;
    0
}

/// Same as Blast_HSPListReapByEvalue() except that it uses
///  the raw score of the hit and the HitSavingOptions->cutoff_score
///  to filter out hits. -RMH-
pub extern "C-unwind" fn blast_hsp_list_reap_by_raw_score(
    hsp_list: Option<&mut BlastHSPList>,
    hit_options: &BlastHitSavingOptions,
) -> i16 {
    let Some(hsp_list) = hsp_list else {
        return 0;
    };

    let cutoff: i32 = hit_options.cutoff_score;
    hsp_list.retain(|hsp| hsp.score >= cutoff);

    0
}

/// callback used to sort HSP lists in order of increasing OID
/// @param x First HSP list [in]
/// @param y Second HSP list [in]
/// @return compare result
pub fn s_sort_hsp_list_by_oid(x: &BlastHSPList, y: &BlastHSPList) -> i32 {
    x.oid - y.oid
}

/// Combine two hitlists; both HitLists must contain HSPs that
/// represent alignments to the same query sequence
/// @param old_hit_list_ptr Pointer to original HitList, will be NULLed
///                          out on return [in|out]
/// @param combined_hit_list_ptr Pointer to the combined HitList [in|out]
/// t* @param contexts_per_query The number of different contexts that can
///             occur in hits from old_hit_list and combined_hit_list [in]
/// @param split_offsets the query offset that marks the boundary between
///             combined_hit_list and old_hit_list. HSPs in old_hit_list
///             that hit to context i are assumed to lie to the right
///             of split_offsets[i] [in]
/// @param chunk_overlap_size The length of the overlap region between the
///                    sequence region containing hit_list and that
///                    containing combined_hit_list [in]
/// @param allow_gap Allow merging HSPs at different diagonals [in]
pub fn blast_hit_list_merge(
    old_hit_list_ptr: &mut Option<Box<BlastHitList>>,
    combined_hit_list_ptr: &mut Option<Box<BlastHitList>>,
    contexts_per_query: i32,
    split_offsets: &[i32],
    chunk_overlap_size: i32,
    allow_gap: Boolean,
) -> i16 {
    let mut i: usize;
    let mut j: usize;

    let Some(mut hitlist1) = old_hit_list_ptr.take() else {
        return 0;
    };
    let Some(mut hitlist2) = combined_hit_list_ptr.take() else {
        *combined_hit_list_ptr = Some(hitlist1);
        return 0;
    };
    let mut new_hitlist = blast_hit_list_new(hitlist1.hsplist_max);
    let lists1 = hitlist1.lists_mut();
    let lists2 = hitlist2.lists_mut();

    /* sort the lists of HSPs by oid */
    for lists in [&mut *lists1, &mut *lists2] {
        if lists.len() > 1 {
            qsort_slice(lists, |a, b| s_sort_hsp_list_by_oid(a.as_ref().unwrap(), b.as_ref().unwrap()));
        }
    }

    /* find out if the two hitlists contain hits for a single
    (split) query sequence */
    let query_is_split: bool = split_offsets[..contexts_per_query as usize].iter().any(|&offset| offset > 0);
    debug_assert!(chunk_overlap_size != 0);

    /* merge the HSPlists of the two HitLists */
    j = 0;
    i = j;
    while i < lists1.len() && j < lists2.len() {
        let oid1: i32 = lists1[i].as_ref().unwrap().oid;
        let oid2: i32 = lists2[j].as_ref().unwrap().oid;

        if oid1 < oid2 {
            blast_hit_list_update(&mut new_hitlist, lists1[i].take().unwrap());
            i += 1;
        } else if oid1 > oid2 {
            blast_hit_list_update(&mut new_hitlist, lists2[j].take().unwrap());
            j += 1;
        } else {
            /* the old and new Hitlists contain hits to the same
            DB sequence, and these must be merged. */
            let hsp_max: i32 = lists2[j].as_ref().unwrap().hsp_max;
            if query_is_split {
                blast_hsp_lists_merge(
                    &mut lists1[i],
                    &mut lists2[j],
                    hsp_max,
                    split_offsets,
                    contexts_per_query,
                    chunk_overlap_size,
                    allow_gap,
                    FALSE,
                );
            } else {
                blast_hsp_list_append(&mut lists1[i], &mut lists2[j], hsp_max);
            }
            blast_hit_list_update(&mut new_hitlist, lists2[j].take().unwrap());
            i += 1;
            j += 1;
        }
    }
    while i < lists1.len() {
        blast_hit_list_update(&mut new_hitlist, lists1[i].take().unwrap());
        i += 1;
    }
    while j < lists2.len() {
        blast_hit_list_update(&mut new_hitlist, lists2[j].take().unwrap());
        j += 1;
    }

    *combined_hit_list_ptr = Some(new_hitlist);
    0
}

/// See description in blast_hits.h
pub extern "C-unwind" fn blast_hsp_list_purge_null_hs_ps(hsp_list: Option<&mut BlastHSPList>) -> i16 {
    let Some(hsp_list) = hsp_list else {
        return 0;
    };
    if hsp_list.hspcnt == 0 {
        return 0;
    }

    hsp_list.retain(|_| true);

    0
}

/// Callback for sorting HSPs by starting offset in query. Sorting is by
/// increasing context, then increasing query start offset, then increasing
/// subject start offset, then decreasing score, then increasing query end
/// offset, then increasing subject end offset. Null HSPs are moved to the
/// end of the array.
/// @param v1 pointer to first HSP [in]
/// @param v2 pointer to second HSP [in]
/// @return Result of comparison.
pub fn s_query_offset_compare_hs_ps(h1: Option<&BlastHSP>, h2: Option<&BlastHSP>) -> i32 {
    let (h1, h2) = match (h1, h2) {
        (Some(h1), Some(h2)) => (h1, h2),
        (None, None) => return 0,
        (None, _) => return 1,
        (_, None) => return -1,
    };

    /* If these are from different contexts, don't compare offsets */
    if h1.context < h2.context {
        return -1;
    }
    if h1.context > h2.context {
        return 1;
    }

    if h1.query.offset < h2.query.offset {
        return -1;
    }
    if h1.query.offset > h2.query.offset {
        return 1;
    }

    if h1.subject.offset < h2.subject.offset {
        return -1;
    }
    if h1.subject.offset > h2.subject.offset {
        return 1;
    }

    /* tie breakers: sort by decreasing score, then
    by increasing size of query range, then by
    increasing subject range. */
    if h1.score < h2.score {
        return 1;
    }
    if h1.score > h2.score {
        return -1;
    }

    if h1.query.end < h2.query.end {
        return 1;
    }
    if h1.query.end > h2.query.end {
        return -1;
    }

    if h1.subject.end < h2.subject.end {
        return 1;
    }
    if h1.subject.end > h2.subject.end {
        return -1;
    }

    0
}

/// Callback for sorting HSPs by ending offset in query. Sorting is by
/// increasing context, then increasing query end offset, then increasing
/// subject end offset, then decreasing score, then decreasing query start
/// offset, then decreasing subject start offset. Null HSPs are moved to the
/// end of the array.
/// @param v1 pointer to first HSP [in]
/// @param v2 pointer to second HSP [in]
/// @return Result of comparison.
pub fn s_query_end_compare_hs_ps(h1: Option<&BlastHSP>, h2: Option<&BlastHSP>) -> i32 {
    let (h1, h2) = match (h1, h2) {
        (Some(h1), Some(h2)) => (h1, h2),
        (None, None) => return 0,
        (None, _) => return 1,
        (_, None) => return -1,
    };

    /* If these are from different contexts, don't compare offsets */
    if h1.context < h2.context {
        return -1;
    }
    if h1.context > h2.context {
        return 1;
    }

    if h1.query.end < h2.query.end {
        return -1;
    }
    if h1.query.end > h2.query.end {
        return 1;
    }

    if h1.subject.end < h2.subject.end {
        return -1;
    }
    if h1.subject.end > h2.subject.end {
        return 1;
    }

    /* tie breakers: sort by decreasing score, then
    by increasing size of query range, then by
    increasing size of subject range. The shortest range
    means the *largest* sequence offset must come
    first */
    if h1.score < h2.score {
        return 1;
    }
    if h1.score > h2.score {
        return -1;
    }

    if h1.query.offset < h2.query.offset {
        return 1;
    }
    if h1.query.offset > h2.query.offset {
        return -1;
    }

    if h1.subject.offset < h2.subject.offset {
        return 1;
    }
    if h1.subject.offset > h2.subject.offset {
        return -1;
    }

    0
}

/// cut off the GapEditScript according to hsp offset and end
pub extern "C-unwind" fn s_cut_off_gap_edit_script(
    hsp: &mut BlastHSP,
    mut q_cut: i32,
    mut s_cut: i32,
    cut_begin: Boolean,
) {
    let mut index: i32;
    let mut opid: i32;
    let mut qid: i32;
    let mut sid: i32;
    let mut found: Boolean = FALSE;
    let esp: &mut GapEditScript = hsp.gap_info.as_deref_mut().expect("the HSP has no edit script");
    let (op_type, num) = esp.arrays();
    qid = 0;
    sid = 0;
    opid = 0;
    q_cut -= hsp.query.offset;
    s_cut -= hsp.subject.offset;
    index = 0;
    while index < op_type.len() as i32 {
        opid = 0;
        while opid < num[index as usize] {
            if op_type[index as usize] == eGapAlignSub {
                qid += 1;
                sid += 1;
                opid += 1;
            } else if op_type[index as usize] == eGapAlignDel {
                sid += num[index as usize];
                opid += num[index as usize];
            } else if op_type[index as usize] == eGapAlignIns {
                qid += num[index as usize];
                opid += num[index as usize];
            }
            if qid >= q_cut && sid >= s_cut {
                found = TRUE;
            }
            if found != 0 {
                break;
            }
        }
        if found != 0 {
            break;
        }
        index += 1;
    }

    // RMH: Unless both cut sites where found the following
    //      block would access memory outside the GapEditScript
    //      array.
    if found != 0 {
        if cut_begin != 0 {
            let mut new_index: i32 = 0;
            if opid < num[index as usize] {
                debug_assert!(op_type[index as usize] == eGapAlignSub);
                op_type[0] = op_type[index as usize];
                num[0] = num[index as usize] - opid;
                new_index += 1;
            }
            index += 1;
            while index < op_type.len() as i32 {
                op_type[new_index as usize] = op_type[index as usize];
                num[new_index as usize] = num[index as usize];
                index += 1;
                new_index += 1;
            }
            esp.truncate(new_index);
            hsp.query.offset += qid;
            hsp.subject.offset += sid;
        } else {
            if opid < num[index as usize] {
                debug_assert!(op_type[index as usize] == eGapAlignSub);
                num[index as usize] = opid;
            }
            esp.truncate(index + 1);
            hsp.query.end = hsp.query.offset + qid;
            hsp.subject.end = hsp.subject.offset + sid;
        }
    }
}

/// Check for an overlap of two different alignments and remove redundant HSPs.
/// A sufficient overlap is when two alignments have the same start or end values
/// If an overlap is found the HSP with the lowest score is removed, if both scores
/// are the same then the first is removed.
/// @param program Type of BLAST program. For some programs (PHI BLAST), the
///                purge should not be performed. [in]
/// @param hsp_list Contains array of pointers to HSPs to purge [in]
/// @param purge Should the hsp be purged? [in]
/// @return The number of valid alignments remaining.
pub extern "C-unwind" fn blast_hsp_list_purge_hs_ps_with_common_endpoints(
    program: EBlastProgramType,
    hsp_list: Option<&mut BlastHSPList>,
    mut purge: Boolean,
) -> i32 {
    let mut i: usize;
    let mut j: usize;
    purge |= (program != eBlastTypeBlastn) as u8;

    /* If HSP list is empty, return immediately. */
    let Some(hsp_list) = hsp_list else {
        return 0;
    };
    if hsp_list.hspcnt == 0 {
        return 0;
    }

    /* Do nothing for PHI BLAST, because HSPs corresponding to different pattern
    occurrences may have common end points, but should all be kept. */
    if blast_program_is_phi_blast(program) != 0 {
        return hsp_list.hspcnt;
    }

    let hsps = hsp_list.hsps_mut();
    let mut hsp_count: usize = hsps.len();

    qsort_slice(&mut hsps[..hsp_count], |a, b| s_query_offset_compare_hs_ps(a.as_deref(), b.as_deref()));
    i = 0;
    while i < hsp_count {
        j = 1;
        while i + j < hsp_count
            && let [Some(first), Some(other)] = hsps.get_disjoint_mut([i, i + j]).unwrap()
            && first.context == other.context
            && first.query.offset == other.query.offset
            && first.subject.offset == other.subject.offset
            && first.subject.frame == other.subject.frame
        {
            hsp_count -= 1;
            if purge == 0 && other.query.end > first.query.end {
                s_cut_off_gap_edit_script(other, first.query.end, first.subject.end, TRUE);
            } else {
                hsps[i + j] = None;
            }
            /* it goes behind those that are left */
            hsps[i + j..=hsp_count].rotate_left(1);
        }
        i += j;
    }

    qsort_slice(&mut hsps[..hsp_count], |a, b| s_query_end_compare_hs_ps(a.as_deref(), b.as_deref()));
    i = 0;
    while i < hsp_count {
        j = 1;
        while i + j < hsp_count
            && let [Some(first), Some(other)] = hsps.get_disjoint_mut([i, i + j]).unwrap()
            && first.context == other.context
            && first.query.end == other.query.end
            && first.subject.end == other.subject.end
            && first.subject.frame == other.subject.frame
        {
            hsp_count -= 1;
            if purge == 0 && other.query.offset < first.query.offset {
                s_cut_off_gap_edit_script(other, first.query.offset, first.subject.offset, FALSE);
            } else {
                hsps[i + j] = None;
            }
            /* it goes behind those that are left */
            hsps[i + j..=hsp_count].rotate_left(1);
        }
        i += j;
    }

    if purge != 0 {
        blast_hsp_list_purge_null_hs_ps(Some(hsp_list));
    }

    hsp_count as i32
}

pub extern "C-unwind" fn blast_hsp_list_subject_best_hit(
    program: EBlastProgramType,
    subject_besthit_opts: &BlastHSPSubjectBestHitOptions,
    query_info: &BlastQueryInfo,
    hsp_list: Option<&mut BlastHSPList>,
) -> i32 {
    let range_diff: i32 = subject_besthit_opts.max_range_diff as i32;
    let is_blastn: Boolean = (program == eBlastTypeBlastn) as Boolean;
    let mut o: i32;
    let mut e: i32;

    /* If HSP list is empty, return immediately. */
    let Some(hsp_list) = hsp_list else {
        return 0;
    };
    if hsp_list.hspcnt == 0 {
        return 0;
    }

    if blast_program_is_phi_blast(program) != 0 {
        return hsp_list.hspcnt;
    }

    // The hsp list is sorted by score
    let mut hsps = hsp_list.hsps_mut();
    while let [first, others @ ..] = hsps {
        hsps = others;
        let Some(first) = first else {
            continue;
        };
        o = first.query.offset - range_diff;
        e = first.query.end + range_diff;
        if o < 0 {
            o = 0;
        }
        if e < 0 {
            e = first.query.end;
        }
        for hsp in hsps.iter_mut() {
            hsp.take_if(|hsp| hsp.context == first.context && hsp.query.offset >= o && hsp.query.end <= e);
        }
    }

    blast_hsp_list_purge_null_hs_ps(Some(hsp_list));

    if is_blastn != 0 {
        let mut hsps = hsp_list.hsps_mut();
        while let [first, others @ ..] = hsps {
            hsps = others;
            let Some(first) = first else {
                continue;
            };
            // Flip query offsets of current hsp to target context frame
            let curr_context: i32 = first.context;
            let qlen: i32 = query_info.contexts()[curr_context as usize].query_length;
            let target_context: i32 = if first.query.frame > 0 { curr_context + 1 } else { curr_context - 1 };
            e = qlen - (first.query.offset - range_diff);
            o = qlen - (first.query.end + range_diff);
            for hsp in hsps.iter_mut() {
                hsp.take_if(|hsp| hsp.context == target_context && hsp.query.offset >= o && hsp.query.end <= e);
            }
        }
        blast_hsp_list_purge_null_hs_ps(Some(hsp_list));
    }
    hsp_list.hspcnt
}

/// Reevaluate all ungapped HSPs in an HSP list.
/// This is only done for an ungapped search, or if traceback is
/// already available.
/// Subject sequence is uncompressed and saved here (for nucleotide sequences).
/// The number of identities is calculated for each HSP along the way,
/// hence this function is called for all programs.
/// @param program Type of BLAST program [in]
/// @param hsp_list The list of HSPs for one subject sequence [in] [out]
/// @param query_blk The query sequence [in]
/// @param subject_blk The subject sequence [in] [out]
/// @param word_params Initial word parameters, containing ungapped cutoff
///                    score [in]
/// @param hit_params Hit saving parameters, including cutoff score [in]
/// @param query_info Auxiliary query information [in]
/// @param sbp The statistical information [in]
/// @param score_params Parameters related to scoring [in]
/// @param seq_src The BLAST database structure (for retrieving uncompressed
///             sequence) [in]
/// @param gen_code_string Genetic code string in case of a translated
///                        database search. [in]
pub fn blast_hsp_list_reevaluate_ungapped(
    program: EBlastProgramType,
    hsp_list: Option<&mut BlastHSPList>,
    query_blk: &BLAST_SequenceBlk,
    subject: &mut Option<Box<BLAST_SequenceBlk>>,
    word_params: &BlastInitialWordParameters,
    hit_params: &BlastHitSavingParameters,
    query_info: &BlastQueryInfo,
    sbp: &BlastScoreBlk,
    score_params: &BlastScoringParameters,
    seq_src: Option<&BlastSeqSrc>,
    gen_code_string: Option<GenCodeString>,
) -> i16 {
    let mut subject_start: SubjectPart = SubjectPart::default();
    let mut query_start: &[u8];
    let mut context: i32;
    let mut purge: Boolean;
    let status: i16 = 0;
    let k_translate_subject: Boolean = blast_subject_is_translated(program);
    let k_nucleotide_subject: Boolean = blast_subject_is_nucleotide(program);
    let mut target_t: Option<Box<SBlastTargetTranslation>> = None;

    debug_assert!(score_params.options.gapped_calculation == 0);

    let Some(hsp_list) = hsp_list else {
        return status;
    };

    if hsp_list.hspcnt == 0 {
        /* All HSPs have been deleted */
        return status;
    }

    /* Retrieve the unpacked subject sequence and save it in the
    sequence_start element of the subject structure.
    NB: for the BLAST 2 Sequences case, the uncompressed sequence must
    already be there */
    if let Some(seq_src) = seq_src {
        /* Wrap subject sequence block into a BlastSeqSrcGetSeqArg structure, which is
        needed by the BlastSeqSrc API. */
        /* If this was a protein subject, leave as is. */
        if k_nucleotide_subject != 0 {
            let mut seq_arg = BlastSeqSrcGetSeqArg::default();
            seq_arg.oid = subject.as_ref().unwrap().oid;
            seq_arg.encoding = (if k_translate_subject != 0 {
                eBlastEncodingNcbi4na as i32
            } else {
                eBlastEncodingNucleotide as i32
            }) as EBlastEncoding;
            seq_arg.check_oid_exclusion = TRUE;
            seq_arg.seq = subject.take();
            /* Return the packed sequence to the database */
            blast_seq_src_release_sequence(seq_src, &mut seq_arg);
            /* Get the unpacked sequence */
            let result = blast_seq_src_get_sequence(seq_src, &mut seq_arg);
            *subject = seq_arg.seq.take();
            if BLAST_SEQSRC_EXCLUDED == result as i32 {
                hsp_list.hsps_mut().fill_with(|| None);
                blast_hsp_list_purge_null_hs_ps(Some(hsp_list));
                return 0;
            } else if status < 0 {
                return status;
            }
        }
    }

    let subject_blk = subject.as_mut().unwrap();
    if k_translate_subject != 0 {
        let Some(gen_code_string) = gen_code_string else {
            return -1;
        };
        /* Get the translation buffer */
        blast_target_translation_new(
            subject_blk,
            gen_code_string,
            program,
            score_params.options.is_ooframe,
            &mut target_t,
        );
    } else {
        /* Store sequence in blastna encoding in sequence_start */
        if !subject_blk.sequence_start.is_null() {
            subject_start = SubjectPart { residues: &subject_blk.sequence_start, first: -1 };
        } else {
            subject_start = SubjectPart::from(&subject_blk.sequence[..]);
        }
    }

    purge = FALSE;
    for place in hsp_list.hsps_mut() {
        let mut delete_hsp: Boolean = FALSE;
        let Some(hsp) = place.as_deref_mut() else {
            continue;
        };

        context = hsp.context;

        query_start = &query_blk.sequence[query_info.contexts()[context as usize].query_offset as usize..];

        if k_translate_subject != 0 {
            subject_start = blast_hsp_get_target_translation(target_t.as_mut().unwrap(), Some(hsp), None);
        }

        if k_nucleotide_subject != 0 {
            delete_hsp = blast_hsp_reevaluate_with_ambiguities_ungapped(
                hsp,
                query_start,
                subject_start,
                word_params,
                sbp,
                k_translate_subject,
            );
        }

        if delete_hsp == 0 {
            let query_nomask: &[u8] =
                &query_blk.nomask()[query_info.contexts()[context as usize].query_offset as usize..];
            let mut align_length: i32 = 0;
            blast_hsp_get_num_identities_and_positives(
                query_nomask,
                subject_start,
                hsp,
                &score_params.options,
                Some(&mut align_length),
                Some(sbp),
            );

            delete_hsp = blast_hsp_test(hsp, &hit_params.options, align_length);
        }
        if delete_hsp != 0 {
            /* This HSP is now below the cutoff */
            *place = None;
            purge = TRUE;
        }
    }

    if purge != 0 {
        blast_hsp_list_purge_null_hs_ps(Some(hsp_list));
    }

    /* Sort the HSP array by score (scores may have changed!) */
    blast_hsp_list_sort_by_score(Some(hsp_list));
    blast_hsp_list_adjust_odd_blastn_scores(Some(hsp_list), FALSE, sbp);
    0
}

/// Combine two HSP lists, without altering the individual HSPs, and without
/// reallocating the HSP array.
/// @param hsp_list New HSP list [in]
/// @param combined_hsp_list Old HSP list, to which new HSPs are added [in] [out]
/// @param new_hspcnt How many HSPs to save in the combined list? The extra ones
///                   are freed. The best scoring HSPs are saved. This argument
///                   cannot be greater than the allocated size of the
///                   combined list's HSP array. [in]
pub extern "C-unwind" fn s_blast_hsp_lists_combine_by_score(
    hsp_list: &mut BlastHSPList,
    combined_hsp_list: &mut BlastHSPList,
    new_hspcnt: i32,
) {
    debug_assert!(new_hspcnt <= combined_hsp_list.allocated);

    if new_hspcnt >= hsp_list.hspcnt + combined_hsp_list.hspcnt {
        /* All HSPs from both arrays are saved */
        let index = combined_hsp_list.hspcnt as usize;
        combined_hsp_list.hspcnt = new_hspcnt;
        let new = hsp_list.hsps_mut().iter_mut().filter_map(Option::take);
        for (place, hsp) in combined_hsp_list.hsps_mut()[index..].iter_mut().zip(new) {
            *place = Some(hsp);
        }
        blast_hsp_list_sort_by_score(Some(combined_hsp_list));
    } else {
        /* Not all HSPs are be saved; sort both arrays by score and save only
        the new_hspcnt best ones.
        For the merged set of HSPs, allocate array the same size as in the
        old HSP list. */
        let mut new_hsp_array: CArray<Option<Box<BlastHSP>>> =
            CArray::with_defaults(combined_hsp_list.allocated as usize);

        blast_hsp_list_sort_by_score(Some(combined_hsp_list));
        blast_hsp_list_sort_by_score(Some(hsp_list));
        let old = combined_hsp_list.hsps_mut();
        let new = hsp_list.hsps_mut();
        let (mut index1, mut index2) = (0, 0);
        for place in &mut new_hsp_array[..new_hspcnt as usize] {
            if index1 < old.len()
                && (index2 >= new.len()
                    || score_compare_hs_ps(old[index1].as_deref(), new[index2].as_deref()) <= 0)
            {
                *place = old[index1].take();
                index1 += 1;
            } else {
                *place = new[index2].take();
                index2 += 1;
            }
        }
        /* Free the extra HSPs that could not be saved */
        old[index1..].fill_with(|| None);
        new[index2..].fill_with(|| None);
        /* Point combined_hsp_list's HSP array to the new one */
        combined_hsp_list.hsp_array = Some(new_hsp_array);
        combined_hsp_list.hspcnt = new_hspcnt;
    }

    /* Second HSP list now does not own any HSPs */
    hsp_list.hspcnt = 0;
}

/// Append one HSP list to the other. Discard lower scoring HSPs if there is
/// not enough space to keep all.
/// @param old_hsp_list_ptr list of HSPs, will be NULLed out on return [in|out]
/// @param combined_hsp_list_ptr Pointer to the combined list of HSPs, possibly
///                              containing previously saved HSPs [in] [out]
/// @param hsp_num_max Maximal allowed number of HSPs to save (unlimited if INT4_MAX) [in]
/// @return Status: 0 on success, -1 on failure.
pub extern "C-unwind" fn blast_hsp_list_append(
    old_hsp_list_ptr: &mut Option<Box<BlastHSPList>>,
    combined_hsp_list_ptr: &mut Option<Box<BlastHSPList>>,
    hsp_num_max: i32,
) -> i16 {
    let Some(mut hsp_list) = old_hsp_list_ptr.take_if(|hsp_list| hsp_list.hspcnt != 0) else {
        return 0;
    };

    /* If no previous HSP list, return a pointer to the old one */
    let Some(combined_hsp_list) = combined_hsp_list_ptr else {
        *combined_hsp_list_ptr = Some(hsp_list);
        return 0;
    };

    /* Just append new list to the end of the old list, in case of
    multiple frames of the subject sequence */
    let new_hspcnt: i32 = MIN(combined_hsp_list.hspcnt + hsp_list.hspcnt, hsp_num_max);
    if new_hspcnt > combined_hsp_list.allocated && combined_hsp_list.do_not_reallocate == 0 {
        let new_allocated: i32 = MIN(2 * new_hspcnt, hsp_num_max);
        combined_hsp_list.reallocate(new_allocated);
    }
    if combined_hsp_list.allocated == hsp_num_max {
        combined_hsp_list.do_not_reallocate = TRUE;
    }

    s_blast_hsp_lists_combine_by_score(&mut hsp_list, combined_hsp_list, new_hspcnt);

    0
}

/// Merge an HSP list from a chunk of the subject sequence into a previously
/// computed HSP list.
/// @param hsp_list Contains HSPs from the new chunk [in]
/// @param combined_hsp_list_ptr Contains HSPs from previous chunks [in] [out]
/// @param hsp_num_max Maximal allowed number of HSPs to save (unlimited if INT4_MAX) [in]
/// @param split_points Offset The sequence offset (query or subject) that is
///             the boundary between HSPs in combined_hsp_list and hsp_list. [in]
/// @param contexts_per_query If positive, the number of query contexts
///                    that hits can contain. If negative, the (one) split
///                    point occurs on the subject sequence [in]
/// @param chunk_overlap_size The length of the overlap region between the
///                    sequence region containing hsp_list and that
///                    containing combined_hsp_list [in]
/// @param allow_gap Allow merging HSPs at different diagonals [in]
/// @param short_reads Assume that queries are shorter than the database
///                    overlap region [in]
/// @return 0 if HSP lists have been merged successfully, -1 otherwise.
pub fn blast_hsp_lists_merge(
    hsp_list_ptr: &mut Option<Box<BlastHSPList>>,
    combined_hsp_list_ptr: &mut Option<Box<BlastHSPList>>,
    hsp_num_max: i32,
    split_offsets: &[i32],
    contexts_per_query: i32,
    chunk_overlap_size: i32,
    allow_gap: Boolean,
    short_reads: Boolean,
) -> i16 {
    let mut hspcnt1: usize;
    let mut hspcnt2: usize;
    let mut new_hspcnt: i32 = 0;
    let mut start_diag: i32;
    let mut end_diag: i32;
    let mut offset_idx: usize;

    let Some(mut hsp_list) = hsp_list_ptr.take_if(|hsp_list| hsp_list.hspcnt != 0) else {
        return 0;
    };

    /* If no previous HSP list, just return a copy of the new one. */
    let Some(combined_hsp_list) = combined_hsp_list_ptr else {
        *combined_hsp_list_ptr = Some(hsp_list);
        return 0;
    };
    let hspp1 = combined_hsp_list.hsps_mut();
    let hspp2 = hsp_list.hsps_mut();

    /* Merge the two HSP lists for successive chunks of the subject sequence.
    First put all HSPs that intersect the overlap region at the front of
    the respective HSP arrays. Note that if the query sequence is
    assumed split, each context of the query sequence can have a
    different split point */
    hspcnt2 = 0;
    hspcnt1 = hspcnt2;

    if contexts_per_query < 0 {
        /* subject seq is split */
        for index1 in 0..hspp1.len() {
            let hsp1 = hspp1[index1].as_ref().unwrap();
            if hsp1.subject.end > split_offsets[0] {
                /* At least part of this HSP lies in the overlap strip. */
                hspp1.swap(hspcnt1, index1);
                hspcnt1 += 1;
            }
        }
        for index2 in 0..hspp2.len() {
            let hsp2 = hspp2[index2].as_ref().unwrap();
            if hsp2.subject.offset < split_offsets[0] + chunk_overlap_size {
                /* At least part of this HSP lies in the overlap strip. */
                hspp2.swap(hspcnt2, index2);
                hspcnt2 += 1;
            }
        }
    } else {
        /* query seq is split */
        /* An HSP can be a candidate for merging if it lies in the
        overlap region. Whether this is true depends on whether the
        HSP starts to the left of the split point, or ends to the
        right of the overlap region. A complication is that 'left'
        and 'right' have opposite meaning when the HSP is on the
        minus strand of the query sequence */
        for index1 in 0..hspp1.len() {
            let hsp1 = hspp1[index1].as_ref().unwrap();
            offset_idx = (hsp1.context % contexts_per_query) as usize;
            if split_offsets[offset_idx] < 0 {
                continue;
            }
            if hsp1.query.frame >= 0 && hsp1.query.end > split_offsets[offset_idx]
                || hsp1.query.frame < 0
                    && hsp1.query.offset < split_offsets[offset_idx] + chunk_overlap_size
            {
                /* At least part of this HSP lies in the overlap strip. */
                hspp1.swap(hspcnt1, index1);
                hspcnt1 += 1;
            }
        }
        for index2 in 0..hspp2.len() {
            let hsp2 = hspp2[index2].as_ref().unwrap();
            offset_idx = (hsp2.context % contexts_per_query) as usize;
            if split_offsets[offset_idx] < 0 {
                continue;
            }
            if hsp2.query.frame < 0 && hsp2.query.end > split_offsets[offset_idx]
                || hsp2.query.frame >= 0
                    && hsp2.query.offset < split_offsets[offset_idx] + chunk_overlap_size
            {
                /* At least part of this HSP lies in the overlap strip. */
                hspp2.swap(hspcnt2, index2);
                hspcnt2 += 1;
            }
        }
    }

    /* the merge process is independent of whether merging happens
    between query chunks or subject chunks */
    if hspcnt1 > 0 && hspcnt2 > 0 {
        for hsp1 in &mut hspp1[..hspcnt1] {
            let hsp1 = hsp1.as_deref_mut().unwrap();

            for place in &mut hspp2[..hspcnt2] {
                /* Skip already deleted HSPs, or HSPs from different contexts */
                let Some(hsp2) = place.as_deref_mut() else {
                    continue;
                };
                if hsp1.context != hsp2.context {
                    continue;
                }

                /* Short read qureies are shorter than the overlap region and may
                already have a traceback */
                if short_reads != 0 {
                    *place = None;
                    continue;
                }

                /* we have to determine the starting diagonal of one HSP
                and the ending diagonal of the other */
                if contexts_per_query < 0 || hsp1.query.frame >= 0 {
                    end_diag = s_hsp_end_diag(hsp1);
                    start_diag = s_hsp_start_diag(hsp2);
                } else {
                    end_diag = s_hsp_end_diag(hsp2);
                    start_diag = s_hsp_start_diag(hsp1);
                }

                if ABS(end_diag - start_diag) < OVERLAP_DIAG_CLOSE {
                    if s_blast_merge_two_hs_ps(hsp1, hsp2, allow_gap) != 0 {
                        /* Free the second HSP. */
                        *place = None;
                    }
                }
            }
        }

        /* Purge the nulled out HSPs from the new HSP list */
        blast_hsp_list_purge_null_hs_ps(Some(&mut hsp_list));
    }

    /* The new number of HSPs is now the sum of the remaining counts in the
    two lists, but if there is a restriction on the number of HSPs to keep,
    it might have to be reduced. */
    new_hspcnt = MIN(hsp_list.hspcnt + combined_hsp_list.hspcnt, hsp_num_max);

    if new_hspcnt >= combined_hsp_list.allocated - 1 && combined_hsp_list.do_not_reallocate == FALSE {
        let new_allocated: i32 = MIN(2 * new_hspcnt, hsp_num_max);
        if new_allocated > combined_hsp_list.allocated {
            combined_hsp_list.reallocate(new_allocated);
        } else {
            combined_hsp_list.do_not_reallocate = TRUE;
        }
        new_hspcnt = MIN(new_hspcnt, combined_hsp_list.allocated);
    }

    s_blast_hsp_lists_combine_by_score(&mut hsp_list, combined_hsp_list, new_hspcnt);

    0
}

/// Adjust subject offsets in an HSP list if only part of the subject sequence
/// was searched. Used when long subject sequence is split into more manageable
/// chunks.
/// @param hsp_list List of HSPs from a chunk of a subject sequence [in]
/// @param offset Offset where the chunk starts [in]
pub extern "C-unwind" fn blast_hsp_list_adjust_offsets(hsp_list: &mut BlastHSPList, offset: i32) {
    if offset == 0 {
        return;
    }

    for hsp in hsp_list.hsps_mut().iter_mut().flatten() {
        hsp.subject.offset += offset;
        hsp.subject.end += offset;
        hsp.subject.gapped_start += offset;
    }
}

/// For nucleotide BLAST, if the match reward score is equal to 2,
/// random alignments are dominated by runs of exact matches, which all have even
/// scores. This makes it impossible to estimate statistical parameters correctly
/// for odd scores. Hence the raw score formula is adjusted - all scores are
/// rounded down to the nearest even value in order to provide a conservative estimate.
/// @param hsp_list HSP list structure to adjust scores for. [in] [out]
/// @param gapped_calculation not an ungapped alignment [in]
/// @param sbp used for round_down Boolean
pub extern "C-unwind" fn blast_hsp_list_adjust_odd_blastn_scores(
    hsp_list: Option<&mut BlastHSPList>,
    gapped_calculation: Boolean,
    sbp: &BlastScoreBlk,
) {
    let Some(hsp_list) = hsp_list else {
        return;
    };
    if hsp_list.hspcnt == 0 || gapped_calculation == FALSE || sbp.round_down == FALSE {
        return;
    }

    for hsp in hsp_list.hsps_mut().iter_mut().flatten() {
        hsp.score &= !1i32;
    }

    /* Sort the HSPs again, since the order may have to be different now. */
    blast_hsp_list_sort_by_score(Some(hsp_list));
}

/// Callback for sorting hsp lists by their best evalue/score;
/// Evalues are compared with the condition that if both are close enough to
/// zero (currently < 1.0e-180), they are considered equal.
/// It is assumed that the HSP arrays in each hit list are already sorted by
/// e-value/score.
pub fn s_evalue_compare_hsp_lists(h1: &BlastHSPList, h2: &BlastHSPList) -> i32 {
    /* If any of the HSP lists is empty, it is considered "worse" than the
    other, unless the other is also empty. */
    if h1.hspcnt == 0 && h2.hspcnt == 0 {
        return 0;
    } else if h1.hspcnt == 0 {
        return 1;
    } else if h2.hspcnt == 0 {
        return -1;
    }

    let retval: i32 = s_evalue_comp(h1.best_evalue, h2.best_evalue);
    if retval != 0 {
        return retval;
    }

    let score = |list: &BlastHSPList| list.hsp_array.as_ref().unwrap()[0].as_ref().unwrap().score;
    if score(h1) > score(h2) {
        return -1;
    }
    if score(h1) < score(h2) {
        return 1;
    }

    /* In case of equal best E-values and scores, order will be determined
    by ordinal ids of the subject sequences */
    BLAST_CMP(h2.oid, h1.oid)
}

/// Callback for sorting hsp lists by their best e-value/score, in
/// reverse order - from higher e-value to lower (lower score to higher).
pub fn s_evalue_compare_hsp_lists_rev(v1: &BlastHSPList, v2: &BlastHSPList) -> i32 {
    s_evalue_compare_hsp_lists(v2, v1)
}

/// description in blast_hits.h
pub extern "C-unwind" fn blast_hit_list_new(hitlist_size: i32) -> Box<BlastHitList> {
    Box::new(BlastHitList {
        hsplist_count: 0,
        hsplist_max: hitlist_size,
        worst_evalue: 0.0,
        low_score: INT4_MAX,
        heapified: FALSE,
        hsplist_array: None,
        hsplist_current: 0,
        num_hits: 0,
    })
}

/// description in blast_hits.h
pub extern "C-unwind" fn blast_hit_list_hsp_lists_free(hitlist: Option<&mut BlastHitList>) -> i16 {
    let Some(hitlist) = hitlist else {
        return 0;
    };

    hitlist.hsplist_array = None;

    hitlist.hsplist_count = 0;

    0
}

/// Purge a BlastHitList of empty HSP lists.
/// @param hit_list BLAST hit list structure. [in] [out]
pub extern "C-unwind" fn s_blast_hit_list_purge(hit_list: Option<&mut BlastHitList>) {
    let Some(hit_list) = hit_list else {
        return;
    };

    let lists = hit_list.lists_mut();
    let index = lists.iter().take_while(|list| list.as_ref().unwrap().hspcnt > 0).count();
    /* Free all empty HSP lists */
    lists[index..].fill_with(|| None);
    hit_list.hsplist_count = index as i32;
}

/// Given a BlastHitList* with a heapified HSP list array, remove
///  the worst scoring HSP list and insert the new HSP list in the heap
/// @param hit_list Contains all HSP lists for a given query [in] [out]
/// @param hsp_list A new HSP list to be inserted into the hit list [in]
pub fn s_blast_hit_list_insert_hsp_list_in_heap(hit_list: &mut BlastHitList, hsp_list: Box<BlastHSPList>) {
    let hsplist_count = hit_list.hsplist_count as usize;
    let lists = hit_list.lists_mut();
    lists[0] = Some(hsp_list);
    if hsplist_count >= 2 {
        s_heapify(lists, 0, hsplist_count / 2 - 1, hsplist_count - 1, &|a, b| s_evalue_compare_hsp_lists(a.as_ref().unwrap(), b.as_ref().unwrap()));
    }
    let worst = lists[0].as_mut().unwrap();
    let (worst_evalue, low_score) = (worst.best_evalue, worst.hsps_mut()[0].as_ref().unwrap().score);
    hit_list.worst_evalue = worst_evalue;
    hit_list.low_score = low_score;
}

/// Given a BlastHitList pointer this function makes the
/// hsplist_array larger, up to a maximum size.
/// These incremental increases are mostly an issue for users who
/// put in a very large number for number of hits to save, but only save a few.
/// @param hit_list object containing the hsplist_array to grow [in]
/// @return zero on success, 1 if full already.
pub extern "C-unwind" fn s_blast_hit_list_grow_hsp_list_array(hit_list: &mut BlastHitList) -> i16 {
    let k_start_value: i32 = 100; /* default number of hsplist_array to start with. */


    if hit_list.hsplist_current >= hit_list.hsplist_max {
        return 1;
    }

    let allocated: i32 = if hit_list.hsplist_current <= 0 {
        k_start_value
    } else {
        MIN(2 * hit_list.hsplist_current, hit_list.hsplist_max)
    };
    hit_list.reallocate(allocated);

    0
}

/// Insert a new HSP list into the hit list.
/// Before capacity of the hit list is reached, just add to the end;
/// After that, store in a heap, to ensure efficient insertion and deletion.
/// The heap order is reverse, with worst e-value on top, for convenience
/// of deletion.
/// @param hit_list Contains all HSP lists saved so far [in] [out]
/// @param hsp_list A new HSP list to be inserted into the hit list [in]
pub extern "C-unwind" fn blast_hit_list_update(hit_list: &mut BlastHitList, mut hsp_list: Box<BlastHSPList>) -> i16 {
    hsp_list.best_evalue = s_blast_get_best_evalue(&hsp_list);
    /* NCBI_FAKE_WARNING */
    /* _DEBUG */
    if hit_list.hsplist_count < hit_list.hsplist_max {
        /* If the array of HSP lists for this query is not yet allocated,
        do it here */
        if hit_list.hsplist_current == hit_list.hsplist_count {
            let status: i16 = s_blast_hit_list_grow_hsp_list_array(hit_list);
            if status != 0 {
                return status;
            }
        }
        /* Just add to the end; sort later */
        hit_list.worst_evalue = MAX(hsp_list.best_evalue, hit_list.worst_evalue);
        hit_list.low_score = MIN(hsp_list.hsps()[0].as_ref().unwrap().score, hit_list.low_score);
        hit_list.hsplist_array.as_mut().unwrap()[hit_list.hsplist_count as usize] = Some(hsp_list);
        hit_list.hsplist_count += 1;
    } else {
        let mut evalue_order: i32 = 0;
        if hit_list.heapified == 0 {
            /* make sure all hsp_list is sorted */
            for hsp_list in hit_list.lists_mut() {
                blast_hsp_list_sort_by_evalue(hsp_list.as_deref_mut());
                let hsp_list = hsp_list.as_mut().unwrap();
                hsp_list.best_evalue = s_blast_get_best_evalue(hsp_list);
            }
            s_create_heap(hit_list.lists_mut(), &|a, b| s_evalue_compare_hsp_lists(a.as_ref().unwrap(), b.as_ref().unwrap()));
            hit_list.heapified = TRUE;
        }

        /* make sure the hsp_list is sorted.  We actually do not need to sort
        the full list: all that we need is the best score.   However, the
        following code assumes hsp_list->hsp_array[0] has the best score. */
        blast_hsp_list_sort_by_evalue(Some(&mut hsp_list));
        hsp_list.best_evalue = s_blast_get_best_evalue(&hsp_list);
        evalue_order = s_evalue_compare_hsp_lists(hit_list.lists()[0].as_ref().unwrap(), &hsp_list);
        if evalue_order < 0 {
            /* This hit list is less significant than any of those already saved;
            discard it. Note that newer hits with score and e-value both equal
            to the current worst will be saved, at the expense of some older
            hit.
            */
            drop(hsp_list);
        } else {
            s_blast_hit_list_insert_hsp_list_in_heap(hit_list, hsp_list);
        }
    }
    0
}

/// Purges a BlastHitList of NULL HSP lists.
/// @param hit_list BLAST hit list to purge. [in] [out]
pub extern "C-unwind" fn blast_hit_list_purge_null_hsp_lists(hit_list: Option<&mut BlastHitList>) -> i16 {
    let Some(hit_list) = hit_list else {
        return 0;
    };
    if hit_list.hsplist_count == 0 {
        return 0;
    }

    let mut kept = 0;
    let lists = hit_list.lists_mut();
    for index in 0..lists.len() {
        if lists[index].is_some() {
            lists.swap(kept, index);
            kept += 1;
        }
    }

    hit_list.hsplist_count = kept as i32;

    0
}

/// Sort BlastHitLIst bon evalue
///  @param hit_lsit BLAST hit list to be sorted [in] [out]
pub extern "C-unwind" fn blast_hit_list_sort_by_evalue(mut hit_list: Option<&mut BlastHitList>) -> i16 {
    if let Some(hit_list) = hit_list.as_deref_mut() && hit_list.hsplist_count > 1 {
        qsort_slice(hit_list.lists_mut(), |a, b| s_evalue_compare_hsp_lists(a.as_ref().unwrap(), b.as_ref().unwrap()));
    }
    s_blast_hit_list_purge(hit_list);
    0
}

/// Functions manipulating BlastHSPResults
pub extern "C-unwind" fn blast_hsp_results_new(num_queries: i32) -> Box<BlastHSPResults> {
    Box::new(BlastHSPResults { num_queries, hitlist_array: Some(CArray::with_defaults(num_queries as usize)) })
}

/// Sort each hit list in the BLAST results by best e-value
pub extern "C-unwind" fn blast_hsp_results_sort_by_evalue(results: Option<&mut BlastHSPResults>) -> i16 {
    let Some(results) = results else {
        return 0;
    };

    for hit_list in results.hit_lists_mut() {
        if let Some(hit_list) = hit_list && hit_list.hsplist_count > 1 && hit_list.hsplist_array.is_some() {
            qsort_slice(hit_list.lists_mut(), |a, b| s_evalue_compare_hsp_lists(a.as_ref().unwrap(), b.as_ref().unwrap()));
        }
        s_blast_hit_list_purge(hit_list.as_deref_mut());
    }
    0
}

/// Sort each hit list in the BLAST results by best e-value, in reverse
/// order.
pub extern "C-unwind" fn blast_hsp_results_reverse_sort(results: &mut BlastHSPResults) -> i16 {
    for hit_list in results.hit_lists_mut() {
        if let Some(hit_list) = hit_list && hit_list.hsplist_count > 1 {
            qsort_slice(hit_list.lists_mut(), |a, b| s_evalue_compare_hsp_lists_rev(a.as_ref().unwrap(), b.as_ref().unwrap()));
        }
        s_blast_hit_list_purge(hit_list.as_deref_mut());
    }
    0
}

/// Reverse order of HSP lists in each hit list in the BLAST results.
/// This allows to return HSP lists from the end of the arrays when reading
/// from a collector HSP stream.
pub extern "C-unwind" fn blast_hsp_results_reverse_order(results: &mut BlastHSPResults) -> i16 {
    for hit_list in results.hit_lists_mut().iter_mut().flatten() {
        if hit_list.hsplist_count > 1 {
            /* Swap HSP lists: first with last; second with second from the end,
            etc. */
            hit_list.lists_mut().reverse();
        }
    }
    0
}

/// Auxiliary structure for sorting HSPs
pub struct SHspWrap {
    /// The HSPList to which this HSP belongs: its number in the hit list
    pub hsplist: usize,
    /// HSP described by this structure
    pub hsp: Option<Box<BlastHSP>>,
}

/// callback used to sort a list of encapsulated HSP
///  structures in order of decreasing raw score
///  -RMH-
pub fn s_sort_hsp_wrap_raw_score(wrap1: &SHspWrap, wrap2: &SHspWrap) -> i32 {
    let (score1, score2) = (wrap1.hsp.as_ref().unwrap().score, wrap2.hsp.as_ref().unwrap().score);
    if score1 > score2 {
        return -1;
    }
    if score1 < score2 {
        return 1;
    }

    0
}

/// Apply Cross_match like masklevel to HSP list.  -RMH-
pub extern "C-unwind" fn blast_hsp_results_apply_masklevel(
    results: &mut BlastHSPResults,
    query_info: &BlastQueryInfo,
    masklevel: i32,
    query_length: i32,
) -> i16 {
    /* set up the interval tree; subject offsets are not needed */
    let mut tree = blast_interval_tree_init(0, query_length + 1, 0, 0);

    for hitlist in results.hit_lists_mut().iter_mut().flatten() {
        let hsp_count: i32 = hitlist.lists().iter().map(|hsplist| hsplist.as_ref().unwrap().hspcnt).sum();

        /* empty each HSP into a combined HSP array, then
        sort the array by raw score */
        let mut hsp_array = Vec::with_capacity(hsp_count as usize);

        for (j, hsplist) in hitlist.lists_mut().iter_mut().enumerate() {
            let hsplist = hsplist.as_mut().unwrap();
            hsp_array.extend(hsplist.hsps_mut().iter_mut().map(|hsp| SHspWrap { hsplist: j, hsp: hsp.take() }));
            hsplist.hspcnt = 0;
        }

        qsort_slice(&mut hsp_array, s_sort_hsp_wrap_raw_score);

        /* Starting with the best HSP, use the interval tree to
        check that the query range of each HSP in the list has
        not already been enveloped by too many higher-scoring
        HSPs. If this is not the case, add the HSP back into results */
        blast_interval_tree_reset(&mut tree);

        for SHspWrap { hsplist, hsp } in hsp_array {
            let hsplist = hitlist.lists_mut()[hsplist].as_mut().unwrap();
            let hsp = hsp.unwrap();

            if blast_interval_tree_masks_hsp(&tree, &hsp, query_info, 0, masklevel) != 0 {
                drop(hsp);
            } else {
                blast_interval_tree_add_hsp(&hsp, &mut tree, query_info, eQueryOnlyStrandIndifferent);
                let evalue: f64 = hsp.evalue;
                blast_hsp_list_save_hsp(hsplist, hsp);

                /* the first HSP added back into an HSPList
                automatically has the best e-value */
                // RMH: hmmmmmmm
                if hsplist.hspcnt == 1 {
                    hsplist.best_evalue = evalue;
                }
            }
        }

        /* remove any HSPLists that are still empty after the
        culling process. Sort any remaining lists by score */
        for hsplist in hitlist.lists_mut() {
            if hsplist.as_ref().unwrap().hspcnt == 0 {
                *hsplist = None;
            } else {
                blast_hsp_list_sort_by_score(hsplist.as_deref_mut());
            }
        }
        blast_hit_list_purge_null_hsp_lists(Some(hitlist));
    }

    0
}

/// Blast_HSPResultsInsertHSPList
/// Insert an HSP list to the appropriate place in the results structure.
/// All HSPs in this list must be from the same query and same subject; the oid
/// and query_index fields must be set in the BlastHSPList input structure.
/// @param results The structure holding results for all queries [in] [out]
/// @param hsp_list The results for one query-subject sequence pair. [in]
/// @param hitlist_size Maximal allowed hit list size. [in]
pub extern "C-unwind" fn blast_hsp_results_insert_hsp_list(
    results: &mut BlastHSPResults,
    hsp_list: Option<Box<BlastHSPList>>,
    hitlist_size: i32,
) -> i16 {
    let Some(hsp_list) = hsp_list else {
        return 0;
    };
    if hsp_list.hspcnt == 0 {
        return 0;
    }

    debug_assert!(hsp_list.query_index < results.num_queries);

    let hit_list = &mut results.hit_lists_mut()[hsp_list.query_index as usize];
    blast_hit_list_update(hit_list.get_or_insert_with(|| blast_hit_list_new(hitlist_size)), hsp_list);
    0
}

pub extern "C-unwind" fn phi_blast_hsp_results_split(
    results: Option<&BlastHSPResults>,
    pattern_info: Option<&SPHIQueryInfo>,
) -> Option<CArray<Option<Box<BlastHSPResults>>>> {
    let Some(pattern_info) = pattern_info else {
        return None;
    };
    if pattern_info.num_patterns == 0 {
        return None;
    }

    let num_patterns = pattern_info.num_patterns as usize;

    let mut phi_results: CArray<Option<Box<BlastHSPResults>>> = CArray::with_defaults(num_patterns);

    let Some(hit_list) = results.and_then(|results| results.hit_lists()[0].as_deref()) else {
        return Some(phi_results); /* An empty results set is expected if no hits. */
    };

    /* Temporary per-pattern HSP lists. */
    let mut hsplist_array: Vec<Option<Box<BlastHSPList>>> = Vec::new();
    hsplist_array.resize_with(num_patterns, || None);

    for hsp_list in hit_list.lists() {
        let hsp_list = hsp_list.as_ref().unwrap();
        /* Copy HSPs corresponding to different pattern occurrences into
        separate HSP lists. */
        for hsp in hsp_list.hsps() {
            let hsp = s_blast_hsp_copy(hsp.as_ref().unwrap());
            let pattern_index = hsp.pattern().index as usize;
            let list = hsplist_array[pattern_index].get_or_insert_with(|| blast_hsp_list_new(0));
            list.oid = hsp_list.oid;
            blast_hsp_list_save_hsp(list, hsp);
        }

        /* Save HSP lists corresponding to different pattern occurrences
        in separate results structures. */
        for (results, list) in phi_results.iter_mut().zip(&mut hsplist_array) {
            if let Some(list) = list.take() {
                let results = results.get_or_insert_with(|| blast_hsp_results_new(1));
                blast_hsp_results_insert_hsp_list(results, Some(list), hit_list.hsplist_max);
            }
        }
    }

    /* Sort HSPLists in each of the results structures by e-value. */
    for results in phi_results.iter_mut() {
        blast_hsp_results_sort_by_evalue(results.as_deref_mut());
    }

    Some(phi_results)
}

/// Move all of the hits within an HSPStream into a BlastHSPResults
/// structure.
/// @param hsp_stream The HSPStream [in][out]
/// @param num_queries Number of queries in the search [in]
/// @param hit_param Hit parameters [in]
/// @return The generated collection of HSP results
pub fn blast_hsp_results_from_hsp_stream(
    hsp_stream: &mut BlastHSPStream,
    num_queries: usize,
    bhp: Box<SBlastHitsParameters>,
) -> Box<BlastHSPResults> {
    let mut hsp_list: Option<Box<BlastHSPList>> = None;

    let mut retval = blast_hsp_results_new(num_queries as i32);

    while blast_hsp_stream_read(hsp_stream, &mut hsp_list) != kBlastHSPStream_Eof {
        blast_hsp_results_insert_hsp_list(&mut retval, hsp_list.take(), bhp.prelim_hitlist_size);
    }
    retval
}

/// Comparison function for sorting HSP lists in increasing order of the
/// number of HSPs in a hit. Needed for s_TrimResultsByTotalHSPLimit below.
/// @param v1 Pointer to the first HSP list [in]
/// @param v2 Pointer to the second HSP list [in]
pub fn s_compare_hsplist_hspcnt(r1: &BlastHSPList, r2: &BlastHSPList) -> i32 {
    if r1.hspcnt < r2.hspcnt {
        return -1;
    } else if r1.hspcnt > r2.hspcnt {
        return 1;
    } else {
        return 0;
    }
}

/// Removes extra results if a limit is imposed on the total number of HSPs
/// returned. If the search involves multiple query sequences, the total HSP
/// limit is applied separately to each query.
/// The trimming algorithm makes sure that at least 1 HSP is returned for each
/// database sequence hit. Suppose results for a given query consist of HSP
/// lists for N database sequences, and the limit is T. HSP lists are sorted in
/// order of increasing number of HSPs in each list. Then the algorithm proceeds
/// by leaving at most i*T/N HSPs for the first i HSP lists, for every
/// i = 1, 2, ..., N.
/// @param results Results after preliminary stage of a BLAST search [in|out]
/// @param total_hsp_limit Limit on total number of HSPs [in]
/// @return TRUE if HSP limit has been exceeded, FALSE otherwise.
pub extern "C-unwind" fn s_trim_results_by_total_hsp_limit(results: &mut BlastHSPResults, total_hsp_limit: u32) -> Boolean {
    let mut hsp_limit_exceeded: Boolean = FALSE;

    if total_hsp_limit == 0 {
        return hsp_limit_exceeded;
    }

    for hit_list in results.hit_lists_mut().iter_mut().flatten() {
        /* The count of HSPs is separate for each query. */
        let hsplist_count: i32 = hit_list.hsplist_count;

        let mut hsplist_array: Vec<&mut BlastHSPList> = hit_list.lists_mut().iter_mut().flatten().map(|list| &mut **list).collect();

        qsort_slice(&mut hsplist_array, |a, b| s_compare_hsplist_hspcnt(a, b));

        {
            let mut tot_hsps: i32 = 0; /* total number of HSPs */
            let hsp_per_seq: u32 = MAX(1, total_hsp_limit / hsplist_count as u32);
            for (subj_index, hsp_list) in hsplist_array.into_iter().enumerate() {
                let allowed_hsp_num: i32 = ((subj_index + 1) as u32 * hsp_per_seq - tot_hsps as u32) as i32;
                if hsp_list.hspcnt > allowed_hsp_num {
                    /* Free the extra HSPs */
                    hsp_list.hsps_mut()[allowed_hsp_num as usize..].fill_with(|| None);
                    hsp_list.hspcnt = allowed_hsp_num;
                    hsp_limit_exceeded = TRUE;
                }
                tot_hsps += hsp_list.hspcnt;
            }
        }
    }

    hsp_limit_exceeded
}

#[repr(C)]
pub struct BlastHSPwOid {
    pub hsp: Option<Box<BlastHSP>>,
    pub oid: i32,
}

pub fn s_compare_score_hs_pw_oid(r1: &BlastHSPwOid, r2: &BlastHSPwOid) -> i32 {
    s_evalue_compare_hs_ps(r1.hsp.as_deref(), r2.hsp.as_deref())
}

pub fn s_compare_oid_hs_pw_oid(r1: &BlastHSPwOid, r2: &BlastHSPwOid) -> i32 {
    (r1.oid > r2.oid) as i32
}

/// extended version of the above function. Provides information about query number
/// which exceeded number of HSP.
/// The hsp_limit_exceeded is of results->num_queries size guarantied.
pub fn s_trim_results_by_total_hsp_limit_ex(
    results: &mut BlastHSPResults,
    total_hsp_limit: u32,
    mut hsp_limit_exceeded: Option<&mut [Boolean]>,
) -> Boolean {
    let mut any_hsp_limit_exceeded: Boolean = FALSE;

    if total_hsp_limit == 0 {
        return any_hsp_limit_exceeded;
    }

    for query_index in 0..results.num_queries as usize {
        if let Some(hsp_limit_exceeded) = &mut hsp_limit_exceeded {
            hsp_limit_exceeded[query_index] = FALSE;
        }

        let Some(hit_list) = &results.hit_lists()[query_index] else {
            continue;
        };
        /* The count of HSPs is separate for each query. */
        let total_hsps: i32 = hit_list.lists().iter().map(|list| list.as_ref().unwrap().hspcnt).sum(); /* total number of HSPs */

        if total_hsps as u32 > total_hsp_limit {
            let mut everything_list: Vec<BlastHSPwOid> = Vec::with_capacity(total_hsps as usize);
            let mut hsp_counter: usize;
            let max_hit_list_size: i32 = hit_list.hsplist_max;
            if let Some(hsp_limit_exceeded) = &mut hsp_limit_exceeded {
                hsp_limit_exceeded[query_index] = TRUE;
                any_hsp_limit_exceeded = TRUE;
            }
            for subj_list in results.hit_lists_mut()[query_index].take().unwrap().lists_mut() {
                let subj_list = subj_list.as_mut().unwrap();
                let oid: i32 = subj_list.oid;
                everything_list.extend(subj_list.hsps_mut().iter_mut().map(|hsp| BlastHSPwOid { hsp: hsp.take(), oid }));
            }
            qsort_slice(&mut everything_list, s_compare_score_hs_pw_oid);

            let total_hsp_limit = total_hsp_limit as usize;
            for hsp in &mut everything_list[total_hsp_limit..] {
                hsp.hsp = None;
                hsp.oid = 0x7fffff;
            }

            qsort_slice(&mut everything_list[..total_hsp_limit], s_compare_oid_hs_pw_oid);
            hsp_counter = 0;
            while hsp_counter < total_hsp_limit {
                let hsp_counter_start: usize = hsp_counter;

                while everything_list[hsp_counter].oid == everything_list[hsp_counter + 1].oid
                    && hsp_counter + 1 < total_hsp_limit
                {
                    hsp_counter += 1;
                }
                let num_hsp = hsp_counter - hsp_counter_start + 1;
                let mut subj_list = blast_hsp_list_new(num_hsp as i32);
                subj_list.oid = everything_list[hsp_counter].oid;
                subj_list.query_index = query_index as i32;

                for hsp in &mut everything_list[hsp_counter_start..][..num_hsp] {
                    blast_hsp_list_save_hsp(&mut subj_list, hsp.hsp.take().unwrap());
                }

                blast_hsp_results_insert_hsp_list(results, Some(subj_list), max_hit_list_size);
                hsp_counter += 1;
            }
        }
    }

    any_hsp_limit_exceeded
}

/// As Blast_HSPResultsFromHSPStream, except the total number of
/// HSPs kept for each query does not exceed an explicit limit.
/// The database sequences with the smallest number of hits are
/// saved first, and hits are removed from query i if the average
/// number of hits saved threatens to exceed (max_num_hsps / (number
/// of DB sequences with hits to query i))
/// @param hsp_stream The HSPStream [in][out]
/// @param num_queries Number of queries in the search [in]
/// @param hit_param Hit parameters [in]
/// @param max_num_hsps The limit on the number of HSPs to be
///                     kept for each query sequence [in]
/// @param removed_hsps Set to TRUE if any hits were removed [out]
/// @return The generated collection of HSP results
pub fn blast_hsp_results_from_hsp_stream_with_limit(
    hsp_stream: &mut BlastHSPStream,
    num_queries: u32,
    hit_param: Box<SBlastHitsParameters>,
    max_num_hsps: u32,
    removed_hsps: Option<&mut Boolean>,
) -> Box<BlastHSPResults> {
    let mut rm_hsps: Boolean = FALSE;
    let mut retval = blast_hsp_results_from_hsp_stream(hsp_stream, num_queries as usize, hit_param);

    rm_hsps = s_trim_results_by_total_hsp_limit(&mut retval, max_num_hsps);
    if let Some(removed_hsps) = removed_hsps {
        *removed_hsps = rm_hsps;
    }
    retval
}

/// As Blast_HSPResultsFromHSPStreamWithLimit, except accept and return
/// array of Boolen flags specifying which query exceeded HSP limits.
pub fn blast_hsp_results_from_hsp_stream_with_limit_ex(
    hsp_stream: &mut BlastHSPStream,
    num_queries: u32,
    hit_param: Box<SBlastHitsParameters>,
    max_num_hsps: u32,
    mut removed_hsps: Option<&mut [Boolean]>,
) -> Box<BlastHSPResults> {
    let mut rm_hsps: Boolean = FALSE;
    let mut retval = blast_hsp_results_from_hsp_stream(hsp_stream, num_queries as usize, hit_param);

    rm_hsps = s_trim_results_by_total_hsp_limit_ex(&mut retval, max_num_hsps, removed_hsps.as_deref_mut());
    if let Some(removed_hsps) = removed_hsps {
        removed_hsps[0] = rm_hsps;
    }
    retval
}
