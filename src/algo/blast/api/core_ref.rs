//! Views of the C core's structures for the C++ side: the original uses the pointers.
//!
//! A view is made once from a pointer, which is the unsafe step; what the structure points to is then reached without `unsafe`. A view derefs
//! to its structure for the plain members, but can't replace pointers in it.
use super::blast_aux::{CBlastHSPResults, CSPHIQueryInfo};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, SPHIPatternInfo, SPHIQueryInfo};
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::blast_hits::*;
use crate::algo::blast::core::blast_options::BlastEffectiveLengthsOptions;
use crate::algo::blast::core::blast_query_info::{BlastContextInfo, BlastQueryInfo};
use crate::algo::blast::core::blast_message::Blast_Message;
use crate::algo::blast::core::blast_psi::{PSIDiagnosticsResponse, PSIMatrix, PSIMsa, PSIMsaCell};
use crate::algo::blast::core::blast_stat::{Blast_GumbelBlk, Blast_KarlinBlk, BlastScoreBlk, s_psi_blast_score_matrix_new};
use crate::algo::blast::core::pattern::sphi_query_info_copy;
use crate::algo::blast::core::gapinfo::{EGapAlignOpType, GapEditScript};
use crate::algo::blast::core::jumper::{JumperEdit, JumperEditsBlock};
use crate::algo::blast::core::ncbi_std::Boolean;
use crate::algo::blast::core::spliced_hits::{BlastMappingResults, HSPChain};
use core::ffi::{CStr, c_char};
use core::ops::Deref;

/// A structure of the core that nothing changes while the view exists
pub struct CCoreRef<'a, T>(&'a T);

impl<T> Clone for CCoreRef<'_, T> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<T> Copy for CCoreRef<'_, T> {}

impl<T> Deref for CCoreRef<'_, T> {
    type Target = T;
    fn deref(&self) -> &T {
        self.0
    }
}

impl<'a, T> CCoreRef<'a, T> {
    /// None if the pointer is null.
    ///
    /// # Safety
    /// The structure and all that its pointers lead to must be as the core makes them: pointers are valid or null, and counts are right.
    /// All of it must exist for `'a`, and nothing may change it in this time.
    pub unsafe fn new(p: *const T) -> Option<Self> {
        unsafe { p.as_ref() }.map(CCoreRef)
    }

    /// The structure for as long as the view can exist
    pub fn get_ref(self) -> &'a T {
        self.0
    }

    /// For members of a structure that there is a view of
    fn x_ref<U: 'a>(self, p: *const U) -> Option<CCoreRef<'a, U>> {
        // Safety: that of `new()` includes all that the structure leads to
        unsafe { CCoreRef::new(p) }
    }

    fn x_slice<U: 'a>(self, p: *const U, n: i32) -> &'a [U] {
        if p.is_null() || n <= 0 {
            return &[];
        }
        // Safety: as above
        unsafe { core::slice::from_raw_parts(p, n as usize) }
    }

    fn x_array<U: 'a>(self, p: *mut *mut U, n: i32) -> impl ExactSizeIterator<Item = Option<CCoreRef<'a, U>>> + Clone {
        self.x_slice(p.cast_const(), n).iter().map(move |&p| self.x_ref(p.cast_const()))
    }
}

/// A structure of the core that only the view uses while it exists
pub struct CCoreMut<'a, T>(&'a mut T);

impl<T> Deref for CCoreMut<'_, T> {
    type Target = T;
    fn deref(&self) -> &T {
        self.0
    }
}

impl<'a, T> CCoreMut<'a, T> {
    /// None if the pointer is null.
    ///
    /// # Safety
    /// As for `CCoreRef::new()`, but nothing else may even read it in this time.
    pub unsafe fn new(p: *mut T) -> Option<Self> {
        unsafe { p.as_mut() }.map(CCoreMut)
    }

    pub fn as_ref(&self) -> CCoreRef<'_, T> {
        CCoreRef(self.0)
    }

    fn x_array<U: 'static>(&mut self, p: *mut *mut U, n: i32) -> impl Iterator<Item = Option<CCoreMut<'_, U>>> {
        // Safety: that of `new()` includes all that the structure leads to, and the pointers in an array are different
        (0..if p.is_null() { 0 } else { n.max(0) as usize }).map(move |i| unsafe { CCoreMut::new(*p.add(i)) })
    }
}

impl CCoreMut<'_, BlastHSPResults> {
    /// The hits of each query
    pub fn hit_lists(&mut self) -> impl Iterator<Item = Option<CCoreMut<'_, BlastHitList>>> {
        self.x_array(self.hitlist_array, self.num_queries)
    }

    /// `PHIBlast_HSPResultsSplit()`: results of their own for each occurrence of the pattern. Empty if there are no results
    pub fn split(&self, pattern_info: CCoreRef<SPHIQueryInfo>) -> Vec<CBlastHSPResults> {
        // Safety: the function returns an array with its own copies, which has to be freed
        unsafe {
            let phi_results = phi_blast_hsp_results_split(self.0, pattern_info.0);
            if phi_results.is_null() {
                return Vec::new();
            }
            let all = (0..pattern_info.num_patterns.max(0) as usize).map(|i| CBlastHSPResults::new(*phi_results.add(i))).collect();
            libc::free(phi_results.cast());
            all
        }
    }
}

impl CCoreMut<'_, BlastQueryInfo> {
    pub fn contexts_mut(&mut self) -> &mut [BlastContextInfo] {
        // Safety: that of `new()`; there are contexts up to the last one, and they have no pointers
        unsafe { core::slice::from_raw_parts_mut(self.0.contexts, (self.0.last_context + 1).max(0) as usize) }
    }

    pub fn set_first_context(&mut self, first_context: i32) {
        self.0.first_context = first_context;
    }

    pub fn set_lengths(&mut self, max_length: u32, min_length: u32) {
        self.0.max_length = max_length;
        self.0.min_length = min_length;
    }
}

impl CCoreMut<'_, BlastHitList> {
    pub fn hsp_lists(&mut self) -> impl Iterator<Item = Option<CCoreMut<'_, BlastHSPList>>> {
        self.x_array(self.hsplist_array, self.hsplist_count)
    }
}

impl CCoreMut<'_, BlastHSPList> {
    pub fn hsps(&mut self) -> impl Iterator<Item = CCoreMut<'_, BlastHSP>> {
        self.x_array(self.hsp_array, self.hspcnt).flatten()
    }

    /// `Blast_HSPListSortByEvalue()`
    pub fn sort_by_evalue(&mut self) {
        // Safety: it reorders the array
        unsafe { blast_hsp_list_sort_by_evalue(self.0) }
    }

    /// `Blast_HSPListGetBitScores()`
    pub fn get_bit_scores(&mut self, gapped_calculation: bool, sbp: CCoreRef<BlastScoreBlk>) {
        // Safety: it sets the bit scores of the HSPs
        unsafe { blast_hsp_list_get_bit_scores(self.0, gapped_calculation as Boolean, sbp.0) };
    }
}

impl CCoreMut<'_, BlastHSP> {
    pub fn set_num_ident(&mut self, num_ident: i32) {
        self.0.num_ident = num_ident;
    }

    pub fn set_subject_frame(&mut self, frame: i16) {
        self.0.subject.frame = frame;
    }
}

impl<'a> CCoreRef<'a, Blast_Message> {
    /// This message and those after it
    pub fn messages(self) -> impl Iterator<Item = CCoreRef<'a, Blast_Message>> {
        core::iter::successors(Some(self), |m| m.x_ref(m.next))
    }

    pub fn text(self) -> &'a [u8] {
        self.x_c_str(self.message)
    }
}

impl<'a> CCoreRef<'a, BLAST_SequenceBlk> {
    /// The sequence, one residue to a byte
    pub fn residues(self) -> &'a [u8] {
        self.x_slice(self.sequence, self.length)
    }

    /// The same number of bytes from the sentinel before it
    pub fn residues_from_start(self) -> &'a [u8] {
        self.x_slice(self.sequence_start, self.length)
    }
}

/// The kinds of statistical parameters that `BlastScoreBlk` has for each context
#[derive(Clone, Copy)]
pub enum EKarlinBlk {
    eStd,
    ePsi,
    eGap,
    eGapStd,
    eGapPsi,
}

impl<'a> CCoreRef<'a, BlastScoreBlk> {
    /// The parameters for a context, one of `number_of_contexts`. None if there are none
    pub fn karlin_blk(self, kind: EKarlinBlk, context: usize) -> Option<&'a Blast_KarlinBlk> {
        let kbp = match kind {
            EKarlinBlk::eStd => self.kbp_std,
            EKarlinBlk::ePsi => self.kbp_psi,
            EKarlinBlk::eGap => self.kbp_gap,
            EKarlinBlk::eGapStd => self.kbp_gap_std,
            EKarlinBlk::eGapPsi => self.kbp_gap_psi,
        };
        self.x_array(kbp, self.number_of_contexts).nth(context).flatten().map(CCoreRef::get_ref)
    }

    pub fn gumbel_blk(self) -> Option<&'a Blast_GumbelBlk> {
        self.x_ref(self.gbp).map(CCoreRef::get_ref)
    }
}

/// Rows or columns of a matrix of the core
type TColumns<'a, T> = Option<Vec<&'a [T]>>;

impl<'a> CCoreRef<'a, PSIMatrix> {
    /// The scores of each position of the query
    pub fn columns(self) -> TColumns<'a, i32> {
        self.x_columns(self.pssm, self.ncols, self.nrows)
    }
}

impl<'a, T> CCoreRef<'a, T> {
    /// For the functions of the core that only read it
    pub fn as_ptr(self) -> *mut T {
        core::ptr::from_ref(self.0).cast_mut()
    }

    fn x_columns<U: 'a>(self, data: *mut *mut U, ncols: u32, nrows: u32) -> TColumns<'a, U> {
        (!data.is_null()).then(|| self.x_slice(data.cast_const(), ncols as i32).iter().map(|&p| self.x_slice(p.cast_const(), nrows as i32)).collect())
    }

    fn x_c_str(self, p: *const c_char) -> &'a [u8] {
        // Safety: that of `new()`
        if p.is_null() { &[] } else { unsafe { CStr::from_ptr(p) }.to_bytes() }
    }
}

impl<'a> CCoreRef<'a, PSIDiagnosticsResponse> {
    pub fn residue_freqs(self) -> TColumns<'a, u32> {
        self.x_columns((*self).residue_freqs, self.query_length, self.alphabet_size)
    }
    pub fn weighted_residue_freqs(self) -> TColumns<'a, f64> {
        self.x_columns((*self).weighted_residue_freqs, self.query_length, self.alphabet_size)
    }
    pub fn frequency_ratios(self) -> TColumns<'a, f64> {
        self.x_columns((*self).frequency_ratios, self.query_length, self.alphabet_size)
    }
}

/// The members of the diagnostics with a value for each position of the query. None if it wasn't requested
macro_rules! VECTORS {
    ($($member:ident: $t:ty),*) => {
        impl<'a> CCoreRef<'a, PSIDiagnosticsResponse> {
            $(pub fn $member(self) -> Option<&'a [$t]> {
                let p = (*self).$member;
                (!p.is_null()).then(|| self.x_slice(p.cast_const(), self.query_length as i32))
            })*
        }
    };
}
VECTORS!(information_content: f64, gapless_column_weights: f64, sigma: f64, interval_sizes: u32, num_matching_seqs: u32, independent_observations: f64);

impl CCoreMut<'_, PSIMsa> {
    /// The cells of a sequence; the query is the first one
    pub fn row_mut(&mut self, seq_index: usize) -> &mut [PSIMsaCell] {
        // Safety: that of `new()`; there is a row for the query and each sequence
        unsafe {
            let dimensions = &*self.0.dimensions;
            assert!(seq_index <= dimensions.num_seqs as usize);
            core::slice::from_raw_parts_mut(*self.0.data.add(seq_index), dimensions.query_length as usize)
        }
    }
}

impl CCoreMut<'_, BlastScoreBlk> {
    /// The parameters for PSI-BLAST of the only query, ungapped and gapped
    pub fn psi_karlin_blks_mut(&mut self) -> [Option<&mut Blast_KarlinBlk>; 2] {
        // Safety: that of `new()`; these are different structures
        [self.0.kbp_psi, self.0.kbp_gap_psi].map(|kbp| unsafe { kbp.as_ref().and_then(|p| p.as_mut()) })
    }

    /// `SPsiBlastScoreMatrixNew()`: a matrix for a query of `ncols` residues, which `score_blk` owns. Returns the scores and the frequency
    /// ratios of each position.
    pub fn make_psi_matrix(&mut self, ncols: usize) -> Option<(Vec<&mut [i32]>, Vec<&mut [f64]>)> {
        // Safety: the arrays have `ncols` columns of `BLASTAA_SIZE` elements
        unsafe {
            self.0.psi_matrix = s_psi_blast_score_matrix_new(ncols);
            let psi_matrix = self.0.psi_matrix.as_ref()?;
            let (scores, ratios) = ((*psi_matrix.pssm).data, psi_matrix.freq_ratios);
            let len = BLASTAA_SIZE as usize;
            Some((
                (0..ncols).map(|c| core::slice::from_raw_parts_mut(*scores.add(c), len)).collect(),
                (0..ncols).map(|c| core::slice::from_raw_parts_mut(*ratios.add(c), len)).collect(),
            ))
        }
    }
}

impl<'a> CCoreRef<'a, BlastEffectiveLengthsOptions> {
    pub fn searchspaces(self) -> &'a [i64] {
        self.x_slice(self.searchsp_eff, self.num_searchspaces)
    }
}

impl<'a> CCoreRef<'a, BlastHSPList> {
    pub fn hsps(self) -> impl Iterator<Item = CCoreRef<'a, BlastHSP>> {
        self.x_array(self.hsp_array, self.hspcnt).flatten()
    }
}

impl<'a> CCoreRef<'a, BlastHSP> {
    /// The operations of the alignment, and how often each is repeated
    pub fn edit_script(self) -> (&'a [EGapAlignOpType], &'a [i32]) {
        let Some(esp) = self.x_ref::<GapEditScript>(self.gap_info) else {
            return (&[], &[]);
        };
        (self.x_slice(esp.op_type, esp.size), self.x_slice(esp.num, esp.size))
    }

    pub fn mapping(self) -> Option<CCoreRef<'a, BlastHSPMappingInfo>> {
        self.x_ref(self.map_info)
    }

    /// Mismatches and gaps of a mapped read
    pub fn edits(self) -> &'a [JumperEdit] {
        match self.mapping().and_then(|info| self.x_ref::<JumperEditsBlock>(info.edits)) {
            Some(block) => self.x_slice(block.edits, block.num_edits),
            None => &[],
        }
    }

    /// `Blast_HSPGetQueryCoverage()`
    pub fn query_coverage(self, query_length: i32) -> f64 {
        // Safety: it only reads the structure
        unsafe { blast_hsp_get_query_coverage(self.0, query_length) }
    }
}

impl<'a> CCoreRef<'a, BlastMappingResults> {
    /// The first of the chains of each query
    pub fn chains(self) -> impl ExactSizeIterator<Item = Option<CCoreRef<'a, HSPChain>>> + Clone {
        self.x_array(self.chain_array, self.num_queries)
    }
}

impl<'a> CCoreRef<'a, HSPChain> {
    pub fn next(self) -> Option<Self> {
        self.x_ref(self.next)
    }

    /// The chain of the mate
    pub fn pair(self) -> Option<Self> {
        self.x_ref(self.pair)
    }

    pub fn hsps(self) -> impl Iterator<Item = CCoreRef<'a, BlastHSP>> {
        core::iter::successors(self.x_ref(self.hsps), move |h| self.x_ref(h.next)).filter_map(move |h| self.x_ref(h.hsp))
    }
}

impl<'a> CCoreRef<'a, BlastQueryInfo> {
    pub fn contexts(self) -> &'a [BlastContextInfo] {
        self.x_slice(self.contexts, self.last_context + 1)
    }

    pub fn pattern_info(self) -> Option<CCoreRef<'a, SPHIQueryInfo>> {
        self.x_ref(self.pattern_info)
    }
}

impl<'a> CCoreRef<'a, SPHIQueryInfo> {
    pub fn pattern(self) -> &'a [u8] {
        self.x_c_str((*self).pattern)
    }

    /// `SPHIQueryInfoCopy()`
    pub fn copy(self) -> CSPHIQueryInfo {
        // Safety: that of `new()`
        CSPHIQueryInfo::new(unsafe { sphi_query_info_copy(self.0) })
    }

    pub fn occurrences(self) -> &'a [SPHIPatternInfo] {
        self.x_slice(self.occurrences, self.num_patterns)
    }
}
