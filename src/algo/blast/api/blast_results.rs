//! algo/blast/api/blast_results: the results of a search.
//!
//! Objects of `CSearchResults` are shared by `Rc`, and like the original's can be changed by all who have one.
use super::blast_exception::CBlastException;
use super::blast_types::*;
use crate::algo::blast::core::blast_message::{eBlastSevError, eBlastSevWarning};
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_def::SPHIQueryInfo;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_stat::*;
use crate::algo::blast::core::blast_util::blast_get_number_of_contexts;
use crate::algo::blast::core::pattern::{sphi_query_info_copy, sphi_query_info_free};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqlocinfo::{TMaskedQueryRegions, TSeqLocInfoVector};
use ncbi_toolkit::objects::seqalign::*;
use ncbi_toolkit::objects::seqloc::{CSeq_id, seq_id::E_SIC};
use ncbi_toolkit::{NCBI_THROW, STR};
use core::ptr::null_mut;
use libc::{calloc, free};
use std::cell::{Ref, RefCell, RefMut};
use std::rc::Rc;
use std::sync::Arc;

/// Class used to return ancillary data from a blast search, i.e. information that is not the list of
/// hits/scores but rather some of the statistics
pub struct CBlastAncillaryData {
    /// Gumbel parameters for one query
    m_GumbelBlk: *mut Blast_GumbelBlk,
    /// Ungapped Karlin parameters for one query
    m_UngappedKarlinBlk: *mut Blast_KarlinBlk,
    /// Gapped Karlin parameters for one query
    m_GappedKarlinBlk: *mut Blast_KarlinBlk,
    /// Ungapped Karlin parameters for one PSI-BLAST query
    m_PsiUngappedKarlinBlk: *mut Blast_KarlinBlk,
    /// Gapped Karlin parameters for one PSI-BLAST query
    m_PsiGappedKarlinBlk: *mut Blast_KarlinBlk,
    /// Search space used when calculating e-values for one query
    m_SearchSpace: i64,
    /// Length adjustment for boundary conditions
    m_LengthAdjustment: i64,
}

unsafe impl Send for CBlastAncillaryData {}
unsafe impl Sync for CBlastAncillaryData {}

unsafe fn s_initialize_karlin_blk(src: *mut Blast_KarlinBlk) -> *mut Blast_KarlinBlk {
    if !src.is_null() && (*src).lambda >= 0.0 { s_copy_karlin_blk(src) } else { null_mut() }
}

unsafe fn s_copy_karlin_blk(src: *mut Blast_KarlinBlk) -> *mut Blast_KarlinBlk {
    if src.is_null() {
        return null_mut();
    }
    let dest = blast_karlin_blk_new();
    blast_karlin_blk_copy(dest, src);
    dest
}

unsafe fn s_initialize_gumbel_blk(src: *mut Blast_GumbelBlk) -> *mut Blast_GumbelBlk {
    if src.is_null() {
        return null_mut();
    }
    let dest: *mut Blast_GumbelBlk = calloc(1, size_of::<Blast_GumbelBlk>()).cast();
    core::ptr::copy_nonoverlapping(src, dest, 1);
    dest
}

impl CBlastAncillaryData {
    fn x_new() -> Self {
        CBlastAncillaryData {
            m_GumbelBlk: null_mut(),
            m_UngappedKarlinBlk: null_mut(),
            m_GappedKarlinBlk: null_mut(),
            m_PsiUngappedKarlinBlk: null_mut(),
            m_PsiGappedKarlinBlk: null_mut(),
            m_SearchSpace: 0,
            m_LengthAdjustment: 0,
        }
    }

    /// Constructor from the structures of the C core
    pub unsafe fn from_core(program_type: EBlastProgramType, query_number: i32, sbp: *const BlastScoreBlk, query_info: *const BlastQueryInfo) -> Self {
        let mut r = Self::x_new();

        // find the first valid context corresponding to this query
        let context_per_query = blast_get_number_of_contexts(program_type) as i32;
        let first = query_number * context_per_query;
        let Some(ctx_index) = (first..first + context_per_query).find(|c| (*(*query_info).contexts.add(*c as usize)).is_valid != 0) else {
            return r; // we didn't find a valid context :(
        };
        let ctx = &*(*query_info).contexts.add(ctx_index as usize);
        r.m_SearchSpace = ctx.eff_searchsp;
        r.m_LengthAdjustment = ctx.length_adjustment as i64;

        // find the ungapped and gapped Karlin blocks
        let block = |kbp: *mut *mut Blast_KarlinBlk| if kbp.is_null() { null_mut() } else { s_initialize_karlin_blk(*kbp.add(ctx_index as usize)) };
        r.m_UngappedKarlinBlk = block((*sbp).kbp_std);
        r.m_GappedKarlinBlk = block((*sbp).kbp_gap);
        r.m_PsiUngappedKarlinBlk = block((*sbp).kbp_psi);
        r.m_PsiGappedKarlinBlk = block((*sbp).kbp_gap_psi);
        r.m_GumbelBlk = s_initialize_gumbel_blk((*sbp).gbp);
        r
    }

    /// Constructor from (ungapped, gapped) pairs of the statistical parameters
    pub fn new(lambda: (f64, f64), k: (f64, f64), h: (f64, f64), effective_search_space: i64, is_psiblast: bool) -> Self {
        let block = |Lambda, K, H| unsafe {
            let r = blast_karlin_blk_new();
            (*r).lambda = Lambda;
            (*r).k = K;
            (*r).h = H;
            r
        };
        let gapped = block(lambda.1, k.1, h.1);
        let ungapped = block(lambda.0, k.0, h.0);
        let mut r = Self::x_new();
        if is_psiblast {
            r.m_PsiGappedKarlinBlk = gapped;
            r.m_PsiUngappedKarlinBlk = ungapped;
        } else {
            r.m_GappedKarlinBlk = gapped;
            r.m_UngappedKarlinBlk = ungapped;
        }
        r.m_SearchSpace = effective_search_space;
        r
    }

    /// Retrieve gumbel parameters
    pub fn get_gumbel_blk(&self) -> *const Blast_GumbelBlk {
        self.m_GumbelBlk
    }
    /// Retrieve ungapped Karlin parameters
    pub fn get_ungapped_karlin_blk(&self) -> *const Blast_KarlinBlk {
        self.m_UngappedKarlinBlk
    }
    /// Retrieve gapped Karlin parameters
    pub fn get_gapped_karlin_blk(&self) -> *const Blast_KarlinBlk {
        self.m_GappedKarlinBlk
    }
    /// Retrieve PSI-BLAST ungapped Karlin parameters
    pub fn get_psi_ungapped_karlin_blk(&self) -> *const Blast_KarlinBlk {
        self.m_PsiUngappedKarlinBlk
    }
    /// Retrieve PSI-BLAST gapped Karlin parameters
    pub fn get_psi_gapped_karlin_blk(&self) -> *const Blast_KarlinBlk {
        self.m_PsiGappedKarlinBlk
    }
    /// Retrieve the search space for this query sequence
    pub fn get_search_space(&self) -> i64 {
        self.m_SearchSpace
    }
    /// Retrieve the length adjustment for boundary conditions
    pub fn get_length_adjustment(&self) -> i64 {
        self.m_LengthAdjustment
    }
    pub fn set_length_adjustment(&mut self, len_adj: i32) {
        self.m_LengthAdjustment = len_adj as i64;
    }
}

impl Clone for CBlastAncillaryData {
    /// `do_copy`, which leaves out the length adjustment.
    fn clone(&self) -> Self {
        unsafe {
            CBlastAncillaryData {
                m_GumbelBlk: s_initialize_gumbel_blk(self.m_GumbelBlk),
                m_UngappedKarlinBlk: s_copy_karlin_blk(self.m_UngappedKarlinBlk),
                m_GappedKarlinBlk: s_copy_karlin_blk(self.m_GappedKarlinBlk),
                m_PsiUngappedKarlinBlk: s_copy_karlin_blk(self.m_PsiUngappedKarlinBlk),
                m_PsiGappedKarlinBlk: s_copy_karlin_blk(self.m_PsiGappedKarlinBlk),
                m_SearchSpace: self.m_SearchSpace,
                m_LengthAdjustment: 0,
            }
        }
    }
}

impl Drop for CBlastAncillaryData {
    fn drop(&mut self) {
        unsafe {
            blast_karlin_blk_free(self.m_UngappedKarlinBlk);
            blast_karlin_blk_free(self.m_GappedKarlinBlk);
            blast_karlin_blk_free(self.m_PsiUngappedKarlinBlk);
            blast_karlin_blk_free(self.m_PsiGappedKarlinBlk);
            free(self.m_GumbelBlk.cast());
        }
    }
}

/// Search Results for One Query.
pub struct CSearchResults {
    /// this query's id
    m_QueryId: Option<CSeq_id>,
    /// alignments for this query
    m_Alignment: RefCell<Option<Arc<CSeq_align_set>>>,
    /// error/warning messages for this query
    m_Errors: TQueryMessages,
    /// this query's masked regions
    m_Masks: RefCell<TMaskedQueryRegions>,
    /// the matching subject masks
    m_SubjectMasks: RefCell<TSeqLocInfoVector>,
    /// non-alignment ancillary data for this query
    m_AncillaryData: Option<Arc<CBlastAncillaryData>>,
    /// RID.
    m_RID: RefCell<string>,
    /// PHI-BLAST information.
    m_PhiQueryInfo: *mut SPHIQueryInfo,
}

impl CSearchResults {
    /// `phi_query_info`, which may be null, is copied.
    pub unsafe fn new(query: Option<CSeq_id>, align: Option<Arc<CSeq_align_set>>, errs: TQueryMessages, ancillary_data: Option<Arc<CBlastAncillaryData>>, query_masks: Option<&TMaskedQueryRegions>, phi_query_info: *const SPHIQueryInfo) -> Self {
        CSearchResults {
            m_QueryId: query,
            m_Alignment: RefCell::new(align),
            m_Errors: errs,
            m_Masks: RefCell::new(query_masks.cloned().unwrap_or_default()),
            m_SubjectMasks: RefCell::default(),
            m_AncillaryData: ancillary_data,
            m_RID: RefCell::default(),
            m_PhiQueryInfo: if phi_query_info.is_null() { null_mut() } else { sphi_query_info_copy(phi_query_info) },
        }
    }

    /// Sets the RID for these results.
    pub fn set_rid(&self, rid: &string) {
        self.m_RID.borrow_mut().clone_from(rid);
    }

    /// Returns the RID
    pub fn get_rid(&self) -> string {
        self.m_RID.borrow().clone()
    }

    /// Accessor for the Seq-align results
    pub fn get_seq_align(&self) -> Option<Arc<CSeq_align_set>> {
        self.m_Alignment.borrow().clone()
    }

    /// Accessor for the Seq-align results to modify; copies them if somebody else has them too.
    pub fn set_seq_align(&self) -> Option<RefMut<'_, CSeq_align_set>> {
        RefMut::filter_map(self.m_Alignment.borrow_mut(), |a| a.as_mut().map(Arc::make_mut)).ok()
    }

    /// Return true if there are any alignments for this query
    pub fn has_alignments(&self) -> bool {
        self.m_Alignment.borrow().as_ref().and_then(|a| a.first()).is_some_and(|a| !matches!(a.segs, CSeq_align_C_Segs::e_not_set))
    }

    /// Accessor for the query's sequence identifier
    pub fn get_seq_id(&self) -> Option<&CSeq_id> {
        self.m_QueryId.as_ref()
    }

    /// Accessor for the query's search ancillary
    pub fn get_ancillary_data(&self) -> Option<&Arc<CBlastAncillaryData>> {
        self.m_AncillaryData.as_ref()
    }

    /// Accessor for the error/warning messages for this query. The original's default is eBlastSevError.
    pub fn get_errors(&self, min_severity: i32) -> TQueryMessages {
        let mut errs = TQueryMessages::default();
        errs.extend(self.m_Errors.iter().filter(|m| m.get_severity() as i32 >= min_severity).cloned());
        errs
    }

    /// Returns true if there are errors among the results for this object
    pub fn has_errors(&self) -> bool {
        self.m_Errors.iter().any(|m| m.get_severity() >= eBlastSevError)
    }

    /// Returns true if there are warnings among the results for this object
    pub fn has_warnings(&self) -> bool {
        self.m_Errors.iter().any(|m| m.get_severity() == eBlastSevWarning)
    }

    fn x_message_strings(&self, wanted: impl Fn(&CSearchMessage) -> bool) -> string {
        if self.m_Errors.is_empty() {
            return string::new();
        }
        let mut retval = self.m_Errors.get_query_id();
        if !retval.is_empty() {
            // in case the query id is not known
            retval.extend_from_slice(b": ");
        }
        for m in self.m_Errors.iter().filter(|m| wanted(m)) {
            retval = STR!(retval, m.get_message(false), " ");
        }
        retval
    }

    /// Accessor for the error strings for this query
    pub fn get_error_strings(&self) -> string {
        self.x_message_strings(|m| m.get_severity() >= eBlastSevError)
    }

    /// Accessor for the warning strings for this query
    pub fn get_warning_strings(&self) -> string {
        self.x_message_strings(|m| m.get_severity() == eBlastSevWarning)
    }

    /// Retrieve the masked query regions
    pub fn get_masked_query_regions(&self) -> Ref<'_, TMaskedQueryRegions> {
        self.m_Masks.borrow()
    }

    /// Mutator for the masked query regions, intended to be used by CSearchResultSet
    pub fn set_masked_query_regions(&self, flt_query_regions: &TMaskedQueryRegions) {
        self.m_Masks.borrow_mut().clone_from(flt_query_regions);
    }

    /// Retrieve the subject masks: one element per subject that has any
    pub fn get_subject_masks(&self) -> Ref<'_, TSeqLocInfoVector> {
        self.m_SubjectMasks.borrow()
    }

    /// Load the subject masks
    pub fn set_subject_masks(&self, subj_masks: &TSeqLocInfoVector) {
        self.m_SubjectMasks.borrow_mut().clone_from(subj_masks);
    }

    /// Accessor for the pattern information; null if there is none
    pub fn get_phi_query_info(&self) -> *const SPHIQueryInfo {
        self.m_PhiQueryInfo
    }

    /// Trims the number of subjects to at most `max_size`
    pub fn trim_seq_align(&self, max_size: usize) -> Result<(), CException> {
        if !self.has_alignments() {
            return Ok(());
        }
        let mut alignment = self.m_Alignment.borrow_mut();
        if max_size == 0 {
            *alignment = None;
            return Ok(());
        }

        let aligns = deref(alignment.as_mut())?;
        if aligns.len() > max_size {
            let mut num_aligns = 1;
            let mut previous_id = aligns[0].get_seq_id(1)?;
            let mut end = aligns.len();
            for (i, align) in aligns.iter().enumerate().skip(1) {
                if matches!(align.segs, CSeq_align_C_Segs::e_Disc(_)) {
                    num_aligns += 1;
                } else {
                    let sub_id = align.get_seq_id(1)?;
                    if !sub_id.r#match(previous_id) {
                        num_aligns += 1;
                    }
                    if num_aligns > max_size {
                        end = i;
                        break;
                    }
                    previous_id = sub_id;
                }
            }
            if end != aligns.len() {
                Arc::make_mut(aligns).truncate(end);
            }
        }
        Ok(())
    }
}

impl Drop for CSearchResults {
    fn drop(&mut self) {
        if !self.m_PhiQueryInfo.is_null() {
            unsafe { sphi_query_info_free(self.m_PhiQueryInfo) };
        }
    }
}

/// List of query ids.
pub type TQueryIdVector = Vec<Option<CSeq_id>>;
/// typedef for a vector of CRef<CBlastAncillaryData>
pub type TAncillaryVector = Vec<Option<Arc<CBlastAncillaryData>>>;

/// Search Results for All Queries.
///
/// This class is a container of CSearchResults objects, one for each query submitted (if the results
/// are the product of a database search) or one for each query-subject pair (if the results are the
/// product of a BLAST 2 Sequences search).
pub struct CSearchResultSet {
    /// Type of results stored in this object
    m_ResultType: EResultType,
    /// Number of queries
    m_NumQueries: usize,
    /// Vector of results.
    m_Results: Vec<Rc<CSearchResults>>,
    /// True if this is a PHI BLAST search
    m_IsPhiBlast: bool,
    /// Vector of all the query masks
    m_QueryMasks: TSeqLocInfoVector,
}

/// Find the first alignment in a set of blast results, and return the sequence identifier of the first
/// sequence in the alignment. All alignments in the blast results are assumed to contain the same identifier.
fn s_extract_seq_id(align_set: Option<&CSeq_align_set>) -> Result<Option<CSeq_id>, CException> {
    let Some(align) = align_set.and_then(|a| a.first()) else {
        return Ok(None);
    };
    // index 0 = query, index 1 = subject
    const kQueryIndex: i32 = 0;
    if let CSeq_align_C_Segs::e_Disc(disc) = &align.segs
        && disc.is_empty()
    {
        return Ok(None);
    }
    align.get_seq_id(kQueryIndex).map(|id| Some(id.clone()))
}

impl CSearchResultSet {
    /// Default constructor, for use when using the push_back method. The original's default is eDatabaseSearch.
    pub fn with_type(res_type: EResultType) -> Self {
        CSearchResultSet { m_ResultType: res_type, m_NumQueries: 0, m_Results: vec![], m_IsPhiBlast: false, m_QueryMasks: TSeqLocInfoVector::default() }
    }

    /// Parametrized constructor, which finds the query ids in the alignments
    pub fn from_aligns(aligns: TSeqAlignVector, msg_vec: TSearchMessages, res_type: EResultType) -> Result<Self, CException> {
        let queries = aligns.iter().map(|a| s_extract_seq_id(a.as_deref())).collect::<Result<_, _>>()?;
        let ancillary_data = vec![None; aligns.len()]; // no ancillary_data
        unsafe { Self::new(queries, aligns, msg_vec, ancillary_data, None, res_type, null_mut()) }
    }

    /// Parametrized constructor. `phi_query_info` may be null.
    pub unsafe fn new(queries: TQueryIdVector, aligns: TSeqAlignVector, msg_vec: TSearchMessages, mut ancillary_data: TAncillaryVector, query_masks: Option<&TSeqLocInfoVector>, res_type: EResultType, phi_query_info: *const SPHIQueryInfo) -> Result<Self, CException> {
        if ancillary_data.is_empty() {
            ancillary_data.resize(aligns.len(), None);
        }
        debug_assert!(queries.len() == aligns.len());
        debug_assert!(aligns.len() == msg_vec.len());
        debug_assert!(aligns.len() == ancillary_data.len());

        let mut r = Self::with_type(res_type);
        r.m_IsPhiBlast = !phi_query_info.is_null();

        r.m_NumQueries = if res_type == eSequenceComparison {
            // determine how many times the query sequence appears
            let mut num_repeated_ids = 1;
            for query in queries.iter().skip(1) {
                if deref(query.as_ref())?.r#match(deref(queries[0].as_ref())?) {
                    num_repeated_ids += 1;
                }
            }
            queries.len() / num_repeated_ids
        } else {
            // database search, no repeated query ids
            queries.len()
        };

        let msg_vec = msg_vec.0.into_iter().chain(std::iter::repeat_with(TQueryMessages::default));
        for (((query, align), msg), ancillary) in queries.into_iter().zip(aligns).zip(msg_vec).zip(ancillary_data) {
            r.m_Results.push(Rc::new(CSearchResults::new(query, align, msg, ancillary, None, phi_query_info)));
        }

        if let Some(query_masks) = query_masks {
            r.set_filtered_query_regions(query_masks);
        }
        Ok(r)
    }

    /// `operator[](size_type)`: Allow array-like access with integer indices to CSearchResults contained by this object
    pub fn at(&self, i: usize) -> &Rc<CSearchResults> {
        &self.m_Results[i]
    }

    /// Retrieve results for a query-subject pair
    pub fn get_results(&self, qi: usize, si: usize) -> Result<&Rc<CSearchResults>, CException> {
        if self.m_ResultType != eSequenceComparison {
            NCBI_THROW!(CBlastException, eNotSupported, "Invalid method accessed");
        }
        Ok(&self.m_Results[qi * (self.get_num_results() / self.m_NumQueries) + si])
    }

    /// `operator[](const CSeq_id&)`: Allow array-like access with CSeq_id indices to CSearchResults contained by this object
    pub fn by_id(&self, ident: &CSeq_id) -> Result<Option<&Rc<CSearchResults>>, CException> {
        if self.m_ResultType != eDatabaseSearch {
            NCBI_THROW!(CBlastException, eNotSupported, "Invalid method accessed");
        }
        for result in &self.m_Results {
            if ident.compare(deref(result.get_seq_id())?) == E_SIC::e_YES {
                return Ok(Some(result));
            }
        }
        Ok(None)
    }

    /// Return the number of results contained by this object.
    pub fn get_num_results(&self) -> usize {
        self.m_Results.len()
    }

    /// Return the number of unique query ID's represented by this object
    pub fn get_num_queries(&self) -> usize {
        self.m_NumQueries
    }

    /// Sets the filtered query regions.
    pub fn set_filtered_query_regions(&mut self, orig_masks: &TSeqLocInfoVector) {
        self.m_QueryMasks.clone_from(orig_masks);
        if orig_masks.is_empty() {
            return;
        }

        if self.m_IsPhiBlast {
            for result in &self.m_Results {
                result.set_masked_query_regions(&orig_masks[0]);
            }
        } else if self.m_ResultType == eSequenceComparison && orig_masks.len() != self.m_Results.len() {
            // Do the number of queries and masks match? In BLAST 2 Sequences they are per query
            let kNumSubjects = self.m_Results.len() / orig_masks.len();
            for (i, result) in self.m_Results.iter().enumerate() {
                result.set_masked_query_regions(&orig_masks[i / kNumSubjects]);
            }
        } else {
            debug_assert!(orig_masks.len() == self.m_Results.len());
            for (result, masks) in self.m_Results.iter().zip(orig_masks) {
                result.set_masked_query_regions(masks);
            }
        }
    }

    /// Retrieves the filtered query regions
    pub fn get_filtered_query_regions(&self) -> &TSeqLocInfoVector {
        &self.m_QueryMasks
    }

    /// Identical to GetNumResults, provided to facilitate STL-style iteration
    pub fn size(&self) -> usize {
        self.get_num_results()
    }

    /// Returns whether this container is empty or not.
    pub fn empty(&self) -> bool {
        self.size() == 0
    }

    pub fn iter(&self) -> std::slice::Iter<'_, Rc<CSearchResults>> {
        self.m_Results.iter()
    }

    /// Clears the contents of this object
    pub fn clear(&mut self) {
        self.m_NumQueries = 0;
        self.m_Results.clear();
    }

    /// Add a value to the back of this container
    pub fn push_back(&mut self, element: Rc<CSearchResults>) {
        self.m_Results.push(element);
        self.m_NumQueries += 1;
    }

    /// Get the type of results contained in this object
    pub fn get_result_type(&self) -> EResultType {
        self.m_ResultType
    }

    /// Sets the RID for the results.
    pub fn set_rid(&self, rid: &string) {
        for result in &self.m_Results {
            result.set_rid(rid);
        }
    }
}
