//! algo/blast/api/bl2seq: BLAST between sequences of the object manager.
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_results::*;
use super::blast_seqalign::create_empty_seq_align_set;
use super::blast_types::{TSearchMessages, TSeqAlignVector};
use super::local_blast::CLocalBlast;
use super::local_db_adapter::CLocalDbAdapter;
use super::objmgr_query_data::CObjMgr_QueryFactory;
use super::sseqloc::TSeqLocVector;
use crate::algo::blast::core::blast_def::TInterruptFnPtr;
use crate::algo::blast::core::blast_diagnostics::{BlastDiagnostics, blast_diagnostics_free};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::seq::seqlocinfo::TSeqLocInfoVector;
use core::ffi::c_void;
use core::ptr::null_mut;
use std::rc::Rc;
use std::sync::Arc;

/// Runs the BLAST algorithm between 2 sequences.
///
/// The original has constructors and functions for one sequence too; here, make a vector of it. For a program instead of
/// options, use `CBlastOptionsFactory::create`.
pub struct CBl2Seq {
    /// query sequence(s)
    m_tQueries: TSeqLocVector,
    /// sequence(s) to BLAST against
    m_tSubjects: TSeqLocVector,
    /// Blast options
    m_OptsHandle: Arc<CBlastOptionsHandle>,
    /// Scan like a databsase (as opposed to pairwise)
    m_DbScanMode: bool,
    /// error and warning messages
    m_Messages: TSearchMessages,
    /// Return search statistics data
    mi_pDiagnostics: *mut BlastDiagnostics,
    /// Ancillary BLAST data
    m_AncillaryData: TAncillaryVector,
    /// CLocalBlast results
    m_Results: Option<Rc<CSearchResultSet>>,
    /// Interrupt callback
    m_InterruptFnx: TInterruptFnPtr,
    /// Interrupt user data
    m_InterruptUserData: *mut c_void,
}

impl CBl2Seq {
    /// Constructor to compare sequences. The original's default for `dbscan_mode` is false.
    pub fn new(queries: TSeqLocVector, subjects: TSeqLocVector, opts: Arc<CBlastOptionsHandle>, dbscan_mode: bool) -> Self {
        CBl2Seq {
            m_tQueries: queries,
            m_tSubjects: subjects,
            m_OptsHandle: opts,
            m_DbScanMode: dbscan_mode,
            m_Messages: TSearchMessages::default(),
            mi_pDiagnostics: null_mut(),
            m_AncillaryData: vec![],
            m_Results: None,
            m_InterruptFnx: None,
            m_InterruptUserData: null_mut(),
        }
    }

    /// Set a vector of query sequences for a concatenated search.
    pub fn set_queries(&mut self, queries: TSeqLocVector) {
        self.x_reset_internal_ds();
        self.m_tQueries = queries;
    }

    pub fn get_queries(&self) -> &TSeqLocVector {
        &self.m_tQueries
    }

    /// Set a vector of subject sequences.
    pub fn set_subjects(&mut self, subjects: TSeqLocVector) {
        self.x_reset_internal_ds();
        self.m_tSubjects = subjects;
    }

    pub fn get_subjects(&self) -> &TSeqLocVector {
        &self.m_tSubjects
    }

    /// Set the options handle; the results are computed anew.
    pub fn set_options_handle(&mut self) -> &Arc<CBlastOptionsHandle> {
        self.x_reset_internal_ds();
        &self.m_OptsHandle
    }

    pub fn get_options_handle(&self) -> &CBlastOptionsHandle {
        &self.m_OptsHandle
    }

    /// Retrieves the diagnostics information returned from the engine; null before a search
    pub fn get_diagnostics(&self) -> *const BlastDiagnostics {
        self.mi_pDiagnostics
    }

    /// Get the ancillary results for a BLAST search (to be used with the run method)
    pub fn get_ancillary_results(&self) -> &TAncillaryVector {
        &self.m_AncillaryData
    }

    /// Returns error messages/warnings.
    pub fn get_messages(&self) -> &TSearchMessages {
        &self.m_Messages
    }

    /// Set a function callback to be invoked by the CORE of BLAST to allow interrupting a BLAST search in progress. Returns
    /// the previously set one.
    pub fn set_interrupt_callback(&mut self, fnptr: TInterruptFnPtr, user_data: *mut c_void) -> TInterruptFnPtr {
        self.m_InterruptUserData = user_data;
        core::mem::replace(&mut self.m_InterruptFnx, fnptr)
    }

    fn x_init_clocal_blast(&self) -> Result<CLocalBlast, CException> {
        debug_assert!(!self.m_tQueries.is_empty());
        debug_assert!(!self.m_tSubjects.is_empty());
        let query_factory = Arc::new(CObjMgr_QueryFactory::new(&self.m_tQueries)?);
        let subject_factory = Arc::new(CObjMgr_QueryFactory::new(&self.m_tSubjects)?);
        let db = CLocalDbAdapter::from_subjects(Some(subject_factory), Some(self.m_OptsHandle.clone()), self.m_DbScanMode)?;
        let blast = CLocalBlast::from_adapter(query_factory, &self.m_OptsHandle, Rc::new(db))?;
        if self.m_InterruptFnx.is_some() {
            blast.set_interrupt_callback(self.m_InterruptFnx, self.m_InterruptUserData);
        }
        // Set the hitlist size to the total number of subject sequences, to make sure that no hits are discarded
        // (ported from CBl2Seq::SetupSearch)
        self.m_OptsHandle.set_hitlist_size(self.m_tSubjects.len() as i32)?;
        Ok(blast)
    }

    /// Clean up structures and results from any previous search
    fn x_reset_internal_ds(&mut self) {
        self.m_Messages = TSearchMessages::default();
        self.mi_pDiagnostics = unsafe { blast_diagnostics_free(self.mi_pDiagnostics) };
        self.m_AncillaryData.clear();
        self.m_Results = None;
    }

    /// Convert results into the format of old: an empty set of alignments where there are none
    pub fn c_search_result_set2_t_seq_align_vector(res: Option<&CSearchResultSet>) -> TSeqAlignVector {
        let Some(res) = res else {
            return TSeqAlignVector::new();
        };
        res.iter().map(|r| if r.has_alignments() { r.get_seq_align() } else { Some(Arc::new(create_empty_seq_align_set())) }).collect()
    }

    /// Perform BLAST search. Assuming N queries and M subjects, the structure of the returned vector is as follows, with
    /// types indicated in parenthesis: TSeqAlignVector = {Q1-S1, ..., Q1-SM, Q2-S1, ..., QN-SM}
    pub fn run(&mut self) -> Result<TSeqAlignVector, CException> {
        if self.m_Results.is_none() {
            self.run_ex()?;
            self.x_build_ancillary_data()?;
        }
        Ok(Self::c_search_result_set2_t_seq_align_vector(self.m_Results.as_deref()))
    }

    /// Populate m_AncillaryData
    fn x_build_ancillary_data(&mut self) -> Result<(), CException> {
        self.m_AncillaryData = deref(self.m_Results.as_ref())?.iter().map(|r| r.get_ancillary_data().cloned()).collect();
        Ok(())
    }

    /// Performs the same functionality as run(), but it returns a different data type
    pub fn run_ex(&mut self) -> Result<Rc<CSearchResultSet>, CException> {
        let mut blast = self.x_init_clocal_blast()?;
        if let Some(results) = &self.m_Results {
            return Ok(results.clone());
        }

        let results = Rc::new(blast.run()?);
        self.m_Results = Some(results.clone());
        self.m_Messages = blast.get_search_messages().clone();
        self.mi_pDiagnostics = blast.get_diagnostics();
        Ok(results)
    }

    /// Retrieves regions filtered on the query/queries
    pub fn get_filtered_query_regions(&self) -> Result<&TSeqLocInfoVector, CException> {
        Ok(deref(self.m_Results.as_ref())?.get_filtered_query_regions())
    }

    /// Retrieves the regions filtered on each of the subjects
    pub fn get_filtered_subject_regions(&self) -> Vec<TSeqLocInfoVector> {
        self.m_Results.iter().flat_map(|r| r.iter()).map(|res| res.get_subject_masks().clone()).collect()
    }
}

impl Drop for CBl2Seq {
    fn drop(&mut self) {
        self.x_reset_internal_ds();
    }
}
