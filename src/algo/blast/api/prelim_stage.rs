//! algo/blast/api/prelim_stage and prelim_search_runner: the preliminary stage of a search, in which the
//! database is scanned.
//!
//! An exception in a thread that isn't about the database (none is known) is thrown after all threads have
//! ended; the original's threads only report it, and the search goes on.
use ncbi_toolkit::corelib::ncbithr::CThread;
use super::blast_dbindex::*;
use super::blast_aux::CSBlastProgress;
use super::blast_aux_priv::*;
use super::blast_exception::CBlastException;
use super::blast_memento_priv::{CBlastOptionsMemento, CEffectiveSearchSpacesMemento};
use super::blast_mtlock::blast_cmt_lockinit;
use super::blast_options::CBlastOptions;
use super::blast_seqalign::blast_prelmin_search_hit_list_to_std_seg;
use super::blast_types::*;
use super::core_ref::{CCoreMut, CCoreRef};
use super::local_db_adapter::CLocalDbAdapter;
use super::query_data::IQueryFactory;
use super::setup_factory::*;
use super::split_query::CQuerySplitter;
use super::split_query_aux_priv::*;
use super::uniform_search::CSearchDatabase;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_def::TInterruptFnPtr;
use crate::algo::blast::core::blast_diagnostics::blast_diagnostics_free;
use crate::algo::blast::core::blast_engine::blast_run_preliminary_search_with_interrupt;
use crate::algo::blast::core::blast_hits::*;
use crate::algo::blast::core::blast_hspstream::*;
use crate::algo::blast::core::blast_message::*;
use crate::algo::blast::core::blast_query_info::{blast_query_info_dup, blast_query_info_free};
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, blast_score_blk_check, blast_score_blk_free};
use crate::algo::blast::core::blast_util::{s_blast_progress_new, s_blast_progress_reset};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE};
use ncbi_toolkit::corelib::ncbiexpt::{CException, catch_thrown};
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objects::scoremat::CPssmWithParameters;
use ncbi_toolkit::objects::seq::seqlocinfo::TSeqLocInfoVector;
use ncbi_toolkit::objects::seqalign::CStd_seg;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::CSeqDBException;
use core::ffi::{CStr, c_void};
use core::ptr::null_mut;
use std::rc::Rc;
use std::sync::Arc;

/// `CPrelimSearchRunner`: Functor to run the preliminary stage of the BLAST search
fn c_prelim_search_runner(internal_data: &SInternalData, opts_memento: &CBlastOptionsMemento) -> Result<i32, CException> {
    catch_thrown(|| x_prelim_search_runner(internal_data, opts_memento))?
}

fn x_prelim_search_runner(internal_data: &SInternalData, opts_memento: &CBlastOptionsMemento) -> Result<i32, CException> {
    let progress = deref(internal_data.m_ProgressMonitor.as_ref())?.get();
    debug_assert!(!internal_data.m_Queries.is_null());
    debug_assert!(!internal_data.m_QueryInfo.is_null());
    let retval = unsafe {
        s_blast_progress_reset(progress);
        blast_run_preliminary_search_with_interrupt(
            opts_memento.m_ProgramType,
            internal_data.m_Queries,
            internal_data.m_QueryInfo,
            deref(internal_data.m_SeqSrc.as_ref())?.get_pointer(),
            opts_memento.m_ScoringOpts,
            deref(internal_data.m_ScoreBlk.as_ref())?.get_pointer(),
            deref(internal_data.m_LookupTable.as_ref())?.get_pointer(),
            opts_memento.m_InitWordOpts,
            opts_memento.m_ExtnOpts,
            opts_memento.m_HitSaveOpts,
            opts_memento.m_EffLenOpts,
            opts_memento.m_PSIBlastOpts,
            opts_memento.m_DbOpts,
            deref(internal_data.m_HspStream.as_ref())?.get_pointer(),
            deref(internal_data.m_Diagnostics.as_ref())?.get_pointer(),
            internal_data.m_FnInterrupt,
            progress,
        )
    };
    Ok(retval as i32)
}

/// Thread class to run the preliminary stage of the BLAST search. It has its own sequence source,
/// progress information, and query information.
struct CPrelimSearchThread {
    m_InternalData: SInternalData,
}

// The queries are only read
unsafe impl Send for CPrelimSearchThread {}

impl CPrelimSearchThread {
    fn new(internal_data: &SInternalData) -> Result<Self, CException> {
        let mut m_InternalData = internal_data.clone();
        unsafe {
            // The following fields need to be copied to ensure MT-safety
            let seqsrc = blast_seq_src_copy(deref(m_InternalData.m_SeqSrc.as_ref())?.get_pointer());
            m_InternalData.m_SeqSrc = Some(Arc::new(TBlastSeqSrc::new(seqsrc, Some(blast_seq_src_free))));

            // The progress field must be copied to ensure MT-safety
            let progress = deref(m_InternalData.m_ProgressMonitor.as_ref())?.get();
            if !progress.is_null() {
                let bp = s_blast_progress_new((*progress).user_data);
                m_InternalData.m_ProgressMonitor = Some(Arc::new(CSBlastProgress::new(bp)));
            }

            // The BlastQueryInfo field needs to be copied to silence Thread Sanitizer warnings, and probably
            // to ensure MT-safety too.
            m_InternalData.m_QueryInfo = blast_query_info_dup(m_InternalData.m_QueryInfo);
        }
        Ok(CPrelimSearchThread { m_InternalData })
    }

    fn main(self, opts_memento: &CBlastOptionsMemento) -> Result<i32, CException> {
        match c_prelim_search_runner(&self.m_InternalData, opts_memento) {
            Err(e) if e.is("CSeqDBException", CSeqDBException::eTooManyOpenFiles) => Ok(BLASTERR_DB_TOO_MANY_OPEN_FILES),
            Err(e) if e.is_a("CSeqDBException") => Ok(BLASTERR_DB_MEMORY_MAP),
            result => result,
        }
    }
}

impl Drop for CPrelimSearchThread {
    fn drop(&mut self) {
        unsafe { blast_query_info_free(self.m_InternalData.m_QueryInfo) };
    }
}

/// Runs a single iteration of the preliminary stage of the BLAST search
pub struct CBlastPrelimSearch {
    base: CThreadable,
    /// Query factory is retained to ensure the lifetime of the data (queries) produced by it.
    m_QueryFactory: Arc<dyn IQueryFactory>,
    /// Fields and data structures needed for the search
    m_InternalData: CRefInternalData,
    /// Options that configure the search
    m_Options: Arc<CBlastOptions>,
    m_DbAdapter: Option<Rc<CLocalDbAdapter>>,
    m_DbInfo: Option<CSearchDatabase>,
    /// Warnings and errors
    m_Messages: TSearchMessages,
    /// Query masking information
    m_MasksForAllQueries: TSeqLocInfoVector,
}

impl CBlastPrelimSearch {
    /// Constructor for database searches
    pub fn from_database(query_factory: Arc<dyn IQueryFactory>, options: Arc<CBlastOptions>, dbinfo: &CSearchDatabase) -> Result<Self, CException> {
        let seqsrc = CSetupFactory::create_blast_seq_src(dbinfo)?;
        let wrapped_src = TBlastSeqSrc::new(seqsrc, Some(blast_seq_src_free));
        let mut r = Self::x_init(query_factory, options, None, wrapped_src, 1)?;
        r.m_DbInfo = Some(dbinfo.clone());
        Ok(r)
    }

    /// Constructor for database searches and sequence comparisons. The original's default for `num_threads` is 1.
    pub fn from_adapter(query_factory: Arc<dyn IQueryFactory>, options: Arc<CBlastOptions>, db: Rc<CLocalDbAdapter>, num_threads: usize) -> Result<Self, CException> {
        let seqsrc = db.make_seq_src()?;
        let mut r = Self::x_init(query_factory, options, None, TBlastSeqSrc::new(seqsrc, None), num_threads)?;
        r.m_DbAdapter = Some(db);
        if num_threads > 1 {
            r.set_number_of_threads(num_threads);
        }
        Ok(r)
    }

    /// Internal constructor using lower-level structures; `seqsrc` is not freed.
    pub fn from_seq_src(query_factory: Arc<dyn IQueryFactory>, options: Arc<CBlastOptions>, seqsrc: *mut BlastSeqSrc, pssm: Option<&CPssmWithParameters>) -> Result<Self, CException> {
        Self::x_init(query_factory, options, pssm, TBlastSeqSrc::new(seqsrc, None), 1)
    }

    /// Internal initialization function
    fn x_init(query_factory: Arc<dyn IQueryFactory>, options: Arc<CBlastOptions>, pssm: Option<&CPssmWithParameters>, seqsrc: TBlastSeqSrc, num_threads: usize) -> Result<Self, CException> {
        let setup_data = blast_setup_preliminary_search_ex(&query_factory, &options, pssm, seqsrc.get_pointer(), num_threads)?;
        setup_data.m_InternalData.borrow_mut().m_SeqSrc = Some(Arc::new(seqsrc));
        Ok(CBlastPrelimSearch {
            base: CThreadable::default(),
            m_QueryFactory: query_factory,
            m_InternalData: setup_data.m_InternalData,
            m_Options: options,
            m_DbAdapter: None,
            m_DbInfo: None,
            m_Messages: setup_data.m_Messages,
            m_MasksForAllQueries: setup_data.m_Masks,
        })
    }

    /// Set the function callback to be invoked by the CORE of BLAST to allow interrupting a BLAST search
    /// in progress. Returns the previously set one.
    pub fn set_interrupt_callback(&self, fnptr: TInterruptFnPtr, user_data: *mut c_void) -> TInterruptFnPtr {
        let mut internal_data = self.m_InternalData.borrow_mut();
        internal_data.m_ProgressMonitor = Some(Arc::new(CSBlastProgress::new(unsafe { s_blast_progress_new(user_data) })));
        std::mem::replace(&mut internal_data.m_FnInterrupt, fnptr)
    }

    /// Retrieve any error/warning messages that occurred during the search
    pub fn get_search_messages(&self) -> &TSearchMessages {
        &self.m_Messages
    }

    /// Retrieve the masking locations (`GetFilteredQueryRegions`, `GetQueryMasks`)
    pub fn get_filtered_query_regions(&self) -> &TSeqLocInfoVector {
        &self.m_MasksForAllQueries
    }

    pub fn get_number_of_threads(&self) -> usize {
        self.base.get_number_of_threads()
    }

    pub fn is_multi_threaded(&self) -> bool {
        self.base.is_multi_threaded()
    }

    pub fn set_number_of_threads(&mut self, nthreads: usize) {
        let was_multithreaded = self.is_multi_threaded();
        self.base.set_number_of_threads(nthreads);
        let is_multi_threaded = self.is_multi_threaded();
        if was_multithreaded != is_multi_threaded {
            let diags = if is_multi_threaded { CSetupFactory::create_diagnostics_structure_mt() } else { CSetupFactory::create_diagnostics_structure() };
            let mut internal_data = self.m_InternalData.borrow_mut();
            internal_data.m_Diagnostics = Some(Arc::new(TBlastDiagnostics::new(diags, Some(blast_diagnostics_free))));
            if let (true, Some(hsp_stream)) = (is_multi_threaded, &internal_data.m_HspStream) {
                unsafe { blast_hsp_stream_register_mt_lock(hsp_stream.get_pointer(), blast_cmt_lockinit()) };
            }
        }
    }

    /// Runs the preliminary search in multi-threaded mode
    fn x_launch_multi_threaded_search(&self, internal_data: &SInternalData) -> Result<(), CException> {
        let num_threads = self.get_number_of_threads();
        let opts_memento = self.m_Options.create_snapshot();
        let seqsrc = deref(self.m_InternalData.borrow().m_SeqSrc.clone())?;
        unsafe { blast_seq_src_set_number_of_threads(seqsrc.get_pointer(), num_threads as i32) };

        // -RMH- This appears to be a problem right now. When used... this can cause all the work to go to a
        // single thread!  (-MN- This is fixed in SB-768)
        let the_threads = (0..num_threads).map(|_| CPrelimSearchThread::new(internal_data)).collect::<Result<Vec<_>, _>>()?;

        get_db_index_set_num_threads_fn()(num_threads);

        // Execute the threads, then join them
        let handler = &ncbi_toolkit::corelib::ncbidiag::get_thread_diag_handler();
        let results: Vec<_> = std::thread::scope(|scope| {
            let opts_memento = &opts_memento;
            let handles: Vec<_> = the_threads.into_iter().map(|thread| scope.spawn(move || {
                CThread::x_initialize_thread_id();
                let _guard = ncbi_toolkit::corelib::ncbidiag::set_thread_diag_handler(handler.clone());
                thread.main(opts_memento)
            })).collect();
            handles.into_iter().map(|thread| thread.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic))).collect()
        });

        // Thread is guaranteed to return NULL unless there was an error; the last error counts
        let mut err_code = 0;
        for result in results {
            let result = result? as i16;
            if result != 0 {
                err_code = result;
            }
        }

        unsafe { blast_seq_src_set_number_of_threads(seqsrc.get_pointer(), 0) };

        if err_code != 0 {
            let msg = blast_error_code2_string(err_code);
            match err_code as i32 {
                BLASTERR_DB_MEMORY_MAP => NCBI_THROW!(CSeqDBException, eMemoryMappingFailure, msg),
                BLASTERR_DB_TOO_MANY_OPEN_FILES => NCBI_THROW!(CSeqDBException, eTooManyOpenFiles, msg),
                _ => NCBI_THROW!(CBlastException, eCoreBlastError, msg),
            }
        }
        Ok(())
    }

    /// Searches with one or more threads
    fn x_search(&self, internal_data: &SInternalData, opts_memento: &CBlastOptionsMemento) -> Result<(), CException> {
        if self.is_multi_threaded() {
            return self.x_launch_multi_threaded_search(internal_data);
        }
        let retval = c_prelim_search_runner(internal_data, opts_memento)?;
        if retval != 0 {
            NCBI_THROW!(CBlastException, eCoreBlastError, blast_error_code2_string(retval as i16));
        }
        Ok(())
    }

    /// Borrows the BLAST core data structures that are results of the search
    pub fn run(&mut self) -> Result<CRefInternalData, CException> {
        let seqsrc = deref(self.m_InternalData.borrow().m_SeqSrc.clone())?;
        // Nobody has looked at the error of a source that the caller made. The original's first use of such a source finds a null
        // pointer, and `CLocalBlast::run` reports that instead of the reason.
        let error_str = unsafe { blast_seq_src_get_init_error(seqsrc.get_pointer()) };
        if !error_str.is_null() {
            let msg = unsafe { std::ffi::CStr::from_ptr(error_str).to_bytes().to_vec() };
            unsafe { libc::free(error_str.cast()) };
            NCBI_THROW!(CException, eUnknown, msg);
        }
        if unsafe { blast_seq_src_get_num_seqs(seqsrc.get_pointer()) } == 0 {
            self.m_Messages.add_message_all_queries(eBlastSevWarning, kBlastMessageNoContext, b"Filtering resulted in an empty database.".to_vec());
        }
        unsafe { blast_seq_src_reset_chunk_iterator(seqsrc.get_pointer()) };

        let _eff_memento = CEffectiveSearchSpacesMemento::new(&self.m_Options);
        split_query_set_effective_search_space(&self.m_Options, &self.m_QueryFactory, &self.m_InternalData)?;
        let opts_memento = self.m_Options.create_snapshot();

        // Query splitting data structure (used only if applicable)
        let mut query_splitter = CQuerySplitter::new(self.m_QueryFactory.clone(), self.m_Options.clone())?;
        if query_splitter.is_query_split() {
            let split_query_blk = query_splitter.split()?;
            for i in 0..query_splitter.get_number_of_chunks() {
                let mut search_chunk = || -> Result<(), CException> {
                    let chunk_qf = query_splitter.get_query_factory_for_chunk(i)?;
                    let chunk_data = split_query_create_chunk_data(&chunk_qf, &self.m_Options, &self.m_InternalData, self.get_number_of_threads())?;
                    let query_data = chunk_qf.make_local_query_data(&self.m_Options)?;
                    let chunk_queries = query_data.get_sequence_blk()?;
                    get_db_index_set_using_threads_fn()(self.is_multi_threaded());
                    // Safety: the options are in the snapshot, and the sequences exist until the search below ends
                    unsafe { get_db_index_run_search_fn()(chunk_queries, &*opts_memento.m_LutOpts, &*opts_memento.m_InitWordOpts)? };

                    let chunk_data = chunk_data.borrow().clone();
                    self.x_search(&chunk_data, &opts_memento)?;

                    let from = deref(chunk_data.m_HspStream.as_ref())?.get_pointer();
                    let to = deref(self.m_InternalData.borrow().m_HspStream.clone())?.get_pointer();
                    debug_assert!(!from.is_null() && !to.is_null());
                    unsafe { blast_hsp_stream_merge(split_query_blk.get_cstruct(), i, from, to) };

                    // free this as the query_splitter keeps a reference to the chunk factories, which in turn
                    // keep a reference to the local query data.
                    query_data.flush_sequence_data();
                    Ok(())
                };
                match search_chunk() {
                    Err(e) if e.is_a("CBlastException") => {
                        // This error message is safe to ignore for a given chunk, because the chunks might end up
                        // producing a region of the query for which ungapped Karlin-Altschul blocks cannot be
                        // calculated
                        let err_msg1 = b"search cannot proceed due to errors in all contexts/frames of query sequences";
                        let err_msg2 = unsafe { CStr::from_ptr(kBlastErrMsg_CantCalculateUngappedKAParams) }.to_bytes();
                        let has = |msg: &[u8]| e.get_msg().windows(msg.len()).any(|w| w == msg);
                        if !has(err_msg1) && !has(err_msg2) {
                            return Err(e);
                        }
                    }
                    result => result?,
                }
            }

            // Restore the full query sequence for the traceback stage!
            if self.m_InternalData.borrow().m_Queries.is_null() {
                let query_data = self.m_QueryFactory.make_local_query_data(&self.m_Options)?;
                // Query masking info is calculated as a side-effect
                let sbp = CSetupFactory::create_score_block(&opts_memento, &*query_data, null_mut(), &mut self.m_Messages, None, None)?;
                unsafe { blast_score_blk_free(sbp) };
                self.m_InternalData.borrow_mut().m_Queries = query_data.get_sequence_blk()?;
            }
        } else {
            let internal_data = self.m_InternalData.borrow().clone();
            get_db_index_set_using_threads_fn()(self.is_multi_threaded());
            // Safety: the options are in the snapshot, and the sequences exist until the search below ends
            unsafe { get_db_index_run_search_fn()(internal_data.m_Queries, &*opts_memento.m_LutOpts, &*opts_memento.m_InitWordOpts)? };
            self.x_search(&internal_data, &opts_memento)?;
        }
        Ok(self.m_InternalData.clone())
    }

    /// Checks that internal data is adequate to run the preliminary search; 0 if so
    pub fn check_internal_data(&self) -> Result<i32, CException> {
        let sbp = deref(self.m_InternalData.borrow().m_ScoreBlk.as_ref())?.get_pointer();
        Ok(unsafe { blast_score_blk_check(sbp) })
    }

    /// Return HSPs computed in the preliminary search. The caller owns the results.
    ///
    /// `max_num_hsps`: maximum number of HSPs per database sequence, 0 for no limit; `rm_hsps` is set if
    /// any were removed because of it, and `rm_hsps_info` to the queries that this happened to.
    pub fn compute_blast_hsp_results(&self, stream: *mut BlastHSPStream, max_num_hsps: u32, rm_hsps: Option<&mut bool>, rm_hsps_info: Option<&mut Vec<bool>>) -> *mut BlastHSPResults {
        let opts_memento = self.m_Options.create_snapshot();
        unsafe {
            let num_queries = (*self.m_InternalData.borrow().m_QueryInfo).num_queries;
            debug_assert!(num_queries > 0);
            let mut removed_hsps: Vec<Boolean> = vec![FALSE; num_queries as usize];
            let mut hit_param: *mut SBlastHitsParameters = null_mut();
            s_blast_hits_parameters_new(opts_memento.m_HitSaveOpts, opts_memento.m_ExtnOpts, opts_memento.m_ScoringOpts, &mut hit_param);
            let retval = blast_hsp_results_from_hsp_stream_with_limit_ex(stream, num_queries as u32, hit_param, max_num_hsps, removed_hsps.as_mut_ptr());

            let mut any_query_hsp_limited = false;
            if let Some(rm_hsps_info) = rm_hsps_info {
                *rm_hsps_info = removed_hsps.iter().map(|r| *r != FALSE).collect();
                any_query_hsp_limited = rm_hsps_info.contains(&true);
            }
            if let Some(rm_hsps) = rm_hsps {
                *rm_hsps = any_query_hsp_limited;
            }

            // applies the fence_hit cutoff
            blast_hsp_results_sort_by_evalue(retval);
            retval
        }
    }

    /// `Run(vector<list<CRef<CStd_seg>>>&)`: Runs the search and returns the hits as Std-segs, one list
    /// for each query. False if there are none for some reason.
    pub fn run_std_segs(&mut self, l: &mut Vec<Vec<CStd_seg>>) -> Result<bool, CException> {
        self.run()?;
        self.x_build_std_seg_list(l)
    }

    fn x_build_std_seg_list(&mut self, l: &mut Vec<Vec<CStd_seg>>) -> Result<bool, CException> {
        let Some(hsp_stream) = self.m_InternalData.borrow().m_HspStream.clone() else {
            return Ok(false);
        };
        if let Some(db_info) = &self.m_DbInfo {
            self.m_DbAdapter = Some(Rc::new(CLocalDbAdapter::from_database(db_info)));
        }
        // This method does not support CBlastPrelimSearch constructed with BlastSeqSrc
        let Some(db_adapter) = &self.m_DbAdapter else {
            return Ok(false);
        };
        let hsp_stream = hsp_stream.get_pointer();
        if hsp_stream.is_null() {
            return Ok(false);
        }

        let s_seqInfoSrc = db_adapter.make_seq_info_src()?;
        let program = unsafe { (*hsp_stream).program };
        let results = wrap_hsp_results(self.compute_blast_hsp_results(hsp_stream, 0, None, None));
        if results.get_pointer().is_null() {
            return Ok(false);
        }

        let local_query_data = self.m_QueryFactory.make_local_query_data(&self.m_Options)?;
        let sbp = deref(self.m_InternalData.borrow().m_ScoreBlk.clone())?;
        let gapped_cal = self.m_Options.get_gapped_mode();
        // Safety: only this function has the results
        let mut results = deref(unsafe { CCoreMut::new(results.get_pointer()) })?;
        // Safety: `sbp` owns it
        let sbp = deref(unsafe { CCoreRef::new(sbp.get_pointer()) })?;
        l.resize_with(results.num_queries as usize, Vec::new);
        for (i, (seg_list, hit_list)) in l.iter_mut().zip(results.hit_lists()).enumerate() {
            let query_loc = local_query_data.get_seq_loc(i)?;
            let query_length = local_query_data.get_seq_length(i)? as TSeqPos;
            if let Some(mut hit_list) = hit_list {
                s_get_bit_scores(&mut hit_list, gapped_cal, sbp);
                blast_prelmin_search_hit_list_to_std_seg(program, &mut hit_list, &query_loc, query_length, &*s_seqInfoSrc, seg_list)?;
            }
        }
        Ok(true)
    }
}

/// num_ident values from a gapped preliminary search are not valid
fn s_fix_num_ident(hsp_list: &mut CCoreMut<BlastHSPList>, gapped_calculation: bool) {
    if gapped_calculation {
        for mut hsp in hsp_list.hsps() {
            hsp.set_num_ident(-1);
        }
    }
}

fn s_get_bit_scores(hit_list: &mut CCoreMut<BlastHitList>, gapped_calculation: bool, sbp: CCoreRef<BlastScoreBlk>) {
    for mut hsp_list in hit_list.hsp_lists().flatten() {
        hsp_list.get_bit_scores(gapped_calculation, sbp);
        s_fix_num_ident(&mut hsp_list, gapped_calculation);
    }
}
