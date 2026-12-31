//! algo/blast/api/setup_factory: makes the structures of the C core that a search needs.
use super::blast_aux::*;
use super::blast_aux_priv::blast_message2_t_search_messages;
use super::blast_dbindex::{db_index_init, get_db_index_set_query_info_fn};
use super::blast_exception::CBlastException;
use super::blast_memento_priv::CBlastOptionsMemento;
use super::blast_mtlock::blast_cmt_lockinit;
use super::blast_options::CBlastOptions;
use super::blast_setup::blast_find_matrix_path;
use super::blast_types::*;
use crate::algo::blast::core::blast_filter::CBlastSeqLoc;
use super::core_ref::{CCoreMut, CCoreRef};
use super::query_data::ILocalQueryData;
use super::rps_aux::*;
use super::seqsrc_object::CSeqSrc;
use super::seqsrc_seqdb::seq_db_blast_seq_src_init;
use super::uniform_search::CSearchDatabase;
use crate::algo::blast::composition_adjustment::composition_constants::eNoCompositionBasedStats;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_diagnostics::*;
use crate::algo::blast::core::blast_hspfilter::*;
use crate::algo::blast::core::blast_hspstream::*;
use crate::algo::blast::core::blast_message::{eBlastSevError, eBlastSevWarning};
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_setup::{blast_main_set_up, blast_set_phi_pattern_info};
use crate::algo::blast::core::pattern::SPHIPatternSearchBlk;
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, blast_score_blk_check, blast_score_blk_free};
use crate::algo::blast::core::hspfilter_besthit::*;
use crate::algo::blast::core::hspfilter_collector::*;
use crate::algo::blast::core::hspfilter_culling::*;
use crate::algo::blast::core::hspfilter_mapper::*;
use crate::algo::blast::core::lookup_wrap::*;
use crate::algo::blast::core::ncbi_std::TRUE;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post_x};
use ncbi_toolkit::corelib::ncbiexpt::{CException, catch_thrown};
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqlocinfo::TSeqLocInfoVector;
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::CSeqDB;
use ncbi_toolkit::{NCBI_THROW, STR};
use core::ptr::{NonNull, null_mut};
use libc::strcasecmp;
use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;

/// Wraps a pointer to a C structure together with the function that frees it. Only this module makes them, from what the core made.
pub struct CStructWrapper<T> {
    m_Data: NonNull<T>,
    m_DeleteFunction: Option<unsafe extern "C-unwind" fn(*mut T) -> *mut T>,
}

unsafe impl<T> Send for CStructWrapper<T> {}
unsafe impl<T> Sync for CStructWrapper<T> {}

impl<T> CStructWrapper<T> {
    /// # Safety
    /// The core made the structure, nothing else owns it, and `dfun` frees it.
    unsafe fn new(obj: *mut T, dfun: Option<unsafe extern "C-unwind" fn(*mut T) -> *mut T>) -> Self {
        CStructWrapper { m_Data: NonNull::new(obj).expect("the core made the structure"), m_DeleteFunction: dfun }
    }

    /// The pointer managed by this object
    pub fn get_pointer(&self) -> *mut T {
        self.m_Data.as_ptr()
    }

    /// Gives up the ownership.
    fn release(self) -> *mut T {
        core::mem::ManuallyDrop::new(self).get_pointer()
    }
}

impl<T> Drop for CStructWrapper<T> {
    fn drop(&mut self) {
        if let Some(delete) = self.m_DeleteFunction {
            // Safety: that of `new()`
            unsafe { delete(self.get_pointer()) };
        }
    }
}

/// Mix-in class to be used by classes which can support multi-threaded operation
pub struct CThreadable {
    /// Keep track of how many threads should be used
    pub m_NumThreads: usize,
}

pub const kMinNumThreads: usize = 1;

impl Default for CThreadable {
    fn default() -> Self {
        CThreadable { m_NumThreads: kMinNumThreads }
    }
}

impl CThreadable {
    /// Mutator for the number of threads. 0 is the same as 1, single-threaded
    pub fn set_number_of_threads(&mut self, nthreads: usize) {
        self.m_NumThreads = if nthreads == 0 { kMinNumThreads } else { nthreads };
    }

    /// Accessor for the number of threads to use
    pub fn get_number_of_threads(&self) -> usize {
        debug_assert!(self.m_NumThreads >= kMinNumThreads);
        self.m_NumThreads
    }

    /// Returns true if more than 1 thread is specified
    pub fn is_multi_threaded(&self) -> bool {
        self.m_NumThreads > kMinNumThreads
    }
}

pub type TBlastScoreBlk = CStructWrapper<BlastScoreBlk>;
pub type TLookupTableWrap = CStructWrapper<LookupTableWrap>;
pub type TBlastDiagnostics = CStructWrapper<BlastDiagnostics>;
pub type TBlastHSPStream = CStructWrapper<BlastHSPStream>;
pub type TBlastHSPWriter = CStructWrapper<BlastHSPWriter>;
pub type TBlastHSPPipe = CStructWrapper<BlastHSPPipe>;
pub type TBlastSeqSrc = CSeqSrc;

impl TBlastScoreBlk {
    /// The statistics. They don't change after the setup, except in the core while a stage of the search runs.
    pub fn view(&self) -> CCoreRef<'_, BlastScoreBlk> {
        // Safety: this object owns the structure, and nobody looks at it while a stage runs
        unsafe { CCoreRef::new(self.get_pointer()) }.expect("it's never null")
    }

    pub fn view_mut(&mut self) -> CCoreMut<'_, BlastScoreBlk> {
        // Safety: this object owns the structure
        unsafe { CCoreMut::new(self.get_pointer()) }.expect("it's never null")
    }

    /// `BlastScoreBlkCheck()`: 0 if there are statistics
    pub fn check(&self) -> i32 {
        // Safety: it only reads the structure
        unsafe { blast_score_blk_check(self.get_pointer()) }
    }
}

impl TBlastDiagnostics {
    /// The numbers of the ungapped stage, as they are now
    pub fn ungapped_stat(&self) -> Option<BlastUngappedStats> {
        // Safety: this object owns the structure
        unsafe { (*self.get_pointer()).ungapped_stat.as_ref().copied() }
    }
}

impl TBlastHSPStream {
    /// `BlastHSPStreamRegisterMTLock()`, for searches with several threads
    pub fn register_mt_lock(&self) {
        // Safety: the stream owns the lock
        unsafe { blast_hsp_stream_register_mt_lock(self.get_pointer(), blast_cmt_lockinit()) };
    }

    /// `BlastHSPStreamRegisterPipe()`
    pub fn register_pipe(&self, pipe: Option<TBlastHSPPipe>, stage: EBlastStage) {
        // Safety: the stream owns the pipe
        unsafe { blast_hsp_stream_register_pipe(self.get_pointer(), pipe.map_or(null_mut(), CStructWrapper::release), stage) };
    }

    pub fn get_program(&self) -> EBlastProgramType {
        // Safety: this object owns the structure
        unsafe { (*self.get_pointer()).program }
    }
}

/// Structure to hold results of the preliminary (databases scanning phase) part of the search that are
/// needed for the traceback, and the data structures of the C core for both
#[derive(Clone)]
pub struct SInternalData {
    /// The query sequence data, these fields are "references", so they're not freed
    pub m_Queries: *mut BLAST_SequenceBlk,
    pub m_QueryInfo: *mut BlastQueryInfo,

    /// BLAST score block structure
    pub m_ScoreBlk: Option<Arc<TBlastScoreBlk>>,
    /// Lookup table, usually only needed in the preliminary stage of the search, but for PHI-BLAST it's
    /// also needed in the traceback stage.
    pub m_LookupTable: Option<Arc<TLookupTableWrap>>,
    /// Diagnostic output from preliminary and traceback stages
    pub m_Diagnostics: Option<Arc<TBlastDiagnostics>>,
    /// HSP output of the preliminary stage goes here
    pub m_HspStream: Option<Arc<TBlastHSPStream>>,
    /// The source of subject sequence data
    pub m_SeqSrc: Option<Arc<TBlastSeqSrc>>,
    /// The RPS-BLAST related data
    pub m_RpsData: Option<Arc<CBlastRPSInfo>>,

    /// The interrupt callback
    pub m_FnInterrupt: TInterruptFnPtr,
    /// The user data structure to aid in progress monitoring
    pub m_ProgressMonitor: Option<Arc<CSBlastProgress>>,
}

/// The objects of a thread that run the stages of a search share these data
pub type CRefInternalData = Rc<RefCell<SInternalData>>;

impl Default for SInternalData {
    fn default() -> Self {
        SInternalData { m_Queries: null_mut(), m_QueryInfo: null_mut(), m_ScoreBlk: None, m_LookupTable: None, m_Diagnostics: None, m_HspStream: None, m_SeqSrc: None, m_RpsData: None, m_FnInterrupt: None, m_ProgressMonitor: None }
    }
}

/// Structure to hold results of preliminary search.
pub struct SDatabaseScanData {
    /// The number of patterns found during the scan. This quantity is only applicable to PHI-BLAST.
    pub m_NumPatOccurInDB: i32,
}

/// set to this if not phi-blast
pub const kNoPhiBlastPattern: i32 = -1;

impl Default for SDatabaseScanData {
    fn default() -> Self {
        SDatabaseScanData { m_NumPatOccurInDB: kNoPhiBlastPattern }
    }
}

/// Convert an ILocalQueryData object into a CPacked_seqint for calling another function
fn s_local_query_data2_packed_seqint(query_data: &dyn ILocalQueryData) -> Result<Option<CPacked_seqint>, CException> {
    let kNumQueries = query_data.get_num_queries();
    if kNumQueries == 0 {
        return Ok(None);
    }

    let mut retval = CPacked_seqint::default();
    for i in 0..kNumQueries {
        let seq_loc = query_data.get_seq_loc(i)?;
        if let CSeq_loc::e_Int(int) = &*seq_loc {
            retval.push(int.clone());
        } else if let Some(id) = seq_loc.get_id() {
            // If the length cannot be retrieved, ignore it: the query is invalid, and messages say so
            let len = query_data.get_seq_length(i).unwrap_or(0) as u32;
            retval.add_interval(id, 0, len, eNa_strand_unknown);
        }
    }
    Ok(Some(retval))
}

/// The message for a failed function of the core
fn s_error_text(blast_msg: &CBlast_Message, query_data: &dyn ILocalQueryData, function: &str, status: i16) -> Result<string, CException> {
    let mut search_messages = TSearchMessages::default();
    blast_message2_t_search_messages(blast_msg, deref(query_data.query_info()?)?, &mut search_messages);
    Ok(if search_messages.has_messages() { search_messages.to_string() } else { format!("{function} failed ({status} error code)").into_bytes() })
}

/// Auxiliary class to create the various C structures to set up the preliminary and/or traceback
/// stages of the search.
pub struct CSetupFactory;

impl CSetupFactory {
    /// Create and initialize the CBlastRPSInfo structure
    pub fn create_rps_structures(rps_dbname: &string, options: &CBlastOptions) -> Result<Arc<CBlastRPSInfo>, CException> {
        let mode = if options.get_composition_based_stats() == eNoCompositionBasedStats { fRpsBlast } else { fRpsBlastWithCBS };

        let retval = CBlastRPSInfo::new(rps_dbname, mode)?;
        options.set_matrix_name(retval.get_matrix_name())?;
        options.set_gap_opening_cost(retval.get_gap_opening_cost())?;
        options.set_gap_extension_cost(retval.get_gap_extension_cost())?;
        Ok(Arc::new(retval))
    }

    /// Initializes the BlastScoreBlk.
    ///
    /// `lookup_segments` gets the segments of the query for the lookup table;
    /// `masked_query_regions` those that were filtered out.
    pub fn create_score_block(opts_memento: &CBlastOptionsMemento, query_data: &dyn ILocalQueryData, lookup_segments: Option<&mut CBlastSeqLoc>, search_messages: &mut TSearchMessages, masked_query_regions: Option<&mut TSeqLocInfoVector>, rps_info: Option<&CBlastRPSInfo>) -> Result<TBlastScoreBlk, CException> {
        let mut rps_scale_factor = 1.0;
        if let Some(rps_info) = rps_info {
            debug_assert!(blast_program_is_rps_blast(opts_memento.m_ProgramType) != 0);
            rps_scale_factor = rps_info.get_scaling_factor();
        }

        let blast_msg = CBlast_Message::default();
        let core_masked_query_regions = CBlastMaskLoc::default();

        let query_info = query_data.get_query_info()?;
        let queries = query_data.get_sequence_blk()?;

        unsafe {
            let matrix = (*opts_memento.m_ScoringOpts).matrix;
            if !matrix.is_null() && strcasecmp(c"identity".as_ptr(), matrix) == 0 && (*opts_memento.m_ExtnOpts).composition_based_stats > 0 {
                (*opts_memento.m_ExtnOpts).composition_based_stats = 0;
                let os = b"Composition-based statistics cannot be used with the IDENTITY matrix, resetting the composition-based statistics option to 0".to_vec();
                search_messages.add_message_all_queries(eBlastSevWarning, 0, os);
            }

            let mut retval: *mut BlastScoreBlk = null_mut();
            let mut segments = null_mut();
            let status = blast_main_set_up(
                opts_memento.m_ProgramType,
                opts_memento.m_QueryOpts,
                opts_memento.m_ScoringOpts,
                queries,
                query_info,
                rps_scale_factor,
                if lookup_segments.is_some() { &mut segments } else { null_mut() },
                core_masked_query_regions.as_ptr(),
                &mut retval,
                blast_msg.as_ptr(),
                Some(blast_find_matrix_path),
            );

            // Everything has an owner now, also after an error
            let segments = CBlastSeqLoc::from_ptr(segments);
            let retval = CBlastScoreBlk::new(retval);

            // Retrieve warnings and/or errors
            blast_message2_t_search_messages(&blast_msg, deref(query_data.query_info()?)?, search_messages);
            // The original looks at the first message only. If that is a warning about another query, it goes on without the
            // statistics and crashes.
            if status != 0 && blast_msg.view().is_none_or(|m| m.messages().any(|m| m.severity == eBlastSevError)) {
                let msg = if search_messages.has_messages() { search_messages.to_string() } else { format!("BLAST_MainSetUp failed ({status} error code)").into_bytes() };
                NCBI_THROW!(CBlastException, eCoreBlastError, msg);
            }

            if let Some(masked_query_regions) = masked_query_regions {
                let query_locations = deref(s_local_query_data2_packed_seqint(query_data)?)?;
                blast_get_seq_loc_info_vector(opts_memento.m_ProgramType, &query_locations, core_masked_query_regions.get(), masked_query_regions)?;
            }
            if let Some(lookup_segments) = lookup_segments {
                *lookup_segments = segments;
            }
            Ok(CStructWrapper::new(retval.release(), Some(blast_score_blk_free)))
        }
    }

    /// Initializes the lookup table.
    pub fn create_lookup_table(query_data: &dyn ILocalQueryData, opts_memento: &CBlastOptionsMemento, score_blk: &TBlastScoreBlk, lookup_segments_wrap: &Arc<CBlastSeqLocWrap>, rps_info: Option<&CBlastRPSInfo>, seqsrc: Option<&TBlastSeqSrc>, num_threads: usize) -> Result<TLookupTableWrap, CException> {
        let queries = query_data.get_sequence_blk()?;
        let blast_msg = CBlast_Message::default();
        let mut retval: *mut LookupTableWrap = null_mut();
        let lookup_segments = lookup_segments_wrap.get_locs();

        unsafe {
            let status = catch_thrown(|| lookup_table_wrap_init_mt(
                queries,
                opts_memento.m_LutOpts,
                opts_memento.m_QueryOpts,
                lookup_segments,
                score_blk.get_pointer(),
                &mut retval,
                rps_info.map_or(core::ptr::null(), |r| r.get()),
                blast_msg.as_ptr(),
                seqsrc.map_or(null_mut(), |s| s.get_pointer()),
                num_threads as u32,
            ));
            let status = status?;
            if status != 0 {
                NCBI_THROW!(CBlastException, eCoreBlastError, s_error_text(&blast_msg, query_data, "LookupTableWrapInit", status)?);
            }

            // For PHI BLAST, save information about pattern occurrences in query in the BlastQueryInfo structure
            if blast_program_is_phi_blast(opts_memento.m_ProgramType) != 0 {
                let phi_lookup_table = (*retval).lut.cast::<SPHIPatternSearchBlk>();
                let status = blast_set_phi_pattern_info(opts_memento.m_ProgramType, phi_lookup_table, queries, lookup_segments, query_data.get_query_info()?, blast_msg.as_ptr());
                if status != 0 {
                    NCBI_THROW!(CBlastException, eCoreBlastError, s_error_text(&blast_msg, query_data, "Blast_SetPHIPatternInfo", status)?);
                }
            }
        }

        // Safety: the table was just made
        unsafe {
            if seqsrc.is_some() {
                get_db_index_set_query_info_fn()(&mut *retval, lookup_segments_wrap);
            }
            Ok(CStructWrapper::new(retval, Some(lookup_table_wrap_free)))
        }
    }

    /// Create and initialize the BlastDiagnostics structure for single-threaded applications
    pub fn create_diagnostics_structure() -> TBlastDiagnostics {
        // Safety: it only allocates
        unsafe { CStructWrapper::new(blast_diagnostics_init(), Some(blast_diagnostics_free)) }
    }

    /// Create and initialize the BlastDiagnostics structure for multi-threaded applications
    pub fn create_diagnostics_structure_mt() -> TBlastDiagnostics {
        // Safety: as above; it owns the lock
        unsafe { CStructWrapper::new(blast_diagnostics_init_mt(blast_cmt_lockinit()), Some(blast_diagnostics_free)) }
    }

    /// Create and initialize the BlastHSPStream structure
    pub fn create_hsp_stream(opts_memento: &CBlastOptionsMemento, number_of_queries: usize, writer: TBlastHSPWriter) -> TBlastHSPStream {
        // Safety: the stream owns the writer
        unsafe { CStructWrapper::new(blast_hsp_stream_new(opts_memento.m_ProgramType, opts_memento.m_ExtnOpts, TRUE, number_of_queries as i32, writer.release()), Some(blast_hsp_stream_free)) }
    }

    /// Create a writer to be registered for use by stream. The query data have to exist as long as the stream.
    pub fn create_hsp_writer(opts_memento: &CBlastOptionsMemento, query_data: &dyn ILocalQueryData) -> Result<TBlastHSPWriter, CException> {
        let (query, query_info) = (query_data.get_sequence_blk()?, query_data.get_query_info()?);
        // Safety: the options are complete, and each structure goes to the one that uses it
        unsafe {
            let hit_opts = opts_memento.m_HitSaveOpts;
            let composition_based_stats = (*opts_memento.m_ExtnOpts).composition_based_stats;
            let gapped_calculation = (*opts_memento.m_ScoringOpts).gapped_calculation;
            let mut filt_opts = (*hit_opts).hsp_filt_opt;
            if !filt_opts.is_null() && !(*filt_opts).best_hit.is_null() && (*(*filt_opts).best_hit).score_edge == 0.0 {
                filt_opts = null_mut();
            }

            let mut writer_info = if blast_program_is_mapping(opts_memento.m_ProgramType) != 0 {
                let params = blast_hsp_mapper_params_new(hit_opts, opts_memento.m_ScoringOpts);
                blast_hsp_mapper_info_new(params)
            } else if !filt_opts.is_null() && !(*filt_opts).best_hit.is_null() && ((*filt_opts).best_hit_stage & ePrelimSearch) != 0 {
                let params = blast_hsp_best_hit_params_new(hit_opts, (*filt_opts).best_hit, composition_based_stats, gapped_calculation);
                (*params).overhang = 0.0;
                blast_hsp_best_hit_info_new(params)
            } else if !filt_opts.is_null() && !(*filt_opts).culling_opts.is_null() && ((*filt_opts).culling_stage & ePrelimSearch) != 0 {
                let params = blast_hsp_culling_params_new(hit_opts, (*filt_opts).culling_opts, composition_based_stats, gapped_calculation);
                // An extra hit is kept
                if (*params).culling_max > 1 {
                    (*params).culling_max += 3;
                }
                blast_hsp_culling_info_new(params)
            } else {
                // default hit writer is collector
                let params = blast_hsp_collector_params_new(hit_opts, composition_based_stats, gapped_calculation);
                blast_hsp_collector_info_new(params)
            };

            let retval = blast_hsp_writer_new(&mut writer_info, query_info, query);
            debug_assert!(writer_info.is_null());
            Ok(CStructWrapper::new(retval, None))
        }
    }

    /// Create a pipe to be registered for use by stream. None if the options ask for nothing in the traceback stage. The query data have to exist as long as the stream.
    pub fn create_hsp_pipe(opts_memento: &CBlastOptionsMemento, query_data: &dyn ILocalQueryData) -> Result<Option<TBlastHSPPipe>, CException> {
        let query_info = query_data.get_query_info()?;
        // Safety: as for the writer
        unsafe {
            let mut pipe_info: *mut BlastHSPPipeInfo = null_mut();
            let hit_opts = opts_memento.m_HitSaveOpts;
            let filt_opts = (*hit_opts).hsp_filt_opt;
            if !filt_opts.is_null() {
                let composition_based_stats = (*opts_memento.m_ExtnOpts).composition_based_stats;
                let gapped_calculation = (*opts_memento.m_ScoringOpts).gapped_calculation;
                if !(*filt_opts).best_hit.is_null() && ((*filt_opts).best_hit_stage & eTracebackSearch) != 0 {
                    let params = blast_hsp_best_hit_params_new(hit_opts, (*filt_opts).best_hit, composition_based_stats, gapped_calculation);
                    blast_hsp_pipe_info_add(&mut pipe_info, blast_hsp_best_hit_pipe_info_new(params));
                } else if !(*filt_opts).culling_opts.is_null() && ((*filt_opts).culling_stage & eTracebackSearch) != 0 {
                    let params = blast_hsp_culling_params_new(hit_opts, (*filt_opts).culling_opts, composition_based_stats, gapped_calculation);
                    blast_hsp_pipe_info_add(&mut pipe_info, blast_hsp_culling_pipe_info_new(params));
                }
            }

            let retval = blast_hsp_pipe_new(&mut pipe_info, query_info);
            debug_assert!(pipe_info.is_null());
            Ok((!retval.is_null()).then(|| CStructWrapper::new(retval, None)))
        }
    }

    /// Create a BlastSeqSrc from a CSearchDatabase
    pub fn create_blast_seq_src(db: &CSearchDatabase) -> Result<TBlastSeqSrc, CException> {
        Self::create_blast_seq_src_from_seq_db(db.get_seq_db()?, db.get_filtering_algorithm()?, db.get_mask_type())
    }

    /// Create a BlastSeqSrc from an existing CSeqDB. The original's defaults are -1 and eNoSubjMasking.
    pub fn create_blast_seq_src_from_seq_db(db: Arc<CSeqDB>, filt_algo: i32, mask_type: ESubjectMaskingType) -> Result<TBlastSeqSrc, CException> {
        let retval = seq_db_blast_seq_src_init(db, filt_algo, mask_type)?;
        s_check_for_blast_seq_src_errors(&retval)?;
        Ok(retval)
    }

    /// Initialize a megablast BLAST database index
    pub fn initialize_megablast_db_index(options: &CBlastOptions) -> Result<(), CException> {
        debug_assert!(options.get_use_index());
        if options.get_mb_index_loaded() {
            return Ok(());
        }

        let mut partial = false;
        let program = options.get_program_type();
        let errstr = if program != eBlastTypeBlastn && program != eBlastTypeMapping {
            b"Database indexing is available for blastn only.".to_vec()
        } else if options.get_mb_template_length() > 0 {
            b"Database indexing is not available for discontiguous searches.".to_vec()
        } else {
            db_index_init(&options.get_index_name(), options.get_is_old_style_mb_index(), &mut partial, options.get_word_size())?
        };

        if !errstr.is_empty() {
            err_post_x(1, 1, eDiag_Warning, &STR!(errstr, " Database index will not be used."));
            return options.set_use_index(false, b"", false, false);
        }

        options.set_mb_index_loaded(true);
        options.set_lookup_table_type(if partial { eMixedMBLookupTable } else { eIndexedMBLookupTable })
    }
}

/// Checks if the BlastSeqSrc initialization succeeded
pub fn s_check_for_blast_seq_src_errors(seqsrc: &TBlastSeqSrc) -> Result<(), CException> {
    match seqsrc.get_init_error() {
        Some(msg) => NCBI_THROW!(CBlastException, eSeqSrcInit, msg),
        None => Ok(()),
    }
}
