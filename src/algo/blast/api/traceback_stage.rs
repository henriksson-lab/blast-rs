//! algo/blast/api/traceback_stage: the traceback stage of a search, which computes the alignments.
//!
//! The original also sets OMP_WAIT_POLICY for its OpenMP threads, which has no meaning here.
use super::blast_aux::CSBlastProgress;
use super::blast_aux_priv::blast_build_search_result_set;
use super::blast_exception::CBlastException;
use super::blast_memento_priv::CBlastOptionsMemento;
use super::blast_options::CBlastOptions;
use super::blast_results::{CSearchResultSet, TQueryIdVector};
use super::blast_seqalign::local_blast_results2_seq_align;
use super::core_ref::{CCoreMut, CCoreRef};
use super::blast_seqinfosrc::IBlastSeqInfoSrc;
use super::blast_types::*;
use super::psiblast_aux_priv::psi_blast_setup_score_block;
use super::query_data::IQueryFactory;
use super::setup_factory::*;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_diagnostics::blast_diagnostics_free;
use crate::algo::blast::core::blast_hits::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, blast_seq_src_get_name};
use crate::algo::blast::core::blast_stat::blast_score_blk_free;
use crate::algo::blast::core::blast_traceback::blast_run_traceback_search_with_interrupt;
use crate::algo::blast::core::lookup_wrap::lookup_table_wrap_free;
use crate::algo::blast::core::pattern::SPHIPatternSearchBlk;
use ncbi_toolkit::corelib::ncbiexpt::{CException, catch_thrown};
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::scoremat::CPssmWithParameters;
use core::ffi::CStr;
use core::ptr::{null, null_mut};
use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;

/// Runs the traceback stage of a BLAST search
pub struct CBlastTracebackSearch {
    base: CThreadable,
    /// The query to search for.
    m_QueryFactory: Arc<dyn IQueryFactory>,
    /// The options with which to configure this search.
    m_Options: Arc<CBlastOptions>,
    /// Fields and data structures needed for the search
    m_InternalData: CRefInternalData,
    /// Options from the preliminary stage.
    m_OptsMemento: CBlastOptionsMemento,
    /// Warnings and Errors
    m_Messages: TSearchMessages,
    /// Pointer to the IBlastSeqInfoSrc object to use to generate the Seq-aligns
    m_SeqInfoSrc: Rc<dyn IBlastSeqInfoSrc>,
    /// Determines if BLAST database search or BLAST 2 sequences style of results should be produced
    m_ResultType: EResultType,
    /// Tracks information from database scanning phase. Right now only used for the number of
    /// occurrences of a pattern in phiblast run.
    m_DBscanInfo: Option<SDatabaseScanData>,
}

impl CBlastTracebackSearch {
    /// Create a BlastSeqSrc wrapping a CSeqDB, for a search whose preliminary stage was run before; `seqsrc`
    /// is not freed.
    pub fn from_hsp_stream(qf: Arc<dyn IQueryFactory>, opts: Arc<CBlastOptions>, seqsrc: *mut BlastSeqSrc, seqinfosrc: Rc<dyn IBlastSeqInfoSrc>, hsps: Arc<TBlastHSPStream>, pssm: Option<&CPssmWithParameters>) -> Result<Self, CException> {
        let name = unsafe { blast_seq_src_get_name(seqsrc) };
        let dbname = if name.is_null() { string::new() } else { unsafe { CStr::from_ptr(name) }.to_bytes().to_vec() };

        let mut m_Messages = TSearchMessages::default();
        let (mut internal_data, m_OptsMemento) = Self::x_init(&qf, &opts, pssm, &dbname, hsps, &mut m_Messages)?;
        internal_data.m_SeqSrc = Some(Arc::new(TBlastSeqSrc::new(seqsrc, None)));
        internal_data.m_FnInterrupt = None;
        internal_data.m_ProgressMonitor = Some(Arc::new(CSBlastProgress::new(null_mut())));
        Ok(CBlastTracebackSearch {
            base: CThreadable::default(),
            m_QueryFactory: qf,
            m_Options: opts,
            m_InternalData: Rc::new(RefCell::new(internal_data)),
            m_OptsMemento,
            m_Messages,
            m_SeqInfoSrc: seqinfosrc,
            m_ResultType: eDatabaseSearch,
            m_DBscanInfo: None,
        })
    }

    /// Use the internal data and return value of the preliminary search to proceed with the traceback.
    pub fn from_internal_data(qf: Arc<dyn IQueryFactory>, internal_data: CRefInternalData, opts: Arc<CBlastOptions>, seqinfosrc: Rc<dyn IBlastSeqInfoSrc>, search_msgs: TSearchMessages) -> Self {
        // This is an opportunity to get rid of the lookup table here: PHI-BLAST needs the number of
        // occurrences of the pattern
        let mut m_DBscanInfo = None;
        if blast_program_is_phi_blast(opts.get_program_type()) != 0 {
            let diag = internal_data.borrow().m_Diagnostics.as_ref().map_or(null_mut(), |d| d.get_pointer());
            if !diag.is_null() {
                let ungapped_stat = unsafe { (*diag).ungapped_stat };
                if !ungapped_stat.is_null() {
                    m_DBscanInfo = Some(SDatabaseScanData { m_NumPatOccurInDB: unsafe { (*ungapped_stat).lookup_hits } as i32 });
                }
            }
        }
        let m_OptsMemento = opts.create_snapshot();
        CBlastTracebackSearch {
            base: CThreadable::default(),
            m_QueryFactory: qf,
            m_Options: opts,
            m_InternalData: internal_data,
            m_OptsMemento,
            m_Messages: search_msgs,
            m_SeqInfoSrc: seqinfosrc,
            m_ResultType: eDatabaseSearch,
            m_DBscanInfo,
        }
    }

    /// Specifies how the results should be produced
    pub fn set_result_type(&mut self, type_: EResultType) {
        self.m_ResultType = type_;
    }

    /// Sets the m_DBscanInfo field.
    pub fn set_db_scan_info(&mut self, dbscan_info: SDatabaseScanData) {
        self.m_DBscanInfo = Some(dbscan_info);
    }

    pub fn set_number_of_threads(&mut self, nthreads: usize) {
        self.base.set_number_of_threads(nthreads);
    }

    /// Retrieve any error/warning messages that occurred during the search
    pub fn get_search_messages(&self) -> &TSearchMessages {
        &self.m_Messages
    }

    /// Common initialization performed when doing traceback only
    fn x_init(qf: &Arc<dyn IQueryFactory>, opts: &Arc<CBlastOptions>, pssm: Option<&CPssmWithParameters>, dbname: &string, hsps: Arc<TBlastHSPStream>, messages: &mut TSearchMessages) -> Result<(SInternalData, CBlastOptionsMemento), CException> {
        opts.validate()?;

        // 1. Initialize the query data (borrow it from the factory)
        let query_data = qf.make_local_query_data(opts)?;
        let mut internal_data = SInternalData { m_Queries: query_data.get_sequence_blk()?, m_QueryInfo: query_data.get_query_info()?, ..Default::default() };
        *messages = query_data.get_messages();

        // 2. Take care of any rps information
        if blast_program_is_rps_blast(opts.get_program_type()) != 0 {
            internal_data.m_RpsData = Some(CSetupFactory::create_rps_structures(dbname, opts)?);
        }

        // 3. Create the options memento
        let opts_memento = opts.create_snapshot();
        let kIsPhiBlast = blast_program_is_phi_blast(opts_memento.m_ProgramType) != 0;

        // 4. Create the BlastScoreBlk. Note: we don't need masked query regions, as these are generally
        // created in the preliminary stage of the BLAST search
        let mut lookup_segments = null_mut();
        let sbp = CSetupFactory::create_score_block(&opts_memento, &*query_data, if kIsPhiBlast { &mut lookup_segments } else { null_mut() }, messages, None, internal_data.m_RpsData.as_deref())?;
        let lookup_segments_wrap = Arc::new(unsafe { CBlastSeqLocWrap::new(lookup_segments) });
        internal_data.m_ScoreBlk = Some(Arc::new(TBlastScoreBlk::new(sbp, Some(blast_score_blk_free))));
        if let Some(pssm) = pssm {
            // Safety: nobody else uses it now
            psi_blast_setup_score_block(deref(unsafe { CCoreMut::new(sbp) })?, pssm, messages, opts)?;
        }

        // 5. Create lookup table for PHI-BLAST
        if kIsPhiBlast {
            debug_assert!(!lookup_segments.is_null());
            debug_assert!(internal_data.m_RpsData.is_none());
            let lut = CSetupFactory::create_lookup_table(&*query_data, &opts_memento, sbp, &lookup_segments_wrap, None, null_mut(), 1)?;
            internal_data.m_LookupTable = Some(Arc::new(TLookupTableWrap::new(lut, Some(lookup_table_wrap_free))));
        }

        // 6. Create diagnostics
        internal_data.m_Diagnostics = Some(Arc::new(TBlastDiagnostics::new(CSetupFactory::create_diagnostics_structure(), Some(blast_diagnostics_free))));

        // 7. Attach HSP stream
        internal_data.m_HspStream = Some(hsps);
        Ok((internal_data, opts_memento))
    }

    /// Run the traceback stage, without conversion of its results; the caller owns them.
    pub fn run_simple(&mut self) -> Result<*mut BlastHSPResults, CException> {
        let mut internal_data = self.m_InternalData.borrow_mut();
        let memento = &self.m_OptsMemento;
        let mut phi_lookup_table: *mut SPHIPatternSearchBlk = null_mut();
        let mut hsp_results: *mut BlastHSPResults = null_mut();
        unsafe {
            // For PHI BLAST we need to pass the pattern search items structure to the traceback code
            if blast_program_is_phi_blast(memento.m_ProgramType) != 0 {
                let num_patterns_db = deref(self.m_DBscanInfo.as_ref())?.m_NumPatOccurInDB;
                debug_assert!(num_patterns_db != kNoPhiBlastPattern);
                phi_lookup_table = (*deref(internal_data.m_LookupTable.as_ref())?.get_pointer()).lut.cast();
                (*phi_lookup_table).num_patterns_db = num_patterns_db;
            } else {
                internal_data.m_LookupTable = None;
            }

            // When dealing with PSI-BLAST iterations, we need to keep a larger alignment for the PSSM engine as
            // to replicate blastpgp's behavior
            if memento.m_ProgramType == eBlastTypePsiBlast {
                let mut bhp: *mut SBlastHitsParameters = null_mut();
                s_blast_hits_parameters_new(memento.m_HitSaveOpts, memento.m_ExtnOpts, memento.m_ScoringOpts, &mut bhp);
                (*memento.m_HitSaveOpts).hitlist_size = (*bhp).prelim_hitlist_size;
                s_blast_hits_parameters_free(bhp);
            }

            let seq_src = deref(internal_data.m_SeqSrc.as_ref())?.get_pointer();
            let score_blk = deref(internal_data.m_ScoreBlk.as_ref())?.get_pointer();
            let hsp_stream = deref(internal_data.m_HspStream.as_ref())?.get_pointer();
            let progress = deref(internal_data.m_ProgressMonitor.as_ref())?.get();
            let status = catch_thrown(|| blast_run_traceback_search_with_interrupt(
                memento.m_ProgramType,
                internal_data.m_Queries,
                internal_data.m_QueryInfo,
                seq_src,
                memento.m_ScoringOpts,
                memento.m_ExtnOpts,
                memento.m_HitSaveOpts,
                memento.m_EffLenOpts,
                memento.m_DbOpts,
                memento.m_PSIBlastOpts,
                score_blk,
                hsp_stream,
                internal_data.m_RpsData.as_ref().map_or(null(), |r| r.get()),
                phi_lookup_table,
                &mut hsp_results,
                internal_data.m_FnInterrupt,
                progress,
                self.base.get_number_of_threads(),
            ));
            let status = match status {
                Ok(status) => status,
                Err(e) => {
                    blast_hsp_results_free(hsp_results);
                    return Err(e);
                }
            };
            if status != 0 {
                NCBI_THROW!(CBlastException, eCoreBlastError, "Traceback failed");
            }
        }
        Ok(hsp_results)
    }

    /// Run the traceback search.
    pub fn run(&mut self) -> Result<CSearchResultSet, CException> {
        let hitlist_size_backup = unsafe { (*self.m_OptsMemento.m_HitSaveOpts).hitlist_size };
        let hsp_results = wrap_hsp_results(self.run_simple()?);
        // This is the data resulting from the traceback phase (before it is converted to ASN.1). We wrap it
        // this way so it is released even if an exception is thrown below.
        unsafe { (*self.m_OptsMemento.m_HitSaveOpts).hitlist_size = hitlist_size_backup };

        let qdata = self.m_QueryFactory.make_local_query_data(&self.m_Options)?;
        let mut subj_masks = vec![];
        let program = self.m_OptsMemento.m_ProgramType;
        let aligns = local_blast_results2_seq_align(
            // Safety: only this function has them
            unsafe { CCoreMut::new(hsp_results.get_pointer()) },
            &*qdata,
            &*self.m_SeqInfoSrc,
            program,
            self.m_Options.get_gapped_mode(),
            self.m_Options.get_out_of_frame_mode(),
            &mut subj_masks,
            self.m_ResultType,
        )?;

        let mut query_ids = TQueryIdVector::with_capacity(aligns.len());
        for i in 0..qdata.get_num_queries() {
            query_ids.push(qdata.get_seq_loc(i)?.get_id().cloned());
        }

        let internal_data = self.m_InternalData.borrow();
        blast_build_search_result_set(
            &query_ids,
            // Safety: the internal data and the query data keep them
            deref(unsafe { CCoreRef::new(deref(internal_data.m_ScoreBlk.as_ref())?.get_pointer()) })?,
            deref(unsafe { CCoreRef::new(internal_data.m_QueryInfo) })?,
            program,
            aligns,
            &mut self.m_Messages,
            &subj_masks,
            None,
            self.m_ResultType,
        )
    }
}
