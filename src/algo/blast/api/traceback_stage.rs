//! algo/blast/api/traceback_stage: the traceback stage of a search, which computes the alignments.
//!
//! The original also sets OMP_WAIT_POLICY for its OpenMP threads, which has no meaning here.
use super::blast_aux_priv::blast_build_search_result_set;
use super::blast_exception::CBlastException;
use super::blast_memento_priv::CBlastOptionsMemento;
use super::blast_options::CBlastOptions;
use super::blast_results::{CSearchResultSet, TQueryIdVector};
use super::blast_seqalign::local_blast_results2_seq_align;
use crate::algo::blast::api::core_ref::CCoreMut;
use crate::algo::blast::core::blast_hits::{BlastHSPResults, s_blast_hits_parameters_new};
use crate::algo::blast::core::blast_filter::CBlastSeqLoc;
use super::blast_seqinfosrc::IBlastSeqInfoSrc;
use super::blast_types::*;
use super::psiblast_aux_priv::psi_blast_setup_score_block;
use super::query_data::IQueryFactory;
use super::setup_factory::*;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_traceback::blast_run_traceback_search_with_interrupt;
use crate::algo::blast::core::pattern::SPHIPatternSearchBlk;
use ncbi_toolkit::corelib::ncbiexpt::{CException, catch_thrown};
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::scoremat::CPssmWithParameters;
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
    /// For a search whose preliminary stage was run before
    pub fn from_hsp_stream(qf: Arc<dyn IQueryFactory>, opts: Arc<CBlastOptions>, seqsrc: Arc<TBlastSeqSrc>, seqinfosrc: Rc<dyn IBlastSeqInfoSrc>, hsps: Arc<TBlastHSPStream>, pssm: Option<&CPssmWithParameters>) -> Result<Self, CException> {
        let mut m_Messages = TSearchMessages::default();
        let (mut internal_data, m_OptsMemento) = Self::x_init(&qf, &opts, pssm, &seqsrc.get_name(), hsps, &mut m_Messages)?;
        internal_data.m_SeqSrc = Some(seqsrc);
        internal_data.m_FnInterrupt = None;
        internal_data.m_ProgressMonitor = None;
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
            let ungapped_stat = internal_data.borrow().m_Diagnostics.as_ref().map(|d| s_ungapped_stat(d));
            m_DBscanInfo = ungapped_stat.map(|s| SDatabaseScanData { m_NumPatOccurInDB: s.lookup_hits as i32 });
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
        let mut internal_data = SInternalData { m_Queries: Some(query_data.clone()), m_QueryInfo: Some(query_data.clone()), ..Default::default() };
        query_data.get_sequence_blk()?;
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
        let mut lookup_segments = CBlastSeqLoc::default();
        let mut sbp = CSetupFactory::create_score_block(&opts_memento, &*query_data, kIsPhiBlast.then_some(&mut lookup_segments), messages, None, internal_data.m_RpsData.as_deref())?;
        if let Some(pssm) = pssm {
            psi_blast_setup_score_block(CCoreMut::from(&mut *sbp), pssm, messages, opts)?;
        }

        // 5. Create lookup table for PHI-BLAST
        if kIsPhiBlast {
            debug_assert!(!lookup_segments.is_empty());
            debug_assert!(internal_data.m_RpsData.is_none());
            let lut = CSetupFactory::create_lookup_table(&*query_data, &opts_memento, &sbp, &Arc::new(CBlastSeqLocWrap::new(lookup_segments)), None, None, 1)?;
            internal_data.m_LookupTable = Some(Arc::from(lut));
        }

        internal_data.m_ScoreBlk = Some(Arc::from(sbp));

        // 6. Create diagnostics
        internal_data.m_Diagnostics = Some(Arc::default());

        // 7. Attach HSP stream
        internal_data.m_HspStream = Some(hsps);
        Ok((internal_data, opts_memento))
    }

    /// Run the traceback stage, without conversion of its results.
    pub fn run_simple(&mut self) -> Result<Option<Box<BlastHSPResults>>, CException> {
        let mut internal_data = self.m_InternalData.borrow_mut();
        let memento = &self.m_OptsMemento;
        let mut hsp_results = None;
        // Safety: this object keeps all these structures, and they are complete
        unsafe {
            // For PHI BLAST we need to pass the pattern search items structure to the traceback code
            if blast_program_is_phi_blast(memento.m_ProgramType) != 0 {
                let num_patterns_db = deref(self.m_DBscanInfo.as_ref())?.m_NumPatOccurInDB;
                debug_assert!(num_patterns_db != kNoPhiBlastPattern);
                let lookup_table = Arc::get_mut(deref(internal_data.m_LookupTable.as_mut())?).expect("the threads of the search have ended");
                lookup_table.table_mut::<SPHIPatternSearchBlk>().num_patterns_db = num_patterns_db;
            } else {
                internal_data.m_LookupTable = None;
            }

            // When dealing with PSI-BLAST iterations, we need to keep a larger alignment for the PSSM engine as
            // to replicate blastpgp's behavior
            if memento.m_ProgramType == eBlastTypePsiBlast {
                let mut bhp = None;
                let opts = &mut *memento.write();
                s_blast_hits_parameters_new(Some(&opts.m_HitSaveOpts), Some(&opts.m_ExtnOpts), Some(&opts.m_ScoringOpts), &mut bhp);
                opts.m_HitSaveOpts.hitlist_size = deref(bhp.as_ref())?.prelim_hitlist_size;
            }

            let seq_src = deref(internal_data.m_SeqSrc.as_ref())?.get();
            let mut score_blk = deref(internal_data.m_ScoreBlk.clone())?;
            let queries = deref(internal_data.m_Queries.as_ref())?.get_sequence_blk()?;
            let mut query_info = deref(internal_data.m_QueryInfo.as_ref())?.set_query_info()?;
            let mut hsp_stream = s_hsp_stream(deref(internal_data.m_HspStream.as_ref())?);
            let mut progress = internal_data.m_ProgressMonitor;
            let opts = memento.read();
            let status = catch_thrown(|| blast_run_traceback_search_with_interrupt(
                memento.m_ProgramType,
                &*queries,
                &mut *query_info,
                seq_src,
                &opts.m_ScoringOpts,
                &opts.m_ExtnOpts,
                &opts.m_HitSaveOpts,
                &opts.m_EffLenOpts,
                &opts.m_DbOpts,
                Some(&opts.m_PSIBlastOpts),
                &mut score_blk,
                &mut hsp_stream,
                internal_data.m_RpsData.as_ref().map(|r| r.get()),
                internal_data.m_LookupTable.as_ref().map(|lookup_table| lookup_table.table::<SPHIPatternSearchBlk>()),
                &mut hsp_results,
                internal_data.m_FnInterrupt,
                progress.as_mut(),
                self.base.get_number_of_threads(),
            ));
            drop((queries, query_info, hsp_stream));
            internal_data.m_ScoreBlk = Some(score_blk);
            if status? != 0 {
                NCBI_THROW!(CBlastException, eCoreBlastError, "Traceback failed");
            }
        }
        Ok(hsp_results)
    }

    /// Run the traceback search.
    pub fn run(&mut self) -> Result<CSearchResultSet, CException> {
        let hitlist_size_backup = self.m_OptsMemento.read().m_HitSaveOpts.hitlist_size;
        // This is the data resulting from the traceback phase (before it is converted to ASN.1).
        let mut hsp_results = self.run_simple()?;
        self.m_OptsMemento.write().m_HitSaveOpts.hitlist_size = hitlist_size_backup;

        let qdata = self.m_QueryFactory.make_local_query_data(&self.m_Options)?;
        let mut subj_masks = vec![];
        let program = self.m_OptsMemento.m_ProgramType;
        let aligns = local_blast_results2_seq_align(
            hsp_results.as_deref_mut().map(CCoreMut::from),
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
            (&**deref(internal_data.m_ScoreBlk.as_ref())?).into(),
            (&*deref(internal_data.m_QueryInfo.as_ref())?.get_query_info()?).into(),
            program,
            aligns,
            &mut self.m_Messages,
            &subj_masks,
            None,
            self.m_ResultType,
        )
    }
}
