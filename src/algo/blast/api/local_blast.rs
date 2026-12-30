//! algo/blast/api/local_blast: a whole search on this computer. The marks for profiling are left out.
use super::blast_aux::e_program_to_e_blast_program_type;
use super::blast_aux_priv::blast_error_code2_string;
use super::blast_exception::CBlastException;
use super::blast_options::CBlastOptions;
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_results::*;
use super::blast_seqinfosrc::IBlastSeqInfoSrc;
use super::blast_types::*;
use super::local_db_adapter::CLocalDbAdapter;
use super::prelim_stage::CBlastPrelimSearch;
use super::query_data::IQueryFactory;
use super::seqinfosrc_seqdb::CSeqDbSeqInfoSrc;
use super::setup_factory::{CRefInternalData, CThreadable};
use super::traceback_stage::CBlastTracebackSearch;
use super::uniform_search::CSearchDatabase;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_def::{CODON_LENGTH, TInterruptFnPtr};
use crate::algo::blast::core::blast_diagnostics::{BlastDiagnostics, blast_diagnostics_copy};
use crate::algo::blast::core::blast_message::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_seqsrc::*;
use ncbi_toolkit::corelib::ncbi_param::get_env;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::CSeqDBException;
use core::ffi::{CStr, c_void};
use core::ptr::{null, null_mut};
use std::rc::Rc;
use std::sync::Arc;

/// Retrieves the size of the chunks that a query is split into for the program
pub fn split_query_get_chunk_size(program: EProgram) -> Result<usize, CException> {
    // used for experimentation purposes
    let chunk_sz_str = get_env(b"CHUNK_SIZE");
    let retval = if !chunk_sz_str.iter().all(u8::is_ascii_whitespace) {
        NStr::string_to_int(&chunk_sz_str, 0, 10)? as usize
    } else {
        match program {
            eBlastn => 1000000,
            eMegablast | eDiscMegablast | eMapper => 5000000,
            eTblastn => 20000,
            // if the query will be translated, round the chunk size up to the next multiple of 3, that way, when
            // the nucleotide sequence(s) get(s) split, context N%6 in one chunk will have the same frame as
            // context N%6 in the next chunk
            eBlastx | eTblastx => 10002, // N.B.: the splitting is done on the nucleotide query sequences, then each of these chunks is translated
            eVecScreen => 1,             // Disable splitting for vecscreen
            _ => 10000,
        }
    };

    let prog_type = e_program_to_e_blast_program_type(program);
    if unsafe { blast_query_is_translated(prog_type) != 0 && blast_subject_is_pssm(prog_type) == 0 } && !retval.is_multiple_of(CODON_LENGTH as usize) {
        NCBI_THROW!(CBlastException, eInvalidArgument, "Split query chunk size must be divisible by 3");
    }
    Ok(retval)
}

/// Class to perform a BLAST search on local BLAST databases. Note that PHI-BLAST can be run using this
/// class also, one only need to configure it as follows: the options handle of PHI-BLAST with a pattern.
pub struct CLocalBlast {
    base: CThreadable,
    /// Query factory from which to obtain the query sequence data
    m_QueryFactory: Arc<dyn IQueryFactory>,
    /// Options to use
    m_Opts: Arc<CBlastOptions>,
    /// Object to store the structures that are shared by the stages
    m_InternalData: Option<CRefInternalData>,
    /// Object which runs the preliminary stage of the search
    m_PrelimSearch: CBlastPrelimSearch,
    /// Local DB adaptor (if one was) passed to constructor.
    m_LocalDbAdapter: Option<Rc<CLocalDbAdapter>>,
    /// User-specified IBlastSeqInfoSrc implementation (may be used for non-standard databases, etc.)
    m_SeqInfoSrc: Option<Rc<dyn IBlastSeqInfoSrc>>,
    /// Warnings and error messages
    m_Messages: TSearchMessages,
}

/// Initialize the IBlastSeqInfoSrc from data obtained from the BlastSeqSrc (for database searches only)
unsafe fn s_init_seq_info_src(seqsrc: *const BlastSeqSrc) -> Result<Rc<dyn IBlastSeqInfoSrc>, CException> {
    let seqsrc_name = blast_seq_src_get_name(seqsrc);
    let db_name = if seqsrc_name.is_null() { string::new() } else { CStr::from_ptr(seqsrc_name).to_bytes().to_vec() };
    if db_name.is_empty() {
        NCBI_THROW!(CBlastException, eNotSupported, "BlastSeqSrc does not provide a name, probably it is not a BLAST database");
    }
    let is_prot = blast_seq_src_get_is_prot(seqsrc) != 0;
    Ok(Rc::new(CSeqDbSeqInfoSrc::from_name(&db_name, is_prot)?))
}

impl CLocalBlast {
    fn x_new(qf: Arc<dyn IQueryFactory>, m_Opts: Arc<CBlastOptions>, m_PrelimSearch: CBlastPrelimSearch) -> Self {
        CLocalBlast { base: CThreadable::default(), m_QueryFactory: qf, m_Opts, m_InternalData: None, m_PrelimSearch, m_LocalDbAdapter: None, m_SeqInfoSrc: None, m_Messages: TSearchMessages::default() }
    }

    /// Constructor with database description
    pub fn from_database(qf: Arc<dyn IQueryFactory>, opts_handle: &CBlastOptionsHandle, dbinfo: &CSearchDatabase) -> Result<Self, CException> {
        let opts = opts_handle.set_options().clone();
        let prelim = CBlastPrelimSearch::from_database(qf.clone(), opts.clone(), dbinfo)?;
        Ok(Self::x_new(qf, opts, prelim))
    }

    /// Constructor with database adapter
    pub fn from_adapter(qf: Arc<dyn IQueryFactory>, opts_handle: &CBlastOptionsHandle, db: Rc<CLocalDbAdapter>) -> Result<Self, CException> {
        let opts = opts_handle.set_options().clone();
        let prelim = CBlastPrelimSearch::from_adapter(qf.clone(), opts.clone(), db.clone(), 1)?;
        Ok(CLocalBlast { m_LocalDbAdapter: Some(db), ..Self::x_new(qf, opts, prelim) })
    }

    /// Constructor with sequence source, which isn't freed, and information about its sequences
    pub fn from_seq_src(qf: Arc<dyn IQueryFactory>, opts_handle: &CBlastOptionsHandle, seqsrc: *mut BlastSeqSrc, seqInfoSrc: Option<Rc<dyn IBlastSeqInfoSrc>>) -> Result<Self, CException> {
        let opts = opts_handle.set_options().clone();
        let prelim = CBlastPrelimSearch::from_seq_src(qf.clone(), opts.clone(), seqsrc, None)?;
        Ok(CLocalBlast { m_SeqInfoSrc: seqInfoSrc, ..Self::x_new(qf, opts, prelim) })
    }

    pub fn set_number_of_threads(&mut self, nthreads: usize) {
        self.base.set_number_of_threads(nthreads);
    }

    pub fn get_number_of_threads(&self) -> usize {
        self.base.get_number_of_threads()
    }

    /// Set a function callback to be invoked by the CORE of BLAST to allow interrupting a BLAST search in
    /// progress. Returns the previously set one.
    pub fn set_interrupt_callback(&self, fnptr: TInterruptFnPtr, user_data: *mut c_void) -> TInterruptFnPtr {
        self.m_PrelimSearch.set_interrupt_callback(fnptr, user_data)
    }

    /// Retrieve any error/warning messages that occurred during the search
    pub fn get_search_messages(&self) -> &TSearchMessages {
        &self.m_Messages
    }

    /// Are the subjects sequences that results are wanted for one by one?
    fn x_is_sequence_comparison(&self) -> Option<&Rc<CLocalDbAdapter>> {
        self.m_LocalDbAdapter.as_ref().filter(|a| !a.is_blast_db() && !a.is_db_scan_mode())
    }

    /// The results where no query could be set up: they have only messages
    fn x_failed_setup(&self) -> Result<CSearchResultSet, CException> {
        // Search was not run, but we send back an empty CSearchResultSet.
        let local_query_data = self.m_QueryFactory.make_local_query_data(&self.m_Opts)?;
        let mut seqid_vec = TQueryIdVector::new();
        let mut ancill_vec = TAncillaryVector::new();
        let mut sa_vec = TSeqAlignVector::new();
        let mut msg_vec = TSearchMessages::default();
        let mut res_type = eDatabaseSearch;
        let mut num_subjects = 0;
        if let Some(adapter) = self.x_is_sequence_comparison() {
            res_type = eSequenceComparison;
            num_subjects = adapter.make_seq_info_src()?.size()?;
        }

        for index in 0..local_query_data.get_num_queries() {
            let query_id = local_query_data.get_seq_loc(index)?.get_id().cloned();
            // one result for each subject, the first one with the messages
            for i in 0..num_subjects.max(1) {
                msg_vec.push(if i == 0 { local_query_data.get_query_messages(index)? } else { TQueryMessages::default() });
                seqid_vec.push(query_id.clone());
                sa_vec.push(None);
                let tmp_pair = (-1.0, -1.0);
                ancill_vec.push(Some(Arc::new(CBlastAncillaryData::new(tmp_pair, tmp_pair, tmp_pair, 0, false))));
            }
        }
        msg_vec.combine(self.m_PrelimSearch.get_search_messages());
        unsafe { CSearchResultSet::new(seqid_vec, sa_vec, msg_vec, ancill_vec, None, res_type, null()) }
    }

    /// Executes the search
    pub fn run(&mut self) -> Result<CSearchResultSet, CException> {
        if self.m_PrelimSearch.check_internal_data()? != 0 {
            return self.x_failed_setup();
        }

        self.m_PrelimSearch.set_number_of_threads(self.get_number_of_threads());
        match self.m_PrelimSearch.run() {
            Ok(internal_data) => self.m_InternalData = Some(internal_data),
            Err(e) if e.is_a("CIndexedDbException") => return Err(e),
            Err(e) if e.is_a("CBlastException") => {
                if e.is("CBlastException", CBlastException::eCoreBlastError) {
                    return Err(e);
                }
            }
            Err(e) if e.is_a("CSeqDBException") => {
                let code = if e.m_err_code == CSeqDBException::eTooManyOpenFiles { BLASTERR_DB_TOO_MANY_OPEN_FILES } else { BLASTERR_DB_MEMORY_MAP };
                NCBI_THROW!(CBlastException, eCoreBlastError, blast_error_code2_string(code as i16));
            }
            Err(e) => NCBI_THROW!(CBlastException, eSystem, e.what()),
        }

        let search_msgs = self.m_PrelimSearch.get_search_messages().clone();
        let internal_data = deref(self.m_InternalData.clone())?;
        let seqinfo_src = if let Some(seqinfo_src) = &self.m_SeqInfoSrc {
            // Use user-provided SeqInfoSrc
            seqinfo_src.clone()
        } else if let Some(adapter) = &self.m_LocalDbAdapter {
            // This path is preferred because it preserves the GI list limitations if there are any. DBs with
            // filtered GI lists.
            adapter.make_seq_info_src()?
        } else {
            unsafe { s_init_seq_info_src(deref(internal_data.borrow().m_SeqSrc.as_ref())?.get_pointer())? }
        };

        let mut tback_search = CBlastTracebackSearch::from_internal_data(self.m_QueryFactory.clone(), internal_data, self.m_Opts.clone(), seqinfo_src, search_msgs);
        if self.x_is_sequence_comparison().is_some() {
            tback_search.set_result_type(eSequenceComparison);
        }
        tback_search.set_number_of_threads(self.get_number_of_threads());
        let mut retval = tback_search.run()?;
        retval.set_filtered_query_regions(self.m_PrelimSearch.get_filtered_query_regions());
        self.m_Messages = tback_search.get_search_messages().clone();
        Ok(retval)
    }

    fn x_diagnostics(&self) -> *mut BlastDiagnostics {
        self.m_InternalData.as_ref().map_or(null_mut(), |data| data.borrow().m_Diagnostics.as_ref().map_or(null_mut(), |d| d.get_pointer()))
    }

    /// Retrieve the number of extensions performed during the search
    pub fn get_num_extensions(&self) -> i32 {
        let diag = self.x_diagnostics();
        unsafe { if !diag.is_null() && !(*diag).ungapped_stat.is_null() { (*(*diag).ungapped_stat).good_init_extends } else { 0 } }
    }

    /// Retrieve diagnostics from the preliminary search; the caller owns them.
    pub fn get_diagnostics(&self) -> *mut BlastDiagnostics {
        if self.m_InternalData.is_none() { null_mut() } else { unsafe { blast_diagnostics_copy(self.x_diagnostics()) } }
    }
}
