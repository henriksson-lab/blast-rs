//! algo/blast/api/local_db_adapter: a common interface to the subjects of a search, be they a BLAST
//! database or sequences.
use super::blast_exception::CBlastException;
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_seqinfosrc::IBlastSeqInfoSrc;
use super::blast_types::ePSIBlast;
use super::psiblast_aux_priv::{CPsiBlastValidate, EQueryFactoryType};
use super::query_data::IQueryFactory;
use super::seqinfosrc_bioseq::CBioseqSeqInfoSrc;
use super::seqinfosrc_seqdb::CSeqDbSeqInfoSrc;
use super::seqinfosrc_seqvec::CSeqVecSeqInfoSrc;
use super::seqsrc_multiseq::multi_seq_blast_seq_src_init;
use super::seqsrc_query_factory::query_factory_blast_seq_src_init;
use super::setup_factory::{CSetupFactory, s_check_for_blast_seq_src_errors};
use super::sseqloc::TSeqLocVector;
use super::uniform_search::CSearchDatabase;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_program::blast_subject_is_protein;
use crate::algo::blast::core::blast_seqsrc::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use core::cell::{Cell, RefCell};
use core::ptr::null_mut;
use ncbi_toolkit::corelib::ncbiexpt::abort;
use std::rc::Rc;
use std::sync::Arc;

/// Interface to create a BlastSeqSrc suitable for use in CORE BLAST from a a variety of BLAST database/subject representations
pub struct CLocalDbAdapter {
    /// BLAST sequence source object, owned by this one
    m_SeqSrc: Cell<*mut BlastSeqSrc>,
    /// Object which provides sequence identifiers, lengths and masks of the subjects
    m_SeqInfoSrc: RefCell<Option<Rc<dyn IBlastSeqInfoSrc>>>,
    /// Database information
    m_DbInfo: Option<Arc<CSearchDatabase>>,
    /// IQueryFactory containing the subject sequences
    m_SubjectFactory: Option<Arc<dyn IQueryFactory>>,
    /// Options to be used when instantiating the subject sequences
    m_OptsHandle: Option<Arc<CBlastOptionsHandle>>,
    /// This type is used in multiseqsrc if it can be extracted from the query factory
    m_Subjects: Option<Arc<TSeqLocVector>>,
    /// Database name (if applicable)
    m_DbName: string,
    /// true if this is a database scan
    m_DbScanMode: bool,
}

impl CLocalDbAdapter {
    fn x_new(m_SeqSrc: *mut BlastSeqSrc) -> Self {
        CLocalDbAdapter { m_SeqSrc: Cell::new(m_SeqSrc), m_SeqInfoSrc: RefCell::new(None), m_DbInfo: None, m_SubjectFactory: None, m_OptsHandle: None, m_Subjects: None, m_DbName: string::new(), m_DbScanMode: false }
    }

    /// Constructor for BLAST databases
    pub fn from_database(dbinfo: &CSearchDatabase) -> Self {
        let mut r = Self::x_new(null_mut());
        r.m_DbInfo = Some(Arc::new(dbinfo.clone()));
        r.m_DbName = dbinfo.get_database_name().clone();
        r
    }

    /// Constructor to allow bl2seq-like functionality: subject sequences, and the options that they
    /// are formatted for. With `dbscan_mode` the statistics are those of a database.
    pub fn from_subjects(subject_sequences: Option<Arc<dyn IQueryFactory>>, opts_handle: Option<Arc<CBlastOptionsHandle>>, dbscan_mode: bool) -> Result<Self, CException> {
        let Some(subject_sequences) = subject_sequences else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Missing subject sequence data");
        };
        let Some(opts_handle) = opts_handle else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Missing options");
        };
        if opts_handle.get_options().get_program() == ePSIBlast {
            CPsiBlastValidate::query_factory(&*subject_sequences, &opts_handle, EQueryFactoryType::eQFT_Subject)?;
        }

        let mut r = Self::x_new(null_mut());
        r.m_Subjects = subject_sequences.as_obj_mgr().map(|objmgr_qf| objmgr_qf.get_t_seq_loc_vector());
        debug_assert!(r.m_Subjects.as_ref().is_none_or(|s| !s.is_empty()));
        r.m_SubjectFactory = Some(subject_sequences);
        r.m_OptsHandle = Some(opts_handle);
        r.m_DbScanMode = dbscan_mode;
        Ok(r)
    }

    /// Constructor from an existing sequence source, which this object will own
    pub fn from_seq_src(seqSrc: *mut BlastSeqSrc, seqInfoSrc: Rc<dyn IBlastSeqInfoSrc>) -> Self {
        let r = Self::x_new(seqSrc);
        r.m_SeqInfoSrc.replace(Some(seqInfoSrc));
        r
    }

    /// This method should be called so that if the implementation has an internal "bookmark" of the
    /// chunks of the database it has assigned to different threads, this can be reset at the start of
    /// a PSI-BLAST iteration (or when reusing the same object to query the same database with different queries).
    pub fn reset_blast_seq_src_iteration(&self) {
        if !self.m_SeqSrc.get().is_null() {
            unsafe { blast_seq_src_reset_chunk_iterator(self.m_SeqSrc.get()) };
        }
    }

    fn x_subjects(&self) -> Option<&Arc<TSeqLocVector>> {
        self.m_Subjects.as_ref().filter(|s| !s.is_empty())
    }

    /// Retrieves or constructs the BlastSeqSrc, which stays the property of this object
    pub fn make_seq_src(&self) -> Result<*mut BlastSeqSrc, CException> {
        if self.m_SeqSrc.get().is_null() {
            if let Some(db_info) = &self.m_DbInfo {
                self.m_SeqSrc.set(CSetupFactory::create_blast_seq_src(db_info)?);
            } else if let (Some(subject_factory), Some(opts_handle)) = (&self.m_SubjectFactory, &self.m_OptsHandle) {
                let program = opts_handle.get_options().get_program_type();
                self.m_SeqSrc.set(match self.x_subjects() {
                    Some(subjects) => multi_seq_blast_seq_src_init(subjects.clone(), program, self.m_DbScanMode),
                    None => query_factory_blast_seq_src_init(Some(subject_factory.clone()), program)?,
                });
                debug_assert!(!self.m_SeqSrc.get().is_null());
            } else {
                abort();
            }
            s_check_for_blast_seq_src_errors(self.m_SeqSrc.get())?;
        }
        Ok(self.m_SeqSrc.get())
    }

    /// Retrieves or constructs the IBlastSeqInfoSrc
    pub fn make_seq_info_src(&self) -> Result<Rc<dyn IBlastSeqInfoSrc>, CException> {
        if let Some(seq_info_src) = &*self.m_SeqInfoSrc.borrow() {
            return Ok(seq_info_src.clone());
        }
        let seq_info_src: Rc<dyn IBlastSeqInfoSrc> = if let Some(db_info) = &self.m_DbInfo {
            let src = CSeqDbSeqInfoSrc::new(db_info.get_seq_db()?);
            src.set_filtering_algorithm_id(db_info.get_filtering_algorithm()?);
            Rc::new(src)
        } else if let (Some(subject_factory), Some(opts_handle)) = (&self.m_SubjectFactory, &self.m_OptsHandle) {
            match self.x_subjects() {
                Some(subjects) => Rc::new(CSeqVecSeqInfoSrc::new(subjects.clone())?),
                None => {
                    let subj_data = subject_factory.make_remote_query_data()?;
                    let subject_bioseqs = subj_data.get_bioseq_set()?;
                    let is_prot = unsafe { blast_subject_is_protein(opts_handle.get_options().get_program_type()) } != 0;
                    Rc::new(CBioseqSeqInfoSrc::new(&subject_bioseqs, is_prot)?)
                }
            }
        } else {
            abort();
        };
        *self.m_SeqInfoSrc.borrow_mut() = Some(seq_info_src.clone());
        Ok(seq_info_src)
    }

    /// Get the filtering algorithm ID, -1 for none
    pub fn get_filtering_algorithm(&self) -> Result<i32, CException> {
        self.m_DbInfo.as_ref().map_or(Ok(-1), |db_info| db_info.get_filtering_algorithm())
    }

    pub fn get_filtering_algorithm_key(&self) -> string {
        self.m_DbInfo.as_ref().map_or(string::new(), |db_info| db_info.get_filtering_algorithm_key())
    }

    /// Auxiliary function to determine if the database/subject sequences are protein
    pub fn is_protein(&self) -> bool {
        unsafe {
            if let Some(db_info) = &self.m_DbInfo {
                db_info.is_protein()
            } else if let Some(opts_handle) = &self.m_OptsHandle {
                blast_subject_is_protein(opts_handle.get_options().get_program_type()) != 0
            } else if !self.m_SeqSrc.get().is_null() {
                blast_seq_src_get_is_prot(self.m_SeqSrc.get()) != 0
            } else {
                abort()
            }
        }
    }

    /// Returns the database name if appropriate, else an empty string if this object contains sequences
    pub fn get_database_name(&self) -> &string {
        &self.m_DbName
    }

    /// Returns true if this object represents a BLAST database
    pub fn is_blast_db(&self) -> bool {
        !self.m_DbName.is_empty()
    }

    /// Returns true if this is not a database but is database scanning mode
    pub fn is_db_scan_mode(&self) -> bool {
        self.m_DbScanMode
    }

    /// Get CSearchDatabase object
    pub fn get_search_database(&self) -> Option<&Arc<CSearchDatabase>> {
        self.m_DbInfo.as_ref()
    }
}

impl Drop for CLocalDbAdapter {
    fn drop(&mut self) {
        if !self.m_SeqSrc.get().is_null() {
            unsafe { blast_seq_src_free(self.m_SeqSrc.get()) };
        }
    }
}
