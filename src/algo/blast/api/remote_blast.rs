//! algo/blast/api/remote_blast: searches by NCBI's servers, and searches saved in archives.
//!
//! Left out: `GetSearchStrategy()`, `SetQueryMasks()` and `GetTitle()`, which no program calls, and the debugging output.
use super::blast_aux::is_local_id;
use super::blast_exception::CBlastException;
use super::blast_options::EAPILocality;
use super::blast_options_builder::CBlastOptionsBuilder;
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_results::*;
use super::blast_types::*;
use super::psiblast_aux_priv::CPsiBlastValidate;
use super::query_data::IQueryFactory;
use super::search_strategy::CImportStrategy;
use super::uniform_search::CSearchDatabase;
use ncbi_toolkit::connect::ncbi_conn_stream::CConn_IOStream;
use ncbi_toolkit::connect::ncbi_connutil::cstring;
use ncbi_toolkit::connect::ncbi_server_info::fSERV_HttpPost;
use ncbi_toolkit::connect::ncbi_service_connector::SSERVICE_Extra;
use ncbi_toolkit::connect::ncbi_types::kDefaultTimeout;
use ncbi_toolkit::corelib::ncbi_param::get_env;
use ncbi_toolkit::objects::blast::blastclient::CBlast4Client;
use ncbi_toolkit::serial::objostrasnb::CObjectOStreamAsnBinary;
use crate::algo::blast::core::blast_def::eSoftSubjMasking;
use crate::algo::blast::core::blast_message::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_util::blast_program2_number;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbiutil::find_best_choice;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::{NCBI_THROW, STR};
use ncbi_toolkit::objects::blast::*;
use ncbi_toolkit::objects::seq::CBioseq;
use ncbi_toolkit::objects::seq::seqlocinfo::*;
use ncbi_toolkit::objects::seqloc::seq_id::e_YES;
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::objects::seqset::{CBioseq_set, CSeq_entry};
use ncbi_toolkit::serial::objistrasn::CObjectIStreamAsn;
use ncbi_toolkit::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use ncbi_toolkit::serial::objistrxml::CObjectIStreamXml;
use ncbi_toolkit::objects::scoremat::*;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::serial::{CInvalidChoiceSelection, CSerialException, CSerialObject};
use ncbi_toolkit::util::format_guess::{CFormatGuess, EFormat};
use std::collections::BTreeSet;
use std::ffi::CString;
use std::io::{Read, Seek, Write};
use std::ptr::null;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};
use std::time::Duration;
use std::sync::Arc;

/// RemoteBlastException
///
/// This exception is a CBlastException, and its codes are taken for that one's.
pub struct CRemoteBlastException;
impl CRemoteBlastException {
    /// Service is not available
    pub const eServiceNotAvailable: i32 = 0;
    /// Remote BLAST object not fully configured
    pub const eIncompleteConfig: i32 = 1;
}

/// Search status
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum ESearchStatus {
    /// Never submitted or purged from the system
    eStatus_Unknown,
    /// Completed successfully
    eStatus_Done,
    /// Not completed yet
    eStatus_Pending,
    /// Completed but failed, call GetErrors/GetErrorVector()
    eStatus_Failed,
}

/// Various states the search can be in.
///
/// eStart  Not submitted, can still be configured.
/// eFailed An error was encountered.
/// eWait   The search is still running.
/// eDone   Results are available.
#[derive(Clone, Copy, PartialEq)]
enum EState {
    eStart = 0,
    eFailed,
    eWait,
    eDone,
}

/// Indicates whether to use async mode.
#[derive(Clone, Copy, PartialEq)]
enum EImmediacy {
    ePollAsync = 0,
    ePollImmed,
}

/// This class attempts to verify whether all necessary configuration is complete before attempting to submit the search.
type ENeedConfig = u32;
const eNoConfig: ENeedConfig = 0x0;
const eProgram: ENeedConfig = 0x1;
const eService: ENeedConfig = 0x2;
const eQueries: ENeedConfig = 0x4;
const eSubject: ENeedConfig = 0x8;
const eNeedAll: ENeedConfig = 0xF;

const kNoRIDSpecified: &str = "Cannot fetch query info: No RID was specified.";
const kNoArchiveFile: &str = "Cannot fetch query info: No archive file.";

/// `m_ObjectStream`. The readers borrow the data they read, which is kept here with them.
enum EArchiveStream {
    eText(CObjectIStreamAsn<'static>),
    eBinary(CObjectIStreamAsnBinary<'static>),
    eXml(CObjectIStreamXml<'static>),
}

struct SArchiveStream {
    /// Must be dropped before the data
    m_Reader: EArchiveStream,
    #[allow(dead_code)] // only kept alive
    m_Data: Box<[u8]>,
}

impl SArchiveStream {
    fn new(format: EFormat, data: string) -> Self {
        let m_Data = data.into_boxed_slice();
        // Safety: the box isn't changed, and it lives as long as the reader
        let buffer: &'static [u8] = unsafe { core::slice::from_raw_parts(m_Data.as_ptr(), m_Data.len()) };
        let m_Reader = match format {
            EFormat::eBinaryASN => EArchiveStream::eBinary(CObjectIStreamAsnBinary::new(buffer, eFNP_Default)),
            EFormat::eTextASN => EArchiveStream::eText(CObjectIStreamAsn::new(buffer, eFNP_Default)),
            _ => EArchiveStream::eXml(CObjectIStreamXml::new(buffer, eFNP_Default)),
        };
        SArchiveStream { m_Reader, m_Data }
    }

    fn end_of_data(&mut self) -> bool {
        match &mut self.m_Reader {
            EArchiveStream::eText(r) => r.end_of_data(),
            EArchiveStream::eBinary(r) => r.end_of_data(),
            EArchiveStream::eXml(r) => r.end_of_data(),
        }
    }

    fn read(&mut self) -> Result<CBlast4_archive, CException> {
        match &mut self.m_Reader {
            EArchiveStream::eText(r) => r.read(),
            EArchiveStream::eBinary(r) => r.read(),
            EArchiveStream::eXml(r) => r.read(),
        }
    }
}

/// `CRemoteBlast::TKarlinAltschulBlocks`
pub type TKarlinAltschulBlocks = Vec<CBlast4_ka_block>;

/// API for Remote Blast Requests
#[derive(Default)]
pub struct CRemoteBlast {
    /// Options for new search.
    m_CBOH: Option<Arc<CBlastOptionsHandle>>,
    /// The archive that was read last
    m_Archive: Option<CBlast4_archive>,
    /// Stream over the archives
    m_ObjectStream: Option<SArchiveStream>,
    /// Request object for new search.
    m_QSR: Option<CBlast4_queue_search_request>,
    /// Results of BLAST search.
    m_Reply: Option<CBlast4_reply>,
    /// List of errors encountered.
    m_Errs: Vec<string>,
    /// List of warnings encountered.
    m_Warn: Vec<string>,
    /// Request ID of submitted or pre-existing search.
    m_RID: string,
    /// Count of server glitches (communication errors) to ignore.
    m_ErrIgn: i32,
    /// Pending state: indicates that search still needs to be done.
    m_Pending: bool,
    /// Bitfield to track whether all necessary configuration is done.
    m_NeedConfig: ENeedConfig,
    /// BLAST databases to search.
    m_Dbs: Option<CBlast4_database>,
    /// Subject Sequences (alternative to databases, bl2seq type search).
    m_SubjectSequences: Vec<CBioseq>,
    m_SubjectSeqLocs: Vec<CSeq_loc>,
    /// Program value for blast4 protocol
    m_Program: string,
    /// Service value for blast4 protocol
    m_Service: string,
    /// Created-by attribution for the blast4 protocol
    m_CreatedBy: string,
    /// Queries associated with a pre-existing search.
    m_Queries: Option<CBlast4_queries>,
    /// Options relating to the search algorithm.
    m_AlgoOpts: Option<CBlast4_parameters>,
    /// Options for controlling program execution and/or database filtering
    m_ProgramOpts: Option<CBlast4_parameters>,
    /// Options for controlling formatting (psi-blast iteration number also)
    m_FormatOpts: Option<CBlast4_parameters>,
    /// Entrez Query, if any.
    m_EntrezQuery: string,
    /// First database sequence.
    m_FirstDbSeq: string,
    /// Final database sequence.
    m_FinalDbSeq: string,
    /// GI list.
    m_GiList: Vec<TGi>,
    /// Negative GI list.
    m_NegativeGiList: Vec<TGi>,
    /// Filtering algorithm to use in BLAST database
    m_DbFilteringAlgorithmId: i32,
    m_DbFilteringAlgorithmKey: string,
    /// Task used in the search
    m_Task: string,
    m_TaxidList: BTreeSet<TTaxId>,
    m_NegativeTaxidList: BTreeSet<TTaxId>,
    /// This is the query masking locations to be used by x_QueryMaskingLocationsToNetwork
    m_QueryMaskingLocations: TSeqLocInfoVector,
    /// true if BLAST archive being read.
    m_ReadFile: bool,
    /// The client ID
    m_ClientId: string,
    /// disk cache support
    m_use_disk_cache: bool,
}

/// `string = int`: the character with this code
fn s_char_string(x: i32) -> string {
    vec![x as u8]
}

/// `NStr::Find(str, pattern) != NPOS`
fn s_contains(str: &string, pattern: &str) -> bool {
    str.windows(pattern.len()).any(|w| w == pattern.as_bytes())
}

impl CRemoteBlast {
    /// Use the specified archive file to initialize the object
    pub fn from_archive(f: &mut CNcbiIstream) -> Result<Self, CException> {
        let fmt_type = CFormatGuess::format(f);
        if fmt_type == EFormat::eUnknown {
            NCBI_THROW!(CBlastException, eInvalidArgument, "BLAST archive must be one of text ASN.1, binary ASN.1 or XML.");
        }
        let mut r = CRemoteBlast { m_ObjectStream: Some(SArchiveStream::new(fmt_type, f.read_rest())), m_ReadFile: true, m_ErrIgn: 5, m_DbFilteringAlgorithmId: -1, ..Default::default() };
        r.x_init_disk_cache();
        Ok(r)
    }

    /// Use the specified RID to get results for an existing search.
    pub fn from_rid(rid: &string) -> Result<Self, CException> {
        if rid.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Empty RID string specified");
        }
        let mut r = CRemoteBlast { m_RID: rid.clone(), m_ErrIgn: 5, m_Pending: true, m_NeedConfig: eNoConfig, m_DbFilteringAlgorithmId: -1, ..Default::default() };
        r.x_init_disk_cache();
        Ok(r)
    }

    /// `x_Init(opts_handle)`
    fn x_from_options(opts_handle: &Arc<CBlastOptionsHandle>) -> Result<Self, CException> {
        let (program, service) = opts_handle.get_options().get_remote_program_and_service_blast3();
        if program.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "NULL argument specified: program");
        }
        if service.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "NULL argument specified: service");
        }
        let m_QSR = Some(CBlast4_queue_search_request { program: program.clone(), service: service.clone(), ..Default::default() });
        if opts_handle.set_options().get_blast4_algo_opts().is_none() {
            // This happens if you do not specify eRemote for the CBlastOptions subclass constructor.
            NCBI_THROW!(CBlastException, eInvalidArgument, "CRemoteBlast: No remote API options.");
        }
        Ok(CRemoteBlast {
            m_CBOH: Some(opts_handle.clone()),
            m_ErrIgn: 5,
            m_NeedConfig: eNeedAll & !(eProgram | eService),
            m_DbFilteringAlgorithmId: -1,
            m_QSR,
            m_Program: program,
            m_Service: service,
            ..Default::default()
        })
    }

    /// `x_Init(opts_handle, db)`
    fn x_from_options_and_db(opts_handle: &Arc<CBlastOptionsHandle>, db: &CSearchDatabase) -> Result<Self, CException> {
        if db.get_database_name().is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Error: No database specified");
        }
        let mut r = Self::x_from_options(opts_handle)?;
        r.set_database(db.get_database_name())?;
        r.set_entrez_query(db.get_entrez_query_limitation());

        // Set the GI list restrictions
        if !db.get_gi_list_limitation().is_empty() {
            NCBI_THROW!(CBlastException, eNotSupported, "Submitting gi lists remotely is currently not supported");
        }
        // Set the negative GI list
        if !db.get_negative_gi_list_limitation().is_empty() {
            NCBI_THROW!(CBlastException, eNotSupported, "Submitting negative gi lists remotely is currently not supported");
        }
        // Set the filtering algorithms
        r.set_db_filtering_algorithm_key(db.get_filtering_algorithm_key());
        r.set_db_filtering_algorithm_id(db.get_filtering_algorithm()?);
        Ok(r)
    }

    /// Create a search from queries and options, against a database
    pub fn with_database(queries: &dyn IQueryFactory, opts_handle: &Arc<CBlastOptionsHandle>, db: &CSearchDatabase) -> Result<Self, CException> {
        let mut r = Self::x_from_options_and_db(opts_handle, db)?;
        r.x_init_queries(queries)?;
        r.x_init_disk_cache();
        Ok(r)
    }

    /// Create a search from queries and options, against subject sequences
    pub fn with_subjects(queries: &dyn IQueryFactory, opts_handle: &Arc<CBlastOptionsHandle>, subjects: &dyn IQueryFactory) -> Result<Self, CException> {
        let mut r = Self::x_from_options(opts_handle)?;
        r.x_init_queries(queries)?;
        r.set_subject_sequences(subjects)?;
        r.x_init_disk_cache();
        Ok(r)
    }

    /// Create a search from a PSSM and options, against a database
    pub fn with_pssm(pssm: &CPssmWithParameters, opts_handle: &Arc<CBlastOptionsHandle>, db: &CSearchDatabase) -> Result<Self, CException> {
        let mut r = Self::x_from_options_and_db(opts_handle, db)?;
        r.set_queries_pssm(pssm)?;
        Ok(r)
    }

    fn x_init_queries(&mut self, queries: &dyn IQueryFactory) -> Result<(), CException> {
        let Q = queries.make_remote_query_data()?;
        let bss = Q.get_bioseq_set()?;
        let sll = Q.get_seq_locs()?;

        // Check if there are any range restrictions applied and if local IDs are being used to determine how to specify the
        // query sequence(s)
        let mut has_local_ids = false;
        if let Some(front) = sll.first() {
            // Only one range restriction can be sent in this protocol
            if let CSeq_loc::e_Int(_) = **front {
                let kStart = front.get_start(eExtreme_Positional)? as i32;
                let kStop = front.get_stop(eExtreme_Positional)? as i32;
                let kRangeLength = kStop - kStart + 1;
                let kFullLength = match bss.seq_set.first() {
                    Some(CSeq_entry::e_Seq(seq)) => seq.inst.length.unwrap_or(0) as i32,
                    _ => NCBI_THROW!(CBlastException, eInvalidArgument, "Error: No query data."),
                };
                if kFullLength != kRangeLength {
                    self.x_set_one_param(eBlastOpt_RequiredStart, CBlast4_value::e_Integer(kStart));
                    self.x_set_one_param(eBlastOpt_RequiredEnd, CBlast4_value::e_Integer(kStop));
                }
            }
            has_local_ids = sll.iter().any(|itr| is_local_id(itr.get_id()));
        }

        // x_ExtractUserSpecifiedMasks
        let user_specified_masks = match queries.as_obj_mgr() {
            Some(objmgrqf) => objmgrqf.extract_user_specified_masks()?,
            None => TSeqLocInfoVector::default(),
        };
        let queries =
            if has_local_ids { CBlast4_queries::e_Bioseq_set((*bss).clone()) } else { CBlast4_queries::e_Seq_loc_list(sll.iter().map(|l| (**l).clone()).collect()) };
        self.x_set_queries(queries);
        self.x_set_masking_locations_for_queries(user_specified_masks)
    }

    fn x_qsr(&mut self) -> &mut CBlast4_queue_search_request {
        self.m_QSR.as_mut().expect("a new search")
    }

    fn x_set_queries(&mut self, queries: CBlast4_queries) {
        self.m_Queries = Some(queries.clone());
        self.x_qsr().queries = queries;
        self.m_NeedConfig &= !eQueries;
    }

    fn x_set_masking_locations_for_queries(&mut self, masking_locations: TSeqLocInfoVector) -> Result<(), CException> {
        if masking_locations.is_empty() {
            return Ok(());
        }
        let num_queries = self.x_qsr().queries.get_num_queries();
        if num_queries != masking_locations.len() {
            let msg = format!("Mismatched number of queries ({num_queries}) and masking locations ({})", masking_locations.len());
            NCBI_THROW!(CBlastException, eInvalidArgument, msg);
        }
        self.m_QueryMaskingLocations = masking_locations;
        Ok(())
    }

    fn set_queries_pssm(&mut self, pssm: &CPssmWithParameters) -> Result<(), CException> {
        CPsiBlastValidate::pssm(pssm, false)?;

        let qsr = self.x_qsr();
        if qsr.program != b"blastp" {
            NCBI_THROW!(CBlastException, eNotSupported, "PSI-Blast is only supported for blastp.");
        }
        if qsr.service.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Internal error: service is not set.");
        }
        if !matches!(&qsr.service[..], b"plain" | b"psi" | b"delta_blast") {
            NCBI_THROW!(CBlastException, eInvalidArgument, STR!("PSI-Blast cannot also be ", qsr.service, "."));
        }
        qsr.queries = CBlast4_queries::e_Pssm(pssm.clone());
        if qsr.service != b"delta_blast" {
            qsr.service = b"psi".to_vec();
        }
        self.m_NeedConfig &= !eQueries;
        Ok(())
    }

    /// Adds a parameter to the program options
    fn x_set_one_param(&mut self, field: EBlastOptIdx, value: CBlast4_value) {
        let p = CBlast4_parameter { name: CBlast4Field::get_name_opt(field).clone(), value };
        debug_assert!(CBlast4Field::get(field).r#match(&p));
        self.x_qsr().program_options.get_or_insert_default().push(p);
    }

    fn x_init_disk_cache(&mut self) {
        self.m_use_disk_cache = get_env(b"BLAST4_DISK_CACHE").eq_ignore_ascii_case(b"ON");
        if self.m_use_disk_cache {
            log_post(eDiag_Info, b"CRemoteBlast: DISK CACHE IS ON");
        }
    }

    fn set_db_filtering_algorithm_id(&mut self, algo_id: i32) {
        if algo_id == -1 {
            return;
        }
        self.x_set_one_param(eBlastOpt_DbFilteringAlgorithmId, CBlast4_value::e_Integer(algo_id));
        self.m_DbFilteringAlgorithmId = algo_id;
        self.x_set_one_param(eBlastOpt_SubjectMaskingType, CBlast4_value::e_Integer(eSoftSubjMasking as i32));
    }

    fn set_db_filtering_algorithm_key(&mut self, algo_key: string) {
        if algo_key.is_empty() {
            return;
        }
        self.x_set_one_param(eBlastOpt_DbFilteringAlgorithmKey, CBlast4_value::e_String(algo_key.clone()));
        self.m_DbFilteringAlgorithmKey = algo_key;
        self.x_set_one_param(eBlastOpt_SubjectMaskingType, CBlast4_value::e_Integer(eSoftSubjMasking as i32));
    }

    fn set_database(&mut self, x: &string) -> Result<(), CException> {
        self.x_qsr().subject = CBlast4_subject::e_Database(x.clone());
        self.m_NeedConfig &= !eSubject;
        self.x_set_database(x);
        Ok(())
    }

    fn set_subject_sequences(&mut self, subjects: &dyn IQueryFactory) -> Result<(), CException> {
        let mut seqs = Vec::new();
        flatten_bioseq_set(&*subjects.make_remote_query_data()?.get_bioseq_set()?, &mut seqs);
        self.x_qsr().subject = CBlast4_subject::e_Sequences(seqs.clone());
        self.m_NeedConfig &= !eSubject;
        self.x_set_subject_sequences(seqs);
        Ok(())
    }

    fn x_set_subject_sequences(&mut self, subj: Vec<CBioseq>) {
        self.m_SubjectSequences = subj;
        self.m_Dbs = None;
    }

    /// Restrict search to sequences matching this Entrez query.
    pub fn set_entrez_query(&mut self, x: &string) {
        // Ignore empty strings.
        if !x.is_empty() {
            self.x_set_one_param(eBlastOpt_EntrezQuery, CBlast4_value::e_String(x.clone()));
            self.m_EntrezQuery = x.clone();
        }
    }

    /// Set the string to identify the client, only used for remote searches
    pub fn set_client_id(&mut self, client_id: &string) {
        self.m_ClientId = client_id.clone();
    }

    /// Determine what state the search is in.
    fn x_get_state(&self) -> EState {
        // CBlast4Client() has been configured if m_RID is not empty
        if !self.m_Errs.is_empty() {
            EState::eFailed
        } else if self.m_RID.is_empty() {
            EState::eStart
        } else if self.m_Pending {
            EState::eWait
        } else {
            EState::eDone
        }
    }

    /// Set the m_Errs and m_Warn values from the reply
    fn x_search_errors(&mut self, reply: &CBlast4_reply) {
        for i in reply.errors.iter().flatten() {
            let mut msg = string::new();
            if let Some(m) = i.message.as_ref().filter(|m| !m.is_empty()) {
                msg = STR!(": ", m);
            }
            match i.code {
                eBlast4_error_code_conversion_warning => {
                    if NStr::matches_mask(&msg, b"*core_nt*", true) {
                        self.m_Warn.push(msg[2..].to_vec()); // skip previously added ': '
                    } else {
                        self.m_Warn.push(STR!("conversion_warning", msg));
                    }
                }
                eBlast4_error_code_internal_error => self.m_Errs.push(STR!("internal_error", msg)),
                eBlast4_error_code_not_implemented => self.m_Errs.push(STR!("not_implemented", msg)),
                eBlast4_error_code_not_allowed => self.m_Errs.push(STR!("not_allowed", msg)),
                eBlast4_error_code_bad_request => self.m_Errs.push(STR!("bad_request", msg)),
                eBlast4_error_code_bad_request_id => self.m_Errs.push(STR!("Invalid/unknown RID (bad_request_id)", msg)),
                _ => {}
            }
        }
    }

    /// Throws an exception if there is something missing for the search
    fn x_check_config(&self) -> Result<(), CException> {
        // If not configured, throw an exception - the associated string will contain a list of the missing pieces.
        if self.m_NeedConfig != eNoConfig {
            let mut cfg = "Configuration required:".to_string();
            for (need, name) in [(eProgram, " <program>"), (eService, " <service>"), (eQueries, " <queries>"), (eSubject, " <subject>")] {
                if self.m_NeedConfig & need != 0 {
                    cfg += name;
                }
            }
            NCBI_THROW!(CRemoteBlastException, eIncompleteConfig, cfg);
        }
        Ok(())
    }

    /// Send a request and get its reply
    fn x_send_request(&self, body: CBlast4_request_body) -> Result<CBlast4_reply, CException> {
        self.x_check_config()?;
        let request = CBlast4_request { ident: (!self.m_ClientId.is_empty()).then(|| self.m_ClientId.clone()), body, ..Default::default() };
        x_ask(&request)
    }

    fn x_get_search_results(&self) -> Result<CBlast4_reply, CException> {
        self.x_send_request(CBlast4_request_body::e_Get_search_results(CBlast4_get_search_results_request { request_id: self.m_RID.clone(), ..Default::default() }))
    }

    fn x_get_search_stats_only(&self) -> Result<CBlast4_reply, CException> {
        // ask for the statistics only
        let gsrr = CBlast4_get_search_results_request { request_id: self.m_RID.clone(), result_types: Some(eBlast4_result_types_search_stats) };
        self.x_send_request(CBlast4_request_body::e_Get_search_results(gsrr))
    }

    /// `SubmitSync(seconds)`: submits the search (if necessary) and waits for the results. Returns whether the search was
    /// successful (completed).
    pub fn submit_sync(&mut self, seconds: i32) -> Result<bool, CException> {
        let mut immed = EImmediacy::ePollAsync;
        match self.x_get_state() {
            EState::eStart => {
                self.x_submit_search()?;
                if self.m_Errs.is_empty() {
                    immed = EImmediacy::ePollImmed;
                    self.x_poll_until_done(immed, seconds)?;
                }
            }
            EState::eWait => self.x_poll_until_done(immed, seconds)?,
            _ => {}
        }
        Ok(self.x_get_state() == EState::eDone)
    }

    /// This submits the search if necessary, and returns immediately. Returns whether there were no errors.
    pub fn submit(&mut self) -> Result<bool, CException> {
        if self.x_get_state() == EState::eStart {
            self.x_submit_search()?;
        }
        Ok(self.m_Errs.is_empty())
    }

    /// Represents the status of a request.
    pub fn check_status(&mut self) -> Result<ESearchStatus, CException> {
        let done = self.check_done()?;
        let errors = self.get_errors();
        Ok(match (done, errors.is_empty()) {
            (true, true) => ESearchStatus::eStatus_Done,
            (false, true) => ESearchStatus::eStatus_Pending,
            (true, false) => ESearchStatus::eStatus_Failed,
            (false, false) => ESearchStatus::eStatus_Unknown,
        })
    }

    fn x_is_unknown_rid(&self) -> bool {
        s_contains(&self.get_errors(), "bad_request_id")
    }

    /// Check whether the search has completed.
    pub fn check_done(&mut self) -> Result<bool, CException> {
        match self.x_get_state() {
            EState::eFailed | EState::eDone => {}
            EState::eStart => {
                self.submit()?;
            }
            EState::eWait => self.x_check_results_any()?,
        }
        let state = self.x_get_state();
        Ok(state == EState::eDone || (state == EState::eFailed && !self.x_is_unknown_rid()))
    }

    /// Prepare the search for submission
    fn x_get_blast4_search_request_body(&mut self) -> Result<CBlast4_request_body, CException> {
        // x_SetAlgoOpts
        let user_ipv6_address = get_env(b"HTTP_X_FORWARDED_FOR_IPV6");
        let algo_opts = {
            let cboh = deref(self.m_CBOH.as_ref())?;
            let mut algo_opts = deref(cboh.set_options().get_blast4_algo_opts())?;
            if !user_ipv6_address.is_empty() {
                algo_opts.push(CBlast4_parameter { name: b"HTTP_X_FORWARDED_FOR_IPV6".to_vec(), value: CBlast4_value::e_String(user_ipv6_address) });
            }
            algo_opts.clone()
        };
        self.x_qsr().algorithm_options = Some(algo_opts);
        self.x_query_masking_locations_to_network()?;
        Ok(CBlast4_request_body::e_Queue_search(self.x_qsr().clone()))
    }

    /// Sends the masks of the queries as program options
    fn x_query_masking_locations_to_network(&mut self) -> Result<(), CException> {
        if self.m_QueryMaskingLocations.is_empty() {
            return Ok(());
        }
        (self.m_Program, self.m_Service) = deref(self.m_CBOH.as_ref())?.get_options().get_remote_program_and_service_blast3();
        let program = network_program2_blast_program_type(&self.m_Program, &self.m_Service);
        for itr in convert_to_remote_masks(&self.m_QueryMaskingLocations, program)? {
            self.x_set_one_param(eBlastOpt_LCaseMask, CBlast4_value::e_Query_mask(itr));
        }
        Ok(())
    }

    fn x_submit_search(&mut self) -> Result<(), CException> {
        if self.m_QSR.is_none() {
            // With a null request the original ends in x_SendRequest
            self.m_Errs.push("No request exists and no RID was specified.".into());
            return deref(None);
        }
        let body = self.x_get_blast4_search_request_body()?;
        let reply = match self.x_send_request(body) {
            Err(e) if e.is_a("CEofException") => {
                self.m_Errs.push("No response from server, cannot complete request.".into());
                return Ok(());
            }
            r => r?,
        };
        match &reply.body {
            CBlast4_reply_body::e_Queue_search(r) => {
                if let Some(rid) = &r.request_id {
                    self.m_RID = rid.clone();
                }
            }
            CBlast4_reply_body::e_not_set => {}
            other => NCBI_THROW!(CInvalidChoiceSelection, eFail, STR!("CBlast4_reply_body::GetQueue_search(): Invalid choice selection: NCBI-Blast4::Blast4-reply-body.", other.which().selection_name())),
        }
        self.x_search_errors(&reply);
        if self.m_Errs.is_empty() {
            self.m_Pending = true;
        }
        Ok(())
    }

    /// Asks the server until there is an answer, or there were too many errors of the connection.
    fn x_ask_for_results(&mut self, ask: fn(&Self) -> Result<CBlast4_reply, CException>) -> Result<Option<CBlast4_reply>, CException> {
        loop {
            match ask(self) {
                Ok(r) => {
                    self.m_Pending = s_search_pending(&r);
                    return Ok(Some(r));
                }
                Err(e) if e.is_a("CEofException") => {
                    self.m_ErrIgn -= 1;
                    if self.m_ErrIgn == 0 {
                        self.m_Errs.push("No response from server, cannot complete request.".into());
                        return Ok(None);
                    }
                    std::thread::sleep(Duration::from_secs(10));
                }
                Err(e) => return Err(e),
            }
        }
    }

    fn x_check_results_any(&mut self) -> Result<(), CException> {
        if self.m_use_disk_cache { self.x_check_results_dc() } else { self.x_check_results() }
    }

    /// Try to get the search result.
    fn x_check_results(&mut self) -> Result<(), CException> {
        if !self.m_Errs.is_empty() {
            self.m_Pending = false;
        }
        if !self.m_Pending {
            return Ok(());
        }
        let Some(r) = self.x_ask_for_results(Self::x_get_search_results)? else {
            return Ok(());
        };
        if !self.m_Pending {
            self.x_search_errors(&r);
            if !self.m_Errs.is_empty() {
                return Ok(());
            }
            if let CBlast4_reply_body::e_Get_search_results(_) = r.body {
                self.m_Reply = Some(r);
            } else {
                self.m_Errs.push("Results were not a get-search-results reply".into());
            }
        }
        Ok(())
    }

    /// Try to get the search result, with the big part of it saved to disk
    fn x_check_results_dc(&mut self) -> Result<(), CException> {
        log_post(eDiag_Info, b"CRemoteBlast::x_CheckResultsDC");
        if !self.m_Errs.is_empty() {
            self.m_Pending = false;
        }
        if !self.m_Pending {
            return Ok(());
        }
        let Some(r) = self.x_ask_for_results(Self::x_get_search_stats_only)? else {
            return Ok(());
        };
        if !self.m_Pending {
            self.x_search_errors(&r);
            if !self.m_Errs.is_empty() {
                return Ok(());
            }
            match r.body {
                CBlast4_reply_body::e_not_set => {
                    self.m_Errs.push("Results were not a get-search-results reply 2".into());
                    return Ok(());
                }
                CBlast4_reply_body::e_Get_search_results(_) => {}
                _ => {
                    self.m_Errs.push("Results were not a get-search-results reply".into());
                    return Ok(());
                }
            }
            let r = self.x_get_search_results_http()?;
            if !matches!(r.body, CBlast4_reply_body::e_not_set | CBlast4_reply_body::e_Get_search_results(_)) {
                self.m_Errs.push("Results were not a get-search-results reply 4".into());
                return Ok(());
            }
            self.m_Pending = s_search_pending(&r);
            self.m_Reply = Some(r);
        }
        Ok(())
    }

    /// Gets the results by way of a temporary file
    fn x_get_search_results_http(&mut self) -> Result<CBlast4_reply, CException> {
        let mut service_name = get_env(b"BLAST4_CONN_SERVICE_NAME");
        if service_name.is_empty() {
            service_name = b"blast4".to_vec();
        }
        let body = CBlast4_request_body::e_Get_search_results(CBlast4_get_search_results_request { request_id: self.m_RID.clone(), ..Default::default() });
        let mut out = CObjectOStreamAsnBinary::new(eFNP_Default);
        out.write(&CBlast4_request { body, ..Default::default() })?;

        // Safety: there are no pointers to data of ours
        let mut ios = unsafe { CConn_IOStream::new_service(&cstring(&service_name), fSERV_HttpPost, null(), &SSERVICE_Extra::default(), kDefaultTimeout)? };
        ios.write(&out.into_bytes());
        ios.flush();

        let mut tmp_stream = s_create_tmp_file();
        let mut incoming_buffer = [0; 8192];
        loop {
            let n_read = ios.read(&mut incoming_buffer);
            if let Err(err) = tmp_stream.as_mut().map_or_else(|e| Err(std::io::Error::from(e.kind())), |f| f.write_all(&incoming_buffer[..n_read])) {
                log_post(eDiag_Error, &STR!("CRemoteBlast::x_GetSearchResultsHTTP CAN'T WRITE CACHED DATA: ", err.to_string()));
                // disable cache and re-read
                log_post(eDiag_Info, b"CRemoteBlast::x_GetSearchResultsHTTP: DISABLE CACHE, RE-READ");
                self.m_use_disk_cache = false;
                return self.x_get_search_results();
            }
            if !ios.good() {
                break;
            }
        }
        let read = |f: &mut std::fs::File| -> std::io::Result<Vec<u8>> {
            let mut data = Vec::new();
            f.seek(std::io::SeekFrom::Start(0))?;
            f.read_to_end(&mut data)?;
            Ok(data)
        };
        let reply = tmp_stream.ok().and_then(|mut f| read(&mut f).ok()).and_then(|data| CObjectIStreamAsnBinary::new(&data, eFNP_Default).read().ok());
        match reply {
            Some(one_reply) => Ok(one_reply),
            None => {
                log_post(eDiag_Info, b"CRemoteBlast::x_GetSearchResultsHTTP: DISABLE CACHE, CAN'T READ CACHED FILE, RE-READ");
                self.m_use_disk_cache = false;
                self.x_get_search_results()
            }
        }
    }

    /// Poll until results are found, error occurs, or timeout expires.
    fn x_poll_until_done(&mut self, immed: EImmediacy, timeout: i32) -> Result<(), CException> {
        // Configuration - internal for now
        let start_sec = 10.0f64;
        let increment = 1.30;
        let max_sleep = 300.0;
        let max_time = timeout as f64;

        // End config
        let mut sleep_next = start_sec;
        let mut sleep_totl = 0.0;

        if immed == EImmediacy::ePollAsync {
            self.x_check_results_any()?;
        }
        while self.m_Pending && sleep_totl < max_time {
            let max_left = max_time - sleep_totl;
            // Don't oversleep
            if sleep_next > max_left {
                sleep_next = max_left;
                // But never sleep less than 2
                if sleep_next < 2.0 {
                    sleep_next = 2.0;
                }
            }
            std::thread::sleep(Duration::from_secs(sleep_next as u64));
            sleep_totl += sleep_next;

            if sleep_next < max_sleep {
                sleep_next *= increment;
                if sleep_next > max_sleep {
                    sleep_next = max_sleep;
                }
            }
            self.x_check_results_any()?;
        }
        Ok(())
    }

    /// Get any errors, a line for each.
    pub fn get_errors(&self) -> string {
        NStr::join(&self.m_Errs, b"\n")
    }

    /// `x_DefaultTimeout`: 3.5 hours
    const kDefaultTimeout: i32 = (3600.0 * 3.5) as i32;

    /// Get the get-search-results reply, if there is one. Submits the search and waits for it if necessary.
    fn x_get_gsrr(&mut self) -> Result<Option<&CBlast4_get_search_results_reply>, CException> {
        if self.m_ReadFile {
            return Ok(self.m_Archive.as_ref().map(|a| &a.results));
        }
        if self.submit_sync(Self::kDefaultTimeout)?
            && let Some(CBlast4_reply { body: CBlast4_reply_body::e_Get_search_results(results), .. }) = &self.m_Reply
        {
            return Ok(Some(results));
        }
        Ok(None)
    }

    /// Get the seqalign set from the results.
    pub fn get_alignments(&mut self) -> Result<Option<&CSeq_align_set>, CException> {
        Ok(self.x_get_gsrr()?.and_then(|r| r.alignments.as_ref()))
    }

    /// Get the seqalign vector from the results: one element for each query
    pub fn get_seq_align_sets(&mut self) -> Result<TSeqAlignVector, CException> {
        const query_index: i32 = 0;
        let mut rv = TSeqAlignVector::new();
        let mut cur_set: Option<CSeq_align_set> = None;
        let mut current_id: Option<&CSeq_id> = None;

        // First build a vector only for queries with results.
        let mut temp: Vec<CSeq_align_set> = Vec::new();
        if let Some(al) = self.get_alignments()? {
            for it in al.iter() {
                // index 0 = query, index 1 = subject
                let this_id = it.get_seq_id(query_index)?;
                if current_id.is_none_or(|id| e_YES != this_id.compare(id)) {
                    temp.extend(cur_set.take());
                    current_id = Some(this_id);
                }
                cur_set.get_or_insert_with(CSeq_align_set::default).push(it.clone());
            }
        }
        temp.extend(cur_set);

        // Now fill in the vector for all queries, including those without results
        let mut query_ids = TQueryIdVector::new();
        self.x_extract_query_ids(&mut query_ids)?;

        let mut temp = temp.into_iter().peekable();
        for it in &query_ids {
            let set = match temp.peek() {
                Some(sal) if e_YES == deref(it.as_ref())?.compare(deref(sal.first())?.get_seq_id(query_index)?) => temp.next(),
                _ => None,
            };
            rv.push(Some(Arc::new(set.unwrap_or_default())));
        }
        Ok(rv)
    }

    /// Get the results of a PHI-Align request, if PHI pattern was set.
    pub fn get_phi_alignments(&mut self) -> Result<Option<&CBlast4_phi_alignments>, CException> {
        Ok(self.x_get_gsrr()?.and_then(|r| r.phi_alignments.as_ref()))
    }

    /// Obtains the masked locations for the queries
    pub fn get_masks(&mut self) -> Result<TSeqLocInfoVector, CException> {
        let mut retval = TSeqLocInfoVector::default();
        retval.resize_with(deref(self.get_queries()?)?.get_num_queries(), Default::default);

        let (program, service) = (self.m_Program.clone(), self.m_Service.clone());
        let network_masks = self.x_get_masks()?;
        if network_masks.is_empty() {
            return Ok(retval);
        }

        let program = network_program2_blast_program_type(&program, &service);

        let mut previous_seqid: Option<&CSeq_id> = None;
        let mut query_index = 0;
        for masks_for_frame in network_masks {
            let masks = deref(masks_for_frame.locations.first())?;
            let current_seqid = deref(masks.get_id())?;
            let previous = *previous_seqid.get_or_insert(current_seqid);

            // determine which query are we setting the masks for...
            if e_YES != current_seqid.compare(previous) {
                query_index += 1;
                previous_seqid = Some(current_seqid);
            }
            // The original writes past the end of the vector.
            let mqr = deref(retval.get_mut(query_index))?;

            // all the masks for a given query and frame are in a single CSeq_loc
            debug_assert!(masks_for_frame.locations.len() == 1);
            let CSeq_loc::e_Packed_int(packed_int) = masks else {
                NCBI_THROW!(CInvalidChoiceSelection, eFail, STR!("CSeq_loc::GetPacked_int(): Invalid choice selection: NCBI-Seqloc::Seq-loc.", masks.which().selection_name()))
            };
            let frame = masks_for_frame.frame;
            for mask in packed_int.iter() {
                let si = CSeq_interval { id: mask.id.clone(), from: mask.from, to: mask.to, ..Default::default() };
                mqr.push(CSeqLocInfo::new(si, network_frame2_frame_number(frame, program))?);
            }
        }
        Ok(retval)
    }

    fn x_get_masks(&mut self) -> Result<&[CBlast4_mask], CException> {
        Ok(self.x_get_gsrr()?.and_then(|r| r.masks.as_deref()).unwrap_or_default())
    }

    /// Get Karlin/Altschul parameter blocks produced by the search.
    pub fn get_kablocks(&mut self) -> Result<TKarlinAltschulBlocks, CException> {
        Ok(self.x_get_gsrr()?.and_then(|r| r.ka_blocks.clone()).unwrap_or_default())
    }

    /// Get Search statistics strings
    pub fn get_search_stats(&mut self) -> Result<Vec<string>, CException> {
        Ok(self.x_get_gsrr()?.and_then(|r| r.search_stats.clone()).unwrap_or_default())
    }

    /// Get the PSSM produced by the search.
    pub fn get_pssm(&mut self) -> Result<Option<&CPssmWithParameters>, CException> {
        Ok(self.x_get_gsrr()?.and_then(|r| r.pssm.as_ref()))
    }

    /// Get any errors as a vector of strings.
    pub fn get_error_vector(&self) -> &[string] {
        &self.m_Errs
    }

    /// Get any warnings as a vector of strings.
    pub fn get_warning_vector(&self) -> &[string] {
        &self.m_Warn
    }

    /// Get the request id
    pub fn get_rid(&self) -> &string {
        &self.m_RID
    }

    fn x_set_database(&mut self, x: &string) {
        let is = |a: &[u8], b: &[u8]| a == b;
        let rtype = if is(&self.m_Program, b"blastp") || is(&self.m_Program, b"blastx") || (is(&self.m_Program, b"tblastn") && is(&self.m_Service, b"rpsblast")) {
            eBlast4_residue_type_protein
        } else {
            eBlast4_residue_type_nucleotide
        };
        self.m_Dbs = Some(CBlast4_database { name: x.clone(), type_: rtype });
        self.m_SubjectSequences.clear();
    }

    fn x_has_retrieved_subjects(&self) -> bool {
        !self.m_SubjectSeqLocs.is_empty() || !self.m_SubjectSequences.is_empty()
    }

    /// Get the request information from the server, or from the archive file.
    fn x_get_request_info(&mut self) -> Result<(), CException> {
        if self.m_ReadFile { self.x_get_request_info_from_file() } else { self.x_get_request_info_from_rid() }
    }

    fn x_get_request_info_from_rid(&mut self) -> Result<(), CException> {
        // Any problems getting the request info should be reported
        if self.m_RID.is_empty() {
            NCBI_THROW!(CRemoteBlastException, eServiceNotAvailable, kNoRIDSpecified);
        }
        self.x_poll_until_done(EImmediacy::ePollAsync, Self::kDefaultTimeout)?;
        if self.x_get_state() != EState::eDone {
            NCBI_THROW!(CRemoteBlastException, eServiceNotAvailable, "Polling terminated, but search is in incomplete state.");
        }

        // Build the request
        let request = CBlast4_request {
            ident: (!self.m_ClientId.is_empty()).then(|| self.m_ClientId.clone()),
            body: CBlast4_request_body::e_Get_request_info(CBlast4_get_request_info_request { request_id: self.m_RID.clone() }),
            ..Default::default()
        };
        if let CBlast4_reply_body::e_Get_request_info(grir) = x_ask(&request)?.body {
            if grir.database.name != b"n/a" {
                self.m_Dbs = Some(grir.database);
            } else {
                self.x_get_subjects()?;
            }
            self.m_Program = grir.program;
            self.m_Service = grir.service;
            self.m_CreatedBy = grir.created_by;
            self.m_Queries = Some(grir.queries);
            self.m_AlgoOpts = Some(grir.algorithm_options);
            self.m_ProgramOpts = Some(grir.program_options);
            if grir.format_options.is_some() {
                self.m_FormatOpts = grir.format_options;
            }
            return Ok(());
        }
        NCBI_THROW!(CRemoteBlastException, eServiceNotAvailable, "Could not get information from search.")
    }

    /// Get the subject sequences of a search without a database
    fn x_get_subjects(&mut self) -> Result<(), CException> {
        if !self.m_SubjectSequences.is_empty() && !self.m_SubjectSeqLocs.is_empty() {
            return Ok(()); // already got data
        }
        let body = s_build_search_info_request(&self.m_RID, kBlast4SearchInfoReqName_Search, kBlast4SearchInfoReqValue_Subjects);
        let reply = x_ask(&CBlast4_request { body, ..Default::default() })?;
        if let CBlast4_reply_body::e_Get_search_info(info_reply) = &reply.body
            && info_reply.request_id == self.m_RID
            && let Some(params) = &info_reply.info
        {
            let reply_name = blast4_search_info_build_reply_name(kBlast4SearchInfoReqName_Search.as_bytes(), kBlast4SearchInfoReqValue_Subjects.as_bytes());
            match params.get_param_by_name(&reply_name).map(|p| &p.value) {
                Some(CBlast4_value::e_Seq_loc_list(list)) => self.m_SubjectSeqLocs = list.clone(),
                Some(CBlast4_value::e_Bioseq_list(list)) => self.x_set_subject_sequences(list.clone()),
                _ => NCBI_THROW!(CRemoteBlastException, eIncompleteConfig, "Obtained database name for remote bl2seq search"),
            }
        }
        Ok(())
    }

    fn x_get_string_from_search_info_reply(&self, reply: &CBlast4_reply, name: &str, value: &str) -> string {
        if let CBlast4_reply_body::e_Get_search_info(info_reply) = &reply.body
            && info_reply.request_id == self.m_RID
            && let Some(params) = &info_reply.info
            && let Some(CBlast4_parameter { value: CBlast4_value::e_String(s), .. }) = params.get_param_by_name(&blast4_search_info_build_reply_name(name.as_bytes(), value.as_bytes()))
        {
            return s.clone();
        }
        string::new()
    }

    fn x_get_psi_iterations_from_server(&self) -> Result<u32, CException> {
        let (name, value) = (kBlast4SearchInfoReqName_Search, kBlast4SearchInfoReqValue_PsiIterationNum);
        let reply = self.x_send_request(s_build_search_info_request(&self.m_RID, name, value))?;
        let num = self.x_get_string_from_search_info_reply(&reply, name, value);
        // ignore errors and leave as unset
        Ok(NStr::string_to_uint(&num, 0, 10).unwrap_or(0))
    }

    /// Loads next chunk of archive from file.
    pub fn load_from_archive(&mut self) -> Result<bool, CException> {
        let stream = deref(self.m_ObjectStream.as_mut())?;
        if stream.end_of_data() {
            return Ok(false);
        }
        let archive = stream.read()?;

        for itr in archive.messages.iter().flatten() {
            if let Some(msg) = &itr.message {
                match itr.code {
                    0..=5 => log_post(itr.code as EDiagSev, msg),
                    _ => log_post(eDiag_Error, &STR!("Unknown Error Code: ", msg)),
                }
            }
        }
        self.m_Archive = Some(archive);
        if !self.is_err_msg_archive() {
            self.x_get_request_info_from_file()?;
        }
        Ok(true)
    }

    /// Get the request information from an archive file
    fn x_get_request_info_from_file(&mut self) -> Result<(), CException> {
        let Some(archive) = &self.m_Archive else {
            NCBI_THROW!(CRemoteBlastException, eServiceNotAvailable, kNoArchiveFile);
        };
        let strategy = CImportStrategy::new(archive.request.clone(), false)?;
        self.m_Program = strategy.get_program().clone();
        self.m_Service = strategy.get_service().clone();
        self.m_CreatedBy = strategy.get_created_by();
        self.m_Queries = Some(strategy.get_queries().clone());
        self.m_AlgoOpts = strategy.get_algo_options().cloned();
        self.m_ProgramOpts = strategy.get_program_options().cloned();

        match strategy.get_subject() {
            CBlast4_subject::e_Database(db) => self.x_set_database(db),
            CBlast4_subject::e_Sequences(sequences) => self.m_SubjectSequences = sequences.clone(),
            _ => self.m_SubjectSequences = vec![],
        }

        if self.m_Service == b"psi" {
            self.m_FormatOpts = strategy.get_web_format_options().cloned();
        }
        // Ignore return value, want side effect of setting fields.
        self.get_search_options()?;
        Ok(())
    }

    /// Get the database used by the search. An alternate to this is the get_subject_sequences method which may be used
    /// if a bl2seq search was specified.
    pub fn get_databases(&mut self) -> Result<Option<&CBlast4_database>, CException> {
        if self.m_Dbs.is_none() {
            self.x_get_request_info()?;
        }
        Ok(self.m_Dbs.as_ref())
    }

    /// Is this a search of a database (rather than of subject sequences)?
    pub fn is_db_search(&mut self) -> Result<bool, CException> {
        if self.m_Dbs.is_none() && self.m_SubjectSequences.is_empty() && self.m_SubjectSeqLocs.is_empty() {
            self.x_get_request_info()?;
        }
        Ok(self.m_Dbs.is_some())
    }

    /// Get the subject sequences used by the search
    pub fn get_subject_sequences(&mut self) -> Result<&[CBioseq], CException> {
        if !self.x_has_retrieved_subjects() {
            self.x_get_request_info()?;
        }
        Ok(&self.m_SubjectSequences)
    }

    /// Get the subject sequences used by the search, as locations
    pub fn get_subject_seq_locs(&mut self) -> Result<&[CSeq_loc], CException> {
        if !self.x_has_retrieved_subjects() {
            self.x_get_request_info()?;
        }
        Ok(&self.m_SubjectSeqLocs)
    }

    /// Get the program used for this search.
    pub fn get_program(&mut self) -> Result<string, CException> {
        if self.m_Program.is_empty() {
            self.x_get_request_info()?;
        }
        Ok(self.m_Program.clone())
    }

    /// Get the service used for this search.
    pub fn get_service(&mut self) -> Result<string, CException> {
        if self.m_Service.is_empty() {
            self.x_get_request_info()?;
        }
        Ok(self.m_Service.clone())
    }

    /// Get the created-by string associated with this search.
    pub fn get_created_by(&mut self) -> Result<string, CException> {
        if self.m_CreatedBy.is_empty() {
            self.x_get_request_info()?;
        }
        Ok(self.m_CreatedBy.clone())
    }

    /// Get the queries used for this search.
    pub fn get_queries(&mut self) -> Result<Option<&CBlast4_queries>, CException> {
        if self.m_Queries.is_none() {
            self.x_get_request_info()?;
        }
        Ok(self.m_Queries.as_ref())
    }

    /// Get the search options used for this search. They are made for the first archive only.
    pub fn get_search_options(&mut self) -> Result<Arc<CBlastOptionsHandle>, CException> {
        if let Some(cboh) = &self.m_CBOH {
            return Ok(cboh.clone());
        }
        let program_s = self.get_program()?;
        let service_s = self.get_service()?;

        let mut bob = CBlastOptionsBuilder::new(&program_s, &service_s, EAPILocality::eRemote, false);

        let (cboh, task) = bob.get_search_options(self.m_AlgoOpts.as_ref(), self.m_ProgramOpts.as_ref(), self.m_FormatOpts.as_ref())?;
        self.m_CBOH = Some(cboh.clone());
        self.m_Task = task;

        if bob.have_entrez_query() {
            self.m_EntrezQuery = bob.get_entrez_query();
        }
        if bob.have_first_db_seq() {
            self.m_FirstDbSeq = s_char_string(bob.get_first_db_seq());
        }
        if bob.have_final_db_seq() {
            self.m_FinalDbSeq = s_char_string(bob.get_final_db_seq());
        }
        if bob.have_gi_list() {
            self.m_GiList = bob.get_gi_list();
        }
        if bob.have_taxid_list() {
            self.m_TaxidList = bob.get_taxid_list().into_iter().collect();
        }
        if bob.have_negative_taxid_list() {
            self.m_NegativeTaxidList = bob.get_negative_taxid_list().into_iter().collect();
        }
        if bob.has_db_filtering_algorithm_id() && bob.get_db_filtering_algorithm_id() != -1 {
            self.m_DbFilteringAlgorithmId = bob.get_db_filtering_algorithm_id();
        }
        if bob.has_db_filtering_algorithm_key() && !bob.get_db_filtering_algorithm_key().is_empty() {
            self.m_DbFilteringAlgorithmKey = bob.get_db_filtering_algorithm_key();
        }
        if bob.have_negative_gi_list() {
            self.m_NegativeGiList = bob.get_negative_gi_list();
        }
        Ok(cboh)
    }

    /// Extract the query IDs from the CBlast4_queries for a given search
    fn x_extract_query_ids(&mut self, query_ids: &mut TQueryIdVector) -> Result<(), CException> {
        query_ids.clear();
        match deref(self.get_queries()?)? {
            CBlast4_queries::e_Pssm(pssm) => match &pssm.pssm.query {
                Some(CSeq_entry::e_Seq(seq)) => query_ids.push(find_best_choice(&seq.id, CSeq_id::best_rank_score).cloned()),
                Some(CSeq_entry::e_Set(set)) => s_extract_query_ids_from_bioseq_set(set, query_ids),
                _ => {}
            },
            CBlast4_queries::e_Seq_loc_list(list) => query_ids.extend(list.iter().map(|i| i.get_id().cloned())),
            CBlast4_queries::e_Bioseq_set(set) => s_extract_query_ids_from_bioseq_set(set, query_ids),
            CBlast4_queries::e_not_set => debug_assert!(false),
        }
        Ok(())
    }

    /// Submit the search (if necessary) and return the results.
    pub fn get_result_set(&mut self) -> Result<CSearchResultSet, CException> {
        if !self.m_ReadFile {
            self.submit_sync(Self::kDefaultTimeout)?;
        }
        let mut alignments = self.get_seq_align_sets()?;
        let mut search_messages = TSearchMessages(vec![]);

        // Collect the errors and warnings
        {
            let message = |severity, msg: &string| Arc::new(CSearchMessage::new(severity, kBlastMessageNoContext, msg.clone()));
            let warnings = self.get_warning_vector().iter().map(|w| message(eBlastSevWarning, w));
            let errors = self.get_error_vector().iter().map(|e| message(eBlastSevError, e));
            let mut query_messages = TQueryMessages::default();
            query_messages.extend(warnings.chain(errors));

            // Since there is no way to report per-query messages, all warnings and errors are applied to all queries
            search_messages.0.resize(alignments.len().max(1), query_messages);
        }

        let mut query_ids = TQueryIdVector::new();
        self.x_extract_query_ids(&mut query_ids)?;
        if alignments.is_empty() {
            // this is required by the CSearchResultSet ctor
            alignments.resize(1, None);
            if let Err(e) = self.x_extract_query_ids(&mut query_ids) {
                if e.is_a("CRemoteBlastException") && e.get_msg() == kNoRIDSpecified.as_bytes() {
                    return CSearchResultSet::from_aligns(alignments, search_messages, eDatabaseSearch);
                }
                return Err(e);
            }
        }

        // Build the ancillary data
        let ancill_vector;
        {
            const kTarget: &str = "Effective search space used: ";
            const kLength_Adj: &str = "Length adjustment: ";
            let mut search_stats = self.get_search_stats()?;
            let mut effective_search_space = 0;
            let mut length_adjustment = 0;
            for itr in &mut search_stats {
                if s_contains(itr, kTarget) {
                    *itr = NStr::replace(itr, kTarget.as_bytes(), b"");
                    effective_search_space = NStr::string_to_int8(itr, 0, 10).unwrap_or(0);
                }
                if s_contains(itr, kLength_Adj) {
                    *itr = NStr::replace(itr, kLength_Adj.as_bytes(), b"");
                    length_adjustment = NStr::string_to_int8(itr, 0, 10).unwrap_or(0);
                }
            }

            if self.m_Service == b"rpsblast" || self.m_Service == b"rpstblastn" {
                const kTmp: &str = "Matrix: ";
                for itr in &mut search_stats {
                    if s_contains(itr, kTmp) {
                        *itr = NStr::replace(itr, kTmp.as_bytes(), b"");
                        let name = CString::new(itr.split(|&c| c == 0).next().unwrap_or_default()).unwrap_or_default();
                        deref(self.m_CBOH.as_ref())?.set_options().set_matrix_name(Some(&name))?;
                        break;
                    }
                }
            }

            let (mut found_gapped, mut found_ungapped) = (false, false);
            let (mut lambdas, mut Ks, mut Hs) = ((0.0, 0.0), (0.0, 0.0), (0.0, 0.0));
            for itr in &self.get_kablocks()? {
                if itr.gapped {
                    lambdas.1 = itr.lambda;
                    Ks.1 = itr.k;
                    Hs.1 = itr.h;
                    found_gapped = true;
                } else {
                    lambdas.0 = itr.lambda;
                    Ks.0 = itr.k;
                    Hs.0 = itr.h;
                    found_ungapped = true;
                }
                if found_gapped && found_ungapped {
                    break;
                }
            }

            let mut ancillary_data = CBlastAncillaryData::new(lambdas, Ks, Hs, effective_search_space, self.m_Task == b"psiblast");
            ancillary_data.set_length_adjustment(length_adjustment as i32);
            ancill_vector = vec![Some(Arc::new(ancillary_data)); alignments.len()];
        }

        let masks = self.get_masks()?;
        let retval = unsafe { CSearchResultSet::new(query_ids, alignments, search_messages, ancill_vector, Some(&masks), eDatabaseSearch, core::ptr::null())? };
        retval.set_rid(self.get_rid());
        Ok(retval)
    }

    /// Get the database filtering algorithm, or -1
    pub fn get_db_filtering_algorithm_id(&self) -> i32 {
        self.m_DbFilteringAlgorithmId
    }

    /// Get the database filtering key, or an empty string
    pub fn get_db_filtering_algorithm_key(&self) -> &string {
        &self.m_DbFilteringAlgorithmKey
    }

    /// Get the task used in the search (as set by the remote service)
    pub fn get_task(&self) -> &string {
        &self.m_Task
    }

    /// Get the PSI-BLAST iteration number, if any
    pub fn get_psi_number_of_iterations(&self) -> Result<u32, CException> {
        match &self.m_FormatOpts {
            Some(o) => match o.get_param_by_name(CBlast4Field::get_name_opt(eBlastOpt_Web_StepNumber)) {
                Some(param) => Ok(*param.value.get_integer()? as u32),
                None => Ok(0),
            },
            None if !self.m_RID.is_empty() => self.x_get_psi_iterations_from_server(),
            None => Ok(0),
        }
    }

    /// Returns true if the archive only has the messages of a search that failed
    pub fn is_err_msg_archive(&self) -> bool {
        matches!(&self.m_Archive, Some(a) if matches!(&a.request.body, CBlast4_request_body::e_Get_request_info(info) if info.request_id == b"Error"))
    }

    pub fn get_taxid_list(&self) -> &BTreeSet<TTaxId> {
        &self.m_TaxidList
    }

    pub fn get_negative_taxid_list(&self) -> &BTreeSet<TTaxId> {
        &self.m_NegativeTaxidList
    }
}

/// Whether the reply says that the search is still running
fn s_search_pending(reply: &CBlast4_reply) -> bool {
    reply.errors.iter().flatten().any(|i| i.code == eBlast4_error_code_search_pending)
}

fn x_ask(request: &CBlast4_request) -> Result<CBlast4_reply, CException> {
    match CBlast4Client::default().ask(request) {
        Err(e) if e.is_a("CEofException") => NCBI_THROW!(CRemoteBlastException, eServiceNotAvailable, "No response from server, cannot complete request."),
        r => r,
    }
}

/// Build a request for some information about a search
fn s_build_search_info_request(rid: &string, name: &str, value: &str) -> CBlast4_request_body {
    let info = CBlast4_parameters(vec![CBlast4_parameter { name: name.into(), value: CBlast4_value::e_String(value.into()) }]);
    CBlast4_request_body::e_Get_search_info(CBlast4_get_search_info_request { request_id: rid.clone(), info: Some(info) })
}

/// `CDirEntry::CreateTmpFile()`: a file that is deleted when it is closed
fn s_create_tmp_file() -> std::io::Result<std::fs::File> {
    static COUNT: AtomicU32 = AtomicU32::new(0);
    loop {
        let name = std::env::temp_dir().join(format!("blast_{}_{}", std::process::id(), COUNT.fetch_add(1, Relaxed)));
        match std::fs::OpenOptions::new().read(true).write(true).create_new(true).open(&name) {
            Ok(file) => {
                std::fs::remove_file(&name)?;
                return Ok(file);
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {}
            Err(e) => return Err(e),
        }
    }
}

/// Extract the query IDs from a CBioseq_set
fn s_extract_query_ids_from_bioseq_set(bss: &CBioseq_set, query_ids: &mut TQueryIdVector) {
    let mut seqs = Vec::new();
    flatten_bioseq_set(bss, &mut seqs);
    query_ids.extend(seqs.iter().map(|seq| find_best_choice(&seq.id, CSeq_id::best_rank_score).cloned()));
}

/// Creates a Blast4-mask which is supposed to contain all masked locations for a given query sequence and frame, all of which
/// are in the packed_int argument.
fn s_create_blast_mask(packed_int: &CPacked_seqint, program: EBlastProgramType) -> CBlast4_mask {
    let mut seqloc = CSeq_loc::e_not_set;
    for masked_region in packed_int.iter() {
        if masked_region.strand == Some(eNa_strand_minus) {
            // skip this as locations on the negative strand are not represented in the remote masking locations
            continue;
        }
        let mut seqint = masked_region.clone();
        seqint.strand = None;
        seqint.fuzz_from = None;
        seqint.fuzz_to = None;
        if let CSeq_loc::e_not_set = seqloc {
            seqloc = CSeq_loc::e_Packed_int(CPacked_seqint::default());
        }
        if let CSeq_loc::e_Packed_int(p) = &mut seqloc {
            p.0.push(seqint);
        }
    }

    // The frame can only be notset for protein queries or plus1 for nucleotide queries
    let nucleotide = unsafe { blast_query_is_nucleotide(program) != 0 || blast_query_is_translated(program) != 0 };
    let frame = if nucleotide { eBlast4_frame_type_plus1 } else { eBlast4_frame_type_notset };
    CBlast4_mask { locations: vec![seqloc], frame, ..Default::default() }
}

/// `CRemoteBlast::ConvertToRemoteMasks`. The original's warnings are never set.
pub fn convert_to_remote_masks(masking_locations: &TSeqLocInfoVector, program: EBlastProgramType) -> Result<Vec<CBlast4_mask>, CException> {
    let translated = unsafe { blast_query_is_translated(program) != 0 };
    let mut retval = Vec::new();
    for query_masks in masking_locations {
        let Some(first) = query_masks.first() else {
            continue;
        };
        let mut packed_seqint = CPacked_seqint::default();
        let mut current_frame = first.get_frame();
        for mask_locs in query_masks.iter() {
            if translated && current_frame != mask_locs.get_frame() {
                let mut network_mask = s_create_blast_mask(&packed_seqint, program);
                network_mask.frame = frame_number2_network_frame(current_frame, program);
                retval.push(network_mask);
                current_frame = mask_locs.get_frame();
                packed_seqint = CPacked_seqint::default();
            }
            let interval = mask_locs.get_interval();
            packed_seqint.add_interval(mask_locs.get_seq_id(), interval.from, interval.to, eNa_strand_unknown);
        }

        let mut network_mask = s_create_blast_mask(&packed_seqint, program);
        if translated {
            network_mask.frame = frame_number2_network_frame(current_frame, program);
        }
        retval.push(network_mask);
    }
    Ok(retval)
}

/// Extract the bioseqs from a Bioseq-set, also from the sets in it.
pub fn flatten_bioseq_set(bss: &CBioseq_set, seqs: &mut Vec<CBioseq>) {
    for entry in &bss.seq_set {
        match entry {
            CSeq_entry::e_Seq(bs) => seqs.push(bs.clone()),
            CSeq_entry::e_Set(set) => flatten_bioseq_set(set, seqs),
            CSeq_entry::e_not_set => {}
        }
    }
}

/// Converts the program and service of the BLAST4 protocol to the program type of the core.
pub fn network_program2_blast_program_type(program: &[u8], service: &[u8]) -> EBlastProgramType {
    debug_assert!(!program.is_empty());
    debug_assert!(!service.is_empty());

    let mut retval = eBlastTypeUndefined;
    if let Ok(name) = CString::new(program) {
        unsafe { blast_program2_number(name.as_ptr(), &mut retval) };
    }
    debug_assert!(retval != eBlastTypeUndefined);

    if service == b"rpsblast" {
        retval = match program {
            b"blastp" => eBlastTypeRpsBlast,
            b"tblastn" | b"blastx" => eBlastTypeRpsTblastn,
            _ => ncbi_toolkit::corelib::ncbiexpt::abort(),
        };
    }
    if service == b"psi" {
        debug_assert!(program == b"blastp");
        retval = eBlastTypePsiBlast;
    }
    retval
}

pub fn frame_number2_network_frame(frame: i32, program: EBlastProgramType) -> EBlast4_frame_type {
    unsafe {
        if blast_query_is_translated(program) != 0 {
            return match frame {
                1 => eBlast4_frame_type_plus1,
                2 => eBlast4_frame_type_plus2,
                3 => eBlast4_frame_type_plus3,
                -1 => eBlast4_frame_type_minus1,
                -2 => eBlast4_frame_type_minus2,
                -3 => eBlast4_frame_type_minus3,
                _ => ncbi_toolkit::corelib::ncbiexpt::abort(),
            };
        }
    }
    // For nucleotide queries as well
    eBlast4_frame_type_notset
}

/// The frame of a mask in the BLAST4 protocol as that of `CSeqLocInfo`
pub fn network_frame2_frame_number(frame: EBlast4_frame_type, program: EBlastProgramType) -> i32 {
    if unsafe { blast_query_is_translated(program) } != 0 {
        return match frame {
            eBlast4_frame_type_plus1 => 1,
            eBlast4_frame_type_plus2 => 2,
            eBlast4_frame_type_plus3 => 3,
            eBlast4_frame_type_minus1 => -1,
            eBlast4_frame_type_minus2 => -2,
            eBlast4_frame_type_minus3 => -3,
            _ => ncbi_toolkit::corelib::ncbiexpt::abort(),
        };
    }
    0
}

fn s_read<T: CSerialObject>(format: EFormat, data: &[u8]) -> Result<T, CException> {
    match format {
        EFormat::eBinaryASN => CObjectIStreamAsnBinary::new(data, eFNP_Default).read(),
        EFormat::eTextASN => CObjectIStreamAsn::new(data, eFNP_Default).read(),
        EFormat::eXml => {
            let mut is = CObjectIStreamXml::new(data, eFNP_Default);
            is.set_enforced_std_xml(true);
            is.read()
        }
        _ => NCBI_THROW!(CSerialException, eInvalidData, "Unrecognized input format "),
    }
}

/// Extracts a CBlast4_request (whose contents are a BLAST 4 search strategy) from a file.
/// The file may have a Blast4-request, or the Blast4-get-search-strategy-reply of NCBI's web pages.
pub fn extract_blast4_request(r#in: &mut CNcbiIstream) -> Result<CBlast4_request, CException> {
    let format = CFormatGuess::format(r#in);
    let data = r#in.read_rest();
    // First try to read a Blast4-get-search-strategy-reply...
    if let Ok(b4_ss_reply) = s_read::<CBlast4_get_search_strategy_reply>(format, &data) {
        return Ok(b4_ss_reply.0);
    }
    // Go for broke and try the Blast4-request...
    s_read(format, &data)
}
