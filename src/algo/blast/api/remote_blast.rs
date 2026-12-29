//! algo/blast/api/remote_blast: searches saved in archives, and the parts that saved searches need as well.
//!
//! Left out of `CRemoteBlast`: all that talks to NCBI's servers, which includes making a search. An object is made
//! from an archive only (`m_ReadFile` is always true).
use super::blast_exception::CBlastException;
use super::blast_options::EAPILocality;
use super::blast_options_builder::CBlastOptionsBuilder;
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_results::*;
use super::blast_types::*;
use super::search_strategy::CImportStrategy;
use crate::algo::blast::core::blast_message::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_util::blast_program2_number;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::ncbistre::CNcbiIstream;
use crate::corelib::string;
use crate::{NCBI_THROW, STR};
use crate::objects::blast::*;
use crate::objects::seq::CBioseq;
use crate::objects::seq::seqlocinfo::*;
use crate::objects::seqloc::seq_id::e_YES;
use crate::objects::seqloc::*;
use crate::objects::seqset::{CBioseq_set, CSeq_entry};
use crate::serial::objistrasn::CObjectIStreamAsn;
use crate::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use crate::serial::objistrxml::CObjectIStreamXml;
use crate::objects::scoremat::*;
use crate::objects::*;
use crate::serial::{CInvalidChoiceSelection, CSerialException, CSerialObject};
use crate::util::format_guess::{CFormatGuess, EFormat};
use std::collections::BTreeSet;
use std::ffi::CString;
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

/// The error of all that needs `CRemoteBlast`
pub fn s_not_translated<T>() -> Result<T, CException> {
    NCBI_THROW!(CBlastException, eNotSupported, "Searches by NCBI's servers are not translated")
}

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
pub struct CRemoteBlast {
    /// Options for new search.
    m_CBOH: Option<Arc<CBlastOptionsHandle>>,
    /// The archive that was read last
    m_Archive: Option<CBlast4_archive>,
    /// Stream over the archives
    m_ObjectStream: SArchiveStream,
    /// List of errors encountered.
    m_Errs: Vec<string>,
    /// List of warnings encountered.
    m_Warn: Vec<string>,
    /// Request ID of submitted or pre-existing search.
    m_RID: string,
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
        Ok(CRemoteBlast {
            m_CBOH: None,
            m_Archive: None,
            m_ObjectStream: SArchiveStream::new(fmt_type, f.read_rest()),
            m_Errs: vec![],
            m_Warn: vec![],
            m_RID: string::new(),
            m_Dbs: None,
            m_SubjectSequences: vec![],
            m_SubjectSeqLocs: vec![],
            m_Program: string::new(),
            m_Service: string::new(),
            m_CreatedBy: string::new(),
            m_Queries: None,
            m_AlgoOpts: None,
            m_ProgramOpts: None,
            m_FormatOpts: None,
            m_EntrezQuery: string::new(),
            m_FirstDbSeq: string::new(),
            m_FinalDbSeq: string::new(),
            m_GiList: vec![],
            m_NegativeGiList: vec![],
            m_DbFilteringAlgorithmId: -1,
            m_DbFilteringAlgorithmKey: string::new(),
            m_Task: string::new(),
            m_TaxidList: BTreeSet::new(),
            m_NegativeTaxidList: BTreeSet::new(),
        })
    }

    /// Get the get-search-results reply, if there is one
    fn x_get_gsrr(&self) -> Option<&CBlast4_get_search_results_reply> {
        self.m_Archive.as_ref().map(|a| &a.results)
    }

    /// Get the seqalign set from the results.
    pub fn get_alignments(&self) -> Option<&CSeq_align_set> {
        self.x_get_gsrr()?.alignments.as_ref()
    }

    /// Get the seqalign vector from the results: one element for each query
    pub fn get_seq_align_sets(&mut self) -> Result<TSeqAlignVector, CException> {
        const query_index: i32 = 0;
        let mut rv = TSeqAlignVector::new();
        let mut cur_set: Option<CSeq_align_set> = None;
        let mut current_id: Option<&CSeq_id> = None;

        // First build a vector only for queries with results.
        let mut temp: Vec<CSeq_align_set> = Vec::new();
        if let Some(al) = self.get_alignments() {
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
    pub fn get_phi_alignments(&self) -> Option<&CBlast4_phi_alignments> {
        self.x_get_gsrr()?.phi_alignments.as_ref()
    }

    /// Obtains the masked locations for the queries
    pub fn get_masks(&mut self) -> Result<TSeqLocInfoVector, CException> {
        let mut retval = TSeqLocInfoVector::default();
        retval.resize_with(deref(self.get_queries()?)?.get_num_queries(), Default::default);

        let network_masks = self.x_get_masks();
        if network_masks.is_empty() {
            return Ok(retval);
        }

        let program = network_program2_blast_program_type(&self.m_Program, &self.m_Service);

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

    fn x_get_masks(&self) -> &[CBlast4_mask] {
        self.x_get_gsrr().and_then(|r| r.masks.as_deref()).unwrap_or_default()
    }

    /// Get Karlin/Altschul parameter blocks produced by the search.
    pub fn get_kablocks(&self) -> TKarlinAltschulBlocks {
        self.x_get_gsrr().and_then(|r| r.ka_blocks.clone()).unwrap_or_default()
    }

    /// Get Search statistics strings
    pub fn get_search_stats(&self) -> Vec<string> {
        self.x_get_gsrr().and_then(|r| r.search_stats.clone()).unwrap_or_default()
    }

    /// Get the PSSM produced by the search.
    pub fn get_pssm(&self) -> Option<&CPssmWithParameters> {
        self.x_get_gsrr()?.pssm.as_ref()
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

    fn x_get_request_info(&mut self) -> Result<(), CException> {
        self.x_get_request_info_from_file()
    }

    /// Loads next chunk of archive from file.
    pub fn load_from_archive(&mut self) -> Result<bool, CException> {
        if self.m_ObjectStream.end_of_data() {
            return Ok(false);
        }
        let archive = self.m_ObjectStream.read()?;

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
            let mut search_stats = self.get_search_stats();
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
            for itr in &self.get_kablocks() {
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
        // The original asks the server for the number if there is a request id only.
        match self.m_FormatOpts.as_ref().and_then(|o| o.get_param_by_name(CBlast4Field::get_name_opt(eBlastOpt_Web_StepNumber))) {
            Some(param) => Ok(*param.value.get_integer()? as u32),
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
            _ => std::process::abort(),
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
                _ => std::process::abort(),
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
            _ => std::process::abort(),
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
