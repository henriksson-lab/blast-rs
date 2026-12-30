//! algo/blast/api/search_strategy: saves a search with its options, and reads it again.
use super::blast_aux::is_local_id;
use super::blast_exception::CBlastException;
use super::blast_options::EAPILocality;
use super::blast_options_builder::CBlastOptionsBuilder;
use super::blast_options_handle::CBlastOptionsHandle;
use super::psiblast_aux_priv::CPsiBlastValidate;
use super::query_data::IQueryFactory;
use super::remote_blast::*;
use super::uniform_search::CSearchDatabase;
use crate::algo::blast::core::blast_def::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::blast::*;
use ncbi_toolkit::objects::scoremat::CPssmWithParameters;
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::objects::seqset::CSeq_entry;
use ncbi_toolkit::serial::objistrasnb::eFNP_Default;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::cell::OnceCell;
use std::collections::BTreeSet;
use std::sync::Arc;

/// The data of a search that CImportStrategy has read
struct CImportStrategyData {
    /// The blast options handle
    m_OptionsHandle: Arc<CBlastOptionsHandle>,
    /// The filtering algorithm ID used in the database, or -1
    m_FilteringID: i32,
    /// The query range
    m_QueryRange: TSeqRange,
    /// The task, such as megablast, blastn, blastp, etc.
    m_Task: string,
    /// Number of iteration for psiblast
    m_PsiNumOfIterations: u32,
    /// The filtering algorithm key used in the database
    m_FilteringKey: string,
    /// Subject masking type
    m_SubjectMaskingType: ESubjectMaskingType,
    m_OptionsBuilder: CBlastOptionsBuilder,
}

/// Class to return parts of the CBlast4_request, or data associated with a CBlast4_request, such as options.
/// The options are read when they are first needed.
pub struct CImportStrategy {
    m_Data: OnceCell<CImportStrategyData>,
    m_Request: CBlast4_request,
    m_IgnoreUnsupportedOptions: bool,
}

impl CImportStrategy {
    /// Constructor, imports the CBlast4_request
    pub fn new(request: CBlast4_request, ignore_unsupported_options: bool) -> Result<Self, CException> {
        if !matches!(request.body, CBlast4_request_body::e_Queue_search(_)) {
            NCBI_THROW!(CBlastException, eInvalidArgument, "No body in CBlast4_request");
        }
        Ok(CImportStrategy { m_Data: OnceCell::new(), m_Request: request, m_IgnoreUnsupportedOptions: ignore_unsupported_options })
    }

    fn x_queue_search(&self) -> &CBlast4_queue_search_request {
        match &self.m_Request.body {
            CBlast4_request_body::e_Queue_search(req) => req,
            _ => unreachable!("the constructor checks this"),
        }
    }

    /// Fetches data from the strategy, if that wasn't done yet
    fn fetch_data(&self) -> Result<&CImportStrategyData, CException> {
        if let Some(data) = self.m_Data.get() {
            return Ok(data);
        }
        let req = self.x_queue_search();
        let mut options_builder = CBlastOptionsBuilder::new(&req.program, &req.service, EAPILocality::eBoth, self.m_IgnoreUnsupportedOptions);

        let format_opts = req.format_options.as_ref();
        let mut psi_num_of_iterations = 0;
        if let Some(p) = format_opts.and_then(|o| o.get_param_by_name(CBlast4Field::get_name_opt(eBlastOpt_Web_StepNumber))) {
            psi_num_of_iterations = match &p.value {
                CBlast4_value::e_Integer(n) => *n as u32,
                v => NStr::string_to_int(v.get_string()?, 0, 10).unwrap_or(0) as u32,
            };
        }

        let (options_handle, task) = options_builder.get_search_options(req.algorithm_options.as_ref(), req.program_options.as_ref(), format_opts)?;
        let filtering_id = if options_builder.has_db_filtering_algorithm_id() { options_builder.get_db_filtering_algorithm_id() } else { -1 };
        let data = CImportStrategyData {
            m_OptionsHandle: options_handle,
            m_FilteringID: filtering_id,
            m_QueryRange: options_builder.get_restricted_query_range(),
            m_Task: task,
            m_PsiNumOfIterations: psi_num_of_iterations,
            m_FilteringKey: options_builder.get_db_filtering_algorithm_key(),
            m_SubjectMaskingType: options_builder.get_subject_masking_type(),
            m_OptionsBuilder: options_builder,
        };
        Ok(self.m_Data.get_or_init(|| data))
    }

    /// Builds and returns the OptionsHandle
    pub fn get_options_handle(&self) -> Result<Arc<CBlastOptionsHandle>, CException> {
        Ok(self.fetch_data()?.m_OptionsHandle.clone())
    }

    /// Return the number of iterations for psiblast
    pub fn get_psi_num_of_iterations(&self) -> Result<u32, CException> {
        Ok(self.fetch_data()?.m_PsiNumOfIterations)
    }

    /// Return the BLAST task (e.g., megablast, blastn, blastp, etc). This is stored in the CBlast4_request object.
    pub fn get_task(&self) -> Result<string, CException> {
        Ok(self.fetch_data()?.m_Task.clone())
    }

    /// Return the BLAST service (e.g., plain, psi, etc).
    pub fn get_service(&self) -> &string {
        &self.x_queue_search().service
    }

    /// Return the BLAST program (e.g., blastn, blastp, blastx).
    pub fn get_program(&self) -> &string {
        &self.x_queue_search().program
    }

    /// Return ident field from a Blast4-request
    pub fn get_created_by(&self) -> string {
        self.m_Request.ident.clone().unwrap_or_default()
    }

    /// The range of the query, or an empty one
    pub fn get_query_range(&self) -> Result<TSeqRange, CException> {
        Ok(self.fetch_data()?.m_QueryRange)
    }

    /// The DB filter ID, or -1
    pub fn get_db_filtering_id(&self) -> Result<i32, CException> {
        Ok(self.fetch_data()?.m_FilteringID)
    }

    /// The DB filter key, or an empty string
    pub fn get_db_filtering_key(&self) -> Result<string, CException> {
        Ok(self.fetch_data()?.m_FilteringKey.clone())
    }

    /// The Subject Masking type
    pub fn get_subject_masking_type(&self) -> Result<ESubjectMaskingType, CException> {
        Ok(self.fetch_data()?.m_SubjectMaskingType)
    }

    /// The queries: a list of Seq-locs, a Bioseq-set, or a PSSM
    pub fn get_queries(&self) -> &CBlast4_queries {
        &self.x_queue_search().queries
    }

    /// The target sequences: a BLAST database or a set of Bioseqs
    pub fn get_subject(&self) -> &CBlast4_subject {
        &self.x_queue_search().subject
    }

    /// Options specific to BLAST algorithm (e.g. match reward, evalue threshold, etc.)
    pub fn get_algo_options(&self) -> Option<&CBlast4_parameters> {
        self.x_queue_search().algorithm_options.as_ref()
    }

    /// Options for controlling program execution and/or database filtering
    pub fn get_program_options(&self) -> Option<&CBlast4_parameters> {
        self.x_queue_search().program_options.as_ref()
    }

    /// Options for controlling formatting (psi-blast iteration number also) of the web page
    pub fn get_web_format_options(&self) -> Option<&CBlast4_parameters> {
        self.x_queue_search().format_options.as_ref()
    }

    /// Access the object that builds the options
    pub fn get_options_builder(&self) -> Result<&CBlastOptionsBuilder, CException> {
        Ok(&self.fetch_data()?.m_OptionsBuilder)
    }

    fn x_get_program_option_integer_list(&self, idx: EBlastOptIdx) -> Result<BTreeSet<i32>, CException> {
        match self.get_program_options().and_then(|o| o.get_param_by_name(CBlast4Field::get_name_opt(idx))) {
            Some(b4_param) => Ok(b4_param.value.get_integer_list()?.iter().copied().collect()),
            None => Ok(BTreeSet::new()),
        }
    }

    pub fn get_taxid_list(&self) -> Result<BTreeSet<i32>, CException> {
        self.x_get_program_option_integer_list(eBlastOpt_TaxidList)
    }

    pub fn get_negative_taxid_list(&self) -> Result<BTreeSet<i32>, CException> {
        self.x_get_program_option_integer_list(eBlastOpt_NegativeTaxidList)
    }
}

/// Class to export a search
pub struct CExportStrategy {
    m_QueueSearchRequest: CBlast4_queue_search_request,
    m_ClientId: string,
}

impl CExportStrategy {
    /// Construct search strategy with : blast options
    pub fn new(opts_handle: &CBlastOptionsHandle, client_id: &[u8]) -> Result<Self, CException> {
        let mut r = CExportStrategy { m_QueueSearchRequest: Default::default(), m_ClientId: client_id.to_vec() };
        r.x_process_blast_options(opts_handle)?;
        Ok(r)
    }

    /// Construct search strategy with : Query, Options Handle and Search Database, and if supplied psi blast number of iterations
    pub fn with_database(query: Option<&dyn IQueryFactory>, opts_handle: &CBlastOptionsHandle, db: &CSearchDatabase, client_id: &[u8], psi_num_iterations: u32) -> Result<Self, CException> {
        let mut r = Self::new(opts_handle, client_id)?;
        r.x_process_query(query)?;
        r.x_process_search_db(db)?;
        if psi_num_iterations != 0 {
            r.x_add_psi_num_of_iterations_to_format_options(psi_num_iterations);
        }
        Ok(r)
    }

    /// Construct search strategy with : Query, Options Handle and Subject
    pub fn with_subject(query: Option<&dyn IQueryFactory>, opts_handle: &CBlastOptionsHandle, subject: &dyn IQueryFactory, client_id: &[u8]) -> Result<Self, CException> {
        let mut r = Self::new(opts_handle, client_id)?;
        r.x_process_query(query)?;
        r.x_process_subject(subject)?;
        Ok(r)
    }

    /// Construct search strategy with : PSSM, Options Handle and Search Database
    pub fn with_pssm(pssm: &CPssmWithParameters, opts_handle: &CBlastOptionsHandle, db: &CSearchDatabase, client_id: &[u8], psi_num_iterations: u32) -> Result<Self, CException> {
        let mut r = Self::new(opts_handle, client_id)?;
        r.x_process_pssm(pssm)?;
        r.x_process_search_db(db)?;
        if psi_num_iterations != 0 {
            r.x_add_psi_num_of_iterations_to_format_options(psi_num_iterations);
        }
        Ok(r)
    }

    /// Return search strategy constructed by calling one of the constructors above
    pub fn get_search_strategy(&self) -> CBlast4_request {
        CBlast4_request {
            ident: (!self.m_ClientId.is_empty()).then(|| self.m_ClientId.clone()),
            body: CBlast4_request_body::e_Queue_search(self.m_QueueSearchRequest.clone()),
            ..Default::default()
        }
    }

    /// Export Search Strategy in ASN1 format
    pub fn export_search_strategy_asn1(&self, out: &CNcbiOstream) -> Result<(), CException> {
        let mut os = CObjectOStreamAsn::new(eFNP_Default);
        os.write(&self.get_search_strategy())?;
        out.write(os.into_bytes());
        Ok(())
    }

    fn x_process_blast_options(&mut self, opts_handle: &CBlastOptionsHandle) -> Result<(), CException> {
        // These will get updated if the options are changed
        let (program, service) = opts_handle.get_options().get_remote_program_and_service_blast3();
        if program.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "NULL argument specified: program");
        }
        if service.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "NULL argument specified: service");
        }
        self.m_QueueSearchRequest.program = program;
        self.m_QueueSearchRequest.service = service;

        let Some(algo_opts) = opts_handle.set_options().get_blast4_algo_opts() else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "NULL argument specified: algo options");
        };
        self.m_QueueSearchRequest.algorithm_options = Some(algo_opts.clone());
        Ok(())
    }

    fn x_process_search_db(&mut self, db: &CSearchDatabase) -> Result<(), CException> {
        if db.get_database_name().is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Error: No database specified");
        }
        // Set database name
        self.m_QueueSearchRequest.subject = CBlast4_subject::e_Database(db.get_database_name().clone());

        // Set Entrez Query Limitation
        let entrez_query_limit = db.get_entrez_query_limitation();
        if !entrez_query_limit.is_empty() {
            self.x_add_parameter_to_program_options(eBlastOpt_EntrezQuery, CBlast4_value::e_String(entrez_query_limit.clone()));
        }

        // Set GI List Limitation
        let gi_list_limit = db.get_gi_list_limitation();
        if !gi_list_limit.is_empty() {
            self.x_add_parameter_to_program_options(eBlastOpt_GiList, CBlast4_value::e_Big_integer_list(gi_list_limit));
        }
        if let Some(gilist) = db.get_gi_list() {
            let taxids = gilist.get_tax_ids_list().iter().copied().collect();
            self.x_add_parameter_to_program_options(eBlastOpt_TaxidList, CBlast4_value::e_Integer_list(taxids));
        }

        // Set Negative GI List
        let neg_gi_list = db.get_negative_gi_list_limitation();
        if !neg_gi_list.is_empty() {
            self.x_add_parameter_to_program_options(eBlastOpt_NegativeGiList, CBlast4_value::e_Big_integer_list(neg_gi_list));
        }
        if let Some(neg_gilist) = db.get_negative_gi_list() {
            let taxids = neg_gilist.get_tax_ids_list().iter().copied().collect();
            self.x_add_parameter_to_program_options(eBlastOpt_NegativeTaxidList, CBlast4_value::e_Integer_list(taxids));
        }

        // Set Filtering Algorithm
        let mask_type = db.get_mask_type() as i32;
        let algo_key = db.get_filtering_algorithm_key();
        if !algo_key.is_empty() {
            self.x_add_parameter_to_program_options(eBlastOpt_DbFilteringAlgorithmKey, CBlast4_value::e_String(algo_key));
            self.x_add_parameter_to_program_options(eBlastOpt_SubjectMaskingType, CBlast4_value::e_Integer(mask_type));
        } else {
            let algo_id = db.get_filtering_algorithm()?;
            if algo_id != -1 {
                self.x_add_parameter_to_program_options(eBlastOpt_DbFilteringAlgorithmId, CBlast4_value::e_Integer(algo_id));
                self.x_add_parameter_to_program_options(eBlastOpt_SubjectMaskingType, CBlast4_value::e_Integer(mask_type));
            }
        }
        Ok(())
    }

    fn x_process_pssm(&mut self, pssm: &CPssmWithParameters) -> Result<(), CException> {
        CPsiBlastValidate::pssm(pssm, false)?;

        if self.m_QueueSearchRequest.program != b"blastp" {
            NCBI_THROW!(CBlastException, eNotSupported, "PSI-Blast is only supported for blastp.");
        }
        let service = &self.m_QueueSearchRequest.service;
        if !matches!(&service[..], b"plain" | b"psi" | b"delta_blast") {
            NCBI_THROW!(CBlastException, eInvalidArgument, STR!("PSI-Blast cannot also be ", service, "."));
        }
        self.m_QueueSearchRequest.queries = CBlast4_queries::e_Pssm(pssm.clone());
        self.m_QueueSearchRequest.service = b"psi".to_vec();
        Ok(())
    }

    fn x_process_query(&mut self, query: Option<&dyn IQueryFactory>) -> Result<(), CException> {
        let Some(query) = query else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Error: No queries specified");
        };
        let remote_query = query.make_remote_query_data()?;
        let bioseq_set = remote_query.get_bioseq_set()?;
        let seqloc_list = remote_query.get_seq_locs()?;

        // Check if there are any range restrictions applied and if local IDs are being used to determine how to specify the
        // query sequence(s)
        let mut has_local_ids = false;
        if let Some(front) = seqloc_list.first() {
            // Only one range restriction can be sent in this protocol
            if let CSeq_loc::e_Int(_) = **front {
                let k_start = front.get_start(eExtreme_Positional)? as i32;
                let k_stop = front.get_stop(eExtreme_Positional)? as i32;
                let k_range_length = k_stop - k_start + 1;
                let k_full_length = match bioseq_set.seq_set.first() {
                    Some(CSeq_entry::e_Seq(seq)) => seq.inst.length.unwrap_or(0) as i32,
                    _ => NCBI_THROW!(CBlastException, eInvalidArgument, "Error: No query data."),
                };
                if k_full_length != k_range_length {
                    self.x_add_parameter_to_program_options(eBlastOpt_RequiredStart, CBlast4_value::e_Integer(k_start));
                    self.x_add_parameter_to_program_options(eBlastOpt_RequiredEnd, CBlast4_value::e_Integer(k_stop));
                }
            }
            has_local_ids = seqloc_list.iter().any(|itr| is_local_id(itr.get_id()));
        }

        if let Some(objmgrqf) = query.as_obj_mgr() {
            let user_specified_masks = objmgrqf.extract_user_specified_masks()?;
            if !user_specified_masks.is_empty() {
                let program = network_program2_blast_program_type(&self.m_QueueSearchRequest.program, &self.m_QueueSearchRequest.service);
                for mask in convert_to_remote_masks(&user_specified_masks, program)? {
                    self.x_add_parameter_to_program_options(eBlastOpt_LCaseMask, CBlast4_value::e_Query_mask(mask));
                }
            }
        }

        self.m_QueueSearchRequest.queries =
            if has_local_ids { CBlast4_queries::e_Bioseq_set((*bioseq_set).clone()) } else { CBlast4_queries::e_Seq_loc_list(seqloc_list.iter().map(|l| (**l).clone()).collect()) };
        Ok(())
    }

    fn x_process_subject(&mut self, subject: &dyn IQueryFactory) -> Result<(), CException> {
        let bioseq_set = subject.make_remote_query_data()?.get_bioseq_set()?;
        let mut bioseq_list = Vec::new();
        flatten_bioseq_set(&bioseq_set, &mut bioseq_list);
        self.m_QueueSearchRequest.subject = CBlast4_subject::e_Sequences(bioseq_list);
        Ok(())
    }

    fn x_add_parameter_to_program_options(&mut self, field: EBlastOptIdx, value: CBlast4_value) {
        self.m_QueueSearchRequest.program_options.get_or_insert_default().push(CBlast4_parameter { name: CBlast4Field::get_name_opt(field).clone(), value });
    }

    fn x_add_psi_num_of_iterations_to_format_options(&mut self, num_iters: u32) {
        let p = CBlast4_parameter { name: CBlast4Field::get_name_opt(eBlastOpt_Web_StepNumber).clone(), value: CBlast4_value::e_Integer(num_iters as i32) };
        self.m_QueueSearchRequest.format_options.get_or_insert_default().push(p);
    }
}
