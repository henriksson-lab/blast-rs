//! app/blast/blast_app_util: Utility functions for BLAST command line applications.
//!
//! Left out: `BLAST_PROF`; the debugging output of the options.
use crate::algo::blast::api::blast_aux::*;
use crate::algo::blast::api::blast_exception::{CBlastException, CBlastSystemException};
use crate::algo::blast::api::blast_options::CBlastOptions;
use crate::algo::blast::api::blast_options_builder::CBlastOptionsBuilder;
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::api::blast_results::{CBlastAncillaryData, CSearchResultSet};
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::remote_blast::{CRemoteBlast, extract_blast4_request};
use crate::algo::blast::api::search_strategy::{CExportStrategy, CImportStrategy};
use crate::algo::blast::api::sseqloc::{SSeqLoc, TSeqLocVector};
use crate::algo::blast::api::uniform_search::{CSearchDatabase, EMoleculeType};
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::blastinput::blast_input::{CBlastInput, CInputException};
use crate::algo::blast::blastinput::blast_input_aux::get_query_batch_size;
use crate::algo::blast::blastinput::blast_scope_src::{CBlastScopeSource, SDataLoaderConfig};
use crate::algo::blast::blastinput::cmdline_flags::*;
use crate::algo::blast::core::blast_def::{ESubjectMaskingType, eSoftSubjMasking};
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::format::blast_format::CBlastFormat;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::algo::blast::composition_adjustment::composition_constants::eNoCompositionBasedStats;
use ncbi_toolkit::corelib::ncbifile::{CFile, CTmpFile, EIfExists::eIfExists_Throw, ERemoveMode::*};
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::{CIOException, CNcbiIstream, CNcbiOstream};
use ncbi_toolkit::corelib::ncbiutil::find_best_choice;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::blast::*;
use ncbi_toolkit::objects::seq::seq_id_handle::CSeq_id_Handle;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::data_loaders::blastdb::bdbloader_rmt::CRemoteBlastDbDataLoader;
use ncbi_toolkit::objmgr::object_manager::{CObjectManager, EIsDefault};
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::fasta_ostream::CFastaOstream;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::{CSeqDBException, CSeqDBGiList};
use ncbi_toolkit::objtools::data_loaders::blastdb::bdbloader::CBlastDbDataLoader;
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::os::unix::ffi::OsStrExt;
use std::rc::Rc;
use std::sync::Arc;

/// Class to mix batch size for BLAST runs
pub struct CBatchSizeMixer {
    /// mixing factor
    k_MixIn: f64,
    /// Number of hits per batch to aim for
    m_TargetHits: i32,
    /// The hits-to-batch-size ratio
    m_Ratio: f64,
    /// The batch size
    m_BatchSize: i32,
    k_MinBatchSize: i32,
    k_MaxBatchSize: i32,
    k_MinTargetHits: i32,
}

impl CBatchSizeMixer {
    pub fn new(max_batch_size: i32) -> Self {
        CBatchSizeMixer { k_MixIn: 0.3, m_TargetHits: 1000000, m_Ratio: -1.0, m_BatchSize: 5000, k_MinBatchSize: 100, k_MaxBatchSize: max_batch_size, k_MinTargetHits: 1000000 }
    }

    pub fn set_target_hits(&mut self, target: i32) {
        self.m_TargetHits = target.max(self.k_MinTargetHits);
        self.m_BatchSize = self.m_TargetHits / 200;
    }

    /// Calculates the next batch size, from the number of hits of the last batch, or -1.
    pub fn get_batch_size(&mut self, hits: i32) -> i32 {
        if hits >= 0 {
            let ratio = 1.0 * hits.wrapping_add(1) as f64 / self.m_BatchSize as f64;
            self.m_Ratio = if self.m_Ratio < 0.0 { ratio } else { self.k_MixIn * ratio + (1.0 - self.k_MixIn) * self.m_Ratio };
            self.m_BatchSize = (1.0 * self.m_TargetHits as f64 / self.m_Ratio) as i32;
        }
        if self.m_BatchSize > self.k_MaxBatchSize {
            self.m_BatchSize = self.k_MaxBatchSize;
            self.m_Ratio = -1.0;
        } else if self.m_BatchSize < self.k_MinBatchSize {
            self.m_BatchSize = self.k_MinBatchSize;
            self.m_Ratio = -1.0;
        }
        self.m_BatchSize
    }
}

/// Create a CRemoteBlast object from its arguments. There is either a query or a PSSM.
pub fn initialize_remote_blast(queries: Option<&dyn IQueryFactory>, db_args: &CBlastDatabaseArgs, opts_hndl: &Arc<CBlastOptionsHandle>, client_id: &string, pssm: Option<&CPssmWithParameters>) -> Result<CRemoteBlast, CException> {
    debug_assert!(queries.is_some() || pssm.is_some());
    let mut retval = match (db_args.get_search_database(), pssm) {
        (Some(search_db), Some(pssm)) => CRemoteBlast::with_pssm(pssm, opts_hndl, &search_db)?,
        (Some(search_db), None) => CRemoteBlast::with_database(deref(queries)?, opts_hndl, &search_db)?,
        (None, Some(_)) => NCBI_THROW!(CInputException, eInvalidInput, "Remote PSI-BL2SEQ is not supported"),
        // N.B.: there is NO scope needed in the GetSubjects call because the subjects (if any) should have already been
        // added in InitializeSubject
        (None, None) => CRemoteBlast::with_subjects(deref(queries)?, opts_hndl, &*deref(db_args.get_subjects(None))?)?,
    };
    if !client_id.is_empty() {
        retval.set_client_id(client_id);
    }
    Ok(retval)
}

/// Initializes the configuration of the data loader for the queries
pub fn initialize_query_data_loader_configuration(query_is_protein: bool, db_adapter: &CLocalDbAdapter) -> Result<SDataLoaderConfig, CException> {
    let mut retval = SDataLoaderConfig::new(query_is_protein, SDataLoaderConfig::eDefault);
    retval.optimize_for_whole_large_sequence_retrieval(true);

    // Load the BLAST database into the data loader configuration for the query so that if the query sequence(s) are specified
    // as seq-ids, these can be fetched from the BLAST database being searched
    if db_adapter.is_blast_db() /* this is a BLAST database search */
        && retval.m_UseBlastDbs /* the BLAST database data loader is requested */
        && query_is_protein == db_adapter.is_protein()
    /* the same database type is used for both queries and subjects */
    {
        // Make sure we don't add the same database more than once
        let mut default_dbs = Vec::new();
        NStr::split(&retval.m_BlastDbName, b" ", &mut default_dbs, 0)?;
        if !default_dbs.is_empty() && !default_dbs.contains(db_adapter.get_database_name()) {
            retval.m_BlastDbName = STR!(db_adapter.get_database_name(), " ", retval.m_BlastDbName);
        }
    }
    Ok(retval)
}

/// Initializes the subject/database as well as its scope. A scope that is given gets the data loaders; else there is a new
/// one.
pub fn initialize_subject(db_args: &CBlastDatabaseArgs, opts_hndl: &Arc<CBlastOptionsHandle>, is_remote_search: bool, scope: Option<CScope>) -> Result<(Rc<CLocalDbAdapter>, CScope), CException> {
    let search_db = db_args.get_search_database();

    // Initialize the scope...
    let scope = if is_remote_search {
        let is_protein = unsafe { blast_subject_is_protein(opts_hndl.get_options().get_program_type()) } != 0;
        let config = match &search_db {
            None => SDataLoaderConfig::new(is_protein, SDataLoaderConfig::eDefault),
            Some(search_db) => SDataLoaderConfig::from_db_name(search_db.get_database_name(), is_protein, SDataLoaderConfig::eDefault),
        };
        let scope_src = CBlastScopeSource::new(&config)?;
        // configure scope to fetch sequences remotely for formatting
        match scope {
            Some(scope) => {
                scope_src.add_data_loaders(&scope)?;
                scope
            }
            None => scope_src.new_scope()?,
        }
    } else {
        scope.unwrap_or_else(CScope::new)
    };

    // ... and then the subjects
    if let Some(subjects) = db_args.get_subjects(Some(&scope)) {
        debug_assert!(search_db.is_none());
        let bl2seq_legacy = std::env::var_os("BL2SEQ_LEGACY").is_some();
        let db_adapter = CLocalDbAdapter::from_subjects(Some(subjects), Some(opts_hndl.clone()), !bl2seq_legacy)?;
        return Ok((Rc::new(db_adapter), scope));
    }

    let search_db = deref(search_db)?;
    let open = || -> Result<(CLocalDbAdapter, string), CException> {
        // Try to open the BLAST database even for remote searches, as if it is available locally, it will be better to fetch
        // the sequence data for formatting from this (local) source
        let seqdb = search_db.get_seq_db()?;
        let db_adapter = CLocalDbAdapter::from_database(&search_db);
        let dl = register_om_data_loader(seqdb)?;
        scope.add_data_loader(&dl, CObjectManager::kPriority_Default)?;
        Ok((db_adapter, dl))
    };
    let (db_adapter, dl) = match open() {
        // The BLAST database couldn't be found, report this for local searches, but for remote searches go on.
        Err(e) if e.is_a("CSeqDBException") && is_remote_search => (CLocalDbAdapter::from_database(&search_db), string::new()),
        r => r?,
    };

    // Set the BLASTDB data loader's priority so that the subjects come before the queries
    if !dl.is_empty() {
        scope.add_data_loader(&dl, CBlastDatabaseArgs::kSubjectsDataLoaderPriority)?;
    }
    Ok((Rc::new(db_adapter), scope))
}

/// Register the BLAST database data loader using the already initialized CSeqDB object. Returns its name.
pub fn register_om_data_loader(db_handle: Arc<CSeqDB>) -> Result<string, CException> {
    // the blast formatter requires that the database coexist in the same scope with the query sequences
    let om = CObjectManager::get_instance();
    CBlastDbDataLoader::register_in_object_manager_db(om, db_handle.clone(), true, EIsDefault::eDefault, CBlastDatabaseArgs::kSubjectsDataLoaderPriority)?;
    CBlastDbDataLoader::get_loader_name_from_db(&db_handle)
}

fn s_initialize_export_strategy(queries: Option<&dyn IQueryFactory>, db_args: &CBlastDatabaseArgs, opts_hndl: &CBlastOptionsHandle, pssm: Option<&CPssmWithParameters>, num_iters: u32) -> Result<CExportStrategy, CException> {
    if let Some(search_db) = db_args.get_search_database() {
        if let Some(pssm) = pssm {
            debug_assert!(queries.is_none());
            CExportStrategy::with_pssm(pssm, opts_hndl, &search_db, b"", num_iters)
        } else {
            CExportStrategy::with_database(queries, opts_hndl, &search_db, b"", num_iters)
        }
    } else if pssm.is_some() {
        NCBI_THROW!(CInputException, eInvalidInput, "Remote PSI-BL2SEQ is not supported");
    } else {
        // N.B.: there is NO scope needed in the GetSubjects call because the subjects (if any) should have already been added in
        // InitializeSubject
        CExportStrategy::with_subject(queries, opts_hndl, &*deref(db_args.get_subjects(None))?, b"")
    }
}

/// Real implementation of search strategy extraction
fn s_export_search_strategy(out: &CNcbiOstream, queries: Option<&dyn IQueryFactory>, options_handle: &CBlastOptionsHandle, db_args: &CBlastDatabaseArgs, pssm: Option<&CPssmWithParameters>, num_iters: u32) -> Result<(), CException> {
    let r = s_initialize_export_strategy(queries, db_args, options_handle, pssm, num_iters).and_then(|strategy| strategy.export_search_strategy_asn1(out));
    match r {
        Err(e) if e.is("CBlastException", CBlastException::eNotSupported) => {
            NCBI_THROW!(CInputException, eInvalidInput, "Saving search strategies with gi lists is currently not supported")
        }
        r => r,
    }
}

/// Converts a list of Bioseqs into a TSeqLocVector. All Bioseqs are added to the same CScope object
fn s_convert_bioseqs2_tseq_loc_vector(subjects: &[CBioseq]) -> Result<TSeqLocVector, CException> {
    let mut retval = TSeqLocVector::new();
    let subj_scope = CScope::new();
    for bioseq in subjects {
        subj_scope.add_bioseq(&Arc::new(bioseq.clone()), CObjectManager::kPriority_Default)?;
        let seqid = deref(find_best_choice(&bioseq.id, CSeq_id::best_rank_score))?;
        let length = bioseq.inst.length.unwrap_or(0);
        let sl = CSeq_loc::from_interval(seqid, 0, length.wrapping_sub(1), eNa_strand_unknown);
        retval.push(SSeqLoc::new(Arc::new(sl), subj_scope.clone()));
    }
    Ok(retval)
}

/// Import PSSM into the command line arguments object
fn s_import_pssm(pssm: &CPssmWithParameters, opts_hndl: &CBlastOptionsHandle, cmdline_args: &mut dyn IBlastAppArgs) -> Result<(), CException> {
    let pssm = Some(Arc::new(pssm.clone()));
    if let Some(psi_args) = cmdline_args.as_psi_blast() {
        psi_args.set_input_pssm(pssm);
    } else if let Some(tbn_args) = cmdline_args.as_tblastn() {
        tbn_args.set_input_pssm(pssm);
    } else {
        let p = opts_hndl.get_options().get_program_type();
        NCBI_THROW!(CBlastException, eNotSupported, STR!("PSSM found in saved strategy, but not supported for ", blast_program_name_from_type(p)));
    }
    Ok(())
}

/// Import queries into command line arguments object
fn s_import_queries(queries: &CBlast4_queries, opts_hndl: &CBlastOptionsHandle, cmdline_args: &mut dyn IBlastAppArgs) -> Result<(), CException> {
    // Stuff the query bioseq or seqloc list in the input stream of the cmdline_args
    let mut tmpfile = CTmpFile::new(eNoRemove)?;
    match queries {
        CBlast4_queries::e_Seq_loc_list(seqlocs) => {
            let mut out = CFastaOstream::new(tmpfile.as_output_file(eIfExists_Throw)?);
            let prog = opts_hndl.get_options().get_program_type();
            let mut dlconfig = SDataLoaderConfig::new(unsafe { blast_query_is_protein(prog) } != 0, SDataLoaderConfig::eDefault);
            dlconfig.optimize_for_whole_large_sequence_retrieval(true);
            let mut scope_src = CBlastScopeSource::new(&dlconfig)?;
            let scope = scope_src.new_scope()?;
            for itr in seqlocs {
                if let Some(id) = itr.get_id() {
                    let bh = scope.get_bioseq_handle(id)?;
                    out.write(deref(bh.as_ref())?, None)?;
                }
            }
            drop(scope);
            scope_src.revoke_blast_db_data_loader()?;
        }
        CBlast4_queries::e_Bioseq_set(bioseqs) => {
            let mut out = CFastaOstream::new(tmpfile.as_output_file(eIfExists_Throw)?);
            for seq_entry in &bioseqs.seq_set {
                out.write_entry(&Arc::new(seq_entry.clone()))?;
            }
        }
        _ => debug_assert!(false),
    }
    let fname = tmpfile.get_file_name().clone();
    drop(tmpfile);
    let tmpfile = CTmpFile::from_name(&fname, eRemove);
    cmdline_args.set_input_stream(tmpfile)
}

/// Import the database and return it in a CBlastDatabaseArgs object
fn s_import_database(dbname: &string, opts_builder: &CBlastOptionsBuilder, subject_is_protein: bool, is_remote_search: bool) -> Result<CBlastDatabaseArgs, CException> {
    let mut db_args = CBlastDatabaseArgs::new(false, false, false, false, false);
    let mol = if subject_is_protein { EMoleculeType::eBlastDbIsProtein } else { EMoleculeType::eBlastDbIsNucleotide };
    let mut search_db = CSearchDatabase::new(dbname, mol);

    if opts_builder.have_entrez_query() {
        let limit = opts_builder.get_entrez_query();
        search_db.set_entrez_query_limitation(&limit);
        if !is_remote_search {
            let msg = STR!("Entrez query '", limit, "' will not be processed locally.\n", "Please use the -remote option.");
            return Err(CException::new(file!(), line!(), "runtime_error", 0, msg));
        }
    }

    let make_list = |gis: Option<Vec<_>>, taxids: Option<Vec<TTaxId>>| {
        let gilist = CSeqDBGiList::new();
        for gi in gis.into_iter().flatten() {
            gilist.add_gi(gi);
        }
        if let Some(taxids) = taxids {
            gilist.add_tax_ids(&taxids.into_iter().collect::<BTreeSet<_>>());
        }
        Some(Arc::new(gilist))
    };
    let (gis, taxids) = (opts_builder.have_gi_list(), opts_builder.have_taxid_list());
    if gis || taxids {
        search_db.set_gi_list(make_list(gis.then(|| opts_builder.get_gi_list()), taxids.then(|| opts_builder.get_taxid_list())))?;
    }
    let (gis, taxids) = (opts_builder.have_negative_gi_list(), opts_builder.have_negative_taxid_list());
    if gis || taxids {
        search_db.set_negative_gi_list(make_list(gis.then(|| opts_builder.get_negative_gi_list()), taxids.then(|| opts_builder.get_negative_taxid_list())))?;
    }

    let mask_type = || -> ESubjectMaskingType { if opts_builder.has_subject_masking_type() { opts_builder.get_subject_masking_type() } else { eSoftSubjMasking } };
    if opts_builder.has_db_filtering_algorithm_key() {
        search_db.set_filtering_algorithm_string(&opts_builder.get_db_filtering_algorithm_key(), mask_type())?;
    } else if opts_builder.has_db_filtering_algorithm_id() {
        search_db.set_filtering_algorithm(opts_builder.get_db_filtering_algorithm_id(), mask_type())?;
    }
    db_args.set_search_database(Arc::new(search_db));
    Ok(db_args)
}

/// Import the subject sequences into a CBlastDatabaseArgs object
fn s_import_subjects(sequences: &[CBioseq], subject_is_protein: bool) -> Result<CBlastDatabaseArgs, CException> {
    let mut db_args = CBlastDatabaseArgs::new(false, false, false, false, false);
    let subjects = s_convert_bioseqs2_tseq_loc_vector(sequences)?;
    let subj_scope = deref(subjects.first())?.scope.clone();
    let subject_factory = Arc::new(CObjMgr_QueryFactory::new(&subjects)?);
    db_args.set_subjects(subject_factory, subj_scope, subject_is_protein);
    Ok(db_args)
}

/// Imports search strategy, using CImportStrategy.
fn s_import_search_strategy(r#in: &mut CNcbiIstream, cmdline_args: &mut dyn IBlastAppArgs, is_remote_search: bool, override_query: bool, override_subject: bool) -> Result<(), CException> {
    let b4req = match extract_blast4_request(r#in) {
        Err(e) if e.is_a("CSerialException") => NCBI_THROW!(CInputException, eInvalidInput, "Failed to read search strategy"),
        r => r?,
    };

    let strategy = CImportStrategy::new(b4req, false)?;
    let opts_hndl = strategy.get_options_handle()?;
    cmdline_args.set_options_handle(opts_hndl.clone());
    let prog = opts_hndl.get_options().get_program_type();
    cmdline_args.set_task(&String::from_utf8_lossy(&strategy.get_task()?));

    // Get the subject
    if override_subject {
        err_post(eDiag_Warning, b"Overriding database/subject in saved strategy");
    } else {
        let subject_is_protein = unsafe { blast_subject_is_protein(prog) } != 0;
        let db_args = match strategy.get_subject() {
            CBlast4_subject::e_Database(db) => s_import_database(db, strategy.get_options_builder()?, subject_is_protein, is_remote_search)?,
            CBlast4_subject::e_Sequences(sequences) => s_import_subjects(sequences, subject_is_protein)?,
            _ => s_import_subjects(&[], subject_is_protein)?,
        };
        cmdline_args.set_blast_database_args(Rc::new(RefCell::new(db_args)));
    }

    // Get the query, queries, or pssm
    if override_query {
        err_post(eDiag_Warning, b"Overriding query in saved strategy");
    } else {
        match strategy.get_queries() {
            CBlast4_queries::e_Pssm(pssm) => s_import_pssm(pssm, &opts_hndl, cmdline_args)?,
            queries => s_import_queries(queries, &opts_hndl, cmdline_args)?,
        }
        // Set the range restriction for the query, if applicable
        let query_range = strategy.get_query_range()?;
        if query_range != TSeqRange::get_empty() {
            cmdline_args.get_query_options_args().borrow_mut().set_range(query_range);
        }
    }

    if let Some(psi_args) = cmdline_args.as_psi_blast() {
        psi_args.set_number_of_iterations(strategy.get_psi_num_of_iterations()?);
    }
    Ok(())
}

/// Recover search strategy from input file. Returns whether there was one.
pub fn recover_search_strategy(args: &CArgs, cmdline_args: &mut dyn IBlastAppArgs) -> Result<bool, CException> {
    let Some(mut r#in) = cmdline_args.get_import_search_strategy_stream(args)? else {
        return Ok(false);
    };
    let is_remote_search = args.is_set(kArgRemote) && args.get(kArgRemote)?.as_boolean()?;
    let query = args.get(kArgQuery)?;
    let override_query = query.has_value() && query.as_string()? != kDfltArgQuery.as_bytes();
    let override_subject = CBlastDatabaseArgs::has_been_set(args);

    if CMbIndexArgs::has_been_set(args) && args.get(kArgUseIndex)?.as_boolean()? != kDfltArgUseIndex {
        err_post(eDiag_Warning, b"Overriding megablast BLAST DB indexed options in saved strategy");
    }

    s_import_search_strategy(&mut r#in, cmdline_args, is_remote_search, override_query, override_subject)?;
    Ok(true)
}

/// Save the search strategy corresponding to the current command line search
pub fn save_search_strategy(args: &CArgs, cmdline_args: &dyn IBlastAppArgs, queries: Option<&dyn IQueryFactory>, opts_hndl: &CBlastOptionsHandle, pssm: Option<&CPssmWithParameters>, num_iters: u32) -> Result<(), CException> {
    let Some(out) = cmdline_args.get_export_search_strategy_stream(args)? else {
        return Ok(());
    };
    s_export_search_strategy(&out, queries, opts_hndl, &cmdline_args.get_blast_database_args().borrow(), pssm, num_iters)
}

/// Extracts the subject sequence IDs and ranges from the BLAST results
/// Note: if this ever needs to be refactored for popular developer consumption, this function should operate on CSeq_align_set
/// as opposed to blast::CSearchResultSet
fn s_extract_seqids_and_ranges(results: &CSearchResultSet, ids: &mut Vec<CSeq_id>, ranges: &mut Vec<TSeqRange>) -> Result<(), CException> {
    const kQueryRow: i32 = 0;
    const kSubjRow: i32 = 1;
    ids.clear();
    ranges.clear();

    let mut id_ranges: BTreeMap<CSeq_id_Handle, Vec<TSeqRange>> = BTreeMap::new();
    for result in results.iter() {
        if !result.has_alignments() {
            continue;
        }
        for aln in deref(result.get_seq_align())?.iter() {
            let subj = CSeq_id_Handle::get_handle(aln.get_seq_id(kSubjRow)?);
            let mut subj_range = aln.get_seq_range(kSubjRow)?;
            if aln.get_seq_strand(kQueryRow)? == eNa_strand_minus && aln.get_seq_strand(kSubjRow)? == eNa_strand_plus {
                let r = subj_range;
                // flag minus strand
                subj_range.set_from(r.get_to_open());
                subj_range.set_to_open(r.get_from());
            }
            id_ranges.entry(subj).or_default().push(subj_range);
        }
    }

    for (id, id_range) in &id_ranges {
        for range in id_range {
            ids.push(id.get_seq_id().clone());
            ranges.push(*range);
        }
    }
    debug_assert!(ids.len() == ranges.len());
    Ok(())
}

/// Returns true if the remote BLAST DB data loader is being used
fn s_is_using_remote_blast_db_data_loader() -> bool {
    let mut data_loaders = Vec::new();
    CObjectManager::get_instance().get_registered_names(&mut data_loaders);
    data_loaders.iter().any(|name| name.starts_with(CRemoteBlastDbDataLoader::kNamePrefix.as_bytes()))
}

fn s_is_prefetch_format(format_type: EOutputFormat) -> bool {
    ![eAsnText, eAsnBinary, eArchiveFormat, eJsonSeqalign].contains(&format_type)
}

fn s_pre_fetch_seqs(results: &CSearchResultSet, format_type: EOutputFormat) -> Result<bool, CException> {
    if let Some(pre_fetch_limit_str) = std::env::var_os("PRE_FETCH_SEQS_LIMIT") {
        let pre_fetch_limit = NStr::string_to_int(pre_fetch_limit_str.as_bytes(), 0, 10)?;
        if pre_fetch_limit == 0 {
            return Ok(false);
        }
        if pre_fetch_limit == i32::MAX {
            return Ok(true);
        }
        let num_of_seqs: usize = results.iter().filter(|r| r.has_alignments()).filter_map(|r| r.get_seq_align()).map(|a| a.len()).sum();
        if num_of_seqs as i32 > pre_fetch_limit {
            return Ok(false);
        }
    }
    Ok(s_is_prefetch_format(format_type))
}

/// This method optimize the retrieval of sequence data to scope.
pub fn blast_formatter_pre_fetch_sequence_data(results: &CSearchResultSet, scope: &CScope, format_type: EOutputFormat) -> Result<(), CException> {
    if results.size() == 0 || !s_pre_fetch_seqs(results, format_type)? {
        return Ok(());
    }
    let pre_fetch = || -> Result<(), CException> {
        let mut ids = Vec::new();
        let mut ranges = Vec::new();
        s_extract_seqids_and_ranges(results, &mut ids, &mut ranges)?;
        load_sequences_to_scope(&ids, &ranges, scope)
    };
    match pre_fetch() {
        Err(e) if e.is_a("CSeqDBException") || e.is_std() => return Err(e),
        Err(_) => {
            if s_is_using_remote_blast_db_data_loader() {
                err_post(eDiag_Warning, b"Error fetching sequence data from BLAST databases at NCBI, please try again later");
            } else {
                err_post(eDiag_Warning, b"Error pre-fetching sequence data");
            }
        }
        Ok(()) => {}
    }
    Ok(())
}

/// Auxiliary function to extract the ancillary data from the PSSM.
pub fn extract_pssm_ancillary_data(pssm: &CPssmWithParameters) -> Result<CBlastAncillaryData, CException> {
    // CPssm::GetLambdaUngapped() and the others have this value for what isn't there
    const kInvalidStat: f64 = 0.0;
    let final_data = pssm.pssm.final_data.as_ref();
    let lambda = (final_data.and_then(|d| d.lambda_ungapped).unwrap_or(kInvalidStat), final_data.map_or(kInvalidStat, |d| d.lambda));
    let k = (final_data.and_then(|d| d.kappa_ungapped).unwrap_or(kInvalidStat), final_data.map_or(kInvalidStat, |d| d.kappa));
    let h = (final_data.and_then(|d| d.h_ungapped).unwrap_or(kInvalidStat), final_data.map_or(kInvalidStat, |d| d.h));
    Ok(CBlastAncillaryData::new(lambda, k, h, 0, true))
}

/// Turns composition based statistics off if a domain database has no file with frequency ratios.
pub fn check_for_freq_ratio_file(rps_dbname: &string, opt_handle: &CBlastOptionsHandle, is_rpsblast: bool) -> Result<(), CException> {
    let options = opt_handle.set_options();
    if options.get_composition_based_stats() == eNoCompositionBasedStats {
        return Ok(());
    }
    let mut db = Vec::new();
    NStr::split(rps_dbname, b" ", &mut db, 0)?;
    let mut failed_db: Vec<string> = Vec::new();
    for name in &db {
        let mut dbpath = Vec::new();
        if let Err(e) = CSeqDB::find_volume_paths_of(name, ESeqType::eProtein, &mut dbpath, None, true, true) {
            if !e.is_a("CSeqDBException") {
                return Err(e);
            }
            return Err(e.rethrow(file!(), line!(), "CBlastException", CBlastException::eRpsInit, "eRpsInit", "Cannot retrieve path to RPS database".into()));
        }
        let path = dbpath.into_iter().next().unwrap_or_default();
        if !CFile::new(&STR!(path, ".freq")).exists() {
            failed_db.push(name.clone());
        }
    }
    if !failed_db.is_empty() {
        options.set_composition_based_stats(eNoCompositionBasedStats)?;
        let prog_str = if is_rpsblast { "RPSBLAST" } else { "DELTABLAST" };
        let all_failed = NStr::join(&failed_db, b", ");
        err_post(eDiag_Warning, &STR!(all_failed, " contain(s) no freq ratios needed for composition-based statistics.\n", prog_str, " will be run without composition-based statistics."));
    }
    Ok(())
}

/// Whether there is nothing but white space. A stream without positions, such as a pipe, isn't looked at.
pub fn is_istream_empty(r#in: &mut CNcbiIstream) -> bool {
    r#in.is_seekable() && r#in.is_blank()
}

/// The command line, with a space after each argument
pub fn get_cmdline_args(a: &[string]) -> string {
    a.iter().flat_map(|arg| arg.iter().copied().chain([b' '])).collect()
}

/// Whether the format writes files of its own, which the name of the output file is the base of
pub fn use_xinclude(f: &CFormattingArgs, s: &[u8]) -> Result<bool, CException> {
    let fmt = f.get_formatted_output_choice();
    if fmt == eXml2 || fmt == eJson {
        if s == b"-" {
            let f_str = if fmt == eXml2 { "14." } else { "13." };
            NCBI_THROW!(CInputException, eEmptyUserInput, STR!("Please provide a file name for outfmt ", f_str));
        }
        return Ok(true);
    }
    Ok(false)
}

pub fn get_subject_file(args: &CArgs) -> Result<string, CException> {
    if args.is_set(kArgSubject) { args.get(kArgSubject)?.as_string().cloned() } else { Ok(string::new()) }
}

/// With the archive format, prints the messages as an archive.
pub fn print_error_archive(a: &CArgs, msg: &[CBlast4_error]) {
    let print = || -> Result<(), CException> {
        let format = NStr::string_to_int(&NStr::truncate_spaces(a.get(ncbi_toolkit::objtools::align_format::format_flags::kArgOutputFormat)?.as_string()?), 0, 10)?;
        if format == eArchiveFormat {
            let info = CBlast4_get_request_info_request { request_id: b"Error".to_vec(), ..Default::default() };
            let archive = CBlast4_archive {
                request: CBlast4_request { body: CBlast4_request_body::e_Get_request_info(info), ..Default::default() },
                messages: Some(msg.to_vec()),
                ..Default::default()
            };
            CBlastFormat::print_archive(&archive, &a.get(kArgOutput)?.as_output_file(0)?)?;
        }
        Ok(())
    };
    let _ = print();
}

/// Clean up formatter scope and release. The original gives memory back to the system, with the GNU library only.
pub fn query_batch_cleanup() {}

pub fn log_query_info(report: &mut CBlastUsageReport, q_info: &CBlastInput) {
    report.add_param(EUsageParams::eTotalQueryLength, &q_info.get_total_length_processed());
    report.add_param(EUsageParams::eNumQueries, &q_info.get_num_seqs_processed());
}

pub fn log_blast_options(report: &mut CBlastUsageReport, opt: &CBlastOptions) {
    let prog_type = opt.get_program_type();
    report.add_param(EUsageParams::eProgram, &blast_program_name_from_type(prog_type));
    report.add_param(EUsageParams::eEvalueThreshold, &opt.get_evalue_threshold());
    report.add_param(EUsageParams::eHitListSize, &opt.get_hitlist_size());
    if unsafe { blast_program_is_nucleotide(prog_type) } == 0 {
        report.add_param(EUsageParams::eCompBasedStats, &(opt.get_composition_based_stats() as i32));
    }
}

pub fn log_cmd_options(report: &mut CBlastUsageReport, args: &dyn IBlastAppArgs) -> Result<(), CException> {
    if let Some(search_db) = args.get_blast_database_args().borrow().get_search_database() {
        let db = search_db.get_seq_db()?;
        let mut db_name = db.get_db_name_list().clone();
        if let Some(off) = db_name.iter().rposition(|&c| c == b'/') {
            db_name.drain(..off + 1);
        }
        report.add_param(EUsageParams::eDBName, &db_name);
        report.add_param(EUsageParams::eDBLength, &(db.get_total_length() as i64));
        report.add_param(EUsageParams::eDBNumSeqs, &db.get_num_seqs());
        report.add_param(EUsageParams::eDBDate, &db.get_date()?);
    }
    report.add_param(EUsageParams::eOutputFmt, &args.get_formatting_args().borrow().get_formatted_output_choice());
    Ok(())
}

pub fn get_mt_by_queries_batch_size(p: EProgram, _num_threads: i32, task: &[u8]) -> Result<i32, CException> {
    let mut batch_size = match std::env::var_os("BLAST_MT_QUERY_BATCH_SIZE") {
        Some(mt_query_batch_env) => NStr::string_to_int(mt_query_batch_env.as_bytes(), 0, 10)?,
        None => get_query_batch_size(p, false, false, true, b"", false)?,
    };
    if task == b"blastx-fast" {
        batch_size *= 2;
    }
    Ok(batch_size)
}

pub fn mt_by_queries_dbsize_warning(length_limit: i64, is_db_protein: bool) {
    err_post(
        eDiag_Warning,
        &STR!(
            "This database is probably too large to benefit from -mt_mode=1. We suggest using -mt_mode=1 only if the database is less than ",
            NStr::int_to_string_with_commas(length_limit),
            if is_db_protein { " residues " } else { " bases " },
            "or if the search is limited by an option such as -taxids, -taxidlist or -gilist."
        ),
    );
}

pub fn check_mt_by_queries_query_size(prog: EProgram, batch_size: i32) {
    let p = e_program_to_e_blast_program_type(prog);
    err_post(
        eDiag_Warning,
        &STR!(
            "This set of queries is too small to fully benefit from the -mt_mode=1 option. The total number of letters should be at least ",
            batch_size.to_string(),
            if unsafe { blast_query_is_protein(p) } != 0 { " residues" } else { " bases" },
            " per thread, and there should be at least one query of this length per thread."
        ),
    );
}

pub const BLAST_EXIT_SUCCESS: i32 = 0;
/// Error in query sequence(s) or options
pub const BLAST_INPUT_ERROR: i32 = 1;
/// Error in BLAST database
pub const BLAST_DATABASE_ERROR: i32 = 2;
/// Error in the engine
pub const BLAST_ENGINE_ERROR: i32 = 3;
/// Out of memory
pub const BLAST_OUT_OF_MEMORY: i32 = 4;
/// Network error encountered
pub const BLAST_NETWORK_ERROR: i32 = 5;
/// Output error
pub const BLAST_OUTPUT_ERROR: i32 = 6;
/// Unknown error
pub const BLAST_UNKNOWN_ERROR: i32 = 255;

/// `CATCH_ALL(exit_code)`: Standard catch statement for all BLAST command line programs
pub fn catch_all(e: &CException, exit_code: &mut i32) {
    let log = |what: &str, msg: &[u8]| log_post(eDiag_Error, &STR!(what, msg));
    let msg = &e.get_msg()[..];
    let has = |text: &[u8]| msg.windows(text.len()).any(|w| w == text);
    // the order of the original's `catch`es
    const CATCHES: [&str; 11] = ["CInvalidDataException", "CInputException", "CArgException", "CObjReaderParseException", "CSeqDBException", "CDbIndex_Exception", "CIndexedDbException", "CWriteDBException", "CBlastException", "CBlastSystemException", "CIOException"];
    *exit_code = match if e.is_std() { e.class } else { e.catch_class(&CATCHES) } {
        "CInvalidDataException" => {
            log("BLAST options error: ", msg);
            BLAST_INPUT_ERROR
        }
        "CInputException" => {
            log("BLAST query/options error: ", msg);
            log("Please refer to the BLAST+ user manual.", b"");
            BLAST_INPUT_ERROR
        }
        "CArgException" => {
            log("Command line argument error: ", msg);
            BLAST_INPUT_ERROR
        }
        "CObjReaderParseException" => {
            log("BLAST query error: ", msg);
            BLAST_INPUT_ERROR
        }
        "CSeqDBException" => {
            if e.m_err_code == CSeqDBException::eTooManyOpenFiles {
                log("BLAST Database error: ", b"Too many open files, please raise the open file limit");
            } else if e.m_err_code == CSeqDBException::eMemoryMappingFailure {
                let sep = if msg.is_empty() { "" } else { " - " };
                log("BLAST Database error: Database memory map file error", &STR!(sep, msg));
            } else {
                log("BLAST Database error: ", msg);
            }
            BLAST_DATABASE_ERROR
        }
        "CDbIndex_Exception" | "CIndexedDbException" => {
            log("Indexed BLAST database error: ", msg);
            BLAST_DATABASE_ERROR
        }
        "CWriteDBException" => {
            log("BLAST Database creation error: ", msg);
            BLAST_INPUT_ERROR
        }
        "CBlastException" => {
            if e.is("CBlastException", CBlastException::eInvalidOptions) {
                log("BLAST options error: ", msg);
                BLAST_INPUT_ERROR
            } else if has(b"Out of memory") || has(b"Failed to allocate") {
                log("BLAST ran out of memory: ", msg);
                BLAST_OUT_OF_MEMORY
            } else {
                log("BLAST engine error: ", msg);
                BLAST_ENGINE_ERROR
            }
        }
        "CBlastSystemException" => {
            if e.m_err_code == CBlastSystemException::eOutOfMemory {
                log("BLAST ran out of memory: ", msg);
                BLAST_OUT_OF_MEMORY
            } else if e.m_err_code == CBlastSystemException::eNetworkError {
                log("Network error: ", msg);
                BLAST_NETWORK_ERROR
            } else {
                log("System error: ", msg);
                BLAST_UNKNOWN_ERROR
            }
        }
        // Only the first of them is reported. The other one is made from it, and has no code of its class.
        "CIOException" if e.is("CIOException", CIOException::eFlush) => {
            log("BLAST failed to write output: ", msg);
            BLAST_OUTPUT_ERROR
        }
        "CIOException" => return,
        "std::ios::failure" => {
            log("BLAST failed to write output", b"");
            BLAST_OUTPUT_ERROR
        }
        _ => {
            log("Error: ", &e.what());
            BLAST_UNKNOWN_ERROR
        }
    };
}

/// `CBlastpNodeArgs::m_OutputStream` and those of the other nodes: the output, which is kept until those before it are written
#[derive(Clone, Default)]
pub struct COutputStrStream(pub Arc<std::sync::Mutex<string>>);

impl std::io::Write for COutputStrStream {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.lock().unwrap_or_else(|e| e.into_inner()).extend_from_slice(buf);
        Ok(buf.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
