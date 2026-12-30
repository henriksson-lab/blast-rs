//! app/blastdb/makeclusterdb: makes a database of the reference sequences of clusters, which have the taxids of all members.
//!
//! The metadata file is left out, as in the original without `METADATA_CLUSTERDB`; so `-metadata_output_prefix` does nothing.
//!
//! If two clusters have the same reference sequence, the original stops with an error about duplicate ids, and so does this. The files
//! left behind can differ: the sequence before has the taxids of the second cluster also there, as its header is a shared object.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::cmdline_flags::{kArgDb, kArgDbTitle, kArgDbType};
use crate::app::blast::blast_app_util::catch_all;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::EType::*;
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiOstream, ncbi_getline};
use ncbi_toolkit::corelib::ncbitime::{CStopWatch, EStart};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::blastdb::eBlast_filter_program_other;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType, TSequenceRanges};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbblob::CBlastDbBlob;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::objtools::blast::seqdb_writer::build_db::*;
use ncbi_toolkit::objtools::blast::seqdb_writer::multisource_util::TIdToLeafs;
use ncbi_toolkit::objtools::blast::seqdb_writer::writedb::CMaskedRangesVector;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::cell::{Cell, OnceCell, RefCell};
use std::collections::{BTreeMap, BTreeSet};
use std::rc::{Rc, Weak};
use std::sync::Arc;

/// `CSeqDBExpert`; its functions are in `CSeqDB`
type CSeqDBExpert = CSeqDB;

/// `blast::CInvalidDataException`
struct CInvalidDataException;
impl CInvalidDataException {
    const eInvalidInput: i32 = 0;
}

/// A sequence of a cluster
#[allow(dead_code)]
struct CClusterSeq {
    /// The original counts this reference also, so that the clusters are never freed.
    m_Cluster: Weak<CCluster>,
    m_Id: string,
    m_IsRefSeq: bool,
    m_Oid: Cell<TOid>,
}

#[allow(dead_code)]
impl CClusterSeq {
    fn new(cluster: &Rc<CCluster>, id: &string, is_refseq: bool) -> Self {
        CClusterSeq { m_Cluster: Rc::downgrade(cluster), m_Id: id.clone(), m_IsRefSeq: is_refseq, m_Oid: Cell::new(0) }
    }
    fn get_cluster(&self) -> Option<Rc<CCluster>> {
        self.m_Cluster.upgrade()
    }
    fn get_id(&self) -> &string {
        &self.m_Id
    }
    fn is_ref_seq(&self) -> bool {
        self.m_IsRefSeq
    }
    fn set_oid(&self, oid: i64) {
        self.m_Oid.set(oid as TOid);
    }
    fn get_oid(&self) -> i64 {
        self.m_Oid.get() as i64
    }
}

/// A cluster: its reference sequence and other members
struct CCluster {
    m_ClusterId: u32,
    m_RefSeq: OnceCell<Rc<CClusterSeq>>,
    m_MemSeqs: RefCell<Vec<Rc<CClusterSeq>>>,
}

#[allow(dead_code)]
impl CCluster {
    fn new(cluster_id: u32) -> Self {
        CCluster { m_ClusterId: cluster_id, m_RefSeq: OnceCell::new(), m_MemSeqs: RefCell::new(Vec::new()) }
    }
    fn get_cluster_id(&self) -> u32 {
        self.m_ClusterId
    }
    fn get_ref_seq(&self) -> Option<&Rc<CClusterSeq>> {
        self.m_RefSeq.get()
    }
    fn get_ref_seq_id(&self) -> &[u8] {
        self.m_RefSeq.get().map_or(b"", |r| r.get_id())
    }
    fn set_ref_seq(&self, r: Rc<CClusterSeq>) {
        let _ = self.m_RefSeq.set(r);
    }
    fn get_mem_seqs(&self) -> std::cell::Ref<'_, Vec<Rc<CClusterSeq>>> {
        self.m_MemSeqs.borrow()
    }
    fn add_mem_seq(&self, m: Rc<CClusterSeq>) {
        self.m_MemSeqs.borrow_mut().push(m);
    }
    fn get_ref_seq_oid(&self) -> i64 {
        self.m_RefSeq.get().map_or(-1, |r| r.get_oid())
    }
}

/// The reference sequences as a raw sequence source
struct CClusterDBSource<'c> {
    m_Source: Arc<CSeqDBExpert>,
    m_Clusters: &'c [Rc<CCluster>],
    m_CurrentCluster: usize,

    m_Blobs: Vec<CBlastDbBlob>,
    m_ColumnIds: Vec<i32>,
    m_ColumnNames: Vec<string>,
    m_MaskIds: Vec<i32>,
    m_MaskIdMap: BTreeMap<i32, i32>,
}

impl<'c> CClusterDBSource<'c> {
    fn new(source: Arc<CSeqDBExpert>, clusters: &'c [Rc<CCluster>], outdb: &mut CBuildDatabase) -> Result<Self, CException> {
        // Process mask meta data
        let mut mask_ids = Vec::new();
        let mut mask_id_map = BTreeMap::new();
        source.get_available_mask_algorithms(&mut mask_ids)?;
        for &algo_id in &mask_ids {
            let mut algo = Default::default();
            let (mut algo_opts, mut algo_name) = (string::new(), string::new());
            source.get_mask_algorithm_details_program(algo_id, &mut algo, &mut algo_name, &mut algo_opts)?;
            if algo != eBlast_filter_program_other {
                algo_name.extend_from_slice(algo_id.to_string().as_bytes());
            }
            mask_id_map.insert(algo_id, outdb.register_masking_algorithm(algo, &algo_opts, &algo_name)?);
        }

        // Process columns
        let mut column_names = Vec::new();
        let mut column_ids = Vec::new();
        source.list_columns(&mut column_names)?;
        for name in &column_names {
            column_ids.push(source.get_column_id(name)?);
        }

        // Those not found come first.
        let mut current_cluster = 0;
        while current_cluster < clusters.len() {
            if clusters[current_cluster].get_ref_seq_oid() >= 0 {
                break;
            }
            log_post(eDiag_Warning, &STR!(clusters[current_cluster].get_ref_seq_id(), " not in source db"));
            current_cluster += 1;
        }
        if current_cluster == clusters.len() {
            NCBI_THROW!(CSeqDBException, eArgErr, "No valid cluster");
        }

        Ok(CClusterDBSource {
            m_Source: source,
            m_Clusters: clusters,
            m_CurrentCluster: current_cluster,
            m_Blobs: Vec::new(),
            m_ColumnIds: column_ids,
            m_ColumnNames: column_names,
            m_MaskIds: mask_ids,
            m_MaskIdMap: mask_id_map,
        })
    }
}

impl IRawSequenceSource for CClusterDBSource<'_> {
    fn get_next<'a>(
        &'a mut self,
        sequence: &mut &'a [u8],
        ambiguities: &mut &'a [u8],
        deflines: &mut Option<CBlast_def_line_set>,
        mask_range: &mut CMaskedRangesVector,
        column_ids: &mut Vec<i32>,
        column_blobs: &mut Vec<&'a [u8]>,
    ) -> Result<bool, CException> {
        if self.m_CurrentCluster >= self.m_Clusters.len() {
            return Ok(false);
        }

        let cluster = &self.m_Clusters[self.m_CurrentCluster];
        let mut ref_oid = cluster.get_ref_seq_oid() as TOid;
        if !self.m_Source.check_or_find_oid(&mut ref_oid)? {
            return Ok(false);
        }
        if ref_oid as i64 != cluster.get_ref_seq_oid() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Oid not found");
        }

        let mut seq_ptr = std::ptr::null();
        let (mut slength, mut alength) = (0, 0);
        self.m_Source.get_raw_seq_and_ambig(ref_oid, Some(&mut seq_ptr), Some(&mut slength), Some(&mut alength))?;

        // As in the original, the sequence is given back below, but the caller still uses it: the file stays mapped.
        unsafe {
            *sequence = std::slice::from_raw_parts(seq_ptr, slength as usize);
            *ambiguities = std::slice::from_raw_parts(seq_ptr.add(slength as usize), alength as usize);
        }

        // Process deflines: the one of the reference id, with the taxids of all in the cluster
        let ref_defline_set = self.m_Source.get_hdr(ref_oid)?;
        let mut ref_deflines = CBlast_def_line_set::clone(deref(ref_defline_set.as_ref())?);
        let mut taxids: BTreeSet<TTaxId> = BTreeSet::new();
        let mut bf = None;
        let ref_seq = cluster.get_ref_seq().unwrap();
        let ref_seqid = CSeq_id::from_string(ref_seq.get_id(), CSeq_id::fParse_AnyRaw)?;
        let mut ref_ts: BTreeSet<TTaxId> = BTreeSet::new();
        for (i, itr) in ref_deflines.iter().enumerate() {
            let ts = itr.get_tax_ids();
            taxids.extend(&ts);
            for seqid in &itr.seqid {
                if ref_seqid.r#match(seqid) {
                    bf = Some(i);
                    ref_ts.extend(&ts);
                    break;
                }
            }
        }
        debug_assert!(bf.is_some());

        let mem_seqs = cluster.get_mem_seqs();
        if !mem_seqs.is_empty() {
            let mut mem_oids: Vec<TOid> = Vec::new();
            for mem_seq in mem_seqs.iter() {
                let mem_oid = mem_seq.get_oid();
                if mem_oid < 0 {
                    log_post(eDiag_Warning, &STR!(mem_seq.get_id(), " not in source db"));
                    continue;
                }
                mem_oids.push(mem_oid as TOid);
            }
            mem_oids.sort_unstable();
            let mut mem_ts = BTreeSet::new();
            self.m_Source.get_tax_ids_for_oids(&mem_oids, &mut mem_ts)?;
            taxids.extend(mem_ts);
        }
        let diff_ts: Vec<TTaxId> = taxids.difference(&ref_ts).copied().collect();
        if !diff_ts.is_empty() {
            let bf = deref(bf.map(|i| &mut ref_deflines.0[i]))?;
            let mut leaf_ts: BTreeSet<TTaxId> = diff_ts.into_iter().collect();
            leaf_ts.extend(bf.get_leaf_tax_ids());
            bf.set_leaf_tax_ids(&leaf_ts);
            self.m_Source.set_cached_hdr(ref_oid, Arc::new(ref_deflines.clone()))?;
        }
        let bf = ref_deflines.0.swap_remove(*deref(bf.as_ref())?);
        *deflines = Some(CBlast_def_line_set(vec![bf]));

        // Process masks
        for algo_id in &self.m_MaskIds {
            let mut ranges = TSequenceRanges::new();
            self.m_Source.get_mask_data(ref_oid, *algo_id, &mut ranges)?;

            let mut mask_data = SBlastDbMaskData { algorithm_id: self.m_MaskIdMap[algo_id], ..Default::default() };
            for range in ranges.iter() {
                mask_data.offsets.push((range.first, range.second));
            }
            mask_range.0.push(mask_data);
        }

        // The column IDs will be the same each time; another approach is to only send back the IDs for those columns that are non-empty.
        *column_ids = self.m_ColumnIds.clone();
        self.m_Blobs.resize_with(column_ids.len(), || CBlastDbBlob::new(0));
        for (id, blob) in column_ids.iter().zip(&mut self.m_Blobs) {
            self.m_Source.get_column_blob(*id, ref_oid, blob)?;
        }
        column_blobs.extend(self.m_Blobs.iter().map(|b| b.str()));

        self.m_Source.ret_sequence(&mut seq_ptr);
        self.m_CurrentCluster += 1;

        Ok(true)
    }

    fn get_column_names(&mut self, names: &mut Vec<string>) -> Result<(), CException> {
        *names = self.m_ColumnNames.clone();
        Ok(())
    }

    fn get_column_id(&mut self, name: &string) -> Result<i32, CException> {
        self.m_Source.get_column_id(name)
    }

    fn get_column_meta_data(&mut self, id: i32) -> Result<BTreeMap<string, string>, CException> {
        self.m_Source.get_column_meta_data(id).cloned()
    }
}

/// The application class
struct CMakeClusterDBApp {
    m_LogFile: Option<CNcbiOstream>,
    m_DB: Option<CBuildDatabase>,
    m_SourceDB: Option<Arc<CSeqDBExpert>>,
    m_Clusters: Vec<Rc<CCluster>>,
    m_ClusterSeqs: Vec<Rc<CClusterSeq>>,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

impl Drop for CMakeClusterDBApp {
    fn drop(&mut self) {
        let t = self.m_StopWatch.elapsed();
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &t);
    }
}

/// Command line flag to represent the input
const kInput: &str = "in";
/// Command line flag to represent the output
const kOutput: &str = "out";

/// Converts a `u64` into a human readable string, as the original does: its loop doesn't stop at the right modifier.
fn uint8_to_string_data_size(mut v: u64, minprec: u32) -> string {
    const kMods: &[u8] = b"KMGTPEZY";

    for _ in kMods {
        if v < minprec as u64 * 1024 {
            v /= 1024;
        }
    }
    // the modifier after the last one is nothing
    format!("{v}B").into_bytes()
}

impl CMakeClusterDBApp {
    fn new() -> Result<Self, CException> {
        let mut app = CMakeClusterDBApp {
            m_LogFile: None,
            m_DB: None,
            m_SourceDB: None,
            m_Clusters: Vec::new(),
            m_ClusterSeqs: Vec::new(),
            m_UsageReport: CBlastUsageReport::new()?,
            m_StopWatch: CStopWatch::new(EStart::eStart),
        };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
            app.m_UsageReport.add_param(EUsageParams::eProgram, "makeclusterdb");
        }
        Ok(app)
    }

    /// Reads the clusters: lines with the reference id, the id of a member and more.
    fn x_process_input_file(&mut self, input_file: &string) -> Result<(), CException> {
        let mut input_stream = CNcbiIstream::ifstream(input_file);
        let mut line = string::new();
        let mut current_cluster: Option<Rc<CCluster>> = None;
        let mut cluster_id = 0;
        while !input_stream.fail() {
            ncbi_getline(&mut input_stream, &mut line, b'\n');
            if line.iter().all(|c| *c == b' ') {
                continue;
            }
            let mut cols: Vec<string> = Vec::new();
            NStr::split(&line, b" \t", &mut cols, 0)?;
            if cols.len() < 3 {
                continue;
            }
            let ref_id = &cols[0];
            let cluster = match &current_cluster {
                Some(c) if c.get_ref_seq_id() == ref_id => c.clone(),
                _ => {
                    let c = Rc::new(CCluster::new(cluster_id));
                    cluster_id += 1;
                    let r_seq = Rc::new(CClusterSeq::new(&c, ref_id, true));
                    c.set_ref_seq(r_seq.clone());
                    self.m_Clusters.push(c.clone());
                    self.m_ClusterSeqs.push(r_seq);
                    current_cluster = Some(c.clone());
                    c
                }
            };
            let mem_id = &cols[1];
            if ref_id != mem_id {
                let m = Rc::new(CClusterSeq::new(&cluster, mem_id, false));
                cluster.add_mem_seq(m.clone());
                self.m_ClusterSeqs.push(m);
            }
        }
        log_post(eDiag_Info, &STR!("Num of Reference Seqs: ", cluster_id.to_string()));
        log_post(eDiag_Info, &STR!("Num of Cluster Seqs: ", self.m_ClusterSeqs.len().to_string()));
        // `SortClusterSeqs`; equal ones get the same OID
        self.m_ClusterSeqs.sort_by(|a, b| a.get_id().cmp(b.get_id()));
        Ok(())
    }

    fn x_process_input_data(&mut self, source_db: &string, is_protein: bool) -> Result<(), CException> {
        let mut accs: Vec<string> = Vec::with_capacity(self.m_ClusterSeqs.len());
        let mut oids: Vec<TOid> = Vec::with_capacity(self.m_ClusterSeqs.len());
        let seq_type = if is_protein { ESeqType::eProtein } else { ESeqType::eNucleotide };
        let source = Arc::new(CSeqDBExpert::new(source_db, seq_type, None, None)?);
        self.m_SourceDB = Some(source.clone());
        for itr in &self.m_ClusterSeqs {
            accs.push(itr.get_id().clone());
        }
        source.accessions_to_oids(&accs, &mut oids)?;
        if oids.len() != self.m_ClusterSeqs.len() {
            NCBI_THROW!(CSeqDBException, eArgErr, " Accessions to Oids look up error");
        }
        for (seq, oid) in self.m_ClusterSeqs.iter().zip(&oids) {
            seq.set_oid(*oid as i64);
        }
        // `SortCluster`. The order of clusters with the same OID isn't defined in the original.
        self.m_Clusters.sort_by_key(|c| c.get_ref_seq_oid());
        Ok(())
    }

    fn x_build_database(&mut self, args: &CArgs) -> Result<(), CException> {
        // Get arguments to the CBuildDatabase constructor.
        let is_protein = args.get(kArgDbType)?.as_string()? == b"prot";

        // 1. database name option if present
        // 2. else, input file name
        let out_dbname = args.get(if args.get(kOutput)?.has_value() { kOutput } else { kInput })?.as_string()?;

        // 1. title option if present
        // 2. otherwise, "Cluster" and the source database
        let title = if args.get(kArgDbTitle)?.has_value() { args.get(kArgDbTitle)?.as_string()?.clone() } else { STR!("Cluster ", args.get(kArgDb)?.as_string()?) };

        let logfile = args.get("logfile")?;
        let logfile = if logfile.has_value() { logfile.as_output_file(0)? } else { CNcbiOstream::cout().clone() };
        self.m_LogFile = Some(logfile.clone());

        self.x_process_input_file(args.get(kInput)?.as_string()?)?;
        self.x_process_input_data(args.get(kArgDb)?.as_string()?, is_protein)?;

        let long_seqids = true;
        let limit_defline = false;
        let db = self.m_DB.insert(CBuildDatabase::new(out_dbname, &title, is_protein, false, true, false, &logfile, long_seqids, eBDB_Version5, limit_defline, 0, true)?);

        if args.get("verbose")?.has_value() {
            db.set_verbosity(true);
        }

        // Max file size
        let bytes = NStr::string_to_uint8_data_size(args.get("max_file_sz")?.as_string()?, 0)?;
        const MAX_VOL_FILE_SIZE: u64 = 0x100000000;
        if bytes >= MAX_VOL_FILE_SIZE {
            NCBI_THROW!(CInvalidDataException, eInvalidInput, "max_file_sz must be < 4 GiB");
        }
        logfile.write(STR!("Maximum file size: ", uint8_to_string_data_size(bytes, 10), "\n"));
        logfile.flush();

        db.set_max_file_size(bytes);

        // keep the leaf taxids
        db.set_leaf_tax_ids(&TIdToLeafs::new(), true);
        let mut raw = CClusterDBSource::new(self.m_SourceDB.clone().unwrap(), &self.m_Clusters, db)?;
        db.add_sequences_raw(&mut raw)?;
        db.end_build(false)?;
        Ok(())
    }

    fn x_add_cmd_options(&mut self, args: &CArgs) {
        if let Ok(arg) = args.get(kArgDbType)
            && arg.has_value()
            && let Ok(dbtype) = arg.as_string()
        {
            self.m_UsageReport.add_param(EUsageParams::eSeqType, dbtype);
        }
    }
}

impl CNcbiApplication for CMakeClusterDBApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), STR!("Application to create BLAST databases, version ", blast_version_print()), 78);

        arg_desc.set_current_group("Input options");
        arg_desc.add_default_key(kInput, "input_file", "Input file", eInputFile, "-")?;
        arg_desc.add_default_key(kArgDb, "source_db", "Source DB", eString, "nr")?;
        arg_desc.add_default_key(kArgDbType, "molecule_type", "Molecule type of target db", eString, "prot")?;
        arg_desc.set_constraint(kArgDbType, CArgAllow_Strings::new(&["nucl", "prot"]))?;

        arg_desc.set_current_group("Configuration options");
        arg_desc.add_optional_key(kArgDbTitle, "database_title", "Title for BLAST database\n", eString)?;

        arg_desc.set_current_group("Output options");
        arg_desc.add_optional_key(kOutput, "database_name", "Name of BLAST database to be created\n", eString)?;
        arg_desc.add_default_key("max_file_sz", "number_of_bytes", "Maximum file size for BLAST database files", eString, "3GB")?;
        arg_desc.add_optional_key("metadata_output_prefix", "", "Path prefix for location of database files in metadata", eString)?;
        arg_desc.add_optional_key_flags("logfile", "File_Name", "File to which the program log should be redirected", eOutputFile, CArgDescriptions::fAppend)?;
        arg_desc.add_flag("verbose", "Produce verbose output", true)?;

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"makeclusterdb");

        let mut status = 0;
        if let Err(e) = self.x_build_database(args) {
            catch_all(&e, &mut status);
        }

        self.x_add_cmd_options(args);
        self.m_UsageReport.add_param(EUsageParams::eExitStatus, &status);
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CMakeClusterDBApp::new());
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
