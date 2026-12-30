//! app/blastdb/blastdbcp: performs a (deep) copy of a subset of a BLAST database.
//!
//! `Exit()` of the original only detaches the stream of the messages.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::blastinput::blast_input::CInputException;
use crate::algo::blast::blastinput::cmdline_flags::{kArgDb, kArgDbTitle, kArgDbType, kArgGiList, kArgOutput, kArgSeqIdList};
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiargs::{EDependency::*, EType::*};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CFile;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::ncbitime::{CStopWatch, EStart};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::r#impl::seqdbvol::extract_blast_defline;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType, delete_blast_db, parse_molecule_type_string};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::objtools::blast::seqdb_writer::build_db::*;
use ncbi_toolkit::objtools::blast::seqdb_writer::criteria::{EMembershipBit, ePDB, eREFSEQ, eSWISSPROT};
use ncbi_toolkit::objtools::blast::seqdb_writer::multisource_util::{TIdToLeafs, TLinkoutMap};
use ncbi_toolkit::{NCBI_THROW, STR};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// `CSeqDBExpert`; its functions are in `CSeqDB`
type CSeqDBExpert = CSeqDB;

/// `blast::CInvalidDataException`
struct CInvalidDataException;
impl CInvalidDataException {
    const eInvalidInput: i32 = 0;
}

const kTargetOnly: &str = "target_only";
const kMembershipBits: &str = "membership_bits";
const kCopyOnly: &str = "copy_only";

/// The application class
struct BlastdbCopyApplication {
    /// Membership bits by name
    m_MembershipMap: BTreeMap<string, EMembershipBit>,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

impl Drop for BlastdbCopyApplication {
    fn drop(&mut self) {
        let t = self.m_StopWatch.elapsed();
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &t);
    }
}

/// The sequences of a list of ids, the last one first
struct CBlastDbBioseqSource {
    m_Bioseqs: Vec<Arc<CBioseq>>,
    m_Oids2Copy: BTreeSet<i32>,
    m_MembershipBits: TLinkoutMap,
    m_LeafTaxids: TIdToLeafs,
}

impl CBlastDbBioseqSource {
    fn new(blastdb: &CSeqDBExpert, gilist: &CSeqDBGiList, idtype: EIdType, copy_membership_bits: bool, copy_leaf_taxids: bool) -> Result<Self, CException> {
        let mut r = CBlastDbBioseqSource { m_Bioseqs: Vec::new(), m_Oids2Copy: BTreeSet::new(), m_MembershipBits: TLinkoutMap::new(), m_LeafTaxids: TIdToLeafs::new() };
        let mut total_timer = CStopWatch::new(EStart::eStop);
        let mut bioseq_timer = CStopWatch::new(EStart::eStop);
        let mut memb_timer = CStopWatch::new(EStart::eStop);
        let mut leaf_timer = CStopWatch::new(EStart::eStop);

        total_timer.start();
        let num_seqs = if idtype == EIdType::eSiList { gilist.get_num_sis() } else { gilist.get_num_gis() };
        for i in 0..num_seqs {
            let mut oid = 0;
            if !Self::x_get_oid_from_seq_id(blastdb, gilist, idtype, i, &mut oid)? {
                // not found on source BLASTDB, skip
                continue;
            }
            if !r.m_Oids2Copy.insert(oid) {
                // don't add the same OID twice to avoid duplicates
                continue;
            }
            bioseq_timer.start();
            let Some(bs) = blastdb.get_bioseq(oid, ZERO_GI, None)? else {
                bioseq_timer.stop();
                continue;
            };
            let bs = Arc::new(bs);
            r.m_Bioseqs.push(bs.clone());
            bioseq_timer.stop();

            let front = |bdl: &CBlast_def_line| bdl.seqid[0].as_fasta_string();
            if copy_membership_bits {
                memb_timer.start();
                let hdr = extract_blast_defline(bs.descr.as_ref())?;
                for bdl in deref(hdr.as_ref())?.iter() {
                    if let Some(&memb_bits) = bdl.memberships.as_ref().and_then(|m| m.first()) {
                        if memb_bits == 0 {
                            continue;
                        }
                        r.m_MembershipBits.entry(memb_bits).or_default().push(front(bdl));
                    }
                }
                memb_timer.stop();
            }
            if copy_leaf_taxids {
                leaf_timer.start();
                let hdr = extract_blast_defline(bs.descr.as_ref())?;
                for bdl in deref(hdr.as_ref())?.iter() {
                    let leafs = bdl.get_leaf_tax_ids();
                    r.m_LeafTaxids.entry(front(bdl)).or_default().extend(leafs);
                }
                leaf_timer.stop();
            }
        }
        total_timer.stop();

        err_post(eDiag_Info, &STR!("Will extract ", r.m_Bioseqs.len().to_string(), " sequences from the source database"));
        err_post(eDiag_Info, &STR!("Processed all input data in ", total_timer.as_smart_string(0)?));
        err_post(eDiag_Info, &STR!("Processed bioseqs in ", bioseq_timer.as_smart_string(0)?));
        err_post(eDiag_Info, &STR!("Processed membership bits in ", memb_timer.as_smart_string(0)?));
        err_post(eDiag_Info, &STR!("Processed leaf taxids in ", leaf_timer.as_smart_string(0)?));
        Ok(r)
    }

    fn get_membership_bits(&self) -> &TLinkoutMap {
        &self.m_MembershipBits
    }

    fn get_leaf_tax_ids(&self) -> &TIdToLeafs {
        &self.m_LeafTaxids
    }

    fn x_get_oid_from_seq_id(blastdb: &CSeqDBExpert, gilist: &CSeqDBGiList, idtype: EIdType, ind: i32, oid: &mut i32) -> Result<bool, CException> {
        if idtype == EIdType::eGiList {
            let elem = gilist.get_gi_oid(ind);
            blastdb.gi_to_oid(elem.gi, oid)
        } else {
            let elem = gilist.get_si_oid(ind);
            let seq_id = CSeq_id::from_string(&elem.si, CSeq_id::fParse_AnyRaw)?;
            blastdb.seqid_to_oid(&seq_id, oid)
        }
    }
}

impl IBioseqSource for CBlastDbBioseqSource {
    fn get_next(&mut self) -> Result<Option<Arc<CBioseq>>, CException> {
        Ok(self.m_Bioseqs.pop())
    }
}

/// All sequences of a database
struct CBlastDbAllBioseqSource {
    m_BlastDb: Arc<CSeqDBExpert>,
    m_Oid: i32,
}

impl IBioseqSource for CBlastDbAllBioseqSource {
    fn get_next(&mut self) -> Result<Option<Arc<CBioseq>>, CException> {
        while self.m_BlastDb.check_or_find_oid(&mut self.m_Oid)? {
            let bs = self.m_BlastDb.get_bioseq(self.m_Oid, ZERO_GI, None)?;
            self.m_Oid += 1;
            if bs.is_some() {
                return Ok(bs.map(Arc::new));
            }
        }
        Ok(None)
    }
}

fn s_has_content(fname: string) -> bool {
    let file = CFile::new(&fname);
    file.exists() && file.get_length() > 0
}

impl BlastdbCopyApplication {
    fn new() -> Result<Self, CException> {
        let mut app = BlastdbCopyApplication { m_MembershipMap: BTreeMap::new(), m_UsageReport: CBlastUsageReport::new()?, m_StopWatch: CStopWatch::new(EStart::eStart) };
        if app.m_UsageReport.is_enabled() {
            let version = app.get_version();
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version);
            app.m_UsageReport.add_param(EUsageParams::eProgram, "blastdbcp");
        }
        Ok(app)
    }

    /// Determine if this BLAST database had its seqids parsed or not
    fn x_should_parse_seq_ids(&self, dbname: &string, seq_type: ESeqType) -> Result<bool, CException> {
        let mut file_paths: Vec<string> = Vec::new();
        CSeqDB::find_volume_paths_of(dbname, seq_type, &mut file_paths, None, true, true)?;
        let type_ = if seq_type == ESeqType::eProtein { "p" } else { "n" };
        let isam_extensions = ["si", "sd", "ni", "nd", "os"];

        for f in &file_paths {
            for ext in isam_extensions {
                if s_has_content(STR!(f, ".", type_, ext)) {
                    return Ok(true);
                }
            }
        }

        // The file of a version 5 database is for all its volumes.
        for f in &file_paths {
            let found = f.iter().rposition(|c| *c == b'.').unwrap_or(f.len());
            if s_has_content(STR!(f[..found], ".", type_, "os")) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Determine if this BLAST database has PIGs
    fn x_should_copy_pigs(&self, dbname: &string, seq_type: ESeqType) -> Result<bool, CException> {
        if ESeqType::eProtein != seq_type {
            return Ok(false);
        }

        let mut file_paths: Vec<string> = Vec::new();
        CSeqDB::find_volume_paths_of(dbname, ESeqType::eProtein, &mut file_paths, None, true, true)?;
        Ok(file_paths.iter().any(|f| s_has_content(STR!(f, ".ppd"))))
    }

    /// The log of the new database: a file, or stderr
    fn x_log_file(args: &CArgs) -> Result<CNcbiOstream, CException> {
        let logfile = args.get("logfile")?;
        if logfile.has_value() { logfile.as_output_file(0) } else { Ok(CNcbiOstream::cerr()) }
    }

    /// Copy the sequences of a list of ids.
    fn x_make_dbw_id_list(&self, args: &CArgs, seq_type: ESeqType, bytes: u64) -> Result<(), CException> {
        let by_seqid = args.get(kArgSeqIdList)?.has_value();
        let idtype = if by_seqid { EIdType::eSiList } else { EIdType::eGiList };
        let seq_list_file = args.get(if by_seqid { kArgSeqIdList } else { kArgGiList })?.as_string()?;
        let gilist = Arc::new(CSeqDBFileGiList::new(seq_list_file, idtype)?);

        let db = args.get(kArgDb)?.as_string()?;
        let target_only = args.get(kTargetOnly)?.as_boolean()?;
        let sourcedb = Arc::new(CSeqDBExpert::new(db, seq_type, target_only.then(|| gilist.clone()), None)?);

        // Were only entries with a certain membership bit requested?
        if args.get(kCopyOnly)?.has_value() {
            let mbit_name = args.get(kCopyOnly)?.as_string()?;
            if let Some(bit) = self.m_MembershipMap.get(mbit_name) {
                sourcedb.set_vols_mem_bit(*bit)?;
            }
        }

        let title = if args.get(kArgDbTitle)?.has_value() {
            args.get(kArgDbTitle)?.as_string()?.clone()
        } else {
            STR!("Copy of '", sourcedb.get_db_name_list(), "': ", sourcedb.get_title()?)
        };

        let copy_pigs = self.x_should_copy_pigs(db, seq_type)?;
        let mut bioseq_source = CBlastDbBioseqSource::new(&sourcedb, &gilist, idtype, args.get(kMembershipBits)?.as_boolean()?, true)?;
        let is_sparse = false;
        let parse_seqids = if idtype == EIdType::eGiList { self.x_should_parse_seq_ids(db, seq_type)? } else { true };
        let use_gi_mask = false;
        let dbver = Self::x_db_version(args, &sourcedb)?;

        let mut timer = CStopWatch::new(EStart::eStop);
        timer.start();
        let mut destdb = CBuildDatabase::new(
            args.get(kArgOutput)?.as_string()?,
            &title,
            seq_type == ESeqType::eProtein,
            is_sparse,
            parse_seqids,
            use_gi_mask,
            &Self::x_log_file(args)?,
            false,
            dbver,
            false,
            0,
            true,
        )?;
        destdb.set_use_remote(false);
        destdb.set_max_file_size(bytes);
        destdb.set_skip_copying_gis(args.get("skip_gis")?.has_value());
        destdb.set_source_db(sourcedb)?;
        destdb.start_build();
        destdb.set_memb_bits(bioseq_source.get_membership_bits(), false)?;
        destdb.set_leaf_tax_ids(bioseq_source.get_leaf_tax_ids(), false);
        destdb.add_sequences(&mut bioseq_source, copy_pigs)?;
        destdb.end_build(false)?;
        timer.stop();
        err_post(eDiag_Info, &STR!("Created BLAST database in ", timer.as_smart_string(0)?));
        Ok(())
    }

    /// The version of the new database: as asked for, or that of the source
    fn x_db_version(args: &CArgs, sourcedb: &CSeqDBExpert) -> Result<EBlastDbVersion, CException> {
        let version = args.get("blastdb_version")?;
        Ok(if version.has_value() {
            if version.as_integer()? == eBDB_Version4 as i32 { eBDB_Version4 } else { eBDB_Version5 }
        } else {
            sourcedb.get_blast_db_version()
        })
    }

    /// Copy the whole database.
    fn x_copy_db(&self, args: &CArgs, seq_type: ESeqType, bytes: u64) -> Result<(), CException> {
        let db = args.get(kArgDb)?.as_string()?;
        let sourcedb = Arc::new(CSeqDBExpert::new(db, seq_type, None, None)?);
        let title = if args.get(kArgDbTitle)?.has_value() { args.get(kArgDbTitle)?.as_string()?.clone() } else { sourcedb.get_title()? };

        let copy_pigs = self.x_should_copy_pigs(db, seq_type)?;
        let mut bioseq_source = CBlastDbAllBioseqSource { m_BlastDb: sourcedb.clone(), m_Oid: 0 };
        let is_sparse = false;
        let parse_seqids = self.x_should_parse_seq_ids(db, seq_type)?;
        let use_gi_mask = false;
        let dbver = Self::x_db_version(args, &sourcedb)?;

        let mut destdb = CBuildDatabase::new(
            args.get(kArgOutput)?.as_string()?,
            &title,
            seq_type == ESeqType::eProtein,
            is_sparse,
            parse_seqids,
            use_gi_mask,
            &Self::x_log_file(args)?,
            false,
            dbver,
            false,
            0,
            true,
        )?;
        destdb.set_use_remote(false);
        destdb.set_max_file_size(bytes);
        destdb.set_skip_copying_gis(args.get("skip_gis")?.has_value());
        destdb.set_source_db(sourcedb)?;
        destdb.start_build();
        // Keep the bits and taxids of the source
        destdb.set_memb_bits(&TLinkoutMap::new(), true)?;
        destdb.set_leaf_tax_ids(&TIdToLeafs::new(), true);
        destdb.add_sequences(&mut bioseq_source, copy_pigs)?;
        destdb.end_build(false)?;
        Ok(())
    }
}

/// `ctime(&now)`
fn s_ctime() -> string {
    let mut buf = [0u8; 64];
    unsafe {
        let now = libc::time(std::ptr::null_mut());
        let s = libc::ctime_r(&now, buf.as_mut_ptr().cast());
        if s.is_null() { string::new() } else { std::ffi::CStr::from_ptr(s).to_bytes().to_vec() }
    }
}

impl CNcbiApplication for BlastdbCopyApplication {
    fn get_version(&self) -> string {
        b"1.0.0".to_vec()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), "Performs a (deep) copy of a subset of a BLAST database", 78);

        arg_desc.set_current_group("BLAST database options");
        arg_desc.add_default_key(kArgDb, "dbname", "Source BLAST database name", eString, "nr")?;
        arg_desc.add_default_key(kArgDbType, "molecule_type", "Molecule type stored in the source BLAST database", eString, "prot")?;
        arg_desc.set_constraint(kArgDbType, CArgAllow_Strings::new(&["nucl", "prot", "guess"]))?;

        arg_desc.set_current_group("Configuration options");
        arg_desc.add_optional_key(
            kArgGiList,
            "input_file",
            "Text or binary gi file to restrict the source BLAST database\nIf text format is provided, it will be converted to binary",
            eInputFile,
        )?;
        arg_desc.add_optional_key(kArgSeqIdList, "input_file", "Text sequence id or accession file to restrict the source BLAST database", eInputFile)?;
        arg_desc.set_dependency(kArgSeqIdList, eExcludes, kArgGiList);

        arg_desc.add_optional_key(kArgDbTitle, "database_title", "Title for the output BLAST database", eString)?;
        arg_desc.add_flag(kMembershipBits, "Copy the membership bits", true)?;
        arg_desc.add_flag(kTargetOnly, "Copy only entries specified in GI file", true)?;
        arg_desc.add_optional_key(kCopyOnly, "membership_bit", "Membership bit by which copied entries are filtered", eString)?;
        arg_desc.add_flag("skip_gis", "Do not copy GI data", true)?;
        arg_desc.add_optional_key("blastdb_version", "version", "Version of BLAST database to be created. Default is the same version as source BLAST database", eInteger)?;
        arg_desc.set_constraint("blastdb_version", CArgAllow_Integers::new(eBDB_Version4 as i32, eBDB_Version5 as i32))?;

        // Create the map of membership bit names, and allow only these
        let kSwissprot = "swissprot";
        let kPdb = "pdb";
        let kRefseq = "refseq";
        self.m_MembershipMap.insert(kSwissprot.into(), eSWISSPROT);
        self.m_MembershipMap.insert(kPdb.into(), ePDB);
        self.m_MembershipMap.insert(kRefseq.into(), eREFSEQ);
        arg_desc.set_constraint(kCopyOnly, CArgAllow_Strings::new(&[kSwissprot, kPdb, kRefseq]))?;

        arg_desc.set_current_group("Output options");
        arg_desc.add_optional_key(kArgOutput, "database_name", "Name of the output BLAST database to be created", eString)?;
        arg_desc.add_default_key("max_file_sz", "number_of_bytes", "Maximum file size for the output BLAST database files", eString, "1GB")?;

        app.hide_std_args(CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut retval = 0;

        // For 'output' key, "optional" is a lie: its absence is an error, but not one of the arguments
        if !(args.exist(kArgOutput) && args.get(kArgOutput)?.has_value()) {
            NCBI_THROW!(CInputException, eInvalidInput, STR!("Must specify ", kArgOutput));
        }

        if args.get("logfile")?.has_value() {
            set_diag_post_level(eDiag_Info);
            set_diag_post_flag_all();
            set_diag_post_prefix(b"blastdbcp");
            log_post(eDiag_Info, &STR!([b'-'; 72], "\n", "NEW LOG - ", s_ctime()));
        }

        let bytes = NStr::string_to_uint8_data_size(args.get("max_file_sz")?.as_string()?, 0)?;
        const MAX_VOL_FILE_SIZE: u64 = 0x100000000;
        if bytes >= MAX_VOL_FILE_SIZE {
            NCBI_THROW!(CInvalidDataException, eInvalidInput, "max_file_sz must be < 4 GiB");
        }

        let seq_type = parse_molecule_type_string(args.get(kArgDbType)?.as_string()?);
        let done = if args.get(kArgSeqIdList)?.has_value() || args.get(kArgGiList)?.has_value() {
            self.x_make_dbw_id_list(args, seq_type, bytes)
        } else {
            self.x_copy_db(args, seq_type, bytes)
        };
        if let Err(ex) = done {
            if ex.is_std() {
                err_post(eDiag_Error, b"Unknown error in BlastdbCopyApplication::Run()");
                retval = -2;
            } else {
                err_post_exception(&ex);
                retval = -1;
            }
            delete_blast_db(args.get(kArgOutput)?.as_string()?, seq_type);
        }
        Ok(retval)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(BlastdbCopyApplication::new());
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
