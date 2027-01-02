//! app/blastdb/blastdbcheck: tests the integrity of BLAST databases.
//!
//! Left out: the number of threads of `CDirTest`, which the original doesn't use either.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::rps_aux::*;
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::blast_input_aux::CArgAllowValuesBetween;
use crate::app::blast::blast_app_util::catch_all;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiargs::{EDependency::*, EType::*};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::{CDirEntry, CFile, fFF_All, find_files_in_dir};
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiOstream};
use ncbi_toolkit::corelib::ncbitime::{CStopWatch, EStart};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::align_format::align_format_util::CAlignFormatUtil;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType, SSeqDBInitInfo, find_blast_dbs, parse_molecule_type_string};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::SSeqDBTaxInfo;
use ncbi_toolkit::util::line_reader::{CStreamLineReader, EEOLStyle, ILineReader};
use ncbi_toolkit::util::random_gen::CRandom;
use ncbi_toolkit::STR;
use std::cell::RefCell;
use std::collections::BTreeSet;
use std::ffi::OsStr;
use std::os::unix::ffi::OsStrExt;
use std::rc::Rc;
use std::sync::Arc;

struct CBlastDbCheckApplication {
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

// Verbosity levels

const e_Silent: i32 = 0;
const e_Brief: i32 = 1;
const e_Summary: i32 = 2;
const e_Details: i32 = 3;
const e_Minutiae: i32 = 4;
const e_Max: i32 = e_Minutiae;

// Test flags

/// Do ISAM lookups
const e_IsamLookup: i32 = 1 << 0;
/// Check for legacy files
const e_Legacy: i32 = 1 << 1;
/// Require taxids to be set
const e_TaxIDSet: i32 = 1 << 2;

fn s_verbosity_string(v: i32) -> &'static str {
    match v {
        e_Silent => "Quiet",
        e_Brief => "Brief",
        e_Summary => "Summary",
        e_Details => "Detailed",
        e_Minutiae => "Minutiae",
        _ => "",
    }
}

fn s_verbosity_text() -> String {
    let mut rv = String::new();
    for i in 0..=e_Max {
        let s = s_verbosity_string(i);
        if !rv.is_empty() {
            rv += ", ";
        }
        rv += &format!("{i}={s}");
    }
    rv
}

/// `throw runtime_error(msg)`
fn runtime_error<T>(msg: &[u8]) -> Result<T, CException> {
    Err(CException::new(file!(), line!(), "runtime_error", 0, msg.to_vec()))
}

type TSeen = BTreeSet<i32>;

/// The output, for messages up to a level
struct CBlastDbCheckLog {
    /// Show messages up to this level.
    m_Level: i32,
    /// Output stream to log to.
    m_Output: RefCell<CNcbiOstream>,
}

impl CBlastDbCheckLog {
    fn new(outp: CNcbiOstream, max_level: i32) -> Self {
        CBlastDbCheckLog { m_Level: max_level, m_Output: RefCell::new(outp) }
    }

    /// `Log(L) << msg`
    fn log(&self, l: i32, msg: &[u8]) {
        if l <= self.m_Level {
            self.m_Output.borrow_mut().write(msg);
        }
    }
}

/// Virtual base class for each type of test. The data that all have is `CTestActionBase`.
trait CTestAction {
    fn base(&self) -> &CTestActionBase;

    /// Returns the number of failures.
    fn do_test(&mut self, db: &CSeqDB, seen: &mut TSeen) -> Result<i32, CException>;

    /// `Log(db, lvl) << msg`
    fn log(&self, db: &CSeqDB, lvl: i32, msg: &[u8]) {
        let b = self.base();
        b.m_Log.log(lvl, &STR!("  ", db.get_db_name_list(), " / ", b.m_TestName, ": "));
        b.m_Log.log(lvl, msg);
    }

    /// Test one OID
    fn test_oid(&self, db: &CSeqDB, seen: &mut TSeen, oid: i32) -> bool {
        let mut details = string::new();

        // If we already did this one, skip it now.
        if !seen.insert(oid) {
            return true;
        }

        let mut r#where = "";
        let rv = match s_test_oid(db, self.base().m_Flags, oid, &mut r#where) {
            Ok(()) => true,
            Err(e) if e.is_a("CSeqDBException") => {
                details = STR!("Failed during ", r#where, ", oid ", oid.to_string(), ": ", e.what(), "\n");
                false
            }
            Err(e) => {
                details = STR!(r#where, " failed; oid=", oid.to_string(), ": ", e.what(), "\n");
                false
            }
        };

        let minutiae = STR!("Status for OID ", oid.to_string(), ": ", if rv { "PASS" } else { "FAIL" }, "\n");

        if !details.is_empty() {
            self.log(db, e_Details, &STR!("    ", details));
        }
        self.log(db, e_Minutiae, &STR!("      ", minutiae));

        rv
    }
}

struct CTestActionBase {
    /// Error/warning/etc logfile
    m_Log: Rc<CBlastDbCheckLog>,
    /// Name of this test
    m_TestName: &'static str,
    /// Test options (and/or'ed together)
    m_Flags: i32,
}

/// The `try` block of `CTestAction::TestOID`
fn s_test_oid(db: &CSeqDB, flags: i32, oid: i32, r#where: &mut &'static str) -> Result<(), CException> {
    *r#where = "headers";

    let seqids = db.get_seq_ids(oid)?;

    *r#where = "sequence";

    let mut p = std::ptr::null();
    let length = db.get_sequence(oid, &mut p)?;

    if length == 0 || p.is_null() {
        return runtime_error(b"sequence data is empty");
    }

    db.ret_sequence(&mut p);

    *r#where = "bioseq";

    let Some(bs) = db.get_bioseq(oid, 0, None)? else {
        return runtime_error(b"no bioseq");
    };

    if flags & e_TaxIDSet != 0 && bs.get_tax_id() == 0 {
        let scope = CScope::new();
        let bs = Arc::new(bs);
        scope.add_bioseq(&bs, CObjectManager::kPriority_Default)?;
        if CAlignFormatUtil::get_taxid_for_seqid(deref(bs.get_first_id())?, &scope) == 0 {
            *r#where = "taxid";
            return runtime_error(b"no taxid set");
        }
    }

    if flags & e_IsamLookup != 0 {
        *r#where = "isam lookups";

        for iter in &seqids {
            let mut oid2 = -1;

            if !db.seqid_to_oid(iter, &mut oid2)? || oid != oid2 {
                if !db.seqid_to_oid(iter, &mut oid2)? {
                    return runtime_error(&STR!("seqid=", iter.as_fasta_string()));
                } else if oid != oid2 {
                    return runtime_error(&STR!("oid1=", oid.to_string(), " oid2=", oid2.to_string(), " seqid=", iter.as_fasta_string()));
                }
            }
        }
    }
    Ok(())
}

/// List of tests to do
#[derive(Default)]
struct CTestActionList {
    m_List: Vec<Box<dyn CTestAction>>,
}

impl CTestActionList {
    fn add(&mut self, action: impl CTestAction + 'static) {
        self.m_List.push(Box::new(action));
    }

    fn do_tests(&mut self, db: &CSeqDB, seen: &mut TSeen) -> Result<i32, CException> {
        let mut tot_faults = 0;
        for iter in &mut self.m_List {
            tot_faults += iter.do_test(db, seen)?;
        }
        Ok(tot_faults)
    }
}

/// Test the metadata of a volume
struct CMetaDataTest(CTestActionBase);

impl CMetaDataTest {
    fn new(log: &Rc<CBlastDbCheckLog>, flags: i32) -> Self {
        CMetaDataTest(CTestActionBase { m_Log: log.clone(), m_TestName: "MetaData", m_Flags: flags })
    }

    fn x_do_test(&self, db: &CSeqDB, num_failures: &mut i32) -> Result<(), CException> {
        let noid = db.get_num_oids();
        let nseq = db.get_num_seqs();
        // title could be empty
        db.get_title()?;
        let d = db.get_date()?;
        let tl = db.get_total_length();
        let vl = db.get_volume_length();

        let mut vols = Vec::new();
        db.find_volume_paths(&mut vols, true);

        let nv = vols.len();

        let mut taxinfo = SSeqDBTaxInfo::default();
        CSeqDB::get_tax_info(9606, &mut taxinfo)?;

        // Tests:

        if d.is_empty() {
            self.log(db, e_Brief, b"[ERROR] db has empty date string\n");
            *num_failures += 1;
        }

        if nv == 0 {
            self.log(db, e_Brief, b"[ERROR] db has no volumes\n");
            *num_failures += 1;
        }

        for vol in &vols {
            let db_mask = [STR!(CDirEntry::get_name(vol), ".???")];
            let mut entries = Vec::new();
            find_files_in_dir(&s_get_dir(vol), &db_mask, &[], &mut |entry| entries.push(entry.clone()), fFF_All);

            for entry in &entries {
                if self.0.m_Flags & e_Legacy != 0 && NStr::matches_mask(&CDirEntry::split_path(entry).2, b"*tm", false) {
                    self.log(db, e_Brief, &STR!("[ERROR] legacy file ", entry, " exists.\n"));
                    *num_failures += 1;
                }
                let f = CFile::new(entry);
                if f.exists() && f.get_length() <= 0 {
                    self.log(db, e_Brief, &STR!("[ERROR] file ", entry, " has zero length.\n"));
                    *num_failures += 1;
                }
            }
        }

        if nseq > noid || ((tl == 0) != (noid == 0)) || (vl == 0 && tl != 0) {
            self.log(db, e_Brief, b"[ERROR] sequence count/length mismatch\n");
            *num_failures += 1;
        }

        let hs = &taxinfo.scientific_name;

        if hs != b"Homo sapiens" {
            self.log(db, e_Brief, &STR!("[ERROR] tax info looks wrong (", hs, ")\n"));
            *num_failures += 1;
        }
        Ok(())
    }
}

/// `GetDir()`: the current directory for a path without one.
fn s_get_dir(path: &string) -> string {
    let dir = CDirEntry::split_path(path).0;
    if dir.is_empty() { b"./".to_vec() } else { dir }
}

impl CTestAction for CMetaDataTest {
    fn base(&self) -> &CTestActionBase {
        &self.0
    }

    fn do_test(&mut self, db: &CSeqDB, _: &mut TSeen) -> Result<i32, CException> {
        let mut num_failures = 0;

        if let Err(e) = self.x_do_test(db, &mut num_failures) {
            num_failures += 1;
            self.log(db, e_Brief, b"  [ERROR] caught exception.\n");
            self.log(db, e_Details, &STR!(e.what(), "\n"));
        }

        Ok(num_failures)
    }
}

/// Test every Nth OID
struct CStrideTest {
    m_Base: CTestActionBase,
    m_N: i32,
}

impl CStrideTest {
    fn new(log: &Rc<CBlastDbCheckLog>, n: i32, flags: i32) -> Self {
        CStrideTest { m_Base: CTestActionBase { m_Log: log.clone(), m_TestName: "Stride", m_Flags: flags }, m_N: n }
    }
}

impl CTestAction for CStrideTest {
    fn base(&self) -> &CTestActionBase {
        &self.m_Base
    }

    fn do_test(&mut self, db: &CSeqDB, seen: &mut TSeen) -> Result<i32, CException> {
        self.log(db, e_Minutiae, &STR!("<testing every ", self.m_N.to_string(), "th OID>\n"));

        let mut oid = 0;
        while db.check_or_find_oid(&mut oid)? {
            if !self.test_oid(db, seen, oid) {
                return Ok(1);
            }
            oid = oid.wrapping_add(self.m_N);
        }
        Ok(0)
    }
}

/// Test randomly selected OIDs
struct CSampleTest {
    m_Base: CTestActionBase,
    m_Rng: CRandom,
    m_N: i32,
}

impl CSampleTest {
    fn new(log: &Rc<CBlastDbCheckLog>, n: i32, flags: i32) -> Self {
        // Should this be controllable via the command line?
        let t = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |t| t.as_secs());
        CSampleTest { m_Base: CTestActionBase { m_Log: log.clone(), m_TestName: "Sample", m_Flags: flags }, m_Rng: CRandom::from_seed(t as u32), m_N: n }
    }
}

impl CTestAction for CSampleTest {
    fn base(&self) -> &CTestActionBase {
        &self.m_Base
    }

    fn do_test(&mut self, db: &CSeqDB, seen: &mut TSeen) -> Result<i32, CException> {
        let max = db.get_num_oids();

        if max == 0 {
            self.log(db, e_Brief, b"  [ERROR] empty volume\n");
            return Ok(1);
        }

        // Pre-sort the oids; this helps performance on large DBs.
        let mut oids = BTreeSet::new();

        let mut i = 0;
        while i < self.m_N {
            let mut oid = self.m_Rng.get_rand_range(0, (max - 1) as u32) as i32;
            if db.check_or_find_oid(&mut oid)? {
                oids.insert(oid);
                i += 1;
            }
        }

        self.log(db, e_Minutiae, &STR!("<testing ", self.m_N.to_string(), " randomly selected OIDs (", oids.len().to_string(), " unique)>\n"));

        for iter in &oids {
            if !self.test_oid(db, seen, *iter) {
                return Ok(1);
            }
        }

        Ok(0)
    }
}

/// Test OIDs at both ends of a volume
struct CEndsTest {
    m_Base: CTestActionBase,
    m_N: i32,
}

impl CEndsTest {
    fn new(log: &Rc<CBlastDbCheckLog>, n: i32, flags: i32) -> Self {
        CEndsTest { m_Base: CTestActionBase { m_Log: log.clone(), m_TestName: "EndPoints", m_Flags: flags }, m_N: n }
    }
}

impl CTestAction for CEndsTest {
    fn base(&self) -> &CTestActionBase {
        &self.m_Base
    }

    fn do_test(&mut self, db: &CSeqDB, seen: &mut TSeen) -> Result<i32, CException> {
        self.log(db, e_Minutiae, &STR!("<testing ", self.m_N.to_string(), " OIDs at each end>\n"));

        let mut oid = 0;
        while db.check_or_find_oid(&mut oid)? {
            // If we get to the end of the first range, check for a gap.
            // This does not reset the oid unless there is a gap between
            // the start and end ranges.
            if oid >= self.m_N {
                let new_oid = db.get_num_oids().wrapping_sub(self.m_N);
                if new_oid > oid {
                    oid = new_oid;
                }
            }

            if !self.test_oid(db, seen, oid) {
                return Ok(1);
            }
            oid += 1;
        }

        Ok(0)
    }
}

/// Test an alias file
struct CAliasTest {
    m_Log: Rc<CBlastDbCheckLog>,
    m_TestName: &'static str,
}

impl CAliasTest {
    /// The flags of the original aren't used.
    fn new(log: &Rc<CBlastDbCheckLog>) -> Self {
        CAliasTest { m_Log: log.clone(), m_TestName: "AliasFileTest" }
    }

    fn do_test(&self, name: &string) -> i32 {
        let mut num_failures = 0;

        let f = CFile::new(name);
        let dir = s_get_dir(name);
        let (_, base, ext) = CDirEntry::split_path(name);

        // check for file existence
        if !f.exists() {
            self.log(name, e_Brief, b"  [ERROR] alias file does not exist\n");
            num_failures += 1;
            return num_failures;
        }

        if f.get_length() <= 0 {
            self.log(name, e_Brief, b"  [ERROR] alias file has zero length\n");
            num_failures += 1;
            return num_failures;
        }

        let mut length = -1i64;
        let (mut oidlist, mut gilist, mut nseq, mut mem_bit, mut first_oid, mut last_oid, mut maxoid, mut maxlen) = (-1, -1, -1, -1, -1, -1, -1, -1);

        // open and parse the file
        let is = match std::fs::File::open(OsStr::from_bytes(name)) {
            Ok(f) => CNcbiIstream::from_file(f),
            Err(_) => CNcbiIstream::from_string(string::new()),
        };
        let mut line = CStreamLineReader::new(is, EEOLStyle::eEOL_unknown);

        loop {
            line.advance();
            num_failures += (|| {
                let line = line.get_current_line();
                // skip comments and empty lines
                if line.first() == Some(&b'#') {
                    return 0;
                }
                if NStr::is_blank(line) {
                    return 0;
                }

                let mut tokens = Vec::new();
                let _ = NStr::split(line, b" \t\n\r", &mut tokens, NStr::fSplit_Tokenize);

                if tokens.len() <= 1 {
                    self.log(name, e_Brief, &STR!("  [ERROR] no value(s) found for keyword ", tokens[0], "\n"));
                    return 1;
                }

                match &tokens[0][..] {
                    // the volumes are tested by the caller
                    b"DBLIST" => 0,
                    b"TITLE" => 0,
                    b"MASKLIST" => 0,
                    b"TAXIDLIST" => self.x_check_file(name, &dir, &tokens),
                    b"OIDLIST" => {
                        oidlist = 0;
                        self.x_check_file(name, &dir, &tokens)
                    }
                    b"GILIST" => {
                        gilist = 0;
                        self.x_check_file(name, &dir, &tokens)
                    }
                    b"NSEQ" => self.x_check_number(name, &tokens, &mut nseq),
                    b"LENGTH" => self.x_check_number8(name, &tokens, &mut length),
                    b"MEMB_BIT" => self.x_check_number(name, &tokens, &mut mem_bit),
                    b"FIRST_OID" => self.x_check_number(name, &tokens, &mut first_oid),
                    b"LAST_OID" => self.x_check_number(name, &tokens, &mut last_oid),
                    b"MAXOID" => self.x_check_number(name, &tokens, &mut maxoid),
                    b"MAXLEN" => self.x_check_number(name, &tokens, &mut maxlen),
                    b"STATS_TOTLEN" => 0,
                    b"STATS_NSEQ" => 0,
                    _ => {
                        self.log(name, e_Brief, &STR!("  [ERROR] unknown keyword encountered: ", tokens[0], "\n"));
                        1
                    }
                }
            })();
            if line.at_eof() {
                break;
            }
        }

        // Check for consistency
        let add1 = |n: i32| n.wrapping_add(1);
        if add1(first_oid).wrapping_mul(add1(last_oid)) == 0 {
            if first_oid.wrapping_add(last_oid) != -2 {
                self.log(name, e_Brief, b"  [ERROR] FIRST_OID not paired with LAST_OID\n");
                num_failures += 1;
            }
        } else if add1(nseq).wrapping_mul(nseq.wrapping_add(first_oid).wrapping_sub(last_oid).wrapping_sub(1)) != 0 {
            self.log(name, e_Brief, b"  [ERROR] (FIRST_OID, LAST_OID) is not consistent with NSEQ\n");
            num_failures += 1;
        }

        if oidlist + gilist >= 0 {
            self.log(name, e_Brief, b"  [ERROR] OIDLIST and GILIST cannot be present in the same alias file\n");
            num_failures += 1;
        }

        if oidlist != -1 && (add1(maxoid) as i64).wrapping_mul(length.wrapping_add(1)).wrapping_mul(add1(nseq) as i64) == 0 {
            self.log(name, e_Brief, b"  [ERROR] OIDLIST cannot be provided without MAXOID , LENGTH, or NSEQ\n");
            num_failures += 1;
        }

        // check initialization of blastdb
        let dbname = CDirEntry::make_path(&dir, &base, b"");

        let dbtype = if ext.get(1) == Some(&b'p') { ESeqType::eProtein } else { ESeqType::eNucleotide };
        if let Err(e) = CSeqDB::new(&dbname, dbtype, None, None) {
            num_failures += 1;
            self.log(name, e_Brief, b"  [ERROR] caught exception in initializing blastdb\n");
            self.log(name, e_Details, &STR!(e.what(), "\n"));
        }

        num_failures
    }

    fn log(&self, name: &string, lvl: i32, msg: &[u8]) {
        self.m_Log.log(lvl, &STR!("  ", name, " / ", self.m_TestName, ": "));
        self.m_Log.log(lvl, msg);
    }

    /// Check for the existence of the files referenced by a keyword
    fn x_check_file(&self, name: &string, dir: &string, tokens: &[string]) -> i32 {
        let mut num_failures = 0;
        for token in &tokens[1..] {
            let path = CDirEntry::make_path(dir, token, b"");
            let f = CFile::new(&path);
            let ext = CDirEntry::split_path(&path).2;
            if tokens[0] == b"OIDLIST" && ext != b".msk" {
                self.log(name, e_Details, &STR!("  [WARNING] oidlist file ", token, " does not have .msk extension\n"));
            }
            if tokens[0] == b"GILIST" && ext != b".gil" {
                self.log(name, e_Details, &STR!("  [WARNING] gilist file ", token, " does not have .gil extension\n"));
            }
            if !f.exists() {
                self.log(name, e_Brief, &STR!("  [ERROR] file ", token, " referenced in keyword ", tokens[0], " does not exist\n"));
                num_failures += 1;
                continue;
            }
            if f.get_length() <= 0 {
                self.log(name, e_Brief, &STR!("  [ERROR] file ", token, " referenced in keyword ", tokens[0], " has zero length\n"));
                num_failures += 1;
                continue;
            }
        }
        num_failures
    }

    /// Check for a number
    fn x_check_number(&self, name: &string, tokens: &[string], n: &mut i32) -> i32 {
        match NStr::string_to_int(&tokens[1], 0, 10) {
            Ok(v) => {
                *n = v;
                0
            }
            Err(_) => {
                self.log(name, e_Brief, &STR!("  [ERROR] could not convert value to number for ", tokens[0], "\n"));
                *n = -1;
                1
            }
        }
    }

    fn x_check_number8(&self, name: &string, tokens: &[string], n: &mut i64) -> i32 {
        match NStr::string_to_int8(&tokens[1], 0, 10) {
            Ok(v) => {
                *n = v;
                0
            }
            Err(_) => {
                self.log(name, e_Brief, &STR!("  [ERROR] could not convert value to number for ", tokens[0], "\n"));
                *n = -1;
                1
            }
        }
    }
}

type TNameSet = BTreeSet<string>;

/// Base class for test data (sources of databases)
trait CTestData {
    /// Whether there were no errors
    fn test(&mut self, action: &mut CTestActionList) -> Result<bool, CException>;
}

/// Test the databases of a list of names
struct CDbTest {
    /// Output stream to log to
    m_Out: Rc<CBlastDbCheckLog>,
    /// Protein, nucleotide, or guess.
    m_DbType: string,
    m_Db: string,
}

impl CDbTest {
    /// Get a list of volume and alias files
    fn x_get_volume_list(&self, dbs: &[string], stype: ESeqType, vlist: &mut TNameSet, alist: &mut TNameSet) -> i32 {
        let mut retval = 0;
        for iter in dbs {
            let mut paths = Vec::new();
            let mut alias = Vec::new();
            if CSeqDB::find_volume_paths_of(iter, stype, &mut paths, Some(&mut alias), true, true).is_err() {
                self.m_Out.log(e_Brief, &STR!("  [ERROR] could not find all volume or alias files referenced in ", iter, ", [skipped]\n"));
                retval += 1;
                continue;
            }
            vlist.extend(paths);
            alist.extend(alias);
        }
        retval
    }
}

impl CTestData for CDbTest {
    fn test(&mut self, action: &mut CTestActionList) -> Result<bool, CException> {
        let mut seen = TSeen::new();
        let mut tot_faults = 0;

        let mut dbs = Vec::new();
        NStr::split(&self.m_Db, b" ", &mut dbs, NStr::fSplit_Tokenize)?;

        let seqtype = parse_molecule_type_string(&self.m_DbType);

        let mut vol_list = TNameSet::new();
        let mut ali_list = TNameSet::new();

        tot_faults += self.x_get_volume_list(&dbs, seqtype, &mut vol_list, &mut ali_list);

        // Testing volumes

        let mut total = vol_list.len() as i32;
        let mut passed = 0;
        self.m_Out.log(e_Summary, &STR!("Testing ", total.to_string(), " volume(s).\n"));

        for iter in &vol_list {
            self.m_Out.log(e_Details, &STR!(" ", iter, "\n"));
            let mut num_faults = 0;
            match CSeqDB::new(iter, seqtype, None, None).and_then(|db| action.do_tests(&db, &mut seen)) {
                Ok(n) => num_faults = n,
                Err(e) => {
                    num_faults += 1;
                    self.m_Out.log(e_Brief, &STR!("  [ERROR] caught exception in ", iter, "\n"));
                    self.m_Out.log(e_Details, &STR!(e.what(), "\n"));
                }
            }

            if num_faults != 0 {
                tot_faults += num_faults;
            } else {
                passed += 1;
            }
        }

        if total == passed {
            self.m_Out.log(e_Summary, &STR!(" Result=SUCCESS. No errors reported for ", total.to_string(), " volume(s).\n"));
        } else {
            self.m_Out.log(e_Summary, &STR!(" Result=FAILURE. ", (total - passed).to_string(), " errors reported in ", total.to_string(), " volume(s).\n"));
        }

        // Testing alias files

        total = ali_list.len() as i32;
        passed = 0;
        self.m_Out.log(e_Summary, &STR!("Testing ", total.to_string(), " alias(es).\n"));

        let ali_test = CAliasTest::new(&self.m_Out);

        for iter in &ali_list {
            self.m_Out.log(e_Details, &STR!(" ", iter, "\n"));
            let num_faults = ali_test.do_test(iter);
            if num_faults != 0 {
                tot_faults += num_faults;
            } else {
                passed += 1;
            }
        }

        if total == passed {
            self.m_Out.log(e_Summary, &STR!(" Result=SUCCESS. No errors reported for ", total.to_string(), " alias(es).\n"));
        } else {
            self.m_Out.log(e_Summary, &STR!(" Result=FAILURE. ", (total - passed).to_string(), " errors reported in ", total.to_string(), " alias(es).\n"));
        }

        if tot_faults != 0 {
            self.m_Out.log(e_Brief, &STR!("\nTotal errors: ", tot_faults.to_string(), "\n"));
        }

        Ok(tot_faults == 0)
    }
}

/// Test the databases of a directory
struct CDirTest {
    /// Output stream to log to
    m_Out: Rc<CBlastDbCheckLog>,
    /// Protein, nucleotide, or guess.
    m_DbType: string,
    m_Dir: string,
    m_DBs: Vec<SSeqDBInitInfo>,
    m_Recurse: bool,
}

impl CDirTest {
    /// Get a list of volume and alias files
    fn x_get_volume_list(&self, stype: ESeqType, vlist: &mut TNameSet, alist: &mut TNameSet) -> i32 {
        let mut retval = 0;
        for iter in &self.m_DBs {
            if iter.m_MoleculeType != stype {
                continue;
            }
            let mut paths = Vec::new();
            let mut alias = Vec::new();
            if CSeqDB::find_volume_paths_of(&iter.m_BlastDbName, iter.m_MoleculeType, &mut paths, Some(&mut alias), true, true).is_err() {
                self.m_Out.log(e_Brief, &STR!("  [ERROR] could not find all volume or alias files referenced in ", iter.m_BlastDbName, ", [skipped]\n"));
                retval += 1;
                continue;
            }
            vlist.extend(paths);
            alist.extend(alias);
        }
        retval
    }
}

impl CTestData for CDirTest {
    fn test(&mut self, action: &mut CTestActionList) -> Result<bool, CException> {
        let mut tot_faults = 0;

        let mut seen = TSeen::new();

        self.m_Out.log(e_Summary, b"Finding database volumes.\n");

        self.m_DBs = find_blast_dbs(&self.m_Dir, &self.m_DbType, self.m_Recurse, true, false);

        let mut prot_list = TNameSet::new();
        let mut nucl_list = TNameSet::new();
        let mut ali_list = TNameSet::new();

        tot_faults += self.x_get_volume_list(ESeqType::eProtein, &mut prot_list, &mut ali_list);
        tot_faults += self.x_get_volume_list(ESeqType::eNucleotide, &mut nucl_list, &mut ali_list);

        // Testing volumes

        let mut total = (prot_list.len() + nucl_list.len()) as i32;
        let mut passed = 0;
        self.m_Out.log(e_Summary, &STR!("Testing ", total.to_string(), " volume(s).\n"));

        for iter in &prot_list {
            self.m_Out.log(e_Details, &STR!(" ", iter, "\n"));
            let mut num_faults = 0;
            match CSeqDB::new(iter, ESeqType::eProtein, None, None).and_then(|db| action.do_tests(&db, &mut seen)) {
                Ok(n) => num_faults = n,
                Err(e) => {
                    num_faults += 1;
                    self.m_Out.log(e_Brief, &STR!("  [ERROR] caught exception in ", iter, "\n"));
                    self.m_Out.log(e_Details, &STR!(e.what(), "\n"));
                }
            }

            if num_faults != 0 {
                tot_faults += num_faults;
            } else {
                passed += 1;
            }
        }

        for iter in &nucl_list {
            self.m_Out.log(e_Details, &STR!(" ", iter, "\n"));
            let mut num_faults = 0;
            match CSeqDB::new(iter, ESeqType::eNucleotide, None, None).and_then(|db| action.do_tests(&db, &mut seen)) {
                Ok(n) => num_faults = n,
                Err(e) => {
                    num_faults += 1;
                    self.m_Out.log(e_Brief, &STR!("  [ERROR] caught exception in ", iter, "\n"));
                    self.m_Out.log(e_Details, &STR!(e.what(), "\n"));
                }
            }

            if num_faults != 0 {
                tot_faults += num_faults;
            } else {
                passed += 1;
            }
        }

        if total == passed {
            self.m_Out.log(e_Summary, &STR!(" Result=SUCCESS. No errors reported for ", total.to_string(), " volumes.\n"));
        } else {
            self.m_Out.log(e_Summary, &STR!(" Result=FAILURE. ", (total - passed).to_string(), " errors reported in ", total.to_string(), " volumes.\n"));
        }

        // Testing alias files

        total = ali_list.len() as i32;
        passed = 0;
        self.m_Out.log(e_Summary, &STR!("Testing ", total.to_string(), " alias(es).\n"));

        let ali_test = CAliasTest::new(&self.m_Out);

        for iter in &ali_list {
            self.m_Out.log(e_Details, &STR!(" ", iter, "\n"));
            let num_faults = ali_test.do_test(iter);
            if num_faults != 0 {
                tot_faults += num_faults;
            } else {
                passed += 1;
            }
        }

        if total == passed {
            self.m_Out.log(e_Summary, &STR!(" Result=SUCCESS. No errors reported for ", total.to_string(), " alias(es).\n"));
        } else {
            self.m_Out.log(e_Summary, &STR!(" Result=FAILURE. ", (total - passed).to_string(), " errors reported in ", total.to_string(), " alias(es).\n"));
        }

        if tot_faults != 0 {
            self.m_Out.log(e_Brief, &STR!("\nTotal errors: ", tot_faults.to_string(), "\n"));
        }

        Ok(tot_faults == 0)
    }
}

/// Test the headers of the files of an RPS-BLAST database. `CCddDeltaHeadersTest`, the class derived from it for the
/// files of DELTA-BLAST, is the only one that the program uses, so its functions are here too.
struct CCddDeltaHeadersTest {
    m_Base: CTestActionBase,
    /// Correct offsets of the profiles
    m_Offsets: Vec<i32>,
    m_NumProfiles: i32,
    m_MagicNumber: i32,
    m_NumFailures: i32,
}

impl CCddDeltaHeadersTest {
    fn new(log: &Rc<CBlastDbCheckLog>, flags: i32) -> Self {
        CCddDeltaHeadersTest { m_Base: CTestActionBase { m_Log: log.clone(), m_TestName: "CDD_Headers", m_Flags: flags }, m_Offsets: Vec::new(), m_NumProfiles: 0, m_MagicNumber: 0, m_NumFailures: 0 }
    }

    /// Get the header of the .rps file
    fn x_get_header(&mut self, db: &CSeqDB) -> bool {
        match CBlastRPSInfo::new(db.get_db_name_list(), fRpsBlast) {
            Ok(rps_info) => unsafe {
                let header = (*rps_info.get()).profile_header;

                self.m_NumProfiles = (*header).num_profiles;
                self.m_MagicNumber = (*header).magic_number;

                let start_offsets = (&raw const (*header).start_offsets).cast::<i32>();
                for i in 0..self.m_NumProfiles as isize {
                    self.m_Offsets.push(start_offsets.offset(i).read());
                }
            },
            Err(e) => {
                self.log(db, e_Brief, b"  [ERROR] caught exception while reading rps header \n");
                self.log(db, e_Details, &STR!(e.what(), "\n"));
                self.m_NumFailures += 1;
            }
        }
        self.m_NumFailures == 0
    }

    /// Test the header of the .freq file
    fn x_test_freq_ratios(&mut self, db: &CSeqDB) -> bool {
        match CBlastRPSInfo::new(db.get_db_name_list(), fFreqRatiosFile) {
            Ok(rps_info) => unsafe {
                let header = (*rps_info.get()).freq_ratios_header;

                if (*header).magic_number != self.m_MagicNumber {
                    self.log(db, e_Brief, b"  [ERROR] Bad magic number of the  .freq file\n");
                    self.m_NumFailures += 1;
                }

                if (*header).num_profiles != self.m_NumProfiles {
                    self.log(db, e_Brief, &STR!("  [ERROR] Wrong number of profiles in the  .freq file: ", (*header).num_profiles.to_string(), "\n"));
                    self.m_NumFailures += 1;
                }

                let start_offsets = (&raw const (*header).start_offsets).cast::<i32>();
                for i in 0..self.m_NumProfiles as usize {
                    if start_offsets.add(i).read() != self.m_Offsets[i] {
                        self.log(db, e_Brief, b"  [ERROR] Header offsets differ between .rps and .freq files\n");
                        self.m_NumFailures += 1;
                    }
                }
            },
            Err(e) => {
                self.log(db, e_Brief, b"  [ERROR] caught exception while reading .freq freqs header \n");
                self.log(db, e_Details, &STR!(e.what(), "\n"));
                self.m_NumFailures += 1;
            }
        }
        self.m_NumFailures == 0
    }

    /// Test the header of the .wcounts file
    fn x_test_weighted_counts(&mut self, db: &CSeqDB) -> bool {
        match CBlastRPSInfo::new(db.get_db_name_list(), fFrequenciesFile) {
            Ok(rps_info) => unsafe {
                let header = (*rps_info.get()).freq_header;

                if (*header).magic_number != self.m_MagicNumber {
                    self.log(db, e_Brief, b"  [ERROR] Bad magic number of the  .wcounts file\n");
                    self.m_NumFailures += 1;
                }

                if (*header).num_profiles != self.m_NumProfiles {
                    self.log(db, e_Brief, &STR!("  [ERROR] Wrong number of profiles in the  .wcounts file: ", (*header).num_profiles.to_string(), "\n"));
                    self.m_NumFailures += 1;
                }

                let start_offsets = (&raw const (*header).start_offsets).cast::<i32>();
                for i in 0..self.m_NumProfiles as usize {
                    if start_offsets.add(i).read() != self.m_Offsets[i] {
                        self.log(db, e_Brief, b"  [ERROR] Header offsets differ between .rps and .wcounts files\n");
                        self.m_NumFailures += 1;
                    }
                }
            },
            Err(e) => {
                self.log(db, e_Brief, b"  [ERROR] caught exception while reading .wcounts freqs header \n");
                self.log(db, e_Details, &STR!(e.what(), "\n"));
                self.m_NumFailures += 1;
            }
        }
        self.m_NumFailures == 0
    }

    /// Test the header of the .obsr file
    fn x_test_observations(&mut self, db: &CSeqDB) -> bool {
        match CBlastRPSInfo::new(db.get_db_name_list(), fObservationsFile) {
            Ok(rps_info) => unsafe {
                let header = (*rps_info.get()).obsr_header;

                if (*header).magic_number != self.m_MagicNumber {
                    self.log(db, e_Brief, b"  [ERROR] Bad magic number of the  .obsr file\n");
                    self.m_NumFailures += 1;
                }

                if (*header).num_profiles != self.m_NumProfiles {
                    self.log(db, e_Brief, &STR!("  [ERROR] Wrong number of profiles in the  .obsr file: ", (*header).num_profiles.to_string(), "\n"));
                    self.m_NumFailures += 1;
                }
            },
            Err(e) => {
                self.log(db, e_Brief, b"  [ERROR] caught exception while reading .obsr freqs header \n");
                self.log(db, e_Details, &STR!(e.what(), "\n"));
                self.m_NumFailures += 1;
            }
        }
        self.m_NumFailures == 0
    }
}

impl CTestAction for CCddDeltaHeadersTest {
    fn base(&self) -> &CTestActionBase {
        &self.m_Base
    }

    fn do_test(&mut self, db: &CSeqDB, _: &mut TSeen) -> Result<i32, CException> {
        if self.x_get_header(db) {
            self.x_test_freq_ratios(db);
            self.x_test_weighted_counts(db);
            self.x_test_observations(db);
        }

        Ok(self.m_NumFailures)
    }
}

impl CBlastDbCheckApplication {
    fn new() -> Result<Self, CException> {
        let mut app = CBlastDbCheckApplication { m_UsageReport: CBlastUsageReport::new()?, m_StopWatch: CStopWatch::new(EStart::eStart) };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
            app.m_UsageReport.add_param(EUsageParams::eProgram, "blastdbcheck");
        }
        Ok(app)
    }

    /// Returns false if the program should end at once with the status.
    fn x_run(&mut self, args: &CArgs, status: &mut i32) -> Result<bool, CException> {
        let lg = if args.is_set("logfile") { args.get("logfile")?.as_output_file(0)? } else { CNcbiOstream::cout().clone() };
        let verbosity = args.get("verbosity")?.as_integer()?;

        let output = Rc::new(CBlastDbCheckLog::new(lg, verbosity));

        output.log(e_Summary, b"Writing messages to ");
        if args.is_set("logfile") {
            output.log(e_Summary, &STR!("file  (", args.get("logfile")?.as_string()?, ")"));
        } else {
            output.log(e_Summary, b"<stdout>");
        }
        output.log(e_Summary, &STR!(" at verbosity (", s_verbosity_string(verbosity), ")\n"));

        // Initialize the source of the test data

        let arg = |name: &str| -> Result<string, CException> { Ok(if args.is_set(name) { args.get(name)?.as_string()?.clone() } else { string::new() }) };
        let db = arg("db")?;
        let dir = arg("dir")?;
        let dbtype = args.get("dbtype")?.as_string()?.clone();
        let recurse = args.is_set("recursive");

        let mut data: Box<dyn CTestData> = if db.is_empty() == dir.is_empty() {
            output.log(e_Brief, b"error: Must specify exactly one of -dir or -db.\n");
            *status = 1;
            return Ok(false);
        } else if !db.is_empty() {
            Box::new(CDbTest { m_Out: output.clone(), m_DbType: dbtype, m_Db: db })
        } else {
            Box::new(CDirTest { m_Out: output.clone(), m_DbType: dbtype, m_Dir: dir, m_DBs: Vec::new(), m_Recurse: recurse })
        };

        // Specify flags

        let mut flags = 0;
        if !args.is_set("no_isam") {
            flags |= e_IsamLookup;
        }
        output.log(e_Summary, &STR!("ISAM testing is ", if args.is_set("no_isam") { "DIS" } else { "EN" }, "ABLED.\n"));

        if args.is_set("legacy") {
            flags |= e_Legacy;
        }
        output.log(e_Summary, &STR!("Legacy testing is ", if args.is_set("legacy") { "EN" } else { "DIS" }, "ABLED.\n"));

        if args.is_set("must_have_taxids") {
            flags |= e_TaxIDSet;
        }
        output.log(e_Summary, &STR!("TaxID testing is ", if args.is_set("must_have_taxids") { "EN" } else { "DIS" }, "ABLED.\n"));

        // Build a set of tests to do.

        let mut tests = CTestActionList::default();

        // Always check metadata.
        tests.add(CMetaDataTest::new(&output, flags));

        let mut default_set = false;

        if args.is_set("full") {
            output.log(e_Summary, b"Using `full' mode: every OID will be tested.\n");
            tests.add(CStrideTest::new(&output, 1, flags));
            default_set = true;
        }

        if args.is_set("stride") {
            let stride = args.get("stride")?.as_integer()?;
            output.log(e_Summary, &STR!("Testing every ", stride.to_string(), "-th OID.\n"));
            tests.add(CStrideTest::new(&output, stride, flags));
            default_set = true;
        }

        if args.is_set("random") {
            let random_sample = args.get("random")?.as_integer()?;
            output.log(e_Summary, &STR!("Testing ", random_sample.to_string(), " randomly sampled OIDs.\n"));
            tests.add(CSampleTest::new(&output, random_sample, flags));
            default_set = true;
        }

        if args.is_set("ends") {
            let end_amt = args.get("ends")?.as_integer()?;
            output.log(e_Summary, &STR!("Testing first ", end_amt.to_string(), " and last ", end_amt.to_string(), " OIDs.\n"));
            tests.add(CEndsTest::new(&output, end_amt, flags));
            default_set = true;
        }

        if !default_set {
            let random_sample = 200;
            output.log(e_Summary, &STR!("By default, testing ", random_sample.to_string(), " randomly sampled OIDs.\n"));
            tests.add(CSampleTest::new(&output, random_sample, flags));
        }

        if args.is_set("cdd_delta") {
            output.log(e_Summary, b"Testing CDD files' headers for DELTA-BLAST\n");
            tests.add(CCddDeltaHeadersTest::new(&output, flags));
        }

        output.log(e_Summary, b"\n");

        // Run the tests on the data

        let okay = data.test(&mut tests)?;

        *status = if okay { 0 } else { 1 };
        Ok(true)
    }

    fn x_add_cmd_options(&mut self, args: &CArgs) {
        let test = if args.is_set("random") {
            "random"
        } else if args.is_set("full") {
            "full"
        } else if args.is_set("stride") {
            "stride"
        } else if args.is_set("ends") {
            "end"
        } else {
            "default"
        };
        self.m_UsageReport.add_param(EUsageParams::eDBTest, test);
    }
}

impl Drop for CBlastDbCheckApplication {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed());
    }
}

impl CNcbiApplication for CBlastDbCheckApplication {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        // Create command-line argument descriptions class
        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), "BLAST database integrity and validity checking application", 78);

        arg_desc.set_current_group("Input Options");
        arg_desc.add_optional_key("db", "DbName", "Specify a database name.", eString)?;
        arg_desc.add_default_key("dbtype", "molecule_type", "Molecule type of database", eString, "guess")?;
        arg_desc.set_constraint("dbtype", CArgAllow_Strings::new(&["nucl", "prot", "guess"]))?;
        arg_desc.add_optional_key("dir", "DirName", "Specify a directory containing one or more databases.", eString)?;
        arg_desc.set_dependency("dir", eExcludes, "db");
        arg_desc.add_flag("recursive", "Specify true to recurse through all dbs in directory tree.", true)?;
        arg_desc.set_dependency("recursive", eExcludes, "db");

        arg_desc.set_current_group("Output Options");
        // Describe the expected command-line arguments
        arg_desc.add_optional_key("logfile", "LogFile", "If specified, output will be redirected to this file.", eOutputFile)?;
        arg_desc.add_default_key("verbosity", "DefaultKey", s_verbosity_text(), eInteger, e_Summary.to_string())?;
        arg_desc.set_constraint("verbosity", CArgAllowValuesBetween::new(e_Silent, e_Max, true))?;

        arg_desc.set_current_group("Test Methods");
        arg_desc.add_flag("full", "If true, test every sequence (warning: may be slow).", true)?;
        arg_desc.set_dependency("full", eExcludes, "stride");
        arg_desc.set_dependency("full", eExcludes, "random");
        arg_desc.set_dependency("full", eExcludes, "ends");
        arg_desc.add_optional_key("stride", "StrideLength", "Check integrity of every Nth sequence.", eInteger)?;
        arg_desc.add_optional_key("random", "NumSequences", "Check this many randomly selected sequences.", eInteger)?;
        arg_desc.add_optional_key("ends", "NumSequences", "Check this many sequences at each end of the database.", eInteger)?;
        arg_desc.add_flag("no_isam", "Disable ISAM testing.", true)?;
        arg_desc.add_flag("legacy", "Enable check for existence of temporary files.", true)?;
        arg_desc.add_flag("must_have_taxids", "Require that all sequences in the database have taxid set.", true)?;
        arg_desc.add_flag("cdd_delta", "Do aditional tests for a CDD database for DELTA-BLAST", true)?;

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = 0;

        set_diag_post_prefix(b"blastdbcheck");

        match self.x_run(args, &mut status) {
            Ok(false) => return Ok(status),
            Ok(true) => {}
            Err(e) => catch_all(&e, &mut status),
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
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CBlastDbCheckApplication::new());
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
