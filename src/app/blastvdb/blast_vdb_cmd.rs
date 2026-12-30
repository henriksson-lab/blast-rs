//! app/blastvdb/blast_vdb_cmd: sequences of and information about SRA runs and WGS projects.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use crate::algo::blast::api::blast_exception::CBlastException;
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::blast_input::CInputException;
use crate::algo::blast::blastinput::blast_input_aux::CArgAllowValuesGreaterThanOrEqual;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::vdb::vdb2blast_util::*;
use crate::algo::blast::vdb::vdbalias::CVDBAliasUtil;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::EDependency::*;
use ncbi_toolkit::corelib::ncbiargs::EType::*;
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::*;
use ncbi_toolkit::corelib::ncbitime::{CStopWatch, EStart};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::fasta_ostream::CFastaOstream;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::rc::Rc;
use std::sync::Arc;

/// The application class
struct CBlastVdbCmdApp {
    /// All runs, with their paths
    m_allDbs: string,
    /// The names given
    m_origDbs: string,
    m_isRef: bool,
    m_includeFilteredReads: bool,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

/// Class to extract sequences in the format of the user
struct CVdbFastaExtractor {
    m_VdbBlastDB: Rc<CVDBBlastUtil>,
    m_Out: CNcbiOstream,
    m_LineWidth: TSeqPos,
    m_Seperators: Vec<string>,
    m_ReplTypes: Vec<u8>,
    m_FastaOnly: bool,
}

/// `exit(1)`: what is written so far is kept
fn s_exit() -> ! {
    CNcbiOstream::cout().flush();
    std::process::exit(1);
}

impl CVdbFastaExtractor {
    fn new(sraobj: Rc<CVDBBlastUtil>, out: CNcbiOstream, fmt_spec: &string, line_width: TSeqPos) -> Result<Self, CException> {
        let mut m_Seperators = vec![];
        let mut m_ReplTypes = vec![];
        let mut sp = string::new();
        // the character after the end is 0 in the original too
        let mut chars = fmt_spec.iter().copied();
        while let Some(c) = chars.next() {
            if c != b'%' {
                sp.push(c);
                continue;
            }
            match chars.next().unwrap_or(0) {
                b'%' => sp.push(b'%'),
                c => {
                    m_ReplTypes.push(c);
                    m_Seperators.push(std::mem::take(&mut sp));
                }
            }
        }
        m_Seperators.push(sp);
        if m_ReplTypes.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Invalid format specification");
        }
        let m_FastaOnly = m_ReplTypes.contains(&b'f');
        Ok(CVdbFastaExtractor { m_VdbBlastDB: sraobj, m_Out: out, m_LineWidth: line_width, m_Seperators, m_ReplTypes, m_FastaOnly })
    }

    fn x_fasta(&self) -> CFastaOstream {
        let mut fasta = CFastaOstream::new(self.m_Out.clone());
        fasta.set_width(self.m_LineWidth);
        fasta.set_all_flags(CFastaOstream::fKeepGTSigns | CFastaOstream::fNoExpensiveOps);
        fasta
    }

    /// `CFastaOstream::Write(const CBioseq&)`
    fn x_write_fasta(fasta: &mut CFastaOstream, bioseq: CBioseq) -> Result<(), CException> {
        let scope = CScope::new();
        let handle = scope.add_bioseq(&Arc::new(bioseq), CObjectManager::kPriority_Default)?;
        fasta.write(&handle, None)
    }

    fn write_id(&self, seqid: &CSeq_id) -> Result<(), CException> {
        let bioseq = self.m_VdbBlastDB.create_bioseq_from_vdb_seq_id(seqid)?;
        if self.m_FastaOnly { Self::x_write_fasta(&mut self.x_fasta(), bioseq) } else { self.write(&bioseq, -1) }
    }

    /// `oid`: -1 if it isn't known
    fn write(&self, bioseq: &CBioseq, mut oid: i32) -> Result<(), CException> {
        let out = &self.m_Out;
        let si = &bioseq.inst;
        let Some(d) = &si.seq_data else {
            err_post(eDiag_Error, b"Bioseq constains no sequence data");
            return Ok(());
        };
        for (separator, repl_type) in self.m_Seperators.iter().zip(&self.m_ReplTypes) {
            out.write(separator);
            let id = || deref(bioseq.id.first());
            match repl_type {
                b's' => out.write(if let CSeq_data::e_Iupacna(CIUPACna(seq)) = d { &seq[..] } else { b"N/A" }),
                b'a' => out.write(id()?.get_seq_id_string(true)),
                b'i' => out.write(id()?.as_fasta_string()),
                b'o' => {
                    if oid == -1 {
                        oid = self.m_VdbBlastDB.get_oid_from_vdb_seq_id(id()?)? as i32;
                    }
                    out.write(oid.to_string());
                }
                b't' => match bioseq.descr.as_ref().and_then(|d| d.0.first()) {
                    Some(CSeqdesc::e_Title(t)) => out.write(t),
                    _ => out.write("N/A"),
                },
                b'l' => out.write(si.length.map_or("N/A".to_string(), |l| l.to_string())),
                _ => NCBI_THROW!(CInputException, eInvalidInput, STR!("Unrecognized format specification: '%", [*repl_type], "'")),
            }
        }
        out.write(&self.m_Seperators[self.m_Seperators.len() - 1]);
        out.write("\n");
        out.flush();
        Ok(())
    }

    fn dump_all(&self) -> Result<(), CException> {
        let seqsrc = self.m_VdbBlastDB.get_sra_seq_src()?;
        let itr = unsafe { blast_seq_src_iterator_new_ex(1) };
        let mut fasta = self.x_fasta();
        loop {
            let oid = unsafe { blast_seq_src_iterator_next(seqsrc, itr) };
            if oid == BLAST_SEQSRC_EOF {
                break;
            }
            if oid == BLAST_SEQSRC_ERROR {
                err_post(eDiag_Error, b"Iterator returns BLAST_SEQSRC_ERROR");
                s_exit();
            }
            let Some(bioseq) = self.m_VdbBlastDB.create_bioseq_from_oid(oid as i64 as u64)? else {
                err_post(eDiag_Error, b"Empty Bioseq");
                if self.m_FastaOnly {
                    s_exit();
                }
                continue;
            };
            if self.m_FastaOnly {
                Self::x_write_fasta(&mut fasta, bioseq)?;
            } else {
                self.write(&bioseq, oid)?;
            }
        }
        unsafe { blast_seq_src_iterator_free(itr) };
        Ok(())
    }
}

/// Those of the runs with aligned reads and the others, each followed by a space
fn s_get_csra_dbs(db_list: &string) -> Result<(string, string), CException> {
    let (mut csra_list, mut not_csra_list) = (string::new(), string::new());
    let mut dbs = vec![];
    NStr::split(db_list, b" ", &mut dbs, 0)?;
    for db in &dbs {
        let list = if CVDBBlastUtil::is_csra(db)? { &mut csra_list } else { &mut not_csra_list };
        list.extend_from_slice(db);
        list.push(b' ');
    }
    Ok((csra_list, not_csra_list))
}

/// A name of something in the output with a list, on lines of its own if it is long
fn s_print_list(title: &str, list: &string, line_width: usize, out: &CNcbiOstream) {
    out.write(title);
    if list.len() > line_width {
        out.write("\n");
        let mut print_str = vec![];
        NStr::wrap(list, line_width, &mut print_str, 0, b"", b"");
        for line in print_str {
            out.write(STR!(line, "\n"));
        }
    } else {
        out.write(STR!(list, "\n"));
    }
}

/// The same with a line for each name
fn s_print_names(title: &str, names: &[string], out: &CNcbiOstream) {
    out.write(title);
    if names.is_empty() {
        out.write("None\n");
    } else {
        out.write("\n");
        for name in names {
            out.write(STR!(name, "\n"));
        }
    }
}

fn s_with_commas(x: u64) -> string {
    NStr::int_to_string_with_commas(x as i64)
}

impl CBlastVdbCmdApp {
    fn new() -> Result<Self, CException> {
        let mut app = CBlastVdbCmdApp {
            m_allDbs: string::new(),
            m_origDbs: string::new(),
            m_isRef: false,
            m_includeFilteredReads: false,
            m_UsageReport: CBlastUsageReport::new()?,
            m_StopWatch: CStopWatch::new(EStart::eStart),
        };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
            app.m_UsageReport.add_param(EUsageParams::eProgram, "blast_vdb_cmd");
        }
        Ok(app)
    }

    /// Get the queries: values of -entry or lines of -entry_batch
    fn x_get_queries(&self, args: &CArgs) -> Result<Vec<string>, CException> {
        let mut retval = vec![];
        if args.is_set("entry") {
            let entry = args.get("entry")?.as_string()?;
            if entry.contains(&b',') {
                NStr::split(entry, b",", &mut retval, 0)?;
            } else {
                retval.push(entry.clone());
            }
        } else if args.is_set("entry_batch") {
            let mut input = args.get("entry_batch")?.as_input_file()?;
            while !input.fail() {
                let mut line = string::new();
                ncbi_getline_eol(&mut input, &mut line);
                if !line.is_empty() {
                    retval.push(line);
                }
            }
        } else {
            NCBI_THROW!(CInputException, eInvalidInput, "Must specify query type: one of 'entry', or 'entry_batch'");
        }
        if retval.is_empty() {
            NCBI_THROW!(CInputException, eInvalidInput, "Entry not found in BLAST database");
        }
        Ok(retval)
    }

    fn x_extractor(&self, args: &CArgs, util: Rc<CVDBBlastUtil>) -> Result<CVdbFastaExtractor, CException> {
        let out = args.get("out")?.as_output_file(0)?;
        CVdbFastaExtractor::new(util, out, args.get("outfmt")?.as_string()?, args.get("line_length")?.as_integer()? as TSeqPos)
    }

    fn x_dump_all(&self, args: &CArgs) -> Result<(), CException> {
        // Without aligned reads there is nothing to dump for -ref, which the original doesn't handle
        self.x_extractor(args, deref(self.x_get_vdb_blast_util(self.m_isRef)?)?)?.dump_all()
    }

    /// Writes one of the entries
    fn x_write_entry(seq_fmt: &CVdbFastaExtractor, seq_fmt_csra: Option<&CVdbFastaExtractor>, query: &mut string) -> Result<(), CException> {
        let seq_id = match CSeq_id::from_string(query, CSeq_id::fParse_AnyRaw) {
            Ok(id) => id,
            Err(_) => {
                *query = STR!("SRA:", &*query);
                CSeq_id::from_string(query, CSeq_id::fParse_AnyRaw)?
            }
        };
        match CVDBBlastUtil::vdb_id_type(&seq_id) {
            eSRAId | eWGSId => seq_fmt.write_id(&seq_id),
            eCSRALocalRefId | eCSRARefId => match seq_fmt_csra {
                Some(seq_fmt_csra) => seq_fmt_csra.write_id(&seq_id),
                None => NCBI_THROW!(CInputException, eInvalidInput, STR!(query, ": CSRA ref seq id for non CSRA db")),
            },
            eUnknownId => NCBI_THROW!(CInputException, eInvalidInput, STR!(query, " is not a valid SRA, CSRA ref or WGS id")),
        }
    }

    /// Processes all requests for sequences; returns 1 if there were errors
    fn x_process_search_request(&self, args: &CArgs) -> Result<i32, CException> {
        if args.is_set("entry") && args.get("entry")?.as_string()? == b"all" {
            if let Err(e) = self.x_dump_all(args) {
                err_post(eDiag_Error, if e.is_std() { b"Failed to retrieve requested item" } else { e.get_msg() });
                return Ok(1);
            }
            return Ok(0);
        }

        let mut queries = self.x_get_queries(args)?;
        let seq_fmt = self.x_extractor(args, deref(self.x_get_vdb_blast_util(false)?)?)?;
        let seq_fmt_csra = match self.x_get_vdb_blast_util(true)? {
            Some(util_csra) => Some(self.x_extractor(args, util_csra)?),
            None => None,
        };
        let mut errors_found = false;
        for query in &mut queries {
            if let Err(e) = Self::x_write_entry(&seq_fmt, seq_fmt_csra.as_ref(), query) {
                err_post(eDiag_Error, if e.is_std() { b"Failed to retrieve requested item" } else { e.get_msg() });
                errors_found = true;
            }
        }
        Ok(errors_found as i32)
    }

    fn x_init_application_data(&mut self, args: &CArgs) -> Result<(), CException> {
        let mut strAllRuns = string::new();
        if args.is_set("db") {
            strAllRuns = args.get("db")?.as_string()?.clone();
        } else {
            let mut input = args.get("dbs_file")?.as_input_file()?;
            loop {
                let mut line = string::new();
                ncbi_getline(&mut input, &mut line, b'\n');
                if input.fail() {
                    break;
                }
                if !line.is_empty() {
                    strAllRuns.extend_from_slice(&line);
                    strAllRuns.push(b' ');
                }
            }
        }
        self.m_origDbs = NStr::join(&NStr::split_views(&strAllRuns, b"\n\t ", NStr::fSplit_Tokenize), b" ");
        self.m_isRef = args.is_set("ref");
        self.m_includeFilteredReads = args.is_set("include_filtered_reads");
        Ok(())
    }

    fn x_get_full_paths(&mut self) -> Result<(), CException> {
        let mut vdbs = vec![];
        CVDBAliasUtil::find_vdb_paths(&self.m_origDbs, false, &mut vdbs, None, None, true, true, true)?;
        self.m_allDbs = NStr::join(&vdbs, b" ");
        Ok(())
    }

    /// `None` if the reference sequences are wanted and no run has any
    fn x_get_vdb_blast_util(&self, isCSRA: bool) -> Result<Option<Rc<CVDBBlastUtil>>, CException> {
        let csra_list;
        let (dbs, what) = if isCSRA {
            csra_list = s_get_csra_dbs(&self.m_allDbs)?.0;
            if csra_list.is_empty() {
                return Ok(None);
            }
            (&csra_list, "library csra")
        } else {
            (&self.m_allDbs, "library")
        };
        let sw = CStopWatch::new(EStart::eStart);
        let util = CVDBBlastUtil::new(dbs, true, isCSRA, self.m_includeFilteredReads)?;
        log_post(eDiag_Info, &STR!("PERF: blast_vdb ", what, " initialization: ", sw.as_smart_string(0)?));
        Ok(Some(util))
    }

    /// Prints the information about the runs
    fn x_print_blast_database_information(&self, args: &CArgs) -> Result<i32, CException> {
        let out = &args.get("out")?.as_output_file(0)?;
        let line_width = args.get("line_length")?.as_integer()? as usize;
        let (csra_dbs, not_csra_dbs) = s_get_csra_dbs(&self.m_allDbs)?;

        let sw = CStopWatch::new(EStart::eStart);
        let (num_seqs, length, max_seq_length, av_seq_length) = CVDBBlastUtil::get_vdb_stats_lengths(&self.m_allDbs, false)?;
        let (ref_num_seqs, ref_length) = if csra_dbs.is_empty() { (0, 0) } else { CVDBBlastUtil::get_vdb_stats(&csra_dbs, true)? };
        let time = sw.as_smart_string(0)?;

        s_print_list("Database(s): ", &self.m_origDbs, line_width, out);
        s_print_list("Database(s) Full Path: ", &self.m_allDbs, line_width, out);
        out.write(STR!("\t", s_with_commas(num_seqs), " sequences; ", s_with_commas(length), " total bases (unclipped)\n"));
        out.write(STR!("\tLongest sequence: ", s_with_commas(max_seq_length), " bases\n"));
        out.write(STR!("\tAverage sequence: ", s_with_commas(av_seq_length), " bases\n"));
        if !csra_dbs.is_empty() {
            if !not_csra_dbs.is_empty() {
                s_print_list("CSRA Database(s): ", &csra_dbs, line_width, out);
            }
            out.write(STR!("\t", s_with_commas(ref_num_seqs), " ref sequences; ", s_with_commas(ref_length), " total ref bases\n"));
        }
        out.flush();
        log_post(eDiag_Info, &STR!("PERF: Get all BLASTDB metadata: ", time));
        Ok(0)
    }

    fn x_print_vdb_paths(&self, args: &CArgs, recursive: bool) -> Result<i32, CException> {
        let out = &args.get("out")?.as_output_file(0)?;
        let (mut vdbs, mut vdb_alias, mut db_alias) = (vec![], vec![], vec![]);
        let sw = CStopWatch::new(EStart::eStart);
        CVDBAliasUtil::find_vdb_paths(&self.m_origDbs, false, &mut vdbs, Some(&mut db_alias), Some(&mut vdb_alias), recursive, true, true)?;
        let time = sw.as_smart_string(0)?;
        s_print_names("VDB(s): ", &vdbs, out);
        if recursive {
            s_print_names("VDB Alias File(s): ", &vdb_alias, out);
            s_print_names("Blats DB Alias File(s): ", &db_alias, out);
        }
        out.flush();
        log_post(eDiag_Info, &STR!("PERF: Get Paths : ", time));
        Ok(0)
    }

    /// The try block of `Run`: `None` if the program ends without a report of its options
    fn x_run(&mut self, args: &CArgs, status: &mut i32) -> Result<bool, CException> {
        for (name, recursive) in [("paths", false), ("paths_all", true)] {
            if args.is_set(name) {
                *status = self.x_print_vdb_paths(args, recursive)?;
                return Ok(false);
            }
        }
        self.x_get_full_paths()?;
        if args.is_set("info") {
            *status = self.x_print_blast_database_information(args)?;
        } else if args.is_set("entry") || args.is_set("entry_batch") {
            *status = self.x_process_search_request(args)?;
        }
        Ok(true)
    }

    fn x_add_cmd_options(&mut self, args: &CArgs) -> Result<(), CException> {
        let report = &mut self.m_UsageReport;
        if args.is_set("info") {
            report.add_param(EUsageParams::eDBInfo, &true);
        } else if args.is_set("entry") || args.is_set("entry_batch") {
            report.add_param(EUsageParams::eDBEntry, &true);
            if args.is_set("entry") && args.get("entry")?.as_string()? == b"all" {
                report.add_param(EUsageParams::eDBDumpAll, &true);
            }
        }
        if args.is_set("outfmt") {
            report.add_param(EUsageParams::eOutputFmt, args.get("outfmt")?.as_string()?);
        }
        if !self.m_origDbs.is_empty() {
            report.add_param(EUsageParams::eDBName, &self.m_origDbs);
        }
        Ok(())
    }
}

impl Drop for CBlastVdbCmdApp {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed());
    }
}

impl CNcbiApplication for CBlastVdbCmdApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);
        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), "BLAST-VDB Cmd", 78);

        arg_desc.set_current_group("VDB 'BLASTDB' options");
        arg_desc.add_key("db", "VDB_ACCESSIONS", "List of whitespace-separated VDB accessions", eString, 0)?;
        arg_desc.add_key("dbs_file", "Input_File_with_VDB_ACCESSIONS", "File with a newline delimited list of VDB Run accessions", eInputFile, 0)?;
        arg_desc.set_dependency("db", eExcludes, "dbs_file");

        arg_desc.add_default_key(
            "outfmt",
            "format",
            "Output format, where the available format specifiers are:\n\
             \t\t%f means sequence in FASTA format\n\
             \t\t%s means sequence data (without defline)\n\
             \t\t%a means accession\n\
             \t\t%o means ordinal id (OID)\n\
             \t\t%i means sequence id\n\
             \t\t%t means sequence title\n\
             \t\t%l means sequence length\n\
             \tFor every format except '%f', each line of output will correspond\n\tto a sequence.\n",
            eString,
            "%f",
        )?;

        arg_desc.set_current_group("Retrieval options");
        arg_desc.add_optional_key(
            "entry",
            "sequence_identifier",
            "Comma-delimited search string(s) of sequence identifiers:\n\te.g.: 'gnl|SRR|SRR066117.18823.2', or 'all' to select all\n\tsequences in the database",
            eString,
        )?;
        arg_desc.add_optional_key("entry_batch", "input_file", "Input file for batch processing (Format: one entry per line)", eInputFile)?;
        arg_desc.set_dependency("entry_batch", eExcludes, "entry");
        arg_desc.add_default_key("line_length", "number", "Line length for output", eInteger, "80")?;
        arg_desc.set_constraint("line_length", CArgAllowValuesGreaterThanOrEqual::new(1))?;
        arg_desc.add_flag("include_filtered_reads", "Include Filtered reads", true)?;
        arg_desc.set_dependency("include_filtered_reads", eExcludes, "info");
        for exclusion in ["entry", "entry_batch"] {
            arg_desc.set_dependency(exclusion, eExcludes, "info");
        }
        arg_desc.add_flag("info", "Print VDB information", true)?;
        arg_desc.add_flag("ref", "Dump reference seqs", true)?;
        for exclusion in ["info", "entry_batch", "include_filtered_reads"] {
            arg_desc.set_dependency("ref", eExcludes, exclusion);
        }
        arg_desc.add_flag("paths", "Get top level paths", true)?;
        arg_desc.add_flag("paths_all", "Get all vdb and alias paths", true)?;
        for exclude_path in ["scan_uncompressed", "scan_compressed", "info", "entry", "entry_batch", "include_filtered_reads"] {
            arg_desc.set_dependency("paths", eExcludes, exclude_path);
            arg_desc.set_dependency("paths_all", eExcludes, exclude_path);
        }

        arg_desc.set_current_group("Output configuration options");
        arg_desc.add_default_key("out", "output_file", "Output file name", eOutputFile, "-")?;
        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = 0;
        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"blast_vdb_cmd");
        self.x_init_application_data(args)?;
        match self.x_run(args, &mut status) {
            Ok(true) => {}
            Ok(false) => return Ok(status),
            Err(e) => {
                if !e.is_std() {
                    log_post(eDiag_Error, &STR!("VDB Blast error: ", e.get_msg()));
                }
                status = 1;
            }
        }
        self.x_add_cmd_options(args)?;
        self.m_UsageReport.add_param(EUsageParams::eExitStatus, &status);
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CBlastVdbCmdApp::new());
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
