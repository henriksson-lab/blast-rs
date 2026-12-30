//! app/blastdb/blastdb_aliastool: creates aliases for BLAST databases, and converts lists of ids to binary files.
//!
//! `process_as_tis` is only an option of the original's internal build (`NCBI_TI`), so ids are always read as GIs.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::blast_input::CInputException;
use crate::algo::blast::blastinput::blast_input_aux::CArgAllowValuesGreaterThanOrEqual;
use crate::algo::blast::blastinput::cmdline_flags::{kArgDb, kArgDbTitle, kArgDbType, kArgGiList, kArgSeqIdList, kArgTaxIdListFile};
use crate::app::blast::blast_app_util::catch_all;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiargs::{EDependency::*, EType::*};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CFile;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiOfstream, CNcbiOstream, ncbi_getline_delims, ncbi_getline_eol};
use ncbi_toolkit::corelib::ncbitime::{CStopWatch, CTime, EStart, kDefaultFormatTime};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::r#impl::seqdbgeneral::CSeqDB_Path;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{self, CSeqDB};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqidlist_reader::CBlastSeqidlistFile;
use ncbi_toolkit::objtools::blast::seqdb_writer::seqidlist_writer::write_blast_seqidlist_file;
use ncbi_toolkit::objtools::blast::seqdb_writer::writedb::{self, *};
use ncbi_toolkit::{NCBI_THROW, STR};
use std::ffi::OsStr;
use std::os::unix::ffi::OsStrExt;
use std::sync::Arc;

/// Operation modes supported by this program
#[derive(Clone, Copy, PartialEq, Eq)]
enum EOperationMode {
    /// Create alias files
    eCreateAlias,
    /// Convert gi files from text to binary format
    eConvertGiFile,
    eConvertSeqIDFile,
    eSeqIDFileInfo,
}
use EOperationMode::*;

/// The application class
struct CBlastDBAliasApp {
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

impl Drop for CBlastDBAliasApp {
    fn drop(&mut self) {
        let t = self.m_StopWatch.elapsed();
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &t);
    }
}

/// Documentation for this program
const DOCUMENTATION: &str = "\n\n\
This application has three modes of operation:\n\n\
1) GI file conversion:\n\
\x20  Converts a text file containing GIs (one per line) to a more efficient\n\
\x20  binary format. This can be provided as an argument to the -gilist option\n\
\x20  of the BLAST search command line binaries or to the -gilist option of\n\
\x20  this program to create an alias file for a BLAST database (see below).\n\n\
2) Alias file creation (restricting with GI List or Sequence ID List):\n\
\x20  Creates an alias for a BLAST database and a GI or ID list which\n\
\x20  restricts this database. This is useful if one often searches a subset\n\
\x20  of a database (e.g., based on organism or a curated list). The alias\n\
\x20  file makes the search appear as if one were searching a regular BLAST\n\
\x20  database rather than the subset of one.\n\n\
3) Alias file creation (aggregating BLAST databases):\n\
\x20  Creates an alias for multiple BLAST databases. All databases must be of\n\
\x20  the same molecule type (no validation is done). The relevant options are\n\
\x20  -dblist and -num_volumes.\n";

const kOutput: &str = "out";

/// `args[name].AsString()`
fn s_string(args: &CArgs, name: &str) -> Result<string, CException> {
    Ok(args.get(name)?.as_string()?.clone())
}

fn s_not_found(file: &string) -> Result<(), CException> {
    if !CFile::new(file).exists() {
        NCBI_THROW!(CSeqDBException, eFileErr, STR!(file, " not found"));
    }
    Ok(())
}

impl CBlastDBAliasApp {
    fn new() -> Result<Self, CException> {
        let mut app = CBlastDBAliasApp { m_UsageReport: CBlastUsageReport::new()?, m_StopWatch: CStopWatch::new(EStart::eStart) };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
            app.m_UsageReport.add_param(EUsageParams::eProgram, "blastdb_aliastool");
        }
        Ok(app)
    }

    /// Determine what mode of operation is being used
    fn x_get_operation_mode(&self, args: &CArgs) -> EOperationMode {
        let mut retval = eCreateAlias;
        if args.is_set("gi_file_in") {
            retval = eConvertGiFile;
        }
        if args.is_set("seqid_file_in") {
            retval = eConvertSeqIDFile;
        }
        if args.is_set("seqid_file_info") {
            retval = eSeqIDFileInfo;
        }
        retval
    }

    /// Converts a file of GIs into a binary file; the names of the files, if given, are for the message.
    fn convert_gi_file(&self, input: &mut CNcbiIstream, output: &mut CNcbiOfstream, fnames: Option<(&string, &string)>) -> Result<i32, CException> {
        let product = "GI";

        let mut builder = CBinaryListBuilder::new(writedb::EIdType::eGi);

        let mut line_ctr = 0u32;
        while !input.fail() {
            let mut line = string::new();
            ncbi_getline_eol(input, &mut line);
            input.check_failure()?;
            line_ctr += 1;
            if !line.is_empty() {
                if line[0] == b'#' {
                    continue;
                }
                match NStr::string_to_int8(&line, 0, 10) {
                    Ok(id) => builder.append_id(id),
                    Err(e) => err_post(eDiag_Warning, &STR!("error in line ", line_ctr.to_string(), ": ", e.get_msg())),
                }
            }
        }

        builder.write(output);
        if let Some((input_fname, output_fname)) = fnames {
            log_post(eDiag_Error, &STR!("Converted ", builder.size().to_string(), " ", product, "s from ", input_fname, " to binary format in ", output_fname));
        } else {
            log_post(eDiag_Error, &STR!("Converted ", builder.size().to_string(), " ", product, "s into binary ", product, " file"));
        }
        Ok(0)
    }

    /// Creates an alias file
    fn create_alias_file(&self, args: &CArgs) -> Result<(), CException> {
        let mut title = string::new();

        if args.is_set(kArgDb) && !args.is_set(kArgGiList) && !args.is_set(kArgSeqIdList) && !args.is_set(kArgTaxIdListFile) && !args.is_set("oid_masks") {
            NCBI_THROW!(CInputException, eInvalidInput, "Either gilist, seqid_list, taxidlist or oid_masks must be specified if database name is used");
        }

        if args.is_set(kArgDbTitle) {
            title = s_string(args, kArgDbTitle)?;
        } else if args.is_set(kArgDb) {
            let mut orig_db_name = string::new();
            let orig_db = CSeqDB_Path::new(&s_string(args, kArgDb)?);
            unsafe { orig_db.find_base_name().get_string(&mut orig_db_name) };
            title = STR!(orig_db_name, " limited by ");
            if args.is_set(kArgGiList) {
                title.extend(s_string(args, kArgGiList)?);
            } else if args.is_set(kArgSeqIdList) {
                title.extend(s_string(args, kArgSeqIdList)?);
            } else if args.is_set(kArgTaxIdListFile) {
                title.extend(s_string(args, kArgTaxIdListFile)?);
            } else if args.get("oid_masks")?.as_integer()? & fExcludeModel != 0 {
                title.extend(b"exclude model oid masks");
            }
        }

        let dbtype = s_string(args, kArgDbType)?;
        let seq_type = if dbtype == b"prot" { ESeqType::eProtein } else { ESeqType::eNucleotide };

        let mut gilist = if args.is_set(kArgGiList) { s_string(args, kArgGiList)? } else { string::new() };
        if !gilist.is_empty() {
            s_not_found(&gilist)?;
            if !seq_db_is_binary_gi_list(&gilist)? {
                let mol_type = dbtype[0];
                debug_assert!(mol_type == b'p' || mol_type == b'n');
                gilist = STR!(s_string(args, kOutput)?, ".", [mol_type], ".gil");
                let ifname = s_string(args, kArgGiList)?;
                let mut input = match std::fs::File::open(OsStr::from_bytes(&ifname)) {
                    Ok(f) => CNcbiIstream::from_file(f),
                    Err(_) => CNcbiIstream::from_string(string::new()),
                };
                let mut output = CNcbiOfstream::new(&gilist);
                self.convert_gi_file(&mut input, &mut output, Some((&ifname, &gilist)))?;
            }
        }
        if args.is_set("dblist") {
            // This will throw an exception if the databases are of different types
            let db_seqtype = if seq_type == ESeqType::eProtein { seqdb::ESeqType::eProtein } else { seqdb::ESeqType::eNucleotide };
            CSeqDB::new(&s_string(args, "dblist")?, db_seqtype, None, None)?;
        }

        let alias_type = EAliasFileFilterType::eGiList;
        let has_list = args.is_set("dblist") || args.is_set("dblist_file");
        if has_list {
            let dbs2aggregate = self.x_get_dbs_to_aggregate(args, "dblist", "dblist_file")?;
            write_db_create_alias_file(&s_string(args, kOutput)?, &dbs2aggregate, seq_type, &gilist, &title, alias_type)?;
        } else if args.is_set("num_volumes") {
            let num_vols = args.get("num_volumes")?.as_integer()? as u32;
            write_db_create_alias_file_volumes(&s_string(args, kOutput)?, num_vols, seq_type, &title)?;
        } else if args.is_set(kArgDb) && args.is_set(kArgGiList) {
            write_db_create_alias_file_names(&s_string(args, kOutput)?, &s_string(args, kArgDb)?, seq_type, &gilist, &title, alias_type)?;
        } else if args.is_set(kArgDb) && args.is_set(kArgSeqIdList) {
            let seqid_list = s_string(args, kArgSeqIdList)?;
            if !seqid_list.is_empty() {
                s_not_found(&seqid_list)?;
            }
            write_db_create_alias_file_names(&s_string(args, kOutput)?, &s_string(args, kArgDb)?, seq_type, &seqid_list, &title, EAliasFileFilterType::eSeqIdList)?;
        } else if args.is_set(kArgDb) && args.is_set(kArgTaxIdListFile) {
            let taxid_list = s_string(args, kArgTaxIdListFile)?;
            if !taxid_list.is_empty() {
                s_not_found(&taxid_list)?;
            }
            write_db_create_alias_file_names(&s_string(args, kOutput)?, &s_string(args, kArgDb)?, seq_type, &taxid_list, &title, EAliasFileFilterType::eTaxIdList)?;
        } else if args.is_set(kArgDb) && args.is_set("oid_masks") {
            write_db_create_oid_mask_db(&s_string(args, kArgDb)?, &s_string(args, kOutput)?, seq_type, args.get("oid_masks")?.as_integer()?, &title)?;
        }

        if args.is_set("vdblist") || args.is_set("vdblist_file") {
            let is_protein = seq_type == ESeqType::eProtein;
            if has_list {
                let fname = STR!(s_string(args, kOutput)?, if is_protein { ".pal" } else { ".nal" });
                self.x_add_vdbs_to_alias_file(args, &fname, true, &string::new())?;
            } else {
                let fname = STR!(s_string(args, kOutput)?, if is_protein { ".pvl" } else { ".nvl" });
                let title = if args.is_set("title") { s_string(args, "title")? } else { string::new() };
                self.x_add_vdbs_to_alias_file(args, &fname, false, &title)?;
            }
        }
        Ok(())
    }

    fn x_add_vdbs_to_alias_file(&self, args: &CArgs, filename: &string, append: bool, title: &string) -> Result<(), CException> {
        let vdbs = self.x_get_dbs_to_aggregate(args, "vdblist", "vdblist_file")?;
        if vdbs.is_empty() {
            log_post(eDiag_Warning, b"Empty vdb list");
            return Ok(());
        }
        let mut alias_file = if append { CNcbiOfstream::new_append(filename) } else { CNcbiOfstream::new(filename) };
        if !append {
            alias_file.write(&STR!("#\n# Alias file created ", CTime::current().as_string(kDefaultFormatTime)?, "\n#\n"));
        }
        if !title.is_empty() {
            alias_file.write(&STR!("TITLE ", title, "\n"));
        }
        alias_file.write(b"VDBLIST ");
        for iter in &vdbs {
            alias_file.write(&STR!("\"", iter, "\" "));
        }
        alias_file.write(b"\n");
        Ok(())
    }

    fn x_get_dbs_to_aggregate(&self, args: &CArgs, dbs: &str, file: &str) -> Result<Vec<string>, CException> {
        let mut retval = Vec::new();
        if args.is_set(dbs) {
            NStr::split(&s_string(args, dbs)?, b" ", &mut retval, 0)?;
        } else if args.is_set(file) {
            let mut input = args.get(file)?.as_input_file()?;
            let mut line = string::new();
            loop {
                ncbi_getline_delims(&mut input, &mut line, b"\n");
                if input.fail() {
                    break;
                }
                let line = NStr::truncate_spaces(&line);
                if line.is_empty() {
                    continue;
                }
                retval.push(line.to_vec());
            }
        } else {
            std::process::abort();
        }
        Ok(retval)
    }

    fn x_convert_seq_idfile(&self, args: &CArgs) -> Result<i32, CException> {
        let mut input = args.get("seqid_file_in")?.as_input_file()?;
        let in_filename = s_string(args, "seqid_file_in")?;
        let out_filename = if args.is_set("seqid_file_out") { s_string(args, "seqid_file_out")? } else { STR!(in_filename, ".bsl") };

        let mut title = string::new();
        if args.is_set("seqid_title") {
            title = s_string(args, "seqid_title")?;
        } else {
            let path = CSeqDB_Path::new(&in_filename);
            unsafe { path.find_file_name().get_string(&mut title) };
        }

        let mut output = CNcbiOfstream::new(&out_filename);
        let mut seqid_list = Vec::new();
        while !input.fail() {
            let mut line = string::new();
            ncbi_getline_eol(&mut input, &mut line);
            input.check_failure()?;
            if !line.is_empty() {
                if line[0] == b'#' {
                    continue;
                }
                seqid_list.push(line);
            }
        }

        if args.is_set("seqid_db") {
            let mut r#type = seqdb::ESeqType::eUnknown;
            if args.is_set("seqid_dbtype") {
                r#type = if s_string(args, "seqid_dbtype")?[0] == b'p' { seqdb::ESeqType::eProtein } else { seqdb::ESeqType::eNucleotide };
            }
            let seqdb = CSeqDB::new(&s_string(args, "seqid_db")?, r#type, None, None)?;
            write_blast_seqidlist_file(&seqid_list, &mut output, &title, Some(&seqdb))
        } else {
            write_blast_seqidlist_file(&seqid_list, &mut output, &title, None)
        }
    }

    fn x_seq_idfile_info(&self, args: &CArgs) -> Result<(), CException> {
        let mut os = string::new();
        let r = CBlastSeqidlistFile::print_seqidlist_info(&s_string(args, "seqid_file_info")?, &mut os);
        CNcbiOstream::cout().write(&os);
        r
    }

    fn x_run(&self, args: &CArgs, status: &mut i32) -> Result<(), CException> {
        match self.x_get_operation_mode(args) {
            eConvertGiFile => {
                let mut input = args.get("gi_file_in")?.as_input_file()?;
                let gi_file_out = if args.is_set("gi_file_out") { s_string(args, "gi_file_out")? } else { STR!(s_string(args, "gi_file_in")?, ".bgl") };
                // Add scope to ensure the output file is closed (and written) before the check
                {
                    let mut output = CNcbiOfstream::new(&gi_file_out);
                    *status = self.convert_gi_file(&mut input, &mut output, None)?;
                }
                if !CFile::new(&gi_file_out).exists() {
                    NCBI_THROW!(CSeqDBException, eFileErr, STR!(gi_file_out, " not written"));
                }
            }
            eConvertSeqIDFile => *status = self.x_convert_seq_idfile(args)?,
            eSeqIDFileInfo => self.x_seq_idfile_info(args)?,
            eCreateAlias => self.create_alias_file(args)?,
        }
        Ok(())
    }

    fn x_add_cmd_options(&mut self, args: &CArgs) {
        let mut add = |mode: &str| self.m_UsageReport.add_param(EUsageParams::eDBAliasMode, mode);
        let has_list = args.is_set("dblist") || args.is_set("dblist_file");
        if args.is_set("gi_file_in") {
            add("gi_file_conversion");
        } else if args.is_set("seqid_file_in") {
            add("seqid_file_conversion");
        } else if args.is_set("seqid_file_info") {
            add("get_seqid_file_info");
        }

        if has_list || args.is_set("num_volumes") {
            add("create_alias_db");
        } else if args.is_set(kArgDb) && args.is_set(kArgGiList) {
            add("create_gilist_alias_db");
        } else if args.is_set(kArgDb) && args.is_set(kArgSeqIdList) {
            add("create_seqidlist_alias_db");
        } else if args.is_set(kArgDb) && args.is_set(kArgTaxIdListFile) {
            add("create_taxidlist_alias_db");
        }

        if args.is_set("vdblist") || args.is_set("vdblist_file") {
            add(if has_list { "add_vdblist" } else { "create_vdb_alias_db" });
        }
    }
}

impl CNcbiApplication for CBlastDBAliasApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), STR!("Application to create BLAST database aliases, version ", blast_version_print(), DOCUMENTATION), 78);

        let dflt = "Default = input file name provided to -gi_file_in argument with the .bgl extension";
        let dflt_seqid = "Default = input file name provided to -seqid_file_in argument";
        // sets of the original, so in this order
        const exclusions: [&str; 14] = [kArgDb, "dblist", kArgDbType, kArgGiList, "num_volumes", kOutput, "seqid_db", "seqid_dbtype", "seqid_file_in", "seqid_file_info", "seqid_file_out", kArgSeqIdList, kArgDbTitle, "vdblist"];
        const seqid_exclusions: [&str; 9] = [kArgDb, "dblist", kArgDbType, kArgGiList, "num_volumes", kOutput, kArgSeqIdList, kArgDbTitle, "vdblist"];
        const seqid_info_exclusions: [&str; 11] = [kArgDb, "dblist", kArgDbType, kArgGiList, "num_volumes", kOutput, "seqid_file_in", "seqid_file_out", kArgSeqIdList, kArgDbTitle, "vdblist"];

        arg_desc.set_current_group("GI file conversion options");
        arg_desc.add_optional_key("gi_file_in", "input_file", "Text file to convert, should contain one GI per line", eInputFile)?;
        for exclusion in exclusions {
            arg_desc.set_dependency("gi_file_in", eExcludes, exclusion);
        }
        arg_desc.add_optional_key_flags("gi_file_out", "output_file", STR!("File name of converted GI file\n", dflt), eOutputFile, CArgDescriptions::fPreOpen|CArgDescriptions::fBinary)?;
        arg_desc.set_dependency("gi_file_out", eRequires, "gi_file_in");
        for exclusion in exclusions {
            arg_desc.set_dependency("gi_file_out", eExcludes, exclusion);
        }
        arg_desc.set_current_group("Alias file creation options");
        arg_desc.add_optional_key(kArgDb, "dbname", "BLAST database name", eString)?;
        arg_desc.set_dependency(kArgDb, eRequires, kOutput);
        arg_desc.add_default_key(kArgDbType, "molecule_type", "Molecule type stored in BLAST database", eString, "prot")?;
        arg_desc.set_constraint(kArgDbType, CArgAllow_Strings::new(&["nucl", "prot"]))?;
        arg_desc.add_optional_key(kArgDbTitle, "database_title", "Title for BLAST database\nDefault = name of BLAST database provided to -db argument with the -gifile argument appended to it", eString)?;
        arg_desc.set_dependency(kArgDbTitle, eRequires, kOutput);
        arg_desc.add_optional_key(kArgGiList, "input_file", "Text or binary gi file to restrict the BLAST database provided in -db argument\nIf text format is provided, it will be converted to binary", eInputFile)?;
        arg_desc.set_dependency(kArgGiList, eRequires, kOutput);
        arg_desc.add_optional_key(kArgSeqIdList, "input_file", "Text sequence id or accession file to restrict the BLAST database provided in -db argument", eInputFile)?;
        arg_desc.set_dependency(kArgSeqIdList, eRequires, kOutput);
        arg_desc.set_dependency(kArgSeqIdList, eExcludes, kArgGiList);
        arg_desc.add_optional_key(kArgTaxIdListFile, "input_file", "Text taxonomy id file to restrict the BLAST database provided in -db argument", eInputFile)?;
        arg_desc.set_dependency(kArgTaxIdListFile, eRequires, kOutput);
        arg_desc.set_dependency(kArgTaxIdListFile, eExcludes, kArgGiList);
        arg_desc.set_dependency(kArgTaxIdListFile, eExcludes, kArgSeqIdList);
        arg_desc.add_optional_key("oid_masks", "oid_masks", "Create alias db with pre-built oid masks\n0x01 Exclude Model", eInteger)?;
        arg_desc.set_dependency("oid_masks", eRequires, kOutput);
        arg_desc.set_dependency("oid_masks", eExcludes, kArgGiList);
        arg_desc.set_dependency("oid_masks", eExcludes, kArgSeqIdList);
        arg_desc.set_dependency("oid_masks", eExcludes, kArgTaxIdListFile);
        arg_desc.add_optional_key(kOutput, "database_name", "Name of BLAST database alias to be created", eString)?;
        arg_desc.add_optional_key("dblist", "database_names", "A space separated list of BLAST database names to aggregate", eString)?;
        arg_desc.add_optional_key("dblist_file", "file_name", "A file containing a list of BLAST database names to aggregate, one per line", eInputFile)?;
        arg_desc.add_optional_key("vdblist", "vdb_names", "A space separated list of VDB names to aggregate", eString)?;
        arg_desc.add_optional_key("vdblist_file", "file_name", "A file containing a list of vdb names to aggregate, one per line", eInputFile)?;
        for key in ["dblist", "dblist_file", "vdblist", "vdblist_file"] {
            arg_desc.set_dependency(key, eExcludes, kArgDb);
            arg_desc.set_dependency(key, eExcludes, "num_volumes");
            arg_desc.set_dependency(key, eRequires, kOutput);
            arg_desc.set_dependency(key, eRequires, kArgDbType);
            arg_desc.set_dependency(key, eRequires, kArgDbTitle);
        }
        arg_desc.set_dependency("dblist", eExcludes, "dblist_file");
        arg_desc.set_dependency("vdblist", eExcludes, "vdblist_file");
        arg_desc.add_optional_key("num_volumes", "positive_integer", STR!("Number of volumes to aggregate, in which case the basename for the database is extracted from the ", kOutput, " option"), eInteger)?;
        arg_desc.set_dependency("num_volumes", eExcludes, kArgDb);
        arg_desc.set_dependency("num_volumes", eExcludes, kArgGiList);
        arg_desc.set_dependency("num_volumes", eExcludes, kArgSeqIdList);
        arg_desc.set_dependency("num_volumes", eRequires, kOutput);
        arg_desc.set_dependency("num_volumes", eRequires, kArgDbType);
        arg_desc.set_dependency("num_volumes", eRequires, kArgDbTitle);
        arg_desc.set_constraint("num_volumes", CArgAllowValuesGreaterThanOrEqual::new(1))?;
        arg_desc.set_current_group("Seqd ID file conversion options");
        arg_desc.add_optional_key("seqid_file_in", "input_file", "Text file to convert, should contain one seq id per line", eInputFile)?;
        for exclusion in seqid_exclusions {
            arg_desc.set_dependency("seqid_file_in", eExcludes, exclusion);
        }
        arg_desc.add_optional_key("seqid_title", "seqid_title", STR!("Title for seqid list.\n ", dflt_seqid), eString)?;
        arg_desc.set_dependency("seqid_title", eRequires, "seqid_file_in");
        arg_desc.add_optional_key("seqid_file_out", "output_file", STR!("File name of converted seq id file\n", dflt_seqid, " with the .bsl extension"), eString)?;
        arg_desc.add_optional_key("seqid_db", "dbname", "BLAST database for seqidlist", eString)?;
        arg_desc.set_dependency("seqid_db", eRequires, "seqid_file_in");
        arg_desc.add_optional_key("seqid_dbtype", "molecule_type", "Molecule type BLAST database", eString)?;
        arg_desc.set_dependency("seqid_dbtype", eRequires, "seqid_file_in");
        arg_desc.set_dependency("seqid_dbtype", eRequires, "seqid_db");
        arg_desc.set_constraint("seqid_dbtype", CArgAllow_Strings::new(&["nucl", "prot"]))?;
        for exclusion in seqid_exclusions {
            arg_desc.set_dependency("seqid_file_out", eExcludes, exclusion);
        }
        arg_desc.add_optional_key("seqid_file_info", "seqid_file_info", "Display seqidlist file info", eString)?;
        for exclusion in seqid_info_exclusions {
            arg_desc.set_dependency("seqid_file_info", eExcludes, exclusion);
        }

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = 0;

        if let Err(e) = self.x_run(args, &mut status) {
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
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CBlastDBAliasApp::new());
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
