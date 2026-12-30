//! app/blastdb/blastdb_convert: converts a BLAST database from version 4 to version 5.
//!
//! With `-update_timestamp` the length of the new date isn't written, only that of the old one, and a note about it goes to
//! stderr; both are so in the original.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::blast_exception::CBlastException;
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::blast_input::CInputException;
use crate::algo::blast::blastinput::cmdline_flags::{kArgDbType, kArgOutput};
use crate::app::blast::blast_app_util::catch_all;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::EType::*;
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::*;
use ncbi_toolkit::corelib::ncbistr::{NStr, find_str};
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiOfstream, CNcbiOstream, ncbi_getline_eol};
use ncbi_toolkit::corelib::ncbitime::{CStopWatch, CTime, EStart};
use ncbi_toolkit::corelib::{NPOS, string};
use ncbi_toolkit::objtools::blast::seqdb_reader::r#impl::seqdb_lmdb::{ELMDBFileType, build_lmdb_file_name, get_file_name_from_existing_lmdb_file};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType, delete_blast_db, parse_molecule_type_string};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::objtools::blast::seqdb_writer::build_db::CBuildDatabase;
use ncbi_toolkit::objtools::blast::seqdb_writer::writedb_files::CWriteDB_File;
use ncbi_toolkit::objtools::blast::seqdb_writer::writedb_lmdb::{CWriteDB_LMDB, CWriteDB_TaxID};
use ncbi_toolkit::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::sync::Arc;

/// `blast::CInvalidDataException`
struct CInvalidDataException;
impl CInvalidDataException {
    const eInvalidInput: i32 = 0;
}

const kInput: &str = "in";
const kMapSize: &str = "map_size";
const kDbList: &str = "DBLIST";
const kOidList: &str = "OIDLIST";

const kBufSize: usize = 4096;

/// The application class
struct CBlastdbConvertApp {
    m_LogFile: Option<CNcbiOstream>,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

impl Drop for CBlastdbConvertApp {
    fn drop(&mut self) {
        let t = self.m_StopWatch.elapsed();
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &t);
    }
}

/// `while (NcbiGetlineEOL(in, line))`
fn s_next_line(input: &mut CNcbiIstream, line: &mut string) -> Result<bool, CException> {
    ncbi_getline_eol(input, line);
    input.check_failure()?;
    Ok(!input.fail())
}

/// Throws an exception if the alias file has a list of OIDs.
fn s_look_for_oidlist_in_alias_file(fname: &string) -> Result<(), CException> {
    let mut input = CNcbiIstream::ifstream(fname);
    let mut line = string::new();
    while s_next_line(&mut input, &mut line)? {
        if find_str(&line, kOidList.as_bytes(), 0) != NPOS {
            NCBI_THROW!(CBlastException, eNotSupported, "databases with OID lists aren't supported");
        }
    }
    Ok(())
}

fn s_update_volumes_in_alias_file(orig_alias_file: &string, alias_file_name: &string, new_vol_names: &[string]) -> Result<(), CException> {
    let mut input = CNcbiIstream::ifstream(orig_alias_file);
    let mut out = CNcbiOfstream::new(alias_file_name);
    let mut line = string::new();
    while s_next_line(&mut input, &mut line)? {
        if find_str(&line, kDbList.as_bytes(), 0) == NPOS {
            out.write(&STR!(line, "\n"));
        } else {
            out.write(&STR!(kDbList, " "));
            for name in new_vol_names {
                out.write(&STR!(name, " "));
            }
            out.write(b"\n");
        }
    }
    Ok(())
}

/// `CWriteDB_FileAutoFlush` is a `CWriteDB_File` with an empty `x_Flush`; so this only closes the file.
fn s_close(out: &mut CWriteDB_File) {
    out.x_close_file();
}

/// Copies an index file, with the header of version 5.
fn s_convert_v4_to_v5(input_idx_fname: &string, output_idx_basename: &string, lmdb_base: &string, is_prot: bool, vol_num: i32, copy_flags: TCopyFlags) -> Result<(), CException> {
    let file_size = CFile::new(input_idx_fname).get_length() as u32;
    let mut memfile = CMemoryFile::new(input_idx_fname)?;
    let data = memfile.map(0, 0)?;
    if data.is_null() {
        return Err(CException::new(file!(), line!(), "runtime_error", 0, STR!("Failed to memory map ", input_idx_fname)));
    }
    memfile.mem_map_advise_sequential();
    let data = unsafe { std::slice::from_raw_parts(data, file_size as usize) };

    let lmdb_fname = build_lmdb_file_name(lmdb_base, is_prot, false, 0)?;
    let idx_ext = if is_prot { "pin" } else { "nin" };
    let mut out = CWriteDB_File::new(output_idx_basename, idx_ext.as_bytes(), -1, 0, true);
    let mut read_offset = 0;
    let get_std_ord = |read_offset: &mut usize| {
        let r = i32::from_be_bytes(data[*read_offset..*read_offset + 4].try_into().unwrap());
        *read_offset += 4;
        r
    };

    // Read the database version
    let dbver = get_std_ord(&mut read_offset);
    debug_assert!(dbver == 4);
    out.write_int4(eBDB_Version5 as i32);

    // Read the molecule type
    let mol_type = get_std_ord(&mut read_offset);
    out.write_int4(mol_type);

    // Write the volume number
    out.write_int4(vol_num);

    // Read the title length and title
    let title_len = get_std_ord(&mut read_offset);
    let title = &data[read_offset..read_offset + title_len as u32 as usize];
    read_offset += title_len as u32 as usize;
    out.write_int4(title_len);
    out.write(title);

    // Write the LMDB file name
    out.write_int4(lmdb_fname.len() as i32);
    out.write(&lmdb_fname);

    // Read the date length and date
    let date_len = get_std_ord(&mut read_offset);
    let date = &data[read_offset..read_offset + date_len as u32 as usize];
    read_offset += date_len as u32 as usize;
    if copy_flags & fCF_PreserveTime != 0 {
        out.write_int4(date_len);
        out.write(date);
    } else {
        let now = CTime::current();
        let date = now.as_string(CSeqDB::kBlastDbDateFormat)?;
        CNcbiOstream::cerr().write("FXIME: NEED TO WRITE UPDATED DATE\n");
        out.write_int4(date_len);
        out.write(&date);
    }

    // Now write the rest of the data
    while data.len() - read_offset > kBufSize {
        out.write(&data[read_offset..read_offset + kBufSize]);
        read_offset += kBufSize;
    }
    // Write the last chunk of data
    out.write(&data[read_offset..]);
    memfile.unmap();
    s_close(&mut out);
    Ok(())
}

fn s_get_profile_dbs_ext(extns: &mut Vec<string>) {
    for ext in ["rps", "loo", "aux", "freq", "blocks", "wcounts", "obsr"] {
        extns.push(ext.into());
    }
}

fn s_check_duplicate_vols(vols: &[string], vol_name: &string) -> Result<(), CException> {
    if vols.contains(vol_name) {
        NCBI_THROW!(CInvalidDataException, eInvalidInput, "Duplicate db volumes");
    }
    Ok(())
}

impl CBlastdbConvertApp {
    fn new() -> Result<Self, CException> {
        let mut app = CBlastdbConvertApp { m_LogFile: None, m_UsageReport: CBlastUsageReport::new()?, m_StopWatch: CStopWatch::new(EStart::eStart) };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
            app.m_UsageReport.add_param(EUsageParams::eProgram, "blastdb_convert");
        }
        Ok(app)
    }

    fn x_set_log_file(&mut self, args: &CArgs) -> Result<(), CException> {
        let logfile = args.get("logfile")?;
        self.m_LogFile = Some(if logfile.has_value() { logfile.as_output_file(0)? } else { CNcbiOstream::cout().clone() });
        Ok(())
    }

    /// The `try` block of `Run`
    fn x_run(&mut self, args: &CArgs, seqtype: ESeqType, output_abs_path: &string, cleanup: &mut bool) -> Result<(), CException> {
        let input_db = args.get(kInput)?.as_string()?;
        let output = args.get(kArgOutput)?.as_string()?;
        let memory_map_size = args.get(kMapSize)?.as_int8()?;
        let is_prot = seqtype == ESeqType::eProtein;
        let new_index = args.get("new_index")?.has_value();

        if output == input_db {
            NCBI_THROW!(
                CInvalidDataException,
                eInvalidInput,
                "Cannot create a BLAST database from an existing one without changing the output name, please provide a (different) database name "
            );
        }

        CBuildDatabase::create_directories(output)?;
        self.x_set_log_file(args)?;

        {
            let source_blastdb = CSeqDB::new(input_db, seqtype, None, None)?;
            if source_blastdb.get_blast_db_version() != eBDB_Version4 {
                NCBI_THROW!(CBlastException, eNotSupported, "Only BLASTDBv4 can be used as input");
            }
        }

        let (mut paths, mut alias_files): (Vec<string>, Vec<string>) = (Vec::new(), Vec::new());
        let mut use_index_in_filename = true;
        let expand_links = std::env::var_os("NONDFLT").is_some();
        CSeqDB::find_volume_paths_of(input_db, seqtype, &mut paths, Some(&mut alias_files), true, expand_links)?;

        if alias_files.len() > 1 {
            NCBI_THROW!(CBlastException, eNotSupported, "database with multiple alias files is not supported");
        }

        if alias_files.len() == 1 {
            s_look_for_oidlist_in_alias_file(&alias_files[0])?;
        }

        if delete_blast_db(output_abs_path, seqtype) {
            CNcbiOstream::cerr().write(STR!(output_abs_path, "\n"));
            let log = self.m_LogFile.as_ref().unwrap();
            log.write("Deleted existing BLAST database with identical name.\n");
            log.flush();
        }

        if alias_files.is_empty() {
            use_index_in_filename = false;
        }

        let mut extns = Vec::new();
        seq_db_get_file_extensions(is_prot, &mut extns, eBDB_Version4);
        if is_prot {
            s_get_profile_dbs_ext(&mut extns);
        }

        let mut copy_flags = fCF_Overwrite | fCF_FollowLinks | fCF_PreserveAll;
        if args.get("update_timestamp")?.has_value() {
            copy_flags &= !fCF_PreserveTime;
        }

        let mut oid_total = 0;
        let mut vol_names: Vec<string> = Vec::new();
        let mut vol_num_oids = Vec::new();
        let output_entry = CDirEntry::entry_path(output);
        let output_dir = CDirEntry::get_dir(&output_entry);
        let output_name = CDirEntry::get_name(&output_entry);
        let lmdb_fname_w_path = build_lmdb_file_name(output, is_prot, false, 0)?;
        let mut lmdbdb = CWriteDB_LMDB::new(&lmdb_fname_w_path, memory_map_size as u64, 500000)?;
        let mut taxdb = CWriteDB_TaxID::new(&get_file_name_from_existing_lmdb_file(&lmdb_fname_w_path, ELMDBFileType::eTaxId2Offsets)?, memory_map_size as u64, 500000)?;

        *cleanup = true;

        for (p, vol_path) in paths.iter().enumerate() {
            let vol_num = p.to_string();
            let mut output_vol = output_name.clone();

            if new_index && use_index_in_filename {
                let mut zero_padding = string::new();
                let path_size_str = paths.len().to_string();
                let l = path_size_str.len().max(2);
                for _ in vol_num.len()..l {
                    zero_padding.push(b'0');
                }
                output_vol.extend(STR!(".", zero_padding, vol_num));
            } else if use_index_in_filename {
                let mut parts: Vec<string> = Vec::new();
                NStr::split(vol_path, b".", &mut parts, 0)?;
                if parts.len() < 2 {
                    NCBI_THROW!(CInputException, eInvalidInput, "v4 db has no vol index in filename");
                }
                let last = parts.last().unwrap();
                match NStr::string_to_int(last, 0, 10) {
                    Err(e) if e.is_a("CStringException") => {
                        NCBI_THROW!(CInputException, eInvalidInput, "v4 db has no vol index in filename");
                    }
                    r => r?,
                };
                output_vol.extend(STR!(".", last));
            }

            let vol = CSeqDB::new(vol_path, seqtype, None, None)?;
            let num_oids = vol.get_num_oids();
            for oid in 0..num_oids {
                let ids = vol.get_seq_ids(oid)?;
                lmdbdb.insert_entries(&ids, oid_total + oid);

                let mut tax_ids = BTreeSet::new();
                vol.get_all_tax_ids(oid, &mut tax_ids)?;
                taxdb.insert_entries(&tax_ids, oid_total + oid);
            }
            s_check_duplicate_vols(&vol_names, &output_vol)?;
            vol_names.push(output_vol.clone());
            vol_num_oids.push(num_oids);
            oid_total += num_oids;

            for ext in &extns {
                // The string ISAM files aren't in version 5.
                if [&b"psi"[..], b"psd", b"nsi", b"nsd"].contains(&&ext[..]) {
                    continue;
                }
                let input_file = STR!(vol_path, ".", ext);
                if !CDirEntry::exists(&input_file) {
                    continue;
                }
                let output_file = STR!(output_dir, output_vol, ".", ext);
                if ext == b"pin" || ext == b"nin" {
                    s_convert_v4_to_v5(&input_file, &STR!(output_dir, output_vol), &output_name, is_prot, p as i32, copy_flags)?;
                } else if !CDirEntry::copy(&input_file, &output_file, copy_flags)? {
                    return Err(CException::new(file!(), line!(), "runtime_error", 0, STR!("Failed to cp ", input_file, " to ", output_file)));
                }
            }
        }
        lmdbdb.insert_volumes_info(&vol_names, &vol_num_oids)?;
        drop(taxdb);
        drop(lmdbdb);
        if alias_files.len() == 1 {
            let output_file = STR!(output, ".", if is_prot { "p" } else { "n" }, "al");
            s_update_volumes_in_alias_file(&alias_files[0], &output_file, &vol_names)?;
        }
        Ok(())
    }
}

impl CNcbiApplication for CBlastdbConvertApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), STR!("Converts a BLAST databases from version 4 to version 5, version ", blast_version_print()), 78);

        arg_desc.set_current_group("Input options");
        arg_desc.add_key(kInput, "database_name", "Input database name", eInputFile, 0)?;
        arg_desc.add_default_key(kArgDbType, "molecule_type", "Molecule type of the BLAST database to read", eString, "prot")?;
        arg_desc.set_constraint(kArgDbType, CArgAllow_Strings::new(&["nucl", "prot"]))?;

        arg_desc.set_current_group("Configuration options");
        arg_desc.add_flag("update_timestamp", "Update the date of last update in the output database", true)?;
        arg_desc.add_flag("new_index", "Generate vol index for filename", true)?;
        arg_desc.add_default_key(kMapSize, "memory_map_size_limit", "Max mempry map size of output file", eInt8, "1000000000000")?;

        arg_desc.set_current_group("Output options");
        arg_desc.add_key(kArgOutput, "database_name", "Name of BLAST database to be created", eString, 0)?;
        arg_desc.add_optional_key_flags("logfile", "File_Name", "File to which the program log should be redirected", eOutputFile, CArgDescriptions::fAppend)?;

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let output = args.get(kArgOutput)?.as_string()?;
        let seqtype = parse_molecule_type_string(args.get(kArgDbType)?.as_string()?);
        args.get(kMapSize)?.as_int8()?;
        let output_abs_path = CDirEntry::create_absolute_path(output)?;
        self.x_set_log_file(args)?;

        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"blastdb_convert");

        let mut status = 0;
        let mut cleanup = false;
        if let Err(e) = self.x_run(args, seqtype, &output_abs_path, &mut cleanup) {
            catch_all(&e, &mut status);
        }
        if status != 0 && cleanup {
            delete_blast_db(&output_abs_path, seqtype);
        }
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CBlastdbConvertApp::new());
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
