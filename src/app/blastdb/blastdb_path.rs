//! app/blastdb/blastdb_path: prints where a BLAST database is, or the files of its volumes.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use crate::algo::blast::api::version::blast_version_print;
use crate::algo::blast::blastinput::cmdline_flags::{kArgDb, kArgDbType, kArgOutput};
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::EType::*;
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::seq_db_resolve_db_path_no_extension;
use ncbi_toolkit::STR;
use std::sync::Arc;

/// The application class
struct CBlastDBCmdApp;

impl CBlastDBCmdApp {
    fn x_run(&self, args: &CArgs, status: &mut i32) -> Result<(), CException> {
        let out = args.get("out")?.as_output_file(0)?;
        let dbtype = args.get(kArgDbType)?.as_string()?;
        if args.get("getvolumespath")?.has_value() {
            let seq_type = if dbtype == b"nucl" { ESeqType::eNucleotide } else { ESeqType::eProtein };
            let mut paths: Vec<string> = Vec::new();
            CSeqDB::find_volume_paths_of(args.get(kArgDb)?.as_string()?, seq_type, &mut paths, None, true, true)?;
            for (i, path) in paths.iter().enumerate() {
                out.write(STR!(path, ".", [dbtype[0]], "in ", path, ".", [dbtype[0]], "sq"));
                if i < paths.len() - 1 {
                    out.write(" ");
                }
            }
        } else {
            let db_location = unsafe { seq_db_resolve_db_path_no_extension(args.get(kArgDb)?.as_string()?, dbtype[0])? };
            if db_location.is_empty() {
                *status = 1;
            }
            out.write(STR!(db_location, "\n"));
            out.flush();
        }
        Ok(())
    }
}

impl CNcbiApplication for CBlastDBCmdApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), STR!("BLAST database client, version ", blast_version_print()), 78);

        arg_desc.set_current_group("BLAST database options");
        arg_desc.add_default_key(kArgDb, "dbname", "BLAST database name", eString, "nr")?;

        arg_desc.add_default_key(kArgDbType, "molecule_type", "Molecule type stored in BLAST database", eString, "nucl")?;
        arg_desc.set_constraint(kArgDbType, CArgAllow_Strings::new(&["nucl", "prot"]))?;
        arg_desc.add_flag("getvolumespath", "Get .[np]in adn .[np]sq volumes paths", true)?;

        arg_desc.set_current_group("Output configuration options");
        arg_desc.add_default_key(kArgOutput, "output_file", "Output file name", eOutputFile, "-")?;

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = 0;
        if let Err(e) = self.x_run(args, &mut status) {
            if e.is_std() {
                err_post(eDiag_Error, b"Failed to retrieve requested item");
            } else {
                err_post(eDiag_Error, e.get_msg());
            }
            status = 1;
        }
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    let status = app_main(&mut CBlastDBCmdApp);
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
