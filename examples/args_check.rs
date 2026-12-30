//! Reads the arguments of the BLAST program whose name this is called by, and stops where the search would start.
//! `port/check_args.py` compares its help and error messages with those of NCBI's programs.
#![allow(non_snake_case)]
use blast_rs::algo::blast::api::version::blast_version_print;
use blast_rs::algo::blast::blastinput::blast_args::IBlastAppArgs;
use blast_rs::algo::blast::blastinput::*;
use std::sync::Arc;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::{CArgDescriptions, CArgs};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;

struct CCheckApp {
    m_Program: String,
    m_CmdLineArgs: Option<Box<dyn IBlastAppArgs>>,
}

impl CNcbiApplication for CCheckApp {
    fn get_version(&self) -> string {
        blast_version_print().into()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        let args: Box<dyn IBlastAppArgs> = match &self.m_Program[..] {
            "blastp" => Box::new(blastp_args::CBlastpAppArgs::new()?),
            "blastn" => Box::new(blastn_args::CBlastnAppArgs::new()?),
            "blastx" => Box::new(blastx_args::CBlastxAppArgs::new()?),
            "tblastn" => Box::new(tblastn_args::CTblastnAppArgs::new()?),
            "tblastx" => Box::new(tblastx_args::CTblastxAppArgs::new()?),
            "psiblast" => Box::new(psiblast_args::CPsiBlastAppArgs::new()?),
            "deltablast" => Box::new(deltablast_args::CDeltaBlastAppArgs::new()?),
            "rpsblast" => Box::new(rpsblast_args::CRPSBlastAppArgs::new()?),
            "rpstblastn" => Box::new(rpstblastn_args::CRPSTBlastnAppArgs::new()?),
            p => panic!("unknown program {p}"),
        };
        let mask = CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun;
        app.hide_std_args(mask);
        app.setup_arg_descriptions(args.set_command_line()?)?;
        self.m_CmdLineArgs = Some(args);
        Ok(())
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        set_diag_post_level(eDiag_Warning);
        push_diag_post_prefix(self.m_Program.as_bytes());
        let post = |s: &str, e: &CException| log_post(eDiag_Error, &[s.as_bytes(), e.get_msg()].concat());
        let Err(e) = self.m_CmdLineArgs.as_mut().unwrap().set_options(args) else {
            eprintln!("OPTIONS OK");
            return Ok(99);
        };
        match e.class {
            "CInputException" => {
                post("BLAST query/options error: ", &e);
                log_post(eDiag_Error, b"Please refer to the BLAST+ user manual.");
                Ok(1)
            }
            "CArgException" => {
                post("Command line argument error: ", &e);
                Ok(1)
            }
            "CObjReaderParseException" => {
                post("BLAST query error: ", &e);
                Ok(1)
            }
            "CSeqDBException" => {
                post("BLAST Database error: ", &e);
                Ok(2)
            }
            "CBlastException" => {
                post("BLAST engine error: ", &e);
                Ok(3)
            }
            _ => {
                log_post(eDiag_Error, &[b"Error: ", &e.what()[..]].concat());
                Ok(255)
            }
        }
    }
}

fn main() {
    let name = std::env::args().next().unwrap_or_default();
    let program = name.rsplit('/').next().unwrap().to_string();
    std::process::exit(app_main(&mut CCheckApp { m_Program: program, m_CmdLineArgs: None }));
}
