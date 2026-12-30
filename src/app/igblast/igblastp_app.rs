//! app/igblast/igblastp_app: IGBLASTP command line application
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use super::igblastn_app::ig_blast_formatter_pre_fetch;
use ncbi_toolkit::STR;
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::uniform_search::{CSearchDatabase, EMoleculeType};
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource;
use crate::algo::blast::blastinput::blast_input::{CBlastInput, CBlastInputSourceConfig};
use crate::algo::blast::blastinput::blast_scope_src::SDataLoaderConfig;
use crate::algo::blast::blastinput::igblastp_args::CIgBlastpAppArgs;
use crate::algo::blast::format::blast_format::{CBlastFormat, SClone, SCommonArgs, SSearchArgs};
use crate::algo::blast::igblast::igblast::{CIgBlast, igblast_version_print};
use crate::app::blast::blast_app_util::*;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::{CArgDescriptions, CArgs};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::align_format::align_format_util::CAlignFormatUtil;
use std::rc::Rc;
use std::sync::Arc;

struct CIgBlastpApp {
    /// This application's command line args
    m_CmdLineArgs: Option<CIgBlastpAppArgs>,
    m_UsageReport: CBlastUsageReport,
}

impl CIgBlastpApp {
    /// The try block of `Run`
    fn x_run(&mut self, args: &Arc<CArgs>, organism: &mut string) -> Result<(), CException> {
        let cmd_line_args = self.m_CmdLineArgs.as_mut().expect("Init was called");
        // Allow the fasta reader to complain on invalid sequence input
        set_diag_post_level(eDiag_Warning);

        /*** Get the BLAST options ***/
        let opts_hndl = cmd_line_args.set_options(args)?;
        let input_stream = cmd_line_args.get_input_stream();
        let cmd_line_args = &*cmd_line_args;
        let opt = opts_hndl.set_options();

        /*** Get the query sequence(s) ***/
        let query_opts = cmd_line_args.get_query_options_args();
        let query_opts = query_opts.borrow();
        let mut dlconfig = SDataLoaderConfig::new(query_opts.query_is_protein(), SDataLoaderConfig::eDefault);
        dlconfig.optimize_for_whole_large_sequence_retrieval(true);
        let mut iconfig = CBlastInputSourceConfig::new(&dlconfig);
        iconfig.set_strand(query_opts.get_strand());
        iconfig.set_lowercase_mask(query_opts.use_lowercase_masks());
        iconfig.set_believe_deflines(query_opts.get_parse_deflines());
        iconfig.set_range(query_opts.get_range());
        iconfig.set_query_local_id_mode();
        let fasta = CBlastFastaInputSource::new(input_stream, &iconfig);
        let mut input = CBlastInput::new(Box::new(fasta), cmd_line_args.get_query_batch_size()? as TSeqPos as _);

        /*** Initialize igblast database/subject and options ***/
        let ig_opts = cmd_line_args.get_ig_blast_options();
        let ig_opts = deref(ig_opts.as_ref())?;
        // logging
        *organism = ig_opts.m_Origin.clone();

        /*** Initialize the database/subject ***/
        let db_args = cmd_line_args.get_blast_database_args();
        let db_args = db_args.borrow();
        let db_v = deref(ig_opts.m_Db[0].as_ref())?;
        // only with `-remote`, unlike in the original
        let mut db_is_remote = false;
        let (blastdb, blastdb_full, scope) = if db_args.get_database_name().is_empty() && db_args.get_subjects(None).is_none() {
            (db_v.clone(), db_v.clone(), CScope::new())
        } else {
            db_is_remote = cmd_line_args.execute_remotely();
            let (blastdb, scope) = initialize_subject(&db_args, &opts_hndl, db_is_remote, None)?;
            let sdb = CSearchDatabase::new(&STR!(db_v.get_database_name(), " ", blastdb.get_database_name()), EMoleculeType::eBlastDbIsProtein);
            let blastdb_full = if db_is_remote { blastdb.clone() } else { Rc::new(CLocalDbAdapter::from_database(&sdb)) };
            (blastdb, blastdb_full, scope)
        };

        // TODO: whose priority is higher?
        cmd_line_args.add_ig_sequence_scope(&scope);

        /*** Get the formatting options ***/
        let fmt_args = cmd_line_args.get_formatting_args();
        let fmt_args = fmt_args.borrow();
        let num_alignments = if db_args.get_database_name().is_empty() { 0 } else { fmt_args.get_num_alignments() as i32 };
        let output_choice = fmt_args.get_formatted_output_choice();
        let out_stream = cmd_line_args.get_output_stream();
        let common = SCommonArgs {
            options: opt,
            format_type: output_choice,
            believe_query: query_opts.get_parse_deflines(),
            outfile: &out_stream,
            num_summary: fmt_args.get_num_descriptions() as i32,
            num_alignments,
            scope: &scope,
            show_gi: fmt_args.show_gis(),
            is_html: fmt_args.display_html_output(),
            is_remote_search: false,
            custom_output_format: fmt_args.get_custom_output_format_spec(),
            cmdline: b"",
        };
        let search = SSearchArgs {
            matrix_name: opt.get_matrix_name(),
            qgencode: opt.get_query_genetic_code(),
            dbgencode: opt.get_db_genetic_code(),
            use_sum_statistics: opt.get_sum_statistics_mode(),
            dbfilt_algorithm: blastdb.get_filtering_algorithm()?,
            ig_opts: Some(ig_opts),
            ..Default::default()
        };
        let mut formatter = CBlastFormat::new(common, &blastdb_full, search)?;

        if (output_choice == eFlatQueryAnchoredIdentities || output_choice == eFlatQueryAnchoredNoIdentities) && !blastdb_full.get_database_name().is_empty() {
            let db_info = CAlignFormatUtil::get_blast_db_info(blastdb_full.get_database_name(), ig_opts.m_IsProtein, -1, false)?;
            CAlignFormatUtil::print_db_report(&db_info, 68, &out_stream, true)?;
        }

        /*** Process the input ***/
        while !input.end() {
            let query = Arc::new(input.get_next_seq_batch(&scope)?);
            let mut results = if db_is_remote {
                CIgBlast::new_remote(query.clone(), db_args.get_search_database(), db_args.get_subjects(None), opts_hndl.clone(), ig_opts.clone(), scope.clone())?.run()?
            } else {
                let mut lcl_blast = CIgBlast::new(query.clone(), blastdb.clone(), opts_hndl.clone(), ig_opts.clone(), scope.clone())?;
                lcl_blast.set_number_of_threads(cmd_line_args.get_num_threads());
                lcl_blast.run()?
            };
            ig_blast_formatter_pre_fetch(&results, &scope, output_choice)?;
            for ig_result in &mut results {
                let mut clone_info = SClone::default();
                formatter.print_one_ig_result_set(ig_result, &query, &mut clone_info, false, false, -1)?;
            }
            formatter.reset_scope_history();
        }

        formatter.print_epilog(opt)
    }
}

impl CNcbiApplication for CIgBlastpApp {
    fn get_version(&self) -> string {
        igblast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        if self.m_UsageReport.is_enabled() {
            self.m_UsageReport.add_param(EUsageParams::eVersion, &igblast_version_print());
            self.m_UsageReport.add_param(EUsageParams::eProgram, &string::from("igblastp"));
        }
        // formulate command line arguments
        let args = CIgBlastpAppArgs::new();

        // read the command line
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);
        app.setup_arg_descriptions(args.set_command_line()?)?;
        self.m_CmdLineArgs = Some(args);
        Ok(())
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = BLAST_EXIT_SUCCESS;
        let mut organism = string::new();
        if let Err(e) = self.x_run(args, &mut organism) {
            catch_all(&e, &mut status);
        }
        if self.m_UsageReport.is_enabled() {
            self.m_UsageReport.add_param(EUsageParams::eExitStatus, &status);
            self.m_UsageReport.add_param(EUsageParams::eDBTaxInfo, &organism);
        }
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = CIgBlastpApp { m_CmdLineArgs: None, m_UsageReport: ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CBlastUsageReport::new_of_package(&igblast_version_print())) };
        app_main(&mut app)
    };
    std::process::exit(status);
}
