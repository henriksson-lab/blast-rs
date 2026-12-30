//! app/magicblast/magicblast_app: Magic-BLAST command line application, of NCBI Magic-BLAST 1.7.2.
//!
//! Its libraries are those of BLAST+ 2.17.0, which have the same algorithm. Reads from SRA (`-sra`) need the feature
//! `vdb`; without it they give an error.
use super::magicblast_thread::{CMagicBlastThread, SFormattingOptions, SInput, SThreadArgs};
use super::magicblast_util::{print_sam_header, print_tabular_header};
use ncbi_toolkit::{NCBI_THROW, STR};
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::magicblast_options::CMagicBlastOptionsHandle;
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::blastinput::blast_asn1_input::CASN1InputSourceOMF;
use crate::algo::blast::blastinput::blast_fasta_input::{CShortReadFastaInputSource, EInputFormat};
use crate::algo::blast::blastinput::blast_input::{CBlastInputOMF, CBlastInputSourceOMF, CInputException};
use crate::algo::blast::blastinput::magicblast_args::CMagicBlastAppArgs;
use crate::algo::blast::core::blast_seqsrc::{blast_seq_src_get_num_seqs, blast_seq_src_get_tot_len};
use crate::app::blast::blast_app_util::{BLAST_EXIT_SUCCESS, catch_all, get_cmdline_args, is_istream_empty};
use ncbi_toolkit::corelib::ncbi_param::get_env;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main, get_arguments};
use ncbi_toolkit::corelib::ncbiargs::{CArgDescriptions, CArgException, CArgs};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CDirEntry;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objtools::align_format::align_format_util::CAlignFormatUtil;
use std::rc::Rc;
use std::sync::{Arc, Mutex};
use std::time::Instant;

const kVersion: &str = "1.7.2";

struct CMagicBlastApp {
    /// This application's command line args
    m_CmdLineArgs: Option<CMagicBlastAppArgs>,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: Instant,
}

fn s_query_opts_in_fmt_to_fasta_in_fmt(infmt: EMapperInputFormat) -> Result<EInputFormat, CException> {
    Ok(match infmt {
        EMapperInputFormat::eFasta => EInputFormat::eFasta,
        EMapperInputFormat::eFastc => EInputFormat::eFastc,
        EMapperInputFormat::eFastq => EInputFormat::eFastq,
        _ => NCBI_THROW!(CException, eInvalid, "Invalid input format, should be Fasta, Fastc, or Fastq"),
    })
}

/// Create input source object for reading query sequences
fn s_create_input_source(query_opts: &CMapperQueryOptionsArgs, cmd_line_args: &mut CMagicBlastAppArgs) -> Result<Box<dyn CBlastInputSourceOMF>, CException> {
    let infmt = query_opts.get_input_format();
    Ok(match infmt {
        EMapperInputFormat::eFasta | EMapperInputFormat::eFastc | EMapperInputFormat::eFastq => {
            let format = s_query_opts_in_fmt_to_fasta_in_fmt(infmt)?;
            match query_opts.get_mate_input_stream() {
                Some(mates) => Box::new(CShortReadFastaInputSource::from_two_files(cmd_line_args.get_input_stream(), mates, format)?),
                None => Box::new(CShortReadFastaInputSource::new(cmd_line_args.get_input_stream(), format, query_opts.is_paired())?),
            }
        }
        EMapperInputFormat::eASN1text | EMapperInputFormat::eASN1bin => {
            let is_bin = infmt == EMapperInputFormat::eASN1bin;
            match query_opts.get_mate_input_stream() {
                Some(mates) => Box::new(CASN1InputSourceOMF::from_two_files(cmd_line_args.get_input_stream(), mates, is_bin)),
                None => Box::new(CASN1InputSourceOMF::new(cmd_line_args.get_input_stream(), is_bin, query_opts.is_paired())),
            }
        }
        #[cfg(not(feature = "vdb"))]
        EMapperInputFormat::eSra => NCBI_THROW!(CInputException, eInvalidInput, "Reads from SRA need the feature \"vdb\" of this program"),
        #[cfg(feature = "vdb")]
        EMapperInputFormat::eSra => {
            use crate::algo::blast::blast_sra_input::CSraInputSource;
use ncbi_toolkit::sra::readers::sra::sraread::CSraException;
            let accessions = query_opts.get_sra_accessions();
            match CSraInputSource::new(accessions, query_opts.is_paired(), query_opts.is_sra_cache_enabled()) {
                Ok(source) => Box::new(source),
                Err(e) if e.is("CSraException", CSraException::eNotFoundDb) => {
                    NCBI_THROW!(CInputException, eEmptyUserInput, STR!("The provided SRA accession '", accessions[0], "' does not exist\0")) // `ends` in the original
                }
                Err(e) => return Err(e),
            }
        }
    })
}

/// Gives the subjects or database, their length and number
fn s_initialize_subject(db_args: &CBlastDatabaseArgs, opts_hndl: &Arc<CBlastOptionsHandle>) -> Result<(Rc<CLocalDbAdapter>, u64, i32), CException> {
    let search_db = db_args.get_search_database();

    // The scope is not used after this.
    if let Some(subjects) = db_args.get_subjects(None) {
        debug_assert!(search_db.is_none());
        let db_adapter = CLocalDbAdapter::from_subjects(Some(subjects), Some(opts_hndl.clone()), true)?;

        let seq_src = db_adapter.make_seq_src()?;
        debug_assert!(!seq_src.is_null());
        let (subject_length, num_sequences) = unsafe { (blast_seq_src_get_tot_len(seq_src) as u64, blast_seq_src_get_num_seqs(seq_src)) };
        Ok((Rc::new(db_adapter), subject_length, num_sequences))
    } else {
        let search_db = deref(search_db)?;
        let subject_length = search_db.get_seq_db()?.get_total_length();
        let num_sequences = search_db.get_seq_db()?.get_num_seqs();
        Ok((Rc::new(CLocalDbAdapter::from_database(&search_db)), subject_length, num_sequences))
    }
}

impl CMagicBlastApp {
    fn new() -> Result<Self, CException> {
        let mut app = CMagicBlastApp { m_CmdLineArgs: None, m_UsageReport: CBlastUsageReport::new_of_package(kVersion.as_bytes())?, m_StopWatch: Instant::now() };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, kVersion);
        }
        Ok(app)
    }

    /// The try block of `Run`
    fn x_run(&mut self, args: &CArgs) -> Result<(), CException> {
        const kSamLargeNumSubjects: i32 = i32::MAX;
        let cmd_line_args = self.m_CmdLineArgs.as_mut().expect("Init was called");

        // Allow the fasta reader to complain on invalid sequence input
        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"magicblast");

        // Prefer accessions to gis when generating reports. There are no other threads yet.
        unsafe { std::env::set_var("SEQ_ID_PREFER_ACCESSION_OVER_GI", "1") };

        /*** Get the BLAST options ***/
        let opts_hndl = cmd_line_args.set_options(args)?;
        let opt = opts_hndl.get_options();

        /*** Initialize the database/subject ***/
        let db_args = cmd_line_args.get_blast_database_args();
        let db_args = db_args.borrow();
        let (db_adapter, db_size, num_db_sequences) = s_initialize_subject(&db_args, &opts_hndl)?;

        /*** Get the query sequence(s) ***/
        let query_opts = cmd_line_args.get_mapper_query_options_args();
        let query_opts = query_opts.borrow();

        let is_sra = query_opts.get_input_format() == EMapperInputFormat::eSra;
        self.m_UsageReport.add_param(EUsageParams::eSRA, &is_sra);

        if !is_sra && is_istream_empty(&mut cmd_line_args.get_input_stream()) {
            NCBI_THROW!(CArgException, eNoValue, "Query is Empty!");
        }

        /*** Get the formatting options ***/
        let fmt_args = cmd_line_args.get_mapper_formatting_args();
        let fmt_args = fmt_args.borrow();

        // FIXME: only_specific, fr, and rf variables are set and checked here and in threads to avoid multiple confusing
        // error messages. Proper error reporting for problems in threads should be implemented.
        let fmt = SFormattingOptions::new(&fmt_args);
        fmt.check()?;

        let cmdline = get_cmdline_args(get_arguments());
        let out = cmd_line_args.get_output_stream();
        if fmt.output_format == eSAM {
            if num_db_sequences < kSamLargeNumSubjects {
                print_sam_header(&out, &db_adapter, &cmdline)?;
            }
        } else if fmt.output_format == eTabular {
            print_tabular_header(&out, &kVersion.into(), &cmdline, !fmt.user_tag.is_empty());
        }

        // print another SAM or tabular header if reporting unaligned reads in another file
        let out_unaligned = cmd_line_args.get_unaligned_output_stream();
        if let Some(out_unaligned) = &out_unaligned {
            if fmt.unaligned_output_format == eSAM {
                print_sam_header(out_unaligned, &db_adapter, &cmdline)?;
            } else if fmt.unaligned_output_format == eTabular {
                print_tabular_header(out_unaligned, &kVersion.into(), &cmdline, !fmt.user_tag.is_empty());
            }
        }

        let mut batch_size = cmd_line_args.get_query_batch_size()?;
        let mut batch_num = 500000;
        let num_threads = cmd_line_args.get_num_threads();

        let num_seqs_str = get_env(b"BATCH_NUM_SEQS");
        if !num_seqs_str.is_empty() {
            batch_num = NStr::string_to_int(&num_seqs_str, 0, 10)?;
        }

        // when not counting words in the database, processing smaller batches is faster
        if !opt.get_lookup_db_filter() {
            batch_size = (batch_size / num_threads as i32).max(5000000);
        }

        let fasta = s_create_input_source(&query_opts, cmd_line_args)?;
        let mut input = CBlastInputOMF::new(fasta, batch_size as TSeqPos);
        input.set_max_batch_num_seqs(batch_num as TSeqPos);
        let input = SInput(Mutex::new(input));

        let thread_args = SThreadArgs {
            is_paired: query_opts.is_paired(),
            db_name: db_args.get_database_name(),
            search_db: db_args.get_search_database(),
            subjects: db_args.get_subjects(None),
            fmt,
            has_unaligned_stream: out_unaligned.is_some(),
            out: Mutex::new((out, out_unaligned)),
        };
        std::thread::scope(|scope| {
            for _ in 0..num_threads {
                let magic_opts = CMagicBlastOptionsHandle::from_options(opt.clone_options());
                let thread = CMagicBlastThread::new(&input, magic_opts, &thread_args);
                scope.spawn(move || thread.wrapper());
            }
        });

        let input = input.0.into_inner().unwrap_or_else(|e| e.into_inner());
        self.m_UsageReport.add_param(EUsageParams::eTotalQueryLength, &input.get_total_length_processed());
        self.m_UsageReport.add_param(EUsageParams::eNumQueries, &input.get_num_seqs_processed());
        s_log_blast_search_info(&mut self.m_UsageReport, &fmt_args, &db_adapter, db_size as i64, num_db_sequences as i64)
    }
}

/// `x_LogBlastSearchInfo`
fn s_log_blast_search_info(report: &mut CBlastUsageReport, fmt_args: &CMapperFormattingArgs, db_adapter: &CLocalDbAdapter, db_size: i64, num_db_sequences: i64) -> Result<(), CException> {
    use EUsageParams::*;
    if !report.is_enabled() {
        return Ok(());
    }
    report.add_param(eProgram, "magicblast");
    report.add_param(eOutputFmt, &fmt_args.get_formatted_output_choice());

    if !db_adapter.is_blast_db() {
        report.add_param(eNumSubjects, &num_db_sequences);
        report.add_param(eSubjectsLength, &db_size);
        return Ok(());
    }

    report.add_param(eDBNumSeqs, &num_db_sequences);
    report.add_param(eDBLength, &db_size);
    if let Some(db) = db_adapter.get_search_database() {
        let db_name = db.get_database_name();
        let (dir, _, _) = CDirEntry::split_path(db_name);
        report.add_param(eDBName, &db_name[dir.len()..].to_vec());
        let lists = [
            (db.get_gi_list(), [eGIList, eSeqIdList, eTaxIdList, eIPGList]),
            (db.get_negative_gi_list(), [eNegGIList, eNegSeqIdList, eNegTaxIdList, eNegIPGList]),
        ];
        for (list, params) in lists {
            let Some(l) = list else { continue };
            let counts = [l.get_num_gis(), l.get_num_sis(), l.get_num_tax_ids(), l.get_num_pigs()];
            for (param, count) in params.into_iter().zip(counts) {
                if count != 0 {
                    report.add_param(param, &true);
                }
            }
        }
        // report database date
        let dbinfo = CAlignFormatUtil::get_blast_db_info(db_name, false, -1, false)?;
        report.add_param(eDBDate, &dbinfo[0].date);
    }
    Ok(())
}

impl Drop for CMagicBlastApp {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed().as_secs_f64());
    }
}

impl CNcbiApplication for CMagicBlastApp {
    fn get_version(&self) -> string {
        kVersion.into()
    }

    fn get_package(&self) -> string {
        STR!("magicblast ", kVersion)
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        // formulate command line arguments
        let args = CMagicBlastAppArgs::new();

        // read the command line
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);
        app.setup_arg_descriptions(args.set_command_line()?)?;
        self.m_CmdLineArgs = Some(args);
        Ok(())
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = BLAST_EXIT_SUCCESS;
        if let Err(e) = self.x_run(args) {
            catch_all(&e, &mut status);
        }
        // Compressed files end when the arguments are dropped, which must be before standard output is flushed.
        let cmd_line_args = self.m_CmdLineArgs.take().expect("Init was called");
        self.m_UsageReport.add_param(EUsageParams::eNumThreads, &(cmd_line_args.get_num_threads() as i32));
        self.m_UsageReport.add_param(EUsageParams::eExitStatus, &status);
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CMagicBlastApp::new());
        app_main(&mut app)
    };
    std::process::exit(status);
}
