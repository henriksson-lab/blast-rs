//! app/blast/seedtop_app: application to find patterns in protein sequences
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use ncbi_toolkit::STR;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::*;
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::seedtop::CSeedTop;
use crate::algo::blast::api::uniform_search::*;
use crate::algo::blast::api::version::blast_version_print;
use crate::algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource;
use crate::algo::blast::blastinput::blast_input::*;
use crate::algo::blast::blastinput::blast_scope_src::SDataLoaderConfig;
use crate::app::blast::blast_app_util::*;
use ncbi_toolkit::corelib::ncbiapp::CAppSetup;
use ncbi_toolkit::corelib::ncbiapp::CNcbiApplication;
use ncbi_toolkit::corelib::ncbiapp::app_main;
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiargs::{EDependency::*, EType::*};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::create_defline::generate_defline;
use ncbi_toolkit::serial::CInvalidChoiceSelection;
use std::sync::Arc;

#[derive(Default)]
struct SSeedTopPattern {
    name: string,
    pattern: string,
}

/// `string(&line[3], len - 4)` with the exception of a negative length
fn s_text(line: &[u8], len: usize) -> Result<string, CException> {
    match len.checked_sub(4) {
        Some(n) => Ok(line[3..3 + n].to_vec()),
        None => Err(CException::new(file!(), line!(), "std::length_error", 0, b"basic_string".to_vec())),
    }
}

fn s_read_pattern(r#in: &mut CNcbiIstream) -> Result<SSeedTopPattern, CException> {
    let mut retv = SSeedTopPattern::default();
    let (line, len) = r#in.getline_n(128);
    if len < 4 || !line.starts_with(b"ID ") {
        return Ok(retv);
    }
    retv.name = s_text(&line, len)?;
    loop {
        let (mut line, mut len) = r#in.getline_n(100);
        if len < 4 || !line.starts_with(b"PA ") {
            return Ok(retv);
        }
        while line[len - 2] == b' ' {
            len -= 1;
        }
        if line[len - 2] == b'>' {
            line[len - 2] = b'-';
        } else if line[len - 2] == b'.' {
            len -= 1;
        }
        retv.pattern.extend_from_slice(&s_text(&line, len)?);
    }
}

const kPattern: &str = "pattern";
const kDb: &str = "db";
const kSubject: &str = "subject";
const kOutput: &str = "out";

struct CSeedTopApp;

impl CSeedTopApp {
    /// The try block of `Run`
    fn x_run(&self, args: &CArgs) -> Result<(), CException> {
        // Allow the fasta reader to complain on invalid sequence input
        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"seedtop");

        /*** Process the command line arguments ***/
        let f_pattern = args.get(kPattern)?.as_input_file()?;
        let f_output = args.get(kOutput)?.as_output_file(0)?;

        /*** Initialize the scope ***/
        let scope = CScope::new();

        /*** Initialize the subject or database ***/
        let db_adapter;
        if args.is_set(kSubject) {
            let f_subject = args.get(kSubject)?.as_input_file()?;
            let mut dlconfig = SDataLoaderConfig::new(true, SDataLoaderConfig::eDefault);
            dlconfig.optimize_for_whole_large_sequence_retrieval(true);
            let iconfig = CBlastInputSourceConfig::new(&dlconfig);
            let fasta = CBlastFastaInputSource::new(f_subject, &iconfig);
            let mut input = CBlastInput::new(Box::new(fasta), i32::MAX);
            let subjects = Arc::new(input.get_all_seqs(&scope)?);
            let qf = Arc::new(CObjMgr_QueryFactory::from_query_vector(subjects)?);
            let opts_hndl = Arc::new(CBlastOptionsFactory::create(eBlastp, EAPILocality::eLocal)?);
            db_adapter = CLocalDbAdapter::from_subjects(Some(qf), Some(opts_hndl), false)?;
        } else if args.is_set(kDb) {
            let db = CSearchDatabase::new(args.get(kDb)?.as_string()?, EMoleculeType::eBlastDbIsProtein);
            let seqdb = db.get_seq_db()?;
            db_adapter = CLocalDbAdapter::from_database(&db);
            scope.add_data_loader(&register_om_data_loader(seqdb)?, CObjectManager::kPriority_Default)?;
        } else {
            NCBI_THROW!(CInputException, eInvalidInput, "Either a BLAST database or subject sequence(s) must be specified");
        }

        /*** Process the input ***/
        loop {
            let pattern = s_read_pattern(&mut f_pattern.lock())?;
            if pattern.pattern.is_empty() {
                break;
            }

            let seed_top = CSeedTop::new(&pattern.pattern)?;
            let results = seed_top.run(&db_adapter)?;
            let mut old_id: Option<&CSeq_id> = None;

            for it in &results {
                let sid = deref(it.get_id())?;
                let bhl = deref(scope.get_bioseq_handle(sid)?)?;
                if old_id.is_none_or(|old_id| sid.as_fasta_string() != old_id.as_fasta_string()) {
                    f_output.write("\n>");
                    f_output.flush();
                    for id in bhl.get_ids() {
                        let idst = id.as_fasta_string();
                        let n = idst.iter().rposition(|&c| c != b'|').map_or(0, |i| i + 1);
                        f_output.write(STR!(&idst[..n], "|"));
                    }
                    f_output.write(STR!(generate_defline(&bhl, 0)?, "\n\n"));
                    f_output.write(STR!("ID ", pattern.name, "\n"));
                    f_output.write(STR!("PA ", pattern.pattern, "\n"));
                    old_id = Some(sid);
                }
                f_output.write("HI");
                let CSeq_loc::e_Packed_int(ranges) = it else {
                    NCBI_THROW!(CInvalidChoiceSelection, eFail, STR!("CSeq_loc::GetPacked_int(): Invalid choice selection: NCBI-Seqloc::Seq-loc.", it.which().selection_name()))
                };
                for range in ranges.iter() {
                    f_output.write(format!(" ({} {})", range.from.wrapping_add(1), range.to.wrapping_add(1)));
                }
                f_output.write("\n");
                let sv = bhl.get_seq_vector(EVectorCoding::eCoding_Iupac, eNa_strand_unknown)?;
                let mut sq = string::new();
                let tot_range = it.get_total_range()?;
                sv.get_seq_data(tot_range.get_from(), tot_range.get_to().wrapping_add(1), &mut sq)?;
                f_output.write(STR!("SQ ", sq, "\n"));
                f_output.flush();
            }

            db_adapter.reset_blast_seq_src_iteration();
        }
        Ok(())
    }
}

impl CNcbiApplication for CSeedTopApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), STR!("Application to find pattern in BLAST databases or subject sequences, version ", blast_version_print()), 78);

        arg_desc.add_default_key(kPattern, "input_file", "File containing the patterns to be searched", eInputFile, "-")?;
        arg_desc.add_optional_key(kDb, "database_name", "Name of BLAST database to be searched", eString)?;
        arg_desc.add_optional_key(kSubject, "input_file", "File containing the subject sequences in FASTA format", eInputFile)?;
        arg_desc.add_default_key(kOutput, "output_file", "Output file to include results of the search", eOutputFile, "-")?;

        arg_desc.set_dependency(kDb, eExcludes, kSubject);

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = BLAST_EXIT_SUCCESS;
        if let Err(e) = self.x_run(args) {
            catch_all(&e, &mut status);
        }
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    std::process::exit(app_main(&mut CSeedTopApp));
}
