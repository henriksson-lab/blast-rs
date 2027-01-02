//! app/magicblast/magicblast_thread: a thread that takes batches of reads, maps them and writes the reports.
use super::magicblast_util::{E_StrandSpecificity, SReportStreams, print_asn1, print_sam, print_tabular};
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::api::blast_options_handle::options_base;
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::magicblast::CMagicBlast;
use crate::algo::blast::api::magicblast_options::CMagicBlastOptionsHandle;
use crate::algo::blast::api::objmgrfree_query_data::CObjMgrFree_QueryFactory;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::uniform_search::{CSearchDatabase, EMoleculeType};
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::blastinput::blast_input::CBlastInputOMF;
use ncbi_toolkit::corelib::ncbiargs::CArgException;
use ncbi_toolkit::corelib::ncbidiag::ncbi_report_exception_x;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::ncbithr::CThread;
use ncbi_toolkit::corelib::string;
use std::rc::Rc;
use std::sync::{Arc, Mutex, PoisonError};

/// `NCBI_USE_ERRCODE_X` of `corelib/ncbithr`
const Corelib_Threads: i32 = 117;

/// The input of all threads, with `input_mutex`
pub struct SInput(pub Mutex<CBlastInputOMF>);

// The streams are only used with the mutex
unsafe impl Send for SInput {}
unsafe impl Sync for SInput {}

/// What the threads need of the arguments, and the output with `output_mutex`
pub struct SThreadArgs {
    /// `m_QueryOptions->IsPaired()`
    pub is_paired: bool,
    /// `m_DatabaseArgs->GetDatabaseName()`
    pub db_name: string,
    /// `m_DatabaseArgs->GetSearchDatabase()`
    pub search_db: Option<Arc<CSearchDatabase>>,
    /// `m_DatabaseArgs->GetSubjects()`. The scope with their sequences, which the original adds to a new one here, isn't used.
    pub subjects: Option<Arc<dyn IQueryFactory>>,
    pub fmt: SFormattingOptions,
    /// The output stream, and the one for unaligned reads
    pub out: Mutex<(CNcbiOstream, Option<CNcbiOstream>)>,
    pub has_unaligned_stream: bool,
}

/// The values of `CMapperFormattingArgs`, which itself can't be shared by threads
pub struct SFormattingOptions {
    pub output_format: EOutputFormat,
    pub unaligned_output_format: EOutputFormat,
    pub trim_read_ids: bool,
    pub print_unaligned: bool,
    pub no_discordant: bool,
    pub print_md_tag: bool,
    pub only_specific: bool,
    pub fr: bool,
    pub rf: bool,
    pub user_tag: string,
}

impl SFormattingOptions {
    pub fn new(a: &CMapperFormattingArgs) -> Self {
        SFormattingOptions {
            output_format: a.get_formatted_output_choice(),
            unaligned_output_format: a.get_unaligned_output_format(),
            trim_read_ids: a.trim_read_ids(),
            print_unaligned: a.print_unaligned(),
            no_discordant: a.no_discordant(),
            print_md_tag: a.print_md_tag(),
            only_specific: a.select_only_strand_specific(),
            fr: a.select_fwd_rev(),
            rf: a.select_rev_fwd(),
            user_tag: a.get_user_tag().clone(),
        }
    }

    /// Checks the flags for strand specific reads. The program does it, and each thread again.
    pub fn check(&self) -> Result<(), CException> {
        // Is either strand-specificity flag set? (mutually exclusive)
        // One or both MUST be false. (enforced by command-line processing)
        debug_assert!(!self.fr || !self.rf);
        let is_specific = self.fr || self.rf;
        // "-fr" and "-rf" flags can only be used without "-only_strand_specific" for SAM output.  Return an error if this
        // condition is not met.
        if self.output_format != eSAM && !self.only_specific && is_specific {
            NCBI_THROW!(CArgException, eNoValue, "-fr or -rf can only be used with SAM format. Use -oufmt sam option.");
        }
        // "-only_strand_specific" without "-fr" or "-rf" (or in the future, "-f" or "-r") is not meaningful.
        // FIXME: should this be a warning?
        if self.only_specific && !is_specific {
            NCBI_THROW!(CArgException, eNoValue, "-only_strand_specific without either -fr or -rf is not valid.");
        }
        Ok(())
    }
}

pub struct CMagicBlastThread<'a> {
    m_Input: &'a SInput,
    m_Options: Arc<CMagicBlastOptionsHandle>,
    m_Args: &'a SThreadArgs,
}

impl<'a> CMagicBlastThread<'a> {
    pub fn new(input: &'a SInput, options: CMagicBlastOptionsHandle, args: &'a SThreadArgs) -> Self {
        CMagicBlastThread { m_Input: input, m_Options: Arc::new(options), m_Args: args }
    }

    /// `CThread::Wrapper`: an exception ends the thread, and the program only reports it.
    pub fn wrapper(self) {
        CThread::x_initialize_thread_id();
        if let Err(e) = self.main() {
            ncbi_report_exception_x(Corelib_Threads, 2, "CThread::Wrapper: CThread::Main() failed", &e);
        }
    }

    fn x_make_db_adapter(&self) -> Result<CLocalDbAdapter, CException> {
        if !self.m_Args.db_name.is_empty() {
            let mut search_db = CSearchDatabase::new(&self.m_Args.db_name, EMoleculeType::eBlastDbIsNucleotide);

            let args_db = deref(self.m_Args.search_db.as_ref())?;
            if let Some(gilist) = args_db.get_gi_list() {
                search_db.set_gi_list(Some(gilist.clone()))?;
            } else if let Some(neg_gilist) = args_db.get_negative_gi_list() {
                search_db.set_negative_gi_list(Some(neg_gilist.clone()))?;
            }

            // this must be the last operation on searh_db, because CSearchDatabase::GetSeqDb initializes CSeqDB with
            // whatever information it currently has
            search_db.get_seq_db()?.set_number_of_threads(1, true)?;

            Ok(CLocalDbAdapter::from_database(&search_db))
        } else {
            CLocalDbAdapter::from_subjects(self.m_Args.subjects.clone(), Some(options_base(self.m_Options.clone())), true)
        }
    }

    fn main(&self) -> Result<(), CException> {
        let fmt = &self.m_Args.fmt;
        let kTrimReadIdForSAM = self.m_Args.is_paired && fmt.trim_read_ids;

        fmt.check()?;
        let kStrandSpecific = if fmt.fr {
            E_StrandSpecificity::eFwdRev
        } else if fmt.rf {
            E_StrandSpecificity::eRevFwd
        } else {
            E_StrandSpecificity::eNonSpecific
        };

        loop {
            let query_batch = {
                let mut input = self.m_Input.0.lock().unwrap_or_else(PoisonError::into_inner);
                if input.end() {
                    return Ok(());
                }
                Arc::new(input.get_next_seq_batch()?)
            };
            if query_batch.seq_set.is_empty() {
                continue;
            }

            let queries: Arc<dyn IQueryFactory> = Arc::new(CObjMgrFree_QueryFactory::from_set(query_batch.clone()));
            let thread_db_adapter = Rc::new(self.x_make_db_adapter()?);

            // do mapping
            let mut magicblast = CMagicBlast::new(queries.clone(), thread_db_adapter, &self.m_Options);
            let mut results = magicblast.run_ex()?;

            // use a single stream when reporting to one file, or two streams when reporting unaligned reads separately
            let mut streams = SReportStreams { ostr: string::new(), unaligned_ostr: self.m_Args.has_unaligned_stream.then(string::new) };

            // format ouput
            if fmt.output_format == eTabular {
                print_tabular(
                    &mut streams,
                    fmt.unaligned_output_format,
                    &results,
                    &query_batch,
                    self.m_Options.get_paired(),
                    /*thread_batch_number*/ 1,
                    kTrimReadIdForSAM,
                    fmt.print_unaligned,
                    fmt.no_discordant,
                    &fmt.user_tag,
                )?;
            } else if fmt.output_format == eAsnText {
                print_asn1(&mut streams.ostr, &query_batch, &mut results.get_flat_results(fmt.no_discordant))?;
            } else {
                let query_data = queries.make_local_query_data(self.m_Options.set_options())?;

                print_sam(
                    &mut streams,
                    fmt.unaligned_output_format,
                    &mut results,
                    &query_batch,
                    &*query_data.get_query_info()?,
                    self.m_Options.get_splice_alignments(),
                    kTrimReadIdForSAM,
                    fmt.print_unaligned,
                    fmt.no_discordant,
                    kStrandSpecific,
                    fmt.print_md_tag,
                    &fmt.user_tag,
                )?;
            }

            // write formatted ouput to stream
            let out = self.m_Args.out.lock().unwrap_or_else(PoisonError::into_inner);
            out.0.write(&streams.ostr);

            // report unaligned reads to a separate stream if requested
            if let (Some(out), Some(unaligned)) = (&out.1, &streams.unaligned_ostr) {
                out.write(unaligned);
            }
        }
    }
}
