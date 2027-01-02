use super::database::id_and_description;
use super::sequence::numbered_fasta;
use super::{Database, Error, ErrorKind, Hit, Hsp, Molecule, QueryHits, Result, SearchResults, Sequence, Strand, collect_messages, text};
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::api::blast_results::CSearchResults;
use crate::algo::blast::api::local_blast::{CLocalBlast, split_query_get_chunk_size};
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::blastinput::blast_args::{CBlastDatabaseArgs, EArgsClass, IBlastAppArgs, eTabular};
use crate::algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource;
use crate::algo::blast::blastinput::blast_input::{CBlastInput, CBlastInputSourceConfig};
use crate::algo::blast::blastinput::blast_input_aux::read_sequences_to_blast;
use crate::algo::blast::blastinput::blast_scope_src::SDataLoaderConfig;
use crate::algo::blast::blastinput::blastn_args::CBlastnAppArgs;
use crate::algo::blast::blastinput::blastp_args::CBlastpAppArgs;
use crate::algo::blast::blastinput::blastx_args::CBlastxAppArgs;
use crate::algo::blast::blastinput::tblastn_args::CTblastnAppArgs;
use crate::algo::blast::blastinput::tblastx_args::CTblastxAppArgs;
use crate::algo::blast::core::blast_message::eBlastSevWarning;
use crate::app::blast::blast_app_util::{CBatchSizeMixer, blast_formatter_pre_fetch_sequence_data};
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiOstream};
use ncbi_toolkit::corelib::{ncbistre::CNcbiIstreamRef, string};
use ncbi_toolkit::objects::{CSeq_align, CSeq_align_set, CSeq_id};
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::align_format::align_format_util::CAlignFormatUtil;
use ncbi_toolkit::objtools::align_format::showalign::CDisplaySeqalign;
use ncbi_toolkit::objtools::align_format::tabular::{CBlastTabularInfo, EFieldDelimiter};
use ncbi_toolkit::objtools::data_loaders::blastdb::bdbloader::CBlastDbDataLoader;
use ncbi_toolkit::util::range::TSeqRange;
use std::rc::Rc;
use std::sync::Arc;

/// What is searched with what, and the settings to start from: the tasks of NCBI's programs
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
#[non_exhaustive]
pub enum Task {
    /// Proteins in proteins
    Blastp,
    /// The same with longer words, for similar sequences
    BlastpFast,
    /// The same for queries shorter than 30 residues
    BlastpShort,
    /// Very similar nucleotide sequences, the default of the program `blastn`
    Megablast,
    /// Similar nucleotide sequences, for example of different species
    DcMegablast,
    /// Nucleotide sequences, less similar
    Blastn,
    /// The same for queries shorter than 50 bases, such as primers
    BlastnShort,
    /// Translated nucleotide sequences in proteins
    Blastx,
    BlastxFast,
    /// Proteins in translated nucleotide sequences
    Tblastn,
    TblastnFast,
    /// Translated nucleotide sequences in translated nucleotide sequences
    Tblastx,
}

impl Task {
    pub const ALL: [Task; 12] = {
        use Task::*;
        [Blastp, BlastpFast, BlastpShort, Megablast, DcMegablast, Blastn, BlastnShort, Blastx, BlastxFast, Tblastn, TblastnFast, Tblastx]
    };

    /// NCBI's name, such as `dc-megablast`
    pub fn name(self) -> &'static str {
        match self {
            Task::Blastp => "blastp",
            Task::BlastpFast => "blastp-fast",
            Task::BlastpShort => "blastp-short",
            Task::Megablast => "megablast",
            Task::DcMegablast => "dc-megablast",
            Task::Blastn => "blastn",
            Task::BlastnShort => "blastn-short",
            Task::Blastx => "blastx",
            Task::BlastxFast => "blastx-fast",
            Task::Tblastn => "tblastn",
            Task::TblastnFast => "tblastn-fast",
            Task::Tblastx => "tblastx",
        }
    }

    /// NCBI's program that has this task
    pub fn program(self) -> &'static str {
        match self {
            Task::Blastp | Task::BlastpFast | Task::BlastpShort => "blastp",
            Task::Megablast | Task::DcMegablast | Task::Blastn | Task::BlastnShort => "blastn",
            Task::Blastx | Task::BlastxFast => "blastx",
            Task::Tblastn | Task::TblastnFast => "tblastn",
            Task::Tblastx => "tblastx",
        }
    }

    /// What the queries have to be
    pub fn query_molecule(self) -> Molecule {
        if matches!(self.program(), "blastp" | "tblastn") { Molecule::Protein } else { Molecule::Nucleotide }
    }

    /// What the database or the other sequences have to be
    pub fn subject_molecule(self) -> Molecule {
        if matches!(self.program(), "blastp" | "blastx") { Molecule::Protein } else { Molecule::Nucleotide }
    }

    fn arguments(self) -> Result<Box<dyn IBlastAppArgs>, CException> {
        Ok(match self.program() {
            "blastp" => Box::new(CBlastpAppArgs::new()?),
            "blastn" => Box::new(CBlastnAppArgs::new()?),
            "blastx" => Box::new(CBlastxAppArgs::new()?),
            "tblastn" => Box::new(CTblastnAppArgs::new()?),
            _ => Box::new(CTblastxAppArgs::new()?),
        })
    }
}

impl std::fmt::Display for Task {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

impl std::str::FromStr for Task {
    type Err = Error;
    fn from_str(name: &str) -> Result<Self> {
        Task::ALL.into_iter().find(|t| t.name() == name).ok_or_else(|| Error::new(ErrorKind::InvalidOption, format!("there is no task \"{name}\"")))
    }
}

/// Where to search: a [`Database`], or sequences in memory. Made from references to them.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum Subjects<'a> {
    Database(&'a Database),
    Sequences(&'a [Sequence]),
}

impl<'a> From<&'a Database> for Subjects<'a> {
    fn from(db: &'a Database) -> Self {
        Subjects::Database(db)
    }
}

impl<'a> From<&'a [Sequence]> for Subjects<'a> {
    fn from(sequences: &'a [Sequence]) -> Self {
        Subjects::Sequences(sequences)
    }
}

impl<'a> From<&'a Vec<Sequence>> for Subjects<'a> {
    fn from(sequences: &'a Vec<Sequence>) -> Self {
        Subjects::Sequences(sequences)
    }
}

impl<'a, const N: usize> From<&'a [Sequence; N]> for Subjects<'a> {
    fn from(sequences: &'a [Sequence; N]) -> Self {
        Subjects::Sequences(sequences)
    }
}

/// A search and its settings. What isn't set is as in NCBI's programs for the task.
///
/// Settings are checked when the search runs. It can run any number of times, also in several threads at once.
///
/// ```
/// use blast_rs::{Search, Sequence, Task};
///
/// let queries = [Sequence::new("q", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ")];
/// let subjects = [Sequence::new("s", "GGGMKTAYIAKQRQISFVKSHFSRQLEERLGMIEVQAPILSRVGDGTQDNLSGAEKAVQ")];
/// let results = Search::new(Task::Blastp).evalue(1e-5).run(&queries, &subjects)?;
/// let hit = &results.queries[0].hits[0];
/// assert_eq!((&hit.id[..], hit.hsps[0].identities, hit.hsps[0].subject_range.clone()), ("s", 55, 3..59));
/// # Ok::<(), blast_rs::Error>(())
/// ```
#[derive(Clone, Debug)]
pub struct Search {
    task: Task,
    threads: usize,
    aligned_sequences: bool,
    /// Arguments of the program, without the hyphen; flags have no value
    options: Vec<(String, Option<String>)>,
}

/// Arguments that are about files, reports, or other ways to search
const NOT_OPTIONS: &[&str] = &[
    "query", "query_loc", "subject", "subject_loc", "db", "out", "outfmt", "task", "remote", "entrez_query", "in_pssm", "import_search_strategy",
    "export_search_strategy", "parse_deflines", "show_gis", "html", "num_descriptions", "num_alignments", "line_length", "sorthits", "sorthsps",
    "mt_mode", "num_threads", "use_index", "index_name", "h", "help", "help-full", "xmlhelp", "version", "version-full",
];

impl Search {
    pub fn new(task: Task) -> Self {
        Search { task, threads: 1, aligned_sequences: true, options: Vec::new() }
    }

    pub fn task(&self) -> Task {
        self.task
    }

    /// Sets any other option of NCBI's program, by its name without the hyphen: `option("threshold", "21")`,
    /// `option("seqidlist", "ids.txt")`. For options without a value see [`flag`](Self::flag). Options for input, output and reports aren't possible.
    pub fn option(mut self, name: impl Into<String>, value: impl ToString) -> Self {
        self.set(name.into(), Some(value.to_string()));
        self
    }

    /// Sets an option that has no value, such as `ungapped` or `subject_besthit`.
    pub fn flag(mut self, name: impl Into<String>) -> Self {
        self.set(name.into(), None);
        self
    }

    fn set(&mut self, name: String, value: Option<String>) {
        self.options.retain(|o| o.0 != name);
        self.options.push((name, value));
    }

    /// Only alignments that are expected to occur by chance at most this often. Default 10.
    pub fn evalue(self, evalue: f64) -> Self {
        self.option("evalue", format!("{evalue:e}"))
    }

    /// At most this many hits for each query. Default 500. As in NCBI's programs this also limits what is looked at in the first stage of
    /// the search, so values below 5 can miss the best hit.
    pub fn max_hits(self, n: usize) -> Self {
        self.option("max_target_seqs", n)
    }

    /// At most this many alignments for each hit. Default: all
    pub fn max_hsps(self, n: usize) -> Self {
        self.option("max_hsps", n)
    }

    /// Threads for the search of a database. Default 1. Sequences in memory are always searched by one.
    pub fn threads(mut self, n: usize) -> Self {
        self.threads = n;
        self
    }

    /// The length of the matches from which alignments start
    pub fn word_size(self, n: usize) -> Self {
        self.option("word_size", n)
    }

    /// The substitution matrix for proteins, such as `BLOSUM62`
    pub fn matrix(self, name: &str) -> Self {
        self.option("matrix", name)
    }

    /// What it costs to open a gap, and for each residue of it. Only some values are possible with a matrix or with [`match_scores`](Self::match_scores).
    pub fn gap_costs(self, open: i32, extend: i32) -> Self {
        self.option("gapopen", open).option("gapextend", extend)
    }

    /// The scores for equal and different nucleotides, such as 2 and -3
    pub fn match_scores(self, reward: i32, penalty: i32) -> Self {
        self.option("reward", reward).option("penalty", penalty)
    }

    /// Only alignments of nucleotides with at least this percentage of identities
    pub fn min_percent_identity(self, percent: f64) -> Self {
        self.option("perc_identity", percent)
    }

    /// Whether to ignore regions of the queries with low complexity (SEG for proteins and translations, DUST for nucleotides)
    pub fn filter_low_complexity(self, filter: bool) -> Self {
        let name = if self.task.program() == "blastn" { "dust" } else { "seg" };
        self.option(name, if filter { "yes" } else { "no" })
    }

    /// Whether lower case letters of the queries are ignored when looking for matches
    pub fn lowercase_masking(mut self, mask: bool) -> Self {
        self.options.retain(|o| o.0 != "lcase_masking");
        if mask { self.flag("lcase_masking") } else { self }
    }

    /// Only one strand of nucleotide queries. Default: both
    pub fn query_strand(self, strand: Strand) -> Self {
        self.option("strand", if strand == Strand::Plus { "plus" } else { "minus" })
    }

    /// NCBI's number of the genetic code for translated queries. Default 1, the standard code
    pub fn query_genetic_code(self, code: u32) -> Self {
        self.option("query_gencode", code)
    }

    /// The same for translated subjects
    pub fn subject_genetic_code(self, code: u32) -> Self {
        self.option("db_gencode", code)
    }

    /// Whether the results have [`Hsp::aligned_query`] and [`Hsp::aligned_subject`]. Default: yes
    pub fn aligned_sequences(mut self, get: bool) -> Self {
        self.aligned_sequences = get;
        self
    }

    /// Searches all queries. The subjects are `&Database`, or a reference to a slice, array or `Vec` of sequences.
    pub fn run<'a>(&self, queries: &[Sequence], subjects: impl Into<Subjects<'a>>) -> Result<SearchResults> {
        let subjects = subjects.into();
        self.check(&subjects)?;
        if queries.is_empty() {
            return Ok(SearchResults::default());
        }
        let query_fasta = numbered_fasta(queries, self.task.query_molecule())?;
        let subject_fasta = match subjects {
            Subjects::Sequences(s) => numbered_fasta(s, self.task.subject_molecule())?,
            Subjects::Database(_) => Vec::new(),
        };
        let (r, warnings) = collect_messages(|| self.search(queries, query_fasta, subjects, subject_fasta));
        Ok(SearchResults { queries: r?, warnings })
    }

    fn check(&self, subjects: &Subjects) -> Result<()> {
        let error = |message: String| Err(Error::new(ErrorKind::InvalidOption, message));
        if let Some((name, _)) = self.options.iter().find(|(n, _)| n.is_empty() || n.starts_with('-') || NOT_OPTIONS.contains(&&n[..])) {
            return error(format!("\"{name}\" can't be set as an option"));
        }
        if self.threads == 0 {
            return error("a search needs at least one thread".into());
        }
        match subjects {
            Subjects::Database(db) if db.molecule() != self.task.subject_molecule() => {
                error(format!("{} needs a database of the kind {:?}, not {:?}", self.task, self.task.subject_molecule(), db.molecule()))
            }
            Subjects::Sequences([]) => Err(Error::new(ErrorKind::InvalidSequence, "there are no sequences to search in")),
            _ => Ok(()),
        }
    }

    /// The command line of the program
    fn command_line(&self, subjects: &Subjects) -> Vec<string> {
        let mut line: Vec<string> = vec![self.task.program().into()];
        let mut add = |name: &str, value: Option<&[u8]>| {
            line.push(format!("-{name}").into_bytes());
            line.extend(value.map(<[u8]>::to_vec));
        };
        if self.task != Task::Tblastx {
            add("task", Some(self.task.name().as_bytes()));
        }
        add("outfmt", Some(b"6"));
        match subjects {
            Subjects::Database(db) => {
                add("db", Some(&db.name));
                add("num_threads", Some(self.threads.to_string().as_bytes()));
            }
            // only says that there is no database, see `options_handle`
            Subjects::Sequences(_) => add("subject", Some(b"-")),
        }
        for (name, value) in &self.options {
            add(name, value.as_ref().map(|v| v.as_bytes()));
        }
        line
    }

    /// `IBlastAppArgs::set_options` without the arguments for files: those of the program's input and output, and the subjects
    fn options_handle(&self, app: &mut dyn IBlastAppArgs, args: &CArgs, subjects: &Subjects) -> Result<Arc<CBlastOptionsHandle>, CException> {
        let handle = app.x_create_options_handle(EAPILocality::eLocal, args)?;
        let options = handle.set_options();
        let std_args = app.base().m_StdCmdLineArgs.as_ref().map(|a| Rc::as_ptr(a).cast::<()>());
        for arg in &app.base().m_Args {
            if Some(Rc::as_ptr(arg).cast::<()>()) == std_args {
                continue;
            }
            if matches!(subjects, Subjects::Sequences(_)) && arg.borrow().get_class() == EArgsClass::eBlastDatabaseArgs {
                if options.get_effective_search_space() == 0 && args.is_set("dbsize") {
                    options.set_db_length(args.get("dbsize")?.as_int8()?)?;
                }
                continue;
            }
            arg.borrow_mut().extract_algorithm_options(args, options)?;
        }
        app.base_mut().m_IsUngapped = !options.get_gapped_mode();
        handle.validate()?;
        Ok(handle)
    }

    fn search(&self, queries: &[Sequence], query_fasta: string, subjects: Subjects, subject_fasta: string) -> Result<Vec<QueryHits>> {
        let mut app = self.task.arguments()?;
        let args = app.set_command_line().and_then(|mut desc| desc.create_args(&self.command_line(&subjects))).map_err(Error::option)?;
        let handle = self.options_handle(&mut *app, &args, &subjects).map_err(Error::option)?;
        let options = handle.get_options();

        // the subjects
        let scope = CScope::new();
        let query_args = app.base().m_QueryOptsArgs.clone().expect("the programs have query options");
        let query_args = query_args.borrow();
        let mut total_length = 0;
        let adapter = if let Subjects::Database(_) = subjects {
            let db_args = app.base().m_BlastDbArgs.clone().expect("the programs have database options");
            let search_db = deref(db_args.borrow().get_search_database())?;
            // A database that is open has a state, so each search has its own.
            let db = search_db.get_seq_db().map_err(Error::database)?;
            total_length = db.get_total_length();
            scope.add_data_loader_object(CBlastDbDataLoader::for_scope(db)?, CBlastDatabaseArgs::kSubjectsDataLoaderPriority);
            CLocalDbAdapter::from_database(&search_db)
        } else {
            let is_protein = self.task.subject_molecule() == Molecule::Protein;
            let input: CNcbiIstreamRef = CNcbiIstream::from_string(subject_fasta).into();
            let (subject_scope, sequences) = read_sequences_to_blast(input, is_protein, TSeqRange::default(), false, query_args.use_lowercase_masks(), false)?;
            scope.add_scope(&subject_scope, CBlastDatabaseArgs::kSubjectsDataLoaderPriority);
            let factory: Arc<dyn IQueryFactory> = Arc::new(CObjMgr_QueryFactory::from_query_vector(Arc::new(sequences))?);
            CLocalDbAdapter::from_subjects(Some(factory), Some(handle.clone()), true)?
        };
        let adapter = Rc::new(adapter);

        // the queries
        let mut loader = SDataLoaderConfig::new(self.task.query_molecule() == Molecule::Protein, SDataLoaderConfig::eUseNoDataLoaders);
        loader.optimize_for_whole_large_sequence_retrieval(true);
        let mut config = CBlastInputSourceConfig::new(&loader);
        config.set_strand(query_args.get_strand());
        config.set_lowercase_mask(query_args.use_lowercase_masks());
        let source = CBlastFastaInputSource::new(CNcbiIstream::from_string(query_fasta), &config);
        let mut batch_size = app.get_query_batch_size()?;
        let mut input = CBlastInput::new(Box::new(source), if batch_size != 0 { batch_size } else { i32::MAX });
        // Only blastn has no fixed size: it depends on the hits of the queries before.
        let mut mixer = None;
        if batch_size == 0 {
            let mut m = CBatchSizeMixer::new(split_query_get_chunk_size(options.get_program())? as i32 - 1000);
            if total_length > 0 {
                m.set_target_hits((total_length / 3000) as i32);
            }
            batch_size = m.get_batch_size(-1);
            input.set_batch_size(batch_size as _);
            mixer = Some(m);
        }

        let mut converter = Converter::new(self, &scope, &handle)?;
        let threads = app.base().m_MTArgs.as_ref().map_or(1, |a| a.borrow().get_num_threads());
        let mut found = Vec::with_capacity(queries.len());
        while !input.end() {
            let batch = Arc::new(input.get_next_seq_batch(&scope)?);
            let factory: Arc<dyn IQueryFactory> = Arc::new(CObjMgr_QueryFactory::from_query_vector(batch)?);
            let mut blast = CLocalBlast::from_adapter(factory, &handle, adapter.clone())?;
            blast.set_number_of_threads(threads);
            let results = blast.run()?;
            if let Some(mixer) = &mut mixer {
                input.set_batch_size(mixer.get_batch_size(blast.get_num_extensions()) as _);
            }
            blast_formatter_pre_fetch_sequence_data(&results, &scope, eTabular)?;
            for result in results.iter() {
                let index = found.len();
                let Some(query) = queries.get(index) else {
                    return Err(Error::new(ErrorKind::Search, "there are more results than queries"));
                };
                found.push(QueryHits {
                    query_id: query.id.clone(),
                    query_index: index,
                    query_length: query.len(),
                    hits: converter.hits(result, &subjects)?,
                    warnings: result.get_errors(eBlastSevWarning as i32).iter().map(|m| text(&m.get_message(false)).trim().to_string()).collect(),
                });
            }
            if matches!(subjects, Subjects::Database(_)) {
                scope.reset_data_and_history();
            }
        }
        if found.len() != queries.len() {
            return Err(Error::new(ErrorKind::Search, format!("{} of {} queries have results", found.len(), queries.len())));
        }
        Ok(found)
    }
}

/// From alignments to `Hit` and `Hsp`, by what makes the tables of the programs (`-outfmt 6`)
struct Converter<'a> {
    scope: &'a CScope,
    matrix: ncbi_toolkit::util::math::matrix::CNcbiMatrix<i32>,
    hitlist_size: u32,
    ungapped: bool,
    query_translated: bool,
    subject_translated: bool,
    subject_info: CBlastTabularInfo,
    hsp_info: CBlastTabularInfo,
    aligned_sequences: bool,
}

impl<'a> Converter<'a> {
    fn new(search: &Search, scope: &'a CScope, handle: &CBlastOptionsHandle) -> Result<Self, CException> {
        let options = handle.get_options();
        let info = |fields: &str| -> Result<CBlastTabularInfo, CException> {
            let none = CNcbiOstream::new(Box::new(std::io::sink()));
            let mut info = CBlastTabularInfo::new(&none, fields.as_bytes(), EFieldDelimiter::eTab, false)?;
            info.set_parse_local_ids(false);
            info.set_no_fetch(search.task.program() == "blastn");
            info.set_query_genetic_code(options.get_query_genetic_code());
            info.set_db_genetic_code(options.get_db_genetic_code());
            Ok(info)
        };
        let columns = "evalue bitscore score length nident positive gapopen gaps qstart qend sstart send qframe sframe";
        Ok(Converter {
            scope,
            matrix: CAlignFormatUtil::get_ascii_protein_matrix(options.get_matrix_name().as_deref()),
            hitlist_size: options.get_hitlist_size() as u32,
            ungapped: !options.get_gapped_mode(),
            query_translated: matches!(search.task.program(), "blastx" | "tblastx"),
            subject_translated: matches!(search.task.program(), "tblastn" | "tblastx"),
            subject_info: info("sseqid stitle slen staxids")?,
            hsp_info: info(&if search.aligned_sequences { format!("{columns} qseq sseq") } else { columns.to_string() })?,
            aligned_sequences: search.aligned_sequences,
        })
    }

    fn hits(&mut self, result: &CSearchResults, subjects: &Subjects) -> Result<Vec<Hit>> {
        let mut hits: Vec<Hit> = Vec::new();
        let Some(mut alignments) = result.get_seq_align().filter(|_| result.has_alignments()) else { return Ok(hits) };
        if self.ungapped {
            alignments = Arc::new(CDisplaySeqalign::prepare_blast_ungapped_seqalign(&alignments));
        }
        let mut limited = CSeq_align_set::default();
        CAlignFormatUtil::prune_seqalign(&alignments, &mut limited, self.hitlist_size)?;
        let mut last: Option<&CSeq_id> = None;
        for alignment in limited.iter() {
            let id = alignment.get_seq_id(1)?;
            if last != Some(id) {
                hits.push(self.hit(alignment, subjects)?);
                last = Some(id);
            }
            let hsp = self.hsp(alignment)?;
            hits.last_mut().expect("there is one").hsps.push(hsp);
        }
        Ok(hits)
    }

    fn hit(&mut self, alignment: &CSeq_align, subjects: &Subjects) -> Result<Hit> {
        if let Subjects::Sequences(sequences) = subjects {
            // "lcl|Subject_1" is the first
            let id = text(&alignment.get_seq_id(1)?.as_fasta_string());
            let index = id.rsplit('_').next().and_then(|n| n.parse::<usize>().ok()).and_then(|n| n.checked_sub(1));
            let Some((index, s)) = index.and_then(|i| Some((i, sequences.get(i)?))) else {
                return Err(Error::new(ErrorKind::Search, format!("unknown subject {id}")));
            };
            return Ok(Hit {
                id: s.id.clone(),
                accession: s.id.clone(),
                description: s.description.clone(),
                length: s.len(),
                subject_index: Some(index),
                taxids: vec![],
                hsps: vec![],
            });
        }
        let info = &mut self.subject_info;
        if !info.set_fields(alignment, self.scope, Some(&self.matrix))? {
            return Err(Error::new(ErrorKind::Database, format!("sequence {} can't be read", text(&alignment.get_seq_id(1)?.as_fasta_string()))));
        }
        let (ids, title) = info.m_SubjectDefline.first().map_or((&info.m_SubjectId[..], &b""[..]), |d| (&d.seqid[..], d.title.as_deref().unwrap_or_default()));
        let (id, accession, description) = id_and_description(ids, title)?;
        Ok(Hit {
            id,
            accession,
            description,
            length: info.m_SubjectLength as usize,
            subject_index: None,
            taxids: info.m_SubjectTaxIds.iter().map(|&t| t as u32).collect(),
            hsps: vec![],
        })
    }

    fn hsp(&mut self, alignment: &CSeq_align) -> Result<Hsp> {
        let scores = CAlignFormatUtil::get_aln_scores(alignment, &mut Vec::new())?;
        let info = &mut self.hsp_info;
        if !info.set_fields(alignment, self.scope, Some(&self.matrix))? {
            return Err(Error::new(ErrorKind::Search, "the sequences of an alignment can't be read"));
        }
        // They count from 1, and on the minus strand the start is behind the end.
        let place = |start: i32, end: i32| {
            let strand = if start > end { Strand::Minus } else { Strand::Plus };
            ((start.min(end) - 1).max(0) as usize..start.max(end).max(0) as usize, strand)
        };
        let (query_range, query_strand) = place(info.m_QueryStart, info.m_QueryEnd);
        let (subject_range, subject_strand) = place(info.m_SubjectStart, info.m_SubjectEnd);
        let row = |s: &string| if self.aligned_sequences { text(s) } else { String::new() };
        Ok(Hsp {
            evalue: scores.evalue,
            bit_score: scores.bits,
            score: scores.score,
            query_range,
            subject_range,
            query_strand,
            subject_strand,
            query_frame: self.query_translated.then_some(info.m_QueryFrame as i8),
            subject_frame: self.subject_translated.then_some(info.m_SubjectFrame as i8),
            alignment_length: info.m_AlignLength.max(0) as usize,
            identities: info.m_NumIdent.max(0) as usize,
            positives: info.m_NumPositives.max(0) as usize,
            gap_openings: info.m_NumGapOpens.max(0) as usize,
            gaps: info.m_NumGaps.max(0) as usize,
            aligned_query: row(&info.m_QuerySeq),
            aligned_subject: row(&info.m_SubjectSeq),
        })
    }
}
