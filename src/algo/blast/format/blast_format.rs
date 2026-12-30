//! algo/blast/format/blast_format: Produce formatted blast output for command line applications.
//!
//! Left out: `PrintReport` with the displays from templates and as JSON, which only the web pages use. The alignments
//! of IgBLAST in HTML, which its programs have no option for, give an error.
use super::blastfmtutil::*;
use super::blastxml_format::{blast_xml_format_report, find_bytes};
use super::blastxml2_format::*;
use super::build_archive::*;
use super::data4xml2format::{CCmdLineBlastXML2ReportData, ESubjects};
use super::data4xmlformat::CCmdLineBlastXMLReportData;
use super::sam::CBlast_SAM_Formatter;
use crate::algo::blast::igblast::igblast_tabular::CIgBlastTabularInfo;
use crate::algo::blast::api::blast_aux::{blast_program_name_from_type, is_local_id, program_name_to_enum};
use crate::algo::blast::api::blast_options::CBlastOptions;
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::api::blast_results::{CBlastAncillaryData, CSearchResultSet, CSearchResults};
use crate::algo::blast::api::blast_seqinfosrc::IBlastSeqInfoSrc;
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::psiblast_iteration::TSeqIds;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::sseqloc::{CBlastQueryVector, CBlastSearchQuery};
use crate::algo::blast::api::uniform_search::{CSearchDatabase, EMoleculeType};
use crate::algo::blast::api::version::{EPublication, blast_version_print};
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::core::blast_def::eNoSubjMasking;
use crate::algo::blast::core::blast_program::{blast_subject_is_nucleotide, eBlastTypePsiBlast};
use crate::algo::blast::core::blast_seqsrc::{blast_seq_src_get_num_seqs, blast_seq_src_get_tot_len};
use crate::algo::blast::igblast::igblast::{CIgBlastOptions, CIgBlastResults};
use ncbi_toolkit::corelib::ncbi_param::get_env;
use ncbi_toolkit::corelib::ncbiapp::CNcbiApplicationAPI;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CDirEntry;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::ncbiutil::find_best_choice;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::CBioseq_Handle;
use ncbi_toolkit::objects::seq::seq_id_handle::CSeq_id_Handle;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::create_defline::generate_defline;
use ncbi_toolkit::objects::seq::seq_align_mapper_base::map_align;
use ncbi_toolkit::objects::seqloc::seq_id::ELabelType;
use ncbi_toolkit::objects::seq::seq_loc_mapper_base::CSeq_loc_Mapper_Base;
use ncbi_toolkit::objtools::align_format::align_format_util::*;
use ncbi_toolkit::objtools::align_format::format_flags::kDfltLineLength;
use ncbi_toolkit::objtools::align_format::showalign::{AlignType, CDisplaySeqalign, DomainInfo, FeatureInfo, MiddleLineStyle, SeqLocCharOption, TranslatedFrameForLocalSeq};
use ncbi_toolkit::objtools::align_format::showdefline::{self, CShowBlastDefline, PsiblastStatus::*};
use ncbi_toolkit::objtools::align_format::tabular::{CBlastTabularInfo, EFieldDelimiter};
use ncbi_toolkit::objtools::align_format::tax_format::{CTaxFormat, EDisplayOption};
use ncbi_toolkit::objtools::format::sam_formatter::SProgramInfo;
use ncbi_toolkit::serial::objistrasnb::eFNP_Default;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use ncbi_toolkit::serial::objostrasnb::CObjectOStreamAsnBinary;
use ncbi_toolkit::serial::objostrjson::CObjectOStreamJson;
use ncbi_toolkit::serial::objostrxml::CObjectOStreamXml;
use ncbi_toolkit::util::math::matrix::CNcbiMatrix;
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::ffi::{CStr, CString};
use std::rc::Rc;
use std::sync::Arc;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

/// For `itr_num`: not a search in rounds
pub const kNoIteration: u32 = u32::MAX;

const kHTML_Prefix: &str = "<HTML>\n\
<HEAD><TITLE>BLAST Search Results</TITLE></HEAD>\n\
<BODY BGCOLOR=\"#FFFFFF\" LINK=\"#0000FF\" VLINK=\"#660099\" ALINK=\"#660099\">\n\
<PRE>\n";
const kHTML_Suffix: &str = "</PRE>\n\
</BODY>\n\
</HTML>";

/// This class formats the BLAST results for command line applications
pub struct CBlastFormat {
    /// Format type
    m_FormatType: EOutputFormat,
    /// true if HTML output desired
    m_IsHTML: bool,
    /// true if database has protein sequences
    m_DbIsAA: bool,
    /// true if query sequence IDs are parsed
    m_BelieveQuery: bool,
    /// stream to receive output
    m_Outfile: CNcbiOstream,
    /// number of 1-line summaries
    m_NumSummary: i32,
    /// number of database alignments to present.
    m_NumAlignments: i32,
    /// number of database alignments to present.
    m_HitlistSize: i32,
    /// blast program
    m_Program: string,
    /// name of blast database
    m_DbName: string,
    m_QueryGenCode: i32,
    m_DbGenCode: i32,
    /// add GI number of database sequence IDs
    m_ShowGi: bool,
    /// always false for gapped search
    m_ShowLinkedSetSize: bool,
    /// true if the search was ungapped
    m_IsUngappedSearch: bool,
    /// name of scoring matrix
    m_MatrixName: Option<CString>,
    /// Scoring matrix residue scores
    m_ScoringMatrix: CNcbiMatrix<i32>,
    /// Scope containing query and subject sequences
    m_Scope: CScope,
    /// True if this object is formatting the results of a BLAST 2 Sequences search
    m_IsBl2Seq: bool,
    /// True if this object is formatting the results of a dbscan
    m_IsDbScan: bool,
    /// name for subject sequences
    m_SubjectTag: string,
    /// True if this object is formatting the results of a remote search
    m_IsRemoteSearch: bool,
    /// Used to count number of searches formatted.
    m_QueriesFormatted: i32,
    m_Megablast: bool,
    m_IndexedMegablast: bool,
    /// Used to retrieve subject sequence information
    m_SeqInfoSrc: Option<Rc<dyn IBlastSeqInfoSrc>>,
    /// Information about the databases searched
    m_DbInfo: Vec<SDbInfo>,
    m_SearchDb: Option<Arc<CSearchDatabase>>,
    /// Queries are required for XML format only
    m_AccumulatedQueries: CBlastQueryVector,
    /// Accumulated results to display in XML format
    m_AccumulatedResults: CSearchResultSet,
    /// True if we don't want to display ka stats
    m_DisableKAStats: bool,
    /// The custom output format specification
    m_CustomOutputFormatSpec: string,
    m_BlastXMLIncremental: SBlastXMLIncremental,
    /// internal: domain database information for deltablast
    m_DomainDbInfo: Vec<SDbInfo>,
    m_Options: Arc<CBlastOptions>,
    m_IsVdb: bool,
    m_QueryRange: TSeqRange,
    m_IsIterative: bool,
    m_BaseFile: string,
    m_XMLFileCount: i32,
    m_LineLength: usize,
    m_SamFormatter: Option<CBlast_SAM_Formatter>,
    m_Cmdline: string,
    /// Use long sequence ids in reports
    m_LongSeqId: bool,
    m_HitsSortOption: i32,
    m_HspsSortOption: i32,
    m_CustomDelim: string,
    /// for IgBLAST
    m_IgOptions: Option<Rc<CIgBlastOptions>>,
}

/// `CBlastFormat::SClone`: the rearrangement of a query, for the summary of clonotypes
#[derive(Clone, Default)]
pub struct SClone {
    pub na: string,
    pub chain_type: string,
    pub aa: string,
    pub v_gene: string,
    pub d_gene: string,
    pub j_gene: string,
    pub c_gene: string,
    pub seqid: string,
    pub identity: f64,
    pub productive: string,
}

/// The arguments that both constructors have
pub struct SCommonArgs<'a> {
    /// blast options used in the search
    pub options: &'a Arc<CBlastOptions>,
    /// Integer indication the type of output
    pub format_type: EOutputFormat,
    /// true if sequence ID's of query sequences are to be parsed.
    pub believe_query: bool,
    /// Stream that will receive formatted output
    pub outfile: &'a CNcbiOstream,
    /// The number of 1-line summaries at the top of the blast report
    pub num_summary: i32,
    /// The number of alignments to display in the BLAST report
    pub num_alignments: i32,
    /// The scope to use for retrieving sequence data
    pub scope: &'a CScope,
    /// Output GI of database sequence if available
    pub show_gi: bool,
    /// true if the output is to have HTML embedded
    pub is_html: bool,
    /// is this formatting the results of a remote search
    pub is_remote_search: bool,
    /// custom output format specification for tabular/comma-separated value output format. An empty string implies to
    /// use the default value when applicable.
    pub custom_output_format: &'a [u8],
    /// Command line of blast app, for SAM
    pub cmdline: &'a [u8],
}

/// The arguments that only the constructor for a search has. Their defaults are those of the original.
pub struct SSearchArgs<'a> {
    pub matrix_name: Option<&'a CStr>,
    /// Genetic code used to translate query sequences (if applicable)
    pub qgencode: i32,
    /// Genetic code used to translate database sequences (if applicable)
    pub dbgencode: i32,
    /// Were sum statistics used in this search?
    pub use_sum_statistics: bool,
    /// BLAST database filtering algorithm ID (if applicable)
    pub dbfilt_algorithm: i32,
    /// true if megablast
    pub is_megablast: bool,
    /// true if indexed search
    pub is_indexed: bool,
    /// Adapter to the domain database, for deltablast
    pub domain_db_adapter: Option<&'a CLocalDbAdapter>,
    /// name for subject sequences, passed from the program
    pub subject_tag: &'a [u8],
    /// Options of IgBLAST
    pub ig_opts: Option<&'a Rc<CIgBlastOptions>>,
}

impl Default for SSearchArgs<'_> {
    fn default() -> Self {
        SSearchArgs {
            matrix_name: Some(c"BLOSUM62"),
            qgencode: 1,
            dbgencode: 1,
            use_sum_statistics: false,
            dbfilt_algorithm: -1,
            is_megablast: false,
            is_indexed: false,
            domain_db_adapter: None,
            subject_tag: b"",
            ig_opts: None,
        }
    }
}

fn s_has_local_ids(queries: &CBlastQueryVector) -> bool {
    queries.iter().any(|itr| is_local_id(itr.get_query_seq_loc().get_id()))
}

fn s_is_global_seq_align(seqalign_set: &CSeq_align_set) -> bool {
    seqalign_set.first().is_some_and(|align| align.type_ == CSeq_align::eType_global)
}

/// Auxiliary function to set the options for the display of alignments
fn s_set_flags(program: &[u8], format_type: EOutputFormat, html: bool, showgi: bool, isbl2seq: bool, disable_ka_stats: bool) -> i32 {
    type D<'a> = CDisplaySeqalign<'a>;
    // set the alignment flags
    let mut flags = D::eShowBlastInfo;
    if isbl2seq {
        flags |= D::eShowNoDeflineInfo;
    }
    if html {
        flags |= D::eHtml;
    }
    if showgi {
        flags |= D::eShowGi;
    }
    if (eQueryAnchoredIdentities..=eFlatQueryAnchoredNoIdentities).contains(&format_type) {
        flags |= D::eMergeAlign;
    } else {
        flags |= D::eShowBlastStyleId | D::eShowMiddleLine;
    }
    if format_type == eQueryAnchoredIdentities || format_type == eFlatQueryAnchoredIdentities {
        flags |= D::eShowIdentity;
    }
    if format_type == eQueryAnchoredIdentities || format_type == eQueryAnchoredNoIdentities {
        flags |= D::eMasterAnchored;
    }
    if program == b"tblastx" {
        flags |= D::eTranslateNucToNucAlignment;
    }
    if disable_ka_stats {
        flags |= D::eShowRawScoreOnly;
    }
    flags
}

/// Extracts the base name of a file; an extension that isn't that of the format is part of it.
fn s_get_base_name(base_file: &[u8], is_xml: bool, with_path: bool) -> string {
    let (dir, mut base, ext) = CDirEntry::split_path(base_file);
    if !NStr::equal_nocase(&ext, if is_xml { b".xml" } else { b".json" }) {
        base.extend_from_slice(&ext);
    }
    if with_path { STR!(dir, base) } else { base }
}

fn s_is_tabular(format_type: EOutputFormat) -> bool {
    [eTabular, eTabularWithComments, eCommaSeparatedValues, eCommaSeparatedValuesWithHeader].contains(&format_type)
}

fn s_is_xml2_or_json(format_type: EOutputFormat) -> bool {
    [eXml2, eJson, eXml2_S, eJson_S].contains(&format_type)
}

fn s_is_structured(format_type: EOutputFormat) -> bool {
    [eAsnText, eAsnBinary, eXml, eJsonSeqalign].contains(&format_type) || s_is_xml2_or_json(format_type)
}

fn s_set_comp_based_stats(program: EProgram) -> bool {
    matches!(program, eBlastp | eTblastn | ePSIBlast | ePSITblastn | eRPSBlast | eRPSTblastn | eBlastx | eDeltaBlast)
}

/// The rearrangement as `tabinfo` has it
fn s_set_clone_info(tabinfo: &CIgBlastTabularInfo, handle: &CBioseq_Handle, clone_info: &mut SClone) -> Result<(), CException> {
    let seqid = if matches!(handle.get_access_seq_id_handle()?, CSeq_id::e_Local(_)) {
        generate_defline(handle, 0)?
    } else {
        let mut seqid = string::new();
        deref(find_best_choice(handle.get_ids(), CSeq_id::worst_rank_score))?.get_label(&mut seqid, ELabelType::eContent, CSeq_id::fLabel_Default);
        seqid
    };
    clone_info.seqid = seqid[..seqid.len().min(45)].to_vec();
    let [v, d, j, c, chain_type, na, aa, productive] = tabinfo.get_ig_info().map(|s| s.clone());
    clone_info.v_gene = v;
    clone_info.d_gene = d;
    clone_info.j_gene = j;
    clone_info.c_gene = c;
    clone_info.chain_type = chain_type;
    clone_info.na = na;
    clone_info.aa = aa;
    clone_info.productive = productive;
    clone_info.identity = 0.0;
    let mut length = 0;
    let mut num_match = 0;
    for domain in tabinfo.get_ig_domains() {
        if domain.length > 0 {
            length += domain.length;
            num_match += domain.num_match;
        }
    }
    if length > 0 {
        clone_info.identity = num_match as f64 / length as f64;
    }
    Ok(())
}

impl CBlastFormat {
    /// the line length for pairwise blast output
    pub const kFormatLineLength: usize = 68;
    pub const kMinTaxFormatLineLength: usize = 100;

    fn x_new(common: SCommonArgs, search: SSearchArgs) -> Self {
        let options = common.options;
        let program_type = options.get_program_type();
        let mut m_Program = blast_program_name_from_type(program_type);
        let ungapped = !options.get_gapped_mode();
        let disable_ka_stats = m_Program == b"blastn" && options.get_match_reward() == 0 && options.get_mismatch_penalty() == 0;
        if options.get_program() == eDeltaBlast {
            debug_assert!(program_type == eBlastTypePsiBlast);
            m_Program = b"deltablast".to_vec();
        }
        let long_seq_id = CNcbiApplicationAPI::instance().is_some_and(|app| app.get_config().get(b"BLAST", b"LONG_SEQID") == b"1");
        CBlastFormat {
            m_FormatType: common.format_type,
            m_IsHTML: common.is_html,
            m_DbIsAA: false,
            m_BelieveQuery: common.believe_query,
            m_Outfile: common.outfile.clone(),
            m_NumSummary: common.num_summary,
            m_NumAlignments: common.num_alignments,
            m_HitlistSize: options.get_hitlist_size(),
            m_Program,
            m_DbName: string::new(),
            m_QueryGenCode: search.qgencode,
            m_DbGenCode: search.dbgencode,
            m_ShowGi: common.show_gi,
            m_ShowLinkedSetSize: search.use_sum_statistics && ungapped,
            m_IsUngappedSearch: ungapped,
            m_MatrixName: search.matrix_name.map(|name| name.to_owned()),
            m_ScoringMatrix: CAlignFormatUtil::get_ascii_protein_matrix(search.matrix_name),
            m_Scope: common.scope.clone(),
            m_IsBl2Seq: false,
            m_IsDbScan: false,
            m_SubjectTag: search.subject_tag.to_vec(),
            m_IsRemoteSearch: common.is_remote_search,
            m_QueriesFormatted: 0,
            m_Megablast: search.is_megablast,
            m_IndexedMegablast: search.is_indexed,
            m_SeqInfoSrc: None,
            m_DbInfo: Vec::new(),
            m_SearchDb: None,
            m_AccumulatedQueries: CBlastQueryVector::new(),
            m_AccumulatedResults: CSearchResultSet::with_type(EResultType::eDatabaseSearch),
            m_DisableKAStats: disable_ka_stats,
            m_CustomOutputFormatSpec: common.custom_output_format.to_vec(),
            m_BlastXMLIncremental: SBlastXMLIncremental::default(),
            m_DomainDbInfo: Vec::new(),
            m_Options: options.clone(),
            m_IsVdb: false,
            m_QueryRange: TSeqRange::get_empty(),
            m_IsIterative: options.is_iterative_search(),
            m_BaseFile: string::new(),
            m_XMLFileCount: 0,
            m_LineLength: kDfltLineLength,
            m_SamFormatter: None,
            m_Cmdline: common.cmdline.to_vec(),
            m_LongSeqId: long_seq_id,
            m_HitsSortOption: -1,
            m_HspsSortOption: -1,
            m_CustomDelim: string::new(),
            m_IgOptions: search.ig_opts.cloned(),
        }
    }

    /// Constructor. `db_adapter`: Adapter to the database or the subject sequences
    pub fn new(common: SCommonArgs, db_adapter: &CLocalDbAdapter, search: SSearchArgs) -> Result<Self, CException> {
        let dbfilt_algorithm = search.dbfilt_algorithm;
        let domain_db_adapter = search.domain_db_adapter;
        let mut r = Self::x_new(common, search);
        r.m_DbIsAA = db_adapter.is_protein();
        r.m_DbName = db_adapter.get_database_name().clone();
        r.m_IsBl2Seq = r.m_DbName.is_empty();
        r.m_IsDbScan = db_adapter.is_db_scan_mode();
        if r.m_IsBl2Seq {
            r.m_SeqInfoSrc = Some(db_adapter.make_seq_info_src()?);
        } else {
            r.m_SearchDb = db_adapter.get_search_database().cloned();
        }
        if r.m_IsDbScan {
            let mut num_seqs = 0;
            let mut total_length = 0;
            if !r.m_IsRemoteSearch {
                unsafe {
                    let seqsrc = db_adapter.make_seq_src()?;
                    num_seqs = blast_seq_src_get_num_seqs(seqsrc);
                    total_length = blast_seq_src_get_tot_len(seqsrc) as i32;
                }
            }
            r.m_DbInfo = CAlignFormatUtil::fill_scan_mode_blast_db_info(r.m_DbIsAA, num_seqs, total_length as i64, &r.m_SubjectTag);
        } else {
            let filtering_algorithm_id = db_adapter.get_filtering_algorithm()?;
            if filtering_algorithm_id == -1
                && let Some(db_info) = db_adapter.get_search_database()
                && db_info.get_mask_type() != eNoSubjMasking
            {
                db_info.unset_filtering_algorithm();
                err_post(eDiag_Warning, &STR!("Subject mask not found in ", r.m_DbName, ", proceeding without subject masking."));
            }
            r.m_DbInfo = CAlignFormatUtil::get_blast_db_info(&r.m_DbName, r.m_DbIsAA, dbfilt_algorithm, r.m_IsRemoteSearch)?;
        }
        if r.m_Options.get_program() == eDeltaBlast
            && let Some(domain_db_adapter) = domain_db_adapter
        {
            r.m_DomainDbInfo = CAlignFormatUtil::get_blast_db_info(domain_db_adapter.get_database_name(), true, -1, r.m_IsRemoteSearch)?;
        }
        r.x_init_sam_formatter()?;
        Ok(r)
    }

    /// Constructor that builds a CBlastFormat object with a vector of database infos, for `blast_formatter`
    pub fn from_db_info(common: SCommonArgs, dbinfo_list: &[SDbInfo], is_vdb: bool) -> Result<Self, CException> {
        let opts = common.options.clone();
        let matrix_name = opts.get_matrix_name().map(|name| name.to_owned());
        let search = SSearchArgs {
            matrix_name: matrix_name.as_deref(),
            qgencode: opts.get_query_genetic_code(),
            dbgencode: opts.get_db_genetic_code(),
            use_sum_statistics: opts.get_sum_statistics_mode(),
            is_megablast: matches!(opts.get_program(), eMegablast | eDiscMegablast),
            is_indexed: opts.get_mb_index_loaded(),
            ..Default::default()
        };
        let mut r = Self::x_new(common, search);
        r.m_DbIsAA = unsafe { blast_subject_is_nucleotide(opts.get_program_type()) } == 0;
        r.m_IsVdb = is_vdb;
        r.m_DbInfo = dbinfo_list.to_vec();
        let names: Vec<&[u8]> = r.m_DbInfo.iter().map(|i| &i.name[..]).collect();
        r.m_DbName = names.join(&b' ');
        r.x_init_sam_formatter()?;
        Ok(r)
    }

    /// Total length of the databases
    pub fn get_db_total_length(&self) -> i64 {
        self.m_DbInfo.iter().map(|i| i.total_length).sum()
    }

    /// Set query range: only used by the tabular formats
    pub fn set_query_range(&mut self, query_range: &TSeqRange) {
        self.m_QueryRange = *query_range;
    }

    /// Set the base name of the files that the formats with several files make
    pub fn set_base_file(&mut self, base: string) {
        self.m_BaseFile = base;
    }

    pub fn set_line_length(&mut self, len: usize) {
        self.m_LineLength = len;
    }

    pub fn set_hits_sort_option(&mut self, hits_sort_option: i32) {
        self.m_HitsSortOption = hits_sort_option;
    }

    pub fn set_hsps_sort_option(&mut self, hsps_sort_option: i32) {
        self.m_HspsSortOption = hsps_sort_option;
    }

    pub fn set_custom_delimiter(&mut self, custom_delim: string) {
        self.m_CustomDelim = custom_delim;
    }

    fn x_out(&self, s: impl AsRef<[u8]>) {
        self.m_Outfile.write(s);
    }

    /// The original's stream throws when writing fails. The programs call this one after they have written something.
    pub fn check_output(&self) -> Result<(), CException> {
        if self.m_Outfile.good() { Ok(()) } else { Err(CException::new(file!(), line!(), "std::ios::failure", 0, string::new())) }
    }

    fn x_print_reference(&self, pub_: EPublication, is_psiblast: bool) -> Result<(), CException> {
        CBlastFormatUtil::blast_print_reference(self.m_IsHTML, Self::kFormatLineLength, &self.m_Outfile, pub_, is_psiblast)
    }

    fn x_print_db_report(&self, db_info: &[SDbInfo], top: bool) -> Result<(), CException> {
        CAlignFormatUtil::print_db_report(db_info, Self::kFormatLineLength, &self.m_Outfile, top)
    }

    /// Print the header of the blast report
    pub fn print_prolog(&mut self) -> Result<(), CException> {
        if self.m_FormatType == eCommaSeparatedValuesWithHeader {
            let mut tabinfo = CBlastTabularInfo::new(&self.m_Outfile, &self.m_CustomOutputFormatSpec, EFieldDelimiter::eComma, false)?;
            if !self.m_CustomDelim.is_empty() {
                tabinfo.set_custom_delim(&self.m_CustomDelim);
            }
            tabinfo.print_field_specs();
            return Ok(());
        }
        // no header for some output types
        if self.m_FormatType >= eXml {
            if self.m_FormatType == eXml2_S {
                blast_xml2_print_header(&self.m_Outfile)?;
            } else if self.m_FormatType == eJson_S {
                blast_json_print_header(&self.m_Outfile);
            }
            return Ok(());
        }

        if self.m_IsHTML {
            self.x_out(STR!(kHTML_Prefix, "\n"));
        }
        // Make sure no-ka-stats searches with blastn are labeled as rmblastn
        if self.m_Program == b"blastn" && self.m_DisableKAStats {
            CBlastFormatUtil::blast_print_version_info(b"rmblastn", self.m_IsHTML, &self.m_Outfile);
            self.x_out("\n\n");
            self.x_out("Reference: Robert M. Hubley, Arian Smit\n");
            self.x_out("RMBlast - RepeatMasker Search Engine\n");
            self.x_out("2010 <http://www.repeatmasker.org>");
        } else {
            CBlastFormatUtil::blast_print_version_info(&self.m_Program, self.m_IsHTML, &self.m_Outfile);
        }

        if self.m_IsBl2Seq && !self.m_IsDbScan {
            return Ok(());
        }

        self.x_out("\n\n");
        let deltablast = self.m_Program == b"deltablast";
        let psiblast = self.m_Program == b"psiblast";
        if deltablast {
            self.x_print_reference(EPublication::eDeltaBlast, false)?;
            self.x_out("\n");
        }
        self.x_print_reference(if self.m_Megablast { EPublication::eMegaBlast } else { EPublication::eGappedBlast }, false)?;
        if self.m_Megablast && self.m_IndexedMegablast {
            self.x_out("\n");
            self.x_print_reference(EPublication::eIndexedMegablast, false)?;
        }
        if psiblast || deltablast {
            self.x_out("\n");
            self.x_print_reference(EPublication::eCompAdjustedMatrices, false)?;
        }
        if psiblast || self.m_Program == b"blastp" {
            self.x_out("\n");
            self.x_print_reference(EPublication::eCompBasedStats, psiblast)?;
        }
        if deltablast || !self.m_DomainDbInfo.is_empty() {
            self.x_out("\n\n");
            if !self.m_DomainDbInfo.is_empty() {
                self.x_out("\n\nConserved Domain ");
                self.x_print_db_report(&self.m_DomainDbInfo, true)?;
            }
        } else {
            self.x_out("\n\n");
        }
        if !self.m_IsBl2Seq || self.m_IsDbScan {
            self.x_print_db_report(&self.m_DbInfo, true)?;
        }
        Ok(())
    }

    /// Output the ancillary data for one query that was searched
    fn x_print_one_query_footer(&self, summary: &CBlastAncillaryData) {
        // Skip in the case of blastn and no-ka-stats
        if self.m_DisableKAStats {
            return;
        }
        let psi = self.m_Program == b"psiblast" || self.m_Program == b"deltablast";
        let kbp_ungap = if psi { summary.get_psi_ungapped_karlin_blk() } else { summary.get_ungapped_karlin_blk() };
        let kbp_gap = if psi { summary.get_psi_gapped_karlin_blk() } else { summary.get_gapped_karlin_blk() };
        let gbp = unsafe { summary.get_gumbel_blk().as_ref() };
        self.x_out("\n");
        if let Some(kbp) = unsafe { kbp_ungap.as_ref() } {
            CAlignFormatUtil::print_ka_parameters(kbp.lambda, kbp.k, kbp.h, &self.m_Outfile, false, gbp.map(|g| [g.a_un, g.alpha_un]).as_ref().map(|g| &g[..]));
        }
        self.x_out("\n");
        if let Some(kbp) = unsafe { kbp_gap.as_ref() } {
            CAlignFormatUtil::print_ka_parameters(kbp.lambda, kbp.k, kbp.h, &self.m_Outfile, true, gbp.map(|g| [g.a, g.alpha, g.sigma]).as_ref().map(|g| &g[..]));
        }
        self.x_out("\n");
        self.x_out(STR!("Effective search space used: ", summary.get_search_space().to_string(), "\n"));
    }

    /// Configure the summary object. `skip_from` and `skip_to` always have their defaults.
    fn x_config_cshow_blast_defline(&self, showdef: &mut CShowBlastDefline, index: i32, num_descriptions_to_show: i32) {
        let mut flags = 0;
        if self.m_ShowLinkedSetSize {
            flags |= showdefline::eShowSumN;
        }
        if self.m_IsHTML {
            flags |= showdefline::eHtml;
            if index >= 0 {
                showdef.set_result_pos_index(index);
            }
        }
        if self.m_ShowGi {
            flags |= showdefline::eShowGi;
        }
        if num_descriptions_to_show == 0 {
            flags |= showdefline::eNoShowHeader;
        }
        if self.m_LongSeqId {
            flags |= showdefline::eLongSeqId;
        }
        if self.m_HitsSortOption >= 0 {
            flags |= showdefline::eShowPercentIdent;
            flags |= showdefline::eShowTotalScore;
            flags |= showdefline::eShowQueryCoverage;
        }
        showdef.set_option(flags);
        showdef.set_db_name(self.m_DbName.clone());
        showdef.set_db_type(!self.m_DbIsAA);
        showdef.set_skip_range(-1, -1);
    }

    /// Split the full alignment into two sets of alignments: one for those sequences seen in the previous iteration of
    /// PSI-BLAST and used to build the PSSM, and the other with newly found sequences.
    fn x_split_seq_align(&self, full_alignment: &CSeq_align_set, prev_seqids: &TSeqIds) -> Result<(CSeq_align_set, CSeq_align_set), CException> {
        const kSubjRow: i32 = 1;
        debug_assert!(!prev_seqids.is_empty());
        let mut repeated_seqs = CSeq_align_set::default();
        let mut new_seqs = CSeq_align_set::default();
        let mut count = 0;
        for alignment in full_alignment.iter() {
            let subj_id = CSeq_id_Handle::get_handle(alignment.get_seq_id(kSubjRow)?);
            if prev_seqids.contains(&subj_id) {
                // if found
                repeated_seqs.push(alignment.clone());
            } else {
                new_seqs.push(alignment.clone());
            }
            count += 1;
            if count >= self.m_NumSummary as u32 {
                break;
            }
        }
        Ok((repeated_seqs, new_seqs))
    }

    /// Display the summary: one line per subject. `additional`: how many more than asked for; `index`: position of the
    /// result; `defline_length`: -1 for the usual length
    fn x_display_deflines(&self, aln_set: &CSeq_align_set, itr_num: u32, prev_seqids: &TSeqIds, additional: i32, index: i32, defline_length: i32) -> Result<(), CException> {
        let new_line_length = |set, line_length, num_to_show: usize| CShowBlastDefline::new(set, &self.m_Scope, line_length, num_to_show, false, None);
        let new = |set, num_to_show: usize| new_line_length(set, Self::kFormatLineLength, num_to_show);
        if itr_num != kNoIteration && !prev_seqids.is_empty() {
            // Split seq-align-set
            let (repeated_seqs, new_seqs) = self.x_split_seq_align(aln_set, prev_seqids)?;

            // Show deflines for 'repeat' sequences
            let mut showdef = new(&repeated_seqs, repeated_seqs.len());
            self.x_config_cshow_blast_defline(&mut showdef, -1, -1);
            showdef.setup_psiblast(eRepeatPass);
            showdef.display_blast_defline(&self.m_Outfile)?;
            self.x_out("\n");

            // Show deflines for 'new' sequences
            let mut showdef = new(&new_seqs, new_seqs.len());
            self.x_config_cshow_blast_defline(&mut showdef, -1, -1);
            showdef.setup_psiblast(eNewPass);
            showdef.display_blast_defline(&self.m_Outfile)?;
        } else {
            let line_length = if defline_length == -1 { Self::kFormatLineLength } else { defline_length as usize };
            let mut showdef = new_line_length(aln_set, line_length, (self.m_NumSummary + additional) as usize);
            self.x_config_cshow_blast_defline(&mut showdef, index, self.m_NumSummary + additional);
            showdef.display_blast_defline(&self.m_Outfile)?;
        }
        self.x_out("\n");
        Ok(())
    }

    fn x_wrap_alignment_in_seq_annot(&self, alnset: &CSeq_align_set, db_title: &[u8]) -> Result<CSeq_annot, CException> {
        Ok(CBlastFormatUtil::create_seq_annot_from_seq_align_set(alnset, program_name_to_enum(&self.m_Program)?, &self.m_DbName, db_title, self.m_IsVdb))
    }

    /// The query of these results, added to the accumulated ones
    fn x_accumulate_query(&mut self, results: &CSearchResults, queries: &CBlastQueryVector) -> Result<(), CException> {
        if let Some(query) = Self::x_find_query(results, queries)? {
            self.m_AccumulatedQueries.add_query(query);
        }
        Ok(())
    }

    fn x_find_query(results: &CSearchResults, queries: &CBlastQueryVector) -> Result<Option<Arc<CBlastSearchQuery>>, CException> {
        let query_id = deref(results.get_seq_id())?;
        for itr in queries.iter() {
            if query_id.r#match(deref(itr.get_query_id())?) {
                return Ok(Some(itr.clone()));
            }
        }
        Ok(None)
    }

    /// Prints XML, ASN.1 and JSON
    fn x_print_structured_report(&mut self, results: &Rc<CSearchResults>, queries: &CBlastQueryVector) -> Result<(), CException> {
        let titles: Vec<&[u8]> = self.m_DbInfo.iter().map(|i| &i.definition[..]).collect();
        let db_title = titles.join(&b"; "[..]);

        // ASN.1 formatting is straightforward
        if [eAsnText, eJsonSeqalign, eAsnBinary].contains(&self.m_FormatType) {
            if results.has_alignments() {
                let mut aln_set = CSeq_align_set::default();
                CAlignFormatUtil::prune_seqalign(deref(results.get_seq_align().as_ref())?, &mut aln_set, self.m_HitlistSize as u32)?;
                let annot = self.x_wrap_alignment_in_seq_annot(&aln_set, &db_title)?;
                match self.m_FormatType {
                    eAsnText => {
                        let mut os = CObjectOStreamAsn::new(eFNP_Default);
                        os.write(&annot)?;
                        self.x_out(os.into_bytes());
                    }
                    eAsnBinary => {
                        let mut os = CObjectOStreamAsnBinary::new(eFNP_Default);
                        os.write(&annot)?;
                        self.x_out(os.into_bytes());
                    }
                    _ => {
                        let mut os = CObjectOStreamJson::new();
                        os.write(&annot)?;
                        self.x_out(os.into_bytes());
                    }
                }
            }
            return Ok(());
        } else if self.m_FormatType == eXml {
            results.trim_seq_align(self.m_HitlistSize as usize)?;
            self.m_AccumulatedResults.push_back(results.clone());
            self.x_accumulate_query(results, queries)?;

            let mut xml_output = CBlastOutput::default();
            let report_data = if self.m_IsVdb {
                CCmdLineBlastXMLReportData::from_db_info(&self.m_AccumulatedQueries, &self.m_AccumulatedResults, &self.m_Options, &self.m_DbInfo, self.m_QueryGenCode, self.m_DbGenCode)?
            } else {
                CCmdLineBlastXMLReportData::new(&self.m_AccumulatedQueries, &self.m_AccumulatedResults, &self.m_Options, &self.m_DbName, self.m_DbIsAA, self.m_QueryGenCode, self.m_DbGenCode, self.m_IsRemoteSearch, -1)?
            };
            blast_xml_format_report(&mut xml_output, &report_data, Some(&self.m_Outfile), Some(&mut self.m_BlastXMLIncremental))?;
            self.m_AccumulatedResults.clear();
            self.m_AccumulatedQueries.clear();
        } else if s_is_xml2_or_json(self.m_FormatType) {
            self.x_print_xml2_report(results, queries)?;
        } else if self.m_FormatType == eSAM && results.has_alignments() {
            let aln_set = results.get_seq_align();
            self.m_SamFormatter.as_mut().unwrap().print(deref(aln_set.as_ref())?)?;
        }
        Ok(())
    }

    /// The alignments to show: those of an ungapped search have to be split
    fn x_aln_set(&self, results: &CSearchResults) -> Option<Arc<CSeq_align_set>> {
        let aln_set = results.get_seq_align()?;
        if self.m_IsUngappedSearch && results.has_alignments() {
            return Some(Arc::new(CDisplaySeqalign::prepare_blast_ungapped_seqalign(&aln_set)));
        }
        Some(aln_set)
    }

    fn x_query_handle(&self, results: &CSearchResults) -> Result<Option<Rc<CBioseq_Handle>>, CException> {
        Ok(self.m_Scope.get_bioseq_handle(deref(results.get_seq_id())?)?.map(Rc::new))
    }

    /// Prints Tabular report for one query
    fn x_print_tabular_report(&mut self, results: &CSearchResults, itr_num: u32) -> Result<(), CException> {
        let aln_set = self.x_aln_set(results);
        // other output types will need a bioseq handle
        let bhandle = self.x_query_handle(results)?;
        if !s_is_tabular(self.m_FormatType) {
            return Ok(());
        }

        let kDelim = if self.m_FormatType == eCommaSeparatedValues || self.m_FormatType == eCommaSeparatedValuesWithHeader { EFieldDelimiter::eComma } else { EFieldDelimiter::eTab };
        let mut tabinfo = CBlastTabularInfo::new(&self.m_Outfile, &self.m_CustomOutputFormatSpec, kDelim, false)?;
        if !self.m_CustomDelim.is_empty() {
            tabinfo.set_custom_delim(&self.m_CustomDelim);
        }
        tabinfo.set_parse_local_ids(self.m_BelieveQuery);
        if (self.m_IsBl2Seq && !self.m_BelieveQuery) || self.m_IsRemoteSearch {
            tabinfo.set_parse_subject_defline(true);
        }
        tabinfo.set_query_range(self.m_QueryRange);
        // `ToLower` and `ToUpper` change the name of the program itself, here as in the original.
        self.m_Program.make_ascii_lowercase();
        if self.m_Program == b"blastn" {
            tabinfo.set_no_fetch(true);
        }

        if self.m_FormatType == eTabularWithComments {
            self.m_Program.make_ascii_uppercase();
            let str_prog_version = STR!(self.m_Program, " ", blast_version_print());
            let dbname = if self.m_IsDbScan { STR!("User specified sequence set (Input: ", self.m_SubjectTag, ")") } else { self.m_DbName.clone() };
            let subject = if dbname.is_empty() { self.x_create_subject_bioseq()? } else { None };
            tabinfo.print_header(
                &str_prog_version, &deref(bhandle.as_ref())?.get_bioseq_core(), &dbname, &results.get_rid(), (itr_num != kNoIteration).then_some(itr_num),
                aln_set.as_deref(), subject.as_ref().map(|bh| bh.get_bioseq_core()).as_deref(), false,
            )?;
        }

        if results.has_alignments() {
            let mut copy_aln_set = CSeq_align_set::default();
            CAlignFormatUtil::prune_seqalign(deref(aln_set.as_ref())?, &mut copy_aln_set, self.m_HitlistSize as u32)?;

            let mut scores = CBlastFormatUtil::eNoQuerySubjCov;
            if find_bytes(&self.m_CustomOutputFormatSpec, b"qcovs").is_some() {
                scores |= CBlastFormatUtil::eQueryCovPerSubj;
            }
            if find_bytes(&self.m_CustomOutputFormatSpec, b"qcovus").is_some() {
                self.m_Program.make_ascii_lowercase();
                if self.m_Program == b"blastn" {
                    scores |= CBlastFormatUtil::eQueryCovPerUniqSubj;
                }
            }
            if scores != CBlastFormatUtil::eNoQuerySubjCov {
                CBlastFormatUtil::insert_subject_scores(&mut copy_aln_set, deref(bhandle.as_ref())?, &self.m_QueryRange, scores)?;
            }

            tabinfo.set_query_genetic_code(self.m_QueryGenCode);
            tabinfo.set_db_genetic_code(self.m_DbGenCode);
            for s in copy_aln_set.iter() {
                tabinfo.set_fields(s, &self.m_Scope, Some(&self.m_ScoringMatrix))?;
                tabinfo.print()?;
            }
        }
        Ok(())
    }

    fn x_acknowledge_blast_query(&self, bhandle: &CBioseq_Handle, results: &CSearchResults) -> Result<(), CException> {
        CAlignFormatUtil::acknowledge_blast_query(&bhandle.get_bioseq_core(), Self::kFormatLineLength, &self.m_Outfile, self.m_BelieveQuery, self.m_IsHTML, false, &results.get_rid())
    }

    fn x_print_tax_report_caption(&self) {
        let report_caption = "Tax BLAST report";
        if self.m_IsHTML {
            self.x_out(STR!("<h1>", report_caption, "</h1>"));
        } else {
            let line_length = Self::kMinTaxFormatLineLength.max(Self::kFormatLineLength);
            self.x_out(CAlignFormatUtil::add_spaces(report_caption.as_bytes(), line_length, eSpacePosToCenter | eAddEOLAtLineStart | eAddEOLAtLineEnd));
        }
    }

    /// Prints Taxonomy report for one query
    fn x_print_tax_report(&self, results: &CSearchResults) -> Result<(), CException> {
        let bhandle = self.x_query_handle(results)?;
        self.x_out(if self.m_IsHTML { "<pre>" } else { "\n" });
        self.x_acknowledge_blast_query(deref(bhandle.as_ref())?, results)?;
        if self.m_IsHTML {
            self.x_out("</pre>");
        }
        let aln_set = self.x_aln_set(results);
        let display_option = if self.m_IsHTML { EDisplayOption::eHtml } else { EDisplayOption::eText };
        let line_length = Self::kMinTaxFormatLineLength.max(Self::kFormatLineLength) as u32;
        let mut tax_format_res = CTaxFormat::new(deref(aln_set.as_ref())?, &self.m_Scope, display_option, line_length)?;
        tax_format_res.display_org_report(&self.m_Outfile);
        Ok(())
    }

    /// Creates a bioseq to be able to print the acknowledgement for the subject bioseq when formatting bl2seq results.
    /// Cycles through all the subjects, over all objects of this class.
    fn x_create_subject_bioseq(&self) -> Result<Option<CBioseq_Handle>, CException> {
        if !self.m_IsBl2Seq && !self.m_IsDbScan {
            return Ok(None);
        }
        static subj_index: AtomicU32 = AtomicU32::new(0);
        let seq_info_src = deref(self.m_SeqInfoSrc.as_ref())?;
        let ids = seq_info_src.get_id(subj_index.fetch_add(1, Relaxed))?;
        let id = deref(find_best_choice(&ids, CSeq_id::best_rank_score))?;
        let bhandle = self.m_Scope.get_bioseq_handle(id)?;
        // If this assertion fails, we're not able to get the subject, possibly a bug.
        debug_assert!(bhandle.is_some());
        if subj_index.load(Relaxed) as usize >= seq_info_src.size()? {
            subj_index.store(0, Relaxed);
        }
        Ok(bhandle)
    }

    /// Prints the archive: as text, or how the environment variable `ARCHIVE_FORMAT` says
    pub fn print_archive(archive: &CBlast4_archive, out: &CNcbiOstream) -> Result<(), CException> {
        let outfmt = get_env(b"ARCHIVE_FORMAT");
        if outfmt.is_empty() {
            let mut os = CObjectOStreamAsn::new(eFNP_Default);
            os.write(archive)?;
            out.write(os.into_bytes());
        } else if NStr::equal_nocase(&outfmt, b"xml") {
            let mut os = CObjectOStreamXml::new();
            os.write(archive)?;
            out.write(os.into_bytes());
        } else if outfmt.len() >= 3 && outfmt[..3].eq_ignore_ascii_case(b"bin") {
            let mut os = CObjectOStreamAsnBinary::new(eFNP_Default);
            os.write(archive)?;
            out.write(os.into_bytes());
        }
        Ok(())
    }

    fn x_print_archive_with_messages(&self, mut archive: CBlast4_archive, msg: &[CBlast4_error]) -> Result<(), CException> {
        if !msg.is_empty() {
            archive.messages = Some(msg.to_vec());
        }
        Self::print_archive(&archive, &self.m_Outfile)
    }

    /// Writes out the query and results as an "archive" format. `num_iters`: only for psiblast
    pub fn write_archive(&self, queries: &dyn IQueryFactory, options_handle: &CBlastOptionsHandle, results: &CSearchResultSet, num_iters: u32, msg: &[CBlast4_error]) -> Result<(), CException> {
        let archive = if self.m_IsBl2Seq {
            let mut query_vector = CBlastQueryVector::new();
            let seq_info_src = deref(self.m_SeqInfoSrc.as_ref())?;
            for i in 0..seq_info_src.size()? {
                let ids = seq_info_src.get_id(i as u32)?;
                let id = deref(find_best_choice(&ids, CSeq_id::best_rank_score))?;
                let seq_loc = CSeq_loc::e_Whole(id.clone());
                query_vector.add_query(Arc::new(CBlastSearchQuery::new(Arc::new(seq_loc), self.m_Scope.clone())?));
            }
            let subjects = CObjMgr_QueryFactory::from_query_vector(Arc::new(query_vector))?;
            blast_build_archive_subjects(queries, options_handle, results, &subjects)?
        } else if let Some(search_db) = &self.m_SearchDb {
            // Use only by psi blast, and otherwise 0
            blast_build_archive(queries, options_handle, results, search_db, num_iters)?
        } else {
            if self.m_DbInfo.is_empty() {
                NCBI_THROW!(CException, eUnknown, "Subject or DB info not available");
            }
            let mol_type = if self.m_DbInfo[0].is_protein { EMoleculeType::eBlastDbIsProtein } else { EMoleculeType::eBlastDbIsNucleotide };
            // The names aren't separated in the original.
            let db_list: string = self.m_DbInfo.iter().flat_map(|i| i.name.iter().copied()).collect();
            let sdb = CSearchDatabase::new(&db_list, mol_type);
            blast_build_archive(queries, options_handle, results, &sdb, 0)?
        };
        self.x_print_archive_with_messages(archive, msg)
    }

    /// Writes out the PSSM and results as an "archive" format.
    pub fn write_archive_pssm(&self, pssm: &CPssmWithParameters, options_handle: &CBlastOptionsHandle, results: &CSearchResultSet, num_iters: u32, msg: &[CBlast4_error]) -> Result<(), CException> {
        let archive = blast_build_archive_pssm(pssm, options_handle, results, deref(self.m_SearchDb.as_ref())?, num_iters)?;
        self.x_print_archive_with_messages(archive, msg)
    }

    fn x_print_no_hits_found(&self, results: &CSearchResults) -> Result<(), CException> {
        self.x_out(STR!("\n\n***** ", kNoHitsFound, " *****\n\n\n"));
        self.x_print_one_query_footer(deref(results.get_ancillary_data())?);
        Ok(())
    }

    /// The settings of the display of alignments that are the same for all reports
    fn x_set_up_display(&self, display: &mut CDisplaySeqalign, flags: i32) {
        display.set_db_name(self.m_DbName.clone());
        display.set_db_type(!self.m_DbIsAA);
        display.set_line_len(self.m_LineLength);
        // set the alignment flags
        display.set_align_option(flags);
        if self.m_LongSeqId {
            display.use_long_sequence_ids();
        }
        if self.m_Program == b"blastn" || self.m_Program == b"megablast" {
            display.set_middle_line_style(MiddleLineStyle::eBar);
            display.set_align_type(AlignType::eNuc);
        } else {
            display.set_middle_line_style(MiddleLineStyle::eChar);
            display.set_align_type(AlignType::eProt);
        }
        display.set_master_genetic_code(self.m_QueryGenCode);
        display.set_slave_genetic_code(self.m_DbGenCode);
        display.set_seq_loc_char(SeqLocCharOption::eLowerCase);
    }

    /// Print all alignment information for a single query sequence along with any errors or warnings (errors are deemed
    /// fatal). `itr_num`: iteration number (psiblast), or kNoIteration; `prev_seqids`: sequences found in the previous
    /// round
    pub fn print_one_result_set(&mut self, results: &Rc<CSearchResults>, queries: &CBlastQueryVector, itr_num: u32, prev_seqids: &TSeqIds, is_deltablast_domain_result: bool) -> Result<(), CException> {
        // For remote searches, we don't retrieve the sequence data for the query sequence when initially sending the
        // request to the BLAST server (if it's a GI/accession/TI), so we flush the scope so that it can be retrieved
        // (needed if a self-hit is found) again. This is not applicable if the query sequence(s) are specified as FASTA
        // (will be identified by local IDs).
        if self.m_IsRemoteSearch && !s_has_local_ids(queries) {
            self.reset_scope_history();
        }
        // Used with tabular output to print number of searches formatted at end.
        self.m_QueriesFormatted += 1;

        if s_is_structured(self.m_FormatType) || self.m_FormatType == eSAM {
            return self.x_print_structured_report(results, queries);
        }
        if results.has_errors() {
            err_post(eDiag_Error, &results.get_error_strings());
            return Ok(()); // errors are deemed fatal
        }
        if results.has_warnings() {
            err_post(eDiag_Warning, &results.get_warning_strings());
        }
        if s_is_tabular(self.m_FormatType) {
            return self.x_print_tabular_report(results, itr_num);
        }
        if self.m_FormatType == eTaxFormat {
            self.x_print_tax_report_caption();
            return self.x_print_tax_report(results);
        }

        if is_deltablast_domain_result {
            self.x_out("Results from domain search\n");
        }
        if itr_num != kNoIteration {
            self.x_out(STR!("Results from round ", itr_num.to_string(), "\n"));
        }

        // other output types will need a bioseq handle
        let bhandle = self.x_query_handle(results)?;
        // If we're not able to resolve the query, nothing can be shown.
        let Some(bhandle) = bhandle else {
            let message = STR!("Failed to resolve SeqId: ", deref(results.get_seq_id())?.as_fasta_string());
            err_post(eDiag_Error, &message);
            NCBI_THROW!(CException, eUnknown, message);
        };

        // print the preamble for this query
        self.x_out("\n\n");
        self.x_acknowledge_blast_query(&bhandle, results)?;

        let is_plain_bl2seq = self.m_IsBl2Seq && !self.m_IsDbScan;
        if is_plain_bl2seq {
            self.x_out("\n");
            // FIXME: this might be configurable in the future
            let kBelieveSubject = false;
            let subject = self.x_create_subject_bioseq()?;
            CAlignFormatUtil::acknowledge_blast_subject(&deref(subject.as_ref())?.get_bioseq_core(), Self::kFormatLineLength, &self.m_Outfile, kBelieveSubject, self.m_IsHTML, false)?;
        }

        // quit early if there are no hits
        if !results.has_alignments() {
            return self.x_print_no_hits_found(results);
        }

        let mut aln_set = self.x_aln_set(results);
        if self.m_HitsSortOption > 0 || self.m_HspsSortOption > 0 {
            aln_set = CAlignFormatUtil::sort_seqalign_for_sortable_format(deref(aln_set.as_ref())?, self.m_Program == b"tblastx", self.m_HitsSortOption, self.m_HspsSortOption)?.map(Arc::new);
        }
        let aln_set = deref(aln_set.as_ref())?;

        let kIsGlobal = s_is_global_seq_align(aln_set);
        //-------------------------------------------------
        // print 1-line summaries
        // Also disable when program is rmblastn. At this time we do not want summary bit scores/evalues for this program. -RMH-
        if !is_plain_bl2seq && !(self.m_DisableKAStats || kIsGlobal) {
            self.x_display_deflines(aln_set, itr_num, prev_seqids, 0, -1, -1)?;
        }

        //-------------------------------------------------
        // print the alignments
        self.x_out("\n");
        let masklocs = results.get_masked_query_regions().clone();
        let mut copy_aln_set = CSeq_align_set::default();
        CAlignFormatUtil::prune_seqalign(aln_set, &mut copy_aln_set, self.m_NumAlignments as u32)?;

        let flags = s_set_flags(&self.m_Program, self.m_FormatType, self.m_IsHTML, self.m_ShowGi, is_plain_bl2seq, self.m_DisableKAStats || kIsGlobal);
        let mut display = CDisplaySeqalign::new(&copy_aln_set, &self.m_Scope, Some(&masklocs), None, self.m_MatrixName.as_deref());
        // This is for the num_align in the alignment display, not the number of alignments, which is pruned above.
        let kAlignToShow = 2000000000;
        display.set_num_align_to_show(kAlignToShow);
        self.x_set_up_display(&mut display, flags);
        display.set_subject_masks(&results.get_subject_masks());
        display.display_seqalign(&self.m_Outfile)?;

        // print the ancillary data for this query
        self.x_print_one_query_footer(deref(results.get_ancillary_data())?);
        Ok(())
    }

    /// Prints Tabular report for one query of IgBLAST
    fn x_print_ig_tabular_report(&mut self, results: &CIgBlastResults, clone_info: &mut SClone, fill_clone_info: bool) -> Result<(), CException> {
        let ig_opts = deref(self.m_IgOptions.as_ref())?;
        let aln_set = results.get_seq_align();
        // other output types will need a bioseq handle
        let bhandle = self.x_query_handle(results)?;
        let bhandle = deref(bhandle.as_ref())?;

        // tabular formatting just prints each alignment in turn (plus a header)
        if ![eTabular, eTabularWithComments, eCommaSeparatedValues].contains(&self.m_FormatType) {
            return Ok(());
        }
        let kDelim = if self.m_FormatType == eCommaSeparatedValues { EFieldDelimiter::eComma } else { EFieldDelimiter::eTab };
        let mut tabinfo = CIgBlastTabularInfo::new(&self.m_Outfile, &self.m_CustomOutputFormatSpec, kDelim)?;
        tabinfo.set_parse_local_ids(self.m_BelieveQuery);

        // `ToUpper` changes the name of the program itself, here as in the original.
        self.m_Program.make_ascii_uppercase();
        let str_prog_version = STR!("IG", self.m_Program);
        let subject = self.x_create_subject_bioseq()?;
        let subject = subject.as_ref().map(|bh| bh.get_bioseq_core());
        let subject = subject.as_deref();

        if self.m_IsHTML {
            self.x_out("<html><body><pre>\n");
        }
        if results.has_alignments() {
            let annots = results.get_ig_annotation();
            let aln_set = deref(aln_set.as_deref())?;
            let chain_type = |i: usize| deref(annots.m_ChainType.get(i));
            tabinfo.set_master_fields(deref(aln_set.first())?, &self.m_Scope, chain_type(0)?, &annots.m_ChainTypeToShow, Some(&self.m_ScoringMatrix))?;
            tabinfo.set_ig_annotation(annots, ig_opts, Some(aln_set), &self.m_Scope)?;
            if fill_clone_info {
                s_set_clone_info(&tabinfo, bhandle, clone_info)?;
            }
            tabinfo.print_ig_header(ig_opts, &str_prog_version, &bhandle.get_bioseq_core(), &self.m_DbName, &ig_opts.m_DomainSystem, &results.get_rid(), None, Some(aln_set), subject)?;

            for (j, itr) in aln_set.iter().enumerate() {
                tabinfo.set_ig_fields(itr, &self.m_Scope, chain_type(j + 1)?, &annots.m_ChainTypeToShow, Some(&self.m_ScoringMatrix))?;
                tabinfo.print_ig()?;
            }
        } else {
            tabinfo.print_ig_header(ig_opts, &str_prog_version, &bhandle.get_bioseq_core(), &self.m_DbName, &ig_opts.m_DomainSystem, &results.get_rid(), None, None, subject)?;
        }
        if self.m_IsHTML {
            self.x_out("\n</pre></body></html>\n");
        }
        Ok(())
    }

    /// Prints the line of one query in the AIRR format
    fn x_print_airr_rearrangement(&mut self, results: &CIgBlastResults, clone_info: &mut SClone, fill_clone_info: bool, print_airr_format_header: bool) -> Result<(), CException> {
        let ig_opts = deref(self.m_IgOptions.as_ref())?;
        let aln_set = results.get_seq_align();
        // other output types will need a bioseq handle
        let bhandle = self.x_query_handle(results)?;
        let bhandle = deref(bhandle.as_ref())?;

        let mut tabinfo = CIgBlastTabularInfo::new(&self.m_Outfile, &self.m_CustomOutputFormatSpec, EFieldDelimiter::eTab)?;
        tabinfo.set_parse_local_ids(self.m_BelieveQuery);
        // the name of the program and the subject aren't printed, but both calls have effects
        self.m_Program.make_ascii_uppercase();
        self.x_create_subject_bioseq()?;

        let mut annots = None;
        if results.has_alignments() {
            let annotation = results.get_ig_annotation();
            annots = Some(annotation);
            tabinfo.set_ig_annotation(annotation, ig_opts, aln_set.as_deref(), &self.m_Scope)?;
            if fill_clone_info {
                s_set_clone_info(&tabinfo, bhandle, clone_info)?;
            }
        }
        tabinfo.set_airr_format_data(&self.m_Scope, annots, bhandle, aln_set.as_deref(), ig_opts)?;
        tabinfo.print_airr_rearrangement(print_airr_format_header, ig_opts);
        Ok(())
    }

    /// `PrintOneResultSet` for IgBLAST. `clone_info`: gets the rearrangement if `fill_clone_info`; `index`: position of
    /// the result, for HTML
    pub fn print_one_ig_result_set(&mut self, results: &mut CIgBlastResults, queries: &CBlastQueryVector, clone_info: &mut SClone, fill_clone_info: bool, print_airr_format_header: bool, index: i32) -> Result<(), CException> {
        clone_info.na.clear();
        clone_info.aa.clear();

        // For remote searches, we don't retrieve the sequence data for the query sequence when initially sending the
        // request to the BLAST server (if it's a GI/accession/TI), so we flush the scope so that it can be retrieved
        // (needed if a self-hit is found) again. This is not applicable if the query sequence(s) are specified as FASTA
        // (will be identified by local IDs).
        if self.m_IsRemoteSearch && !s_has_local_ids(queries) {
            self.reset_scope_history();
        }
        // Used with tabular output to print number of searches formatted at end.
        self.m_QueriesFormatted += 1;

        if s_is_structured(self.m_FormatType) {
            return self.x_print_structured_report(results, queries);
        }
        if results.has_errors() {
            err_post(eDiag_Error, &results.get_error_strings());
            return Ok(()); // errors are deemed fatal
        }
        if results.has_warnings() {
            err_post(eDiag_Warning, &results.get_warning_strings());
        }

        if results.get_ig_annotation().m_MinusStrand {
            self.x_reverse_query(results)?;
        }
        // set j domain
        let annots_edit = results.set_ig_annotation();
        if annots_edit.m_JDomain[1] > 0 && annots_edit.m_DomainInfo[9] > 0 && annots_edit.m_JDomain[1] > annots_edit.m_DomainInfo[9] {
            annots_edit.m_JDomain[0] = annots_edit.m_DomainInfo[9] + 1;
            // fwr4
            if annots_edit.m_JDomain[3] > 0 {
                annots_edit.m_JDomain[2] = annots_edit.m_JDomain[1] + 1;
            }
        }
        let results = &*results;

        if [eTabular, eTabularWithComments, eCommaSeparatedValues].contains(&self.m_FormatType) {
            self.m_FormatType = eTabularWithComments;
            return self.x_print_ig_tabular_report(results, clone_info, fill_clone_info);
        }
        if self.m_FormatType == eAirrRearrangement {
            if self.m_Program == b"blastn" || self.m_Program == b"BLASTN" {
                return self.x_print_airr_rearrangement(results, clone_info, fill_clone_info, print_airr_format_header);
            }
            self.x_out("The AIRR format is only available for nucleotide sequence search\n");
            return Ok(());
        }
        if self.m_FormatType == eTaxFormat {
            self.x_print_tax_report_caption();
            return self.x_print_tax_report(results);
        }
        if self.m_IsHTML {
            NCBI_THROW!(CException, eUnknown, "HTML output of IgBLAST alignments is not translated");
        }

        // other output types will need a bioseq handle
        // If there is none, we're not able to get the query, most likely a bug
        let bhandle = self.x_query_handle(results)?;
        let bhandle = deref(bhandle.as_ref())?;

        // print the preamble for this query
        self.x_out("\n\n");
        self.x_acknowledge_blast_query(bhandle, results)?;

        // quit early if there are no hits
        if !results.has_alignments() {
            return self.x_print_no_hits_found(results);
        }
        let aln_set = self.x_aln_set(results);
        let aln_set = deref(aln_set.as_deref())?;
        let num_actual = results.m_NumActualV + results.m_NumActualD + results.m_NumActualJ + results.m_NumActualC;

        //-------------------------------------------------
        // print 1-line summaries
        if !self.m_IsBl2Seq {
            self.x_display_deflines(aln_set, kNoIteration, &TSeqIds::new(), num_actual, index, 100)?;
        }

        //-------------------------------------------------
        // print the alignments
        self.x_out("\n");
        let ig_opts = deref(self.m_IgOptions.as_ref())?;
        let kDelim = if self.m_FormatType == eCommaSeparatedValues { EFieldDelimiter::eComma } else { EFieldDelimiter::eTab };
        let mut tabinfo = CIgBlastTabularInfo::new(&self.m_Outfile, &self.m_CustomOutputFormatSpec, kDelim)?;
        tabinfo.set_parse_local_ids(self.m_BelieveQuery);

        // print the master alignment
        let annots = results.get_ig_annotation();
        let front = deref(aln_set.first())?;
        tabinfo.set_master_fields(front, &self.m_Scope, deref(annots.m_ChainType.first())?, &annots.m_ChainTypeToShow, Some(&self.m_ScoringMatrix))?;
        tabinfo.set_ig_annotation(annots, ig_opts, Some(aln_set), &self.m_Scope)?;
        if fill_clone_info {
            s_set_clone_info(&tabinfo, bhandle, clone_info)?;
        }
        self.x_out(STR!("Domain classification requested: ", ig_opts.m_DomainSystem, "\n\n"));
        tabinfo.print_master_align(ig_opts, "");

        let masklocs = results.get_masked_query_regions().clone();
        let mut flags = CDisplaySeqalign::eMergeAlign
            | CDisplaySeqalign::eShowIdentity
            | CDisplaySeqalign::eNewTargetWindow
            | CDisplaySeqalign::eShowEndGaps
            | CDisplaySeqalign::eShowAlignStatsForMultiAlignView;
        if self.m_FormatType == eFlatQueryAnchoredNoIdentities {
            flags &= !CDisplaySeqalign::eShowIdentity;
        }

        const kabat_domain_name: [&str; 8] = ["FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3", "FR4", "C region"];
        const imgt_domain_name: [&str; 8] = ["FR1-IMGT", "CDR1-IMGT", "FR2-IMGT", "CDR2-IMGT", "FR3-IMGT", "CDR3-IMGT", "FR4-IMGT", "C region"];
        let domain_name = if ig_opts.m_DomainSystem == b"kabat" { kabat_domain_name } else { imgt_domain_name };
        let new_domain = |start: i32, stop: i32, subject_id: CSeq_id, subject_start: i32, subject_stop: i32, name: usize| -> Result<DomainInfo, CException> {
            let interval = |id: CSeq_id, from: i32, to: i32| CSeq_interval { id, from: from as TSeqPos, to: to as TSeqPos, ..Default::default() };
            Ok(DomainInfo {
                seqloc: interval(front.get_seq_id(0)?.clone(), start, stop),
                domain_name: domain_name[name].into(),
                subject_seqloc: interval(subject_id, subject_start, subject_stop),
                is_subject_start_valid: subject_start > 0,
                is_subject_stop_valid: subject_stop > 0,
            })
        };
        let mut domain = Vec::new();
        for i in (0..9).step_by(2) {
            if annots.m_DomainInfo[i] >= 0 {
                domain.push(new_domain(
                    annots.m_DomainInfo[i], annots.m_DomainInfo[i + 1],
                    front.get_seq_id(1)?.clone(), annots.m_DomainInfo_S[i], annots.m_DomainInfo_S[i + 1],
                    i / 2,
                )?);
            }
        }
        // J domain
        let j_domain = &annots.m_JDomain;
        // cdr3
        if j_domain[0] > 0 && j_domain[1] > 0 {
            domain.push(new_domain(j_domain[0], j_domain[1], CSeq_id::default(), -1, -1, 5)?);
        }
        // fwr4
        if j_domain[2] > 0 && j_domain[3] > 0 {
            domain.push(new_domain(j_domain[2], j_domain[3], CSeq_id::default(), -1, -1, 6)?);
        }
        // C region
        let c_domain = &annots.m_CDomain;
        if c_domain[0] > 0 && c_domain[1] > 0 && j_domain[2] > 0 && j_domain[3] > 0 {
            domain.push(new_domain(c_domain[0], c_domain[1], CSeq_id::default(), -1, -1, 7)?);
        }

        let chain_type_list: Vec<string> = annots.m_ChainType.iter().map(|c| if c == b"N/A" { string::new() } else { c.clone() }).collect();

        let mut display = CDisplaySeqalign::new(aln_set, &self.m_Scope, Some(&masklocs), None, self.m_MatrixName.as_deref());
        let mut num_align_to_show = num_actual;
        if self.m_DbName != *deref(ig_opts.m_Db[0].as_ref())?.get_database_name() {
            num_align_to_show += self.m_NumAlignments;
        }
        display.set_num_align_to_show(num_align_to_show);
        display.set_master_domain(&domain);
        display.set_db_name(self.m_DbName.clone());
        display.set_db_type(!self.m_DbIsAA);
        display.set_line_len(90);
        if self.m_LongSeqId {
            display.use_long_sequence_ids();
        }
        if annots.m_FrameInfo[0] >= 0 && ig_opts.m_Translate {
            display.set_translated_frame_for_local_seq(match annots.m_FrameInfo[0] % 3 {
                0 => TranslatedFrameForLocalSeq::eFirst,
                1 => TranslatedFrameForLocalSeq::eSecond,
                _ => TranslatedFrameForLocalSeq::eThird,
            });
            flags |= CDisplaySeqalign::eShowTranslationForLocalSeq;
        }
        flags |= CDisplaySeqalign::eShowSequencePropertyLabel;
        display.set_sequence_property_label(&chain_type_list);
        // set the alignment flags
        display.set_align_option(flags);
        display.set_align_type(if self.m_Program == b"blastn" || self.m_Program == b"BLASTN" { AlignType::eNuc } else { AlignType::eProt });
        display.set_master_genetic_code(self.m_QueryGenCode);
        display.set_slave_genetic_code(self.m_DbGenCode);
        display.set_seq_loc_char(SeqLocCharOption::eLowerCase);
        display.set_subject_masks(&results.get_subject_masks());
        self.x_out("\nAlignments\n");
        display.display_seqalign(&self.m_Outfile)?;

        // print the ancillary data for this query
        self.x_print_one_query_footer(deref(results.get_ancillary_data())?);
        Ok(())
    }

    /// Replaces a query, whose hits are on its minus strand, by its reverse complement
    fn x_reverse_query(&self, results: &mut CIgBlastResults) -> Result<(), CException> {
        if !results.has_alignments() {
            return Ok(());
        }
        // create a temporary seq_id
        let qid = deref(results.get_seq_id())?.clone();
        let new_id = STR!(qid.as_fasta_string(), "_reversed");

        // create a bioseq
        let q_bh = self.m_Scope.get_bioseq_handle(&qid)?;
        let q_bh = deref(q_bh.as_ref())?;
        let len = q_bh.get_bioseq_length()? as i32;
        let whole = |id: CSeq_id, strand| CSeq_interval { id, from: 0, to: (len - 1) as TSeqPos, strand: Some(strand), ..Default::default() };
        let loc = whole(qid.clone(), eNa_strand_minus);
        // `CBioseq(loc, str_id)`
        let new_qid = CSeq_id::e_Local(CObject_id::e_Str(new_id));
        let mut q_new = CBioseq {
            id: vec![new_qid.clone()],
            inst: CSeq_inst {
                repr: CSeq_inst::eRepr_const,
                mol: CSeq_inst::eMol_other,
                ext: Some(CSeq_ext::e_Delta(CDelta_ext(vec![CDelta_seq::e_Loc(CSeq_loc::e_Int(loc.clone()))]))),
                ..Default::default()
            },
            ..Default::default()
        };
        // The original adds the title after the sequence is in the scope.
        if matches!(qid, CSeq_id::e_Local(_)) {
            let title = generate_defline(q_bh, 0)?;
            if !title.is_empty() {
                let title = if self.m_FormatType != eAirrRearrangement { STR!("reversed|", title) } else { title };
                q_new.descr = Some(CSeq_descr(vec![CSeqdesc::e_Title(title)]));
            }
        }
        self.m_Scope.add_bioseq(&Arc::new(q_new), CObjectManager::kPriority_Default)?;

        // set up the mapping
        let new_loc = whole(new_qid, eNa_strand_plus);
        let mut mapper = CSeq_loc_Mapper_Base::new(&loc, &new_loc);

        // replace the alignment with the new query
        let mut align_set = CSeq_align_set::default();
        for align in deref(results.get_seq_align())?.iter() {
            align_set.push(Arc::new(map_align(align, 0, &mut mapper)?));
        }
        *deref(results.set_seq_align())? = align_set;

        // reverse IgAnnotations
        let annots = results.set_ig_annotation();
        for i in (0..6).step_by(2) {
            let start = annots.m_GeneInfo[i];
            if start >= 0 {
                annots.m_GeneInfo[i] = len - annots.m_GeneInfo[i + 1];
                annots.m_GeneInfo[i + 1] = len - start;
            }
        }
        for pos in &mut annots.m_DomainInfo {
            if *pos >= 0 {
                *pos = (len - 1 - *pos).max(0);
            }
        }
        for pos in &mut annots.m_FrameInfo {
            if *pos >= 0 {
                *pos = len - 1 - *pos;
            }
        }
        Ok(())
    }

    /// Print all alignment information for aa PHI-BLAST run. any errors or warnings (errors are deemed fatal)
    pub fn print_phi_result(&mut self, result_set: &CSearchResultSet, queries: &CBlastQueryVector, itr_num: u32, prev_seqids: &TSeqIds) -> Result<(), CException> {
        // For remote searches, see print_one_result_set.
        if self.m_IsRemoteSearch && !s_has_local_ids(queries) {
            self.reset_scope_history();
        }
        if s_is_structured(self.m_FormatType) {
            for result in result_set.iter() {
                self.x_print_structured_report(result, queries)?;
            }
            return Ok(());
        }
        for result in result_set.iter() {
            if result.has_errors() {
                self.x_out(STR!("\n", result.get_error_strings(), "\n"));
                return Ok(()); // errors are deemed fatal
            }
            if result.has_warnings() {
                self.x_out(STR!("\n", result.get_warning_strings(), "\n"));
            }
        }
        if s_is_tabular(self.m_FormatType) {
            for result in result_set.iter() {
                self.x_print_tabular_report(result, itr_num)?;
            }
            return Ok(());
        }
        if self.m_FormatType == eTaxFormat {
            self.x_print_tax_report_caption();
            for result in result_set.iter() {
                self.x_print_tax_report(result)?;
            }
            return Ok(());
        }

        let first_results = result_set.at(0);
        if itr_num != kNoIteration {
            self.x_out(STR!("Results from round ", itr_num.to_string(), "\n"));
        }
        let bhandle = self.x_query_handle(first_results)?;

        // print the preamble for this query
        self.x_out("\n\n");
        self.x_acknowledge_blast_query(deref(bhandle.as_ref())?, first_results)?;

        let phi_query_info = unsafe { first_results.get_phi_query_info().as_ref() };
        let occurrences = phi_query_info.map_or(&[][..], |info| if info.num_patterns > 0 { unsafe { std::slice::from_raw_parts(info.occurrences, info.num_patterns as usize) } } else { &[] });
        if let Some(info) = phi_query_info {
            let offsets: Vec<i32> = occurrences.iter().map(|o| o.offset).collect();
            let pattern = unsafe { CStr::from_ptr(info.pattern) }.to_bytes();
            CAlignFormatUtil::print_phi_info(info.num_patterns, pattern, info.probability, &offsets, &self.m_Outfile);
        }

        // quit early if there are no hits
        if !first_results.has_alignments() {
            return self.x_print_no_hits_found(first_results);
        }

        for result in result_set.iter() {
            let aln_set = result.get_seq_align();
            self.x_display_deflines(deref(aln_set.as_ref())?, itr_num, prev_seqids, 0, -1, -1)?;
        }

        //-------------------------------------------------
        // print the alignments
        self.x_out("\n");
        let flags = s_set_flags(&self.m_Program, self.m_FormatType, self.m_IsHTML, self.m_ShowGi, self.m_IsBl2Seq && !self.m_IsDbScan, false);
        for (index, occurrence) in occurrences.iter().enumerate() {
            let result = result_set.at(index);
            let from = occurrence.offset as TSeqPos;
            let to = (occurrence.offset + occurrence.length - 1) as TSeqPos;
            let phiblast_pattern = [FeatureInfo {
                seqloc: CSeq_loc::from_interval(deref(result.get_seq_id())?, from, to, eNa_strand_unknown),
                feature_char: b'*',
                feature_id: b"pattern".to_vec(),
            }];
            self.x_out(STR!("\nSignificant alignments for pattern occurrence ", (index + 1).to_string(), " at position ", (1 + occurrence.offset).to_string(), "\n\n"));
            let masklocs = result.get_masked_query_regions().clone();
            let aln_set = result.get_seq_align();
            let mut copy_aln_set = CSeq_align_set::default();
            CAlignFormatUtil::prune_seqalign(deref(aln_set.as_ref())?, &mut copy_aln_set, self.m_NumAlignments as u32)?;
            let mut display = CDisplaySeqalign::new(&copy_aln_set, &self.m_Scope, Some(&masklocs), Some(&phiblast_pattern), self.m_MatrixName.as_deref());
            self.x_set_up_display(&mut display, flags);
            display.display_seqalign(&self.m_Outfile)?;
            self.x_out("\n");
        }

        // print the ancillary data for this query
        self.x_print_one_query_footer(deref(first_results.get_ancillary_data())?);
        Ok(())
    }

    /// Print the footer of the blast report
    pub fn print_epilog(&mut self, options: &CBlastOptions) -> Result<(), CException> {
        if s_is_xml2_or_json(self.m_FormatType) {
            if !self.m_AccumulatedResults.empty() {
                self.x_write_accumulated_xml2()?;
            }
            if self.m_FormatType == eXml2 || self.m_FormatType == eXml2_S {
                self.x_generate_xml2_master_file();
            } else {
                self.x_generate_json_master_file();
            }
            return Ok(());
        }
        if self.m_FormatType == eTabularWithComments {
            let tabinfo = CBlastTabularInfo::new(&self.m_Outfile, &self.m_CustomOutputFormatSpec, EFieldDelimiter::eTab, false)?;
            tabinfo.print_num_processed(self.m_QueriesFormatted);
            return Ok(());
        } else if self.m_FormatType >= eTabular {
            return Ok(()); // No footer for these.
        }
        // XML can be formatted all at once, or in parts: this is the end
        if self.m_FormatType == eXml {
            self.x_out(STR!(self.m_BlastXMLIncremental.m_SerialXmlEnd, "\n"));
            self.m_AccumulatedResults.clear();
            self.m_AccumulatedQueries.clear();
            return Ok(());
        }

        self.x_out("\n\n");
        if self.m_Program == b"deltablast" && !self.m_DomainDbInfo.is_empty() {
            self.x_out("Conserved Domain");
            self.x_print_db_report(&self.m_DomainDbInfo, false)?;
        }
        if !self.m_IsBl2Seq || self.m_IsDbScan {
            self.x_print_db_report(&self.m_DbInfo, false)?;
        }

        let is_blastn = self.m_Program == b"blastn" || self.m_Program == b"megablast";
        if is_blastn {
            self.x_out(STR!("\n\nMatrix: blastn matrix ", options.get_match_reward().to_string(), " ", options.get_mismatch_penalty().to_string(), "\n"));
        } else {
            self.x_out(STR!("\n\nMatrix: ", options.get_matrix_name().unwrap_or_default().to_bytes(), "\n"));
        }
        if options.get_gapped_mode() {
            let mut gap_extension = options.get_gap_extension_cost() as f64;
            if is_blastn && options.get_gap_extension_cost() == 0 {
                // Formula from PMID 10890397 applies if both gap values are zero.
                gap_extension = (-2 * options.get_mismatch_penalty() + options.get_match_reward()) as f64;
                gap_extension /= 2.0;
            }
            self.x_out(STR!("Gap Penalties: Existence: ", options.get_gap_opening_cost().to_string(), ", Extension: ", ostream_double(gap_extension), "\n"));
        }
        if options.get_word_threshold() != 0. {
            self.x_out(STR!("Neighboring words threshold: ", ostream_double(options.get_word_threshold()), "\n"));
        }
        if options.get_window_size() != 0 {
            self.x_out(STR!("Window for multiple hits: ", options.get_window_size().to_string(), "\n"));
        }
        if self.m_IsHTML {
            self.x_out(STR!(kHTML_Suffix, "\n"));
        }
        Ok(())
    }

    /// Resets the scope history for some output formats.
    ///
    /// This method helps in reducing memory usage. It should be called after every query, or after every few.
    pub fn reset_scope_history(&self) {
        // Do not reset the scope for BLAST2Sequences or else we'll loose the sequence data! (see x_create_subject_bioseq)
        if self.m_IsBl2Seq {
            return;
        }
        // Our current XML/ASN.1 libraries do not have provisions for incremental object input/output, so with XML output
        // format we need to accumulate the whole document before writing any data. This means that XML output requires
        // more memory than other output formats.
        if self.m_FormatType != eXml {
            self.m_Scope.reset_data_and_history();
        }
    }

    fn x_write_xml2(&mut self, report_data: &CCmdLineBlastXML2ReportData, count: &mut i32) -> Result<(), CException> {
        if self.m_FormatType == eXml2_S {
            blast_xml2_format_report(report_data, &self.m_Outfile);
        } else if self.m_FormatType == eJson_S {
            *count += 1;
            if *count > 1 {
                self.x_out(",\n");
            }
            blast_json_format_report(report_data, &self.m_Outfile);
        } else {
            *count += 1;
            let is_xml = self.m_FormatType == eXml2;
            let file_name = STR!(s_get_base_name(&self.m_BaseFile, is_xml, true), "_", count.to_string(), if is_xml { ".xml" } else { ".json" });
            if is_xml {
                blast_xml2_format_report_file(report_data, &file_name)?;
            } else {
                blast_json_format_report_file(report_data, &file_name)?;
            }
        }
        Ok(())
    }

    /// Writes the results of a query: `query` may be missing, which then is an error, as in the original
    fn x_write_xml2_results(&mut self, query: Option<&Arc<CBlastSearchQuery>>, results: &[Rc<CSearchResults>]) -> Result<(), CException> {
        let query = deref(query)?.clone();
        let options = self.m_Options.clone();
        let mut count = self.m_XMLFileCount;
        let report_data = {
            let subjects = if self.m_IsBl2Seq { ESubjects::eSubjects(&**deref(self.m_SeqInfoSrc.as_ref())?) } else { ESubjects::eDbs(&self.m_DbInfo) };
            CCmdLineBlastXML2ReportData::new(&query, results, &options, &self.m_Scope, subjects)?
        };
        let result = self.x_write_xml2(&report_data, &mut count);
        self.m_XMLFileCount = count;
        result
    }

    /// Writes the accumulated results of a query, and clears them
    fn x_write_accumulated_xml2(&mut self) -> Result<(), CException> {
        if self.m_IsBl2Seq || self.m_IsIterative {
            let query = self.m_AccumulatedQueries.iter().next().cloned();
            let results: Vec<Rc<CSearchResults>> = self.m_AccumulatedResults.iter().cloned().collect();
            self.x_write_xml2_results(query.as_ref(), &results)?;
        }
        self.m_AccumulatedResults.clear();
        self.m_AccumulatedQueries.clear();
        Ok(())
    }

    fn x_print_xml2_report(&mut self, results: &Rc<CSearchResults>, queries: &CBlastQueryVector) -> Result<(), CException> {
        results.trim_seq_align(self.m_HitlistSize as usize)?;
        if self.m_IsIterative || self.m_IsBl2Seq {
            if !self.m_AccumulatedResults.empty() {
                let query_id = deref(results.get_seq_id())?;
                if deref(self.m_AccumulatedResults.at(0).get_seq_id())?.r#match(query_id) {
                    self.m_AccumulatedResults.push_back(results.clone());
                    return Ok(());
                }
                self.x_write_accumulated_xml2()?;
            }
            debug_assert!(self.m_AccumulatedQueries.size() == 0);
            self.m_AccumulatedResults.push_back(results.clone());
            self.x_accumulate_query(results, queries)
        } else {
            let q = Self::x_find_query(results, queries)?;
            self.x_write_xml2_results(q.as_ref(), std::slice::from_ref(results))
        }
    }

    fn x_generate_xml2_master_file(&self) {
        if self.m_FormatType == eXml2_S {
            self.x_out("</BlastXML2>\n");
            return;
        }
        self.x_out(
            "<?xml version=\"1.0\"?>\n<BlastXML2\n\
            xmlns=\"http://www.ncbi.nlm.nih.gov\"\n\
            xmlns:xi=\"http://www.w3.org/2003/XInclude\"\n\
            xmlns:xs=\"http://www.w3.org/2001/XMLSchema-instance\"\n\
            xs:schemaLocation=\"http://www.ncbi.nlm.nih.gov http://www.ncbi.nlm.nih.gov/data_specs/schema_alt/NCBI_BlastOutput2.xsd\">\n",
        );
        let base = s_get_base_name(&self.m_BaseFile, true, false);
        for i in 1..=self.m_XMLFileCount {
            self.x_out(STR!("\t<xi:include href=\"", base, "_", i.to_string(), ".xml\"/>\n"));
        }
        self.x_out("</BlastXML2>\n");
    }

    fn x_generate_json_master_file(&self) {
        if self.m_FormatType == eJson_S {
            self.x_out("]\n}\n");
            return;
        }
        self.x_out("{\n\t\"BlastJSON\": [\n");
        // The original removes the extension ".xml", not ".json".
        let base = s_get_base_name(&self.m_BaseFile, true, false);
        for i in 1..=self.m_XMLFileCount {
            self.x_out(STR!("\t\t{\"File\": \"", base, "_", i.to_string(), ".json\" }"));
            if i != self.m_XMLFileCount {
                self.x_out(",");
            }
            self.x_out("\n");
        }
        self.x_out("\t]\n}");
    }

    fn x_init_sam_formatter(&mut self) -> Result<(), CException> {
        if self.m_FormatType != eSAM {
            return Ok(());
        }
        let pg = SProgramInfo { m_id: b"0".to_vec(), m_version: blast_version_print(), m_cmd_line: self.m_Cmdline.clone(), m_desc: string::new(), m_name: self.m_Program.clone() };
        self.m_SamFormatter = Some(CBlast_SAM_Formatter::new(&self.m_Outfile, &self.m_Scope, &self.m_CustomOutputFormatSpec, &pg)?);
        Ok(())
    }

    /// Adds what was searched to the usage report, which this port never sends.
    pub fn log_blast_search_info(&self, report: &mut CBlastUsageReport) -> Result<(), CException> {
        if !report.is_enabled() {
            return Ok(());
        }
        use EUsageParams::*;
        report.add_param(eProgram, &self.m_Program);
        report.add_param(eEvalueThreshold, &self.m_Options.get_evalue_threshold());
        report.add_param(eHitListSize, &self.m_Options.get_hitlist_size());
        report.add_param(eOutputFmt, &self.m_FormatType);
        if s_set_comp_based_stats(self.m_Options.get_program()) {
            report.add_param(eCompBasedStats, &(self.m_Options.get_composition_based_stats() as i32));
        }
        let num_seqs: i32 = self.m_DbInfo.iter().fold(0, |sum, i| sum.wrapping_add(i.number_seqs));
        if self.m_IsBl2Seq {
            // "true" in the original, which C++ takes for a bool
            report.add_param(eBl2seq, &true);
            if self.m_IsDbScan {
                report.add_param(eNumSubjects, &num_seqs);
                report.add_param(eSubjectsLength, &self.get_db_total_length());
            } else if let Some(seq_info_src) = &self.m_SeqInfoSrc {
                let size = seq_info_src.size()?;
                report.add_param(eNumSubjects, &(size as i32));
                let mut total_subj_length = 0i32;
                for i in 0..size {
                    total_subj_length = total_subj_length.wrapping_add(seq_info_src.get_length(i as u32)? as i32);
                }
                report.add_param(eSubjectsLength, &total_subj_length);
            }
            return Ok(());
        }
        let (dir, _, _) = CDirEntry::split_path(&self.m_DbName);
        let mut db_name = self.m_DbName[dir.len()..].to_vec();
        if db_name.len() > 500 {
            db_name.truncate(500);
            db_name.truncate(db_name.trim_ascii_end().len());
        }
        report.add_param(eDBName, &db_name);
        report.add_param(eDBLength, &self.get_db_total_length());
        report.add_param(eDBNumSeqs, &num_seqs);
        report.add_param(eDBDate, &self.m_DbInfo[0].date);
        if let Some(search_db) = &self.m_SearchDb {
            let lists = [
                (search_db.get_gi_list(), [eGIList, eSeqIdList, eTaxIdList, eIPGList]),
                (search_db.get_negative_gi_list(), [eNegGIList, eNegSeqIdList, eNegTaxIdList, eNegIPGList]),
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
        }
        Ok(())
    }
}

impl Drop for CBlastFormat {
    fn drop(&mut self) {
        // The SAM formatter writes when it is dropped.
        self.m_SamFormatter = None;
        self.m_Outfile.flush();
    }
}
