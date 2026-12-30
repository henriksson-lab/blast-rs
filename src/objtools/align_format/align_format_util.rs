//! objtools/align_format/align_format_util: scores, ids, links, sorting and text for reports.
//!
//! Left out: the link-out database, which no program opens, with its links; links
//! that only templates of web pages use (`GetCustomLinksList`, `GetSeqLinksList`, `GetFASTALinkURL`,
//! `GetAlignedRegionsURL`) or only IgBLAST (`GetFullIDLink`); all that takes a CGI request; filters (`FilterSeqalignBy...`,
//! `LimitSeqalignByHsps`, `ExtractQuerySeqAlign`, `ExtractSeqAlignForSeqList`) and other functions that the programs
//! never call. `GetAlnScores` returns the scores, and `GetDisplayIds` what it finds, in a struct.
use crate::serial::CUnassignedMember;
use crate::algo::blast::core::blast_stat::Blast_GumbelBlk;
use crate::corelib::ncbi_param::get_env;
use crate::corelib::ncbiapp::CNcbiApplicationAPI;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::CFile;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbireg::CNcbiRegistry;
use crate::corelib::ncbistr::{NStr, isspace};
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::ncbitime::{CTime, kDefaultFormatTime};
use crate::corelib::ncbiutil::{find_best_choice, std_list_sort};
use crate::corelib::string;
use crate::html::htmlhelper::html_encode;
use crate::objects::seqloc::seq_id::*;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::scope::CScope;
use crate::objmgr::seqdesc_ci::seqdesc_ci;
use crate::objtools::alnmgr::alnmap::*;
use crate::objtools::blast::seqdb_reader::r#impl::seqdbvol::extract_blast_defline;
use crate::objtools::blast::seqdb_reader::seqdb::*;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use crate::objtools::blast::services::blast_services::CBlastServices;
use crate::serial::CInvalidChoiceSelection;
use crate::util::math::matrix::CNcbiMatrix;
use crate::util::range::CRange;
use crate::util::range_coll::CRangeCollection;
use crate::util::tables::raw_scoremat::*;
use crate::{NCBI_THROW, STR};
use std::borrow::Cow;
use std::cell::RefCell;
use std::ffi::{CStr, OsStr};
use std::os::unix::ffi::OsStrExt;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::{Arc, Mutex, RwLock};

/// This class contains misc functions for displaying BLAST results.
pub struct CAlignFormatUtil;

/// kMapTagToURL - maps tags with URLs, containing the string <@protocol@> that needs to be replaced
#[rustfmt::skip]
const kMapTagToURL: &[(&str, &str)] = &[
    ("BL2SEQ_WBLAST_CGI", "<@protocol@>//www.ncbi.nlm.nih.gov/blast/bl2seq/wblast2.cgi"),
    ("CBLAST_CGI", "<@protocol@>//www.ncbi.nlm.nih.gov/Structure/cblast/cblast.cgi"),
    ("DOWNLOAD_CGI", "/blast/dumpgnl.cgi"),
    ("ENTREZ_QUERY_CGI", "<@protocol@>//www.ncbi.nlm.nih.gov/entrez/query.fcgi"),
    ("ENTREZ_SITES_CGI", "<@protocol@>//www.ncbi.nlm.nih.gov/sites/entrez"),
    ("ENTREZ_SUBSEQ_TM", "<@protocol@>//www.ncbi.nlm.nih.gov/<@db@>/<@gi@>?report=gbwithparts&from=<@from@>&to=<@to@>&RID=<@rid@>"),
    ("ENTREZ_TM", "<@protocol@>//www.ncbi.nlm.nih.gov/<@db@>/<@acc@>?report=genbank&log$=<@log@>&blast_rank=<@blast_rank@>&RID=<@rid@>"),
    ("ENTREZ_VIEWER_CGI", "<@protocol@>//www.ncbi.nlm.nih.gov/entrez/viewer.fcgi"),
    ("GENE_INFO", "<@protocol@>//www.ncbi.nlm.nih.gov/sites/entrez?db=gene&cmd=search&term=%d&RID=%s&log$=geneexplicit%s&blast_rank=%d"),
    ("MAP_SEARCH_CGI", "<@protocol@>//www.ncbi.nlm.nih.gov/mapview/map_search.cgi"),
    ("MAPVIEWER_CGI", "https://www.ncbi.nlm.nih.gov/mapview/maps.cgi?maps=blast_set"),
    ("SEQVIEW_URL", "https://www.ncbi.nlm.nih.gov/<@dbtype@>/<@seqid@>?report=graph&rid=<@rid@>[<@seqid@>]&"),
    ("SEQVIEW_URL_NON_GI", "https://www.ncbi.nlm.nih.gov/projects/sviewer/?RID=<@rid@>&id=<@firstSeqID@>&"),
    ("TRACE_CGI", "<@protocol@>//www.ncbi.nlm.nih.gov/Traces/trace.cgi"),
    ("TREEVIEW_CGI", "<@protocol@>//www.ncbi.nlm.nih.gov/blast/treeview/blast_tree_view.cgi"),
    ("WGS", "<@protocol@>//www.ncbi.nlm.nih.gov/nuccore/<@wgsacc@>"),
];

/// kMapTagToHTML maps tags with html contaning various links
#[rustfmt::skip]
const kMapTagToHTML: &[(&str, &str)] = &[
    ("BIOASSAY_NUC", "<a href=\"https://www.ncbi.nlm.nih.gov/entrez?db=pcassay&term=<@gi@>[RNATargetGI]&RID=<@rid@>&log$=pcassay<@log@>&blast_rank=<@blast_rank@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("BIOASSAY_PROT", "<a href=\"https://www.ncbi.nlm.nih.gov/entrez?db=pcassay&term=<@gi@>[PigGI]&RID=<@rid@>&log$=pcassay<@log@>&blast_rank=<@blast_rank@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("BIOASSAY_IMG", "<img border=0 height=16 width=16 src=\"images/Bioassay.gif\" alt=\"PubChem BioAssay Info linked to <@label@>\">"),
    ("BIOASSAY_DISPL", "<div><@lnk@>-<span class=\"rlLink\">bioactivity screening</span></div>"),
    ("GENE", "<a class=\"gene\" term=\"<@uid@>\" href=\"https://www.ncbi.nlm.nih.gov/gene?<@termParam@>RID=<@rid@>&log$=gene<@log@>&blast_rank=<@blast_rank@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a><input type=\"hidden\" value=\"<@label@>\" />"),
    ("GENE_IMG", "<img border=0 height=16 width=16 src=\"images/G.gif\" alt=\"Gene info linked to <@label@>\">"),
    ("GENE_DISPL", "<div><@lnk@>-<span class=\"rlLink\">associated gene details</span></div>"),
    ("GENE_TERM", "term=<@label@><@uid@>&"),
    ("GENOME_DATA_VIEWER_NUC", "<span class=\"adNew\">New</span><a href=\"https://www.ncbi.nlm.nih.gov/genome/gdv/browser/?context=blast&id=<@label@>&alignid=<@queryID@>&from=<@from@>&to=<@to@>&rid=<@rid@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("GENOME_DATA_VIEWER_PROT", "<span class=\"adNew\">New</span><a href=\"https://www.ncbi.nlm.nih.gov/genome/gdv/browser/?context=Protein&acc=<@label@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("GENOME_DATA_VIEWER_TRANSCR", "<span class=\"adNew\">New</span><a href=\"https://www.ncbi.nlm.nih.gov/genome/gdv/browser/?context=nucleotide&acc=<@label@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("GENOME_DATA_VIEWER_IMG", "<div class=\"gdv\">V</div>"),
    ("GENOME_DATA_VIEWER_DISPL", "<div><@lnk@>-<span class=\"rlLink\">aligned genomic context</span></div>"),
    ("GEO", "<a href=\"https://www.ncbi.nlm.nih.gov/geoprofiles/?term=genbank[Platform+Reporter+Type]+AND+<@label@>[Reporter+Identifier]&RID=<@rid@>&log$=geo<@log@>&blast_rank=<@blast_rank@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("GEO_IMG", "<img border=0 height=16 width=16 src=\"images/E.gif\" alt=\"GEO profiles info linked to <@label@>\">"),
    ("GEO_DISPL", "<div><@lnk@>-<span class=\"rlLink\">microarray expression data</span></div>"),
    ("MAPVIEWER", "<a href=\"https://www.ncbi.nlm.nih.gov/mapview/map_search.cgi?direct=on&gbgi=<@gi@>&THE_BLAST_RID=<@rid@>&log$=map<@log@>&blast_rank=<@blast_rank@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("MAPVIEWER_GENOME", "<a href=\"<@user_url@>&db=<@db@>&na=<@is_na@>&gnl=<@gnl@>&gi=<@gi@>&term=<@gi@>[gi]&taxid=<@taxid@>&RID=<@rid@>&QUERY_NUMBER=<@query_number@>&log$=nucl<@log@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("MAPVIEWER_IMG", "<img border=0 height=16 width=16 src=\"images/M.gif\" alt=\"Genome view with mapviewer linked to <@label@>\">"),
    ("MAPVIEWER_DISPL", "<div><@lnk@>-<span class=\"rlLink\">aligned genomic context</span></div>"),
    ("REPR_MICROBIAL_GENOMES", "<a href=\"https://www.ncbi.nlm.nih.gov/genome?term=<@label@>[<@uid@>]&RID=<@rid@>&log$=map<@log@>&blast_rank=<@blast_rank@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("REPR_MICROBIAL_GENOMES_IMG", "<img border=0 height=16 width=16 src=\"images/L.gif\" alt=\"View genome information for <@label@>\">"),
    ("REPR_MICROBIAL_GENOMES_DISPL", "<div><@lnk@>-<span class=\"rlLink\">Genomic Sequence</span></div>"),
    ("STRUCTURE_URL", "<a href=\"https://www.ncbi.nlm.nih.gov/Structure/icn3d/full.html?from=blast&blast_rep_id=<@label@>&query_id=<@queryID@>&command=view+annotations;set+annotation+cdd;set+annotation+site;set+view+detailed+view;select+chain+<@label@>;show+selection&log$=<@log@>&blast_rank=<@blast_rank@>&RID=<@rid@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("STRUCTURE_SINGLE_CHAIN_URL", "<a href=\"https://www.ncbi.nlm.nih.gov/Structure/icn3d/full.html?mmdbid=5FN2&command=select%20sets%20!<@chainID@>;%20show%20selection\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("STRUCTURE_IMG", "<img border=0 height=16 width=16 src=\"https://www.ncbi.nlm.nih.gov/Structure/cblast/str_link.gif\" alt=\"Structure related to <@label@>\">"),
    ("STRUCTURE_DISPL", "<div><@lnk@>-<span class=\"rlLink\">3D structure displays</span></div>"),
    ("STRUCTURE_ALPHA_FOLD", "<a href=\"https://www.ncbi.nlm.nih.gov/Structure/icn3d/full.html?from=blast&blast_rep_id=<@label@>&query_id=<@queryID@>&command=view+annotations;set+annotation+cdd;set+annotation+site;set+view+detailed+view;select+chain+!A;show+selection&log$=<@log@>&blast_rank=<@blast_rank@>&RID=<@rid@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("STRUCTURE_ALPHA_FOLD_NO_RID", "<a href=\"https://www.ncbi.nlm.nih.gov/Structure/icn3d/full.html?from=blast&blast_rep_id=<@label@>&query_id=<@label@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a>"),
    ("UNIGEN", "<a class=\"gene\" term=\"<@uid@>\" href=\"https://www.ncbi.nlm.nih.gov/unigene/?<@termParam@>RID=<@rid@>&log$=unigene<@log@>&blast_rank=<@blast_rank@>\"<@lnkTitle@><@lnkTarget@>><@lnk_displ@></a><input type=\"hidden\" value=\"<@label@>\" />"),
    ("UNIGEN_IMG", "<img border=0 height=16 width=16 src=\"images/U.gif\" alt=\"UniGene info linked to <@label@>\">"),
    ("UNIGEN_DISPL", "<div><@lnk@>-<span class=\"rlLink\">clustered expressed sequence tags</span></div>"),
    ("BL2SEQ", "<a href=\"blast.ncbi.nlm.nih.gov/Blast.cgi?QUERY=<@query@>&SUBJECTS=<@subject@>&PROGRAM=tblastx&EXPECT=10&CMD=request&SHOW_OVERVIEW=on&OLD_BLAST=false&NEW_VIEW=on\">Get TBLASTX alignments</a>"),
    ("ENTREZ", "<a title=\"Show report for <@acc@>\" <@cssInf@>href=\"https://www.ncbi.nlm.nih.gov/<@db@>/<@acc@>?report=genbank&log$=<@log@>&blast_rank=<@blast_rank@>&RID=<@rid@>\" <@target@>>"),
    ("ENTREZ_SUBSEQ", "<a href=\"https://www.ncbi.nlm.nih.gov/<@db@>/<@gi@>?report=gbwithparts&from=<@from@>&to=<@to@>&RID=<@rid@>\">"),
    ("STRUCTURE_OVW", "<a href=\"https://www.ncbi.nlm.nih.gov/Structure/cblast/cblast.cgi?blast_RID=%s&blast_rep_gi=%d&hit=%d&%s&blast_view=%s&hsp=0&taxname=%s&client=blast\">Related Structures</a>"),
    ("TRACE", "<a title=\"Show report for <@val@>\" <@cssInf@>href=\"https://www.ncbi.nlm.nih.gov/Traces/trace.cgi?cmd=retrieve&dopt=fasta&val=<@val@>&RID=<@rid@>\">"),
    ("CUSTOM_LINK_TEMPLATE", "<a href=\"<@custom_url@>\" class=\"<@custom_cls@>\" target=\"<@custom_trg@>\" title=\"<@custom_title@>\"><@custom_lnk_displ@></a>"),
    ("CUSTOM_LINK_TITLE", "Show <@custom_report_type@> report for <@seqid@>"),
    ("GENERIC_LINK_TEMPLATE", "<a title=\"Show report for <@seqid@>\" href=\"<@url@>\" ><@seqid@></a>"),
    ("GENERIC_LINK_MOUSE_OVER", "<span class=\"jig-ncbipopper\" data-jigconfig=\"destText:'<@defline@>'\"><a onclick=\"window.open(this.href,'<@target@>')\" href=\"<@url@>\" ><@seqid@></a></span>"),
    ("DOWNLOAD_LINK", "<a href=\"<@download_url@>&segs=<@segs@>\"><@lnk_displ@></a>"),
    ("DOWNLOAD_LINK_IMG", "<img border=0 height=16 width=16 src=\"images/D.gif\" alt=\"Download subject sequence <@label@> spanning the HSP\">"),
    ("IDENTICAL_PROTEINS_URL", "<a href=\"https://www.ncbi.nlm.nih.gov/ipg/<@label@>\" title=\"View proteins identical to <@label@>\" <@lnkTarget@>><@lnk_displ@></a>"),
    ("IDENTICAL_PROTEINS_DISPL", "<div><@lnk@>-<span class=\"rlLink\">Identical proteins to <@label@></span></div>"),
];

/// kMapTagToString maps tags with other strings
#[rustfmt::skip]
const kMapTagToString: &[(&str, &str)] = &[
    ("CLASS_INFO", "class=\"info\""),
    ("LINKOUT_ORDER", "G,U,E,S,B,R,M,V,T"),
    ("SEQVIEW_COMMON_PARAMS", "<@seqViewerParams@>&v=<@from@>:<@to@>&appname=ncbiblast&link_loc=<@link_loc@>"),
    ("SEQVIEW_PARAMS", "tracks=[key:sequence_track,name:Sequence,display_name:Sequence,id:STD1,category:Sequence,annots:Sequence,ShowLabel:true][key:gene_model_track,CDSProductFeats:false][key:alignment_track,name:other alignments,annots:NG Alignments|Refseq Alignments|Gnomon Alignments|Unnamed,shown:false]"),
];

/// `out << value` with the stream's default format
pub fn ostream_double(value: f64) -> string {
    snprintf_double(c"%g", value)
}

/// `snprintf(buf, n, format, value)`; the format has one conversion, for a double.
pub fn snprintf_double(format: &CStr, value: f64) -> string {
    let mut buf = [0u8; 400];
    let n = unsafe { libc::snprintf(buf.as_mut_ptr().cast(), buf.len(), format.as_ptr(), value) };
    buf[..(n.max(0) as usize).min(buf.len() - 1)].to_vec()
}

/// amino acid symbol
pub const k_PSymbol: &[u8; ePMatrixSize] = b"ARNDCQEGHILKMFPSTWYVBZX";
/// number of amino acid for matrix
pub const ePMatrixSize: usize = 23;
/// number of ASCII characters for populating matrix columns
pub const k_NumAsciiChar: usize = 128;

/// const string for display output
pub const kNoHitsFound: &str = "No hits found";

/// Whether alignments are of translated nucleotides, for sorting by identity
static kTranslation: AtomicBool = AtomicBool::new(false);
/// registry for formatting: `.ncbirc`
static m_Reg: RwLock<Option<Arc<CNcbiRegistry>>> = RwLock::new(None);
/// protocol of links
static m_Protocol: RwLock<string> = RwLock::new(string::new());

#[derive(Clone, Copy, PartialEq)]
pub enum EMapConstString {
    eMapToURL,
    eMapToHTML,
    eMapToString,
}
pub use EMapConstString::*;

/// structure containing blast database information
#[derive(Clone, Debug)]
pub struct SDbInfo {
    pub is_protein: bool,
    pub name: string,
    pub definition: string,
    pub date: string,
    pub total_length: i64,
    pub number_seqs: i32,
    /// limited by gi list?
    pub subset: bool,
    /// Filtering algorithm name used for BLAST search
    pub filt_algorithm_name: string,
    /// Filtering algorithm options used for BLAST search
    pub filt_algorithm_options: string,
}

impl Default for SDbInfo {
    fn default() -> Self {
        let unknown = b"Unknown".to_vec();
        SDbInfo {
            is_protein: true,
            name: unknown.clone(),
            definition: unknown.clone(),
            date: unknown,
            total_length: 0,
            number_seqs: 0,
            subset: false,
            filt_algorithm_name: string::new(),
            filt_algorithm_options: string::new(),
        }
    }
}

/// Structure that holds information needed for creation of seqID URL
#[derive(Clone, Default)]
pub struct SSeqURLInfo {
    /// user url TOOL_URL from .ncbirc
    pub user_url: string,
    /// blast type
    pub blast_type: string,
    /// is the database nucleotide or not
    pub is_db_na: bool,
    /// name of the database
    pub database: string,
    /// blast RID
    pub rid: string,
    /// the query number
    pub query_number: i32,
    /// gi to use
    pub gi: TGi,
    /// accession
    pub accession: string,
    /// index of the current alignment
    pub blast_rank: i32,
    /// link is in alignment section
    pub is_align_link: bool,
    /// click of the url will open a new window
    pub new_win: bool,
    /// sequence range
    pub seq_range: CRange<TSeqPos>,
    /// flip sequence in case of opposite strands
    pub flip: bool,
    /// taxid
    pub taxid: TTaxId,
    /// css info should be added
    pub add_css_info: bool,
    /// align segments in the following format seg1Start-seg1End,seg2Start-seg2End
    pub segs: string,
    /// URL(s) to other resources from .ncbirc
    pub resources_url: string,
    /// templates should be used when contsructing links
    pub use_templates: bool,
    /// advanced view design option should be used when contsructing links
    pub advanced_view: bool,
    /// sequence URL created
    pub seq_url: string,
    /// sequence defline
    pub defline: string,
    pub has_text_seq_id: bool,
}

/// Structure that holds information for all hits of one subject in Seq Align Set
#[derive(Clone, Default)]
pub struct SSeqAlignSetCalcParams {
    /// lowest evalue in Seq Align Set, displayed on the results page as 'Evalue'
    pub evalue: f64,
    /// Highest bit_score in Seq Align Set, displayed on the results page as 'Max Score'
    pub bit_score: f64,
    /// total bit_score for Seq Align Set, displayed on the results page as 'Total Score'
    pub total_bit_score: f64,
    /// percent coverage for Seq Align Set, displayed on the results page as 'Query coverage'
    pub percent_coverage: i32,
    /// highest percent identity in Seq Align Set, displayed on the results page as 'Max ident'
    pub percent_identity: f64,
    /// number of hits
    pub hsp_num: i32,
    /// total alignment length
    pub total_len: i64,
    /// raw score, read from the 'score' in first align in Seq Aln Set, not used
    pub raw_score: i32,
    /// Limit formatting by these GI's, read from the first align in Seq Aln Set
    pub use_this_gi: Vec<TGi>,
    /// Limit formatting by these seqids, read from the first align in Seq Aln Set
    pub use_this_seq: Vec<string>,
    /// sum_n in score block, read from the first align in Seq Aln Set
    pub sum_n: i32,
    /// total query length covered by alignment - calculated, used calculate percent_coverage
    pub master_covered_length: i32,
    /// number of matches in the alignment with highest percent identity
    pub r#match: i32,
    /// length of the alignment with highest percent identity
    pub align_length: i32,
    /// subject seq id
    pub id: CSeq_id,
    /// total subject sequence range - calculated
    pub subj_range: CRange<TSeqPos>,
    /// indicates opposite strands in the first seq align
    pub flip: bool,
}

/// `HitOrder`: orders of hits
pub struct HitOrder;
impl HitOrder {
    pub const eEvalue: i32 = 0;
    pub const eHighestScore: i32 = 1;
    pub const eTotalScore: i32 = 2;
    pub const ePercentIdentity: i32 = 3;
    pub const eQueryCoverage: i32 = 4;
}

/// `HspOrder`: orders of the alignments of a hit
pub struct HspOrder;
impl HspOrder {
    pub const eHspEvalue: i32 = 0;
    pub const eScore: i32 = 1;
    pub const eQueryStart: i32 = 2;
    pub const eHspPercentIdentity: i32 = 3;
    pub const eSubjectStart: i32 = 4;
}

/// database type
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum DbType {
    eDbGi,
    eDbGeneral,
    eDbTypeNotSet,
}
pub use DbType::*;

/// place the param in the center of the string
pub const eSpacePosToCenter: i32 = 1 << 0;
/// add spaces at the begining of the string
pub const eSpacePosAtLineStart: i32 = 1 << 1;
/// add spaces at the end of the string
pub const eSpacePosAtLineEnd: i32 = 1 << 2;
/// add EOL at the beginning of the string
pub const eAddEOLAtLineStart: i32 = 1 << 3;
/// add EOL at the end of the string
pub const eAddEOLAtLineEnd: i32 = 1 << 4;

/// What `GetAlnScores` finds; -1 is not set
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SAlnScores {
    /// raw score
    pub score: i32,
    pub bits: f64,
    pub evalue: f64,
    /// sum_n in score block
    pub sum_n: i32,
    /// number of identities
    pub num_ident: i32,
    /// composition based statistics method flag, or 0
    pub comp_adj_method: i32,
}

fn s_wrong_choice(got: CScore_C_Value_E_Choice, want: &str) -> Result<(), CException> {
    NCBI_THROW!(CInvalidChoiceSelection, eFail, STR!("CScore_Base::C_Value::Get", want, "(): Invalid choice selection: Score.value.", got.selection_name()))
}

fn s_get_int(score: &CScore) -> Result<i32, CException> {
    match score.value {
        CScore_C_Value::e_Int(i) => Ok(i),
        _ => s_wrong_choice(score.value.which(), "Int").map(|_| 0),
    }
}

fn s_get_real(score: &CScore) -> Result<f64, CException> {
    match score.value {
        CScore_C_Value::e_Real(d) => Ok(d),
        _ => s_wrong_choice(score.value.which(), "Real").map(|_| 0.),
    }
}

fn s_string_to_gi(s: &[u8]) -> Result<TGi, CException> {
    NStr::string_to_int8(s, 0, 10)
}

const k_GiPrefix: &[u8] = b"gi:";

fn s_without_prefix(s: &[u8], prefix: &[u8]) -> string {
    NStr::replace(s, prefix, b"")
}

/// `s_GetBlastScore`: get blast score information
fn s_get_blast_score(score_list: &[CScore], s: &mut SAlnScores, use_this_gi: &mut Vec<TGi>) -> Result<bool, CException> {
    let mut has_score = false;
    for iter in score_list {
        let CObject_id::e_Str(id) = CUnassignedMember::get(&iter.id, "CScore::GetId()", "NCBI-Seqalign::Score.id")? else { continue };
        match &id[..] {
            b"score" => s.score = s_get_int(iter)?,
            b"bit_score" => s.bits = s_get_real(iter)?,
            b"e_value" | b"sum_e" => {
                s.evalue = s_get_real(iter)?;
                has_score = true;
            }
            b"use_this_gi" => use_this_gi.push(s_get_int(iter)? as u32 as TGi),
            b"sum_n" => s.sum_n = s_get_int(iter)?,
            b"num_ident" => s.num_ident = s_get_int(iter)?,
            b"comp_adjustment_method" => s.comp_adj_method = s_get_int(iter)?,
            // will be used when switch to 64bit GIs
            _ if id.starts_with(k_GiPrefix) => use_this_gi.push(s_string_to_gi(&s_without_prefix(id, k_GiPrefix))?),
            _ => {}
        }
    }
    Ok(has_score)
}

/// The scores within the segments of an alignment, of the first segment if there are several
fn s_get_segs_scores(aln: &CSeq_align) -> Result<Option<&[CScore]>, CException> {
    let scores = match &aln.segs {
        CSeq_align_C_Segs::e_Std(seg) => &deref(seg.first())?.scores,
        CSeq_align_C_Segs::e_Dendiag(seg) => &deref(seg.first())?.scores,
        CSeq_align_C_Segs::e_Denseg(seg) => &seg.scores,
        _ => return Ok(None),
    };
    Ok(Some(scores.as_deref().unwrap_or_default()))
}

/// `ExtractBlastDefline(handle)`: empty if there is none
pub fn extract_blast_deflines(handle: &CBioseq_Handle) -> Result<Vec<CBlast_def_line>, CException> {
    let descr = if handle.is_set_descr() { Some(handle.get_descr()?) } else { None };
    Ok(extract_blast_defline(descr.as_deref())?.map(|set| set.0).unwrap_or_default())
}

/// The id with the best (lowest) `WorstRank`
pub fn worst_rank_id(ids: &[CSeq_id]) -> Option<&CSeq_id> {
    find_best_choice(ids, |id| id.worst_rank_score())
}

/// `(registry.Get("BLAST", "LONG_SEQID") == "1")`
pub fn use_long_seqids() -> bool {
    CNcbiApplicationAPI::instance().is_some_and(|app| app.get_config().get(b"BLAST", b"LONG_SEQID") == b"1")
}

/// `list::sort` with a comparison that can throw
fn s_sort<T>(list: &mut Vec<T>, less: impl Fn(&T, &T) -> Result<bool, CException>) -> Result<(), CException> {
    let mut error = None;
    std_list_sort(list, &mut |a, b| {
        if error.is_some() {
            return false;
        }
        less(a, b).unwrap_or_else(|e| {
            error = Some(e);
            false
        })
    });
    error.map_or(Ok(()), Err)
}

/// One hit: its alignments, which comparing two hits puts in another order
pub type THit = RefCell<CSeq_align_set>;

fn s_front(hit: &CSeq_align_set) -> Result<&CSeq_align, CException> {
    Ok(deref(hit.first())?)
}

fn s_evalue_less(aln1: &CSeq_align, aln2: &CSeq_align) -> Result<bool, CException> {
    let s1 = CAlignFormatUtil::get_aln_scores(aln1, &mut Vec::new())?;
    let s2 = CAlignFormatUtil::get_aln_scores(aln2, &mut Vec::new())?;
    Ok(s1.evalue < s2.evalue)
}

fn s_calc_aln_percent_ident(info1: &THit, info2: &THit) -> Result<(f64, f64), CException> {
    s_sort(&mut info1.borrow_mut().0, |a, b| CAlignFormatUtil::sort_hsp_by_percent_identity_descending(a, b))?;
    s_sort(&mut info2.borrow_mut().0, |a, b| CAlignFormatUtil::sort_hsp_by_percent_identity_descending(a, b))?;
    let translation = kTranslation.load(Relaxed);
    Ok((
        CAlignFormatUtil::get_seq_align_set_calc_percent_ident(&info1.borrow(), translation)?,
        CAlignFormatUtil::get_seq_align_set_calc_percent_ident(&info2.borrow(), translation)?,
    ))
}

fn s_get_sra_seq_metadata(ids: &[CSeq_id]) -> Option<[string; 3]> {
    // Get the SRA tag from seqId
    let Some(CSeq_id::e_General(CDbtag { tag: CObject_id::e_Str(str_tag), .. })) = get_seq_id_by_type(ids, CSeq_id_E_Choice::e_General) else { return None };
    if str_tag.is_empty() {
        return None;
    }
    // Decompose the SRA tag, looking for the three components: run, spot, read
    let mut vec_info = Vec::new();
    NStr::split(str_tag, b".", &mut vec_info, 0).ok()?;
    vec_info.try_into().ok()
}

fn s_is_bl_ord_id(id: &CSeq_id) -> bool {
    NStr::contains(&id.as_fasta_string(), b"gnl|BL_ORD_ID")
}

fn s_get_best_id_for_url(ids: &[CSeq_id]) -> string {
    let id_general = get_seq_id_by_type(ids, CSeq_id_E_Choice::e_General);
    let id_other = get_seq_id_by_type(ids, CSeq_id_E_Choice::e_Other);
    let id_accession = worst_rank_id(ids);
    if id_general.is_some_and(s_is_bl_ord_id) {
        // We do need to make security protected link to BLAST gnl
        return string::new();
    }
    // Need to use id_other before id_accession
    match id_general.or(id_other).or(id_accession) {
        Some(bestid) if !bestid.is_gi() => NStr::url_encode(&bestid.as_fasta_string()),
        _ => string::new(),
    }
}

/// Ranges from left to right
fn s_normal_range(range: CRange<TSeqPos>) -> CRange<TSeqPos> {
    if range.get_from() > range.get_to() { CRange::new(range.get_to(), range.get_from()) } else { range }
}

/// return true if the first align in the set has opposite strands
fn s_process_align_set(alnset: &CSeq_align_set, query_list: &mut Vec<CRange<TSeqPos>>, subject_list: &mut Vec<CRange<TSeqPos>>) -> Result<bool, CException> {
    let mut opposite_strands = false;
    for (i, iter) in alnset.iter().enumerate() {
        query_list.push(s_normal_range(iter.get_seq_range(0)?));
        subject_list.push(s_normal_range(iter.get_seq_range(1)?));
        if i == 0 {
            opposite_strands = iter.get_seq_strand(0)? != iter.get_seq_strand(1)?;
        }
    }
    query_list.sort_by_key(|r| r.get_from());
    subject_list.sort_by_key(|r| r.get_from());
    Ok(opposite_strands)
}

fn s_merge_range_list(source: &[CRange<TSeqPos>]) -> Vec<CRange<TSeqPos>> {
    let mut merge_list: Vec<CRange<TSeqPos>> = Vec::new();
    for iter in source {
        match merge_list.last_mut() {
            Some(prev_range) if prev_range.intersecting_with(iter) => *prev_range = prev_range.combination_with(iter),
            _ => merge_list.push(*iter),
        }
    }
    merge_list
}

fn s_covered_length(list: &[CRange<TSeqPos>]) -> i32 {
    list.iter().fold(0i32, |sum, r| sum.wrapping_add(r.get_length() as i32))
}

fn s_map_common_url_params(url_template: &[u8], seq_url_info: &SSeqURLInfo) -> Result<string, CException> {
    let (db, logstr_moltype) = if seq_url_info.is_db_na { ("nucleotide", "nucl") } else { ("protein", "prot") };
    let logstr_location = if seq_url_info.is_align_link { "align" } else { "top" };
    let url_link = CAlignFormatUtil::map_template(url_template, "db", db);
    let url_link = CAlignFormatUtil::map_template(&url_link, "gi", seq_url_info.gi.to_string());
    let url_link = CAlignFormatUtil::map_template(&url_link, "log", STR!(logstr_moltype, logstr_location));
    let url_link = CAlignFormatUtil::map_template(&url_link, "blast_rank", seq_url_info.blast_rank.to_string());
    let url_link = CAlignFormatUtil::map_template(&url_link, "rid", &seq_url_info.rid);
    let url_link = CAlignFormatUtil::map_template(&url_link, "acc", &seq_url_info.accession);
    CAlignFormatUtil::map_protocol(&url_link)
}

fn s_map_url_link(url_template: &[u8], seq_url_info: &SSeqURLInfo, ids: &[CSeq_id]) -> Result<string, CException> {
    // Uses the following templates: <@run@>, <@spotid@>, <@readindex@>
    let mut url_link = url_template.to_vec();
    if NStr::contains(&seq_url_info.user_url, b"sra.cgi")
        && let Some([str_run, str_spot_id, str_read_index]) = s_get_sra_seq_metadata(ids)
    {
        url_link = CAlignFormatUtil::map_template(&url_link, "run", str_run);
        url_link = CAlignFormatUtil::map_template(&url_link, "spotid", str_spot_id);
        url_link = CAlignFormatUtil::map_template(&url_link, "readindex", str_read_index);
    }
    s_map_common_url_params(&url_link, seq_url_info)
}

/// The second `s_GetBlastScore`: the scores of a whole hit, from its first alignment
fn s_get_blast_score_set(score_list: &[CScore], s: &mut SSeqAlignSetCalcParams, total_len: &mut f64) -> Result<bool, CException> {
    let mut has_score = false;
    for iter in score_list {
        let CObject_id::e_Str(id) = CUnassignedMember::get(&iter.id, "CScore::GetId()", "NCBI-Seqalign::Score.id")? else { continue };
        has_score = true;
        match &id[..] {
            b"seq_evalue" => s.evalue = s_get_real(iter)?,
            b"seq_bit_score" => s.bit_score = s_get_real(iter)?,
            b"seq_total_bit_score" => s.total_bit_score = s_get_real(iter)?,
            b"seq_percent_coverage" => s.percent_coverage = s_get_int(iter)?,
            b"seq_percent_identity" => match iter.value {
                CScore_C_Value::e_Int(i) => s.percent_identity = i as f64,
                CScore_C_Value::e_Real(d) => s.percent_identity = d,
                _ => {}
            },
            b"seq_hspnum" => s.hsp_num = s_get_int(iter)?,
            b"seq_align_totlen" => *total_len = s_get_real(iter)?,
            b"score" => s.raw_score = s_get_int(iter)?,
            b"use_this_gi" => s.use_this_gi.push(s_get_int(iter)? as u32 as TGi),
            b"sum_n" => s.sum_n = s_get_int(iter)?,
            // will be used when switch to 64bit GIs
            _ if id.starts_with(k_GiPrefix) => s.use_this_gi.push(s_string_to_gi(&s_without_prefix(id, k_GiPrefix))?),
            _ => {}
        }
    }
    Ok(has_score)
}

/// for backward compatability
fn s_num_gi_to_string_gi_list(use_this_gi: &[TGi]) -> Vec<string> {
    use_this_gi.iter().map(|gi| STR!(k_GiPrefix, gi.to_string())).collect()
}

fn s_use_this_seq_to_text_seq_id(use_this_seqid: &[u8]) -> (string, bool) {
    const k_SeqIDPrefix: &[u8] = b"seqid:";
    if use_this_seqid.starts_with(k_GiPrefix) {
        (s_without_prefix(use_this_seqid, k_GiPrefix), true)
    } else if use_this_seqid.starts_with(k_SeqIDPrefix) {
        (s_without_prefix(use_this_seqid, k_SeqIDPrefix), false)
    } else {
        // assume no prefix - gi. The text stays empty, as in the original.
        (string::new(), NStr::string_to_int8(use_this_seqid, 0, 10).unwrap_or(0) != 0)
    }
}

/// Whether one of the ids is that of the alignment, or of the same database
fn s_has_aln_id(cur_id: &[CSeq_id], aln_id: &CSeq_id) -> bool {
    cur_id.iter().any(|id| id.r#match(aln_id) || matches!((aln_id, id), (CSeq_id::e_General(a), CSeq_id::e_General(b)) if a.db == b.db))
}

impl CAlignFormatUtil {
    /// Output a line of text, broken so that no line is longer than `line_len`
    pub fn x_wrap_output_line(str: &[u8], line_len: usize, out: &CNcbiOstream, html: bool) -> Result<(), CException> {
        let mut string_l = Vec::new();
        if html {
            NStr::wrap_it(&html_encode(str), line_len, &mut string_l, NStr::fWrap_HTMLPre, b"", b"")?;
        } else {
            NStr::wrap(str, line_len, &mut string_l, NStr::fWrap_FlatFile, b"", b"");
        }
        for iter in &string_l {
            out.write(iter);
            out.write("\n");
        }
        Ok(())
    }

    /// Output the blast database information for a "database" of sequences given by the user
    pub fn fill_scan_mode_blast_db_info(is_protein: bool, num_seqs: i32, num_letters: i64, tag: &[u8]) -> Vec<SDbInfo> {
        vec![SDbInfo {
            is_protein,
            definition: if tag.is_empty() { b"User specified sequence set.".to_vec() } else { STR!("User specified sequence set (Input: ", tag, ").") },
            number_seqs: num_seqs,
            total_length: num_letters,
            ..Default::default()
        }]
    }

    /// Returns description for the blast databases
    pub fn get_blast_db_info(blastdb_names: &string, is_protein: bool, dbfilt_algorithm: i32, is_remote: bool) -> Result<Vec<SDbInfo>, CException> {
        if is_remote {
            return s_get_remote_blast_db_info(blastdb_names, is_protein, dbfilt_algorithm);
        }
        let mut dbs = Vec::new();
        unsafe { seq_db_split_quoted_temp(blastdb_names, &mut dbs, true) };
        let mut retval = Vec::with_capacity(dbs.len());
        for i in dbs {
            let mut info = SDbInfo { is_protein, ..Default::default() };
            let kDbName = NStr::truncate_spaces(i).to_vec();
            if kDbName.is_empty() {
                continue;
            }
            s_fill_db_info_locally(&kDbName, &mut info, dbfilt_algorithm)?;
            retval.push(info);
        }
        Ok(retval)
    }

    /// Print out blast database information. `top`: whether this is the top or bottom part of the report
    pub fn print_db_report(dbinfo_list: &[SDbInfo], line_length: usize, out: &CNcbiOstream, top: bool) -> Result<(), CException> {
        let masked = |dbinfo: &SDbInfo, indent: &str| {
            if !dbinfo.filt_algorithm_name.is_empty() {
                out.write(STR!(indent, "Masked using: '", dbinfo.filt_algorithm_name, "'"));
                if !dbinfo.filt_algorithm_options.is_empty() {
                    out.write(STR!(", options: '", dbinfo.filt_algorithm_options, "'"));
                }
                out.write("\n");
                out.flush();
            }
        };
        let commas = NStr::int_to_string_with_commas;
        if top {
            let dbinfo = deref(dbinfo_list.first())?;
            out.write("Database: ");

            let mut db_titles = dbinfo.definition.clone();
            let mut tot_num_seqs = dbinfo.number_seqs as i64;
            let mut tot_length = dbinfo.total_length;
            for info in &dbinfo_list[1..] {
                db_titles.extend_from_slice(b"; ");
                db_titles.extend_from_slice(&info.definition);
                tot_num_seqs += info.number_seqs as i64;
                tot_length += info.total_length;
            }

            Self::x_wrap_output_line(&db_titles, line_length, out, false)?;
            masked(dbinfo, "");
            Self::add_space(out, 11);
            out.write(STR!(commas(tot_num_seqs), " sequences; ", commas(tot_length), " total letters\n\n"));
            return Ok(());
        }

        for dbinfo in dbinfo_list {
            if !dbinfo.subset {
                out.write("  Database: ");
                Self::x_wrap_output_line(&dbinfo.definition, line_length, out, false)?;
                masked(dbinfo, "  ");
                out.write(STR!("    Posted date:  ", dbinfo.date, "\n"));
                out.write(STR!("  Number of letters in database: ", commas(dbinfo.total_length), "\n"));
                out.write(STR!("  Number of sequences in database:  ", commas(dbinfo.number_seqs as i64), "\n"));
            } else {
                out.write("  Subset of the database(s) listed below\n");
                out.write(STR!("  Number of letters searched: ", commas(dbinfo.total_length), "\n"));
                out.write(STR!("  Number of sequences searched:  ", commas(dbinfo.number_seqs as i64), "\n"));
            }
            out.write("\n");
        }
        Ok(())
    }

    /// Print out kapa, lamda blast parameters
    pub fn print_ka_parameters(lambda: f64, k: f64, h: f64, out: &CNcbiOstream, gapped: bool, gbp: Option<&Blast_GumbelBlk>) {
        if gapped {
            out.write("Gapped\n");
        }
        out.write("Lambda      K        H");
        if gbp.is_some() {
            out.write(if gapped { "        a         alpha    sigma" } else { "        a         alpha" });
        }
        out.write("\n");
        let number = |v: f64| out.write(snprintf_double(c"%#8.3g ", v));
        number(lambda);
        number(k);
        number(h);
        if let Some(gbp) = gbp {
            if gapped {
                number(gbp.a);
                number(gbp.alpha);
                number(gbp.sigma);
            } else {
                number(gbp.a_un);
                number(gbp.alpha_un);
            }
        }
        out.write("\n");
    }

    /// return id type specified or null ref. `believe_local_id`: Should local ids be shown?
    pub fn get_seq_id_string(ids: &[CSeq_id], believe_local_id: bool) -> string {
        let Some(wid) = worst_rank_id(ids) else { return string::new() };
        if wid.is_local() && !believe_local_id {
            return string::new();
        }
        if !use_long_seqids() {
            return Self::get_bare_id(wid);
        }
        let gi = find_gi(ids);
        let fasta = wid.as_fasta_string();
        let id = fasta.strip_prefix(b"lcl|").unwrap_or(&fasta);
        if gi == ZERO_GI { id.to_vec() } else { STR!("gi|", gi.to_string(), "|", id) }
    }

    /// return concatenated title string
    pub fn get_seq_descr_string(cbs: &CBioseq) -> string {
        let mut all_descr_str = string::new();
        for iter in cbs.descr.iter().flat_map(|d| d.iter()) {
            if let CSeqdesc::e_Title(title) = iter {
                all_descr_str.extend_from_slice(title);
            }
        }
        all_descr_str
    }

    /// Print out blast query info. `tabular`: Is this done for tabular formatting? `rid`: the RID to acknowledge (if not empty)
    pub fn acknowledge_blast_query(cbs: &CBioseq, line_len: usize, out: &CNcbiOstream, believe_query: bool, html: bool, tabular: bool, rid: &[u8]) -> Result<(), CException> {
        Self::x_acknowledge_blast_sequence(cbs, line_len, out, believe_query, html, "Query", tabular, rid)
    }

    /// Print out blast subject info
    pub fn acknowledge_blast_subject(cbs: &CBioseq, line_len: usize, out: &CNcbiOstream, believe_query: bool, html: bool, tabular: bool) -> Result<(), CException> {
        Self::x_acknowledge_blast_sequence(cbs, line_len, out, believe_query, html, "Subject", tabular, b"")
    }

    fn x_acknowledge_blast_sequence(cbs: &CBioseq, line_len: usize, out: &CNcbiOstream, believe_query: bool, html: bool, label: &str, tabular: bool, rid: &[u8]) -> Result<(), CException> {
        if html {
            out.write(STR!("<b>", label, "=</b> "));
        } else if tabular {
            out.write(STR!("# ", label, ": "));
        } else {
            out.write(STR!(label, "= "));
        }

        let all_id_str = STR!(Self::get_seq_id_string(&cbs.id, believe_query), " ", Self::get_seq_descr_string(cbs));
        let all_id_str = NStr::truncate_spaces(&all_id_str);

        // For tabular output, there is no limit on the line length. There is also no extra line with the sequence length.
        if tabular {
            out.write(all_id_str);
        } else {
            Self::x_wrap_output_line(all_id_str, line_len, out, html)?;
            if let Some(length) = cbs.inst.length {
                out.write(STR!("\nLength=", length.to_string(), "\n"));
            }
        }

        if !rid.is_empty() {
            if tabular {
                out.write(STR!("\n# RID: ", rid));
            } else {
                out.write(STR!("\nRID: ", rid, "\n"));
            }
        }
        Ok(())
    }

    /// Prints out PHI-BLAST info for header (or footer)
    pub fn print_phi_info(num_patterns: i32, pattern: &[u8], prob: f64, offsets: &[i32], out: &CNcbiOstream) {
        out.write(STR!(num_patterns.to_string(), " occurrence(s) of pattern: \n", pattern, " at position(s) "));
        let positions: Vec<string> = offsets.iter().map(|it| (1 + it).to_string().into_bytes()).collect();
        out.write(NStr::join(&positions, b", "));
        out.write(" of query sequence\n");
        out.write(STR!("pattern probability=", ostream_double(prob), "\n"));
    }

    /// Extract score info from blast alingment. `use_this_gi`: gi's of the alignment that shall be shown
    pub fn get_aln_scores(aln: &CSeq_align, use_this_gi: &mut Vec<TGi>) -> Result<SAlnScores, CException> {
        let s = s_get_aln_scores(aln, use_this_gi)?;
        if use_this_gi.is_empty() {
            Self::get_use_this_sequence_gi(aln, use_this_gi)?;
        }
        Ok(s)
    }

    /// `GetAlnScores` with a list of strings
    pub fn get_aln_scores_seq(aln: &CSeq_align, use_this_seq: &mut Vec<string>) -> Result<SAlnScores, CException> {
        let mut use_this_gi = Vec::new();
        let s = s_get_aln_scores(aln, &mut use_this_gi)?;
        if use_this_gi.is_empty() {
            Self::get_use_this_sequence(aln, use_this_seq);
        } else {
            *use_this_seq = s_num_gi_to_string_gi_list(&use_this_gi);
        }
        Ok(s)
    }

    /// return the tag id for general seqid
    pub fn get_gnl_id(dtg: &CDbtag) -> string {
        match &dtg.tag {
            CObject_id::e_Id(id) => id.to_string().into_bytes(),
            CObject_id::e_Str(str) => str.clone(),
            _ => string::new(),
        }
    }

    /// Return a label for an ID. Tries to recreate behavior of GetLabel before a change that prepends "ti|" to trace IDs
    pub fn get_label(id: &CSeq_id, with_version: bool) -> string {
        let mut retval = string::new();
        if let CSeq_id::e_General(dtg) = id {
            retval = Self::get_gnl_id(dtg);
        }
        if retval.is_empty() {
            retval = id.get_seq_id_string(with_version);
        }
        retval
    }

    /// Add the specified white space. A number below zero (wrapped) adds nothing; the original loops on.
    pub fn add_space(out: &CNcbiOstream, number: usize) {
        if number as isize > 0 {
            out.write(vec![b' '; number]);
        }
    }

    /// format evalue and bit_score: `(evalue_str, bit_score_str, total_bit_score_str, raw_score_str)`
    pub fn get_score_string(evalue: f64, bit_score: f64, total_bit_score: f64, raw_score: i32) -> (string, string, string, string) {
        let evalue_str = if evalue < 1.0e-180 {
            b"0.0".to_vec()
        } else if evalue < 1.0e-99 {
            snprintf_double(c"%2.0le", evalue)
        } else if evalue < 0.0009 {
            snprintf_double(c"%3.0le", evalue)
        } else if evalue < 0.1 {
            snprintf_double(c"%4.3lf", evalue)
        } else if evalue < 1.0 {
            snprintf_double(c"%3.2lf", evalue)
        } else if evalue < 10.0 {
            snprintf_double(c"%2.1lf", evalue)
        } else {
            snprintf_double(c"%2.0lf", evalue)
        };
        let score_str = |score: f64, format: &CStr| {
            if score > 99999. {
                snprintf_double(c"%5.3le", score)
            } else if score > 99.9 {
                format!("{:3}", score as i64).into_bytes()
            } else {
                snprintf_double(format, score)
            }
        };
        let raw_score = if raw_score <= 0 { -1 } else { raw_score };
        (evalue_str, score_str(bit_score, c"%4.1lf"), score_str(total_bit_score, c"%2.1lf"), raw_score.to_string().into_bytes())
    }

    /// Fill new alignset containing the specified number of alignments with unique slave seqids. Note no new
    /// seqaligns were created. It just references the original seqalign
    pub fn prune_seqalign(source_aln: &CSeq_align_set, new_aln: &mut CSeq_align_set, number: u32) -> Result<(), CException> {
        let mut previous_id: Option<&CSeq_id> = None;
        let mut num_align = 0u32;
        for iter in source_aln.iter() {
            if matches!(iter.segs, CSeq_align_C_Segs::e_Disc(_)) {
                num_align += 1;
            } else {
                let subid = iter.get_seq_id(1)?;
                if previous_id.is_none_or(|previous_id| !subid.r#match(previous_id)) {
                    num_align += 1;
                }
                if num_align > number {
                    break;
                }
                previous_id = Some(subid);
            }
            new_aln.push(iter.clone());
        }
        Ok(())
    }

    /// Calculate various length statistics for a given alignment: `(align_length, num_gaps, num_gap_opens)`
    pub fn get_align_lengths(salv: &CAlnMap) -> Result<(i32, i32, i32), CException> {
        let (mut align_length, mut num_gaps, mut num_gap_opens) = (0i32, 0i32, 0i32);
        for row in 0..salv.get_num_rows() {
            let chunk_vec = salv.get_aln_chunks(row, &salv.get_seq_aln_range(0)?, 0)?;
            for i in 0..chunk_vec.size() {
                let chunk = chunk_vec.at(i);
                let chunk_length = chunk.get_aln_range().get_length() as i32;
                // Gaps are counted on all rows: gap can only be in one of the rows for any given segment.
                if chunk.is_gap() {
                    num_gap_opens += 1;
                    num_gaps += chunk_length;
                }
                // To calculate alignment length, only one row is needed.
                if row == 0 {
                    align_length += chunk_length;
                }
            }
        }
        Ok((align_length, num_gaps, num_gap_opens))
    }

    /// If a Seq-align-set contains Seq-aligns with discontinuous type segments, extract the underlying Seq-aligns
    /// and put them all in a flat Seq-align-set.
    pub fn extract_seqalign_set_from_disc_segs(target: &mut CSeq_align_set, source: &CSeq_align_set) {
        for iter in source.iter() {
            match &iter.segs {
                CSeq_align_C_Segs::e_Disc(set) => target.extend(set.iter().cloned()),
                _ => target.push(iter.clone()),
            }
        }
    }

    /// Create denseseg representation for densediag seqalign
    pub fn create_denseg_from_dendiag(aln: &CSeq_align) -> Result<CSeq_align, CException> {
        let CSeq_align_C_Segs::e_Dendiag(dendiag) = &aln.segs else {
            NCBI_THROW!(CException, eUnknown, "Input Seq-align should be Dendiag!");
        };
        let mut ds = CDense_seg::default();
        for (counter, iter) in dendiag.iter().enumerate() {
            if counter == 0 {
                // assume all dendiag segments have same dim and ids
                ds.dim = iter.dim;
                ds.ids = iter.ids.clone();
            }
            ds.numseg += 1;
            ds.starts.extend(iter.starts.iter().map(|&s| s as TSignedSeqPos));
            ds.lens.push(iter.len);
            if let Some(strands) = &iter.strands {
                ds.strands.get_or_insert_default().extend_from_slice(strands);
            }
            if let Some(scores) = &iter.scores {
                ds.scores.get_or_insert_default().extend_from_slice(scores); // this might not have
            }
        }
        Ok(CSeq_align {
            type_: aln.type_,
            dim: aln.dim,
            score: aln.score.clone(),
            bounds: aln.bounds.clone(),
            segs: CSeq_align_C_Segs::e_Denseg(ds),
            ..Default::default()
        })
    }

    /// return the tax id for a seqid
    pub fn get_taxid_for_seqid(id: &CSeq_id, scope: &CScope) -> TTaxId {
        let find = || -> Result<TTaxId, CException> {
            let handle = deref(scope.get_bioseq_handle(id)?)?;
            for iter_bdl in &extract_blast_deflines(&handle)? {
                if let Some(taxid) = iter_bdl.taxid
                    && get_seq_id_by_type(&iter_bdl.seqid, id.which()).is_some_and(|bdl_id| bdl_id.r#match(id))
                {
                    return Ok(taxid);
                }
            }
            Ok(0)
        };
        find().unwrap_or(0)
    }

    /// return the frame for a given strand. Note that start is zero bases. It returns frame +/-(1-3). 0 indicates error
    pub fn get_frame(start: i32, strand: ENa_strand, handle: &CBioseq_Handle) -> Result<i32, CException> {
        Ok(match strand {
            eNa_strand_plus => start % 3 + 1,
            eNa_strand_minus => -((handle.get_bioseq_length()? as i32 - start - 1) % 3 + 1),
            _ => 0,
        })
    }

    /// Sort on hit percent identity descending
    pub fn sort_hit_by_percent_identity_descending(seqalign_hit_list: &mut Vec<THit>, do_translation: bool) -> Result<(), CException> {
        kTranslation.store(do_translation, Relaxed);
        s_sort(seqalign_hit_list, Self::sort_hit_by_percent_identity_descending_ex)
    }

    /// function for sorting hsp by percent identity
    pub fn sort_hsp_by_percent_identity_descending(info1: &CSeq_align, info2: &CSeq_align) -> Result<bool, CException> {
        let s1 = Self::get_aln_scores(info1, &mut Vec::new())?;
        let s2 = Self::get_aln_scores(info2, &mut Vec::new())?;
        let translation = kTranslation.load(Relaxed);
        let length1 = Self::get_alignment_length(info1, translation)?;
        let length2 = Self::get_alignment_length(info2, translation)?;

        if length1 > 0 && length2 > 0 && s1.num_ident > 0 && s2.num_ident > 0 {
            let (ident1, ident2) = (s1.num_ident as f64 / length1 as f64, s2.num_ident as f64 / length2 as f64);
            if ident1 != ident2 {
                return Ok(ident1 >= ident2);
            }
        }
        Ok(s1.evalue < s2.evalue)
    }

    /// function for sorting hit by score
    pub fn sort_hit_by_score_descending(info1: &THit, info2: &THit) -> Result<bool, CException> {
        s_sort(&mut info1.borrow_mut().0, |a, b| Self::sort_hsp_by_score_descending(a, b))?;
        s_sort(&mut info2.borrow_mut().0, |a, b| Self::sort_hsp_by_score_descending(a, b))?;
        Self::sort_hsp_by_score_descending(s_front(&info1.borrow())?, s_front(&info2.borrow())?)
    }

    /// Sort on hit master coverage descending
    pub fn sort_hit_by_master_coverage_descending(info1: &THit, info2: &THit) -> Result<bool, CException> {
        let (info1, info2) = (info1.borrow(), info2.borrow());
        let cov1 = Self::get_master_coverage(&info1)?;
        let cov2 = Self::get_master_coverage(&info2)?;
        if cov1 == cov2 {
            return s_evalue_less(s_front(&info1)?, s_front(&info2)?);
        }
        Ok(cov1 > cov2)
    }

    /// function for sorting hsp by score
    pub fn sort_hsp_by_score_descending(info1: &CSeq_align, info2: &CSeq_align) -> Result<bool, CException> {
        Ok(Self::get_aln_scores(info1, &mut Vec::new())?.bits > Self::get_aln_scores(info2, &mut Vec::new())?.bits)
    }

    fn x_sort_hsp_by_start_ascending(info1: &CSeq_align, info2: &CSeq_align, row: i32) -> Result<bool, CException> {
        let start1 = (info1.get_seq_start(row)?).min(info1.get_seq_stop(row)?) as i32;
        let start2 = (info2.get_seq_start(row)?).min(info2.get_seq_stop(row)?) as i32;
        // same start then arrange by bits score
        if start1 == start2 { s_evalue_less(info1, info2) } else { Ok(start1 < start2) }
    }

    /// function for sorting hsp by master start
    pub fn sort_hsp_by_master_start_ascending(info1: &CSeq_align, info2: &CSeq_align) -> Result<bool, CException> {
        Self::x_sort_hsp_by_start_ascending(info1, info2, 0)
    }

    /// function for sorting hsp by subject start
    pub fn sort_hsp_by_subject_start_ascending(info1: &CSeq_align, info2: &CSeq_align) -> Result<bool, CException> {
        Self::x_sort_hsp_by_start_ascending(info1, info2, 1)
    }

    /// get the alignment length
    pub fn get_alignment_length(aln: &CSeq_align, do_translation: bool) -> Result<i32, CException> {
        let final_aln = match &aln.segs {
            CSeq_align_C_Segs::e_Std(_) => {
                let denseg_aln = aln.create_denseg_from_stdseg()?;
                Some(if do_translation { denseg_aln.create_translated_denseg_from_na_denseg()? } else { denseg_aln })
            }
            CSeq_align_C_Segs::e_Dendiag(_) => Some(Self::create_denseg_from_dendiag(aln)?),
            _ => None,
        };
        let ds = get_denseg(final_aln.as_ref().unwrap_or(aln))?;
        Ok(CAlnMap::new(Cow::Borrowed(ds)).get_aln_stop() as i32 + 1)
    }

    /// function for sorting hit by percent identity
    pub fn sort_hit_by_percent_identity_descending_ex(info1: &THit, info2: &THit) -> Result<bool, CException> {
        let seq_set_info1 = Self::get_seq_align_set_calc_params_from_asn(&info1.borrow())?;
        let seq_set_info2 = Self::get_seq_align_set_calc_params_from_asn(&info2.borrow())?;
        let (evalue1, evalue2) = (seq_set_info1.evalue, seq_set_info2.evalue);
        let (mut percent_ident1, mut percent_ident2) = (seq_set_info1.percent_identity, seq_set_info2.percent_identity);
        if percent_ident1 < 0. || percent_ident2 < 0. {
            (percent_ident1, percent_ident2) = s_calc_aln_percent_ident(info1, info2)?;
        }
        if percent_ident1 > 0. && percent_ident2 > 0. && percent_ident1 != percent_ident2 {
            return Ok(percent_ident1 >= percent_ident2);
        }
        Ok(evalue1 < evalue2)
    }

    /// Sort on hit total score descending
    pub fn sort_hit_by_total_score_descending(info1: &THit, info2: &THit) -> Result<bool, CException> {
        let total = |info: &THit| -> Result<f64, CException> {
            let mut total_bits = 0.;
            for iter in info.borrow().iter() {
                total_bits += Self::get_aln_scores(iter, &mut Vec::new())?.bits;
            }
            Ok(total_bits)
        };
        Ok(total(info1)? >= total(info2)?)
    }

    /// group hsp's of the same subject that are next to each other
    pub fn hsp_list_to_hit_list(source: &CSeq_align_set) -> Result<Vec<THit>, CException> {
        let mut target: Vec<THit> = Vec::new();
        let mut previous_id: Option<&CSeq_id> = None;
        for iter in source.iter() {
            let cur_id = iter.get_seq_id(1)?;
            match target.last_mut() {
                Some(temp) if previous_id.is_some_and(|previous_id| cur_id.r#match(previous_id)) => temp.get_mut().push(iter.clone()),
                _ => target.push(RefCell::new(CSeq_align_set(vec![iter.clone()]))),
            }
            previous_id = Some(cur_id);
        }
        Ok(target)
    }

    /// extract all hsp's from a list of hits
    pub fn hit_list_to_hsp_list(source: Vec<THit>) -> CSeq_align_set {
        CSeq_align_set(source.into_iter().flat_map(|hit| hit.into_inner().0).collect())
    }

    /// Create URL showing aligned regions of a sequence from SRA
    pub fn build_sra_url(ids: &[CSeq_id], user_url: &[u8]) -> string {
        match s_get_sra_seq_metadata(ids) {
            Some([str_run, str_spot_id, str_read_index]) => STR!(user_url, "?run=", str_run, ".", str_spot_id, ".", str_read_index),
            None => string::new(),
        }
    }

    /// Create URL for showing a sequence with the tool of `user_url`
    pub fn build_user_url(ids: &[CSeq_id], taxid: TTaxId, user_url: &[u8], database: &[u8], db_is_na: bool, rid: &[u8], query_number: i32, for_alignment: bool) -> string {
        if get_seq_id_by_type(ids, CSeq_id_E_Choice::e_General).is_some_and(s_is_bl_ord_id) {
            // We do need to make security protected link to BLAST gnl
            return string::new();
        }
        let gi = find_gi(ids);
        let gnl = s_get_best_id_for_url(ids);

        // dumpgnl.cgi need to use path
        let nodb_path = !NStr::contains(user_url, b"dumpgnl.cgi");
        let dbname = if nodb_path {
            // Without the paths. This loop counts as the original's does.
            let length = database.len();
            let at = |i: usize| database.get(i).copied().unwrap_or(0);
            let mut dbtmp = string::new();
            let mut i = 0;
            while i < length {
                if i > 0 {
                    dbtmp.push(b' '); // space between db
                }
                if isspace(at(i)) || at(i) == b',' {
                    i += 1;
                    continue;
                }
                let start = i;
                while !isspace(at(i)) && i - start < 256 && i < length {
                    i += 1;
                    if at(i) == b',' {
                        break; // comma is valid delimiter
                    }
                }
                let tmpbuff = &database[start..i.min(length)];
                dbtmp.extend_from_slice(tmpbuff.iter().rposition(|&c| c == b'/').map_or(tmpbuff, |slash| &tmpbuff[slash + 1..]));
                i += 1;
            }
            dbtmp
        } else {
            database.to_vec()
        };

        let str = NStr::url_encode(&dbname);
        let na = if db_is_na { "1" } else { "0" };
        let mut link = if !user_url.contains(&b'?') {
            STR!(user_url, "?db=", str, "&na=", na)
        } else {
            STR!(user_url, if user_url.contains(&b'=') { "&" } else { "" }, "db=", str, "&na=", na)
        };
        let mut add = |s: string| link.extend_from_slice(&s);
        if !gnl.is_empty() {
            add(STR!("&gnl=", gnl));
        }
        if gi > ZERO_GI {
            add(STR!("&gi=", gi.to_string(), "&term=", gi.to_string(), NStr::url_encode(b"[gi]")));
        }
        if taxid > 0 {
            add(STR!("&taxid=", taxid.to_string()));
        }
        if !rid.is_empty() {
            add(STR!("&RID=", rid));
        }
        if query_number > 0 {
            add(STR!("&QUERY_NUMBER=", query_number.to_string()));
        }
        if nodb_path {
            add(if for_alignment { b"&log$=nuclalign".to_vec() } else { b"&log$=nucltop".to_vec() });
        }
        link
    }

    /// Calculate the query coverage for an alignment set
    pub fn get_master_coverage(alnset: &CSeq_align_set) -> Result<i32, CException> {
        let mut temp = Vec::with_capacity(alnset.len());
        for iter in alnset.iter() {
            // for minus strand
            temp.push(s_normal_range(iter.get_seq_range(0)?));
        }
        temp.sort_by_key(|r| r.get_from());
        Ok(s_covered_length(&s_merge_range_list(&temp)))
    }

    /// Calculate the query coverage and the subject range for an alignment set: `(range, master_covered_length, flip)`
    pub fn get_seq_align_coverage_params(alnset: &CSeq_align_set) -> Result<(CRange<TSeqPos>, i32, bool), CException> {
        let (mut query_list, mut subject_list) = (Vec::new(), Vec::new());
        let flip = s_process_align_set(alnset, &mut query_list, &mut subject_list)?;
        let query_list = s_merge_range_list(&query_list);
        let subject_list = s_merge_range_list(&subject_list);

        let (mut from, mut to) = (0, 0);
        for iter in &subject_list {
            from = if from == 0 { iter.get_from() } else { from.min(iter.get_from()) };
            to = to.max(iter.get_to());
        }
        Ok((CRange::new(from.wrapping_add(1), to.wrapping_add(1)), s_covered_length(&query_list), flip))
    }

    /// Sorts CSeq_align_set based on hit and hsp sort order
    pub fn sort_one_seqalign_for_sortable_format(source: &CSeq_align_set, nuc_to_nuc_translation: bool, hit_sort: i32, hsp_sort: i32) -> Result<Vec<THit>, CException> {
        let mut seqalign_hit_list = Self::hsp_list_to_hit_list(source)?;
        match hit_sort {
            HitOrder::eTotalScore => s_sort(&mut seqalign_hit_list, Self::sort_hit_by_total_score_descending)?,
            HitOrder::eHighestScore => s_sort(&mut seqalign_hit_list, Self::sort_hit_by_score_descending)?,
            HitOrder::ePercentIdentity => Self::sort_hit_by_percent_identity_descending(&mut seqalign_hit_list, nuc_to_nuc_translation)?,
            HitOrder::eQueryCoverage => s_sort(&mut seqalign_hit_list, Self::sort_hit_by_master_coverage_descending)?,
            _ => {}
        }
        for iter2 in &mut seqalign_hit_list {
            let temp = &mut iter2.get_mut().0;
            match hsp_sort {
                HspOrder::eQueryStart => s_sort(temp, |a, b| Self::sort_hsp_by_master_start_ascending(a, b))?,
                HspOrder::eHspPercentIdentity => s_sort(temp, |a, b| Self::sort_hsp_by_percent_identity_descending(a, b))?,
                HspOrder::eScore => s_sort(temp, |a, b| Self::sort_hsp_by_score_descending(a, b))?,
                HspOrder::eSubjectStart => s_sort(temp, |a, b| Self::sort_hsp_by_subject_start_ascending(a, b))?,
                _ => {}
            }
        }
        Ok(seqalign_hit_list)
    }

    /// sort the hits and hsp's; `None` if they stay as they are
    pub fn sort_seqalign_for_sortable_format(aln_set: &CSeq_align_set, nuc_to_nuc_translation: bool, hit_sort: i32, hsp_sort: i32) -> Result<Option<CSeq_align_set>, CException> {
        if hit_sort <= HitOrder::eEvalue && hsp_sort <= HspOrder::eHspEvalue {
            return Ok(None);
        }
        let hits = Self::sort_one_seqalign_for_sortable_format(aln_set, nuc_to_nuc_translation, hit_sort, hsp_sort)?;
        Ok(Some(Self::hit_list_to_hsp_list(hits)))
    }

    /// Calculate the percent identity for match/total, rounded, and 100 only if all match
    pub fn get_percent_match(numerator: i32, denominator: i32) -> i32 {
        if numerator == denominator { 100 } else { 99.min((0.5 + 100.0 * numerator as f64 / denominator as f64) as i32) }
    }

    /// function for Filtering seqalign by percent identity
    pub fn get_percent_identity(numerator: i32, denominator: i32) -> f64 {
        if numerator == denominator { 100. } else { 100. * numerator as f64 / denominator as f64 }
    }

    /// Initialize m_Reg field: `$FMTCFG` or `.ncbirc`, in the current directory or that of `$NCBI`
    pub fn init_config() -> Result<(), CException> {
        let l_dbg = std::env::var_os("GETURL_DEBUG").is_some();
        let mut reg = m_Reg.write().unwrap();
        if reg.is_none() {
            let mut l_ncbi_env = get_env(b"NCBI");
            let l_fmtcfg_env = get_env(b"FMTCFG");
            // config file name: value of FMTCFG or default ( .ncbirc )
            let mut l_cfg_file_name = if l_fmtcfg_env.is_empty() { b".ncbirc".to_vec() } else { l_fmtcfg_env };
            // checkinf existance of configuration file
            let mut cfg_exists = CFile::new(&l_cfg_file_name).exists();
            if !cfg_exists && !l_ncbi_env.is_empty() {
                if l_ncbi_env.last() != Some(&b'/') {
                    l_ncbi_env.push(b'/');
                }
                l_cfg_file_name = STR!(l_ncbi_env, l_cfg_file_name);
                cfg_exists = CFile::new(&l_cfg_file_name).exists();
            }
            if cfg_exists {
                let mut registry = CNcbiRegistry::default();
                registry.read(&l_cfg_file_name)?;
                *reg = Some(Arc::new(registry));
                if l_dbg {
                    eprintln!("REGISTRY: {}", String::from_utf8_lossy(&l_cfg_file_name));
                }
            }
        }
        Ok(())
    }

    fn x_registry() -> Option<Arc<CNcbiRegistry>> {
        m_Reg.read().unwrap().clone()
    }

    /// Gets URL template string by indicated name: tries to read configuration file for custom templates first; an
    /// index of -1 is none
    pub fn get_url_from_registry(url_name: &str, index: i32) -> Result<string, CException> {
        if Self::x_registry().is_none() {
            Self::init_config()?;
        }
        let Some(reg) = Self::x_registry() else { return Ok(Self::get_url_default(url_name, index)?) }; // can't read .ncbrc file
        let l_secion_name = b"BLASTFMTUTIL";
        let mut l_base_dir = reg.get(l_secion_name, b"INCLUDE_BASE_DIR");
        if !l_base_dir.is_empty() && l_base_dir.last() != Some(&b'/') {
            l_base_dir.push(b'/');
        }

        // host and port, by index or else without it
        let mut l_subst_pattern = string::new();
        let mut l_host_port = string::new();
        if index >= 0 {
            let l_key_ndx = format!("{url_name}_HOST_PORT_{index}");
            l_subst_pattern = STR!("<@", l_key_ndx, "@>");
            l_host_port = reg.get(l_secion_name, l_key_ndx.as_bytes()); // try indexed
        }
        if l_host_port.is_empty() {
            // not indexed or index wasn't found
            let l_key = format!("{url_name}_HOST_PORT");
            l_subst_pattern = STR!("<@", l_key, "@>");
            l_host_port = reg.get(l_secion_name, l_key.as_bytes());
        }
        if l_host_port.is_empty() {
            return Self::get_url_default(url_name, index);
        }
        // get format part
        let l_key = format!("{url_name}_FORMAT");
        let mut l_format = string::new();
        if index >= 0 {
            l_format = reg.get(l_secion_name, format!("{l_key}_{index}").as_bytes());
        }
        if l_format.is_empty() {
            l_format = reg.get(l_secion_name, l_key.as_bytes());
        }
        if l_format.is_empty() {
            return Self::get_url_default(url_name, index);
        }
        // format found: it may be a file with the text
        let l_format_file = STR!(l_base_dir, l_format);
        if CFile::new(&l_format_file).exists() {
            let mut l_mem = std::fs::read(OsStr::from_bytes(&l_format_file)).unwrap_or_default();
            if let Some(nul) = l_mem.iter().position(|&c| c == 0) {
                l_mem.truncate(nul);
            }
            l_format = l_mem;
        }
        let result_url = NStr::replace(&l_format, &l_subst_pattern, &l_host_port);
        if result_url.is_empty() {
            return Self::get_url_default(url_name, index);
        }
        Ok(result_url)
    }

    /// Gets URL template string by indicated name: tries the URLs first, then the HTML
    pub fn get_url_default(url_name: &str, index: i32) -> Result<string, CException> {
        let url_link = Self::map_tag_to_const_string(url_name, eMapToURL)?;
        if url_link.is_empty() {
            // actual name for index value is NAME_{index}
            let search_name = if index >= 0 { format!("{url_name}_{index}") } else { url_name.to_string() };
            return Ok(Self::map_tag_to_html(&search_name));
        }
        Ok(url_link)
    }

    /// Gets the text for a tag; empty if there is none
    pub fn map_tag_to_const_string(tag_name: &str, flag: EMapConstString) -> Result<string, CException> {
        let map = match flag {
            eMapToURL => kMapTagToURL,
            eMapToHTML => kMapTagToHTML,
            eMapToString => kMapTagToString,
        };
        let mapped_str = map.iter().find(|(tag, _)| tag.eq_ignore_ascii_case(tag_name)).map_or("", |(_, s)| s);
        if flag == eMapToURL && !mapped_str.is_empty() {
            return Self::map_protocol(mapped_str.as_bytes());
        }
        Ok(mapped_str.into())
    }

    pub fn map_tag_to_html(tag_name: &str) -> string {
        Self::map_tag_to_const_string(tag_name, eMapToHTML).unwrap_or_default()
    }

    /// Retrieve a scoring matrix for the provided matrix name: indexed by ASCII characters, or of size 0 if there is
    /// no such matrix
    pub fn get_ascii_protein_matrix(matrix_name: Option<&CStr>) -> CNcbiMatrix<i32> {
        let mut retval = CNcbiMatrix::new(0, 0, -1);
        let Some(matrix_name) = matrix_name.filter(|n| !NStr::truncate_spaces(n.to_bytes()).is_empty()) else { return retval };
        let packed_mtx = unsafe { ncbism_get_standard_matrix(matrix_name.as_ptr()) };
        if packed_mtx.is_null() {
            return retval;
        }
        retval = CNcbiMatrix::new(k_NumAsciiChar, k_NumAsciiChar, -1000);

        let mut mtx = Box::new(SNCBIFullScoreMatrix { s: [[0; NCBI_FSM_DIM as usize]; NCBI_FSM_DIM as usize] });
        unsafe { ncbism_unpack(packed_mtx, &mut *mtx) };
        for &i in k_PSymbol {
            for &j in k_PSymbol {
                retval[(i as usize, j as usize)] = mtx.s[i as usize][j as usize] as i32;
            }
        }
        const STAR: usize = b'*' as usize;
        for &i in k_PSymbol {
            retval[(STAR, i as usize)] = -4;
            retval[(i as usize, STAR)] = -4;
        }
        retval[(STAR, STAR)] = 1;
        // this is to count Selenocysteine to Cysteine matches as positive
        const U: usize = b'U' as usize;
        const C: usize = b'C' as usize;
        let cc = retval[(C, C)];
        retval[(U, U)] = cc;
        retval[(U, C)] = cc;
        retval[(C, U)] = cc;
        retval
    }

    /// Replace template tags by real data: `<@tmplParamName@>` by `templParamVal`
    pub fn map_template(inp_string: &[u8], tmpl_param_name: &str, templ_param_val: impl AsRef<[u8]>) -> string {
        NStr::replace(inp_string, format!("<@{tmpl_param_name}@>").as_bytes(), templ_param_val.as_ref())
    }

    /// Calculates the number of white spaces needed for fixed length parameters
    pub fn map_space_template(inp_string: &[u8], tmpl_param_name: &str, templ_param_val: &[u8], max_param_val_length: u32, spaces_format_flag: i32) -> string {
        Self::map_template(inp_string, tmpl_param_name, Self::add_spaces(templ_param_val, max_param_val_length as usize, spaces_format_flag))
    }

    /// Calculates the number of spaces and adds them to the parameter value
    pub fn add_spaces(param_val: &[u8], max_param_val_length: usize, spaces_format_flag: i32) -> string {
        let mut param_val = param_val.to_vec();
        let space_string;
        if max_param_val_length >= param_val.len() {
            let mut num_spaces = max_param_val_length - param_val.len() + 1;
            if spaces_format_flag & eSpacePosToCenter != 0 {
                num_spaces /= 2;
            }
            space_string = vec![b' '; num_spaces];
        } else {
            param_val.truncate(max_param_val_length.wrapping_sub(3));
            param_val.extend_from_slice(b"...");
            space_string = b" ".to_vec();
        }
        if spaces_format_flag & eSpacePosAtLineEnd != 0 {
            param_val = STR!(param_val, space_string);
        } else if spaces_format_flag & eSpacePosToCenter != 0 {
            param_val = STR!(space_string, param_val, space_string);
        } else {
            param_val = STR!(space_string, param_val);
        }
        if spaces_format_flag & eAddEOLAtLineStart != 0 {
            param_val.insert(0, b'\n');
        }
        if spaces_format_flag & eAddEOLAtLineEnd != 0 {
            param_val.push(b'\n');
        }
        param_val
    }

    /// Reads the protocol of links from `.ncbirc` in the current directory
    pub fn get_protocol() -> Result<string, CException> {
        let mut config_reg = CNcbiRegistry::default();
        config_reg.read(&b".ncbirc".to_vec())?;
        if config_reg.has_entry(b"BLASTFMTUTIL", b"PROTOCOL") {
            return Ok(config_reg.get(b"BLASTFMTUTIL", b"PROTOCOL"));
        }
        Ok(b"https:".to_vec())
    }

    /// Replace the tag `<@protocol@>` by http: or https:
    pub fn map_protocol(url_link: &[u8]) -> Result<string, CException> {
        if m_Protocol.read().unwrap().is_empty() {
            if Self::x_registry().is_none() {
                Self::init_config()?;
            }
            let protocol = match Self::x_registry() {
                Some(reg) if reg.has_entry(b"BLASTFMTUTIL", b"PROTOCOL") => reg.get(b"BLASTFMTUTIL", b"PROTOCOL"),
                _ => b"https:".to_vec(),
            };
            *m_Protocol.write().unwrap() = protocol;
        }
        let protocol = m_Protocol.read().unwrap().clone();
        Ok(Self::map_template(url_link, "protocol", protocol))
    }

    /// Check if accession is WGS. This cuts off the version.
    pub fn is_wgs_pattern(wgs_accession: &mut string) -> bool {
        const kWgsProjLength: usize = 4;
        const kWgsProjIDLengthMin: usize = 8;
        const kWgsProjIDLengthMax: usize = 10;
        if wgs_accession.len() < 6 {
            return false;
        }
        // Accession has version AUXO013124042.1
        if let Some(dot) = wgs_accession.iter().position(|&c| c == b'.') {
            wgs_accession.truncate(dot);
        }
        let (wgs_proj, wgs_id) = wgs_accession.split_at(kWgsProjLength.min(wgs_accession.len()));
        wgs_proj.iter().all(|c| c.is_ascii_alphabetic()) && (kWgsProjIDLengthMin..=kWgsProjIDLengthMax).contains(&wgs_id.len()) && wgs_id.iter().all(|c| c.is_ascii_digit())
    }

    /// Check if accession is WGS; if so, the name of its project
    pub fn is_wgs_accession(wgs_accession: &mut string) -> Option<string> {
        const kWgsProgNameLength: usize = 6;
        Self::is_wgs_pattern(wgs_accession).then(|| wgs_accession[..kWgsProgNameLength].to_vec())
    }

    /// Create URL for seqid that goes to entrez or trace
    pub fn get_id_url_gen(seq_url_info: &mut SSeqURLInfo, ids: &[CSeq_id]) -> Result<string, CException> {
        let mut url_link = string::new();
        let wid = deref(worst_rank_id(ids))?;

        let has_text_seq_id = Self::get_text_seq_id(ids).is_some();
        let mut temp_class_info = STR!(Self::map_tag_to_const_string("CLASS_INFO", eMapToString)?, " ");
        let mut wgs_accession = seq_url_info.accession.clone();
        let mut wgs_proj = None;
        if !matches!(wid, CSeq_id::e_Local(_) | CSeq_id::e_General(_)) {
            wgs_proj = Self::is_wgs_accession(&mut wgs_accession);
        }
        let css_inf = |temp_class_info: string| if seq_url_info.add_css_info { temp_class_info } else { string::new() };
        let target = if seq_url_info.new_win { "TARGET=\"EntrezView\"" } else { "" };
        if let Some(wgs_proj) = wgs_proj.filter(|_| seq_url_info.use_templates) {
            let wgs_url = Self::get_url_from_registry("WGS", -1)?;
            url_link = s_map_common_url_params(&wgs_url, seq_url_info)?;
            url_link = Self::map_template(&url_link, "wgsproj", wgs_proj);
            url_link = Self::map_template(&url_link, "wgsacc", wgs_accession);
        } else if has_text_seq_id {
            let l_entrez_url = if seq_url_info.use_templates { Self::get_url_from_registry("ENTREZ_TM", -1)? } else { Self::map_tag_to_html("ENTREZ") };
            url_link = s_map_common_url_params(&l_entrez_url, seq_url_info)?;
            if !seq_url_info.use_templates {
                url_link = Self::map_template(&url_link, "acc", &seq_url_info.accession);
                if !seq_url_info.defline.is_empty() {
                    temp_class_info = Self::map_template(&temp_class_info, "defline", NStr::java_script_encode(&seq_url_info.defline));
                }
                url_link = Self::map_template(&url_link, "cssInf", css_inf(temp_class_info));
                url_link = Self::map_template(&url_link, "target", target);
            }
        } else if let CSeq_id::e_General(dtg) = wid {
            // seqid general, dbtag specified
            if NStr::compare_nocase(&dtg.db, b"TI") == 0 {
                let actual_id = Self::get_gnl_id(dtg);
                if seq_url_info.use_templates {
                    let l_trace_url = Self::get_url_from_registry("TRACE_CGI", -1)?;
                    url_link = STR!(l_trace_url, "?cmd=retrieve&dopt=fasta&val=", actual_id, "&RID=", seq_url_info.rid);
                } else {
                    url_link = Self::map_template(&Self::map_tag_to_html("TRACE"), "val", actual_id);
                    if !seq_url_info.defline.is_empty() {
                        temp_class_info = Self::map_template(&temp_class_info, "defline", &seq_url_info.defline);
                    }
                    url_link = Self::map_template(&url_link, "cssInf", css_inf(temp_class_info));
                    url_link = Self::map_template(&url_link, "rid", &seq_url_info.rid);
                }
            }
        } else if wid.is_local() {
            Self::get_url_from_registry("LOCAL_ID", -1)?; // reads the registry
            let user_url = match Self::x_registry() {
                Some(reg) => reg.get(b"LOCAL_ID", if seq_url_info.add_css_info { b"TOOL_URL_ALIGN" } else { b"TOOL_URL" }),
                None => string::new(),
            };
            let mut id_string = string::new();
            wid.get_label(&mut id_string, eContent, CSeq_id::fLabel_Default);
            url_link = Self::map_template(&user_url, "seq_id", NStr::url_encode(&id_string));
            url_link = Self::map_template(&url_link, "db_name", NStr::url_encode(&seq_url_info.database));
            url_link = Self::map_template(&url_link, "taxid", seq_url_info.taxid.to_string());
            if !seq_url_info.defline.is_empty() {
                temp_class_info = Self::map_template(&temp_class_info, "defline", &seq_url_info.defline);
            }
            url_link = Self::map_template(&url_link, "cssInf", css_inf(temp_class_info));
            url_link = Self::map_template(&url_link, "title", id_string);
            url_link = Self::map_template(&url_link, "target", target);
        }
        url_link = Self::map_protocol(&url_link)?;
        seq_url_info.seq_url = url_link.clone();
        Ok(url_link)
    }

    /// Create URL for seqid
    pub fn get_id_url(seq_url_info: &mut SSeqURLInfo, ids: &[CSeq_id]) -> Result<string, CException> {
        let mut url_link = string::new();
        let user_url = seq_url_info.user_url.clone();
        let user_url_has = |s: &str| NStr::contains(&user_url, s.as_bytes());

        if !user_url.is_empty() && !((user_url_has("dumpgnl.cgi") && seq_url_info.gi > ZERO_GI) || user_url_has("maps.cgi")) {
            let mut tool_url_params = string::new();
            if let Some(reg) = Self::x_registry()
                && !seq_url_info.blast_type.is_empty()
                && seq_url_info.blast_type != b"newblast"
            {
                tool_url_params = reg.get(&seq_url_info.blast_type, b"TOOL_URL_PARAMS");
            }
            let url_with_parameters = if !tool_url_params.is_empty() {
                s_map_url_link(&STR!(user_url, tool_url_params), seq_url_info, ids)?
            } else if user_url_has("sra.cgi") {
                Self::build_sra_url(ids, &user_url)
            } else {
                let i = &*seq_url_info;
                Self::build_user_url(ids, i.taxid, &user_url, &i.database, i.is_db_na, &i.rid, i.query_number, i.is_align_link)
            };
            if !url_with_parameters.is_empty() {
                if !seq_url_info.use_templates {
                    let mut defline_info = string::new();
                    if seq_url_info.add_css_info {
                        defline_info = Self::map_tag_to_const_string("CLASS_INFO", eMapToString)?;
                        if !seq_url_info.defline.is_empty() {
                            defline_info = Self::map_template(&defline_info, "defline", &seq_url_info.defline);
                        }
                    }
                    url_link = STR!("<a title=\"Show report for ", seq_url_info.accession, "\" ", defline_info, "href=\"");
                }
                url_link.extend_from_slice(&url_with_parameters);
                if !seq_url_info.use_templates {
                    url_link.extend_from_slice(b"\">");
                }
            }
        } else {
            // use entrez or dbtag specified
            url_link = Self::get_id_url_gen(seq_url_info, ids)?;
        }
        seq_url_info.seq_url = url_link.clone();
        Ok(url_link)
    }

    /// Create URL for seqid that goes to entrez or trace, of a sequence in the scope
    pub fn get_id_url_of(seq_url_info: &mut SSeqURLInfo, id: &CSeq_id, scope: &CScope) -> Result<string, CException> {
        let handle = deref(scope.get_bioseq_handle(id)?)?;
        seq_url_info.blast_type = NStr::truncate_spaces(&seq_url_info.blast_type.to_ascii_lowercase()).to_vec();
        if seq_url_info.taxid == INVALID_TAX_ID {
            // taxid is not set
            seq_url_info.taxid = 0;
            if seq_url_info.advanced_view || [&b"mapview"[..], b"mapview_prev", b"gsfasta", b"gsfasta_prev"].contains(&&seq_url_info.blast_type[..]) {
                seq_url_info.taxid = Self::get_taxid_for_seqid(id, scope);
            }
        }
        Self::get_id_url(seq_url_info, handle.get_ids())
    }

    /// Set the database as gi type
    pub fn get_db_type(actual_aln_list: &CSeq_align_set, scope: &CScope) -> Result<DbType, CException> {
        // determine if the database has gi by looking at the 1st hit. Could be wrong but simple for now
        let subject_id = deref(actual_aln_list.first())?.get_seq_id(1)?;
        if !subject_id.is_local()
            && let Some(handle_temp) = scope.get_bioseq_handle(subject_id)?
        {
            if find_gi(handle_temp.get_ids()) > ZERO_GI || Self::is_text_seq_id(subject_id) {
                return Ok(eDbGi);
            } else if let CSeq_id::e_General(dtg) = subject_id
                && NStr::compare_nocase(&dtg.db, b"TI") == 0
            {
                return Ok(eDbGeneral);
            }
        }
        Ok(eDbTypeNotSet)
    }

    /// If a Seq-align-set contains calculated params, extract them from one alignment
    pub fn get_seq_align_calc_params(aln: &CSeq_align) -> Result<SSeqAlignSetCalcParams, CException> {
        let mut use_this_gi = Vec::new();
        let s = Self::get_aln_scores(aln, &mut use_this_gi)?;
        Ok(SSeqAlignSetCalcParams {
            sum_n: if s.sum_n == -1 { 1 } else { s.sum_n },
            id: aln.get_seq_id(1)?.clone(),
            use_this_gi,
            bit_score: s.bits,
            raw_score: s.score,
            evalue: s.evalue,
            r#match: s.num_ident,
            subj_range: CRange::new(0, 0),
            flip: false,
            ..Default::default()
        })
    }

    /// Calculates the scores of one hit; none if it has no alignments
    pub fn get_seq_align_set_calc_params(aln: &CSeq_align_set, query_length: i32, do_translation: bool) -> Result<Option<SSeqAlignSetCalcParams>, CException> {
        let Some(front) = aln.first() else { return Ok(None) };
        let mut seq_set_info = Self::get_seq_align_calc_params(front)?;

        let mut total_bits = 0.;
        let mut highest_bits = 0.;
        let mut lowest_evalue = 0.;
        let mut highest_length = 1;
        let mut highest_ident = 0;
        let mut total_len = 0f64;

        (seq_set_info.subj_range, seq_set_info.master_covered_length, seq_set_info.flip) = Self::get_seq_align_coverage_params(aln)?;
        seq_set_info.percent_coverage = (0.5 + 100i32.wrapping_mul(seq_set_info.master_covered_length) as f64 / query_length as f64) as i32;
        if seq_set_info.percent_coverage > 100 {
            seq_set_info.percent_coverage = 99;
        }

        for iter in aln.iter() {
            let align_length = Self::get_alignment_length(iter, do_translation)?;
            total_len += align_length as f64;
            let s = Self::get_aln_scores(iter, &mut Vec::new())?;
            total_bits += s.bits;

            if s.bits > highest_bits {
                // this is the replacement condition (WB-1175)
                highest_length = align_length;
                highest_ident = s.num_ident;
                highest_bits = s.bits;
                lowest_evalue = s.evalue;
            }
        }
        seq_set_info.r#match = highest_ident;
        seq_set_info.align_length = highest_length;
        seq_set_info.percent_identity = Self::get_percent_identity(seq_set_info.r#match, seq_set_info.align_length);
        seq_set_info.total_bit_score = total_bits;
        seq_set_info.bit_score = highest_bits;
        seq_set_info.evalue = lowest_evalue;
        seq_set_info.hsp_num = aln.len() as i32;
        seq_set_info.total_len = total_len as i64;
        Ok(Some(seq_set_info))
    }

    /// The percent identity of the alignment with the highest score, or -1 without alignments
    pub fn get_seq_align_set_calc_percent_ident(aln: &CSeq_align_set, do_translation: bool) -> Result<f64, CException> {
        if aln.is_empty() {
            return Ok(-1.);
        }
        let mut highest_bits = 0.;
        let mut highest_length = 1;
        let mut highest_ident = 0;
        for iter in aln.iter() {
            let align_length = Self::get_alignment_length(iter, do_translation)?;
            let s = Self::get_aln_scores(iter, &mut Vec::new())?;
            if s.bits > highest_bits {
                // this is the replacement condition (WB-1175)
                highest_length = align_length;
                highest_ident = s.num_ident;
                highest_bits = s.bits;
            }
        }
        Ok(Self::get_percent_identity(highest_ident, highest_length))
    }

    fn x_use_this_seqids(aln: &CSeq_align) -> impl Iterator<Item = &string> {
        let user = aln.ext.as_ref().and_then(|ext| ext.first()).filter(|user| matches!(&user.type_, CObject_id::e_Str(s) if s == b"use_this_seqid"));
        user.into_iter().flat_map(|user| &user.data).flat_map(|field| match (&field.label, &field.data) {
            (CObject_id::e_Str(label), CUser_field_C_Data::e_Strs(strs)) if label == b"SEQIDS" => &strs[..],
            _ => &[],
        })
    }

    /// Get a list of gi's from the user object of an alignment
    pub fn get_use_this_sequence_gi(aln: &CSeq_align, use_this_gi: &mut Vec<TGi>) -> Result<(), CException> {
        for acc_iter in Self::x_use_this_seqids(aln) {
            // will be used when switch to 64bit GIs
            if acc_iter.starts_with(k_GiPrefix) {
                use_this_gi.push(s_string_to_gi(&s_without_prefix(acc_iter, k_GiPrefix))?);
            }
        }
        Ok(())
    }

    /// Get a list of ids from the user object of an alignment
    pub fn get_use_this_sequence(aln: &CSeq_align, use_this_seq: &mut Vec<string>) {
        use_this_seq.extend(Self::x_use_this_seqids(aln).cloned());
    }

    /// If a Seq-align-set contains the scores of the whole hit, extract them from the first alignment
    pub fn get_seq_align_set_calc_params_from_asn(aln_set: &CSeq_align_set) -> Result<SSeqAlignSetCalcParams, CException> {
        let aln = s_front(aln_set)?;
        let mut s = SSeqAlignSetCalcParams { evalue: -1., bit_score: -1., total_bit_score: -1., percent_coverage: -1, percent_identity: -1., raw_score: -1, sum_n: -1, ..Default::default() };
        let mut total_len = 0.;
        let has_score = s_get_blast_score_set(aln.score.as_deref().unwrap_or_default(), &mut s, &mut total_len)?;
        if !has_score && let Some(scores) = s_get_segs_scores(aln)? {
            s_get_blast_score_set(scores, &mut s, &mut total_len)?;
        }

        let mut use_this_seq = Vec::new();
        if s.use_this_gi.is_empty() {
            Self::get_use_this_sequence(aln, &mut use_this_seq);
        } else {
            use_this_seq = s_num_gi_to_string_gi_list(&s.use_this_gi);
        }
        s.total_len = total_len as i64;
        s.sum_n = if s.sum_n == -1 { 1 } else { s.sum_n };
        s.id = aln.get_seq_id(1)?.clone();
        s.use_this_gi = Self::string_gi_to_num_gi_list(&use_this_seq)?; // for backward compatability
        s.use_this_seq = use_this_seq;
        s.subj_range = CRange::new(0, 0);
        Ok(s)
    }

    /// Convert string gis in the format 'gi:<gi>' to numbers
    pub fn string_gi_to_num_gi_list(use_this_seq: &[string]) -> Result<Vec<TGi>, CException> {
        let mut use_this_gi = Vec::new();
        for iter_seq in use_this_seq {
            let (str_gi, is_gi) = s_use_this_seq_to_text_seq_id(iter_seq);
            if is_gi {
                use_this_gi.push(s_string_to_gi(&str_gi)?);
            }
        }
        Ok(use_this_gi)
    }

    /// Check if seqID is present in use_this_seq list: `(found, isGiList)`
    pub fn match_seq_in_seq_list(cur_gi: TGi, seq_id: &CSeq_id, use_this_seq: &[string]) -> Result<(bool, bool), CException> {
        let cur_seq_id = Self::get_label(seq_id, true); // uses GetSeqIdString(true)
        let mut is_gi = false;
        for iter_seq in use_this_seq {
            let use_this;
            (use_this, is_gi) = s_use_this_seq_to_text_seq_id(iter_seq);
            if if is_gi { cur_gi == s_string_to_gi(&use_this)? } else { cur_seq_id == use_this } {
                return Ok((true, is_gi));
            }
        }
        Ok((false, is_gi))
    }

    /// Scan the the list of blast deflines and find seqID to be use in display
    pub fn get_display_ids(handle: &CBioseq_Handle, aln_id: &CSeq_id, use_this_seq: &[string]) -> Result<SDisplayIds, CException> {
        let bdl = extract_blast_deflines(handle)?;
        let mut r = SDisplayIds::default();
        if bdl.is_empty() {
            r.wid = worst_rank_id(handle.get_ids()).cloned();
            r.gi = find_gi(handle.get_ids());
            r.text_seq_id = Self::get_label(deref(r.wid.as_ref())?, true); // uses GetSeqIdString(true)
            return Ok(r);
        }
        for iter in &bdl {
            let cur_gi = find_gi(&iter.seqid);
            r.wid = worst_rank_id(&iter.seqid).cloned();
            let wid = deref(r.wid.as_ref())?;
            if let Some(taxid) = iter.taxid {
                r.taxid = taxid;
            }
            let found = if use_this_seq.is_empty() { s_has_aln_id(&iter.seqid, aln_id) } else { Self::match_seq_in_seq_list(cur_gi, wid, use_this_seq)?.0 };
            if found {
                r.gi = cur_gi;
                r.text_seq_id = Self::get_label(wid, true);
                break;
            }
        }
        Ok(r)
    }

    /// Scan the the list of blast deflines and find gi to be use in display. That of an alignment is searched if
    /// `use_this_gi` is empty.
    pub fn get_display_gi(bdl: &[CBlast_def_line], aln_id: &CSeq_id, use_this_gi: &[TGi]) -> TGi {
        for iter in bdl {
            let cur_gi = find_gi(&iter.seqid);
            if if use_this_gi.is_empty() { s_has_aln_id(&iter.seqid, aln_id) } else { use_this_gi.contains(&cur_gi) } {
                return cur_gi;
            }
        }
        ZERO_GI
    }

    /// Calculate Uniq seq coverage for blastn: of the query, from the parts of the subject that are aligned for the
    /// first time
    pub fn get_uniq_seq_coverage(alnset: &CSeq_align_set) -> Result<i32, CException> {
        let Some(m_itr) = alnset.first() else { return Ok(0) };
        let is_den_diag = matches!(m_itr.segs, CSeq_align_C_Segs::e_Dendiag(_));

        let mut subj_rng_coll = CRangeCollection::new(m_itr.get_seq_range(1)?);
        let mut query_rng_coll = CRangeCollection::new(s_normal_range(m_itr.get_seq_range(0)?));

        for m_itr in &alnset[1..] {
            let align_subj_rng = m_itr.get_seq_range(1)?;
            // subject range should always be on the positive strand
            debug_assert!(align_subj_rng.get_to() > align_subj_rng.get_from());
            let mut coll = CRangeCollection::new(align_subj_rng);
            coll.subtract_coll(&subj_rng_coll);

            if coll.is_empty() {
                continue;
            }

            if coll[0] == align_subj_rng {
                query_rng_coll.combine_with(&s_normal_range(m_itr.get_seq_range(0)?));
                subj_rng_coll.combine_with(&align_subj_rng);
            } else {
                for subj_rng in coll.iter() {
                    let from_dendiag;
                    let denseg_aln = if is_den_diag {
                        from_dendiag = Self::create_denseg_from_dendiag(m_itr)?;
                        &from_dendiag
                    } else {
                        m_itr
                    };
                    let map = CAlnMap::new(Cow::Borrowed(get_denseg(denseg_aln)?));
                    let subj_aln_start = map.get_aln_pos_from_seq_pos(1, subj_rng.get_from(), eNone, true)?;
                    let subj_aln_end = map.get_aln_pos_from_seq_pos(1, subj_rng.get_to(), eNone, true)?;
                    let query_rng = CRange::new(
                        map.get_seq_pos_from_aln_pos(0, subj_aln_start as TSeqPos, eNone, true)? as TSeqPos,
                        map.get_seq_pos_from_aln_pos(0, subj_aln_end as TSeqPos, eNone, true)? as TSeqPos,
                    );
                    query_rng_coll.combine_with(&s_normal_range(query_rng));
                    subj_rng_coll.combine_with(subj_rng);
                }
            }
        }
        Ok(query_rng_coll.get_covered_length() as i32)
    }

    /// Get title of a sequence: all titles, each with a space after it
    pub fn get_title(bh: &CBioseq_Handle) -> Result<string, CException> {
        let mut t = string::new();
        for desc_t in seqdesc_ci(bh, CSeqdesc_E_Choice::e_Title, 0)? {
            if let CSeqdesc::e_Title(title) = desc_t {
                t.extend_from_slice(&title);
                t.push(b' ');
            }
        }
        Ok(t)
    }

    /// Get sequence id with no database source (bare accession)
    pub fn get_bare_id(id: &CSeq_id) -> string {
        if matches!(id, CSeq_id::e_Gi(_) | CSeq_id::e_Prf(_) | CSeq_id::e_Pir(_)) { id.as_fasta_string() } else { id.get_seq_id_string(true) }
    }

    /// `GetTextSeqID(seqID)`: is it a text seqid, or of PDB, a patent or a gi?
    pub fn is_text_seq_id(seq_id: &CSeq_id) -> bool {
        seq_id.get_textseq_id().is_some() || matches!(seq_id, CSeq_id::e_Pdb(_) | CSeq_id::e_Patent(_) | CSeq_id::e_Gi(_))
    }

    /// `GetTextSeqID(ids, textSeqID)`: the first text seqid, or else that of PDB or a patent
    pub fn get_text_seq_id(ids: &[CSeq_id]) -> Option<string> {
        let seq_id = find_textseq_id(ids).or_else(|| get_seq_id_by_type(ids, CSeq_id_E_Choice::e_Pdb)).or_else(|| get_seq_id_by_type(ids, CSeq_id_E_Choice::e_Patent))?;
        let mut text_seq_id = string::new();
        seq_id.get_label(&mut text_seq_id, eContent, CSeq_id::fLabel_Default);
        Some(text_seq_id)
    }
}

/// What `GetDisplayIds` finds
#[derive(Clone, Default)]
pub struct SDisplayIds {
    pub wid: Option<CSeq_id>,
    pub gi: TGi,
    pub taxid: TTaxId,
    /// empty if no defline fits
    pub text_seq_id: string,
}

/// `aln.GetSegs().GetDenseg()`
pub fn get_denseg(aln: &CSeq_align) -> Result<&CDense_seg, CException> {
    match &aln.segs {
        CSeq_align_C_Segs::e_Denseg(ds) => Ok(ds),
        segs => NCBI_THROW!(CInvalidChoiceSelection, eFail, STR!("CSeq_align_Base::C_Segs::GetDenseg(): Invalid choice selection: Seq-align.segs.", segs.which().selection_name())),
    }
}

fn s_get_aln_scores(aln: &CSeq_align, use_this_gi: &mut Vec<TGi>) -> Result<SAlnScores, CException> {
    let mut s = SAlnScores { score: -1, bits: -1., evalue: -1., sum_n: -1, num_ident: -1, comp_adj_method: 0 };
    // look for scores at seqalign level first
    let has_score = s_get_blast_score(aln.score.as_deref().unwrap_or_default(), &mut s, use_this_gi)?;
    // look at the seg level
    if !has_score && let Some(scores) = s_get_segs_scores(aln)? {
        s_get_blast_score(scores, &mut s, use_this_gi)?;
    }
    Ok(s)
}

/// Fills one of the database information structures
/// `GetBlastDbInfo` for databases at NCBI
fn s_get_remote_blast_db_info(blastdb_names: &string, is_protein: bool, dbfilt_algorithm: i32) -> Result<Vec<SDbInfo>, CException> {
    static rmt_blast_services: Mutex<CBlastServices> = Mutex::new(CBlastServices::new());
    let mut found_all = false;
    let mut missing_names = vec![];
    let all_db_info = rmt_blast_services.lock().unwrap_or_else(|e| e.into_inner()).get_database_info(blastdb_names, is_protein, &mut found_all, Some(&mut missing_names))?;
    if !missing_names.is_empty() {
        NCBI_THROW!(CSeqDBException, eFileErr, STR!("'", missing_names.concat(), "' not found on NCBI servers.\n"));
    }
    let mut retval = Vec::with_capacity(all_db_info.len());
    for dbinfo in all_db_info {
        let mut info = SDbInfo { is_protein, name: dbinfo.database.name, definition: dbinfo.description, ..Default::default() };
        if info.definition.is_empty() {
            info.definition = info.name.clone();
        }
        info.date = CTime::from_string(&dbinfo.last_updated, kDefaultFormatTime)?.as_string(b"b d, Y H:m P")?;
        info.total_length = dbinfo.total_length;
        info.number_seqs = dbinfo.num_sequences as i32;
        if info.total_length < 0 {
            let kDbName = NStr::truncate_spaces(&info.name).to_vec();
            s_fill_db_info_locally(&kDbName, &mut info, dbfilt_algorithm)?;
        }
        retval.push(info);
    }
    Ok(retval)
}

fn s_fill_db_info_locally(dbname: &string, info: &mut SDbInfo, dbfilt_algorithm: i32) -> Result<(), CException> {
    let seqdb = CSeqDB::new(dbname, if info.is_protein { ESeqType::eProtein } else { ESeqType::eNucleotide }, None, None)?;
    info.name = seqdb.get_db_name_list().clone();
    info.definition = seqdb.get_title()?;
    if info.definition.is_empty() {
        info.definition = info.name.clone();
    }
    info.date = seqdb.get_date()?;
    info.total_length = seqdb.get_total_length() as i64;
    info.number_seqs = seqdb.get_num_seqs();

    // Process the filtering algorithm IDs
    info.filt_algorithm_name.clear();
    info.filt_algorithm_options.clear();
    if dbfilt_algorithm != -1 {
        let mut filtering_algorithm = string::new();
        seqdb.get_mask_algorithm_details(dbfilt_algorithm, &mut filtering_algorithm, &mut info.filt_algorithm_name, &mut info.filt_algorithm_options)?;
    }
    Ok(())
}
