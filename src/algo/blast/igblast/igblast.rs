//! algo/blast/igblast/igblast: search of the V, D, J and C genes of immunoglobulins and T cell receptors, and
//! annotation of the queries.
//!
//! Left out: the Entrez query and the RID of a remote search, which no program uses. `Run()` returns the
//! `CIgBlastResults` themselves instead of a set of their base class, so nobody needs `dynamic_cast`.
//! `CScope::RemoveBioseq` is not ported; the two scopes in `x_annotate_domain` never hold anything but the one
//! sequence that is removed, so they are emptied. A line of 256 letters or more in an annotation file makes the
//! original read forever (its stream has failed, but is not at the end); here it is an error.
use ncbi_toolkit::c_compat::path_of_bytes;
use crate::algo::blast::api::bl2seq::CBl2Seq;
use crate::algo::blast::api::blast_exception::CBlastException;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsFactory, CBlastOptionsHandle};
use crate::algo::blast::api::blast_results::{CBlastAncillaryData, CSearchResultSet, CSearchResults};
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::local_blast::CLocalBlast;
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::remote_blast::CRemoteBlast;
use crate::algo::blast::api::sseqloc::{CBlastQueryVector, SSeqLoc};
use crate::algo::blast::api::uniform_search::CSearchDatabase;
use crate::algo::blast::composition_adjustment::composition_constants::eNoCompositionBasedStats;
use crate::algo::blast::core::blast_message::eBlastSevError;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CFile;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbiutil::std_list_sort;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqlocinfo::{CSeqLocInfo, TMaskedQueryRegions};
use ncbi_toolkit::objects::seqloc::seq_id::*;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::align_format::align_format_util::get_denseg;
use ncbi_toolkit::objtools::alnmgr::alnmap::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::seq_db_resolve_db_path;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::rc::Rc;
use std::sync::Arc;

/// `CIgBlastVersion`: Keeps track of the version of IgBLAST in the NCBI C++ toolkit.
pub const kIgBlastVersion: (i32, i32, i32) = (1, 22, 0);

/// `CIgBlastVersion().Print()`
pub fn igblast_version_print() -> string {
    format!("{}.{}.{}", kIgBlastVersion.0, kIgBlastVersion.1, kIgBlastVersion.2).into_bytes()
}

const max_allowed_VJ_distance_with_D: i32 = 225;
const max_allowed_VJ_distance_without_D: i32 = 50;
const max_allowed_VD_distance: i32 = 120;
const max_allowed_j_deletion: i32 = 32;
const extend_length5end: i32 = 30;
const extend_length3end: i32 = 15;
const max_J_length: i32 = 70;
const max_allowed_V_end_to_J_end: i32 = max_allowed_VJ_distance_with_D + max_J_length;
const max_v_j_overlap: i32 = 7;
const j_wordsize: i32 = 7;

/// `CSeq_align::eScore_Score`, `eScore_EValue`
const eScore_Score: &[u8] = b"score";
const eScore_EValue: &[u8] = b"e_value";

#[derive(Clone, Default)]
pub struct CIgBlastOptions {
    // the germline database search must be carried out locally
    /// search molecular type
    pub m_IsProtein: bool,
    /// the origin of species
    pub m_Origin: string,
    /// domain system for annotation
    pub m_DomainSystem: string,
    /// ig or tcr?
    pub m_SequenceType: string,
    /// the word size for D gene search
    pub m_Min_D_match: i32,
    /// the mismatch penalty for V gene search
    pub m_V_penalty: i32,
    /// the mismatch penalty for D gene search
    pub m_D_penalty: i32,
    /// the mismatch penalty for J gene search
    pub m_J_penalty: i32,
    /// auxulary file name
    pub m_AuxFilename: string,
    /// D gene frame definition file
    pub m_DFrameFileName: string,
    /// custom internal data
    pub m_CustomInternalData: string,
    /// internal data path
    pub m_IgDataPath: string,
    /// user specified germline database
    /// 0-2: user specified V, D, J; 3: the default V gl db; 4: C gene
    pub m_Db: [Option<Rc<CLocalDbAdapter>>; 5],
    /// number of VDJC alignments to show
    pub m_NumAlign: [i32; 4],
    /// should alignment restrict to V
    pub m_FocusV: bool,
    /// should translation be displayed
    pub m_Translate: bool,
    pub m_ExtendAlign5end: bool,
    pub m_ExtendAlign3end: bool,
    pub m_MinVLength: i32,
    pub m_MinJLength: i32,
    pub m_DetectOverlap: bool,
    pub m_AirrField: Vec<string>,
}

#[derive(Clone, Debug)]
pub struct CIgAnnotation {
    /// hit is on minus strand of the query
    pub m_MinusStrand: bool,
    /// Top match germline gene ID
    pub m_TopGeneIds: Vec<string>,
    /// chain types of the query (\[0\]) and subjects (\[1:\])
    pub m_ChainType: Vec<string>,
    /// chain type to show to user. Normally this is the same as m_ChainType\[0\] but could be different
    /// in case o TCRA/D chains which can use both JA and JD
    pub m_ChainTypeToShow: string,
    /// The (start) and (end offset + 1) for VDJC
    pub m_GeneInfo: [i32; 8],
    /// Coding frame start offset for V start, V end, J start
    pub m_FrameInfo: [i32; 3],
    /// The (start) and (end offset) for FWR1, CDR1, FWR2, CDR2, FWR3, CDR3 domains
    /// note: the first and last domains are be extended
    pub m_DomainInfo: [i32; 12],
    /// The (start) and (end offset) for FWR1, CDR1, FWR2, CDR2, FWR3, CDR3 domains on topV sequence
    pub m_DomainInfo_S: [i32; 10],
    /// CDr3 start, stop, FWR4 start, stop, extra number of bases past last J codon (i.e., m_Fwr4EndOffset in
    /// CIgAnnotationInfo
    pub m_JDomain: [i32; 5],
    /// start and end
    pub m_CDomain: [i32; 2],
    pub m_DframeStart: i32,
}

impl Default for CIgAnnotation {
    fn default() -> Self {
        CIgAnnotation {
            m_MinusStrand: false,
            m_TopGeneIds: vec![b"N/A".to_vec(); 4],
            m_ChainType: vec![],
            m_ChainTypeToShow: string::new(),
            m_GeneInfo: [-1; 8],
            m_FrameInfo: [-1; 3],
            m_DomainInfo: [-1; 12],
            m_DomainInfo_S: [-1; 10],
            m_JDomain: [-1; 5],
            m_CDomain: [-1; 2],
            m_DframeStart: -1,
        }
    }
}

#[derive(Default)]
pub struct CIgAnnotationInfo {
    m_DomainIndex: BTreeMap<string, i32>,
    m_DomainData: Vec<i32>,
    m_DomainChainType: BTreeMap<string, string>,
    m_FrameOffset: BTreeMap<string, i32>,
    m_DJChainType: BTreeMap<string, string>,
    m_JDomainInfo: BTreeMap<string, i32>,
    /// extra number of bases past J end
    m_Fwr4EndOffset: BTreeMap<string, i32>,
}

fn s_read_lines_from_file(r#fn: &string, lines: &mut Vec<string>) -> Result<(), CException> {
    lines.clear();
    if CFile::new(r#fn).exists()
        && let Ok(data) = std::fs::read(path_of_bytes(r#fn))
    {
        // `getline` reaches the end of the file in a last line without '\n', which is then not used
        let mut rest = &data[..];
        while let Some(end) = rest.iter().position(|&c| c == b'\n') {
            let mut line = &rest[..end];
            rest = &rest[end + 1..];
            if line.len() > 255 {
                NCBI_THROW!(CBlastException, eInvalidArgument, STR!("A line of ", r#fn, " is longer than 255 characters"));
            }
            if let Some(nul) = line.iter().position(|&c| c == 0) {
                line = &line[..nul];
            }
            if line.first() == Some(&b'#') {
                continue;
            }
            lines.push(line.to_vec());
        }
    }
    Ok(())
}

fn s_tokens(l: &string) -> Result<Vec<string>, CException> {
    let mut tokens = vec![];
    NStr::split(l, b" \t\n\r", &mut tokens, NStr::fSplit_Tokenize)?;
    Ok(tokens)
}

/// `tokens[i]`, which the original does not check
fn s_token(tokens: &[string], i: usize) -> Result<&string, CException> {
    match tokens.get(i) {
        Some(token) => Ok(token),
        None => NCBI_THROW!(CBlastException, eInvalidArgument, STR!("Too few fields in an annotation file for ", tokens[0])),
    }
}

/// `NStr::StringToInt(tokens[i])`
fn s_token_int(tokens: &[string], i: usize) -> Result<i32, CException> {
    NStr::string_to_int(s_token(tokens, i)?, 0, 10)
}

impl CIgAnnotationInfo {
    pub fn new(ig_opt: &CIgBlastOptions) -> Result<Self, CException> {
        let mut r = CIgAnnotationInfo::default();
        let mut lines = vec![];

        // read domain info from pdm or ndm file
        let suffix = if ig_opt.m_IsProtein { ".pdm." } else { ".ndm." };
        let path = STR!(ig_opt.m_IgDataPath, "/", ig_opt.m_Origin, "/", ig_opt.m_Origin, suffix, ig_opt.m_DomainSystem);
        let mut r#fn = seq_db_resolve_db_path(&path)?;

        if !ig_opt.m_CustomInternalData.is_empty() {
            // use custom data
            r#fn = ig_opt.m_CustomInternalData.clone();
        }
        if r#fn.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Domain annotation data file could not be found in [internal_data] directory");
        }
        s_read_lines_from_file(&r#fn, &mut lines)?;
        let mut index = 0;
        for l in &lines {
            let tokens = s_tokens(l)?;
            if !tokens.is_empty() {
                r.m_DomainIndex.insert(tokens[0].clone(), index);
                for i in 1..11 {
                    r.m_DomainData.push(s_token_int(&tokens, i)?);
                }
                index += 10;
                r.m_DomainChainType.insert(tokens[0].clone(), s_token(&tokens, 11)?.clone());
                let frame = s_token_int(&tokens, 12)?;
                if frame != -1 {
                    r.m_FrameOffset.insert(tokens[0].clone(), frame);
                }
            }
        }

        // read J frame info from aux files
        if ig_opt.m_IsProtein {
            return Ok(r);
        }
        s_read_lines_from_file(&ig_opt.m_AuxFilename, &mut lines)?;
        if lines.is_empty() {
            err_post(eDiag_Warning, b"Auxilary data file could not be found");
        }
        for l in &lines {
            let tokens = s_tokens(l)?;
            if !tokens.is_empty() {
                let frame = s_token_int(&tokens, 1)?;
                if frame != -1 {
                    r.m_FrameOffset.insert(tokens[0].clone(), frame);
                }
                // just backward compatible as there was no such field
                if (3..=5).contains(&tokens.len()) {
                    r.m_DJChainType.insert(tokens[0].clone(), tokens[2].clone());
                }
                if (4..=5).contains(&tokens.len()) {
                    r.m_JDomainInfo.insert(tokens[0].clone(), s_token_int(&tokens, 3)?);
                }
                if tokens.len() == 5 {
                    r.m_Fwr4EndOffset.insert(tokens[0].clone(), s_token_int(&tokens, 4)?);
                }
            }
        }

        // read D frame definition
        if !ig_opt.m_DFrameFileName.is_empty() {
            s_read_lines_from_file(&ig_opt.m_DFrameFileName, &mut lines)?;
            if lines.is_empty() {
                err_post(eDiag_Warning, b"D gene frame definition file could not be found");
            }
            for l in &lines {
                let tokens = s_tokens(l)?;
                if !tokens.is_empty() {
                    let frame = s_token_int(&tokens, 1)?;
                    if frame != -1 {
                        r.m_FrameOffset.insert(tokens[0].clone(), frame);
                    }
                }
            }
        }
        Ok(r)
    }

    pub fn get_domain_info(&self, sid: &string, domain_info: &mut [i32; 10]) -> bool {
        if let Some(&index) = self.m_DomainIndex.get(sid) {
            let index = index as usize;
            domain_info.copy_from_slice(&self.m_DomainData[index..index + 10]);
            return true;
        }
        false
    }

    pub fn get_domain_chain_type(&self, sid: &string) -> string {
        self.m_DomainChainType.get(sid).cloned().unwrap_or_else(|| b"N/A".to_vec())
    }

    pub fn get_frame_offset(&self, sid: &string) -> i32 {
        self.m_FrameOffset.get(sid).copied().unwrap_or(-1)
    }

    pub fn get_jdomain(&self, sid: &string) -> i32 {
        self.m_JDomainInfo.get(sid).copied().unwrap_or(-1)
    }

    pub fn get_fwr4_end_offset(&self, sid: &string) -> i32 {
        self.m_Fwr4EndOffset.get(sid).copied().unwrap_or(-1)
    }

    pub fn get_djchain_type(&self, sid: &string) -> string {
        self.m_DJChainType.get(sid).cloned().unwrap_or_else(|| b"N/A".to_vec())
    }
}

pub struct CIgBlastResults {
    /// the base class
    m_Results: Arc<CSearchResults>,
    pub m_NumActualV: i32,
    pub m_NumActualD: i32,
    pub m_NumActualJ: i32,
    pub m_NumActualC: i32,
    m_Annotation: CIgAnnotation,
}

impl std::ops::Deref for CIgBlastResults {
    type Target = Arc<CSearchResults>;
    fn deref(&self) -> &Arc<CSearchResults> {
        &self.m_Results
    }
}

impl CIgBlastResults {
    /// Constructor
    /// `query`: List of query identifiers; `align`: alignments for a single query sequence; `errs`: error messages for
    /// this query sequence; `ancillary_data`: Miscellaneous output from the blast engine
    pub fn new(query: Option<CSeq_id>, align: Option<Arc<CSeq_align_set>>, errs: TQueryMessages, ancillary_data: Option<Arc<CBlastAncillaryData>>) -> Self {
        CIgBlastResults {
            m_Results: s_new_search_results(query, align, errs, ancillary_data),
            m_NumActualV: 0,
            m_NumActualD: 0,
            m_NumActualJ: 0,
            m_NumActualC: 0,
            m_Annotation: CIgAnnotation::default(),
        }
    }

    pub fn get_ig_annotation(&self) -> &CIgAnnotation {
        &self.m_Annotation
    }

    pub fn set_ig_annotation(&mut self) -> &mut CIgAnnotation {
        &mut self.m_Annotation
    }
}

/// The results of `CIgBlast::Run`, one for each query
pub type TIgBlastResultSet = Vec<CIgBlastResults>;

fn s_new_search_results(query: Option<CSeq_id>, align: Option<Arc<CSeq_align_set>>, errs: TQueryMessages, ancillary_data: Option<Arc<CBlastAncillaryData>>) -> Arc<CSearchResults> {
    Arc::new(CSearchResults::new(query, align, errs, ancillary_data, None, None))
}

/// `scope.GetBioseqHandle(id).GetBioseqLength()`
fn s_get_bioseq_length(scope: &CScope, id: &CSeq_id) -> Result<i32, CException> {
    Ok(deref(scope.get_bioseq_handle(id)?)?.get_bioseq_length()? as i32)
}

fn s_score(align: &CSeq_align) -> i32 {
    align.get_named_score_int(eScore_Score).unwrap_or(0)
}

fn s_evalue(align: &CSeq_align) -> f64 {
    align.get_named_score_real(eScore_EValue).unwrap_or(0.0)
}

fn s_get_label(align: &CSeq_align) -> Result<string, CException> {
    let mut id = string::new();
    align.get_seq_id(1)?.get_label(&mut id, eContent, CSeq_id::fLabel_Default);
    Ok(id)
}

/// `str[i]`, which is 0 right after the end
fn s_at(str: &[u8], i: usize) -> u8 {
    str.get(i).copied().unwrap_or(0)
}

/// `list.sort(less)` with a comparison that can throw
fn s_sort(list: &mut CSeq_align_set, less: impl Fn(&CSeq_align, &CSeq_align) -> Result<bool, CException>) -> Result<(), CException> {
    let mut error = None;
    std_list_sort(&mut **list, &mut |x: &Arc<CSeq_align>, y: &Arc<CSeq_align>| {
        less(x, y).unwrap_or_else(|e| {
            error.get_or_insert(e);
            false
        })
    });
    error.map_or(Ok(()), Err)
}

/// Removes the alignments for which `keep` is false: the loops with `it = align_list.erase(it)`
fn s_keep(list: &mut CSeq_align_set, mut keep: impl FnMut(&CSeq_align) -> Result<bool, CException>) -> Result<(), CException> {
    let mut i = 0;
    while i < list.len() {
        if keep(&list[i])? {
            i += 1;
        } else {
            list.remove(i);
        }
    }
    Ok(())
}

/// Compare two seqaligns according to their evalue and coverage and name
/// compare name since blast does not guarantee order of same score hits
fn s_compare_seq_align_by_score_and_name(x: &CSeq_align, y: &CSeq_align) -> Result<bool, CException> {
    let (sx, sy) = (s_score(x), s_score(y));
    if sx != sy {
        return Ok(sx > sy);
    }
    let sx = x.get_align_length(true)? as i32;
    let sy = y.get_align_length(true)? as i32;
    if sx != sy {
        return Ok(sx >= sy);
    }
    Ok(s_get_label(x)? < s_get_label(y)?)
}

/// Compare the second seqalign to see if it is as good as the first one
fn s_is_seq_align_as_good(x: &CSeq_align, y: &CSeq_align) -> Result<bool, CException> {
    let (sx, sy) = (s_evalue(x), s_evalue(y));
    if sx < 0.999999 * sy || sy < 0.999999 * sx {
        return Ok(false);
    }
    if s_score(x) > s_score(y) {
        return Ok(false);
    }
    let dx = x.get_align_length(true)? as i32;
    let dy = y.get_align_length(true)? as i32;
    Ok(dx <= dy)
}

/// Remove lcl| from seqid label
fn s_remove_local_prefix(sid: &string) -> string {
    sid.strip_prefix(b"lcl|").unwrap_or(sid).to_vec()
}

fn s_make_top_hits_id(align_list: &CSeq_align_set, num_align: i32) -> Result<string, CException> {
    let mut ids = string::new();
    let align = &align_list[0];
    let mut count = 0;
    for it in align_list.iter() {
        if count < num_align && s_is_seq_align_as_good(align, it)? {
            let this_id = s_remove_local_prefix(&it.get_seq_id(1)?.as_fasta_string());
            if !NStr::contains(&ids, &this_id) {
                // no redundant id
                if !ids.is_empty() {
                    ids.push(b',');
                }
                ids.extend(this_id);
                count += 1;
            }
        } else {
            break;
        }
    }
    Ok(ids)
}

/// Test if the alignment is already in the align_list
fn s_seq_align_in_set(align_list: &CSeq_align_set, align: &CSeq_align) -> Result<bool, CException> {
    for it in align_list.iter() {
        if it.get_seq_id(1)?.r#match(align.get_seq_id(1)?) && it.get_seq_start(1)? == align.get_seq_start(1)? && it.get_seq_stop(1)? == align.get_seq_stop(1)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Compare two seqaligns according to their evalue and coverage
fn s_compare_seq_align_by_evalue(x: &CSeq_align, y: &CSeq_align) -> Result<bool, CException> {
    let (sx, sy) = (s_evalue(x), s_evalue(y));
    if sx < 0.999999 * sy {
        return Ok(true);
    }
    if sy < 0.999999 * sx {
        return Ok(false);
    }
    let (ix, iy) = (s_score(x), s_score(y));
    if ix != iy {
        return Ok(ix > iy);
    }
    let dx = x.get_align_length(true)? as i32;
    let dy = y.get_align_length(true)? as i32;
    if dx != dy {
        return Ok(dx >= dy);
    }
    Ok(s_get_label(x)? < s_get_label(y)?)
}

/// Compare two seqaligns according to their evalue and coverage
fn s_compare_seq_align_by_score(x: &CSeq_align, y: &CSeq_align) -> Result<bool, CException> {
    let (sx, sy) = (s_score(x), s_score(y));
    if sx != sy {
        return Ok(sx > sy);
    }
    let sx = x.get_align_length(true)? as i32;
    let sy = y.get_align_length(true)? as i32;
    Ok(sx >= sy)
}

/// Test if D and J annotation not compatible
fn s_djnot_compatible(d: &CSeq_align, j: &CSeq_align, ms: bool, margin: i32) -> Result<bool, CException> {
    let ds = d.get_seq_start(0)? as i32;
    let de = d.get_seq_stop(0)? as i32;
    let js = j.get_seq_start(0)? as i32;
    let je = j.get_seq_stop(0)? as i32;

    // D gene needs to have minimal match in addition to overlap with J gene
    // D gene needs to end before J gene ends
    Ok(if ms { ds < js || de < je + margin } else { ds > js - margin || de > je })
}

/// `ScorePositionSort`
struct ScorePositionSort<'a> {
    m_scope: &'a CScope,
}

impl ScorePositionSort<'_> {
    const min_J_position_diff: i32 = 100;
    const reliable_J_match_factor: f64 = 0.5;

    fn s_compare_seq_align_by_score_and_position(&self, x: &CSeq_align, y: &CSeq_align) -> Result<bool, CException> {
        let lx = x.get_align_length(true)? as i32;
        let ly = y.get_align_length(true)? as i32;
        let jx_start = x.get_seq_start(0)? as i32;
        let jy_start = y.get_seq_start(0)? as i32;
        let (sx, sy) = (s_score(x), s_score(y));

        let lengths = s_get_bioseq_length(self.m_scope, x.get_seq_id(1)?)? + s_get_bioseq_length(self.m_scope, y.get_seq_id(1)?)?;
        let reliable_J_match = (Self::reliable_J_match_factor * lengths as f64 / 2.0) as i32;

        // if there are additional J genes, consider using the 5' one if conditions met.
        // this reflect the case where rearrangement is followed by downstream J's
        if lx > reliable_J_match && ly > reliable_J_match && (jx_start - jy_start).abs() > Self::min_J_position_diff {
            let better = sx as f64 > sy as f64 * Self::reliable_J_match_factor;
            return Ok(if x.get_seq_strand(0)? == eNa_strand_minus {
                jx_start > jy_start + Self::min_J_position_diff && better
            } else {
                jx_start < jy_start - Self::min_J_position_diff && better
            });
        } else if sx != sy {
            return Ok(sx > sy);
        } else if lx != ly {
            return Ok(lx >= ly);
        }
        Ok(s_get_label(x)? < s_get_label(y)?)
    }
}

/// `new CSeqLocInfo(new CSeq_interval(*q_id, from, to), 0)`
fn s_mask(q_id: &CSeq_id, from: i32, to: i32) -> Result<CSeqLocInfo, CException> {
    CSeqLocInfo::new(CSeq_interval::new(q_id, from as TSeqPos, to as TSeqPos, eNa_strand_unknown), 0)
}

pub struct CIgBlast {
    m_NumThreads: usize,
    m_Query: Arc<CBlastQueryVector>,
    /// for a local search
    m_LocalDb: Option<Rc<CLocalDbAdapter>>,
    /// for a remote search: the subjects or the database
    m_Subject: Option<Arc<dyn IQueryFactory>>,
    m_RemoteDb: Option<Arc<CSearchDatabase>>,
    m_Options: Arc<CBlastOptionsHandle>,
    m_IgOptions: Rc<CIgBlastOptions>,
    m_AnnotationInfo: CIgAnnotationInfo,
    m_Scope: CScope,
}

impl CIgBlast {
    /// Local Igblast search API
    /// `query_factory`: Concatenated query sequences; `blastdb`: Adapter to the BLAST database to search; `options`:
    /// Blast search options; `ig_options`: Additional Ig-BLAST specific options
    pub fn new(query_factory: Arc<CBlastQueryVector>, blastdb: Rc<CLocalDbAdapter>, options: Arc<CBlastOptionsHandle>, ig_options: Rc<CIgBlastOptions>, scope: CScope) -> Result<Self, CException> {
        let annotation_info = CIgAnnotationInfo::new(&ig_options)?;
        Ok(CIgBlast {
            m_NumThreads: 1,
            m_Query: query_factory,
            m_LocalDb: Some(blastdb),
            m_Subject: None,
            m_RemoteDb: None,
            m_Options: options,
            m_IgOptions: ig_options,
            m_AnnotationInfo: annotation_info,
            m_Scope: scope,
        })
    }

    /// Remote Igblast search API
    /// `query_factory`: Concatenated query sequences; `blastdb`: Remote BLAST database to search; `subjects`: Subject
    /// sequences to search; `options`: Blast search options; `ig_options`: Additional Ig-BLAST specific options
    pub fn new_remote(query_factory: Arc<CBlastQueryVector>, blastdb: Option<Arc<CSearchDatabase>>, subjects: Option<Arc<dyn IQueryFactory>>, options: Arc<CBlastOptionsHandle>, ig_options: Rc<CIgBlastOptions>, scope: CScope) -> Result<Self, CException> {
        let annotation_info = CIgAnnotationInfo::new(&ig_options)?;
        Ok(CIgBlast {
            m_NumThreads: 1,
            m_Query: query_factory,
            m_LocalDb: None,
            m_Subject: subjects,
            m_RemoteDb: blastdb,
            m_Options: options,
            m_IgOptions: ig_options,
            m_AnnotationInfo: annotation_info,
            m_Scope: scope,
        })
    }

    /// Set MT mode
    pub fn set_number_of_threads(&mut self, nthreads: usize) {
        self.m_NumThreads = nthreads;
    }

    fn x_screen_by_align_length(&self, results: &CSearchResultSet, length: i32) -> Result<(), CException> {
        for result in results.iter() {
            if result.has_alignments() {
                let mut align_list = deref(result.set_seq_align())?;
                s_keep(&mut align_list, |it| Ok(it.get_align_length(true)? as i32 - it.get_total_gap_count(0)? as i32 >= length))?;
            }
        }
        Ok(())
    }

    fn x_extend_align5end(&self, results: &CSearchResultSet) -> Result<(), CException> {
        for result in results.iter() {
            if result.has_alignments() {
                let mut align_list = deref(result.set_seq_align())?;
                let mut desired_len = 0;
                let mut top_hit_actual_len = 0;
                let mut extend_strand = eNa_strand_plus;
                let mut highest_score = 0;

                for align in align_list.iter_mut() {
                    // extend germline match up to some positions at 5' end. Extend length is
                    // set by comparing to top hit or top hit equivalents
                    let score = s_score(align);
                    let strand = align.get_seq_strand(0)?;
                    let ds = get_denseg(align)?;
                    let (start0, start1) = (ds.starts[0], ds.starts[1]);
                    let allowed_len = if strand == eNa_strand_minus {
                        let query_len = s_get_bioseq_length(&self.m_Scope, align.get_seq_id(0)?)?;
                        start1.min(query_len - (start0 + ds.lens[0] as i32))
                    } else {
                        start0.min(start1)
                    };

                    if score >= highest_score {
                        // top hits
                        highest_score = score;
                        extend_strand = strand;
                        desired_len = extend_length5end.min(start1);
                        top_hit_actual_len = desired_len.min(allowed_len);
                    }
                    let actual_len = top_hit_actual_len.min(desired_len.min(allowed_len));

                    // only extend if it has the same strand as the top hit
                    if actual_len > 0 && strand == extend_strand {
                        let CSeq_align_C_Segs::e_Denseg(ds) = &mut Arc::make_mut(align).segs else { continue };
                        if extend_strand != eNa_strand_minus {
                            ds.starts[0] -= actual_len;
                        }
                        ds.starts[1] -= actual_len;
                        ds.lens[0] += actual_len as TSeqPos;
                    }
                }
            }
        }
        Ok(())
    }

    fn x_extend_align3end(&self, results: &CSearchResultSet) -> Result<(), CException> {
        for result in results.iter() {
            if result.has_alignments() {
                let mut align_list = deref(result.set_seq_align())?;
                let mut top_hit_actual_len = 0;
                let mut extend_strand = eNa_strand_plus;
                let mut highest_score = 0;

                for align in align_list.iter_mut() {
                    // extend germline match up to some positions at 5' end. Extend length is
                    // set by comparing to top hit or top hit equivalents
                    let score = s_score(align);
                    let strand = align.get_seq_strand(0)?;
                    let ds = get_denseg(align)?;
                    let allowed_query_length = if strand == eNa_strand_minus {
                        ds.get_seq_start(0)? as i32
                    } else {
                        let query_stop = s_get_bioseq_length(&self.m_Scope, align.get_seq_id(0)?)? - 1;
                        query_stop - ds.get_seq_stop(0)? as i32
                    };

                    if score >= highest_score {
                        // top hits
                        highest_score = score;
                        extend_strand = strand;
                        let j_stop = s_get_bioseq_length(&self.m_Scope, align.get_seq_id(1)?)? - 1;
                        let j_align_stop = ds.get_seq_stop(1)? as i32;
                        let desired_len = extend_length3end.min(j_stop - j_align_stop);
                        top_hit_actual_len = desired_len.min(allowed_query_length);
                    }
                    let actual_len = top_hit_actual_len.min(allowed_query_length);

                    // only extend if it has the same strand as the top hit
                    if actual_len > 0 && strand == extend_strand {
                        let CSeq_align_C_Segs::e_Denseg(ds) = &mut Arc::make_mut(align).segs else { continue };
                        let num_seg = ds.numseg as usize;
                        if extend_strand == eNa_strand_minus {
                            let num_dim = ds.dim.unwrap_or(2) as usize;
                            ds.starts[num_seg * num_dim - 2] -= actual_len;
                        }
                        ds.lens[num_seg - 1] += actual_len as TSeqPos;
                    }
                }
            }
        }
        Ok(())
    }

    /// `m_IgOptions->m_DetectOverlap && m_IgOptions->m_J_penalty == -3 && m_IgOptions->m_D_penalty == -4`
    fn x_allow_overlap(&self) -> bool {
        self.m_IgOptions.m_DetectOverlap && self.m_IgOptions.m_J_penalty == -3 && self.m_IgOptions.m_D_penalty == -4
    }

    fn x_create_options(&self) -> Result<Arc<CBlastOptionsHandle>, CException> {
        Ok(Arc::new(CBlastOptionsFactory::create(if self.m_IgOptions.m_IsProtein { eBlastp } else { eBlastn }, EAPILocality::eLocal)?))
    }

    fn x_new_local_blast(&self, qf: &Arc<dyn IQueryFactory>, opts_hndl: &CBlastOptionsHandle, db: usize) -> Result<CLocalBlast, CException> {
        CLocalBlast::from_adapter(qf.clone(), opts_hndl, deref(self.m_IgOptions.m_Db[db].clone())?)
    }

    /// Run the Ig-BLAST engine
    pub fn run(&mut self) -> Result<TIgBlastResultSet, CException> {
        let ig_options = self.m_IgOptions.clone();
        let mut annots: Vec<CIgAnnotation> = vec![];
        let mut final_results: Option<TIgBlastResultSet> = None;
        let mut opts_hndl = self.x_create_options()?;
        let mut results: [Option<CSearchResultSet>; 4] = [const { None }; 4];
        let mut qf;

        // *** search V germline
        {
            qf = self.x_setup_vsearch(&opts_hndl)?;
            let mut blast = self.x_new_local_blast(&qf, &opts_hndl, 0)?;
            blast.set_number_of_threads(self.m_NumThreads);
            let mut result = blast.run()?;
            if ig_options.m_ExtendAlign5end {
                self.x_extend_align5end(&result)?;
            }
            self.x_screen_by_align_length(&result, ig_options.m_MinVLength)?;
            self.x_convert_result_type(&mut result)?;
            Self::s_sort_results_by_evalue(&result)?;
            self.x_annotate_v(&result, &mut annots)?;
            results[0] = Some(result);
        }

        // *** search internal V for domain annotation
        if ig_options.m_CustomInternalData.is_empty() {
            // restore default settings for internal db search
            let opts = opts_hndl.set_options();
            if ig_options.m_IsProtein {
                opts.set_composition_based_stats(eNoCompositionBasedStats)?;
            } else {
                opts.set_mismatch_penalty(-1)?;
                opts.set_word_size(9)?;
                opts.set_gap_opening_cost(4)?;
                opts.set_gap_extension_cost(1)?;
            }
            opts_hndl.set_evalue_threshold(20.0)?;
            opts_hndl.set_hitlist_size(20)?; // use a larger number to ensure annotation
            let mut blast = self.x_new_local_blast(&qf, &opts_hndl, 3)?;
            blast.set_number_of_threads(self.m_NumThreads);
            let result = blast.run()?;
            if ig_options.m_ExtendAlign5end {
                self.x_extend_align5end(&result)?;
            }
            self.x_screen_by_align_length(&result, ig_options.m_MinVLength)?;
            Self::s_sort_results_by_evalue(&result)?;
            self.x_annotate_domain(deref(results[0].as_ref())?, &result, &mut annots)?;
            results[3] = Some(result);
        } else {
            self.x_annotate_domain(deref(results[0].as_ref())?, deref(results[0].as_ref())?, &mut annots)?;
        }

        opts_hndl = self.x_create_options()?;

        // *** search DJ germline
        let mut num_genes = if ig_options.m_IsProtein { 1 } else { 3 };
        if num_genes > 1 {
            #[allow(clippy::needless_range_loop)] // `num_genes` changes
            for gene in 1..num_genes {
                qf = self.x_setup_djsearch(&annots, &opts_hndl, gene)?;
                let mut blast = self.x_new_local_blast(&qf, &opts_hndl, gene)?;
                blast.set_number_of_threads(self.m_NumThreads);
                let search = (|| -> Result<(), CException> {
                    let result = results[gene].insert(blast.run()?);
                    if gene == 2 {
                        if ig_options.m_ExtendAlign3end {
                            self.x_extend_align3end(result)?;
                        }
                        self.x_screen_by_align_length(result, ig_options.m_MinJLength)?;
                    }
                    self.x_convert_result_type(result)
                })();
                if search.is_err() {
                    num_genes = 1;
                    break;
                }
            }
            self.x_process_djresult(results[1].as_ref(), results[2].as_ref(), &mut annots)?;

            if self.x_allow_overlap() {
                self.x_annotate_d(results[1].as_ref(), &mut annots)?;
                self.x_annotate_j(results[2].as_ref(), &mut annots)?;
            } else {
                self.x_annotate_j(results[2].as_ref(), &mut annots)?;
                // redo d gene search and not allow dj overlap
                qf = self.x_setup_no_overlap_dsearch(&annots, results[1].as_ref(), &opts_hndl)?;
                let mut blast = self.x_new_local_blast(&qf, &opts_hndl, 1)?;
                blast.set_number_of_threads(self.m_NumThreads);
                let search = (|| -> Result<(), CException> {
                    let result = results[1].insert(blast.run()?);
                    self.x_convert_result_type(result)
                })();
                if search.is_err() {
                    eprintln!("blast failed");
                }
                self.x_process_dgene_result(results[1].as_ref(), results[2].as_ref(), &mut annots)?;
                self.x_annotate_d(results[1].as_ref(), &mut annots)?;
            }
        }

        // *** collect germline search results
        for (gene, result) in results.iter().enumerate().take(num_genes) {
            Self::s_append_results(deref(result.as_ref())?, ig_options.m_NumAlign[gene], gene as i32, &mut final_results)?;
        }

        // C gene blast
        if ig_options.m_NumAlign[3] > 0 && ig_options.m_Db[4].is_some() && results[2].as_ref().is_some_and(|r| !r.empty()) {
            qf = self.x_setup_cregion_search(&annots, &opts_hndl)?;
            let mut blast = self.x_new_local_blast(&qf, &opts_hndl, 4)?;
            blast.set_number_of_threads(self.m_NumThreads);
            match blast.run() {
                Err(_) => eprintln!("blast failed"),
                Ok(mut result) => {
                    self.x_convert_result_type(&mut result)?;
                    Self::s_sort_results_by_evalue(&result)?;
                    self.x_process_cresult(&result, &annots)?;
                    self.x_annotate_c(&result, deref(results[2].as_ref())?, &mut annots)?;
                    Self::s_append_results(&result, ig_options.m_NumAlign[3], 3, &mut final_results)?;
                }
            }
        }

        // *** search user specified db
        let mut result = None;
        if let Some(local_db) = &self.m_LocalDb {
            if !Rc::ptr_eq(local_db, deref(ig_options.m_Db[0].as_ref())?) {
                qf = self.x_setup_db_search(&annots)?;
                let mut blast = CLocalBlast::from_adapter(qf.clone(), &self.m_Options, local_db.clone())?;
                blast.set_number_of_threads(self.m_NumThreads);
                result = Some(blast.run()?);
            }
        } else {
            qf = self.x_setup_db_search(&annots)?;
            let mut blast = match &self.m_RemoteDb {
                Some(remote_db) => CRemoteBlast::with_database(&*qf, &self.m_Options, remote_db)?,
                None => CRemoteBlast::with_subjects(&*qf, &self.m_Options, &**deref(self.m_Subject.as_ref())?)?,
            };
            blast.submit()?;
            result = Some(blast.get_result_set()?);
        }
        if let Some(mut result) = result {
            self.x_convert_result_type(&mut result)?;
            Self::s_sort_results_by_evalue(&result)?;
            Self::s_append_results(&result, -1, -1, &mut final_results)?;
        }

        let mut final_results = deref(final_results)?;
        // *** set chain type info
        Self::x_set_chain_type(&final_results, &mut annots);

        // *** attach annotation info back to the results
        self.x_set_annotation(annots, &mut final_results);

        Ok(final_results)
    }

    /// `qf.Reset(new CObjMgr_QueryFactory(*m_Query))`
    fn x_query_factory(&self) -> Result<Arc<dyn IQueryFactory>, CException> {
        Ok(Arc::new(CObjMgr_QueryFactory::from_query_vector(self.m_Query.clone())?))
    }

    /// Prepare blast option handle and query for V germline database search
    fn x_setup_vsearch(&self, opts_hndl: &CBlastOptionsHandle) -> Result<Arc<dyn IQueryFactory>, CException> {
        let opts = opts_hndl.set_options();
        if self.m_IgOptions.m_IsProtein {
            opts.set_composition_based_stats(eNoCompositionBasedStats)?;
        } else {
            let penalty = self.m_IgOptions.m_V_penalty;
            opts.set_match_reward(1)?;
            opts.set_mismatch_penalty(penalty)?;
            opts.set_word_size(self.m_Options.get_options().get_word_size())?;
            if penalty == -1 {
                opts.set_gap_opening_cost(4)?;
                opts.set_gap_extension_cost(1)?;
            }
        }
        opts_hndl.set_evalue_threshold(self.m_Options.get_options().get_evalue_threshold())?;
        opts_hndl.set_filter_string(Some(c"F"), true)?;
        opts_hndl.set_hitlist_size(15 + self.m_IgOptions.m_NumAlign[0])?;
        self.x_query_factory()
    }

    fn x_setup_cregion_search(&self, annots: &[CIgAnnotation], opts_hndl: &CBlastOptionsHandle) -> Result<Arc<dyn IQueryFactory>, CException> {
        let opts = opts_hndl.set_options();
        opts.set_match_reward(1)?;
        opts.set_word_size(7)?;
        opts.set_mismatch_penalty(-3)?;
        opts.set_gap_opening_cost(5)?;
        opts.set_gap_extension_cost(2)?;
        opts_hndl.set_evalue_threshold(1e-5)?;
        opts_hndl.set_filter_string(Some(c"F"), true)?;
        opts_hndl.set_hitlist_size(5 + self.m_IgOptions.m_NumAlign[3])?;

        // Mask V through J
        for (iq, annot) in annots.iter().enumerate() {
            let query = self.m_Query.get_blast_search_query(iq);
            let q_id = deref(query.get_query_id())?;
            let len = query.get_length()? as i32;
            let mut mask_list = TMaskedQueryRegions::default();
            if annot.m_GeneInfo[0] == -1 || annot.m_GeneInfo[4] == -1 || annot.m_GeneInfo[5] == -1 {
                // This is not a ig sequence or there is no v gene or J gene per previous search. Mask it out
                mask_list.push(s_mask(q_id, 0, len - 1)?);
            } else {
                // Excluding the V gene through J gene
                // -2 due to typically extra 1 bp beyond J coding region
                if annot.m_MinusStrand {
                    mask_list.push(s_mask(q_id, annot.m_GeneInfo[4] + 2, len - 1)?);
                } else {
                    mask_list.push(s_mask(q_id, 0, annot.m_GeneInfo[5] - 2)?);
                }
            }
            self.m_Query.set_masked_regions(iq, mask_list);
        }

        // Generate query factory
        self.x_query_factory()
    }

    /// Prepare blast option handle and query for D, J germline database search
    fn x_setup_djsearch(&self, annots: &[CIgAnnotation], opts_hndl: &CBlastOptionsHandle, db_type: usize) -> Result<Arc<dyn IQueryFactory>, CException> {
        // Only igblastn will search DJ
        let opts = opts_hndl.set_options();
        opts.set_match_reward(1)?;
        if db_type == 2 {
            // J genes are longer so if can afford more reliable identification
            opts.set_word_size(j_wordsize)?;
            opts.set_mismatch_penalty(self.m_IgOptions.m_J_penalty)?;
        } else {
            opts.set_word_size(self.m_IgOptions.m_Min_D_match)?;
            opts.set_mismatch_penalty(self.m_IgOptions.m_D_penalty)?;
        }

        opts.set_gap_opening_cost(5)?;
        opts.set_gap_extension_cost(2)?;
        opts_hndl.set_evalue_threshold(if db_type == 2 { 1000.0 } else { 100000.0 })?;
        opts_hndl.set_filter_string(Some(c"F"), true)?;
        opts_hndl.set_hitlist_size(50.max(self.m_IgOptions.m_NumAlign[1]).max(self.m_IgOptions.m_NumAlign[2]))?;

        // Mask query for D, J search
        for (iq, annot) in annots.iter().enumerate() {
            let query = self.m_Query.get_blast_search_query(iq);
            let q_id = deref(query.get_query_id())?;
            let len = query.get_length()? as i32;
            if annot.m_GeneInfo[0] == -1 {
                // This is not a germline sequence. Mask it out
                self.m_Query.set_masked_regions(iq, TMaskedQueryRegions(vec![s_mask(q_id, 0, len - 1)?]));
            } else {
                // Excluding the V gene except the last max_v_j_overlap bp for D and J gene search;
                // also limit the J match to max_allowed_V_end_to_J_end beyond V gene.
                let v_overlap = if self.x_allow_overlap() { max_v_j_overlap } else { 0 };
                let ms = annot.m_MinusStrand;
                let begin = if ms { annot.m_GeneInfo[0] - max_allowed_V_end_to_J_end } else { annot.m_GeneInfo[1] - 1 - v_overlap };
                let end = if ms { annot.m_GeneInfo[0] + v_overlap } else { annot.m_GeneInfo[1] + max_allowed_V_end_to_J_end };
                if begin > 0 && begin < len {
                    self.m_Query.add_mask(iq, s_mask(q_id, 0, begin)?);
                }
                if end < len - 1 && end >= 0 {
                    self.m_Query.add_mask(iq, s_mask(q_id, end, len - 1)?);
                }
            }
        }

        // Generate query factory
        self.x_query_factory()
    }

    fn x_setup_no_overlap_dsearch(&self, annots: &[CIgAnnotation], previous_d_results: Option<&CSearchResultSet>, opts_hndl: &CBlastOptionsHandle) -> Result<Arc<dyn IQueryFactory>, CException> {
        // Only igblastn will search DJ
        let opts = opts_hndl.set_options();
        opts.set_match_reward(1)?;
        opts.set_word_size(self.m_IgOptions.m_Min_D_match)?;
        opts.set_mismatch_penalty(self.m_IgOptions.m_D_penalty)?;
        opts.set_gap_opening_cost(5)?;
        opts.set_gap_extension_cost(2)?;
        opts_hndl.set_evalue_threshold(100000.0)?;
        opts_hndl.set_filter_string(Some(c"F"), true)?;
        opts_hndl.set_hitlist_size(50.max(self.m_IgOptions.m_NumAlign[1]).max(self.m_IgOptions.m_NumAlign[2]))?;

        // Mask query for D
        for (iq, annot) in annots.iter().enumerate() {
            let query = self.m_Query.get_blast_search_query(iq);
            let q_id = deref(query.get_query_id())?;
            let len = query.get_length()? as i32;

            if annot.m_GeneInfo[0] == -1 || !deref(previous_d_results)?.at(iq).has_alignments() {
                // This is not a ig sequence or there is no d gene per previous search. Mask it out
                self.m_Query.set_masked_regions(iq, TMaskedQueryRegions(vec![s_mask(q_id, 0, len - 1)?]));
            } else {
                // Excluding the V gene and J gene
                let gene_info = &annot.m_GeneInfo;
                let ms = annot.m_MinusStrand;
                let v_end_or_j_begin = if ms { (gene_info[0] - max_allowed_V_end_to_J_end).max(gene_info[5] - 1) } else { gene_info[1] - 1 };
                let j_begin_or_v_end = if ms { gene_info[0] } else { gene_info[4].min(gene_info[1] + max_allowed_V_end_to_J_end) };
                if v_end_or_j_begin > 0 {
                    self.m_Query.add_mask(iq, s_mask(q_id, 0, v_end_or_j_begin)?);
                }
                if j_begin_or_v_end < len - 1 && j_begin_or_v_end > 0 {
                    self.m_Query.add_mask(iq, s_mask(q_id, j_begin_or_v_end, len - 1)?);
                }
            }
        }

        // Generate query factory
        self.x_query_factory()
    }

    /// Prepare blast option handle and query for specified database search
    fn x_setup_db_search(&self, annots: &[CIgAnnotation]) -> Result<Arc<dyn IQueryFactory>, CException> {
        // Options already passed in as m_Options. Only set up (mask) the query
        for (iq, annot) in annots.iter().enumerate() {
            let query = self.m_Query.get_blast_search_query(iq);
            let q_id = deref(query.get_query_id())?;
            let len = query.get_length()? as i32;
            let mut mask_list = TMaskedQueryRegions::default();
            if annot.m_GeneInfo[0] == -1 {
                // This is not a germline sequence. Mask it out
                mask_list.push(s_mask(q_id, 0, len - 1)?);
            } else if self.m_IgOptions.m_FocusV {
                // Restrict to V gene
                let begin = annot.m_GeneInfo[0];
                let end = annot.m_GeneInfo[1];
                if begin > 0 {
                    mask_list.push(s_mask(q_id, 0, begin - 1)?);
                }
                if end < len {
                    mask_list.push(s_mask(q_id, end, len - 1)?);
                }
            }
            self.m_Query.set_masked_regions(iq, mask_list);
        }
        self.x_query_factory()
    }

    /// Annotate the V gene based on blast results
    fn x_annotate_v(&self, results: &CSearchResultSet, annots: &mut Vec<CIgAnnotation>) -> Result<(), CException> {
        for result in results.iter() {
            let mut annot = CIgAnnotation::default();
            if result.has_alignments() {
                let align_list = deref(result.get_seq_align())?;
                let align = &align_list[0];
                annot.m_GeneInfo[0] = align.get_seq_start(0)? as i32;
                annot.m_GeneInfo[1] = align.get_seq_stop(0)? as i32 + 1;
                annot.m_TopGeneIds[0] = s_make_top_hits_id(&align_list, self.m_IgOptions.m_NumAlign[0])?;
            }
            annots.push(annot);
        }
        Ok(())
    }

    /// The chain type test of a D gene
    fn x_keep_d_chain_type(&self, it: &CSeq_align, q_ct: &string) -> Result<bool, CException> {
        let mut keep = true;
        if q_ct != b"N/A" {
            let mut s_ct = s_at(q_ct, 1);
            let d_id = s_get_label(it)?;
            let d_chain_type = self.m_AnnotationInfo.get_djchain_type(&d_id);
            if d_chain_type != b"N/A" {
                if s_at(&d_chain_type, 1) != s_at(q_ct, 1) {
                    keep = false;
                }
            } else {
                // assume D gene id style
                let mut sid = it.get_seq_id(1)?.as_fasta_string();
                sid.make_ascii_uppercase();
                if sid.starts_with(b"LCL|") {
                    sid.drain(..4);
                }
                if (sid.starts_with(b"IG") || sid.starts_with(b"TR")) && s_at(&sid, 3) == b'D' {
                    s_ct = s_at(&sid, 2);
                }
                if s_ct != b'B' && s_ct != b'D' {
                    s_ct = s_at(q_ct, 1);
                }
                if s_ct != s_at(q_ct, 1) {
                    keep = false;
                }
            }
        }
        Ok(keep)
    }

    /// The tests of strand and V end of D genes, and their sort
    fn x_preprocess_d(&self, align_list: &mut CSeq_align_set, q_ms: bool, q_st: ENa_strand, q_ve: i32) -> Result<(), CException> {
        // strand test
        let mut strand_found = false;
        for it in align_list.iter() {
            if it.get_seq_strand(0)? == q_st {
                strand_found = true;
                break;
            }
        }
        if strand_found {
            s_keep(align_list, |it| Ok(it.get_seq_strand(0)? == q_st))?;
        }
        // v end test
        let min_d_match = self.m_IgOptions.m_Min_D_match;
        s_keep(align_list, |it| {
            let q_ds = it.get_seq_start(0)? as i32;
            let q_de = it.get_seq_stop(0)? as i32;
            Ok(if q_ms {
                q_de >= q_ve - max_allowed_VD_distance && q_ds <= q_ve - min_d_match
            } else {
                q_ds <= q_ve + max_allowed_VD_distance && q_de >= q_ve + min_d_match
            })
        })?;
        // sort according to score
        s_sort(align_list, s_compare_seq_align_by_score_and_name)
    }

    fn x_find_djaln(&self, align_D: Option<&mut CSeq_align_set>, align_J: Option<&mut CSeq_align_set>, mut q_ct: string, q_ms: bool, q_st: ENa_strand, q_ve: i32, va_or_vd_as_heavy_chain: bool) -> Result<(), CException> {
        let mut allowed_VJ_distance = max_allowed_VJ_distance_with_D;
        let mut align_D = align_D;
        let mut align_J = align_J;
        // preprocess D
        if let Some(align_list) = align_D.as_deref_mut().filter(|a| !a.is_empty()) {
            // chain type test
            if q_ct != b"VH" && q_ct != b"VD" && q_ct != b"VA" && q_ct != b"VB" {
                align_list.clear();
                allowed_VJ_distance = max_allowed_VJ_distance_without_D;
            } else if q_ct == b"VA" || q_ct == b"VD" {
                if va_or_vd_as_heavy_chain {
                    // VA could behave like VD and is allowed to rearrange to JA or DD/JD
                    q_ct = b"VD".to_vec();
                } else {
                    q_ct = b"VA".to_vec();
                    align_list.clear();
                    allowed_VJ_distance = max_allowed_VJ_distance_without_D;
                }
            }
            // test compatability between V and D
            s_keep(align_list, |it| self.x_keep_d_chain_type(it, &q_ct))?;
            self.x_preprocess_d(align_list, q_ms, q_st, q_ve)?;
        }

        // preprocess J
        if let Some(align_list) = align_J.as_deref_mut().filter(|a| !a.is_empty()) {
            s_keep(align_list, |it| {
                let mut keep = true;
                // chain type test
                if q_ct != b"N/A" {
                    let mut s_ct = s_at(&q_ct, 1);
                    let j_id = s_get_label(it)?;
                    let j_chain_type = self.m_AnnotationInfo.get_djchain_type(&j_id);
                    if j_chain_type != b"N/A" {
                        if s_at(&j_chain_type, 1) != s_at(&q_ct, 1) {
                            keep = false;
                        }
                    } else {
                        // assume J gene id style
                        let mut sid = it.get_seq_id(1)?.as_fasta_string();
                        sid.make_ascii_uppercase();
                        if sid.starts_with(b"LCL|") {
                            sid.drain(..4);
                        }
                        if (sid.starts_with(b"IG") || sid.starts_with(b"TR")) && s_at(&sid, 3) == b'J' {
                            s_ct = s_at(&sid, 2);
                        } else if s_at(&sid, 0) == b'J' {
                            s_ct = s_at(&sid, 1);
                        }
                        if !b"HLKABDG".contains(&s_ct) {
                            s_ct = s_at(&q_ct, 1);
                        }
                        if s_ct != s_at(&q_ct, 1) {
                            keep = false;
                        }
                    }
                } else {
                    keep = false;
                }
                // strand test
                if it.get_seq_strand(0)? != q_st {
                    keep = false;
                }
                // subject start test
                if it.get_seq_start(1)? as i32 > max_allowed_j_deletion {
                    keep = false;
                }
                // v end test
                let q_js = it.get_seq_start(0)? as i32;
                let q_je = it.get_seq_stop(0)? as i32;
                if q_ms {
                    if q_je < q_ve - allowed_VJ_distance || q_js > q_ve - j_wordsize {
                        keep = false;
                    }
                } else if q_js > q_ve + allowed_VJ_distance || q_je < q_ve + j_wordsize {
                    keep = false;
                }
                Ok(keep)
            })?;
            // sort according to score
            let sort = ScorePositionSort { m_scope: &self.m_Scope };
            s_sort(align_list, |x, y| sort.s_compare_seq_align_by_score_and_position(x, y))?;
        }

        // which one to keep, D or J?
        if let (Some(al_D), Some(al_J)) = (align_D, align_J)
            && !al_D.is_empty()
            && !al_J.is_empty()
        {
            let margin = self.m_IgOptions.m_Min_D_match;
            let keep_J = s_compare_seq_align_by_score(&al_J[0], &al_D[0])?;
            if keep_J {
                let first_J = al_J[0].clone();
                s_keep(al_D, |it| Ok(!s_djnot_compatible(it, &first_J, q_ms, margin)?))?;

                // deleting j only for overlap case otherwise it's handeled later
                if self.x_allow_overlap() && !al_D.is_empty() {
                    let first_D = al_D[0].clone();
                    s_keep(al_J, |it| Ok(!s_djnot_compatible(&first_D, it, q_ms, margin)?))?;
                }
            } else {
                let first_D = al_D[0].clone();
                s_keep(al_J, |it| Ok(!s_djnot_compatible(&first_D, it, q_ms, margin)?))?;
                if !al_J.is_empty() {
                    let first_J = al_J[0].clone();
                    s_keep(al_D, |it| Ok(!s_djnot_compatible(it, &first_J, q_ms, margin)?))?;
                }
            }
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn x_find_dj(&self, results_D: Option<&CSearchResultSet>, results_J: Option<&CSearchResultSet>, annot: &mut CIgAnnotation, q_ct: string, q_ms: bool, q_st: ENa_strand, q_ve: i32, iq: usize) -> Result<(), CException> {
        let mut original_align_D = CSeq_align_set::default();
        let mut original_align_J = CSeq_align_set::default();

        // preprocess D
        let res_D = deref(results_D)?.at(iq);
        let mut align_D = if res_D.has_alignments() { res_D.set_seq_align() } else { None };
        if let Some(align_D) = &align_D {
            original_align_D.clone_from(align_D);
        }

        // preprocess J
        let res_J = deref(results_J)?.at(iq);
        let mut align_J = if res_J.has_alignments() { res_J.set_seq_align() } else { None };
        if let Some(align_J) = &align_J {
            original_align_J.clone_from(align_J);
        }

        // try as VA
        self.x_find_djaln(align_D.as_deref_mut(), align_J.as_deref_mut(), q_ct.clone(), q_ms, q_st, q_ve, false)?;
        if !original_align_D.is_empty() && (q_ct == b"VA" || q_ct == b"VD") {
            annot.m_ChainType[0] = b"VA".to_vec();
            // try as VD
            self.x_find_djaln(Some(&mut original_align_D), Some(&mut original_align_J), q_ct, q_ms, q_st, q_ve, true)?;
            let front_score = |list: &CSeq_align_set| list.first().map_or(0, |align| s_score(align));
            let as_heavy_chain_score = front_score(&original_align_J);
            let d_score = front_score(&original_align_D);
            let as_light_chain_score = align_J.as_deref().map_or(0, front_score);

            if as_heavy_chain_score + d_score > as_light_chain_score {
                if let Some(align_D) = &mut align_D {
                    **align_D = original_align_D;
                }
                if let Some(align_J) = &mut align_J {
                    **align_J = original_align_J;
                }
                annot.m_ChainType[0] = b"VD".to_vec();
            }
        }
        Ok(())
    }

    fn x_fill_jdomain(&self, align: &CSeq_align, annot: &mut CIgAnnotation) -> Result<(), CException> {
        let sid = s_remove_local_prefix(&align.get_seq_id(1)?.as_fasta_string());
        let j_cdr3end = self.m_AnnotationInfo.get_jdomain(&sid);
        let subject_start = align.get_seq_start(1)? as i32;
        let subject_end = align.get_seq_stop(1)? as i32;
        let minus = align.get_seq_strand(0)? == eNa_strand_minus;
        let query_length = || s_get_bioseq_length(&self.m_Scope, align.get_seq_id(0)?);
        // don't try if j starts after cdr3 ends as we don't know for sure where the boundry is
        if j_cdr3end > 0 && subject_start - j_cdr3end <= 1 {
            let j_map = CAlnMap::new(Cow::Borrowed(get_denseg(align)?));

            // +1 actaully is in fwr4 already...need to do this so that a insertion right in front
            // of fwr4 can be handled.
            annot.m_JDomain[1] = j_map.get_seq_pos_from_seq_pos(0, 1, subject_start.max((j_cdr3end + 1).min(subject_end)) as TSeqPos, eRight, true)?;

            if minus {
                annot.m_JDomain[1] = query_length()? - annot.m_JDomain[1] - 1;
            }

            // deduct one back to in CDR3
            if subject_end > j_cdr3end {
                annot.m_JDomain[1] -= 1;
            }
        } else if j_cdr3end > 0 && subject_start - j_cdr3end <= 4 {
            // The original has the same code twice, for a distance of up to 2 and up to 4:
            // allow missed alignment to the first bp and deduce the cdr3 by gapless extension backwards
            // allow up to 3 missing fwr4 starting nucleotides. Too many might introduce inaccuracy
            let j_map = CAlnMap::new(Cow::Borrowed(get_denseg(align)?));
            annot.m_JDomain[1] = j_map.get_seq_pos_from_seq_pos(0, 1, subject_start as TSeqPos, eRight, true)?;

            if minus {
                annot.m_JDomain[1] = query_length()? - annot.m_JDomain[1] - 1;
            }

            // deduct diff back to be in CDR3
            if subject_end > j_cdr3end {
                annot.m_JDomain[1] -= subject_start - j_cdr3end;
            }
        }

        // fwr4
        if annot.m_JDomain[1] > 0 {
            let j_fwr4end_offset = self.m_AnnotationInfo.get_fwr4_end_offset(&sid);
            annot.m_JDomain[4] = j_fwr4end_offset;
            if j_fwr4end_offset >= 0 {
                let j_fwr4end = s_get_bioseq_length(&self.m_Scope, align.get_seq_id(1)?)? - j_fwr4end_offset - 1;
                let j_map = CAlnMap::new(Cow::Borrowed(get_denseg(align)?));

                annot.m_JDomain[3] = j_map.get_seq_pos_from_seq_pos(0, 1, j_fwr4end.min(subject_end) as TSeqPos, eRight, true)?;

                if minus {
                    annot.m_JDomain[3] = query_length()? - annot.m_JDomain[3] - 1;
                }
                // cdr3 domain at the end of alignment
                if annot.m_JDomain[1] == annot.m_JDomain[3] {
                    annot.m_JDomain[3] = -1;
                }
            }
        }
        Ok(())
    }

    fn x_process_dgene_result(&self, results_D: Option<&CSearchResultSet>, results_J: Option<&CSearchResultSet>, annots: &mut [CIgAnnotation]) -> Result<(), CException> {
        for (iq, annot) in annots.iter().enumerate() {
            let q_ct = &annot.m_ChainType[0];
            let q_ms = annot.m_MinusStrand;
            let q_st = if q_ms { eNa_strand_minus } else { eNa_strand_plus };
            let q_ve = if q_ms { annot.m_GeneInfo[0] } else { annot.m_GeneInfo[1] - 1 };

            let res_D = deref(results_D)?.at(iq);
            // preprocess D
            if res_D.has_alignments() {
                let mut align_list = deref(res_D.set_seq_align())?;

                // test compatability between V and D
                s_keep(&mut align_list, |it| self.x_keep_d_chain_type(it, q_ct))?;
                self.x_preprocess_d(&mut align_list, q_ms, q_st, q_ve)?;

                // process J
                let res_J = deref(results_J)?.at(iq);
                if res_J.has_alignments() && !align_list.is_empty() {
                    let mut al_J = deref(res_J.set_seq_align())?;
                    let margin = self.m_IgOptions.m_Min_D_match;
                    s_keep(&mut al_J, |it| Ok(!s_djnot_compatible(&align_list[0], it, q_ms, margin)?))?;
                }
            }
        }
        Ok(())
    }

    fn x_process_cresult(&self, results_C: &CSearchResultSet, annots: &[CIgAnnotation]) -> Result<(), CException> {
        let mut iq = 0;
        for annot in annots {
            let q_st = if annot.m_MinusStrand { eNa_strand_minus } else { eNa_strand_plus };
            let res_C = results_C.at(iq);
            if res_C.has_alignments() {
                let mut align_list = deref(res_C.set_seq_align())?;
                // strand test
                s_keep(&mut align_list, |it| Ok(it.get_seq_strand(0)? == q_st))?;
                // Only here, as in the original: after a query without a C gene, the results of that query are used
                // for all others.
                iq += 1;
            }
        }
        Ok(())
    }

    fn x_process_djresult(&self, results_D: Option<&CSearchResultSet>, results_J: Option<&CSearchResultSet>, annots: &mut [CIgAnnotation]) -> Result<(), CException> {
        for (iq, annot) in annots.iter_mut().enumerate() {
            let q_ct = annot.m_ChainType[0].clone();
            let q_ms = annot.m_MinusStrand;
            let q_st = if q_ms { eNa_strand_minus } else { eNa_strand_plus };
            let q_ve = if q_ms { annot.m_GeneInfo[0] } else { annot.m_GeneInfo[1] - 1 };
            self.x_find_dj(results_D, results_J, annot, q_ct, q_ms, q_st, q_ve, iq)?;
        }
        Ok(())
    }

    /// Annotate the D genes based on blast results. `x_AnnotateDJ` is this and then `x_annotate_j`; queries are
    /// independent of each other.
    fn x_annotate_d(&self, results_D: Option<&CSearchResultSet>, annots: &mut [CIgAnnotation]) -> Result<(), CException> {
        for (iq, annot) in annots.iter_mut().enumerate() {
            if let Some(align_list) = deref(results_D)?.at(iq).get_seq_align().filter(|a| !a.is_empty()) {
                let align = &align_list[0];
                annot.m_GeneInfo[2] = align.get_seq_start(0)? as i32;
                annot.m_GeneInfo[3] = align.get_seq_stop(0)? as i32 + 1;
                annot.m_TopGeneIds[1] = s_make_top_hits_id(&align_list, self.m_IgOptions.m_NumAlign[1])?;
                let sid = s_remove_local_prefix(&align.get_seq_id(1)?.as_fasta_string());
                annot.m_DframeStart = self.m_AnnotationInfo.get_frame_offset(&sid);
            }
        }
        Ok(())
    }

    fn x_annotate_c(&self, results_c: &CSearchResultSet, results_j: &CSearchResultSet, annots: &mut [CIgAnnotation]) -> Result<(), CException> {
        for (iq, annot) in annots.iter_mut().enumerate() {
            let align_c = results_c.at(iq).get_seq_align();
            let align_j = results_j.at(iq).get_seq_align();
            if let (Some(align_list), Some(align_j)) = (align_c, align_j)
                && !align_list.is_empty()
                && !align_j.is_empty()
            {
                let align = &align_list[0];
                annot.m_TopGeneIds[3] = s_make_top_hits_id(&align_list, self.m_IgOptions.m_NumAlign[3])?;
                annot.m_GeneInfo[6] = align.get_seq_start(0)? as i32;
                annot.m_GeneInfo[7] = align.get_seq_stop(0)? as i32 + 1;
                if annot.m_JDomain[3] > 0 && annot.m_JDomain[1] > 0 {
                    let subject_start = align.get_seq_start(1)? as i32;
                    let subject_end = align.get_seq_stop(1)? as i32;
                    let seq_end = s_get_bioseq_length(&self.m_Scope, align.get_seq_id(1)?)? - 1;
                    let c_map = CAlnMap::new(Cow::Borrowed(get_denseg(align)?));
                    let minus = align.get_seq_strand(0)? == eNa_strand_minus;

                    annot.m_CDomain[1] = c_map.get_seq_pos_from_seq_pos(0, 1, subject_end.min(seq_end) as TSeqPos, eRight, true)?;
                    if minus {
                        annot.m_CDomain[1] = s_get_bioseq_length(&self.m_Scope, align.get_seq_id(0)?)? - annot.m_CDomain[1] - 1;
                    }
                    // c start
                    let query_start = c_map.get_seq_pos_from_seq_pos(0, 1, subject_start as TSeqPos, eRight, true)?;
                    if minus {
                        annot.m_CDomain[0] = s_get_bioseq_length(&self.m_Scope, align.get_seq_id(0)?)? - query_start - 1;
                    } else {
                        annot.m_CDomain[0] = query_start;
                    }

                    // if there are one or more gaps between fwr4 end and c start, then extend fwr4 end
                    let diff = 0.max(annot.m_CDomain[0] - annot.m_JDomain[3] - 1);
                    // j stop and j length
                    let mut j_end = s_get_bioseq_length(&self.m_Scope, align_j[0].get_seq_id(1)?)? - 1;
                    if annot.m_JDomain[4] > 0 {
                        j_end -= annot.m_JDomain[4];
                    }
                    let j_stop = align_j[0].get_seq_stop(1)? as i32;
                    let j_extend_max = 0.max(j_end - j_stop);
                    let extend_len = diff.min(j_extend_max);
                    if extend_len > 0 {
                        annot.m_JDomain[3] += extend_len;
                    }
                }
            }
        }
        Ok(())
    }

    fn x_annotate_j(&self, results_J: Option<&CSearchResultSet>, annots: &mut [CIgAnnotation]) -> Result<(), CException> {
        for (iq, annot) in annots.iter_mut().enumerate() {
            let q_ms = annot.m_MinusStrand;
            // annotate J
            if let Some(align_list) = deref(results_J)?.at(iq).get_seq_align().filter(|a| !a.is_empty()) {
                let align = &align_list[0];
                self.x_fill_jdomain(align, annot)?;
                annot.m_GeneInfo[4] = align.get_seq_start(0)? as i32;
                annot.m_GeneInfo[5] = align.get_seq_stop(0)? as i32 + 1;
                let sid = s_remove_local_prefix(&align.get_seq_id(1)?.as_fasta_string());
                let frame_offset = self.m_AnnotationInfo.get_frame_offset(&sid);
                if frame_offset >= 0 {
                    // unsigned, as GetSeqStart is
                    let frame_adj = ((align.get_seq_start(1)? + 3).wrapping_sub(frame_offset as u32) % 3) as i32;
                    annot.m_FrameInfo[2] = if q_ms { align.get_seq_stop(0)? as i32 + frame_adj } else { align.get_seq_start(0)? as i32 - frame_adj };
                }
                annot.m_TopGeneIds[2] = s_make_top_hits_id(&align_list, self.m_IgOptions.m_NumAlign[2])?;
            }
        }
        Ok(())
    }

    /// Annotate the query chaintype and domains based on blast results
    /// query chain type and domain is annotated by germline alignment
    fn x_annotate_domain(&self, gl_results: &CSearchResultSet, dm_results: &CSearchResultSet, annots: &mut [CIgAnnotation]) -> Result<(), CException> {
        let scope_q = CScope::new();
        let scope_s = CScope::new();
        let mut dbs: Option<(Arc<CSeqDB>, Arc<CSeqDB>)> = None; // db_V, db_domain; annotate_subject if set
        let custom = !self.m_IgOptions.m_CustomInternalData.is_empty();
        let program = if self.m_IgOptions.m_IsProtein { eBlastp } else { eBlastn };
        let db0 = deref(self.m_IgOptions.m_Db[0].as_ref())?;
        if db0.is_blast_db() {
            let db_name_V = db0.get_database_name();
            let db_name_domain = deref(self.m_IgOptions.m_Db[3].as_ref())?.get_database_name();
            let db_type = if self.m_IgOptions.m_IsProtein { ESeqType::eProtein } else { ESeqType::eNucleotide };
            let db_V = Arc::new(CSeqDB::new(db_name_V, db_type, None, None)?);
            let db_domain = if db_name_V == db_name_domain { db_V.clone() } else { Arc::new(CSeqDB::new(db_name_domain, db_type, None, None)?) };
            dbs = Some((db_V, db_domain));
        }

        for (iq, result) in dm_results.iter().enumerate() {
            let annot = &mut annots[iq];
            annot.m_ChainType.push(b"N/A".to_vec()); // Assuming non-ig sequence first
            annot.m_ChainTypeToShow = b"N/A".to_vec();
            if !(result.has_alignments() && gl_results.at(iq).has_alignments()) {
                continue;
            }
            let master_align = deref(gl_results.at(iq).get_seq_align())?[0].clone();
            let q_map = CAlnMap::new(Cow::Borrowed(get_denseg(&master_align)?));

            if master_align.get_seq_strand(0)? == eNa_strand_minus {
                annot.m_MinusStrand = true;
            }

            let (master_start, master_stop) = (master_align.get_seq_start(0)? as i32, master_align.get_seq_stop(0)? as i32);
            let (q_ends, q_dir) = if annot.m_MinusStrand { ([master_stop, master_start], -1) } else { ([master_start, master_stop], 1) };

            let align_list = deref(result.get_seq_align())?;
            for it in align_list.iter() {
                let sid = s_remove_local_prefix(&it.get_seq_id(1)?.as_fasta_string());
                annot.m_ChainType[0] = self.m_AnnotationInfo.get_domain_chain_type(&sid);
                annot.m_ChainTypeToShow = annot.m_ChainType[0].clone();
                let mut domain_info = [0; 10];

                if self.m_AnnotationInfo.get_domain_info(&sid, &mut domain_info) {
                    let s_map = CAlnMap::new(Cow::Borrowed(get_denseg(it)?));
                    let s_start = it.get_seq_start(1)? as i32;
                    let s_stop = it.get_seq_stop(1)? as i32;

                    let mut d_map = None;
                    let mut d_start = -1;
                    let mut d_stop = -1;

                    if !custom && let Some((db_V, db_domain)) = &dbs {
                        // blast2 between top germline V and internal top V
                        let seq_q = deref(db_domain.seqid_to_bioseq(it.get_seq_id(1)?)?)?;
                        scope_q.add_bioseq(&Arc::new(seq_q), CObjectManager::kPriority_Default)?;
                        let seq_s = deref(db_V.seqid_to_bioseq(master_align.get_seq_id(1)?)?)?;
                        scope_s.add_bioseq(&Arc::new(seq_s), CObjectManager::kPriority_Default)?;
                        let query = CSeq_loc::e_Whole(it.get_seq_id(1)?.clone());
                        let subject = CSeq_loc::e_Whole(master_align.get_seq_id(1)?.clone());
                        let q_loc = SSeqLoc::new(Arc::new(query), scope_q.clone());
                        let s_loc = SSeqLoc::new(Arc::new(subject), scope_s.clone());
                        let opts = Arc::new(CBlastOptionsFactory::create(program, EAPILocality::eLocal)?);
                        let mut bl2seq = CBl2Seq::new(vec![q_loc], vec![s_loc], opts, false);
                        let result_set = bl2seq.run_ex()?;
                        let result = result_set.at(0);
                        if result.has_alignments() {
                            let subject_align = deref(result.get_seq_align())?[0].clone();
                            d_map = Some(CAlnMap::new(Cow::Owned(get_denseg(&subject_align)?.clone())));
                            d_start = subject_align.get_seq_start(0)? as i32;
                            d_stop = subject_align.get_seq_stop(0)? as i32;
                        }
                        scope_q.reset_data_and_history();
                        scope_s.reset_data_and_history();
                    }

                    for i in (0..10).step_by(2) {
                        let mut start = domain_info[i] - 1;
                        let mut stop = domain_info[i + 1] - 1;
                        if custom {
                            // use custom data for top germline V regions
                            annot.m_DomainInfo_S[i] = domain_info[i] - 1;
                            annot.m_DomainInfo_S[i + 1] = domain_info[i + 1] - 1;
                        } else {
                            // use blast2 to annotate to germline V
                            if start <= d_stop && stop >= d_start {
                                let start_copy = start.max(d_start);
                                let stop_copy = stop.min(d_stop);
                                if start_copy <= stop_copy {
                                    let d_map = deref(d_map.as_ref())?;
                                    if i > 0 && annot.m_DomainInfo_S[i - 1] >= 0 {
                                        annot.m_DomainInfo_S[i] = annot.m_DomainInfo_S[i - 1] + 1;
                                    } else {
                                        annot.m_DomainInfo_S[i] = d_map.get_seq_pos_from_seq_pos(1, 0, start_copy as TSeqPos, eForward, true)?;
                                    }
                                    annot.m_DomainInfo_S[i + 1] = d_map.get_seq_pos_from_seq_pos(1, 0, stop_copy as TSeqPos, eBackwards, true)?;
                                }
                            }
                        }

                        if start > s_stop || stop < s_start {
                            continue;
                        }
                        start = start.max(s_start);
                        stop = stop.min(s_stop);
                        if start > stop {
                            continue;
                        }

                        start = s_map.get_seq_pos_from_seq_pos(0, 1, start as TSeqPos, eForward, true)?;
                        stop = s_map.get_seq_pos_from_seq_pos(0, 1, stop as TSeqPos, eBackwards, true)?;

                        if (start - q_ends[1]) * q_dir > 0 || (stop - q_ends[0]) * q_dir < 0 {
                            continue;
                        }
                        if (start - q_ends[0]) * q_dir < 0 {
                            start = q_ends[0];
                        }
                        if (stop - q_ends[1]) * q_dir > 0 {
                            stop = q_ends[1];
                        }
                        if (start - stop) * q_dir > 0 {
                            continue;
                        }

                        let aln_start = q_map.get_aln_pos_from_seq_pos(0, start as TSeqPos, eNone, true)?;
                        let seg = q_map.get_seg(aln_start as TSeqPos);
                        if q_map.get_start(1, seg, 0) >= 0 {
                            // no mapping for gap
                            start = q_map.get_seq_pos_from_seq_pos(1, 0, start as TSeqPos, eForward, true)?;
                            start = q_map.get_seq_pos_from_seq_pos(0, 1, start as TSeqPos, eNone, true)?;
                        }

                        let aln_stop = q_map.get_aln_pos_from_seq_pos(0, stop as TSeqPos, eNone, true)?;
                        let seg = q_map.get_seg(aln_stop as TSeqPos);
                        if q_map.get_start(1, seg, 0) >= 0 {
                            stop = q_map.get_seq_pos_from_seq_pos(1, 0, stop as TSeqPos, eBackwards, true)?;
                            stop = q_map.get_seq_pos_from_seq_pos(0, 1, stop as TSeqPos, eNone, true)?;
                        }

                        if (start - stop) * q_dir > 0 {
                            continue;
                        }
                        // annotate query
                        annot.m_DomainInfo[i] = start;
                        annot.m_DomainInfo[i + 1] = stop;
                    }

                    // extension of the first and last annotated domain (if any)
                    let info = &mut annot.m_DomainInfo;
                    let mut i = 0;
                    while i < 10 && info[i] < 0 {
                        i += 2;
                    }
                    if i < 10 && domain_info[i] > 0 {
                        let extension = (domain_info[i] - 1 - s_map.get_seq_pos_from_seq_pos(1, 0, info[i] as TSeqPos, eBackwards, true)?) * q_dir;
                        info[i] += extension;
                        // this does not get reversed like m_DomainInfo
                        annot.m_DomainInfo_S[i] -= extension.abs();

                        info[i] = info[i].max(0);
                        annot.m_DomainInfo_S[i] = annot.m_DomainInfo_S[i].max(0);

                        i += 2;
                        while i < 10 && info[i] >= 0 {
                            info[i] = info[i - 1] + q_dir;
                            i += 2;
                        }
                        let mut i: i32 = 9;
                        while i > 0 && info[i as usize] < 0 {
                            i -= 2;
                        }
                        if i >= 0 {
                            let i = i as usize;
                            info[i] += (domain_info[i] - 1 - s_map.get_seq_pos_from_seq_pos(1, 0, info[i] as TSeqPos, eForward, true)?) * q_dir;
                            info[i] = info[i].max(0);
                        }
                    }

                    // any extra alignments after FWR3 are attributed to CDR3
                    let mut start = info[9];

                    if start >= 0 && (start - q_ends[1]) * q_dir < 0 {
                        start = q_map.get_seq_pos_from_seq_pos(1, 0, (start + q_dir) as TSeqPos, eForward, true)?;
                        start = q_map.get_seq_pos_from_seq_pos(0, 1, start as TSeqPos, eNone, true)?;

                        if (start - q_ends[1]) * q_dir <= 0 {
                            info[10] = start;
                            info[11] = q_ends[1];
                        }
                    }
                    // annotate the query frame offset
                    let frame_offset = self.m_AnnotationInfo.get_frame_offset(&sid);

                    if frame_offset >= 0 {
                        // the start and stop of an alignment are unsigned
                        let frame = |pos: TSeqPos| ((pos + 3).wrapping_sub(frame_offset as u32) % 3) as i32;
                        let mut q_start = it.get_seq_start(0)? as i32;
                        let mut q_stop = it.get_seq_stop(0)? as i32;
                        let mut q_mid = q_start + q_stop;
                        let mut q_dif = q_stop - q_start;
                        let mut frame_adj = (3 - frame(it.get_seq_start(1)?)) % 3;
                        annot.m_FrameInfo[0] = (q_mid - q_dir * q_dif) / 2 + q_dir * frame_adj;

                        // counting frame from fwr3 end, not the V end since we need to ignore a few bases
                        // in the CDR3 to allow any insertion or deletion at V gene end
                        if info[9] > 0 {
                            let fwr3_stop = info[9];
                            if annot.m_MinusStrand {
                                q_start = q_start.max(fwr3_stop);
                                frame_adj = (s_map.get_seq_pos_from_seq_pos(1, 0, q_start as TSeqPos, eBackwards, true)? + 3 - frame_offset) % 3;
                            } else {
                                q_stop = q_stop.min(fwr3_stop);
                                frame_adj = (s_map.get_seq_pos_from_seq_pos(1, 0, q_stop as TSeqPos, eBackwards, true)? + 3 - frame_offset) % 3;
                            }
                            q_mid = q_start + q_stop;
                            q_dif = q_stop - q_start;
                        } else {
                            frame_adj = frame(it.get_seq_stop(1)?);
                        }

                        annot.m_FrameInfo[1] = (q_mid + q_dir * q_dif) / 2 - q_dir * frame_adj;
                    }
                    break;
                }
                if custom {
                    // only use top hit custom annotation. This is not done via alignment mapping.
                    break;
                }
            }
        }
        Ok(())
    }

    /// Set the subject chain type and frame info
    fn x_set_chain_type(results: &TIgBlastResultSet, annots: &mut [CIgAnnotation]) {
        for (ig_result, annot) in results.iter().zip(annots) {
            if ig_result.has_alignments() {
                let mut num_aligns = ig_result.get_seq_align().map_or(0, |a| a.len()) as i32;
                let actual = [(ig_result.m_NumActualV, "V"), (ig_result.m_NumActualD, "D"), (ig_result.m_NumActualJ, "J"), (ig_result.m_NumActualC, "C")];
                for (num, r#type) in actual {
                    for _ in 0..num {
                        annot.m_ChainType.push(r#type.into());
                        num_aligns -= 1;
                    }
                }
                for _ in 0..num_aligns {
                    annot.m_ChainType.push(b"N/A".to_vec());
                }
            }
        }
    }

    /// Sort blast results according to evalue
    fn s_sort_results_by_evalue(results: &CSearchResultSet) -> Result<(), CException> {
        for result in results.iter() {
            if result.has_alignments() {
                s_sort(&mut *deref(result.set_seq_align())?, s_compare_seq_align_by_evalue)?;
            }
        }
        Ok(())
    }

    /// Convert bl2seq result to database search mode
    /// convert sequencecomparison to database mode
    fn x_convert_result_type(&self, result: &mut CSearchResultSet) -> Result<(), CException> {
        if result.get_result_type() != eSequenceComparison {
            return Ok(());
        }

        let num_queries = self.m_Query.size();
        let num_results = result.get_num_results();
        let mut ir = 0;
        let mut retv = CSearchResultSet::with_type(eDatabaseSearch);
        let query_id = |iq: usize| deref(self.m_Query.get_blast_search_query(iq).get_query_id().cloned());

        let mut iq = 0;
        while iq < num_queries && ir < num_results {
            let res = result.at(ir);
            ir += 1;
            let ancillary = res.get_ancillary_data();
            let errmsg = res.get_errors(eBlastSevError as i32);
            let rid = deref(res.get_seq_id())?;
            let mut align = (*deref(res.get_seq_align())?).clone();

            let mut qid = query_id(iq)?;
            while !qid.r#match(rid) {
                retv.push_back(s_new_search_results(Some(qid), None, errmsg.clone(), ancillary.cloned()));
                iq += 1;
                qid = query_id(iq)?;
            }

            while ir < num_results && deref(result.at(ir).get_seq_id())?.r#match(&qid) {
                let add = deref(result.at(ir).get_seq_align())?;
                ir += 1;
                align.extend(add.iter().cloned());
            }
            retv.push_back(s_new_search_results(Some(qid), Some(Arc::new(align)), errmsg, ancillary.cloned()));
            iq += 1;
        }

        *result = retv;
        Ok(())
    }

    /// Append blast results to the final results
    fn s_append_results(results: &CSearchResultSet, num_aligns: i32, gene: i32, final_results: &mut Option<TIgBlastResultSet>) -> Result<(), CException> {
        let new_result = final_results.is_none();
        let final_results = final_results.get_or_insert_default();

        let mut iq = 0;
        for result in results.iter() {
            let mut align = None;
            let mut actual_align = 0;

            if result.has_alignments() {
                // keep only the first num_alignments
                if num_aligns >= 0 {
                    let mut align_list = deref(result.set_seq_align())?;
                    align_list.truncate(num_aligns as usize);
                    actual_align = align_list.len() as i32;
                }
                align = result.get_seq_align();
            }

            let errmsg = result.get_errors(eBlastSevError as i32);
            let query = result.get_seq_id();

            let ig_result;
            if new_result {
                // TODO maybe we need the db ancillary instead?
                final_results.push(CIgBlastResults::new(query.cloned(), align, errmsg, result.get_ancillary_data().cloned()));
                ig_result = final_results.last_mut().unwrap();
            } else {
                while !deref(deref(final_results.get(iq))?.get_seq_id())?.r#match(deref(query)?) {
                    iq += 1;
                }
                ig_result = &mut final_results[iq];
                if let Some(align) = align {
                    let mut ig_list = deref(ig_result.set_seq_align())?;
                    let mut align_list = (*align).clone();

                    if gene < 0 {
                        // Remove duplicate seq_aligns
                        s_keep(&mut align_list, |it| Ok(!s_seq_align_in_set(&ig_list, it)?))?;
                    }

                    // The original also combines the errors, but into the copy which GetErrors() returns.
                    ig_list.extend(align_list.iter().cloned());
                }
            }

            match gene {
                0 => ig_result.m_NumActualV = actual_align,
                1 => ig_result.m_NumActualD = actual_align,
                2 => ig_result.m_NumActualJ = actual_align,
                3 => ig_result.m_NumActualC = actual_align,
                _ => {}
            }
        }
        Ok(())
    }

    /// Append annotation info to the final results
    fn x_set_annotation(&self, annots: Vec<CIgAnnotation>, final_results: &mut TIgBlastResultSet) {
        for (ig_result, annot) in final_results.iter_mut().zip(annots) {
            if annot.m_GeneInfo[4] < 0 && self.m_IgOptions.m_MinJLength > 0 {
                // no J
                if ig_result.has_alignments()
                    && let Some(mut align) = ig_result.set_seq_align()
                {
                    align.clear();
                }
            }
            *ig_result.set_ig_annotation() = annot;
        }
    }
}
