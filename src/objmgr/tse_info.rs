//! objmgr/tse_info, seq_annot_info, annot_object, annot_object_index: a top level entry in a scope, with an index of its features.
//!
//! The index is made when features are first searched. Annotations and features are known by their numbers, which are in the
//! order of registration in the original (`CBioObjectId`). Left out: annotations other than features (alignments and graphs
//! are skipped, as nothing here searches for them), editing.
use super::annot_type_index::CAnnotType_Index;
use super::bioseq_base_info::EBaseObject;
use super::bioseq_info::CBioseq_Info;
use super::data_loader::{CDataLoader, TBlobId};
use super::data_source::{SIdIndex, s_is_weak_match};
use super::handle_range::*;
use super::handle_range_map::*;
use super::objmgr_exception::CObjMgrException;
use super::seq_map::CChunk;
use super::seq_table_info::CSeqTableInfo;
use super::snp_annot_info::*;
use super::tse_chunk_info::*;
use super::tse_split_info::{CTSE_Split_Info, s_duplicate_id_message};
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbimtx::CMutex;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::seq_id::e_YES;
use crate::objects::*;
use crate::serial::CSerialObject;
use crate::serial::objistrasnb::eFNP_Default;
use crate::serial::objostrasn::CObjectOStreamAsn;
use crate::util::range::TSeqRange;
use crate::util::rangemap::CRangeMultimap;
use crate::{NCBI_THROW, STR};
use std::any::Any;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::{Bound, Range};
use std::sync::atomic::{AtomicBool, AtomicI32, AtomicU64, AtomicUsize, Ordering::*};
use std::sync::{Arc, Mutex, OnceLock, RwLock, RwLockReadGuard, Weak};

/// `CBioseq_Handle::EBioseqStateFlags`
pub type TBlobState = i32;
pub const fState_none: TBlobState = 0;
pub const fState_suppress_temp: TBlobState = 1 << 0;
pub const fState_suppress_perm: TBlobState = 1 << 1;
pub const fState_suppress: TBlobState = fState_suppress_temp | fState_suppress_perm;
pub const fState_dead: TBlobState = 1 << 2;
pub const fState_confidential: TBlobState = 1 << 3;
pub const fState_withdrawn: TBlobState = 1 << 4;
pub const fState_no_data: TBlobState = 1 << 5;
pub const fState_conflict: TBlobState = 1 << 6;
pub const fState_not_found: TBlobState = 1 << 7;
pub const fState_other_error: TBlobState = 1 << 8;

/// `CAnnotName`: `None` is for unnamed annotations, which are first
pub type CAnnotName = Option<string>;

/// What a top level entry is made of
#[derive(Clone, Copy)]
enum ERoot {
    Entry(*const CSeq_entry),
    Seq(*const CBioseq),
}

/// The contents of an entry, which never change
pub(super) struct SRoot {
    m_Entry: ERoot,
    m_Owner: Arc<dyn Any + Send + Sync>,
    pub(super) m_Bioseqs: Vec<*const CBioseq>,
    m_HasAnnot: bool,
    m_Tables: BTreeMap<*const CSeq_annot, Arc<CSeqTableInfo>>,
    m_SetObjectInfo: CTSE_SetObjectInfo,
}

pub struct CSeq_annot_Info {
    m_Object: *const CSeq_annot,
    m_Name: CAnnotName,
    /// `GetXrefTSE()`: number of the entry in which ids of features are unique
    m_XrefTSE: usize,
}

impl CSeq_annot_Info {
    /// `x_UpdateName`
    fn x_get_name(annot: &CSeq_annot, tse: &CTSE_Info) -> Result<CAnnotName, CException> {
        let mut zoom_level = -1;
        let mut name: CAnnotName = None;
        for id in annot.id.iter().flatten() {
            if let CAnnot_id::e_Other(text_id) = id
                && let Some(acc) = &text_id.accession
            {
                name = Some(match text_id.version {
                    Some(ver) => STR!(acc, ".", ver.to_string()),
                    None => acc.clone(),
                });
                break;
            }
        }
        for desc in annot.desc.iter().flat_map(|x| &x.0) {
            match desc {
                CAnnotdesc::e_Name(n) if name.is_none() => name = Some(n.clone()),
                CAnnotdesc::e_User(user) if zoom_level < 0 => {
                    if matches!(&user.type_, CObject_id::e_Str(s) if s == b"AnnotationTrack")
                        && let Some(field) = user.get_field_ref(b"ZoomLevel", b".")?
                        && let CUser_field_C_Data::e_Int(level) = field.data
                    {
                        zoom_level = level;
                    }
                }
                _ => {}
            }
        }
        // the name of the whole entry replaces its own
        let name = tse.get_name().or(name);
        Ok(name.map(|name| if zoom_level >= 0 { STR!(name, "@@", zoom_level.to_string()) } else { name }))
    }
}

/// `x_InitFeatTable`: what is known about the columns if the annotation is a table
pub(super) fn s_make_table_info(annot: &CSeq_annot) -> Result<Option<Arc<CSeqTableInfo>>, CException> {
    match &annot.data {
        CSeq_annot_C_Data::e_Seq_table(table) => Ok(Some(Arc::new(CSeqTableInfo::new(table)?))),
        _ => Ok(None),
    }
}

/// A row of a table
pub struct STableRow {
    pub m_Table: Arc<CSeqTableInfo>,
    /// or `kWholeAnnotIndex`
    pub m_Row: usize,
    /// `eAnnot_SortedSeqTable`: the original knows only the table with `kWholeAnnotIndex` then
    pub m_Sorted: bool,
    /// with the exception, if it couldn't be made completely
    m_Feat: OnceLock<Box<(CSeq_feat, Option<CException>)>>,
}

impl STableRow {
    pub(super) fn get_feat(&self) -> &(CSeq_feat, Option<CException>) {
        self.m_Feat.get_or_init(|| {
            let mut feat = CSeq_feat::default();
            let exception = self.m_Table.update_seq_feat(self.m_Row, &mut feat).err();
            Box::new((feat, exception))
        })
    }
}

pub const kWholeAnnotIndex: usize = usize::MAX;

/// `CAnnotObject_Info`: a feature of an annotation, or features in a chunk that isn't loaded (`IsChunkStub`), or a sorted
/// table, or a reference to other annotations
pub struct CAnnotObject_Info {
    /// Number in the entry
    pub m_Number: usize,
    /// for a stub
    pub(super) m_Chunk: Option<Arc<CTSE_Chunk_Info>>,
    /// Number of the annotation in the entry
    pub m_Annot: usize,
    /// Number of the feature in the annotation
    pub m_AnnotIndex: usize,
    /// null if this isn't a plain feature
    m_Feat: *const CSeq_feat,
    m_Table: Option<Box<STableRow>>,
    m_SNP: Option<Box<SSNPRow>>,
    /// null if this isn't a reference
    m_Locs: *const CSeq_loc,
    m_FeatType: CSeqFeatData_E_Choice,
    m_FeatSubtype: CSeqFeatData_ESubtype,
}

impl CAnnotObject_Info {
    fn x_new(m_Number: usize, m_Annot: usize, m_AnnotIndex: usize, (m_FeatType, m_FeatSubtype): (CSeqFeatData_E_Choice, CSeqFeatData_ESubtype)) -> Self {
        CAnnotObject_Info { m_Number, m_Chunk: None, m_Annot, m_AnnotIndex, m_Feat: std::ptr::null(), m_Table: None, m_SNP: None, m_Locs: std::ptr::null(), m_FeatType, m_FeatSubtype }
    }

    /// A feature from a table is made the first time.
    pub fn get_feat(&self) -> Result<&CSeq_feat, CException> {
        if let Some(row) = &self.m_SNP {
            return row.get_feat();
        }
        match &self.m_Table {
            None => crate::corelib::ncbiobj::deref(unsafe { self.m_Feat.as_ref() }),
            Some(row) => {
                let (feat, exception) = row.get_feat();
                exception.clone().map_or(Ok(feat), Err)
            }
        }
    }

    pub fn get_table_row(&self) -> Option<&STableRow> {
        self.m_Table.as_deref()
    }

    /// `IsSNPTableFeat`
    pub fn get_snp_row(&self) -> Option<&SSNPRow> {
        self.m_SNP.as_deref()
    }

    /// `HasAnnotObject_Info`: the original has none for variations and rows of sorted tables
    pub fn has_annot_object_info(&self) -> bool {
        self.m_SNP.is_none() && !self.m_Table.as_ref().is_some_and(|x| x.m_Sorted)
    }

    pub fn get_locs(&self) -> Option<&CSeq_loc> {
        unsafe { self.m_Locs.as_ref() }
    }

    /// Whether `partial` is set
    pub fn get_partial(&self) -> Result<bool, CException> {
        if self.m_SNP.is_some() {
            return Ok(false);
        }
        match &self.m_Table {
            Some(row) => row.m_Table.is_partial(row.m_Row),
            None => Ok(self.get_feat()?.partial == Some(true)),
        }
    }

    pub fn get_feat_type(&self) -> CSeqFeatData_E_Choice {
        self.m_FeatType
    }

    pub fn get_feat_subtype(&self) -> CSeqFeatData_ESubtype {
        self.m_FeatSubtype
    }

}

/// `x_ProcessFeat`: the sequences and ranges of the location, and of the product
fn s_get_maps(feat: &CSeq_feat, master: &Option<Arc<CMasterSeqSegments>>) -> Vec<CHandleRangeMap> {
        let mode = match &feat.except_text {
            Some(text) if text.windows(14).any(|x| x == b"trans-splicing") => eTransSplicing,
            Some(text) if text.windows(12).any(|x| x == b"circular RNA") => eCircularRNA,
            _ => eNoTransSplicing,
        };
        std::iter::once(&feat.location).chain(&feat.product).map(|loc| s_get_map(loc, mode, master)).collect()
}

fn s_get_map(loc: &CSeq_loc, mode: ETransSplicing, master: &Option<Arc<CMasterSeqSegments>>) -> CHandleRangeMap {
    let mut hrmap = CHandleRangeMap::default();
    hrmap.set_master_seq(master.clone());
    hrmap.add_location(loc, mode);
    hrmap
}

/// Place of a feature on a sequence. The flags for simple locations are only for features in tables.
#[derive(Clone)]
pub struct SAnnotObject_Index {
    /// Number of the feature in the entry
    pub m_AnnotObject_Info: usize,
    pub m_HandleRange: Option<Arc<CHandleRange>>,
    /// 0 for the location, 1 for the product
    pub m_AnnotLocationIndex: usize,
    pub m_Flags: u32,
}

impl SAnnotObject_Index {
    pub const fStrand_plus: u32 = eStrandPlus;
    pub const fStrand_minus: u32 = eStrandMinus;
    pub const fStrand_both: u32 = eStrandAny;
    pub const fMultiId: u32 = 1 << 2;
    pub const fPartial: u32 = 1 << 3;
    pub const fSimpleLocation_Mask: u32 = 3 << 4;
    pub const fLocation_Point: u32 = 1 << 4;
    pub const fLocation_Interval: u32 = 2 << 4;
    pub const fLocation_Whole: u32 = 3 << 4;

    fn new(m_AnnotObject_Info: usize) -> Self {
        SAnnotObject_Index { m_AnnotObject_Info, m_HandleRange: None, m_AnnotLocationIndex: 0, m_Flags: 0 }
    }

    /// 0 if the location isn't simple
    pub fn get_simple_location(&self) -> u32 {
        self.m_Flags & Self::fSimpleLocation_Mask
    }

    fn set_partial(&mut self, partial: bool) {
        self.m_Flags = self.m_Flags & !Self::fPartial | if partial { Self::fPartial } else { 0 };
    }

    pub fn get_multi_id_flag(&self) -> bool {
        self.m_Flags & Self::fMultiId != 0
    }
}

/// `SIdAnnotObjs`: features on one sequence, by type
#[derive(Default)]
pub struct SIdAnnotObjs {
    m_AnnotSet: Vec<Option<CRangeMultimap<SAnnotObject_Index>>>,
    /// tables of variations, with the number of the first one in the entry
    m_SNPSet: Vec<(usize, Arc<CSeq_annot_SNP_Info>)>,
}

impl SIdAnnotObjs {
    fn x_get_range_map(&mut self, index: usize) -> &mut CRangeMultimap<SAnnotObject_Index> {
        if index >= self.m_AnnotSet.len() {
            self.m_AnnotSet.resize_with(index + 1, || None);
        }
        self.m_AnnotSet[index].get_or_insert_default()
    }

    pub(super) fn get_snp_set(&self) -> &[(usize, Arc<CSeq_annot_SNP_Info>)] {
        &self.m_SNPSet
    }

    /// The types that have features, in order
    pub fn range_maps(&self) -> impl Iterator<Item = (usize, &CRangeMultimap<SAnnotObject_Index>)> {
        self.m_AnnotSet.iter().enumerate().filter_map(|(i, x)| x.as_ref().filter(|x| !x.empty()).map(|x| (i, x)))
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EFeatIdType {
    eFeatId_id,
    eFeatId_xref,
}
pub use EFeatIdType::*;

/// `CObject_id` as a key. Numbers and strings are in indexes of their own.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum TFeatId {
    Int(i32),
    Str(string),
}

fn s_feat_id(id: &CObject_id) -> TFeatId {
    match id {
        CObject_id::e_Id(id) => TFeatId::Int(*id as i32),
        CObject_id::e_Str(str) => TFeatId::Str(str.clone()),
        CObject_id::e_not_set => TFeatId::Str(vec![]),
    }
}

#[derive(Default)]
pub struct SAnnotIndex {
    pub m_Annots: Vec<CSeq_annot_Info>,
    /// The objects stay where they are when others are added
    m_Infos: Vec<*const CAnnotObject_Info>,
    m_InfoStore: Vec<Box<[CAnnotObject_Info]>>,
    m_NamedAnnotObjs: BTreeMap<CAnnotName, BTreeMap<CSeq_id_Handle, SIdAnnotObjs>>,
    m_FeatIdIndex: BTreeMap<CSeqFeatData_ESubtype, SFeatIdIndex>,
    /// by name, and if it is a locus tag
    m_LocusIndex: BTreeMap<(string, bool), Vec<usize>>,
    /// what of the entry is in here
    m_Root: bool,
    m_Chunks: BTreeSet<TChunkId>,
    m_ChunkAnnots: usize,
    m_Error: Option<CException>,
}

/// The pointers are into `m_InfoStore`, and from there into the entry.
unsafe impl Send for SAnnotIndex {}
unsafe impl Sync for SAnnotIndex {}

#[derive(Clone, Copy)]
enum SFeatIdInfo {
    Info(usize),
    Chunk(TChunkId),
}

#[derive(Default)]
struct SFeatIdIndex {
    /// chunks of which nothing is known about the ids of their features
    m_Chunks: Vec<TChunkId>,
    m_Index: BTreeMap<TFeatId, Vec<(EFeatIdType, SFeatIdInfo)>>,
}

/// Of an entry of a data source
struct SBlob {
    m_BlobId: TBlobId,
    m_DataLoader: Weak<dyn CDataLoader>,
}

pub struct CTSE_Info {
    /// not set for an entry of a data source before it is loaded, or if it has only chunks
    m_Root: OnceLock<SRoot>,
    /// `m_LoadIndex`: entries are ordered by it
    m_LoadIndex: u64,
    m_AnnotIndex: RwLock<SAnnotIndex>,

    m_Blob: Option<SBlob>,
    m_Name: Mutex<CAnnotName>,
    m_BlobState: AtomicI32,
    m_BlobVersion: AtomicI32,
    m_Split: OnceLock<Box<CTSE_Split_Info>>,
    pub(super) m_LoadMutex: CMutex,
    m_Loaded: AtomicBool,
    /// references to this in the data source
    m_IndexCount: AtomicUsize,
}

// The pointers are into the owner, which nobody changes.
unsafe impl Send for CTSE_Info {}
unsafe impl Sync for CTSE_Info {}

/// An entry on the way down from the top
#[derive(Clone, Copy)]
pub(super) struct SEntry {
    pub(super) m_Number: usize,
    pub(super) m_Class: Option<CBioseq_set_EClass>,
}

/// `CSeq_entry_Info::GetXrefTSE()` of the last entry
pub(super) fn s_get_xref_tse(path: &[SEntry], is_set: bool) -> usize {
    let last = path.len() - 1;
    if last == 0 {
        return path[0].m_Number;
    }
    let mut bss = if is_set { last } else { last - 1 };
    for class in [CBioseq_set::eClass_parts, CBioseq_set::eClass_segset] {
        if path[bss].m_Class == Some(class) {
            if bss == 0 {
                return path[0].m_Number;
            }
            bss -= 1;
        }
    }
    path[bss].m_Number
}

/// Calls `f` for all annotations, those of a set before those of its members
fn s_for_each_annot<'a>(root: ERoot, f: &mut dyn FnMut(&'a CSeq_annot, usize) -> Result<(), CException>) -> Result<(), CException> {
    fn seq<'a>(seq: &'a CBioseq, path: &[SEntry], f: &mut dyn FnMut(&'a CSeq_annot, usize) -> Result<(), CException>) -> Result<(), CException> {
        seq.annot.iter().flatten().try_for_each(|annot| f(annot, s_get_xref_tse(path, false)))
    }
    fn walk<'a>(entry: &'a CSeq_entry, path: &mut Vec<SEntry>, count: &mut usize, f: &mut dyn FnMut(&'a CSeq_annot, usize) -> Result<(), CException>) -> Result<(), CException> {
        let m_Class = if let CSeq_entry::e_Set(set) = entry { set.class } else { None };
        path.push(SEntry { m_Number: *count, m_Class });
        *count += 1;
        match entry {
            CSeq_entry::e_Seq(s) => seq(s, path, f)?,
            CSeq_entry::e_Set(set) => {
                set.annot.iter().flatten().try_for_each(|annot| f(annot, s_get_xref_tse(path, true)))?;
                set.seq_set.iter().try_for_each(|x| walk(x, path, count, f))?;
            }
            CSeq_entry::e_not_set => {}
        }
        path.pop();
        Ok(())
    }
    match root {
        ERoot::Entry(entry) => walk(unsafe { &*entry }, &mut vec![], &mut 0, f),
        ERoot::Seq(s) => seq(unsafe { &*s }, &[SEntry { m_Number: 0, m_Class: None }], f),
    }
}

/// Calls `f` for all sequences and sets with the sets around them, from the inside out, and the entries from the top
pub(super) fn s_for_each_object(root: &SRoot, f: &mut dyn FnMut(EBaseObject, &[*const CBioseq_set], &[SEntry])) {
    fn walk(entry: &CSeq_entry, parents: &[*const CBioseq_set], path: &mut Vec<SEntry>, count: &mut usize, f: &mut dyn FnMut(EBaseObject, &[*const CBioseq_set], &[SEntry])) {
        let m_Class = if let CSeq_entry::e_Set(set) = entry { set.class } else { None };
        path.push(SEntry { m_Number: *count, m_Class });
        *count += 1;
        match entry {
            CSeq_entry::e_Seq(seq) => f(EBaseObject::Seq(seq as *const CBioseq), parents, path),
            CSeq_entry::e_Set(set) => {
                f(EBaseObject::Set(set as *const CBioseq_set), parents, path);
                let inside: Vec<*const CBioseq_set> = std::iter::once(set as *const CBioseq_set).chain(parents.iter().copied()).collect();
                set.seq_set.iter().for_each(|x| walk(x, &inside, path, count, f));
            }
            CSeq_entry::e_not_set => {}
        }
        path.pop();
    }
    match root.m_Entry {
        ERoot::Entry(entry) => walk(unsafe { &*entry }, &[], &mut vec![], &mut 0, f),
        ERoot::Seq(seq) => f(EBaseObject::Seq(seq), &[], &[SEntry { m_Number: 0, m_Class: None }]),
    }
}

fn s_asn_text<T: CSerialObject>(feat: &T) -> Result<string, CException> {
    let mut o = CObjectOStreamAsn::new(eFNP_Default);
    o.write(feat)?;
    Ok(o.into_bytes())
}

/// `GetReverseMatchingHandles(id)` contains `match_id`: it is the same or a weaker form of the id
pub(super) fn s_is_reverse_match(id: &CSeq_id, match_id: &CSeq_id) -> bool {
    if CSeq_id_Handle::get_handle(id) == CSeq_id_Handle::get_handle(match_id) {
        return true;
    }
    // ids of nucleotide databases are in one table
    let tree = |id: &CSeq_id| match id {
        CSeq_id::e_Genbank(_) | CSeq_id::e_Embl(_) | CSeq_id::e_Ddbj(_) => CSeq_id_E_Choice::e_Genbank,
        id => id.which(),
    };
    match (id, match_id) {
        (CSeq_id::e_Pdb(pid), CSeq_id::e_Pdb(pid2)) => {
            // find id without release date
            pid.rel.is_some() && pid2.rel.is_none() && {
                let mut no_rel = pid.clone();
                no_rel.rel = None;
                CSeq_id::e_Pdb(no_rel).compare(match_id) == e_YES
            }
        }
        _ => match (id.get_textseq_id(), match_id.get_textseq_id()) {
            (Some(tid), Some(tst)) if tree(id) == tree(match_id) => match (&tid.accession, &tst.accession) {
                (Some(acc), Some(tst_acc)) => acc.eq_ignore_ascii_case(tst_acc) && (tst.version.is_none() || tst.version == tid.version),
                _ => false,
            },
            _ => false,
        },
    }
}

impl CTSE_Info {
    fn x_new(root: Option<SRoot>, m_Blob: Option<SBlob>) -> Arc<Self> {
        static s_LoadIndex: AtomicU64 = AtomicU64::new(0);
        Arc::new(CTSE_Info {
            m_Loaded: AtomicBool::new(m_Blob.is_none()),
            m_Root: root.map_or_else(OnceLock::new, OnceLock::from),
            m_LoadIndex: s_LoadIndex.fetch_add(1, Relaxed),
            m_AnnotIndex: RwLock::default(),
            m_Blob,
            m_Name: Mutex::default(),
            m_BlobState: AtomicI32::new(0),
            m_BlobVersion: AtomicI32::new(-1),
            m_Split: OnceLock::new(),
            m_LoadMutex: CMutex::new(),
            m_IndexCount: AtomicUsize::new(0),
        })
    }

    fn x_make_root(m_Entry: ERoot, m_Owner: Arc<dyn Any + Send + Sync>, m_Bioseqs: Vec<*const CBioseq>) -> Result<SRoot, CException> {
        type TTables = BTreeMap<*const CSeq_annot, Arc<CSeqTableInfo>>;
        // The annotations of a set are attached after its members
        fn walk(entry: &CSeq_entry, add: &mut dyn FnMut(&Option<Vec<CSeq_annot>>) -> Result<(), CException>) -> Result<(), CException> {
            match entry {
                CSeq_entry::e_Seq(seq) => add(&seq.annot),
                CSeq_entry::e_Set(set) => {
                    set.seq_set.iter().try_for_each(|x| walk(x, add))?;
                    add(&set.annot)
                }
                CSeq_entry::e_not_set => Ok(()),
            }
        }
        let mut m_HasAnnot = false;
        let mut m_Tables = TTables::new();
        let mut add = |annots: &Option<Vec<CSeq_annot>>| -> Result<(), CException> {
            for annot in annots.iter().flatten() {
                m_HasAnnot = true;
                if let Some(table) = s_make_table_info(annot)? {
                    m_Tables.insert(annot, table);
                }
            }
            Ok(())
        };
        match m_Entry {
            ERoot::Entry(entry) => walk(unsafe { &*entry }, &mut add)?,
            ERoot::Seq(seq) => add(unsafe { &(*seq).annot })?,
        }
        Ok(SRoot { m_Entry, m_Owner, m_Bioseqs, m_HasAnnot, m_Tables, m_SetObjectInfo: Default::default() })
    }

    /// Includes the check for sequences with the same id
    fn new(m_Entry: ERoot, m_Owner: Arc<dyn Any + Send + Sync>, m_Bioseqs: Vec<*const CBioseq>, set_info: CTSE_SetObjectInfo) -> Result<Arc<Self>, CException> {
        let mut root = Self::x_make_root(m_Entry, m_Owner, m_Bioseqs)?;
        root.m_SetObjectInfo = set_info;
        s_check_ids(&root.m_Bioseqs)?;
        Ok(Self::x_new(Some(root), None))
    }

    /// An entry of a data source, which is not loaded yet
    pub(super) fn from_blob(m_BlobId: TBlobId, m_DataLoader: Weak<dyn CDataLoader>) -> Arc<Self> {
        Self::x_new(None, Some(SBlob { m_BlobId, m_DataLoader }))
    }

    /// The loader of an entry of a data source
    pub(super) fn x_get_data_loader(&self) -> Option<Arc<dyn CDataLoader>> {
        self.m_Blob.as_ref()?.m_DataLoader.upgrade()
    }

    /// `SetSeq_entry` of an entry of a data source
    pub fn set_seq_entry(&self, entry: Arc<CSeq_entry>) -> Result<(), CException> {
        self.set_seq_entry_with_info(entry, Default::default())
    }

    /// `SetSeq_entry(entry, set_info)`
    pub fn set_seq_entry_with_info(&self, entry: Arc<CSeq_entry>, set_info: CTSE_SetObjectInfo) -> Result<(), CException> {
        let mut m_Bioseqs = vec![];
        collect_bioseqs(&entry, &mut |seq| m_Bioseqs.push(seq as *const CBioseq));
        let mut root = Self::x_make_root(ERoot::Entry(&*entry), entry, m_Bioseqs)?;
        root.m_SetObjectInfo = set_info;
        s_check_ids(&root.m_Bioseqs)?;
        if self.m_Root.set(root).is_err() {
            NCBI_THROW!(CObjMgrException, eAddDataError, "the entry already has contents");
        }
        match self.m_Split.get() {
            Some(split) => split.x_set_contents(&self.m_Root.get().unwrap()),
            None => Ok(()),
        }
    }

    pub fn has_no_seq_entry(&self) -> bool {
        self.m_Root.get().is_none()
    }

    /// The sequence or set that is the whole entry
    pub(crate) fn x_get_base_object(&self) -> Option<EBaseObject> {
        match self.m_Root.get()?.m_Entry {
            ERoot::Seq(seq) => Some(EBaseObject::Seq(seq)),
            ERoot::Entry(entry) => match unsafe { &*entry } {
                CSeq_entry::e_Seq(seq) => Some(EBaseObject::Seq(seq)),
                CSeq_entry::e_Set(set) => Some(EBaseObject::Set(set)),
                CSeq_entry::e_not_set => None,
            },
        }
    }

    pub fn get_blob_id(&self) -> Option<&TBlobId> {
        self.m_Blob.as_ref().map(|x| &x.m_BlobId)
    }

    /// The name of all annotations in the entry, if it has one
    pub fn get_name(&self) -> CAnnotName {
        self.m_Name.lock().unwrap_or_else(|e| e.into_inner()).clone()
    }

    pub fn set_name(&self, name: CAnnotName) {
        *self.m_Name.lock().unwrap_or_else(|e| e.into_inner()) = name;
    }

    pub fn get_blob_state(&self) -> i32 {
        self.m_BlobState.load(Relaxed)
    }

    pub fn set_blob_state(&self, state: i32) {
        self.m_BlobState.store(state, Relaxed);
    }

    pub fn get_blob_version(&self) -> i32 {
        self.m_BlobVersion.load(Relaxed)
    }

    pub fn set_blob_version(&self, version: i32) {
        self.m_BlobVersion.store(version, Relaxed);
    }

    /// `GetBlobOrder`: less blob state order first, higher blob version second
    pub fn get_blob_order(&self) -> (i32, i32) {
        (self.get_blob_state() & (fState_dead | fState_no_data), -self.get_blob_version())
    }

    pub(super) fn x_is_loaded(&self) -> bool {
        self.m_Loaded.load(Acquire)
    }

    pub(super) fn x_set_loaded(&self) {
        self.m_Loaded.store(true, Release);
    }

    pub(super) fn x_get_index_count(&self) -> usize {
        self.m_IndexCount.load(Relaxed)
    }

    pub(super) fn x_set_index_count(&self, count: usize) {
        self.m_IndexCount.store(count, Relaxed);
    }

    // parts that are loaded later

    /// `HasSplitInfo`, `GetSplitInfo`
    pub fn x_get_split_info(&self) -> Option<&CTSE_Split_Info> {
        self.m_Split.get().map(|x| &**x)
    }

    /// `GetSplitInfo` of an entry that is being loaded: it is made if there is none
    pub fn get_split_info(&self) -> Result<&CTSE_Split_Info, CException> {
        if let Some(split) = self.m_Split.get() {
            return Ok(split);
        }
        let Some(blob) = &self.m_Blob else {
            NCBI_THROW!(CObjMgrException, eOtherError, "only entries of a data loader can be split");
        };
        let split = Box::new(CTSE_Split_Info::new(self, blob.m_DataLoader.clone()));
        if let Some(root) = self.m_Root.get() {
            split.x_set_contents(root)?;
        }
        Ok(self.m_Split.get_or_init(|| split))
    }

    pub(super) fn x_load_chunk(&self, chunk_id: TChunkId) -> Result<(), CException> {
        self.x_get_split_info().map_or(Ok(()), |x| x.x_load_chunk(chunk_id))
    }

    pub(super) fn x_load_chunks(&self, chunk_ids: &[TChunkId]) -> Result<(), CException> {
        match self.x_get_split_info() {
            Some(split) if !chunk_ids.is_empty() => split.x_load_chunks(chunk_ids),
            _ => Ok(()),
        }
    }

    /// `x_GetRecords`: loads chunks with the sequence
    pub(super) fn x_get_records(&self, id: &CSeq_id_Handle, bioseq: bool) -> Result<(), CException> {
        self.x_get_split_info().map_or(Ok(()), |x| x.x_get_records(id, bioseq))
    }

    /// `GetBioseqsIds`, also of those that are not loaded
    pub(crate) fn get_bioseqs_ids(&self) -> Vec<CSeq_id_Handle> {
        let mut ids: Vec<CSeq_id_Handle> = self.x_root_bioseqs().flat_map(|seq| &seq.id).map(CSeq_id_Handle::get_handle).collect();
        if let Some(split) = self.x_get_split_info() {
            ids.extend(split.get_bioseqs_ids());
        }
        ids.sort();
        ids.dedup();
        ids
    }

    /// The sequences, without those in chunks
    fn x_root_bioseqs(&self) -> impl Iterator<Item = &CBioseq> {
        self.m_Root.get().into_iter().flat_map(|x| &x.m_Bioseqs).map(|x| unsafe { &**x })
    }

    /// Whether this object is part of the entry
    pub(super) fn x_has_object(&self, seq: &CBioseq) -> bool {
        self.x_get_split_info().is_some_and(|split| split.x_get_base(EBaseObject::Seq(seq)).is_some()) || self.x_root_bioseqs().any(|x| std::ptr::eq(x, seq))
    }

    /// The sets around a sequence of the entry
    pub(super) fn x_get_parents(&self, seq: &CBioseq) -> Vec<*const CBioseq_set> {
        if let Some(base) = self.x_get_split_info().and_then(|split| split.x_get_base(EBaseObject::Seq(seq))) {
            return base.m_Parents.clone();
        }
        self.x_get_bioseqs().into_iter().find(|x| std::ptr::eq(x.0, seq)).map_or(vec![], |x| x.1)
    }

    /// The sequences with the sets around them, without those in chunks
    pub(super) fn x_get_bioseqs(&self) -> Vec<(*const CBioseq, Vec<*const CBioseq_set>)> {
        let mut ret = vec![];
        if let Some(root) = self.m_Root.get() {
            s_for_each_object(root, &mut |object, parents, _| {
                if let EBaseObject::Seq(seq) = object {
                    ret.push((seq, parents.to_vec()));
                }
            });
        }
        ret
    }

    /// `FindBioseq`: loads the chunk with the sequence, if necessary
    pub(super) fn find_bioseq(&self, id: &CSeq_id_Handle) -> Result<Option<&CBioseq>, CException> {
        self.x_get_records(id, true)?;
        if let Some(split) = self.x_get_split_info() {
            return Ok(split.x_find_bioseq(id));
        }
        Ok(self.x_root_bioseqs().find(|seq| seq.id.iter().any(|x| CSeq_id_Handle::get_handle(x) == *id)))
    }

    /// What the pointers of this entry are into; those to sequences in chunks need the entry itself
    pub(super) fn get_owner(self: &Arc<Self>) -> Arc<dyn Any + Send + Sync> {
        match self.m_Root.get() {
            Some(root) if self.m_Split.get().is_none() => root.m_Owner.clone(),
            _ => self.clone(),
        }
    }

    /// The sequences must be those of the entry.
    pub(super) fn from_entry(entry: &Arc<CSeq_entry>, bioseqs: Vec<*const CBioseq>, set_info: CTSE_SetObjectInfo) -> Result<Arc<Self>, CException> {
        Self::new(ERoot::Entry(&**entry), entry.clone(), bioseqs, set_info)
    }

    pub(super) fn from_bioseq(bioseq: &Arc<CBioseq>) -> Result<Arc<Self>, CException> {
        Self::new(ERoot::Seq(&**bioseq), bioseq.clone(), vec![&**bioseq], Default::default())
    }

    pub fn has_annot(&self) -> bool {
        self.m_Root.get().is_some_and(|x| x.m_HasAnnot) || self.x_get_split_info().is_some_and(|x| x.has_annots())
    }

    pub fn get_load_index(&self) -> u64 {
        self.m_LoadIndex
    }

    /// `ContainsMatchingBioseq`: also if it isn't loaded
    pub(super) fn contains_matching_bioseq(&self, id: &CSeq_id) -> bool {
        self.x_find_matching_bioseq(id).is_some() || self.x_get_split_info().is_some_and(|split| !split.x_find_contained_ids(|x| s_is_weak_match(id, x.get_seq_id())).is_empty())
    }

    /// `FindMatchingBioseq`
    pub(crate) fn find_matching_bioseq(&self, id: &CSeq_id) -> Result<Option<&CBioseq>, CException> {
        let Some(split) = self.x_get_split_info() else { return Ok(self.x_find_matching_bioseq(id)) };
        let handle = CSeq_id_Handle::get_handle(id);
        if let Some(seq) = self.find_bioseq(&handle)? {
            return Ok(Some(seq));
        }
        let mut index = SIdIndex::default();
        let any = Arc::new(());
        split.x_get_loaded_ids().iter().chain(&split.x_find_contained_ids(|x| s_is_weak_match(id, x.get_seq_id()))).for_each(|x| index.add(x.get_seq_id(), &any));
        match index.get_best_match(id) {
            Some(hit) => self.find_bioseq(&CSeq_id_Handle::get_handle(hit)),
            None => Ok(None),
        }
    }

    /// The same, but nothing is loaded
    fn x_find_matching_bioseq(&self, id: &CSeq_id) -> Option<&CBioseq> {
        let seqs = || self.x_root_bioseqs();
        if let Some(seq) = seqs().find(|seq| seq.id.iter().any(|x| x.compare(id) == e_YES)) {
            return Some(seq);
        }
        let tid = id.get_textseq_id()?;
        let acc = tid.accession.as_ref()?;
        if tid.version.is_some() {
            return None;
        }
        seqs().find(|seq| seq.id.iter().filter_map(|x| x.get_textseq_id()?.accession.as_ref()).any(|x| x.eq_ignore_ascii_case(acc)))
    }

    /// `GetSegSetMaster`
    pub(super) fn get_seg_set_master(&self) -> Option<*const CBioseq> {
        let ERoot::Entry(root) = self.m_Root.get()?.m_Entry else { return None };
        let mut entry = unsafe { &*root };
        while let CSeq_entry::e_Set(seqset) = entry {
            let first = seqset.seq_set.first()?;
            if seqset.class == Some(CBioseq_set::eClass_segset) {
                return if let CSeq_entry::e_Seq(seq) = first { Some(seq) } else { None };
            }
            entry = first;
        }
        None
    }

    pub(super) fn get_master_seq_segments(self: &Arc<Self>) -> Option<Arc<CMasterSeqSegments>> {
        let master_seq = CBioseq_Info::new(self.get_seg_set_master()?, vec![], self.clone(), Vec::<Arc<CChunk>>::new());
        match CMasterSeqSegments::new(&master_seq) {
            Ok(segments) => Some(Arc::new(segments)),
            Err(exc) => {
                err_post(eDiag_Error, &STR!("Segment set cannot be initialized: ", exc.report_all()));
                None
            }
        }
    }

    fn x_read_annot_index(&self) -> RwLockReadGuard<'_, SAnnotIndex> {
        self.m_AnnotIndex.read().unwrap_or_else(|e| e.into_inner())
    }

    /// `x_DirtyAnnotIndex`
    fn x_dirty_annot_index(&self, index: &SAnnotIndex) -> bool {
        (!index.m_Root && self.m_Root.get().is_some())
            || self.x_get_split_info().is_some_and(|split| split.x_get_annot_count() != index.m_ChunkAnnots || split.x_get_chunk_count() != index.m_Chunks.len())
    }

    /// `UpdateAnnotIndex`. The index is locked until the result is dropped; nothing can be loaded before that.
    pub fn get_annot_index(self: &Arc<Self>) -> Result<RwLockReadGuard<'_, SAnnotIndex>, CException> {
        loop {
            let index = self.x_read_annot_index();
            if let Some(e) = &index.m_Error {
                return Err(e.clone());
            }
            if !self.x_dirty_annot_index(&index) {
                return Ok(index);
            }
            drop(index);
            // this may need the sequence map of the master
            let master = if self.has_annot() { self.get_master_seq_segments() } else { None };
            let mut index = self.m_AnnotIndex.write().unwrap_or_else(|e| e.into_inner());
            if index.m_Error.is_none() && self.x_dirty_annot_index(&index) {
                if let Err(e) = self.x_update_annot_index(&mut index, &master) {
                    index.m_Error = Some(e);
                }
            }
        }
    }

    fn x_update_annot_index(self: &Arc<Self>, ret: &mut SAnnotIndex, master: &Option<Arc<CMasterSeqSegments>>) -> Result<(), CException> {
        if let Some(split) = self.x_get_split_info() {
            for chunk in split.get_chunks() {
                if ret.m_Chunks.insert(chunk.get_chunk_id()) {
                    ret.x_map_chunk(&chunk, &self.x_get_description())?;
                }
            }
        }
        if !ret.m_Root
            && let Some(root) = self.m_Root.get()
        {
            ret.m_Root = true;
            s_for_each_annot(root.m_Entry, &mut |annot, m_XrefTSE| {
                self.x_index_annot(ret, annot, root.m_Tables.get(&(annot as *const _)), m_XrefTSE, master)?;
                root.m_SetObjectInfo.get(&SAnnotPtr(annot)).map_or(Ok(()), |snp_info| ret.x_map_snp_table(snp_info))
            })?;
        }
        if let Some(split) = self.x_get_split_info() {
            for (annot, table, xref_tse) in split.x_get_chunk_annots(ret.m_ChunkAnnots) {
                ret.m_ChunkAnnots += 1;
                self.x_index_annot(ret, unsafe { &*annot }, table.as_ref(), xref_tse, master)?;
            }
        }
        Ok(())
    }

    /// `GetDescription()`: the original has the address of an entry that was added to a scope
    fn x_get_description(&self) -> string {
        self.get_blob_id().map_or_else(|| STR!(self.m_LoadIndex.to_string()), |x| x.to_string())
    }

    fn x_index_annot(&self, ret: &mut SAnnotIndex, annot: &CSeq_annot, table: Option<&Arc<CSeqTableInfo>>, m_XrefTSE: usize, master: &Option<Arc<CMasterSeqSegments>>) -> Result<(), CException> {
        ret.m_Annots.push(CSeq_annot_Info { m_Object: annot, m_Name: CSeq_annot_Info::x_get_name(annot, self)?, m_XrefTSE });
        match &annot.data {
            CSeq_annot_C_Data::e_Ftable(ftable) => ret.x_init_feat_keys(ftable, master, &self.x_get_description())?,
            CSeq_annot_C_Data::e_Seq_table(_) => {
                if let Some(table) = table {
                    ret.x_init_feat_table_keys(table, master, &self.x_get_description())?;
                }
            }
            CSeq_annot_C_Data::e_Locs(locs) => {
                // Only one referenced location per annot is allowed
                if let [loc] = &locs[..] {
                    ret.x_init_locs_keys(annot, loc, master, &self.x_get_description())?;
                }
            }
            _ => {}
        }
        Ok(())
    }

    /// `x_HasIdObjects`, for a sequence with this id; the ids of the features that match it, in order.
    /// The original looks for exactly this id, too, if none of the ids of the features can match others.
    pub(super) fn get_annot_ids(self: &Arc<Self>, id: &CSeq_id) -> Result<Vec<CSeq_id_Handle>, CException> {
        if !self.has_annot() {
            return Ok(vec![]);
        }
        let index = self.get_annot_index()?;
        let mut ret: Vec<CSeq_id_Handle> = index.m_NamedAnnotObjs.values().flat_map(|x| x.keys()).filter(|x| s_is_reverse_match(id, x.get_seq_id())).cloned().collect();
        ret.sort();
        ret.dedup();
        Ok(ret)
    }

    /// Both have the same `GetXrefTSE()`, or the one of the source annotation is the whole entry
    fn x_same_xref_tse(index: &SAnnotIndex, src_annot: Option<usize>, info: usize) -> bool {
        let xref_tse = src_annot.map_or(0, |annot| index.m_Annots[annot].m_XrefTSE);
        xref_tse == 0 || xref_tse == index.m_Annots[index.get_info(info).m_Annot].m_XrefTSE
    }

    /// `x_AddFeaturesById`
    fn x_add_features_by_id<'a>(self: &'a Arc<Self>, objects: &mut Vec<&'a CAnnotObject_Info>, subtype: CSeqFeatData_ESubtype, id: &TFeatId, id_type: EFeatIdType, src_annot: Option<usize>) -> Result<(), CException> {
        let mut index = self.get_annot_index()?;
        let Some(chunks) = index.m_FeatIdIndex.get(&subtype).map(|x| x.m_Chunks.clone()) else { return Ok(()) };
        if !chunks.is_empty() {
            drop(index);
            self.x_load_chunks(&chunks)?;
            index = self.get_annot_index()?;
        }
        let mut i = 0;
        // features that are loaded meanwhile are added at the end
        while let Some(&(type_, info)) = index.m_FeatIdIndex.get(&subtype).and_then(|x| x.m_Index.get(id)?.get(i)) {
            i += 1;
            if type_ != id_type {
                continue;
            }
            match info {
                SFeatIdInfo::Chunk(chunk) => {
                    drop(index);
                    self.x_load_chunk(chunk)?;
                    index = self.get_annot_index()?;
                }
                SFeatIdInfo::Info(info) if Self::x_same_xref_tse(&index, src_annot, info) => objects.push(index.get_info(info)),
                SFeatIdInfo::Info(_) => {}
            }
        }
        Ok(())
    }

    /// `x_GetFeaturesById`. The original starts at `multimap::find(id)`, which need not be the first feature with the id. With
    /// the library of GNU it is, and so it is here; with a recent one of LLVM, the original misses some of them.
    ///
    /// Features of a range of types, see `CAnnotType_Index`; all of them for the range of `e_not_set`
    pub fn x_get_features_by_id(self: &Arc<Self>, type_: CSeqFeatData_E_Choice, subtype: CSeqFeatData_ESubtype, id: &CObject_id, id_type: EFeatIdType, src_annot: Option<usize>) -> Result<Vec<&CAnnotObject_Info>, CException> {
        let id = s_feat_id(id);
        let mut objects = vec![];
        let subtypes: Vec<CSeqFeatData_ESubtype> = if subtype == CSeqFeatData::eSubtype_any && type_ == CSeqFeatData_E_Choice::e_not_set {
            // x_AddAllFeaturesById
            self.get_annot_index()?.m_FeatIdIndex.keys().copied().collect()
        } else if subtype != CSeqFeatData::eSubtype_any {
            vec![subtype]
        } else {
            CAnnotType_Index::get_feat_type_range(type_).map(CAnnotType_Index::get_subtype_for_index).collect()
        };
        for subtype in subtypes {
            self.x_add_features_by_id(&mut objects, subtype, &id, id_type, src_annot)?;
        }
        Ok(objects)
    }

    /// `x_GetFeaturesByLocus`: only of those that are loaded
    pub fn x_get_features_by_locus(self: &Arc<Self>, locus: &[u8], tag: bool, src_annot: Option<usize>) -> Result<Vec<&CAnnotObject_Info>, CException> {
        let index = self.get_annot_index()?;
        let found = index.m_LocusIndex.get(&(locus.to_vec(), tag));
        Ok(found.into_iter().flatten().filter(|info| Self::x_same_xref_tse(&index, src_annot, **info)).map(|info| index.get_info(*info)).collect())
    }
}

impl SAnnotIndex {
    /// The feature with this number. It lives as long as the entry, which the caller must keep.
    pub(super) fn get_info<'a>(&self, info: usize) -> &'a CAnnotObject_Info {
        unsafe { &*self.m_Infos[info] }
    }

    fn x_add_infos(&mut self, infos: Vec<CAnnotObject_Info>) {
        let infos = infos.into_boxed_slice();
        self.m_Infos.extend(infos.iter().map(|x| x as *const CAnnotObject_Info));
        self.m_InfoStore.push(infos);
    }

    /// `CTSE_Chunk_Info::x_InitObjectIndexList`, `x_UpdateAnnotIndexContents`
    fn x_map_chunk(&mut self, chunk: &Arc<CTSE_Chunk_Info>, blob_id: &string) -> Result<(), CException> {
        for (name, types) in &chunk.m_AnnotContents {
            let mut infos = vec![];
            for (type_, locations) in types {
                let number = self.m_Infos.len() + infos.len();
                let info = CAnnotObject_Info::x_new(number, usize::MAX, usize::MAX, (CSeqFeatData_E_Choice::e_not_set, CSeqFeatData::eSubtype_any));
                infos.push(CAnnotObject_Info { m_Chunk: Some(chunk.clone()), ..info });
                // GetTypeIndex(info)
                let type_index: Vec<usize> = match *type_ {
                    SAnnotTypeSelector::FeatType(type_) => CAnnotType_Index::get_feat_type_range(s_get_feat_type(type_)).collect(),
                    SAnnotTypeSelector::FeatSubtype(subtype) => s_get_type_index(subtype as CSeqFeatData_ESubtype).into_iter().flatten().collect(),
                    SAnnotTypeSelector::Seq_table | SAnnotTypeSelector::Other => vec![],
                };
                for (handle, range) in locations {
                    let mut range = *range;
                    if range.empty() {
                        let name = if let Some(name) = name { STR!(" ", name) } else { vec![] };
                        err_post_x(1204, 11, eDiag_Error, &STR!("Empty region in split-info on ", handle.get_seq_id().as_fasta_string(), name, " ", blob_id));
                        range = TSeqRange::get_whole();
                    }
                    let id_objs = self.m_NamedAnnotObjs.entry(name.clone()).or_default().entry(handle.clone()).or_default();
                    for &idx in &type_index {
                        id_objs.x_get_range_map(idx).insert(range, SAnnotObject_Index::new(number))?;
                    }
                }
            }
            self.x_add_infos(infos);
        }
        let id = chunk.get_chunk_id();
        if chunk.m_ExplicitFeatIds {
            for (ids_map, id_type) in [(&chunk.m_FeatIds, eFeatId_id), (&chunk.m_XrefIds, eFeatId_xref)] {
                for (type_, ids) in ids_map {
                    for subtype in CTSE_Chunk_Info::x_get_subtypes(*type_) {
                        let index = &mut self.m_FeatIdIndex.entry(subtype as CSeqFeatData_ESubtype).or_default().m_Index;
                        ids.iter().for_each(|x| index.entry(x.clone()).or_default().push((id_type, SFeatIdInfo::Chunk(id))));
                    }
                }
            }
        } else {
            for type_ in chunk.m_AnnotContents.values().flat_map(|x| x.keys()) {
                for subtype in CTSE_Chunk_Info::x_get_subtypes(*type_) {
                    self.m_FeatIdIndex.entry(subtype as CSeqFeatData_ESubtype).or_default().m_Chunks.push(id);
                }
            }
        }
        Ok(())
    }

    fn x_init_feat_keys(&mut self, ftable: &[CSeq_feat], master: &Option<Arc<CMasterSeqSegments>>, tse: &string) -> Result<(), CException> {
        let m_Annot = self.m_Annots.len() - 1;
        let name = self.m_Annots[m_Annot].m_Name.clone();
        let description = self.x_get_description(tse);
        let first = self.m_Infos.len();
        let mut infos = Vec::with_capacity(ftable.len());
        let mut objs = self.m_NamedAnnotObjs.remove(&name).unwrap_or_default();
        for (m_AnnotIndex, feat) in ftable.iter().enumerate() {
            let number = first + m_AnnotIndex;
            let info = CAnnotObject_Info { m_Feat: feat, ..CAnnotObject_Info::x_new(number, m_Annot, m_AnnotIndex, (feat.data.which(), feat.data.get_subtype())) };
            let type_index = s_get_type_index(info.m_FeatSubtype);
            let mut index = SAnnotObject_Index::new(number);
            for (m_AnnotLocationIndex, hrmap) in s_get_maps(feat, master).iter().enumerate() {
                index.m_AnnotLocationIndex = m_AnnotLocationIndex;
                let mut empty_region = || {
                    err_post_x(1204, 1, eDiag_Error, &STR!("Empty region in ", description, " ", s_asn_text(feat)?));
                    Ok(())
                };
                s_map_ranges(&mut objs, hrmap, &mut index, feat.partial == Some(true), &type_index, &mut empty_region, &|| s_failed_to_parse(&s_asn_text(feat)?, &description))?;
            }
            self.x_map_feat_ids(feat, info.m_FeatSubtype, number);
            infos.push(info);
        }
        self.x_add_infos(infos);
        self.m_NamedAnnotObjs.insert(name, objs);
        Ok(())
    }

    /// `x_MapSNP_Table`, for the last annotation. Variations come after its features.
    fn x_map_snp_table(&mut self, snp_info: &Arc<CSeq_annot_SNP_Info>) -> Result<(), CException> {
        let m_Annot = self.m_Annots.len() - 1;
        let name = self.m_Annots[m_Annot].m_Name.clone();
        let first = self.m_Infos.len();
        let objs = self.m_NamedAnnotObjs.entry(name).or_default();
        objs.entry(CSeq_id_Handle::get_handle(snp_info.get_seq_id()?)).or_default().m_SNPSet.push((first, snp_info.clone()));
        let type_ = (CSeqFeatData_E_Choice::e_Imp, CSeqFeatData::eSubtype_variation);
        let make_info = |m_Row| CAnnotObject_Info { m_SNP: Some(Box::new(SSNPRow::new(snp_info.clone(), m_Row))), ..CAnnotObject_Info::x_new(first + m_Row, m_Annot, m_Row, type_) };
        self.x_add_infos((0..snp_info.get_snps().len()).map(make_info).collect());
        Ok(())
    }

    /// `CSeq_annot_Info::GetDescription()` of the last annotation
    fn x_get_description(&self, tse: &string) -> string {
        let name = self.m_Annots.last().and_then(|x| x.m_Name.as_ref()).filter(|x| !x.is_empty());
        name.map_or_else(|| tse.clone(), |name| STR!(name, "|", tse))
    }

    /// A region with annotations that are elsewhere
    fn x_init_locs_keys(&mut self, annot: &CSeq_annot, loc: &CSeq_loc, master: &Option<Arc<CMasterSeqSegments>>, tse: &string) -> Result<(), CException> {
        let m_Annot = self.m_Annots.len() - 1;
        let number = self.m_Infos.len();
        let info = CAnnotObject_Info::x_new(number, m_Annot, 0, (CSeqFeatData_E_Choice::e_not_set, CSeqFeatData::eSubtype_any));
        self.x_add_infos(vec![CAnnotObject_Info { m_Locs: loc, ..info }]);
        // Index by location in region descriptor, not by referenced one
        let Some(region) = annot.desc.iter().flat_map(|x| &x.0).find_map(|x| if let CAnnotdesc::e_Region(region) = x { Some(region) } else { None }) else { return Ok(()) };
        let description = self.x_get_description(tse);
        let objs = self.m_NamedAnnotObjs.entry(self.m_Annots[m_Annot].m_Name.clone()).or_default();
        let mut empty_region = || {
            err_post_x(1204, 4, eDiag_Error, &STR!("Empty region in ", description, " ", s_asn_text(loc)?));
            Ok(())
        };
        s_map_ranges(objs, &s_get_map(region, eNoTransSplicing, master), &mut SAnnotObject_Index::new(number), false, &s_get_locs_types(annot), &mut empty_region, &|| {
            s_failed_to_parse(b"unknown object", &description)
        })
    }

    fn x_init_feat_table_keys(&mut self, table: &Arc<CSeqTableInfo>, master: &Option<Arc<CMasterSeqSegments>>, tse: &string) -> Result<(), CException> {
        let m_Annot = self.m_Annots.len() - 1;
        let name = self.m_Annots[m_Annot].m_Name.clone();
        let description = self.x_get_description(tse);
        let failed = || s_failed_to_parse(b"unknown object", &description);
        let first = self.m_Infos.len();
        let mut objs = self.m_NamedAnnotObjs.remove(&name).unwrap_or_default();

        if !table.is_feat_table() {
            // index whole Seq-table; nothing searches for it
            if let Some(loc) = table.get_table_location() {
                let mut empty_region = || {
                    err_post_x(1204, 7, eDiag_Error, &STR!("Empty region in ", description, " Seq-table location ", s_asn_text(loc)?));
                    Ok(())
                };
                s_map_ranges(&mut objs, &s_get_map(loc, eNoTransSplicing, master), &mut SAnnotObject_Index::new(first), false, &[], &mut empty_region, &failed)?;
            }
            self.m_NamedAnnotObjs.insert(name, objs);
            return Ok(());
        }

        let type_ = table.get_type();
        let type_index = if type_.1 != CSeqFeatData::eSubtype_any { s_get_type_index(type_.1) } else { vec![CAnnotType_Index::get_feat_type_range(type_.0)] };
        let make_info = |number: usize, m_Row: usize| {
            let row = STableRow { m_Table: table.clone(), m_Row, m_Sorted: table.is_sorted(), m_Feat: OnceLock::new() };
            CAnnotObject_Info { m_Table: Some(Box::new(row)), ..CAnnotObject_Info::x_new(number, m_Annot, m_Row, type_) }
        };
        let mut infos = vec![];
        if table.is_sorted() {
            // sorted table of small elements, index it as a single entry, then use sorted position for lookup
            infos.push(make_info(first, kWholeAnnotIndex));
            if let Some(loc @ CSeq_loc::e_Int(int)) = table.get_table_location() {
                let index = SAnnotObject_Index { m_Flags: SAnnotObject_Index::fStrand_both, ..SAnnotObject_Index::new(first) };
                s_map(&mut objs, Some(&CSeq_id_Handle::get_handle(&int.id)), loc.get_total_range()?, &index, &type_index, &failed)?;
            }
            infos.extend((0..table.get_num_rows()).map(|row| make_info(first + 1 + row, row)));
        } else {
            infos.extend((0..table.get_num_rows()).map(|row| make_info(first + row, row)));
            // Its members stay for the next row if they aren't set
            let mut index = SAnnotObject_Index::new(first);
            for row in 0..table.get_num_rows() {
                if table.row_is_disabled(row)? {
                    continue;
                }
                index.m_AnnotObject_Info = first + row;
                let partial = table.is_partial(row)?;
                // index by location, then by product
                for (m_AnnotLocationIndex, loc) in [table.get_location(), table.get_product()].into_iter().enumerate() {
                    index.m_AnnotLocationIndex = m_AnnotLocationIndex;
                    if !loc.is_set() {
                        continue;
                    }
                    if loc.is_real_loc() {
                        // full Seq-loc object
                        let mut empty_region = || {
                            err_post_x(1204, 8, eDiag_Error, &STR!("Empty region in ", description, " Seq-table row ", row.to_string()));
                            Ok(())
                        };
                        s_map_ranges(&mut objs, &s_get_map(loc.get_loc(row)?, eNoTransSplicing, master), &mut index, partial, &type_index, &mut empty_region, &failed)?;
                    } else {
                        // simplified Seq-loc object
                        let (handle, range) = loc.set_table_key_and_index(row, &mut index)?;
                        index.set_partial(partial);
                        s_map(&mut objs, handle.as_ref(), range, &index, &type_index, &failed)?;
                    }
                }
            }
        }
        self.x_add_infos(infos);
        self.m_NamedAnnotObjs.insert(name, objs);
        Ok(())
    }

    fn x_map_feat_ids(&mut self, feat: &CSeq_feat, subtype: CSeqFeatData_ESubtype, number: usize) {
        let mut map = |id: &CFeat_id, id_type| {
            if let CFeat_id::e_Local(id) = id {
                self.m_FeatIdIndex.entry(subtype).or_default().m_Index.entry(s_feat_id(id)).or_default().push((id_type, SFeatIdInfo::Info(number)));
            }
        };
        feat.id.iter().chain(feat.ids.iter().flatten()).for_each(|id| map(id, eFeatId_id));
        feat.xref.iter().flatten().filter_map(|xref| xref.id.as_ref()).for_each(|id| map(id, eFeatId_xref));
        // x_MapFeatByGene
        if let CSeqFeatData::e_Gene(gene) = &feat.data {
            if let Some(locus) = gene.locus.as_ref().or(gene.desc.as_ref()) {
                self.m_LocusIndex.entry((locus.clone(), false)).or_default().push(number);
            }
            if let Some(tag) = &gene.locus_tag {
                self.m_LocusIndex.entry((tag.clone(), true)).or_default().push(number);
            }
        }
    }

    /// The next name after `last`
    pub(super) fn get_next_name(&self, last: Option<&CAnnotName>) -> Option<&CAnnotName> {
        let from = last.map_or(Bound::Unbounded, Bound::Excluded);
        self.m_NamedAnnotObjs.range::<CAnnotName, _>((from, Bound::Unbounded)).next().map(|x| x.0)
    }

    /// `x_GetIdObjects(name, id)`
    pub(super) fn get_id_objects_of_name(&self, name: &CAnnotName, id: &CSeq_id_Handle) -> Option<&SIdAnnotObjs> {
        self.m_NamedAnnotObjs.get(name)?.get(id)
    }

    /// `x_GetIdObjects` for all names, in order
    pub fn get_id_objects(&self, id: &CSeq_id_Handle) -> impl Iterator<Item = &SIdAnnotObjs> {
        self.m_NamedAnnotObjs.values().filter_map(move |objs| objs.get(id))
    }

    /// `x_GetUnnamedIdObjects`
    pub fn get_unnamed_id_objects(&self, id: &CSeq_id_Handle) -> Option<&SIdAnnotObjs> {
        self.m_NamedAnnotObjs.get(&None)?.get(id)
    }
}

type TIdAnnotObjs = BTreeMap<CSeq_id_Handle, SIdAnnotObjs>;

fn s_failed_to_parse(object: &[u8], description: &string) -> Result<(), CException> {
    err_post_x(1204, 6, eDiag_Error, &STR!("Failed to parse location of ", object, " in ", description));
    Ok(())
}

/// `CSeq_annot_Info::x_Map`; without an id nothing finds the object
fn s_map(objs: &mut TIdAnnotObjs, id: Option<&CSeq_id_Handle>, range: TSeqRange, index: &SAnnotObject_Index, type_index: &[Range<usize>], failed: &dyn Fn() -> Result<(), CException>) -> Result<(), CException> {
    if range.empty() {
        return failed();
    }
    let Some(id) = id else { return Ok(()) };
    let id_objs = objs.entry(id.clone()).or_default();
    type_index.iter().flat_map(|x| x.clone()).try_for_each(|idx| id_objs.x_get_range_map(idx).insert(range, index.clone()))
}

/// Maps all sequences and ranges of a location
fn s_map_ranges(
    objs: &mut TIdAnnotObjs, hrmap: &CHandleRangeMap, index: &mut SAnnotObject_Index, partial: bool, type_index: &[Range<usize>], empty_region: &mut dyn FnMut() -> Result<(), CException>,
    failed: &dyn Fn() -> Result<(), CException>,
) -> Result<(), CException> {
    let multi_id = hrmap.get_map().len() > 1;
    for (id, hr) in hrmap.iter() {
        let mut range = hr.get_overlapping_range(eStrandAny);
        if range.empty() {
            empty_region()?;
            continue;
        }
        index.m_Flags = hr.get_strands_flag();
        if multi_id {
            index.m_Flags |= SAnnotObject_Index::fMultiId;
        }
        index.set_partial(partial);
        index.m_HandleRange = None;
        if hr.has_gaps() {
            index.m_HandleRange = Some(Arc::new(hr.clone()));
            if hr.is_circular() {
                s_map(objs, Some(id), hr.get_circular_range_start(true), index, type_index, failed)?;
                range = hr.get_circular_range_end(true);
            }
        }
        s_map(objs, Some(id), range, index, type_index, failed)?;
    }
    Ok(())
}

/// `GetLocsTypes`: what kinds of features are there, by descriptors
fn s_get_locs_types(annot: &CSeq_annot) -> Vec<Range<usize>> {
    let mut idx_set = vec![];
    for desc in annot.desc.iter().flat_map(|x| &x.0) {
        // alignments and graphs are not searched here
        let CAnnotdesc::e_User(obj) = desc else { continue };
        if !matches!(&obj.type_, CObject_id::e_Str(str) if str == b"Seq-annot.data.ftable") {
            continue;
        }
        if obj.data.is_empty() {
            // Feature type/subtype not set
            idx_set.push(CAnnotType_Index::get_feat_type_range(CSeqFeatData_E_Choice::e_not_set));
            continue;
        }
        // Parse feature types and subtypes
        for field in &obj.data {
            let CObject_id::e_Id(ftype) = field.label else { continue };
            let mut add = |subtype: i32| {
                idx_set.push(if subtype != CSeqFeatData::eSubtype_any as i32 {
                    let idx = CAnnotType_Index::get_subtype_index(subtype as CSeqFeatData_ESubtype);
                    idx..idx + 1
                } else {
                    CAnnotType_Index::get_feat_type_range(s_get_feat_type(ftype as i32))
                });
            };
            match &field.data {
                CUser_field_C_Data::e_Int(x) => add(*x),
                CUser_field_C_Data::e_Ints(x) => x.iter().for_each(|x| add(*x)),
                _ => {}
            }
        }
    }
    idx_set
}

/// `GetTypeIndex` of a feature
fn s_get_type_index(subtype: CSeqFeatData_ESubtype) -> Vec<Range<usize>> {
    vec![match CAnnotType_Index::get_subtype_index(subtype) {
        0 => CAnnotType_Index::get_feat_type_range(CSeqFeatData_E_Choice::e_not_set),
        index => index..index + 1,
    }]
}

pub(super) fn collect_bioseqs(entry: &CSeq_entry, f: &mut dyn FnMut(&CBioseq)) {
    match entry {
        CSeq_entry::e_Seq(seq) => f(seq),
        CSeq_entry::e_Set(set) => set.seq_set.iter().for_each(|x| collect_bioseqs(x, f)),
        CSeq_entry::e_not_set => {}
    }
}

/// `x_SetBioseqIds` of all sequences of an entry: no duplicate bioseqs in the same TSE
fn s_check_ids(tse: &[*const CBioseq]) -> Result<(), CException> {
    let mut m_Bioseqs = BTreeMap::new();
    for &seq in tse {
        let info = unsafe { &*seq };
        for id in &info.id {
            if let Some(other) = m_Bioseqs.insert(CSeq_id_Handle::get_handle(id), info) {
                NCBI_THROW!(CObjMgrException, eAddDataError, s_duplicate_id_message(id, other, info));
            }
        }
    }
    Ok(())
}
