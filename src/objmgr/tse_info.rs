//! objmgr/tse_info, seq_annot_info, annot_object, annot_object_index: a top level entry in a scope, with an index of its features.
//!
//! The index is made when features are first searched. Annotations and features are known by their numbers, which are in the
//! order of registration in the original (`CBioObjectId`). Left out: annotations other than features (alignments and graphs
//! are skipped, as nothing here searches for them), parts of entries that are loaded later, names of whole entries, editing,
//! `GetBlobId`. Features in tables (Seq-table) and references to annotations of a region (`locs`) are not supported: a search
//! in an entry that has them is an error.
use super::annot_type_index::CAnnotType_Index;
use super::bioseq_info::CBioseq_Info;
use super::handle_range::*;
use super::handle_range_map::*;
use super::objmgr_exception::CObjMgrException;
use super::seq_map::CChunk;
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::seq_id::e_YES;
use crate::objects::*;
use crate::serial::objistrasnb::eFNP_Default;
use crate::serial::objostrasn::CObjectOStreamAsn;
use crate::util::range::TSeqRange;
use crate::util::rangemap::CRangeMultimap;
use crate::{NCBI_THROW, STR};
use std::any::Any;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::{Arc, OnceLock};

/// `CAnnotName`: `None` is for unnamed annotations, which are first
pub type CAnnotName = Option<string>;

/// What a top level entry is made of
#[derive(Clone, Copy)]
enum ERoot {
    Entry(*const CSeq_entry),
    Seq(*const CBioseq),
}

pub struct CSeq_annot_Info {
    m_Object: *const CSeq_annot,
    m_Name: CAnnotName,
    /// `GetXrefTSE()`: number of the entry in which ids of features are unique
    m_XrefTSE: usize,
}

impl CSeq_annot_Info {
    /// `x_UpdateName`
    fn x_get_name(annot: &CSeq_annot) -> Result<CAnnotName, CException> {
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
        Ok(name.map(|name| if zoom_level >= 0 { STR!(name, "@@", zoom_level.to_string()) } else { name }))
    }
}

/// `CAnnotObject_Info`: a feature of an annotation
pub struct CAnnotObject_Info {
    /// Number of the annotation in the entry
    pub m_Annot: usize,
    /// Number of the feature in the annotation
    pub m_AnnotIndex: usize,
    m_Feat: *const CSeq_feat,
    m_FeatType: CSeqFeatData_E_Choice,
    m_FeatSubtype: CSeqFeatData_ESubtype,
}

impl CAnnotObject_Info {
    pub fn get_feat(&self) -> &CSeq_feat {
        unsafe { &*self.m_Feat }
    }

    pub fn get_feat_type(&self) -> CSeqFeatData_E_Choice {
        self.m_FeatType
    }

    pub fn get_feat_subtype(&self) -> CSeqFeatData_ESubtype {
        self.m_FeatSubtype
    }

    /// `x_ProcessFeat`: the sequences and ranges of the location, and of the product
    fn get_maps(&self, master: &Option<Arc<CMasterSeqSegments>>) -> Vec<CHandleRangeMap> {
        let feat = self.get_feat();
        let mode = match &feat.except_text {
            Some(text) if text.windows(14).any(|x| x == b"trans-splicing") => eTransSplicing,
            Some(text) if text.windows(12).any(|x| x == b"circular RNA") => eCircularRNA,
            _ => eNoTransSplicing,
        };
        let map = |loc: &CSeq_loc| {
            let mut hrmap = CHandleRangeMap::default();
            hrmap.set_master_seq(master.clone());
            hrmap.add_location(loc, mode);
            hrmap
        };
        std::iter::once(&feat.location).chain(&feat.product).map(map).collect()
    }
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

    pub fn get_multi_id_flag(&self) -> bool {
        self.m_Flags & Self::fMultiId != 0
    }
}

/// `SIdAnnotObjs`: features on one sequence, by type
#[derive(Default)]
pub struct SIdAnnotObjs {
    m_AnnotSet: Vec<Option<CRangeMultimap<SAnnotObject_Index>>>,
}

impl SIdAnnotObjs {
    fn x_get_range_map(&mut self, index: usize) -> &mut CRangeMultimap<SAnnotObject_Index> {
        if index >= self.m_AnnotSet.len() {
            self.m_AnnotSet.resize_with(index + 1, || None);
        }
        self.m_AnnotSet[index].get_or_insert_default()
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
enum TFeatId {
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
    pub m_Infos: Vec<CAnnotObject_Info>,
    m_NamedAnnotObjs: BTreeMap<CAnnotName, BTreeMap<CSeq_id_Handle, SIdAnnotObjs>>,
    m_FeatIdIndex: BTreeMap<CSeqFeatData_ESubtype, BTreeMap<TFeatId, Vec<(EFeatIdType, usize)>>>,
    /// by name, and if it is a locus tag
    m_LocusIndex: BTreeMap<(string, bool), Vec<usize>>,
}

pub struct CTSE_Info {
    m_Root: ERoot,
    pub(super) m_Owner: Arc<dyn Any + Send + Sync>,
    pub(super) m_Bioseqs: Vec<*const CBioseq>,
    m_HasAnnot: bool,
    /// `m_LoadIndex`: entries are ordered by it
    m_LoadIndex: u64,
    m_AnnotIndex: OnceLock<Result<SAnnotIndex, CException>>,
}

// The pointers are into m_Owner, which nobody changes.
unsafe impl Send for CTSE_Info {}
unsafe impl Sync for CTSE_Info {}

/// An entry on the way down from the top
#[derive(Clone, Copy)]
struct SEntry {
    m_Number: usize,
    m_Class: Option<CBioseq_set_EClass>,
}

/// `CSeq_entry_Info::GetXrefTSE()` of the last entry
fn s_get_xref_tse(path: &[SEntry], is_set: bool) -> usize {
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

fn s_asn_text(feat: &CSeq_feat) -> Result<string, CException> {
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
    fn new(m_Root: ERoot, m_Owner: Arc<dyn Any + Send + Sync>, m_Bioseqs: Vec<*const CBioseq>) -> Arc<Self> {
        static s_LoadIndex: AtomicU64 = AtomicU64::new(0);
        let mut m_HasAnnot = false;
        let _ = s_for_each_annot(m_Root, &mut |_, _| {
            m_HasAnnot = true;
            Ok(())
        });
        Arc::new(CTSE_Info { m_Root, m_Owner, m_Bioseqs, m_HasAnnot, m_LoadIndex: s_LoadIndex.fetch_add(1, Relaxed), m_AnnotIndex: OnceLock::new() })
    }

    /// The sequences must be those of the entry.
    pub(super) fn from_entry(entry: &Arc<CSeq_entry>, bioseqs: Vec<*const CBioseq>) -> Arc<Self> {
        Self::new(ERoot::Entry(&**entry), entry.clone(), bioseqs)
    }

    pub(super) fn from_bioseq(bioseq: &Arc<CBioseq>) -> Arc<Self> {
        Self::new(ERoot::Seq(&**bioseq), bioseq.clone(), vec![&**bioseq])
    }

    pub fn has_annot(&self) -> bool {
        self.m_HasAnnot
    }

    pub fn get_load_index(&self) -> u64 {
        self.m_LoadIndex
    }

    /// `FindMatchingBioseq`
    pub(super) fn find_matching_bioseq(&self, id: &CSeq_id) -> Option<&CBioseq> {
        let seqs = || self.m_Bioseqs.iter().map(|x| unsafe { &**x });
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
        let ERoot::Entry(root) = self.m_Root else { return None };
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

    /// `UpdateAnnotIndex`
    pub fn get_annot_index(self: &Arc<Self>) -> Result<&SAnnotIndex, CException> {
        self.m_AnnotIndex.get_or_init(|| self.x_make_annot_index()).as_ref().map_err(|e| e.clone())
    }

    fn x_make_annot_index(self: &Arc<Self>) -> Result<SAnnotIndex, CException> {
        let mut ret = SAnnotIndex::default();
        if !self.m_HasAnnot {
            return Ok(ret);
        }
        let master = self.get_master_seq_segments();
        s_for_each_annot(self.m_Root, &mut |annot, m_XrefTSE| {
            ret.m_Annots.push(CSeq_annot_Info { m_Object: annot, m_Name: CSeq_annot_Info::x_get_name(annot)?, m_XrefTSE });
            match &annot.data {
                CSeq_annot_C_Data::e_Ftable(ftable) => ret.x_init_feat_keys(ftable, &master, self.m_LoadIndex)?,
                CSeq_annot_C_Data::e_Seq_table(_) => {
                    NCBI_THROW!(CObjMgrException, eNotImplemented, "Features in a Seq-table annotation are not supported in this version")
                }
                CSeq_annot_C_Data::e_Locs(_) if annot.desc.iter().flat_map(|x| &x.0).any(|x| matches!(x, CAnnotdesc::e_Region(_))) => {
                    NCBI_THROW!(CObjMgrException, eNotImplemented, "Seq-annot.locs is not supported in this version")
                }
                _ => {}
            }
            Ok(())
        })?;
        Ok(ret)
    }

    /// `x_HasIdObjects`, for a sequence with this id; the ids of the features that match it, in order.
    /// The original looks for exactly this id, too, if none of the ids of the features can match others.
    pub(super) fn get_annot_ids(self: &Arc<Self>, id: &CSeq_id) -> Result<Vec<CSeq_id_Handle>, CException> {
        if !self.m_HasAnnot {
            return Ok(vec![]);
        }
        let index = self.get_annot_index()?;
        let mut ret: Vec<CSeq_id_Handle> = index.m_NamedAnnotObjs.values().flat_map(|x| x.keys()).filter(|x| s_is_reverse_match(id, x.get_seq_id())).cloned().collect();
        ret.sort();
        ret.dedup();
        Ok(ret)
    }
}

impl SAnnotIndex {
    fn x_init_feat_keys(&mut self, ftable: &[CSeq_feat], master: &Option<Arc<CMasterSeqSegments>>, tse: u64) -> Result<(), CException> {
        let m_Annot = self.m_Annots.len() - 1;
        let name = self.m_Annots[m_Annot].m_Name.clone();
        // GetDescription(): the original has the address of the entry in it
        let description = || STR!(name.as_deref().unwrap_or_default(), if name.as_ref().is_some_and(|x| !x.is_empty()) { "|" } else { "" }, tse.to_string());
        let mut objs = self.m_NamedAnnotObjs.remove(&name).unwrap_or_default();
        for (m_AnnotIndex, feat) in ftable.iter().enumerate() {
            let info = CAnnotObject_Info { m_Annot, m_AnnotIndex, m_Feat: feat, m_FeatType: feat.data.which(), m_FeatSubtype: feat.data.get_subtype() };
            let number = self.m_Infos.len();
            // GetTypeIndex(info)
            let type_index = match CAnnotType_Index::get_subtype_index(info.m_FeatSubtype) {
                0 => CAnnotType_Index::get_feat_type_range(CSeqFeatData_E_Choice::e_not_set),
                index => index..index + 1,
            };
            for (m_AnnotLocationIndex, hrmap) in info.get_maps(master).iter().enumerate() {
                let multi_id = hrmap.get_map().len() > 1;
                for (id, hr) in hrmap.iter() {
                    let mut range = hr.get_overlapping_range(eStrandAny);
                    if range.empty() {
                        err_post_x(1204, 1, eDiag_Error, &STR!("Empty region in ", description(), " ", s_asn_text(feat)?));
                        continue;
                    }
                    let mut index = SAnnotObject_Index { m_AnnotObject_Info: number, m_HandleRange: None, m_AnnotLocationIndex, m_Flags: hr.get_strands_flag() };
                    if multi_id {
                        index.m_Flags |= SAnnotObject_Index::fMultiId;
                    }
                    if feat.partial == Some(true) {
                        index.m_Flags |= SAnnotObject_Index::fPartial;
                    }
                    let id_objs = objs.entry(id.clone()).or_default();
                    // x_Map
                    let mut map = |range: TSeqRange, index: &SAnnotObject_Index| -> Result<(), CException> {
                        if range.empty() {
                            err_post_x(1204, 6, eDiag_Error, &STR!("Failed to parse location of ", s_asn_text(feat)?, " in ", description()));
                            return Ok(());
                        }
                        type_index.clone().try_for_each(|idx| id_objs.x_get_range_map(idx).insert(range, index.clone()))
                    };
                    if hr.has_gaps() {
                        index.m_HandleRange = Some(Arc::new(hr.clone()));
                        if hr.is_circular() {
                            map(hr.get_circular_range_start(true), &index)?;
                            range = hr.get_circular_range_end(true);
                        }
                    }
                    map(range, &index)?;
                }
            }
            self.x_map_feat_ids(&info, number);
            self.m_Infos.push(info);
        }
        self.m_NamedAnnotObjs.insert(name, objs);
        Ok(())
    }

    fn x_map_feat_ids(&mut self, info: &CAnnotObject_Info, number: usize) {
        let feat = info.get_feat();
        let mut map = |id: &CFeat_id, id_type| {
            if let CFeat_id::e_Local(id) = id {
                self.m_FeatIdIndex.entry(info.m_FeatSubtype).or_default().entry(s_feat_id(id)).or_default().push((id_type, number));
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

    /// `x_GetIdObjects` for all names, in order
    pub fn get_id_objects(&self, id: &CSeq_id_Handle) -> impl Iterator<Item = &SIdAnnotObjs> {
        self.m_NamedAnnotObjs.values().filter_map(move |objs| objs.get(id))
    }

    /// `x_GetUnnamedIdObjects`
    pub fn get_unnamed_id_objects(&self, id: &CSeq_id_Handle) -> Option<&SIdAnnotObjs> {
        self.m_NamedAnnotObjs.get(&None)?.get(id)
    }

    /// Both have the same `GetXrefTSE()`, or the one of the source annotation is the whole entry
    fn x_same_xref_tse(&self, src_annot: Option<usize>, info: usize) -> bool {
        let xref_tse = src_annot.map_or(0, |annot| self.m_Annots[annot].m_XrefTSE);
        xref_tse == 0 || xref_tse == self.m_Annots[self.m_Infos[info].m_Annot].m_XrefTSE
    }

    /// `x_GetFeaturesById`. The original starts at `multimap::find(id)`, which need not be the first feature with the id. With
    /// the library of GNU it is, and so it is here; with a recent one of LLVM, the original misses some of them.
    ///
    /// Features of a range of types, see `CAnnotType_Index`; all of them for the range of `e_not_set`
    pub fn x_get_features_by_id(&self, type_: CSeqFeatData_E_Choice, subtype: CSeqFeatData_ESubtype, id: &CObject_id, id_type: EFeatIdType, src_annot: Option<usize>) -> Vec<usize> {
        let id = s_feat_id(id);
        let mut objects = vec![];
        let mut add = |index: &BTreeMap<TFeatId, Vec<(EFeatIdType, usize)>>| {
            objects.extend(index.get(&id).into_iter().flatten().filter(|x| x.0 == id_type && self.x_same_xref_tse(src_annot, x.1)).map(|x| x.1));
        };
        if subtype == CSeqFeatData::eSubtype_any && type_ == CSeqFeatData_E_Choice::e_not_set {
            // x_AddAllFeaturesById
            self.m_FeatIdIndex.values().for_each(add);
        } else if subtype != CSeqFeatData::eSubtype_any {
            self.m_FeatIdIndex.get(&subtype).into_iter().for_each(add);
        } else {
            for index in CAnnotType_Index::get_feat_type_range(type_) {
                self.m_FeatIdIndex.get(&CAnnotType_Index::get_subtype_for_index(index)).into_iter().for_each(&mut add);
            }
        }
        objects
    }

    /// `x_GetFeaturesByLocus`
    pub fn x_get_features_by_locus(&self, locus: &[u8], tag: bool, src_annot: Option<usize>) -> Vec<usize> {
        self.m_LocusIndex.get(&(locus.to_vec(), tag)).into_iter().flatten().copied().filter(|&info| self.x_same_xref_tse(src_annot, info)).collect()
    }
}
