//! objmgr/bioseq_base_info, and what bioseq_info and bioseq_set_info have of parts that are loaded later: descriptions and
//! annotations of a sequence or a set.
//!
//! The original changes its objects when a part of an entry (a chunk) is loaded. Here the objects of an entry are never
//! changed: what was loaded is in `CBioseq_Base_Info`, in lists that only grow, and is read after what the object itself has.
//! Only entries that are split have one for each sequence and set. Editing is left out.
use super::shared_part::{CGrowingList, CPart};
use super::tse_chunk_info::*;
use super::tse_info::{CTSE_Info, SEntry};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::*;
use crate::serial::CInvalidChoiceSelection;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::sync::{Arc, RwLock, RwLockReadGuard, RwLockWriteGuard};

pub type TDescTypeMask = u32;

/// `1 << which`
pub fn s_desc_mask(choice: CSeqdesc_E_Choice) -> TDescTypeMask {
    1 << (choice as u32)
}

/// A sequence or a set of an entry
#[derive(Clone, Copy)]
pub enum EBaseObject<'a> {
    Seq(&'a CBioseq),
    Set(&'a CBioseq_set),
}
pub(super) use EBaseObject::*;

impl<'a> EBaseObject<'a> {
    /// Objects are told apart by their addresses.
    pub(super) fn key(self) -> (bool, usize) {
        match self {
            Seq(seq) => (false, std::ptr::from_ref(seq) as usize),
            Set(set) => (true, std::ptr::from_ref(set) as usize),
        }
    }

    fn descr(self) -> Option<&'a CSeq_descr> {
        match self {
            Seq(seq) => seq.descr.as_ref(),
            Set(set) => set.descr.as_ref(),
        }
    }
}

/// The same with a share of the entry
#[derive(Clone)]
pub(super) enum EBasePart {
    Seq(CPart<CBioseq>),
    Set(CPart<CBioseq_set>),
}

impl EBasePart {
    pub(super) fn get(&self) -> EBaseObject<'_> {
        match self {
            EBasePart::Seq(seq) => Seq(seq),
            EBasePart::Set(set) => Set(set),
        }
    }

    pub(super) fn annots(&self) -> Option<CPart<Vec<CSeq_annot>>> {
        match self {
            EBasePart::Seq(seq) => seq.find(|seq| seq.annot.as_ref()),
            EBasePart::Set(set) => set.find(|set| set.annot.as_ref()),
        }
    }
}

/// `StructuredComment|` and the prefix that it has, if it is such an object with a prefix
pub fn s_get_structured_comment_prefix(user: &CUser_object) -> Result<Option<string>, CException> {
    if !matches!(&user.type_, CObject_id::e_Str(name) if name == b"StructuredComment") {
        return Ok(None);
    }
    let Some(field) = user.data.iter().find(|x| matches!(&x.label, CObject_id::e_Str(label) if label == b"StructuredCommentPrefix")) else { return Ok(None) };
    let data = match &field.data {
        CUser_field_C_Data::e_Str(data) => data.clone(),
        CUser_field_C_Data::e_Int(data) => data.to_string().into_bytes(),
        data => NCBI_THROW!(CInvalidChoiceSelection, eFail, STR!("CUser_field_Base::C_Data::GetInt(): Invalid choice selection: NCBI-General.User-field.data.", data.which().selection_name())),
    };
    Ok(Some(STR!("StructuredComment|", data)))
}

/// `x_AddExistingUserObjectTypes`
pub fn s_get_user_object_types<'a>(descr: impl Iterator<Item = &'a CSeqdesc>) -> Result<BTreeSet<string>, CException> {
    let mut uo_types = BTreeSet::new();
    for desc in descr {
        if let CSeqdesc::e_User(user) = desc
            && let CObject_id::e_Str(uo_type) = &user.type_
        {
            if uo_type != b"StructuredComment" {
                uo_types.insert(uo_type.clone());
            } else {
                uo_types.extend(s_get_structured_comment_prefix(user)?);
            }
        }
    }
    Ok(uo_types)
}

#[derive(Default)]
struct SBaseData {
    /// chunks with descriptions, and the kinds that are in them
    m_DescrChunks: Vec<TChunkId>,
    m_DescrTypeMasks: Vec<TDescTypeMask>,
    /// `x_NeedUpdate(fNeedUpdate_descr)`
    m_NeedUpdate_descr: bool,
    m_AnnotChunks: Vec<TChunkId>,
    /// for sets: chunks with sequences in this set
    m_BioseqChunks: Vec<TChunkId>,
    /// for sequences: parts of the data, by position and length
    m_Seq_data: Vec<(Arc<CTSE_Chunk_Info>, TSeqPos, TSeqPos)>,
    m_AssemblyChunk: Option<TChunkId>,
    m_Assembly: Option<CSeq_hist_C_Assembly>,
    /// `m_ChunkSeqSets`: numbers in `m_LoadedSeqs`, by nucleotide or not, and by chunk
    m_ChunkSeqs: Vec<((i32, TChunkId), usize)>,
}

type CSeq_hist_C_Assembly = Vec<CSeq_align>;

pub struct CBioseq_Base_Info {
    pub(super) m_Object: EBasePart,
    /// the sets around it, from the inside out
    pub(super) m_Parents: Vec<CPart<CBioseq_set>>,
    pub(super) m_Path: Vec<SEntry>,
    m_Data: RwLock<SBaseData>,
    // what was loaded
    m_Descr: CGrowingList<CSeqdesc>,
    m_Annot: CGrowingList<CPart<CSeq_annot>>,
    m_LoadedSeqs: CGrowingList<CPart<CBioseq>>,
}

impl CBioseq_Base_Info {
    pub(super) fn new(m_Object: EBasePart, m_Parents: Vec<CPart<CBioseq_set>>, m_Path: Vec<SEntry>) -> Self {
        CBioseq_Base_Info { m_Object, m_Parents, m_Path, m_Data: RwLock::default(), m_Descr: Default::default(), m_Annot: Default::default(), m_LoadedSeqs: Default::default() }
    }

    fn x_read(&self) -> RwLockReadGuard<'_, SBaseData> {
        self.m_Data.read().unwrap_or_else(|e| e.into_inner())
    }

    fn x_write(&self) -> RwLockWriteGuard<'_, SBaseData> {
        self.m_Data.write().unwrap_or_else(|e| e.into_inner())
    }

    /// `m_ChunkSeqSets`
    fn x_get_chunk_seqs(&self) -> Vec<&CBioseq> {
        self.x_read().m_ChunkSeqs.iter().filter_map(|x| self.m_LoadedSeqs.get(x.1).map(|seq| &**seq)).collect()
    }

    pub fn x_add_descr_chunk_id(&self, types: TDescTypeMask, id: TChunkId) {
        let mut data = self.x_write();
        data.m_DescrChunks.push(id);
        data.m_DescrTypeMasks.push(types);
        data.m_NeedUpdate_descr = true;
    }

    pub fn x_add_annot_chunk_id(&self, id: TChunkId) {
        self.x_write().m_AnnotChunks.push(id);
    }

    pub fn x_add_bioseq_chunk_id(&self, id: TChunkId) {
        self.x_write().m_BioseqChunks.push(id);
    }

    pub fn x_add_seq_data(&self, chunk: &Arc<CTSE_Chunk_Info>, pos: TSeqPos, length: TSeqPos) {
        self.x_write().m_Seq_data.push((chunk.clone(), pos, length));
    }

    pub fn x_add_assembly_chunk_id(&self, id: TChunkId) {
        self.x_write().m_AssemblyChunk = Some(id);
    }

    pub fn x_get_descr_chunk_ids(&self) -> Vec<TChunkId> {
        self.x_read().m_DescrChunks.clone()
    }

    /// `x_GetExistingDescrMask`, also of chunks that are not loaded
    pub fn x_get_existing_descr_mask(&self) -> TDescTypeMask {
        let mask = self.x_get_descr().fold(0, |mask, desc| mask | s_desc_mask(desc.which()));
        self.x_read().m_DescrTypeMasks.iter().fold(mask, |mask, x| mask | x)
    }

    pub fn x_get_bioseq_chunk_ids(&self) -> Vec<TChunkId> {
        self.x_read().m_BioseqChunks.clone()
    }

    pub fn x_need_update_descr(&self) -> bool {
        self.x_read().m_NeedUpdate_descr
    }

    pub(super) fn x_get_seq_data(&self) -> Vec<(Arc<CTSE_Chunk_Info>, TSeqPos, TSeqPos)> {
        self.x_read().m_Seq_data.clone()
    }

    /// `x_RealLoadDescr`
    pub fn x_real_load_descr(&self, v: Vec<CSeqdesc>) {
        for desc in v {
            self.m_Descr.push(desc);
        }
    }

    pub(super) fn x_load_annot(&self, annot: CPart<CSeq_annot>) {
        self.m_Annot.push(annot);
    }

    pub(super) fn x_load_assembly(&self, assembly: Vec<CSeq_align>) {
        self.x_write().m_Assembly = Some(assembly);
    }

    /// `x_SetChunkBioseqs`: nucleotides before others, each sorted by chunk
    pub(super) fn x_set_chunk_bioseqs(&self, bioseqs: &[CPart<CBioseq>], chunk_id: TChunkId) {
        let mut data = self.x_write();
        for seq in bioseqs {
            let key = (if seq.inst.is_na() { 0 } else { 1 }, chunk_id);
            let pos = data.m_ChunkSeqs.partition_point(|x| x.0 <= key);
            data.m_ChunkSeqs.insert(pos, (key, self.m_LoadedSeqs.push(seq.clone())));
        }
    }

    /// The descriptions that are there now; the original's list with an iterator is a number here.
    fn x_get_desc(&self, index: usize) -> Option<&CSeqdesc> {
        // first those that are not in chunks
        let own = self.m_Object.get().descr().map_or(&[][..], |x| &x.0);
        own.get(index).or_else(|| self.m_Descr.get(index - own.len()))
    }

    /// `x_GetDescr().Get()`: nothing is loaded
    pub fn x_get_descr(&self) -> impl Iterator<Item = &CSeqdesc> {
        (0..).map_while(|i| self.x_get_desc(i))
    }

    /// `GetBioseqCore`: a copy with what is loaded, without sequence data
    pub(super) fn x_make_bioseq_core(&self, seq: &CBioseq) -> CBioseq {
        let mut ret = seq.clone();
        if !self.m_Descr.is_empty() {
            ret.descr.get_or_insert_with(|| CSeq_descr(vec![])).0.extend(self.m_Descr.iter().cloned());
        }
        if !self.m_Annot.is_empty() {
            ret.annot.get_or_insert_default().extend(self.m_Annot.iter().map(|x| (**x).clone()));
        }
        ret
    }
}

/// A sequence or a set of an entry with what was loaded of it. This has the functions of `CBioseq_Base_Info` that load
/// what is needed.
#[derive(Clone, Copy)]
pub struct CBaseInfo_Ref<'a> {
    m_TSE: &'a CTSE_Info,
    m_Object: EBaseObject<'a>,
}

impl<'a> CBaseInfo_Ref<'a> {
    /// The object must be one of the entry.
    pub fn new(m_TSE: &'a CTSE_Info, m_Object: EBaseObject<'a>) -> Self {
        CBaseInfo_Ref { m_TSE, m_Object }
    }

    /// None if the entry isn't split
    pub fn x_get_base(&self) -> Option<&'a CBioseq_Base_Info> {
        self.m_TSE.x_get_split_info()?.x_get_base(self.m_Object)
    }

    /// `x_AddExistingUserObjectTypes`: nothing is loaded
    pub fn x_get_existing_user_object_types(&self) -> Result<BTreeSet<string>, CException> {
        s_get_user_object_types((0..).map_while(|i| self.x_get_desc(i)))
    }

    /// `CBioseq_set_Info::GetFirstEntry()->x_GetBaseInfo()`
    pub fn x_get_first_entry(&self) -> Option<Self> {
        let set = self.as_set()?;
        let object = match set.seq_set.first() {
            Some(CSeq_entry::e_Seq(seq)) => Seq(seq),
            Some(CSeq_entry::e_Set(set)) => Set(set),
            Some(CSeq_entry::e_not_set) => return None,
            None => Seq(self.x_get_base()?.x_get_chunk_seqs().first()?),
        };
        Some(CBaseInfo_Ref::new(self.m_TSE, object))
    }

    /// `x_GetObject()` of a set
    pub fn as_set(&self) -> Option<&'a CBioseq_set> {
        if let Set(set) = self.m_Object { Some(set) } else { None }
    }

    fn x_own_descr(&self) -> Option<&'a CSeq_descr> {
        self.m_Object.descr()
    }

    pub fn is_set_descr(&self) -> bool {
        self.x_own_descr().is_some() || self.x_get_base().is_some_and(|x| !x.x_read().m_DescrChunks.is_empty() || !x.m_Descr.is_empty())
    }

    /// The description with this number, if there are so many
    pub fn x_get_desc(&self, index: usize) -> Option<&'a CSeqdesc> {
        match self.x_get_base() {
            None => self.x_own_descr()?.0.get(index),
            Some(base) => base.x_get_desc(index),
        }
    }

    /// `x_PrefetchDesc`: loads chunks that may have descriptions of these types, until there is one after `last`
    fn x_prefetch_desc(&self, last: usize, types: TDescTypeMask) -> Result<(), CException> {
        let Some(base) = self.x_get_base() else { return Ok(()) };
        let next = if self.x_get_desc(last).is_none() { last } else { last + 1 };
        let mut i = 0;
        let count = base.x_read().m_DescrTypeMasks.len();
        while i < count {
            let (mask, chunk) = {
                let data = base.x_read();
                (data.m_DescrTypeMasks[i], data.m_DescrChunks[i])
            };
            if mask & types != 0 {
                self.m_TSE.x_load_chunk(chunk)?;
                if self.x_get_desc(next).is_some() {
                    return Ok(());
                }
            }
            i += 1;
        }
        Ok(())
    }

    fn x_find_desc(&self, mut iter: usize, types: TDescTypeMask) -> Result<Option<usize>, CException> {
        while let Some(desc) = self.x_get_desc(iter) {
            if types & s_desc_mask(desc.which()) != 0 {
                return Ok(Some(iter));
            }
            if self.x_get_desc(iter + 1).is_none() {
                self.x_prefetch_desc(iter, types)?;
            }
            iter += 1;
        }
        Ok(None)
    }

    /// The number of the first description of these types
    pub fn x_get_first_desc(&self, types: TDescTypeMask) -> Result<Option<usize>, CException> {
        self.x_prefetch_desc(0, types)?;
        self.x_find_desc(0, types)
    }

    pub fn x_get_next_desc(&self, iter: usize, types: TDescTypeMask) -> Result<Option<usize>, CException> {
        if self.x_get_desc(iter + 1).is_none() {
            self.x_prefetch_desc(iter, types)?;
        }
        self.x_find_desc(iter + 1, types)
    }

    /// `GetDescr`: all of them
    pub fn get_descr(&self) -> Result<Vec<&'a CSeqdesc>, CException> {
        if let Some(base) = self.x_get_base() {
            let chunks = base.x_read().m_DescrChunks.clone();
            self.m_TSE.x_load_chunks(&chunks)?;
            base.x_write().m_NeedUpdate_descr = false;
        }
        let this = *self;
        Ok((0..).map_while(move |i| this.x_get_desc(i)).collect())
    }

    /// `x_Update(fNeedUpdate_annot)`, and all annotations
    pub fn get_annot(&self) -> Result<Vec<&'a CSeq_annot>, CException> {
        let own = match self.m_Object {
            Seq(seq) => &seq.annot,
            Set(set) => &set.annot,
        };
        let mut ret: Vec<&'a CSeq_annot> = own.iter().flatten().collect();
        if let Some(base) = self.x_get_base() {
            let chunks = base.x_read().m_AnnotChunks.clone();
            self.m_TSE.x_load_chunks(&chunks)?;
            ret.extend(base.m_Annot.iter().map(|x| &**x));
        }
        Ok(ret)
    }

    /// All sequences of a set and the sets in it, those that were loaded after the others of their set: `CBioseq_CI`
    pub fn get_bioseqs(&self) -> Result<Vec<&'a CBioseq>, CException> {
        let mut ret = vec![];
        match self.m_Object {
            Seq(seq) => ret.push(seq),
            Set(set) => {
                let base = self.x_get_base();
                if let Some(base) = base {
                    let chunks = base.x_read().m_BioseqChunks.clone();
                    self.m_TSE.x_load_chunks(&chunks)?;
                }
                for entry in &set.seq_set {
                    match entry {
                        CSeq_entry::e_Seq(seq) => ret.push(seq),
                        CSeq_entry::e_Set(set) => ret.extend(CBaseInfo_Ref::new(self.m_TSE, Set(set)).get_bioseqs()?),
                        CSeq_entry::e_not_set => {}
                    }
                }
                if let Some(base) = base {
                    ret.extend(base.x_get_chunk_seqs());
                }
            }
        }
        Ok(ret)
    }

    /// `GetCompleteSeq_entry`: loads all that is in chunks
    fn x_update_complete(&self) -> Result<(), CException> {
        match self.m_Object {
            Seq(seq) => {
                if let Some(base) = self.x_get_base() {
                    self.x_make_complete_bioseq(base, seq)?;
                }
            }
            Set(_) => {
                for info in self.x_get_seq_set()? {
                    info.x_update_complete()?;
                }
                self.get_descr()?;
                self.get_annot()?;
            }
        }
        Ok(())
    }

    /// The entries of a set, those that were loaded after the others
    fn x_get_seq_set(&self) -> Result<Vec<CBaseInfo_Ref<'a>>, CException> {
        let Set(set) = self.m_Object else { return Ok(vec![]) };
        let base = self.x_get_base();
        if let Some(base) = base {
            let chunks = base.x_read().m_BioseqChunks.clone();
            self.m_TSE.x_load_chunks(&chunks)?;
        }
        let mut ret: Vec<EBaseObject> = set
            .seq_set
            .iter()
            .filter_map(|entry| match entry {
                CSeq_entry::e_Seq(seq) => Some(Seq(seq)),
                CSeq_entry::e_Set(set) => Some(Set(set)),
                CSeq_entry::e_not_set => None,
            })
            .collect();
        if let Some(base) = base {
            ret.extend(base.x_get_chunk_seqs().into_iter().map(Seq));
        }
        Ok(ret.into_iter().map(|object| CBaseInfo_Ref::new(self.m_TSE, object)).collect())
    }

    /// `CTypeConstIterator<CSeq_feat>(*GetCompleteSeq_entry())`: all features in the order of the ASN.1, where the
    /// annotations of a set are after its members
    pub fn x_get_complete_feats(&self) -> Result<Vec<&'a CSeq_feat>, CException> {
        fn walk<'a>(info: &CBaseInfo_Ref<'a>, ret: &mut Vec<&'a CSeq_feat>) -> Result<(), CException> {
            if let Seq(seq) = info.m_Object
                && let Some(CSeq_ext::e_Map(map)) = &seq.inst.ext
            {
                ret.extend(&map.0);
            }
            for info in info.x_get_seq_set()? {
                walk(&info, ret)?;
            }
            for annot in info.get_annot()? {
                if let CSeq_annot_C_Data::e_Ftable(ftable) = &annot.data {
                    ret.extend(ftable);
                }
            }
            Ok(())
        }
        self.x_update_complete()?;
        let mut ret = vec![];
        walk(self, &mut ret)?;
        Ok(ret)
    }

    /// `GetCompleteBioseq` of a sequence of a split entry: a copy with all that is in chunks, except for the sequence data
    pub(super) fn x_make_complete_bioseq(&self, base: &CBioseq_Base_Info, seq: &CBioseq) -> Result<CBioseq, CException> {
        let mut ret = seq.clone();
        // fNeedUpdate_seq_data, fNeedUpdate_assembly
        let chunks: Vec<TChunkId> = base.x_get_seq_data().iter().map(|x| x.0.get_chunk_id()).collect();
        self.m_TSE.x_load_chunks(&chunks)?;
        let assembly_chunk = base.x_read().m_AssemblyChunk;
        if let Some(chunk) = assembly_chunk {
            self.m_TSE.x_load_chunk(chunk)?;
            if let Some(assembly) = &base.x_read().m_Assembly {
                ret.inst.hist.get_or_insert_default().assembly = Some(assembly.clone());
            }
        }
        if self.is_set_descr() {
            ret.descr = Some(CSeq_descr(self.get_descr()?.into_iter().cloned().collect()));
        }
        let annot = self.get_annot()?;
        if !annot.is_empty() {
            ret.annot = Some(annot.into_iter().cloned().collect());
        }
        Ok(ret)
    }
}
