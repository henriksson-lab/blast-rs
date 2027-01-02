//! objtools/data_loaders/genbank/wgsmaster: sequences of a WGS project get the descriptions of its master record.
use super::blob_id::kMasterWGS_ChunkId;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::objmgr::bioseq_base_info::*;
use crate::objmgr::data_loader::{CDataLoader, SLoadedTSE};
use crate::objmgr::tse_chunk_info::*;
use crate::objmgr::tse_info::CTSE_Info;
use crate::objmgr::tse_split_info::{CBioseqUpdater, CTSE_Split_Info};
use std::collections::BTreeSet;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::{Arc, Mutex, OnceLock};

const kMasterDescrMark: &[u8] = b"WithMasterDescr";

type R<T> = Result<T, CException>;

const fn s_mask(choice: CSeqdesc_E_Choice) -> TDescTypeMask {
    1 << (choice as u32)
}

/// descriptors that are always added
const kForceDescrMask: TDescTypeMask = s_mask(CSeqdesc_E_Choice::e_User);
/// descriptors that are added if not already present (RefSeq only)
const kRefSeqOptionalDescrMask: TDescTypeMask = s_mask(CSeqdesc_E_Choice::e_Pub) | s_mask(CSeqdesc_E_Choice::e_Comment);
/// descriptors that are added if not already present
const kOptionalDescrMask: TDescTypeMask = s_mask(CSeqdesc_E_Choice::e_Source)
    | s_mask(CSeqdesc_E_Choice::e_Molinfo)
    | s_mask(CSeqdesc_E_Choice::e_Create_date)
    | s_mask(CSeqdesc_E_Choice::e_Update_date)
    | s_mask(CSeqdesc_E_Choice::e_Genbank)
    | s_mask(CSeqdesc_E_Choice::e_Embl);
const kGoodDescrMask: TDescTypeMask = kForceDescrMask | kRefSeqOptionalDescrMask | kOptionalDescrMask;

fn s_good_letters(s: &[u8]) -> bool {
    s.iter().all(|x| x.is_ascii_alphabetic())
}

/// needs a digit that isn't zero
fn s_good_digits(s: &[u8]) -> bool {
    s.iter().all(|x| x.is_ascii_digit()) && s.iter().any(|x| *x != b'0')
}

/// If the descriptor is of these types, or a user object that isn't there yet and is to be copied
fn s_is_good_descr(desc: &CSeqdesc, mask: TDescTypeMask, uo_types: &BTreeSet<string>) -> R<bool> {
    if let CSeqdesc::e_User(user) = desc {
        if let CObject_id::e_Str(name) = &user.type_
            && [&b"DBLink"[..], b"GenomeProjectsDB", b"StructuredComment", b"FeatureFetchPolicy", b"Unverified"].contains(&&name[..])
        {
            let name = s_get_structured_comment_prefix(user)?.unwrap_or_else(|| name.clone());
            return Ok(!uo_types.contains(&name));
        }
        return Ok(false);
    }
    Ok(s_desc_mask(desc.which()) & mask != 0)
}

fn s_has_wgs_master_mark(info: &CTSE_Info) -> R<bool> {
    let Some(object) = info.x_get_base_object() else { return Ok(false) };
    Ok(CBaseInfo_Ref::new(info, object).x_get_existing_user_object_types()?.contains(kMasterDescrMark))
}

pub fn get_wgs_master_seq_id(idh: &CSeq_id_Handle) -> Option<CSeq_id_Handle> {
    let id = idh.get_seq_id();
    if matches!(
        id,
        CSeq_id::e_not_set
            | CSeq_id::e_Local(_)
            | CSeq_id::e_Gi(_)
            | CSeq_id::e_Gibbsq(_)
            | CSeq_id::e_Gibbmt(_)
            | CSeq_id::e_Giim(_)
            | CSeq_id::e_Patent(_)
            | CSeq_id::e_General(_)
            | CSeq_id::e_Pdb(_)
    ) {
        return None;
    }
    let acc = id.get_textseq_id()?.accession.as_ref()?;

    let is_cage_ddbj = match CSeq_id::identify_accession(acc, CSeq_id::fParse_AnyRaw) & CSeq_id::eAcc_division_mask {
        // accepted accession types; for now, mga is just CAGE DDBJ
        CSeq_id::eAcc_mga => true,
        CSeq_id::eAcc_wgs | CSeq_id::eAcc_wgs_intermed | CSeq_id::eAcc_tsa | CSeq_id::eAcc_targeted => false,
        // rejected accession types
        _ => return None,
    };

    let digits_pos = acc.iter().position(|x| x.is_ascii_digit());
    let letters_pos = if acc.starts_with(b"NZ_") { 3 } else { 0 };
    let digits_pos = digits_pos?;
    // First 5 letters, then 7 digits, or 4 or 6 letters, then the version, and at least 6 or 7 digits
    let (min_digits, max_digits) = if is_cage_ddbj {
        if digits_pos != 5 {
            return None;
        }
        (7, 7)
    } else {
        if digits_pos != letters_pos + 4 && digits_pos != letters_pos + 6 {
            return None;
        }
        let min_digits = if digits_pos == letters_pos + 4 { 8 } else { 9 };
        (min_digits, min_digits + 2)
    };
    let digits_count = acc.len() - digits_pos;
    if digits_count < min_digits || digits_count > max_digits {
        return None;
    }
    if !s_good_letters(&acc[letters_pos..digits_pos]) || !s_good_digits(&acc[digits_pos..]) {
        return None;
    }

    let number = |s: &[u8]| s.iter().fold(0u64, |n, x| n * 10 + (x - b'0') as u64);
    let (version, row_id) = if is_cage_ddbj { (1, number(&acc[digits_pos..])) } else { (number(&acc[digits_pos..digits_pos + 2]), number(&acc[digits_pos + 2..])) };
    if version == 0 || row_id == 0 {
        return None;
    }

    let mut master_acc = acc[..digits_pos].to_vec();
    master_acc.resize(acc.len(), b'0');
    let mut master_id = id.clone();
    *master_id.set_textseq_id()? = CTextseq_id { accession: Some(master_acc), version: Some(version as i32), ..Default::default() };
    Some(CSeq_id_Handle::get_handle(&master_id))
}

/// `GetDescrType`: RefSeq or not
fn s_is_refseq(master_seq_idh: &CSeq_id_Handle) -> bool {
    matches!(master_seq_idh.get_seq_id(), CSeq_id::e_Other(_))
}

fn s_get_force_descr_mask(is_refseq: bool) -> TDescTypeMask {
    if is_refseq { kForceDescrMask } else { kForceDescrMask | kRefSeqOptionalDescrMask }
}

fn s_get_optional_descr_mask(is_refseq: bool) -> TDescTypeMask {
    if is_refseq { kOptionalDescrMask | kRefSeqOptionalDescrMask } else { kOptionalDescrMask }
}

fn s_add_master_descr(seq: &CBioseq_Base_Info, src: &[CSeqdesc], is_refseq: bool) -> R<()> {
    let existing_mask = seq.x_get_descr().fold(0, |mask, desc| mask | s_desc_mask(desc.which()));
    let mask = s_get_force_descr_mask(is_refseq) | (s_get_optional_descr_mask(is_refseq) & !existing_mask);
    let uo_types = s_get_user_object_types(seq.x_get_descr())?;
    if uo_types.contains(kMasterDescrMark) {
        // master descr were already added
        return Ok(());
    }
    let mut descr = vec![];
    for desc in src {
        if s_is_good_descr(desc, mask, &uo_types)? {
            descr.push(desc.clone());
        }
    }
    seq.x_real_load_descr(descr);
    Ok(())
}

fn s_has_master_id(seq: &CBioseq, master_idh: &CSeq_id_Handle) -> bool {
    seq.id.iter().any(|id| get_wgs_master_seq_id(&CSeq_id_Handle::get_handle(id)).as_ref() == Some(master_idh))
}

fn s_get_wgs_master_descr(loader: &dyn CDataLoader, master_idh: &CSeq_id_Handle) -> R<Option<Vec<CSeqdesc>>> {
    // `GetRecordsNoBlobState`
    let locks = match loader.get_records(master_idh.get_seq_id()) {
        Err(exc) if exc.is_a("CBlobStateException") => vec![],
        locks => locks?,
    };
    for lock in &locks {
        if let SLoadedTSE::Tse(tse) = lock
            && let Some(seq) = tse.find_matching_bioseq(master_idh.get_seq_id())?
        {
            let info = CBaseInfo_Ref::new(tse, EBaseObject::Seq(&seq));
            if info.is_set_descr() {
                return Ok(Some(info.get_descr()?.into_iter().cloned().collect()));
            }
            break;
        }
    }
    Ok(None)
}

struct CWGSBioseqUpdaterChunk {
    m_MasterId: CSeq_id_Handle,
}

impl CBioseqUpdater for CWGSBioseqUpdaterChunk {
    fn update(&self, seq: &CBioseq, info: &CBioseq_Base_Info) -> R<()> {
        if s_has_master_id(seq, &self.m_MasterId) {
            // register master descr chunk
            info.x_add_descr_chunk_id(kGoodDescrMask, kMasterWGS_ChunkId);
        }
        Ok(())
    }
}

struct CWGSBioseqUpdaterDescr {
    m_MasterId: CSeq_id_Handle,
    m_Descr: Arc<Vec<CSeqdesc>>,
}

impl CBioseqUpdater for CWGSBioseqUpdaterDescr {
    fn update(&self, seq: &CBioseq, info: &CBioseq_Base_Info) -> R<()> {
        if info.x_need_update_descr() && s_has_master_id(seq, &self.m_MasterId) {
            s_add_master_descr(info, &self.m_Descr, s_is_refseq(&self.m_MasterId))?;
        }
        Ok(())
    }
}

/// `CWGSMasterInfo`: what the chunk for the master's descriptions has
struct CWGSMasterInfo {
    m_MasterId: CSeq_id_Handle,
    m_OriginalMasterDescr: OnceLock<Arc<Vec<CSeqdesc>>>,
    m_AddToTSE: AtomicBool,
}

/// Adds the descriptions to the entry when all its chunks with descriptions are loaded
struct CWGSMasterDescrSetter {
    m_MasterInfo: Arc<CWGSMasterInfo>,
    /// The original has the set; this one belongs to its entry.
    m_ChunksToWait: Mutex<BTreeSet<TChunkId>>,
}

impl CWGSMasterDescrSetter {
    fn add_chunk_to_wait(&self, chunk_id: TChunkId, split_info: &CTSE_Split_Info, mask: TDescTypeMask) -> R<()> {
        self.m_ChunksToWait.lock().unwrap_or_else(|e| e.into_inner()).insert(chunk_id);
        if mask != 0 {
            split_info.x_add_desc_info(mask, &(None, kTSE_Place_id), chunk_id)?;
        }
        Ok(())
    }

    fn add_chunks_to_wait(&self, info: Option<&CBioseq_Base_Info>, split_info: &CTSE_Split_Info, mask: TDescTypeMask) -> R<()> {
        info.map_or(vec![], |x| x.x_get_descr_chunk_ids()).into_iter().try_for_each(|chunk_id| self.add_chunk_to_wait(chunk_id, split_info, mask))
    }

    fn register_callbacks(self: Arc<Self>, split_info: &CTSE_Split_Info) -> R<()> {
        // the listener may be called while they are registered
        let ids = self.m_ChunksToWait.lock().unwrap_or_else(|e| e.into_inner()).clone();
        ids.into_iter().try_for_each(|chunk_id| split_info.get_chunk(chunk_id)?.set_load_listener(self.clone()))
    }
}

fn s_get_actual_existing_descr_mask(info: &CBaseInfo_Ref) -> TDescTypeMask {
    (0..).map_while(|i| info.x_get_desc(i)).fold(0, |mask, desc| mask | s_desc_mask(desc.which()))
}

impl CTSEChunkLoadListener for CWGSMasterDescrSetter {
    fn loaded(&self, chunk: &CTSE_Chunk_Info) -> R<()> {
        {
            let mut chunks = self.m_ChunksToWait.lock().unwrap_or_else(|e| e.into_inner());
            chunks.remove(&chunk.get_chunk_id());
            if !chunks.is_empty() {
                return Ok(());
            }
        }
        // all chunks are loaded, filter and add descriptors
        let Some(master_descr) = self.m_MasterInfo.m_OriginalMasterDescr.get() else { return Ok(()) };
        let tse = chunk.get_split_info().get_tse_info();
        let bioseq_set = CBaseInfo_Ref::new(&tse, deref(tse.x_get_base_object())?);

        let force_descr = s_get_force_descr_mask(s_is_refseq(&self.m_MasterInfo.m_MasterId));
        let mut mask = kGoodDescrMask & (!s_get_actual_existing_descr_mask(&bioseq_set) | force_descr);
        let mut existing_uo_types = bioseq_set.x_get_existing_user_object_types()?;
        if existing_uo_types.contains(kMasterDescrMark) {
            // master descr were already added
            return Ok(());
        }
        // collect already existing descriptors on bioseq
        if let Some(first_entry) = bioseq_set.x_get_first_entry() {
            mask &= !s_get_actual_existing_descr_mask(&first_entry) | force_descr;
            existing_uo_types.extend(first_entry.x_get_existing_user_object_types()?);
        }
        if existing_uo_types.contains(kMasterDescrMark) {
            return Ok(());
        }
        let mut descr = None;
        for desc in master_descr.iter() {
            if s_is_good_descr(desc, mask, &existing_uo_types)? {
                descr.get_or_insert_with(Vec::new).push(desc.clone());
            }
        }
        // as in the original it is an error if there is none
        chunk.x_load_descr(&(None, kTSE_Place_id), deref(descr)?)
    }
}

pub struct CWGSMasterSupport;

impl CWGSMasterSupport {
    pub fn load_wgs_master(loader: &dyn CDataLoader, chunk: &Arc<CTSE_Chunk_Info>) -> R<()> {
        let master_info = deref(chunk.m_Extra.as_ref().and_then(|x| x.downcast_ref::<CWGSMasterInfoRef>()))?;
        if let Some(descr0) = s_get_wgs_master_descr(loader, &master_info.0.m_MasterId)? {
            // save loaded descriptors for future extra filtering
            let descr0 = Arc::new(descr0);
            let _ = master_info.0.m_OriginalMasterDescr.set(descr0.clone());
            // If the descriptions are added to the entry, the listener does it.
            if !master_info.0.m_AddToTSE.load(Relaxed) {
                chunk.get_split_info().x_set_bioseq_updater(Arc::new(CWGSBioseqUpdaterDescr { m_MasterId: master_info.0.m_MasterId.clone(), m_Descr: descr0 }))?;
            }
        }
        chunk.set_loaded()
    }

    pub fn add_wgs_master(lock: &Arc<CTSE_Info>) -> R<()> {
        for id in lock.get_bioseqs_ids() {
            let Some(master_id) = get_wgs_master_seq_id(&id) else { continue };
            if s_has_wgs_master_mark(lock)? {
                return Ok(());
            }
            let split_info = lock.get_split_info()?;

            let master_info = Arc::new(CWGSMasterInfo { m_MasterId: master_id.clone(), m_OriginalMasterDescr: OnceLock::new(), m_AddToTSE: AtomicBool::new(false) });
            let mut chunk = CTSE_Chunk_Info::new(kMasterWGS_ChunkId);
            chunk.m_Extra = Some(Arc::new(CWGSMasterInfoRef(master_info.clone())));
            split_info.add_chunk(Arc::new(chunk))?;

            if let Some(object @ EBaseObject::Set(_)) = lock.x_get_base_object() {
                // register master descriptors on Bioseq-set
                master_info.m_AddToTSE.store(true, Relaxed);
                let bset = CBaseInfo_Ref::new(lock, object);
                let force_descr = s_get_force_descr_mask(s_is_refseq(&master_id));
                let base = bset.x_get_base();
                let mask = kGoodDescrMask & (!base.map_or(0, |x| x.x_get_existing_descr_mask()) | force_descr);
                let setter = Arc::new(CWGSMasterDescrSetter { m_MasterInfo: master_info, m_ChunksToWait: Mutex::default() });
                setter.add_chunk_to_wait(kMasterWGS_ChunkId, split_info, mask)?;
                setter.add_chunks_to_wait(base, split_info, 0)?;
                if let Some(first_entry) = bset.x_get_first_entry() {
                    setter.add_chunks_to_wait(first_entry.x_get_base(), split_info, mask)?;
                } else if let Some(seq_chunk) = base.and_then(|x| x.x_get_bioseq_chunk_ids().first().copied()) {
                    setter.add_chunk_to_wait(seq_chunk, split_info, mask)?;
                }
                // wait for all chunks to be loaded
                setter.register_callbacks(split_info)?;
            } else {
                // register master descriptors on Bioseq
                split_info.x_set_bioseq_updater(Arc::new(CWGSBioseqUpdaterChunk { m_MasterId: master_id }))?;
            }
            break;
        }
        Ok(())
    }
}

/// `CWGSMasterChunkInfo::m_MasterInfo`
struct CWGSMasterInfoRef(Arc<CWGSMasterInfo>);

