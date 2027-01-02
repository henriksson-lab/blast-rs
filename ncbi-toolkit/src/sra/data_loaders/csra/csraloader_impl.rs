//! sra/data_loaders/csra/impl/csraloader_impl: loads the reads and the reference sequences of SRA runs.
//!
//! See `csraloader` for what is left out.
use super::csraloader::SLoaderParams;
use crate::corelib::ncbi_param::{get_param_int, g_get_config_string};
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::CDirEntry;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::objmgr::data_loader::*;
use crate::objmgr::data_source::{CDataSource, CTSE_LoadLock};
use crate::objmgr::seq_map::kInvalidSeqPos;
use crate::objmgr::tse_chunk_info::CTSE_Chunk_Info;
use crate::objmgr::tse_info::CTSE_Info;
use crate::sra::error_codes::cSRALoader;
use crate::sra::readers::sra::csraread::*;
use crate::sra::readers::sra::sraread::CSraException;
use crate::sra::readers::sra::vdbread::{CVDBMgr, TVDBRowId};
use crate::util::range::TSeqRange;
use crate::{NCBI_THROW, STR};
use std::any::Any;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, MutexGuard};
use std::time::Duration;

type R<T> = Result<T, CException>;

/// Chunks of a reference sequence: a multiple of the size of its rows
const kChunkSeqDataMul: TSeqPos = 8;
/// Reads processing
const kReadsPerBlob: TVDBRowId = 1;
const kMaxReadId: u64 = 999;
const kMaxSpotId: u64 = 999999999999999999;

/// `CCacheWithLock`: the open runs. Those that nothing uses are closed when there are more than the limit.
struct CCacheWithLock {
    m_Slots: Mutex<SSlots>,
    m_SizeLimit: usize,
}

#[derive(Default)]
struct SSlots {
    m_Map: BTreeMap<string, Arc<CSlot>>,
    /// Those that nothing uses, the longest unused first
    m_RemoveList: Vec<string>,
}

struct CSlot {
    m_Key: string,
    m_LockCounter: Mutex<usize>,
    m_Value: Mutex<Option<Arc<CCSRAFileInfo>>>,
}

/// `CCacheWithLock::CLock`: the run stays open
struct CLock {
    m_Cache: Arc<CCacheWithLock>,
    m_Slot: Arc<CSlot>,
}

impl CCacheWithLock {
    fn x_slots(&self) -> MutexGuard<'_, SSlots> {
        self.m_Slots.lock().unwrap_or_else(|e| e.into_inner())
    }

    fn get_lock(self: &Arc<Self>, key: &string) -> CLock {
        let mut slots = self.x_slots();
        let slot = slots.m_Map.entry(key.clone()).or_insert_with(|| Arc::new(CSlot { m_Key: key.clone(), m_LockCounter: Mutex::new(0), m_Value: Mutex::new(None) })).clone();
        slot.x_add();
        slots.m_RemoveList.retain(|x| x != key);
        CLock { m_Cache: self.clone(), m_Slot: slot }
    }
}

impl CSlot {
    fn x_add(&self) {
        *self.m_LockCounter.lock().unwrap_or_else(|e| e.into_inner()) += 1;
    }

    /// Whether nothing uses it any more
    fn x_remove(&self) -> bool {
        let mut counter = self.m_LockCounter.lock().unwrap_or_else(|e| e.into_inner());
        *counter -= 1;
        *counter == 0
    }
}

impl Clone for CLock {
    fn clone(&self) -> Self {
        self.m_Slot.x_add();
        CLock { m_Cache: self.m_Cache.clone(), m_Slot: self.m_Slot.clone() }
    }
}

impl Drop for CLock {
    fn drop(&mut self) {
        let mut removed = vec![];
        let mut slots = self.m_Cache.x_slots();
        if self.m_Slot.x_remove() {
            slots.m_RemoveList.push(self.m_Slot.m_Key.clone());
            while slots.m_RemoveList.len() > self.m_Cache.m_SizeLimit {
                let key = slots.m_RemoveList.remove(0);
                removed.extend(slots.m_Map.remove(&key));
            }
        }
        drop(slots);
        drop(removed);
    }
}

/// `TFileLock`; files that are given have no lock
#[derive(Clone)]
struct TFileLock(Arc<CCSRAFileInfo>, Option<CLock>);
/// `TRefLock`: the id of the sequence is all that `CCSRARefSeqInfo` has besides alignments
struct TRefLock(CSeq_id_Handle, TFileLock);

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum EBlobType {
    /// refseq itself
    eBlobType_refseq,
    /// short reads
    eBlobType_reads,
}
use EBlobType::*;

/// Blob is a reference sequence or a read
struct CCSRABlobId {
    m_BlobType: EBlobType,
    m_RefIdType: ERefIdType,
    /// cSRA file name or SRR accession
    m_File: string,
    /// Ref Seq-id for annot and refseq blobs
    m_SeqId: Option<CSeq_id_Handle>,
    /// First spot id for reads blobs
    m_FirstSpotId: TVDBRowId,
    /// holds the file
    _m_FileLock: Option<CLock>,
}

impl CBlobId for CCSRABlobId {
    fn to_string(&self) -> string {
        let prefix = if self.m_BlobType == eBlobType_refseq { "refseq|" } else { "reads|" };
        let id_type = if self.m_RefIdType == eRefId_gnl_NAME { "gnl|" } else { "id|" };
        let id = self.m_SeqId.as_ref().map_or_else(|| self.m_FirstSpotId.to_string().into_bytes(), |x| x.get_seq_id().as_fasta_string());
        STR!(prefix, id_type, &self.m_File, "|||", id)
    }

    fn compare(&self, id: &dyn CBlobId) -> Ordering {
        let csra2 = id.as_any().downcast_ref::<Self>().expect("an id of the same loader");
        let key = |x: &Self| (x.m_RefIdType, x.m_BlobType, x.m_FirstSpotId);
        self.m_File.cmp(&csra2.m_File).then_with(|| key(self).cmp(&key(csra2))).then_with(|| self.m_SeqId.cmp(&csra2.m_SeqId))
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// The tag of a general id in the database SRA
fn s_get_sra_tag(idh: &CSeq_id_Handle) -> Option<&string> {
    match idh.get_seq_id() {
        CSeq_id::e_General(CDbtag { db, tag: CObject_id::e_Str(str) }) if db.eq_ignore_ascii_case(b"SRA") => Some(str),
        _ => None,
    }
}

impl CCSRABlobId {
    fn from_ref(ref_: TRefLock) -> TBlobId {
        let TRefLock(id, TFileLock(file, lock)) = ref_;
        Arc::new(CCSRABlobId { m_BlobType: eBlobType_refseq, m_RefIdType: file.m_RefIdType, m_File: file.m_CSRAName.clone(), m_SeqId: Some(id), m_FirstSpotId: 0, _m_FileLock: lock })
    }

    /// `GetReadsBlobId`
    fn from_read(file: TFileLock, spot_id: TVDBRowId) -> TBlobId {
        let m_FirstSpotId = (spot_id - 1) / kReadsPerBlob * kReadsPerBlob + 1;
        let TFileLock(file, lock) = file;
        Arc::new(CCSRABlobId { m_BlobType: eBlobType_reads, m_RefIdType: file.m_RefIdType, m_File: file.m_CSRAName.clone(), m_SeqId: None, m_FirstSpotId, _m_FileLock: lock })
    }

    /// `ParseReadId`: the length of the accession, the spot and the read of `<accession>.<spot id>.<read id>`
    fn parse_read_id(str: &[u8]) -> Option<(usize, TVDBRowId, u32)> {
        let mut ptr = str.len();
        let mut end = ptr;
        let mut number: u64 = 0;
        let mut number_digit: u64 = 1;
        let mut read_id = None;
        while ptr != 0 {
            ptr -= 1;
            let c = str[ptr];
            if c.is_ascii_digit() {
                // next digit of read id or spot id: check id size
                if number_digit > if read_id.is_none() { kMaxReadId } else { kMaxSpotId } {
                    return None;
                }
                number += (c - b'0') as u64 * number_digit;
                number_digit *= 10;
            } else if c == b'.' {
                // no digits, or leading zero
                if ptr + 1 == end || str.get(ptr + 1) == Some(&b'0') || ptr == end {
                    return None;
                }
                match read_id {
                    None => {
                        // start parsing spot id
                        read_id = Some(number as u32);
                        number = 0;
                        number_digit = 1;
                    }
                    // end of parsing spot id
                    Some(read_id) => return (ptr != 0).then_some((ptr, number as TVDBRowId, read_id)),
                }
                end = ptr;
            } else {
                // bad char
                return None;
            }
        }
        None
    }

    /// `GetGeneralSRAAccLabel`: the accession of `<accession>/<label>`
    fn get_general_sra_acc_label(idh: &CSeq_id_Handle) -> Option<string> {
        let str = s_get_sra_tag(idh)?;
        Some(str[..str.iter().position(|c| *c == b'/')?].to_vec())
    }

    /// `GetGeneralSRAAccReadId`
    fn get_general_sra_acc_read_id(idh: &CSeq_id_Handle) -> Option<(string, TVDBRowId, u32)> {
        let str = s_get_sra_tag(idh)?;
        if str.contains(&b'/') {
            return None;
        }
        let (len, spot_id, read_id) = Self::parse_read_id(str)?;
        Some((str[..len].to_vec(), spot_id, read_id))
    }
}

/// `CCSRAFileInfo`: an open run
struct CCSRAFileInfo {
    m_CSRAName: string,
    m_RefIdType: ERefIdType,
    m_CSRADb: Arc<CCSraDb>,
}

impl CCSRAFileInfo {
    fn new(impl_: &CCSRADataLoader_Impl, csra: &string, ref_id_type: ERefIdType) -> R<Arc<Self>> {
        let id_part = CCSraDb::make_sra_id_part(ePathInId_config, &impl_.m_DirPath, csra)?;
        let db = CCSraDb::new(&impl_.m_Mgr, &CDirEntry::make_path(&impl_.m_DirPath, csra, b""), &id_part, ref_id_type)?;
        Ok(Arc::new(CCSRAFileInfo { m_CSRAName: csra.clone(), m_RefIdType: ref_id_type, m_CSRADb: Arc::new(db) }))
    }

    /// `GetRefSeqInfo`: whether the run has the reference sequence. Only main ids are looked for, but of a run that is opened by
    /// its accession all names are taken, and the error comes later.
    fn has_ref_seq(&self, seq_id: &CSeq_id_Handle) -> bool {
        CCSraRefSeqIterator::all(&self.m_CSRADb).any(|x| x.get_ref_seq_id_handle() == seq_id)
            || CCSRABlobId::get_general_sra_acc_label(seq_id).is_some_and(|srr| srr == self.m_CSRAName)
    }

    /// `CCSRARefSeqInfo::GetRefSeqIterator`, which must be valid for all that is done with it
    fn x_get_ref(&self, id: &CSeq_id_Handle) -> R<CCSraRefSeqIterator> {
        match CCSraRefSeqIterator::new(&self.m_CSRADb, id) {
            Some(it) => Ok(it),
            None => NCBI_THROW!(CSraException, eInvalidState, "CCSraRefSeqIterator is invalid"),
        }
    }

    /// `LoadReadsBlob`
    fn load_reads_blob(&self, blob_id: &CCSRABlobId, tse: &CTSE_Info) -> R<()> {
        let first_spot_id = blob_id.m_FirstSpotId;
        let mut seqs = CBioseq_set::default();
        let mut it = CCSraShortReadIterator::from_spot(&self.m_CSRADb, first_spot_id)?;
        it.set_last_spot_id(first_spot_id + kReadsPerBlob - 1);
        while it.is_valid() {
            seqs.seq_set.push(CSeq_entry::e_Seq(it.get_short_bioseq()?.into()));
            it.next()?;
        }
        tse.set_seq_entry(Arc::new(CSeq_entry::e_Set(seqs.into())))
    }

    /// `CCSRARefSeqInfo::LoadRefSeqMainEntry`
    fn load_ref_seq_main_entry(&self, id: &CSeq_id_Handle, tse: &CTSE_Info) -> R<()> {
        let it = self.x_get_ref(id)?;
        let entry = CSeq_entry::e_Seq(it.get_ref_bioseq()?.into());
        let ref_data_size = it.get_seq_length()?;
        let chunk_size = self.m_CSRADb.get_row_size() * kChunkSeqDataMul;
        tse.set_seq_entry(Arc::new(entry))?;

        // create chunks with sequence data
        let split_info = tse.get_split_info()?;
        let mut i = 0;
        while i * chunk_size < ref_data_size {
            let start = i * chunk_size;
            let mut chunk = CTSE_Chunk_Info::new(i as i32);
            chunk.x_add_seq_data(vec![(id.clone(), TSeqRange::new(start, start.saturating_add(chunk_size).min(ref_data_size) - 1))]);
            split_info.add_chunk(Arc::new(chunk))?;
            i += 1;
        }
        Ok(())
    }

    /// `CCSRARefSeqInfo::LoadRefSeqChunk`
    fn load_ref_seq_chunk(&self, id: &CSeq_id_Handle, chunk_info: &CTSE_Chunk_Info) -> R<()> {
        let chunk_data_size = self.m_CSRADb.get_row_size() * kChunkSeqDataMul;
        let start = chunk_info.get_chunk_id() as TSeqPos * chunk_data_size;
        let data = self.x_get_ref(id)?.get_ref_literals(start..start.saturating_add(chunk_data_size), true)?;
        chunk_info.x_load_sequence(&(Some(id.clone()), 0), start, data)?;
        chunk_info.set_loaded()
    }
}

pub(super) struct CCSRADataLoader_Impl {
    m_Mgr: CVDBMgr,
    m_DirPath: string,
    m_RetryCount: i32,
    m_FixedFiles: BTreeMap<string, Arc<CCSRAFileInfo>>,
    m_SRRFiles: Arc<CCacheWithLock>,
}

impl CCSRADataLoader_Impl {
    pub(super) fn new(params: &SLoaderParams) -> R<Self> {
        let gc_size = g_get_config_string("CSRA_LOADER", "GC_SIZE", "CSRA_LOADER_GC_SIZE", "100").iter().try_fold(0usize, |n, c| c.is_ascii_digit().then(|| n * 10 + (c - b'0') as usize));
        let mut r = CCSRADataLoader_Impl {
            m_Mgr: CVDBMgr::new()?,
            m_DirPath: params.m_DirPath.clone(),
            m_RetryCount: get_param_int("CSRA_LOADER", "RETRY_COUNT", "", 3)?,
            m_FixedFiles: BTreeMap::new(),
            m_SRRFiles: Arc::new(CCacheWithLock { m_Slots: Mutex::default(), m_SizeLimit: gc_size.unwrap_or(100) }),
        };
        if params.m_CSRAFiles.is_empty() && !r.m_DirPath.is_empty() {
            r.m_DirPath.clear();
            r.add_csra_file(&params.m_DirPath)?;
        }
        for it in &params.m_CSRAFiles {
            r.add_csra_file(it)?;
        }
        Ok(r)
    }

    /// `CallWithRetry`
    fn call_with_retry<T>(&self, name: &str, mut call: impl FnMut() -> R<T>) -> R<T> {
        for t in 1..self.m_RetryCount {
            match call() {
                Ok(r) => return Ok(r),
                Err(exc) if exc.is_a("CBlobStateException") => return Err(exc),
                Err(exc) => {
                    let msg = STR!("CCSRADataLoader::", name, "() try ", t.to_string(), " exception: ");
                    log_post_exception_x(0, 0, eDiag_Warning, &msg, &exc);
                }
            }
            if t >= 2 {
                log_post(eDiag_Warning, b"CCSRADataLoader: waiting 1s before retry");
                std::thread::sleep(Duration::from_secs(1));
            }
        }
        call()
    }

    /// `AddCSRAFile`
    fn add_csra_file(&mut self, csra: &string) -> R<()> {
        let file = self.call_with_retry("AddCSRAFile", || CCSRAFileInfo::new(self, csra, eRefId_SEQ_ID))?;
        self.m_FixedFiles.insert(csra.clone(), file);
        Ok(())
    }

    /// `GetSRRFile`
    fn get_srr_file(&self, acc: &string) -> R<Option<TFileLock>> {
        if !self.m_FixedFiles.is_empty() {
            // no dynamic SRR accessions
            return Ok(None);
        }
        let lock = self.m_SRRFiles.get_lock(acc);
        let slot = lock.m_Slot.clone();
        let mut value = slot.m_Value.lock().unwrap_or_else(|e| e.into_inner());
        let file = match &*value {
            Some(file) => file.clone(),
            None => match CCSRAFileInfo::new(self, acc, eRefId_gnl_NAME) {
                Ok(file) => value.insert(file).clone(),
                // no such SRA table
                Err(exc) if [CSraException::eNotFoundDb, CSraException::eProtectedDb].iter().any(|code| exc.is("CSraException", *code)) => return Ok(None),
                // problem in VDB or WGS reader
                Err(exc) => return Err(exc),
            },
        };
        Ok(Some(TFileLock(file, Some(lock))))
    }

    /// `GetRefSeqInfo`
    fn get_ref_seq_info(&self, idh: &CSeq_id_Handle) -> R<Option<TRefLock>> {
        if let Some(acc) = CCSRABlobId::get_general_sra_acc_label(idh) {
            return Ok(self.get_srr_file(&acc)?.filter(|file| file.0.has_ref_seq(idh)).map(|file| TRefLock(idh.clone(), file)));
        }
        let mut ret: Option<TRefLock> = None;
        for it in self.m_FixedFiles.values().filter(|x| x.has_ref_seq(idh)) {
            if let Some(TRefLock(_, file)) = &ret {
                let msg = STR!("CCSRADataLoader::GetRefSeqInfo: Seq-id ", idh.get_seq_id().as_fasta_string(), " appears in two files: ", &file.0.m_CSRAName, " & ", &it.m_CSRAName);
                err_post_x(cSRALoader, 1, eDiag_Error, &msg);
                continue;
            }
            ret = Some(TRefLock(idh.clone(), TFileLock(it.clone(), None)));
        }
        Ok(ret)
    }

    /// `GetReadsFileInfo`: the run with the read, and the numbers of its spot and of the read
    fn get_reads_file_info(&self, idh: &CSeq_id_Handle) -> R<Option<(TFileLock, TVDBRowId, u32)>> {
        let Some((acc, spot_id, read_id)) = CCSRABlobId::get_general_sra_acc_read_id(idh) else { return Ok(None) };
        let mut ret: Option<TFileLock> = None;
        for it in self.m_FixedFiles.values().filter(|x| *x.m_CSRADb.get_sra_id_part() == acc) {
            if let Some(file) = &ret {
                let msg = STR!("CCSRADataLoader::GetReadsFileInfo: Seq-id ", idh.get_seq_id().as_fasta_string(), " appears in two files: ", &it.m_CSRAName, " & ", &file.0.m_CSRAName);
                err_post_x(cSRALoader, 2, eDiag_Error, &msg);
                return Ok(None);
            }
            ret = Some(TFileLock(it.clone(), None));
        }
        if ret.is_none() {
            ret = self.get_srr_file(&acc)?;
        }
        let Some(ret) = ret else { return Ok(None) };
        // IsValidReadId
        if !CCSraShortReadIterator::from_read(&ret.0.m_CSRADb, spot_id, read_id)?.is_valid() {
            return Ok(None);
        }
        Ok(Some((ret, spot_id, read_id)))
    }

    /// `GetFileInfo`
    fn get_file_info(&self, blob_id: &CCSRABlobId) -> R<TFileLock> {
        let file = if blob_id.m_RefIdType == eRefId_SEQ_ID { self.m_FixedFiles.get(&blob_id.m_File).map(|x| TFileLock(x.clone(), None)) } else { self.get_srr_file(&blob_id.m_File)? };
        match file {
            Some(file) => Ok(file),
            // a null pointer in the original
            None => NCBI_THROW!(CSraException, eNotFoundDb, STR!("Cannot open VDB: ", &blob_id.m_File)),
        }
    }

    /// `GetBlobIdOnce`
    fn has_blob_id(&self, idh: &CSeq_id_Handle) -> R<bool> {
        Ok(self.get_ref_seq_info(idh)?.is_some() || self.get_reads_file_info(idh)?.is_some())
    }

    /// `GetRecords` with a choice that needs only the sequence
    pub(super) fn get_records(&self, data_source: &CDataSource, idh: &CSeq_id_Handle) -> R<Vec<Arc<CTSE_Info>>> {
        self.call_with_retry("GetRecords", || {
            // return blob with sequence
            if let Some(ref_) = self.get_ref_seq_info(idh)? {
                // the sequence is only for ids that have no other source
                if (!self.m_FixedFiles.is_empty() && matches!(idh.get_seq_id(), CSeq_id::e_Local(_))) || ref_.1.0.m_RefIdType == eRefId_gnl_NAME {
                    return Ok(vec![self.get_blob_by_id(data_source, &CCSRABlobId::from_ref(ref_))?]);
                }
                return Ok(vec![]);
            }
            if let Some((file, spot_id, _)) = self.get_reads_file_info(idh)? {
                return Ok(vec![self.get_blob_by_id(data_source, &CCSRABlobId::from_read(file, spot_id))?]);
            }
            Ok(vec![])
        })
    }

    /// `GetBlobById`
    fn get_blob_by_id(&self, data_source: &CDataSource, blob_id: &TBlobId) -> R<Arc<CTSE_Info>> {
        self.call_with_retry("GetBlobById", || {
            let mut load_lock: CTSE_LoadLock = data_source.get_tse_load_lock(blob_id)?;
            if !load_lock.is_loaded() {
                self.load_blob(s_get_blob_id(blob_id), load_lock.get_tse_info())?;
                load_lock.set_loaded();
            }
            Ok(load_lock.get_tse_info().clone())
        })
    }

    fn load_blob(&self, blob_id: &CCSRABlobId, tse: &CTSE_Info) -> R<()> {
        let file_info = self.get_file_info(blob_id)?;
        match &blob_id.m_SeqId {
            Some(id) => file_info.0.load_ref_seq_main_entry(id, tse),
            None => file_info.0.load_reads_blob(blob_id, tse),
        }
    }

    /// `GetChunk`
    pub(super) fn get_chunk(&self, chunk_info: &CTSE_Chunk_Info) -> R<()> {
        let tse = chunk_info.get_split_info().get_tse_info();
        let blob_id = s_get_blob_id(tse.get_blob_id().expect("an entry of this loader"));
        self.call_with_retry("GetChunk", || {
            let file_info = self.get_file_info(blob_id)?;
            // reads have no chunks
            blob_id.m_SeqId.as_ref().map_or(Ok(()), |id| file_info.0.load_ref_seq_chunk(id, chunk_info))
        })
    }

    /// `GetRefSeqIterator`
    fn get_ref_seq_iterator(&self, idh: &CSeq_id_Handle) -> R<Option<CCSraRefSeqIterator>> {
        Ok(self.get_ref_seq_info(idh)?.and_then(|info| CCSraRefSeqIterator::new(&info.1.0.m_CSRADb, idh)))
    }

    pub(super) fn get_ids(&self, idh: &CSeq_id_Handle) -> R<Vec<CSeq_id>> {
        self.call_with_retry("GetIds", || {
            if let Some(iter) = self.get_ref_seq_iterator(idh)? {
                return Ok(iter.get_ref_seq_ids().to_vec());
            }
            Ok(if self.get_reads_file_info(idh)?.is_some() { vec![idh.get_seq_id().clone()] } else { vec![] })
        })
    }

    pub(super) fn get_acc_ver(&self, idh: &CSeq_id_Handle) -> R<SAccVerFound> {
        self.call_with_retry("GetAccVer", || {
            if let Some(iter) = self.get_ref_seq_iterator(idh)? {
                return Ok(SAccVerFound { sequence_found: true, acc_ver: iter.get_ref_seq_ids().iter().find(|id| id.get_textseq_id().is_some()).cloned() });
            }
            Ok(SAccVerFound { sequence_found: self.get_reads_file_info(idh)?.is_some(), acc_ver: None })
        })
    }

    pub(super) fn get_gi(&self, idh: &CSeq_id_Handle) -> R<SGiFound> {
        self.call_with_retry("GetGi", || {
            if let Some(iter) = self.get_ref_seq_iterator(idh)? {
                let gi = iter.get_ref_seq_ids().iter().find_map(|id| if let CSeq_id::e_Gi(gi) = id { Some(*gi) } else { None });
                return Ok(SGiFound { sequence_found: true, gi: gi.unwrap_or_default() });
            }
            Ok(SGiFound { sequence_found: self.get_reads_file_info(idh)?.is_some(), ..Default::default() })
        })
    }

    pub(super) fn get_tax_id(&self, idh: &CSeq_id_Handle) -> R<TTaxId> {
        // the taxid is not defined, or the sequence is unknown
        self.call_with_retry("GetTaxId", || Ok(if self.has_blob_id(idh)? { 0 } else { INVALID_TAX_ID }))
    }

    pub(super) fn get_sequence_length(&self, idh: &CSeq_id_Handle) -> R<TSeqPos> {
        self.call_with_retry("GetSequenceLength", || {
            if let Some(iter) = self.get_ref_seq_iterator(idh)? {
                return iter.get_seq_length();
            }
            if let Some((file, spot_id, read_id)) = self.get_reads_file_info(idh)? {
                let iter = CCSraShortReadIterator::from_read(&file.0.m_CSRADb, spot_id, read_id)?;
                if iter.is_valid() {
                    return iter.get_short_len();
                }
            }
            Ok(kInvalidSeqPos)
        })
    }

    pub(super) fn get_sequence_type(&self, idh: &CSeq_id_Handle) -> R<STypeFound> {
        self.call_with_retry("GetSequenceType", || Ok(if self.has_blob_id(idh)? { STypeFound { sequence_found: true, type_: CSeq_inst::eMol_na } } else { STypeFound::default() }))
    }
}

fn s_get_blob_id(blob_id: &TBlobId) -> &CCSRABlobId {
    blob_id.as_any().downcast_ref::<CCSRABlobId>().expect("an id of this loader")
}
