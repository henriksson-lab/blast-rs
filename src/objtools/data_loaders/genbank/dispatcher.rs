//! objtools/data_loaders/genbank/dispatcher: gives requests to the readers, and repeats them after errors.
//!
//! Left out: writers, statistics (`GENBANK_READER_STATS`), and the commands that no part of BLAST uses (labels, hashes, states,
//! many ids at once).
use super::blob_id::*;
use super::reader::{CReader, CReaderBase, TBlobChunkIds};
use super::request_result::*;
use crate::corelib::ncbi_param::get_param_bool;
use crate::corelib::ncbidiag::{eDiag_Info, eDiag_Warning, log_post_exception_x, log_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::CSeq_id;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objmgr::annot_selector::SAnnotSelector;
use crate::objmgr::objmgr_exception::CLoaderException;
use crate::{NCBI_THROW, STR};
use std::sync::Arc;

/// `NCBI_ERRCODE_X` of `Objtools_Rd_Disp`
const NCBI_ERRCODE_Objtools_Rd_Disp: i32 = 1413;

fn s_allow_incomplete_commands() -> Result<bool, CException> {
    get_param_bool("GENBANK", "ALLOW_INCOMPLETE_COMMANDS", "GENBANK_ALLOW_INCOMPLETE_COMMANDS", false)
}

pub type TLevel = usize;
type R<T> = Result<T, CException>;

#[derive(Default)]
pub struct CReadDispatcher {
    /// sorted by level
    m_Readers: Vec<(TLevel, Arc<dyn CReader>)>,
}

/// `CReadDispatcherCommand`
trait CReadDispatcherCommand {
    fn is_done(&mut self) -> R<bool>;
    /// return false if it doesn't make sense to repeat
    fn execute(&mut self, reader: &dyn CReader) -> R<bool>;
    fn may_be_skipped(&self) -> bool {
        false
    }
    fn get_err_msg(&self) -> R<string>;
}

/// The commands for something of a sequence, which has a lock of its own
macro_rules! COMMAND_LOAD_SEQ_ID {
    ($class:ident, $lock:ident, $load:ident, $name:literal, $skip:literal) => {
        struct $class<'r> {
            m_Result: &'r CReaderRequestResult<'r>,
            m_Key: CSeq_id_Handle,
            m_Lock: $lock,
        }

        impl CReadDispatcherCommand for $class<'_> {
            fn is_done(&mut self) -> R<bool> {
                Ok(self.m_Lock.is_loaded())
            }
            fn execute(&mut self, reader: &dyn CReader) -> R<bool> {
                reader.$load(self.m_Result, &self.m_Key)
            }
            fn may_be_skipped(&self) -> bool {
                $skip
            }
            fn get_err_msg(&self) -> R<string> {
                Ok(STR!($name, "(", s_as_string(&self.m_Key), "): data not found"))
            }
        }

        impl CReadDispatcher {
            pub fn $load<'r>(&self, m_Result: &'r CReaderRequestResult<'r>, seq_id: &CSeq_id_Handle) -> R<()> {
                self.process(&mut $class { m_Result, m_Key: seq_id.clone(), m_Lock: $lock::new(m_Result, seq_id) }, None)
            }
        }
    };
}

/// `CSeq_id_Handle::AsString`
pub(super) fn s_as_string(id: &CSeq_id_Handle) -> string {
    id.get_seq_id().as_fasta_string()
}

COMMAND_LOAD_SEQ_ID!(CCommandLoadSeq_idSeq_ids, CLoadLockSeqIds, load_seq_id_seq_ids, "LoadSeq_idSeq_ids", false);
COMMAND_LOAD_SEQ_ID!(CCommandLoadSeq_idGi, CLoadLockGi, load_seq_id_gi, "LoadSeq_idGi", false);
COMMAND_LOAD_SEQ_ID!(CCommandLoadSeq_idAccVer, CLoadLockAcc, load_seq_id_acc_ver, "LoadSeq_idAccVer", false);
COMMAND_LOAD_SEQ_ID!(CCommandLoadSeq_idTaxId, CLoadLockTaxId, load_seq_id_tax_id, "LoadSeq_idTaxId", true);
COMMAND_LOAD_SEQ_ID!(CCommandLoadSequenceLength, CLoadLockLength, load_sequence_length, "LoadSequenceLength", true);
COMMAND_LOAD_SEQ_ID!(CCommandLoadSequenceType, CLoadLockType, load_sequence_type, "LoadSequenceType", true);

fn s_blob_ids_loaded(ids: &CLoadLockBlobIds, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> bool {
    if ids.is_loaded() {
        return true;
    }
    if let Some(seq_ids) = CLoadLockSeqIds::if_loaded(result, seq_id)
        && !seq_ids.get_data().is_found()
    {
        // mark blob-ids as absent too
        ids.set_no_blob_ids(seq_ids.get_data().get_state());
        return true;
    }
    false
}

struct CCommandLoadSeq_idBlob_ids<'r> {
    m_Result: &'r CReaderRequestResult<'r>,
    m_Key: CSeq_id_Handle,
    m_Selector: Option<&'r SAnnotSelector>,
    m_Lock: CLoadLockBlobIds,
}

impl CReadDispatcherCommand for CCommandLoadSeq_idBlob_ids<'_> {
    fn is_done(&mut self) -> R<bool> {
        Ok(s_blob_ids_loaded(&self.m_Lock, self.m_Result, &self.m_Key))
    }
    fn execute(&mut self, reader: &dyn CReader) -> R<bool> {
        reader.load_seq_id_blob_ids(self.m_Result, &self.m_Key, self.m_Selector)
    }
    fn get_err_msg(&self) -> R<string> {
        Ok(STR!("LoadSeq_idBlob_ids(", s_as_string(&self.m_Key), "): data not found"))
    }
}

const kMaxErrorSeqIds: usize = 100;

fn sx_error_seq_ids<'k>(result: &CReaderRequestResult, keys: impl IntoIterator<Item = &'k CBlob_id>) -> R<string> {
    let mut ret = b"; seq-ids: { ".to_vec();
    if let Some(id) = result.get_requested_id() {
        ret.extend(s_as_string(id));
    } else {
        let mut total = 0;
        for key in keys {
            let lock = result.m_Loader.get_tse_load_lock(key)?;
            let mut cnt = 0;
            for id in lock.get_tse_info().get_bioseqs_ids() {
                total += 1;
                if total > kMaxErrorSeqIds {
                    continue;
                }
                if cnt > 0 {
                    ret.extend(b", ");
                }
                cnt += 1;
                ret.extend(s_as_string(&id));
            }
        }
        if total == 0 {
            return Ok(string::new());
        }
        if total > kMaxErrorSeqIds {
            ret.extend(format!(", ... (+{} more)", total - kMaxErrorSeqIds).bytes());
        }
    }
    ret.extend(b" }");
    Ok(ret)
}

/// The commands for something of an entry
macro_rules! COMMAND_LOAD_BLOB_INFO {
    ($class:ident, $lock:ident, $load:ident) => {
        struct $class<'r> {
            m_Result: &'r CReaderRequestResult<'r>,
            m_Key: CBlob_id,
            m_Lock: $lock,
        }

        impl CReadDispatcherCommand for $class<'_> {
            fn is_done(&mut self) -> R<bool> {
                Ok(self.m_Lock.is_loaded())
            }
            fn execute(&mut self, reader: &dyn CReader) -> R<bool> {
                reader.$load(self.m_Result, &self.m_Key)
            }
            fn get_err_msg(&self) -> R<string> {
                Ok(STR!("LoadBlobVersion(", self.m_Key.to_string(), ")", sx_error_seq_ids(self.m_Result, [&self.m_Key])?, ": data not found"))
            }
        }

        impl CReadDispatcher {
            pub fn $load<'r>(&self, m_Result: &'r CReaderRequestResult<'r>, blob_id: &CBlob_id, asking_reader: Option<&dyn CReader>) -> R<()> {
                self.process(&mut $class { m_Result, m_Key: blob_id.clone(), m_Lock: $lock::new(m_Result, blob_id) }, asking_reader)
            }
        }
    };
}

COMMAND_LOAD_BLOB_INFO!(CCommandLoadBlobState, CLoadLockBlobState, load_blob_state);
COMMAND_LOAD_BLOB_INFO!(CCommandLoadBlobVersion, CLoadLockBlobVersion, load_blob_version);

fn s_all_blobs_are_loaded(result: &CReaderRequestResult, blobs: &CLoadLockBlobIds, mask: TContentsMask) -> bool {
    debug_assert!(blobs.is_loaded());
    blobs.get_data().get().iter().all(|info| !info.matches(mask) || CLoadLockBlob::new(result, info.get_blob_id()).is_loaded_blob())
}

struct CCommandLoadBlobs<'r> {
    m_Result: &'r CReaderRequestResult<'r>,
    m_Ids: &'r CLoadLockBlobIds,
    m_Mask: TContentsMask,
    m_Selector: Option<&'r SAnnotSelector>,
}

impl CReadDispatcherCommand for CCommandLoadBlobs<'_> {
    fn is_done(&mut self) -> R<bool> {
        Ok(s_all_blobs_are_loaded(self.m_Result, self.m_Ids, self.m_Mask))
    }
    fn execute(&mut self, reader: &dyn CReader) -> R<bool> {
        reader.load_blobs(self.m_Result, self.m_Ids, self.m_Mask, self.m_Selector)
    }
    fn get_err_msg(&self) -> R<string> {
        Ok(b"LoadBlobs(CLoadInfoBlob_ids): data not found".to_vec())
    }
}

struct CCommandLoadSeq_idBlobs<'r> {
    m_Result: &'r CReaderRequestResult<'r>,
    m_Key: CSeq_id_Handle,
    m_Ids: CLoadLockBlobIds,
    m_Mask: TContentsMask,
    m_Selector: Option<&'r SAnnotSelector>,
}

impl CReadDispatcherCommand for CCommandLoadSeq_idBlobs<'_> {
    fn is_done(&mut self) -> R<bool> {
        Ok(s_blob_ids_loaded(&self.m_Ids, self.m_Result, &self.m_Key) && s_all_blobs_are_loaded(self.m_Result, &self.m_Ids, self.m_Mask))
    }
    fn execute(&mut self, reader: &dyn CReader) -> R<bool> {
        reader.load_blobs_of_id(self.m_Result, &self.m_Key, self.m_Mask, self.m_Selector)
    }
    fn get_err_msg(&self) -> R<string> {
        Ok(STR!("LoadBlobs(", s_as_string(&self.m_Key), "): data not found"))
    }
}

struct CCommandLoadBlob<'r> {
    m_Result: &'r CReaderRequestResult<'r>,
    m_Key: CBlob_id,
    m_Lock: CLoadLockBlob<'r>,
    m_BlobInfo: Option<&'r CBlob_Info>,
}

impl CReadDispatcherCommand for CCommandLoadBlob<'_> {
    fn is_done(&mut self) -> R<bool> {
        Ok(self.m_Lock.is_loaded_blob())
    }
    fn execute(&mut self, reader: &dyn CReader) -> R<bool> {
        match self.m_BlobInfo {
            Some(info) => reader.load_blob_info(self.m_Result, info),
            None => reader.load_blob(self.m_Result, &self.m_Key),
        }
    }
    fn get_err_msg(&self) -> R<string> {
        Ok(STR!("LoadBlob(", self.m_Key.to_string(), ")", sx_error_seq_ids(self.m_Result, [&self.m_Key])?, ": data not found"))
    }
}

struct CCommandLoadChunk<'r> {
    m_Result: &'r CReaderRequestResult<'r>,
    m_Key: CBlob_id,
    m_Lock: CLoadLockBlob<'r>,
    m_ChunkId: TChunkId,
}

impl CReadDispatcherCommand for CCommandLoadChunk<'_> {
    fn is_done(&mut self) -> R<bool> {
        Ok(self.m_Lock.is_loaded_chunk())
    }
    fn execute(&mut self, reader: &dyn CReader) -> R<bool> {
        reader.load_chunk(self.m_Result, &self.m_Key, self.m_ChunkId)
    }
    fn get_err_msg(&self) -> R<string> {
        let ids = sx_error_seq_ids(self.m_Result, [&self.m_Key])?;
        Ok(STR!("LoadChunk(", self.m_Key.to_string(), format!(", {})", self.m_ChunkId), ids, ": data not found"))
    }
}

struct CCommandLoadBlobChunks<'r> {
    m_Result: &'r CReaderRequestResult<'r>,
    m_Key: &'r TBlobChunkIds,
    m_Lock: Vec<CLoadLockBlob<'r>>,
}

impl CReadDispatcherCommand for CCommandLoadBlobChunks<'_> {
    fn is_done(&mut self) -> R<bool> {
        for (key, lock) in self.m_Key.iter().zip(&self.m_Lock) {
            for chunk in &key.1 {
                if !lock.is_loaded_chunk_id(*chunk)? {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
    fn execute(&mut self, reader: &dyn CReader) -> R<bool> {
        reader.load_blob_chunks(self.m_Result, self.m_Key)
    }
    fn get_err_msg(&self) -> R<string> {
        let mut str = b"LoadChunks(".to_vec();
        let mut blob_cnt = 0;
        for (key, lock) in self.m_Key.iter().zip(&self.m_Lock) {
            let mut chunk_cnt = 0;
            for chunk in &key.1 {
                if !lock.is_loaded_chunk_id(*chunk)? {
                    if chunk_cnt > 0 {
                        str.push(b',');
                    } else {
                        if blob_cnt > 0 {
                            str.extend(b", ");
                        }
                        blob_cnt += 1;
                        str.extend(STR!("(", key.0.to_string(), "; chunks: {"));
                    }
                    chunk_cnt += 1;
                    str.extend(format!(" {chunk}").bytes());
                }
            }
            if chunk_cnt > 0 {
                str.extend(b"})");
            }
        }
        Ok(STR!(str, sx_error_seq_ids(self.m_Result, self.m_Key.iter().map(|x| &x.0))?, ": data not found"))
    }
}

struct CCommandLoadBlobSet<'r> {
    m_Result: &'r CReaderRequestResult<'r>,
    m_Ids: &'r [CSeq_id_Handle],
}

impl CReadDispatcherCommand for CCommandLoadBlobSet<'_> {
    fn is_done(&mut self) -> R<bool> {
        Ok(self.m_Ids.iter().all(|id| {
            let blob_ids = CLoadLockBlobIds::new(self.m_Result, id);
            s_blob_ids_loaded(&blob_ids, self.m_Result, id) && s_all_blobs_are_loaded(self.m_Result, &blob_ids, fBlobHasCore)
        }))
    }
    fn execute(&mut self, reader: &dyn CReader) -> R<bool> {
        reader.load_blob_set(self.m_Result, self.m_Ids)
    }
    fn get_err_msg(&self) -> R<string> {
        Ok(STR!(format!("LoadBlobSet({} ids): data not found", self.m_Ids.len())))
    }
}

impl CReadDispatcher {
    /// `InsertReader`
    pub fn insert_reader(&mut self, level: TLevel, reader: Arc<dyn CReader>) {
        match self.m_Readers.binary_search_by_key(&level, |x| x.0) {
            Ok(i) => self.m_Readers[i].1 = reader,
            Err(i) => self.m_Readers.insert(i, (level, reader)),
        }
    }

    pub fn check_readers(&self) -> R<()> {
        if self.m_Readers.is_empty() {
            NCBI_THROW!(CLoaderException, eLoaderFailed, "no reader loaded");
        }
        Ok(())
    }

    pub fn cannot_process(sih: &CSeq_id_Handle) -> bool {
        match sih.get_seq_id() {
            CSeq_id::e_not_set | CSeq_id::e_Local(_) => true,
            CSeq_id::e_General(dbtag) => dbtag.db.eq_ignore_ascii_case(b"SRA"),
            _ => false,
        }
    }

    fn process(&self, command: &mut dyn CReadDispatcherCommand, asking_reader: Option<&dyn CReader>) -> R<()> {
        self.check_readers()?;

        if command.is_done()? {
            return Ok(());
        }

        let mut asking_reader = asking_reader;
        for (_, reader) in &self.m_Readers {
            let reader = &**reader;
            if let Some(asking) = asking_reader {
                // skip all readers before the asking one
                if std::ptr::addr_eq(asking, reader) {
                    asking_reader = None;
                }
                continue;
            }

            let base: &CReaderBase = reader.base();
            let mut retry_count = 0;
            let max_retry_count = base.get_retry_count();
            loop {
                retry_count += 1;
                match command.execute(reader) {
                    Ok(true) => {}
                    Ok(false) => retry_count = i32::MAX,
                    Err(exc) => {
                        let is_loader = exc.is_a("CLoaderException");
                        let mut post = |subcode, exc: &CException| log_post_exception_x(NCBI_ERRCODE_Objtools_Rd_Disp, subcode, eDiag_Warning, b"CReadDispatcher: Exception: ", exc);
                        if is_loader && exc.is("CLoaderException", CLoaderException::eRepeatAgain) {
                            // no actual error, just restart
                            retry_count -= 1;
                            log_post_x(NCBI_ERRCODE_Objtools_Rd_Disp, 10, eDiag_Info, b"CReadDispatcher: connection reopened due to inactivity timeout");
                        } else if is_loader && exc.is("CLoaderException", CLoaderException::eNoConnection) {
                            post(1, &exc);
                            retry_count = i32::MAX;
                        } else {
                            if retry_count >= max_retry_count && !command.may_be_skipped() && !reader.may_be_skipped_on_errors() {
                                return Err(exc);
                            }
                            post(if is_loader { 2 } else { 3 }, &exc);
                        }
                    }
                }
                if command.is_done()? {
                    return Ok(());
                }
                if retry_count >= max_retry_count {
                    break;
                }
            }
            if !command.may_be_skipped() && !reader.may_be_skipped_on_errors() && !s_allow_incomplete_commands()? {
                NCBI_THROW!(CLoaderException, eLoaderFailed, command.get_err_msg()?);
            }
        }

        if !command.may_be_skipped() && !s_allow_incomplete_commands()? {
            NCBI_THROW!(CLoaderException, eLoaderFailed, command.get_err_msg()?);
        }
        Ok(())
    }

    pub fn load_seq_id_blob_ids<'r>(&self, m_Result: &'r CReaderRequestResult<'r>, seq_id: &CSeq_id_Handle, sel: Option<&'r SAnnotSelector>) -> R<()> {
        self.process(&mut CCommandLoadSeq_idBlob_ids { m_Result, m_Key: seq_id.clone(), m_Selector: sel, m_Lock: CLoadLockBlobIds::new(m_Result, seq_id) }, None)
    }

    /// `LoadBlobs(result, seq_id, mask, sel)`
    pub fn load_blobs_of_id<'r>(&self, m_Result: &'r CReaderRequestResult<'r>, seq_id: &CSeq_id_Handle, mask: TContentsMask, sel: Option<&'r SAnnotSelector>) -> R<()> {
        let m_Ids = CLoadLockBlobIds::new(m_Result, seq_id);
        self.process(&mut CCommandLoadSeq_idBlobs { m_Result, m_Key: seq_id.clone(), m_Ids, m_Mask: mask, m_Selector: sel }, None)
    }

    pub fn load_blobs<'r>(&self, m_Result: &'r CReaderRequestResult<'r>, blobs: &'r CLoadLockBlobIds, mask: TContentsMask, sel: Option<&'r SAnnotSelector>) -> R<()> {
        self.process(&mut CCommandLoadBlobs { m_Result, m_Ids: blobs, m_Mask: mask, m_Selector: sel }, None)
    }

    pub fn load_blob<'r>(&self, m_Result: &'r CReaderRequestResult<'r>, blob_id: &CBlob_id, blob_info: Option<&'r CBlob_Info>) -> R<()> {
        self.process(&mut CCommandLoadBlob { m_Result, m_Key: blob_id.clone(), m_Lock: CLoadLockBlob::new(m_Result, blob_id), m_BlobInfo: blob_info }, None)
    }

    pub fn load_chunk<'r>(&self, m_Result: &'r CReaderRequestResult<'r>, blob_id: &CBlob_id, chunk_id: TChunkId) -> R<()> {
        let m_Lock = CLoadLockBlob::with_chunk(m_Result, blob_id, chunk_id)?;
        self.process(&mut CCommandLoadChunk { m_Result, m_Key: blob_id.clone(), m_Lock, m_ChunkId: chunk_id }, None)
    }

    /// `LoadChunks(result, chunk_ids)`
    pub fn load_blob_chunks<'r>(&self, m_Result: &'r CReaderRequestResult<'r>, chunk_ids: &'r TBlobChunkIds) -> R<()> {
        let m_Lock = chunk_ids.iter().map(|x| CLoadLockBlob::new(m_Result, &x.0)).collect();
        self.process(&mut CCommandLoadBlobChunks { m_Result, m_Key: chunk_ids, m_Lock }, None)
    }

    pub fn load_blob_set<'r>(&self, m_Result: &'r CReaderRequestResult<'r>, seq_ids: &'r [CSeq_id_Handle]) -> R<()> {
        self.process(&mut CCommandLoadBlobSet { m_Result, m_Ids: seq_ids }, None)
    }
}
