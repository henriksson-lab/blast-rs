//! objtools/data_loaders/genbank/id1/reader_id1: the reader that asks the service ID1, the older one, for data.
//!
//! Left out: the plugin factory, see `gbnative`, output for debugging, failures at random for tests, and the request for an
//! entry without information about it, which nothing calls.
use super::super::blob_id::*;
use super::super::id2::reader_id2::{s_read, s_write};
use super::super::processors::{CProcessor_ID1, CProcessor_ID1_SNP, convert_gi_from_om, offset_all_gis_from_om, offset_all_gis_to_om, try_snp_split};
use super::super::reader::*;
use super::super::reader_id1_base::*;
use super::super::reader_service::{CReaderServiceConnector, SConnInfo};
use super::super::request_result::*;
use crate::connect::ncbi_conn_stream::CConn_IOStream;
use crate::connect::ncbi_connection::conn_set_timeout;
use crate::connect::ncbi_core::{eIO_Close, eIO_ReadWrite};
use crate::connect::ncbi_types::STimeout;
use crate::corelib::ncbi_config::CConfig;
use crate::corelib::ncbi_param::g_get_config_string;
use crate::corelib::ncbidiag::{eDiag_Error, eDiag_Warning, err_post_x, log_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::id1::*;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::{CDbtag, CSeq_id, TGi};
use crate::objmgr::annot_selector::SAnnotSelector;
use crate::objmgr::data_loader::SGiFound;
use crate::objmgr::objmgr_exception::CLoaderException;
use crate::objmgr::tse_info::{fState_confidential, fState_dead, fState_no_data, fState_not_found, fState_other_error, fState_suppress_perm, fState_suppress_temp, fState_withdrawn};
use crate::serial::CInvalidChoiceSelection;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::{Arc, Mutex, MutexGuard};

const DEFAULT_SERVICE: &str = "ID1";
const DEFAULT_NUM_CONN: i32 = 3;
const MAX_MT_CONN: i32 = 5;

type R<T> = Result<T, CException>;

pub struct CId1Reader {
    m_Base: CReaderBase,
    m_Connector: CReaderServiceConnector,
    m_Connections: Mutex<BTreeMap<TConn, Arc<Mutex<SConnInfo>>>>,
}

fn s_lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

/// By name, without case
const sc_SatIndex: [(&str, (TSat, TSubSat)); 13] = [
    ("ANNOT:CDD", (eSat_ANNOT_CDD, eSubSat_CDD)),
    ("ANNOT:EXON", (eSat_ANNOT, eSubSat_Exon)),
    ("ANNOT:HPRD", (eSat_ANNOT, eSubSat_HPRD)),
    ("ANNOT:MGC", (eSat_ANNOT, eSubSat_MGC)),
    ("ANNOT:microRNA", (eSat_ANNOT, eSubSat_microRNA)),
    ("ANNOT:SNP", (eSat_ANNOT, eSubSat_SNP)),
    ("ANNOT:SNP GRAPH", (eSat_ANNOT, eSubSat_SNP_graph)),
    ("ANNOT:STS", (eSat_ANNOT, eSubSat_STS)),
    ("ANNOT:TRNA", (eSat_ANNOT, eSubSat_tRNA)),
    ("ti", (eSat_TRACE, eSubSat_main)),
    ("TR_ASSM_CH", (eSat_TR_ASSM_CH, eSubSat_main)),
    ("TRACE_ASSM", (eSat_TRACE_ASSM, eSubSat_main)),
    ("TRACE_CHGR", (eSat_TRACE_CHGR, eSubSat_main)),
];

fn s_sat_map_find(db: &[u8]) -> Option<(TSat, TSubSat)> {
    sc_SatIndex.iter().find(|x| x.0.as_bytes().eq_ignore_ascii_case(db)).map(|x| x.1)
}

/// `ERR_POST_X_ONCE`
fn s_warn_once() {
    static done: AtomicBool = AtomicBool::new(false);
    if !done.swap(true, Relaxed) {
        err_post_x(NCBI_ERRCODE_Objtools_Reader_Id1, 2, eDiag_Error, b"This app is using OM++ ID1 reader which is being phased out. Please switch to using ID2 or PSG.");
    }
}

impl CId1Reader {
    pub fn new(max_connections: i32) -> Self {
        let reader = Self::x_new(DEFAULT_SERVICE.into());
        s_warn_once();
        // `SetMaximumConnections(max, default_max)`
        reader.set_maximum_connections(if max_connections == 0 { DEFAULT_NUM_CONN } else { max_connections });
        reader
    }

    fn x_new(service_name: string) -> Self {
        CId1Reader { m_Base: CReaderBase::new(), m_Connector: CReaderServiceConnector::new(service_name), m_Connections: Mutex::default() }
    }

    pub fn from_params(conf: CConfig, driver_name: &str) -> R<Self> {
        s_warn_once();
        let mut service_name = conf.get_string("service", b"");
        if service_name.is_empty() {
            service_name = g_get_config_string("GENBANK", "ID1_SERVICE_NAME", "GENBANK_ID1_SERVICE_NAME", "");
        }
        if service_name.is_empty() {
            service_name = g_get_config_string("NCBI", "SERVICE_NAME_ID1", "GENBANK_SERVICE_NAME_ID1", DEFAULT_SERVICE);
        }
        let mut reader = Self::x_new(service_name);
        reader.m_Connector.init_timeouts(conf, driver_name)?;
        let max_connections = reader.m_Base.init_params(conf, driver_name, DEFAULT_NUM_CONN)?;
        reader.set_maximum_connections(max_connections);
        Ok(reader)
    }

    fn x_slot(&self, conn: TConn) -> Arc<Mutex<SConnInfo>> {
        s_lock(&self.m_Connections).entry(conn).or_insert_with(|| Arc::new(Mutex::new(SConnInfo::new()))).clone()
    }

    /// `x_GetConnection`: calls `f` with the stream, which is opened if there is none
    fn x_with_connection<T>(&self, conn: TConn, f: impl FnOnce(&mut CConn_IOStream) -> R<T>) -> R<T> {
        let slot = self.x_slot(conn);
        if s_lock(&slot).m_Stream.is_none() {
            self.open_connection(conn)?;
        }
        f(s_lock(&slot).m_Stream.as_mut().unwrap())
    }

    fn x_conn_description(&self, stream: &CConn_IOStream) -> string {
        self.m_Connector.get_conn_description(stream)
    }

    fn x_failed(&self, exc: CException, what: &str, stream: &CConn_IOStream) -> CException {
        let msg = STR!("failed to ", what, ": ", self.x_conn_description(stream));
        exc.rethrow(file!(), line!(), "CLoaderException", CLoaderException::eConnectionFailed, "eConnectionFailed", msg)
    }

    // `SetAndSave...` of `CReader` that only this reader uses

    fn set_and_save_no_seq_id_seq_ids_from_gi(result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, gi_lock: &CLoadLockGi) {
        // `SetLoadedSeqIdsFromZeroGi`
        CLoadLockSeqIds::new(result, seq_id).set_loaded_for(CFixedSeq_ids::from_state(0), gi_lock.get_expiration_time());
    }

    fn set_and_save_no_seq_id_blob_ids_in(ids: &CLoadLockBlobIds, state: TBlobState) {
        ids.set_no_blob_ids(state | fState_not_found | fState_no_data);
    }

    fn load_gi_seq_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> R<bool> {
        let ids = CLoadLockSeqIds::new(result, seq_id);
        if ids.is_loaded() {
            return Ok(true);
        }

        let gi = s_gi(seq_id);
        if gi == 0 {
            self.set_and_save_no_seq_id_seq_ids(result, seq_id, 0);
            return Ok(true);
        }

        let (reply, _) = self.x_resolve_id(result, CID1server_request::e_Getseqidsfromgi(gi))?;

        let CID1server_back::e_Ids(reply_ids) = reply else {
            self.set_and_save_no_seq_id_seq_ids(result, seq_id, 0);
            return Ok(true);
        };

        let seq_ids = reply_ids.iter().map(CSeq_id_Handle::get_handle).collect();
        self.set_and_save_seq_id_seq_ids(result, seq_id, CFixedSeq_ids::new(seq_ids, 0));
        Ok(true)
    }

    fn load_gi_blob_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, sel: Option<&SAnnotSelector>) -> R<bool> {
        let ids = CLoadLockBlobIds::new(result, seq_id);
        if ids.is_loaded() {
            return Ok(true);
        }

        let gi = s_gi(seq_id);
        if gi == 0 {
            ids.set_no_blob_ids(0);
            return Ok(true);
        }

        let blob = CID1server_maxcomplex { maxplex: eEntry_complexities_entry, gi, ..Default::default() };
        let (reply, mut state) = self.x_resolve_id(result, CID1server_request::e_Getblobinfo(blob.into()))?;

        let CID1server_back::e_Gotblobinfo(info) = reply else {
            if state == 0 {
                state = fState_other_error;
            }
            Self::set_and_save_no_seq_id_blob_ids_in(&ids, state);
            return Ok(true);
        };

        if info.blob_state < 0 {
            state |= fState_dead;
        }
        if info.suppress & 5 != 0 {
            // suppressed(=1) & temporary(=4)
            state |= if info.suppress == 4 { fState_suppress_temp } else { fState_suppress_perm };
        }
        if info.withdrawn > 0 {
            Self::set_and_save_no_seq_id_blob_ids_in(&ids, state | fState_withdrawn);
            return Ok(true);
        }
        if info.confidential > 0 {
            Self::set_and_save_no_seq_id_blob_ids_in(&ids, state | fState_confidential);
            return Ok(true);
        }
        if info.sat < 0 || info.sat_key < 0 {
            log_post_x(NCBI_ERRCODE_Objtools_Reader_Id1, 3, eDiag_Warning, &STR!("CId1Reader: gi ", gi.to_string(), " negative sat/satkey"));
            if state == 0 {
                state = fState_other_error;
            }
            Self::set_and_save_no_seq_id_blob_ids_in(&ids, state);
            return Ok(true);
        }
        let mut blob_ids = vec![];
        if try_snp_split()? {
            // main blob
            blob_ids.push(CBlob_Info::new(CBlob_id::new(info.sat, 0, info.sat_key), fBlobHasAllLocal));
            if let Some(extfeatmask) = info.extfeatmask {
                create_ext_annot_blob_ids(&mut blob_ids, convert_gi_from_om(gi)?, extfeatmask);
            }
        } else {
            // whole blob
            blob_ids.push(CBlob_Info::new(CBlob_id::new(info.sat, info.extfeatmask.unwrap_or(0), info.sat_key), fBlobHasAllLocal));
        }
        ids.set_loaded_blob_ids(sel, CFixedBlob_ids::new(blob_ids, state));
        Ok(true)
    }

    /// The reply, and the state if it is an error
    fn x_resolve_id(&self, result: &CReaderRequestResult, request: CID1server_request) -> R<(CID1server_back, TBlobState)> {
        let conn = CReaderAllocatedConnection::new(result, self)?;
        self.x_send_request(conn.get(), request)?;
        let reply = self.x_receive_reply(conn.get())?;

        let CID1server_back::e_Error(error) = reply else {
            conn.release();
            return Ok((reply, 0));
        };

        let state = match error {
            1 => fState_withdrawn | fState_no_data,
            2 => fState_confidential | fState_no_data,
            10 => fState_not_found | fState_no_data,
            100 => NCBI_THROW!(CLoaderException, eConnectionFailed, STR!("ID1server-back.error ", error.to_string())),
            _ => NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("unknown ID1server-back.error ", error.to_string())),
        };
        conn.release();
        Ok((reply, state))
    }

    fn x_set_blob_request(blob_id: &CBlob_id) -> CID1server_request {
        CID1server_request::e_Getsewithinfo(Self::x_set_params(blob_id).into())
    }

    fn x_set_params(blob_id: &CBlob_id) -> CID1server_maxcomplex {
        if is_annot_sat(blob_id.get_sat()) {
            CID1server_maxcomplex {
                maxplex: eEntry_complexities_entry,
                sat: Some(STR!("ANNOT:", get_ext_annot_sub_sat(blob_id).to_string())),
                gi: get_ext_annot_gi(blob_id),
                ..Default::default()
            }
        } else {
            CID1server_maxcomplex {
                // exclude ext annots
                maxplex: eEntry_complexities_entry | 0xffff0,
                sat: Some(STR!(blob_id.get_sat().to_string())),
                ent: Some(blob_id.get_sat_key()),
                gi: 0,
                ..Default::default()
            }
        }
    }

    fn x_send_request(&self, conn: TConn, mut request: CID1server_request) -> R<()> {
        offset_all_gis_from_om(&mut request)?;
        self.x_with_connection(conn, |stream| s_write(stream, &request).map_err(|exc| self.x_failed(exc, "send request", stream)))
    }

    fn x_receive_reply(&self, conn: TConn) -> R<CID1server_back> {
        let mut reply = self.x_with_connection(conn, |stream| s_read(stream).map_err(|exc| self.x_failed(exc, "receive reply", stream)))?;
        offset_all_gis_to_om(&mut reply)?;
        Ok(reply)
    }
}

fn s_gi(seq_id: &CSeq_id_Handle) -> TGi {
    match seq_id.get_seq_id() {
        CSeq_id::e_Gi(gi) => *gi,
        _ => 0,
    }
}

/// The number of a general id
fn s_id8(dbtag: &CDbtag) -> Option<i64> {
    dbtag.tag.get_id8().ok()
}

impl CId1ReaderBase for CId1Reader {
    fn get_blob_state(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<()> {
        self.get_blob_version(result, blob_id)
    }

    fn get_blob_version(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<()> {
        let (reply, mut state) = self.x_resolve_id(result, CID1server_request::e_Getblobinfo(Self::x_set_params(blob_id).into()))?;
        let version = match &reply {
            CID1server_back::e_Gotblobinfo(info) => {
                if info.blob_state < 0 {
                    state |= fState_dead;
                }
                info.blob_state.wrapping_abs()
            }
            // as in the original, which asks for the other information here
            CID1server_back::e_Gotsewithinfo(_) => return CInvalidChoiceSelection::throw("CID1server_back::GetGotblobinfo()", "NCBI-ID1Access::ID1server-back", "gotsewithinfo"),
            CID1server_back::e_Error(_) => 0,
            _ => {
                err_post_x(NCBI_ERRCODE_Objtools_Reader_Id1, 5, eDiag_Error, b"CId1Reader::GetBlobVersion: invalid ID1server-back.");
                NCBI_THROW!(CLoaderException, eLoaderFailed, "CId1Reader::GetBlobVersion: invalid ID1server-back");
            }
        };
        if version >= 0 {
            result.set_loaded_blob_version(blob_id, version);
        }
        result.set_loaded_blob_state(blob_id, state);
        Ok(())
    }

    fn get_blob(&self, result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId) -> R<()> {
        let blob = CLoadLockBlob::with_chunk(result, blob_id, chunk_id)?;
        if blob.is_loaded_chunk() {
            return Ok(());
        }

        let conn = CReaderAllocatedConnection::new(result, self)?;
        self.x_send_request(conn.get(), Self::x_set_blob_request(blob_id))?;
        self.x_with_connection(conn.get(), |stream| {
            let r = if blob_id.get_sub_sat() == eSubSat_SNP {
                CProcessor_ID1_SNP::process_stream(result, blob_id, chunk_id, stream)
            } else {
                CProcessor_ID1::process_stream(result, blob_id, chunk_id, stream)
            };
            r.map_err(|exc| self.x_failed(exc, "receive reply", stream))
        })?;
        conn.release();
        Ok(())
    }
}

impl CReader for CId1Reader {
    fn base(&self) -> &CReaderBase {
        &self.m_Base
    }

    fn get_maximum_connections_limit(&self) -> i32 {
        MAX_MT_CONN
    }

    fn x_add_connection_slot(&self, conn: TConn) {
        self.x_slot(conn);
    }

    fn x_remove_connection_slot(&self, conn: TConn) {
        s_lock(&self.m_Connections).remove(&conn);
    }

    fn x_disconnect_at_slot(&self, conn: TConn, failed: bool) {
        let slot = self.x_slot(conn);
        let mut conn_info = s_lock(&slot);
        self.m_Connector.remember_if_bad(&mut conn_info);
        if conn_info.m_Stream.is_some() {
            self.m_Base.x_report_disconnect("CId1Reader", "ID1", conn, failed);
            conn_info.m_Stream = None;
        }
    }

    fn x_connect_at_slot(&self, conn: TConn) -> R<()> {
        let conn_info = self.m_Connector.connect(0)?;
        let stream = conn_info.m_Stream.as_ref().unwrap();
        if stream.bad() {
            NCBI_THROW!(CLoaderException, eConnectionFailed, STR!("cannot open connection: ", self.x_conn_description(stream)));
        }

        let handle = stream.get_conn();
        let tmout = self.m_Connector.set_timeout_to();
        // no wait on close
        let close_tmout = STimeout { sec: 0, usec: 1 };
        unsafe {
            conn_set_timeout(handle, eIO_ReadWrite, &tmout);
            conn_set_timeout(handle, eIO_Close, &close_tmout);
        }
        *s_lock(&self.x_slot(conn)) = conn_info;
        Ok(())
    }

    fn load_seq_id_gi(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> R<bool> {
        let lock = CLoadLockGi::new(result, seq_id);
        if lock.is_loaded() {
            return Ok(true);
        }

        let (reply, _) = self.x_resolve_id(result, CID1server_request::e_Getgi(seq_id.get_seq_id().clone().into()))?;

        let mut gi = SGiFound::default();
        if let CID1server_back::e_Gotgi(x) = reply {
            gi.gi = x;
            gi.sequence_found = x != 0;
        }
        CLoadLockGi::set_loaded_in(result, seq_id, gi);
        Ok(true)
    }

    fn load_seq_id_seq_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> R<bool> {
        let ids_lock = CLoadLockSeqIds::new(result, seq_id);
        if ids_lock.is_loaded() {
            return Ok(true);
        }

        match seq_id.get_seq_id() {
            CSeq_id::e_Gi(_) => return self.load_gi_seq_ids(result, seq_id),
            CSeq_id::e_General(dbtag) => {
                if s_id8(dbtag).is_some_and(|id| id > 0) && s_sat_map_find(&dbtag.db).is_some() {
                    // only one source Seq-id
                    ids_lock.set_loaded_data(CFixedSeq_ids::new(vec![seq_id.clone()], 0));
                    return Ok(true);
                }
            }
            _ => {}
        }

        let gi_lock = CLoadLockGi::new(result, seq_id);
        if !gi_lock.is_loaded() {
            result.get_dispatcher().load_seq_id_gi(result, seq_id)?;
        }
        let data = gi_lock.get_data();
        if !data.sequence_found {
            // no gi -> no Seq-ids
            Self::set_and_save_no_seq_id_seq_ids_from_gi(result, seq_id, &gi_lock);
            return Ok(true);
        }

        let gi_handle = CSeq_id_Handle::get_handle(&CSeq_id::e_Gi(data.gi));
        let gi_ids_lock = CLoadLockSeqIds::new(result, &gi_handle);
        if !gi_ids_lock.is_loaded() {
            result.get_dispatcher().load_seq_id_seq_ids(result, &gi_handle)?;
        }

        // copy Seq-id list from gi to original seq-id
        CLoadLockSeqIds::new(result, seq_id).set_loaded_for(gi_ids_lock.get_data(), gi_ids_lock.get_expiration_time());
        Ok(true)
    }

    fn load_seq_id_blob_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, sel: Option<&SAnnotSelector>) -> R<bool> {
        let ids = CLoadLockBlobIds::new(result, seq_id);
        if ids.is_loaded() {
            return Ok(true);
        }

        match seq_id.get_seq_id() {
            CSeq_id::e_Gi(_) => return self.load_gi_blob_ids(result, seq_id, sel),
            CSeq_id::e_General(dbtag) => {
                if let Some(mut num) = s_id8(dbtag).filter(|num| *num != 0)
                    && let Some((sat, mut sub_sat)) = s_sat_map_find(&dbtag.db)
                {
                    let mut sat_key = num as i32;
                    if is_annot_sat(sat) {
                        num = convert_gi_from_om(num)?;
                        sat_key = num as i32;
                        sub_sat |= ((num >> 32) as i32) << 16;
                    }
                    let blob_ids = vec![CBlob_Info::new(CBlob_id::new(sat, sub_sat, sat_key), fBlobHasAllLocal)];
                    ids.set_loaded_data(CFixedBlob_ids::new(blob_ids, 0));
                    return Ok(true);
                }
            }
            _ => {}
        }

        let gi_lock = CLoadLockGi::new(result, seq_id);
        if !gi_lock.is_loaded() {
            result.get_dispatcher().load_seq_id_gi(result, seq_id)?;
        }
        let gi = gi_lock.get_data().gi;
        if gi == 0 {
            // no gi -> no blobs: `SetLoadedBlobIdsFromZeroGi`
            ids.set_loaded_for(CFixedBlob_ids::from_state(0), gi_lock.get_expiration_time());
            return Ok(true);
        }

        let gi_handle = CSeq_id_Handle::get_handle(&CSeq_id::e_Gi(gi));
        let gi_ids_lock = CLoadLockBlobIds::new(result, &gi_handle);
        if !gi_ids_lock.is_loaded() {
            result.get_dispatcher().load_seq_id_blob_ids(result, &gi_handle, sel)?;
        }

        // copy blob list from gi to original seq-id
        let blob_ids = gi_ids_lock.get_data();
        ids.set_loaded_for(if sel.is_none() { blob_ids } else { blob_ids.filter() }, gi_ids_lock.get_expiration_time());
        Ok(true)
    }

    fn load_blob_state(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<bool> {
        self.x_load_blob_state(result, blob_id)
    }

    fn load_blob_version(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<bool> {
        self.x_load_blob_version(result, blob_id)
    }

    fn load_blob(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<bool> {
        self.x_load_blob(result, blob_id)
    }

    fn load_chunk(&self, result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId) -> R<bool> {
        self.x_load_chunk(result, blob_id, chunk_id)
    }
}
