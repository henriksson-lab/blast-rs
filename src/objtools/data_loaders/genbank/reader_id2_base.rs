//! objtools/data_loaders/genbank/reader_id2_base: the requests to an ID2 server, and what is done with its replies.
//!
//! Left out: requests for labels, hashes, states and many ids at once, which no part of BLAST uses; named annotations in
//! requests, as no selector here has them; processors of requests (`GENBANK_ID2_PROCESSOR`), which are plugins that NCBI's
//! programs don't have; output for debugging. For the tables of variations see `processors`.
use super::blob_id::*;
use super::processors::*;
use super::reader::*;
use super::request_result::*;
use crate::connect::ncbi_util::core_get_app_name;
use crate::corelib::ncbi_param::{CParamException, g_get_config_string, get_param_bool, get_param_int};
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::request_ctx::{CDiagContext, CRequestContext};
use crate::corelib::string;
use crate::objects::id2::*;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqsplit::{CID2S_Chunk_Id, CID2S_Seq_annot_Info};
use crate::objects::*;
use crate::objmgr::annot_selector::SAnnotSelector;
use crate::objmgr::data_loader::{SAccVerFound, SGiFound, STypeFound};
use crate::objmgr::objmgr_exception::CLoaderException;
use crate::objmgr::seq_map::kInvalidSeqPos;
use crate::objmgr::tse_info::{fState_confidential, fState_dead, fState_no_data, fState_other_error, fState_suppress_perm, fState_suppress_temp, fState_withdrawn};
use crate::serial::CUnassignedMember;
use crate::serial::objistrasnb::eFNP_Default;
use crate::serial::objostrasn::CObjectOStreamAsn;
use crate::{NCBI_THROW, STR};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Mutex;
use std::sync::atomic::{AtomicI32, Ordering::Relaxed};

/// `NCBI_ERRCODE_X` of `Objtools_Rd_Id2Base`
const NCBI_ERRCODE_Objtools_Rd_Id2Base: i32 = 1411;

type R<T> = Result<T, CException>;

fn err_post_id2(subcode: i32, sev: EDiagSev, msg: string) {
    err_post_x(NCBI_ERRCODE_Objtools_Rd_Id2Base, subcode, sev, &msg);
}

/// `GetSNP_Scale_Limit`: the name of the limit, or empty
fn s_get_snp_scale_limit() -> R<&'static str> {
    let value = g_get_config_string("GENBANK", "ID2SNP_SCALE_LIMIT", "GENBANK_ID2SNP_SCALE_LIMIT", "");
    if value.is_empty() {
        return Ok("");
    }
    match ["unit", "contig", "supercontig", "chromosome"].into_iter().find(|x| x.as_bytes().eq_ignore_ascii_case(&value)) {
        Some(name) => Ok(name),
        None => {
            err_post(eDiag_Error, b"Error reading CParam value GENBANK/ID2SNP_SCALE_LIMIT");
            NCBI_THROW!(CParamException, eParserError, STR!("Can not initialize parameter from string: ", value))
        }
    }
}

const kSpecialId_taxid: &[u8] = b"TAXID";
const kSpecialId_length: &[u8] = b"Seq-inst.length";
const kSpecialId_type: &[u8] = b"Seq-inst.mol";

/// Number of chunks allowed in a single request: 0 = unlimited request size, 1 = do not use packets or get-chunks requests
fn get_max_chunks_request_size() -> R<usize> {
    Ok(get_param_int("GENBANK", "ID2_MAX_CHUNKS_REQUEST_SIZE", "GENBANK_ID2_MAX_CHUNKS_REQUEST_SIZE", 100)? as usize)
}

fn separate_chunks_requests(max_request_size: usize) -> bool {
    max_request_size == 1
}

fn limit_chunks_requests(max_request_size: usize) -> bool {
    max_request_size > 0
}

#[derive(Default)]
struct SId2BlobInfo {
    m_ContentMask: TContentsMask,
    m_AnnotInfo: Vec<CID2S_Seq_annot_Info>,
}

/// What the replies to a request had
#[derive(Default)]
pub struct SId2LoadedSet {
    m_Seq_ids: BTreeMap<CSeq_id_Handle, (i32, Vec<CSeq_id_Handle>)>,
    m_Blob_ids: BTreeMap<CSeq_id_Handle, (i32, BTreeMap<CBlob_id, SId2BlobInfo>)>,
    m_Skeletons: BTreeMap<CBlob_id, CID2_Reply_Data>,
    m_BlobStates: BTreeMap<CBlob_id, i32>,
}

type TErrorFlags = i32;
/// warning
const fError_warning: TErrorFlags = 1 << 0;
const fError_no_data: TErrorFlags = 1 << 1;
const fError_bad_command: TErrorFlags = 1 << 2;
const fError_bad_connection: TErrorFlags = 1 << 3;
const fError_warning_dead: TErrorFlags = 1 << 4;
const fError_restricted: TErrorFlags = 1 << 5;
const fError_withdrawn: TErrorFlags = 1 << 6;
const fError_suppressed_perm: TErrorFlags = 1 << 7;
const fError_suppressed_temp: TErrorFlags = 1 << 8;
const fError_inactivity_timeout: TErrorFlags = 1 << 9;
const fError_failed_command: TErrorFlags = 1 << 10;

type TAvoidRequests = i32;
const fAvoidRequest_nested_get_blob_info: TAvoidRequests = 1;
const fAvoidRequest_for_Seq_id_taxid: TAvoidRequests = 4;
const fAvoidRequest_for_Seq_id_length: TAvoidRequests = 16;
const fAvoidRequest_for_Seq_id_type: TAvoidRequests = 32;

/// The data of `CId2ReaderBase`
pub struct SId2ReaderBase {
    m_RequestSerialNumber: Mutex<i32>,
    m_AvoidRequest: AtomicI32,
}

impl Default for SId2ReaderBase {
    fn default() -> Self {
        SId2ReaderBase { m_RequestSerialNumber: Mutex::new(1), m_AvoidRequest: AtomicI32::new(0) }
    }
}

impl SId2ReaderBase {
    fn avoid(&self, flag: TAvoidRequests) -> bool {
        self.m_AvoidRequest.load(Relaxed) & flag != 0
    }

    fn set_avoid(&self, flag: TAvoidRequests) {
        self.m_AvoidRequest.fetch_or(flag, Relaxed);
    }
}

fn s_get_blob_id_request(seq_id: &CSeq_id) -> CID2_Request_Get_Blob_Id {
    let seq_id = CID2_Request_Get_Seq_id { seq_id: CID2_Seq_id::e_Seq_id(seq_id.clone().into()), ..Default::default() };
    CID2_Request_Get_Blob_Id { seq_id: seq_id.into(), external: Some(()), ..Default::default() }
}

fn s_request(request: CID2_Request_C_Request) -> CID2_Request {
    CID2_Request { request: request.into(), ..Default::default() }
}

fn s_get_seq_id_request(seq_id: &CSeq_id_Handle, seq_id_type: i32) -> CID2_Request {
    let seq_id = CID2_Seq_id::e_Seq_id(seq_id.get_seq_id().clone().into());
    s_request(CID2_Request_C_Request::e_Get_seq_id(CID2_Request_Get_Seq_id { seq_id: seq_id.into(), seq_id_type: Some(seq_id_type) }.into()))
}

/// Asks for an entry, with its data (the details are the default ones: `x_SetDetails` does nothing)
fn s_get_blob_info_request(blob_id: CID2_Request_Get_Blob_Info_C_Blob_id, get_data: bool) -> CID2_Request {
    let get_data = get_data.then(|| CID2_Get_Blob_Details::default().into());
    s_request(CID2_Request_C_Request::e_Get_blob_info(CID2_Request_Get_Blob_Info { blob_id: blob_id.into(), get_data, ..Default::default() }.into()))
}

fn s_get_blob_request(blob_id: &CBlob_id, get_data: bool) -> CID2_Request {
    s_get_blob_info_request(CID2_Request_Get_Blob_Info_C_Blob_id::e_Blob_id(s_id2_blob_id(blob_id).into()), get_data)
}

/// `x_SetResolve(CID2_Blob_Id, CBlob_id)`
fn s_id2_blob_id(src: &CBlob_id) -> CID2_Blob_Id {
    CID2_Blob_Id { sat: src.get_sat(), sub_sat: Some(src.get_sub_sat()), sat_key: src.get_sat_key(), version: None }
}

fn get_blob_id(blob_id: &CID2_Blob_Id) -> CBlob_id {
    CBlob_id::new(blob_id.sat, blob_id.get_sub_sat(), blob_id.sat_key)
}

/// Asks for the entry of a sequence, except for those that are loaded (`x_SetExclude_blobs`)
fn s_get_blob_of_id_request(result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> R<CID2_Request> {
    let request = s_get_blob_id_request(seq_id.get_seq_id()).into();
    let mut exclude_blobs = None;
    if !separate_chunks_requests(get_max_chunks_request_size()?) {
        let loaded_blob_ids = result.m_Loader.get_loaded_blob_ids(seq_id);
        if !loaded_blob_ids.is_empty() {
            exclude_blobs = Some(loaded_blob_ids.iter().map(s_id2_blob_id).collect());
        }
    }
    Ok(s_get_blob_info_request(CID2_Request_Get_Blob_Info_C_Blob_id::e_Resolve(CID2_Request_Get_Blob_Info_C_Blob_id_C_Resolve { request, exclude_blobs }.into()), true))
}

fn s_get_chunks_request(blob: &CLoadLockBlob, blob_id: &CBlob_id, chunks: &[TChunkId]) -> R<CID2_Request> {
    let mut id = s_id2_blob_id(blob_id);
    if blob.get_known_blob_version() > 0 {
        id.version = Some(blob.get_known_blob_version());
    }
    let chunks = chunks.iter().map(|x| CID2S_Chunk_Id(*x)).collect();
    let get_chunks = CID2S_Request_Get_Chunks { blob_id: id.into(), chunks, split_version: Some(blob.get_split_version()?) };
    Ok(s_request(CID2_Request_C_Request::e_Get_chunks(get_chunks.into())))
}

/// `LoadedChunksPacket`: after the reply. Chunks that weren't in it have no data.
fn loaded_chunks_packet(result: &CReaderRequestResult, chunks: &[TChunkId], blob_id: &CBlob_id) -> R<()> {
    let mut blob = CLoadLockBlob::new(result, blob_id);
    for id in chunks {
        blob.select_chunk(*id)?;
        s_check_loaded_chunk(&blob, blob_id, 3)?;
    }
    Ok(())
}

fn s_check_loaded_chunk(blob: &CLoadLockBlob, blob_id: &CBlob_id, subcode: i32) -> R<()> {
    if !blob.is_loaded_chunk() {
        let mut setter = CLoadLockSetter::new(blob)?;
        if !setter.is_loaded() {
            err_post_id2(subcode, eDiag_Error, STR!("ExtAnnot chunk is not loaded: ", blob_id.to_string()));
            setter.set_loaded()?;
        }
    }
    Ok(())
}

/// Loads an entry that takes no request. Returns false if there isn't such an entry.
fn s_load_special_blob(result: &CReaderRequestResult, info: Option<&CBlob_Info>, blob_id: &CBlob_id) -> R<bool> {
    if let Some(info) = info.filter(|x| x.get_annot_info().is_some()) {
        CProcessor_AnnotInfo::load_blob(result, info)?;
        return Ok(true);
    }
    if CProcessor_ExtAnnot::is_ext_annot(blob_id) {
        CProcessor_ExtAnnot::process(result, blob_id, kMain_ChunkId)?;
        return Ok(true);
    }
    Ok(false)
}

fn sx_is_special_id(id: &CSeq_id) -> bool {
    matches!(id, CSeq_id::e_General(dbtag) if dbtag.db == kSpecialId_length || dbtag.db == kSpecialId_type)
}

/// The number in the first special id of this kind
fn s_find_special_id(ids: &[CSeq_id], db: &[u8]) -> Option<i32> {
    ids.iter().find_map(|id| match id {
        CSeq_id::e_General(dbtag) if dbtag.db == db => match &dbtag.tag {
            CObject_id::e_Id(id) => Some(*id),
            _ => None,
        },
        _ => None,
    })
}

struct SId2PacketInfo<'p> {
    remaining_count: i32,
    start_serial_num: i32,
    /// none if its reply is done
    requests: Vec<Option<&'p CID2_Request>>,
}

fn sx_check_error_flag(error: &CID2_Error, error_flags: &mut TErrorFlags, test_flag: TErrorFlags, marker1: &str, marker2: Option<&str>) {
    let Some(message) = &error.message else { return };
    if *error_flags & test_flag != 0 {
        return;
    }
    let find = |text: &[u8], marker: &str| text.windows(marker.len()).position(|x| x.eq_ignore_ascii_case(marker.as_bytes()));
    let Some(pos) = find(message, marker1) else { return };
    if marker2.is_some_and(|marker2| find(&message[pos..], marker2).is_none()) {
        return;
    }
    *error_flags |= test_flag;
}

/// `CId2ReaderBase`: a reader needs the first functions, and gets those of `CReader`
pub trait CId2ReaderBase: Send + Sync {
    /// the data of `CReader`
    fn x_base(&self) -> &CReaderBase;
    fn x_id2_base(&self) -> &SId2ReaderBase;
    fn x_get_maximum_connections_limit(&self) -> i32;
    fn x_add_slot(&self, conn: TConn);
    fn x_remove_slot(&self, conn: TConn);
    fn x_disconnect(&self, conn: TConn, failed: bool);
    fn x_connect(&self, conn: TConn) -> R<()>;
    fn x_conn_description(&self, conn: TConn) -> string;
    fn x_send_packet(&self, conn: TConn, packet: &CID2_Request_Packet) -> R<()>;
    fn x_receive_reply(&self, conn: TConn) -> R<CID2_Reply>;
}

pub(super) fn x_set_context_data(request: &mut CID2_Request) -> R<()> {
    let mut add = |name: &str, value: Vec<string>| request.params.get_or_insert_default().push(CID2_Param { name: name.into(), value: Some(value), type_: None });
    if matches!(&request.request, CID2_Request_C_Request::e_Init(())) {
        add("log:client_name", vec![core_get_app_name()]);
        // allow all blob-state values
        let mut allow = vec![b"*.blob-state".to_vec()];
        for (name, value) in [("VDB_WGS", "vdb-wgs"), ("VDB_SNP", "vdb-snp"), ("VDB_CDD", "vdb-cdd")] {
            if get_param_bool("GENBANK", name, &format!("GENBANK_{name}"), true)? {
                allow.push(value.into());
            }
        }
        add("id2:allow", allow);
        let scale_limit = s_get_snp_scale_limit()?;
        if !scale_limit.is_empty() {
            add("snp:scale-limit", vec![scale_limit.into()]);
        }
    }
    if CRequestContext::is_set_session_id() {
        add("session_id", vec![CRequestContext::get_session_id()]);
    }
    // there always is a hit id
    add("log:ncbi_phid", vec![CRequestContext::get_next_sub_hit_id()]);
    let client_ip = CDiagContext::get_default_client_ip();
    if !client_ip.is_empty() {
        add("log:client_ip", vec![client_ip]);
    }
    Ok(())
}

/// The functions of `CId2ReaderBase` that aren't of `CReader`
trait CId2ReaderBaseImpl: CId2ReaderBase + CReader + Sized {
    fn x_load_seq_id_blob_ids_set(&self, result: &CReaderRequestResult, seq_ids: &[CSeq_id_Handle]) -> R<bool> {
        let max_request_size = get_max_chunks_request_size()?;
        if separate_chunks_requests(max_request_size) {
            for id in seq_ids {
                self.load_seq_id_blob_ids(result, id, None)?;
            }
            return Ok(true);
        }
        let mut packet = CID2_Request_Packet::default();
        for id in seq_ids {
            if CLoadLockBlobIds::new(result, id).is_loaded() {
                continue;
            }
            packet.push(s_request(CID2_Request_C_Request::e_Get_blob_id(s_get_blob_id_request(id.get_seq_id()).into())));
            if limit_chunks_requests(max_request_size) && packet.len() >= max_request_size {
                // Request collected blob-ids
                self.x_process_packet(result, &mut packet, None)?;
                packet.clear();
            }
        }
        if !packet.is_empty() {
            self.x_process_packet(result, &mut packet, None)?;
        }
        Ok(true)
    }

    fn x_process_request(&self, result: &CReaderRequestResult, req: CID2_Request, sel: Option<&SAnnotSelector>) -> R<()> {
        self.x_process_packet(result, &mut CID2_Request_Packet(vec![req]), sel)
    }

    /// `x_AssignSerialNumbers`. Returns the first one.
    fn x_assign_serial_numbers(&self, packet: &mut CID2_Request_Packet) -> R<i32> {
        if let Some(first) = packet.first_mut() {
            x_set_context_data(first)?;
        }
        let request_count = packet.len() as i32;
        let mut number = self.x_id2_base().m_RequestSerialNumber.lock().unwrap_or_else(|x| x.into_inner());
        *number = number.wrapping_add(request_count);
        if *number <= request_count {
            // int overflow, adjust to 1
            *number = 1 + request_count;
        }
        let start_serial_num = *number - request_count;
        for (req, num) in packet.iter_mut().zip(start_serial_num..) {
            req.serial_number = Some(num);
        }
        Ok(start_serial_num)
    }

    fn x_get_reply_index(&self, result: &CReaderRequestResult, conn: &CReaderAllocatedConnection, packet: &SId2PacketInfo, reply: &CID2_Reply) -> R<i32> {
        let num = reply.serial_number.map_or(-1, |x| x.wrapping_sub(packet.start_serial_num));
        if reply.discard.is_some() {
            return Ok(-1);
        }
        if num < 0 || num as usize >= packet.requests.len() || packet.requests[num as usize].is_none() {
            let descr = self.x_conn_description(conn.get());
            let error = self.x_get_errors(result, reply)?;
            if error != 0 {
                if error & fError_inactivity_timeout != 0 {
                    conn.restart();
                    NCBI_THROW!(CLoaderException, eRepeatAgain, STR!("CId2ReaderBase: connection timed out", descr));
                }
                if error & fError_bad_connection != 0 {
                    NCBI_THROW!(CLoaderException, eConnectionFailed, STR!("CId2ReaderBase: connection failed", descr));
                }
                if error & fError_failed_command != 0 {
                    NCBI_THROW!(CLoaderException, eOtherError, STR!("CId2ReaderBase: failed command", descr));
                }
            } else if matches!(&reply.reply, CID2_Reply_C_Reply::e_Empty(())) {
                err_post_id2(8, eDiag_Error, STR!("CId2ReaderBase: bad reply serial number: ", descr));
                return Ok(num);
            }
            NCBI_THROW!(CLoaderException, eOtherError, STR!("CId2ReaderBase: bad reply serial number: ", descr));
        }
        Ok(num)
    }

    fn x_process_packet(&self, result: &CReaderRequestResult, packet: &mut CID2_Request_Packet, sel: Option<&SAnnotSelector>) -> R<()> {
        let start_serial_num = self.x_assign_serial_numbers(packet)?;
        offset_all_gis_from_om(packet)?;
        let packet = &*packet;
        let mut packet_info = SId2PacketInfo { remaining_count: packet.len() as i32, start_serial_num, requests: packet.iter().map(Some).collect() };
        let mut loaded_sets: Vec<SId2LoadedSet> = packet.iter().map(|_| SId2LoadedSet::default()).collect();

        if packet.is_empty() {
            return Ok(());
        }
        let allocated = CReaderAllocatedConnection::new(result, self)?;
        let conn = allocated.get();
        let rethrow = |exc: CException, msg: &str| {
            exc.rethrow(file!(), line!(), "CLoaderException", CLoaderException::eConnectionFailed, "eConnectionFailed", STR!(msg, self.x_conn_description(conn)))
        };
        self.x_send_packet(conn, packet).map_err(|exc| rethrow(exc, "failed to send request: "))?;

        while packet_info.remaining_count > 0 {
            let reply = loop {
                let mut reply = self.x_receive_reply(conn).map_err(|exc| rethrow(exc, "reply deserialization failed: "))?;
                if reply.discard.is_none() {
                    offset_all_gis_to_om(&mut reply)?;
                    break reply;
                }
            };
            let num = self.x_get_reply_index(result, &allocated, &packet_info, &reply)?;
            if num >= 0 {
                // The original doesn't look at the number again after an empty reply with a bad one.
                let num = num as usize;
                let Some(request) = packet_info.requests.get(num).copied().flatten() else {
                    NCBI_THROW!(CLoaderException, eOtherError, STR!("CId2ReaderBase: bad reply serial number: ", self.x_conn_description(conn)));
                };
                self.x_process_reply(result, &mut loaded_sets[num], &reply, request).map_err(|exc| {
                    if exc.is_a("CLoaderException") {
                        return exc;
                    }
                    let msg = STR!("CId2ReaderBase: failed to process reply: ", self.x_conn_description(conn));
                    exc.rethrow(file!(), line!(), "CLoaderException", CLoaderException::eOtherError, "eOtherError", msg)
                })?;
                // x_DoneReply
                if reply.end_of_reply.is_some() {
                    packet_info.requests[num] = None;
                    packet_info.remaining_count -= 1;
                    self.x_update_loaded_set(result, &mut loaded_sets[num], sel);
                }
            }
        }
        allocated.release();
        Ok(())
    }

    fn x_update_loaded_set(&self, result: &CReaderRequestResult, data: &mut SId2LoadedSet, sel: Option<&SAnnotSelector>) {
        for (seq_id, (state, ids)) in std::mem::take(&mut data.m_Seq_ids) {
            self.set_and_save_seq_id_seq_ids(result, &seq_id, CFixedSeq_ids::new(ids, state));
        }

        for (seq_id, (state, infos)) in &mut data.m_Blob_ids {
            let ids = CLoadLockBlobIds::new(result, seq_id);
            if ids.is_loaded() {
                continue;
            }
            let mut blob_ids = vec![];
            for (blob_id, info) in infos {
                let mut blob_info = CBlob_Info::new(blob_id.clone(), info.m_ContentMask);
                let single = info.m_AnnotInfo.len() == 1;
                let mut blob_annot_info = CBlob_Annot_Info::default();
                for annot_info in &mut info.m_AnnotInfo {
                    if info.m_ContentMask & fBlobHasNamedAnnot != 0
                        && let Some(name) = annot_info.name.clone()
                    {
                        blob_annot_info.m_NamedAnnotNames.insert(name.clone());
                        if (annot_info.align.is_some() || annot_info.feat.is_some()) && annot_info.graph.is_some() && single && !s_extract_zoom_level(&name) {
                            // graph is present and feat or align is present too, separate graph into zoom tracks
                            let mut zoom = 10;
                            while zoom < 1000000 {
                                let mut zoom_info = annot_info.clone();
                                zoom_info.feat = None;
                                zoom_info.align = None;
                                zoom_info.name = Some(STR!(name, "@@", zoom.to_string()));
                                blob_annot_info.m_AnnotInfo.push(zoom_info);
                                zoom *= 10;
                            }
                            annot_info.graph = None;
                        }
                    }
                    if annot_info.name.is_some() && annot_info.seq_loc.is_some() && (annot_info.align.is_some() || annot_info.graph.is_some() || annot_info.feat.is_some()) {
                        // complete annot info
                        blob_annot_info.m_AnnotInfo.push(annot_info.clone());
                    }
                }
                if !(blob_annot_info.m_AnnotInfo.is_empty() && blob_annot_info.m_NamedAnnotNames.is_empty()) {
                    blob_info.set_annot_info(blob_annot_info);
                }
                blob_ids.push(blob_info);
            }
            ids.set_loaded_blob_ids(sel, CFixedBlob_ids::new(blob_ids, *state));
        }
    }

    fn x_get_error(&self, result: &CReaderRequestResult, error: &CID2_Error) -> R<TErrorFlags> {
        let mut error_flags = 0;
        match error.severity {
            CID2_Error::eSeverity_warning => {
                error_flags |= fError_warning;
                if let Some(msg) = &error.message
                    && msg.windows(12).any(|x| x == b"PTIS_FAILURE")
                {
                    match result.m_Loader.get_ptis_error_action() {
                        eGBErrorAction_throw => NCBI_THROW!(CLoaderException, eConnectionFailed, msg.clone()),
                        eGBErrorAction_report => err_post_id2(16, eDiag_Warning, msg.clone()),
                        eGBErrorAction_ignore => {}
                    }
                }
            }
            CID2_Error::eSeverity_failed_command => error_flags |= fError_failed_command,
            CID2_Error::eSeverity_failed_connection => {
                error_flags |= fError_bad_connection;
                sx_check_error_flag(error, &mut error_flags, fError_inactivity_timeout, "timed", Some("out"));
            }
            CID2_Error::eSeverity_failed_server => error_flags |= fError_bad_connection,
            CID2_Error::eSeverity_no_data => error_flags |= fError_no_data,
            CID2_Error::eSeverity_restricted_data => error_flags |= fError_restricted | fError_no_data,
            CID2_Error::eSeverity_unsupported_command => {
                self.x_id2_base().set_avoid(fAvoidRequest_nested_get_blob_info);
                error_flags |= fError_bad_command;
            }
            CID2_Error::eSeverity_invalid_arguments => error_flags |= fError_bad_command,
            _ => {}
        }
        if let Some(delay) = error.retry_delay {
            result.add_retry_delay(delay as f64);
        }
        Ok(error_flags)
    }

    fn x_get_message_error(&self, error: &CID2_Error) -> TErrorFlags {
        let mut error_flags = 0;
        match error.severity {
            CID2_Error::eSeverity_warning => {
                error_flags |= fError_warning;
                for (flag, marker) in [
                    (fError_warning_dead, "obsolete"),
                    (fError_suppressed_perm, "removed"),
                    (fError_suppressed_perm, "suppressed"),
                    (fError_suppressed_perm, "superceded"),
                    (fError_suppressed_temp, "superseded"),
                    (fError_restricted, "Unknown satellite number 20 for bioseq info"),
                ] {
                    sx_check_error_flag(error, &mut error_flags, flag, marker, None);
                }
                if error_flags & fError_restricted != 0 {
                    error_flags |= fError_no_data;
                }
            }
            CID2_Error::eSeverity_failed_command => error_flags |= fError_failed_command,
            CID2_Error::eSeverity_failed_connection | CID2_Error::eSeverity_failed_server => error_flags |= fError_bad_connection,
            CID2_Error::eSeverity_no_data => error_flags |= fError_no_data,
            CID2_Error::eSeverity_restricted_data => {
                error_flags |= fError_no_data;
                sx_check_error_flag(error, &mut error_flags, fError_withdrawn, "withdrawn", None);
                sx_check_error_flag(error, &mut error_flags, fError_withdrawn, "removed", None);
                if error_flags & fError_withdrawn == 0 {
                    error_flags |= fError_restricted;
                }
            }
            CID2_Error::eSeverity_unsupported_command => {
                self.x_id2_base().set_avoid(fAvoidRequest_nested_get_blob_info);
                error_flags |= fError_bad_command;
            }
            CID2_Error::eSeverity_invalid_arguments => error_flags |= fError_bad_command,
            _ => {}
        }
        error_flags
    }

    /// `x_GetError(result, reply)`
    fn x_get_errors(&self, result: &CReaderRequestResult, reply: &CID2_Reply) -> R<TErrorFlags> {
        let mut errors = 0;
        for error in reply.error.iter().flatten() {
            errors |= self.x_get_error(result, error)?;
        }
        Ok(errors)
    }

    /// `x_GetMessageError(reply)`
    fn x_get_message_errors(&self, reply: &CID2_Reply) -> TErrorFlags {
        reply.error.iter().flatten().fold(0, |errors, error| errors | self.x_get_message_error(error))
    }

    /// `x_GetBlobStateFromID2` if the reply has a state, or else `x_GetBlobState`
    fn x_get_blob_state(&self, blob_id: &CBlob_id, loaded_set: &mut SId2LoadedSet, id2_state: Option<i32>, reply: &CID2_Reply, errors_ptr: &mut TErrorFlags) -> TBlobState {
        let mut blob_state = 0;
        if let Some(id2_state) = id2_state {
            let has = |bit: i32| id2_state & (1 << bit) != 0;
            for (bit, state) in [
                (eID2_Blob_State_suppressed_temp, fState_suppress_temp),
                (eID2_Blob_State_suppressed, fState_suppress_perm),
                (eID2_Blob_State_dead, fState_dead),
                (eID2_Blob_State_protected, fState_confidential | fState_no_data),
                (eID2_Blob_State_withdrawn, fState_withdrawn | fState_no_data),
            ] {
                if has(bit) {
                    blob_state |= state;
                }
            }
            if blob_state != 0 {
                *loaded_set.m_BlobStates.entry(blob_id.clone()).or_default() |= blob_state;
            }
            return blob_state;
        }

        if let Some(state) = loaded_set.m_BlobStates.get(blob_id) {
            return *state;
        }
        let errors = self.x_get_message_errors(reply);
        *errors_ptr = errors;
        if errors & fError_no_data != 0 {
            blob_state |= fState_no_data;
            if errors & fError_restricted != 0 {
                blob_state |= fState_confidential;
            }
            if errors & fError_withdrawn != 0 {
                blob_state |= fState_withdrawn;
            }
        }
        if errors & fError_warning_dead != 0 {
            blob_state |= fState_dead;
        }
        if errors & fError_suppressed_perm != 0 {
            blob_state |= fState_suppress_perm;
        } else if errors & fError_suppressed_temp != 0 {
            blob_state |= fState_suppress_temp;
        }
        blob_state
    }

    fn x_process_reply(&self, result: &CReaderRequestResult, loaded_set: &mut SId2LoadedSet, main_reply: &CID2_Reply, request: &CID2_Request) -> R<()> {
        let error = self.x_get_errors(result, main_reply)?;
        if error & fError_bad_connection != 0 {
            NCBI_THROW!(CLoaderException, eConnectionFailed, "CId2ReaderBase: connection failed");
        }
        if error & fError_failed_command != 0 {
            let mut text = b"CId2ReaderBase: failed command reply: ".to_vec();
            let mut out = CObjectOStreamAsn::new(eFNP_Default);
            out.write(main_reply)?;
            out.write(request)?;
            text.extend(out.into_bytes());
            err_post_id2(17, eDiag_Error, text);
            NCBI_THROW!(CLoaderException, eOtherError, "CId2ReaderBase: failed command");
        }
        use CID2_Reply_C_Reply::*;
        match &main_reply.reply {
            e_Get_seq_id(reply) => self.x_process_get_seq_id(result, loaded_set, main_reply, &reply.request, Some(reply)),
            e_Get_blob_id(reply) => self.x_process_get_blob_id(result, loaded_set, main_reply, reply)?,
            e_Get_blob(reply) => self.x_process_get_blob(result, loaded_set, main_reply, reply)?,
            e_Get_split_info(reply) => self.x_process_get_split_info(result, loaded_set, main_reply, reply)?,
            e_Get_chunk(reply) => self.x_process_get_chunk(result, reply)?,
            e_Empty(()) => self.x_process_empty_reply(result, loaded_set, main_reply, request),
            _ => {}
        }
        Ok(())
    }

    fn x_process_empty_reply(&self, result: &CReaderRequestResult, loaded_set: &mut SId2LoadedSet, main_reply: &CID2_Reply, main_request: &CID2_Request) {
        if self.x_get_message_errors(main_reply) & fError_no_data == 0 {
            return;
        }
        let no_blob_ids = |request: &CID2_Request_Get_Blob_Id| {
            if let CID2_Seq_id::e_Seq_id(id) = &request.seq_id.seq_id {
                self.set_and_save_no_seq_id_blob_ids(result, &CSeq_id_Handle::get_handle(id), fState_no_data);
            }
        };
        match &main_request.request {
            CID2_Request_C_Request::e_Get_seq_id(request) => self.x_process_get_seq_id(result, loaded_set, main_reply, request, None),
            CID2_Request_C_Request::e_Get_blob_id(request) => no_blob_ids(request),
            CID2_Request_C_Request::e_Get_blob_info(request) => {
                if let CID2_Request_Get_Blob_Info_C_Blob_id::e_Resolve(resolve) = &request.blob_id {
                    no_blob_ids(&resolve.request);
                }
            }
            _ => {}
        }
    }

    /// `x_ProcessGetSeqId`, `x_ProcessGetSeqIdSeqId`
    fn x_process_get_seq_id(&self, result: &CReaderRequestResult, loaded_set: &mut SId2LoadedSet, main_reply: &CID2_Reply, req: &CID2_Request_Get_Seq_id, reply: Option<&CID2_Reply_Get_Seq_id>) {
        type C = CID2_Request_Get_Seq_id;
        let CID2_Seq_id::e_Seq_id(seq_id) = &req.seq_id else { return };
        let seq_id = &CSeq_id_Handle::get_handle(seq_id);
        let type_ = req.get_seq_id_type();
        let is_all = type_ & C::eSeq_id_type_all == C::eSeq_id_type_all;
        let mut state = 0;
        let errors = self.x_get_message_errors(main_reply);
        if errors & fError_no_data != 0 && (type_ == C::eSeq_id_type_any || is_all) {
            // no Seq-ids
            state |= fState_no_data;
            if errors & fError_restricted != 0 {
                state |= fState_confidential;
            }
            if errors & fError_withdrawn != 0 {
                state |= fState_withdrawn;
            }
            self.set_and_save_no_seq_id_seq_ids(result, seq_id, state);
            if type_ & C::eSeq_id_type_gi != 0 {
                CLoadLockGi::set_loaded_in(result, seq_id, SGiFound::default());
            }
            if type_ & C::eSeq_id_type_text != 0 {
                CLoadLockAcc::set_loaded_in(result, seq_id, SAccVerFound::default());
            }
            if type_ & C::eSeq_id_type_taxid != 0 {
                CLoadLockTaxId::set_loaded_in(result, seq_id, INVALID_TAX_ID);
            }
            if type_ & C::eSeq_id_type_seq_length != 0 {
                CLoadLockLength::set_loaded_in(result, seq_id, kInvalidSeqPos);
            }
            if type_ & C::eSeq_id_type_seq_mol != 0 {
                CLoadLockType::set_loaded_in(result, seq_id, STypeFound::default());
            }
            return;
        }

        let reply_ids: &[CSeq_id] = reply.and_then(|x| x.seq_id.as_deref()).unwrap_or_default();
        let mut got_no_ids = false;
        if is_all {
            let seq_ids: Vec<_> = reply_ids.iter().filter(|id| type_ == C::eSeq_id_type_all || !sx_is_special_id(id)).map(CSeq_id_Handle::get_handle).collect();
            if reply.is_none_or(|x| x.end_of_reply.is_some()) {
                got_no_ids = seq_ids.is_empty();
                self.set_and_save_seq_id_seq_ids(result, seq_id, CFixedSeq_ids::new(seq_ids, state));
            } else {
                loaded_set.m_Seq_ids.insert(seq_id.clone(), (state, seq_ids));
            }
        }

        if type_ & C::eSeq_id_type_gi != 0 {
            let mut ret = SGiFound::default();
            if let Some(gi) = reply_ids.iter().find_map(|id| if let CSeq_id::e_Gi(gi) = id { Some(*gi) } else { None }) {
                ret.gi = gi;
            }
            ret.sequence_found = !got_no_ids;
            CLoadLockGi::set_loaded_in(result, seq_id, ret);
        }

        if type_ & C::eSeq_id_type_text != 0 {
            let acc_ver = reply_ids.iter().find(|id| id.get_textseq_id().is_some()).cloned();
            CLoadLockAcc::set_loaded_in(result, seq_id, SAccVerFound { sequence_found: !got_no_ids, acc_ver });
        }

        if type_ & C::eSeq_id_type_taxid != 0
            && let Some(taxid) = s_find_special_id(reply_ids, kSpecialId_taxid).filter(|x| *x != INVALID_TAX_ID)
        {
            CLoadLockTaxId::set_loaded_in(result, seq_id, taxid);
        }

        if type_ & C::eSeq_id_type_seq_length != 0 {
            let length = s_find_special_id(reply_ids, kSpecialId_length).map_or(kInvalidSeqPos, |x| x as TSeqPos);
            if length != kInvalidSeqPos || got_no_ids {
                CLoadLockLength::set_loaded_in(result, seq_id, length);
            }
        }

        if type_ & C::eSeq_id_type_seq_mol != 0 {
            let type_ = s_find_special_id(reply_ids, kSpecialId_type).map(|type_| STypeFound { sequence_found: true, type_ });
            if type_.is_some() || got_no_ids {
                CLoadLockType::set_loaded_in(result, seq_id, type_.unwrap_or_default());
            }
        }
    }

    fn x_process_get_blob_id(&self, result: &CReaderRequestResult, loaded_set: &mut SId2LoadedSet, main_reply: &CID2_Reply, reply: &CID2_Reply_Get_Blob_Id) -> R<()> {
        let seq_id = &reply.seq_id;
        let idh = CSeq_id_Handle::get_handle(seq_id);
        let src_blob_id = CUnassignedMember::get(&reply.blob_id, "CID2_Reply_Get_Blob_Id::GetBlob_id()", "NCBI-ID2Access::ID2-Reply-Get-Blob-Id.blob-id")?;
        let blob_id = get_blob_id(src_blob_id);
        let mut errors = 0;
        let mut blob_state = self.x_get_blob_state(&blob_id, loaded_set, reply.blob_state, main_reply, &mut errors);
        if blob_state & fState_no_data != 0 {
            self.set_and_save_no_seq_id_blob_ids(result, &idh, blob_state);
            return Ok(());
        }
        if blob_state == 0 && errors & fError_warning != 0 {
            blob_state |= fState_other_error;
        }
        if blob_state != 0 {
            *loaded_set.m_BlobStates.entry(blob_id.clone()).or_default() |= blob_state;
        }
        let ids = loaded_set.m_Blob_ids.entry(idh).or_default();
        ids.0 |= blob_state;

        let mut mask = if blob_id.get_sub_sat() == CID2_Blob_Id::eSub_sat_main && reply.annot_info.is_none()
            || (CProcessor_ExtAnnot::eSat_VDB_WGS_MIN..=CProcessor_ExtAnnot::eSat_VDB_WGS_MAX).contains(&blob_id.get_sat())
        {
            fBlobHasAllLocal
        } else {
            match seq_id {
                CSeq_id::e_General(dbtag) if dbtag.tag.get_id8().is_ok_and(|id| matches!(dbtag.tag, CObject_id::e_Id(_)) && id == blob_id.get_sat_key() as u32 as i64) => fBlobHasAllLocal,
                _ => fBlobHasExtAnnot,
            }
        };
        let blob_info = ids.1.entry(blob_id.clone()).or_default();
        if let Some(annot_info) = &reply.annot_info
            && mask == fBlobHasExtAnnot
        {
            blob_info.m_AnnotInfo = annot_info.clone();
            for info in annot_info {
                if info.name.as_ref().is_some_and(|x| x.starts_with(b"NA")) {
                    mask &= fBlobHasNamedAnnot;
                    if info.feat.is_some() {
                        mask |= fBlobHasNamedFeat;
                    }
                    if info.graph.is_some() {
                        mask |= fBlobHasNamedGraph;
                    }
                    if info.align.is_some() {
                        mask |= fBlobHasNamedAlign;
                    }
                }
            }
        }
        blob_info.m_ContentMask = mask;
        if let Some(version) = src_blob_id.version.filter(|x| *x > 0) {
            result.set_loaded_blob_version(&blob_id, version);
        }
        Ok(())
    }

    /// The version in a reply
    fn x_set_blob_version(&self, result: &CReaderRequestResult, blob_id: &CBlob_id, version: Option<i32>) {
        match version.filter(|x| *x > 0) {
            Some(version) => result.set_loaded_blob_version(blob_id, version),
            None => {
                // set default blob version
                if !CLoadLockBlobVersion::new(result, blob_id).is_loaded() {
                    result.set_loaded_blob_version(blob_id, 0);
                }
            }
        }
    }

    /// The part of an entry that is to be loaded, none if all is
    fn x_select_main_chunk(&self, blob: &mut CLoadLockBlob, blob_id: &CBlob_id, subcode: i32, reply: &str) -> R<Option<TChunkId>> {
        let mut chunk_id = kMain_ChunkId;
        if blob.is_loaded_blob() {
            if blob.needs_delayed_main_chunk() {
                chunk_id = kDelayedMain_ChunkId;
                blob.select_chunk(chunk_id)?;
            }
            if blob.is_loaded_chunk() {
                self.x_id2_base().set_avoid(fAvoidRequest_nested_get_blob_info);
                err_post_id2(subcode, eDiag_Info, STR!("CId2ReaderBase: ", reply, ": blob already loaded: ", blob_id.to_string()));
                return Ok(None);
            }
        }
        Ok(Some(chunk_id))
    }

    fn x_process_get_blob(&self, result: &CReaderRequestResult, loaded_set: &mut SId2LoadedSet, main_reply: &CID2_Reply, reply: &CID2_Reply_Get_Blob) -> R<()> {
        let blob_id = &get_blob_id(&reply.blob_id);
        let has_version = reply.blob_id.version.is_some_and(|x| x > 0);
        if has_version {
            self.x_set_blob_version(result, blob_id, reply.blob_id.version);
        }

        let blob_state = self.x_get_blob_state(blob_id, loaded_set, reply.blob_state, main_reply, &mut 0);
        if blob_state & fState_no_data != 0 {
            return self.set_and_save_no_blob(result, blob_id, blob_state);
        }
        if !has_version {
            self.x_set_blob_version(result, blob_id, None);
        }

        let Some(data) = &reply.data else {
            // assume only blob info reply
            if blob_state != 0 {
                *loaded_set.m_BlobStates.entry(blob_id.clone()).or_default() |= blob_state;
            }
            return Ok(());
        };
        if data.data.is_empty() {
            let msg = STR!("CId2ReaderBase: ID2-Reply-Get-Blob: no data in reply: ", blob_id.to_string());
            if reply.get_split_version() != 0 && data.get_data_type() == CID2_Reply_Data::eData_type_seq_entry {
                // Skeleton Seq-entry could be attached to the split-info
                err_post_id2(6, eDiag_Warning, msg);
                return Ok(());
            }
            err_post_id2(7, eDiag_Error, msg);
            return self.set_and_save_no_blob(result, blob_id, blob_state);
        }

        if reply.get_split_version() != 0 {
            // split info will follow, postpone parsing of this blob
            loaded_set.m_Skeletons.insert(blob_id.clone(), data.clone());
            return Ok(());
        }

        let mut blob = CLoadLockBlob::new(result, blob_id);
        let Some(chunk_id) = self.x_select_main_chunk(&mut blob, blob_id, 4, "ID2-Reply-Get-Blob")? else { return Ok(()) };
        if blob_state != 0 {
            result.set_loaded_blob_state(blob_id, blob_state);
        }
        if reply.blob_id.get_sub_sat() == CID2_Blob_Id::eSub_sat_snp {
            return CProcessor_SE_SNP::process_blob_from_id2_data(result, blob_id, chunk_id, data);
        }
        CProcessor_ID2::process_data(result, blob_id, blob_state, chunk_id, data, 0, None)
    }

    fn x_process_get_split_info(&self, result: &CReaderRequestResult, loaded_set: &mut SId2LoadedSet, main_reply: &CID2_Reply, reply: &CID2S_Reply_Get_Split_Info) -> R<()> {
        let blob_id = &get_blob_id(&reply.blob_id);
        let has_version = reply.blob_id.version.is_some_and(|x| x > 0);
        if has_version {
            self.x_set_blob_version(result, blob_id, reply.blob_id.version);
        }
        let Some(data) = &reply.data else {
            err_post_id2(11, eDiag_Error, STR!("CId2ReaderBase: ID2S-Reply-Get-Split-Info: no data in reply: ", blob_id.to_string()));
            return Ok(());
        };
        if !has_version {
            self.x_set_blob_version(result, blob_id, None);
        }

        let mut blob = CLoadLockBlob::new(result, blob_id);
        let Some(chunk_id) = self.x_select_main_chunk(&mut blob, blob_id, 10, "ID2S-Reply-Get-Split-Info")? else { return Ok(()) };

        let blob_state = self.x_get_blob_state(blob_id, loaded_set, reply.blob_state, main_reply, &mut 0);
        if blob_state & fState_no_data != 0 {
            return self.set_and_save_no_blob(result, blob_id, blob_state);
        }

        if blob_state != 0 {
            result.set_loaded_blob_state(blob_id, blob_state);
        }
        CProcessor_ID2::process_data(result, blob_id, blob_state, chunk_id, data, reply.split_version, loaded_set.m_Skeletons.get(blob_id))?;
        loaded_set.m_Skeletons.remove(blob_id);
        Ok(())
    }

    fn x_process_get_chunk(&self, result: &CReaderRequestResult, reply: &CID2S_Reply_Get_Chunk) -> R<()> {
        let blob_id = &get_blob_id(&reply.blob_id);
        let Some(data) = &reply.data else {
            err_post_id2(14, eDiag_Error, STR!("CId2ReaderBase: ID2S-Reply-Get-Chunk: no data in reply: ", blob_id.to_string()));
            return Ok(());
        };
        if !CLoadLockBlob::new(result, blob_id).is_loaded_blob() {
            err_post_id2(13, eDiag_Error, STR!("CId2ReaderBase: ID2S-Reply-Get-Chunk: blob is not loaded yet: ", blob_id.to_string()));
            return Ok(());
        }
        CProcessor_ID2::process_data(result, blob_id, 0, reply.chunk_id.0, data, 0, None)
    }

    /// The loads of a length, a type or a tax id
    fn x_load_value(
        &self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, avoid: TAvoidRequests, seq_id_type: i32, is_loaded: impl Fn() -> bool,
        base: fn(&CReaderRequestResult, &CSeq_id_Handle) -> R<bool>,
    ) -> R<bool> {
        if self.x_id2_base().avoid(avoid) {
            return base(result, seq_id);
        }
        if is_loaded() {
            return Ok(true);
        }
        self.x_process_request(result, s_get_seq_id_request(seq_id, seq_id_type), None)?;
        if !is_loaded() {
            // the server doesn't know the request: the next try is without it
            self.x_id2_base().set_avoid(avoid);
        }
        Ok(true)
    }
}

impl<T: CId2ReaderBase> CId2ReaderBaseImpl for T {}

impl<T: CId2ReaderBase> CReader for T {
    fn base(&self) -> &CReaderBase {
        self.x_base()
    }

    fn get_maximum_connections_limit(&self) -> i32 {
        self.x_get_maximum_connections_limit()
    }

    fn x_add_connection_slot(&self, conn: TConn) {
        self.x_add_slot(conn);
    }

    fn x_remove_connection_slot(&self, conn: TConn) {
        self.x_remove_slot(conn);
    }

    fn x_disconnect_at_slot(&self, conn: TConn, failed: bool) {
        self.x_disconnect(conn, failed);
    }

    fn x_connect_at_slot(&self, conn: TConn) -> R<()> {
        self.x_connect(conn)
    }

    fn load_seq_id_seq_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> R<bool> {
        let ids = CLoadLockSeqIds::new(result, seq_id);
        if !ids.is_loaded() {
            self.x_process_request(result, s_get_seq_id_request(seq_id, CID2_Request_Get_Seq_id::eSeq_id_type_all), None)?;
        }
        Ok(true)
    }

    fn load_seq_id_gi(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> R<bool> {
        let lock = CLoadLockGi::new(result, seq_id);
        if lock.is_loaded() {
            return Ok(true);
        }
        self.x_process_request(result, s_get_seq_id_request(seq_id, CID2_Request_Get_Seq_id::eSeq_id_type_all), None)?;
        if !lock.is_loaded() {
            return CReaderBase::load_seq_id_gi(result, seq_id);
        }
        Ok(true)
    }

    fn load_seq_id_acc_ver(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> R<bool> {
        let lock = CLoadLockAcc::new(result, seq_id);
        if lock.is_loaded() {
            return Ok(true);
        }
        self.x_process_request(result, s_get_seq_id_request(seq_id, CID2_Request_Get_Seq_id::eSeq_id_type_all), None)?;
        if lock.is_loaded() {
            return Ok(true);
        }
        // load via full Seq-ids list
        CReaderBase::load_seq_id_acc_ver(result, seq_id)
    }

    fn load_seq_id_tax_id(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> R<bool> {
        let lock = CLoadLockTaxId::new(result, seq_id);
        let seq_id_type = CID2_Request_Get_Seq_id::eSeq_id_type_taxid;
        self.x_load_value(result, seq_id, fAvoidRequest_for_Seq_id_taxid, seq_id_type, || lock.is_loaded(), CReaderBase::load_seq_id_tax_id)
    }

    fn load_sequence_length(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> R<bool> {
        let lock = CLoadLockLength::new(result, seq_id);
        let seq_id_type = CID2_Request_Get_Seq_id::eSeq_id_type_all | CID2_Request_Get_Seq_id::eSeq_id_type_seq_length;
        self.x_load_value(result, seq_id, fAvoidRequest_for_Seq_id_length, seq_id_type, || lock.is_loaded(), CReaderBase::load_sequence_length)
    }

    fn load_sequence_type(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> R<bool> {
        let lock = CLoadLockType::new(result, seq_id);
        let seq_id_type = CID2_Request_Get_Seq_id::eSeq_id_type_all | CID2_Request_Get_Seq_id::eSeq_id_type_seq_mol;
        self.x_load_value(result, seq_id, fAvoidRequest_for_Seq_id_type, seq_id_type, || lock.is_loaded(), CReaderBase::load_sequence_type)
    }

    fn load_seq_id_blob_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, sel: Option<&SAnnotSelector>) -> R<bool> {
        if !CLoadLockBlobIds::new(result, seq_id).is_loaded() {
            self.x_process_request(result, s_request(CID2_Request_C_Request::e_Get_blob_id(s_get_blob_id_request(seq_id.get_seq_id()).into())), sel)?;
        }
        Ok(true)
    }

    fn load_blob_state(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<bool> {
        let lock = CLoadLockBlobState::new(result, blob_id);
        if lock.is_loaded() {
            return Ok(true);
        }
        self.x_process_request(result, s_get_blob_request(blob_id, false), None)?;
        if CProcessor_ExtAnnot::is_ext_annot(blob_id) && !lock.is_loaded() {
            err_post_id2(5, eDiag_Error, STR!("ExtAnnot blob state is not loaded: ", blob_id.to_string()));
            result.set_loaded_blob_state(blob_id, 0);
        }
        Ok(true)
    }

    fn load_blob_version(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<bool> {
        let lock = CLoadLockBlobVersion::new(result, blob_id);
        if lock.is_loaded() {
            return Ok(true);
        }
        self.x_process_request(result, s_get_blob_request(blob_id, false), None)?;
        if CProcessor_ExtAnnot::is_ext_annot(blob_id) && !lock.is_loaded() {
            err_post_id2(9, eDiag_Error, STR!("ExtAnnot blob version is not loaded: ", blob_id.to_string()));
            result.set_loaded_blob_version(blob_id, 0);
        }
        Ok(true)
    }

    fn load_blobs_of_id(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, mask: TContentsMask, sel: Option<&SAnnotSelector>) -> R<bool> {
        let ids = CLoadLockBlobIds::new(result, seq_id);
        if !ids.is_loaded() && (self.x_id2_base().avoid(fAvoidRequest_nested_get_blob_info) || mask & fBlobHasAllLocal == 0) && !self.load_seq_id_blob_ids(result, seq_id, sel)? {
            return Ok(false);
        }
        if ids.is_loaded() {
            // shortcut - we know Seq-id -> Blob-id resolution
            return self.load_blobs(result, &ids, mask, sel);
        }
        self.x_process_request(result, s_get_blob_of_id_request(result, seq_id)?, sel)?;
        Ok(ids.is_loaded())
    }

    fn load_blobs(&self, result: &CReaderRequestResult, blobs: &CLoadLockBlobIds, mask: TContentsMask, sel: Option<&SAnnotSelector>) -> R<bool> {
        let max_request_size = get_max_chunks_request_size()?;
        let mut packet = CID2_Request_Packet::default();
        for info in blobs.get_data().get() {
            let blob_id = info.get_blob_id();
            if !info.matches(mask) {
                // skip this blob
                continue;
            }
            if CLoadLockBlob::new(result, blob_id).is_loaded_blob() || s_load_special_blob(result, Some(info), blob_id)? {
                continue;
            }

            packet.push(s_get_blob_request(blob_id, true));
            if limit_chunks_requests(max_request_size) && packet.len() >= max_request_size {
                self.x_process_packet(result, &mut packet, sel)?;
                packet.clear();
            }
        }
        if !packet.is_empty() {
            self.x_process_packet(result, &mut packet, sel)?;
        }
        Ok(true)
    }

    fn load_blob(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<bool> {
        if !CLoadLockBlob::new(result, blob_id).is_loaded_blob() && !s_load_special_blob(result, None, blob_id)? {
            self.x_process_request(result, s_get_blob_request(blob_id, true), None)?;
        }
        Ok(true)
    }

    fn load_chunk(&self, result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId) -> R<bool> {
        let blob = CLoadLockBlob::with_chunk(result, blob_id, chunk_id)?;
        if blob.is_loaded_chunk() {
            return Ok(true);
        }

        if chunk_id == kDelayedMain_ChunkId {
            self.x_process_request(result, s_get_blob_request(blob_id, true), None)?;
            s_check_loaded_chunk(&blob, blob_id, 2)?;
        } else {
            self.x_process_request(result, s_get_chunks_request(&blob, blob_id, &[chunk_id])?, None)?;
        }
        Ok(true)
    }

    fn load_chunks(&self, result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_ids: &[TChunkId]) -> R<bool> {
        if let [id] = chunk_ids {
            return self.load_chunk(result, blob_id, *id);
        }

        let max_request_size = get_max_chunks_request_size()?;
        if separate_chunks_requests(max_request_size) {
            let mut ret = false;
            for id in chunk_ids {
                ret |= self.load_chunk(result, blob_id, *id)?;
            }
            return Ok(ret);
        }
        let mut blob = CLoadLockBlob::new(result, blob_id);
        debug_assert!(blob.is_loaded_blob());

        let mut packet = CID2_Request_Packet::default();
        let mut chunks = vec![];
        let mut ext_chunks = vec![];
        for id in chunk_ids {
            blob.select_chunk(*id)?;
            if blob.is_loaded_chunk() {
                continue;
            }
            if *id == kDelayedMain_ChunkId {
                packet.push(s_get_blob_request(blob_id, true));
                ext_chunks.push(*id);
                if limit_chunks_requests(max_request_size) && packet.len() >= max_request_size {
                    // Request collected chunks
                    self.x_process_packet(result, &mut packet, None)?;
                    loaded_chunks_packet(result, &ext_chunks, blob_id)?;
                    packet.clear();
                    ext_chunks.clear();
                }
            } else {
                chunks.push(*id);
                if limit_chunks_requests(max_request_size) && chunks.len() >= max_request_size {
                    // Process collected chunks
                    self.x_process_request(result, s_get_chunks_request(&blob, blob_id, &chunks)?, None)?;
                    chunks.clear();
                }
            }
        }
        if !chunks.is_empty() {
            let chunks_req = s_get_chunks_request(&blob, blob_id, &chunks)?;
            if limit_chunks_requests(max_request_size) && packet.len() + chunks.len() > max_request_size {
                // process chunks separately from packet
                self.x_process_request(result, chunks_req, None)?;
            } else {
                // Use the same packet for chunks
                packet.push(chunks_req);
            }
        }
        if !packet.is_empty() {
            self.x_process_packet(result, &mut packet, None)?;
            loaded_chunks_packet(result, &ext_chunks, blob_id)?;
        }
        Ok(true)
    }

    fn load_blob_chunks(&self, result: &CReaderRequestResult, chunk_ids: &TBlobChunkIds) -> R<bool> {
        let max_request_size = get_max_chunks_request_size()?;
        if separate_chunks_requests(max_request_size) {
            let mut ret = false;
            for (blob_id, chunks) in chunk_ids {
                ret |= self.load_chunks(result, blob_id, chunks)?;
            }
            return Ok(ret);
        }
        let mut packet = CID2_Request_Packet::default();
        let mut requested_chunks: TBlobChunkIds = vec![];
        let mut requested_count = 0;
        let process = |packet: &mut CID2_Request_Packet, requested_chunks: &mut TBlobChunkIds| -> R<()> {
            self.x_process_packet(result, packet, None)?;
            for (blob_id, chunks) in requested_chunks.iter() {
                loaded_chunks_packet(result, chunks, blob_id)?;
            }
            packet.clear();
            requested_chunks.clear();
            Ok(())
        };
        for (blob_id, chunks) in chunk_ids {
            let mut blob = CLoadLockBlob::new(result, blob_id);
            debug_assert!(blob.is_loaded_blob());

            // whether the last request is for chunks of this entry
            let mut has_chunks_list = false;
            for id in chunks {
                blob.select_chunk(*id)?;
                if blob.is_loaded_chunk() {
                    continue;
                }
                if *id == kDelayedMain_ChunkId {
                    debug_assert!(!has_chunks_list);
                    packet.push(s_get_blob_request(blob_id, true));
                    requested_chunks.push((blob_id.clone(), vec![]));
                } else {
                    if !has_chunks_list {
                        packet.push(s_get_chunks_request(&blob, blob_id, &[])?);
                        requested_chunks.push((blob_id.clone(), vec![]));
                        has_chunks_list = true;
                    }
                    if let CID2_Request_C_Request::e_Get_chunks(get_chunks) = &mut packet.last_mut().unwrap().request {
                        get_chunks.chunks.push(CID2S_Chunk_Id(*id));
                    }
                }
                requested_chunks.last_mut().unwrap().1.push(*id);
                requested_count += 1;
                if limit_chunks_requests(max_request_size) && requested_count >= max_request_size {
                    // Request collected chunks
                    process(&mut packet, &mut requested_chunks)?;
                    requested_count = 0;
                    has_chunks_list = false;
                }
            }
        }
        if requested_count != 0 {
            process(&mut packet, &mut requested_chunks)?;
        }
        Ok(true)
    }

    fn load_blob_set(&self, result: &CReaderRequestResult, seq_ids: &[CSeq_id_Handle]) -> R<bool> {
        let max_request_size = get_max_chunks_request_size()?;
        if separate_chunks_requests(max_request_size) {
            let mut ret = false;
            for id in seq_ids {
                ret |= self.load_blobs_of_id(result, id, fBlobHasCore, None)?;
            }
            return Ok(ret);
        }

        let mut loaded_blob_ids = false;
        let mut processed_requests = 0;
        if self.x_id2_base().avoid(fAvoidRequest_nested_get_blob_info) {
            if !self.x_load_seq_id_blob_ids_set(result, seq_ids)? {
                return Ok(false);
            }
            loaded_blob_ids = true;
        }

        let mut load_blob_ids = BTreeSet::new();
        let mut packet = CID2_Request_Packet::default();
        for id in seq_ids {
            if !loaded_blob_ids && self.x_id2_base().avoid(fAvoidRequest_nested_get_blob_info) {
                if !self.x_load_seq_id_blob_ids_set(result, seq_ids)? {
                    return Ok(false);
                }
                loaded_blob_ids = true;
            }
            let ids = CLoadLockBlobIds::new(result, id);
            let mut requests = vec![];
            if ids.is_loaded() {
                // shortcut - we know Seq-id -> Blob-id resolution
                for info in ids.get_data().get() {
                    let blob_id = info.get_blob_id();
                    if info.get_contents_mask() & fBlobHasCore == 0
                        || CLoadLockBlob::new(result, blob_id).is_loaded_blob()
                        // already listed or processed
                        || !load_blob_ids.insert(blob_id.clone())
                    {
                        continue;
                    }
                    requests.push(s_get_blob_request(blob_id, true));
                }
            } else {
                requests.push(s_get_blob_of_id_request(result, id)?);
            }
            for req in requests {
                packet.push(req);
                if limit_chunks_requests(max_request_size) && packet.len() >= max_request_size {
                    processed_requests += packet.len();
                    self.x_process_packet(result, &mut packet, None)?;
                    packet.clear();
                }
            }
        }
        if !packet.is_empty() {
            processed_requests += packet.len();
            self.x_process_packet(result, &mut packet, None)?;
        }
        Ok(processed_requests != 0 || loaded_blob_ids)
    }
}

