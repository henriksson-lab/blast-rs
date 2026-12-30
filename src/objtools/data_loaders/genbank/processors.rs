//! objtools/data_loaders/genbank/processors: makes entries, or parts of them, of the data that a reader gets.
//!
//! Left out: the formats of the cache on disk, writers, statistics and output for debugging.
//! Unknown members are skipped in binary data only, the format that servers send.
use super::blob_id::*;
use super::id2::reader_id2::s_read;
use super::reader_snp::CSeq_annot_SNP_Info_Reader;
use super::request_result::*;
use super::wgsmaster::CWGSMasterSupport;
use crate::connect::ncbi_conn_stream::CConn_IOStream;
use crate::corelib::ncbi_param::{get_param_bool, get_param_int8};
use crate::corelib::ncbidiag::{eDiag_Error, eDiag_Info, err_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::id1::*;
use crate::objects::id2::CID2_Reply_Data;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqsplit::*;
use crate::objects::{CDbtag, CObject_id, CSeqFeatData, CSeqFeatData_ESubtype, CSeq_entry, CSeq_id, TGi};
use crate::objmgr::snp_annot_info::CTSE_SetObjectInfo;
use crate::objmgr::objmgr_exception::CLoaderException;
use crate::objmgr::split_parser::CSplitParser;
use crate::objmgr::tse_chunk_info::{CTSE_Chunk_Info, SAnnotTypeSelector};
use crate::objmgr::tse_info::{fState_confidential, fState_dead, fState_no_data, fState_suppress_perm, fState_suppress_temp, fState_withdrawn};
use crate::serial::CSerialObject;
use crate::serial::objistrasn::CObjectIStreamAsn;
use crate::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use crate::serial::objistrxml::CObjectIStreamXml;
use crate::util::compress::streambuf::CCompressionStreambuf;
use crate::util::range::TSeqRange;
use crate::util::compress::zlib::{CZipDecompressor, decompress_buffer};
use crate::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::io::Read;
use std::sync::{Arc, OnceLock};

/// `NCBI_ERRCODE_X` of `Objtools_Rd_Process`
const NCBI_ERRCODE_Objtools_Rd_Process: i32 = 1414;

type R<T> = Result<T, CException>;

/// `TrySNPSplit`
pub fn try_snp_split() -> R<bool> {
    get_param_bool("GENBANK", "SNP_SPLIT", "GENBANK_SNP_SPLIT", true)
}

/// `GetGiOffset`: the difference between the gis of the object manager and those of the server
fn get_gi_offset() -> R<i64> {
    static gi_offset: OnceLock<i64> = OnceLock::new();
    if let Some(offset) = gi_offset.get() {
        return Ok(*offset);
    }
    let offset = get_param_int8("GENBANK", "GI_OFFSET", "GENBANK_GI_OFFSET", 0)?;
    Ok(*gi_offset.get_or_init(|| offset))
}

fn offset_gi(gi: &mut TGi, offset: i64) {
    if *gi != 0 {
        *gi = gi.wrapping_add(offset);
    }
}

pub fn convert_gi_from_om(mut gi: TGi) -> R<TGi> {
    offset_gi(&mut gi, get_gi_offset()?.wrapping_neg());
    Ok(gi)
}

pub fn convert_gi_to_om(mut gi: TGi) -> R<TGi> {
    offset_gi(&mut gi, get_gi_offset()?);
    Ok(gi)
}

fn offset_id(id: &mut CSeq_id, offset: i64) {
    match id {
        CSeq_id::e_Gi(gi) => offset_gi(gi, offset),
        CSeq_id::e_General(dbtag) => {
            // The original also has the ids "gnl|NAnnot|12345:NA000012345.1" here, but reads the number in a way that fails.
            if dbtag.db.len() >= 6
                && dbtag.db[..6].eq_ignore_ascii_case(b"ANNOT:")
                && let Ok(id8) = dbtag.tag.get_id8()
                && id8 != 0
            {
                // External annotation virtual sequence id: gnl|Annot:SNP|12345; offset only non-zero GIs
                dbtag.tag = CObject_id::from_id8(id8.wrapping_add(offset));
            }
        }
        _ => {}
    }
}

fn offset_all_gis(obj: &mut impl CSerialObject, offset: i64) {
    if offset == 0 {
        return;
    }
    obj.iterate_objects(&mut |x| {
        if let Some(id) = x.downcast_mut::<CSeq_id>() {
            offset_id(id, offset);
        }
        // ID1
        else if let Some(req) = x.downcast_mut::<CID1server_request>() {
            use CID1server_request::*;
            if let e_Getseqidsfromgi(gi) | e_Getgihist(gi) | e_Getgirev(gi) | e_Getgistate(gi) = req {
                offset_gi(gi, offset);
            }
        } else if let Some(x) = x.downcast_mut::<CID1server_maxcomplex>() {
            offset_gi(&mut x.gi, offset);
        } else if let Some(CID1server_back::e_Gotgi(gi)) = x.downcast_mut::<CID1server_back>() {
            offset_gi(gi, offset);
        } else if let Some(x) = x.downcast_mut::<CID1blob_info>() {
            offset_gi(&mut x.gi, offset);
        }
        // ID2
        else if let Some(CID2S_Seq_loc::e_Whole_gi(gi)) = x.downcast_mut::<CID2S_Seq_loc>() {
            offset_gi(gi, offset);
        } else if let Some(x) = x.downcast_mut::<CID2S_Gi_Range>() {
            offset_gi(&mut x.start, offset);
        } else if let Some(x) = x.downcast_mut::<CID2S_Gi_Interval>() {
            offset_gi(&mut x.gi, offset);
        } else if let Some(x) = x.downcast_mut::<CID2S_Gi_Ints>() {
            offset_gi(&mut x.gi, offset);
        } else if let Some(CID2S_Bioseq_Ids_C_E::e_Gi(gi)) = x.downcast_mut::<CID2S_Bioseq_Ids_C_E>() {
            offset_gi(gi, offset);
        } else if let Some(CID2S_Chunk_Data_C_Id::e_Gi(gi)) = x.downcast_mut::<CID2S_Chunk_Data_C_Id>() {
            offset_gi(gi, offset);
        }
    });
}

pub fn offset_all_gis_from_om(obj: &mut impl CSerialObject) -> R<()> {
    offset_all_gis(obj, get_gi_offset()?.wrapping_neg());
    Ok(())
}

pub fn offset_all_gis_to_om(obj: &mut impl CSerialObject) -> R<()> {
    offset_all_gis(obj, get_gi_offset()?);
    Ok(())
}

/// `OffsetAllGisToOM(entry, set_info)`
fn offset_all_gis_to_om_with_info(entry: &mut CSeq_entry, set_info: &mut CTSE_SetObjectInfo) -> R<()> {
    let offset = get_gi_offset()?;
    if offset != 0 {
        offset_all_gis(entry, offset);
        for info in set_info.values_mut() {
            Arc::get_mut(info).expect("a table that nothing else has yet").offset_gi(offset);
        }
    }
    Ok(())
}

/// `blob_id<<'/'<<chunk_id`
fn s_chunk_name(blob_id: &CBlob_id, chunk_id: TChunkId) -> string {
    STR!(blob_id.to_string(), "/", chunk_id.to_string())
}

fn s_can_be_wgs_blob(blob_id: &CBlob_id) -> bool {
    !CProcessor_ExtAnnot::is_ext_annot(blob_id)
}

pub struct CProcessor_ID2;

impl CProcessor_ID2 {
    pub fn process_data(
        result: &CReaderRequestResult, blob_id: &CBlob_id, blob_state: TBlobState, chunk_id: TChunkId, data: &CID2_Reply_Data, split_version: i32,
        skel: Option<&CID2_Reply_Data>,
    ) -> Result<(), CException> {
        let blob = CLoadLockBlob::with_chunk(result, blob_id, chunk_id)?;
        if blob.is_loaded_chunk() {
            let msg = STR!("CProcessor_ID2: double load of ", s_chunk_name(blob_id, chunk_id));
            if chunk_id >= 0 {
                err_post_x(NCBI_ERRCODE_Objtools_Rd_Process, 4, eDiag_Info, &msg);
                return Ok(());
            }
            NCBI_THROW!(CLoaderException, eLoaderFailed, msg);
        }

        let is_main = chunk_id == kMain_ChunkId || chunk_id == kDelayedMain_ChunkId;
        match data.get_data_type() {
            CID2_Reply_Data::eData_type_seq_entry => {
                // plain seq-entry
                if split_version != 0 || skel.is_some() {
                    NCBI_THROW!(CLoaderException, eLoaderFailed, "CProcessor_ID2: plain Seq-entry with extra ID2S-Split-Info");
                }
                if !is_main {
                    NCBI_THROW!(CLoaderException, eLoaderFailed, "CProcessor_ID2: plain Seq-entry in chunk reply");
                }
                let mut entry: CSeq_entry = Self::x_read_data(data)?;

                result.set_loaded_blob_state(blob_id, blob_state);
                let mut setter = CLoadLockSetter::new(&blob)?;
                if !setter.is_loaded() {
                    offset_all_gis_to_om(&mut entry)?;
                    setter.set_seq_entry(entry, Default::default())?;
                    if s_can_be_wgs_blob(blob_id) && result.m_Loader.get_add_wgs_master_descr() {
                        CWGSMasterSupport::add_wgs_master(setter.get_tse())?;
                    }
                    setter.set_loaded()?;
                }
            }
            CID2_Reply_Data::eData_type_id2s_split_info => {
                // split info
                if !is_main {
                    NCBI_THROW!(CLoaderException, eLoaderFailed, "CProcessor_ID2: plain ID2S-Split-Info in non-main reply");
                }
                let mut split_info: CID2S_Split_Info = Self::x_read_data(data)?;

                if split_info.skeleton.is_none() {
                    // update skeleton field
                    let Some(skel) = skel else { NCBI_THROW!(CLoaderException, eLoaderFailed, "CProcessor_ID2: ID2S-Split-Info without skeleton Seq-entry") };
                    split_info.skeleton = Some(Self::x_read_data::<CSeq_entry>(skel)?.into());
                }

                result.set_loaded_blob_state(blob_id, blob_state);
                let mut setter = CLoadLockSetter::new(&blob)?;
                if !setter.is_loaded() {
                    offset_all_gis_to_om(&mut split_info)?;
                    setter.get_split_info()?.set_split_version(split_version);
                    CSplitParser::attach(setter.get_tse(), split_info)?;
                    if s_can_be_wgs_blob(blob_id) && result.m_Loader.get_add_wgs_master_descr() {
                        CWGSMasterSupport::add_wgs_master(setter.get_tse())?;
                    }
                    setter.set_loaded()?;
                }
            }
            CID2_Reply_Data::eData_type_id2s_chunk => {
                if is_main {
                    NCBI_THROW!(CLoaderException, eLoaderFailed, "CProcessor_ID2: ID2S-Chunk in main reply");
                }
                let mut setter = CLoadLockSetter::new(&blob)?;
                if setter.is_loaded() {
                    return Ok(());
                }
                let mut chunk: CID2S_Chunk = Self::x_read_data(data)?;
                offset_all_gis_to_om(&mut chunk)?;
                CSplitParser::load(setter.get_tse_chunk_info().unwrap(), chunk)?;
                setter.set_loaded()?;
            }
            type_ => NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("CProcessor_ID2: invalid data type: ", type_.to_string())),
        }
        Ok(())
    }

    /// `x_FixDataFormat`: data type, format and compression
    fn x_fix_data_format(data: &CID2_Reply_Data) -> (i32, i32, i32) {
        // TEMP: TODO: remove this
        if data.get_data_format() == CID2_Reply_Data::eData_format_xml && data.get_data_compression() == CID2_Reply_Data::eData_compression_gzip {
            // FIX old/wrong split fields
            let type_ = data.get_data_type();
            let type_ = if type_ > CID2_Reply_Data::eData_type_seq_entry { type_ + 1 } else { type_ };
            return (type_, CID2_Reply_Data::eData_format_asn_binary, CID2_Reply_Data::eData_compression_nlmzip);
        }
        (data.get_data_type(), data.get_data_format(), data.get_data_compression())
    }

    /// `x_ReadData`, `x_OpenDataStream`. The caller has the type of the object from that of the data.
    fn x_read_data<T: CSerialObject>(data: &CID2_Reply_Data) -> Result<T, CException> {
        let (type_, format, compression) = Self::x_fix_data_format(data);
        if ![CID2_Reply_Data::eData_format_asn_binary, CID2_Reply_Data::eData_format_asn_text, CID2_Reply_Data::eData_format_xml].contains(&format) {
            NCBI_THROW!(CLoaderException, eLoaderFailed, "CId2Reader::x_ReadData(): unknown data format");
        }
        let bytes = data.data.concat();
        // with whether the stream fails after them
        let (bytes, bad) = match compression {
            CID2_Reply_Data::eData_compression_none => (bytes, false),
            CID2_Reply_Data::eData_compression_nlmzip => s_nlm_zip_read(bytes),
            CID2_Reply_Data::eData_compression_gzip => s_unzip(&bytes),
            _ => NCBI_THROW!(CLoaderException, eLoaderFailed, "CId2Reader::x_ReadData(): unknown data compression"),
        };
        let (expected, name) = match type_ {
            CID2_Reply_Data::eData_type_seq_entry => ("Seq-entry", "Seq-entry"),
            CID2_Reply_Data::eData_type_id2s_split_info => ("ID2S-Split-Info", "ID2S-Split-Info"),
            CID2_Reply_Data::eData_type_id2s_chunk => ("ID2S-Chunk", "ID2S-Chunk"),
            _ => NCBI_THROW!(CLoaderException, eLoaderFailed, "CId2Reader::x_ReadData(): unknown data type"),
        };
        if T::NAME != expected {
            NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("CId2Reader::x_ReadData(): unexpected ", name));
        }
        match format {
            CID2_Reply_Data::eData_format_asn_text => {
                let mut in_ = CObjectIStreamAsn::new(&bytes, eFNP_Default);
                if bad {
                    in_.set_bad();
                }
                in_.read()
            }
            CID2_Reply_Data::eData_format_xml => {
                let mut in_ = CObjectIStreamXml::new(&bytes, eFNP_Default);
                if bad {
                    in_.set_bad();
                }
                in_.read()
            }
            _ => {
                let mut in_ = CObjectIStreamAsnBinary::new(&bytes, eFNP_Default);
                if bad {
                    in_.set_bad();
                }
                in_.set_skip_unknown();
                in_.read()
            }
        }
    }
}

/// `CCompressionIStream` with a `CZipStreamDecompressor`: the data, and whether there was an error after them
fn s_unzip(data: &[u8]) -> (Vec<u8>, bool) {
    let mut stream = CCompressionStreambuf::new(data, Box::new(CZipDecompressor::without_file_header()));
    let mut ret = vec![];
    let mut buf = [0; 16384];
    loop {
        match stream.read(&mut buf) {
            Ok(0) => return (ret, false),
            Ok(n) => ret.extend(&buf[..n]),
            Err(_) => return (ret, true),
        }
    }
}

/// `CNlmZipReader`: "ZIP" with a zero byte, and blocks that have their compressed and full sizes. Other data is taken as it is.
/// Gives the data, and whether there was an error after them.
fn s_nlm_zip_read(data: Vec<u8>) -> (Vec<u8>, bool) {
    const kMax_UncomprSize: usize = 1024 * 1024;
    const kMax_ComprSize: usize = 1024 * 1024;
    let Some(mut rest) = data.strip_prefix(b"ZIP\0") else { return (data, false) };
    let mut ret = vec![];
    while !rest.is_empty() {
        let Some((header, next)) = rest.split_at_checked(8) else { return (ret, true) };
        let size = |x: &[u8]| u32::from_be_bytes(x.try_into().unwrap()) as usize;
        let (compr_size, uncompr_size) = (size(&header[..4]), size(&header[4..]));
        if compr_size > kMax_ComprSize || uncompr_size > kMax_UncomprSize {
            return (ret, true);
        }
        let Some((block, next)) = next.split_at_checked(compr_size) else { return (ret, true) };
        let Some(block) = decompress_buffer(block, uncompr_size) else { return (ret, true) };
        ret.extend(block);
        rest = next;
    }
    (ret, false)
}

/// A reply of the ID1 server
pub struct CProcessor_ID1;

impl CProcessor_ID1 {
    pub fn process_stream(result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId, stream: &mut CConn_IOStream) -> R<()> {
        let blob = CLoadLockBlob::with_chunk(result, blob_id, chunk_id)?;
        if blob.is_loaded_chunk() {
            NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("CProcessor_ID1: double load of ", s_chunk_name(blob_id, chunk_id)));
        }
        let reply: CID1server_back = s_read(stream)?;

        let version = Self::get_version(&reply);
        if version >= 0 {
            result.set_loaded_blob_version(blob_id, version);
        }

        let (entry, state) = Self::get_seq_entry(reply)?;
        result.set_loaded_blob_state(blob_id, state);
        let mut setter = CLoadLockSetter::new(&blob)?;
        if !setter.is_loaded() {
            if let Some(mut entry) = entry {
                offset_all_gis_to_om(&mut entry)?;
                setter.set_seq_entry(entry, Default::default())?;
            }
            setter.set_loaded()?;
        }
        Ok(())
    }

    /// `GetSeq_entry`: with the state
    fn get_seq_entry(reply: CID1server_back) -> R<(Option<CSeq_entry>, TBlobState)> {
        let type_ = reply.which() as i32;
        let mut state = 0;
        let entry = match reply {
            CID1server_back::e_Gotseqentry(entry) => Some(entry),
            CID1server_back::e_Gotdeadseqentry(entry) => {
                state |= fState_dead;
                Some(entry)
            }
            CID1server_back::e_Gotsewithinfo(reply) => {
                let info = &reply.blob_info;
                if info.blob_state < 0 {
                    state |= fState_dead;
                }
                if reply.blob.is_none() {
                    // no Seq-entry in reply, probably private data
                    state |= fState_no_data;
                }
                if info.suppress & 5 != 0 {
                    // suppressed(=1) & temporary(=4)
                    state |= if info.suppress == 4 { fState_suppress_temp } else { fState_suppress_perm };
                }
                if info.withdrawn != 0 {
                    state |= fState_withdrawn | fState_no_data;
                }
                if info.confidential != 0 {
                    state |= fState_confidential | fState_no_data;
                }
                reply.blob
            }
            CID1server_back::e_Error(error) => {
                match error {
                    1 => state |= fState_withdrawn | fState_no_data,
                    2 => state |= fState_confidential | fState_no_data,
                    10 => state |= fState_no_data,
                    100 => NCBI_THROW!(CLoaderException, eConnectionFailed, STR!("ID1server-back.error ", error.to_string())),
                    _ => {
                        let msg = STR!("CId1Reader::GetMainBlob: ID1server-back.error ", error.to_string());
                        err_post_x(NCBI_ERRCODE_Objtools_Rd_Process, 1, eDiag_Error, &msg);
                        NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("CProcessor_ID1::GetSeq_entry: ID1server-back.error ", error.to_string()));
                    }
                }
                None
            }
            // no data
            _ => NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("CProcessor_ID1::GetSeq_entry: bad ID1server-back type: ", type_.to_string())),
        };
        Ok((entry, state))
    }

    fn get_version(reply: &CID1server_back) -> TBlobVersion {
        match reply {
            CID1server_back::e_Gotblobinfo(info) => info.blob_state.wrapping_abs(),
            CID1server_back::e_Gotsewithinfo(x) => x.blob_info.blob_state.wrapping_abs(),
            _ => -1,
        }
    }
}

/// A reply of the ID1 server with tables of variations
pub struct CProcessor_ID1_SNP;

impl CProcessor_ID1_SNP {
    pub fn process_stream(result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId, stream: &mut CConn_IOStream) -> R<()> {
        let blob = CLoadLockBlob::with_chunk(result, blob_id, chunk_id)?;
        if blob.is_loaded_chunk() {
            NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("CProcessor_ID1_SNP: double load of ", s_chunk_name(blob_id, chunk_id)));
        }
        let reply: CID1server_back = s_read(stream)?;

        let version = CProcessor_ID1::get_version(&reply);
        if version >= 0 {
            result.set_loaded_blob_version(blob_id, version);
        }
        let (entry, state) = CProcessor_ID1::get_seq_entry(reply)?;
        result.set_loaded_blob_state(blob_id, state);

        let mut setter = CLoadLockSetter::new(&blob)?;
        if !setter.is_loaded() {
            if let Some(mut entry) = entry {
                // the original does this while it reads the reply
                let mut set_info = CSeq_annot_SNP_Info_Reader::parse(&mut entry)?;
                offset_all_gis_to_om_with_info(&mut entry, &mut set_info)?;
                setter.set_seq_entry(entry, set_info)?;
            }
            setter.set_loaded()?;
        }
        Ok(())
    }
}

/// An entry with tables of variations
pub struct CProcessor_SE_SNP;

impl CProcessor_SE_SNP {
    /// `CProcessor::ProcessBlobFromID2Data`
    pub fn process_blob_from_id2_data(result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId, data: &CID2_Reply_Data) -> Result<(), CException> {
        if data.get_data_format() != CID2_Reply_Data::eData_format_asn_binary {
            NCBI_THROW!(CLoaderException, eLoaderFailed, "CProcessor::ProcessBlobFromID2Data() is not implemented");
        }
        let bytes = data.data.concat();
        let (bytes, bad) = match data.get_data_compression() {
            CID2_Reply_Data::eData_compression_none => (bytes, false),
            CID2_Reply_Data::eData_compression_gzip => s_unzip(&bytes),
            _ => NCBI_THROW!(CLoaderException, eLoaderFailed, "CProcessor::ProcessBlobFromID2Data() is not implemented"),
        };
        let mut obj_stream = CObjectIStreamAsnBinary::new(&bytes, eFNP_Default);
        if bad {
            obj_stream.set_bad();
        }
        Self::process_obj_stream(result, blob_id, chunk_id, &mut obj_stream)
    }

    fn process_obj_stream(result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId, obj_stream: &mut CObjectIStreamAsnBinary) -> Result<(), CException> {
        let blob = CLoadLockBlob::with_chunk(result, blob_id, chunk_id)?;
        let mut setter = CLoadLockSetter::new(&blob)?;
        if setter.is_loaded() {
            NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("CProcessor_SE_SNP: double load of ", s_chunk_name(blob_id, chunk_id)));
        }
        // `x_GetWriterToSaveBlob`: there is no writer
        if CLoadLockBlobVersion::if_loaded(result, blob_id).is_none() {
            err_post_x(NCBI_ERRCODE_Objtools_Rd_Process, 4, eDiag_Error, b"CProcessor_SE_SNP::ProcessObjStream: blob version is not set");
        } else if setter.get_tse().get_blob_state() & fState_no_data != 0 {
            err_post_x(NCBI_ERRCODE_Objtools_Rd_Process, 5, eDiag_Error, b"CProcessor_SE_SNP::ProcessObjStream: state no_data is set");
        }
        let mut seq_entry: CSeq_entry = obj_stream.read()?;
        let mut set_info = CSeq_annot_SNP_Info_Reader::parse(&mut seq_entry)?;
        offset_all_gis_to_om_with_info(&mut seq_entry, &mut set_info)?;
        setter.set_seq_entry(seq_entry, set_info)?;
        setter.set_loaded()
    }
}

pub struct CProcessor_ExtAnnot;

impl CProcessor_ExtAnnot {
    pub const eSat_ANNOT_CDD: TSat = 10;
    pub const eSat_ANNOT: TSat = 26;
    pub const eSat_VDB_WGS_MIN: TSat = 1000;
    pub const eSat_VDB_WGS_MAX: TSat = 1999;

    pub const eSubSat_SNP: TSubSat = 1 << 0;
    pub const eSubSat_SNP_graph: TSubSat = 1 << 2;
    pub const eSubSat_CDD: TSubSat = 1 << 3;
    pub const eSubSat_MGC: TSubSat = 1 << 4;
    pub const eSubSat_HPRD: TSubSat = 1 << 5;
    pub const eSubSat_STS: TSubSat = 1 << 6;
    pub const eSubSat_tRNA: TSubSat = 1 << 7;
    pub const eSubSat_microRNA: TSubSat = 1 << 8;
    pub const eSubSat_Exon: TSubSat = 1 << 9;

    pub fn is_ext_annot(blob_id: &CBlob_id) -> bool {
        match blob_id.get_sub_sat() {
            Self::eSubSat_SNP
            | Self::eSubSat_SNP_graph
            | Self::eSubSat_MGC
            | Self::eSubSat_HPRD
            | Self::eSubSat_tRNA
            | Self::eSubSat_STS
            | Self::eSubSat_microRNA
            | Self::eSubSat_Exon => blob_id.get_sat() == Self::eSat_ANNOT,
            Self::eSubSat_CDD => blob_id.get_sat() == Self::eSat_ANNOT_CDD,
            _ => false,
        }
    }

    pub fn process(result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId) -> Result<(), CException> {
        if !Self::is_ext_annot(blob_id) || chunk_id != kMain_ChunkId {
            NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("CProcessor_ExtAnnot: bad blob ", s_chunk_name(blob_id, chunk_id)));
        }
        let blob = CLoadLockBlob::with_chunk(result, blob_id, chunk_id)?;
        let mut setter = CLoadLockSetter::new(&blob)?;
        if setter.is_loaded() {
            NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("CProcessor_ExtAnnot: double load of ", s_chunk_name(blob_id, chunk_id)));
        }

        // create special external annotations blob
        use CSeqFeatData as D;
        use SAnnotTypeSelector::{FeatSubtype, Other};
        let feat = |x: CSeqFeatData_ESubtype| FeatSubtype(x as i32);
        let (name, types, db_name): (&str, Vec<SAnnotTypeSelector>, &str) = match blob_id.get_sub_sat() {
            Self::eSubSat_SNP => ("SNP", vec![feat(D::eSubtype_variation)], "Annot:SNP"),
            Self::eSubSat_SNP_graph => ("SNP", vec![Other], "Annot:SNP graph"),
            Self::eSubSat_CDD => ("CDD", vec![feat(D::eSubtype_region), feat(D::eSubtype_site)], "Annot:CDD"),
            Self::eSubSat_MGC => ("MGC", vec![feat(D::eSubtype_misc_difference)], "Annot:MGC"),
            Self::eSubSat_HPRD => ("HPRD", vec![feat(D::eSubtype_site)], "Annot:HPRD"),
            Self::eSubSat_STS => ("STS", vec![feat(D::eSubtype_STS)], "Annot:STS"),
            Self::eSubSat_tRNA => ("tRNA", vec![feat(D::eSubtype_tRNA)], "Annot:tRNA"),
            Self::eSubSat_microRNA => ("other", vec![feat(D::eSubtype_ncRNA), feat(D::eSubtype_otherRNA)], "Annot:microRNA"),
            _ => ("Exon", vec![feat(D::eSubtype_exon)], "Annot:Exon"),
        };
        let name = Some(name.as_bytes().to_vec());
        setter.get_tse().set_name(name.clone());

        let gi = convert_gi_to_om(blob_id.get_sat_key() as u32 as i64)?;
        let gih = CSeq_id_Handle::get_handle(&CSeq_id::e_Gi(gi));
        let tag = CObject_id::from_id8(gi);
        let seh = CSeq_id_Handle::get_handle(&CSeq_id::e_General(CDbtag { db: db_name.into(), tag }.into()));

        let mut chunk = CTSE_Chunk_Info::new(kDelayedMain_ChunkId);
        for type_ in types {
            chunk.x_add_annot_type(&name, type_, &[(gih.clone(), TSeqRange::get_whole())]);
        }
        chunk.x_add_bioseq_place(0);
        chunk.x_add_bioseq_id(seh);
        setter.get_split_info()?.add_chunk(Arc::new(chunk))?;
        debug_assert!(setter.get_split_info()?.x_needs_delayed_main_chunk());

        setter.set_loaded()
    }
}

/// `CSeq_annot::ExtractZoomLevel(full_name, 0, 0)`: if the name has a zoom level
pub(super) fn s_extract_zoom_level(full_name: &[u8]) -> bool {
    let Some(pos) = full_name.windows(2).position(|x| x == b"@@") else { return false };
    let level = &full_name[pos + 2..];
    level == b"*" || NStr::string_to_int(level, 0, 10).is_ok()
}

pub struct CProcessor_AnnotInfo;

impl CProcessor_AnnotInfo {
    pub fn load_blob(result: &CReaderRequestResult, info: &CBlob_Info) -> Result<(), CException> {
        let blob_id = info.get_blob_id();
        let blob = CLoadLockBlob::new(result, blob_id);
        let mut setter = CLoadLockSetter::new(&blob)?;
        if setter.is_loaded() {
            NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("CProcessor_AnnotInfo: double load of ", blob_id.to_string()));
        }
        // create special external annotations blob
        let mut chunk = CTSE_Chunk_Info::new(kDelayedMain_ChunkId);
        let mut names = BTreeSet::new();
        for annot_info in info.get_annot_info().iter().flat_map(|x| &x.m_AnnotInfo) {
            // here, unlike in `CSplitParser`, an empty name is one too
            if let Some(name) = &annot_info.name
                && !s_extract_zoom_level(name)
            {
                names.insert(name.clone());
            }
            CSplitParser::x_attach_annot(&mut chunk, annot_info, annot_info.name.clone());
        }
        if names.len() == 1 {
            setter.get_tse().set_name(names.pop_first());
        }
        setter.get_split_info()?.add_chunk(Arc::new(chunk))?;
        debug_assert!(setter.get_split_info()?.x_needs_delayed_main_chunk());

        setter.set_loaded()
    }
}
