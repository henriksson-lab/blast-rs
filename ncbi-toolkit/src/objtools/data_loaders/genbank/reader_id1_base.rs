//! objtools/data_loaders/genbank/reader_id1_base: what readers of the ID1 server have in common.
use super::blob_id::*;
use super::processors::CProcessor_ExtAnnot;
use super::reader::CReader;
use super::request_result::*;
use crate::STR;
use crate::corelib::ncbidiag::{eDiag_Error, err_post_x};
use crate::corelib::ncbiexpt::CException;

/// `NCBI_ERRCODE_X` of `Objtools_Reader_Id1`
pub(super) const NCBI_ERRCODE_Objtools_Reader_Id1: i32 = 1415;

type R<T> = Result<T, CException>;

pub const eSat_ANNOT_CDD: TSat = 10;
pub const eSat_ANNOT: TSat = 26;
pub const eSat_TRACE: TSat = 28;
pub const eSat_TRACE_ASSM: TSat = 29;
pub const eSat_TR_ASSM_CH: TSat = 30;
pub const eSat_TRACE_CHGR: TSat = 31;

pub const eSubSat_main: TSubSat = 0;
pub const eSubSat_SNP: TSubSat = 1 << 0;
pub const eSubSat_SNP_graph: TSubSat = 1 << 2;
pub const eSubSat_CDD: TSubSat = 1 << 3;
pub const eSubSat_MGC: TSubSat = 1 << 4;
pub const eSubSat_HPRD: TSubSat = 1 << 5;
pub const eSubSat_STS: TSubSat = 1 << 6;
pub const eSubSat_tRNA: TSubSat = 1 << 7;
pub const eSubSat_microRNA: TSubSat = 1 << 8;
pub const eSubSat_Exon: TSubSat = 1 << 9;

/// The names of `x_load_...` are here without the prefix in the original, where they replace those of `CReader`.
pub trait CId1ReaderBase: CReader {
    fn get_blob_state(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<()>;
    fn get_blob_version(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<()>;
    fn get_blob(&self, result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId) -> R<()>;

    fn x_load_blob(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<bool> {
        let blob = CLoadLockBlob::new(result, blob_id);
        if blob.is_loaded_blob() {
            return Ok(true);
        }

        if CProcessor_ExtAnnot::is_ext_annot(blob_id) {
            CProcessor_ExtAnnot::process(result, blob_id, kMain_ChunkId)?;
            debug_assert!(blob.is_loaded_blob());
            return Ok(true);
        }

        self.get_blob(result, blob_id, kMain_ChunkId)?;
        debug_assert!(blob.is_loaded_blob());
        Ok(true)
    }

    fn x_load_blob_state(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<bool> {
        let lock = CLoadLockBlobState::new(result, blob_id);
        if lock.is_loaded() {
            return Ok(true);
        }

        self.get_blob_state(result, blob_id)?;
        Ok(true)
    }

    fn x_load_blob_version(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> R<bool> {
        let blob = CLoadLockBlobVersion::new(result, blob_id);
        if blob.is_loaded() {
            return Ok(true);
        }

        self.get_blob_version(result, blob_id)?;
        Ok(true)
    }

    fn x_load_chunk(&self, result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId) -> R<bool> {
        debug_assert!(chunk_id == kDelayedMain_ChunkId);

        let blob = CLoadLockBlob::with_chunk(result, blob_id, chunk_id)?;
        debug_assert!(blob.is_loaded_blob());
        if blob.is_loaded_chunk() {
            return Ok(true);
        }

        self.get_blob(result, blob_id, chunk_id)?;
        if !blob.is_loaded_chunk() {
            let mut setter = CLoadLockSetter::new(&blob)?;
            if !setter.is_loaded() {
                err_post_x(NCBI_ERRCODE_Objtools_Reader_Id1, 1, eDiag_Error, &STR!("ExtAnnot chunk is not loaded: ", blob_id.to_string()));
                setter.set_loaded()?;
            }
        }
        debug_assert!(blob.is_loaded_chunk());
        Ok(true)
    }
}

pub fn is_annot_sat(sat: TSat) -> bool {
    sat == eSat_ANNOT || sat == eSat_ANNOT_CDD
}

pub fn get_annot_sat(subsat: TSubSat) -> TSat {
    if subsat == eSubSat_CDD { eSat_ANNOT_CDD } else { eSat_ANNOT }
}

pub fn create_ext_annot_blob_ids(blob_ids: &mut Vec<CBlob_Info>, gi: i64, mut ext_feat: i32) {
    loop {
        let bit = get_next_ext_annot_bit(&mut ext_feat);
        if bit == 0 {
            return;
        }
        blob_ids.push(CBlob_Info::new(set_ext_annot_blob_id(gi, bit), fBlobHasExtAnnot));
    }
}

pub fn get_next_ext_annot_bit(ext_feat: &mut i32) -> i32 {
    let bits = *ext_feat;
    let bit = bits & bits.wrapping_neg();
    *ext_feat = bits.wrapping_sub(bit);
    bit
}

/// `SetExtAnnotBlob_id`
pub fn set_ext_annot_blob_id(gi: i64, bit: i32) -> CBlob_id {
    CBlob_id::new(get_annot_sat(bit), ((gi >> 16) as u32 & 0xffff0000) as i32 | (bit & 0xffff), gi as i32)
}

pub fn get_ext_annot_gi(blob_id: &CBlob_id) -> i64 {
    ((blob_id.get_sub_sat() as u32 & 0xffff0000) as i32 as i64) << 16 | blob_id.get_sat_key() as u32 as i64
}

pub fn get_ext_annot_sub_sat(blob_id: &CBlob_id) -> TSubSat {
    blob_id.get_sub_sat() & 0xffff
}
