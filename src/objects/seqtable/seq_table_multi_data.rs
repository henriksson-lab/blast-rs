//! objects/seqtable/SeqTable_multi_data, objects/seqtable/impl/delta_cache
//!
//! Left out: `ChangeTo...()`, values rounded from real ones, and memory reserved for the number of rows while reading.
use super::bvector_data::CBitVector;
use super::*;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::{CSeq_id, CSeq_loc};
use crate::serial::CInvalidChoiceSelection;
use CSeqTable_multi_data::*;
use CSeqTable_multi_data_E_Choice as E_Choice;
use std::sync::{Mutex, OnceLock};

/// `m_Cache` of a `CSeqTable_multi_data`, and those of the data in it
#[derive(Default)]
pub struct CMultiDataCache {
    m_IntDeltaCache: Mutex<Option<CIntDeltaSumCache>>,
    m_BitVector: OnceLock<CBitVector>,
    m_Inner: OnceLock<Box<CMultiDataCache>>,
}

impl CMultiDataCache {
    fn x_inner(&self) -> &CMultiDataCache {
        self.m_Inner.get_or_init(Box::default)
    }
}

enum CIntDeltaSumCache {
    Int4(CDeltaSumCache<i32>),
    Int8(CDeltaSumCache<i64>),
}

/// `CInt4DeltaSumCache`, `CInt8DeltaSumCache`
struct CDeltaSumCache<TValue> {
    /// accumulated sums of the blocks
    m_Blocks: Vec<TValue>,
    m_CacheBlockInfo: Vec<TValue>,
    m_CacheBlockIndex: usize,
}

const kBlockSize: usize = 128;

macro_rules! DEFINE_DELTA_CACHE {
    ($t:ty) => {
        impl CDeltaSumCache<$t> {
            fn new() -> Self {
                CDeltaSumCache { m_Blocks: vec![], m_CacheBlockInfo: vec![0; kBlockSize], m_CacheBlockIndex: usize::MAX }
            }

            fn x_get_delta_sum2(&mut self, deltas: &CSeqTable_multi_data, cache: &CMultiDataCache, block_index: usize, block_offset: usize) -> Result<$t, CException> {
                if block_index != self.m_CacheBlockIndex {
                    let size = deltas.get_size();
                    let block_pos = block_index * kBlockSize;
                    let block_size = kBlockSize.min(size - block_pos);
                    let mut sum = if block_index == 0 { 0 } else { self.m_Blocks[block_index - 1] };
                    for i in 0..block_size {
                        if let Some(v) = <$t>::try_get_value(deltas, block_pos + i, cache)? {
                            sum = sum.wrapping_add(v);
                        }
                        self.m_CacheBlockInfo[i] = sum;
                    }
                    self.m_CacheBlockIndex = block_index;
                    if block_index == self.m_Blocks.len() {
                        self.m_Blocks.push(sum);
                    }
                }
                Ok(self.m_CacheBlockInfo[block_offset])
            }

            fn get_delta_sum(&mut self, deltas: &CSeqTable_multi_data, cache: &CMultiDataCache, index: usize) -> Result<$t, CException> {
                let block_index = index / kBlockSize;
                let block_offset = index % kBlockSize;
                while block_index >= self.m_Blocks.len() {
                    self.x_get_delta_sum2(deltas, cache, self.m_Blocks.len(), 0)?;
                }
                self.x_get_delta_sum2(deltas, cache, block_index, block_offset)
            }
        }
    };
}
DEFINE_DELTA_CACHE!(i32);
DEFINE_DELTA_CACHE!(i64);

/// `TryGetValue(size_t row, Value&)` for the types of the original
pub trait CMultiValue: Sized {
    fn try_get_value(data: &CSeqTable_multi_data, row: usize, cache: &CMultiDataCache) -> Result<Option<Self>, CException>;
}

macro_rules! DEFINE_MULTI_INT {
    ($t:ty, $type_name:literal, $cast:expr) => {
        impl CMultiValue for $t {
            /// `TryGetInt4()` and others
            fn try_get_value(data: &CSeqTable_multi_data, row: usize, cache: &CMultiDataCache) -> Result<Option<Self>, CException> {
                let Some(value) = data.x_try_get_int8(row, cache, $type_name)? else { return Ok(None) };
                // sx_DownCastInt8
                match $cast(value) {
                    Some(v) => Ok(Some(v)),
                    None => NCBI_THROW!(
                        CSeqTableException,
                        eIncompatibleValueType,
                        format!("CSeqTable_multi_data::TryGet{}(): value is too big for requested type: {value}", $type_name)
                    ),
                }
            }
        }
    };
}
DEFINE_MULTI_INT!(bool, "Bool", |x| match x {
    0 => Some(false),
    1 => Some(true),
    _ => None,
});
DEFINE_MULTI_INT!(i32, "Int4", |x| i32::try_from(x).ok());
DEFINE_MULTI_INT!(i64, "Int8", Some);

impl CSeqTable_multi_data {
    pub fn get_value_type(&self) -> E_Choice {
        match self {
            e_Bit_bvector(_) => E_Choice::e_Bit,
            e_Int1(_) | e_Int2(_) => E_Choice::e_Int,
            e_Int_delta(x) => x.get_value_type(),
            e_Int_scaled(x) => {
                if x.get_int_size() <= size_of::<i32>() {
                    E_Choice::e_Int
                } else {
                    E_Choice::e_Int8
                }
            }
            e_Common_string(_) => E_Choice::e_String,
            e_Common_bytes(_) => E_Choice::e_Bytes,
            _ => self.which(),
        }
    }

    pub fn get_int_size(&self) -> usize {
        match self {
            e_Int(_) => 4,
            e_Int1(_) => 1,
            e_Int2(_) => 2,
            e_Int8(_) => 8,
            // one char is enough to store bit value
            e_Bit(_) | e_Bit_bvector(_) => 1,
            e_Int_delta(x) => x.get_int_size(),
            e_Int_scaled(x) => x.get_int_size(),
            _ => 0,
        }
    }

    pub fn get_size(&self) -> usize {
        match self {
            e_Int(x) => x.len(),
            e_Int1(x) => x.len(),
            e_Int2(x) => x.len(),
            e_Int8(x) => x.len(),
            e_Real(x) => x.len(),
            e_String(x) => x.len(),
            e_Bytes(x) => x.len(),
            e_Common_string(x) => x.indexes.len(),
            e_Common_bytes(x) => x.indexes.len(),
            e_Bit(x) => x.len() * 8,
            e_Loc(x) => x.len(),
            e_Id(x) => x.len(),
            e_Interval(x) => x.len(),
            e_Bit_bvector(x) => x.size as usize,
            e_Int_delta(x) => x.get_size(),
            e_Int_scaled(x) => x.data.get_size(),
            e_Real_scaled(x) => x.data.get_size(),
            e_not_set => 0,
        }
    }

    pub fn is_set(&self, row_index: usize) -> bool {
        row_index < self.get_size()
    }

    fn x_try_get_int8(&self, row: usize, cache: &CMultiDataCache, type_name: &str) -> Result<Option<i64>, CException> {
        Ok(match self {
            e_Bit(bits) => bits.get(row / 8).map(|bb| ((bb << (row % 8)) & 0x80 != 0) as i64),
            e_Bit_bvector(x) => {
                if cache.m_BitVector.get().is_none() {
                    let _ = cache.m_BitVector.set(x.create_bit_vector()?);
                }
                // set just now, if not before
                cache.m_BitVector.get().filter(|bv| row < bv.size()).map(|bv| bv.get_bit(row as u32) as i64)
            }
            // these are signed
            e_Int1(x) => x.get(row).map(|x| *x as i8 as i64),
            e_Int2(x) => x.get(row).map(|x| *x as i64),
            e_Int(x) => x.get(row).map(|x| *x as i64),
            e_Int8(x) => x.get(row).copied(),
            e_Int_delta(deltas) => {
                if row >= deltas.get_size() {
                    return Ok(None);
                }
                let mut info = cache.m_IntDeltaCache.lock().unwrap_or_else(|e| e.into_inner());
                // x_GetIntDeltaCache
                let info = info.get_or_insert_with(|| {
                    if deltas.get_int_size() <= size_of::<i32>() { CIntDeltaSumCache::Int4(CDeltaSumCache::<i32>::new()) } else { CIntDeltaSumCache::Int8(CDeltaSumCache::<i64>::new()) }
                });
                Some(match info {
                    CIntDeltaSumCache::Int4(info) => info.get_delta_sum(deltas, cache.x_inner(), row)? as i64,
                    CIntDeltaSumCache::Int8(info) => info.get_delta_sum(deltas, cache.x_inner(), row)?,
                })
            }
            e_Int_scaled(x) => x.try_get_int8(row, cache.x_inner())?,
            _ => {
                NCBI_THROW!(CSeqTableException, eIncompatibleValueType, format!("CSeqTable_multi_data::TryGet{type_name}(): value cannot be converted to requested type"))
            }
        })
    }

    pub fn try_get_int8(&self, row: usize, cache: &CMultiDataCache) -> Result<Option<i64>, CException> {
        self.x_try_get_int8(row, cache, "Int8")
    }

    pub fn try_get_real(&self, row: usize, cache: &CMultiDataCache) -> Result<Option<f64>, CException> {
        match self {
            e_Real(x) => Ok(x.get(row).copied()),
            e_Real_scaled(x) => x.try_get_real(row, cache.x_inner()),
            _ => Ok(self.x_try_get_int8(row, cache, "Real")?.map(|x| x as f64)),
        }
    }

    pub fn get_string_ptr(&self, row: usize) -> Result<Option<&string>, CException> {
        match self {
            e_String(arr) => Ok(arr.get(row)),
            e_Common_string(common) => Ok(common.indexes.get(row).and_then(|index| common.strings.get(*index as usize))),
            _ => NCBI_THROW!(CSeqTableException, eIncompatibleValueType, "CSeqTable_multi_data::GetStringPtr() data cannot be converted to string"),
        }
    }

    pub fn get_bytes_ptr(&self, row: usize) -> Result<Option<&Vec<u8>>, CException> {
        match self {
            e_Bytes(arr) => Ok(arr.get(row)),
            e_Common_bytes(common) => Ok(common.indexes.get(row).and_then(|index| common.bytes.get(*index as usize))),
            _ => NCBI_THROW!(CSeqTableException, eIncompatibleValueType, "CSeqTable_multi_data::GetBytesPtr() data cannot be converted to OCTET STRING"),
        }
    }

    pub fn get_id(&self) -> Result<&Vec<CSeq_id>, CException> {
        match self {
            e_Id(x) => Ok(x),
            _ => CInvalidChoiceSelection::throw("CSeqTable_multi_data::GetId()", "NCBI-SeqTable::SeqTable-multi-data", self.which().selection_name()),
        }
    }

    pub fn get_loc(&self) -> Result<&Vec<CSeq_loc>, CException> {
        match self {
            e_Loc(x) => Ok(x),
            _ => CInvalidChoiceSelection::throw("CSeqTable_multi_data::GetLoc()", "NCBI-SeqTable::SeqTable-multi-data", self.which().selection_name()),
        }
    }
}
