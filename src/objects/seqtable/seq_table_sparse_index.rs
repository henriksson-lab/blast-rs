//! objects/seqtable/SeqTable_sparse_index
//!
//! Left out: `ChangeTo...()` and the iterator over rows with values.
use super::CSeqTable_sparse_index;
use super::bvector_data::CBitVector;
use crate::corelib::ncbiexpt::CException;
use CSeqTable_sparse_index::*;
use std::sync::{Mutex, OnceLock};

/// value of the row is not in the index
pub const kSkipped: usize = usize::MAX;
pub const kInvalidRow: usize = usize::MAX;
const kBlockTooLow: usize = kInvalidRow - 1;

/// `m_Cache` of the original
#[derive(Default)]
pub struct CSparseIndexCache {
    m_Bits: Mutex<SBitsInfo>,
    m_Deltas: Mutex<CIndexDeltaSumCache>,
    m_BitVector: OnceLock<CBitVector>,
}

const kBitsBlockSize: usize = 256;

struct SBitsInfo {
    /// accumulated bit counts of the blocks
    m_Blocks: Vec<usize>,
    m_CacheBlockIndex: usize,
    m_CacheBlockInfo: Vec<usize>,
}

impl Default for SBitsInfo {
    fn default() -> Self {
        SBitsInfo { m_Blocks: vec![], m_CacheBlockIndex: usize::MAX, m_CacheBlockInfo: vec![] }
    }
}

impl SBitsInfo {
    /// `x_GetBitSetCache`: number of bits set in the first `byte_count` bytes
    fn get(&mut self, bytes: &[u8], byte_count: usize) -> usize {
        let block_index = byte_count / kBitsBlockSize;
        let block_offset = byte_count % kBitsBlockSize;
        while block_index > self.m_Blocks.len() {
            let block = &bytes[self.m_Blocks.len() * kBitsBlockSize..][..kBitsBlockSize];
            let count: usize = block.iter().map(|x| x.count_ones() as usize).sum();
            self.m_Blocks.push(count + self.m_Blocks.last().unwrap_or(&0));
        }
        let mut ret = if block_index != 0 { self.m_Blocks[block_index - 1] } else { 0 };
        if block_offset != 0 {
            if block_index != self.m_CacheBlockIndex {
                let mut count = 0;
                self.m_CacheBlockInfo.clear();
                for byte in bytes[block_index * kBitsBlockSize..].iter().take(kBitsBlockSize) {
                    count += byte.count_ones() as usize;
                    self.m_CacheBlockInfo.push(count);
                }
                self.m_CacheBlockIndex = block_index;
            }
            ret += self.m_CacheBlockInfo[block_offset - 1];
        }
        ret
    }
}

const kBlockSize: usize = 128;

struct CIndexDeltaSumCache {
    m_Blocks: Vec<usize>,
    m_CacheBlockInfo: Vec<usize>,
    m_CacheBlockIndex: usize,
}

impl Default for CIndexDeltaSumCache {
    fn default() -> Self {
        CIndexDeltaSumCache { m_Blocks: vec![], m_CacheBlockInfo: vec![0; kBlockSize], m_CacheBlockIndex: usize::MAX }
    }
}

impl CIndexDeltaSumCache {
    /// `x_GetDeltaSum2`: loads the block into the cache
    fn x_load_block(&mut self, deltas: &[u32], block_index: usize) {
        if block_index != self.m_CacheBlockIndex {
            let mut sum = if block_index == 0 { 0 } else { self.m_Blocks[block_index - 1] };
            for (i, delta) in deltas[block_index * kBlockSize..].iter().take(kBlockSize).enumerate() {
                sum += *delta as usize;
                self.m_CacheBlockInfo[i] = sum;
            }
            self.m_CacheBlockIndex = block_index;
            if block_index == self.m_Blocks.len() {
                self.m_Blocks.push(sum);
            }
        }
    }

    fn x_find_delta_sum2(&mut self, deltas: &[u32], block_index: usize, find_sum: usize) -> usize {
        let block_pos = block_index * kBlockSize;
        let block_size = kBlockSize.min(deltas.len() - block_pos);
        if block_index < self.m_Blocks.len() && find_sum > self.m_Blocks[block_index] {
            return kBlockTooLow;
        }
        self.x_load_block(deltas, block_index);
        if find_sum > self.m_Blocks[block_index] {
            return kBlockTooLow;
        }
        let value_index = self.m_CacheBlockInfo[..block_size].partition_point(|x| *x < find_sum);
        if find_sum != self.m_CacheBlockInfo[value_index] { kInvalidRow } else { block_pos + value_index }
    }

    fn find_delta_sum(&mut self, deltas: &[u32], find_sum: usize) -> usize {
        if self.m_Blocks.last().is_some_and(|last| find_sum <= *last) {
            let block_index = self.m_Blocks.partition_point(|x| *x < find_sum);
            return self.x_find_delta_sum2(deltas, block_index, find_sum);
        }
        loop {
            let block_index = self.m_Blocks.len();
            if block_index * kBlockSize >= deltas.len() {
                return kInvalidRow;
            }
            let row = self.x_find_delta_sum2(deltas, block_index, find_sum);
            if row != kBlockTooLow {
                return row;
            }
        }
    }
}

impl CSeqTable_sparse_index {
    /// return index of value for the row, or `kSkipped`
    pub fn get_index_at(&self, row: usize, cache: &CSparseIndexCache) -> Result<usize, CException> {
        Ok(match self {
            e_Indexes(indexes) => {
                let iter = indexes.partition_point(|x| (*x as usize) < row);
                if indexes.get(iter).is_some_and(|x| *x as usize == row) { iter } else { kSkipped }
            }
            e_Indexes_delta(deltas) => cache.m_Deltas.lock().unwrap_or_else(|e| e.into_inner()).find_delta_sum(deltas, row),
            e_Bit_set(bytes) => {
                let byte_index = row / 8;
                let Some(byte) = bytes.get(byte_index).copied() else { return Ok(kSkipped) };
                // most significant bit has index 0
                let bit_index = row % 8;
                if (byte << bit_index) & 0x80 == 0 {
                    return Ok(kSkipped);
                }
                let mut count = ((byte as u32) >> (8 - bit_index)).count_ones() as usize;
                if byte_index != 0 {
                    count += cache.m_Bits.lock().unwrap_or_else(|e| e.into_inner()).get(bytes, byte_index);
                }
                count
            }
            e_Bit_set_bvector(x) => {
                if cache.m_BitVector.get().is_none() {
                    let _ = cache.m_BitVector.set(x.create_bit_vector()?);
                }
                match cache.m_BitVector.get() {
                    Some(bv) if row < bv.size() && bv.get_bit(row as u32) => {
                        if row == 0 { 0 } else { bv.count_to(row as u32 - 1) }
                    }
                    _ => kSkipped,
                }
            }
            e_not_set => kSkipped,
        })
    }
}
