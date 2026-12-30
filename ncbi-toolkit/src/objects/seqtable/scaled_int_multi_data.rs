//! objects/seqtable/Scaled_int_multi_data
use super::CScaled_int_multi_data;
use super::seq_table_multi_data::CMultiDataCache;
use crate::corelib::ncbiexpt::CException;

impl CScaled_int_multi_data {
    pub fn get_int_size(&self) -> usize {
        if self.max.is_some_and(|x| x > i32::MAX as i64) || self.min.is_some_and(|x| x < i32::MIN as i64) {
            return size_of::<i64>();
        }
        size_of::<i32>()
    }

    pub fn try_get_int8(&self, row: usize, cache: &CMultiDataCache) -> Result<Option<i64>, CException> {
        Ok(self.data.try_get_int8(row, cache)?.map(|v| v.wrapping_mul(self.mul as i64).wrapping_add(self.add as i64)))
    }
}
