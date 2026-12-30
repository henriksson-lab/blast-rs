//! objects/seqtable/Scaled_real_multi_data
use super::CScaled_real_multi_data;
use super::seq_table_multi_data::CMultiDataCache;
use crate::corelib::ncbiexpt::CException;

impl CScaled_real_multi_data {
    pub fn try_get_real(&self, row: usize, cache: &CMultiDataCache) -> Result<Option<f64>, CException> {
        Ok(self.data.try_get_real(row, cache)?.map(|v| v * self.mul + self.add))
    }
}
