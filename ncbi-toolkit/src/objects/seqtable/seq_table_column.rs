//! objects/seqtable/SeqTable_column
//!
//! The original has caches in the objects themselves, here they are in `CColumnCache`, which the caller keeps with the column.
use super::seq_table_multi_data::{CMultiDataCache, CMultiValue};
use super::seq_table_single_data::CSingleValue;
use super::seq_table_sparse_index::{CSparseIndexCache, kSkipped};
use super::{CSeqTable_column, CSeqTable_single_data};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::{CSeq_id, CSeq_loc};

#[derive(Default)]
pub struct CColumnCache {
    pub m_Data: CMultiDataCache,
    pub m_Sparse: CSparseIndexCache,
}

/// Where the value of a row is
pub enum ERowValue<'a> {
    /// at this index in the data, or the default
    Index(usize),
    /// not in the sparse index
    Skipped(Option<&'a CSeqTable_single_data>),
}

impl CSeqTable_column {
    pub fn get_index(&self, row: usize, cache: &CColumnCache) -> Result<ERowValue<'_>, CException> {
        if let Some(sparse) = &self.sparse {
            let index = sparse.get_index_at(row, &cache.m_Sparse)?;
            return Ok(if index == kSkipped { ERowValue::Skipped(self.sparse_other.as_ref()) } else { ERowValue::Index(index) });
        }
        Ok(ERowValue::Index(row))
    }

    pub fn is_set(&self, row: usize, cache: &CColumnCache) -> Result<bool, CException> {
        Ok(match self.get_index(row, cache)? {
            ERowValue::Skipped(other) => other.is_some(),
            ERowValue::Index(index) => self.data.as_ref().is_some_and(|data| data.is_set(index)) || self.default.is_some(),
        })
    }

    pub fn try_get_value<V: CMultiValue + CSingleValue>(&self, row: usize, cache: &CColumnCache) -> Result<Option<V>, CException> {
        let index = match self.get_index(row, cache)? {
            ERowValue::Skipped(other) => return other.map(V::get_value).transpose(),
            ERowValue::Index(index) => index,
        };
        if let Some(data) = &self.data
            && let Some(v) = V::try_get_value(data, index, &cache.m_Data)?
        {
            return Ok(Some(v));
        }
        self.default.as_ref().map(V::get_value).transpose()
    }

    /// The common part of `GetStringPtr()`, `GetBytesPtr()`, `GetSeq_id()` and `GetSeq_loc()`
    fn x_get<'a, T>(
        &'a self,
        row: usize,
        cache: &CColumnCache,
        single: impl Fn(&'a CSeqTable_single_data) -> Result<&'a T, CException>,
        multi: impl Fn(&'a super::CSeqTable_multi_data, usize) -> Result<Option<&'a T>, CException>,
    ) -> Result<Option<&'a T>, CException> {
        let index = match self.get_index(row, cache)? {
            ERowValue::Skipped(other) => return other.map(single).transpose(),
            ERowValue::Index(index) => index,
        };
        if let Some(data) = &self.data
            && let Some(ret) = multi(data, index)?
        {
            return Ok(Some(ret));
        }
        self.default.as_ref().map(single).transpose()
    }

    pub fn get_string_ptr(&self, row: usize, cache: &CColumnCache) -> Result<Option<&string>, CException> {
        self.x_get(row, cache, |x| x.get_string(), |x, index| x.get_string_ptr(index))
    }

    pub fn get_seq_id(&self, row: usize, cache: &CColumnCache) -> Result<Option<&CSeq_id>, CException> {
        self.x_get(row, cache, |x| x.get_id(), |x, index| Ok(x.get_id()?.get(index)))
    }

    pub fn get_seq_loc(&self, row: usize, cache: &CColumnCache) -> Result<Option<&CSeq_loc>, CException> {
        self.x_get(row, cache, |x| x.get_loc(), |x, index| Ok(x.get_loc()?.get(index)))
    }
}
