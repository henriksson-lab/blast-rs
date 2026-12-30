//! objmgr/seq_vector_ci: iterator over the residues of a sequence, with a cache of 1024 of them.
//!
//! Left out, as BLAST never calls it: random bases for ambiguities. Checking ahead of the position
//! (`x_CheckForward`, `x_CheckBackward`) is not only for speed: if an id is there twice, it decides
//! which sequence is found.
use super::objmgr_exception::CSeqVectorException;
use super::r#impl::seq_vector_cvt::*;
use super::scope::CScope;
use super::seq_map::*;
use super::seq_map_ci::*;
use super::seq_vector::CSeqVector;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::seq::seqport_util::CSeqportUtil;
use crate::objects::*;
use crate::{NCBI_THROW, STR};
use std::collections::HashMap;
use std::mem::swap;
use std::sync::{Arc, Mutex};

pub type TCoding = CSeq_data_E_Choice;
use CSeq_data_E_Choice as E;

const kCacheSize: usize = 1024;
const kMaxPreloadBases: TSeqPos = 10 * 1000 * 1000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ECaseConversion {
    eCaseConversion_none,
    eCaseConversion_upper,
    eCaseConversion_lower,
}
pub use ECaseConversion::*;

pub struct CSeqVectorTypes;

impl CSeqVectorTypes {
    pub fn sx_get_gap_char(coding: TCoding, case_cvt: ECaseConversion) -> Result<u8, CException> {
        let lower = case_cvt == eCaseConversion_lower;
        Ok(match coding {
            // DNA - N
            E::e_Iupacna => if lower { b'n' } else { b'N' },
            // DNA - bit representation; all bits set == any base
            E::e_Ncbi8na | E::e_Ncbi4na => 0,
            // Proteins - X
            E::e_Ncbieaa | E::e_Ncbi8aa => b'-',
            E::e_Iupacaa => if lower { b'x' } else { b'X' },
            E::e_Ncbistdaa => 0,
            // It's not good to throw an exception here
            E::e_not_set => 0,
            // Codings without gap symbols
            E::e_Ncbi2na => 0xff,
            _ => NCBI_THROW!(CSeqVectorException, eCodingError, STR!("Can not indicate gap using the selected coding: ", (coding as i32).to_string())),
        })
    }

    /// The table for a conversion, or `None` if there is none or none is needed.
    pub fn sx_get_convert_table(src: TCoding, dst: TCoding, reverse: bool, case_cvt: ECaseConversion) -> Option<&'static TTable> {
        type TConversionKey = (i32, i32, bool, ECaseConversion);
        static tables: Mutex<Option<HashMap<TConversionKey, Option<&'static TTable>>>> = Mutex::new(None);
        let mut guard = tables.lock().unwrap_or_else(|e| e.into_inner());
        *guard.get_or_insert_default().entry((src as i32, dst as i32, reverse, case_cvt)).or_insert_with(|| {
            let table = Self::x_make_convert_table(src, dst, reverse, case_cvt)?;
            Some(Box::leak(Box::new(table)))
        })
    }

    fn x_make_convert_table(src: TCoding, dst: TCoding, mut reverse: bool, mut case_cvt: ECaseConversion) -> Option<TTable> {
        if !CSeqportUtil::is_code_available(src).unwrap_or(false) || !CSeqportUtil::is_code_available(dst).unwrap_or(false) {
            // invalid types
            return None;
        }
        const COUNT: u32 = 256;
        const kInvalidCode: u32 = 255;

        let src_index = CSeqportUtil::get_code_index_from_to(src).ok()?;
        if src_index.1 >= COUNT {
            // too large range
            return None;
        }
        if reverse {
            // check if src needs complement conversion
            if CSeqportUtil::get_index_complement(src, src_index.0).is_err() {
                reverse = false;
            }
        }
        if case_cvt != eCaseConversion_none && !matches!(dst, E::e_Iupacaa | E::e_Iupacna | E::e_Ncbieaa) {
            // check if dst alphabet has upper/lower case
            case_cvt = eCaseConversion_none;
        }
        if dst != src {
            let dst_index = CSeqportUtil::get_code_index_from_to(dst).ok()?;
            if dst_index.1 >= COUNT {
                // too large range
                return None;
            }
            // check for types compatibility
            CSeqportUtil::get_map_to_index(src, dst, src_index.0).ok()?;
        } else if !reverse && case_cvt == eCaseConversion_none {
            // no need to convert at all
            return None;
        }

        let mut table = [kInvalidCode as u8; COUNT as usize];
        for i in src_index.0..=src_index.1 {
            let convert = || -> Result<u32, CException> {
                let mut code = i;
                if reverse {
                    code = CSeqportUtil::get_index_complement(src, code)?;
                }
                if dst != src {
                    code = CSeqportUtil::get_map_to_index(src, dst, code)?;
                }
                code = code.min(kInvalidCode);
                Ok(match case_cvt {
                    eCaseConversion_upper => (code as u8).to_ascii_uppercase() as u32,
                    eCaseConversion_lower => (code as u8).to_ascii_lowercase() as u32,
                    eCaseConversion_none => code,
                })
            };
            if let Ok(code) = convert() {
                table[i as usize] = code as u8;
            }
        }
        // The original returns sm_TrivialTable if nothing differs, which converts the same way.
        Some(table)
    }
}

#[derive(Clone)]
pub struct CSeqVector_CI {
    m_Scope: Option<CScope>,
    m_SeqMap: Arc<CSeqMap>,
    /// m_TSE is set
    m_HasTSE: bool,
    m_Strand: ENa_strand,
    m_Coding: TCoding,
    m_CaseConversion: ECaseConversion,
    /// Current CSeqMap segment
    m_Seg: CSeqMap_CI,
    // Current cache. m_Cache and m_CacheEnd are offsets into m_CacheData.
    m_Cache: usize,
    m_CachePos: TSeqPos,
    m_CacheData: Vec<u8>,
    m_CacheEnd: usize,
    // Backup cache
    m_BackupPos: TSeqPos,
    m_BackupData: Vec<u8>,
    m_BackupEnd: usize,
    // Scanned range
    m_ScannedStart: TSeqPos,
    m_ScannedEnd: TSeqPos,
}

impl CSeqVector_CI {
    /// `CSeqVector_CI(seq_vector, pos)`
    pub fn new(seq_vector: &CSeqVector, pos: TSeqPos) -> Result<Self, CException> {
        Self::with_strand(seq_vector, seq_vector.m_Strand, pos, eCaseConversion_none)
    }

    /// `CSeqVector_CI(seq_vector, strand, pos, case_cvt)`
    pub fn with_strand(seq_vector: &CSeqVector, strand: ENa_strand, pos: TSeqPos, case_cvt: ECaseConversion) -> Result<Self, CException> {
        let mut ret = CSeqVector_CI {
            m_Scope: seq_vector.m_Scope.clone(),
            m_SeqMap: seq_vector.m_SeqMap.clone(),
            m_HasTSE: seq_vector.m_HasTSE,
            m_Strand: strand,
            m_Coding: seq_vector.m_Coding,
            m_CaseConversion: case_cvt,
            m_Seg: CSeqMap_CI::default(),
            m_Cache: 0,
            m_CachePos: 0,
            m_CacheData: vec![],
            m_CacheEnd: 0,
            m_BackupPos: 0,
            m_BackupData: vec![],
            m_BackupEnd: 0,
            m_ScannedStart: 0,
            m_ScannedEnd: 0,
        };
        ret.x_set_pos(pos)?;
        Ok(ret)
    }

    fn x_get_size(&self) -> Result<TSeqPos, CException> {
        self.m_SeqMap.get_length(self.m_Scope.as_ref())
    }

    pub fn get_coding(&self) -> TCoding {
        self.m_Coding
    }

    pub fn get_strand(&self) -> ENa_strand {
        self.m_Strand
    }

    fn x_cache_pos(&self) -> TSeqPos {
        self.m_CachePos
    }

    fn x_cache_size(&self) -> TSeqPos {
        self.m_CacheEnd as TSeqPos
    }

    fn x_cache_end_pos(&self) -> TSeqPos {
        self.x_cache_pos().wrapping_add(self.x_cache_size())
    }

    fn x_backup_pos(&self) -> TSeqPos {
        self.m_BackupPos
    }

    #[inline]
    pub fn get_pos(&self) -> TSeqPos {
        self.m_CachePos.wrapping_add(self.m_Cache as TSeqPos)
    }

    fn x_reset_backup(&mut self) {
        self.m_BackupEnd = 0;
    }

    fn x_reset_cache(&mut self) {
        self.m_Cache = 0;
        self.m_CacheEnd = 0;
    }

    fn x_swap_cache(&mut self) {
        swap(&mut self.m_CacheData, &mut self.m_BackupData);
        swap(&mut self.m_CacheEnd, &mut self.m_BackupEnd);
        swap(&mut self.m_CachePos, &mut self.m_BackupPos);
        self.m_Cache = 0;
    }

    #[inline]
    pub fn set_pos(&mut self, pos: TSeqPos) -> Result<&mut Self, CException> {
        let offset = pos.wrapping_sub(self.m_CachePos) as usize;
        if offset >= self.m_CacheEnd {
            self.x_set_pos(pos)?;
        } else {
            self.m_Cache = offset;
        }
        Ok(self)
    }

    /// true if current position of CSeqVector_CI is valid
    #[inline]
    pub fn is_valid(&self) -> bool {
        self.m_Cache < self.m_CacheEnd
    }

    /// `operator*`
    #[inline]
    pub fn get(&self) -> Result<u8, CException> {
        if !self.is_valid() {
            self.x_throw_out_of_range()?;
        }
        Ok(self.m_CacheData[self.m_Cache])
    }

    /// true if current position of CSeqVector_CI is inside of sequence gap
    #[inline]
    pub fn is_in_gap(&self) -> bool {
        self.is_valid() && self.m_Seg.get_type() == eSeqGap
    }

    /// `operator++`
    #[inline]
    pub fn next(&mut self) -> Result<(), CException> {
        self.m_Cache += 1;
        if self.m_Cache >= self.m_CacheEnd {
            self.x_next_cache_seg()?;
        }
        Ok(())
    }

    /// `operator--`
    #[inline]
    pub fn prev(&mut self) -> Result<(), CException> {
        if self.m_Cache == 0 {
            self.x_prev_cache_seg()?;
        } else {
            self.m_Cache -= 1;
        }
        Ok(())
    }

    /// `GetSeqData(start, stop, buffer)`
    pub fn get_seq_data_range(&mut self, start: TSeqPos, stop: TSeqPos, buffer: &mut string) -> Result<(), CException> {
        self.set_pos(start)?;
        if start > stop {
            buffer.clear();
            return Ok(());
        }
        self.get_seq_data(buffer, stop - start)
    }

    pub fn get_gap_char(&self) -> Result<u8, CException> {
        CSeqVectorTypes::sx_get_gap_char(self.m_Coding, self.m_CaseConversion)
    }

    fn x_selector(&self) -> SSeqMapSelector {
        let mut sel = SSeqMapSelector::with_flags(CSeqMap::fDefaultFlags, u32::MAX as usize);
        sel.set_strand(self.m_Strand).set_link_used_tse(self.m_HasTSE);
        sel
    }

    /// Check if the sequence data is available for the interval [start, stop).
    pub fn can_get_range(&mut self, start: TSeqPos, stop: TSeqPos) -> bool {
        if stop < start {
            return false;
        }
        let mut sel = self.x_selector();
        sel.set_range(start, stop - start);
        if !self.m_SeqMap.can_resolve_range_sel(self.m_Scope.as_ref(), &sel) {
            return false;
        }
        if start > self.m_ScannedEnd || stop < self.m_ScannedStart {
            self.m_ScannedStart = start;
            self.m_ScannedEnd = stop;
        } else {
            self.m_ScannedStart = self.m_ScannedStart.min(start);
            self.m_ScannedEnd = self.m_ScannedEnd.max(stop);
        }
        true
    }

    fn x_check_forward(&mut self) -> Result<(), CException> {
        let scanned = self.m_ScannedEnd.wrapping_sub(self.m_ScannedStart);
        let more = self.x_get_size()?.wrapping_sub(self.m_ScannedEnd);
        let check = scanned.min(more).min(kMaxPreloadBases);
        if check > 0 {
            self.can_get_range(self.m_ScannedEnd, self.m_ScannedEnd.wrapping_add(check));
        }
        Ok(())
    }

    fn x_check_backward(&mut self) {
        let scanned = self.m_ScannedEnd.wrapping_sub(self.m_ScannedStart);
        let more = self.m_ScannedStart;
        let check = scanned.min(more).min(kMaxPreloadBases);
        if check > 0 {
            self.can_get_range(self.m_ScannedStart - check, self.m_ScannedStart);
        }
    }

    fn x_init_seg(&mut self, pos: TSeqPos) -> Result<(), CException> {
        if pos == self.m_ScannedEnd {
            self.x_check_forward()?;
        } else if pos < self.m_ScannedStart || pos > self.m_ScannedEnd {
            self.m_ScannedStart = pos;
            self.m_ScannedEnd = pos;
        }
        self.m_Seg = CSeqMap_CI::new(&self.m_SeqMap, self.m_Scope.as_ref(), &self.x_selector(), pos)?;
        self.m_ScannedStart = self.m_ScannedStart.min(self.m_Seg.get_position());
        self.m_ScannedEnd = self.m_ScannedEnd.max(self.m_Seg.get_end_position());
        Ok(())
    }

    fn x_inc_seg(&mut self) -> Result<(), CException> {
        if self.m_Seg.get_end_position() == self.m_ScannedEnd {
            self.x_check_forward()?;
        }
        self.m_Seg.next(true)?;
        self.m_ScannedEnd = self.m_ScannedEnd.max(self.m_Seg.get_end_position());
        Ok(())
    }

    fn x_dec_seg(&mut self) -> Result<(), CException> {
        if self.m_Seg.get_position() == self.m_ScannedStart {
            self.x_check_backward();
        }
        self.m_Seg.prev()?;
        self.m_ScannedStart = self.m_ScannedStart.min(self.m_Seg.get_position());
        Ok(())
    }

    #[cold]
    fn x_throw_out_of_range(&self) -> Result<(), CException> {
        NCBI_THROW!(CSeqVectorException, eOutOfRange, STR!("iterator out of range: ", self.get_pos().to_string(), ">=", self.x_get_size()?.to_string()))
    }

    /// Seq-data coding used by the iterator
    pub fn set_coding(&mut self, coding: TCoding) -> Result<(), CException> {
        if self.m_Coding != coding {
            let pos = self.get_pos();
            self.m_Coding = coding;
            self.x_reset_backup();
            if self.x_cache_size() != 0 {
                self.x_reset_cache();
                if self.m_Seg.is_valid() {
                    self.x_set_pos(pos)?;
                }
            }
        }
        Ok(())
    }

    /// The direction of iteration
    pub fn set_strand(&mut self, strand: ENa_strand) -> Result<(), CException> {
        if is_reverse(self.m_Strand) == is_reverse(strand) {
            self.m_Strand = strand;
            return Ok(());
        }
        let pos = self.get_pos();
        self.m_Strand = strand;
        self.x_reset_backup();
        if self.x_cache_size() != 0 {
            self.x_reset_cache();
            if self.m_Seg.is_valid() {
                self.m_Seg = CSeqMap_CI::default();
                self.x_set_pos(pos)?;
            }
        }
        Ok(())
    }

    /// returns number of gap symbols ahead including current symbol; returns 0 if current position is not in gap
    pub fn get_gap_size_forward(&self) -> TSeqPos {
        if !self.is_in_gap() {
            return 0;
        }
        self.m_Seg.get_end_position() - self.get_pos()
    }

    /// returns number of gap symbols before current symbol; returns 0 if current position is not in gap
    pub fn get_gap_size_backward(&self) -> TSeqPos {
        if !self.is_in_gap() {
            return 0;
        }
        self.get_pos() - self.m_Seg.get_position()
    }

    /// skip current gap forward; returns number of skipped gap symbols; does nothing and returns 0 if current position is not in gap
    pub fn skip_gap(&mut self) -> Result<TSeqPos, CException> {
        if !self.is_in_gap() {
            return Ok(0);
        }
        let skip = self.get_gap_size_forward();
        self.set_pos(self.get_pos() + skip)?;
        Ok(skip)
    }

    /// Get number of chars from current position to the current buffer end
    pub fn get_buffer_size(&self) -> TSeqPos {
        (self.m_CacheEnd - self.m_Cache) as TSeqPos
    }

    /// Get pointer to current char in the buffer
    pub fn get_buffer_ptr(&self) -> &[u8] {
        &self.m_CacheData[self.m_Cache..self.m_CacheEnd]
    }

    /// true if there is zero-length gap before current position
    pub fn has_zero_gap_before(&self) -> Result<bool, CException> {
        if self.m_Cache != 0 {
            return Ok(false);
        }
        let mut pos = self.get_pos();
        if is_reverse(self.m_Strand) {
            pos = self.x_get_size()?.wrapping_sub(pos);
        }
        self.m_SeqMap.has_zero_gap_at(pos, self.m_Scope.as_ref())
    }

    fn x_initialize_cache(&mut self) {
        if self.m_CacheData.is_empty() {
            self.m_CacheData = vec![0; kCacheSize];
            self.m_BackupData = vec![0; kCacheSize];
            self.m_BackupEnd = 0;
        }
        self.x_reset_cache();
    }

    fn x_update_cache_up(&mut self, pos: TSeqPos) -> Result<(), CException> {
        let seg_end = self.m_Seg.get_end_position();
        debug_assert!(pos >= self.m_Seg.get_position() && pos < seg_end);
        let cache_size = (kCacheSize as TSeqPos).min(seg_end - pos);
        self.x_fill_cache(pos, cache_size)?;
        self.m_Cache = 0;
        debug_assert!(self.get_pos() == pos);
        Ok(())
    }

    fn x_update_cache_down(&mut self, pos: TSeqPos) -> Result<(), CException> {
        let seg_start = self.m_Seg.get_position();
        debug_assert!(pos >= seg_start && pos < self.m_Seg.get_end_position());
        let cache_offset = (kCacheSize as TSeqPos - 1).min(pos - seg_start);
        self.x_fill_cache(pos - cache_offset, cache_offset + 1)?;
        self.m_Cache = cache_offset as usize;
        debug_assert!(self.get_pos() == pos);
        Ok(())
    }

    fn x_fill_cache(&mut self, start: TSeqPos, count: TSeqPos) -> Result<(), CException> {
        debug_assert!(start >= self.m_Seg.get_position() && start < self.m_Seg.get_end_position());
        // x_ResizeCache
        if self.m_CacheData.is_empty() {
            self.x_initialize_cache();
        }
        self.m_Cache = 0;
        self.m_CacheEnd = count as usize;
        let dst = &mut self.m_CacheData[..count as usize];

        match self.m_Seg.get_type() {
            eSeqData => {
                let data = self.m_Seg.get_ref_data()?;
                if matches!(data, CSeq_data::e_Gap(_)) && self.m_Seg.get_type() == eSeqGap {
                    // workaround for erroneously split gap Seq-data
                    return self.x_fill_cache(start, count);
                }
                let data_coding = data.which();
                let cache_coding = if self.m_Coding != E::e_not_set { self.m_Coding } else { data_coding };
                let reverse = self.m_Seg.get_ref_minus_strand();

                let mut table = None;
                if cache_coding != data_coding || reverse || self.m_CaseConversion != eCaseConversion_none {
                    table = CSeqVectorTypes::sx_get_convert_table(data_coding, cache_coding, reverse, self.m_CaseConversion);
                    if table.is_none() && cache_coding != data_coding {
                        NCBI_THROW!(
                            CSeqVectorException,
                            eCodingError,
                            STR!("Incompatible sequence codings: ", (data_coding as i32).to_string(), " -> ", (cache_coding as i32).to_string())
                        );
                    }
                }

                let data_pos = if reverse {
                    // Revert segment offset
                    self.m_Seg.get_ref_end_position()?.wrapping_sub(start - self.m_Seg.get_position()).wrapping_sub(count)
                } else {
                    self.m_Seg.get_ref_position()? + (start - self.m_Seg.get_position())
                } as usize;

                match data {
                    CSeq_data::e_Iupacna(x) => copy_8bit_any(dst, &x.0, data_pos, table, reverse)?,
                    CSeq_data::e_Iupacaa(x) => copy_8bit_any(dst, &x.0, data_pos, table, reverse)?,
                    CSeq_data::e_Ncbi2na(x) => copy_2bit_any(dst, &x.0, data_pos, table, reverse)?,
                    CSeq_data::e_Ncbi4na(x) => copy_4bit_any(dst, &x.0, data_pos, table, reverse)?,
                    CSeq_data::e_Ncbi8na(x) => copy_8bit_any(dst, &x.0, data_pos, table, reverse)?,
                    CSeq_data::e_Ncbipna(_) => NCBI_THROW!(CSeqVectorException, eCodingError, "Ncbipna conversion not implemented"),
                    CSeq_data::e_Ncbi8aa(x) => copy_8bit_any(dst, &x.0, data_pos, table, reverse)?,
                    CSeq_data::e_Ncbieaa(x) => copy_8bit_any(dst, &x.0, data_pos, table, reverse)?,
                    CSeq_data::e_Ncbipaa(_) => NCBI_THROW!(CSeqVectorException, eCodingError, "Ncbipaa conversion not implemented"),
                    CSeq_data::e_Ncbistdaa(x) => copy_8bit_any(dst, &x.0, data_pos, table, reverse)?,
                    _ => NCBI_THROW!(CSeqVectorException, eCodingError, STR!("Invalid data coding: ", (data_coding as i32).to_string())),
                }
            }
            eSeqGap => dst.fill(CSeqVectorTypes::sx_get_gap_char(self.m_Coding, self.m_CaseConversion)?),
            other => NCBI_THROW!(CSeqVectorException, eDataError = "eSeqDataError", STR!("Invalid segment type: ", (other as i32).to_string())),
        }
        self.m_CachePos = start;
        Ok(())
    }

    fn x_set_pos(&mut self, pos: TSeqPos) -> Result<(), CException> {
        let size = self.x_get_size()?;
        if pos >= size {
            if self.x_cache_size() != 0 {
                // save current cache in backup
                self.x_swap_cache();
                self.x_reset_cache();
            }
            self.m_CachePos = size;
            return Ok(());
        }
        // update current segment
        self.x_update_seg(pos)?;

        // save current cache in backup
        self.x_swap_cache();
        // check if old backup is suitable
        let mut cache_offset = pos.wrapping_sub(self.x_cache_pos());
        if cache_offset < self.x_cache_size() {
            self.m_Cache = cache_offset as usize;
        } else {
            // cannot use backup
            self.x_initialize_cache();
            let old_pos = self.x_backup_pos();
            if pos < old_pos && pos >= old_pos.wrapping_sub(kCacheSize as TSeqPos) && self.m_Seg.get_end_position() >= old_pos {
                self.x_update_cache_down(old_pos - 1)?;
                cache_offset = pos - self.x_cache_pos();
                self.m_Cache = cache_offset as usize;
            } else {
                self.x_update_cache_up(pos)?;
            }
        }
        debug_assert!(self.get_pos() == pos);
        Ok(())
    }

    fn x_update_seg(&mut self, pos: TSeqPos) -> Result<(), CException> {
        if self.m_Seg.is_invalid() {
            self.x_init_seg(pos)?;
        } else if self.m_Seg.get_position() > pos {
            // segment is ahead
            loop {
                self.x_dec_seg()?;
                // skip 0 length segments
                if !(self.m_Seg.is_valid() && self.m_Seg.get_length() == 0) {
                    break;
                }
            }
            if !self.m_Seg.is_valid() || self.m_Seg.get_position() > pos {
                // too far
                self.x_init_seg(pos)?;
            }
        } else if self.m_Seg.get_end_position() <= pos {
            // segment is behind
            loop {
                self.x_inc_seg()?;
                // skip 0 length segments
                if !(self.m_Seg.is_valid() && self.m_Seg.get_length() == 0) {
                    break;
                }
            }
            if !self.m_Seg.is_valid() || self.m_Seg.get_end_position() <= pos {
                // too far
                self.x_init_seg(pos)?;
            }
        }
        if !self.m_Seg.is_valid() && pos == self.x_get_size()? {
            // it's ok to position at the end of sequence
            return Ok(());
        }
        if !self.m_Seg.is_valid() || pos < self.m_Seg.get_position() || pos >= self.m_Seg.get_end_position() {
            NCBI_THROW!(CSeqVectorException, eDataError = "eSeqDataError", STR!("CSeqVector_CI: cannot locate segment at ", pos.to_string()));
        }
        Ok(())
    }

    /// Fill the buffer string with the count characters from the current position on
    pub fn get_seq_data(&mut self, buffer: &mut string, mut count: TSeqPos) -> Result<(), CException> {
        buffer.clear();
        let pos = self.get_pos();
        debug_assert!(pos <= self.x_get_size()?);
        count = count.min(self.x_get_size()?.wrapping_sub(pos));
        if count == 0 {
            return Ok(());
        }
        if self.m_HasTSE && !self.can_get_range(pos, pos.wrapping_add(count)) {
            NCBI_THROW!(
                CSeqVectorException,
                eDataError,
                STR!("CSeqVector_CI::GetSeqData: cannot get seq-data in range: ", pos.to_string(), "-", pos.wrapping_add(count).to_string())
            );
        }
        buffer.reserve(count as usize);
        while count != 0 {
            let chunk_count = (count as usize).min(self.m_CacheEnd - self.m_Cache);
            debug_assert!(chunk_count > 0);
            let chunk_end = self.m_Cache + chunk_count;
            buffer.extend_from_slice(&self.m_CacheData[self.m_Cache..chunk_end]);
            count -= chunk_count as TSeqPos;
            if chunk_end == self.m_CacheEnd {
                self.x_next_cache_seg()?;
            } else {
                self.m_Cache = chunk_end;
            }
        }
        Ok(())
    }

    fn x_next_cache_seg(&mut self) -> Result<(), CException> {
        let pos = self.x_cache_end_pos();
        // save current cache in backup
        let size = self.x_get_size()?;
        if pos >= size {
            // Can not go further
            if self.x_cache_pos() < pos {
                self.x_swap_cache();
                self.x_reset_cache();
                self.m_CachePos = pos;
                return Ok(());
            }
            NCBI_THROW!(CSeqVectorException, eOutOfRange, "Can not update cache: iterator beyond end");
        }
        self.x_swap_cache();
        // update current segment
        self.x_update_seg(pos)?;
        if !self.m_Seg.is_valid() {
            NCBI_THROW!(CSeqVectorException, eDataError = "eSeqDataError", STR!("CSeqVector_CI: invalid sequence length: ", pos.to_string(), " <> ", size.to_string()));
        }
        // Try to re-use backup cache
        if pos < self.x_cache_end_pos() && pos >= self.x_cache_pos() {
            self.m_Cache = (pos - self.x_cache_pos()) as usize;
        } else {
            // can not use backup cache
            self.x_reset_cache();
            self.x_update_cache_up(pos)?;
        }
        Ok(())
    }

    fn x_prev_cache_seg(&mut self) -> Result<(), CException> {
        let mut pos = self.x_cache_pos();
        if pos == 0 {
            // Can not go further
            NCBI_THROW!(CSeqVectorException, eOutOfRange, "Can not update cache: iterator beyond start");
        }
        pos -= 1;
        let size = self.x_get_size()?;
        // save current cache in backup
        self.x_swap_cache();
        // update current segment
        if self.m_Seg.is_invalid() {
            self.x_init_seg(pos)?;
        } else {
            while self.m_Seg.is_valid() && self.m_Seg.get_position() > pos {
                self.x_dec_seg()?;
            }
        }
        if !self.m_Seg.is_valid() {
            NCBI_THROW!(CSeqVectorException, eDataError = "eSeqDataError", STR!("CSeqVector_CI: invalid sequence length: ", pos.to_string(), " <> ", size.to_string()));
        }
        // Try to re-use backup cache
        if pos >= self.x_cache_pos() && pos < self.x_cache_end_pos() {
            self.m_Cache = (pos - self.x_cache_pos()) as usize;
        } else {
            // can not use backup cache
            self.x_reset_cache();
            self.x_update_cache_down(pos)?;
        }
        Ok(())
    }
}
