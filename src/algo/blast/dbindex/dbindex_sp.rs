//! algo/blast/dbindex/dbindex_sp: the parts of the index that depend on its format.
use super::dbindex::*;
use super::dbindex_search::{map_file, s_search};
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::STR;
use crate::algo::blast::core::blast_def::*;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::{CFile, CMemoryFile};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TSeqPos;
use core::ffi::c_ulong;
use core::ptr::null;
use std::ffi::OsStr;
use std::io::{Read, Write};
use std::os::unix::ffi::OsStrExt;

/// A convenience function for writing a word to a binary stream.
#[inline]
pub fn write_word(os: &mut impl Write, word: TWord) {
    let _ = os.write_all(&word.to_ne_bytes());
}

/// Iterator over the offsets of one Nmer. In this kind of list the offsets are arranged by which subword of the target
/// word they are a multiple of, so that only as many as needed are looked at.
pub struct CPreOrderedOffsetIterator {
    /// Value cached in the hash table for this Nmer.
    cache_: TWord,
    /// Start of the offset list.
    start_: *const TWord,
    /// Pointer to the current offset.
    curr_: *const TWord,
    /// Value of the special offset prefix.
    special_: TWord,
    /// Cached value of the current offset.
    offset_: TWord,
    /// Flag/divisor for the next sublist: 0 if there is none.
    more_: c_ulong,
    /// Initial value of `more_`.
    init_more_: c_ulong,
    /// Determines which offsets to consider.
    mod_: c_ulong,
    /// Flag indicating the boundary offset.
    boundary_: bool,
    /// Minimum offset used by the index.
    min_offset_: c_ulong,
    /// End of list flag.
    end_: bool,
}

pub type TOffsetData = COffsetData;
pub type TOffsetIterator = CPreOrderedOffsetIterator;

impl CPreOrderedOffsetIterator {
    /// `offset_data`: the lists; `key`: the Nmer; `ws`: target word size
    #[inline]
    pub unsafe fn new(offset_data: &TOffsetData, key: TWord, ws: c_ulong) -> Self {
        let h = offset_data.base.hkey_width() - 1;
        let s = offset_data.base.get_stride();
        let w = offset_data.base.get_ws_hint();
        let more = w.wrapping_sub(h) / s;
        let mut r = CPreOrderedOffsetIterator {
            cache_: offset_data.base.hash_table_.at(key as usize),
            start_: null(),
            curr_: null(),
            special_: 0,
            offset_: 0,
            more_: more,
            init_more_: more,
            mod_: ws.wrapping_sub(h) / s,
            boundary_: false,
            min_offset_: offset_data.base.get_min_offset(),
            end_: false,
        };
        if r.cache_ != 0 {
            r.curr_ = offset_data.data_start_.add(r.cache_ as usize).sub(1);
            r.start_ = r.curr_;
        } else {
            r.init_more_ = 0;
            r.more_ = 0;
            r.end_ = true;
        }
        r
    }

    /// Reset the iterator to the start of the same list.
    pub fn reset(&mut self) {
        self.special_ = 0;
        self.boundary_ = false;
        self.end_ = false;
        self.more_ = self.init_more_;
        if self.cache_ != 0 {
            self.curr_ = self.start_;
        } else {
            self.curr_ = null();
            self.more_ = 0;
            self.end_ = true;
        }
    }

    /// Advance the iterator. False if the end of the (sub)list is reached.
    #[inline]
    pub unsafe fn next(&mut self) -> bool {
        if self.curr_.is_null() {
            return false;
        }

        self.curr_ = self.curr_.add(1);
        self.offset_ = *self.curr_;
        if self.offset_ == 0 {
            self.more_ = 0;
            self.end_ = true;
            false
        } else if (self.offset_ as c_ulong) < self.min_offset_ {
            self.boundary_ = true;
            self.special_ = self.offset_;
            true
        } else if self.boundary_ {
            self.boundary_ = false;
            true
        } else if self.offset_ as c_ulong % self.more_ == 0 {
            true
        } else {
            self.more_ = if self.more_ <= self.mod_ { 0 } else { self.more_ - 1 };
            self.curr_ = self.curr_.sub(1);
            self.special_ = 0;
            self.end_ = true;
            false
        }
    }

    /// Check if more sublists are available.
    #[inline]
    pub fn more(&self) -> bool {
        self.more_ != 0
    }

    /// Iterator dereference.
    #[inline]
    pub fn offset(&self) -> TWord {
        self.offset_
    }

    /// Advance the iterator, over the prefix of a boundary offset.
    pub unsafe fn advance(&mut self) -> bool {
        if self.next() {
            if self.boundary_ {
                self.next();
            }
            return true;
        }
        false
    }

    /// Get the decoded offset value of the current position.
    pub fn get_offset_value(&self) -> TOffsetValue {
        TOffsetValue { special: self.special_, offset: (self.offset_ as c_ulong).wrapping_sub(self.min_offset_) as u32 }
    }

    /// Check for the end of the (sub)list.
    pub fn end(&self) -> bool {
        self.end_
    }
}

/// Type representing the offset lists of an index. (The original's only iterator is `CPreOrderedOffsetIterator`.)
pub struct COffsetData {
    pub base: COffsetData_Base,
    /// Offset data storage.
    pub offsets_: CVectorWrap<TWord>,
    /// Start of the offset data.
    pub data_start_: *mut TWord,
}

impl COffsetData {
    /// `map`: the memory of the index, which is moved behind the offset lists
    pub unsafe fn new(map: &mut *mut TWord, hkey_width: c_ulong, stride: c_ulong, ws_hint: c_ulong) -> Self {
        let base = COffsetData_Base::new(map, hkey_width, stride, ws_hint);
        let mut r = COffsetData { base, offsets_: CVectorWrap::default(), data_start_: core::ptr::null_mut() };
        if !map.is_null() {
            r.offsets_.set_ptr(*map, r.base.total_ as usize);
            r.data_start_ = *map;
            *map = map.add(r.base.total_ as usize);
        }
        r
    }
}

/// CDbIndex implementation for the given format
pub struct CDbIndex_Impl<const LEGACY: bool> {
    pub base: CDbIndex,
    /// Memory mapped file; or none if `map_start_` has the data
    mapfile_: Option<CMemoryFile>,
    /// The index data, if it was read from the file.
    #[allow(dead_code)] // only kept alive
    map_start_: Option<Vec<TWord>>,
    /// Object representing the offset lists; none after `remap`
    offset_data_: Option<TOffsetData>,
    /// Offset of the subject map in the file.
    subject_map_offset_: usize,
    /// Index format version.
    version_: c_ulong,
    /// Stride value used during index creation.
    stride_: c_ulong,
}

// The memory that the structures point to belongs to the index and isn't changed.
unsafe impl<const LEGACY: bool> Send for CDbIndex_Impl<LEGACY> {}
unsafe impl<const LEGACY: bool> Sync for CDbIndex_Impl<LEGACY> {}

impl<const LEGACY: bool> CDbIndex_Impl<LEGACY> {
    /// Size of the index file header.
    pub const HEADER_SIZE: usize = 16 + 7 * size_of::<TWord>();

    /// `mapfile` or `data`: the index
    unsafe fn new(mapfile: Option<CMemoryFile>, header: SIndexHeader, idmap: Vec<string>, mut data: Option<Vec<TWord>>) -> Self {
        let stride = get_index_stride::<LEGACY>(&header);
        let map_start = match (&mapfile, &mut data) {
            (Some(mapfile), _) => mapfile.get_ptr() as *mut TWord,
            (_, Some(data)) => data.as_mut_ptr(),
            _ => unreachable!("load_index has one of both"),
        };
        let mut map = map_start.byte_add(Self::HEADER_SIZE);
        let offset_data = TOffsetData::new(&mut map, header.hkey_width_, stride, get_index_ws_hint::<LEGACY>(&header));
        let subject_map_offset_ = map.byte_offset_from(map_start) as usize;
        let subject_map_ = CSubjectMap::from_header(&mut map, &header);
        let base = CDbIndex { start_: header.start_, start_chunk_: header.start_chunk_, stop_: header.stop_, stop_chunk_: header.stop_chunk_, header_: header, subject_map_, idmap_: idmap };
        CDbIndex_Impl { base, mapfile_: mapfile, map_start_: data, offset_data_: Some(offset_data), subject_map_offset_, version_: VERSION as c_ulong, stride_: stride }
    }

    fn x_offset_data(&self) -> &TOffsetData {
        self.offset_data_.as_ref().expect("remap() was not called")
    }

    /// Get the hash key width of the index.
    pub fn hkey_width(&self) -> c_ulong {
        self.x_offset_data().base.hkey_width()
    }

    /// Create an offset list iterator corresponding to the given Nmer value.
    #[inline]
    pub unsafe fn offset_iterator(&self, nmer: TWord, r#mod: c_ulong) -> TOffsetIterator {
        TOffsetIterator::new(self.offset_data_.as_ref().unwrap_unchecked(), nmer, r#mod)
    }

    /// Get the total number of sequence chunks in the index.
    pub fn num_chunks(&self) -> TSeqNum {
        self.base.subject_map_.num_chunks()
    }

    /// Get the total number of logical sequences in the index.
    pub fn num_subjects(&self) -> TSeqNum {
        self.base.subject_map_.num_subjects()
    }

    /// Get the subject map instance from the index object.
    pub fn get_subject_map(&self) -> &CSubjectMap {
        &self.base.subject_map_
    }

    /// Get the start of compressed raw sequence data.
    #[inline(always)]
    pub fn get_seq_store_base(&self) -> *const u8 {
        self.base.subject_map_.get_seq_store_base()
    }

    /// Get the index format version.
    pub fn version(&self) -> c_ulong {
        self.version_
    }
}

impl<const LEGACY: bool> IDbIndex for CDbIndex_Impl<LEGACY> {
    fn base(&self) -> &CDbIndex {
        &self.base
    }

    unsafe fn search(&self, query: *const BLAST_SequenceBlk, locs: Option<&BlastSeqLoc>, search_options: &SSearchOptions) -> CSearchResults {
        s_search(self, query, locs, search_options)
    }

    fn get_seq_len(&self, oid: TSeqNum) -> Result<TSeqPos, CException> {
        Ok(self.base.subject_map_.get_seq_len(oid - self.base.start_))
    }

    fn get_seq_data(&self, oid: TSeqNum) -> Result<*const u8, CException> {
        Ok(self.base.subject_map_.get_seq_data(oid - self.base.start_))
    }

    fn remap(&mut self) -> Result<(), CException> {
        if let Some(mapfile) = &mut self.mapfile_ {
            self.base.subject_map_ = CSubjectMap::default();
            self.offset_data_ = None;
            mapfile.unmap();
            let mut map = mapfile.map(self.subject_map_offset_ as i64, 0)? as *mut TWord;
            self.base.subject_map_ = unsafe { CSubjectMap::new(&mut map, self.base.start_, self.base.stop_, self.stride_) };
        }
        Ok(())
    }
}

/// `CDbIndex::LoadIndex`: load an index of the given format
pub fn load_index<const LEGACY: bool>(fname: &string, nomap: bool) -> Result<Box<dyn IDbIndex>, CException> {
    let mut idmap = vec![];
    if let Ok(idmap_stream) = std::fs::read(OsStr::from_bytes(&STR!(fname, ".map"))) {
        idmap.extend(idmap_stream.split(u8::is_ascii_whitespace).filter(|line| !line.is_empty()).map(<[u8]>::to_vec));
        // the attempt to read behind the last one
        if idmap_stream.last().is_none_or(u8::is_ascii_whitespace) {
            idmap.push(string::new());
        }
    }

    let mut map = None;
    let mut data = None;
    let header;

    if nomap {
        let l = CFile::new(fname).get_length() as usize;
        let mut buf: Vec<TWord> = vec![];
        if buf.try_reserve_exact(1 + l / size_of::<TWord>()).is_err() {
            err_post(eDiag_Error, b"not enough memory for index");
            NCBI_THROW!(CDbIndex_Exception, eIO = "I/O error", "not enough memory for index");
        }
        buf.resize(1 + l / size_of::<TWord>(), 0);
        if let Ok(mut s) = std::fs::File::open(OsStr::from_bytes(fname)) {
            let _ = s.read_exact(unsafe { core::slice::from_raw_parts_mut(buf.as_mut_ptr() as *mut u8, l) });
        }
        header = unsafe { read_index_header::<LEGACY>(buf.as_ptr()) }?;
        data = Some(buf);
    } else {
        let Some(m) = map_file(fname) else {
            NCBI_THROW!(CDbIndex_Exception, eIO = "I/O error", "can not map index");
        };
        header = unsafe { read_index_header::<LEGACY>(m.get_ptr() as *const TWord) }?;
        map = Some(m);
    }

    Ok(Box::new(unsafe { CDbIndex_Impl::<LEGACY>::new(map, header, idmap, data) }))
}
