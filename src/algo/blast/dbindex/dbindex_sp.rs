//! algo/blast/dbindex/dbindex_sp: the parts of the index that depend on its format.
use ncbi_toolkit::c_compat::path_of_bytes;
use super::dbindex::*;
use super::dbindex_search::{map_file, s_search};
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::STR;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::c_array::Shared;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CMemoryFile;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TSeqPos;

use std::io::Write;
use std::sync::Arc;

/// A convenience function for writing a word to a binary stream.
#[inline]
pub fn write_word(os: &mut impl Write, word: TWord) {
    let _ = os.write_all(&word.to_ne_bytes());
}

/// Iterator over the offsets of one Nmer. In this kind of list the offsets are arranged by which subword of the target
/// word they are a multiple of, so that only as many as needed are looked at.
pub struct CPreOrderedOffsetIterator<'a> {
    /// Value cached in the hash table for this Nmer.
    cache_: TWord,
    /// The offset lists. That of this Nmer begins at `cache_`, unless that is 0: then there is none.
    data_: &'a [TWord],
    /// Position in them of the next offset. (The original points to the current one.)
    next_: usize,
    /// Value of the special offset prefix.
    special_: TWord,
    /// Cached value of the current offset.
    offset_: TWord,
    /// Flag/divisor for the next sublist: 0 if there is none.
    more_: u64,
    /// Initial value of `more_`.
    init_more_: u64,
    /// Determines which offsets to consider.
    mod_: u64,
    /// Flag indicating the boundary offset.
    boundary_: bool,
    /// Minimum offset used by the index.
    min_offset_: u64,
    /// End of list flag.
    end_: bool,
}

pub type TOffsetData = COffsetData;
pub type TOffsetIterator<'a> = CPreOrderedOffsetIterator<'a>;

impl<'a> CPreOrderedOffsetIterator<'a> {
    /// `offset_data`: the lists; `key`: the Nmer; `ws`: target word size
    #[inline]
    pub fn new(offset_data: &'a TOffsetData, key: TWord, ws: u64) -> Self {
        let h = offset_data.base.hkey_width() - 1;
        let s = offset_data.base.get_stride();
        let w = offset_data.base.get_ws_hint();
        let more = w.wrapping_sub(h) / s;
        let mut r = CPreOrderedOffsetIterator {
            cache_: offset_data.base.hash_table_[key as usize],
            data_: &offset_data.offsets_,
            next_: 0,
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
            r.next_ = r.cache_ as usize;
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
            self.next_ = self.cache_ as usize;
        } else {
            self.more_ = 0;
            self.end_ = true;
        }
    }

    /// Advance the iterator. False if the end of the (sub)list is reached.
    #[inline]
    pub fn next(&mut self) -> bool {
        if self.cache_ == 0 {
            return false;
        }

        self.offset_ = self.data_[self.next_];
        self.next_ += 1;
        if self.offset_ == 0 {
            self.more_ = 0;
            self.end_ = true;
            false
        } else if (self.offset_ as u64) < self.min_offset_ {
            self.boundary_ = true;
            self.special_ = self.offset_;
            true
        } else if self.boundary_ {
            self.boundary_ = false;
            true
        } else if (self.offset_ as u64).is_multiple_of(self.more_) {
            true
        } else {
            self.more_ = if self.more_ <= self.mod_ { 0 } else { self.more_ - 1 };
            self.next_ -= 1;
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
    pub fn advance(&mut self) -> bool {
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
        TOffsetValue { special: self.special_, offset: (self.offset_ as u64).wrapping_sub(self.min_offset_) as u32 }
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
    pub offsets_: Shared<TWord>,
}

impl COffsetData {
    /// `map`: the memory of the index, which is moved behind the offset lists
    pub fn new(map: &mut CIndexMap, hkey_width: u64, stride: u64, ws_hint: u64) -> Result<Self, CException> {
        let base = COffsetData_Base::new(map, hkey_width, stride, ws_hint)?;
        let offsets_ = map.words(base.total_ as usize)?;
        Ok(COffsetData { base, offsets_ })
    }
}

/// CDbIndex implementation for the given format
pub struct CDbIndex_Impl<const LEGACY: bool> {
    pub base: CDbIndex,
    /// Memory mapped file; or none if the data was read from it
    mapfile_: Option<Arc<CMemoryFile>>,
    /// Object representing the offset lists; none after `remap`
    offset_data_: Option<TOffsetData>,
    /// Offset of the subject map in the file.
    subject_map_offset_: usize,
    /// Index format version.
    version_: u64,
    /// Stride value used during index creation.
    stride_: u64,
}

impl<const LEGACY: bool> CDbIndex_Impl<LEGACY> {
    /// Size of the index file header.
    pub const HEADER_SIZE: usize = 16 + 7 * size_of::<TWord>();

    /// `map`: the index, behind its header; `mapfile`: the file if it is mapped
    fn new(mapfile: Option<Arc<CMemoryFile>>, mut map: CIndexMap, header: SIndexHeader, idmap: Vec<string>) -> Result<Self, CException> {
        let stride = get_index_stride::<LEGACY>(&header);
        debug_assert!(map.pos() * size_of::<TWord>() == Self::HEADER_SIZE);
        let offset_data = TOffsetData::new(&mut map, header.hkey_width_, stride, get_index_ws_hint::<LEGACY>(&header))?;
        let subject_map_offset_ = map.pos() * size_of::<TWord>();
        let subject_map_ = CSubjectMap::from_header(&mut map, &header)?;
        let base = CDbIndex { start_: header.start_, start_chunk_: header.start_chunk_, stop_: header.stop_, stop_chunk_: header.stop_chunk_, header_: header, subject_map_, idmap_: idmap };
        Ok(CDbIndex_Impl { base, mapfile_: mapfile, offset_data_: Some(offset_data), subject_map_offset_, version_: VERSION as u64, stride_: stride })
    }

    fn x_offset_data(&self) -> &TOffsetData {
        self.offset_data_.as_ref().expect("remap() was not called")
    }

    /// Get the hash key width of the index.
    pub fn hkey_width(&self) -> u64 {
        self.x_offset_data().base.hkey_width()
    }

    /// Create an offset list iterator corresponding to the given Nmer value.
    #[inline]
    pub fn offset_iterator(&self, nmer: TWord, r#mod: u64) -> TOffsetIterator<'_> {
        TOffsetIterator::new(self.x_offset_data(), nmer, r#mod)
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

    /// Get the compressed raw sequence data.
    #[inline(always)]
    pub fn get_seq_store_base(&self) -> &[u8] {
        self.base.subject_map_.get_seq_store_base()
    }

    /// Get the index format version.
    pub fn version(&self) -> u64 {
        self.version_
    }
}

impl<const LEGACY: bool> IDbIndex for CDbIndex_Impl<LEGACY> {
    fn base(&self) -> &CDbIndex {
        &self.base
    }

    fn search(&self, query: &[u8], locs: Option<&BlastSeqLoc>, search_options: &SSearchOptions) -> CSearchResults {
        s_search(self, query, locs, search_options)
    }

    fn get_seq_len(&self, oid: TSeqNum) -> Result<TSeqPos, CException> {
        Ok(self.base.subject_map_.get_seq_len(oid - self.base.start_))
    }

    fn get_seq_data(&self, oid: TSeqNum) -> Result<&[u8], CException> {
        Ok(self.base.subject_map_.get_seq_data(oid - self.base.start_))
    }

    fn remap(&mut self) -> Result<(), CException> {
        if let Some(mapfile) = &mut self.mapfile_ {
            self.base.subject_map_ = CSubjectMap::default();
            self.offset_data_ = None;
            // nobody else has a part of it now
            let file = Arc::get_mut(mapfile).expect("the parts of an index stay in it");
            file.unmap();
            file.map(self.subject_map_offset_ as i64, 0)?;
            let mut map = CIndexMap::from_file(mapfile)?;
            self.base.subject_map_ = CSubjectMap::new(&mut map, self.base.start_, self.base.stop_, self.stride_)?;
        }
        Ok(())
    }
}

/// `CDbIndex::LoadIndex`: load an index of the given format
pub fn load_index<const LEGACY: bool>(fname: &string, nomap: bool) -> Result<Box<dyn IDbIndex>, CException> {
    let mut idmap = vec![];
    if let Ok(idmap_stream) = std::fs::read(path_of_bytes(&STR!(fname, ".map"))) {
        idmap.extend(idmap_stream.split(u8::is_ascii_whitespace).filter(|line| !line.is_empty()).map(<[u8]>::to_vec));
        // the attempt to read behind the last one
        if idmap_stream.last().is_none_or(u8::is_ascii_whitespace) {
            idmap.push(string::new());
        }
    }

    let mut mapfile = None;
    let mut map;

    if nomap {
        // what can't be read is missing at the end
        map = CIndexMap::from_bytes(&std::fs::read(path_of_bytes(fname)).unwrap_or_default());
    } else {
        let Some(m) = map_file(fname) else {
            NCBI_THROW!(CDbIndex_Exception, eIO = "I/O error", "can not map index");
        };
        map = CIndexMap::from_file(mapfile.insert(Arc::new(m)))?;
    }

    let header = read_index_header::<LEGACY>(&mut map)?;
    Ok(Box::new(CDbIndex_Impl::<LEGACY>::new(mapfile, map, header, idmap)?))
}
