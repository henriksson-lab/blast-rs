//! algo/blast/dbindex/dbindex_factory: creates an index.
//!
//! Left out: nothing. The two texts for the progress ("Last processed: ...", "Index size: ...") aren't made, as the original
//! makes them but doesn't print them.
use super::dbindex::*;
use super::dbindex_sp::write_word;
use super::sequence_istream::*;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::STR;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding::eCoding_Iupac;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use ncbi_toolkit::objmgr::util::seqtitle::get_title;
use core::ffi::c_ulong;
use core::ptr::null_mut;
use std::io::Write;
use std::sync::Arc;

/// Code of a nucleotide letter, from 1. All but the four bases have 0.
#[inline]
fn base_value(r: u8) -> u8 {
    match r {
        b'A' => 1,
        b'C' => 2,
        b'G' => 3,
        b'T' => 4,
        _ => 0,
    }
}

const CR: TSeqPos = super::dbindex::CR as TSeqPos;

/// A valid segment (one that has no ambiguities and isn't masked) of a chunk
#[derive(Clone, Copy)]
struct SSeqSeg {
    /// Start of the segment.
    start_: TSeqPos,
    /// One past the end of the segment.
    stop_: TSeqPos,
}

/// Helper class to manage the masked intervals of a sequence. The iterators are indexes here.
#[derive(Default)]
struct CMaskHelper {
    /// Set of lists of masked intervals.
    c_locs_: Vec<Arc<CSeq_loc>>,
    /// Points to the current element in c_locs_.
    vit_: usize,
    /// Points to the current masked interval.
    it_: usize,
    /// Start of the current masked interval.
    start_: TSeqPos,
    /// One past the end of the current masked interval.
    stop_: TSeqPos,
}

impl CMaskHelper {
    /// Add a set of masked intervals.
    fn add(&mut self, loc: &Arc<CSeq_loc>) {
        if matches!(**loc, CSeq_loc::e_Packed_int(_)) {
            self.c_locs_.push(loc.clone());
        }
    }

    /// `**vit_`
    fn x_loc(&self) -> &[CSeq_interval] {
        match &*self.c_locs_[self.vit_] {
            CSeq_loc::e_Packed_int(p) => &p.0,
            _ => &[],
        }
    }

    /// Take over the interval at `it_`.
    fn x_set_interval(&mut self) {
        let it = &self.x_loc()[self.it_];
        let (from, to) = (it.from, it.to);
        self.start_ = from;
        self.stop_ = to.wrapping_add(1);
    }

    /// Initialize the object: start at the first interval.
    fn init(&mut self) {
        self.vit_ = 0;
        while self.vit_ != self.c_locs_.len() {
            self.it_ = 0;
            if self.it_ != self.x_loc().len() {
                self.x_set_interval();
                break;
            }
            self.vit_ += 1;
        }
    }

    /// Check if any more masked intervals are available.
    fn good(&self) -> bool {
        self.vit_ != self.c_locs_.len()
    }

    /// Move to the next masked interval. (As in the original, this goes past the first interval of all lists but the first.)
    fn advance(&mut self) {
        while self.good() {
            // behind the end of a std::list comes its beginning
            self.it_ = if self.it_ == self.x_loc().len() { 0 } else { self.it_ + 1 };
            if self.it_ != self.x_loc().len() {
                self.x_set_interval();
                return;
            }

            self.vit_ += 1;
            if self.good() {
                self.it_ = 0;
            }
        }
    }

    /// Move the current interval back to where `pos` may be in or behind it.
    fn adjust(&mut self, pos: TSeqPos) {
        loop {
            let notdone = self.retreat();
            if !(notdone && pos < self.stop_) {
                break;
            }
        }
    }

    /// Go to the last interval of the list at `vit_`, which isn't empty.
    fn x_last(&mut self) {
        self.it_ = self.x_loc().len() - 1;
        self.x_set_interval();
    }

    /// Move to the previous interval. False if there is none.
    fn retreat(&mut self) -> bool {
        if self.c_locs_.is_empty() {
            return false;
        }

        if !self.good() {
            self.vit_ -= 1;
            while self.vit_ != 0 && self.x_loc().is_empty() {
                self.vit_ -= 1;
            }

            if !self.x_loc().is_empty() {
                self.x_last();
                return true;
            }

            self.vit_ = self.c_locs_.len();
            return false;
        }

        if self.it_ != 0 {
            self.it_ -= 1;
            self.x_set_interval();
            return true;
        }

        if self.vit_ == 0 {
            self.init();
            return false;
        }

        self.vit_ -= 1;
        while self.vit_ != 0 && self.x_loc().is_empty() {
            self.vit_ -= 1;
        }

        if !self.x_loc().is_empty() {
            self.x_last();
            return true;
        }

        self.init();
        false
    }

    /// Check if the given position is masked. Positions must come in order.
    fn r#in(&mut self, pos: TSeqPos) -> bool {
        while self.good() && pos >= self.stop_ {
            self.advance();
        }
        if !self.good() {
            return false;
        }
        pos >= self.start_
    }
}

/// `CSubjectMap_Factory_TBase::SSeqInfo`: information about one sequence chunk
struct SSeqInfo {
    /// Start of the chunk in the sequence store.
    seq_start_: TWord,
    /// Length of the sequence. (The original only passes this on.)
    #[allow(dead_code)]
    len_: TWord,
    /// Vector of valid segments.
    segs_: Vec<SSeqSeg>,
}

/// Element of the map of logical sequences: chunks of short sequences are combined.
struct SLIdMapElement {
    /// First chunk.
    start_: TSeqNum,
    /// One past the last chunk.
    end_: TSeqNum,
    /// Start of the sequence data.
    seq_start_: TSeqPos,
    /// One past the end of the sequence data: like the original, the start in bytes and the length in bases, added.
    seq_end_: TSeqPos,
}

/// Creates the subject map of an index: `CSubjectMap_Factory` with its bases `CSubjectMap_Factory_TBase` and
/// `CSubjectMap_Factory_Base`. Where they have functions of the same name, those of the bases are `tbase_...` and `base_...`.
struct CSubjectMap_Factory {
    // CSubjectMap_Factory_Base
    /// Max size of a chunk in bases.
    chunk_size_: c_ulong,
    /// Length of overlap between consequtive chunks of one sequence.
    chunk_overlap_: c_ulong,
    /// Number of the last sequence whose data has been comitted.
    committed_: TSeqNum,
    /// Number of the last valid chunk.
    last_chunk_: TSeqNum,
    /// Number of the current chunk of the current sequence.
    c_chunk_: TSeqNum,
    /// CSeqVector of the sequence being processed.
    c_seq_: Option<CSeqVector>,
    /// The sequence store.
    seq_store_: Vec<u8>,
    /// Current capacity of the sequence store.
    ss_cap_: usize,
    /// For each subject the number of its first chunk, from 1.
    subjects_: Vec<TSeqNum>,
    /// Object to manage masked positions.
    mask_helper_: CMaskHelper,
    /// Stride to use when creating the index.
    stride_: c_ulong,
    /// Min offset to be used in the index.
    min_offset_: c_ulong,

    // CSubjectMap_Factory_TBase
    /// Set of chunks.
    chunks_: Vec<SSeqInfo>,

    // CSubjectMap_Factory
    /// Subject lengths.
    lengths_: Vec<TWord>,
    /// Mapping from logical ids to chunks.
    lid_map_: Vec<SLIdMapElement>,
    /// Length of the current logical sequence.
    cur_lid_len_: TSeqPos,
    /// Number of bits used to encode offset.
    offset_bits_: u8,
}

/// Sequence data storage is increased by this.
const SS_INCR: usize = 100 * 1024 * 1024;
/// Increase the storage if there is less space left than this.
const SS_THRESH: usize = 10 * 1024 * 1024;

impl CSubjectMap_Factory {
    fn new(options: &SOptions) -> Self {
        let min_offset_ = get_min_offset(options.stride);
        let max_len = (1 + options.chunk_size / options.stride) + min_offset_;
        let mut offset_bits_ = 16;
        while (max_len >> offset_bits_) != 0 {
            offset_bits_ += 1;
        }
        CSubjectMap_Factory {
            chunk_size_: options.chunk_size,
            chunk_overlap_: options.chunk_overlap,
            committed_: 0,
            last_chunk_: 0,
            c_chunk_: 0,
            c_seq_: None,
            seq_store_: vec![0; options.stride as usize],
            ss_cap_: SS_INCR,
            subjects_: vec![],
            mask_helper_: CMaskHelper::default(),
            stride_: options.stride,
            min_offset_,
            chunks_: vec![],
            lengths_: vec![],
            lid_map_: vec![],
            cur_lid_len_: 0,
            offset_bits_,
        }
    }

    /// Size of the sequence being processed; 0 before the first one
    fn x_seq_size(&self) -> TSeqPos {
        self.c_seq_.as_ref().map_or(0, CSeqVector::size)
    }

    /// Load the sequence into `c_seq_`. Returns the first word of its title.
    fn extract_seq_vector(&mut self, sd: &TSeqData) -> Result<string, CException> {
        let entry = match &sd.seq_entry_ {
            Some(entry) if matches!(**entry, CSeq_entry::e_Seq(_)) => entry,
            _ => NCBI_THROW!(CDbIndex_Exception, eBadOption = "bad index creation option", "input seq-entry is NULL or not a sequence"),
        };

        let scope = CScope::new();
        let bsh = scope.add_top_level_seq_entry(entry, CObjectManager::kPriority_Default)?.swap_remove(0);
        self.c_seq_ = Some(bsh.get_seq_vector(eCoding_Iupac, eNa_strand_unknown)?);
        let mut idstr = get_title(&bsh)?;
        if let Some(pos) = idstr.iter().position(|c| b" \t".contains(c)) {
            idstr.truncate(pos);
        }
        Ok(idstr)
    }

    /// `CSubjectMap_Factory_Base::NewSequenceInit`
    fn base_new_sequence_init(&mut self, sd: &TSeqData, start_chunk: TSeqNum) -> Result<string, CException> {
        let mut result = b"unknown".to_vec();
        self.subjects_.push(0);
        self.c_chunk_ = start_chunk;

        if sd.is_set() {
            result = self.extract_seq_vector(sd)?;
            self.mask_helper_ = CMaskHelper::default();
            for mask_it in &sd.mask_locs_ {
                self.mask_helper_.add(mask_it);
            }
            self.mask_helper_.init();
        }

        Ok(result)
    }

    /// Start processing of a new sequence. Returns its id.
    fn new_sequence_init(&mut self, sd: &TSeqData, start_chunk: TSeqNum) -> Result<string, CException> {
        let result = self.base_new_sequence_init(sd, start_chunk)?;
        self.lengths_.push(self.x_seq_size());
        Ok(result)
    }

    /// Return the start of the raw storage for compressed subject sequence data.
    fn seq_store_start(&self) -> *const u8 {
        self.seq_store_.as_ptr()
    }

    /// Get the total memory usage by the subject map in bytes.
    fn total(&self) -> TWord {
        self.seq_store_.len() as TWord
    }

    /// Get the internal number of the last sequence, from 1.
    fn get_last_sequence(&self) -> TSeqNum {
        self.subjects_.len() as TSeqNum
    }

    /// Get the current chunk number of the current sequence.
    fn get_last_sequence_chunk(&self) -> TSeqNum {
        self.c_chunk_
    }

    /// Get the index of the last valid chunk.
    fn last_good_sequence(&self) -> TSeqNum {
        self.last_chunk_
    }

    /// Get the information about the given chunk, from 1; none if there is no such one.
    fn get_seq_info(&self, snum: TSeqNum) -> Option<&SSeqInfo> {
        if snum > self.last_chunk_ { None } else { Some(&self.chunks_[snum as usize - 1]) }
    }

    /// `CSubjectMap_Factory_TBase::Save`
    fn tbase_save(&self, os: &mut impl Write) {
        const SIZE: usize = size_of::<TWord>();
        let subject_map_size = ((self.subjects_.len() * SIZE) as TWord as usize + self.chunks_.len() * SIZE) as TWord;
        write_word(os, subject_map_size);
        for &it in &self.subjects_ {
            write_word(os, it);
        }
        for it in &self.chunks_ {
            write_word(os, it.seq_start_);
        }
        write_word(os, self.seq_store_.len() as TWord);
        write_word(os, self.seq_store_.len() as TWord);
        let _ = os.write_all(&self.seq_store_);
        let _ = os.flush();
    }

    /// `CSubjectMap_Factory_TBase::AddSequenceChunk`: append the next chunk of the input sequence to the subject map.
    /// `seq_off`: start of its data in the sequence store. False if there was no more chunk.
    fn tbase_add_sequence_chunk(&mut self, seq_off: usize) -> Result<bool, CException> {
        let chunk_start = ((self.chunk_size_ - self.chunk_overlap_) * self.c_chunk_ as c_ulong) as TSeqPos;
        self.c_chunk_ += 1;
        let c_seq_ = self.c_seq_.as_ref().filter(|seq| chunk_start < seq.size());
        let Some(c_seq_) = c_seq_ else {
            self.c_chunk_ -= 1;
            return Ok(false);
        };

        let chunk_end = ((chunk_start as c_ulong + self.chunk_size_) as TSeqPos).min(c_seq_.size());
        let chunk_len = chunk_end - chunk_start;
        let mut segs: Vec<SSeqSeg> = vec![];

        if chunk_len > 0 {
            let mut r#in = false;
            self.mask_helper_.adjust(chunk_start);

            for pos in chunk_start..chunk_end {
                let letter = base_value(c_seq_.at(pos)?);
                let in1 = letter == 0 || self.mask_helper_.r#in(pos);

                if in1 && !r#in {
                    if segs.is_empty() {
                        segs.push(SSeqSeg { start_: 0, stop_: 0 });
                    }
                    segs.last_mut().unwrap().stop_ = pos - chunk_start;
                    r#in = true;
                } else if !in1 && r#in {
                    segs.push(SSeqSeg { start_: pos - chunk_start, stop_: 0 });
                    r#in = false;
                }
            }

            if !r#in {
                if segs.is_empty() {
                    segs.push(SSeqSeg { start_: 0, stop_: 0 });
                }
                segs.last_mut().unwrap().stop_ = chunk_end - chunk_start;
            }
        }

        self.chunks_.push(SSeqInfo { seq_start_: seq_off as TWord, len_: c_seq_.size(), segs_: segs });

        let last_subject = self.subjects_.last_mut().unwrap();
        if *last_subject == 0 {
            *last_subject = self.chunks_.len() as TSeqNum;
        }

        self.last_chunk_ = self.chunks_.len() as TSeqNum;
        Ok(true)
    }

    /// Revert to the state before the start of processing of the current sequence.
    fn roll_back(&mut self) {
        if let Some(last_subject) = self.subjects_.last_mut() {
            self.last_chunk_ = *last_subject - 1;
            self.c_chunk_ = 0;
            *last_subject = 0;
        }
    }

    /// Finalize processing of the current sequence.
    fn commit(&mut self) {
        if (self.last_chunk_ as usize) < self.chunks_.len() {
            let newsize = self.chunks_[self.last_chunk_ as usize].seq_start_ as usize;
            self.seq_store_.resize(newsize, 0);
            self.chunks_.truncate(self.last_chunk_ as usize);
        }

        self.committed_ = self.last_chunk_;
    }

    /// Append the next chunk of the input sequence to the subject map. `overflow` is set if there would be too many
    /// logical sequences.
    fn add_sequence_chunk(&mut self, overflow: &mut bool) -> Result<bool, CException> {
        *overflow = false;
        let starting = self.c_chunk_ == 0;
        let chunk_start = ((self.chunk_size_ - self.chunk_overlap_) * self.c_chunk_ as c_ulong) as TSeqPos;
        let seq_off = if starting {
            self.seq_store_.len()
        } else {
            self.chunks_.last().unwrap().seq_start_ as usize + ((self.chunk_size_ - self.chunk_overlap_) / super::dbindex::CR) as usize
        };

        if !self.tbase_add_sequence_chunk(seq_off)? {
            return Ok(false);
        }

        let seqlen = self.x_seq_size();
        let length_limit: TSeqPos = 1 << (self.offset_bits_ - 1);
        let chunk_end = ((chunk_start as c_ulong + self.chunk_size_) as TSeqPos).min(seqlen);
        let chunk_len = chunk_end - chunk_start;

        if self.lid_map_.is_empty() || self.cur_lid_len_ + chunk_len > length_limit {
            let lid_bits = 8 * size_of::<TWord>() as u8 - self.offset_bits_;
            let lid_limit = 1usize << lid_bits;
            if self.lid_map_.len() >= lid_limit {
                *overflow = true;
                return Ok(true);
            }

            self.lid_map_.push(SLIdMapElement { start_: self.chunks_.len() as TSeqNum - 1, end_: 0, seq_start_: seq_off as TSeqPos, seq_end_: 0 });
            self.cur_lid_len_ = 0;
        }

        let lid = self.lid_map_.last_mut().unwrap();
        lid.end_ = self.chunks_.len() as TSeqNum;
        self.cur_lid_len_ += chunk_len;
        lid.seq_end_ = lid.seq_start_.wrapping_add(self.cur_lid_len_);

        if starting && seqlen > 0 {
            if self.ss_cap_ <= self.seq_store_.len() + SS_THRESH {
                self.ss_cap_ += SS_INCR;
                self.seq_store_.reserve(self.ss_cap_ - self.seq_store_.len());
            }

            let c_seq_ = self.c_seq_.as_ref().unwrap();
            let mut accum = 0u8;
            let mut lc = 0;

            for pos in 0..seqlen {
                let mut letter = base_value(c_seq_.at(pos)?);
                if letter != 0 {
                    letter -= 1;
                }
                accum = (accum << 2) + letter;
                if lc == 3 {
                    self.seq_store_.push(accum);
                }
                lc = (lc + 1) % CR;
            }

            if lc != 0 {
                accum <<= (CR - lc) * 2;
                self.seq_store_.push(accum);
            }
        }

        Ok(true)
    }

    /// The logical sequence that has the data at `seq`: its index, and the offset of `off` in it
    #[inline]
    fn x_find_lid(&self, seq: *const u8, off: TSeqPos) -> (usize, TSeqPos) {
        let soff = (seq as usize - self.seq_store_.as_ptr() as usize) as TSeqPos;
        let mut iter = self.lid_map_.len() - 1;
        while self.lid_map_[iter].seq_start_ > soff {
            iter -= 1;
        }
        (iter, off.wrapping_add((soff - self.lid_map_[iter].seq_start_).wrapping_mul(CR)))
    }

    /// Check if the offset is a multiple of the stride. `seq`: points to the start of the sequence, `off`: offset in it
    #[inline]
    fn check_offset(&self, seq: *const u8, off: TSeqPos) -> bool {
        let (_, off) = self.x_find_lid(seq, off);
        (off as c_ulong).is_multiple_of(self.stride_)
    }

    /// Encode an offset.
    #[inline]
    fn make_offset(&self, seq: *const u8, off: TSeqPos) -> TWord {
        let (lid, mut off) = self.x_find_lid(seq, off);
        off = (off as c_ulong / self.stride_) as TSeqPos;
        off = (off as c_ulong + self.min_offset_) as TSeqPos;
        ((lid << self.offset_bits_) + off as usize) as TWord
    }

    /// The same, for the chunk number `seqnum`
    fn make_offset_chunk(&self, seqnum: TSeqNum, off: TSeqPos) -> TWord {
        let seq = self.seq_store_.as_ptr().wrapping_add(self.chunks_[seqnum as usize].seq_start_ as usize);
        self.make_offset(seq, off)
    }

    /// Save the subject map and the sequence data.
    fn save(&self, os: &mut impl Write) {
        const SIZE: usize = size_of::<TWord>();
        write_word(os, (SIZE * self.lengths_.len()) as TWord);
        write_word(os, self.offset_bits_ as TWord);
        for &it in &self.lengths_ {
            write_word(os, it);
        }
        write_word(os, (4 * SIZE * self.lid_map_.len()) as TWord);
        for it in &self.lid_map_ {
            write_word(os, it.start_);
            write_word(os, it.end_);
            write_word(os, it.seq_start_);
            write_word(os, it.seq_end_);
        }
        self.tbase_save(os);
    }
}

/// Size of the data in one unit of an offset list, in words
const DATA_UNIT_SIZE: u32 = (1 + 10 * size_of::<*mut SDataUnit>() / size_of::<TWord>()) as u32;

/// `COffsetList::SDataUnit`: element of the linked list that has the data of an offset list
#[repr(C)]
struct SDataUnit {
    /// Data storage.
    data: [TWord; DATA_UNIT_SIZE as usize],
    /// Next data unit.
    next: *mut SDataUnit,
}

/// Number of units allocated at once
const BLOCK_SIZE: u32 = 1024 * 1024;

/// `COffsetList::CDataPool`: allocates the data units.
struct CDataPool {
    /// Start of the list of free units.
    free_: *mut SDataUnit,
    /// First unit in the last block that was never used.
    first_unused_: u32,
    /// Collection of allocated blocks.
    pool_: Vec<*mut SDataUnit>,
}

impl CDataPool {
    fn new() -> Self {
        let mut r = CDataPool { free_: null_mut(), first_unused_: 0, pool_: vec![] };
        r.new_block();
        r
    }

    fn x_layout() -> std::alloc::Layout {
        std::alloc::Layout::array::<SDataUnit>(BLOCK_SIZE as usize).unwrap()
    }

    /// Get a unit.
    fn alloc(&mut self) -> *mut SDataUnit {
        if !self.free_.is_null() {
            let result = self.free_;
            self.free_ = unsafe { (*self.free_).next };
            return result;
        }
        if self.first_unused_ >= BLOCK_SIZE {
            self.new_block();
        }
        let result = unsafe { self.pool_[self.pool_.len() - 1].add(self.first_unused_ as usize) };
        self.first_unused_ += 1;
        result
    }

    /// Give back a list of units.
    unsafe fn free(&mut self, mut d: *mut SDataUnit) {
        if d.is_null() {
            return;
        }
        let t = self.free_;
        self.free_ = d;
        while !(*d).next.is_null() {
            d = (*d).next;
        }
        (*d).next = t;
    }

    fn new_block(&mut self) {
        let block = unsafe { std::alloc::alloc_zeroed(Self::x_layout()) } as *mut SDataUnit;
        if block.is_null() {
            std::alloc::handle_alloc_error(Self::x_layout());
        }
        self.pool_.push(block);
        self.first_unused_ = 0;
    }
}

impl Drop for CDataPool {
    fn drop(&mut self) {
        for &block in &self.pool_ {
            unsafe { std::alloc::dealloc(block.cast(), Self::x_layout()) };
        }
    }
}

/// `COffsetList::CData::CDataIterator`
#[derive(Clone, Copy)]
struct CDataIterator {
    /// Current unit.
    cunit_: *mut SDataUnit,
    /// Index in it, from 1. 0 after going back from its first element.
    cindex_: u32,
    /// Number of elements left.
    size_: u32,
    /// The last element of the unit before.
    prev_: *mut TWord,
}

impl CDataIterator {
    fn new(cunit: *mut SDataUnit, cindex: u32, size: u32) -> Self {
        debug_assert!(cindex != 0);
        CDataIterator { cunit_: cunit, cindex_: cindex, size_: size, prev_: null_mut() }
    }

    /// `operator++()`
    #[inline]
    unsafe fn next(&mut self) {
        if self.size_ != 0 {
            if self.cindex_ >= DATA_UNIT_SIZE {
                self.prev_ = &raw mut (*self.cunit_).data[self.cindex_ as usize - 1];
                self.cunit_ = (*self.cunit_).next;
                self.cindex_ = 1;
            } else {
                self.cindex_ += 1;
            }
            self.size_ -= 1;
            if self.size_ == 0 {
                self.cunit_ = null_mut();
                self.cindex_ = 1;
                self.prev_ = null_mut();
            }
        }
    }

    /// `operator--()`
    fn prev(&mut self) {
        if self.size_ != 0 {
            debug_assert!(self.cindex_ != 0);
            self.cindex_ -= 1;
            self.size_ += 1;
        }
    }

    /// `operator*()`
    #[inline]
    unsafe fn get(&self) -> TWord {
        debug_assert!(self.size_ != 0);
        debug_assert!(self.cindex_ != 0 || !self.prev_.is_null());
        debug_assert!(self.cindex_ == 0 || !self.cunit_.is_null());
        if self.cindex_ != 0 { (&(*self.cunit_).data)[self.cindex_ as usize - 1] } else { *self.prev_ }
    }

    /// `operator==`
    #[inline]
    fn eq(&self, lhs: &CDataIterator) -> bool {
        if self.cunit_ == lhs.cunit_ { self.cunit_.is_null() || self.cindex_ == lhs.cindex_ } else { false }
    }
}

/// `COffsetList::CData`: a list of words in units from a pool
struct CData {
    pool_: *mut CDataPool,
    /// First unit.
    start_: *mut SDataUnit,
    /// Current unit.
    curr_: *mut SDataUnit,
    /// First unused index in the current unit.
    last_: u32,
    /// Number of elements.
    size_: u32,
}

impl CData {
    fn new(pool: *mut CDataPool) -> Self {
        CData { pool_: pool, start_: null_mut(), curr_: null_mut(), last_: 0, size_: 0 }
    }

    fn begin(&self) -> CDataIterator {
        CDataIterator::new(self.start_, 1, self.size_)
    }

    fn end(&self) -> CDataIterator {
        CDataIterator::new(null_mut(), 1, 0)
    }

    fn size(&self) -> u32 {
        self.size_
    }

    fn empty(&self) -> bool {
        self.size() == 0
    }

    #[inline]
    unsafe fn push_back(&mut self, d: TWord) {
        if self.start_.is_null() {
            self.curr_ = (*self.pool_).alloc();
            self.start_ = self.curr_;
            (*self.start_).next = null_mut();
        }

        (&mut (*self.curr_).data)[self.last_ as usize] = d;
        self.last_ += 1;

        if self.last_ >= DATA_UNIT_SIZE {
            let t = (*self.pool_).alloc();
            (*t).next = null_mut();
            (*self.curr_).next = t;
            self.curr_ = t;
            self.last_ = 0;
        }

        self.size_ += 1;
    }

    /// The position for the next `push_back` is one too low afterwards, as in the original. No index is added to after this.
    unsafe fn resize(&mut self, newsize: u32) {
        if newsize == 0 {
            (*self.pool_).free(self.start_);
            self.start_ = null_mut();
            self.curr_ = null_mut();
            self.size_ = 0;
            self.last_ = 0;
            return;
        }

        while newsize > self.size() {
            self.push_back(0);
        }
        let mut t = 0;
        let mut tp = null_mut::<SDataUnit>();
        let mut tn = self.start_;

        while t < newsize {
            t += DATA_UNIT_SIZE;
            tp = tn;
            tn = (*tp).next;
        }

        (*self.pool_).free(tn);
        // The original leaves the pointer to the units it has given back; so the free list and this one share them.
        self.curr_ = tp;
        self.last_ = DATA_UNIT_SIZE - (t - newsize) - 1;
        self.size_ = newsize;
    }
}

/// Class representing an offset list corresponding to a given Nmer.
struct COffsetList {
    /// Offset list data storage.
    data_: CData,
    /// Minimum offset used by the index.
    min_offset_: c_ulong,
    /// Max multiple of the stride that lists are sorted by.
    mult_: c_ulong,
}

impl COffsetList {
    /// The original's constructor, `SetIndexParams` and `SetDataPool`
    fn new(options: &SOptions, pool: *mut CDataPool) -> Self {
        COffsetList {
            data_: CData::new(pool),
            min_offset_: get_min_offset(options.stride),
            mult_: (options.ws_hint.wrapping_sub(options.hkey_width).wrapping_add(1)) / options.stride,
        }
    }

    /// Get the list size.
    fn size(&self) -> TWord {
        self.data_.size()
    }

    /// Save the offset list.
    unsafe fn save(&self, os: &mut impl Write) {
        let (min_offset, mult) = (self.min_offset_, self.mult_);
        let end = self.data_.end();
        let mut cit = self.data_.begin();
        while !cit.eq(&end) {
            let v = cit.get();
            if (v as c_ulong) < min_offset {
                write_word(os, v);
                cit.next();
                write_word(os, cit.get());
            } else if (v as c_ulong).is_multiple_of(mult) {
                write_word(os, v);
            }
            cit.next();
        }

        let mut m = mult;
        loop {
            m = m.wrapping_sub(1);
            if m == 0 {
                break;
            }
            let mut cit = self.data_.begin();
            while !cit.eq(&end) {
                let v = cit.get() as c_ulong;
                if v < min_offset {
                    cit.next();
                } else {
                    let mut skip = false;
                    let mut n = mult;
                    while n > m {
                        if v.is_multiple_of(n) {
                            skip = true;
                            break;
                        }
                        n -= 1;
                    }
                    if !skip && v.is_multiple_of(m) {
                        write_word(os, v as TWord);
                    }
                }
                cit.next();
            }
        }

        if !self.data_.empty() {
            write_word(os, 0);
        }
    }

    /// Append an item to the list. `total`: is increased with it
    #[inline]
    unsafe fn add_data(&mut self, item: TWord, total: &mut TWord) {
        self.data_.push_back(item);
        *total = total.wrapping_add(1);
    }

    /// Remove all offsets from `offset` on.
    unsafe fn truncate_list(&mut self, offset: TWord, total: &mut TWord) {
        let mut flag = false;
        let mut it = self.data_.begin();
        let mut i = 0u32;
        while i < self.data_.size() {
            let v = it.get();
            if (v as c_ulong) < self.min_offset_ {
                flag = true;
                i += 1;
                it.next();
                continue;
            }

            if v >= offset {
                if flag {
                    i -= 1;
                    it.prev();
                }

                let diff = self.data_.size() - i;
                self.data_.resize(i);
                *total = total.wrapping_sub(diff);
                return;
            }
            flag = false;
            i += 1;
            it.next();
        }
    }
}

/// Class responsible for creation and management of Nmer offset lists. The subject map that it works for is an argument here.
struct COffsetData_Factory<'a> {
    /// Hash table: Nmer -> offset list
    hash_table_: Vec<COffsetList>,
    /// Current total number of offsets.
    total_: TWord,
    /// Hash key width in bases.
    hkey_width_: c_ulong,
    /// Last processed chunk.
    last_seq_: TSeqNum,
    /// Index options.
    options_: &'a SOptions,
    /// Number of bits to represent special offset prefix.
    code_bits_: c_ulong,
}

impl<'a> COffsetData_Factory<'a> {
    /// `pool` must live as long as this object.
    fn new(options: &'a SOptions, pool: *mut CDataPool) -> Self {
        let size = 1usize << (2 * options.hkey_width);
        COffsetData_Factory {
            hash_table_: (0..size).map(|_| COffsetList::new(options, pool)).collect(),
            total_: 0,
            hkey_width_: options.hkey_width,
            last_seq_: 0,
            options_: options,
            code_bits_: get_code_bits(options.stride),
        }
    }

    /// Get the total size of the structure in units of `TWord`.
    fn total(&self) -> TWord {
        self.total_
    }

    /// Save the offset lists.
    unsafe fn save(&mut self, os: &mut impl Write) {
        self.total_ = self.total_.wrapping_add(1);

        for cit in &self.hash_table_ {
            if cit.size() > 0 {
                self.total_ = self.total_.wrapping_add(1);
            }
        }

        let mut stats = (!self.options_.stat_file_name.is_empty()).then(|| s_ofstream(&self.options_.stat_file_name));

        write_word(os, self.total());
        let mut tot: TWord = 0;

        for (nmer, cit) in self.hash_table_.iter().enumerate() {
            if cit.size() != 0 {
                tot = tot.wrapping_add(1);
            }

            if cit.size() != 0 {
                write_word(os, tot);
            } else {
                write_word(os, 0);
            }

            tot = tot.wrapping_add(cit.size());

            if let Some(stats) = &mut stats
                && cit.size() > 0
            {
                let _ = writeln!(stats, "{nmer:>10x} {}", cit.size());
            }
        }

        write_word(os, self.total());
        write_word(os, 0);

        for cit in &self.hash_table_ {
            cit.save(os);
        }

        let _ = os.flush();
    }

    /// Append the offset to the list of `nmer`. Close to the ends of a segment a prefix with the distances to them comes first.
    /// `start`, `stop`: the segment; `curr`: position of the last letter of the nmer
    #[inline]
    unsafe fn encode_and_add_offset(&mut self, nmer: TWord, start: TSeqPos, stop: TSeqPos, curr: TSeqPos, offset: TWord) {
        let mut start_diff = (curr + 2).wrapping_sub(self.hkey_width_ as TSeqPos).wrapping_sub(start);
        let mut end_diff = stop - curr;
        let stride = self.options_.stride;

        if start_diff as c_ulong <= stride || end_diff as c_ulong <= stride {
            if start_diff as c_ulong > stride {
                start_diff = 0;
            }

            if end_diff as c_ulong > stride {
                end_diff = 0;
            }

            let code = (start_diff << self.code_bits_) + end_diff;
            self.hash_table_[nmer as usize].add_data(code, &mut self.total_);
        }

        self.hash_table_[nmer as usize].add_data(offset, &mut self.total_);
    }

    /// Update the offset lists with the offsets of one valid segment.
    unsafe fn add_seq_seg(&mut self, subject_map: &CSubjectMap_Factory, seq: *const u8, start: TSeqPos, stop: TSeqPos) {
        let nmer_mask: TWord = (1u32.wrapping_shl(2 * self.hkey_width_ as u32)).wrapping_sub(1);
        const letter_mask: u8 = 0x3;
        let mut nmer: TWord = 0;
        let mut count: c_ulong = 0;

        for curr in start..stop {
            let unit = *seq.add((curr / CR) as usize);
            let letter = (unit >> (6 - 2 * (curr % CR))) & letter_mask;
            nmer = ((nmer << 2) & nmer_mask) + letter as TWord;

            if count >= self.hkey_width_ - 1 && subject_map.check_offset(seq, curr) {
                let offset = subject_map.make_offset(seq, curr);
                self.encode_and_add_offset(nmer, start, stop, curr, offset);
            }
            count += 1;
        }
    }

    /// Update the offset lists with the offsets of one chunk.
    unsafe fn add_seq_info(&mut self, subject_map: &CSubjectMap_Factory, sinfo: &SSeqInfo) {
        for it in &sinfo.segs_ {
            self.add_seq_seg(subject_map, subject_map.seq_store_start().wrapping_add(sinfo.seq_start_ as usize), it.start_, it.stop_);
        }
    }

    /// Truncate the offset lists according to the information from the subject map.
    unsafe fn truncate(&mut self, subject_map: &CSubjectMap_Factory) {
        self.last_seq_ = subject_map.last_good_sequence();
        let offset = subject_map.make_offset_chunk(self.last_seq_, 0);
        for it in &mut self.hash_table_ {
            it.truncate_list(offset, &mut self.total_);
        }
    }

    /// Bring the offset lists up to date with the subject map.
    unsafe fn update(&mut self, subject_map: &CSubjectMap_Factory) {
        if subject_map.last_good_sequence() < self.last_seq_ {
            self.truncate(subject_map);
        }

        while let Some(sinfo) = subject_map.get_seq_info(self.last_seq_ + 1) {
            self.add_seq_info(subject_map, sinfo);
            self.last_seq_ += 1;
        }
    }
}

/// Class to create an index.
pub struct CDbIndex_Factory;

const MEGABYTE: u64 = 1024 * 1024;

impl CDbIndex_Factory {
    /// Save the index header.
    fn save_header(os: &mut impl Write, options: &SOptions, start: TSeqNum, start_chunk: TSeqNum, stop: TSeqNum, stop_chunk: TSeqNum) {
        let version = if options.legacy { VERSION } else { VERSION + 1 };
        let _ = os.write_all(&[version, 0, 0, 0, 0, 0, 0, 0]);
        let _ = os.write_all(&(WIDTH_32 as u64).to_ne_bytes());
        write_word(os, options.hkey_width as TWord);
        if options.legacy {
            write_word(os, OFFSET_COMBINED as TWord);
            write_word(os, UNCOMPRESSED as TWord);
        } else {
            write_word(os, options.stride as TWord);
            write_word(os, options.ws_hint as TWord);
        }
        write_word(os, start);
        write_word(os, start_chunk);
        write_word(os, stop);
        write_word(os, stop_chunk);
        let _ = os.flush();
    }

    /// Create an index: `Create`, `do_create` and `do_create_1_2`. See `CDbIndex::make_index_fasta` for the arguments.
    #[allow(clippy::too_many_arguments)]
    pub fn create(
        input: &mut dyn CSequenceIStream,
        oname: &string,
        start: TSeqNum,
        mut start_chunk: TSeqNum,
        stop: &mut TSeqNum,
        stop_chunk: &mut TSeqNum,
        options: &SOptions,
    ) -> Result<(), CException> {
        let mut pool = CDataPool::new();
        let mut subject_map = CSubjectMap_Factory::new(options);
        let mut offset_data = COffsetData_Factory::new(options, &raw mut pool);
        let mut i = start;

        if i >= *stop {
            *stop = start;
            return Ok(());
        }

        let mut idmap: Vec<string> = vec![];

        while i < *stop {
            let sd = input.next()?;
            let idstr = subject_map.new_sequence_init(&sd, start_chunk)?;
            idmap.push(idstr);

            if !sd.is_set() {
                if i == start {
                    *stop = start;
                    return Ok(());
                }

                *stop = i;
                *stop_chunk = 0;
                break;
            }

            let mut overflow = false;

            while subject_map.add_sequence_chunk(&mut overflow)? {
                if !overflow {
                    unsafe { offset_data.update(&subject_map) };
                } else {
                    eprintln!("WARNING: logical sequence id overflow. Starting new volume.");
                }

                let total = subject_map.total() as u64 + size_of::<TWord>() as u64 * offset_data.total() as u64;

                if total > MEGABYTE * options.max_index_size || overflow {
                    input.putback();
                    subject_map.roll_back();
                    unsafe { offset_data.update(&subject_map) };
                    subject_map.commit();
                    *stop = start + subject_map.get_last_sequence() - 1;
                    *stop_chunk = subject_map.get_last_sequence_chunk();
                    break;
                }
            }

            subject_map.commit();
            start_chunk = 0;
            i += 1;
        }

        let mut os = s_ofstream(oname);
        Self::save_header(&mut os, options, start, start_chunk, *stop, *stop_chunk);
        unsafe { offset_data.save(&mut os) };
        subject_map.save(&mut os);

        if options.idmap {
            let mut maps = s_ofstream(&STR!(oname, ".map"));
            for i in &idmap {
                let _ = maps.write_all(i);
                let _ = maps.write_all(b"\n");
            }
            let _ = maps.flush();
        }
        Ok(())
    }
}
