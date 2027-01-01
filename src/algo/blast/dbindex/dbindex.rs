//! algo/blast/dbindex/dbindex: the index, its super header, and the map of its sequences.
//!
//! `CDbIndex` holds the data of the original's base class; its virtual methods are in the trait `IDbIndex`, which
//! `CDbIndex_Impl` (dbindex_sp) implements. The structures point into the mapped index file, so there are raw pointers.
//! An index that is damaged behind its header is read as it is, like in the original.
//!
//! Different from the original: if a file can't be mapped, `load` fails, where the original goes on with an index that has
//! no data and crashes.
use super::dbindex_factory::CDbIndex_Factory;
use super::dbindex_sp::*;
use super::sequence_istream::{CSequenceIStream, TStreamPos};
use super::sequence_istream_fasta::CSequenceIStreamFasta;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_extend::{BlastInitHitList, blast_init_hit_list_free};
use crate::algo::blast::core::blast_gapalign::MAX_DBSEQ_LEN;
use crate::algo::blast::core::blast_hits::DBSEQ_CHUNK_OVERLAP;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CFile;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::{NCBI_THROW, STR};
use core::ffi::c_ulong;
use core::ptr::null_mut;
use std::ffi::OsStr;
use std::io::{Read, Write};
use std::os::unix::ffi::OsStrExt;

// Compression values.
/// No compression.
pub const UNCOMPRESSED: c_ulong = 0;

// Combination of chunk number and in-chunk offset into 32-bit value.
/// Logical offset combines the two.
pub const OFFSET_COMBINED: c_ulong = 1;

// Index bit width.
pub const WIDTH_32: c_ulong = 0;

// Values of type template parameter of COffsetData: number of hits
pub const ONE_HIT: c_ulong = 0;
pub const TWO_HIT: c_ulong = 1;

// Levels of reporting
pub const REPORT_QUIET: c_ulong = 0;
pub const REPORT_NORMAL: c_ulong = 1;
pub const REPORT_VERBOSE: c_ulong = 2;

/// Exceptions of reading or writing an index super header. The texts of the codes: see the uses.
pub struct CIndexSuperHeader_Exception;
impl CIndexSuperHeader_Exception {
    /// file access failure
    pub const eFile: i32 = 0;
    /// read failure
    pub const eRead: i32 = 1;
    /// write failure
    pub const eWrite: i32 = 2;
    /// wrong endianness
    pub const eEndian: i32 = 3;
    /// unknown index format version
    pub const eVersion: i32 = 4;
    /// wrong file size
    pub const eSize: i32 = 5;
}

/// `std::ifstream` as far as it is used here
struct CIfstream {
    file: Option<std::io::BufReader<std::fs::File>>,
    eof: bool,
    bad: bool,
}

impl CIfstream {
    fn new(fname: &string) -> Self {
        CIfstream { file: std::fs::File::open(OsStr::from_bytes(fname)).ok().map(std::io::BufReader::new), eof: false, bad: false }
    }

    /// `ReadInt`. The original's value is undefined if there is none; here it is 0.
    fn read_int(&mut self) -> u32 {
        let mut buf = [0; 4];
        if let Some(file) = &mut self.file
            && !self.eof
            && !self.bad
        {
            match file.read_exact(&mut buf) {
                Ok(()) => return u32::from_ne_bytes(buf),
                Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => self.eof = true,
                Err(_) => self.bad = true,
            }
        }
        0
    }

    /// `M_CHECK_STREAM(is, fname, msg)`
    fn check(&self, fname: &string, msg: &str) -> Result<(), CException> {
        if self.eof || self.bad {
            NCBI_THROW!(CIndexSuperHeader_Exception, eRead = "read failure", STR!("[", fname, "] ", msg));
        }
        Ok(())
    }
}

/// `std::ofstream`. One that can't be opened loses its data without a message, as the original doesn't check that.
pub fn s_ofstream(fname: &string) -> std::io::BufWriter<Box<dyn Write>> {
    std::io::BufWriter::new(match std::fs::File::create(OsStr::from_bytes(fname)) {
        Ok(f) => Box::new(f),
        Err(_) => Box::new(std::io::sink()),
    })
}

/// `CIndexSuperHeader_Base::EEndianness`
pub const eLittleEndian: u32 = 0;
pub const eBigEndian: u32 = 1;

/// Base class for index super header: the data
pub struct CIndexSuperHeader_Base {
    /// size of the super header file
    pub actual_size_: usize,
    endianness_: u32,
    version_: u32,
}

impl CIndexSuperHeader_Base {
    pub const INDEX_FORMAT_VERSION_0: u32 = 0;
    pub const INDEX_FORMAT_VERSION_1: u32 = 1;

    /// Total size of the common part
    const COMMON_SIZE: usize = 2 * size_of::<u32>();

    /// Get the endianness of the running system.
    pub fn get_system_endianness() -> u32 {
        if cfg!(target_endian = "big") { eBigEndian } else { eLittleEndian }
    }

    /// Generate the name of an index volume.
    pub fn generate_index_volume_name(idxname: &string, volume: usize) -> string {
        STR!(idxname, format!(".{volume:02}.idx"))
    }

    pub fn from_file(size: usize, endianness: u32, version: u32) -> Self {
        CIndexSuperHeader_Base { actual_size_: size, endianness_: endianness, version_: version }
    }

    pub fn new(version: u32) -> Self {
        CIndexSuperHeader_Base { actual_size_: 0, endianness_: Self::get_system_endianness(), version_: version }
    }

    pub fn get_endianness(&self) -> u32 {
        self.endianness_
    }

    pub fn get_version(&self) -> u32 {
        self.version_
    }

    /// Save the common part.
    fn save(&self, os: &mut impl Write) {
        write_word(os, self.endianness_);
        write_word(os, self.version_);
    }
}

/// The virtual methods of `CIndexSuperHeader_Base`
pub trait IIndexSuperHeader {
    fn base(&self) -> &CIndexSuperHeader_Base;
    /// Get the number of sequences in the index.
    fn get_num_seq(&self) -> u32;
    /// Get the number of index volumes.
    fn get_num_vol(&self) -> u32;
    /// Save the super header to a file. The original has exceptions for failures here, which can't happen: it looks at
    /// the state of the stream before its buffer is written.
    fn save(&self, fname: &string);
}

/// Index super header of version `INDEX_FORMAT_VERSION`; version 1 only
pub struct CIndexSuperHeader<const INDEX_FORMAT_VERSION: u32> {
    base: CIndexSuperHeader_Base,
    /// total number of sequences in the index
    num_seq_: u32,
    /// total number of volumes in the index
    num_vol_: u32,
}

impl CIndexSuperHeader<{ CIndexSuperHeader_Base::INDEX_FORMAT_VERSION_1 }> {
    /// Expected size of the file
    const EXPECTED_SIZE: usize = CIndexSuperHeader_Base::COMMON_SIZE + 2 * size_of::<u32>();

    fn from_stream(size: usize, endianness: u32, version: u32, fname: &string, is: &mut CIfstream) -> Result<Self, CException> {
        if size != Self::EXPECTED_SIZE {
            NCBI_THROW!(CIndexSuperHeader_Exception, eSize = "wrong header size", format!(": expected {}; got {size}", Self::EXPECTED_SIZE));
        }

        is.check(fname, "at num_seq")?;
        let num_seq_ = is.read_int();
        is.check(fname, "at num_vol")?;
        let num_vol_ = is.read_int();

        if is.bad {
            NCBI_THROW!(CIndexSuperHeader_Exception, eRead = "read failure", STR!("[", fname, "] at end"));
        }
        Ok(CIndexSuperHeader { base: CIndexSuperHeader_Base::from_file(size, endianness, version), num_seq_, num_vol_ })
    }

    pub fn new(n_seq: u32, n_vol: u32) -> Self {
        CIndexSuperHeader { base: CIndexSuperHeader_Base::new(CIndexSuperHeader_Base::INDEX_FORMAT_VERSION_1), num_seq_: n_seq, num_vol_: n_vol }
    }
}

impl IIndexSuperHeader for CIndexSuperHeader<{ CIndexSuperHeader_Base::INDEX_FORMAT_VERSION_1 }> {
    fn base(&self) -> &CIndexSuperHeader_Base {
        &self.base
    }

    fn get_num_seq(&self) -> u32 {
        self.num_seq_
    }

    fn get_num_vol(&self) -> u32 {
        self.num_vol_
    }

    fn save(&self, fname: &string) {
        let mut os = s_ofstream(fname);
        self.base.save(&mut os);
        write_word(&mut os, self.num_seq_);
        write_word(&mut os, self.num_vol_);
        let _ = os.flush();
    }
}

/// Read the super header information from the file.
pub fn get_index_super_header(fname: &string) -> Result<Box<dyn IIndexSuperHeader>, CException> {
    let fl = CFile::new(fname);

    if !fl.exists() {
        NCBI_THROW!(CIndexSuperHeader_Exception, eFile = "access failure", STR!("file ", fname, " does not exist"));
    }

    if !s_check_access(fname) {
        NCBI_THROW!(CIndexSuperHeader_Exception, eFile = "access failure", STR!("read access denied for ", fname));
    }

    let file_size = fl.get_length() as usize;
    let mut is = CIfstream::new(fname);
    is.check(fname, "at endianness")?;
    let mut endianness = is.read_int();
    is.check(fname, "at version")?;
    endianness = if endianness == 0 { eLittleEndian } else { eBigEndian };

    if endianness != CIndexSuperHeader_Base::get_system_endianness() {
        NCBI_THROW!(CIndexSuperHeader_Exception, eEndian = "endianness mismatch", "");
    }

    let version = is.read_int();

    match version {
        CIndexSuperHeader_Base::INDEX_FORMAT_VERSION_1 => {
            Ok(Box::new(CIndexSuperHeader::<{ CIndexSuperHeader_Base::INDEX_FORMAT_VERSION_1 }>::from_stream(file_size, endianness, version, fname, &mut is)?))
        }
        _ => NCBI_THROW!(CIndexSuperHeader_Exception, eVersion = "unknown index format version", format!(": {version}")),
    }
}

/// `CFile(fname).CheckAccess(CFile::fRead)`
fn s_check_access(fname: &string) -> bool {
    std::ffi::CString::new(&fname[..]).is_ok_and(|f| unsafe { libc::access(f.as_ptr(), libc::R_OK) } == 0)
}

/// Get the number of OIDs in the given index volume.
pub fn get_idx_vol_num_oids(fname: &string) -> Result<usize, CException> {
    let mut is = CIfstream::new(fname);

    for _ in 0..7 {
        is.read_int();
    }

    is.check(fname, "at start oid")?;
    let mut start = is.read_int();
    is.read_int();
    is.check(fname, "at end oid")?;
    let mut end = is.read_int();

    if is.bad {
        start = 0;
        end = 0;
    }

    Ok(end.wrapping_sub(start) as usize)
}

/// Structure containing the parameters of an index: the header of its file
#[derive(Clone, Default)]
pub struct SIndexHeader {
    /// Whether the index is in legacy format.
    pub legacy_: bool,
    /// Size in bases of the hash key.
    pub hkey_width_: c_ulong,
    /// Stride used when creating the index.
    pub stride_: c_ulong,
    /// Minimum word size used when creating the index.
    pub ws_hint_: c_ulong,
    /// Size in bases of a sequence chunk.
    pub max_chunk_size_: c_ulong,
    /// Overlap of neighbouring chunks.
    pub chunk_overlap_: c_ulong,
    /// OID of the first sequence in the index.
    pub start_: TStreamPos,
    /// Number of the first chunk of the first sequence in the index.
    pub start_chunk_: TStreamPos,
    /// OID of the last sequence in the index.
    pub stop_: TStreamPos,
    /// Number of the last chunk of the last sequence in the index.
    pub stop_chunk_: TStreamPos,
}

/// A vector or pointer based sequence wrapper. Serves as either a wrapper around `std::vector` or holds a constant size
/// sequence pointed to by an external pointer.
pub struct CVectorWrap<T> {
    /// Pointer to the first element of the sequence.
    base_: *mut T,
    /// `std::vector` object wrapped by this object.
    data_: Vec<T>,
    /// Flag indicating whether it is a wrapper or a holder of external sequence.
    vec_: bool,
    /// Size of the external sequence.
    size_: usize,
}

impl<T: Copy> CVectorWrap<T> {
    /// Object constructor: initializes the object as a wrapper of `sz` elements `v`.
    pub fn new(sz: usize, v: T) -> Self {
        let mut data_ = vec![v; sz];
        CVectorWrap { base_: if data_.is_empty() { null_mut() } else { data_.as_mut_ptr() }, data_, vec_: true, size_: 0 }
    }

    /// Make the object hold an external sequence.
    pub fn set_ptr(&mut self, base: *mut T, sz: usize) {
        self.base_ = base;
        self.vec_ = false;
        self.size_ = sz;
    }

    /// `operator[]`: not checked
    #[inline(always)]
    pub fn at(&self, n: usize) -> T {
        unsafe { *self.base_.add(n) }
    }

    /// Change the size of the sequence. Only works when the object is a wrapper.
    pub fn resize(&mut self, n: usize, v: T) {
        if self.vec_ {
            self.data_.resize(n, v);
            self.base_ = self.data_.as_mut_ptr();
        }
    }

    #[inline(always)]
    pub fn size(&self) -> usize {
        if self.vec_ { self.data_.len() } else { self.size_ }
    }

    /// `begin()`
    #[inline(always)]
    pub fn begin(&self) -> *const T {
        self.base_
    }
}

impl<T: Copy + Default> Default for CVectorWrap<T> {
    fn default() -> Self {
        Self::new(0, T::default())
    }
}

/// Index related exceptions. The texts of the codes: "bad index creation option", "bad sequence data", "wrong versin",
/// "corrupt index data", "I/O error".
pub struct CDbIndex_Exception;
impl CDbIndex_Exception {
    /// Bad index creation/search option.
    pub const eBadOption: i32 = 0;
    /// Bad input sequence data.
    pub const eBadSequence: i32 = 1;
    /// Wrong index version.
    pub const eBadVersion: i32 = 2;
    /// Bad index data.
    pub const eBadData: i32 = 3;
    /// Input/output error.
    pub const eIO: i32 = 4;
}

/// Letters per byte in the sequence store.
pub const CR: c_ulong = 4;
/// Stride length used in the old style index.
pub const STRIDE: c_ulong = 5;
/// Minimum offset used by the index.
pub const MIN_OFFSET: c_ulong = 64;
/// Number of bits to encode special offset prefixes.
pub const CODE_BITS: c_ulong = 3;
/// Index version that this library handles.
pub const VERSION: u8 = 5;

/// `CDbIndex::SOptions`: index creation options
#[derive(Clone)]
pub struct SOptions {
    /// Indicator of the index map creation.
    pub idmap: bool,
    /// Indicator of the legacy index format.
    pub legacy: bool,
    /// Stride to use for stored database locations.
    pub stride: c_ulong,
    /// Most likely word size to use for searches.
    pub ws_hint: c_ulong,
    /// Width of the hash key in bits.
    pub hkey_width: c_ulong,
    /// Long sequences are split into chunks of this size.
    pub chunk_size: c_ulong,
    /// Amount by which individual chunks overlap.
    pub chunk_overlap: c_ulong,
    /// Level of reporting of the index creation progress.
    pub report_level: c_ulong,
    /// Maximum index size in megabytes.
    pub max_index_size: c_ulong,
    /// File to write index statistics into.
    pub stat_file_name: string,
}

/// Type used to enumerate sequences in the index.
pub type TSeqNum = TStreamPos;
/// Type representing main index data element.
pub type TWord = u32;

/// `CDbIndex::CSearchResults`: a collection of seeds, one list for each chunk of a sequence
pub struct CSearchResults {
    /// Word size used for the search.
    word_size_: c_ulong,
    /// Logical sequence number of the first sequence.
    start_: TSeqNum,
    /// The combined result set.
    results_: Vec<*mut BlastInitHitList>,
    /// (subject,chunk)->(logical sequence) map.
    map_: Vec<u64>,
}

// The lists of one sequence are only used by the thread that searches this sequence.
unsafe impl Send for CSearchResults {}
unsafe impl Sync for CSearchResults {}

impl CSearchResults {
    /// `map` and `map_size`: the subject map
    pub unsafe fn new(word_size: c_ulong, start: TSeqNum, size: TSeqNum, map: *const TWord, map_size: usize) -> Self {
        let map_ = (0..map_size).map(|i| *map.add(i) as u64).collect();
        CSearchResults { word_size_: word_size, start_: start, results_: vec![null_mut(); size as usize], map_ }
    }

    /// Get the result set for a given logical subject; null if there is none.
    pub fn get_results(&self, seq: TSeqNum) -> *mut BlastInitHitList {
        if seq == 0 {
            return null_mut();
        }
        self.results_.get(seq.wrapping_sub(self.start_).wrapping_sub(1) as usize).copied().unwrap_or(null_mut())
    }

    /// Get the search word size.
    pub fn get_word_size(&self) -> c_ulong {
        self.word_size_
    }

    /// Map a subject sequence and a chunk number to internal logical id.
    fn map_subject(&self, subj: TSeqNum, chunk: TSeqNum) -> TSeqNum {
        self.map_.get(subj as usize).map_or(0, |&m| (m as TSeqNum).wrapping_add(chunk))
    }

    /// Get the result set for a given subject and chunk.
    pub fn get_results_chunk(&self, subj: TSeqNum, chunk: TSeqNum) -> *mut BlastInitHitList {
        self.get_results(self.map_subject(subj, chunk))
    }

    /// Check if any results are available for a given subject sequence.
    pub fn check_results(&self, subj: TSeqNum) -> bool {
        if subj as usize >= self.map_.len() {
            return false;
        }

        let start = self.map_subject(subj, 0);
        let mut end = self.map_subject(subj + 1, 0);
        if end == 0 {
            end = self.start_ + self.results_.len() as TSeqNum + 1;
        }

        (start..end).any(|chunk| !self.get_results(chunk).is_null())
    }

    /// Set the result set for a given logical subject.
    pub fn set_results(&mut self, seq: TSeqNum, res: *mut BlastInitHitList) {
        if seq > 0
            && let Some(r) = self.results_.get_mut(seq.wrapping_sub(self.start_).wrapping_sub(1) as usize)
        {
            *r = res;
        }
    }

    /// Get the number of logical sequences in the results set.
    pub fn num_seq(&self) -> TSeqNum {
        self.results_.len() as TSeqNum
    }
}

impl Drop for CSearchResults {
    fn drop(&mut self) {
        for &it in &self.results_ {
            if !it.is_null() {
                unsafe { blast_init_hit_list_free(it) };
            }
        }
    }
}

/// `CDbIndex::SSearchOptions`: search options
#[derive(Clone, Copy, Default)]
pub struct SSearchOptions {
    /// Target seed length.
    pub word_size: c_ulong,
    /// Window for two-hit based search.
    pub two_hits: c_ulong,
}

/// `CDbIndex::SOffsetValue`: decoded representation of an offset list item
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SOffsetValue {
    /// Special offset prefix; 0 if none.
    pub special: TWord,
    /// Offset encoding the subject location.
    pub offset: TWord,
}

pub type TOffsetValue = SOffsetValue;

/// Base class representing an interface to an index: its data, and what doesn't depend on the format
#[derive(Default)]
pub struct CDbIndex {
    /// OID of the first sequence in the index.
    pub start_: TSeqNum,
    /// Number of the first chunk of the first sequence in the index.
    pub start_chunk_: TSeqNum,
    /// OID of the last sequence in the index.
    pub stop_: TSeqNum,
    /// Number of the last chunk of the last sequence in the index.
    pub stop_chunk_: TSeqNum,
    /// The index header structure.
    pub header_: SIndexHeader,
    /// The subject map object.
    pub subject_map_: CSubjectMap,
    /// Mapping from source ids to bioseq ids.
    pub idmap_: Vec<string>,
}

/// The virtual methods of `CDbIndex`
pub trait IDbIndex: Send + Sync {
    fn base(&self) -> &CDbIndex;

    /// Search the index: `query` and `locs` tell what to search, seeds go to the results. (In the original this method isn't
    /// virtual, but looks at the type of the index.)
    unsafe fn search(&self, query: *const BLAST_SequenceBlk, locs: Option<&BlastSeqLoc>, search_options: &SSearchOptions) -> CSearchResults;

    /// Get the length of the subject sequence.
    fn get_seq_len(&self, _oid: TSeqNum) -> Result<TSeqPos, CException> {
        NCBI_THROW!(CDbIndex_Exception, eBadVersion = "wrong versin", "GetSeqLen() is not supported in this index version.")
    }

    /// Get the sequence data of the subject sequence.
    fn get_seq_data(&self, _oid: TSeqNum) -> Result<*const u8, CException> {
        NCBI_THROW!(CDbIndex_Exception, eBadVersion = "wrong versin", "GetSeqData() is not supported in this index version.")
    }

    /// If possible reduce memory footprint by unmapping everything but the subject data.
    fn remap(&mut self) -> Result<(), CException> {
        Ok(())
    }
}

impl CDbIndex {
    /// Creates an SOptions instance initialized with default values.
    pub fn default_s_options() -> SOptions {
        SOptions {
            idmap: false,
            legacy: true,
            stride: STRIDE,
            ws_hint: 28,
            hkey_width: 12,
            chunk_size: MAX_DBSEQ_LEN as c_ulong,
            chunk_overlap: DBSEQ_CHUNK_OVERLAP as c_ulong,
            report_level: REPORT_NORMAL,
            max_index_size: 1536,
            stat_file_name: string::new(),
        }
    }

    /// Create an index object.
    ///
    /// Creates an index of the FASTA file `fname` in the file `oname`. `start`, `start_chunk`: the first sequence and chunk;
    /// `stop`: at the start the largest number of the last sequence, at the end the actual one; `stop_chunk`: the last chunk.
    pub fn make_index_fasta(fname: &string, oname: &string, start: TSeqNum, start_chunk: TSeqNum, stop: &mut TSeqNum, stop_chunk: &mut TSeqNum, options: &SOptions) -> Result<(), CException> {
        // Make an indexer object and call it.
        let mut input = CSequenceIStreamFasta::from_file(fname)?;
        Self::make_index_chunks(&mut input, oname, start, start_chunk, stop, stop_chunk, options)
    }

    /// The same for the sequences of a stream
    pub fn make_index_chunks(
        input: &mut dyn CSequenceIStream,
        oname: &string,
        start: TSeqNum,
        start_chunk: TSeqNum,
        stop: &mut TSeqNum,
        stop_chunk: &mut TSeqNum,
        options: &SOptions,
    ) -> Result<(), CException> {
        CDbIndex_Factory::create(input, oname, start, start_chunk, stop, stop_chunk, options)
    }

    /// The same without the numbers of the chunks
    pub fn make_index(input: &mut dyn CSequenceIStream, oname: &string, start: TSeqNum, stop: &mut TSeqNum, options: &SOptions) -> Result<(), CException> {
        let mut t = 0;
        Self::make_index_chunks(input, oname, start, 0, stop, &mut t, options)
    }

    /// Load an index. `nomap`: read the file in place of mapping it
    pub fn load(fname: &string, nomap: bool) -> Result<Box<dyn IDbIndex>, CException> {
        let Ok(mut index_stream) = std::fs::File::open(OsStr::from_bytes(fname)) else {
            NCBI_THROW!(CDbIndex_Exception, eIO = "I/O error", "can not open index");
        };

        // the version: the first byte
        let mut version = [0u8];
        let _ = index_stream.read(&mut version);
        drop(index_stream);

        const VERSION_1: u8 = VERSION + 1;
        match version[0] {
            VERSION => load_index::<true>(fname, nomap),
            VERSION_1 => load_index::<false>(fname, nomap),
            _ => NCBI_THROW!(CDbIndex_Exception, eBadVersion = "wrong versin", "wrong index version"),
        }
    }

    /// Get the OId of the first sequence in the index.
    pub fn start_seq(&self) -> TSeqNum {
        self.start_
    }

    /// Get the number of the first chunk of the first sequence in the index.
    pub fn start_chunk(&self) -> TSeqNum {
        self.start_chunk_
    }

    /// Get the OId of the last sequence in the index.
    pub fn stop_seq(&self) -> TSeqNum {
        self.stop_
    }

    /// Get the number of the last chunk of the last sequence in the index.
    pub fn stop_chunk(&self) -> TSeqNum {
        self.stop_chunk_
    }

    // The names of the original's methods below start with a small letter, those with the same name above with a capital.

    /// Get the oid of the first sequence in the index.
    pub fn get_start_oid(&self) -> TSeqNum {
        self.header_.start_
    }

    /// Get the oid of the last sequence in the index.
    pub fn get_stop_oid(&self) -> TSeqNum {
        self.header_.stop_
    }

    /// Map source id to oid and back
    pub fn get_sid_by_oid(&self, oid: TSeqNum) -> TSeqNum {
        debug_assert!(oid >= self.get_start_oid());
        oid - self.get_start_oid()
    }

    pub fn get_oid_by_sid(&self, sid: TSeqNum) -> TSeqNum {
        debug_assert!(sid <= self.get_stop_oid() - self.get_start_oid());
        sid + self.get_start_oid()
    }

    /// Get the hash key width of the index.
    pub fn get_hkey_width(&self) -> c_ulong {
        self.header_.hkey_width_
    }

    pub fn get_stride(&self) -> c_ulong {
        self.header_.stride_
    }

    pub fn get_ws_hint(&self) -> c_ulong {
        self.header_.ws_hint_
    }

    pub fn get_max_chunk_size(&self) -> c_ulong {
        self.header_.max_chunk_size_
    }

    pub fn get_chunk_overlap(&self) -> c_ulong {
        self.header_.chunk_overlap_
    }

    pub fn is_legacy(&self) -> bool {
        self.header_.legacy_
    }

    /// Get the length of the subject by source id.
    pub fn get_subject_length(&self, sid: TSeqNum) -> TWord {
        self.subject_map_.get_subject_length(sid)
    }

    /// Return the chunk id corresponding to the given source id and relative chunk id.
    pub fn get_cid(&self, sid: TSeqNum, rcid: TSeqNum) -> TSeqNum {
        self.subject_map_.get_cid(sid, rcid)
    }

    /// Return the source id and relative chunk id corresponding to the given chunk id.
    pub fn get_srcid(&self, cid: TSeqNum) -> (TSeqNum, TSeqNum) {
        self.subject_map_.get_srcid(cid)
    }

    pub fn get_sid_by_cid(&self, cid: TSeqNum) -> TSeqNum {
        self.get_srcid(cid).0
    }

    /// Get the length of the chunk corresponding to the given chunk id.
    pub fn get_chunk_length(&self, cid: TSeqNum) -> TWord {
        self.subject_map_.get_chunk_length(cid)
    }

    pub fn get_chunk_length_sid(&self, sid: TSeqNum, rcid: TSeqNum) -> TWord {
        self.get_chunk_length(self.get_cid(sid, rcid))
    }

    /// Get the chunk id from a logical sequence id and relative chunk number.
    pub fn get_cid_by_lrcid(&self, lid: TSeqNum, rcid: TSeqNum) -> TSeqNum {
        self.subject_map_.get_cid_by_lrcid(lid, rcid)
    }

    pub fn get_sid_by_lrcid(&self, lid: TSeqNum, rcid: TSeqNum) -> TSeqNum {
        self.get_sid_by_cid(self.get_cid_by_lrcid(lid, rcid))
    }

    /// Get the relative chunk id and chunk offset by logical id and offset.
    pub fn get_rcid_off_by_lid_off(&self, lid: TSeqNum, loff: TSeqPos) -> (TSeqNum, TSeqPos) {
        self.subject_map_.get_rcid_off_by_lid_off(lid, loff)
    }

    pub fn get_cid_off_by_lid_off(&self, lid: TSeqNum, loff: TSeqPos) -> (TSeqNum, TSeqPos) {
        let t = self.get_rcid_off_by_lid_off(lid, loff);
        (self.get_cid_by_lrcid(lid, t.0), t.1)
    }

    /// Get the subject offset by source id, relative chunk id, and chunk offset.
    pub fn get_soff(&self, sid: TSeqNum, rcid: TSeqNum, coff: TSeqPos) -> TSeqPos {
        self.subject_map_.get_soff(sid, rcid, coff)
    }

    pub fn get_sid_off_by_cid_off(&self, cid: TSeqNum, coff: TSeqPos) -> (TSeqNum, TSeqPos) {
        let t = self.get_srcid(cid);
        (t.0, self.get_soff(t.0, t.1, coff))
    }

    pub fn get_sid_off_by_lid_off(&self, lid: TSeqNum, loff: TSeqPos) -> (TSeqNum, TSeqPos) {
        let t = self.get_cid_off_by_lid_off(lid, loff);
        self.get_sid_off_by_cid_off(t.0, t.1)
    }

    pub fn get_num_subjects(&self) -> TSeqNum {
        self.subject_map_.get_num_subjects()
    }

    /// Get the total number of chunks in the index.
    pub fn get_num_chunks(&self) -> TSeqNum {
        self.subject_map_.get_num_chunks()
    }

    /// Get the number of chunks of a subject.
    pub fn get_num_chunks_sid(&self, sid: TSeqNum) -> TSeqNum {
        self.subject_map_.get_num_chunks_sid(sid)
    }

    /// Get the start of the sequence data of a subject.
    pub fn get_subject_data(&self, sid: TSeqNum) -> *const u8 {
        self.subject_map_.get_subject_data(sid)
    }

    /// Get the logical sequence id, and the logical sequence offset, from the offset.
    pub fn get_lid(&self, v: &TOffsetValue) -> TSeqNum {
        self.subject_map_.get_lid(v)
    }

    pub fn get_loff(&self, v: &TOffsetValue) -> TSeqPos {
        self.subject_map_.get_loff(v)
    }

    /// Get the bioseq id string by source id.
    pub fn get_bioseq_id_by_sid(&self, sid: TSeqNum) -> string {
        self.idmap_.get(sid as usize).cloned().unwrap_or_else(|| b"unknown".to_vec())
    }

    pub fn get_id_map(&self) -> &Vec<string> {
        &self.idmap_
    }
}

/// The part of the offset data management class that is the same for all index versions
pub struct COffsetData_Base {
    /// Total number of offsets.
    pub total_: TWord,
    /// Hash key width.
    pub hkey_width_: c_ulong,
    /// Stride value used by the index.
    pub stride_: c_ulong,
    /// ws_hint value used by the index.
    pub ws_hint_: c_ulong,
    /// Minimum offset used by the index.
    pub min_offset_: c_ulong,
    /// Mapping from Nmer values to the corresponding offset lists.
    pub hash_table_: CVectorWrap<TWord>,
}

impl COffsetData_Base {
    /// `map`: the memory of the index, which is moved behind the hash table
    pub unsafe fn new(map: &mut *mut TWord, hkey_width: c_ulong, stride: c_ulong, ws_hint: c_ulong) -> Self {
        let mut r = COffsetData_Base { total_: 0, hkey_width_: hkey_width, stride_: stride, ws_hint_: ws_hint, min_offset_: get_min_offset(stride), hash_table_: CVectorWrap::default() };
        if !map.is_null() {
            r.total_ = s_next(map);
            let hash_table_size: TWord = 1 << (2 * r.hkey_width_);
            r.hash_table_.set_ptr(*map, (hash_table_size + 1) as usize);
            *map = map.add((hash_table_size + 1) as usize);
        }
        r
    }

    pub fn hkey_width(&self) -> c_ulong {
        self.hkey_width_
    }

    pub fn get_min_offset(&self) -> c_ulong {
        self.min_offset_
    }

    pub fn get_stride(&self) -> c_ulong {
        self.stride_
    }

    pub fn get_ws_hint(&self) -> c_ulong {
        self.ws_hint_
    }
}

/// `*(*map)++`
#[inline(always)]
pub unsafe fn s_next(map: &mut *mut TWord) -> TWord {
    let r = **map;
    *map = map.add(1);
    r
}

/// Type for mapping subjects and chunks to logical sequences, and back
#[derive(Default)]
pub struct CSubjectMap {
    /// Mapping from subject ids to chunk info.
    subjects_: CVectorWrap<TWord>,
    /// Storage for the raw subject sequence data.
    seq_store_: CVectorWrap<u8>,
    /// Size in bytes of the raw sequence storage. (Only while loading.)
    total_: TWord,
    /// Collection of individual chunk descriptors.
    chunks_: CVectorWrap<TWord>,
    /// Index stride value.
    stride_: c_ulong,
    /// Minimum offset used by the index.
    min_offset_: c_ulong,
    /// Subject lengths storage.
    lengths_: CVectorWrap<TWord>,
    /// Local id -> chunks map storage.
    lid_map_: CVectorWrap<TWord>,
    /// Number of bits used to encode offset.
    offset_bits_: u8,
    /// Mask to extract offsets.
    offset_mask_: TWord,
    /// CId -> (SId, RCId) map.
    c2s_map_: Vec<(TSeqNum, TSeqNum)>,
    /// Max chunk size in bases.
    max_chunk_size_: c_ulong,
    /// Length of overlap between consequtive chunks of one sequence.
    chunk_overlap_: c_ulong,
}

// The memory behind the pointers belongs to the index and isn't changed.
unsafe impl Send for CSubjectMap {}
unsafe impl Sync for CSubjectMap {}

/// `std::upper_bound(siter, eiter, v)`, and one back: the last chunk that starts at `v` or before, as (index, start)
#[inline]
unsafe fn s_find_chunk(siter: *const TWord, len: usize, v: TWord) -> (usize, TWord) {
    debug_assert!(len != 0);
    let chunks = core::slice::from_raw_parts(siter, len);
    let res = chunks.partition_point(|&c| c <= v);
    debug_assert!(res != 0);
    let res = res - 1;
    (res, chunks[res])
}

impl CSubjectMap {
    /// Constructs an instance from the memory of an index; `map` is moved behind the data of this object.
    pub unsafe fn from_header(map: &mut *mut TWord, header: &SIndexHeader) -> Self {
        let mut r = Self::new(map, header.start_, header.stop_, header.stride_);
        r.max_chunk_size_ = header.max_chunk_size_;
        r.chunk_overlap_ = header.chunk_overlap_;
        r
    }

    pub unsafe fn new(map: &mut *mut TWord, start: TSeqNum, stop: TSeqNum, stride: c_ulong) -> Self {
        let mut r = CSubjectMap::default();
        let mut nlengths = s_next(map);
        nlengths /= size_of::<TWord>() as TWord;
        r.offset_bits_ = s_next(map) as u8;
        r.offset_mask_ = (1u32.wrapping_shl(r.offset_bits_ as u32)).wrapping_sub(1);
        r.lengths_.set_ptr(*map, nlengths as usize);
        *map = map.add(nlengths as usize);
        let mut nlidmap = s_next(map);
        nlidmap /= size_of::<TWord>() as TWord;
        r.lid_map_.set_ptr(*map, nlidmap as usize);
        *map = map.add(nlidmap as usize);
        r.load(map, start, stop, stride);
        r
    }

    /// Loads index by mapping to the memory segment.
    pub unsafe fn load(&mut self, map: &mut *mut TWord, start: TSeqNum, stop: TSeqNum, stride: c_ulong) {
        if !map.is_null() {
            self.stride_ = stride;
            self.min_offset_ = get_min_offset(self.stride_);
            let n_subjects = stop.wrapping_sub(start).wrapping_add(1) as usize;
            self.total_ = s_next(map);
            self.subjects_.set_ptr(*map, n_subjects);
            self.total_ = self.total_.wrapping_sub((size_of::<TWord>() * n_subjects) as TWord);
            *map = map.add(n_subjects);
            let chunks_size = 1 + self.total_ as usize / size_of::<TWord>();
            self.chunks_.set_ptr(*map, chunks_size);
            *map = map.add(self.chunks_.size());
            self.set_seq_data_from_map(map);

            let mut j = 0;
            let mut i: TSeqNum = 1;
            while (i as usize) < self.subjects_.size() - 1 {
                let mut chunk = 0;
                while j < self.subjects_.at(i as usize).wrapping_sub(1) {
                    self.c2s_map_.push((i - 1, chunk));
                    chunk += 1;
                    j += 1;
                }
                i += 1;
            }

            let mut chunk = 0;
            while (j as usize) < self.chunks_.size() {
                self.c2s_map_.push(((self.subjects_.size() as u32).wrapping_sub(2), chunk));
                chunk += 1;
                j += 1;
            }
        }
    }

    /// Set up the sequence store from the memory segment.
    unsafe fn set_seq_data_from_map(&mut self, map: &mut *mut TWord) {
        if !map.is_null() {
            self.total_ = s_next(map);
            self.seq_store_.set_ptr(*map as *mut u8, self.total_ as usize);
            *map = map.add(1 + self.total_ as usize / size_of::<TWord>());
        }
    }

    /// `(TWord *)&lid_map_[0] + (lid<<2)`: the four numbers of a logical sequence
    #[inline(always)]
    fn x_lid(&self, lid: TSeqNum) -> *const TWord {
        self.lid_map_.begin().wrapping_add((lid << 2) as usize)
    }

    /// Provides a mapping from real subject ids and chunk numbers to internal logical subject ids.
    pub fn get_subject_map(&self) -> *const TWord {
        self.subjects_.begin()
    }

    /// Return the start of the raw storage for compressed subject sequence data.
    #[inline(always)]
    pub fn get_seq_store_base(&self) -> *const u8 {
        self.seq_store_.begin()
    }

    /// Return the size in bytes of the raw sequence storage.
    pub fn get_seq_store_size(&self) -> TWord {
        self.total_
    }

    /// Get the total number of sequence chunks in the map.
    pub fn num_chunks(&self) -> TSeqNum {
        self.chunks_.size() as TSeqNum
    }

    /// Get number of chunks combined into a given logical sequence.
    pub fn get_num_chunks_lid(&self, lid: TSeqNum) -> TSeqNum {
        let ptr = self.x_lid(lid);
        unsafe { (*ptr.add(1)).wrapping_sub(*ptr) }
    }

    /// Get the logical sequence id from the database oid and the chunk number.
    pub fn map_subject(&self, subject: TSeqNum, chunk: TSeqNum) -> TSeqNum {
        if (subject as usize) < self.subjects_.size() {
            let result = self.subjects_.at(subject as usize).wrapping_add(chunk);
            if (result as usize) < self.chunks_.size() {
                return result;
            }
        }
        0
    }

    /// Accessor for raw sequence data stride.
    pub fn get_stride(&self) -> c_ulong {
        self.stride_
    }

    /// Decode offset: the logical sequence and the position in it
    #[inline]
    pub fn decode_offset(&self, mut offset: TWord) -> (TSeqNum, TSeqPos) {
        offset = offset.wrapping_sub(self.min_offset_ as TWord);
        (offset >> self.offset_bits_, (self.min_offset_ + (offset & self.offset_mask_) as c_ulong * self.stride_) as TSeqPos)
    }

    /// Return the start and end of the logical sequence in the sequence store.
    #[inline]
    pub fn set_subj_info(&self, subj: TSeqNum, start: &mut TWord, end: &mut TWord) {
        let ptr = self.x_lid(subj);
        unsafe {
            *start = *ptr.add(2);
            *end = *ptr.add(3);
        }
    }

    /// Map logical sequence id and logical sequence offset to relative chunk number and chunk offset.
    #[inline]
    pub fn map_subj_off(&self, lid: TSeqNum, soff: TSeqPos) -> (TSeqNum, TSeqPos) {
        let ptr = self.x_lid(lid);
        unsafe {
            let start = *ptr;
            let end = *ptr.add(1);
            let lid_start = *ptr.add(2);
            let abs_offset = lid_start.wrapping_add(soff / CR as TWord);
            let (res, chunk_start) = s_find_chunk(self.chunks_.begin().add(start as usize), (end - start) as usize, abs_offset);
            (res as TSeqNum, soff.wrapping_sub((chunk_start - lid_start).wrapping_mul(CR as u32)))
        }
    }

    /// Map logical id and relative chunk to absolute chunk id.
    pub fn map_lid2_chunk(&self, lid: TSeqNum, lchunk: TSeqNum) -> TSeqNum {
        unsafe { *self.x_lid(lid) + lchunk }
    }

    /// Get the total number of logical sequences in the map, and one.
    pub fn num_subjects(&self) -> TSeqNum {
        (1 + (self.lid_map_.size() >> 2)) as TSeqNum
    }

    /// Get the length of the subject sequence.
    pub fn get_seq_len(&self, oid: TSeqNum) -> TSeqPos {
        self.lengths_.at(oid as usize)
    }

    /// Get the sequence data of the subject sequence.
    pub fn get_seq_data(&self, oid: TSeqNum) -> *const u8 {
        let chunk = self.subjects_.at(oid as usize) - 1;
        let start_index = self.chunks_.at(chunk as usize);
        self.seq_store_.begin().wrapping_add(start_index as usize)
    }

    /// Get the length of the subject by source id.
    pub fn get_subject_length(&self, sid: TSeqNum) -> TWord {
        debug_assert!(sid as usize <= self.subjects_.size());
        self.lengths_.at(sid as usize)
    }

    /// Return the chunk id corresponding to the given source id and relative chunk id.
    pub fn get_cid(&self, sid: TSeqNum, rcid: TSeqNum) -> TSeqNum {
        debug_assert!(sid as usize <= self.subjects_.size());
        let result = self.subjects_.at(sid as usize) + rcid - 1;
        debug_assert!(result as usize <= self.chunks_.size());
        result
    }

    /// Return source id and relative chunk id by chunk id.
    pub fn get_srcid(&self, cid: TSeqNum) -> (TSeqNum, TSeqNum) {
        debug_assert!((cid as usize) < self.chunks_.size());
        self.c2s_map_[cid as usize]
    }

    /// Get the length of the chunk. (As in the original, this isn't right for all chunks.)
    pub fn get_chunk_length(&self, cid: TSeqNum) -> TWord {
        debug_assert!((cid as usize) < self.chunks_.size());
        if (cid as usize) < self.chunks_.size() - 1 {
            let t = self.get_srcid(cid);
            if (t.0 as usize) < self.subjects_.size() - 1 {
                let nc = self.subjects_.at(t.0 as usize + 1).wrapping_sub(self.subjects_.at(t.0 as usize));
                if t.1 == nc.wrapping_sub(1) {
                    self.max_chunk_size_ as TWord
                } else {
                    self.get_subject_length(t.0) % (self.max_chunk_size_ - self.chunk_overlap_) as TWord
                }
            } else {
                self.max_chunk_size_ as TWord
            }
        } else {
            (self.get_subject_length((self.subjects_.size() - 2) as TSeqNum) as c_ulong % (self.max_chunk_size_ - self.chunk_overlap_)) as TWord
        }
    }

    /// Get the chunk id from a logical sequence id and relative chunk number.
    pub fn get_cid_by_lrcid(&self, lid: TSeqNum, rcid: TSeqNum) -> TSeqNum {
        debug_assert!((lid as usize) < self.lid_map_.size());
        let ptr = self.x_lid(lid);
        unsafe {
            let start = *ptr;
            debug_assert!(rcid < *ptr.add(1) - start);
            start + rcid
        }
    }

    /// Get the relative chunk id and chunk offset by logical id and offset.
    pub fn get_rcid_off_by_lid_off(&self, lid: TSeqNum, loff: TSeqPos) -> (TSeqNum, TSeqPos) {
        debug_assert!((lid as usize) < self.lid_map_.size());
        self.map_subj_off(lid, loff)
    }

    /// Get the subject offset by source id, relative chunk id, and chunk offset.
    pub fn get_soff(&self, sid: TSeqNum, rcid: TSeqNum, coff: TSeqPos) -> TSeqPos {
        debug_assert!((sid as usize) < self.subjects_.size() - 1);
        debug_assert!(((self.subjects_.at(sid as usize) - 1 + rcid) as usize) < self.chunks_.size());
        let res = (rcid as c_ulong * (self.max_chunk_size_ - self.chunk_overlap_) + coff as c_ulong) as TSeqPos;
        debug_assert!(res < self.lengths_.at(sid as usize));
        res
    }

    pub fn get_num_subjects(&self) -> TSeqNum {
        (self.subjects_.size() - 1) as TSeqNum
    }

    pub fn get_num_chunks(&self) -> TSeqNum {
        self.chunks_.size() as TSeqNum
    }

    /// Get the number of chunks of a subject.
    pub fn get_num_chunks_sid(&self, sid: TSeqNum) -> TSeqNum {
        debug_assert!((sid as usize) < self.subjects_.size() - 1);
        if (sid as usize) < self.subjects_.size() - 2 {
            self.subjects_.at(sid as usize + 1) - self.subjects_.at(sid as usize)
        } else {
            (self.chunks_.size() + 1 - self.subjects_.at(sid as usize) as usize) as TSeqNum
        }
    }

    /// `getSeqData`: get the start of the sequence data of a subject.
    pub fn get_subject_data(&self, sid: TSeqNum) -> *const u8 {
        debug_assert!((sid as usize) < self.subjects_.size() - 1);
        self.get_seq_data(sid)
    }

    pub fn get_lid(&self, v: &TOffsetValue) -> TSeqNum {
        v.offset >> self.offset_bits_
    }

    pub fn get_loff(&self, v: &TOffsetValue) -> TSeqPos {
        ((v.offset & self.offset_mask_) as c_ulong * self.stride_) as TSeqPos
    }
}

/// Check that the index has the byte order of this machine.
unsafe fn check_index_endianness(map: *const TWord) -> Result<(), CException> {
    const MAX_KEY_SIZE: TWord = 15;
    let key_size = *map.add(4);
    if key_size <= MAX_KEY_SIZE {
        return Ok(());
    }

    if key_size.swap_bytes() <= MAX_KEY_SIZE {
        NCBI_THROW!(
            CDbIndex_Exception,
            eBadData = "corrupt index data",
            "possible index endianness mismatch: check if the index was created for the architecture with different endianness"
        );
    }

    NCBI_THROW!(CDbIndex_Exception, eBadData = "corrupt index data", "index header validation failed")
}

/// Read the index header information from the given memory. `LEGACY`: the format of the index
pub unsafe fn read_index_header<const LEGACY: bool>(map: *const TWord) -> Result<SIndexHeader, CException> {
    check_index_endianness(map)?;
    let mut ptr = map.add(4) as *mut TWord;
    let mut result = SIndexHeader { hkey_width_: s_next(&mut ptr) as c_ulong, ..Default::default() };
    let word1 = s_next(&mut ptr) as c_ulong;
    let word2 = s_next(&mut ptr) as c_ulong;
    if LEGACY {
        result.stride_ = STRIDE;
        result.ws_hint_ = 28;
    } else {
        result.stride_ = word1;
        result.ws_hint_ = word2;
    }
    result.max_chunk_size_ = MAX_DBSEQ_LEN as c_ulong;
    result.chunk_overlap_ = DBSEQ_CHUNK_OVERLAP as c_ulong;
    result.start_ = s_next(&mut ptr);
    result.start_chunk_ = s_next(&mut ptr);
    result.stop_ = s_next(&mut ptr);
    result.stop_chunk_ = s_next(&mut ptr);
    result.legacy_ = LEGACY;
    Ok(result)
}

/// Get the stride value from the header.
pub fn get_index_stride<const LEGACY: bool>(header: &SIndexHeader) -> c_ulong {
    if LEGACY { STRIDE } else { header.stride_ }
}

/// Get the ws_hint value from the header.
pub fn get_index_ws_hint<const LEGACY: bool>(header: &SIndexHeader) -> c_ulong {
    if LEGACY { 28 } else { header.ws_hint_ }
}

/// Get the number of bits to encode special offset prefixes based on the stride value.
pub fn get_code_bits(mut stride: c_ulong) -> c_ulong {
    let mut result = 0;
    loop {
        stride >>= 1;
        result += 1;
        if stride == 0 {
            return result;
        }
    }
}

/// Get the minimum offset number used for the given stride value.
pub fn get_min_offset(stride: c_ulong) -> c_ulong {
    1i32.wrapping_shl(2 * get_code_bits(stride) as u32) as c_ulong
}
