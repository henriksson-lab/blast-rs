//! include/objtools/blast/seqdb_reader/impl/seqdbgeneral.hpp
//!
//! Defines exception class and several constants for SeqDB.
use crate::corelib::ncbi_bswap::CByteSwap;
use crate::corelib::string;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use std::collections::BTreeMap;

/// The integer types `SeqDB_GetStdOrd` and `SeqDB_GetBroken` are used with.
pub trait SeqDBInt: Copy {
    fn from_i64(v: i64) -> Self;
    /// `(v << 8) + b`
    fn append_byte(self, b: u8) -> Self;
}

macro_rules! DEFINE_SEQDB_INT {
    ($($t:ty),*) => {$(
        impl SeqDBInt for $t {
            #[inline(always)]
            fn from_i64(v: i64) -> Self {
                v as $t
            }
            #[inline(always)]
            fn append_byte(self, b: u8) -> Self {
                (((self as u64) << 8) | b as u64) as $t
            }
        }
    )*};
}
DEFINE_SEQDB_INT!(i8, u8, i16, u16, i32, u32, i64, u64);

/// Reads a network order integer value (host is little-endian).
#[inline(always)]
pub unsafe fn seq_db_get_std_ord_unaligned<T: SeqDBInt>(stdord_obj: *const T) -> T {
    if size_of::<T>() == 8 {
        return T::from_i64(CByteSwap::get_int8(stdord_obj as *const u8));
    } else if size_of::<T>() == 4 {
        return T::from_i64(CByteSwap::get_int4(stdord_obj as *const u8) as i64);
    } else if size_of::<T>() == 2 {
        return T::from_i64(CByteSwap::get_int2(stdord_obj as *const u8) as i64);
    }

    debug_assert!(size_of::<T>() == 1);

    *stdord_obj
}

/// Reads a network order integer value stored in little-endian order.
#[inline(always)]
pub unsafe fn seq_db_get_broken_unaligned<T: SeqDBInt>(stdord_obj: *const T) -> T {
    let stdord = stdord_obj as *const u8;

    let pend = stdord;
    let mut pcur = stdord.add(size_of::<T>() - 1);

    let mut retval = T::from_i64(*pcur as i64);

    while pcur > pend {
        pcur = pcur.sub(1);
        retval = retval.append_byte(*pcur);
    }

    retval
}

#[inline(always)]
pub const fn IS_POWER_OF_TWO(x: usize) -> bool {
    (x & x.wrapping_sub(1)) == 0
}

#[inline(always)]
pub const fn ALIGNED_TO_POW2(x: usize, y: usize) -> bool {
    // The original's `x & (0-y)` is nonzero for every pointer of at least `y`, so this says
    // "unaligned" even for aligned data. Kept; it only chooses between two equal reads.
    (x & 0usize.wrapping_sub(y)) == 0
}

#[inline(always)]
pub fn PTR_ALIGNED_TO_SELF_SIZE<T>(x: *const T) -> bool {
    IS_POWER_OF_TWO(size_of::<T>()) && ALIGNED_TO_POW2(x as usize, size_of::<T>())
}

/// Read a network order integer value.
#[inline(always)]
pub unsafe fn seq_db_get_std_ord<T: SeqDBInt>(stdord_obj: *const T) -> T {
    seq_db_get_std_ord_unaligned(stdord_obj)
}

/// Read a little-endian integer value.
#[inline(always)]
pub unsafe fn seq_db_get_broken<T: SeqDBInt>(stdord_obj: *const T) -> T {
    if PTR_ALIGNED_TO_SELF_SIZE(stdord_obj) {
        *stdord_obj
    } else {
        seq_db_get_broken_unaligned(stdord_obj)
    }
}

/// Macro for EOL chars.
#[inline(always)]
pub fn SEQDB_ISEOL(x: u8) -> bool {
    x == b'\n' || x == b'\r'
}

/// Higher Performance String Assignment: grows capacity by doubling.
#[inline]
pub fn s_seq_db_quick_assign(dst: &mut string, src: &[u8]) {
    let length = src.len();

    if dst.capacity() < length {
        let increment = 16;
        let mut newcap = if dst.capacity() != 0 { dst.capacity() } else { increment };

        while length > newcap {
            newcap <<= 1;
        }

        dst.reserve(newcap - dst.len());
    }

    dst.clear();
    dst.extend_from_slice(src);
}

/// String slicer: a pair of pointers into characters owned by someone else, who must outlive it.
#[derive(Clone, Copy)]
pub struct CSeqDB_Substring {
    /// Points to beginning of memory region.
    m_begin: *const u8,
    /// Points to (one past) end of memory region.
    m_end: *const u8,
}

impl CSeqDB_Substring {
    /// Default constructor
    pub fn new() -> Self {
        CSeqDB_Substring { m_begin: std::ptr::null(), m_end: std::ptr::null() }
    }

    /// Construct a substring for a string.
    pub fn from_string(s: &[u8]) -> Self {
        let r = s.as_ptr_range();
        CSeqDB_Substring { m_begin: r.start, m_end: r.end }
    }

    /// Construct a substring for a range in memory.
    pub fn from_range(b: *const u8, e: *const u8) -> Self {
        CSeqDB_Substring { m_begin: b, m_end: e }
    }

    /// The characters. Not in the original.
    pub unsafe fn as_slice<'a>(&self) -> &'a [u8] {
        if self.m_begin == self.m_end {
            return &[];
        }
        std::slice::from_raw_parts(self.m_begin, self.m_end.offset_from(self.m_begin) as usize)
    }

    /// Return the data by assigning it to a string.
    pub unsafe fn get_string(&self, s: &mut string) {
        s.clear();
        if self.m_begin != self.m_end {
            s.extend_from_slice(self.as_slice());
        }
    }

    /// Return the data by assigning it to a string, with capacity doubling.
    pub unsafe fn get_string_quick(&self, s: &mut string) {
        if self.m_begin != self.m_end {
            s_seq_db_quick_assign(s, self.as_slice());
        } else {
            s.clear();
        }
    }

    /// Find index of last instance of a character, or -1.
    pub unsafe fn find_last_of(&self, ch: u8) -> i32 {
        let mut p = self.size() - 1;
        while p >= 0 {
            if self.at(p) == ch {
                return p;
            }
            p -= 1;
        }

        -1
    }

    /// Remove `n` characters from the front.
    pub fn erase_front(&mut self, n: i32) {
        self.m_begin = self.m_begin.wrapping_offset(n as isize);

        if self.m_end <= self.m_begin {
            self.clear();
        }
    }

    /// Remove `n` characters from the end.
    pub fn erase_back(&mut self, n: i32) {
        self.m_end = self.m_end.wrapping_offset(-(n as isize));

        if self.m_end <= self.m_begin {
            self.clear();
        }
    }

    /// Resize the string; the new size must not reach outside the original memory.
    pub fn resize(&mut self, n: i32) {
        self.m_end = self.m_begin.wrapping_offset(n as isize);
    }

    /// Reset the string to an empty state.
    pub fn clear(&mut self) {
        self.m_begin = std::ptr::null();
        self.m_end = std::ptr::null();
    }

    /// Get the size of the string.
    pub fn size(&self) -> i32 {
        (self.m_end as isize - self.m_begin as isize) as i32
    }

    /// `operator[]`
    pub unsafe fn at(&self, n: i32) -> u8 {
        *self.m_begin.offset(n as isize)
    }

    pub fn get_begin(&self) -> *const u8 {
        self.m_begin
    }

    pub fn get_end(&self) -> *const u8 {
        self.m_end
    }

    pub fn empty(&self) -> bool {
        self.m_begin == self.m_end
    }

    /// `operator ==`
    pub unsafe fn eq(&self, other: &CSeqDB_Substring) -> bool {
        self.as_slice() == other.as_slice()
    }
}

/// Name of a file without extension or directories.
#[derive(Clone, PartialEq)]
pub struct CSeqDB_BaseName {
    m_value: string,
}

impl CSeqDB_BaseName {
    pub fn new(n: &string) -> Self {
        CSeqDB_BaseName { m_value: n.clone() }
    }

    pub unsafe fn from_substring(n: &CSeqDB_Substring) -> Self {
        let mut m_value = string::new();
        n.get_string(&mut m_value);
        CSeqDB_BaseName { m_value }
    }

    pub fn get_base_name_s(&self) -> &string {
        &self.m_value
    }

    pub fn get_base_name_sub(&self) -> CSeqDB_Substring {
        CSeqDB_Substring::from_string(&self.m_value)
    }

    pub fn fix_delimiters(&mut self) {
        seq_db_convert_os_path(&mut self.m_value);
    }
}

/// File name with extension, without directories.
#[derive(Clone, Default)]
pub struct CSeqDB_FileName {
    m_value: string,
}

impl CSeqDB_FileName {
    pub fn new(n: &string) -> Self {
        CSeqDB_FileName { m_value: n.clone() }
    }

    pub fn get_file_name_s(&self) -> &string {
        &self.m_value
    }

    pub fn get_file_name_sub(&self) -> CSeqDB_Substring {
        CSeqDB_Substring::from_string(&self.m_value)
    }

    pub unsafe fn assign(&mut self, sub: &CSeqDB_Substring) {
        sub.get_string_quick(&mut self.m_value);
    }

    pub fn fix_delimiters(&mut self) {
        seq_db_convert_os_path(&mut self.m_value);
    }
}

/// Directory name without a file name.
#[derive(Clone)]
pub struct CSeqDB_DirName {
    m_value: string,
}

impl CSeqDB_DirName {
    pub fn new(n: &string) -> Self {
        CSeqDB_DirName { m_value: n.clone() }
    }

    pub unsafe fn from_substring(n: &CSeqDB_Substring) -> Self {
        let mut m_value = string::new();
        n.get_string(&mut m_value);
        CSeqDB_DirName { m_value }
    }

    pub fn get_dir_name_s(&self) -> &string {
        &self.m_value
    }

    pub fn get_dir_name_sub(&self) -> CSeqDB_Substring {
        CSeqDB_Substring::from_string(&self.m_value)
    }

    /// `operator =`
    pub fn assign_from(&mut self, other: &CSeqDB_DirName) {
        s_seq_db_quick_assign(&mut self.m_value, other.get_dir_name_s());
    }

    pub unsafe fn assign(&mut self, sub: &CSeqDB_Substring) {
        sub.get_string_quick(&mut self.m_value);
    }
}

/// Directory and file name, without extension.
#[derive(Clone, Default, PartialEq)]
pub struct CSeqDB_BasePath {
    m_value: string,
}

impl CSeqDB_BasePath {
    pub fn new(bp: &string) -> Self {
        CSeqDB_BasePath { m_value: bp.clone() }
    }

    pub unsafe fn from_substring(bp: &CSeqDB_Substring) -> Self {
        let mut m_value = string::new();
        bp.get_string(&mut m_value);
        CSeqDB_BasePath { m_value }
    }

    pub unsafe fn from_dir_base_name(d: &CSeqDB_DirName, b: &CSeqDB_BaseName) -> Self {
        let mut m_value = string::new();
        seq_db_combine_path(&d.get_dir_name_sub(), &b.get_base_name_sub(), None, &mut m_value);
        CSeqDB_BasePath { m_value }
    }

    pub unsafe fn from_dir_base_path(d: &CSeqDB_DirName, b: &CSeqDB_BasePath) -> Self {
        let mut m_value = string::new();
        seq_db_combine_path(&d.get_dir_name_sub(), &b.get_base_path_sub(), None, &mut m_value);
        CSeqDB_BasePath { m_value }
    }

    pub unsafe fn find_dir_name(&self) -> CSeqDB_Substring {
        debug_assert!(self.valid());
        seq_db_remove_file_name(CSeqDB_Substring::from_string(&self.m_value))
    }

    pub unsafe fn find_base_name(&self) -> CSeqDB_Substring {
        debug_assert!(self.valid());
        seq_db_remove_dir_name(CSeqDB_Substring::from_string(&self.m_value))
    }

    pub fn get_base_path_s(&self) -> &string {
        &self.m_value
    }

    pub fn get_base_path_sub(&self) -> CSeqDB_Substring {
        CSeqDB_Substring::from_string(&self.m_value)
    }

    pub fn valid(&self) -> bool {
        !self.m_value.is_empty()
    }

    /// `operator =`
    pub fn assign_from(&mut self, other: &CSeqDB_BasePath) {
        s_seq_db_quick_assign(&mut self.m_value, other.get_base_path_s());
    }

    pub unsafe fn assign(&mut self, sub: &CSeqDB_Substring) {
        sub.get_string_quick(&mut self.m_value);
    }

    pub fn assign_string(&mut self, path: &string) {
        s_seq_db_quick_assign(&mut self.m_value, path);
    }

    pub fn fix_delimiters(&mut self) {
        seq_db_convert_os_path(&mut self.m_value);
    }
}

/// Directory, file name and extension.
#[derive(Clone, Default, PartialEq)]
pub struct CSeqDB_Path {
    m_value: string,
}

impl CSeqDB_Path {
    pub fn new(n: &string) -> Self {
        CSeqDB_Path { m_value: n.clone() }
    }

    pub unsafe fn from_dir_file_sub(dir: &CSeqDB_Substring, file: &CSeqDB_Substring) -> Self {
        let mut m_value = string::new();
        seq_db_combine_path(dir, file, None, &mut m_value);
        CSeqDB_Path { m_value }
    }

    pub unsafe fn from_dir_file(dir: &CSeqDB_DirName, file: &CSeqDB_FileName) -> Self {
        Self::from_dir_file_sub(&dir.get_dir_name_sub(), &file.get_file_name_sub())
    }

    pub fn from_base_path_ext(bp: &CSeqDB_BasePath, ext1: u8, ext2: u8, ext3: u8) -> Self {
        let base = bp.get_base_path_s();

        let mut m_value = string::with_capacity(base.len() + 4);
        m_value.extend_from_slice(base);
        m_value.push(b'.');
        m_value.push(ext1);
        m_value.push(ext2);
        m_value.push(ext3);
        CSeqDB_Path { m_value }
    }

    pub unsafe fn from_dir_base_ext(d: &CSeqDB_DirName, b: &CSeqDB_BaseName, ext1: u8, ext2: u8, ext3: u8) -> Self {
        let extn = [ext1, ext2, ext3];
        let extn1 = CSeqDB_Substring::from_string(&extn);

        let mut m_value = string::new();
        seq_db_combine_path(
            &CSeqDB_Substring::from_string(d.get_dir_name_s()),
            &CSeqDB_Substring::from_string(b.get_base_name_s()),
            Some(&extn1),
            &mut m_value,
        );
        CSeqDB_Path { m_value }
    }

    pub fn valid(&self) -> bool {
        !self.m_value.is_empty()
    }

    pub fn get_path_s(&self) -> &string {
        debug_assert!(self.valid());
        &self.m_value
    }

    pub unsafe fn find_dir_name(&self) -> CSeqDB_Substring {
        debug_assert!(self.valid());
        seq_db_remove_file_name(CSeqDB_Substring::from_string(&self.m_value))
    }

    pub unsafe fn find_base_path(&self) -> CSeqDB_Substring {
        debug_assert!(self.valid());
        seq_db_remove_extn(CSeqDB_Substring::from_string(&self.m_value))
    }

    pub unsafe fn find_base_name(&self) -> CSeqDB_Substring {
        debug_assert!(self.valid());
        seq_db_remove_extn(seq_db_remove_dir_name(CSeqDB_Substring::from_string(&self.m_value)))
    }

    pub unsafe fn find_file_name(&self) -> CSeqDB_Substring {
        debug_assert!(self.valid());
        seq_db_remove_dir_name(CSeqDB_Substring::from_string(&self.m_value))
    }

    /// `operator =`
    pub fn assign_from(&mut self, other: &CSeqDB_Path) {
        s_seq_db_quick_assign(&mut self.m_value, other.get_path_s());
    }

    pub fn assign(&mut self, path: &string) {
        s_seq_db_quick_assign(&mut self.m_value, path);
    }

    /// Combine the directory of `dir_src` with a file name.
    pub unsafe fn replace_filename(&mut self, dir_src: &CSeqDB_Path, fname: &CSeqDB_Substring) {
        seq_db_combine_path(&dir_src.find_dir_name(), fname, None, &mut self.m_value);
    }
}

/// `SEQDB_FILE_ASSERT(YESNO)`: returns a file error from the calling function if false.
#[doc(hidden)]
#[macro_export]
macro_rules! SEQDB_FILE_ASSERT {
    ($yesno:expr) => {
        if !($yesno) {
            $crate::objtools::blast::seqdb_reader::seqdbcommon::seq_db_file_integrity_assert(file!(), line!() as i32, stringify!($yesno))?;
        }
    };
}

/// OID-Range type to simplify interfaces.
#[derive(Clone, Copy)]
pub struct SSeqDBSlice {
    /// First oid in range.
    pub begin: i32,
    /// OID after last included oid.
    pub end: i32,
}

impl Default for SSeqDBSlice {
    fn default() -> Self {
        SSeqDBSlice { begin: -1, end: -1 }
    }
}

/// Simple int-keyed cache: a direct mapped cache with a power of two number of slots.
pub struct CSeqDBIntCache<TValue> {
    m_slots: Vec<(i32, TValue)>,
}

impl<TValue: Default> CSeqDBIntCache<TValue> {
    pub fn new(sz: i32) -> Self {
        debug_assert!(IS_POWER_OF_TWO(sz as usize));
        CSeqDBIntCache { m_slots: (0..sz).map(|_| (0, TValue::default())).collect() }
    }

    /// Find a value in the cache; a missing one is replaced by an empty one.
    pub fn lookup(&mut self, key: i32) -> &mut TValue {
        debug_assert!(IS_POWER_OF_TWO(self.m_slots.len()));

        let i = key as usize & (self.m_slots.len() - 1);
        let slot = &mut self.m_slots[i];

        if slot.0 != key {
            slot.0 = key;
            slot.1 = TValue::default();
        }

        &mut slot.1
    }
}

/// Byte that marks the ends of a fetched sequence region.
pub const FENCE_SENTRY: u8 = 201;

/// Find a map value or return a default.
pub fn seq_db_map_find<'a, T: Ord, U>(m: &'a BTreeMap<T, U>, k: &T, dflt: &'a U) -> &'a U {
    m.get(k).unwrap_or(dflt)
}

/// Copy into a vector efficiently: reuses its elements and never shrinks it.
pub fn seq_db_vector_assign<T: Clone>(data: &[T], v: &mut Vec<T>) -> i32 {
    let mut i = 0;

    for iter in data {
        if i < v.len() {
            v[i].clone_from(iter);
        } else {
            v.push(iter.clone());
        }
        i += 1;
    }

    i as i32
}
