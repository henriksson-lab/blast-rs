//! include/objtools/blast/seqdb_reader/impl/seqdbgeneral.hpp
//!
//! Defines exception class and several constants for SeqDB.
use crate::corelib::string;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use std::collections::BTreeMap;

/// The integer types `SeqDB_GetStdOrd` and `SeqDB_GetBroken` are used with.
pub trait SeqDBInt: Copy {
    /// From the first bytes of `b`, which must be long enough.
    fn from_be(b: &[u8]) -> Self;
    fn from_le(b: &[u8]) -> Self;
}

macro_rules! DEFINE_SEQDB_INT {
    ($($t:ty),*) => {$(
        impl SeqDBInt for $t {
            #[inline(always)]
            fn from_be(b: &[u8]) -> Self {
                <$t>::from_be_bytes(*b.first_chunk().unwrap())
            }
            #[inline(always)]
            fn from_le(b: &[u8]) -> Self {
                <$t>::from_le_bytes(*b.first_chunk().unwrap())
            }
        }
    )*};
}
DEFINE_SEQDB_INT!(i8, u8, i16, u16, i32, u32, i64, u64);

#[inline(always)]
pub const fn IS_POWER_OF_TWO(x: usize) -> bool {
    (x & x.wrapping_sub(1)) == 0
}

/// Read a network order integer value: the first bytes of `stdord`.
#[inline(always)]
pub fn seq_db_get_std_ord<T: SeqDBInt>(stdord: &[u8]) -> T {
    T::from_be(stdord)
}

/// Read a little-endian integer value: the first bytes of `stdord`.
#[inline(always)]
pub fn seq_db_get_broken<T: SeqDBInt>(stdord: &[u8]) -> T {
    T::from_le(stdord)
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

/// String slicer: a part of characters owned by someone else.
#[derive(Clone, Copy, Default)]
pub struct CSeqDB_Substring<'a> {
    m_str: &'a [u8],
}

impl<'a> CSeqDB_Substring<'a> {
    /// Default constructor
    pub fn new() -> Self {
        CSeqDB_Substring { m_str: &[] }
    }

    /// Construct a substring for a string.
    pub fn from_string(s: &'a [u8]) -> Self {
        CSeqDB_Substring { m_str: s }
    }

    /// The characters. Not in the original.
    pub fn as_slice(&self) -> &'a [u8] {
        self.m_str
    }

    /// Return the data by assigning it to a string.
    pub fn get_string(&self, s: &mut string) {
        s.clear();
        s.extend_from_slice(self.m_str);
    }

    /// Return the data by assigning it to a string, with capacity doubling.
    pub fn get_string_quick(&self, s: &mut string) {
        s_seq_db_quick_assign(s, self.m_str);
    }

    /// Find index of last instance of a character, or -1.
    pub fn find_last_of(&self, ch: u8) -> i32 {
        self.m_str.iter().rposition(|c| *c == ch).map_or(-1, |p| p as i32)
    }

    /// Remove `n` characters from the front.
    pub fn erase_front(&mut self, n: i32) {
        self.m_str = self.m_str.get(n as usize..).unwrap_or(&[]);
    }

    /// Remove `n` characters from the end.
    pub fn erase_back(&mut self, n: i32) {
        self.m_str = &self.m_str[..self.m_str.len().saturating_sub(n as usize)];
    }

    /// Make the string shorter.
    pub fn resize(&mut self, n: i32) {
        self.m_str = &self.m_str[..n as usize];
    }

    /// Reset the string to an empty state.
    pub fn clear(&mut self) {
        self.m_str = &[];
    }

    /// Get the size of the string.
    pub fn size(&self) -> i32 {
        self.m_str.len() as i32
    }

    /// `operator[]`
    pub fn at(&self, n: i32) -> u8 {
        self.m_str[n as usize]
    }

    pub fn empty(&self) -> bool {
        self.m_str.is_empty()
    }

    /// `operator ==`
    pub fn eq(&self, other: &CSeqDB_Substring) -> bool {
        self.m_str == other.m_str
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

    pub fn from_substring(n: &CSeqDB_Substring) -> Self {
        let mut m_value = string::new();
        n.get_string(&mut m_value);
        CSeqDB_BaseName { m_value }
    }

    pub fn get_base_name_s(&self) -> &string {
        &self.m_value
    }

    pub fn get_base_name_sub(&self) -> CSeqDB_Substring<'_> {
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

    pub fn get_file_name_sub(&self) -> CSeqDB_Substring<'_> {
        CSeqDB_Substring::from_string(&self.m_value)
    }

    pub fn assign(&mut self, sub: &CSeqDB_Substring) {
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

    pub fn from_substring(n: &CSeqDB_Substring) -> Self {
        let mut m_value = string::new();
        n.get_string(&mut m_value);
        CSeqDB_DirName { m_value }
    }

    pub fn get_dir_name_s(&self) -> &string {
        &self.m_value
    }

    pub fn get_dir_name_sub(&self) -> CSeqDB_Substring<'_> {
        CSeqDB_Substring::from_string(&self.m_value)
    }

    /// `operator =`
    pub fn assign_from(&mut self, other: &CSeqDB_DirName) {
        s_seq_db_quick_assign(&mut self.m_value, other.get_dir_name_s());
    }

    pub fn assign(&mut self, sub: &CSeqDB_Substring) {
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

    pub fn from_substring(bp: &CSeqDB_Substring) -> Self {
        let mut m_value = string::new();
        bp.get_string(&mut m_value);
        CSeqDB_BasePath { m_value }
    }

    pub fn from_dir_base_name(d: &CSeqDB_DirName, b: &CSeqDB_BaseName) -> Self {
        let mut m_value = string::new();
        seq_db_combine_path(&d.get_dir_name_sub(), &b.get_base_name_sub(), None, &mut m_value);
        CSeqDB_BasePath { m_value }
    }

    pub fn from_dir_base_path(d: &CSeqDB_DirName, b: &CSeqDB_BasePath) -> Self {
        let mut m_value = string::new();
        seq_db_combine_path(&d.get_dir_name_sub(), &b.get_base_path_sub(), None, &mut m_value);
        CSeqDB_BasePath { m_value }
    }

    pub fn find_dir_name(&self) -> CSeqDB_Substring<'_> {
        debug_assert!(self.valid());
        seq_db_remove_file_name(CSeqDB_Substring::from_string(&self.m_value))
    }

    pub fn find_base_name(&self) -> CSeqDB_Substring<'_> {
        debug_assert!(self.valid());
        seq_db_remove_dir_name(CSeqDB_Substring::from_string(&self.m_value))
    }

    pub fn get_base_path_s(&self) -> &string {
        &self.m_value
    }

    pub fn get_base_path_sub(&self) -> CSeqDB_Substring<'_> {
        CSeqDB_Substring::from_string(&self.m_value)
    }

    pub fn valid(&self) -> bool {
        !self.m_value.is_empty()
    }

    /// `operator =`
    pub fn assign_from(&mut self, other: &CSeqDB_BasePath) {
        s_seq_db_quick_assign(&mut self.m_value, other.get_base_path_s());
    }

    pub fn assign(&mut self, sub: &CSeqDB_Substring) {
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

    pub fn from_dir_file_sub(dir: &CSeqDB_Substring, file: &CSeqDB_Substring) -> Self {
        let mut m_value = string::new();
        seq_db_combine_path(dir, file, None, &mut m_value);
        CSeqDB_Path { m_value }
    }

    pub fn from_dir_file(dir: &CSeqDB_DirName, file: &CSeqDB_FileName) -> Self {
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

    pub fn from_dir_base_ext(d: &CSeqDB_DirName, b: &CSeqDB_BaseName, ext1: u8, ext2: u8, ext3: u8) -> Self {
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

    pub fn find_dir_name(&self) -> CSeqDB_Substring<'_> {
        debug_assert!(self.valid());
        seq_db_remove_file_name(CSeqDB_Substring::from_string(&self.m_value))
    }

    pub fn find_base_path(&self) -> CSeqDB_Substring<'_> {
        debug_assert!(self.valid());
        seq_db_remove_extn(CSeqDB_Substring::from_string(&self.m_value))
    }

    pub fn find_base_name(&self) -> CSeqDB_Substring<'_> {
        debug_assert!(self.valid());
        seq_db_remove_extn(seq_db_remove_dir_name(CSeqDB_Substring::from_string(&self.m_value)))
    }

    pub fn find_file_name(&self) -> CSeqDB_Substring<'_> {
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
    pub fn replace_filename(&mut self, dir_src: &CSeqDB_Path, fname: &CSeqDB_Substring) {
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
