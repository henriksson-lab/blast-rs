//! Not in the original: arrays, strings and structures that are owned, and that are pointers in memory as they are in C.
//!
//! Most structures of the core have arrays as a pointer, whose length is known from something else. The tests give the structures of both
//! sides to the same functions, so they have to remain the same in memory.

use core::any::Any;
use core::alloc::Layout;
use core::ffi::{CStr, c_char};
use core::marker::PhantomData;
use core::mem::{ManuallyDrop, take};
use crate::algo::blast::core::blast_def::BlastOffsetPair;
use core::ops::{Deref, DerefMut};
use core::ptr::{NonNull, drop_in_place, null, null_mut};
use std::ffi::CString;
use std::sync::Arc;
use core::slice::{from_raw_parts, from_raw_parts_mut};
use std::alloc::{alloc, alloc_zeroed, dealloc, handle_alloc_error};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::TSeqDBBuffer;

/// An array that knows its length and is a pointer to the first element, as in C. Its length is in front of that.
#[repr(transparent)]
pub struct CArray<T>(NonNull<T>);

// SAFETY: it owns its elements
unsafe impl<T: Send> Send for CArray<T> {}
unsafe impl<T: Sync> Sync for CArray<T> {}

impl<T> CArray<T> {
    /// The memory for `len` elements, and where they begin in it
    fn layout(len: usize) -> (Layout, usize) {
        Layout::array::<T>(len).and_then(|elements| Layout::new::<usize>().extend(elements)).expect("the array is too large")
    }

    fn with(len: usize, mut element: impl FnMut(usize) -> T) -> Self {
        let (layout, offset) = Self::layout(len);
        // SAFETY: the layout has a length, so its size isn't 0. There is room for that at the start and for the elements from `offset`.
        // The elements are aligned for T, and the length may not be right in front of them, so it is written as such
        unsafe {
            let Some(memory) = NonNull::new(alloc(layout)) else { handle_alloc_error(layout) };
            let elements = memory.add(offset).cast::<T>();
            elements.cast::<usize>().sub(1).write_unaligned(len);
            for i in 0..len {
                elements.add(i).write(element(i));
            }
            CArray(elements)
        }
    }
}

impl<T: Clone> CArray<T> {
    /// `len` times the same
    pub fn new(element: T, len: usize) -> Self {
        Self::with(len, |_| element.clone())
    }
}

impl<T> CArray<T> {
    /// Gives up the ownership, for structures that say elsewhere if an array is theirs.
    pub fn into_raw(self) -> *mut T {
        ManuallyDrop::new(self).0.as_ptr()
    }

    /// Where it begins, for structures that are read through raw pointers
    #[inline]
    pub fn raw(&self) -> *mut T {
        self.0.as_ptr()
    }

    /// # Safety
    /// `elements` is from `into_raw()`, and nothing else owns it.
    pub unsafe fn from_raw(elements: *mut T) -> Self {
        CArray(NonNull::new(elements).expect("an array isn't null"))
    }
}

/// Types that are valid, and owners of nothing, if all their bytes are 0
///
/// # Safety
/// They have to be that.
pub unsafe trait Zeros {}

// SAFETY: numbers, and structures of numbers
unsafe impl Zeros for u8 {}
unsafe impl Zeros for i32 {}
unsafe impl Zeros for u32 {}
unsafe impl Zeros for BlastOffsetPair {}
unsafe impl Zeros for i16 {}

impl<T: Zeros> CArray<T> {
    /// Zeros, which cost nothing where the system has them anyway. None if there isn't enough memory
    pub fn zeroed(len: usize) -> Option<Self> {
        let (layout, offset) = Self::layout(len);
        // SAFETY: as in with(). Zeros are values of T
        unsafe {
            let elements = NonNull::new(alloc_zeroed(layout))?.add(offset).cast::<T>();
            elements.cast::<usize>().sub(1).write_unaligned(len);
            Some(CArray(elements))
        }
    }
}

impl TSeqDBBuffer for CArray<u8> {
    fn with_zeros(length: usize) -> Option<Self> {
        Self::zeroed(length)
    }
}

impl<T: Default> CArray<T> {
    /// As realloc(), with defaults behind the elements there were
    pub fn grow(&mut self, len: usize) {
        *self = Self::with(len, |i| self.get_mut(i).map(take).unwrap_or_default());
    }

    /// As from calloc()
    pub fn with_defaults(len: usize) -> Self {
        Self::with(len, |_| T::default())
    }
}

impl<T: Clone> From<&[T]> for CArray<T> {
    fn from(elements: &[T]) -> Self {
        Self::with(elements.len(), |i| elements[i].clone())
    }
}

impl<T: Clone> Clone for CArray<T> {
    fn clone(&self) -> Self {
        Self::from(&**self)
    }
}

impl<T> Deref for CArray<T> {
    type Target = [T];
    #[inline]
    fn deref(&self) -> &[T] {
        // SAFETY: with() wrote the length and as many elements
        unsafe { from_raw_parts(self.0.as_ptr(), self.0.cast::<usize>().sub(1).read_unaligned()) }
    }
}

impl<T> DerefMut for CArray<T> {
    #[inline]
    fn deref_mut(&mut self) -> &mut [T] {
        // SAFETY: as above
        unsafe { from_raw_parts_mut(self.0.as_ptr(), self.0.cast::<usize>().sub(1).read_unaligned()) }
    }
}

impl<T> Drop for CArray<T> {
    fn drop(&mut self) {
        let (layout, offset) = Self::layout(self.len());
        // SAFETY: with() allocated it so, and nothing uses the elements any more
        unsafe {
            drop_in_place(&raw mut **self);
            dealloc(self.0.as_ptr().cast::<u8>().sub(offset), layout)
        }
    }
}

const _: () = assert!(size_of::<Option<CArray<i32>>>() == size_of::<*mut i32>());

/// For functions that take a pointer, which is null if there is nothing
pub fn ptr<T>(owner: &Option<Box<T>>) -> *const T {
    owner.as_deref().map_or(null(), core::ptr::from_ref)
}

/// As `ptr()`
pub fn ptr_mut<T>(owner: &mut Option<Box<T>>) -> *mut T {
    owner.as_deref_mut().map_or(null_mut(), core::ptr::from_mut)
}

/// To free what a `Box` gave away, where a function has to do that
///
/// # Safety
/// `p` is null or from `Box::into_raw()`, and nothing uses it any more.
pub unsafe fn free_box<T>(p: *mut T) {
    if !p.is_null() {
        drop(unsafe { Box::from_raw(p) });
    }
}

/// The same for what a `CArray` gave away, where the type of the elements depends on something
///
/// # Safety
/// `p` is null or from `CArray::<T>::into_raw()`, and nothing uses it any more.
pub unsafe fn free_array<T>(p: *mut T) {
    if !p.is_null() {
        drop(unsafe { CArray::from_raw(p) });
    }
}

/// The elements of an array from `CArray::into_raw()`, none if it's null
///
/// # Safety
/// It is one with elements of this type, and nothing changes it as long as the slice exists.
pub unsafe fn array_slice<'a, T>(p: *mut T) -> &'a [T] {
    if p.is_null() {
        return &[];
    }
    // Safety: it has the length of the array
    unsafe { from_raw_parts(p, p.cast::<usize>().sub(1).read_unaligned()) }
}

/// # Safety
/// As for `array_slice()`, and nothing else uses it meanwhile.
pub unsafe fn array_slice_mut<'a, T>(p: *mut T) -> &'a mut [T] {
    if p.is_null() {
        return &mut [];
    }
    // Safety: it has the length of the array
    unsafe { from_raw_parts_mut(p, p.cast::<usize>().sub(1).read_unaligned()) }
}

/// Where an array begins, null if there is none. For the loops that read tables through raw pointers
#[inline(always)]
pub fn array_ptr<T>(array: &Option<CArray<T>>) -> *mut T {
    array.as_ref().map_or(null_mut(), CArray::raw)
}

/// A string that is owned: `char*` in C, which is null where this is None. It is a `CString` that has the size of a pointer.
#[repr(transparent)]
pub struct CText(NonNull<c_char>);

// SAFETY: it owns its text
unsafe impl Send for CText {}
unsafe impl Sync for CText {}

impl CText {
    /// Up to the first 0, and no more than fits in a buffer of this size, as `snprintf()` writes it
    pub fn within(text: impl AsRef<[u8]>, size: usize) -> Self {
        let text = text.as_ref();
        text[..text.len().min(size - 1)].into()
    }

    pub fn as_text(&self) -> TextRef<'_> {
        TextRef::from(&**self)
    }
}

impl From<&CStr> for CText {
    fn from(text: &CStr) -> Self {
        CText(NonNull::new(text.to_owned().into_raw()).unwrap())
    }
}

/// Up to the first 0, if there is one
impl From<&[u8]> for CText {
    fn from(text: &[u8]) -> Self {
        let end = text.iter().position(|&c| c == 0).unwrap_or(text.len());
        CText(NonNull::new(CString::new(&text[..end]).unwrap().into_raw()).unwrap())
    }
}

impl Deref for CText {
    type Target = CStr;
    fn deref(&self) -> &CStr {
        // SAFETY: it has a string
        unsafe { CStr::from_ptr(self.0.as_ptr()) }
    }
}

impl Clone for CText {
    fn clone(&self) -> Self {
        Self::from(&**self)
    }
}

impl PartialEq for CText {
    fn eq(&self, other: &Self) -> bool {
        **self == **other
    }
}

impl Drop for CText {
    fn drop(&mut self) {
        // SAFETY: it comes from CString::into_raw(), and nobody changes the length
        drop(unsafe { CString::from_raw(self.0.as_ptr()) })
    }
}

/// A string of somebody else: `const char*` in C, which is null where this is None
#[repr(transparent)]
#[derive(Clone, Copy)]
pub struct TextRef<'a>(NonNull<c_char>, PhantomData<&'a CStr>);

impl<'a> TextRef<'a> {
    pub fn get(self) -> &'a CStr {
        // SAFETY: it is from a CStr, which exists that long
        unsafe { CStr::from_ptr(self.0.as_ptr()) }
    }

    /// What follows the first `flag` and blanks
    pub fn after(self, flag: &[u8]) -> Option<&'a CStr> {
        let text = self.get().to_bytes_with_nul();
        let at = text.windows(flag.len()).position(|x| x == flag)? + flag.len();
        let blanks = text[at..].iter().take_while(|&&c| c == b' ' || c == b'\t').count();
        CStr::from_bytes_with_nul(&text[at + blanks..]).ok()
    }

    /// `strcasecmp() == 0`
    pub fn is(self, name: &str) -> bool {
        self.get().to_bytes().eq_ignore_ascii_case(name.as_bytes())
    }
}

impl<'a> From<&'a CStr> for TextRef<'a> {
    fn from(text: &'a CStr) -> Self {
        TextRef(NonNull::from(text).cast(), PhantomData)
    }
}

const _: () = assert!(size_of::<Option<CText>>() == size_of::<*mut c_char>() && size_of::<Option<TextRef>>() == size_of::<*mut c_char>());

/// For functions that take a pointer
pub fn text_ptr(text: &Option<CText>) -> *const c_char {
    text.as_ref().map_or(null(), |t| t.as_ptr())
}

/// Types that are valid with any bytes
///
/// # Safety
/// The type has no padding, and no value that is not allowed.
pub unsafe trait Number {}
// SAFETY: they are numbers
unsafe impl Number for i32 {}
// SAFETY: as above
unsafe impl Number for u32 {}
// SAFETY: as above
unsafe impl Number for u8 {}

/// A part of an array that the parts share and free with the last one, or of memory that somebody else keeps, as a database does.
/// Empty, and without memory, by default.
pub struct Shared<T> {
    start: *const T,
    len: usize,
    /// What keeps the memory: an array, or a mapped file
    owner: Option<Arc<dyn Any + Send + Sync>>,
}

/// The residues of a sequence
pub type SeqBytes = Shared<u8>;

// SAFETY: nobody changes the elements as long as there is more than one part of them
unsafe impl<T: Send + Sync> Send for Shared<T> {}
unsafe impl<T: Send + Sync> Sync for Shared<T> {}

impl<T> Clone for Shared<T> {
    #[inline]
    fn clone(&self) -> Self {
        Shared { start: self.start, len: self.len, owner: self.owner.clone() }
    }
}

impl<T> Default for Shared<T> {
    #[inline]
    fn default() -> Self {
        Shared { start: null(), len: 0, owner: None }
    }
}

impl<T: Send + Sync + 'static> From<CArray<T>> for Shared<T> {
    fn from(bytes: CArray<T>) -> Self {
        Shared { start: bytes.raw(), len: bytes.len(), owner: Some(Arc::new(bytes)) }
    }
}

impl<T> Shared<T> {
    /// # Safety
    /// There are `len` elements, and nothing changes or frees them before this and all its parts are gone.
    #[inline]
    pub unsafe fn lent(start: *const T, len: usize) -> Self {
        Shared { start, len, owner: None }
    }

    /// The numbers in memory that `owner` keeps, as that of a mapped file. Incomplete ones at the end are left out.
    /// Nothing if the memory isn't aligned for them.
    pub fn of_bytes(owner: Arc<impl AsRef<[u8]> + Send + Sync + 'static>) -> Option<Self>
    where
        T: Number,
    {
        let bytes: &[u8] = (*owner).as_ref();
        // SAFETY: a `Number` can have any bytes
        let (before, numbers, _) = unsafe { bytes.align_to::<T>() };
        if !before.is_empty() {
            return None;
        }
        Some(Shared { start: numbers.as_ptr(), len: numbers.len(), owner: Some(owner.clone()) })
    }

    /// Groups of `N` elements. Incomplete ones at the end are left out.
    pub fn groups<const N: usize>(&self) -> Shared<[T; N]> {
        let (groups, _) = self.as_chunks::<N>();
        Shared { start: groups.as_ptr(), len: groups.len(), owner: self.owner.clone() }
    }

    /// Is there no memory, as in a null pointer?
    #[inline]
    pub fn is_null(&self) -> bool {
        self.start.is_null()
    }

    /// Is it of memory that somebody else keeps?
    #[inline]
    pub fn is_lent(&self) -> bool {
        !self.start.is_null() && self.owner.is_none()
    }

    /// What follows the first `offset` elements, which is nothing if there is no memory: the profiles of an RPS database have no sequence
    #[inline]
    pub fn after(&self, offset: usize) -> Self {
        if self.is_null() {
            return Self::default();
        }
        assert!(offset <= self.len, "a part is within its array");
        // SAFETY: that was checked
        Shared { start: unsafe { self.start.add(offset) }, len: self.len - offset, owner: self.owner.clone() }
    }

    /// The first `len` elements
    pub fn first(&self, len: usize) -> Self {
        assert!(len <= self.len, "a part is within its array");
        Shared { start: self.start, len, owner: self.owner.clone() }
    }

    /// As `after()`, without a share in the memory
    #[inline]
    pub fn part(&self, offset: usize) -> &[T] {
        if self.is_null() { &[] } else { &self[offset..] }
    }

    /// For the loops that read through raw pointers. Those of a part can also read the elements before it.
    #[inline(always)]
    pub fn as_ptr(&self) -> *const T {
        self.start
    }
}

impl<T> Deref for Shared<T> {
    type Target = [T];
    #[inline]
    fn deref(&self) -> &[T] {
        if self.start.is_null() {
            return &[];
        }
        // SAFETY: there are as many elements, of the owner or as lent() was promised
        unsafe { from_raw_parts(self.start, self.len) }
    }
}
