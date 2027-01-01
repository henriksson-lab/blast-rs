//! Not in the original: arrays, strings and structures that are owned, and that are pointers in memory as they are in C.
//!
//! Most structures of the core have arrays as a pointer, whose length is known from something else. The tests give the structures of both
//! sides to the same functions, so they have to remain the same in memory.

use core::alloc::Layout;
use core::ffi::{CStr, c_char};
use core::marker::PhantomData;
use core::ops::{Deref, DerefMut};
use core::ptr::{NonNull, drop_in_place, null, null_mut};
use core::slice::{from_raw_parts, from_raw_parts_mut};
use std::alloc::{alloc, dealloc, handle_alloc_error};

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

    fn with(len: usize, element: impl Fn(usize) -> T) -> Self {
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

impl<T: Default> CArray<T> {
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

/// A string that is owned: `char*` in C, which is null where this is None. It is allocated with malloc(), as in C.
#[repr(transparent)]
pub struct CText(NonNull<c_char>);

// SAFETY: it owns its text
unsafe impl Send for CText {}
unsafe impl Sync for CText {}

impl CText {
    /// # Safety
    /// `p` is null or a string from malloc(), which nothing else frees.
    pub unsafe fn from_raw(p: *mut c_char) -> Option<Self> {
        NonNull::new(p).map(CText)
    }

    pub fn as_text(&self) -> TextRef<'_> {
        TextRef::from(&**self)
    }
}

impl From<&CStr> for CText {
    fn from(text: &CStr) -> Self {
        // SAFETY: it copies a string
        let copy = unsafe { libc::strdup(text.as_ptr()) };
        CText(NonNull::new(copy).unwrap_or_else(|| handle_alloc_error(Layout::for_value(text))))
    }
}

/// Up to the first 0, if there is one
impl From<&[u8]> for CText {
    fn from(text: &[u8]) -> Self {
        // SAFETY: it copies no more than the text, and adds the 0
        let copy = unsafe { libc::strndup(text.as_ptr().cast(), text.len()) };
        CText(NonNull::new(copy).unwrap_or_else(|| handle_alloc_error(Layout::for_value(text))))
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
        // SAFETY: it comes from malloc()
        unsafe { libc::free(self.0.as_ptr().cast()) }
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
