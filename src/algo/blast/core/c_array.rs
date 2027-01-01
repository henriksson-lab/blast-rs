//! Not in the original: arrays and structures that are owned, and that are pointers in memory as they are in C.
//!
//! Most structures of the core have arrays as a pointer, whose length is known from something else. The tests give the structures of both
//! sides to the same functions, so they have to remain the same in memory.

use core::alloc::Layout;
use core::ops::{Deref, DerefMut};
use core::ptr::{NonNull, null, null_mut};
use core::slice::{from_raw_parts, from_raw_parts_mut};
use std::alloc::{alloc, dealloc, handle_alloc_error};

/// An array that knows its length and is a pointer to the first element, as in C. Its length is in front of that.
#[repr(transparent)]
pub struct CArray<T: Copy>(NonNull<T>);

// SAFETY: it owns its elements
unsafe impl<T: Copy + Send> Send for CArray<T> {}
unsafe impl<T: Copy + Sync> Sync for CArray<T> {}

impl<T: Copy> CArray<T> {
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
            let array = CArray(elements);
            for i in 0..len {
                elements.add(i).write(element(i));
            }
            array
        }
    }

    /// `len` times the same
    pub fn new(element: T, len: usize) -> Self {
        Self::with(len, |_| element)
    }
}

impl<T: Copy> From<&[T]> for CArray<T> {
    fn from(elements: &[T]) -> Self {
        Self::with(elements.len(), |i| elements[i])
    }
}

impl<T: Copy> Clone for CArray<T> {
    fn clone(&self) -> Self {
        Self::from(&**self)
    }
}

impl<T: Copy> Deref for CArray<T> {
    type Target = [T];
    #[inline]
    fn deref(&self) -> &[T] {
        // SAFETY: with() wrote the length and as many elements
        unsafe { from_raw_parts(self.0.as_ptr(), self.0.cast::<usize>().sub(1).read_unaligned()) }
    }
}

impl<T: Copy> DerefMut for CArray<T> {
    #[inline]
    fn deref_mut(&mut self) -> &mut [T] {
        // SAFETY: as above
        unsafe { from_raw_parts_mut(self.0.as_ptr(), self.0.cast::<usize>().sub(1).read_unaligned()) }
    }
}

impl<T: Copy> Drop for CArray<T> {
    fn drop(&mut self) {
        let (layout, offset) = Self::layout(self.len());
        // SAFETY: with() allocated it so
        unsafe { dealloc(self.0.as_ptr().cast::<u8>().sub(offset), layout) }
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
