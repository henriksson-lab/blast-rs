//! Port of `include/algo/blast/core/ncbi_std.h` and `src/algo/blast/core/ncbi_std.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, malloc, memcpy, strdup};
use crate::algo::blast::core::blast_def::sfree;
use core::ffi::{c_char, c_void};

// ===== include/algo/blast/core/ncbi_std.h =====

/// bool replacment for C
pub type Boolean = u8;

/// bool replacment for C indicating true.
pub const TRUE: Boolean = 1;

/// bool replacment for C indicating false.
pub const FALSE: Boolean = 0;

/// returns smaller of a and b.
#[inline(always)]
pub fn MIN<T: PartialOrd>(a: T, b: T) -> T {
    if a > b { b } else { a }
}

/// returns larger of a and b.
#[inline(always)]
pub fn MAX<T: PartialOrd>(a: T, b: T) -> T {
    if a >= b { a } else { b }
}

/// returns absolute value of a (|a|)
#[inline(always)]
pub fn ABS<T: PartialOrd + Default + core::ops::Neg<Output = T>>(a: T) -> T {
    if a >= T::default() { a } else { -a }
}

/// 1 for positive a, -1 for negative, 0 for zero.
#[inline(always)]
pub fn SIGN<T: PartialOrd + Default>(a: T) -> i32 {
    if a > T::default() { 1 } else if a < T::default() { -1 } else { 0 }
}

/// largest number represented by unsigned int.
pub const UINT4_MAX: u32 = 4294967295;

/// largest nubmer represented by signed int
pub const INT4_MAX: i32 = 2147483647;

/// Smallest (most negative) number represented by signed int
pub const INT4_MIN: i32 = -2147483647-1;

/// natural log of 2.
pub const NCBIMATH_LN2: f64 = 0.69314718055994530941723212145818;

/// largest number represented by signed (two byte) short
pub const INT2_MAX: i32 = 32767;

/// smallest (most negative) number represented by signed (two byte) short
pub const INT2_MIN: i32 = -32768;

/// largest number represented by signed short (one byte)
pub const INT1_MAX: i32 = 127;

/// smallest (most negative) number represented by signed short (one byte)
pub const INT1_MIN: i32 = -128;

/// terminating byte of a char* string.
pub const NULLB: c_char = 0;

/// A generic linked list node structure
#[repr(C)]
#[derive(Clone, Copy)]
pub struct ListNode {
    /// to pick a choice
    pub choice: u8,
    /// attached data
    pub ptr: *mut c_void,
    /// next in linked list
    pub next: *mut ListNode,
}

pub unsafe extern "C-unwind" fn blast_mem_dup(orig: *const c_void, size: usize) -> *mut c_void {
    let copy: *mut c_void;

    if orig.is_null() || size == 0 {
        return null_mut();
    }

    copy = malloc(size);
    if copy.is_null() {
        return null_mut();
    }

    memcpy(copy, orig, size);
    copy
}

///   ListNodeNew(vnp)
///      adds after last node in list if vnp not NULL
pub unsafe extern "C-unwind" fn list_node_new(mut vnp: *mut ListNode) -> *mut ListNode {
    let newnode: *mut ListNode;

    newnode = calloc(1, size_of::<ListNode>()).cast();
    if !vnp.is_null() {
        while !(*vnp).next.is_null() {
            vnp = (*vnp).next;
        }
        (*vnp).next = newnode;
    }
    newnode
}

///   ListNodeAdd(head)
///      adds after last node in list if *head not NULL
///      If *head is NULL, sets it to the new ListNode
///      returns pointer to the NEW node added
pub unsafe extern "C-unwind" fn list_node_add(head: *mut *mut ListNode) -> *mut ListNode {
    let newnode: *mut ListNode;

    if !head.is_null() {
        newnode = list_node_new(*head);
        if (*head).is_null() {
            *head = newnode;
        }
    } else {
        newnode = list_node_new(null_mut());
    }

    newnode
}

/// ListNodeAddPointer (head, choice, value)
///      adds like ListNodeAdd()
///      sets newnode->choice = choice (if choice does not matter, use 0)
///      sets newnode->ptr = value
pub unsafe extern "C-unwind" fn list_node_add_pointer(head: *mut *mut ListNode, choice: u8, value: *mut c_void) -> *mut ListNode {
    let newnode: *mut ListNode;

    newnode = list_node_add(head);
    if !newnode.is_null() {
        (*newnode).choice = choice;
        (*newnode).ptr = value;
    }

    newnode
}

///   ListNodeCopyStr (head, choice, str)
///      adds like ListNodeAdd()
///      sets newnode->choice = choice (if choice does not matter, use 0)
///      sets newnode->ptr = str
///         makes a COPY of str
///      if str == NULL, does not add a ListNode
pub unsafe extern "C-unwind" fn list_node_copy_str(head: *mut *mut ListNode, choice: u8, str: *const c_char) -> *mut ListNode {
    let newnode: *mut ListNode;

    if str.is_null() {
        return null_mut();
    }

    newnode = list_node_add(head);
    if !newnode.is_null() {
        (*newnode).choice = choice;
        (*newnode).ptr = strdup(str).cast();
    }

    newnode
}

///   ListNodeFree(vnp)
///   	frees whole chain of ListNodes
///       Does NOT free associated data pointers
///           see ListNodeFreeData()
pub unsafe extern "C-unwind" fn list_node_free(mut vnp: *mut ListNode) -> *mut ListNode {
    let mut next: *mut ListNode;

    while !vnp.is_null() {
        next = (*vnp).next;
        sfree!(vnp);
        vnp = next;
    }
    null_mut()
}

///   ListNodeFreeData(vnp)
///   	frees whole chain of ListNodes
///       frees associated data pointers - BEWARE of this if these are not
///           allocated single memory block structures.
pub unsafe extern "C-unwind" fn list_node_free_data(mut vnp: *mut ListNode) -> *mut ListNode {
    let mut next: *mut ListNode;

    while !vnp.is_null() {
        sfree!((*vnp).ptr);
        next = (*vnp).next;
        sfree!(vnp);
        vnp = next;
    }
    null_mut()
}
