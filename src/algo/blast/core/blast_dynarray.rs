//! Port of `src/algo/blast/core/blast_dynarray.c` and `src/algo/blast/core/blast_dynarray.h` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, memcpy, qsort, realloc};
use crate::algo::blast::core::blast_def::{BLAST_CMP, GENCODE_STRLEN, sfree};
use crate::algo::blast::core::blast_message::{BLASTERR_INVALIDPARAM, BLASTERR_MEMORY};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, TRUE, blast_mem_dup};

// ===== src/algo/blast/core/blast_dynarray.h =====

/// Data structure to maintain a dynamically allocated array of Uint4
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SDynamicUint4Array {
    /// number of elements used in this array
    pub num_used: u32,
    /// size of array below
    pub num_allocated: u32,
    /// array of Uint4
    pub data: *mut u32,
}

/// Initial number of elements allocated
pub const INIT_NUM_ELEMENTS: i32 = 8;

/// Data structure to maintain a dynamically allocated array of Int4
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SDynamicInt4Array {
    /// number of elements used in this array
    pub num_used: u32,
    /// size of array below
    pub num_allocated: u32,
    /// array of Int4
    pub data: *mut i32,
}

/// Elements of the SDynamicSGenCodeNodeArray dynamic array
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SGenCodeNode {
    /// Genetic code id
    pub gc_id: u32,
    /// Genetic code string
    pub gc_str: *mut u8,
}

/// Initial number of elements allocated, based on the fact that there are only
/// a handful of genetic codes available in the NCBI toolkits
pub const INIT_NUM_GEN_CODES: i32 = 30;

/// Data structure to maintain a dynamically allocated array of SGenCodeNode
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SDynamicSGenCodeNodeArray {
    /// number of elements used in this array
    pub num_used: u32,
    /// size of array below
    pub num_allocated: u32,
    /// array of SGenCodeNode
    pub data: *mut SGenCodeNode,
}

// ===== src/algo/blast/core/blast_dynarray.c =====

/// factor by which these arrays are resized
pub const kResizeFactor: usize = 2;

/// Deallocates a dynamic array structure
/// @param arr data structure to free [in]
/// @return NULL

pub unsafe extern "C-unwind" fn dynamic_uint4_array_free(mut arr: *mut SDynamicUint4Array) -> *mut SDynamicUint4Array {
    if arr.is_null() {
        return null_mut();
    }
    if !(*arr).data.is_null() {
        sfree!((*arr).data);
    }
    sfree!(arr);
    null_mut()
}

/// Allocate a dynamic array of Uint4 with the initial size of
/// INIT_NUM_ELEMENTS
/// @return NULL if out of memory otherwise, newly allocated structure
pub unsafe extern "C-unwind" fn dynamic_uint4_array_new() -> *mut SDynamicUint4Array {
    dynamic_uint4_array_new_ex(INIT_NUM_ELEMENTS as u32)
}

/// Allocate a dynamic array of Uint4 with an initial size of specified as an
/// argument to the function
/// @param init_num_elements Number of elements initially allocated [in]
/// @return NULL if out of memory otherwise, newly allocated structure
pub unsafe extern "C-unwind" fn dynamic_uint4_array_new_ex(init_num_elements: u32) -> *mut SDynamicUint4Array {
    let retval: *mut SDynamicUint4Array =
        calloc(1, size_of::<SDynamicUint4Array>()).cast();
    if retval.is_null() {
        return null_mut();
    }
    (*retval).data = calloc(init_num_elements as usize, size_of::<u32>()).cast();
    if (*retval).data.is_null() {
        return dynamic_uint4_array_free(retval);
    }
    (*retval).num_allocated = init_num_elements;

    retval
}

/// Grow a dynamic array of Uint4 elements
/// @param arr Structure of array data [in][out]
/// @return zero on success
pub unsafe extern "C-unwind" fn s_dynamic_uint4_array_realloc_if_necessary(arr: *mut SDynamicUint4Array) -> i16 {
    debug_assert!(!arr.is_null());

    if (*arr).num_used + 1 > (*arr).num_allocated {
        /* we need more room for elements */
        let reallocation: *mut u32 = realloc((*arr).data.cast(),
                     kResizeFactor * (*arr).num_allocated as usize * size_of::<u32>()).cast();
        if reallocation.is_null() {
            return BLASTERR_MEMORY as i16;
        }
        (*arr).data = reallocation;
        (*arr).num_allocated = ((*arr).num_allocated as usize * kResizeFactor) as u32;
    }
    0
}

/// Append a Uint4 to the dynamic array structure
/// @param arr data structure to manipulate [in]
/// @param element element to add [in]
/// @return 0 on success or BLASTERR_MEMORY if memory reallocation was needed
/// and this failed
pub unsafe extern "C-unwind" fn dynamic_uint4_array_append(arr: *mut SDynamicUint4Array, element: u32) -> i16 {
    let mut retval: i16 = 0;
    debug_assert!(!arr.is_null());

    retval = s_dynamic_uint4_array_realloc_if_necessary(arr);
    if retval != 0 {
        return retval;
    }
    *(*arr).data.add((*arr).num_used as usize) = element;
    (*arr).num_used += 1;
    retval
}

/// Make a deep copy of the src dynamic array
/// @param src data structure to duplicate [in]
/// @return newly allocated data structure or NULL if out of memory
pub unsafe extern "C-unwind" fn dynamic_uint4_array_dup(src: *const SDynamicUint4Array) -> *mut SDynamicUint4Array {
    let mut retval: *mut SDynamicUint4Array = null_mut();

    if src.is_null() {
        return retval;
    }

    retval = dynamic_uint4_array_new_ex((*src).num_allocated);
    /* as in C, num_used is not copied */
    memcpy((*retval).data.cast(), (*src).data.cast(),
           size_of::<u32>() * (*src).num_used as usize);
    retval
}

/// Make a shallow copy of the src dynamic array into the dest dynamic array
/// @param dest data structure to copy to. Its contents will be overwritten and
/// memory might be allocated if necessary [in|out]
/// @param src data structure to copy from [in]
/// @return newly allocated data structure or NULL if out of memory
pub unsafe extern "C-unwind" fn dynamic_uint4_array_copy(dest: *mut SDynamicUint4Array, src: *const SDynamicUint4Array) -> i32 {
    let mut i: u32 = 0; /* index into arrays */

    if (*dest).num_allocated < (*src).num_allocated {
        /* we need more room for elements */
        let reallocation: *mut u32 = realloc((*dest).data.cast(),
                                     (*src).num_allocated as usize * size_of::<u32>()).cast();
        if reallocation.is_null() {
            return BLASTERR_MEMORY;
        }
        (*dest).data = reallocation;
        (*dest).num_allocated = (*src).num_allocated;
    }

    while i < (*src).num_used {
        *(*dest).data.add(i as usize) = *(*src).data.add(i as usize);
        i += 1;
    }
    (*dest).num_used = (*src).num_used;
    0
}

/// Compares dynamic arrays a and b for equality of its contents
/// @param a dynamic array to compare [in]
/// @param b dynamic array to compare [in]
/// @return TRUE if equal, FALSE otherwise
pub unsafe extern "C-unwind" fn dynamic_uint4_array_are_equal(a: *const SDynamicUint4Array, b: *const SDynamicUint4Array) -> Boolean {
    let mut i: u32 = 0; /* index into arrays */

    if (*a).num_used != (*b).num_used {
        return FALSE;
    }

    while i < (*a).num_used {
        if *(*a).data.add(i as usize) != *(*b).data.add(i as usize) {
            return FALSE;
        }
        i += 1;
    }

    TRUE
}

/// Deallocates a dynamic array structure
/// @param arr data structure to free [in]
/// @return NULL
pub unsafe extern "C-unwind" fn dynamic_int4_array_free(mut arr: *mut SDynamicInt4Array) -> *mut SDynamicInt4Array {
    if arr.is_null() {
        return null_mut();
    }
    if !(*arr).data.is_null() {
        sfree!((*arr).data);
    }
    sfree!(arr);
    null_mut()
}

/// Allocate a dynamic array of Int4 with the initial size of
/// INIT_NUM_ELEMENTS
/// @return NULL if out of memory otherwise, newly allocated structure
pub unsafe extern "C-unwind" fn dynamic_int4_array_new() -> *mut SDynamicInt4Array {
    let retval: *mut SDynamicInt4Array =
        calloc(1, size_of::<SDynamicInt4Array>()).cast();
    if retval.is_null() {
        return null_mut();
    }
    (*retval).data = calloc(INIT_NUM_ELEMENTS as usize, size_of::<i32>()).cast();
    if (*retval).data.is_null() {
        return dynamic_int4_array_free(retval);
    }
    (*retval).num_allocated = INIT_NUM_ELEMENTS as u32;

    retval
}

/// Grow a dynamic array of Int4 elements
/// @param arr Structure of array data [in][out]
/// @return zero on success
pub unsafe extern "C-unwind" fn s_dynamic_int4_array_realloc_if_necessary(arr: *mut SDynamicInt4Array) -> i16 {
    debug_assert!(!arr.is_null());

    if (*arr).num_used + 1 > (*arr).num_allocated {
        /* we need more room for elements */
        let reallocation: *mut i32 = realloc((*arr).data.cast(),
                     kResizeFactor * (*arr).num_allocated as usize * size_of::<i32>()).cast();
        if reallocation.is_null() {
            return BLASTERR_MEMORY as i16;
        }
        (*arr).data = reallocation;
        (*arr).num_allocated = ((*arr).num_allocated as usize * kResizeFactor) as u32;
    }
    0
}

/// Append a Int4 to the dynamic array structure
/// @param arr data structure to manipulate [in]
/// @param element element to add [in]
/// @return 0 on success or BLASTERR_MEMORY if memory reallocation was needed
/// and this failed
pub unsafe extern "C-unwind" fn dynamic_int4_array_append(arr: *mut SDynamicInt4Array, element: i32) -> i16 {
    let mut retval: i16 = 0;
    debug_assert!(!arr.is_null());

    retval = s_dynamic_int4_array_realloc_if_necessary(arr);
    if retval != 0 {
        return retval;
    }
    *(*arr).data.add((*arr).num_used as usize) = element;
    (*arr).num_used += 1;
    retval
}

/// Deallocates a dynamic array structure
/// @param arr data structure to free [in]
/// @return NULL
pub unsafe extern "C-unwind" fn dynamic_s_gen_code_node_array_free(mut arr: *mut SDynamicSGenCodeNodeArray) -> *mut SDynamicSGenCodeNodeArray {
    if arr.is_null() {
        return null_mut();
    }
    if !(*arr).data.is_null() {
        let mut i: u32 = 0;
        while i < (*arr).num_used {
            sfree!((*(*arr).data.add(i as usize)).gc_str);
            i += 1;
        }
        sfree!((*arr).data);
    }
    sfree!(arr);
    null_mut()
}

/// Allocate a dynamic array of SGenCodeNode with the initial size of
/// INIT_NUM_ELEMENTS
/// @return NULL if out of memory otherwise, newly allocated structure
pub unsafe extern "C-unwind" fn dynamic_s_gen_code_node_array_new() -> *mut SDynamicSGenCodeNodeArray {
    let retval: *mut SDynamicSGenCodeNodeArray =
        calloc(1, size_of::<SDynamicSGenCodeNodeArray>()).cast();
    if retval.is_null() {
        return null_mut();
    }
    (*retval).data = calloc(INIT_NUM_GEN_CODES as usize, size_of::<SGenCodeNode>()).cast();
    if (*retval).data.is_null() {
        return dynamic_s_gen_code_node_array_free(retval);
    }
    (*retval).num_allocated = INIT_NUM_GEN_CODES as u32;

    retval
}

/// Grow a dynamic array of SGenCodeNode elements
/// @param arr Structure of array data [in][out]
/// @return zero on success
pub unsafe extern "C-unwind" fn s_dynamic_s_gen_code_node_array_realloc_if_necessary(arr: *mut SDynamicSGenCodeNodeArray) -> i16 {
    debug_assert!(!arr.is_null());

    if (*arr).num_used + 1 > (*arr).num_allocated {
        /* we need more room for elements */
        let reallocation: *mut SGenCodeNode = realloc((*arr).data.cast(),
                     kResizeFactor * (*arr).num_allocated as usize * size_of::<SGenCodeNode>()).cast();
        if reallocation.is_null() {
            return BLASTERR_MEMORY as i16;
        }
        (*arr).data = reallocation;
        (*arr).num_allocated = ((*arr).num_allocated as usize * kResizeFactor) as u32;
    }
    0
}

/// Determine if the array is sorted
/// @param arr array to examine [in]
pub unsafe extern "C-unwind" fn s_dynamic_s_gen_code_node_array_is_sorted(arr: *const SDynamicSGenCodeNodeArray) -> Boolean {
    let mut index: i32;

    if arr.is_null() || (*arr).num_used <= 1 {
        return TRUE;
    }

    index = (*arr).num_used as i32 - 1;
    while index > 0 {
        if (*(*arr).data.offset(index as isize)).gc_id < (*(*arr).data.offset(index as isize - 1)).gc_id {
            return FALSE;
        }
        index -= 1;
    }
    TRUE
}

/// Compare function for sorting SGenCodeNode elements
/// @param a first element to compare [in]
/// @param b second element to compare [in]
pub unsafe extern "C" fn s_s_gen_code_node_compare(a: *const c_void, b: *const c_void) -> i32 {
    let ptr1: *mut SGenCodeNode = a as *mut SGenCodeNode;
    let ptr2: *mut SGenCodeNode = b as *mut SGenCodeNode;
    BLAST_CMP((*ptr1).gc_id, (*ptr2).gc_id)
}

/// Sort the dynamic array structure
/// @note this function should be called prior to invoking
/// DynamicSGenCodeNodeArray_Find
/// @param arr data structure to manipulate [in]
pub unsafe extern "C-unwind" fn s_dynamic_s_gen_code_node_array_sort(arr: *mut SDynamicSGenCodeNodeArray) {
    if arr.is_null() || (*arr).num_used <= 1 {
        return;
    }

    if s_dynamic_s_gen_code_node_array_is_sorted(arr) == 0 {
        qsort((*arr).data.cast(), (*arr).num_used as usize, size_of::<SGenCodeNode>(),
              Some(s_s_gen_code_node_compare));
    }
}

/// Append a SGenCodeNode to the dynamic array structure
/// @note No duplicate elements will be inserted
/// @param arr data structure to manipulate [in]
/// @param element element to add [in]
/// @return 0 on success or BLASTERR_MEMORY if memory reallocation was needed
/// and this failed, or BLASTERR_INVALIDPARAM if the genetic string field of the
/// element is NULL.
pub unsafe extern "C-unwind" fn dynamic_s_gen_code_node_array_append(arr: *mut SDynamicSGenCodeNodeArray, element: SGenCodeNode) -> i16 {
    let mut retval: i16 = 0;
    debug_assert!(!arr.is_null());

    if element.gc_str.is_null() {
        return BLASTERR_INVALIDPARAM as i16;
    }

    if !dynamic_s_gen_code_node_array_find(arr, element.gc_id).is_null() {
        return retval;
    }

    retval = s_dynamic_s_gen_code_node_array_realloc_if_necessary(arr);
    if retval != 0 {
        return retval;
    }
    (*(*arr).data.add((*arr).num_used as usize)).gc_str =
        blast_mem_dup(element.gc_str.cast(), GENCODE_STRLEN as usize).cast();
    if (*(*arr).data.add((*arr).num_used as usize)).gc_str.is_null() {
        return BLASTERR_MEMORY as i16;
    }
    (*(*arr).data.add((*arr).num_used as usize)).gc_id = element.gc_id;
    (*arr).num_used += 1;
    s_dynamic_s_gen_code_node_array_sort(arr);
    retval
}

/// Perform a binary search for the element containing gen_code_id
/// @param arr dynamic array to search [in]
/// @param gen_code_id genetic code to find [in]
/// @return index where the genetic code was found
pub unsafe extern "C-unwind" fn s_dynamic_s_gen_code_node_array_bin_search(arr: *const SDynamicSGenCodeNodeArray, gen_code_id: u32) -> i32 {
    let mut m: i32 = 0;
    let mut b: i32 = 0;
    let mut e: i32 = 0;
    let mut size: i32 = 0;

    size = (*arr).num_used as i32;
    b = 0;
    e = size;
    while b < e - 1 {
        m = (b + e) / 2;
        if (*(*arr).data.offset(m as isize)).gc_id > gen_code_id {
            e = m;
        } else {
            b = m;
        }
    }
    b
}

/// Searches the dynamic array for any element that matches the requested
/// genetic code id
/// @param arr dynamic array to search [in]
/// @param gen_code_id genetic code id to search [in]
/// @return genetic code string (owned by this structure) or NULL if not found
pub unsafe extern "C-unwind" fn dynamic_s_gen_code_node_array_find(arr: *const SDynamicSGenCodeNodeArray, gen_code_id: u32) -> *mut u8 {
    let index: u32 = s_dynamic_s_gen_code_node_array_bin_search(arr, gen_code_id) as u32;
    if index < (*arr).num_used && (*(*arr).data.add(index as usize)).gc_id == gen_code_id {
        return (*(*arr).data.add(index as usize)).gc_str;
    }
    null_mut()
}
