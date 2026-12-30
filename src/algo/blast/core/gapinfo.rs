//! Port of `include/algo/blast/core/gapinfo.h` and `src/algo/blast/core/gapinfo.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, malloc, memcpy, realloc};
use crate::algo::blast::core::blast_def::sfree;

// ===== include/algo/blast/core/gapinfo.h =====

/// Operation types within the edit script
pub type EGapAlignOpType = u32;
/// Deletion: a gap in query
pub const eGapAlignDel: EGapAlignOpType = 0;
/// Frame shift deletion of two nucleotides
pub const eGapAlignDel2: EGapAlignOpType = 1;
/// Frame shift deletion of one nucleotide
pub const eGapAlignDel1: EGapAlignOpType = 2;
/// Substitution
pub const eGapAlignSub: EGapAlignOpType = 3;
/// Frame shift insertion of one nucleotide
pub const eGapAlignIns1: EGapAlignOpType = 4;
/// Frame shift insertion of two nucleotides
pub const eGapAlignIns2: EGapAlignOpType = 5;
/// Insertion: a gap in subject
pub const eGapAlignIns: EGapAlignOpType = 6;
/// Non-aligned region
pub const eGapAlignDecline: EGapAlignOpType = 7;
/// Invalid operation
pub const eGapAlignInvalid: EGapAlignOpType = 8;

/// Edit script: linked list of correspondencies between two sequences
#[repr(C)]
#[derive(Clone, Copy)]
pub struct GapEditScript {
    /// Array of type of operation
    pub op_type: *mut EGapAlignOpType,
    /// Array of number of operations
    pub num: *mut i32,
    /// Size of above arrays.
    pub size: i32,
}

/// A version of GapEditScript used to store initial results
/// from the gapped alignment routines
#[repr(C)]
#[derive(Clone, Copy)]
pub struct GapPrelimEditScript {
    /// Type of operation
    pub op_type: EGapAlignOpType,
    /// Number of operations
    pub num: i32,
}

/// Preliminary version of GapEditBlock, used directly by the low-
/// level dynamic programming routines
#[repr(C)]
#[derive(Clone, Copy)]
pub struct GapPrelimEditBlock {
    /// array of edit operations
    pub edit_ops: *mut GapPrelimEditScript,
    /// size of allocated array
    pub num_ops_allocated: i32,
    /// number of edit ops presently in use
    pub num_ops: i32,
    /// most recent operation added
    pub last_op: EGapAlignOpType,
}

/// Structure to keep memory for state structure.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct GapStateArrayStruct {
    /// length of the state_array.
    pub length: i32,
    /// how much of length is used.
    pub used: i32,
    /// array to be used.
    pub state_array: *mut u8,
    /// Next link in the list.
    pub next: *mut GapStateArrayStruct,
}

/// Free the gap state structure.
/// @param state_struct The state structure to free
/// @return Always NULL
pub unsafe extern "C-unwind" fn gap_state_free(mut state_struct: *mut GapStateArrayStruct) -> *mut GapStateArrayStruct {
    let mut next: *mut GapStateArrayStruct;

    while !state_struct.is_null() {
        next = (*state_struct).next;
        sfree!((*state_struct).state_array);
        sfree!(state_struct);
        state_struct = next;
    }

    null_mut()
}

/// Initialize the edit script structure.
///  @param size number of elements to allocate.
///  @return Pointer to the new edit script
pub unsafe extern "C-unwind" fn gap_edit_script_new(size: i32) -> *mut GapEditScript {
    let new: *mut GapEditScript;

    if size <= 0 {
        return null_mut();
    }

    new = calloc(1, size_of::<GapEditScript>()).cast();
    if !new.is_null() {
        (*new).size = size;
        (*new).op_type = calloc(size as usize, size_of::<EGapAlignOpType>()).cast();
        (*new).num = calloc(size as usize, size_of::<i32>()).cast();
    }
    new
}

/// Free edit script structure.
///  @param esp Pointer to the edit script [in]
///  @return NULL
pub unsafe extern "C-unwind" fn gap_edit_script_delete(mut old: *mut GapEditScript) -> *mut GapEditScript {
    if !old.is_null() {
        sfree!((*old).op_type);
        sfree!((*old).num);
        sfree!(old);
    }
    old
}

/// Duplicates the edit script structure.
///  @param old object to be duplicated [in]
///  @return Pointer to the new edit script
pub unsafe extern "C-unwind" fn gap_edit_script_dup(old: *const GapEditScript) -> *mut GapEditScript {
    let mut new: *mut GapEditScript = null_mut();
    if !old.is_null() {
        new = gap_edit_script_new((*old).size);
        if !new.is_null() {
            memcpy((*new).op_type.cast(), (*old).op_type.cast(), (*old).size as usize * size_of::<EGapAlignOpType>());
            memcpy((*new).num.cast(), (*old).num.cast(), (*old).size as usize * size_of::<i32>());
        }
    }
    new
}

/// Copies the portion of the GapEditScript specified by start and stop to a new one
/// the new one should already exist.
///  @param new_esp edit script to copy to [in|out]
///  @param offset starting element in new one to copy to [in]
///  @param old_esp edit script to copy from [in]
///  @param start first element to copy from (zero-offset) [in]
///  @param stop last element to copy [in]
///  @return 0 on success
pub unsafe extern "C-unwind" fn gap_edit_script_partial_copy(new: *mut GapEditScript, offset: i32, old: *const GapEditScript, start: i32, stop: i32) -> i16 {
    let size: i32 = 1 + stop - start;
    let mut new_index: i32;
    let mut old_index: i32;

    if old.is_null() || new.is_null() || stop - start + 1 > (*new).size {
        return -1;
    }

    old_index = start;
    new_index = offset;
    while new_index < size + offset {
        *(*new).num.offset(new_index as isize) = *(*old).num.offset(old_index as isize);
        *(*new).op_type.offset(new_index as isize) = *(*old).op_type.offset(old_index as isize);
        old_index += 1;
        new_index += 1;
    }

    0
}

/// Ensures that a preliminary edit script has enough memory allocated
///  to hold a given number of edit operations
///
///  @param edit_block The script to examine [in/modified]
///  @param total_ops Number of operations the script must support [in]
///  @return 0 if successful, nonzero otherwise
pub unsafe extern "C-unwind" fn s_gap_prelim_edit_block_realloc(edit_block: *mut GapPrelimEditBlock, total_ops: i32) -> i16 {
    if (*edit_block).num_ops_allocated <= total_ops {
        let new_size: i32 = total_ops * 2;
        let new_ops: *mut GapPrelimEditScript;

        new_ops = realloc((*edit_block).edit_ops.cast(), new_size as usize *
                                size_of::<GapPrelimEditScript>()).cast();
        if new_ops.is_null() {
            return -1;
        }

        (*edit_block).edit_ops = new_ops;
        (*edit_block).num_ops_allocated = new_size;
    }
    0
}

/// Add an edit operation to an edit script
///
/// @param edit_block The edit script to update [in/modified]
/// @param op_type The edit operation to add [in]
/// @param num_ops The number of operations of the specified type [in]
/// @return 0 on success, nonzero otherwise
pub unsafe extern "C-unwind" fn s_gap_prelim_edit_block_add_new(edit_block: *mut GapPrelimEditBlock, op_type: EGapAlignOpType, num_ops: i32) -> i16 {
    if s_gap_prelim_edit_block_realloc(edit_block, (*edit_block).num_ops + 2) != 0 {
        return -1;
    }

    debug_assert!(op_type != eGapAlignInvalid);

    (*edit_block).last_op = op_type;
    (*(*edit_block).edit_ops.offset((*edit_block).num_ops as isize)).op_type = op_type;
    (*(*edit_block).edit_ops.offset((*edit_block).num_ops as isize)).num = num_ops;
    (*edit_block).num_ops += 1;

    0
}

/// Add a new operation to a preliminary edit block, possibly combining
///  it with the last operation if the two operations are identical
///
///  @param edit_block The script to update [in/modified]
///  @param op_type The operation type to add [in]
///  @param num_ops The number of the specified type of operation to add [in]
pub unsafe extern "C-unwind" fn gap_prelim_edit_block_add(edit_block: *mut GapPrelimEditBlock, op_type: EGapAlignOpType, num_ops: i32) {
    if num_ops == 0 {
        return;
    }

    if (*edit_block).last_op == op_type {
        (*(*edit_block).edit_ops.offset((*edit_block).num_ops as isize - 1)).num += num_ops;
    } else {
        s_gap_prelim_edit_block_add_new(edit_block, op_type, num_ops);
    }
}

/// Allocates a preliminary edit block structure
///  @return Pointer to the allocated preliminary edit block
pub unsafe extern "C-unwind" fn gap_prelim_edit_block_new() -> *mut GapPrelimEditBlock {
    let edit_block: *mut GapPrelimEditBlock = malloc(size_of::<GapPrelimEditBlock>()).cast();
    if !edit_block.is_null() {
        (*edit_block).edit_ops = null_mut();
        (*edit_block).num_ops_allocated = 0;
        (*edit_block).num_ops = 0;
        (*edit_block).last_op = eGapAlignInvalid;
        s_gap_prelim_edit_block_realloc(edit_block, 100);
    }
    edit_block
}

/// Frees a preliminary edit block structure
///  @param edit_block The edit block to free [in]
///  @return Always NULL
pub unsafe extern "C-unwind" fn gap_prelim_edit_block_free(mut edit_block: *mut GapPrelimEditBlock) -> *mut GapPrelimEditBlock {
    if edit_block.is_null() {
        return null_mut();
    }

    sfree!((*edit_block).edit_ops);
    sfree!(edit_block);
    null_mut()
}

/// Reset a preliminary edit block without freeing it
/// @param edit_block The preliminary edit block to reset
pub unsafe extern "C-unwind" fn gap_prelim_edit_block_reset(edit_block: *mut GapPrelimEditBlock) {
    if !edit_block.is_null() {
        (*edit_block).num_ops = 0;
        (*edit_block).last_op = eGapAlignInvalid;
    }
}

/// Append one GapPrelimEditBlock to the end of the other.
/// @param edit_block1 First traceback block [in]
/// @param edit_block2 Second traceback block, to be appended at the end of
///                    the first.
pub unsafe extern "C-unwind" fn gap_prelim_edit_block_append(edit_block1: *mut GapPrelimEditBlock, edit_block2: *mut GapPrelimEditBlock) {
    let mut index: i32;
    let mut op: *mut GapPrelimEditScript;

    index = 0;
    op = (*edit_block2).edit_ops;
    while index < (*edit_block2).num_ops {
        gap_prelim_edit_block_add(edit_block1, (*op).op_type, (*op).num);
        index += 1;
        op = op.add(1);
    }
}
