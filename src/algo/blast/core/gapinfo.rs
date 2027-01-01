//! Port of `include/algo/blast/core/gapinfo.h` and `src/algo/blast/core/gapinfo.c` (NCBI BLAST+ 2.17.0).

use core::mem::offset_of;
use core::ptr::NonNull;
use core::slice::{from_raw_parts, from_raw_parts_mut};
use libc::{calloc, free, realloc};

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
///
/// It owns the two arrays. They are not `Vec`s so that the structure, and with it an HSP, is the same in memory as the
/// original's: the tests give both the same functions.
#[repr(C)]
pub struct GapEditScript {
    /// Array of type of operation
    op_type: NonNull<EGapAlignOpType>,
    /// Array of number of operations
    num: NonNull<i32>,
    /// Size of above arrays.
    size: i32,
}

// As in the original; tests/layout.rs can't see the fields.
const _: () = assert!(offset_of!(GapEditScript, op_type) == 0 && offset_of!(GapEditScript, num) == size_of::<usize>() && offset_of!(GapEditScript, size) == 2 * size_of::<usize>());

// SAFETY: nothing else has the arrays
unsafe impl Send for GapEditScript {}
// SAFETY: as above; they only change through `&mut`
unsafe impl Sync for GapEditScript {}

impl GapEditScript {
    fn with_size(size: i32) -> GapEditScript {
        // SAFETY: at least one element is asked for, and the memory is set to 0
        unsafe {
            let n = size.max(1) as usize;
            GapEditScript {
                op_type: NonNull::new(calloc(n, size_of::<EGapAlignOpType>()).cast()).expect("out of memory"),
                num: NonNull::new(calloc(n, size_of::<i32>()).cast()).expect("out of memory"),
                size,
            }
        }
    }

    pub fn size(&self) -> i32 {
        self.size
    }

    /// The type of each operation
    pub fn op_type(&self) -> &[EGapAlignOpType] {
        // SAFETY: both arrays have at least `size` elements, which were set to 0 or later to something else
        unsafe { from_raw_parts(self.op_type.as_ptr(), self.size as usize) }
    }

    /// The number of operations of each
    pub fn num(&self) -> &[i32] {
        // SAFETY: as above
        unsafe { from_raw_parts(self.num.as_ptr(), self.size as usize) }
    }

    pub fn num_mut(&mut self) -> &mut [i32] {
        self.arrays().1
    }

    /// Both arrays, `op_type` and `num`
    pub fn arrays(&mut self) -> (&mut [EGapAlignOpType], &mut [i32]) {
        // SAFETY: as above, and the arrays don't overlap
        unsafe { (from_raw_parts_mut(self.op_type.as_ptr(), self.size as usize), from_raw_parts_mut(self.num.as_ptr(), self.size as usize)) }
    }

    /// Leaves only the first `size` elements.
    pub fn truncate(&mut self, size: i32) {
        assert!((0..=self.size).contains(&size));
        self.size = size;
    }

    /// Leaves out the first `n` elements.
    pub fn remove_first(&mut self, n: i32) {
        let (op_type, num) = self.arrays();
        op_type.copy_within(n as usize.., 0);
        num.copy_within(n as usize.., 0);
        self.truncate(self.size - n);
    }

    /// Adds an element at the end.
    pub fn push(&mut self, op_type: EGapAlignOpType, num: i32) {
        let n = self.size as usize;
        // SAFETY: the arrays are from `calloc` or `realloc`, and have room for element n afterwards
        unsafe {
            self.op_type = NonNull::new(realloc(self.op_type.as_ptr().cast(), (n + 1) * size_of::<EGapAlignOpType>()).cast()).expect("out of memory");
            self.num = NonNull::new(realloc(self.num.as_ptr().cast(), (n + 1) * size_of::<i32>()).cast()).expect("out of memory");
            self.op_type.add(n).write(op_type);
            self.num.add(n).write(num);
        }
        self.size += 1;
    }

    /// Adds `num` operations at the end, to the last element if that has the same type.
    pub fn add(&mut self, op_type: EGapAlignOpType, num: i32) {
        let (ops, nums) = self.arrays();
        match (ops.last(), nums.last_mut()) {
            (Some(&last), Some(n)) if last == op_type => *n += num,
            _ => self.push(op_type, num),
        }
    }
}

impl Clone for GapEditScript {
    fn clone(&self) -> Self {
        let mut new = GapEditScript::with_size(self.size);
        let (op_type, num) = new.arrays();
        op_type.copy_from_slice(self.op_type());
        num.copy_from_slice(self.num());
        new
    }
}

impl Drop for GapEditScript {
    fn drop(&mut self) {
        // SAFETY: the arrays are from `calloc` or `realloc`, and this structure's alone
        unsafe {
            free(self.op_type.as_ptr().cast());
            free(self.num.as_ptr().cast());
        }
    }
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
#[derive(Clone)]
pub struct GapPrelimEditBlock {
    /// array of edit operations
    pub edit_ops: Vec<GapPrelimEditScript>,
    /// most recent operation added
    pub last_op: EGapAlignOpType,
}

impl Default for GapPrelimEditBlock {
    fn default() -> Self {
        GapPrelimEditBlock { edit_ops: Vec::new(), last_op: eGapAlignInvalid }
    }
}

/// Structure to keep memory for state structure.
#[derive(Clone)]
pub struct GapStateArrayStruct {
    /// how much of the array is used.
    pub used: i32,
    /// array to be used.
    pub state_array: Vec<u8>,
}

/// Initialize the edit script structure.
///  @param size number of elements to allocate.
///  @return Pointer to the new edit script
pub extern "C-unwind" fn gap_edit_script_new(size: i32) -> Option<Box<GapEditScript>> {
    if size <= 0 {
        return None;
    }

    Some(Box::new(GapEditScript::with_size(size)))
}

/// Duplicates the edit script structure.
///  @param old object to be duplicated [in]
///  @return Pointer to the new edit script
pub extern "C-unwind" fn gap_edit_script_dup(old: Option<&GapEditScript>) -> Option<Box<GapEditScript>> {
    let old = old?;
    let mut new = gap_edit_script_new(old.size)?;
    let (op_type, num) = new.arrays();
    op_type.copy_from_slice(old.op_type());
    num.copy_from_slice(old.num());
    Some(new)
}

/// Copies the portion of the GapEditScript specified by start and stop to a new one
/// the new one should already exist.
///  @param new_esp edit script to copy to [in|out]
///  @param offset starting element in new one to copy to [in]
///  @param old_esp edit script to copy from [in]
///  @param start first element to copy from (zero-offset) [in]
///  @param stop last element to copy [in]
///  @return 0 on success
pub extern "C-unwind" fn gap_edit_script_partial_copy(new: &mut GapEditScript, offset: i32, old: &GapEditScript, start: i32, stop: i32) -> i16 {
    let size: i32 = 1 + stop - start;

    if stop - start + 1 > new.size {
        return -1;
    }

    let (op_type, num) = new.arrays();
    let (to, from) = (offset as usize..(offset + size) as usize, start as usize..(start + size) as usize);
    num[to.clone()].copy_from_slice(&old.num()[from.clone()]);
    op_type[to].copy_from_slice(&old.op_type()[from]);

    0
}

/// Add a new operation to a preliminary edit block, possibly combining
///  it with the last operation if the two operations are identical
///
///  @param edit_block The script to update [in/modified]
///  @param op_type The operation type to add [in]
///  @param num_ops The number of the specified type of operation to add [in]
#[inline]
pub fn gap_prelim_edit_block_add(edit_block: &mut GapPrelimEditBlock, op_type: EGapAlignOpType, num_ops: i32) {
    if num_ops == 0 {
        return;
    }

    if edit_block.last_op == op_type && let Some(last) = edit_block.edit_ops.last_mut() {
        last.num += num_ops;
    } else {
        debug_assert!(op_type != eGapAlignInvalid);

        edit_block.last_op = op_type;
        edit_block.edit_ops.push(GapPrelimEditScript { op_type, num: num_ops });
    }
}

/// Reset a preliminary edit block without freeing it
/// @param edit_block The preliminary edit block to reset
pub fn gap_prelim_edit_block_reset(edit_block: &mut GapPrelimEditBlock) {
    edit_block.edit_ops.clear();
    edit_block.last_op = eGapAlignInvalid;
}

/// Append one GapPrelimEditBlock to the end of the other.
/// @param edit_block1 First traceback block [in]
/// @param edit_block2 Second traceback block, to be appended at the end of
///                    the first.
pub fn gap_prelim_edit_block_append(edit_block1: &mut GapPrelimEditBlock, edit_block2: &GapPrelimEditBlock) {
    for op in &edit_block2.edit_ops {
        gap_prelim_edit_block_add(edit_block1, op.op_type, op.num);
    }
}
