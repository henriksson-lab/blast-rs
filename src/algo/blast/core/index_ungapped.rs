//! Port of `src/algo/blast/core/index_ungapped.c` and `src/algo/blast/core/index_ungapped.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::c_array::CArray;
use core::ptr::null_mut;

// ===== src/algo/blast/core/index_ungapped.h =====

/// How many keys are there in diagonal hash table.
pub const IR_HASH_SIZE: i32 = 4*1024;

/// Part of the hash table entry describing the diagonal.
pub type ir_diag_data = ir_diag_data_;

#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct ir_diag_data_ {
    /// Diagonal identifier.
    pub diag: u32,
    /// Right end (in the query) of
    /// the last seen seed on the diagonal.
    pub qend: u32,
}

/// Hash table entry.
pub type ir_hash_entry = ir_hash_entry_;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct ir_hash_entry_ {
    /// Diagonal information.
    pub diag_data: ir_diag_data,
    /// Next entry for the same hash key.
    pub next: *mut ir_hash_entry_,
}

impl Default for ir_hash_entry_ {
    fn default() -> Self {
        ir_hash_entry_ { diag_data: ir_diag_data::default(), next: null_mut() }
    }
}

/// Free memory block structure.
pub type ir_fp_entry = ir_fp_entry_;

#[repr(C)]
pub struct ir_fp_entry_ {
    /// Storage for hash table entries.
    pub entries: CArray<ir_hash_entry>,
    /// Next free memory block.
    pub next: Option<Box<ir_fp_entry_>>,
}

/// Hash table structure.
pub type ir_diag_hash = ir_diag_hash_;

#[repr(C)]
pub struct ir_diag_hash_ {
    /// Array of hash table entries
    /// (one per hash table key).
    pub entries: CArray<ir_hash_entry>,
    /// Pointer to the first free memory block.
    pub free_pool: Option<Box<ir_fp_entry>>,
    /// Start of the free list of hash table entries.
    pub free: *mut ir_hash_entry,
}

/// Compute diagonal identifier from subject and query offsets.
#[inline(always)]
pub fn IR_DIAG(qoff: u32, soff: u32) -> u32 {
    0x10000000u32.wrapping_add(soff).wrapping_sub(qoff)
}

/// Compute the hash key from a diagonal identifier.
#[inline(always)]
pub fn IR_KEY(diag: u32) -> u32 {
    diag % IR_HASH_SIZE as u32
}

/// Find a hash table entry for the given diagonal.
#[inline(always)]
pub unsafe fn IR_LOCATE(hash: *mut ir_diag_hash, diag: u32, key: u32) -> *mut ir_hash_entry {
    if (*(*hash).entries.raw().add(key as usize)).diag_data.qend == 0
        || diag == (*(*hash).entries.raw().add(key as usize)).diag_data.diag
    {
        (*hash).entries.raw().add(key as usize)
    } else {
        ir_locate(hash, diag, key)
    }
}

// ===== src/algo/blast/core/index_ungapped.c =====

pub const FP_ENTRY_SIZE: i32 = 1024*1024;

/// Free memory block constructor.
///
/// @return Pointer to a newly allocated free memory block.
pub fn ir_fp_entry_create() -> Box<ir_fp_entry> {
    let mut result = Box::new(ir_fp_entry { entries: CArray::with_defaults(FP_ENTRY_SIZE as usize), next: None });

    let entries = result.entries.as_mut_ptr();
    for (i, entry) in result.entries[..(FP_ENTRY_SIZE - 1) as usize].iter_mut().enumerate() {
        entry.next = entries.wrapping_add(i + 1);
    }

    result
}

pub fn ir_hash_create() -> Box<ir_diag_hash> {
    Box::new(ir_diag_hash { entries: CArray::with_defaults(IR_HASH_SIZE as usize), free: null_mut(), free_pool: None })
}

pub unsafe extern "C-unwind" fn ir_locate(hash: *mut ir_diag_hash, diag: u32, key: u32) -> *mut ir_hash_entry {
    let e: *mut ir_hash_entry = (*hash).entries.raw().add(key as usize);
    let mut ce: *mut ir_hash_entry = (*e).next;

    while !ce.is_null() {
        if (*ce).diag_data.diag == diag {
            let tmp: ir_diag_data = (*ce).diag_data;
            (*ce).diag_data = (*e).diag_data;
            (*e).diag_data = tmp;
            return e;
        }

        ce = (*ce).next;
    }

    if (*hash).free.is_null() {
        let mut fp = ir_fp_entry_create();
        fp.next = (*hash).free_pool.take();
        (*hash).free = fp.entries.raw();
        (*hash).free_pool = Some(fp);
    }

    ce = (*hash).free;
    (*hash).free = (*ce).next;
    (*ce).next = (*e).next;
    (*e).next = ce;
    (*ce).diag_data.diag = diag;
    ce
}
