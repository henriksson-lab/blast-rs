//! Port of `src/algo/blast/core/index_ungapped.c` and `src/algo/blast/core/index_ungapped.h` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, free};

// ===== src/algo/blast/core/index_ungapped.h =====

/// How many keys are there in diagonal hash table.
pub const IR_HASH_SIZE: i32 = 4*1024;

/// Part of the hash table entry describing the diagonal.
pub type ir_diag_data = ir_diag_data_;

#[repr(C)]
#[derive(Clone, Copy)]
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

/// Free memory block structure.
pub type ir_fp_entry = ir_fp_entry_;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct ir_fp_entry_ {
    /// Storage for hash table entries.
    pub entries: *mut ir_hash_entry,
    /// Next free memory block.
    pub next: *mut ir_fp_entry_,
}

/// Hash table structure.
pub type ir_diag_hash = ir_diag_hash_;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct ir_diag_hash_ {
    /// Array of hash table entries
    /// (one per hash table key).
    pub entries: *mut ir_hash_entry,
    /// Pointer to the first free memory block.
    pub free_pool: *mut ir_fp_entry,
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
    if (*(*hash).entries.add(key as usize)).diag_data.qend == 0
        || diag == (*(*hash).entries.add(key as usize)).diag_data.diag
    {
        (*hash).entries.add(key as usize)
    } else {
        ir_locate(hash, diag, key)
    }
}

// ===== src/algo/blast/core/index_ungapped.c =====

pub const FP_ENTRY_SIZE: i32 = 1024*1024;

/// Free memory block destructor.
///
/// @param e Pointer to the block being destroyed.
///
/// @return NULL.
pub unsafe extern "C-unwind" fn ir_fp_entry_destroy(mut e: *mut ir_fp_entry) -> *mut ir_fp_entry {
    if !e.is_null() {
        free((*e).entries.cast());
        free(e.cast());
        e = null_mut();
    }

    e
}

/// Free memory block constructor.
///
/// @return Pointer to a newly allocated free memory block.
pub unsafe extern "C-unwind" fn ir_fp_entry_create() -> *mut ir_fp_entry {
    let result: *mut ir_fp_entry = calloc(1, size_of::<ir_fp_entry>()).cast();

    if !result.is_null() {
        let entries: *mut ir_hash_entry = calloc(FP_ENTRY_SIZE as usize, size_of::<ir_hash_entry>()).cast();
        if entries.is_null() {
            return ir_fp_entry_destroy(result);
        }
        (*result).next = null_mut();
        (*result).entries = entries;

        {
            let mut i: usize = 0;
            while i < (FP_ENTRY_SIZE - 1) as usize {
                (*entries.add(i)).next = entries.add(i).add(1);
                i += 1;
            }
        }
    }

    result
}

pub unsafe extern "C-unwind" fn ir_hash_create() -> *mut ir_diag_hash {
    let mut result: *mut ir_diag_hash = null_mut();
    result = calloc(1, size_of::<ir_diag_hash>()).cast();

    if !result.is_null() {
        let entries: *mut ir_hash_entry = calloc(IR_HASH_SIZE as usize, size_of::<ir_hash_entry>()).cast();
        if entries.is_null() {
            return ir_hash_destroy(result);
        }
        (*result).entries = entries;
        (*result).free = null_mut();
        (*result).free_pool = null_mut();
    }

    result
}

pub unsafe extern "C-unwind" fn ir_hash_destroy(mut hash: *mut ir_diag_hash) -> *mut ir_diag_hash {
    if !hash.is_null() {
        let mut fpe: *mut ir_fp_entry = (*hash).free_pool;
        let mut fpn: *mut ir_fp_entry;

        while !fpe.is_null() {
            fpn = (*fpe).next;
            fpe = ir_fp_entry_destroy(fpe);
            fpe = fpn;
        }

        free((*hash).entries.cast());
        free(hash.cast());
        hash = null_mut();
    }

    hash
}

pub unsafe extern "C-unwind" fn ir_locate(hash: *mut ir_diag_hash, diag: u32, key: u32) -> *mut ir_hash_entry {
    let e: *mut ir_hash_entry = (*hash).entries.add(key as usize);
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
        let fp: *mut ir_fp_entry = ir_fp_entry_create();
        if fp.is_null() {
            return null_mut();
        }
        (*fp).next = (*hash).free_pool;
        (*hash).free_pool = fp;
        (*hash).free = (*fp).entries;
    }

    ce = (*hash).free;
    (*hash).free = (*ce).next;
    (*ce).next = (*e).next;
    (*e).next = ce;
    (*ce).diag_data.diag = diag;
    ce
}
