//! Port of `src/algo/blast/core/index_ungapped.c` and `src/algo/blast/core/index_ungapped.h` (NCBI BLAST+ 2.17.0).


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
