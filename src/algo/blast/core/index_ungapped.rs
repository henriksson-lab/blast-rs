//! Port of `src/algo/blast/core/index_ungapped.c` and `src/algo/blast/core/index_ungapped.h` (NCBI BLAST+ 2.17.0).

use core::num::NonZeroU32;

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
#[derive(Clone, Copy, Default)]
pub struct ir_hash_entry_ {
    /// Diagonal information.
    pub diag_data: ir_diag_data,
    /// Next entry for the same hash key.
    pub next: Option<NonZeroU32>,
}

/// Hash table structure.
pub type ir_diag_hash = ir_diag_hash_;

pub struct ir_diag_hash_ {
    /// Hash table entries: one per hash table key, and after them those that do not fit there.
    pub entries: Vec<ir_hash_entry>,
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
pub fn IR_LOCATE(hash: &mut ir_diag_hash, diag: u32, key: u32) -> &mut ir_hash_entry {
    let first = &hash.entries[key as usize].diag_data;
    if first.qend == 0 || diag == first.diag { &mut hash.entries[key as usize] } else { ir_locate(hash, diag, key) }
}

// ===== src/algo/blast/core/index_ungapped.c =====

pub fn ir_hash_create() -> Box<ir_diag_hash> {
    Box::new(ir_diag_hash { entries: vec![ir_hash_entry::default(); IR_HASH_SIZE as usize] })
}

pub fn ir_locate(hash: &mut ir_diag_hash, diag: u32, key: u32) -> &mut ir_hash_entry {
    let e = key as usize;
    let mut ce = hash.entries[e].next;

    while let Some(next) = ce {
        let next = next.get() as usize;
        if hash.entries[next].diag_data.diag == diag {
            let tmp: ir_diag_data = hash.entries[next].diag_data;
            hash.entries[next].diag_data = hash.entries[e].diag_data;
            hash.entries[e].diag_data = tmp;
            return &mut hash.entries[e];
        }

        ce = hash.entries[next].next;
    }

    let new = hash.entries.len();
    hash.entries.push(ir_hash_entry { diag_data: ir_diag_data { diag, qend: 0 }, next: hash.entries[e].next });
    hash.entries[e].next = NonZeroU32::new(new as u32);
    &mut hash.entries[new]
}
