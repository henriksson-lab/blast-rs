//! Port of `include/algo/blast/core/blast_lookup.h` and `src/algo/blast/core/blast_lookup.c` (NCBI BLAST+ 2.17.0).


// ===== include/algo/blast/core/blast_lookup.h =====

/// number of BYTES in 'native' type.
pub const PV_ARRAY_BYTES: i32 = 4;

/// bits-to-shift from lookup_index to pv_array index.
pub const PV_ARRAY_BTS: i32 = 5;

/// amount to mask off.
pub const PV_ARRAY_MASK: i32 = 31;

/// Thin backbone cell for nucleotide lookup table with hashed words
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BackboneCell {
    pub word: u32,
    pub offset: i32,
    pub num_offsets: i32,
    pub next: *mut BackboneCell,
}

/// Hash function type for the lookup table
pub type TNaLookupHashFunction = Option<unsafe extern "C" fn(*mut u8, u32) -> u32>;
