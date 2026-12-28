//! Port of `src/algo/blast/core/blast_dynarray.c` and `src/algo/blast/core/blast_dynarray.h` (NCBI BLAST+ 2.17.0).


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
