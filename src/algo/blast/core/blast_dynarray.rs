//! Port of `src/algo/blast/core/blast_dynarray.c` and `src/algo/blast/core/blast_dynarray.h` (NCBI BLAST+ 2.17.0).
//! The dynamically allocated arrays of the original are `Vec`s.

use crate::algo::blast::core::blast_def::GENCODE_STRLEN;

// ===== src/algo/blast/core/blast_dynarray.h =====

/// Data structure to maintain a dynamically allocated array of Uint4
pub type SDynamicUint4Array = Vec<u32>;

/// Data structure to maintain a dynamically allocated array of Int4
pub type SDynamicInt4Array = Vec<i32>;

/// A genetic code: the amino acids in ncbistdaa of all codons. It exists until the program ends,
/// because sequences refer to it.
pub type GenCodeString = &'static [u8; GENCODE_STRLEN as usize];

/// Elements of the SDynamicSGenCodeNodeArray dynamic array
#[derive(Clone, Copy)]
pub struct SGenCodeNode {
    /// Genetic code id
    pub gc_id: u32,
    /// Genetic code string
    pub gc_str: GenCodeString,
}

/// Data structure to maintain a dynamically allocated array of SGenCodeNode, sorted by the id
pub type SDynamicSGenCodeNodeArray = Vec<SGenCodeNode>;

// ===== src/algo/blast/core/blast_dynarray.c =====

/// Append a SGenCodeNode element to the dynamic array, if its id is not there already
/// @param arr array to manipulate [in|out]
/// @param element element to append [in]
pub fn dynamic_s_gen_code_node_array_append(arr: &mut SDynamicSGenCodeNodeArray, element: SGenCodeNode) {
    if let Err(place) = arr.binary_search_by_key(&element.gc_id, |n| n.gc_id) {
        arr.insert(place, element);
    }
}

/// Searches the dynamic array for the genetic code string for the requested genetic code id
/// @param arr array to search [in]
/// @param gen_code_id genetic code id [in]
/// @return the genetic code string, if there is one
pub fn dynamic_s_gen_code_node_array_find(arr: &SDynamicSGenCodeNodeArray, gen_code_id: u32) -> Option<GenCodeString> {
    let index = arr.binary_search_by_key(&gen_code_id, |n| n.gc_id).ok()?;
    Some(arr[index].gc_str)
}
