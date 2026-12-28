//! Port of `include/algo/blast/core/hspfilter_culling.h` and `src/algo/blast/core/hspfilter_culling.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_hits::BlastHSP;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;

// ===== include/algo/blast/core/hspfilter_culling.h =====

/// Keeps parameters used in best hit algorithm.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPCullingParams {
    /// program type
    pub program: EBlastProgramType,
    /// number of hits saved during preliminary
    /// part of search.
    pub prelim_hitlist_size: i32,
    /// number of HSPs to save per db sequence.
    pub hsp_num_max: i32,
    /// number of HSPs allowed per query region.
    pub culling_max: i32,
}

// ===== src/algo/blast/core/hspfilter_culling.c =====

/// linked list of HSPs
///  used to store hsps in culling tree.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct LinkedHSP {
    pub hsp: *mut BlastHSP,
    /// context id for hsp
    pub cid: i32,
    /// OID for hsp
    pub sid: i32,
    /// query offset in plus strand
    pub begin: i32,
    /// query end in plus strand
    pub end: i32,
    /// how many other hsps in the tree dominates me?
    pub merit: i32,
    pub next: *mut LinkedHSP,
}

/// definition of a Culling tree
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CTreeNode {
    /// left endpoint
    pub begin: i32,
    /// right endpoint
    pub end: i32,
    /// left child
    pub left: *mut CTreeNode,
    /// right child
    pub right: *mut CTreeNode,
    /// hsps belong to this node, start with low merits
    pub hsplist: *mut LinkedHSP,
}

/// functions to manipulate Culling Tree (private)
pub type ECTreeChild = u32;
pub const eLeft: ECTreeChild = 0;
pub const eRight: ECTreeChild = eLeft + 1;

/// Auxillary data structure used by culling
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPCullingData {
    /// parameters for culling.
    pub params: *mut BlastHSPCullingParams,
    /// information about queries
    pub query_info: *mut BlastQueryInfo,
    /// number of contexts
    pub num_contexts: i32,
    /// forest of culling trees
    pub c_tree: *mut *mut CTreeNode,
}
