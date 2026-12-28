//! Port of `src/algo/blast/core/blast_itree.c` and `src/algo/blast/core/blast_itree.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::ncbi_std::ABS;
use crate::algo::blast::core::blast_hits::BlastHSP;

// ===== src/algo/blast/core/blast_itree.h =====

/// Structure describing a node of an interval tree. This is a
/// binary tree that organizes a collection of line segments
/// for fast overlap and containment tests.
///
/// Tree nodes contain a left subtree (containing HSPs whose query
/// offsets all lie in the left half of the region described by an
/// internal node), a right subtree, and a midpoint list. This last
/// contains all HSPs whose query offsets would lie in both subtrees.
///
/// For each non-leaf node, the midpoint list for query offsets is
/// itself organized as an interval tree (the "midpoint tree"), this
/// time indexing subject offsets. In this way the subject offsets act
/// as tiebreakers for the query offsets. HSPs in a given midpoint tree
/// that straddle both subtrees are collected into a linked list
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SIntervalNode {
    /// The left endpoint of the region this node describes
    pub leftend: i32,
    /// The right endpoint of the region this node describes
    pub rightend: i32,
    /// Offset to the subtree describing the left half
    /// of the region, OR the query start offset (leaf
    /// nodes only)
    pub leftptr: i32,
    /// Used for linked list of segments that cross the
    /// center of the region
    pub midptr: i32,
    /// Offset to the subtree describing the right half
    /// of the region
    pub rightptr: i32,
    /// The HSP contained in this region (only non-NULL
    /// for leaf nodes)
    pub hsp: *mut BlastHSP,
}

/// Main structure describing an interval tree.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastIntervalTree {
    /// Pool of tree nodes to allocate from
    pub nodes: *mut SIntervalNode,
    /// Number of nodes allocated
    pub num_alloc: i32,
    /// Number of nodes actually in use
    pub num_used: i32,
    /// minimum subject offset possible
    pub s_min: i32,
    /// maximum subject offset possible
    pub s_max: i32,
}

/// How HSPs added to an interval tree are indexed
pub type EITreeIndexMethod = u32;
/// Index by query offset only
pub const eQueryOnly: EITreeIndexMethod = 0;
/// Index by query and then by subject offset
pub const eQueryAndSubject: EITreeIndexMethod = eQueryOnly + 1;
/// Index by query offset only.  Also do not
/// distinguish between query strands for
/// region definition. -RMH-
pub const eQueryOnlyStrandIndifferent: EITreeIndexMethod = eQueryAndSubject + 1;

// ===== src/algo/blast/core/blast_itree.c =====

/// When allocating a node for an interval tree, this
/// specifies which half of the parent node will be described
/// by the new node
pub type EIntervalDirection = u32;
/// Node will handle left half of parent node
pub const eIntervalTreeLeft: EIntervalDirection = 0;
/// Node will handle right half of parent node
pub const eIntervalTreeRight: EIntervalDirection = eIntervalTreeLeft + 1;
/// No parent node is assumed
pub const eIntervalTreeNeither: EIntervalDirection = eIntervalTreeRight + 1;

/// Are the diagonals of two HSPs closer than c?
#[inline(always)]
pub fn MB_HSP_CLOSE(q1: i32, s1: i32, q2: i32, s2: i32, c: i32) -> bool {
    ABS((q1 - s1) - (q2 - s2)) < c
}
