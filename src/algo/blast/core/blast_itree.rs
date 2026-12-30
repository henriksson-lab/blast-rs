//! Port of `src/algo/blast/core/blast_itree.c` and `src/algo/blast/core/blast_itree.h` (NCBI BLAST+ 2.17.0).

use core::ptr::{null, null_mut};
use libc::{malloc, realloc};
use crate::algo::blast::core::blast_def::sfree;
use crate::algo::blast::core::blast_gapalign_priv::MB_HSP_CLOSE;
use crate::algo::blast::core::blast_hits::BlastHSP;
use crate::algo::blast::core::blast_hits_priv::CONTAINED_IN_HSP;
use crate::algo::blast::core::blast_message::BLASTERR_MEMORY;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, SIGN, TRUE};
use ncbi_toolkit::c_compat::post_inc;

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

/// Allocate a new node for an interval tree
///  @param tree The tree to which the new node will eventually
///              be added [in][out]
///  @param parent_index Offset of parent node to which this node
/// will be attached  (may be 0) [in]
///  @param dir Specifies which half of the parent node to describe [in]
///  @return "Pointer" to the new node. Because allocations are made in
///          batches, this is not a real pointer but the offset into the
///          current pool of nodes
pub unsafe extern "C-unwind" fn s_interval_node_init(
    tree: *mut BlastIntervalTree,
    parent_index: i32,
    dir: EIntervalDirection,
    ret_status: *mut i16,
) -> i32 {
    let new_index: i32;
    let midpt: i64;
    let new_node: *mut SIntervalNode;
    let parent_node: *mut SIntervalNode;

    *ret_status = 0;

    if (*tree).num_used == (*tree).num_alloc {
        (*tree).num_alloc = 2 * (*tree).num_alloc;
        (*tree).nodes =
            realloc((*tree).nodes.cast(), (*tree).num_alloc as usize * size_of::<SIntervalNode>()).cast();
    }

    if (*tree).nodes.is_null() {
        *ret_status = BLASTERR_MEMORY as i16;
        return 0;
    }

    new_index = post_inc!((*tree).num_used);
    if dir == eIntervalTreeNeither {
        return new_index;
    }

    /* fields in the node are only filled in if a parent
    node is specified */
    parent_node = (*tree).nodes.offset(parent_index as isize);
    new_node = (*tree).nodes.offset(new_index as isize);
    (*new_node).leftptr = 0;
    (*new_node).midptr = 0;
    (*new_node).rightptr = 0;
    (*new_node).hsp = null_mut();
    midpt = ((*parent_node).leftend as i64 + (*parent_node).rightend as i64) / 2;

    /* the endpoints of the new node depend on whether
    it is for the left or right subtree of the parent.
    The two subregions do not overlap, may be of length
    one, and must completely cover the parent region */
    if dir == eIntervalTreeLeft {
        (*new_node).leftend = (*parent_node).leftend;
        (*new_node).rightend = midpt as i32;
    } else {
        (*new_node).leftend = midpt as i32 + 1;
        (*new_node).rightend = (*parent_node).rightend;
    }

    new_index
}

/// Allocate a new root node for an interval tree
///  @param tree The tree to which the new node will eventually
///              be added [in][out]
///  @param region_start The left endpoint of the root node
///  @param region_end The right endpoint of the root node
///  @return "Pointer" to the new node. Because allocations are made in
///          batches, this is not a real pointer but the offset into the
///          current pool of nodes
pub unsafe extern "C-unwind" fn s_interval_root_node_init(
    tree: *mut BlastIntervalTree,
    region_start: i32,
    region_end: i32,
    retval: *mut i16,
) -> i32 {
    let new_index: i32;
    let new_node: *mut SIntervalNode;

    new_index = s_interval_node_init(tree, 0, eIntervalTreeNeither, retval);
    if *retval != 0 {
        return 0;
    }

    new_node = (*tree).nodes.offset(new_index as isize);
    (*new_node).leftptr = 0;
    (*new_node).midptr = 0;
    (*new_node).rightptr = 0;
    (*new_node).hsp = null_mut();
    (*new_node).leftend = region_start;
    (*new_node).rightend = region_end;
    new_index
}

/// Initialize an interval tree structure
///  @param q_start Minimum query offset [in]
///  @param q_end Maximum query offset; for multiple concatenated
///               queries, all sequences are combined [in]
///  @param s_start Minimum subject offset [in]
///  @param s_end Maximum subject offset [in]
pub unsafe extern "C-unwind" fn blast_interval_tree_init(
    q_start: i32,
    q_end: i32,
    s_start: i32,
    s_end: i32,
) -> *mut BlastIntervalTree {
    let size: i32 = 100;
    let mut tree: *mut BlastIntervalTree;
    let mut retval: i16 = 0;

    tree = malloc(size_of::<BlastIntervalTree>()).cast();
    if tree.is_null() {
        return null_mut();
    }
    (*tree).nodes = malloc(size as usize * size_of::<SIntervalNode>()).cast();
    if (*tree).nodes.is_null() {
        sfree!(tree);
        return null_mut();
    }
    (*tree).num_alloc = size;
    (*tree).num_used = 0;
    (*tree).s_min = s_start;
    (*tree).s_max = s_end;

    /* The first structure in tree->nodes is the root */
    s_interval_root_node_init(tree, q_start, q_end, &raw mut retval);
    if retval != 0 {
        blast_interval_tree_free(tree);
        return null_mut();
    }
    tree
}

/// Deallocate an interval tree structure
///  @param tree The tree to deallocate [in]
///  @return Always NULL
pub unsafe extern "C-unwind" fn blast_interval_tree_free(
    mut tree: *mut BlastIntervalTree,
) -> *mut BlastIntervalTree {
    if tree.is_null() {
        return null_mut();
    }

    sfree!((*tree).nodes);
    sfree!(tree);
    null_mut()
}

/// Empty an interval tree structure but do not free it.
///  @param tree The tree to reset [in]
///  @return Always NULL
pub unsafe extern "C-unwind" fn blast_interval_tree_reset(tree: *mut BlastIntervalTree) {
    let root: *mut SIntervalNode = (*tree).nodes;

    (*tree).num_used = 1;
    (*root).leftptr = 0;
    (*root).midptr = 0;
    (*root).rightptr = 0;
    (*root).hsp = null_mut();
}

/// Retrieves the start offset (within a set of concatentated query
///  sequences) of the strand containing a given context
///  @param query_info Information for all concatenated queries [in]
///  @param context The context whose strand offset is required [in]
///  @return Start offset of the strand of the query sequence
///          containing 'context'
pub unsafe extern "C-unwind" fn s_get_query_strand_offset(query_info: *const BlastQueryInfo, context: i32) -> i32 {
    let mut c: i32 = context;

    while c != 0 {
        let frame: i32 = (*(*query_info).contexts.offset(c as isize)).frame as i32;
        if frame == 0 || SIGN(frame) != SIGN((*(*query_info).contexts.offset((c - 1) as isize)).frame as i32)
        {
            break;
        }
        c -= 1;
    }

    (*(*query_info).contexts.offset(c as isize)).query_offset
}

/// Determine whether an input HSP shares a common start- or
///  endpoint with an HSP from an interval tree.
///  @param in_hsp The input HSP
///  @param in_q_start The start offset of the strand of the query
///                    sequence containing in_hsp [in]
///  @param tree_hsp An HSP from the interval tree [in]
///  @param tree_q_start The start offset of the strand of the query
///                    sequence containing tree_hsp [in]
///  @param which_end Whether to match the left or right HSP endpoint [in]
///  @return NULL if there is no common endpoint, otherwise a
///          pointer to the HSP that should be kept
pub unsafe extern "C-unwind" fn s_hs_ps_have_common_endpoint(
    in_hsp: *const BlastHSP,
    in_q_start: i32,
    tree_hsp: *const BlastHSP,
    tree_q_start: i32,
    which_end: EIntervalDirection,
) -> *const BlastHSP {
    let match_: Boolean;

    /* check if alignments are from different query sequences
    or query strands */
    if in_q_start != tree_q_start {
        return null();
    }

    /* check if alignments are from different subject strands */
    if SIGN((*in_hsp).subject.frame as i32) != SIGN((*tree_hsp).subject.frame as i32) {
        return null();
    }

    if which_end == eIntervalTreeLeft {
        match_ = ((*in_hsp).query.offset == (*tree_hsp).query.offset
            && (*in_hsp).subject.offset == (*tree_hsp).subject.offset) as Boolean;
    } else {
        match_ = ((*in_hsp).query.end == (*tree_hsp).query.end
            && (*in_hsp).subject.end == (*tree_hsp).subject.end) as Boolean;
    }

    if match_ != 0 {
        let in_q_length: i32;
        let tree_q_length: i32;
        let in_s_length: i32;
        let tree_s_length: i32;

        /* keep the higher scoring HSP */
        if (*in_hsp).score > (*tree_hsp).score {
            return in_hsp;
        }
        if (*in_hsp).score < (*tree_hsp).score {
            return tree_hsp;
        }

        /* for equal scores, pick the shorter HSP */
        in_q_length = (*in_hsp).query.end - (*in_hsp).query.offset;
        tree_q_length = (*tree_hsp).query.end - (*tree_hsp).query.offset;
        if in_q_length > tree_q_length {
            return tree_hsp;
        }
        if in_q_length < tree_q_length {
            return in_hsp;
        }

        in_s_length = (*in_hsp).subject.end - (*in_hsp).subject.offset;
        tree_s_length = (*tree_hsp).subject.end - (*tree_hsp).subject.offset;
        if in_s_length > tree_s_length {
            return tree_hsp;
        }
        if in_s_length < tree_s_length {
            return in_hsp;
        }

        /* HSPs are identical; favor the one already in the tree */
        return tree_hsp;
    }

    null()
}

/// Determine whether a subtree of an interval tree contains an HSP
///  that shares a common endpoint with the input HSP. The subtree
///  indexes subject offsets, and represents the midpoint list of
///  a tree node that indexes query offsets
///  @param tree Interval tree to search [in]
///  @param root_index The offset into the list of tree nodes that
///                    represents the root of the subtree [in]
///  @param in_hsp The input HSP [in]
///  @param in_q_start The start offset of the strand of the query
///                    sequence containing in_hsp [in]
///  @param which_end Whether to match the left or right HSP endpoint [in]
///  @return TRUE if the HSP should not be added to the tree because
///          it shares an existing endpoint with a 'better' HSP already
///          there, FALSE if the HSP should still be added to the tree
pub unsafe extern "C-unwind" fn s_midpoint_tree_has_hsp_endpoint(
    tree: *mut BlastIntervalTree,
    root_index: i32,
    in_hsp: *const BlastHSP,
    in_q_start: i32,
    which_end: EIntervalDirection,
) -> Boolean {
    let mut root_node: *mut SIntervalNode = (*tree).nodes.offset(root_index as isize);
    let mut list_node: *mut SIntervalNode;
    let mut next_node: *mut SIntervalNode;
    let mut tmp_index: i32;
    let target_offset: i32;
    let mut midpt: i64;

    if which_end == eIntervalTreeLeft {
        target_offset = (*in_hsp).subject.offset;
    } else {
        target_offset = (*in_hsp).subject.end;
    }

    /* Descend the tree */
    loop {
        debug_assert!(target_offset >= (*root_node).leftend);
        debug_assert!(target_offset <= (*root_node).rightend);

        /* First perform matching endpoint tests on all of the HSPs
        in the midpoint list for the current node. If the input
        shares an endpoint with an HSP already in the list, and the
        HSP in the list is 'better', signal that in_hsp should not
        be added to the tree later. Otherwise remove matching HSPs
        from the list. */
        tmp_index = (*root_node).midptr;
        list_node = root_node;
        next_node = (*tree).nodes.offset(tmp_index as isize);
        while tmp_index != 0 {
            let best_hsp: *const BlastHSP = s_hs_ps_have_common_endpoint(
                in_hsp,
                in_q_start,
                (*next_node).hsp,
                (*next_node).leftptr,
                which_end,
            );

            tmp_index = (*next_node).midptr;
            if best_hsp == (*next_node).hsp.cast_const() {
                return TRUE;
            } else if best_hsp == in_hsp {
                (*list_node).midptr = tmp_index;
            }

            list_node = next_node;
            next_node = (*tree).nodes.offset(tmp_index as isize);
        }

        /* Descend to the left or right subtree, whichever one
        contains the endpoint from in_hsp */
        tmp_index = 0;
        midpt = ((*root_node).leftend as i64 + (*root_node).rightend as i64) / 2;
        if (target_offset as i64) < midpt {
            tmp_index = (*root_node).leftptr;
        } else if target_offset as i64 > midpt {
            tmp_index = (*root_node).rightptr;
        }

        /* If there is no such subtree, then all of the HSPs that
        could possibly have a common endpoint with it have already
        been examined */
        if tmp_index == 0 {
            return FALSE;
        }

        next_node = (*tree).nodes.offset(tmp_index as isize);
        if !(*next_node).hsp.is_null() {
            /* reached a leaf; compare in_hsp with the alignment
            in the leaf. Whether or not there's a match, traversal
            is finished */
            let best_hsp: *const BlastHSP = s_hs_ps_have_common_endpoint(
                in_hsp,
                in_q_start,
                (*next_node).hsp,
                (*next_node).leftptr,
                which_end,
            );
            if best_hsp == (*next_node).hsp.cast_const() {
                return TRUE;
            } else if best_hsp == in_hsp {
                /* leaf gets removed */
                if (target_offset as i64) < midpt {
                    (*root_node).leftptr = 0;
                } else if target_offset as i64 > midpt {
                    (*root_node).rightptr = 0;
                }
                return FALSE;
            }
            break;
        }
        root_node = next_node; /* descend to next node */
    }
    FALSE
}

/// Determine whether an interval tree contains one or more HSPs that
///  share a common endpoint with the input HSP. Remove from the tree
///  all such HSPs that are "worse" than the input (do not delete the HSPs
///  themselves)
///  @param tree Interval tree to search [in]
///  @param in_hsp The input HSP [in]
///  @param in_q_start The start offset of the strand of the query
///                    sequence containing in_hsp [in]
///  @param which_end Whether to match the left or right HSP endpoint [in]
///  @return TRUE if the HSP should not be added to the tree because
///          it shares an existing endpoint with a 'better' HSP already
///          there, FALSE if the HSP should still be added to the tree.
///          Note it is possible for the input HSP to delete HSPs in the
///          tree but still have this routine return FALSE
pub unsafe extern "C-unwind" fn s_interval_tree_has_hsp_endpoint(
    tree: *mut BlastIntervalTree,
    in_hsp: *const BlastHSP,
    in_q_start: i32,
    which_end: EIntervalDirection,
) -> Boolean {
    let mut root_node: *mut SIntervalNode = (*tree).nodes;
    let mut next_node: *mut SIntervalNode;
    let mut tmp_index: i32;
    let target_offset: i32;
    let mut midpt: i64;

    if which_end == eIntervalTreeLeft {
        target_offset = in_q_start + (*in_hsp).query.offset;
    } else {
        target_offset = in_q_start + (*in_hsp).query.end;
    }

    /* Descend the tree */
    loop {
        debug_assert!(target_offset >= (*root_node).leftend);
        debug_assert!(target_offset <= (*root_node).rightend);

        /* First perform matching endpoint tests on all of the HSPs
        in the midpoint tree for the current node */
        tmp_index = (*root_node).midptr;
        if tmp_index != 0 {
            if s_midpoint_tree_has_hsp_endpoint(tree, tmp_index, in_hsp, in_q_start, which_end) != 0 {
                return TRUE;
            }
        }

        /* Descend to the left or right subtree, whichever one
        contains the endpoint from in_hsp */
        tmp_index = 0;
        midpt = ((*root_node).leftend as i64 + (*root_node).rightend as i64) / 2;
        if (target_offset as i64) < midpt {
            tmp_index = (*root_node).leftptr;
        } else if target_offset as i64 > midpt {
            tmp_index = (*root_node).rightptr;
        }

        /* If there is no such subtree, or the HSP straddles the center
        of the current node, then all of the HSPs that could possibly
        have a common endpoint with it have already been examined */
        if tmp_index == 0 {
            return FALSE;
        }

        next_node = (*tree).nodes.offset(tmp_index as isize);
        if !(*next_node).hsp.is_null() {
            /* reached a leaf; compare in_hsp with the alignment
            in the leaf. Whether or not there's a match, traversal
            is finished */
            let best_hsp: *const BlastHSP = s_hs_ps_have_common_endpoint(
                in_hsp,
                in_q_start,
                (*next_node).hsp,
                (*next_node).leftptr,
                which_end,
            );
            if best_hsp == (*next_node).hsp.cast_const() {
                return TRUE;
            } else if best_hsp == in_hsp {
                /* leaf gets removed */
                if (target_offset as i64) < midpt {
                    (*root_node).leftptr = 0;
                } else if target_offset as i64 > midpt {
                    (*root_node).rightptr = 0;
                }
                return FALSE;
            }
            break;
        }
        root_node = next_node; /* descend to next node */
    }
    FALSE
}

/// Add an HSP to an existing interval tree.
/// @param hsp The HSP to add [in]
/// @param tree The tree to update [in][out]
/// @param query_info Structure with query offset information [in]
/// @param index_method How HSP will be indexed within the tree [in]
/// @return zero if succes, otherwise indicates an error
pub unsafe extern "C-unwind" fn blast_interval_tree_add_hsp(
    hsp: *mut BlastHSP,
    tree: *mut BlastIntervalTree,
    query_info: *const BlastQueryInfo,
    index_method: EITreeIndexMethod,
) -> i16 {
    let mut query_start: i32;
    let mut old_region_start: i32;
    let mut old_region_end: i32;
    let mut region_start: i32;
    let mut region_end: i32;
    let mut nodes: *mut SIntervalNode;
    let mut old_hsp: *mut BlastHSP;
    let mut root_index: i32;
    let new_index: i32;
    let mut mid_index: i32;
    let mut old_index: i32;
    let mut middle: i64;
    let mut which_half: EIntervalDirection;
    let mut index_subject_range: Boolean = FALSE;
    let mut retval: i16 = 0;
    let mut q_start: i32;
    let mut mid_index2: i32;

    /* Determine the query strand containing the input HSP.
    Only the strand matters for containment purposes,
    not the precise value of the query frame */
    query_start = s_get_query_strand_offset(query_info, (*hsp).context);

    if index_method == eQueryOnlyStrandIndifferent
        && (*(*query_info).contexts.offset((*hsp).context as isize)).frame == -1
    {
        /* translate the ranges to the + (frame=1) strand for storage
        and comparison. -RMH- */
        region_end = query_start - (*hsp).query.offset;
        region_start = query_start - (*hsp).query.end;
        query_start =
            query_start - (*(*query_info).contexts.offset((*hsp).context as isize)).query_length - 1;
    } else {
        region_start = query_start + (*hsp).query.offset;
        region_end = query_start + (*hsp).query.end;
    }

    nodes = (*tree).nodes;
    debug_assert!(region_start >= (*nodes).leftend);
    debug_assert!(region_end <= (*nodes).rightend);
    debug_assert!((*hsp).query.offset <= (*hsp).query.end);
    debug_assert!((*hsp).subject.offset <= (*hsp).subject.end);

    if index_method == eQueryAndSubject {
        debug_assert!((*hsp).subject.offset >= (*tree).s_min);
        debug_assert!((*hsp).subject.end <= (*tree).s_max);

        /* Before adding the HSP, determine whether one or more
        HSPs already in the tree share a common endpoint with
        in_hsp. Remove from the tree any leaves containing
        such an HSP whose score is lower than in_hsp.

        Note that in_hsp might share an endpoint with a
        higher-scoring HSP already in the tree, in which case
        in_hsp should not be added. There is thus a possibility
        that in_hsp will remove an alignment from the tree and
        then another alignment will remove in_hsp. This is arguably
        not the right behavior, but since the tree is only for
        containment tests the worst that can happen is that
        a rare extra gapped alignment will be computed */
        if s_interval_tree_has_hsp_endpoint(tree, hsp, query_start, eIntervalTreeLeft) != 0 {
            return retval;
        }
        if s_interval_tree_has_hsp_endpoint(tree, hsp, query_start, eIntervalTreeRight) != 0 {
            return retval;
        }
    }

    /* begin by indexing the HSP query offsets */
    index_subject_range = FALSE;

    /* encapsulate the input HSP in an SIntervalNode */
    root_index = 0;
    new_index = s_interval_node_init(tree, 0, eIntervalTreeNeither, &raw mut retval);
    if retval != 0 {
        return retval;
    }
    nodes = (*tree).nodes;
    (*nodes.offset(new_index as isize)).leftptr = query_start;
    (*nodes.offset(new_index as isize)).midptr = 0;
    (*nodes.offset(new_index as isize)).hsp = hsp;

    /* Descend the tree to reach the correct subtree for the new node */
    loop {
        debug_assert!(region_start >= (*nodes.offset(root_index as isize)).leftend);
        debug_assert!(region_end <= (*nodes.offset(root_index as isize)).rightend);

        middle = ((*nodes.offset(root_index as isize)).leftend as i64
            + (*nodes.offset(root_index as isize)).rightend as i64)
            / 2;

        if (region_end as i64) < middle {
            /* new interval belongs in left subtree. If there
            are no leaves in that subtree, finish up */
            if (*nodes.offset(root_index as isize)).leftptr == 0 {
                (*nodes.offset(root_index as isize)).leftptr = new_index;
                return retval;
            }

            /* A node is already in this subtree. If it is not a
            leaf node, descend to it and analyze in the next
            loop iteration. Otherwise, schedule the subtree to
            be split */
            old_index = (*nodes.offset(root_index as isize)).leftptr;
            if (*nodes.offset(old_index as isize)).hsp.is_null() {
                root_index = old_index;
                continue;
            } else {
                which_half = eIntervalTreeLeft;
            }
        } else if region_start as i64 > middle {
            /* new interval belongs in right subtree. If there
            are no leaves in that subtree, finish up */
            if (*nodes.offset(root_index as isize)).rightptr == 0 {
                (*nodes.offset(root_index as isize)).rightptr = new_index;
                return retval;
            }

            /* A node is already in this subtree. If it is not a
            leaf node, descend to it and analyze in the next
            loop iteration. Otherwise, schedule the subtree to
            be split */
            old_index = (*nodes.offset(root_index as isize)).rightptr;
            if (*nodes.offset(old_index as isize)).hsp.is_null() {
                root_index = old_index;
                continue;
            } else {
                which_half = eIntervalTreeRight;
            }
        } else {
            /* the new interval crosses the center of the node, and
            so has a "shadow" in both subtrees */
            // Added support for eQueryOnlyStrandIndifferent -RMH-
            if index_subject_range != 0
                || index_method == eQueryOnly
                || index_method == eQueryOnlyStrandIndifferent
            {
                /* If indexing subject offsets already, prepend the
                new node to the list of "midpoint" nodes and return.
                midptr is always a linked list if only the query
                offsets are indexed */
                (*nodes.offset(new_index as isize)).midptr = (*nodes.offset(root_index as isize)).midptr;
                (*nodes.offset(root_index as isize)).midptr = new_index;
                return retval;
            } else {
                /* Begin another tree at root_index, that indexes
                the subject range of the input HSP */
                index_subject_range = TRUE;

                if (*nodes.offset(root_index as isize)).midptr == 0 {
                    mid_index =
                        s_interval_root_node_init(tree, (*tree).s_min, (*tree).s_max, &raw mut retval);
                    if retval != 0 {
                        return retval;
                    }
                    nodes = (*tree).nodes;
                    (*nodes.offset(root_index as isize)).midptr = mid_index;
                }
                root_index = (*nodes.offset(root_index as isize)).midptr;

                /* switch from the query range of the input HSP
                to the subject range */
                region_start = (*hsp).subject.offset;
                region_end = (*hsp).subject.end;
                continue;
            }
        }

        /* There are two leaves in the same subtree. Add another
        internal node, reattach the old leaf, and loop

        First allocate the new node. Update the pointer to
        the pool of nodes, since it may change */
        mid_index = s_interval_node_init(tree, root_index, which_half, &raw mut retval);
        if retval != 0 {
            return retval;
        }
        nodes = (*tree).nodes;
        old_hsp = (*nodes.offset(old_index as isize)).hsp;

        /* attach the new internal node */
        if which_half == eIntervalTreeLeft {
            (*nodes.offset(root_index as isize)).leftptr = mid_index;
        } else {
            (*nodes.offset(root_index as isize)).rightptr = mid_index;
        }

        /* descend to the new internal node, and attach the old
        leaf to it. The next loop iteration will have to deal
        with attaching the *new* leaf */
        if index_subject_range != 0 {
            old_region_start = (*old_hsp).subject.offset;
            old_region_end = (*old_hsp).subject.end;
        } else {
            // -RMH-
            if index_method == eQueryOnlyStrandIndifferent
                && (*(*query_info).contexts.offset((*old_hsp).context as isize)).frame == -1
            {
                /* Translate the old_hsp coordinates to the + strand
                (frame=1) for storage and comparison. -RMH- */
                q_start = s_get_query_strand_offset(query_info, (*old_hsp).context);
                old_region_end = q_start - (*old_hsp).query.offset;
                old_region_start = q_start - (*old_hsp).query.end;
            } else {
                old_region_start = (*nodes.offset(old_index as isize)).leftptr + (*old_hsp).query.offset;
                old_region_end = (*nodes.offset(old_index as isize)).leftptr + (*old_hsp).query.end;
            }
        }

        root_index = mid_index;
        middle = ((*nodes.offset(root_index as isize)).leftend as i64
            + (*nodes.offset(root_index as isize)).rightend as i64)
            / 2;
        if (old_region_end as i64) < middle {
            /* old leaf belongs in left subtree of new node */
            (*nodes.offset(mid_index as isize)).leftptr = old_index;
        } else if old_region_start as i64 > middle {
            /* old leaf belongs in right subtree of new node */
            (*nodes.offset(mid_index as isize)).rightptr = old_index;
        } else {
            /* the old leaf straddles both subtrees. If indexing is
            by subject offset, attach the old leaf to the (empty)
            midpoint list of the new node. If still indexing query
            offsets, then a new tree that indexes subject offsets
            must be allocated from scratch, just to accomodate the
            old leaf */
            // Added support for eQueryOnlyStrandIndifferent -RMH-
            if index_subject_range != 0
                || index_method == eQueryOnly
                || index_method == eQueryOnlyStrandIndifferent
            {
                (*nodes.offset(mid_index as isize)).midptr = old_index;
            } else {
                mid_index2 = s_interval_root_node_init(tree, (*tree).s_min, (*tree).s_max, &raw mut retval);
                if retval != 0 {
                    return retval;
                }
                old_region_start = (*old_hsp).subject.offset;
                old_region_end = (*old_hsp).subject.end;
                nodes = (*tree).nodes;
                (*nodes.offset(mid_index as isize)).midptr = mid_index2;
                middle = ((*nodes.offset(mid_index2 as isize)).leftend as i64
                    + (*nodes.offset(mid_index2 as isize)).rightend as i64)
                    / 2;

                if (old_region_end as i64) < middle {
                    (*nodes.offset(mid_index2 as isize)).leftptr = old_index;
                } else if old_region_start as i64 > middle {
                    (*nodes.offset(mid_index2 as isize)).rightptr = old_index;
                } else {
                    (*nodes.offset(mid_index2 as isize)).midptr = old_index;
                }
            }
        }
    }
    retval
}

/// Determine whether an HSP is contained within another HSP.
///  @param in_hsp The input HSP
///  @param in_q_start The start offset of the strand of the query
///                    sequence containing in_hsp [in]
///  @param tree_hsp An HSP from the interval tree [in]
///  @param tree_q_start The start offset of the strand of the query
///                      sequence containing tree_hsp [in]
///  @param min_diag_separation Number of diagonals separating
///                             nonoverlapping hits (only nonzero
///                             for megablast) [in]
///  @return TRUE if the second HSP envelops the first, FALSE otherwise
pub unsafe extern "C-unwind" fn s_hsp_is_contained(
    in_hsp: *const BlastHSP,
    in_q_start: i32,
    tree_hsp: *const BlastHSP,
    tree_q_start: i32,
    min_diag_separation: i32,
) -> Boolean {
    /* check if alignments are from different query sequences
    or query strands */
    if in_q_start != tree_q_start {
        return FALSE;
    }

    if (*in_hsp).score <= (*tree_hsp).score
        && SIGN((*in_hsp).subject.frame as i32) == SIGN((*tree_hsp).subject.frame as i32)
        && CONTAINED_IN_HSP(
            (*tree_hsp).query.offset,
            (*tree_hsp).query.end,
            (*in_hsp).query.offset,
            (*tree_hsp).subject.offset,
            (*tree_hsp).subject.end,
            (*in_hsp).subject.offset,
        ) != 0
        && CONTAINED_IN_HSP(
            (*tree_hsp).query.offset,
            (*tree_hsp).query.end,
            (*in_hsp).query.end,
            (*tree_hsp).subject.offset,
            (*tree_hsp).subject.end,
            (*in_hsp).subject.end,
        ) != 0
    {
        if min_diag_separation == 0 {
            return TRUE;
        }

        if MB_HSP_CLOSE(
            (*tree_hsp).query.offset,
            (*tree_hsp).subject.offset,
            (*in_hsp).query.offset,
            (*in_hsp).subject.offset,
            min_diag_separation,
        ) || MB_HSP_CLOSE(
            (*tree_hsp).query.end,
            (*tree_hsp).subject.end,
            (*in_hsp).query.end,
            (*in_hsp).subject.end,
            min_diag_separation,
        ) {
            return TRUE;
        }
    }

    FALSE
}

/// Determine whether a subtree of an interval tree contains an HSP
///  that envelops the input HSP. The subtree indexes subject offsets,
///  and represents the midpoint list of a tree node that indexes
///  query offsets
///  @param tree Interval tree to search [in]
///  @param root_index The offset into the list of tree nodes that
///                    represents the root of the subtree [in]
///  @param in_hsp The input HSP [in]
///  @param in_q_start The start offset of the strand of the query
///                    sequence containing in_hsp [in]
///  @param min_diag_separation Number of diagonals separating
///                             nonoverlapping hits (only nonzero
///                             for contiguous megablast) [in]
///  @return TRUE if an HSP in the subtree envelops the input, FALSE otherwise
pub unsafe extern "C-unwind" fn s_midpoint_tree_contains_hsp(
    tree: *const BlastIntervalTree,
    root_index: i32,
    in_hsp: *const BlastHSP,
    in_q_start: i32,
    min_diag_separation: i32,
) -> Boolean {
    let mut node: *mut SIntervalNode = (*tree).nodes.offset(root_index as isize);
    let region_start: i32 = (*in_hsp).subject.offset;
    let region_end: i32 = (*in_hsp).subject.end;
    let mut middle: i64;
    let mut tmp_index: i32 = 0;

    /* Descend the tree */
    while (*node).hsp.is_null() {
        debug_assert!(region_start >= (*node).leftend);
        debug_assert!(region_end <= (*node).rightend);

        /* First perform containment tests on all of the HSPs
        in the midpoint list for the current node. These
        HSPs are not indexed in a tree format, so all HSPs
        in the list must be examined */
        tmp_index = (*node).midptr;
        while tmp_index != 0 {
            let tmp_node: *mut SIntervalNode = (*tree).nodes.offset(tmp_index as isize);

            if s_hsp_is_contained(
                in_hsp,
                in_q_start,
                (*tmp_node).hsp,
                (*tmp_node).leftptr,
                min_diag_separation,
            ) != 0
            {
                return TRUE;
            }
            tmp_index = (*tmp_node).midptr;
        }

        /* Descend to the left subtree if the input HSP lies completely
        to the left of this node's center, or to the right subtree if
        it lies completely to the right */
        tmp_index = 0;
        middle = ((*node).leftend as i64 + (*node).rightend as i64) / 2;
        if (region_end as i64) < middle {
            tmp_index = (*node).leftptr;
        } else if region_start as i64 > middle {
            tmp_index = (*node).rightptr;
        }

        /* If there is no such subtree, or the HSP straddles the center
        of the current node, then all of the HSPs that could possibly
        contain it have already been examined */
        if tmp_index == 0 {
            return FALSE;
        }

        node = (*tree).nodes.offset(tmp_index as isize);
    }

    /* Reached a leaf of the tree */
    s_hsp_is_contained(in_hsp, in_q_start, (*node).hsp, (*node).leftptr, min_diag_separation)
}

/// Determine whether an interval tree contains an HSP
///  that envelops an input HSP. An HSP is "contained" or
///  "enveloped" by another HSP if the query and subject offsets
///  of the first HSP lie completely within the query and subject
///  offsets of the second. If min_diag_separation is nonzero,
///  containment is only signaled if an HSP in the tree lies
///  within that many diagonals of an HSP in the tree.
///  @param tree Interval tree to search [in]
///  @param hsp The HSP used to query the tree [in]
///  @param query_info Structure with query offset information [in]
///  @param min_diag_separation Number of diagonals separating
///                             nonoverlapping hits (only nonzero
///                             for megablast) [in]
///  @return TRUE if an HSP in the tree envelops the input, FALSE otherwise
pub unsafe extern "C-unwind" fn blast_interval_tree_contains_hsp(
    tree: *const BlastIntervalTree,
    hsp: *const BlastHSP,
    query_info: *const BlastQueryInfo,
    min_diag_separation: i32,
) -> Boolean {
    let mut node: *mut SIntervalNode = (*tree).nodes;
    let query_start: i32 = s_get_query_strand_offset(query_info, (*hsp).context);
    let region_start: i32 = query_start + (*hsp).query.offset;
    let region_end: i32 = query_start + (*hsp).query.end;
    let mut middle: i64;
    let mut tmp_index: i32 = 0;

    debug_assert!(region_start >= (*node).leftend);
    debug_assert!(region_end <= (*node).rightend);
    debug_assert!((*hsp).subject.offset >= (*tree).s_min);
    debug_assert!((*hsp).subject.end <= (*tree).s_max);
    debug_assert!((*hsp).query.offset <= (*hsp).query.end);
    debug_assert!((*hsp).subject.offset <= (*hsp).subject.end);

    /* Descend the tree */
    while (*node).hsp.is_null() {
        debug_assert!(region_start >= (*node).leftend);
        debug_assert!(region_end <= (*node).rightend);

        /* First perform containment tests on all of the HSPs
        in the midpoint tree for the current node */
        tmp_index = (*node).midptr;
        if tmp_index > 0 {
            if s_midpoint_tree_contains_hsp(tree, tmp_index, hsp, query_start, min_diag_separation) != 0 {
                return TRUE;
            }
        }

        /* Descend to the left subtree if the input HSP lies completely
        to the left of this node's center, or to the right subtree if
        it lies completely to the right */
        tmp_index = 0;
        middle = ((*node).leftend as i64 + (*node).rightend as i64) / 2;
        if (region_end as i64) < middle {
            tmp_index = (*node).leftptr;
        } else if region_start as i64 > middle {
            tmp_index = (*node).rightptr;
        }

        /* If there is no such subtree, or the HSP straddles the center
        of the current node, then all of the HSPs that could possibly
        contain it have already been examined */
        if tmp_index == 0 {
            return FALSE;
        }

        node = (*tree).nodes.offset(tmp_index as isize);
    }

    /* Reached a leaf of the tree */
    s_hsp_is_contained(hsp, query_start, (*node).hsp, (*node).leftptr, min_diag_separation)
}

/// Determine whether the query range of an HSP is contained
///  within the query range of another HSP.
///  @param in_hsp The input HSP
///  @param in_q_start The start offset of the strand of the query
///                    sequence containing in_hsp [in]
///  @param tree_hsp An HSP from the interval tree, assumed to have
///                  score equal to or exceeding that of in_hsp [in]
///  @param tree_q_start The start offset of the strand of the query
///                      sequence containing tree_hsp [in]
///  @return 1 if query range of the second HSP envelops that of
///           the first, 0 otherwise
pub unsafe extern "C-unwind" fn s_hsp_query_range_is_contained(
    in_hsp: *const BlastHSP,
    in_q_start: i32,
    tree_hsp: *const BlastHSP,
    tree_q_start: i32,
) -> i32 {
    /* check if alignments are from different query sequences
    or query strands. Also check if tree_hsp has score strictly
    higher than in_hsp */
    if in_q_start != tree_q_start || (*in_hsp).score >= (*tree_hsp).score {
        return 0;
    }

    if (*tree_hsp).query.offset <= (*in_hsp).query.offset && (*tree_hsp).query.end >= (*in_hsp).query.end {
        return 1;
    }

    0
}

/// Determine whether the query range of an HSP overlaps
///  within the query range of another HSP by a percentage of
///  their aligned lengths.
///
///  This routine adds the cross_match -masklevel functionality
///  to the Blast itree implementation
///
///  @param in_offset  The input HSP start position ( relative to in_q_start )
///  @param in_end     The input HSP end position ( relative to in_q_start )
///  @param in_score   The input HSP score
///  @param in_q_start The start offset of the strand of the query
///                    sequence containing in_hsp [in]
///  @param tree_hsp An HSP from the interval tree, assumed to have
///                  score equal to or exceeding that of in_hsp [in]
///  @param tree_q_start The start offset of the strand of the query
///                      sequence containing tree_hsp [in]
///  @param masklevel    The percentage of either range which qualifies
///                      the in_hsp as being part of the same query
///                      domain group ( ie. "contained" in blast parlance ).
///  @return 1 if query range of either HSP is masklevel% contained in
///           that of the other -- higher score always wins.
///  -RMH-
pub unsafe extern "C-unwind" fn s_hsp_query_range_is_masklevel_contained(
    in_offset: i32,
    in_end: i32,
    in_score: i32,
    in_q_start: i32,
    tree_hsp: *const BlastHSP,
    mut tree_q_start: i32,
    query_info: *const BlastQueryInfo,
    masklevel: i32,
) -> i32 {
    let tree_hsp_offset: i32;
    let tree_hsp_end: i32;
    let mut overlap_start: i32;
    let mut overlap_end: i32;
    let perc_overlap: i32;

    /* check if alignments are from different query sequences
    or query strands. Also check if tree_hsp has score strictly
    higher than in_hsp */
    if in_q_start != tree_q_start || in_score > (*tree_hsp).score {
        return 0;
    }

    tree_q_start = s_get_query_strand_offset(query_info, (*tree_hsp).context);

    if (*(*query_info).contexts.offset((*tree_hsp).context as isize)).frame == -1 {
        tree_hsp_end = tree_q_start - (*tree_hsp).query.offset;
        tree_hsp_offset = tree_q_start - (*tree_hsp).query.end;
    } else {
        tree_hsp_offset = tree_q_start + (*tree_hsp).query.offset;
        tree_hsp_end = tree_q_start + (*tree_hsp).query.end;
    }

    overlap_start = tree_hsp_offset;
    if overlap_start < in_offset {
        overlap_start = in_offset;
    }
    overlap_end = tree_hsp_end;
    if overlap_end > in_end {
        overlap_end = in_end;
    }
    perc_overlap = (100.0 * ((overlap_end - overlap_start) as f64 / (in_end - in_offset) as f64)) as i32;

    if perc_overlap >= masklevel {
        return 1;
    }

    0
}

pub unsafe extern "C-unwind" fn blast_interval_tree_masks_hsp(
    tree: *const BlastIntervalTree,
    hsp: *const BlastHSP,
    query_info: *const BlastQueryInfo,
    subtree_index: i32,
    masklevel: i32,
) -> i32 {
    let region_start: i32;
    let region_end: i32;
    let mut in_query_start: i32;
    let mut middle: i64;
    let mut tmp_index: i32 = 0;

    let mut node: *mut SIntervalNode = (*tree).nodes.offset(subtree_index as isize);

    in_query_start = s_get_query_strand_offset(query_info, (*hsp).context);

    if (*(*query_info).contexts.offset((*hsp).context as isize)).frame == -1 {
        region_end = in_query_start - (*hsp).query.offset;
        region_start = in_query_start - (*hsp).query.end;
        in_query_start =
            in_query_start - (*(*query_info).contexts.offset((*hsp).context as isize)).query_length - 1;
    } else {
        region_start = in_query_start + (*hsp).query.offset;
        region_end = in_query_start + (*hsp).query.end;
    }

    debug_assert!((*hsp).query.offset <= (*hsp).query.end);
    debug_assert!((*hsp).subject.offset <= (*hsp).subject.end);

    /* Descend the tree */
    while (*node).hsp.is_null() {
        /* First perform containment tests on all of the HSPs
        in the midpoint list for the current node. All HSPs
        in the list must be examined */
        tmp_index = (*node).midptr;
        while tmp_index != 0 {
            let tmp_node: *mut SIntervalNode = (*tree).nodes.offset(tmp_index as isize);
            if s_hsp_query_range_is_masklevel_contained(
                region_start,
                region_end,
                (*hsp).score,
                in_query_start,
                (*tmp_node).hsp,
                (*tmp_node).leftptr,
                query_info,
                masklevel,
            ) != 0
            {
                return 1;
            }
            tmp_index = (*tmp_node).midptr;
        }

        /* Descend to the left subtree if the input HSP lies completely
        to the left of this node's center, or to the right subtree if
        it lies completely to the right */
        middle = ((*node).leftend as i64 + (*node).rightend as i64) / 2;
        tmp_index = 0;
        if (region_end as i64) < middle {
            tmp_index = (*node).leftptr;
        } else if region_start as i64 > middle {
            tmp_index = (*node).rightptr;
        } else {
            /* If the current region stradles the middle region it
            still might be the case that there is an overlapping
            hit in either the right or left subtree.  Since we
            are not strictly looking for containment we must look
            for these higher scoring shorter segments either side. */
            if (*node).leftptr != 0
                && blast_interval_tree_masks_hsp(tree, hsp, query_info, (*node).leftptr, masklevel) == 1
            {
                return 1;
            }
            if (*node).rightptr != 0
                && blast_interval_tree_masks_hsp(tree, hsp, query_info, (*node).rightptr, masklevel) == 1
            {
                return 1;
            }
        }

        if tmp_index == 0 {
            return 0;
        }

        node = (*tree).nodes.offset(tmp_index as isize);
    }

    /* Reached a leaf of the tree */
    s_hsp_query_range_is_masklevel_contained(
        region_start,
        region_end,
        (*hsp).score,
        in_query_start,
        (*node).hsp,
        (*node).leftptr,
        query_info,
        masklevel,
    )
}

/// Determine the number of HSPs within an interval tree whose
///  query range envelops the input HSP. The tree is assumed to
///  only index the query offsets of HSPs, and all HSPs within
///  the tree are assumed to have score >= that of the input HSP.
///  Finally, the interval tree is allowed to contain HSPs that
///  describe hits to multiple different subject sequences.
///  @param tree Interval tree to search [in]
///  @param hsp The HSP used to query the tree [in]
///  @param query_info Structure with query offset information [in]
///  @return Number of HSPs in the tree whose query range envelops
///          the query range of in_hsp
pub unsafe extern "C-unwind" fn blast_interval_tree_num_redundant(
    tree: *const BlastIntervalTree,
    hsp: *const BlastHSP,
    query_info: *const BlastQueryInfo,
) -> i32 {
    let mut node: *mut SIntervalNode = (*tree).nodes;
    let in_query_start: i32 = s_get_query_strand_offset(query_info, (*hsp).context);
    let region_start: i32 = in_query_start + (*hsp).query.offset;
    let region_end: i32 = in_query_start + (*hsp).query.end;
    let mut middle: i64;
    let mut tmp_index: i32 = 0;
    let mut num_redundant: i32 = 0;

    debug_assert!(region_start >= (*node).leftend);
    debug_assert!(region_end <= (*node).rightend);
    debug_assert!((*hsp).query.offset <= (*hsp).query.end);
    debug_assert!((*hsp).subject.offset <= (*hsp).subject.end);

    /* Descend the tree */
    while (*node).hsp.is_null() {
        debug_assert!(region_start >= (*node).leftend);
        debug_assert!(region_end <= (*node).rightend);

        /* First perform containment tests on all of the HSPs
        in the midpoint list for the current node. All HSPs
        in the list must be examined */
        tmp_index = (*node).midptr;
        while tmp_index != 0 {
            let tmp_node: *mut SIntervalNode = (*tree).nodes.offset(tmp_index as isize);

            num_redundant +=
                s_hsp_query_range_is_contained(hsp, in_query_start, (*tmp_node).hsp, (*tmp_node).leftptr);
            tmp_index = (*tmp_node).midptr;
        }

        /* Descend to the left subtree if the input HSP lies completely
        to the left of this node's center, or to the right subtree if
        it lies completely to the right */
        tmp_index = 0;
        middle = ((*node).leftend as i64 + (*node).rightend as i64) / 2;
        if (region_end as i64) < middle {
            tmp_index = (*node).leftptr;
        } else if region_start as i64 > middle {
            tmp_index = (*node).rightptr;
        }

        /* If there is no such subtree, or the HSP straddles the center
        of the current node, then all of the HSPs that could possibly
        contain it have already been examined */
        if tmp_index == 0 {
            return num_redundant;
        }

        node = (*tree).nodes.offset(tmp_index as isize);
    }

    /* Reached a leaf of the tree */
    num_redundant + s_hsp_query_range_is_contained(hsp, in_query_start, (*node).hsp, (*node).leftptr)
}
