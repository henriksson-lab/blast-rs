//! Port of `include/algo/blast/core/hspfilter_culling.h` and `src/algo/blast/core/hspfilter_culling.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, free, malloc, memcpy, realloc};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, NUM_STRANDS, sfree};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, BlastHitList, blast_hit_list_free, blast_hit_list_new, blast_hit_list_sort_by_evalue, blast_hsp_free, blast_hsp_list_free, blast_hsp_list_new, blast_hsp_list_sort_by_evalue, blast_hsp_list_sort_by_score};
use crate::algo::blast::core::blast_hspfilter::{BlastHSPPipe, BlastHSPPipeInfo, BlastHSPWriter, BlastHSPWriterInfo};
use crate::algo::blast::core::blast_options::{BlastHSPCullingOptions, BlastHitSavingOptions};
use crate::algo::blast::core::blast_program::{EBlastProgramType, eBlastTypeBlastn};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_get_query_index_from_context};
use crate::algo::blast::core::hspfilter_collector::{BlastHSPCollectorParams, blast_hsp_collector_params_free, blast_hsp_collector_params_new};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MAX, MAX, MIN, TRUE};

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

/// copy x to y
pub unsafe extern "C-unwind" fn s_hsp_copy(x: *mut LinkedHSP) -> *mut LinkedHSP {
    let y: *mut LinkedHSP = malloc(size_of::<LinkedHSP>()).cast();
    memcpy(y.cast(), x.cast(), size_of::<LinkedHSP>());
    y
}

/// free x
pub unsafe extern "C-unwind" fn s_hsp_free(mut x: *mut LinkedHSP) -> *mut LinkedHSP {
    blast_hsp_free((*x).hsp);
    sfree!(x);
    null_mut()
}

/// return true if p dominates y
pub unsafe extern "C-unwind" fn s_dominate_test(p: *mut LinkedHSP, y: *mut LinkedHSP) -> Boolean {
    let b1: i64 = (*p).begin as i64;
    let b2: i64 = (*y).begin as i64;
    let e1: i64 = (*p).end as i64;
    let e2: i64 = (*y).end as i64;
    let s1: i64 = (*(*p).hsp).score as i64;
    let s2: i64 = (*(*y).hsp).score as i64;
    let l1: i64 = e1 - b1;
    let l2: i64 = e2 - b2;
    let overlap: i64 = MIN(e1, e2) - MAX(b1, b2);
    let mut d: i64 = 0;

    // If not overlap by more than 50%
    if 2 * overlap < l2 {
        return FALSE;
    }

    /* the main criterion:
    2 * (%diff in score) + 1 * (%diff in length) */
    //Int8 d  = 3*s1*l1 + s1*l2 - s2*l1 - 3*s2*l2;
    d = 4 * s1 * l1 + 2 * s1 * l2 - 2 * s2 * l1 - 4 * s2 * l2;
    // If identical, use oid as tie breaker
    if s1 == s2 && b1 == b2 && l1 == l2 || d == 0 {
        if s1 != s2 {
            return (s1 > s2) as Boolean;
        }
        if (*p).sid != (*y).sid {
            return ((*p).sid < (*y).sid) as Boolean;
        }

        if (*(*p).hsp).subject.offset > (*(*y).hsp).subject.offset {
            return FALSE;
        }
        return TRUE;
    }

    if d < 0 {
        return FALSE;
    }

    TRUE
}

/// check how many hsps in list dominates y, and update merit of y accordingly
pub unsafe extern "C-unwind" fn s_full_pass(list: *mut LinkedHSP, y: *mut LinkedHSP) -> Boolean {
    let mut p: *mut LinkedHSP = list;
    while !p.is_null() {
        if s_dominate_test(p, y) != 0 {
            (*y).merit -= 1;
            if (*y).merit <= 0 {
                return FALSE;
            }
        }
        p = (*p).next;
    }
    TRUE
}

/// update merit for hsps in list; also returns the number of hsps in list
pub unsafe extern "C-unwind" fn s_process_hsp_list(list: *mut *mut LinkedHSP, y: *mut LinkedHSP) -> i32 {
    let mut num: i32 = 0;
    let mut p: *mut LinkedHSP = *list;
    let mut q: *mut LinkedHSP;
    let mut r: *mut LinkedHSP;
    q = p;
    while !p.is_null() {
        num += 1;
        r = p;
        p = (*p).next;
        if r != y && s_dominate_test(y, r) != 0 {
            (*r).merit -= 1;
            if (*r).merit <= 0 {
                if r == *list {
                    *list = p;
                    q = p;
                } else {
                    (*q).next = p;
                }
                num -= 1;
                s_hsp_free(r);
            } else {
                q = r;
            }
        } else {
            q = r;
        }
    }
    num
}

/// decrease merit for all hsps in list; also returns the number of hsps in list
pub unsafe extern "C-unwind" fn s_mark_down_hsp_list(list: *mut *mut LinkedHSP) -> i32 {
    let mut num: i32 = 0;
    let mut p: *mut LinkedHSP = *list;
    let mut q: *mut LinkedHSP;
    let mut r: *mut LinkedHSP;
    q = p;
    while !p.is_null() {
        num += 1;
        r = p;
        p = (*p).next;
        (*r).merit -= 1;
        if (*r).merit <= 0 {
            if r == *list {
                *list = p;
                q = p;
            } else {
                (*q).next = p;
            }
            num -= 1;
            s_hsp_free(r);
        } else {
            q = r;
        }
    }
    num
}

/// add an hsp to the front of hsp list
pub unsafe extern "C-unwind" fn s_add_hs_pto_list(list: *mut *mut LinkedHSP, y: *mut LinkedHSP) {
    (*y).next = *list;
    *list = y;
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

/// Memory management layer (may be changed later)
pub unsafe extern "C-unwind" fn s_get_node() -> *mut CTreeNode {
    calloc(1, size_of::<CTreeNode>()).cast()
}

pub unsafe extern "C-unwind" fn s_ret_node(mut node: *mut CTreeNode) -> *mut CTreeNode {
    sfree!(node);
    null_mut()
}

/// functions to manipulate Culling Tree (private)
pub type ECTreeChild = u32;
pub const eLeft: ECTreeChild = 0;
pub const eRight: ECTreeChild = eLeft + 1;

/// Allocate and return a new node for use
pub unsafe extern "C-unwind" fn s_c_tree_node_new(parent: *mut CTreeNode, dir: ECTreeChild) -> *mut CTreeNode {
    let midpt: i32;
    let node: *mut CTreeNode = s_get_node();

    (*node).left = null_mut();
    (*node).right = null_mut();
    (*node).hsplist = null_mut();

    if parent.is_null() {
        return node;
    }

    midpt = ((*parent).begin + (*parent).end) / 2;
    if dir == eLeft {
        (*node).begin = (*parent).begin;
        (*node).end = midpt;
    } else {
        (*node).begin = midpt;
        (*node).end = (*parent).end;
    }
    node
}

/// Free an individual node
pub unsafe extern "C-unwind" fn s_c_tree_node_free(node: *mut CTreeNode) -> *mut CTreeNode {
    debug_assert!((*node).left.is_null());
    debug_assert!((*node).right.is_null());
    debug_assert!((*node).hsplist.is_null());
    s_ret_node(node)
}

/// Fork children from a node
pub unsafe extern "C-unwind" fn s_fork_children(node: *mut CTreeNode) {
    let mut child: *mut CTreeNode;
    let mut p: *mut LinkedHSP;
    let mut q: *mut LinkedHSP;
    let mut r: *mut LinkedHSP;
    let midpt: i32;

    debug_assert!(!node.is_null());
    debug_assert!((*node).left.is_null());
    debug_assert!((*node).right.is_null());

    p = (*node).hsplist;
    q = p; /* q is predecessor of p */
    midpt = ((*node).begin + (*node).end) / 2;
    while !p.is_null() {
        child = null_mut();
        r = p;
        if (*p).end < midpt {
            if (*node).left.is_null() {
                (*node).left = s_c_tree_node_new(node, eLeft);
            }
            child = (*node).left;
        } else if (*p).begin > midpt {
            if (*node).right.is_null() {
                (*node).right = s_c_tree_node_new(node, eRight);
            }
            child = (*node).right;
        }
        p = (*p).next;
        if !child.is_null() {
            /* remove r from parent list */
            if r == (*node).hsplist {
                (*node).hsplist = p;
                q = p;
            } else {
                (*q).next = p;
            }
            /* and put it on the child */
            s_add_hs_pto_list(&raw mut (*child).hsplist, r);
        } else {
            q = r;
        }
    }
}

/// recursively decrease the merit of all hsps within a subtree,
/// return TRUE if whole node is empty and should be deleted
pub unsafe extern "C-unwind" fn s_mark_down_c_tree(node: *mut *mut CTreeNode) {
    if (*node).is_null() {
        return;
    }

    s_mark_down_c_tree(&raw mut (**node).left);
    s_mark_down_c_tree(&raw mut (**node).right);
    if s_mark_down_hsp_list(&raw mut (**node).hsplist) <= 0
        && (**node).left.is_null()
        && (**node).right.is_null()
    {
        s_c_tree_node_free(*node);
        *node = null_mut();
    }
}

/// recursively search and update merit hsps in culling tree
/// due to addition of hsp x
pub unsafe extern "C-unwind" fn s_process_c_tree(node: *mut *mut CTreeNode, x: *mut LinkedHSP) {
    let midpt: i32;

    if (*node).is_null() {
        return;
    }

    /* first test if x includes the full range covered by node */
    if (*x).begin <= (**node).begin && (*x).end >= (**node).end {
        s_mark_down_c_tree(node);
        return;
    }

    /* if node reaches the leaves*/
    if (**node).left.is_null() && (**node).right.is_null() {
        if s_process_hsp_list(&raw mut (**node).hsplist, x) <= 0 {
            s_c_tree_node_free(*node);
            *node = null_mut();
        }
        return;
    }

    /* recursive case */
    midpt = ((**node).begin + (**node).end) / 2;
    if (*x).end < midpt {
        s_process_c_tree(&raw mut (**node).left, x);
    } else if (*x).begin > midpt {
        s_process_c_tree(&raw mut (**node).right, x);
    } else {
        s_process_c_tree(&raw mut (**node).left, x);
        s_process_c_tree(&raw mut (**node).right, x);
        if s_process_hsp_list(&raw mut (**node).hsplist, x) <= 0
            && (**node).left.is_null()
            && (**node).right.is_null()
        {
            s_c_tree_node_free(*node);
            *node = null_mut();
        }
    }
}

/// Allocate a tree
pub unsafe extern "C-unwind" fn s_c_tree_new(qlen: i32) -> *mut CTreeNode {
    let tree: *mut CTreeNode = s_c_tree_node_new(null_mut(), eLeft);
    (*tree).begin = 0;
    (*tree).end = qlen;
    tree
}

/// Recursively deallocate a tree, assuming all hsps are already ripped off
pub unsafe extern "C-unwind" fn s_c_tree_free(tree: *mut CTreeNode) -> *mut CTreeNode {
    if tree.is_null() {
        return null_mut();
    }

    debug_assert!((*tree).hsplist.is_null());

    (*tree).left = s_c_tree_free((*tree).left);
    (*tree).right = s_c_tree_free((*tree).right);
    s_c_tree_node_free(tree);
    null_mut()
}

/// Recursively rip off hsps into a link list
pub unsafe extern "C-unwind" fn s_rip_hsp_off_c_tree(tree: *mut CTreeNode) -> *mut LinkedHSP {
    let mut q: *mut LinkedHSP;
    let mut p: *mut LinkedHSP;

    if tree.is_null() {
        return null_mut();
    }

    q = (*tree).hsplist;
    (*tree).hsplist = null_mut();

    /* grab left child */
    if q.is_null() {
        q = s_rip_hsp_off_c_tree((*tree).left);
        p = q;
    } else {
        p = q;
        while !(*p).next.is_null() {
            p = (*p).next;
        }
        (*p).next = s_rip_hsp_off_c_tree((*tree).left);
    }

    /* grab right child */
    if q.is_null() {
        q = s_rip_hsp_off_c_tree((*tree).right);
    } else {
        while !(*p).next.is_null() {
            p = (*p).next;
        }
        (*p).next = s_rip_hsp_off_c_tree((*tree).right);
    }

    q
}

/// A full traverse to determine the merit of A,
/// in addition, insert A to the proper place if A is valid,
/// or return FALSE if A's merit decreases to zero
pub unsafe extern "C-unwind" fn s_save_hsp(mut tree: *mut CTreeNode, a: *mut LinkedHSP) -> Boolean {
    let mut midpt: i32;

    let x: *mut LinkedHSP;
    let mut node: *mut CTreeNode = core::ptr::null_mut();
    let k_num_hs_pto_fork: i32 = 20; /* number of HSP to trig forking children */

    debug_assert!(!tree.is_null());
    /* Descend the tree */
    while !tree.is_null() {
        debug_assert!((*tree).begin <= (*a).begin);
        debug_assert!((*tree).end >= (*a).end);

        if s_full_pass((*tree).hsplist, a) == 0 {
            return FALSE;
        }
        midpt = ((*tree).begin + (*tree).end) / 2;
        node = tree; /* record the last valid position */
        if (*a).end < midpt {
            tree = (*tree).left;
        } else if (*a).begin > midpt {
            tree = (*tree).right;
        } else {
            break;
        }
    }

    /* if we get here, A is valid. copy and insert A at node */
    x = s_hsp_copy(a);
    s_add_hs_pto_list(&raw mut (*node).hsplist, x);

    /* if this is the leaf, calculate update hsp number */
    if (*node).left.is_null() && (*node).right.is_null() {
        /* check for domination */
        if s_process_hsp_list(&raw mut (*node).hsplist, x) >= k_num_hs_pto_fork {
            /* fork this node into sub trees */
            s_fork_children(node);
        }
        return TRUE;
    }

    /* check domination */
    s_process_hsp_list(&raw mut (*node).hsplist, x);
    s_process_c_tree(&raw mut (*node).left, x);
    s_process_c_tree(&raw mut (*node).right, x);
    TRUE
}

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

/// Perform pre-run stage-specific initialization
/// @param data The internal data structure [in][out]
/// @param results The HSP results to operate on  [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_init(data: *mut c_void, _results: *mut c_void) -> i32 {
    let cull_data: *mut BlastHSPCullingData = data.cast();
    (*cull_data).c_tree = calloc((*cull_data).num_contexts as usize, size_of::<*mut CTreeNode>()).cast();
    0
}

/// Perform post-run clean-ups
/// @param data The buffered data structure [in]
/// @param results The HSP results to propagate [in][out]
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_final(data: *mut c_void, hsp_results: *mut c_void) -> i32 {
    let mut cid: i32;
    let mut qid: i32;
    let mut sid: i32;
    let mut id: i32;
    let mut new_allocated: i32;
    let cull_data: *mut BlastHSPCullingData = data.cast();
    let results: *mut BlastHSPResults = hsp_results.cast();
    let params: *mut BlastHSPCullingParams = (*cull_data).params;
    let c_tree: *mut *mut CTreeNode = (*cull_data).c_tree;
    let mut cull_list: *mut LinkedHSP;
    let mut p: *mut LinkedHSP;
    let mut hitlist: *mut BlastHitList;
    let mut list: *mut BlastHSPList = core::ptr::null_mut();
    let mut allocated: Boolean;
    let mut best_evalue: f64;
    let mut worst_evalue: f64;
    let mut low_score: i32;
    let k_start_value: i32 = 100;

    /* rip best hits off the best_list and put them to results */
    cid = 0;
    while cid < (*cull_data).num_contexts {
        if !(*c_tree.offset(cid as isize)).is_null() {
            qid = blast_get_query_index_from_context(cid, (*params).program);
            if (*(*results).hitlist_array.offset(qid as isize)).is_null() {
                *(*results).hitlist_array.offset(qid as isize) =
                    blast_hit_list_new((*params).prelim_hitlist_size);
            }
            hitlist = *(*results).hitlist_array.offset(qid as isize);

            /* collapse the linked hsps tree into one list and free the tree */
            cull_list = s_rip_hsp_off_c_tree(*c_tree.offset(cid as isize));
            *c_tree.offset(cid as isize) = s_c_tree_free(*c_tree.offset(cid as isize));

            /* insert hsp list into results */
            while !cull_list.is_null() {
                p = cull_list;
                /* test to see if new hsplist has already been allocated */
                allocated = FALSE;
                sid = 0;
                while sid < (*hitlist).hsplist_count {
                    list = *(*hitlist).hsplist_array.offset(sid as isize);
                    if (*p).sid == (*list).oid {
                        allocated = TRUE;
                        break;
                    }
                    sid += 1;
                }
                if allocated == 0 {
                    /* we must allocate a new hsplist*/
                    list = blast_hsp_list_new(0);
                    (*list).oid = (*p).sid;
                    (*list).query_index = qid;
                    if sid >= (*hitlist).hsplist_current {
                        /* we must increase the pool size as well */
                        new_allocated = MAX(k_start_value, 2 * sid);
                        (*hitlist).hsplist_array = realloc(
                            (*hitlist).hsplist_array.cast(),
                            new_allocated as usize * size_of::<*mut BlastHSPList>(),
                        )
                        .cast();
                        (*hitlist).hsplist_current = new_allocated;
                    }
                    *(*hitlist).hsplist_array.offset(sid as isize) = list;
                    (*hitlist).hsplist_count += 1;
                }
                /* put the new hsp into the array */
                id = (*list).hspcnt;
                if id >= (*list).allocated {
                    /* we must increase the list size */
                    new_allocated = 2 * id;
                    (*list).hsp_array = realloc(
                        (*list).hsp_array.cast(),
                        new_allocated as usize * size_of::<*mut BlastHSP>(),
                    )
                    .cast();
                    (*list).allocated = new_allocated;
                }
                p = cull_list;
                *(*list).hsp_array.offset(id as isize) = (*p).hsp;
                (*list).hspcnt += 1;
                cull_list = (*p).next;
                free(p.cast());
            }

            /* sort hsplist */
            worst_evalue = 0.0;
            low_score = INT4_MAX;
            sid = 0;
            while sid < (*hitlist).hsplist_count {
                list = *(*hitlist).hsplist_array.offset(sid as isize);
                best_evalue = INT4_MAX as f64;
                id = 0;
                while id < (*list).hspcnt {
                    best_evalue = MIN((**(*list).hsp_array.offset(id as isize)).evalue, best_evalue);
                    id += 1;
                }
                blast_hsp_list_sort_by_score(list);
                (*list).best_evalue = best_evalue;
                worst_evalue = MAX(worst_evalue, best_evalue);
                low_score = MIN((**(*list).hsp_array.add(0)).score, low_score);
                sid += 1;
            }
            (*hitlist).worst_evalue = worst_evalue;
            (*hitlist).low_score = low_score;
        }
        cid += 1;
    }
    sfree!((*cull_data).c_tree);
    (*cull_data).c_tree = null_mut();
    0
}

/// Perform writing task
/// ownership of the HSP list and sets the dereferenced pointer to NULL.
/// This is bascially a copy of s_BlastHSPCollectorRun with calls to
/// the culling function.
/// @param data To store results to [in][out]
/// @param hsplist Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_run(data: *mut c_void, hsp_list: *mut BlastHSPList) -> i32 {
    let mut i: i32;
    let mut qlen: i32;
    let mut a: LinkedHSP = core::mem::zeroed();

    let cull_data: *mut BlastHSPCullingData = data.cast();
    let params: *mut BlastHSPCullingParams = (*cull_data).params;
    let c_tree: *mut *mut CTreeNode = (*cull_data).c_tree;
    let is_blastn: Boolean = ((*params).program == eBlastTypeBlastn) as Boolean;
    if hsp_list.is_null() {
        return 0;
    }

    i = 0;
    while i < (*hsp_list).hspcnt {
        /* wrap the hsp with a LinkedHSP structure */
        a.hsp = *(*hsp_list).hsp_array.offset(i as isize);
        a.cid =
            if is_blastn != 0 { (*a.hsp).context - (*a.hsp).context % NUM_STRANDS } else { (*a.hsp).context };
        a.sid = (*hsp_list).oid;
        a.merit = (*params).culling_max;
        qlen = (*(*(*cull_data).query_info).contexts.offset((*a.hsp).context as isize)).query_length;
        if is_blastn != 0 && (*a.hsp).context % NUM_STRANDS != 0 {
            a.begin = qlen - (*a.hsp).query.end;
            a.end = qlen - (*a.hsp).query.offset;
        } else {
            a.begin = (*a.hsp).query.offset;
            a.end = (*a.hsp).query.end;
        }
        a.next = null_mut();

        if (*c_tree.offset(a.cid as isize)).is_null() {
            *c_tree.offset(a.cid as isize) = s_c_tree_new(qlen);
        }

        if s_save_hsp(*c_tree.offset(a.cid as isize), &raw mut a) != 0 {
            *(*hsp_list).hsp_array.offset(i as isize) = null_mut();
        }
        i += 1;
    }

    /* now all good hits have moved to tree, we can remove hsp_list */
    blast_hsp_list_free(hsp_list);

    0
}

/// Free the writer
/// @param writer The writer to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_free(mut writer: *mut BlastHSPWriter) -> *mut BlastHSPWriter {
    let data: *mut BlastHSPCullingData = (*writer).data.cast();
    sfree!((*data).params);
    sfree!((*writer).data);
    sfree!(writer);
    null_mut()
}

/// create the writer
/// @param params Pointer to the besthit parameter [in]
/// @param query_info BlastQueryInfo [in]
/// @return writer
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_new(
    params: *mut c_void,
    query_info: *mut BlastQueryInfo,
    _sequence: *mut BLAST_SequenceBlk,
) -> *mut BlastHSPWriter {
    let mut writer: *mut BlastHSPWriter = null_mut();
    let mut data: BlastHSPCullingData = core::mem::zeroed();

    /* culling algo needs query_info */
    if query_info.is_null() {
        return null_mut();
    }

    /* allocate space for writer */
    writer = malloc(size_of::<BlastHSPWriter>()).cast();

    /* fill up the function pointers */
    (*writer).init_fn_ptr = Some(s_blast_hsp_culling_init);
    (*writer).final_fn_ptr = Some(s_blast_hsp_culling_final);
    (*writer).free_fn_ptr = Some(s_blast_hsp_culling_free);
    (*writer).run_fn_ptr = Some(s_blast_hsp_culling_run);

    /* allocate for data structure */
    (*writer).data = malloc(size_of::<BlastHSPCullingData>());
    data.params = params.cast();
    data.query_info = query_info;
    data.num_contexts = (*query_info).last_context + 1;
    memcpy((*writer).data, (&raw mut data).cast(), size_of::<BlastHSPCullingData>());
    writer
}

/// The pipe version of best-hit writer.
/// @param data To store results to [in][out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_pipe_run(
    data: *mut c_void,
    results: *mut BlastHSPResults,
) -> i32 {
    let mut qid: i32;
    let mut sid: i32;
    let mut num_list: i32;
    let mut hsp_list: *mut BlastHSPList = null_mut();
    s_blast_hsp_culling_init(data, results.cast());
    qid = 0;
    while qid < (*results).num_queries {
        if (*(*results).hitlist_array.offset(qid as isize)).is_null() {
            qid += 1;
            continue;
        }
        num_list = (**(*results).hitlist_array.offset(qid as isize)).hsplist_count;
        sid = 0;
        while sid < num_list {
            hsp_list = *(**(*results).hitlist_array.offset(qid as isize)).hsplist_array.offset(sid as isize);
            blast_hsp_list_sort_by_evalue(hsp_list);
            (*hsp_list).best_evalue = (**(*hsp_list).hsp_array.add(0)).evalue;
            sid += 1;
        }
        blast_hit_list_sort_by_evalue(*(*results).hitlist_array.offset(qid as isize));
        qid += 1;
    }

    qid = 0;
    while qid < (*results).num_queries {
        if (*(*results).hitlist_array.offset(qid as isize)).is_null() {
            qid += 1;
            continue;
        }
        num_list = (**(*results).hitlist_array.offset(qid as isize)).hsplist_count;
        sid = 0;
        while sid < num_list {
            s_blast_hsp_culling_run(
                data,
                *(**(*results).hitlist_array.offset(qid as isize)).hsplist_array.offset(sid as isize),
            );
            *(**(*results).hitlist_array.offset(qid as isize)).hsplist_array.offset(sid as isize) =
                null_mut();
            sid += 1;
        }
        (**(*results).hitlist_array.offset(qid as isize)).hsplist_count = 0;
        blast_hit_list_free(*(*results).hitlist_array.offset(qid as isize));
        *(*results).hitlist_array.offset(qid as isize) = null_mut();
        qid += 1;
    }
    s_blast_hsp_culling_final(data, results.cast());
    0
}

/// Free the pipe
/// @param pipe The pipe to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_pipe_free(mut pipe: *mut BlastHSPPipe) -> *mut BlastHSPPipe {
    let data: *mut BlastHSPCullingData = (*pipe).data.cast();
    sfree!((*data).params);
    sfree!((*pipe).data);
    sfree!(pipe);
    null_mut()
}

/// create the pipe
/// @param params Pointer to the besthit parameter [in]
/// @param query_info BlastQueryInfo [in]
/// @return pipe
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_pipe_new(
    params: *mut c_void,
    query_info: *mut BlastQueryInfo,
) -> *mut BlastHSPPipe {
    let mut pipe: *mut BlastHSPPipe = null_mut();
    let mut data: BlastHSPCullingData = core::mem::zeroed();

    /* culling algo needs query_info */
    if query_info.is_null() {
        return null_mut();
    }

    /* allocate space for writer */
    pipe = malloc(size_of::<BlastHSPPipe>()).cast();

    /* fill up the function pointers */
    (*pipe).run_fn_ptr = Some(s_blast_hsp_culling_pipe_run);
    (*pipe).free_fn_ptr = Some(s_blast_hsp_culling_pipe_free);

    /* allocate for data structure */
    (*pipe).data = malloc(size_of::<BlastHSPCullingData>());
    data.params = params.cast();
    data.query_info = query_info;
    data.num_contexts = (*query_info).last_context + 1;
    memcpy((*pipe).data, (&raw mut data).cast(), size_of::<BlastHSPCullingData>());
    (*pipe).next = null_mut();

    pipe
}

/// The following are exported functions to be used by APP
pub unsafe extern "C-unwind" fn blast_hsp_culling_params_new(
    hit_options: *const BlastHitSavingOptions,
    culling_opts: *const BlastHSPCullingOptions,
    composition_based_stats: i32,
    gapped_calculation: Boolean,
) -> *mut BlastHSPCullingParams {
    let mut collector_params: *mut BlastHSPCollectorParams =
        blast_hsp_collector_params_new(hit_options, composition_based_stats, gapped_calculation);

    let mut retval: *mut BlastHSPCullingParams = null_mut();
    retval = malloc(size_of::<BlastHSPCullingParams>()).cast();
    (*retval).culling_max = (*culling_opts).max_hits;

    (*retval).prelim_hitlist_size = (*collector_params).prelim_hitlist_size;
    (*retval).hsp_num_max = (*collector_params).hsp_num_max;
    (*retval).program = (*collector_params).program;
    collector_params = blast_hsp_collector_params_free(collector_params);

    retval
}

/// Deallocates the BlastHSPCullingParams structure passed in
/// @param opts structure to deallocate [in]
/// @return NULL
pub unsafe extern "C-unwind" fn blast_hsp_culling_params_free(
    mut opts: *mut BlastHSPCullingParams,
) -> *mut BlastHSPCullingParams {
    if opts.is_null() {
        return null_mut();
    }
    sfree!(opts);
    null_mut()
}

/// WriterInfo and PipeInfo to create a best hit writer/pipe
/// @param params Specifies writer parameters. [in]
/// @return the newly allocated writer/pipe info
pub unsafe extern "C-unwind" fn blast_hsp_culling_info_new(
    params: *mut BlastHSPCullingParams,
) -> *mut BlastHSPWriterInfo {
    let writer_info: *mut BlastHSPWriterInfo = malloc(size_of::<BlastHSPWriterInfo>()).cast();
    (*writer_info).new_fn_ptr = Some(s_blast_hsp_culling_new);
    (*writer_info).params = params.cast();
    writer_info
}

pub unsafe extern "C-unwind" fn blast_hsp_culling_pipe_info_new(
    params: *mut BlastHSPCullingParams,
) -> *mut BlastHSPPipeInfo {
    let pipe_info: *mut BlastHSPPipeInfo = malloc(size_of::<BlastHSPPipeInfo>()).cast();
    (*pipe_info).new_fn_ptr = Some(s_blast_hsp_culling_pipe_new);
    (*pipe_info).params = params.cast();
    (*pipe_info).next = null_mut();
    pipe_info
}
