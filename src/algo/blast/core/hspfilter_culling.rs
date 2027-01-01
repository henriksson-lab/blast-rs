//! Port of `include/algo/blast/core/hspfilter_culling.h` and `src/algo/blast/core/hspfilter_culling.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use crate::algo::blast::core::c_array::{CArray, free_box};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, NUM_STRANDS};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, BlastHitList, blast_hit_list_free, blast_hit_list_new, blast_hit_list_sort_by_evalue, blast_hsp_list_free, blast_hsp_list_new, blast_hsp_list_sort_by_evalue, blast_hsp_list_sort_by_score};
use crate::algo::blast::core::blast_hspfilter::{BlastHSPPipe, BlastHSPPipeInfo, BlastHSPWriter, BlastHSPWriterInfo};
use crate::algo::blast::core::blast_options::{BlastHSPCullingOptions, BlastHitSavingOptions};
use crate::algo::blast::core::blast_program::{EBlastProgramType, eBlastTypeBlastn};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_get_query_index_from_context};
use crate::algo::blast::core::hspfilter_collector::blast_hsp_collector_params_new;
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
pub struct LinkedHSP {
    pub hsp: Box<BlastHSP>,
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
    pub next: Option<Box<LinkedHSP>>,
}

/// return true if p dominates y
pub fn s_dominate_test(p: &LinkedHSP, y: &LinkedHSP) -> Boolean {
    let b1: i64 = p.begin as i64;
    let b2: i64 = y.begin as i64;
    let e1: i64 = p.end as i64;
    let e2: i64 = y.end as i64;
    let s1: i64 = p.hsp.score as i64;
    let s2: i64 = y.hsp.score as i64;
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
        if p.sid != y.sid {
            return (p.sid < y.sid) as Boolean;
        }

        if p.hsp.subject.offset > y.hsp.subject.offset {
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
pub fn s_full_pass(list: Option<&LinkedHSP>, y: &mut LinkedHSP) -> Boolean {
    let mut list = list;
    while let Some(p) = list {
        if s_dominate_test(p, y) != 0 {
            y.merit -= 1;
            if y.merit <= 0 {
                return FALSE;
            }
        }
        list = p.next.as_deref();
    }
    TRUE
}

/// update merit for hsps in list, which y is not part of yet; also returns the number of hsps in list
pub fn s_process_hsp_list(list: &mut Option<Box<LinkedHSP>>, y: &LinkedHSP) -> i32 {
    let mut num: i32 = 0;
    let mut p = list;
    while let Some(r) = p.as_deref_mut() {
        if s_dominate_test(y, r) != 0 {
            r.merit -= 1;
            if r.merit <= 0 {
                *p = r.next.take();
                continue;
            }
        }
        num += 1;
        p = &mut p.as_mut().unwrap().next;
    }
    num
}

/// decrease merit for all hsps in list; also returns the number of hsps in list
pub fn s_mark_down_hsp_list(list: &mut Option<Box<LinkedHSP>>) -> i32 {
    let mut num: i32 = 0;
    let mut p = list;
    while let Some(r) = p.as_deref_mut() {
        r.merit -= 1;
        if r.merit <= 0 {
            *p = r.next.take();
        } else {
            num += 1;
            p = &mut p.as_mut().unwrap().next;
        }
    }
    num
}

/// add an hsp to the front of hsp list
pub fn s_add_hs_pto_list(list: &mut Option<Box<LinkedHSP>>, mut y: Box<LinkedHSP>) {
    y.next = list.take();
    *list = Some(y);
}

/// definition of a Culling tree
#[repr(C)]
#[derive(Default)]
pub struct CTreeNode {
    /// left endpoint
    pub begin: i32,
    /// right endpoint
    pub end: i32,
    /// left child
    pub left: Option<Box<CTreeNode>>,
    /// right child
    pub right: Option<Box<CTreeNode>>,
    /// hsps belong to this node, start with low merits
    pub hsplist: Option<Box<LinkedHSP>>,
}

/// functions to manipulate Culling Tree (private)
pub type ECTreeChild = u32;
pub const eLeft: ECTreeChild = 0;
pub const eRight: ECTreeChild = eLeft + 1;

/// Allocate and return a new node for use
pub fn s_c_tree_node_new(parent: Option<&CTreeNode>, dir: ECTreeChild) -> Box<CTreeNode> {
    let mut node: Box<CTreeNode> = Box::default();

    let Some(parent) = parent else {
        return node;
    };

    let midpt: i32 = (parent.begin + parent.end) / 2;
    if dir == eLeft {
        node.begin = parent.begin;
        node.end = midpt;
    } else {
        node.begin = midpt;
        node.end = parent.end;
    }
    node
}

/// Fork children from a node
pub fn s_fork_children(node: &mut CTreeNode) {
    debug_assert!(node.left.is_none());
    debug_assert!(node.right.is_none());

    let mut hsplist = node.hsplist.take();
    let mut p = &mut hsplist;
    let midpt: i32 = (node.begin + node.end) / 2;
    while let Some(r) = p.as_deref() {
        let child = if r.end < midpt {
            if node.left.is_none() {
                node.left = Some(s_c_tree_node_new(Some(node), eLeft));
            }
            &mut node.left
        } else if r.begin > midpt {
            if node.right.is_none() {
                node.right = Some(s_c_tree_node_new(Some(node), eRight));
            }
            &mut node.right
        } else {
            p = &mut p.as_mut().unwrap().next;
            continue;
        };
        /* remove r from parent list */
        let mut r = p.take().unwrap();
        *p = r.next.take();
        /* and put it on the child */
        s_add_hs_pto_list(&mut child.as_mut().unwrap().hsplist, r);
    }
    node.hsplist = hsplist;
}

/// recursively decrease the merit of all hsps within a subtree,
/// return TRUE if whole node is empty and should be deleted
pub fn s_mark_down_c_tree(node: &mut Option<Box<CTreeNode>>) {
    let Some(n) = node.as_deref_mut() else {
        return;
    };

    s_mark_down_c_tree(&mut n.left);
    s_mark_down_c_tree(&mut n.right);
    if s_mark_down_hsp_list(&mut n.hsplist) <= 0 && n.left.is_none() && n.right.is_none() {
        *node = None;
    }
}

/// recursively search and update merit hsps in culling tree
/// due to addition of hsp x
pub fn s_process_c_tree(node: &mut Option<Box<CTreeNode>>, x: &LinkedHSP) {
    let Some(n) = node.as_deref_mut() else {
        return;
    };

    /* first test if x includes the full range covered by node */
    if x.begin <= n.begin && x.end >= n.end {
        s_mark_down_c_tree(node);
        return;
    }

    /* if node reaches the leaves*/
    if n.left.is_none() && n.right.is_none() {
        if s_process_hsp_list(&mut n.hsplist, x) <= 0 {
            *node = None;
        }
        return;
    }

    /* recursive case */
    let midpt: i32 = (n.begin + n.end) / 2;
    if x.end < midpt {
        s_process_c_tree(&mut n.left, x);
    } else if x.begin > midpt {
        s_process_c_tree(&mut n.right, x);
    } else {
        s_process_c_tree(&mut n.left, x);
        s_process_c_tree(&mut n.right, x);
        if s_process_hsp_list(&mut n.hsplist, x) <= 0 && n.left.is_none() && n.right.is_none() {
            *node = None;
        }
    }
}

/// Allocate a tree
pub fn s_c_tree_new(qlen: i32) -> Box<CTreeNode> {
    let mut tree: Box<CTreeNode> = s_c_tree_node_new(None, eLeft);
    tree.begin = 0;
    tree.end = qlen;
    tree
}

/// Recursively rip off hsps into a link list
pub fn s_rip_hsp_off_c_tree(tree: Option<&mut CTreeNode>) -> Option<Box<LinkedHSP>> {
    let tree = tree?;
    let mut q = tree.hsplist.take();

    /* grab left child, then right child, and put each at the end */
    let mut p = &mut q;
    for child in [&mut tree.left, &mut tree.right] {
        while p.is_some() {
            p = &mut p.as_mut().unwrap().next;
        }
        *p = s_rip_hsp_off_c_tree(child.as_deref_mut());
    }

    q
}

/// A full traverse to determine the merit of A,
/// in addition, insert A to the proper place if A is valid,
/// or return FALSE if A's merit decreases to zero
pub fn s_save_hsp(tree: &mut CTreeNode, mut a: LinkedHSP) -> Boolean {
    let k_num_hs_pto_fork: i32 = 20; /* number of HSP to trig forking children */

    /* Descend the tree */
    let mut node = tree; /* the last valid position */
    loop {
        debug_assert!(node.begin <= a.begin);
        debug_assert!(node.end >= a.end);

        if s_full_pass(node.hsplist.as_deref(), &mut a) == 0 {
            return FALSE;
        }
        let midpt: i32 = (node.begin + node.end) / 2;
        if a.end < midpt && node.left.is_some() {
            node = node.left.as_mut().unwrap();
        } else if a.begin > midpt && node.right.is_some() {
            node = node.right.as_mut().unwrap();
        } else {
            break;
        }
    }

    /* if we get here, A is valid. insert A at node, after the check for domination */
    let x = Box::new(a);

    /* if this is the leaf, calculate update hsp number */
    if node.left.is_none() && node.right.is_none() {
        /* check for domination */
        let num = s_process_hsp_list(&mut node.hsplist, &x) + 1;
        s_add_hs_pto_list(&mut node.hsplist, x);
        if num >= k_num_hs_pto_fork {
            /* fork this node into sub trees */
            s_fork_children(node);
        }
        return TRUE;
    }

    /* check domination */
    s_process_hsp_list(&mut node.hsplist, &x);
    s_process_c_tree(&mut node.left, &x);
    s_process_c_tree(&mut node.right, &x);
    s_add_hs_pto_list(&mut node.hsplist, x);
    TRUE
}

/// Auxillary data structure used by culling
#[repr(C)]
pub struct BlastHSPCullingData {
    /// parameters for culling.
    pub params: Option<Box<BlastHSPCullingParams>>,
    /// information about queries
    pub query_info: *mut BlastQueryInfo,
    /// number of contexts
    pub num_contexts: i32,
    /// forest of culling trees
    pub c_tree: Option<CArray<Option<Box<CTreeNode>>>>,
}

/// Perform pre-run stage-specific initialization
/// @param data The internal data structure [in][out]
/// @param results The HSP results to operate on  [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_init(data: *mut c_void, _results: *mut c_void) -> i32 {
    let cull_data: *mut BlastHSPCullingData = data.cast();
    (*cull_data).c_tree = Some(CArray::with_defaults((*cull_data).num_contexts as usize));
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
    let params: BlastHSPCullingParams = **(&(*cull_data).params).as_ref().unwrap();
    let mut c_tree = (*cull_data).c_tree.take().unwrap();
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
        if let Some(mut tree) = c_tree[cid as usize].take() {
            qid = blast_get_query_index_from_context(cid, params.program);
            if (*(*results).hit_lists_ptr().offset(qid as isize)).is_null() {
                *(*results).hit_lists_ptr().offset(qid as isize) =
                    blast_hit_list_new(params.prelim_hitlist_size);
            }
            hitlist = *(*results).hit_lists_ptr().offset(qid as isize);

            /* collapse the linked hsps tree into one list and free the tree */
            let mut cull_list = s_rip_hsp_off_c_tree(Some(&mut tree));
            drop(tree);

            /* insert hsp list into results */
            while let Some(p) = cull_list {
                /* test to see if new hsplist has already been allocated */
                allocated = FALSE;
                sid = 0;
                while sid < (*hitlist).hsplist_count {
                    list = *(*hitlist).lists_ptr().offset(sid as isize);
                    if p.sid == (*list).oid {
                        allocated = TRUE;
                        break;
                    }
                    sid += 1;
                }
                if allocated == 0 {
                    /* we must allocate a new hsplist*/
                    list = blast_hsp_list_new(0);
                    (*list).oid = p.sid;
                    (*list).query_index = qid;
                    if sid >= (*hitlist).hsplist_current {
                        /* we must increase the pool size as well */
                        new_allocated = MAX(k_start_value, 2 * sid);
                        (*hitlist).reallocate(new_allocated);
                    }
                    *(*hitlist).lists_ptr().offset(sid as isize) = list;
                    (*hitlist).hsplist_count += 1;
                }
                /* put the new hsp into the array */
                id = (*list).hspcnt;
                if id >= (*list).allocated {
                    /* we must increase the list size */
                    new_allocated = 2 * id;
                    (*list).reallocate(new_allocated);
                }
                *(*list).hsps_ptr().offset(id as isize) = Box::into_raw(p.hsp);
                (*list).hspcnt += 1;
                cull_list = p.next;
            }

            /* sort hsplist */
            worst_evalue = 0.0;
            low_score = INT4_MAX;
            sid = 0;
            while sid < (*hitlist).hsplist_count {
                list = *(*hitlist).lists_ptr().offset(sid as isize);
                best_evalue = INT4_MAX as f64;
                id = 0;
                while id < (*list).hspcnt {
                    best_evalue = MIN((**(*list).hsps_ptr().offset(id as isize)).evalue, best_evalue);
                    id += 1;
                }
                blast_hsp_list_sort_by_score(list);
                (*list).best_evalue = best_evalue;
                worst_evalue = MAX(worst_evalue, best_evalue);
                low_score = MIN((**(*list).hsps_ptr().add(0)).score, low_score);
                sid += 1;
            }
            (*hitlist).worst_evalue = worst_evalue;
            (*hitlist).low_score = low_score;
        }
        cid += 1;
    }
    0
}

/// Perform writing task
/// ownership of the HSP list and sets the dereferenced pointer to NULL.
/// This is bascially a copy of s_BlastHSPCollectorRun with calls to
/// the culling function.
/// @param data To store results to [in][out]
/// @param hsplist Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_run(data: *mut c_void, hsp_list: *mut BlastHSPList) -> i32 {
    let cull_data = &mut *data.cast::<BlastHSPCullingData>();
    let params: BlastHSPCullingParams = **cull_data.params.as_ref().unwrap();
    let query_info = &*cull_data.query_info;
    let is_blastn = params.program == eBlastTypeBlastn;
    if hsp_list.is_null() {
        return 0;
    }

    let sid = (*hsp_list).oid;
    for hsp in (*hsp_list).hsps_mut() {
        /* wrap the hsp with a LinkedHSP structure */
        let hsp = hsp.take().unwrap();
        let cid = if is_blastn { hsp.context - hsp.context % NUM_STRANDS } else { hsp.context };
        let qlen: i32 = query_info.contexts()[hsp.context as usize].query_length;
        let (begin, end) = if is_blastn && hsp.context % NUM_STRANDS != 0 {
            (qlen - hsp.query.end, qlen - hsp.query.offset)
        } else {
            (hsp.query.offset, hsp.query.end)
        };
        let a = LinkedHSP { hsp, cid, sid, begin, end, merit: params.culling_max, next: None };

        let tree = cull_data.c_tree.as_mut().unwrap()[cid as usize].get_or_insert_with(|| s_c_tree_new(qlen));
        s_save_hsp(tree, a);
    }

    /* now all good hits have moved to tree, we can remove hsp_list */
    blast_hsp_list_free(hsp_list);

    0
}

/// Free the writer
/// @param writer The writer to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_free(writer: *mut BlastHSPWriter) -> *mut BlastHSPWriter {
    free_box((*writer).data.cast::<BlastHSPCullingData>());
    free_box(writer);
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
    /* culling algo needs query_info */
    if query_info.is_null() {
        return null_mut();
    }
    let params: Box<BlastHSPCullingParams> = Box::from_raw(params.cast());

    Box::into_raw(Box::new(BlastHSPWriter {
        /* fill up the function pointers */
        init_fn_ptr: Some(s_blast_hsp_culling_init),
        final_fn_ptr: Some(s_blast_hsp_culling_final),
        free_fn_ptr: Some(s_blast_hsp_culling_free),
        run_fn_ptr: Some(s_blast_hsp_culling_run),
        /* allocate for data structure */
        data: Box::into_raw(Box::new(BlastHSPCullingData {
            params: Some(params),
            query_info,
            num_contexts: (*query_info).last_context() + 1,
            c_tree: None,
        })).cast(),
    }))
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
        if (*(*results).hit_lists_ptr().offset(qid as isize)).is_null() {
            qid += 1;
            continue;
        }
        num_list = (**(*results).hit_lists_ptr().offset(qid as isize)).hsplist_count;
        sid = 0;
        while sid < num_list {
            hsp_list = *(**(*results).hit_lists_ptr().offset(qid as isize)).lists_ptr().offset(sid as isize);
            blast_hsp_list_sort_by_evalue(hsp_list);
            (*hsp_list).best_evalue = (**(*hsp_list).hsps_ptr().add(0)).evalue;
            sid += 1;
        }
        blast_hit_list_sort_by_evalue(*(*results).hit_lists_ptr().offset(qid as isize));
        qid += 1;
    }

    qid = 0;
    while qid < (*results).num_queries {
        if (*(*results).hit_lists_ptr().offset(qid as isize)).is_null() {
            qid += 1;
            continue;
        }
        num_list = (**(*results).hit_lists_ptr().offset(qid as isize)).hsplist_count;
        sid = 0;
        while sid < num_list {
            s_blast_hsp_culling_run(
                data,
                *(**(*results).hit_lists_ptr().offset(qid as isize)).lists_ptr().offset(sid as isize),
            );
            *(**(*results).hit_lists_ptr().offset(qid as isize)).lists_ptr().offset(sid as isize) =
                null_mut();
            sid += 1;
        }
        (**(*results).hit_lists_ptr().offset(qid as isize)).hsplist_count = 0;
        blast_hit_list_free(*(*results).hit_lists_ptr().offset(qid as isize));
        *(*results).hit_lists_ptr().offset(qid as isize) = null_mut();
        qid += 1;
    }
    s_blast_hsp_culling_final(data, results.cast());
    0
}

/// Free the pipe
/// @param pipe The pipe to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_hsp_culling_pipe_free(pipe: *mut BlastHSPPipe) -> *mut BlastHSPPipe {
    free_box((*pipe).data.cast::<BlastHSPCullingData>());
    free_box(pipe);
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
    /* culling algo needs query_info */
    if query_info.is_null() {
        return null_mut();
    }
    let params: Box<BlastHSPCullingParams> = Box::from_raw(params.cast());

    Box::into_raw(Box::new(BlastHSPPipe {
        /* fill up the function pointers */
        run_fn_ptr: Some(s_blast_hsp_culling_pipe_run),
        free_fn_ptr: Some(s_blast_hsp_culling_pipe_free),
        /* allocate for data structure */
        data: Box::into_raw(Box::new(BlastHSPCullingData {
            params: Some(params),
            query_info,
            num_contexts: (*query_info).last_context() + 1,
            c_tree: None,
        })).cast(),
        next: null_mut(),
    }))
}

/// The following are exported functions to be used by APP
pub unsafe extern "C-unwind" fn blast_hsp_culling_params_new(
    hit_options: *const BlastHitSavingOptions,
    culling_opts: *const BlastHSPCullingOptions,
    composition_based_stats: i32,
    gapped_calculation: Boolean,
) -> Box<BlastHSPCullingParams> {
    let collector_params =
        blast_hsp_collector_params_new(hit_options, composition_based_stats, gapped_calculation).unwrap();

    Box::new(BlastHSPCullingParams {
        culling_max: (*culling_opts).max_hits,
        prelim_hitlist_size: collector_params.prelim_hitlist_size,
        hsp_num_max: collector_params.hsp_num_max,
        program: collector_params.program,
    })
}

/// WriterInfo and PipeInfo to create a best hit writer/pipe
/// @param params Specifies writer parameters. [in]
/// @return the newly allocated writer/pipe info
pub unsafe extern "C-unwind" fn blast_hsp_culling_info_new(params: Option<Box<BlastHSPCullingParams>>) -> *mut BlastHSPWriterInfo {
    Box::into_raw(Box::new(BlastHSPWriterInfo {
        new_fn_ptr: Some(s_blast_hsp_culling_new),
        params: params.map_or(null_mut(), |params| Box::into_raw(params).cast()),
    }))
}

pub unsafe extern "C-unwind" fn blast_hsp_culling_pipe_info_new(params: Option<Box<BlastHSPCullingParams>>) -> *mut BlastHSPPipeInfo {
    Box::into_raw(Box::new(BlastHSPPipeInfo {
        new_fn_ptr: Some(s_blast_hsp_culling_pipe_new),
        params: params.map_or(null_mut(), |params| Box::into_raw(params).cast()),
        next: null_mut(),
    }))
}
