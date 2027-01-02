//! Port of `include/algo/blast/core/hspfilter_culling.h` and `src/algo/blast/core/hspfilter_culling.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::c_array::CArray;
use crate::algo::blast::core::blast_def::NUM_STRANDS;
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, blast_hit_list_new, blast_hit_list_sort_by_evalue, blast_hsp_list_new, blast_hsp_list_sort_by_evalue, blast_hsp_list_sort_by_score};
use crate::algo::blast::core::blast_hspfilter::{BlastHSPPipe, BlastHSPPipeFilter, BlastHSPWriter};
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
    pub query_info: Box<BlastQueryInfo>,
    /// number of contexts
    pub num_contexts: i32,
    /// forest of culling trees
    pub c_tree: Option<CArray<Option<Box<CTreeNode>>>>,
}

/// Perform pre-run stage-specific initialization
/// @param data The internal data structure [in][out]
/// @param results The HSP results to operate on  [in]
pub fn s_blast_hsp_culling_init(data: &mut BlastHSPCullingData, _results: &BlastHSPResults) -> i32 {
    data.c_tree = Some(CArray::with_defaults(data.num_contexts as usize));
    0
}

/// Perform post-run clean-ups
/// @param data The buffered data structure [in]
/// @param results The HSP results to propagate [in][out]
pub fn s_blast_hsp_culling_final(data: &mut BlastHSPCullingData, hsp_results: &mut BlastHSPResults) -> i32 {
    let params: BlastHSPCullingParams = **data.params.as_ref().unwrap();
    let mut c_tree = data.c_tree.take().unwrap();
    let k_start_value: i32 = 100;

    /* rip best hits off the best_list and put them to results */
    for cid in 0..data.num_contexts {
        if let Some(mut tree) = c_tree[cid as usize].take() {
            let qid: i32 = blast_get_query_index_from_context(cid, params.program);
            let hitlist = hsp_results.hit_lists_mut()[qid as usize]
                .get_or_insert_with(|| blast_hit_list_new(params.prelim_hitlist_size));

            /* collapse the linked hsps tree into one list and free the tree */
            let mut cull_list = s_rip_hsp_off_c_tree(Some(&mut tree));
            drop(tree);

            /* insert hsp list into results */
            while let Some(p) = cull_list {
                /* test to see if new hsplist has already been allocated */
                let sid = hitlist
                    .lists()
                    .iter()
                    .position(|list| list.as_ref().unwrap().oid == p.sid)
                    .unwrap_or(hitlist.hsplist_count as usize);
                if sid == hitlist.hsplist_count as usize {
                    /* we must allocate a new hsplist*/
                    let mut list = blast_hsp_list_new(0);
                    list.oid = p.sid;
                    list.query_index = qid;
                    if sid as i32 >= hitlist.hsplist_current {
                        /* we must increase the pool size as well */
                        hitlist.reallocate(MAX(k_start_value, 2 * sid as i32));
                    }
                    hitlist.hsplist_count += 1;
                    hitlist.lists_mut()[sid] = Some(list);
                }
                /* put the new hsp into the array */
                let list = hitlist.lists_mut()[sid].as_mut().unwrap();
                let id: i32 = list.hspcnt;
                if id >= list.allocated {
                    /* we must increase the list size */
                    list.reallocate(2 * id);
                }
                list.hspcnt += 1;
                list.hsps_mut()[id as usize] = Some(p.hsp);
                cull_list = p.next;
            }

            /* sort hsplist */
            let mut worst_evalue: f64 = 0.0;
            let mut low_score: i32 = INT4_MAX;
            for list in hitlist.lists_mut() {
                let list = list.as_mut().unwrap();
                let mut best_evalue: f64 = INT4_MAX as f64;
                for hsp in list.hsps() {
                    best_evalue = MIN(hsp.as_ref().unwrap().evalue, best_evalue);
                }
                blast_hsp_list_sort_by_score(Some(list));
                list.best_evalue = best_evalue;
                worst_evalue = MAX(worst_evalue, best_evalue);
                low_score = MIN(list.hsps()[0].as_ref().unwrap().score, low_score);
            }
            hitlist.worst_evalue = worst_evalue;
            hitlist.low_score = low_score;
        }
    }
    0
}

/// Perform writing task
/// ownership of the HSP list and sets the dereferenced pointer to NULL.
/// This is bascially a copy of s_BlastHSPCollectorRun with calls to
/// the culling function.
/// @param data To store results to [in][out]
/// @param hsplist Pointer to the HSP list to save in the collector. [in]
pub unsafe fn s_blast_hsp_culling_run(data: &mut BlastHSPCullingData, hsp_list: Option<Box<BlastHSPList>>) -> i32 {
    let cull_data = data;
    let params: BlastHSPCullingParams = **cull_data.params.as_ref().unwrap();
    let query_info = &*cull_data.query_info;
    let is_blastn = params.program == eBlastTypeBlastn;
    let Some(mut hsp_list) = hsp_list else {
        return 0;
    };

    let sid = hsp_list.oid;
    for hsp in hsp_list.hsps_mut() {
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
    drop(hsp_list);

    0
}

/// create the writer
/// @param params Pointer to the besthit parameter [in]
/// @param query_info BlastQueryInfo [in]
/// @return writer
pub fn s_blast_hsp_culling_new(params: Box<BlastHSPCullingParams>, query_info: &BlastQueryInfo) -> Box<BlastHSPWriter> {
    Box::new(BlastHSPWriter::Culling(BlastHSPCullingData {
        params: Some(params),
        query_info: Box::new(query_info.clone()),
        num_contexts: query_info.last_context() + 1,
        c_tree: None,
    }))
}

/// The pipe version of best-hit writer.
/// @param data To store results to [in][out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
pub unsafe fn s_blast_hsp_culling_pipe_run(
    data: &mut BlastHSPCullingData,
    results: &mut BlastHSPResults,
) -> i32 {
    s_blast_hsp_culling_init(data, &*results);
    for hit_list in results.hit_lists_mut().iter_mut().flatten() {
        for hsp_list in hit_list.lists_mut() {
            blast_hsp_list_sort_by_evalue(hsp_list.as_deref_mut());
            let hsp_list = hsp_list.as_mut().unwrap();
            hsp_list.best_evalue = hsp_list.hsps()[0].as_ref().unwrap().evalue;
        }
        blast_hit_list_sort_by_evalue(Some(hit_list));
    }

    for qid in 0..results.num_queries as usize {
        if let Some(mut hit_list) = results.hit_lists_mut()[qid].take() {
            for hsp_list in hit_list.lists_mut() {
                s_blast_hsp_culling_run(data, hsp_list.take());
            }
        }
    }
    s_blast_hsp_culling_final(data, results);
    0
}

/// create the pipe
/// @param params Pointer to the besthit parameter [in]
/// @param query_info BlastQueryInfo [in]
/// @return pipe
pub fn s_blast_hsp_culling_pipe_new(params: Box<BlastHSPCullingParams>, query_info: &BlastQueryInfo) -> Box<BlastHSPPipe> {
    Box::new(BlastHSPPipe {
        filter: BlastHSPPipeFilter::Culling(BlastHSPCullingData {
            params: Some(params),
            query_info: Box::new(query_info.clone()),
            num_contexts: query_info.last_context() + 1,
            c_tree: None,
        }),
        next: None,
    })
}

/// The following are exported functions to be used by APP
pub extern "C-unwind" fn blast_hsp_culling_params_new(
    hit_options: &BlastHitSavingOptions,
    culling_opts: &BlastHSPCullingOptions,
    composition_based_stats: i32,
    gapped_calculation: Boolean,
) -> Box<BlastHSPCullingParams> {
    let collector_params =
        blast_hsp_collector_params_new(Some(hit_options), composition_based_stats, gapped_calculation).unwrap();

    Box::new(BlastHSPCullingParams {
        culling_max: culling_opts.max_hits,
        prelim_hitlist_size: collector_params.prelim_hitlist_size,
        hsp_num_max: collector_params.hsp_num_max,
        program: collector_params.program,
    })
}

