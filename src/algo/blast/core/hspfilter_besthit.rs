//! Port of `include/algo/blast/core/hspfilter_besthit.h` and `src/algo/blast/core/hspfilter_besthit.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use crate::algo::blast::core::c_array::{CArray, free_box};
use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, BlastHitList, blast_hit_list_free, blast_hit_list_new, blast_hit_list_sort_by_evalue, blast_hit_list_update, blast_hsp_list_free, blast_hsp_list_new, blast_hsp_list_save_hsp, blast_hsp_list_sort_by_score, blast_hsp_num_max, blast_hsp_results_sort_by_evalue, get_prelim_hitlist_size};
use crate::algo::blast::core::blast_hspfilter::{BlastHSPPipe, BlastHSPPipeInfo, BlastHSPWriter, BlastHSPWriterInfo};
use crate::algo::blast::core::blast_options::{BlastHSPBestHitOptions, BlastHitSavingOptions};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_rps_blast};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_get_query_index_from_context, blast_query_info_get_query_length};
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/hspfilter_besthit.h =====

pub const kBestHit_OverhangDflt: f64 = 0.1;

pub const kBestHit_OverhangMin: f64 = 0.0;

pub const kBestHit_OverhangMax: f64 = 0.5;

pub const kBestHit_ScoreEdgeDflt: f64 = 0.1;

pub const kBestHit_ScoreEdgeMin: f64 = 0.0;

pub const kBestHit_ScoreEdgeMax: f64 = 0.5;

/// Keeps parameters used in best hit algorithm.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPBestHitParams {
    /// program type.
    pub program: EBlastProgramType,
    /// number of hits saved during preliminary
    /// part of search.
    pub prelim_hitlist_size: i32,
    /// number of HSPs to save per db sequence.
    pub hsp_num_max: i32,
    /// overhang used in condition 1.
    pub overhang: f64,
    /// fraction of score margin in condition 4
    pub score_edge: f64,
}

// ===== src/algo/blast/core/hspfilter_besthit.c =====

/// linked list of HSPs
///  used to keep best hits for each query.
#[repr(C)]
pub struct LinkedHSP_BH {
    pub hsp: Box<BlastHSP>,
    /// OID for hsp
    pub sid: i32,
    /// query offset in plus strand - overhang
    pub begin: i32,
    /// query end in plus strand + overhang
    pub end: i32,
    /// actual length
    pub len: i32,
    pub next: Option<Box<LinkedHSP_BH>>,
}

impl LinkedHSP_BH {
    /// Puts it before the first hit of `list` that doesn't begin before it
    fn insert_into(mut self: Box<Self>, mut list: &mut Option<Box<LinkedHSP_BH>>) {
        while list.as_ref().is_some_and(|p| p.begin < self.begin) {
            list = &mut list.as_mut().unwrap().next;
        }
        self.next = list.take();
        *list = Some(self);
    }
}

#[repr(C)]
pub struct BlastHSPBestHitData {
    /// parameters to control overhang
    pub params: Option<Box<BlastHSPBestHitParams>>,
    /// query info
    pub query_info: *mut BlastQueryInfo,
    /// buffer to store best hits
    pub best_list: Option<CArray<Option<Box<LinkedHSP_BH>>>>,
    /// field to record the number of hsps in each list
    pub num_hsps: Option<CArray<i32>>,
    /// max number of hsps to hold before pruning
    pub max_hsps: Option<CArray<i32>>,
}

impl BlastHSPBestHitData {
    /// The best hits of a query, and how many there are
    fn best_hits(&mut self, qid: i32) -> (&mut Option<Box<LinkedHSP_BH>>, &mut i32) {
        (
            &mut self.best_list.as_mut().unwrap()[qid as usize],
            &mut self.num_hsps.as_mut().unwrap()[qid as usize],
        )
    }
}

impl Drop for BlastHSPBestHitData {
    /// One after the other, because freeing a long list as a whole would go as deep
    fn drop(&mut self) {
        for list in self.best_list.iter_mut().flat_map(|lists| lists.iter_mut()) {
            while let Some(mut p) = list.take() {
                *list = p.next.take();
            }
        }
    }
}

/// Perform pre-run stage-specific initialization
/// @param data The internal data structure [in][out]
/// @param results The HSP results to operate on  [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_init(data: *mut c_void, hsp_results: *mut c_void) -> i32 {
    let bh_data = &mut *data.cast::<BlastHSPBestHitData>();
    let num_queries = (*hsp_results.cast::<BlastHSPResults>()).num_queries as usize;
    bh_data.best_list = Some(CArray::with_defaults(num_queries));
    bh_data.num_hsps = Some(CArray::with_defaults(num_queries));
    /* initially set this to 5 times num_seqs to keep */
    /* the max hsps to keep will eventually be determined adaptively */
    bh_data.max_hsps = Some(CArray::new(bh_data.params.as_ref().unwrap().prelim_hitlist_size * 2, num_queries));
    0
}

/// Export best_list to hitlist
/// @param qid The query index [in]
/// @param data The buffered data structure [in][out]
/// @param hit_list The hitlist to be populated [in][out]
pub unsafe extern "C-unwind" fn s_export_to_hitlist(
    qid: i32,
    bh_data: *mut BlastHSPBestHitData,
    hit_list: *mut BlastHitList,
) -> i32 {
    let bh_data = &mut *bh_data;
    let hsp_num_max = bh_data.params.as_ref().unwrap().hsp_num_max;
    let (best_list, num_hsps) = bh_data.best_hits(qid);
    let mut best_list = best_list.take();
    let mut tmp_hit_list: Box<BlastHitList> = Box::from_raw(blast_hit_list_new(*num_hsps));
    tmp_hit_list.hsplist_current = *num_hsps;
    tmp_hit_list.hsplist_array = Some(CArray::with_defaults(*num_hsps as usize));
    *num_hsps = 0;

    while let Some(p) = best_list {
        let sid = tmp_hit_list
            .lists_mut()
            .iter()
            .position(|list| list.as_ref().unwrap().oid == p.sid)
            .unwrap_or(tmp_hit_list.hsplist_count as usize);

        if sid == tmp_hit_list.hsplist_count as usize {
            let mut list: Box<BlastHSPList> = Box::from_raw(blast_hsp_list_new(hsp_num_max));
            list.oid = p.sid;
            list.query_index = qid;
            tmp_hit_list.hsplist_count += 1;
            tmp_hit_list.lists_mut()[sid] = Some(list);
        }

        let list = tmp_hit_list.lists_mut()[sid].as_deref_mut().unwrap();
        blast_hsp_list_save_hsp(list, Box::into_raw(p.hsp));
        best_list = p.next;
    }

    for list in tmp_hit_list.lists_mut() {
        blast_hit_list_update(hit_list, Box::into_raw(list.take().unwrap()));
    }

    0
}

/// Import hitlist to best_list (assuming all hsps are besthits)
/// @param qid The query index [in]
/// @param data The buffered data structure [in][out]
/// @param hit_list The hitlist to be populated [in][out]
pub unsafe extern "C-unwind" fn s_import_from_hitlist(
    qid: i32,
    bh_data: *mut BlastHSPBestHitData,
    hit_list: *mut BlastHitList,
) -> i32 {
    let bh_data = &mut *bh_data;
    let query_info = &*bh_data.query_info;
    let qlen: i32 = blast_query_info_get_query_length(query_info, bh_data.params.as_ref().unwrap().program, qid);
    let (best_list, num_hsps) = bh_data.best_hits(qid);

    for list in (*hit_list).lists_mut() {
        let mut list = list.take().unwrap();
        let sid = list.oid;
        for hsp in list.hsps_mut() {
            let hsp = hsp.take().unwrap(); /* remove it from hsp_list */
            let begin = if query_info.contexts()[hsp.context as usize].frame < 0 {
                qlen - hsp.query.end
            } else {
                hsp.query.offset
            };
            let len = hsp.query.end - hsp.query.offset;
            Box::new(LinkedHSP_BH { hsp, sid, begin, end: begin + len, len, next: None }).insert_into(best_list);
            *num_hsps += 1;
        }
    }

    let max_hsps = *num_hsps * 2;
    bh_data.max_hsps.as_mut().unwrap()[qid as usize] = max_hsps;

    0
}

/// Perform post-run clean-ups
/// Blast_HSPListFree(hsp_list);
/// @param data The buffered data structure [in]
/// @param results The HSP results to propagate [in][out]
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_final(data: *mut c_void, hsp_results: *mut c_void) -> i32 {
    let mut qid: i32;
    let mut sid: i32;
    let bh_data: *mut BlastHSPBestHitData = data.cast();
    let results: *mut BlastHSPResults = hsp_results.cast();
    let mut hitlist: *mut BlastHitList;

    /* rip best hits off the best_list and put them to results */
    qid = 0;
    while qid < (*results).num_queries {
        let (best_list, num_hsps) = (*bh_data).best_hits(qid);
        if best_list.is_some() {
            let num_hsps = *num_hsps;
            if (*(*results).hit_lists_ptr().offset(qid as isize)).is_null() {
                *(*results).hit_lists_ptr().offset(qid as isize) =
                    blast_hit_list_new((&(*bh_data).params).as_ref().unwrap().prelim_hitlist_size);
            }
            hitlist = blast_hit_list_new(num_hsps);

            s_export_to_hitlist(qid, bh_data, hitlist);
            /* sort hsplists */
            sid = 0;
            while sid < (*hitlist).hsplist_count {
                blast_hsp_list_sort_by_score(*(*hitlist).lists_ptr().offset(sid as isize));
                sid += 1;
            }
            blast_hit_list_sort_by_evalue(hitlist);
            sid = 0;
            while sid < (*hitlist).hsplist_count {
                blast_hit_list_update(
                    *(*results).hit_lists_ptr().offset(qid as isize),
                    *(*hitlist).lists_ptr().offset(sid as isize),
                );
                *(*hitlist).lists_ptr().offset(sid as isize) = null_mut();
                sid += 1;
            }
            blast_hit_list_free(hitlist);
        }
        qid += 1;
    }

    (*bh_data).best_list = None;
    (*bh_data).num_hsps = None;
    (*bh_data).max_hsps = None;
    0
}

/// Perform writing task, will save best hits to best_list
/// @param data To store results to [in][out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_run(data: *mut c_void, hsp_list: *mut BlastHSPList) -> i32 {
    let bh_data = &mut *data.cast::<BlastHSPBestHitData>();
    let params: BlastHSPBestHitParams = **bh_data.params.as_ref().unwrap();
    let program: EBlastProgramType = params.program;
    let query_info = &*bh_data.query_info;

    if hsp_list.is_null() {
        return 0;
    }
    let param_overhang: f64 = params.overhang;
    let param_s: f64 = 1.0 - params.score_edge;

    let sid: i32 = (*hsp_list).oid;
    for new_hsp in (*hsp_list).hsps_mut() {
        let hsp = new_hsp.as_deref().unwrap();
        let qid: i32 = blast_get_query_index_from_context(hsp.context, program);
        let qlen: i32 = blast_query_info_get_query_length(query_info, program, qid);
        let (best_list, num_hsps) = bh_data.best_hits(qid);

        let mut begin: i32 = if query_info.contexts()[hsp.context as usize].frame < 0 {
            qlen - hsp.query.end
        } else {
            hsp.query.offset
        };
        let len_a: i32 = hsp.query.end - hsp.query.offset;
        let mut end: i32 = begin + len_a;
        let score_a: i32 = hsp.score;
        let evalue_a: f64 = hsp.evalue;
        let mut den_a: f64 = 1.0 * score_a as f64 / len_a as f64 / param_s;

        /* See if new hit A is bad */
        let mut bad = false;
        let mut p = best_list.as_deref();
        while let Some(b) = p && b.end < end {
            p = b.next.as_deref();
        }
        while let Some(b) = p && b.begin <= begin {
            /* check conditions */
            if b.end >= end && b.hsp.evalue <= evalue_a && 1.0 * b.hsp.score as f64 / b.len as f64 > den_a {
                /* condition 1 */
                /* condition 2 */
                /* condition 3 */
                /* the new hit is bad, do nothing */
                bad = true;
                break;
            }
            p = b.next.as_deref();
        }
        if bad {
            continue;
        }

        /* See if new hit A makes some old hits bad */
        let mut overhang: i32 = (2.0 * len_a as f64 * param_overhang / (1.0 - 2.0 * param_overhang)) as i32;
        let allowed_begin: i32 = begin - overhang;
        let allowed_end: i32 = end + overhang;
        overhang = (len_a as f64 * param_overhang) as i32;
        begin -= overhang;
        end += overhang;
        den_a = 1.0 * score_a as f64 / len_a as f64 * param_s;
        let mut p = &mut *best_list;
        while p.as_ref().is_some_and(|b| b.begin < allowed_begin) {
            p = &mut p.as_mut().unwrap().next;
        }
        while let Some(b) = p.as_deref_mut() && b.begin < allowed_end {
            /* check conditions */
            let overhang: i32 = (b.end - b.begin - b.len) / 2;
            if b.begin + overhang >= begin
                && b.end - overhang <= end
                && b.hsp.evalue >= evalue_a
                && (1.0 * b.hsp.score as f64 / b.len as f64) < den_a
            {
                /* condition 1 */
                /* condition 2 */
                /* condition 3 */
                /* remove it from best list */
                *p = b.next.take();
                *num_hsps -= 1;
            } else {
                p = &mut p.as_mut().unwrap().next;
            }
        }

        /* Insert hit A into the best_list and hit_list */
        let hsp = new_hsp.take().unwrap(); /* remove it from hsp_list */
        Box::new(LinkedHSP_BH { hsp, sid, begin, end, len: len_a, next: None }).insert_into(best_list);

        *num_hsps += 1;
        let num_hsps = *num_hsps;
        if num_hsps > bh_data.max_hsps.as_ref().unwrap()[qid as usize] {
            let hitlist: *mut BlastHitList = blast_hit_list_new(num_hsps);
            s_export_to_hitlist(qid, bh_data, hitlist);
            s_import_from_hitlist(qid, bh_data, hitlist);
            blast_hit_list_free(hitlist);
        }
    }

    /* now all qualified hits have been moved to best_list, we can remove hsp_list */
    blast_hsp_list_free(hsp_list);

    0
}

/// Perform writing task for RPS blast, will save best hits to best_list
/// @param data To store results to [in][out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_run_rps(data: *mut c_void, hsp_list: *mut BlastHSPList) -> i32 {
    let bh_data = &mut *data.cast::<BlastHSPBestHitData>();
    let params: BlastHSPBestHitParams = **bh_data.params.as_ref().unwrap();

    if hsp_list.is_null() {
        return 0;
    }
    let param_overhang: f64 = params.overhang;
    let param_s: f64 = 1.0 - params.score_edge;

    let qid: i32 = (*hsp_list).query_index;
    for new_hsp in (*hsp_list).hsps_mut() {
        let hsp = new_hsp.as_deref().unwrap();
        let best_list = &mut bh_data.best_list.as_mut().unwrap()[qid as usize];
        let mut begin: i32 = hsp.query.offset;
        let len_a: i32 = hsp.query.end - hsp.query.offset;
        let mut end: i32 = begin + len_a;
        let score_a: i32 = hsp.score;
        let evalue_a: f64 = hsp.evalue;
        let mut den_a: f64 = 1.0 * score_a as f64 / len_a as f64 / param_s;

        /* See if new hit A is bad */
        let mut bad = false;
        let mut p = best_list.as_deref();
        while let Some(b) = p && b.end < end {
            p = b.next.as_deref();
        }
        while let Some(b) = p && b.begin < begin {
            /* check conditions */
            if b.end >= end && b.hsp.evalue <= evalue_a && 1.0 * b.hsp.score as f64 / b.len as f64 > den_a {
                /* condition 1 */
                /* condition 2 */
                /* condition 3 */
                /* the new hit is bad, do nothing */
                bad = true;
                break;
            }
            p = b.next.as_deref();
        }
        if bad {
            continue;
        }

        /* See if new hit A makes some old hits bad */
        let mut overhang: i32 = (2.0 * len_a as f64 * param_overhang / (1.0 - 2.0 * param_overhang)) as i32;
        let allowed_begin: i32 = begin - overhang;
        let allowed_end: i32 = end + overhang;
        overhang = (len_a as f64 * param_overhang) as i32;
        begin -= overhang;
        end += overhang;
        den_a = 1.0 * score_a as f64 / len_a as f64 * param_s;
        let mut p = &mut *best_list;
        while p.as_ref().is_some_and(|b| b.begin < allowed_begin) {
            p = &mut p.as_mut().unwrap().next;
        }
        while let Some(b) = p.as_deref_mut() && b.begin < allowed_end {
            /* check conditions */
            let overhang: i32 = (b.end - b.begin - b.len) / 2;
            if b.begin + overhang >= begin
                && b.end - overhang <= end
                && b.hsp.evalue >= evalue_a
                && (1.0 * b.hsp.score as f64 / b.len as f64) < den_a
            {
                /* condition 1 */
                /* condition 2 */
                /* condition 3 */
                /* remove it from best list */
                *p = b.next.take();
            } else {
                p = &mut p.as_mut().unwrap().next;
            }
        }

        /* Insert hit A into the best_list and hit_list */
        let mut hsp = new_hsp.take().unwrap(); /* remove it from hsp_list */
        let sid = core::mem::replace(&mut hsp.context, qid);
        Box::new(LinkedHSP_BH { hsp, sid, begin, end, len: len_a, next: None }).insert_into(best_list);
    }

    /* now all qualified hits have been moved to best_list, we can remove hsp_list */
    blast_hsp_list_free(hsp_list);

    0
}

/// Free the writer
/// @param writer The writer to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_free(writer: *mut BlastHSPWriter) -> *mut BlastHSPWriter {
    free_box((*writer).data.cast::<BlastHSPBestHitData>());
    free_box(writer);
    null_mut()
}

/// create the writer
/// @param params Pointer to the besthit parameter [in]
/// @param query_info BlastQueryInfo [in]
/// @return writer
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_new(
    params: *mut c_void,
    query_info: *mut BlastQueryInfo,
    _sequence: *mut BLAST_SequenceBlk,
) -> *mut BlastHSPWriter {
    /* best hit algo needs query_info */
    if query_info.is_null() {
        return null_mut();
    }
    let params: Box<BlastHSPBestHitParams> = Box::from_raw(params.cast());

    Box::into_raw(Box::new(BlastHSPWriter {
        /* fill up the function pointers */
        init_fn_ptr: Some(s_blast_hsp_best_hit_init),
        final_fn_ptr: Some(s_blast_hsp_best_hit_final),
        free_fn_ptr: Some(s_blast_hsp_best_hit_free),
        run_fn_ptr: if blast_program_is_rps_blast(params.program) != 0 {
            Some(s_blast_hsp_best_hit_run_rps)
        } else {
            Some(s_blast_hsp_best_hit_run)
        },
        /* allocate for data structure */
        data: Box::into_raw(Box::new(BlastHSPBestHitData {
            params: Some(params),
            query_info,
            best_list: None,
            num_hsps: None,
            max_hsps: None,
        })).cast(),
    }))
}

/// The pipe version of best-hit writer.
/// @param data To store results to [in][out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_pipe_run(
    data: *mut c_void,
    results: *mut BlastHSPResults,
) -> i32 {
    let mut qid: i32;
    let mut sid: i32;
    let mut num_list: i32;
    s_blast_hsp_best_hit_init(data, results.cast());
    blast_hsp_results_sort_by_evalue(results);
    qid = 0;
    while qid < (*results).num_queries {
        if (*(*results).hit_lists_ptr().offset(qid as isize)).is_null() {
            qid += 1;
            continue;
        }
        num_list = (**(*results).hit_lists_ptr().offset(qid as isize)).hsplist_count;
        sid = 0;
        while sid < num_list {
            s_blast_hsp_best_hit_run(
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
    s_blast_hsp_best_hit_final(data, results.cast());
    0
}

/// Free the pipe
/// @param pipe The pipe to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_pipe_free(pipe: *mut BlastHSPPipe) -> *mut BlastHSPPipe {
    free_box((*pipe).data.cast::<BlastHSPBestHitData>());
    free_box(pipe);
    null_mut()
}

/// create the pipe
/// @param params Pointer to the besthit parameter [in]
/// @param query_info BlastQueryInfo [in]
/// @return pipe
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_pipe_new(
    params: *mut c_void,
    query_info: *mut BlastQueryInfo,
) -> *mut BlastHSPPipe {
    /* best hit algo needs query_info */
    if query_info.is_null() {
        return null_mut();
    }
    let params: Box<BlastHSPBestHitParams> = Box::from_raw(params.cast());

    Box::into_raw(Box::new(BlastHSPPipe {
        /* fill up the function pointers */
        run_fn_ptr: Some(s_blast_hsp_best_hit_pipe_run),
        free_fn_ptr: Some(s_blast_hsp_best_hit_pipe_free),
        /* allocate for data structure */
        data: Box::into_raw(Box::new(BlastHSPBestHitData {
            params: Some(params),
            query_info,
            best_list: None,
            num_hsps: None,
            max_hsps: None,
        })).cast(),
        next: null_mut(),
    }))
}

/// The following are exported functions to be used by APP
pub unsafe extern "C-unwind" fn blast_hsp_best_hit_params_new(
    hit_options: *const BlastHitSavingOptions,
    best_hit_opts: *const BlastHSPBestHitOptions,
    composition_based_stats: i32,
    gapped_calculation: Boolean,
) -> Box<BlastHSPBestHitParams> {
    Box::new(BlastHSPBestHitParams {
        prelim_hitlist_size: get_prelim_hitlist_size((*hit_options).hitlist_size, composition_based_stats, gapped_calculation),
        hsp_num_max: blast_hsp_num_max(gapped_calculation, hit_options),
        program: (*hit_options).program_number,
        overhang: (*best_hit_opts).overhang,
        score_edge: (*best_hit_opts).score_edge,
    })
}

/// WriterInfo and PipeInfo to create a best hit writer/pipe
/// @param params Specifies writer parameters. [in]
/// @return the newly allocated writer/pipe info
pub unsafe extern "C-unwind" fn blast_hsp_best_hit_info_new(params: Option<Box<BlastHSPBestHitParams>>) -> *mut BlastHSPWriterInfo {
    Box::into_raw(Box::new(BlastHSPWriterInfo {
        new_fn_ptr: Some(s_blast_hsp_best_hit_new),
        params: params.map_or(null_mut(), |params| Box::into_raw(params).cast()),
    }))
}

pub unsafe extern "C-unwind" fn blast_hsp_best_hit_pipe_info_new(params: Option<Box<BlastHSPBestHitParams>>) -> *mut BlastHSPPipeInfo {
    Box::into_raw(Box::new(BlastHSPPipeInfo {
        new_fn_ptr: Some(s_blast_hsp_best_hit_pipe_new),
        params: params.map_or(null_mut(), |params| Box::into_raw(params).cast()),
        next: null_mut(),
    }))
}
