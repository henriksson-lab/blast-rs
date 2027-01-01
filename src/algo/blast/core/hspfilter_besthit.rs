//! Port of `include/algo/blast/core/hspfilter_besthit.h` and `src/algo/blast/core/hspfilter_besthit.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, free, malloc, memcpy};
use crate::algo::blast::core::c_array::CArray;
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, sfree};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, BlastHitList, blast_hit_list_free, blast_hit_list_new, blast_hit_list_sort_by_evalue, blast_hit_list_update, blast_hsp_free, blast_hsp_list_free, blast_hsp_list_new, blast_hsp_list_save_hsp, blast_hsp_list_sort_by_score, blast_hsp_num_max, blast_hsp_results_sort_by_evalue, get_prelim_hitlist_size};
use crate::algo::blast::core::blast_hspfilter::{BlastHSPPipe, BlastHSPPipeInfo, BlastHSPWriter, BlastHSPWriterInfo};
use crate::algo::blast::core::blast_options::{BlastHSPBestHitOptions, BlastHitSavingOptions};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_rps_blast};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_get_query_index_from_context, blast_query_info_get_query_length};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, TRUE};
use ncbi_toolkit::c_compat::pre_inc;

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
#[derive(Clone, Copy)]
pub struct LinkedHSP_BH {
    pub hsp: *mut BlastHSP,
    /// OID for hsp
    pub sid: i32,
    /// query offset in plus strand - overhang
    pub begin: i32,
    /// query end in plus strand + overhang
    pub end: i32,
    /// actual length
    pub len: i32,
    pub next: *mut LinkedHSP_BH,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPBestHitData {
    /// parameters to control overhang
    pub params: *mut BlastHSPBestHitParams,
    /// query info
    pub query_info: *mut BlastQueryInfo,
    /// buffer to store best hits
    pub best_list: *mut *mut LinkedHSP_BH,
    /// field to record the number of hsps in each list
    pub num_hsps: *mut i32,
    /// max number of hsps to hold before pruning
    pub max_hsps: *mut i32,
}

/// Perform pre-run stage-specific initialization
/// @param data The internal data structure [in][out]
/// @param results The HSP results to operate on  [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_init(data: *mut c_void, hsp_results: *mut c_void) -> i32 {
    let mut i: i32;
    let bh_data: *mut BlastHSPBestHitData = data.cast();
    let results: *mut BlastHSPResults = hsp_results.cast();
    (*bh_data).best_list = calloc((*results).num_queries as usize, size_of::<*mut LinkedHSP_BH>()).cast();
    (*bh_data).num_hsps = calloc((*results).num_queries as usize, size_of::<i32>()).cast();
    (*bh_data).max_hsps = calloc((*results).num_queries as usize, size_of::<i32>()).cast();
    i = 0;
    while i < (*results).num_queries {
        /* initially set this to 5 times num_seqs to keep */
        /* the max hsps to keep will eventually be determined adaptively */
        *(*bh_data).max_hsps.offset(i as isize) = (*(*bh_data).params).prelim_hitlist_size * 2;
        i += 1;
    }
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
    let mut sid: i32;
    let mut allocated: Boolean;
    let mut best_list: *mut LinkedHSP_BH = *(*bh_data).best_list.offset(qid as isize);
    let mut p: *mut LinkedHSP_BH;
    let mut list: *mut BlastHSPList = core::ptr::null_mut();
    let tmp_hit_list: *mut BlastHitList = blast_hit_list_new(*(*bh_data).num_hsps.offset(qid as isize));
    (*tmp_hit_list).hsplist_current = *(*bh_data).num_hsps.offset(qid as isize);
    (*tmp_hit_list).hsplist_array = Some(CArray::with_defaults((*tmp_hit_list).hsplist_current as usize));

    while !best_list.is_null() {
        p = best_list;
        allocated = FALSE;
        sid = 0;
        while sid < (*tmp_hit_list).hsplist_count {
            list = *(*tmp_hit_list).lists_ptr().offset(sid as isize);
            if (*p).sid == (*list).oid {
                allocated = TRUE;
                break;
            }
            sid += 1;
        }

        if allocated == 0 {
            list = blast_hsp_list_new((*(*bh_data).params).hsp_num_max);
            (*list).oid = (*p).sid;
            (*list).query_index = qid;
            debug_assert!(sid < (*tmp_hit_list).hsplist_current);
            *(*tmp_hit_list).lists_ptr().offset(sid as isize) = list;
            (*tmp_hit_list).hsplist_count += 1;
        }

        blast_hsp_list_save_hsp(list, (*p).hsp);
        best_list = (*p).next;
        free(p.cast());
    }

    *(*bh_data).best_list.offset(qid as isize) = null_mut();
    *(*bh_data).num_hsps.offset(qid as isize) = 0;

    sid = 0;
    while sid < (*tmp_hit_list).hsplist_count {
        blast_hit_list_update(hit_list, *(*tmp_hit_list).lists_ptr().offset(sid as isize));
        *(*tmp_hit_list).lists_ptr().offset(sid as isize) = null_mut();
        sid += 1;
    }

    blast_hit_list_free(tmp_hit_list);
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
    let mut sid: i32;
    let mut id: i32;
    let mut best_list: *mut LinkedHSP_BH = *(*bh_data).best_list.offset(qid as isize);
    let mut p: *mut LinkedHSP_BH;
    let mut q: *mut LinkedHSP_BH;
    let mut r: *mut LinkedHSP_BH;
    let mut list: *mut BlastHSPList;
    let mut hsp: *mut BlastHSP;
    let qlen: i32 =
        blast_query_info_get_query_length(&*(*bh_data).query_info, (*(*bh_data).params).program, qid);

    sid = 0;
    while sid < (*hit_list).hsplist_count {
        list = *(*hit_list).lists_ptr().offset(sid as isize);
        id = 0;
        while id < (*list).hspcnt {
            hsp = *(*list).hsps_ptr().offset(id as isize);
            r = malloc(size_of::<LinkedHSP_BH>()).cast();
            (*r).hsp = hsp;
            (*r).sid = (*list).oid;
            (*r).begin = if (*(*bh_data).query_info).contexts()[(*hsp).context as usize].frame < 0 {
                qlen - (*hsp).query.end
            } else {
                (*hsp).query.offset
            };
            (*r).len = (*hsp).query.end - (*hsp).query.offset;
            (*r).end = (*r).begin + (*r).len;
            q = null_mut();
            p = best_list;
            while !p.is_null() && (*p).begin < (*r).begin {
                q = p;
                p = (*p).next;
            }
            (*r).next = p;
            *(*list).hsps_ptr().offset(id as isize) = null_mut(); /* remove it from hsp_list */
            if !q.is_null() {
                (*q).next = r;
            } else {
                *(*bh_data).best_list.offset(qid as isize) = r;
                best_list = *(*bh_data).best_list.offset(qid as isize);
            }
            *(*bh_data).num_hsps.offset(qid as isize) += 1;
            id += 1;
        }
        *(*hit_list).lists_ptr().offset(sid as isize) = blast_hsp_list_free(list);
        sid += 1;
    }

    *(*bh_data).max_hsps.offset(qid as isize) = *(*bh_data).num_hsps.offset(qid as isize) * 2;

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
    let best_list: *mut *mut LinkedHSP_BH = (*bh_data).best_list;
    let mut hitlist: *mut BlastHitList;

    /* rip best hits off the best_list and put them to results */
    qid = 0;
    while qid < (*results).num_queries {
        if !(*best_list.offset(qid as isize)).is_null() {
            if (*(*results).hit_lists_ptr().offset(qid as isize)).is_null() {
                *(*results).hit_lists_ptr().offset(qid as isize) =
                    blast_hit_list_new((*(*bh_data).params).prelim_hitlist_size);
            }
            hitlist = blast_hit_list_new(*(*bh_data).num_hsps.offset(qid as isize));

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

    sfree!((*bh_data).best_list);
    sfree!((*bh_data).num_hsps);
    sfree!((*bh_data).max_hsps);
    (*bh_data).best_list = null_mut();
    0
}

/// Perform writing task, will save best hits to best_list
/// @param data To store results to [in][out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_run(data: *mut c_void, hsp_list: *mut BlastHSPList) -> i32 {
    let mut i: i32;
    let mut qid: i32;
    let mut qlen: i32;
    let mut begin: i32;
    let mut end: i32;
    let mut len_a: i32;
    let mut len_b: i32;
    let mut score_a: i32;
    let mut score_b: i32;
    let mut overhang: i32;
    let mut allowed_begin: i32;
    let mut allowed_end: i32;
    let mut den_a: f64;
    let mut evalue_a: f64;
    let mut evalue_b: f64;
    let param_overhang: f64;
    let param_s: f64;
    let mut hsp: *mut BlastHSP;
    let mut p: *mut LinkedHSP_BH;
    let mut q: *mut LinkedHSP_BH;
    let mut r: *mut LinkedHSP_BH;
    let mut bad: Boolean;

    let bh_data: *mut BlastHSPBestHitData = data.cast();
    let params: *mut BlastHSPBestHitParams = (*bh_data).params;
    let program: EBlastProgramType = (*params).program;
    let best_list: *mut *mut LinkedHSP_BH = (*bh_data).best_list;

    if hsp_list.is_null() {
        return 0;
    }
    param_overhang = (*params).overhang;
    param_s = 1.0 - (*params).score_edge;

    i = 0;
    while i < (*hsp_list).hspcnt {
        hsp = *(*hsp_list).hsps_ptr().offset(i as isize);
        qid = blast_get_query_index_from_context((*hsp).context, program);
        qlen = blast_query_info_get_query_length(&*(*bh_data).query_info, program, qid);

        begin = if (*(*bh_data).query_info).contexts()[(*hsp).context as usize].frame < 0 {
            qlen - (*hsp).query.end
        } else {
            (*hsp).query.offset
        };
        len_a = (*hsp).query.end - (*hsp).query.offset;
        end = begin + len_a;
        score_a = (*hsp).score;
        evalue_a = (*hsp).evalue;
        den_a = 1.0 * score_a as f64 / len_a as f64 / param_s;

        /* See if new hit A is bad */
        bad = FALSE;
        p = *best_list.offset(qid as isize);
        while !p.is_null() && (*p).end < end {
            p = (*p).next;
        }
        while !p.is_null() && (*p).begin <= begin {
            /* check conditions */
            len_b = (*p).len;
            score_b = (*(*p).hsp).score;
            evalue_b = (*(*p).hsp).evalue;
            if (*p).end >= end && evalue_b <= evalue_a && 1.0 * score_b as f64 / len_b as f64 > den_a {
                /* condition 1 */
                /* condition 2 */
                /* condition 3 */
                /* the new hit is bad, do nothing */
                bad = TRUE;
                break;
            }
            p = (*p).next;
        }
        if bad != 0 {
            i += 1;
            continue;
        }

        /* See if new hit A makes some old hits bad */
        overhang = (2.0 * len_a as f64 * param_overhang / (1.0 - 2.0 * param_overhang)) as i32;
        allowed_begin = begin - overhang;
        allowed_end = end + overhang;
        overhang = (len_a as f64 * param_overhang) as i32;
        begin -= overhang;
        end += overhang;
        den_a = 1.0 * score_a as f64 / len_a as f64 * param_s;
        /* use q to remember node before p */
        q = null_mut();
        p = *best_list.offset(qid as isize);
        while !p.is_null() && (*p).begin < allowed_begin {
            q = p;
            p = (*p).next;
        }
        while !p.is_null() && (*p).begin < allowed_end {
            /* check conditions */
            len_b = (*p).len;
            score_b = (*(*p).hsp).score;
            overhang = ((*p).end - (*p).begin - len_b) / 2;
            evalue_b = (*(*p).hsp).evalue;
            if (*p).begin + overhang >= begin
                && (*p).end - overhang <= end
                && evalue_b >= evalue_a
                && (1.0 * score_b as f64 / len_b as f64) < den_a
            {
                /* condition 1 */
                /* condition 2 */
                /* condition 3 */
                /* remove it from best list */
                r = p;
                if !q.is_null() {
                    (*q).next = (*p).next;
                } else {
                    *best_list.offset(qid as isize) = (*p).next;
                }
                p = (*p).next;
                (*r).hsp = blast_hsp_free((*r).hsp);
                free(r.cast());
                *(*bh_data).num_hsps.offset(qid as isize) -= 1;
            } else {
                q = p;
                p = (*p).next;
            }
        }

        /* Insert hit A into the best_list and hit_list */
        q = null_mut();
        p = *best_list.offset(qid as isize);
        while !p.is_null() && (*p).begin < begin {
            q = p;
            p = (*p).next;
        }
        r = malloc(size_of::<LinkedHSP_BH>()).cast();
        (*r).hsp = hsp;
        (*r).sid = (*hsp_list).oid;
        (*r).begin = begin;
        (*r).end = end;
        (*r).len = len_a;
        (*r).next = p;
        *(*hsp_list).hsps_ptr().offset(i as isize) = null_mut(); /* remove it from hsp_list */
        if !q.is_null() {
            (*q).next = r;
        } else {
            *best_list.offset(qid as isize) = r;
        }

        if pre_inc!(*(*bh_data).num_hsps.offset(qid as isize)) > *(*bh_data).max_hsps.offset(qid as isize) {
            let hitlist: *mut BlastHitList = blast_hit_list_new(*(*bh_data).num_hsps.offset(qid as isize));
            s_export_to_hitlist(qid, bh_data, hitlist);
            s_import_from_hitlist(qid, bh_data, hitlist);
            blast_hit_list_free(hitlist);
        }
        i += 1;
    }

    /* now all qualified hits have been moved to best_list, we can remove hsp_list */
    blast_hsp_list_free(hsp_list);

    0
}

/// Perform writing task for RPS blast, will save best hits to best_list
/// @param data To store results to [in][out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_run_rps(data: *mut c_void, hsp_list: *mut BlastHSPList) -> i32 {
    let mut i: i32;
    let mut qid: i32;
    let mut begin: i32;
    let mut end: i32;
    let mut len_a: i32;
    let mut len_b: i32;
    let mut score_a: i32;
    let mut score_b: i32;
    let mut overhang: i32;
    let mut allowed_begin: i32;
    let mut allowed_end: i32;
    let mut den_a: f64;
    let mut evalue_a: f64;
    let mut evalue_b: f64;
    let param_overhang: f64;
    let param_s: f64;
    let mut hsp: *mut BlastHSP;
    let mut p: *mut LinkedHSP_BH;
    let mut q: *mut LinkedHSP_BH;
    let mut r: *mut LinkedHSP_BH;
    let mut bad: Boolean;

    let bh_data: *mut BlastHSPBestHitData = data.cast();
    let params: *mut BlastHSPBestHitParams = (*bh_data).params;
    let best_list: *mut *mut LinkedHSP_BH = (*bh_data).best_list;

    if hsp_list.is_null() {
        return 0;
    }
    param_overhang = (*params).overhang;
    param_s = 1.0 - (*params).score_edge;

    i = 0;
    while i < (*hsp_list).hspcnt {
        hsp = *(*hsp_list).hsps_ptr().offset(i as isize);
        qid = (*hsp_list).query_index;
        begin = (*hsp).query.offset;
        len_a = (*hsp).query.end - (*hsp).query.offset;
        end = begin + len_a;
        score_a = (*hsp).score;
        evalue_a = (*hsp).evalue;
        den_a = 1.0 * score_a as f64 / len_a as f64 / param_s;

        /* See if new hit A is bad */
        bad = FALSE;
        p = *best_list.offset(qid as isize);
        while !p.is_null() && (*p).end < end {
            p = (*p).next;
        }
        while !p.is_null() && (*p).begin < begin {
            /* check conditions */
            len_b = (*p).len;
            score_b = (*(*p).hsp).score;
            evalue_b = (*(*p).hsp).evalue;
            if (*p).end >= end && evalue_b <= evalue_a && 1.0 * score_b as f64 / len_b as f64 > den_a {
                /* condition 1 */
                /* condition 2 */
                /* condition 3 */
                /* the new hit is bad, do nothing */
                bad = TRUE;
                break;
            }
            p = (*p).next;
        }
        if bad != 0 {
            i += 1;
            continue;
        }

        /* See if new hit A makes some old hits bad */
        overhang = (2.0 * len_a as f64 * param_overhang / (1.0 - 2.0 * param_overhang)) as i32;
        allowed_begin = begin - overhang;
        allowed_end = end + overhang;
        overhang = (len_a as f64 * param_overhang) as i32;
        begin -= overhang;
        end += overhang;
        den_a = 1.0 * score_a as f64 / len_a as f64 * param_s;
        /* use q to remember node before p */
        q = null_mut();
        p = *best_list.offset(qid as isize);
        while !p.is_null() && (*p).begin < allowed_begin {
            q = p;
            p = (*p).next;
        }
        while !p.is_null() && (*p).begin < allowed_end {
            /* check conditions */
            len_b = (*p).len;
            score_b = (*(*p).hsp).score;
            overhang = ((*p).end - (*p).begin - len_b) / 2;
            evalue_b = (*(*p).hsp).evalue;
            if (*p).begin + overhang >= begin
                && (*p).end - overhang <= end
                && evalue_b >= evalue_a
                && (1.0 * score_b as f64 / len_b as f64) < den_a
            {
                /* condition 1 */
                /* condition 2 */
                /* condition 3 */
                /* remove it from best list */
                r = p;
                if !q.is_null() {
                    (*q).next = (*p).next;
                } else {
                    *best_list.offset(qid as isize) = (*p).next;
                }
                p = (*p).next;
                (*r).hsp = blast_hsp_free((*r).hsp);
                free(r.cast());
            } else {
                q = p;
                p = (*p).next;
            }
        }

        /* Insert hit A into the best_list and hit_list */
        q = null_mut();
        p = *best_list.offset(qid as isize);
        while !p.is_null() && (*p).begin < begin {
            q = p;
            p = (*p).next;
        }
        r = malloc(size_of::<LinkedHSP_BH>()).cast();
        (*r).hsp = hsp;
        (*r).sid = (*hsp).context;
        (*hsp).context = qid;
        (*r).begin = begin;
        (*r).end = end;
        (*r).len = len_a;
        (*r).next = p;
        *(*hsp_list).hsps_ptr().offset(i as isize) = null_mut(); /* remove it from hsp_list */
        if !q.is_null() {
            (*q).next = r;
        } else {
            *best_list.offset(qid as isize) = r;
        }
        i += 1;
    }

    /* now all qualified hits have been moved to best_list, we can remove hsp_list */
    blast_hsp_list_free(hsp_list);

    0
}

/// Free the writer
/// @param writer The writer to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_free(mut writer: *mut BlastHSPWriter) -> *mut BlastHSPWriter {
    let data: *mut BlastHSPBestHitData = (*writer).data.cast();
    sfree!((*data).params);
    sfree!((*writer).data);
    sfree!(writer);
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
    let mut writer: *mut BlastHSPWriter = null_mut();
    let mut data: BlastHSPBestHitData = core::mem::zeroed();
    let bh_param: *mut BlastHSPBestHitParams = params.cast();

    /* best hit algo needs query_info */
    if query_info.is_null() {
        return null_mut();
    }

    /* allocate space for writer */
    writer = malloc(size_of::<BlastHSPWriter>()).cast();

    /* fill up the function pointers */
    (*writer).init_fn_ptr = Some(s_blast_hsp_best_hit_init);
    (*writer).final_fn_ptr = Some(s_blast_hsp_best_hit_final);
    (*writer).free_fn_ptr = Some(s_blast_hsp_best_hit_free);
    (*writer).run_fn_ptr = if blast_program_is_rps_blast((*bh_param).program) != 0 {
        Some(s_blast_hsp_best_hit_run_rps as _)
    } else {
        Some(s_blast_hsp_best_hit_run as _)
    };

    /* allocate for data structure */
    (*writer).data = malloc(size_of::<BlastHSPBestHitData>());
    data.params = params.cast();
    data.query_info = query_info;
    memcpy((*writer).data, (&raw mut data).cast(), size_of::<BlastHSPBestHitData>());

    writer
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
pub unsafe extern "C-unwind" fn s_blast_hsp_best_hit_pipe_free(mut pipe: *mut BlastHSPPipe) -> *mut BlastHSPPipe {
    let data: *mut BlastHSPBestHitData = (*pipe).data.cast();
    sfree!((*data).params);
    sfree!((*pipe).data);
    sfree!(pipe);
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
    let mut pipe: *mut BlastHSPPipe = null_mut();
    let mut data: BlastHSPBestHitData = core::mem::zeroed();

    /* best hit algo needs query_info */
    if query_info.is_null() {
        return null_mut();
    }

    /* allocate space for writer */
    pipe = malloc(size_of::<BlastHSPPipe>()).cast();

    /* fill up the function pointers */
    (*pipe).run_fn_ptr = Some(s_blast_hsp_best_hit_pipe_run);
    (*pipe).free_fn_ptr = Some(s_blast_hsp_best_hit_pipe_free);

    /* allocate for data structure */
    (*pipe).data = malloc(size_of::<BlastHSPBestHitData>());
    data.params = params.cast();
    data.query_info = query_info;
    memcpy((*pipe).data, (&raw mut data).cast(), size_of::<BlastHSPBestHitData>());
    (*pipe).next = null_mut();

    pipe
}

/// The following are exported functions to be used by APP
pub unsafe extern "C-unwind" fn blast_hsp_best_hit_params_new(
    hit_options: *const BlastHitSavingOptions,
    best_hit_opts: *const BlastHSPBestHitOptions,
    composition_based_stats: i32,
    gapped_calculation: Boolean,
) -> *mut BlastHSPBestHitParams {
    let mut retval: *mut BlastHSPBestHitParams = null_mut();

    retval = malloc(size_of::<BlastHSPBestHitParams>()).cast();
    (*retval).prelim_hitlist_size =
        get_prelim_hitlist_size((*hit_options).hitlist_size, composition_based_stats, gapped_calculation);
    (*retval).hsp_num_max = blast_hsp_num_max(gapped_calculation, hit_options);
    (*retval).program = (*hit_options).program_number;
    (*retval).overhang = (*best_hit_opts).overhang;
    (*retval).score_edge = (*best_hit_opts).score_edge;
    retval
}

/// Deallocates the BlastHSPBestHitParams structure passed in
/// @param opts structure to deallocate [in]
/// @return NULL
pub unsafe extern "C-unwind" fn blast_hsp_best_hit_params_free(
    mut opts: *mut BlastHSPBestHitParams,
) -> *mut BlastHSPBestHitParams {
    if opts.is_null() {
        return null_mut();
    }
    sfree!(opts);
    null_mut()
}

/// WriterInfo and PipeInfo to create a best hit writer/pipe
/// @param params Specifies writer parameters. [in]
/// @return the newly allocated writer/pipe info
pub unsafe extern "C-unwind" fn blast_hsp_best_hit_info_new(
    params: *mut BlastHSPBestHitParams,
) -> *mut BlastHSPWriterInfo {
    let writer_info: *mut BlastHSPWriterInfo = malloc(size_of::<BlastHSPWriterInfo>()).cast();
    (*writer_info).new_fn_ptr = Some(s_blast_hsp_best_hit_new);
    (*writer_info).params = params.cast();
    writer_info
}

pub unsafe extern "C-unwind" fn blast_hsp_best_hit_pipe_info_new(
    params: *mut BlastHSPBestHitParams,
) -> *mut BlastHSPPipeInfo {
    let pipe_info: *mut BlastHSPPipeInfo = malloc(size_of::<BlastHSPPipeInfo>()).cast();
    (*pipe_info).new_fn_ptr = Some(s_blast_hsp_best_hit_pipe_new);
    (*pipe_info).params = params.cast();
    (*pipe_info).next = null_mut();
    pipe_info
}
