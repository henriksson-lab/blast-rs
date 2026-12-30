//! connect/ncbi_lb: Generic LB (load balancing) API
use super::ncbi_server_info::*;
use super::ncbi_service::SERV_ITER;
use core::ffi::c_void;

#[repr(C)]
pub struct SLB_Candidate {
    pub info: *const SSERV_Info,
    pub status: f64,
}

pub type FGetCandidate = unsafe fn(data: *mut c_void, i: usize) -> *mut SLB_Candidate;

/* Note parameters' ranges here:
 * 0.0 <= pref <= 1.0
 * 0.0 <  gap  <= 1.0
 * n >= 2
 * Hence, the formula below always yields in a value from the range [0..1].
 */
fn s_preference(pref: f64, gap: f64, n: usize) -> f64 {
    if gap >= pref {
        return gap;
    }
    let spread = 14.0 / (n as f64 + 12.0);
    if gap >= spread / n as f64 { pref } else { 2.0 / spread * gap * pref }
}

pub unsafe fn lb_select(iter: SERV_ITER, data: *mut c_void, get_candidate: FGetCandidate, bonus: f64) -> usize {
    let (mut total, mut access, mut point, mut p) = (0.0, 0.0, 0.0, 0.0);
    let mut status;
    let mut i = 0;

    if (*iter).ismask || (*iter).ok_down || (*iter).ok_suppressed {
        return 0; /* first entry (DISPD: probably) fits */
    }
    let mut cand: *mut SLB_Candidate = core::ptr::null_mut();
    let mut fixed = false;
    let mut n = 0;
    loop {
        let c = get_candidate(data, n);
        if c.is_null() {
            break;
        }
        cand = c;
        let info = (*cand).info;
        status = (*cand).status;
        let latch = (*iter).host != 0 && (*iter).host == (*info).host && ((*iter).port == 0 || (*iter).port == (*info).port);
        if latch || (!fixed && (*iter).host == 0 && (*info).coef < 0.0 && (*info).site & (fSERV_Local | fSERV_Private) != 0) {
            if !fixed && latch {
                fixed = latch;
                access = 0.0;
                point = 0.0;
            }
            if (*iter).pref != 0.0 || (*info).coef <= 0.0 {
                status *= bonus;
                if access < status && ((*iter).pref != 0.0 || (*info).coef < 0.0) {
                    access = status; /* always take the largest */
                    point = total + status; /* mark this local server */
                    p = -(*info).coef; /* NB: may end up negative */
                    i = n;
                }
            } else {
                /* assert(latch); */
                status *= (*info).coef;
            }
        }
        total += status;
        (*cand).status = total;
        n += 1;
    }

    if fixed && (*iter).pref < 0.0 {
        /* fixed preference */
        cand = get_candidate(data, i);
        status = access;
    } else {
        if (*iter).pref > 0.0 {
            if point > 0.0 && access > 0.0 && total != access {
                p = s_preference((*iter).pref, access / total, n);
                status = total * p;
                p = total * (1.0 - p) / (total - access);
                for i in 0..n {
                    cand = get_candidate(data, i);
                    if point <= (*cand).status {
                        (*cand).status = p * ((*cand).status - access) + status;
                    } else {
                        (*cand).status *= p;
                    }
                }
            }
            point = -1.0;
        }

        /* We take pre-chosen local server only if its status is not less
        than p% of the average remaining status; otherwise, we ignore
        the server, and apply the generic procedure by random seeding.*/
        if point <= 0.0 || access * (n as f64 - 1.0) < p * 0.01 * (total - access) {
            point = (total * libc::rand() as f64) / libc::RAND_MAX as f64;
        }

        total = 0.0;
        status = 0.0;
        i = 0;
        while i < n {
            cand = get_candidate(data, i);
            if point <= (*cand).status {
                status = (*cand).status - total;
                break;
            }
            total = (*cand).status;
            i += 1;
        }
    }

    debug_assert!(!cand.is_null() && i < n);
    (*cand).status = status;

    i
}
