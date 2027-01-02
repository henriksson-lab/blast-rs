//! connect/ncbi_lb: Generic LB (load balancing) API
use super::ncbi_core_cxx::{X_RAND_MAX, x_rand};
use super::ncbi_server_info::*;
use super::ncbi_service::SSERV_IterTag;

pub struct SLB_Candidate {
    pub info: SSERV_Info,
    pub status: f64,
}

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

/// Chooses one of the candidates
pub fn lb_select(iter: &SSERV_IterTag, cand: &mut [SLB_Candidate], bonus: f64) -> usize {
    let (mut total, mut access, mut point, mut p) = (0.0, 0.0, 0.0, 0.0);
    let mut status;
    let mut i = 0;

    if iter.ismask || iter.ok_down || iter.ok_suppressed {
        return 0; /* first entry (DISPD: probably) fits */
    }
    let mut fixed = false;
    let n = cand.len();
    for (x_n, cand) in cand.iter_mut().enumerate() {
        let info = &cand.info;
        status = cand.status;
        let latch = iter.host != 0 && iter.host == info.host && (iter.port == 0 || iter.port == info.port);
        if latch || (!fixed && iter.host == 0 && info.coef < 0.0 && info.site & (fSERV_Local | fSERV_Private) != 0) {
            if !fixed && latch {
                fixed = latch;
                access = 0.0;
                point = 0.0;
            }
            if iter.pref != 0.0 || info.coef <= 0.0 {
                status *= bonus;
                if access < status && (iter.pref != 0.0 || info.coef < 0.0) {
                    access = status; /* always take the largest */
                    point = total + status; /* mark this local server */
                    p = -info.coef; /* NB: may end up negative */
                    i = x_n;
                }
            } else {
                /* assert(latch); */
                status *= info.coef;
            }
        }
        total += status;
        cand.status = total;
    }

    if fixed && iter.pref < 0.0 {
        /* fixed preference */
        status = access;
    } else {
        if iter.pref > 0.0 {
            if point > 0.0 && access > 0.0 && total != access {
                p = s_preference(iter.pref, access / total, n);
                status = total * p;
                p = total * (1.0 - p) / (total - access);
                for cand in &mut *cand {
                    if point <= cand.status {
                        cand.status = p * (cand.status - access) + status;
                    } else {
                        cand.status *= p;
                    }
                }
            }
            point = -1.0;
        }

        /* We take pre-chosen local server only if its status is not less
        than p% of the average remaining status; otherwise, we ignore
        the server, and apply the generic procedure by random seeding.*/
        if point <= 0.0 || access * (n as f64 - 1.0) < p * 0.01 * (total - access) {
            point = (total * x_rand() as f64) / X_RAND_MAX as f64;
        }

        total = 0.0;
        status = 0.0;
        i = 0;
        while i < n {
            if point <= cand[i].status {
                status = cand[i].status - total;
                break;
            }
            total = cand[i].status;
            i += 1;
        }
        /* with negative rates there may be none, which the original doesn't expect: it is the last one then */
        i = i.min(n - 1);
    }

    cand[i].status = status;

    i
}
