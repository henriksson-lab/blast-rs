//! connect/ncbi_local: Low-level API to resolve NCBI service name to the server meta-address with the use of local registry.
//!
//! Left out: names of services with wildcards, see `ncbi_service`.
use super::ncbi_connutil::*;
use super::ncbi_dispd::x_seed;
use super::ncbi_lb::*;
use super::ncbi_priv::cs;
use super::ncbi_server_info::*;
use super::ncbi_service::*;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use crate::STR;
use core::ffi::{c_char, c_int, c_void};
use core::ptr::{null, null_mut};
use libc::{free, strcasecmp};

/// Default time that server info lasts
const LBSM_DEFAULT_TIME: TNCBI_Time = 30;
const LBSM_DEFAULT_RATE: f64 = 1000.0;

static s_op: SSERV_VTable = SSERV_VTable { get_next_info: s_get_next_info, update: None, reset: s_reset, close: s_close, mapper: c"LOCAL" };

struct SLOCAL_Data {
    cand: Vec<SLB_Candidate>,
    i_cand: usize,
    reset: bool,
}

unsafe fn s_add_service(info: *const SSERV_Info, data: &mut SLOCAL_Data) {
    let n = libc::rand() as usize % (data.cand.len() + 1);
    /* the one that was at "n" goes behind it */
    let at = if n < data.cand.len() { n + 1 } else { n };
    data.cand.insert(at, SLB_Candidate { info, status: 0.0 });
}

unsafe fn s_load_single_service(name: *const c_char, iter: SERV_ITER) -> bool {
    let it = &*iter;
    let types = it.types as TSERV_Type & !(fSERV_Stateless | fSERV_Firewall);
    let data = &mut *it.data.cast::<SLOCAL_Data>();
    let mut ok = false;

    let mut info: *mut SSERV_Info = null_mut();
    for n in 0..=100 {
        let mut buf = [0 as c_char; 1024];
        if !info.is_null() {
            free(info.cast());
            info = null_mut();
        }
        let key = cstring(&STR!(REG_CONN_LOCAL_SERVER.to_bytes(), "_", n.to_string()));
        let svc = conn_net_info_get_value(name, key.as_ptr(), buf.as_mut_ptr(), buf.len(), null());
        if svc.is_null() {
            continue;
        }
        info = serv_read_info_ex(svc, if it.ismask || it.reverse_dns { name } else { c"".as_ptr() }, false);
        if info.is_null() {
            continue;
        }
        let i = &mut *info;
        if it.external && i.site & (fSERV_Local | fSERV_Private) != 0 {
            continue; /* external mapping for local server not allowed */
        }
        if i.host == 0 || i.site & fSERV_Private != 0 {
            let localhost = sock_get_local_host_address(eDefault);
            if i.host == 0 {
                i.host = localhost;
            }
            if !it.ok_private && i.site & fSERV_Private != 0 && i.host != localhost {
                continue; /* private server */
            }
        }
        if !it.reverse_dns && i.type_ != fSERV_Dns {
            if types != fSERV_Any && types & i.type_ == 0 {
                continue; /* type doesn't match */
            }
            if types == fSERV_Any && i.type_ == fSERV_Dns {
                continue; /* DNS entries have to be req'd explicitly */
            }
            if it.types as TSERV_Type & fSERV_Stateless != 0 && i.mode & fSERV_Stateful != 0 {
                continue; /* skip stateful only servers */
            }
        }
        if i.rate == 0.0 {
            i.rate = LBSM_DEFAULT_RATE;
        }
        if i.time == 0 {
            i.time = LBSM_DEFAULT_TIME;
        }

        s_add_service(info, data);
        info = null_mut();
        ok = true;
    }
    if !info.is_null() {
        free(info.cast());
    }
    ok
}

unsafe fn s_load_services(iter: SERV_ITER) -> bool {
    let mut ok = s_load_single_service((*iter).name.as_ptr(), iter);
    if !ok || !(*iter).reverse_dns {
        return ok;
    }

    let mut services = [0 as c_char; 1024];
    let c = conn_net_info_get_value(null(), REG_CONN_LOCAL_SERVICES.as_ptr(), services.as_mut_ptr(), services.len(), null());
    if c.is_null() || *c == 0 {
        return ok;
    }

    ok = false;
    for s in cs(services.as_ptr()).split(|c| b" \t".contains(c)).filter(|s| !s.is_empty()) {
        let c = serv_service_name(cstring(s).as_ptr());
        if c.is_null() {
            break;
        }
        if s_load_single_service(c, iter) {
            ok = true;
        }
        free(c.cast());
    }
    ok
}

/// Sorts by the server's type; those for DNS come last
unsafe extern "C" fn s_sort(p1: *const c_void, p2: *const c_void) -> c_int {
    let t1 = (*(*p1.cast::<SLB_Candidate>()).info).type_;
    let t2 = (*(*p2.cast::<SLB_Candidate>()).info).type_;
    if t1 == fSERV_Dns || t2 == fSERV_Dns {
        if t1 != fSERV_Dns {
            return -1;
        }
        if t2 != fSERV_Dns {
            return 1;
        }
    }
    t1.cmp(&t2) as c_int
}

unsafe fn x_sort(data: &mut SLOCAL_Data) {
    if data.cand.len() > 1 {
        libc::qsort(data.cand.as_mut_ptr().cast(), data.cand.len(), size_of::<SLB_Candidate>(), Some(s_sort));
    }
}

unsafe fn s_get_candidate(user_data: *mut c_void, i: usize) -> *mut SLB_Candidate {
    let data = &mut *user_data.cast::<SLOCAL_Data>();
    if i < data.i_cand { &mut data.cand[i] } else { null_mut() }
}

unsafe fn s_get_next_info(iter: SERV_ITER) -> *mut SSERV_Info {
    let it = &*iter;
    let types = it.types as TSERV_Type & !fSERV_Firewall;
    let data = &mut *it.data.cast::<SLOCAL_Data>();
    let mut dns_info_seen = false;

    if data.reset {
        data.reset = false;
        if !s_load_services(iter) {
            return null_mut();
        }
        x_sort(data);
    }

    let mut i = 0;
    data.i_cand = 0;
    while i < data.cand.len() {
        /* NB all servers have been loaded in accordance with it.external */
        let info = data.cand[i].info;
        let mut skipped = false;
        if (*info).rate > 0.0 || it.ok_down {
            let c = serv_name_of_info(info);
            for &skip in &it.skip {
                let s = serv_name_of_info(skip);
                if *s != 0 {
                    if strcasecmp(s, c) == 0 && (((*skip).type_ == fSERV_Dns && (*skip).host == 0) || serv_equal_info(skip, info)) {
                        skipped = true;
                        break;
                    }
                } else if serv_equal_info(skip, info) {
                    skipped = true;
                    break;
                }
                if it.reverse_dns
                    && (*skip).type_ == fSERV_Dns
                    && (*skip).host == (*info).host
                    && ((*skip).port == 0 || (*skip).port == (*info).port)
                {
                    skipped = true;
                    break;
                }
            }
        } else {
            skipped = !it.skip.is_empty();
        }
        if !it.ismask {
            if types == fSERV_Any {
                if it.reverse_dns && (*info).type_ != fSERV_Dns {
                    dns_info_seen = true;
                }
            } else if types & (*info).type_ != 0 && (*info).type_ == fSERV_Dns {
                dns_info_seen = true;
            }
        }
        if skipped {
            data.cand.remove(i);
            free(info.cast_mut().cast());
        } else {
            if types != fSERV_Any && types & (*info).type_ == 0 {
                break;
            }
            if types == fSERV_Any && (*info).type_ == fSERV_Dns {
                break;
            }
            data.i_cand += 1;
            data.cand[i].status = if (*info).rate < 0.0 { 0.0 } else { (*info).rate };
            if it.ok_down {
                break;
            }
            i += 1;
        }
    }

    let mut info: *mut SSERV_Info;
    if data.i_cand != 0 {
        let mut n = lb_select(iter, (&raw mut *data).cast(), s_get_candidate, 1.0);
        info = data.cand[n].info.cast_mut();
        if it.reverse_dns && (*info).type_ != fSERV_Dns {
            dns_info_seen = false;
            let mut found = false;
            for i in 0..data.cand.len() {
                let temp = data.cand[i].info.cast_mut();
                if (*temp).type_ != fSERV_Dns || (*temp).host != (*info).host || (*temp).port != (*info).port {
                    continue;
                }
                if !it.ismask {
                    dns_info_seen = true;
                }
                if it.external && (*temp).site & (fSERV_Local | fSERV_Private) != 0 {
                    continue; /* external mapping req'd; local server */
                }
                if (*temp).rate > 0.0 || it.ok_down {
                    data.cand[i].status = data.cand[n].status;
                    info = temp;
                    n = i;
                    found = true;
                    break;
                }
            }
            if !found && dns_info_seen {
                info = null_mut();
            }
        }
        if !info.is_null() {
            (*info).rate = data.cand[n].status;
            (*info).time = (*info).time.wrapping_add(it.time);
            data.cand.remove(n);
        }
    } else if !it.last.is_null() || !it.skip.is_empty() || !dns_info_seen {
        info = null_mut();
    } else {
        info = serv_create_dns_info_ex(0, 0);
        if !info.is_null() {
            (*info).time = NCBI_TIME_INFINITE;
        }
    }
    info
}

unsafe fn s_reset(iter: SERV_ITER) {
    let data = &mut *(*iter).data.cast::<SLOCAL_Data>();
    for cand in data.cand.drain(..) {
        free(cand.info.cast_mut().cast());
    }
    data.reset = true;
}

unsafe fn s_close(iter: SERV_ITER) {
    drop(Box::from_raw((*iter).data.cast::<SLOCAL_Data>()));
    (*iter).data = null_mut();
}

/***********************************************************************
 *  EXTERNAL
 ***********************************************************************/

pub(super) unsafe fn serv_local_open(iter: SERV_ITER) -> Option<&'static SSERV_VTable> {
    let data = Box::into_raw(Box::new(SLOCAL_Data { cand: Vec::new(), i_cand: 0, reset: false }));
    (*iter).data = data.cast();

    x_seed((*iter).time);

    if !s_load_services(iter) {
        s_reset(iter);
        s_close(iter);
        return None;
    }
    x_sort(&mut *data);

    Some(&s_op)
}

