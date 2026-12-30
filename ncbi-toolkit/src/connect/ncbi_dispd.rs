//! connect/ncbi_dispd: Low-level API to resolve NCBI service name to the server meta-address with the use of NCBI network dispatcher
//! (DISPD).
use super::ncbi_connection::*;
use super::ncbi_connector::CONNECTOR;
use super::ncbi_connutil::*;
use super::ncbi_core::*;
use super::ncbi_core_cxx::g_ncbi_connect_srand_addend;
use super::ncbi_http_connector::*;
use super::ncbi_lb::*;
use super::ncbi_priv::*;
use super::ncbi_server_info::*;
use super::ncbi_service::*;
use super::ncbi_types::*;
use crate::{CORE_LOG_X, STR};
use core::ffi::{c_char, c_int, c_void};
use core::ptr::null_mut;
use core::sync::atomic::Ordering::Relaxed;
use libc::{free, strcasecmp};

/// Lower bound of up-to-date/out-of-date ratio
const DISPD_STALE_RATIO_OK: f64 = 0.8;
/// Default rate increase 20% if svc runs locally
const DISPD_LOCAL_BONUS: f64 = 1.2;

static kDispdOp: SSERV_VTable =
    SSERV_VTable { get_next_info: s_get_next_info, update: Some(s_update), reset: s_reset, close: s_close, mapper: c"DISPD" };

struct SDISPD_Data {
    /// last HTTP code
    code: c_int,
    /// no more connects
    fail: bool,
    /// no more resolves
    eof: bool,
    net_info: *mut SConnNetInfo,
    cand: Vec<SLB_Candidate>,
    n_skip: usize,
}

unsafe fn s_add_server_info(data: &mut SDISPD_Data, info: *const SSERV_Info) {
    let name = serv_name_of_info(info);
    /* First check that the new server info updates an existing one */
    for cand in &mut data.cand {
        if strcasecmp(name, serv_name_of_info(cand.info)) == 0 && serv_equal_info(info, cand.info) {
            /* Replace older version */
            free(cand.info.cast_mut().cast());
            cand.info = info;
            cand.status = (*info).rate;
            return;
        }
    }
    /* Next, add new service to the list */
    data.cand.push(SLB_Candidate { info, status: (*info).rate });
}

unsafe fn s_parse_header(header: *const c_char, user_data: *mut c_void, server_error: i32) -> EHTTP_HeaderParse {
    let iter: SERV_ITER = user_data.cast();
    let data: *mut SDISPD_Data = (*iter).data.cast();
    if server_error != 0 {
        if server_error == 400 || server_error == 403 || server_error == 404 {
            (*data).fail = true;
        }
        (*data).code = server_error;
    } else if libc::sscanf(header, c"%*s %d".as_ptr(), &raw mut (*data).code) < 1 {
        (*data).eof = true;
        (*data).code = -1; /*failure*/
        return eHTTP_HeaderError;
    }
    /* a check for empty document */
    if !serv_update(iter, header, server_error) || (*data).code == 204 {
        (*data).eof = true;
    }
    eHTTP_HeaderSuccess
}

unsafe fn s_adjust(_net_info: *mut SConnNetInfo, iter: *mut c_void, _unused: u32) -> i32 {
    let data: *mut SDISPD_Data = (*iter.cast::<SSERV_IterTag>()).data.cast();
    !(*data).fail as i32 /*may try again*/
}

unsafe fn s_resolve(iter: SERV_ITER) {
    let net_info = (*(*iter).data.cast::<SDISPD_Data>()).net_info;
    let mut status = eIO_Success;
    let mut c: CONNECTOR = null_mut();
    let mut conn: CONN = null_mut();

    /* Obtain additional header information */
    let s = cstring(&serv_print(iter, null_mut() /*net_info*/, false));
    let it = &*iter;
    let dispatch_mode = if it.ok_down && it.ok_suppressed {
        c"Dispatch-Mode: PROMISCUOUS\r\n"
    } else if it.ok_down {
        c"Dispatch-Mode: OK_DOWN\r\n"
    } else if it.ok_suppressed {
        c"Dispatch-Mode: OK_SUPPRESSED\r\n"
    } else {
        c"Dispatch-Mode: INFORMATION_ONLY\r\n"
    };
    let client_mode = if it.reverse_dns {
        c"Client-Mode: REVERSE_DNS\r\n"
    } else if !(*net_info).stateless {
        c"Client-Mode: STATEFUL_CAPABLE\r\n"
    } else {
        c"Client-Mode: STATELESS_ONLY\r\n"
    };
    if conn_net_info_override_user_header(net_info, s.as_ptr())
        && conn_net_info_override_user_header(net_info, dispatch_mode.as_ptr())
        && conn_net_info_override_user_header(net_info, client_mode.as_ptr())
    {
        c = http_create_connector_ex(net_info, fHTTP_Flushable, Some(s_parse_header), iter.cast(), Some(s_adjust), None);
    }
    conn_net_info_delete_user_header(net_info, s.as_ptr());
    if !c.is_null() {
        status = conn_create(c, &mut conn);
        if status == eIO_Success {
            /* send all the HTTP data... */
            status = conn_flush(conn);
            if status == eIO_Success {
                /* ...then trigger the header callback */
                conn_close(conn);
                return;
            }
        }
    }
    let what = if c.is_null() { "connector for" } else { "connection to" };
    CORE_LOG_X!(
        Connect_LBSM, 5, eLOG_Error, "[", (*iter).name.to_bytes(), "]  Unable to create ", what, " network dispatcher at \"",
        conn_net_info_url(net_info), "\": ", io_status_str(if c.is_null() { eIO_Unknown } else { status })
    );
    if !conn.is_null() {
        conn_close(conn);
    } else if !c.is_null()
        && let Some(destroy) = (*c).destroy
    {
        destroy(c);
    }
}

unsafe fn x_starts_with(text: *const c_char, tag: &str) -> bool {
    let text = cs(text);
    text.len() >= tag.len() && text[..tag.len()].eq_ignore_ascii_case(tag.as_bytes())
}

unsafe fn s_update(iter: SERV_ITER, mut text: *const c_char, code: i32) -> bool {
    const server_info: &str = "Server-Info-";
    let data: *mut SDISPD_Data = (*iter).data.cast();

    if x_starts_with(text, server_info) && isdigit(*text.add(server_info.len())) {
        text = text.add(server_info.len());
        let Some((d1, mut rest)) = x_scan_number(text) else {
            return false; /*not updated*/
        };
        if d1 < 1 {
            return false; /*not updated*/
        }
        let mut name = cstring(b"");
        if (*iter).ismask || (*iter).reverse_dns {
            /* the name is the first word */
            let word = cs(rest);
            let len = word.iter().position(|&c| isspace(c as c_char)).unwrap_or(word.len());
            if len == 0 {
                return false; /*not updated*/
            }
            name = cstring(&word[..len]);
            rest = rest.add((len + 1).min(word.len()));
        }
        let info = serv_read_info_ex(rest, name.as_ptr(), false);
        if !info.is_null() {
            if (*info).time != NCBI_TIME_INFINITE {
                (*info).time = (*info).time.wrapping_add((*iter).time); /* expiration time now */
            }
            s_add_server_info(&mut *data, info);
            return true; /*updated*/
        }
    } else if x_starts_with(text, HTTP_DISP_FAILURES) && isspace(*text.add(HTTP_DISP_FAILURES.len())) {
        if code != 0 {
            (*data).fail = true;
        }
        return true; /*updated*/
        /* NB: a mere message ("Dispatcher-Messages:") does not constitute an update */
    }

    false /*not updated*/
}

unsafe fn s_is_update_needed(data: &mut SDISPD_Data, now: TNCBI_Time) -> bool {
    let (mut status, mut total) = (0.0, 0.0);
    data.cand.retain(|cand| {
        let info = cand.info;
        total += (*info).rate.abs();
        if (*info).time < now {
            free(info.cast_mut().cast());
            false
        } else {
            status += (*info).rate.abs();
            true
        }
    });
    total == 0.0 || status / total < DISPD_STALE_RATIO_OK
}

unsafe fn s_get_candidate(user_data: *mut c_void, n: usize) -> *mut SLB_Candidate {
    let data = &mut *user_data.cast::<SDISPD_Data>();
    data.cand.get_mut(n).map_or(null_mut(), |c| c)
}

unsafe fn s_get_next_info(iter: SERV_ITER) -> *mut SSERV_Info {
    let data: *mut SDISPD_Data = (*iter).data.cast();

    if !(*data).fail && (*iter).skip.len() < (*data).n_skip {
        (*data).eof = false;
    }
    (*data).n_skip = (*iter).skip.len();

    if s_is_update_needed(&mut *data, (*iter).time) {
        if !((*data).eof | (*data).fail) {
            s_resolve(iter);
        }
        if (&(*data).cand).is_empty() {
            return null_mut();
        }
    }

    let n = lb_select(iter, data.cast(), s_get_candidate, DISPD_LOCAL_BONUS);
    let cand = (&mut (*data).cand).remove(n);
    let info = cand.info.cast_mut();
    (*info).rate = cand.status;
    (*data).n_skip += 1;
    info
}

unsafe fn s_reset(iter: SERV_ITER) {
    let data = &mut *(*iter).data.cast::<SDISPD_Data>();
    data.eof = false;
    data.fail = false;
    for cand in data.cand.drain(..) {
        free(cand.info.cast_mut().cast());
    }
    data.n_skip = (*iter).skip.len();
}

/// `s_reset()` had to be called before
unsafe fn s_close(iter: SERV_ITER) {
    let data = Box::from_raw((*iter).data.cast::<SDISPD_Data>());
    (*iter).data = null_mut();
    conn_net_info_destroy(data.net_info);
}

/***********************************************************************
 *  EXTERNAL
 ***********************************************************************/

pub(super) unsafe fn serv_dispd_open(iter: SERV_ITER, net_info: *const SConnNetInfo) -> Option<&'static SSERV_VTable> {
    let net_info = conn_net_info_clone(net_info);
    let data = Box::into_raw(Box::new(SDISPD_Data { code: 0, fail: false, eof: false, net_info, cand: Vec::new(), n_skip: 0 }));
    (*iter).data = data.cast();

    let name = (*iter).name.clone();
    if !conn_net_info_setup_standard_args(net_info, name.as_ptr()) {
        s_close(iter);
        return None;
    }
    (*net_info).scheme = eURL_Https;
    (*net_info).req_method = eReqMethod_Get;
    let types = (*iter).types as TSERV_Type;
    if types & fSERV_Stateless != 0 {
        (*net_info).stateless = true;
    }
    if types & fSERV_Firewall != 0 && (*net_info).firewall == eFWMode_Legacy {
        (*net_info).firewall = eFWMode_Adaptive;
    }

    let agent = STR!("User-Agent: NCBIServiceDispatcher/", NCBI_DISP_VERSION, " (CXX Toolkit)\r\n");
    conn_net_info_extend_user_header(net_info, cstring(&agent).as_ptr());

    x_seed((*iter).time);

    (*data).n_skip = (*iter).skip.len();
    (*iter).op = Some(&kDispdOp); /*SERV_Update() [from HTTP callback] expects*/
    s_resolve(iter);
    (*iter).op = None;

    if (&(*data).cand).is_empty() && ((*data).fail || !((*net_info).stateless && (*net_info).firewall != eFWMode_Legacy)) {
        /* Service not found */
        s_reset(iter);
        s_close(iter);
        return None;
    }

    /* call GetNextInfo subsequently if info is actually needed */
    Some(&kDispdOp)
}

/// Seeds the random numbers, if that wasn't done
pub(super) unsafe fn x_seed(time: TNCBI_Time) {
    if g_NCBI_ConnectRandomSeed.load(Relaxed) == 0 {
        let seed = time ^ g_ncbi_connect_srand_addend();
        g_NCBI_ConnectRandomSeed.store(seed, Relaxed);
        libc::srand(seed);
    }
}
