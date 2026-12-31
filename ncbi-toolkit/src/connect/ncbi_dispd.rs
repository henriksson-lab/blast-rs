//! connect/ncbi_dispd: Low-level API to resolve NCBI service name to the server meta-address with the use of NCBI network dispatcher
//! (DISPD).
use super::ncbi_connection::*;
use super::ncbi_connutil::*;
use super::ncbi_core::*;
use super::ncbi_core_cxx::{g_ncbi_connect_srand_addend, x_srand};
use super::ncbi_http_connector::*;
use super::ncbi_lb::*;
use super::ncbi_priv::*;
use super::ncbi_server_info::*;
use super::ncbi_service::*;
use super::ncbi_types::*;
use crate::{CORE_LOG_X, STR};
use core::sync::atomic::Ordering::Relaxed;
use std::sync::Mutex;

/// Lower bound of up-to-date/out-of-date ratio
const DISPD_STALE_RATIO_OK: f64 = 0.8;
/// Default rate increase 20% if svc runs locally
const DISPD_LOCAL_BONUS: f64 = 1.2;

struct SDISPD_Data {
    /// last HTTP code
    code: i32,
    /// no more connects
    fail: bool,
    /// no more resolves
    eof: bool,
    net_info: SConnNetInfo,
    cand: Vec<SLB_Candidate>,
    n_skip: usize,
}

fn s_add_server_info(data: &mut SDISPD_Data, info: SSERV_Info) {
    let status = info.rate;
    /* First check that the new server info updates an existing one */
    for cand in &mut data.cand {
        if info.name.eq_ignore_ascii_case(&cand.info.name) && serv_equal_info(&info, &cand.info) {
            /* Replace older version */
            *cand = SLB_Candidate { info, status };
            return;
        }
    }
    /* Next, add new service to the list */
    data.cand.push(SLB_Candidate { info, status });
}

/// `sscanf(header, "%*s %d")`: the code in the first line of a reply
pub(super) fn x_scan_code(header: &[u8]) -> Option<i32> {
    let header = skip_spaces(header);
    match strtol(&header[word_len(header)..]) {
        (_, 0) => None,
        (code, _) => Some(code.unwrap_or(i64::MAX) as i32),
    }
}

fn s_parse_header(data: &mut SDISPD_Data, iter: &mut SSERV_IterTag, header: &[u8], server_error: i32) -> EHTTP_HeaderParse {
    if server_error != 0 {
        if server_error == 400 || server_error == 403 || server_error == 404 {
            data.fail = true;
        }
        data.code = server_error;
    } else if let Some(code) = x_scan_code(header) {
        data.code = code;
    } else {
        data.eof = true;
        data.code = -1; /*failure*/
        return eHTTP_HeaderError;
    }
    /* a check for empty document */
    if !x_update(iter, data, header, server_error) || data.code == 204 {
        data.eof = true;
    }
    eHTTP_HeaderSuccess
}

fn s_resolve(data: &mut SDISPD_Data, iter: &mut SSERV_IterTag) {
    /* Obtain additional header information */
    let s = serv_print(Some(iter), None /*net_info*/, false);
    let dispatch_mode = if iter.ok_down && iter.ok_suppressed {
        "Dispatch-Mode: PROMISCUOUS\r\n"
    } else if iter.ok_down {
        "Dispatch-Mode: OK_DOWN\r\n"
    } else if iter.ok_suppressed {
        "Dispatch-Mode: OK_SUPPRESSED\r\n"
    } else {
        "Dispatch-Mode: INFORMATION_ONLY\r\n"
    };
    let client_mode = if iter.reverse_dns {
        "Client-Mode: REVERSE_DNS\r\n"
    } else if !data.net_info.stateless {
        "Client-Mode: STATEFUL_CAPABLE\r\n"
    } else {
        "Client-Mode: STATELESS_ONLY\r\n"
    };
    conn_net_info_override_user_header(&mut data.net_info, &s);
    conn_net_info_override_user_header(&mut data.net_info, dispatch_mode);
    conn_net_info_override_user_header(&mut data.net_info, client_mode);
    let net_info = data.net_info.clone();
    conn_net_info_delete_user_header(&mut data.net_info, &s);

    let mut status = eIO_Unknown;
    let connected;
    let service = iter.name.clone();
    {
        /* both callbacks need the data */
        let shared = Mutex::new((&mut *data, iter));
        let lock = || shared.lock().unwrap_or_else(|e| e.into_inner());
        let parse_header: FHTTP_ParseHeader = Box::new(|header, server_error| {
            let (data, iter) = &mut *lock();
            s_parse_header(data, iter, header, server_error)
        });
        let adjust: FHTTP_Adjust = Box::new(|_net_info, _count| !lock().0.fail as i32 /*may try again*/);
        let c = http_create_connector_ex(Some(&net_info), fHTTP_Flushable, Some(parse_header), Some(adjust));
        connected = c.is_some();
        if let Some(c) = c {
            let mut conn = conn_create(c);
            /* send all the HTTP data... */
            status = conn_flush(&mut conn);
            /* ...then trigger the header callback */
            if status == eIO_Success {
                conn_close(conn);
                return;
            }
        }
    }
    let what = if connected { "connection to" } else { "connector for" };
    CORE_LOG_X!(
        Connect_LBSM, 5, eLOG_Error, "[", service, "]  Unable to create ", what, " network dispatcher at \"",
        conn_net_info_url(&data.net_info), "\": ", io_status_str(status)
    );
}

impl SSERV_Mapper for SDISPD_Data {
    fn update(&mut self, iter: &mut SSERV_IterTag, text: &[u8], code: i32) -> bool {
        const server_info: &str = "Server-Info-";

        if starts_with_nocase(text, server_info.as_bytes()) && isdigit(at(text, server_info.len())) {
            let Some((d1, mut rest)) = x_scan_number(&text[server_info.len()..]) else {
                return false; /*not updated*/
            };
            if d1 < 1 {
                return false; /*not updated*/
            }
            let mut name = &b""[..];
            if iter.ismask || iter.reverse_dns {
                /* the name is the first word */
                name = &rest[..word_len(rest)];
                if name.is_empty() {
                    return false; /*not updated*/
                }
                rest = &rest[(name.len() + 1).min(rest.len())..];
            }
            if let Some(mut info) = serv_read_info_ex(rest, Some(name), false) {
                if info.time != NCBI_TIME_INFINITE {
                    info.time = info.time.wrapping_add(iter.time); /* expiration time now */
                }
                s_add_server_info(self, info);
                return true; /*updated*/
            }
        } else if starts_with_nocase(text, HTTP_DISP_FAILURES.as_bytes()) && isspace(at(text, HTTP_DISP_FAILURES.len())) {
            if code != 0 {
                self.fail = true;
            }
            return true; /*updated*/
            /* NB: a mere message ("Dispatcher-Messages:") does not constitute an update */
        }

        false /*not updated*/
    }

    fn get_next_info(&mut self, iter: &mut SSERV_IterTag) -> Option<SSERV_Info> {
        if !self.fail && iter.skip.len() < self.n_skip {
            self.eof = false;
        }
        self.n_skip = iter.skip.len();

        if s_is_update_needed(self, iter.time) {
            if !(self.eof | self.fail) {
                s_resolve(self, iter);
            }
            if self.cand.is_empty() {
                return None;
            }
        }

        let n = lb_select(iter, &mut self.cand, DISPD_LOCAL_BONUS);
        let SLB_Candidate { mut info, status } = self.cand.remove(n);
        info.rate = status;
        self.n_skip += 1;
        Some(info)
    }

    fn reset(&mut self, iter: &mut SSERV_IterTag) {
        self.eof = false;
        self.fail = false;
        self.cand.clear();
        self.n_skip = iter.skip.len();
    }

    fn mapper(&self) -> &'static str {
        "DISPD"
    }
}

fn s_is_update_needed(data: &mut SDISPD_Data, now: TNCBI_Time) -> bool {
    let (mut status, mut total) = (0.0, 0.0);
    data.cand.retain(|cand| {
        let rate = cand.info.rate.abs();
        total += rate;
        let valid = cand.info.time >= now;
        if valid {
            status += rate;
        }
        valid
    });
    total == 0.0 || status / total < DISPD_STALE_RATIO_OK
}

/***********************************************************************
 *  EXTERNAL
 ***********************************************************************/

pub(super) fn serv_dispd_open(iter: &mut SSERV_IterTag, net_info: &SConnNetInfo) -> Option<Box<dyn SSERV_Mapper>> {
    let mut net_info = net_info.clone();
    if !conn_net_info_setup_standard_args(&mut net_info, &iter.name) {
        return None;
    }
    net_info.scheme = eURL_Https;
    net_info.req_method = eReqMethod_Get;
    let types = iter.types as TSERV_Type;
    if types & fSERV_Stateless != 0 {
        net_info.stateless = true;
    }
    if types & fSERV_Firewall != 0 && net_info.firewall == eFWMode_Legacy {
        net_info.firewall = eFWMode_Adaptive;
    }

    conn_net_info_extend_user_header(&mut net_info, STR!("User-Agent: NCBIServiceDispatcher/", NCBI_DISP_VERSION, " (CXX Toolkit)\r\n"));

    x_seed(iter.time);

    let mut data = Box::new(SDISPD_Data { code: 0, fail: false, eof: false, net_info, cand: Vec::new(), n_skip: iter.skip.len() });
    s_resolve(&mut data, iter);

    if data.cand.is_empty() && (data.fail || !(data.net_info.stateless && data.net_info.firewall != eFWMode_Legacy)) {
        /* Service not found */
        return None;
    }

    /* call GetNextInfo subsequently if info is actually needed */
    Some(data)
}

/// Seeds the random numbers, if that wasn't done
pub(super) fn x_seed(time: TNCBI_Time) {
    if g_NCBI_ConnectRandomSeed.load(Relaxed) == 0 {
        x_srand(time ^ g_ncbi_connect_srand_addend());
    }
}
