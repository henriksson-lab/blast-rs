//! connect/ncbi_local: Low-level API to resolve NCBI service name to the server meta-address with the use of local registry.
//!
//! Left out: names of services with wildcards, see `ncbi_service`.
use super::ncbi_connutil::*;
use super::ncbi_core_cxx::x_rand;
use super::ncbi_dispd::x_seed;
use super::ncbi_lb::*;
use super::ncbi_server_info::*;
use super::ncbi_service::*;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use crate::STR;

/// Default time that server info lasts
const LBSM_DEFAULT_TIME: TNCBI_Time = 30;
const LBSM_DEFAULT_RATE: f64 = 1000.0;

struct SLOCAL_Data {
    cand: Vec<SLB_Candidate>,
    i_cand: usize,
    reset: bool,
}

fn s_add_service(info: SSERV_Info, data: &mut SLOCAL_Data) {
    let n = x_rand() % (data.cand.len() + 1);
    /* the one that was at "n" goes behind it */
    let at = if n < data.cand.len() { n + 1 } else { n };
    data.cand.insert(at, SLB_Candidate { info, status: 0.0 });
}

fn s_load_single_service(name: &[u8], it: &SSERV_IterTag, data: &mut SLOCAL_Data) -> bool {
    let types = it.types as TSERV_Type & !(fSERV_Stateless | fSERV_Firewall);
    let mut ok = false;

    for n in 0..=100 {
        let Some(svc) = conn_net_info_get_value(name, &STR!(REG_CONN_LOCAL_SERVER, "_", n.to_string()), 1024) else {
            continue;
        };
        let Some(mut i) = serv_read_info_ex(&svc, Some(if it.ismask || it.reverse_dns { name } else { b"" }), false) else {
            continue;
        };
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

        s_add_service(i, data);
        ok = true;
    }
    ok
}

fn s_load_services(it: &SSERV_IterTag, data: &mut SLOCAL_Data) -> bool {
    let mut ok = s_load_single_service(&it.name, it, data);
    if !ok || !it.reverse_dns {
        return ok;
    }

    let services = conn_net_info_get_value(b"", REG_CONN_LOCAL_SERVICES.as_bytes(), 1024).unwrap_or_default();
    if services.is_empty() {
        return ok;
    }

    ok = false;
    for s in services.split(|c| b" \t".contains(c)).filter(|s| !s.is_empty()) {
        let Some(c) = serv_service_name(s) else {
            break;
        };
        if s_load_single_service(&c, it, data) {
            ok = true;
        }
    }
    ok
}

/// `s_Sort()`: sorts by the server's type; those for DNS come last
fn x_sort(data: &mut SLOCAL_Data) {
    data.cand.sort_by_key(|cand| (cand.info.type_ == fSERV_Dns, cand.info.type_));
}

impl SSERV_Mapper for SLOCAL_Data {
    fn get_next_info(&mut self, it: &mut SSERV_IterTag) -> Option<SSERV_Info> {
        let data = self;
        let types = it.types as TSERV_Type & !fSERV_Firewall;
        let mut dns_info_seen = false;

        if data.reset {
            data.reset = false;
            if !s_load_services(it, data) {
                return None;
            }
            x_sort(data);
        }

        let mut i = 0;
        data.i_cand = 0;
        while i < data.cand.len() {
            /* NB all servers have been loaded in accordance with it.external */
            let info = &data.cand[i].info;
            let skipped = if info.rate > 0.0 || it.ok_down {
                it.skip.iter().any(|skip| {
                    let is_skipped = if !skip.name.is_empty() {
                        skip.name.eq_ignore_ascii_case(&info.name) && ((skip.type_ == fSERV_Dns && skip.host == 0) || serv_equal_info(skip, info))
                    } else {
                        serv_equal_info(skip, info)
                    };
                    is_skipped
                        || (it.reverse_dns && skip.type_ == fSERV_Dns && skip.host == info.host && (skip.port == 0 || skip.port == info.port))
                })
            } else {
                !it.skip.is_empty()
            };
            if !it.ismask {
                if types == fSERV_Any {
                    if it.reverse_dns && info.type_ != fSERV_Dns {
                        dns_info_seen = true;
                    }
                } else if types & info.type_ != 0 && info.type_ == fSERV_Dns {
                    dns_info_seen = true;
                }
            }
            if skipped {
                data.cand.remove(i);
            } else {
                if types != fSERV_Any && types & info.type_ == 0 {
                    break;
                }
                if types == fSERV_Any && info.type_ == fSERV_Dns {
                    break;
                }
                data.i_cand += 1;
                data.cand[i].status = if info.rate < 0.0 { 0.0 } else { info.rate };
                if it.ok_down {
                    break;
                }
                i += 1;
            }
        }

        if data.i_cand != 0 {
            let mut n = lb_select(it, &mut data.cand[..data.i_cand], 1.0);
            let info = &data.cand[n].info;
            if it.reverse_dns && info.type_ != fSERV_Dns {
                dns_info_seen = false;
                let mut found = None;
                for (i, cand) in data.cand.iter().enumerate() {
                    let temp = &cand.info;
                    if temp.type_ != fSERV_Dns || temp.host != info.host || temp.port != info.port {
                        continue;
                    }
                    if !it.ismask {
                        dns_info_seen = true;
                    }
                    if it.external && temp.site & (fSERV_Local | fSERV_Private) != 0 {
                        continue; /* external mapping req'd; local server */
                    }
                    if temp.rate > 0.0 || it.ok_down {
                        found = Some(i);
                        break;
                    }
                }
                if let Some(i) = found {
                    data.cand[i].status = data.cand[n].status;
                    n = i;
                } else if dns_info_seen {
                    return None;
                }
            }
            let SLB_Candidate { mut info, status } = data.cand.remove(n);
            info.rate = status;
            info.time = info.time.wrapping_add(it.time);
            Some(info)
        } else if it.last.is_some() || !it.skip.is_empty() || !dns_info_seen {
            None
        } else {
            let mut info = serv_create_dns_info_ex(0);
            info.time = NCBI_TIME_INFINITE;
            Some(info)
        }
    }

    fn reset(&mut self, _iter: &mut SSERV_IterTag) {
        self.cand.clear();
        self.reset = true;
    }

    fn mapper(&self) -> &'static str {
        "LOCAL"
    }
}

/***********************************************************************
 *  EXTERNAL
 ***********************************************************************/

pub(super) fn serv_local_open(iter: &mut SSERV_IterTag) -> Option<Box<dyn SSERV_Mapper>> {
    let mut data = Box::new(SLOCAL_Data { cand: Vec::new(), i_cand: 0, reset: false });

    x_seed(iter.time);

    if !s_load_services(iter, &mut data) {
        return None;
    }
    x_sort(&mut data);

    Some(data)
}
