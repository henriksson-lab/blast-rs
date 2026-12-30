//! connect/ncbi_core_cxx: the messages of the connection library go to the diagnostics of the toolkit, and its registry is the
//! configuration of the application.
//!
//! Left out: the tracing of these calls, and the hooks for the "chaos monkey". `CConnIniter`, which installs the callbacks at the first
//! connection, only has to seed the random numbers here.
use super::ncbi_core::*;
use super::ncbi_priv::*;
use super::ncbi_util::{ENcbiRequestID, eNcbiRequestID_HitID, eNcbiRequestID_SID};
use crate::corelib::ncbiapp::CNcbiApplicationAPI;
use crate::corelib::ncbidiag::*;
use crate::corelib::request_ctx::CRequestContext;
use crate::corelib::string;
use core::ffi::c_char;
use std::sync::Once;
use std::sync::atomic::Ordering::Relaxed;

/// `s_REG_Get()`: 1 if found, 0 if it was cut, -1 if there is none
pub unsafe fn s_reg_get(section: *const c_char, name: *const c_char, value: *mut c_char, value_size: usize) -> i32 {
    let mut result = 0; /* assume failure, including truncation */
    let item = match CNcbiApplicationAPI::instance() {
        Some(app) => app.get_config().get(cs(section), cs(name)),
        None => string::new(),
    };
    if !item.is_empty() {
        let mut len = item.len();
        if len >= value_size {
            len = value_size - 1;
        } else {
            result = 1; /* success */
        }
        core::ptr::copy_nonoverlapping(item.as_ptr(), value.cast(), len);
        *value.add(len) = 0;
    } else {
        result = -1; /* success, unmodified */
    }
    result
}

/// `s_LOG_Handler()`
#[track_caller]
pub fn s_log_handler(code: i32, subcode: i32, level: ELOG_Level, message: &[u8]) {
    let level = match level {
        eLOG_Trace => return,
        eLOG_Note => eDiag_Info,
        eLOG_Warning => eDiag_Warning,
        eLOG_Error => eDiag_Error,
        eLOG_Critical => eDiag_Critical,
        _ => eDiag_Fatal,
    };
    err_post_x(code, subcode, level, message.trim_ascii_end());
}

/// `s_GetAppName()`
pub fn s_get_app_name() -> Option<string> {
    CNcbiApplicationAPI::instance().map(|app| app.get_program_display_name())
}

/// `s_GetRequestID()`. The trace state and trace parent of the request context are always empty in a program.
pub fn s_get_request_id(reqid: ENcbiRequestID) -> string {
    match reqid {
        eNcbiRequestID_SID => CRequestContext::get_session_id(),
        eNcbiRequestID_HitID => CRequestContext::get_next_sub_hit_id(),
        _ => string::new(),
    }
}

/// `CConnIniter::CConnIniter()`
pub fn conn_initer() {
    static s_ConnectInit: Once = Once::new();
    s_ConnectInit.call_once(|| unsafe {
        let seed = libc::time(core::ptr::null_mut()) as u32 ^ g_ncbi_connect_srand_addend();
        g_NCBI_ConnectRandomSeed.store(seed, Relaxed);
        libc::srand(seed);
    });
}

/// `g_NCBI_ConnectSrandAddend()`
pub fn g_ncbi_connect_srand_addend() -> u32 {
    unsafe { libc::getpid() as u32 }
}
