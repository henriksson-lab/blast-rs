//! connect/ncbi_util: Auxiliary/optional code mostly to support "ncbi_core.[ch]"
//!
//! Left out: setting the log, the registry and the lock (see `ncbi_priv`), log files, checksums, HMAC and mask matching.
use super::ncbi_ipv6::libc_errno;
use crate::corelib::string;
use core::ffi::c_char;
use core::ptr::null;
use std::ffi::{CStr, CString};

/// `CORE_GetAppName()`: the application name or "" (0-length string) if the name cannot be obtained
pub fn core_get_app_name() -> string {
    super::ncbi_core_cxx::s_get_app_name().unwrap_or_default()
}

/// `CORE_GetPlatform()`: the platform this was built for
pub fn core_get_platform() -> string {
    let vendor = match std::env::consts::OS {
        "macos" => "apple-darwin",
        "linux" => "unknown-linux-gnu",
        os => os,
    };
    format!("{}-{vendor}", std::env::consts::ARCH).into_bytes()
}

pub type ENcbiRequestID = i32;
pub const eNcbiRequestID_None: ENcbiRequestID = 0;
/// NCBI Hit ID
pub const eNcbiRequestID_HitID: ENcbiRequestID = 1;
/// NCBI Session ID
pub const eNcbiRequestID_SID: ENcbiRequestID = 2;
/// NCBI Tracestate
pub const eNcbiTraceState: ENcbiRequestID = 3;
/// NCBI Traceparent
pub const eNcbiTraceParent: ENcbiRequestID = 4;

/// `CORE_GetNcbiRequestID()`: empty if there is none
pub fn core_get_ncbi_request_id(reqid: ENcbiRequestID) -> string {
    let id = super::ncbi_core_cxx::s_get_request_id(reqid);
    if !id.is_empty() {
        return id;
    }
    let env = |name: &str| crate::corelib::ncbi_param::get_env(name.as_bytes());
    match reqid {
        eNcbiRequestID_SID => Some(env("HTTP_NCBI_SID")).filter(|id| !id.is_empty()).unwrap_or_else(|| env("NCBI_LOG_SESSION_ID")),
        eNcbiRequestID_HitID => Some(env("HTTP_NCBI_PHID")).filter(|id| !id.is_empty()).unwrap_or_else(|| env("NCBI_LOG_HIT_ID")),
        eNcbiTraceState => env("HTTP_TRACESTATE"),
        eNcbiTraceParent => env("HTTP_TRACEPARENT"),
        _ => string::new(),
    }
}

unsafe fn x_save_str(str: *const c_char, buf: *mut c_char, bufsize: usize) -> *const c_char {
    if !buf.is_null() {
        let len = libc::strlen(str) + 1;
        if len <= bufsize {
            core::ptr::copy_nonoverlapping(str, buf, len);
            return buf;
        }
        if bufsize != 0 {
            *buf = 0;
        }
        *libc_errno() = libc::ERANGE;
    } else {
        *libc_errno() = libc::EINVAL;
    }
    null()
}

pub type ECORE_Username = i32;
/// process UID
pub const eCORE_UsernameCurrent: ECORE_Username = 0;
/// login UID
pub const eCORE_UsernameLogin: ECORE_Username = 1;
/// real UID
pub const eCORE_UsernameReal: ECORE_Username = 2;

/// `CORE_GetUsernameEx()`: Obtain and store in the buffer the name of the current user
pub unsafe fn core_get_username_ex(buf: *mut c_char, bufsize: usize, username: ECORE_Username) -> *const c_char {
    let mut temp = [0 as c_char; 1024];
    let mut st: libc::stat = core::mem::zeroed();
    let mut uid = libc::getuid();

    /* NOTE:  getlogin() is not a very reliable call at least on Linux especially if programs mess up with "utmp":  [...]  So we use
     * getlogin() here only as a fallback.
     */
    match username {
        eCORE_UsernameCurrent => uid = libc::geteuid(),
        eCORE_UsernameLogin => {
            if libc::isatty(libc::STDIN_FILENO) != 0 && libc::fstat(libc::STDIN_FILENO, &mut st) == 0 {
                uid = st.st_uid;
            } else if getlogin_r(temp.as_mut_ptr(), temp.len() - 1) == 0 {
                temp[temp.len() - 1] = 0;
                return x_save_str(temp.as_ptr(), buf, bufsize);
            }
        }
        _ => {}
    }

    let mut pw: libc::passwd = core::mem::zeroed();
    let mut pwd: *mut libc::passwd = core::ptr::null_mut();
    if libc::getpwuid_r(uid, &mut pw, temp.as_mut_ptr(), temp.len(), &mut pwd) != 0 {
        pwd = core::ptr::null_mut();
    }
    if !pwd.is_null() && !(*pwd).pw_name.is_null() {
        return x_save_str((*pwd).pw_name, buf, bufsize);
    }

    /* last resort */
    let login = std::env::var_os("USER").or_else(|| std::env::var_os("LOGNAME")).unwrap_or_default();
    let login = CString::new(std::os::unix::ffi::OsStringExt::into_vec(login)).unwrap_or_default();
    x_save_str(login.as_ptr(), buf, bufsize)
}

unsafe extern "C" {
    fn getlogin_r(name: *mut c_char, len: usize) -> i32;
}

/// `CORE_GetUsername()`: Equivalent to CORE_GetUsernameEx(buf, bufsize, eCORE_UsernameLogin) except that it always returns non-empty user
/// name or NULL if the user name cannot be determined.
pub unsafe fn core_get_username(buf: *mut c_char, bufsize: usize) -> *const c_char {
    let rv = core_get_username_ex(buf, bufsize, eCORE_UsernameLogin);
    if !rv.is_null() && *rv != 0 { rv } else { null() }
}

/// `CORE_Msdelay()`: Delay execution of the current thread by the specified number of milliseconds
pub fn core_msdelay(ms: u64) {
    unsafe {
        let ts = libc::timespec { tv_sec: (ms / 1000) as _, tv_nsec: ((ms % 1000) * 1000000) as _ };
        libc::nanosleep(&ts, core::ptr::null_mut());
    }
}

/// `NcbiMessagePlusError()`: Add current "error" (and maybe its description) to the message: <message>[ {error=[[<error>][,]][<descr>]}]
pub fn ncbi_message_plus_error(message: &[u8], error: i32, descr: &[u8]) -> string {
    /* Check for an empty addition */
    if error == 0 && descr.is_empty() {
        return message.to_vec();
    }

    /* Adjust description, if necessary and possible */
    let mut descr = descr.to_vec();
    if error > 0 && descr.is_empty() {
        descr = strerror(error);
    }
    let mut dlen = descr.trim_ascii_end().len();
    if dlen > 1 && descr[dlen - 1] == b'.' {
        dlen -= 1;
    }
    descr.truncate(dlen);

    let mut buf = message.to_vec();
    if !message.is_empty() {
        buf.push(b' ');
    }
    buf.extend(b"{error=");
    if error != 0 {
        buf.extend(error.to_string().as_bytes());
        if !descr.is_empty() {
            buf.push(b',');
        }
    }
    buf.extend(descr);
    buf.push(b'}');
    buf
}

pub fn strerror(error: i32) -> string {
    let mut buf = [0 as c_char; 256];
    unsafe {
        libc::strerror_r(error, buf.as_mut_ptr(), buf.len());
        CStr::from_ptr(buf.as_ptr()).to_bytes().to_vec()
    }
}

/// `UTIL_NcbiLocalHostName()`: cuts the domain off the name of one of NCBI's computers. Returns if it was one.
pub(super) unsafe fn util_ncbi_local_host_name(hostname: *mut c_char) -> bool {
    let name = CStr::from_ptr(hostname).to_bytes().to_ascii_lowercase();
    let name = name.strip_suffix(b".").unwrap_or(&name);
    for ending in [&b".ncbi.nlm.nih.gov"[..], b".ncbi.nih.gov"] {
        if let Some(beg) = name.strip_suffix(ending)
            && !beg.is_empty()
            && !beg.ends_with(b".")
        {
            *hostname.add(beg.len()) = 0;
            return true;
        }
    }
    false
}
