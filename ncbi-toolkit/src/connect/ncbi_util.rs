//! connect/ncbi_util: Auxiliary/optional code mostly to support "ncbi_core.[ch]"
//!
//! Left out: setting the log, the registry and the lock (see `ncbi_priv`), log files, checksums, HMAC, mask matching,
//! the name of the user and delays.
use crate::corelib::string;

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
    let mut text = std::io::Error::from_raw_os_error(error).to_string();
    /* the library adds the number */
    if let Some(end) = text.rfind(" (os error ") {
        text.truncate(end);
    }
    text.into_bytes()
}

/// `errno`
pub(super) fn errno() -> i32 {
    std::io::Error::last_os_error().raw_os_error().unwrap_or(0)
}

/// `UTIL_NcbiLocalHostName()`: cuts the domain off the name of one of NCBI's computers. Returns if it was one.
pub(super) fn util_ncbi_local_host_name(hostname: &mut string) -> bool {
    let name = hostname.to_ascii_lowercase();
    let name = name.strip_suffix(b".").unwrap_or(&name);
    for ending in [&b".ncbi.nlm.nih.gov"[..], b".ncbi.nih.gov"] {
        if let Some(beg) = name.strip_suffix(ending)
            && !beg.is_empty()
            && !beg.ends_with(b".")
        {
            hostname.truncate(beg.len());
            return true;
        }
    }
    false
}
