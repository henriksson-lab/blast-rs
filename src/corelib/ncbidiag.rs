//! corelib/ncbidiag: messages to the user on stderr, in the toolkit's default ("old") format.
use super::string;
use std::io::Write;
use std::sync::Mutex;
use std::sync::atomic::{AtomicI32, Ordering::Relaxed};

pub type EDiagSev = i32;
pub const eDiag_Info: EDiagSev = 0;
pub const eDiag_Warning: EDiagSev = 1;
pub const eDiag_Error: EDiagSev = 2;
pub const eDiag_Critical: EDiagSev = 3;
pub const eDiag_Fatal: EDiagSev = 4;

const sm_SeverityName: [&str; 5] = ["Info", "Warning", "Error", "Critical", "Fatal"];

/// `CDiagBuffer::sm_PostSeverity`; release builds start at Error.
static sm_PostSeverity: AtomicI32 = AtomicI32::new(eDiag_Error);
/// `CDiagBuffer::m_PrefixList`
static m_PrefixList: Mutex<Vec<string>> = Mutex::new(Vec::new());

pub fn set_diag_post_level(post_sev: EDiagSev) -> EDiagSev {
    sm_PostSeverity.swap(post_sev, Relaxed)
}

pub fn push_diag_post_prefix(prefix: &[u8]) {
    if !prefix.is_empty() {
        m_PrefixList.lock().unwrap().push(prefix.to_vec());
    }
}

pub fn pop_diag_post_prefix() {
    m_PrefixList.lock().unwrap().pop();
}

/// `SDiagMessage::x_OldWrite` with the default flags: severity, error code, prefix, text.
/// `err` is the error code and subcode, (0, 0) for none; `is_note` is set by `LOG_POST`.
pub fn s_format(sev: EDiagSev, is_note: bool, err: (i32, i32), msg: &[u8]) -> string {
    let mut os = string::new();
    let name = sm_SeverityName[sev as usize];
    if is_note {
        os.extend_from_slice(format!("Note[{}]: ", &name[..1]).as_bytes());
    } else {
        os.extend_from_slice(format!("{name}: ").as_bytes());
    }
    if err != (0, 0) {
        os.extend_from_slice(format!("({}.{}) ", err.0, err.1).as_bytes());
    }
    let prefix = m_PrefixList.lock().unwrap().join(&b"::"[..]);
    if !prefix.is_empty() {
        os.push(b'[');
        os.extend_from_slice(&prefix);
        os.extend_from_slice(b"] ");
    }
    os.extend_from_slice(msg);
    os.push(b'\n');
    os
}

fn s_post(sev: EDiagSev, is_note: bool, err: (i32, i32), msg: &[u8]) {
    if sev < sm_PostSeverity.load(Relaxed) {
        return;
    }
    // Like the original, a message that cannot be written is dropped.
    let _ = std::io::stderr().write_all(&s_format(sev, is_note, err, msg));
}

/// `ERR_POST(sev << msg)`
pub fn err_post(sev: EDiagSev, msg: &[u8]) {
    s_post(sev, false, (0, 0), msg);
}

/// `ERR_POST_X(subcode, sev << msg)`; `code` is the file's `NCBI_USE_ERRCODE_X`.
pub fn err_post_x(code: i32, subcode: i32, sev: EDiagSev, msg: &[u8]) {
    s_post(sev, false, (code, subcode), msg);
}

/// `LOG_POST(sev << msg)`; without a severity the original uses Error.
pub fn log_post(sev: EDiagSev, msg: &[u8]) {
    s_post(sev, true, (0, 0), msg);
}
