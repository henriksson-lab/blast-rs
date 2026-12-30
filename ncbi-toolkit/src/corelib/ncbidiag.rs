//! corelib/ncbidiag: messages to the user on stderr or in a log file, in the toolkit's default ("old") format.
//!
//! Left out: the "new" log format with its context (`NCBI_CONFIG__LOG__*`), traces, filters and limits, as they are for debugging and logs of
//! NCBI's own services.
use super::ncbiexpt::CException;
use super::ncbithr::CThread;
use super::ncbitime::CTime;
use super::string;
use std::cell::RefCell;
use std::io::Write;
use std::sync::{Arc, Mutex};
use std::sync::atomic::{AtomicBool, AtomicI32, Ordering::Relaxed};

pub type EDiagSev = i32;
pub const eDiag_Info: EDiagSev = 0;
pub const eDiag_Warning: EDiagSev = 1;
pub const eDiag_Error: EDiagSev = 2;
pub const eDiag_Critical: EDiagSev = 3;
pub const eDiag_Fatal: EDiagSev = 4;

const sm_SeverityName: [&str; 6] = ["Info", "Warning", "Error", "Critical", "Fatal", "Trace"];

/// `CDiagBuffer::sm_PostSeverity`; release builds start at Error.
static sm_PostSeverity: AtomicI32 = AtomicI32::new(eDiag_Error);
thread_local! {
    /// `CDiagBuffer::m_PrefixList`; each thread has its buffer
    static m_PrefixList: RefCell<Vec<string>> = const { RefCell::new(Vec::new()) };
    /// `CDiagBuffer::m_PostPrefix`
    static m_PostPrefix: RefCell<string> = const { RefCell::new(string::new()) };
}

pub fn set_diag_post_level(post_sev: EDiagSev) -> EDiagSev {
    if m_FixedPostLevel.load(Relaxed) {
        return sm_PostSeverity.load(Relaxed);
    }
    sm_PostSeverity.swap(post_sev, Relaxed)
}

/// `SetDiagFilter(eDiagFilter_Post, "!(code.subcode)")`: messages with this error code aren't posted. The only filter that the
/// programs set; it is of the whole process.
pub fn set_diag_filter_out(err: (i32, i32)) {
    s_FilterOut.store(((err.0 as u64) << 32) | err.1 as u32 as u64, Relaxed);
}
static s_FilterOut: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// The prefix of the messages of this thread, in place of all it had
pub fn set_diag_post_prefix(prefix: &[u8]) {
    m_PostPrefix.set(prefix.to_vec());
    m_PrefixList.take();
}

/// `CDiagBuffer::UpdatePrefix`
fn s_update_prefix() {
    m_PostPrefix.set(m_PrefixList.with_borrow(|list| list.join(&b"::"[..])));
}

pub fn push_diag_post_prefix(prefix: &[u8]) {
    if !prefix.is_empty() {
        m_PrefixList.with_borrow_mut(|list| list.push(prefix.to_vec()));
        s_update_prefix();
    }
}

pub fn pop_diag_post_prefix() {
    if m_PrefixList.with_borrow_mut(|list| list.pop()).is_some() {
        s_update_prefix();
    }
}

/// `SetDiagPostAllFlags(eDPF_Severity)`: messages have the severity only, no error code or prefix.
static m_SeverityOnly: AtomicBool = AtomicBool::new(false);
/// `SetDiagPostFlag(eDPF_All)`: messages also have time, thread, file and line.
static m_AllFlags: AtomicBool = AtomicBool::new(false);
/// `SetDiagFixedPostLevel`
static m_FixedPostLevel: AtomicBool = AtomicBool::new(false);

pub fn set_diag_post_all_flags_severity() {
    m_SeverityOnly.store(true, Relaxed);
}

pub fn set_diag_post_flag_all() {
    m_AllFlags.store(true, Relaxed);
}

pub fn set_diag_fixed_post_level(post_sev: EDiagSev) {
    sm_PostSeverity.store(post_sev, Relaxed);
    m_FixedPostLevel.store(true, Relaxed);
}

/// `CNcbiDiag::StrToSeverityLevel`: a number or a name
pub fn str_to_severity_level(str_sev: &[u8]) -> Option<EDiagSev> {
    if !str_sev.is_empty() && str_sev.iter().all(u8::is_ascii_digit) {
        return Some(std::str::from_utf8(str_sev).unwrap().parse().unwrap_or(5).min(5));
    }
    sm_SeverityName.iter().position(|name| name.as_bytes().eq_ignore_ascii_case(str_sev)).map(|n| n as EDiagSev)
}

/// `SDiagMessage`
#[derive(Clone, Debug)]
pub struct SDiagMessage {
    pub m_Severity: EDiagSev,
    pub m_Text: string,
    /// posted by `LOG_POST`: no severity, code or prefix
    pub m_IsLog: bool,
    pub m_ErrCode: i32,
    pub m_ErrSubCode: i32,
    /// class and code of an exception
    pub m_ErrText: string,
    pub m_Prefix: string,
    pub m_File: &'static str,
    pub m_Line: u32,
    /// posted with `eDPF_All`
    pub m_HasAllFlags: bool,
}

impl SDiagMessage {
    /// `Write` in the old format with the default flags: severity, error code or exception type, prefix, text. With `eDPF_All`
    /// time, thread, file and line come first; those are of the Rust source, and the name of the function is left out.
    pub fn write(&self) -> string {
        let mut os = string::new();
        if !self.m_IsLog {
            if self.m_HasAllFlags {
                os.extend(CTime::current().as_string(b"M/D/y h:m:s ").unwrap_or_default());
                os.extend_from_slice(format!("T{} \"{}\", line {}: ", CThread::get_self(), self.m_File, self.m_Line).as_bytes());
            }
            os.extend_from_slice(format!("{}: ", sm_SeverityName[self.m_Severity.min(5) as usize]).as_bytes());
            if !m_SeverityOnly.load(Relaxed) {
                if !self.m_ErrText.is_empty() {
                    os.extend_from_slice(&[b"(", &self.m_ErrText[..], b") "].concat());
                } else if (self.m_ErrCode, self.m_ErrSubCode) != (0, 0) {
                    os.extend_from_slice(format!("({}.{}) ", self.m_ErrCode, self.m_ErrSubCode).as_bytes());
                }
                if !self.m_Prefix.is_empty() {
                    os.extend_from_slice(&[b"[", &self.m_Prefix[..], b"] "].concat());
                }
            }
        }
        os.extend_from_slice(&self.m_Text);
        os.push(b'\n');
        os
    }
}

/// `CDiagHandler`
pub trait CDiagHandler: Send + Sync {
    /// Post message to handler.
    fn post(&self, mess: &SDiagMessage);
}

/// `CStreamDiagHandler` for stderr
struct CStderrHandler;

impl CDiagHandler for CStderrHandler {
    fn post(&self, mess: &SDiagMessage) {
        // Like the original, a message that cannot be written is dropped.
        let _ = std::io::stderr().write_all(&mess.write());
    }
}

/// `CFileHandleDiagHandler`
struct CFileHandler(Mutex<std::fs::File>);

impl CDiagHandler for CFileHandler {
    fn post(&self, mess: &SDiagMessage) {
        let _ = self.0.lock().unwrap_or_else(|e| e.into_inner()).write_all(&mess.write());
    }
}

/// none: stderr
static sm_Handler: Mutex<Option<Arc<dyn CDiagHandler>>> = Mutex::new(None);

thread_local! {
    /// Not in the original: a handler for the messages of one thread, for users of the library
    static s_ThreadHandler: RefCell<Option<Arc<dyn CDiagHandler>>> = const { RefCell::new(None) };
}

/// Puts the previous handler of the thread back.
pub struct CThreadDiagHandlerGuard(Option<Arc<dyn CDiagHandler>>);

impl Drop for CThreadDiagHandlerGuard {
    fn drop(&mut self) {
        s_ThreadHandler.set(self.0.take());
    }
}

pub fn set_thread_diag_handler(handler: Option<Arc<dyn CDiagHandler>>) -> CThreadDiagHandlerGuard {
    CThreadDiagHandlerGuard(s_ThreadHandler.replace(handler))
}

pub fn get_thread_diag_handler() -> Option<Arc<dyn CDiagHandler>> {
    s_ThreadHandler.with_borrow(Clone::clone)
}

pub fn get_diag_handler() -> Arc<dyn CDiagHandler> {
    if let Some(handler) = get_thread_diag_handler() {
        return handler;
    }
    sm_Handler.lock().unwrap_or_else(|e| e.into_inner()).clone().unwrap_or_else(|| Arc::new(CStderrHandler))
}

pub fn set_diag_handler(handler: Arc<dyn CDiagHandler>) {
    *sm_Handler.lock().unwrap_or_else(|e| e.into_inner()) = Some(handler);
}

/// `SetLogFile(file_name, eDiagFile_All)`: messages go to the end of this file. False if it can't be opened.
pub fn set_log_file(file_name: &[u8]) -> bool {
    use std::os::unix::ffi::OsStrExt;
    match std::fs::OpenOptions::new().append(true).create(true).open(std::ffi::OsStr::from_bytes(file_name)) {
        Ok(f) => {
            set_diag_handler(Arc::new(CFileHandler(Mutex::new(f))));
            true
        }
        Err(_) => false,
    }
}

/// `CDiagContext::m_Messages`: the messages until the application has set up its log, which then shows them again
static m_Messages: Mutex<Option<Vec<SDiagMessage>>> = Mutex::new(None);

/// `InitMessages`
pub fn init_messages() {
    *m_Messages.lock().unwrap_or_else(|e| e.into_inner()) = Some(Vec::new());
}

/// `DiscardMessages`
pub fn discard_messages() {
    *m_Messages.lock().unwrap_or_else(|e| e.into_inner()) = None;
}

/// `FlushMessages` and `DiscardMessages`
pub fn flush_messages() {
    let messages = m_Messages.lock().unwrap_or_else(|e| e.into_inner()).take();
    let handler = get_diag_handler();
    messages.into_iter().flatten().for_each(|m| handler.post(&m));
}

fn s_post(sev: EDiagSev, is_log: bool, err: (i32, i32), err_text: string, msg: &[u8], place: (&'static str, u32)) {
    let guard = m_CollectGuards.with_borrow(|g| g.last().copied());
    let (print_sev, collect_sev) = match guard {
        Some(guard) => (guard.m_PrintSev, guard.m_CollectSev),
        None if get_thread_diag_handler().is_some() => (eDiag_Warning, eDiag_Warning),
        None => (sm_PostSeverity.load(Relaxed), sm_PostSeverity.load(Relaxed)),
    };
    if sev < collect_sev {
        return;
    }
    if err != (0, 0) && ((err.0 as u64) << 32) | err.1 as u32 as u64 == s_FilterOut.load(Relaxed) {
        return;
    }
    let prefix = m_PostPrefix.with_borrow(string::clone);
    let mut mess = SDiagMessage { m_Severity: sev, m_Text: msg.to_vec(), m_IsLog: is_log, m_ErrCode: err.0, m_ErrSubCode: err.1, m_ErrText: err_text, m_Prefix: prefix, m_File: place.0, m_Line: place.1, m_HasAllFlags: m_AllFlags.load(Relaxed) };
    if sev < print_sev {
        // the prefix is only set when a message is posted at once
        mess.m_Prefix.clear();
        m_DiagCollection.with_borrow_mut(|c| c.push(mess));
        return;
    }
    s_diag_handler(mess);
}

/// `CDiagBuffer::DiagHandler`
fn s_diag_handler(mess: SDiagMessage) {
    get_diag_handler().post(&mess);
    if let Some(messages) = &mut *m_Messages.lock().unwrap_or_else(|e| e.into_inner()) {
        messages.push(mess);
    }
}

/// What a `CDiagCollectGuard` does with the collected messages. `ePrintCapped`: print them with a severity of at most Info
#[derive(Clone, Copy, PartialEq)]
pub enum ECollectAction {
    ePrint,
    ePrintCapped,
    eDiscard,
}

#[derive(Clone, Copy)]
struct SCollectGuard {
    m_PrintSev: EDiagSev,
    m_CollectSev: EDiagSev,
    m_StartingPoint: usize,
}

thread_local! {
    static m_CollectGuards: RefCell<Vec<SCollectGuard>> = const { RefCell::new(Vec::new()) };
    static m_DiagCollection: RefCell<Vec<SDiagMessage>> = const { RefCell::new(Vec::new()) };
}

/// `CDiagCollectGuard`: collects messages of this thread, except for the severe ones. `RemoveCollectGuard` happens when it is dropped.
pub struct CDiagCollectGuard {
    m_Action: ECollectAction,
}

impl CDiagCollectGuard {
    /// Messages below `print_severity` that would be printed are collected. The limit for `ePrintCapped` is `eDiag_Info`.
    pub fn new(print_severity: EDiagSev, action: ECollectAction) -> Self {
        let post = sm_PostSeverity.load(Relaxed);
        m_CollectGuards.with_borrow_mut(|guards| {
            let (psev, csev) = guards.last().map_or((post, post), |g| (g.m_PrintSev, g.m_CollectSev));
            let m_StartingPoint = m_DiagCollection.with_borrow(Vec::len);
            guards.push(SCollectGuard { m_PrintSev: psev.max(print_severity), m_CollectSev: csev.min(post), m_StartingPoint });
        });
        CDiagCollectGuard { m_Action: action }
    }

    /// `Release(action)`
    pub fn release(mut self, action: ECollectAction) {
        self.m_Action = action;
    }
}

impl Drop for CDiagCollectGuard {
    fn drop(&mut self) {
        let (guard, last) = m_CollectGuards.with_borrow_mut(|guards| (guards.pop().unwrap(), guards.is_empty()));
        if self.m_Action == ECollectAction::ePrintCapped {
            m_DiagCollection.with_borrow_mut(|c| {
                c.iter_mut().skip(guard.m_StartingPoint).for_each(|mess| mess.m_Severity = mess.m_Severity.min(eDiag_Info));
            });
        }
        if last {
            for mess in m_DiagCollection.take() {
                if self.m_Action != ECollectAction::eDiscard && mess.m_Severity >= guard.m_CollectSev {
                    get_diag_handler().post(&mess);
                }
            }
        }
    }
}

/// File and line of the caller
#[track_caller]
fn s_place() -> (&'static str, u32) {
    let place = std::panic::Location::caller();
    (place.file(), place.line())
}

/// `ERR_POST(sev << msg)`
#[track_caller]
pub fn err_post(sev: EDiagSev, msg: &[u8]) {
    s_post(sev, false, (0, 0), string::new(), msg, s_place());
}

/// `ERR_POST(ex)`: a message for each exception, the oldest first, and one with the type and text of the newest that has the
/// main text.
#[track_caller]
pub fn err_post_exception(ex: &CException) {
    let mut pile = vec![ex];
    while let Some(prev) = &pile[pile.len() - 1].m_predecessor {
        pile.push(prev);
    }
    let main = pile.iter().find(|e| e.m_main_text).or(pile.last()).unwrap();
    let type_ = |e: &CException| format!("{}::{}", e.class, e.get_err_code_string());
    for e in pile.iter().rev() {
        s_post(eDiag_Error, false, (e.m_err_code, 0), type_(e).into_bytes(), &e.get_text(), (e.m_file, e.m_line));
    }
    let msg = [type_(main).as_bytes(), b" ", &main.get_text()].concat();
    s_post(eDiag_Error, false, (0, 0), string::new(), &msg, s_place());
}

/// `ERR_POST_X(subcode, sev << msg)`; `code` is the file's `NCBI_USE_ERRCODE_X`.
#[track_caller]
pub fn err_post_x(code: i32, subcode: i32, sev: EDiagSev, msg: &[u8]) {
    s_post(sev, false, (code, subcode), string::new(), msg, s_place());
}

/// `LOG_POST(sev << msg)`: the text only; without a severity the original uses Error.
pub fn log_post(sev: EDiagSev, msg: &[u8]) {
    s_post(sev, true, (0, 0), string::new(), msg, ("", 0));
}

/// `LOG_POST_X(subcode, sev << msg)`
pub fn log_post_x(code: i32, subcode: i32, sev: EDiagSev, msg: &[u8]) {
    s_post(sev, true, (code, subcode), string::new(), msg, ("", 0));
}

/// `LOG_POST_X(subcode, sev << msg << ex)`: a message for each exception, the oldest first, and one with the text and the newest
/// exception that has the main text.
pub fn log_post_exception_x(code: i32, subcode: i32, sev: EDiagSev, msg: &[u8], ex: &CException) {
    let mut pile = vec![ex];
    while let Some(prev) = &pile[pile.len() - 1].m_predecessor {
        pile.push(prev);
    }
    let main = pile.iter().find(|e| e.m_main_text).or(pile.last()).unwrap();
    let type_ = |e: &CException| format!("{}::{}", e.class, e.get_err_code_string());
    for e in pile.iter().rev() {
        s_post(sev.min(eDiag_Error), true, (e.m_err_code, 0), type_(e).into_bytes(), &e.get_text(), (e.m_file, e.m_line));
    }
    s_post(sev, true, (code, subcode), string::new(), &[msg, format!("({}) ", type_(main)).as_bytes(), &main.get_text()].concat(), ("", 0));
}

/// `NCBI_REPORT_EXCEPTION_X(subcode, title, ex)`: a message for each exception, the oldest first, and one with the
/// title and the newest exception that has the main text.
#[track_caller]
pub fn ncbi_report_exception_x(code: i32, subcode: i32, title: &str, ex: &CException) {
    let mut pile = vec![ex];
    while let Some(prev) = &pile[pile.len() - 1].m_predecessor {
        pile.push(prev);
    }
    let main = pile.iter().find(|e| e.m_main_text).or(pile.last()).unwrap();
    let type_ = |e: &CException| format!("{}::{}", e.class, e.get_err_code_string());
    for e in pile.iter().rev() {
        s_post(eDiag_Error, false, (e.m_err_code, 0), type_(e).into_bytes(), &e.get_text(), (e.m_file, e.m_line));
    }
    let msg = [format!("{title} ({}) ", type_(main)).as_bytes(), &main.get_text()].concat();
    s_post(eDiag_Error, false, (code, subcode), string::new(), &msg, s_place());
}
