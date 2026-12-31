//! connect/ncbi_socket: Plain portable TCP/IP socket API
//!
//! Only the client's side of a stream socket is here, which is all that BLAST uses. Left out: listening and datagram sockets, UNIX sockets,
//! triggers, waiting for many sockets at once (`SOCK_Poll()`), sockets on top of OS handles, hooks for errors and approval, logging of the
//! transferred data (a debugging output), sending out-of-band data, `SOCK_SetCork()`, and the address of the peer.
//!
//! The original waits with `poll()`, or with `select()` on macOS and where it is asked for; here it is always `poll()`.
//! IPv6 addresses are parsed but can't be connected to, as in the original.
use super::ncbi_ansi_ext::ncbi_has_spaces;
use super::ncbi_buffer::*;
use super::ncbi_connssl::*;
use super::ncbi_connutil::CONN_HOST_LEN;
use super::ncbi_core::*;
use super::ncbi_priv::*;
use super::ncbi_types::*;
use super::ncbi_util::{errno, ncbi_message_plus_error, strerror};
use crate::corelib::string;
use crate::{CORE_LOG_X, STR};
use core::ffi::{c_char, c_int};
use core::ptr::{null, null_mut};
use libc::timeval;
use std::ffi::{CStr, CString};
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering::Relaxed};
use std::sync::{Once, OnceLock};

/// Minimal size of the data buffer chunk in the socket internal buffer(s)
const SOCK_BUF_CHUNK_SIZE: usize = 16384;

type TSOCK_Handle = c_int;
const SOCK_INVALID: TSOCK_Handle = -1;

pub const g_kNcbiSockNameAbbr: &str = "SOCK";

/// `ESwitch`
pub type ESwitch = u32;
pub const eOff: ESwitch = 0;
pub const eOn: ESwitch = 1;
pub const eDefault: ESwitch = 2;

pub type TSOCK_Flags = u32;
/// NB: logging is inherited in accepted SOCK
pub const fSOCK_LogOff: TSOCK_Flags = eOff;
pub const fSOCK_LogOn: TSOCK_Flags = eOn;
pub const fSOCK_LogDefault: TSOCK_Flags = eDefault;
/// keep socket alive (if supported by OS)
pub const fSOCK_KeepAlive: TSOCK_Flags = 8;
/// can be applied to all sockets
pub const fSOCK_KeepOnExec: TSOCK_Flags = 0x20;
/// subsumes CloseOnExec regardless of Keep
pub const fSOCK_Secure: TSOCK_Flags = 0x40;
/// retain OS handle in SOCK_Close[Ex]()
pub const fSOCK_KeepOnClose: TSOCK_Flags = 0x80;
pub const fSOCK_ReadOnWrite: TSOCK_Flags = 0x100;
pub const fSOCK_InterruptOnSignal: TSOCK_Flags = 0x200;

/// Socket \[it must be in one-piece\]
pub struct SOCK_struct {
    /// OS-specific socket handle
    sock: TSOCK_Handle,
    /// the internal ID (cf. "s_ID_Counter")
    id: u32,

    /* connection point */
    /// peer host (network byte order)
    pub(super) host: u32,
    /// peer port (host byte order)
    port: u16,
    /// this socket's port number, host b.o.
    myport: u16,

    /* status and I/O */
    /// how to log events
    log: ESwitch,
    /// enable/disable automatic read-on-write
    r_on_w: ESwitch,
    /// enable/disable I/O restart on signals
    i_on_sig: ESwitch,
    /// read  status:  eIO_Closed if was shut down
    r_status: EIO_Status,
    /// Stream sockets: 'End of file' seen on read
    eof: bool,
    /// write status:  eIO_Closed if was shut down
    w_status: EIO_Status,
    /// true if connection is still initing
    pending: bool,
    /// whether to keep OS handle upon close
    keep: bool,
    /// =1 if close-on-exec must NOT be set
    crossexec: bool,
    /// =1 if remote end-point is fully connected
    connected: bool,
    /// =1 if needs to be kept alive (if OS supp.)
    keepalive: bool,

    /// secure context if secure socket
    sslctx: Option<SNcbiSSLctx>,

    /* timeouts, normalized; None is infinite */
    /// finite read  timeout value
    r_tv: Option<timeval>,
    /// finite write timeout value
    w_tv: Option<timeval>,
    /// finite close timeout value
    c_tv: Option<timeval>,

    /* aux I/O data */
    /// read  buffer
    r_buf: BUF,
    /// write buffer
    w_buf: BUF,
    /// SOCK: how much data is pending for output
    w_len: usize,
    /// encrypted data that came while the secure session was writing, which is the next that it reads
    x_raw: BUF,

    /* statistics */
    /// total # of bytes read (in all completed connections and in the current one)
    n_read: TNCBI_BigCount,
    /// total # of bytes written
    n_written: TNCBI_BigCount,
}

pub type SOCK = Box<SOCK_struct>;

impl Drop for SOCK_struct {
    /// Usually closed before, `sock_close()`
    fn drop(&mut self) {
        if self.sock != SOCK_INVALID {
            // Safety: nothing else has the descriptor
            unsafe { libc::close(self.sock) };
        }
    }
}

/// Initial data for a new socket
#[derive(Default)]
pub struct SSOCK_Init<'a> {
    pub data: &'a [u8],
    pub host: Option<&'a [u8]>,
}

/// What `s_Select()` waits for, and what it found
struct SSOCK_Poll {
    event: EIO_Event,
    revent: EIO_Event,
}

/// Through ID counter
static s_ID_Counter: AtomicU32 = AtomicU32::new(0);

/// Read-while-writing switch: no read-on-write by default
const s_ReadOnWrite: ESwitch = eOff;
/// I/O restart on signals: restart I/O by default
const s_InterruptOnSignal: ESwitch = eOff;

/// SSL support
static s_SSL: OnceLock<Option<SOCKSSL>> = OnceLock::new();

/******************************************************************************
 *  ERROR REPORTING
 */

const EAI_BASE: i32 = 100000;

fn s_str_error(s: Option<&SOCK_struct>, error: i32) -> string {
    if error == 0 {
        return string::new();
    }
    if error < 0
        && let Some(ctx) = s.and_then(|s| s.sslctx.as_ref())
        && ssl().is_some()
    {
        let strerr = match &ctx.sess {
            Some(sess) => sess.error(),
            None => b"cannot create a session for this host".to_vec(),
        };
        if !strerr.is_empty() {
            return strerr;
        }
    }
    s_str_error_internal(error)
}

/// `s_StrErrorInternal()` (ncbi_strerror.c)
fn s_str_error_internal(error: i32) -> string {
    let text = match error - EAI_BASE {
        libc::EAI_AGAIN => "Temporary failure in name resolution",
        libc::EAI_BADFLAGS => "Invalid value for lookup flags",
        libc::EAI_FAIL => "Non-recoverable failure in name resolution",
        libc::EAI_FAMILY => "Address family not supported",
        libc::EAI_MEMORY => "Memory allocation failure",
        libc::EAI_NONAME => "Host and/or service name unknown",
        libc::EAI_OVERFLOW => "Argument buffer overflow",
        libc::EAI_SERVICE => "Service name not supported for socket type",
        libc::EAI_SOCKTYPE => "Socket type not supported",
        _ => return strerror(error),
    };
    text.into()
}

/// `CORE_LOGF_ERRNO_EXX()`
#[track_caller]
fn log_errno(s: Option<&SOCK_struct>, subcode: i32, level: ELOG_Level, error: i32, message: &[u8]) {
    if level == eLOG_Trace {
        return;
    }
    let descr = s_str_error(s, error);
    CORE_LOG_X!(Connect_Socket, subcode, level, ncbi_message_plus_error(&STR!(s.map_or_else(string::new, s_id), message), error, &descr));
}

fn x_id_counter() -> u32 {
    s_ID_Counter.fetch_add(1, Relaxed) + 1
}

/// The start of each message about a socket
fn s_id(s: &SOCK_struct) -> string {
    let cp = if s.host != 0 || s.port != 0 { sock_host_port_to_string(s.host, s.port) } else { String::new() };
    let sname = if s.sslctx.is_some() { "SSOCK" } else { "SOCK" };
    let fd = if s.sock != SOCK_INVALID { s.sock.to_string() } else { "?".into() };
    let at = if cp.is_empty() { "" } else { "@" };
    STR!(format!("{sname}#{}[{fd}]{at}", s.id), cp, ": ")
}

/******************************************************************************
 *  STimeout <--> struct timeval CONVERSIONS
 */

fn s_to2tv(to: Option<STimeout>) -> Option<timeval> {
    to.map(|to| timeval { tv_sec: (to.usec / 1000000).wrapping_add(to.sec) as _, tv_usec: (to.usec % 1000000) as _ })
}

const kZero: Option<timeval> = Some(timeval { tv_sec: 0, tv_usec: 0 });

fn is_zero(tv: &Option<timeval>) -> bool {
    matches!(tv, Some(tv) if tv.tv_sec == 0 && tv.tv_usec == 0)
}

/******************************************************************************
 *  API INITIALIZATION, SHUTDOWN/CLEANUP, and UTILITY
 */

fn s_init() {
    static s_Initialized: Once = Once::new();
    // Safety: all pointers are to variables here
    s_Initialized.call_once(|| unsafe {
        let mut sa: libc::sigaction = core::mem::zeroed();
        if libc::sigaction(libc::SIGPIPE, null(), &mut sa) != 0 || sa.sa_sigaction == libc::SIG_DFL {
            sa = core::mem::zeroed();
            sa.sa_sigaction = libc::SIG_IGN;
            libc::sigaction(libc::SIGPIPE, &sa, null_mut());
        }
    });
}

/// Returns the functions for secure sockets if `secure` (an error if there are none)
fn s_init_api(secure: bool) -> EIO_Status {
    s_init();
    if !secure {
        return eIO_Success;
    }
    let ssl = s_SSL.get_or_init(|| {
        let mut status = eIO_NotSupported;
        let ssl = super::ncbi_tls::ncbi_setup_tls();
        if let Some(ssl) = ssl {
            status = (ssl.Init)();
            if status == eIO_Success {
                return Some(ssl);
            }
        }
        let (what, provider) = match ssl {
            Some(ssl) => ("initialize", STR!(" ", ssl.Name)),
            None => ("setup", string::new()),
        };
        CORE_LOG_X!(0, 0, eLOG_Critical, "Failed to ", what, " SSL provider", provider, ": ", io_status_str(status));
        None
    });
    if ssl.is_some() { eIO_Success } else { eIO_NotSupported }
}

fn ssl() -> Option<SOCKSSL> {
    s_SSL.get().copied().flatten()
}

/******************************************************************************
 *  gethost[by]...() WRAPPERS
 */

fn s_gethostname() -> Option<string> {
    let mut name = vec![0u8; CONN_HOST_LEN + 1];
    // Safety: the size is that of the buffer
    let failed = unsafe { libc::gethostname(name.as_mut_ptr().cast(), name.len()) } != 0;
    if failed {
        log_errno(None, 103, eLOG_Error, errno(), b"[SOCK_gethostname]  Failed gethostname()");
        return None;
    }
    let namesize = name.len().to_string();
    if name.last() != Some(&0) {
        CORE_LOG_X!(Connect_Socket, 104, eLOG_Error, "[SOCK_gethostname]  Buffer too small (", namesize, ") for \"", name, "\"");
        return None;
    }
    name.truncate(cut0(&name).len());
    if ncbi_has_spaces(&name) {
        CORE_LOG_X!(Connect_Socket, 162, eLOG_Error, "[SOCK_gethostname]  Hostname with spaces \"", name, "\"");
        return None;
    }
    Some(name).filter(|name| !name.is_empty())
}

fn x_is_apipa(addr: u32) -> bool {
    (addr & 0xFFFF0000) == 0xA9FE0000 /* 169.254/16 per IANA */
}

/// `getaddrinfo()`: the IPv4 addresses of a host, or the error
fn x_getaddrinfo(hostname: &CStr) -> Result<Vec<u32>, i32> {
    let mut addrs = Vec::new();
    // Safety: zeroes are valid for the structure; all pointers are to variables here, and the list is valid until it is freed
    unsafe {
        let mut hints: libc::addrinfo = core::mem::zeroed();
        let mut out: *mut libc::addrinfo = null_mut();
        hints.ai_family = libc::AF_INET; /* currently, we only handle IPv4 */
        let error = libc::getaddrinfo(hostname.as_ptr(), null(), &hints, &mut out);
        let error = match error {
            0 => libc::EFAULT,
            libc::EAI_SYSTEM => errno(),
            _ => error + EAI_BASE,
        };
        let mut ai = out;
        while !ai.is_null() {
            addrs.push((*(*ai).ai_addr.cast::<libc::sockaddr_in>()).sin_addr.s_addr);
            ai = (*ai).ai_next;
        }
        if !out.is_null() {
            libc::freeaddrinfo(out);
        }
        if addrs.is_empty() { Err(error) } else { Ok(addrs) }
    }
}

/// None is this computer
fn s_gethostbyname_(hostname: Option<&[u8]>, mut not_ip: bool, self_: bool, log: bool) -> u32 {
    let hostname = match hostname {
        Some(hostname) => cut0(hostname).to_vec(),
        None => {
            not_ip = true;
            match s_gethostname() {
                Some(name) => name,
                None => return 0,
            }
        }
    };

    if cfg!(target_os = "macos") && span(&hostname, b".0123456789") == hostname.len() {
        /* Darwin's inet_addr() does not care for integer overflows :-/ */
        if !sock_isip(&hostname) {
            return 0;
        }
    }

    if !not_ip {
        let host = inet_addr(&hostname);
        if host != u32::MAX {
            return host;
        }
    }
    match x_getaddrinfo(&CString::new(&hostname[..]).unwrap_or_default()) {
        Ok(addrs) => {
            /* x_ChooseSelfIP() */
            let chosen = addrs.iter().find(|&&ip| self_ && !sock_is_loopback_address(ip) && !x_is_apipa(u32::from_be(ip)));
            *chosen.unwrap_or(&addrs[0])
        }
        Err(error) => {
            if log {
                let name = &hostname[..hostname.len().min(CONN_HOST_LEN)];
                log_errno(None, 105, eLOG_Warning, error, &STR!("[SOCK_gethostbyname]  Failed getaddrinfo(\"", name, "\")"));
            }
            0
        }
    }
}

/// `inet_addr()`
fn inet_addr(cp: &[u8]) -> u32 {
    unsafe extern "C" {
        fn inet_addr(cp: *const c_char) -> u32;
    }
    let cp = CString::new(cut0(cp)).unwrap_or_default();
    // Safety: a string that ends with 0
    unsafe { inet_addr(cp.as_ptr()) }
}

/// a non-standard helper
fn s_getlocalhostaddress(reget: ESwitch) -> u32 {
    static s_Once: AtomicBool = AtomicBool::new(false);
    /* cached IP address of the local host */
    static s_LocalHostAddress: AtomicU32 = AtomicU32::new(0);
    if reget == eOn || (s_LocalHostAddress.load(Relaxed) == 0 && reget != eOff) {
        s_LocalHostAddress.store(s_gethostbyname_(None, false, true, false), Relaxed);
    }
    let address = s_LocalHostAddress.load(Relaxed);
    if address != 0 {
        return address;
    }
    if reget != eOff && !s_Once.swap(true, Relaxed) {
        let how = if reget == eDefault { ", using loopback instead" } else { "" };
        let level = if reget == eDefault { eLOG_Warning } else { eLOG_Error };
        CORE_LOG_X!(Connect_Socket, 9, level, "[SOCK::GetLocalHostAddress]  Cannot obtain local host address", how);
    }
    if reget == eDefault { sock_get_loopback_address() } else { 0 }
}

fn s_gethostbyname(hostname: &[u8], not_ip: bool, log: bool) -> u32 {
    static s_Once: AtomicBool = AtomicBool::new(false);
    let hostname = Some(hostname).filter(|hostname| !hostname.is_empty());
    let retval = s_gethostbyname_(hostname, not_ip, false, log);
    if retval != 0 && hostname.is_none() && sock_is_loopback_address(retval) && !s_Once.swap(true, Relaxed) {
        CORE_LOG_X!(Connect_Socket, 155, eLOG_Warning, "[SOCK::gethostbyname]  Got loopback address ", sock_ntoa(retval), " for local host name");
    }
    retval
}

fn s_gethostbyaddr(host0: u32) -> Option<string> {
    static s_Once: AtomicBool = AtomicBool::new(false);
    let host = if host0 == 0 { s_getlocalhostaddress(eDefault) } else { host0 };
    if host == 0 {
        return None;
    }
    let mut buf = [0u8; CONN_HOST_LEN + 1];
    let sin = x_sockaddr_in(host, 0);
    let len = size_of::<libc::sockaddr_in>() as libc::socklen_t;
    // Safety: the sizes are those of the variables
    let error = unsafe { libc::getnameinfo((&raw const sin).cast(), len, buf.as_mut_ptr().cast(), buf.len() as _, null_mut(), 0, 0) };
    let mut name = cut0(&buf).to_vec();
    if error != 0 || name.is_empty() {
        name = sock_ntoa(host).into_bytes();
    }
    let is_localhost = starts_with_nocase(&name, b"localhost");
    if ((host0 == sock_get_loopback_address() && !is_localhost) || (host0 == 0 && is_localhost)) && !s_Once.swap(true, Relaxed) {
        let what = if host0 != 0 { "loopback" } else { "local host" };
        CORE_LOG_X!(Connect_Socket, 10, eLOG_Warning, "[SOCK::gethostbyaddr]  Got \"", name, "\" for ", what, " address");
    }
    Some(name)
}

/******************************************************************************
 *  STATIC SOCKET HELPERS
 */

/// Switch the specified socket I/O between blocking and non-blocking mode
fn s_set_nonblock(sock: TSOCK_Handle, nonblock: bool) -> bool {
    x_fcntl(sock, libc::F_GETFL, libc::F_SETFL, libc::O_NONBLOCK, nonblock)
}

/// Set close-on-exec flag
fn s_set_cloexec(x_sock: TSOCK_Handle, cloexec: bool) -> bool {
    x_fcntl(x_sock, libc::F_GETFD, libc::F_SETFD, libc::FD_CLOEXEC, cloexec)
}

/// Sets or clears a flag of the descriptor
fn x_fcntl(x_sock: TSOCK_Handle, get: c_int, set: c_int, flag: c_int, on: bool) -> bool {
    // Safety: these commands only take and return numbers
    let flags = unsafe { libc::fcntl(x_sock, get, 0) };
    if flags == -1 {
        return false;
    }
    if on == (flags & flag != 0) {
        return true;
    }
    // Safety: as above
    unsafe { libc::fcntl(x_sock, set, if on { flags | flag } else { flags & !flag }) == 0 }
}

fn x_setsockopt<T: Copy>(x_sock: TSOCK_Handle, level: c_int, name: c_int, value: T) -> bool {
    // Safety: the size is that of the value, which is only read
    unsafe { libc::setsockopt(x_sock, level, name, (&raw const value).cast(), size_of::<T>() as libc::socklen_t) == 0 }
}

fn x_sockaddr_in(host: u32, port: u16) -> libc::sockaddr_in {
    // Safety: zeroes are valid for the structure
    let mut sin: libc::sockaddr_in = unsafe { core::mem::zeroed() };
    #[cfg(any(target_os = "macos", target_os = "ios", target_os = "freebsd"))]
    {
        sin.sin_len = size_of::<libc::sockaddr_in>() as u8;
    }
    sin.sin_family = libc::AF_INET as _;
    sin.sin_addr.s_addr = host;
    sin.sin_port = port.to_be();
    sin
}

const POLL_READ: i16 = libc::POLLIN | libc::POLLRDNORM | libc::POLLRDBAND | libc::POLLPRI;
const POLL_WRITE: i16 = libc::POLLOUT | libc::POLLWRNORM | libc::POLLWRBAND;
const _POLL_READY: i16 = libc::POLLERR | libc::POLLHUP;
const POLL_READ_READY: i16 = _POLL_READY | POLL_READ;
const POLL_WRITE_READY: i16 = _POLL_READY | POLL_WRITE;
const POLL_ERROR: i16 = libc::POLLNVAL;

/// Select on the socket I/O: `s_Poll_()` for one socket.
///
/// If "eIO_Write" event is inquired on a stream socket, and the socket is marked for upread, then returned "revent" may also include
/// "eIO_Read" to indicate that some input is available on that socket.
///
/// If "eIO_Read" event is inquired on a stream socket, and the socket still has its connection/data pending, the "revent" field may then
/// include "eIO_Write" to indicate that connection can be completed/data sent.
///
/// Return "eIO_Success" when the socket is found either ready (including "eIO_Read" event on "eIO_Write" for upreadable sockets, and/or
/// "eIO_Write" on "eIO_Read" for sockets in pending state when "asis!=0") or failing ("revent" contains "eIO_Close").
///
/// Return "eIO_Timeout", if timeout expired before any socket was capable of doing any IO.  Any other return code indicates some usage
/// failure.
fn s_select(s: &mut SOCK_struct, poll: &mut SSOCK_Poll, tv: Option<timeval>, asis: bool) -> EIO_Status {
    let event = poll.event;
    let fd = s.sock;
    if fd == SOCK_INVALID {
        poll.revent = eIO_Close;
        return eIO_Success;
    }

    let wait = match tv {
        Some(tv) => (tv.tv_sec as i64 * 1000 + (tv.tv_usec as i64 + 500) / 1000) as c_int,
        None => -1,
    };
    loop {
        /* optionally auto-resume if interrupted */
        let mut bitset = 0;
        if event & eIO_Write != 0 {
            if s.w_status != eIO_Closed {
                bitset |= POLL_WRITE;
            }
        }
        if !(event == eIO_Write && (asis || s.r_on_w == eOff || (s.r_on_w == eDefault && s_ReadOnWrite != eOn))) {
            if s.r_status != eIO_Closed && !s.eof {
                bitset |= POLL_READ;
            }
            if !(asis || event != eIO_Read || s.w_status == eIO_Closed || !(s.pending || s.w_len != 0)) {
                bitset |= POLL_WRITE;
            }
        }

        let mut x_poll = libc::pollfd { fd, events: bitset, revents: 0 };
        let count = if bitset != 0 { 1 } else { 0 };
        // Safety: there is one structure, or none is used
        let x_ready = unsafe { libc::poll(&mut x_poll, count, wait) };

        if x_ready > 0 {
            let revents = x_poll.revents;
            if revents & POLL_ERROR == 0 {
                if bitset & POLL_READ != 0 && revents & POLL_READ_READY != 0 {
                    poll.revent |= eIO_Read;
                }
                if bitset & POLL_WRITE != 0 && revents & POLL_WRITE_READY != 0 {
                    poll.revent |= eIO_Write;
                }
            } else {
                poll.revent = eIO_Close;
            }
            return eIO_Success;
        }
        if x_ready == 0 {
            /* timeout has expired */
            if tv.is_none() {
                continue;
            }
            return eIO_Timeout;
        }
        /* x_ready < 0 */
        let error = errno();
        if error != libc::EINTR {
            log_errno(Some(s), 147, eLOG_Error, error, b"[SOCK::Select]  Failed poll()");
            return eIO_Unknown;
        } else if s.i_on_sig == eOn || (s.i_on_sig == eDefault && s_InterruptOnSignal == eOn) {
            return eIO_Interrupt;
        }
    }
}

/// connect() could be async/interrupted by a signal or just cannot establish the connection immediately;  yet, it must have been in
/// progress (asynchronously), so wait here for it to succeed (become writeable).
fn s_is_connected_(s: &mut SOCK_struct, tv: Option<timeval>, what: &mut &'static str, error: &mut i32, writeable: bool) -> EIO_Status {
    let mut status;
    let mut poll = SSOCK_Poll { event: eIO_Write, revent: eIO_Open };

    *what = "";
    *error = 0;
    if s.w_status == eIO_Closed {
        return eIO_Closed;
    }

    if !writeable {
        status = s_select(s, &mut poll, tv, true);
        if status == eIO_Timeout {
            return status;
        }
        if status != eIO_Success {
            *error = errno();
        }
    } else {
        status = eIO_Success;
        poll.revent = eIO_Write;
    }

    if !s.connected && status == eIO_Success {
        let mut len = size_of::<i32>() as libc::socklen_t;
        // Safety: the size is that of the variable
        if unsafe { libc::getsockopt(s.sock, libc::SOL_SOCKET, libc::SO_ERROR, (&raw mut *error).cast(), &mut len) } != 0 {
            *error = errno();
            status = eIO_Unknown;
        } else if *error != 0 {
            status = eIO_Unknown;
        }
    }

    if status != eIO_Success || poll.revent != eIO_Write {
        if *error == libc::ECONNREFUSED || *error == libc::ETIMEDOUT {
            status = eIO_Closed;
            s.w_status = status;
            s.r_status = status;
        } else if status == eIO_Success {
            status = eIO_Unknown;
        }
        return status;
    }

    s.connected = true;

    if s.pending {
        if s.sslctx.is_some() {
            let (rtv, wtv) = (s.r_tv, s.w_tv);
            s.r_tv = tv;
            s.w_tv = tv;
            let opened = x_session(s, |sess, s| sess.open(s, error));
            s.w_tv = wtv;
            s.r_tv = rtv;
            status = opened.unwrap_or(eIO_NotSupported);
            if status == eIO_Success {
                s.pending = false;
            } else if opened.is_some() {
                *what = "SSL handshake";
            }
        } else {
            s.pending = false;
        }
    }

    status
}

/// Calls the secure session, which reads from and writes to the socket itself. None if there is none
fn x_session<R>(s: &mut SOCK_struct, f: impl FnOnce(&mut dyn SSSLSession, &mut SOCK_struct) -> R) -> Option<R> {
    let mut sess = s.sslctx.as_mut()?.sess.take()?;
    let result = f(sess.as_mut(), s);
    if let Some(ctx) = &mut s.sslctx {
        ctx.sess = Some(sess);
    }
    Some(result)
}

/// `s_Recv()` for the secure session
#[cfg(feature = "remote")]
pub(super) fn s_pull(s: &mut SOCK_struct, buf: &mut [u8], n_read: &mut usize) -> EIO_Status {
    if buf_size(&s.x_raw) != 0 {
        *n_read = buf_read(&mut s.x_raw, buf);
        return eIO_Success;
    }
    s_recv(s, buf, n_read)
}

/// Read as many as "size" bytes of data from the socket.  Return eIO_Success if at least one byte has been read or EOF has been reached (0
/// bytes read). Otherwise (nothing read), return an error code to indicate the problem.
/// NOTE:  This call is for stream sockets only.  Also, it can return the above mentioned EOF indicator only once, with all successive calls
/// to return an error (usually, eIO_Closed).
fn s_recv(s: &mut SOCK_struct, buf: &mut [u8], n_read: &mut usize) -> EIO_Status {

    if s.eof {
        return if s.r_status == eIO_Closed { eIO_Unknown } else { eIO_Closed };
    }
    if s.r_status == eIO_Closed {
        return eIO_Closed;
    }

    /* read from the socket */
    loop {
        /* optionally auto-resume if interrupted */
        // Safety: the size is that of the buffer
        let x_read = unsafe { libc::recv(s.sock, buf.as_mut_ptr().cast(), buf.len(), 0) };
        let error = if x_read < 0 { errno() } else { 0 };

        /* success/EOF? */
        if x_read >= 0 || matches!(error, libc::ENOTCONN | libc::ETIMEDOUT | libc::ENETRESET | libc::ECONNRESET | libc::ECONNABORTED) {
            /* statistics & logging */
            if x_read < 0 && s.log != eOff && s.n_read != 0 && s.n_written != 0 {
                let strerr = s_str_error(Some(s), error);
                CORE_LOG_X!(Connect_Socket, 109, eLOG_Error, s_id(s), strerr, " while reading at offset ", s.n_read.to_string());
            }

            if x_read > 0 {
                s.n_read += x_read as u64;
                *n_read = x_read as usize;
            } else {
                /* catch EOF/failure */
                s.eof = true;
                if x_read < 0 {
                    if error != libc::ENOTCONN {
                        s.w_status = eIO_Closed;
                    }
                    s.r_status = eIO_Closed;
                    return eIO_Unknown; /* error */
                }
            }
            s.r_status = eIO_Success;
            break; /* success */
        }

        if error == libc::EWOULDBLOCK || error == libc::EAGAIN {
            /* blocked -- wait for data to come;  return if timeout/error */
            if is_zero(&s.r_tv) {
                s.r_status = eIO_Timeout;
                break; /* timeout */
            }
            let mut poll = SSOCK_Poll { event: eIO_Read, revent: eIO_Open };
            let status = s_select(s, &mut poll, s.r_tv, true);
            if status == eIO_Timeout {
                s.r_status = eIO_Timeout;
                break; /* timeout */
            }
            if status != eIO_Success {
                return status;
            }
            if poll.revent == eIO_Close {
                return eIO_Unknown;
            }
            continue; /* read again */
        }

        if error != libc::EINTR {
            /* don't want to handle all possible errors... let them be "unknown" */
            s.r_status = eIO_Unknown;
            break; /* unknown */
        }

        if s.i_on_sig == eOn || (s.i_on_sig == eDefault && s_InterruptOnSignal == eOn) {
            s.r_status = eIO_Interrupt;
            break; /* interrupt */
        }
    }

    s.r_status
}

/// Read/Peek data from the socket.  Return eIO_Success iff some data have been read.  Return other (error) code if an error/EOF occurred
/// (zero bytes read). MSG_PEEK is not implemented on Mac, and it is poorly implemented on Win32, so we had to implement this feature by
/// ourselves.
/// NB:  peek = {-1=upread(!buf && !size), 0=read, 1=peek}
fn s_read(s: &mut SOCK_struct, buf: &mut [u8], n_read: &mut usize, peek: i32) -> EIO_Status {
    let size = buf.len();
    let mut rtv = None;
    let mut status;

    if peek >= 0 {
        *n_read = 0;
        status = s_write_pending(s, s.r_tv, false);
        if s.pending {
            return if status == eIO_Closed { eIO_Unknown } else { status };
        }
        if size == 0 {
            status = s.r_status;
            if status == eIO_Closed {
                status = eIO_Unknown;
            } else if s.eof {
                status = eIO_Closed;
            }
            return status;
        }
        *n_read = if peek != 0 { buf_peek(&s.r_buf, buf) } else { buf_read(&mut s.r_buf, buf) };
        if *n_read != 0 && (*n_read == size || peek == 0) {
            return eIO_Success;
        }
    } else {
        *n_read = 0;
    }

    let in_session = s.sslctx.as_ref().is_some_and(|ctx| ctx.sess.is_none());
    status = s.r_status;
    if (status == eIO_Closed || s.eof) && (in_session || buf_size(&s.x_raw) == 0) {
        if *n_read != 0 {
            return eIO_Success;
        }
        if status == eIO_Closed {
            return eIO_Unknown;
        }
        return eIO_Closed; /* EOF */
    }

    /* whether the read timeout has been replaced (by a zero one), and must be restored */
    let mut rtv_saved = false;
    if peek < 0 {
        /* upread */
        rtv = s.r_tv;
        rtv_saved = true;
        /*zero timeout*/
        s.r_tv = kZero;
    }
    let mut done = false;
    loop {
        /* if the caller's memory is too small */
        let mut p_buf: Vec<u8> = Vec::new();
        let mut x_todo = size - *n_read;
        let mut x_read = 0;

        let x_buf = if x_todo >= SOCK_BUF_CHUNK_SIZE {
            &mut buf[*n_read..]
        } else {
            x_todo = SOCK_BUF_CHUNK_SIZE;
            p_buf.resize(SOCK_BUF_CHUNK_SIZE, 0);
            &mut p_buf[..]
        };
        if s.sslctx.is_some() && !in_session {
            let Some(x_status) = x_session(s, |sess, s| sess.read(s, x_buf, &mut x_read)) else {
                status = eIO_NotSupported;
                break; /* error */
            };
            status = x_status;

            if status == eIO_Closed && !s.eof {
                s.r_status = eIO_Closed;
            }
        } else {
            status = s_recv(s, x_buf, &mut x_read);
        }
        if status != eIO_Success || x_read == 0 {
            if status == eIO_Success {
                status = eIO_Closed; /* EOF */
            }
            break;
        }

        if x_read < x_todo {
            done = true;
        }
        if in_session {
            /* the session is writing, and can't decrypt this now */
            buf_write(&mut s.x_raw, &x_buf[..x_read]);
            *n_read += x_read;
            if done {
                break;
            }
            continue;
        }

        let x_save;
        if peek >= 0 {
            x_todo = size - *n_read;
            if x_todo > x_read {
                x_todo = x_read;
            }
            if !p_buf.is_empty() {
                buf[*n_read..*n_read + x_todo].copy_from_slice(&p_buf[..x_todo]);
            }
            x_save = if peek != 0 { x_read } else { x_read - x_todo };
        } else {
            x_save = x_read;
        }
        if x_save != 0 {
            /* store the newly read/excess data in the internal input buffer */
            if p_buf.is_empty() {
                /* only a peek reads right into the caller's memory and saves it */
                buf_write(&mut s.r_buf, &buf[*n_read..*n_read + x_save]);
            } else {
                let skip = if peek != 0 { 0 } else { x_todo };
                p_buf.truncate(skip + x_save);
                if x_save < SOCK_BUF_CHUNK_SIZE / 2 {
                    buf_write(&mut s.r_buf, &p_buf[skip..]);
                } else {
                    buf_append_ex(&mut s.r_buf, p_buf, skip);
                }
            }
            if peek >= 0 {
                x_read = x_todo;
            }
        }
        *n_read += x_read;

        if status != eIO_Success || done {
            break;
        }
        if !rtv_saved {
            rtv = s.r_tv;
            rtv_saved = true;
            /*zero timeout*/
            s.r_tv = kZero;
        }
        if peek >= 0 /* not upread */ {
            break;
        }
    }
    if rtv_saved {
        s.r_tv = rtv;
    }

    if *n_read != 0 { eIO_Success } else { status /* non-eIO_Success */ }
}

/// s_Select() with stall protection:  try pull incoming data from sockets.
/// "revent" is always compatible with the requested "event".  That is, it always strips additional events that s_Select() may have set to
/// indicate additional I/O events the socket is ready for.  Return eIO_Timeout if no compatible event was found within the specified
/// timeout. Return eIO_Success if the socket is ready. Return other error code to indicate an error condition.
fn s_select_stallsafe(s: &mut SOCK_struct, poll: &mut SSOCK_Poll, tv: Option<timeval>) -> EIO_Status {
    loop {
        /* until ready, or one full "tv" term expires or error occurs */
        let status = s_select(s, poll, tv, false);
        if status != eIO_Success {
            return status;
        }

        if poll.revent == eIO_Close {
            return eIO_Success; /* ready */
        }
        if poll.revent & poll.event != 0 {
            poll.revent &= poll.event;
            return eIO_Success; /* ready */
        }

        /* not ready for the requested event */
        if poll.event == eIO_Read && poll.revent == eIO_Write {
            /* try to push pending writes */
            s_write_pending(s, kZero, true);
            if s.r_status == eIO_Closed || s.eof {
                poll.revent = eIO_Read;
                return eIO_Success; /* ready */
            }
            poll.revent = eIO_Open;
        } else if poll.event == eIO_Write && poll.revent == eIO_Read {
            /* try to upread immediately readable sockets */
            let mut dummy = 0;
            s_read(s, &mut [], &mut dummy, -1 /* upread */);
            if s.w_status == eIO_Closed {
                poll.revent = eIO_Write;
                return eIO_Success; /* ready */
            }
            poll.revent = eIO_Open;
        }
    }
}

fn s_wait(s: &mut SOCK_struct, event: EIO_Event, timeout: Option<STimeout>) -> EIO_Status {
    let mut poll = SSOCK_Poll { event, revent: eIO_Open };
    let status = s_select_stallsafe(s, &mut poll, s_to2tv(timeout));
    if status != eIO_Success {
        return status;
    }
    if poll.revent == eIO_Close {
        return eIO_Unknown;
    }
    status /* success */
}

/// Write data to the socket "as is" (as many bytes at once as possible). Return eIO_Success iff at least some bytes have been written
/// successfully. Otherwise (nothing written), return an error code to indicate the problem.
/// NOTE: This call is for stream sockets only.
pub(super) fn s_send(s: &mut SOCK_struct, data: &[u8], n_written: &mut usize) -> EIO_Status {
    #[cfg(target_os = "linux")]
    const kFlags: c_int = libc::MSG_NOSIGNAL;
    #[cfg(not(target_os = "linux"))]
    const kFlags: c_int = 0;

    if s.w_status == eIO_Closed {
        return eIO_Closed;
    }

    /* write to the socket */
    loop {
        /* optionally auto-resume if interrupted */
        // Safety: the size is that of the data
        let x_written = unsafe { libc::send(s.sock, data.as_ptr().cast(), data.len(), kFlags) };
        let error = if x_written < 0 { errno() } else { 0 };

        if x_written >= 0 || matches!(error, libc::EPIPE | libc::ENOTCONN | libc::ETIMEDOUT | libc::ENETRESET | libc::ECONNRESET | libc::ECONNABORTED) {
            /* statistics & logging */
            if x_written <= 0 && s.log != eOff && s.n_read != 0 && s.n_written != 0 {
                let strerr = s_str_error(Some(s), error);
                CORE_LOG_X!(Connect_Socket, 109, eLOG_Error, s_id(s), strerr, " while writing at offset ", s.n_written.to_string());
            }

            if x_written > 0 {
                s.n_written += x_written as u64;
                *n_written = x_written as usize;
                s.w_status = eIO_Success;
                break; /* success */
            }
            if x_written < 0 {
                if error != libc::EPIPE && error != libc::ENOTCONN {
                    s.r_status = eIO_Closed;
                }
                s.w_status = eIO_Closed;
                break; /* closed */
            }
        }

        if x_written == 0 {
            return eIO_Unknown;
        }

        /* blocked -- retry if unblocked before the timeout expires (use stall protection if specified) */
        if error == libc::EWOULDBLOCK || error == libc::EAGAIN {
            if is_zero(&s.w_tv) {
                s.w_status = eIO_Timeout;
                break; /* timeout */
            }
            let mut poll = SSOCK_Poll { event: eIO_Write, revent: eIO_Open };
            /* stall protection:  try pulling incoming data from the socket */
            let status = s_select_stallsafe(s, &mut poll, s.w_tv);
            if status == eIO_Timeout {
                s.w_status = eIO_Timeout;
                break; /* timeout */
            }
            if status != eIO_Success {
                return status;
            }
            if poll.revent == eIO_Close {
                return eIO_Unknown;
            }
            continue; /* try to write again */
        }

        if error != libc::EINTR {
            /* don't want to handle all possible errors... let them be "unknown" */
            s.w_status = eIO_Unknown;
            break; /* unknown */
        }

        if s.i_on_sig == eOn || (s.i_on_sig == eDefault && s_InterruptOnSignal == eOn) {
            s.w_status = eIO_Interrupt;
            break; /* interrupt */
        }
    }

    s.w_status
}

fn s_write_data(s: &mut SOCK_struct, data: &[u8], n_written: &mut usize) -> EIO_Status {
    *n_written = 0;
    if s.sslctx.is_some() {
        let status = x_session(s, |sess, s| sess.write(s, data, n_written)).unwrap_or(eIO_NotSupported);

        if status == eIO_Closed {
            s.w_status = eIO_Closed;
        }
        return status;
    }
    s_send(s, data, n_written)
}

/// Writes all of the data unless there is an error, which gets into "status"; returns how much was written
fn x_write_buf(s: &mut SOCK_struct, status: &mut EIO_Status, data: &[u8]) -> usize {
    let mut n_written = 0;

    loop {
        let mut x_written = 0;
        *status = s_write_data(s, &data[n_written..], &mut x_written);
        if *status != eIO_Success {
            break;
        }
        n_written += x_written;
        if n_written == data.len() {
            break;
        }
    }

    n_written
}

fn s_write_pending(s: &mut SOCK_struct, tv: Option<timeval>, writeable: bool) -> EIO_Status {
    if s.pending {
        let mut what = "";
        let mut error = 0;
        let status = s_is_connected_(s, tv, &mut what, &mut error, writeable);
        if status != eIO_Success {
            if status != eIO_Timeout {
                let level = if s.log != eOff { eLOG_Error } else { eLOG_Trace };
                let what = if what.is_empty() { "pending connect()" } else { what };
                log_errno(Some(s), 12, level, error, &STR!("[SOCK::WritePending]  Failed ", what, ": ", io_status_str(status)));
                s.w_status = status;
            }
            return status;
        }
    }
    if s.w_len == 0 {
        return eIO_Success;
    }
    if s.w_status == eIO_Closed {
        return eIO_Closed;
    }

    let wtv = s.w_tv;
    s.w_tv = tv;

    let mut status = eIO_Success;
    let w_len = s.w_len;
    /* writing uses the socket but not this buffer */
    let w_buf = core::mem::take(&mut s.w_buf);
    let done = buf_peek_at_cb(&w_buf, buf_size(&w_buf) - w_len, &mut |data| x_write_buf(s, &mut status, data), w_len);
    s.w_buf = w_buf;
    s.w_len -= done;

    s.w_tv = wtv;
    status
}

/// Write to the socket.  Return eIO_Success if some data have been written. Return other (error) code only if nothing at all can be written.
fn s_write(s: &mut SOCK_struct, data: &[u8], n_written: &mut usize) -> EIO_Status {
    *n_written = 0;
    if s.w_status == eIO_Closed {
        return eIO_Closed;
    }

    let status = s_write_pending(s, s.w_tv, false);
    if status != eIO_Success || data.is_empty() {
        if status == eIO_Timeout || status == eIO_Closed {
            return status;
        }
        return if !data.is_empty() { status } else { eIO_Success };
    }

    s_write_data(s, data, n_written)
}

fn s_shutdown(s: &mut SOCK_struct, dir: EIO_Event, tv: Option<timeval>) -> EIO_Status {
    let mut status = eIO_Success;
    let mut how = libc::SHUT_WR;

    if dir == eIO_Read {
        if s.eof {
            /* hit EOF (and maybe not yet shut down) -- so, flag it as been shut down, but do not perform the actual system call,
             * as it can cause smart OS'es like Linux to complain
             */
            s.eof = false;
            s.r_status = eIO_Closed;
        }
        if s.r_status == eIO_Closed {
            return eIO_Success; /* has been shut down already */
        }
        s.r_status = eIO_Closed;
        how = libc::SHUT_RD;
    } else {
        if dir == eIO_ReadWrite {
            if s.eof {
                s.eof = false;
                s.r_status = eIO_Closed;
            } else {
                how = libc::SHUT_RDWR;
            }
            if s.w_status == eIO_Closed && s.r_status == eIO_Closed {
                return eIO_Success; /* has been shut down already */
            }
        }
        if s.w_status == eIO_Closed && dir == eIO_Write {
            return eIO_Success; /* has been shut down already */
        }
        if s.w_status != eIO_Closed {
            status = s_write_pending(s, tv, false);
            if status != eIO_Success {
                if !s.pending && s.w_len != 0 {
                    if !is_zero(&tv) {
                        let what = match dir {
                            eIO_Open => "Leaving ",
                            eIO_Close => "Closing",
                            eIO_Write => "Shutting down for write",
                            _ => "Shutting down for read/write",
                        };
                        let func = if dir & eIO_ReadWrite != 0 { "Shutdown" } else { "Close" };
                        let plural = if s.w_len == 1 { "" } else { "s" };
                        CORE_LOG_X!(
                            Connect_Socket, 13, eLOG_Warning, s_id(s),
                            format!("[SOCK::{func}]  {what} with output ({} byte{plural}) still pending ({})", s.w_len, io_status_str(status))
                        );
                    }
                } else if dir & eIO_ReadWrite == 0 && s.w_len == 0 {
                    status = eIO_Success;
                }
            }
            if dir != eIO_Write && !s.pending && s.sslctx.is_some() {
                let (rtv, wtv) = (s.r_tv, s.w_tv);
                s.r_tv = tv;
                s.w_tv = tv;
                if let Some(x_status) = x_session(s, |sess, s| sess.close(s)) {
                    status = x_status;
                }
                s.w_tv = wtv;
                s.r_tv = rtv;
            }
            s.w_status = eIO_Closed;
        }

        s.w_len = 0;
        buf_erase(&mut s.w_buf);
        if dir != eIO_Write {
            s.eof = false;
            s.r_status = eIO_Closed;
            if dir & eIO_ReadWrite == 0 {
                return status;
            }
        }
    }

    /* Secure connection can use both READ and WRITE for any I/O */
    if dir != eIO_ReadWrite && s.sslctx.is_some() {
        return status;
    }

    // Safety: takes numbers
    if unsafe { libc::shutdown(s.sock, how) } != 0 {
        status = eIO_Unknown;
    }

    status
}

type TSOCK_Keep = u32;
const fSOCK_KeepNone: TSOCK_Keep = 0;
const fSOCK_KeepEvent: TSOCK_Keep = 1;
const fSOCK_KeepSession: TSOCK_Keep = 2;
const fSOCK_KeepPending: TSOCK_Keep = 4;

/// Close the socket either orderly (abort==0) or abnormally (abort!=0):
/// abort == -2 to abort the socket silently;
/// abort == -1 to abort the socket internally;
/// abort ==  1 to abort the socket from SOCK_Abort();
/// abort ==  2 to re-close the socket when SOCK_CreateOnTop*(sock) failed.
fn s_close(s: &mut SOCK_struct, mut abort: i32, mut keep: TSOCK_Keep) -> EIO_Status {
    let mut linger = false;
    let mut status;

    if (abort != 0 && abort < 2) || !s.keep {
        keep = fSOCK_KeepNone;
        if s.w_status != eIO_Closed {
            /* set the close()'s linger period be equal to the close timeout */
            let mut lgr = libc::linger { l_onoff: 0, l_linger: 0 };

            if abort != 0 {
                lgr.l_linger = 0; /* RFC 793, Abort */
                lgr.l_onoff = 1;
            } else {
                match s.c_tv {
                    None => {
                        linger = true;
                        lgr.l_linger = 120; /* this is standard TCP TTL, 2 minutes */
                        lgr.l_onoff = 1;
                    }
                    Some(tv) if tv.tv_sec != 0 || tv.tv_usec != 0 => {
                        let seconds = (tv.tv_sec as i64 + (tv.tv_usec as i64 + 500000) / 1000000) as c_int;
                        if seconds != 0 {
                            linger = true;
                            lgr.l_linger = seconds;
                            lgr.l_onoff = 1;
                        }
                    }
                    _ => {}
                }
            }
            if lgr.l_onoff != 0 {
                x_setsockopt(s.sock, libc::SOL_SOCKET, libc::SO_LINGER, lgr);
            }
            #[cfg(target_os = "linux")]
            if abort != 0 || is_zero(&s.c_tv) {
                x_setsockopt(s.sock, libc::IPPROTO_TCP, libc::TCP_LINGER2, -1 as c_int);
            }
        }

        if abort != 0 {
            s.eof = false;
            s.w_len = 0;
            s.pending = false;
            status = eIO_Success;
            buf_erase(&mut s.r_buf);
            buf_erase(&mut s.w_buf);
            s.w_status = eIO_Closed;
            s.r_status = eIO_Closed;
        } else {
            /* orderly shutdown in both directions */
            status = s_shutdown(s, eIO_Close, s.c_tv);
        }
    } else if keep & fSOCK_KeepPending == 0 {
        /* flush everything out */
        status = s_shutdown(s, eIO_Open, s.c_tv);
    } else {
        status = eIO_Success;
    }

    if keep & fSOCK_KeepSession == 0
        && let Some(ctx) = &mut s.sslctx
    {
        ctx.sess = None;
    }

    /* set the socket back to blocking mode */
    if !s.keep && linger {
        s_set_nonblock(s.sock, false);
    }

    if (abort != 0 && abort < 2) || !s.keep {
        if abort != 0 {
            abort = 1;
        }
        loop {
            /* close persistently - retry if interrupted by a signal */
            // Safety: nothing else has the descriptor
            if unsafe { libc::close(s.sock) } == 0 {
                break;
            }
            /* error */
            let error = errno();
            if error == libc::ENOTCONN/*already closed by now*/
                || (s.n_read | s.n_written == 0 && matches!(error, libc::ENETRESET | libc::ECONNRESET | libc::ECONNABORTED))
            {
                break;
            }
            if abort != 0 || error != libc::EINTR {
                let func: &[u8] = if abort != 0 { b"[SOCK::Abort]  Failed close()" } else { b"[SOCK::Close]  Failed close()" };
                log_errno(Some(s), 21, if abort == 1 { eLOG_Warning } else { eLOG_Error }, error, func);
                if abort > 1 || error != libc::EINTR {
                    status = if error == libc::ETIMEDOUT { eIO_Timeout } else { eIO_Unknown };
                    break;
                }
                if abort != 0 {
                    abort = 2;
                }
            }
        }
    }
    s.sock = SOCK_INVALID;

    s.myport = 0;
    status
}

/// Connect the (pre-allocated) socket to the specified "host:port" address.
fn s_connect(s: &mut SOCK_struct, host: &[u8], port: u16, timeout: Option<STimeout>) -> EIO_Status {
    let mut error;

    /* initialize internals */
    if s_init_api(s.sslctx.is_some()) != eIO_Success {
        return eIO_NotSupported;
    }

    /* first, set the port to connect to (same port if zero) */
    if port != 0 {
        s.port = port;
    }
    /* get address of the remote host */
    s.host = s_gethostbyname(host, false, s.log != eOff);
    if s.host == 0 {
        CORE_LOG_X!(Connect_Socket, 22, eLOG_Error, s_id(s), "[SOCK::Connect]  Failed SOCK_gethostbyname(\"", host, "\")");
        return eIO_Unknown;
    }
    let addr = x_sockaddr_in(s.host, s.port);

    /* create a new socket */
    // Safety: takes numbers
    let fd = unsafe { libc::socket(libc::AF_INET, libc::SOCK_STREAM, 0) };
    if fd == SOCK_INVALID {
        log_errno(Some(s), 23, eLOG_Error, errno(), b"[SOCK::Connect]  Cannot create socket");
        return eIO_Unknown;
    }
    s.sock = fd;

    /* set non-blocking mode */
    if !s_set_nonblock(fd, true) {
        log_errno(Some(s), 24, eLOG_Error, errno(), b"[SOCK::Connect]  Cannot set socket to non-blocking mode");
        s_close(s, -2 /* silent abort */, fSOCK_KeepNone);
        return eIO_Unknown;
    }

    if s.keepalive && !x_setsockopt(fd, libc::SOL_SOCKET, libc::SO_KEEPALIVE, 1 as c_int) {
        log_errno(Some(s), 151, eLOG_Warning, errno(), b"[SOCK::Connect]  Failed setsockopt(KEEPALIVE)");
    }
    if !x_setsockopt(fd, libc::SOL_SOCKET, libc::SO_OOBINLINE, 1 as c_int) {
        log_errno(Some(s), 135, eLOG_Warning, errno(), b"[SOCK::Connect]  Failed setsockopt(OOBINLINE)");
    }

    if (!s.crossexec || s.sslctx.is_some()) && !s_set_cloexec(fd, true) {
        log_errno(Some(s), 129, eLOG_Warning, errno(), b"[SOCK::Connect]  Cannot set socket close-on-exec mode");
    }

    if s.sslctx.is_some() && !x_create_session(s, 131, "Connect") {
        s_close(s, -2 /* silent abort */, fSOCK_KeepNone);
        return eIO_NotSupported;
    }

    /* establish connection to the peer */
    s.eof = false;
    s.r_status = eIO_Success;
    s.w_status = eIO_Success;
    s.pending = true;
    s.connected = false;
    let mut n = 0;
    loop {
        /* optionally auto-resume if interrupted */
        // Safety: the size is that of the address
        if unsafe { libc::connect(fd, (&raw const addr).cast(), size_of::<libc::sockaddr_in>() as libc::socklen_t) } == 0 {
            error = 0;
            break;
        }
        error = errno();
        if error != libc::EINTR || s.i_on_sig == eOn || (s.i_on_sig == eDefault && s_InterruptOnSignal == eOn) {
            break;
        }
        n = 1;
    }

    if error != 0 && ((n == 0 && error != libc::EINPROGRESS) || (n != 0 && error != libc::EALREADY)) && error != libc::EWOULDBLOCK {
        let status;
        if error != libc::EINTR {
            log_errno(Some(s), 25, if s.log != eOff { eLOG_Error } else { eLOG_Trace }, error, b"[SOCK::Connect]  Failed connect()");
            status = if error == libc::ECONNREFUSED { eIO_Closed } else { eIO_Unknown };
        } else {
            status = eIO_Interrupt;
        }
        s_close(s, -1 /* internal abort */, fSOCK_KeepNone);
        return status; /* error */
    }

    if error == 0 || !super::ncbi_types::is_zero(timeout) {
        let mut what = "";
        let x_tv = s_to2tv(timeout);

        let writeable = error == 0;
        let status = s_is_connected_(s, x_tv, &mut what, &mut error, writeable);
        if status != eIO_Success {
            let mut reason = io_status_str(status).to_string();
            if status == eIO_Timeout
                && let Some(tv) = x_tv
            {
                reason += &format!("[{}.{:06}]", tv.tv_sec, tv.tv_usec);
            }
            let level = if s.log != eOff { eLOG_Error } else { eLOG_Trace };
            let what = if what.is_empty() { "pending connect()" } else { what };
            log_errno(Some(s), 26, level, error, &STR!("[SOCK::Connect]  Failed ", what, ": ", reason));
            s_close(s, -1 /* internal abort */, fSOCK_KeepNone);
            return status;
        }
    }

    /* success: do not change any timeouts */
    s.w_len = buf_size(&s.w_buf);
    eIO_Success
}

/// Creates the session of a secure socket; the common part of `s_Connect_()` and `s_CreateOnTop()`
fn x_create_session(s: &mut SOCK_struct, subcode: i32, func: &str) -> bool {
    let host = s.sslctx.as_ref().and_then(|ctx| ctx.host.clone());
    let mut error = 0;
    let sess = ssl().and_then(|ssl| (ssl.Create)(s.host, host.as_deref(), &mut error));
    let created = sess.is_some();
    if let Some(ctx) = &mut s.sslctx {
        ctx.sess = sess;
    }
    if !created {
        let what = if ssl().is_some() { "Failed" } else { "Unable" };
        let host = host.map_or_else(string::new, |host| STR!(" with ", host));
        log_errno(Some(s), subcode, eLOG_Error, error, &STR!("[SOCK::", func, "]  ", what, " to initialize secure session", host));
    }
    created
}

/// The name for the secure session: not an address
fn x_ssl_host(init: &SSOCK_Init) -> Option<string> {
    init.host.filter(|host| !host.is_empty() && !sock_isip(host)).map(|host| host.to_vec())
}

fn x_new_sock(x_id: u32, flags: TSOCK_Flags) -> Box<SOCK_struct> {
    Box::new(SOCK_struct {
        sock: SOCK_INVALID,
        id: x_id,
        host: 0,
        port: 0,
        myport: 0,
        log: flags & (fSOCK_LogDefault | fSOCK_LogOn),
        r_on_w: if flags & fSOCK_ReadOnWrite != 0 { eOn } else { eDefault },
        i_on_sig: if flags & fSOCK_InterruptOnSignal != 0 { eOn } else { eDefault },
        r_status: eIO_Success,
        eof: false,
        w_status: eIO_Success,
        pending: false,
        keep: flags & fSOCK_KeepOnClose != 0,
        crossexec: flags & fSOCK_KeepOnExec != 0,
        connected: false,
        keepalive: flags & fSOCK_KeepAlive != 0,
        sslctx: None,
        r_tv: None,
        w_tv: None,
        c_tv: None,
        r_buf: BUF::default(),
        w_buf: BUF::default(),
        w_len: 0,
        x_raw: BUF::default(),
        n_read: 0,
        n_written: 0,
    })
}

/// `SOCK_CreateInternal()`: \[CLIENT-side\]  Connect client to another(server-side, listening) socket (socket() + connect() \[+ select()\])
pub fn sock_create_internal(host: &[u8], port: u16, timeout: Option<STimeout>, init: &SSOCK_Init, flags: TSOCK_Flags) -> (EIO_Status, Option<SOCK>) {
    if port == 0 {
        return (eIO_InvalidArg, None);
    }

    /* allocate memory for the internal socket structure(s) */
    let mut x_sock = x_new_sock(x_id_counter().wrapping_mul(1000), flags);
    if flags & fSOCK_Secure != 0 {
        x_sock.sslctx = Some(SNcbiSSLctx { sess: None, host: x_ssl_host(init) });
    }

    /* setup initial data */
    buf_set_chunk_size(&mut x_sock.r_buf, SOCK_BUF_CHUNK_SIZE);
    let size = init.data.len();
    if size != 0 {
        buf_set_chunk_size(&mut x_sock.w_buf, size);
        buf_write(&mut x_sock.w_buf, init.data);
    }

    /* connect */
    let status = s_connect(&mut x_sock, host, port, timeout);
    if status != eIO_Success {
        sock_close(x_sock);
        return (status, None);
    }
    (status, Some(x_sock))
}

/// `SOCK_CreateOnTopInternal()` with a SOCK handle: create a socket on top of another one, which gets emptied
pub fn sock_create_on_top_internal(orig: &mut SOCK_struct, init: &SSOCK_Init, flags: TSOCK_Flags) -> (EIO_Status, Option<SOCK>) {
    let x_id = x_id_counter().wrapping_mul(1000);

    let mut keep = fSOCK_KeepEvent;
    let mut keep_ctx = false;
    let fd = orig.sock;
    let mut oldfd = SOCK_INVALID;
    if fd == SOCK_INVALID {
        return (eIO_Closed, None);
    }
    if !orig.keep {
        orig.keep = true;
        oldfd = fd;
    }
    if orig.sslctx.is_none() == (flags & fSOCK_Secure == 0) {
        keep |= fSOCK_KeepPending;
        if flags & fSOCK_Secure != 0 {
            keep |= fSOCK_KeepSession;
            keep_ctx = true;
        }
    }
    let myport = orig.myport;
    s_close(orig, 0, keep);
    if oldfd != SOCK_INVALID {
        orig.keep = false;
    }

    /* initialize internals */
    if s_init_api(flags & fSOCK_Secure != 0) != eIO_Success {
        if oldfd != SOCK_INVALID {
            orig.sock = oldfd;
            s_close(orig, 2 /* re-close */, fSOCK_KeepNone);
        }
        return (eIO_NotSupported, None);
    }

    /* setup initial data */
    let mut w_buf = BUF::default();
    let size = init.data.len();
    if size != 0 {
        buf_set_chunk_size(&mut w_buf, size);
        buf_write(&mut w_buf, init.data);
    }

    /* create and fill in a socket handle */
    let mut s = x_new_sock(x_id, flags);
    s.sock = fd;
    s.host = orig.host;
    s.port = orig.port;
    s.myport = myport;
    s.pending = true; /* have to check at the nearest I/O */
    s.connected = orig.connected;
    /* all timeouts are infinite */
    if flags & fSOCK_Secure != 0 {
        let mut had_session = false;
        if keep_ctx && let Some(ctx) = &mut orig.sslctx {
            let sess = ctx.sess.take();
            had_session = sess.is_some();
            s.sslctx = Some(SNcbiSSLctx { sess, host: if had_session { ctx.host.clone() } else { x_ssl_host(init) } });
        } else {
            s.sslctx = Some(SNcbiSSLctx { sess: None, host: x_ssl_host(init) });
        }
        if had_session {
            s.pending = orig.pending;
            s.x_raw = core::mem::take(&mut orig.x_raw);
        } else if !x_create_session(&mut s, 132, "CreateOnTop") {
            if oldfd == SOCK_INVALID {
                s.sock = SOCK_INVALID; /* not to be closed */
            }
            return (eIO_NotSupported, None);
        }
    }

    let w_len = buf_size(&orig.w_buf) - orig.w_len;
    s.r_buf = core::mem::take(&mut orig.r_buf);
    s.w_buf = core::mem::take(&mut orig.w_buf);
    orig.w_len = 0;
    buf_discard(&mut s.w_buf, w_len);
    buf_splice(&mut s.w_buf, &mut w_buf);
    s.w_len = buf_size(&s.w_buf);

    let cloexec = !s.crossexec || s.sslctx.is_some();
    if (!orig.crossexec || orig.sslctx.is_some()) != cloexec && !s_set_cloexec(fd, cloexec) {
        log_errno(Some(&s), 124, eLOG_Warning, errno(), b"[SOCK::CreateOnTop]  Cannot modify socket close-on-exec mode");
    }

    /* success */
    (eIO_Success, Some(s))
}

/// Shutdown the connection in only one or both directions
pub fn sock_shutdown(s: &mut SOCK_struct, dir: EIO_Event) -> EIO_Status {
    if s.sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 54, eLOG_Error, s_id(s), "[SOCK::Shutdown]  Invalid socket");
        return eIO_Closed;
    }
    if dir == 0 || dir | eIO_ReadWrite != eIO_ReadWrite {
        CORE_LOG_X!(Connect_Socket, 15, eLOG_Error, s_id(s), "[SOCK::Shutdown]  Invalid direction #", dir.to_string());
        return eIO_InvalidArg;
    }
    s_shutdown(s, dir, s.c_tv)
}

/// Destroy the SOCK handle, closing the socket: `SOCK_Close()`, aka `SOCK_Destroy()`
pub fn sock_close(mut sock: SOCK) -> EIO_Status {
    if sock.sock == SOCK_INVALID { eIO_Closed } else { s_close(&mut sock, 0, fSOCK_KeepNone) }
}

/// Block on the socket until either read/write (dep. on "event") is available or timeout expires (if "timeout" is NULL then assume it
/// infinite).
pub fn sock_wait(s: &mut SOCK_struct, mut event: EIO_Event, timeout: Option<STimeout>) -> EIO_Status {
    if s.sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 56, eLOG_Error, s_id(s), "[SOCK::Wait]  Invalid socket");
        return eIO_Unknown;
    }

    /* check against already shutdown socket there */
    match event {
        eIO_Open => {
            if !s.connected || s.pending {
                let mut what = "";
                let mut unused = 0;
                return s_is_connected_(s, s_to2tv(timeout), &mut what, &mut unused, false);
            }
            if s.r_status == eIO_Success && s.w_status == eIO_Success {
                return if s.eof { eIO_Unknown } else { eIO_Success };
            }
            if s.r_status == eIO_Closed && s.w_status == eIO_Closed {
                return eIO_Closed;
            }
            return eIO_Unknown;
        }
        eIO_Read => {
            if buf_size(&s.r_buf) != 0 || buf_size(&s.x_raw) != 0 {
                return eIO_Success;
            }
            if s.r_status == eIO_Closed {
                let how = if s.eof { "closed" } else { "shut down" };
                CORE_LOG_X!(Connect_Socket, 57, eLOG_Warning, s_id(s), "[SOCK::Wait(R)]  Socket already ", how);
                return eIO_Closed;
            }
            if s.eof {
                return eIO_Closed;
            }
        }
        eIO_Write => {
            if s.w_status == eIO_Closed {
                CORE_LOG_X!(Connect_Socket, 58, eLOG_Warning, s_id(s), "[SOCK::Wait(W)]  Socket already shut down");
                return eIO_Closed;
            }
        }
        eIO_ReadWrite => {
            if buf_size(&s.r_buf) != 0 || buf_size(&s.x_raw) != 0 {
                return eIO_Success;
            }
            if (s.r_status == eIO_Closed || s.eof) && s.w_status == eIO_Closed {
                if s.r_status == eIO_Closed {
                    CORE_LOG_X!(Connect_Socket, 59, eLOG_Warning, s_id(s), "[SOCK::Wait(RW)]  Socket already shut down");
                }
                return eIO_Closed;
            }
            if s.r_status == eIO_Closed || s.eof {
                if s.r_status == eIO_Closed {
                    let how = if s.eof { "closed" } else { "shut down for reading" };
                    CORE_LOG_X!(Connect_Socket, 60, eLOG_Warning, s_id(s), "[SOCK::Wait(RW)]  Socket already ", how);
                }
                event = eIO_Write;
            } else if s.w_status == eIO_Closed {
                CORE_LOG_X!(Connect_Socket, 61, eLOG_Warning, s_id(s), "[SOCK::Wait(RW)]  Socket already shut down for writing");
                event = eIO_Read;
            }
        }
        _ => {
            CORE_LOG_X!(Connect_Socket, 62, eLOG_Error, s_id(s), "[SOCK::Wait]  Invalid event #", event.to_string());
            return eIO_InvalidArg;
        }
    }

    s_wait(s, event, timeout)
}

/// Specify timeout for the socket I/O.
pub fn sock_set_timeout(s: &mut SOCK_struct, event: EIO_Event, timeout: Option<STimeout>) -> EIO_Status {
    let tv = s_to2tv(timeout);
    match event {
        eIO_Read => s.r_tv = tv,
        eIO_Write => s.w_tv = tv,
        eIO_ReadWrite => {
            s.r_tv = tv;
            s.w_tv = tv;
        }
        eIO_Close => s.c_tv = tv,
        _ => {
            CORE_LOG_X!(Connect_Socket, 63, eLOG_Error, s_id(s), "[SOCK::SetTimeout]  Invalid event #", event.to_string());
            return eIO_InvalidArg;
        }
    }
    eIO_Success
}

/// Get the timeout for reading; None is infinite
pub fn sock_get_read_timeout(s: &SOCK_struct) -> Option<STimeout> {
    s.r_tv.map(|tv| STimeout { sec: tv.tv_sec as u32, usec: tv.tv_usec as u32 })
}

/// Read/peek up to "size" bytes from the socket
pub fn sock_read(s: &mut SOCK_struct, buf: &mut [u8], n_read: &mut usize, how: EIO_ReadMethod) -> EIO_Status {
    let mut status;
    let mut x_read = 0;

    if s.sock != SOCK_INVALID {
        match how {
            eIO_ReadPeek => status = s_read(s, buf, &mut x_read, 1),
            eIO_ReadPlain => status = s_read(s, buf, &mut x_read, 0),
            eIO_ReadPersist => {
                loop {
                    let mut xx_read = 0;
                    status = s_read(s, &mut buf[x_read..], &mut xx_read, 0);
                    x_read += xx_read;
                    if !(x_read < buf.len() && status == eIO_Success) {
                        break;
                    }
                }
            }
            _ => {
                CORE_LOG_X!(Connect_Socket, 65, eLOG_Error, s_id(s), "[SOCK::Read]  Unsupported read method #", how.to_string());
                status = eIO_NotSupported;
            }
        }
    } else {
        CORE_LOG_X!(Connect_Socket, 66, eLOG_Error, s_id(s), "[SOCK::Read]  Invalid socket");
        status = eIO_Unknown;
    }

    *n_read = x_read;
    status
}

/// Push the specified data back to the socket input queue (in the socket's internal read buffer).
pub fn sock_pushback(s: &mut SOCK_struct, data: &[u8]) -> EIO_Status {
    if s.sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 67, eLOG_Error, s_id(s), "[SOCK::Pushback]  Invalid socket");
        return eIO_Closed;
    }
    buf_pushback(&mut s.r_buf, data);
    eIO_Success
}

/// Return low-level socket I/O status of *last* socket operation.
pub fn sock_status(s: &SOCK_struct, direction: EIO_Event) -> EIO_Status {
    if !matches!(direction, eIO_Open | eIO_Read | eIO_Write) {
        return eIO_InvalidArg;
    }
    if s.sock == SOCK_INVALID {
        return if direction != eIO_Open { eIO_Unknown } else { eIO_Closed };
    }
    if !s.connected || s.pending {
        return eIO_Timeout;
    }
    match direction {
        eIO_Read if !s.eof => s.r_status,
        eIO_Read => {
            if s.r_status == eIO_Closed {
                eIO_Unknown
            } else {
                eIO_Closed
            }
        }
        eIO_Write => s.w_status,
        _ => eIO_Success,
    }
}

/// Write "size" bytes of "data" to the socket.
pub fn sock_write(s: &mut SOCK_struct, data: &[u8], n_written: &mut usize, how: EIO_WriteMethod) -> EIO_Status {
    let mut status;
    let mut x_written = 0;

    if s.sock != SOCK_INVALID {
        match how {
            eIO_WritePlain => status = s_write(s, data, &mut x_written),
            eIO_WritePersist => {
                loop {
                    let mut xx_written = 0;
                    status = s_write(s, &data[x_written..], &mut xx_written);
                    x_written += xx_written;
                    if !(x_written < data.len() && status == eIO_Success) {
                        break;
                    }
                }
            }
            _ => {
                CORE_LOG_X!(Connect_Socket, 69, eLOG_Error, s_id(s), "[SOCK::Write]  Unsupported write method #", how.to_string());
                status = eIO_NotSupported;
            }
        }
    } else {
        CORE_LOG_X!(Connect_Socket, 70, eLOG_Error, s_id(s), "[SOCK::Write]  Invalid socket");
        status = eIO_Closed;
    }

    *n_written = x_written;
    status
}

/// If there is outstanding connection or output data pending, cancel it.
pub fn sock_abort(s: &mut SOCK_struct) -> EIO_Status {
    if s.sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 71, eLOG_Warning, s_id(s), "[SOCK::Abort]  Invalid socket");
        return eIO_Closed;
    }
    s_close(s, 1 /* abort */, fSOCK_KeepNone)
}

/// By default, TCP/IP stack is allowed to delay the sending of incomplete packets; "on_off" disables (or enables) that.
pub fn sock_disable_os_send_delay(s: &mut SOCK_struct, on_off: bool) {
    if s.sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 156, eLOG_Warning, s_id(s), "[SOCK::DisableOSSendDelay]  Invalid socket");
        return;
    }
    if !x_setsockopt(s.sock, libc::IPPROTO_TCP, libc::TCP_NODELAY, on_off as c_int) {
        let what: &[u8] = if on_off { b"[SOCK::DisableOSSendDelay]  Failed setsockopt(TCP_NODELAY)" } else { b"[SOCK::DisableOSSendDelay]  Failed setsockopt(!TCP_NODELAY)" };
        log_errno(Some(s), 75, eLOG_Warning, errno(), what);
    }
}

/// Return true iff the socket is secure
pub fn sock_is_secure(s: &SOCK_struct) -> bool {
    s.sslctx.is_some()
}

/******************************************************************************
 *  GENERIC UTILITIES
 */

/// Convert IPv4 address to the dotted notation.
pub fn sock_ntoa(host: u32) -> String {
    std::net::Ipv4Addr::from(host.to_ne_bytes()).to_string()
}

/// `strtoul(str, &e, 0)` for a string that starts with a digit. None if the number is too large
fn x_strtoul_0(str: &[u8]) -> Option<(u64, usize)> {
    let (radix, start) = if at(str, 0) != b'0' {
        (10, 0)
    } else if matches!(at(str, 1), b'x' | b'X') && at(str, 2).is_ascii_hexdigit() {
        (16, 2)
    } else {
        (8, 0)
    };
    let mut val = 0u64;
    let mut end = start;
    while let Some(digit) = (at(str, end) as char).to_digit(radix) {
        val = val.checked_mul(radix as u64)?.checked_add(digit as u64)?;
        end += 1;
    }
    Some((val, end))
}

/// Check whether the given string represents a valid (or partial) IPv4 address
pub fn sock_isip_ex(str: &[u8], fullquad: bool) -> bool {
    let mut str = cut0(str);
    let mut val;

    let mut dots = 0;
    loop {
        if !isdigit(at(str, 0)) {
            return false;
        }
        let Some((x_val, end)) = x_strtoul_0(str) else {
            return false;
        };
        val = x_val;
        str = &str[end..];
        if at(str, 0) != b'.' {
            break;
        }
        dots += 1;
        if dots > 3 {
            return false;
        }
        if val > 255 {
            return false;
        }
        str = &str[1..];
    }

    str.is_empty() && (!fullquad || dots == 3) && val <= (0xFFFFFFFF >> (dots << 3))
}

pub fn sock_isip(str: &[u8]) -> bool {
    sock_isip_ex(str, false)
}

/// Return true if the address (network byte order) is a loopback one
pub fn sock_is_loopback_address(ip: u32) -> bool {
    /* 127/8 */
    ip.to_ne_bytes()[0] == 127
}

pub fn sock_host_to_net_long(value: u32) -> u32 {
    value.to_be()
}

/// The name of this computer, none on error.
pub fn sock_gethostname() -> Option<string> {
    s_init();
    s_gethostname()
}

/// Return INET host address (in network byte order) of the specified host (or local host, if hostname is empty); 0 on error
pub fn sock_gethostbyname(hostname: &[u8]) -> u32 {
    s_init();
    s_gethostbyname(hostname, false, false)
}

/// Take INET host address (in network byte order, 0 is this computer) and return the name, which the address corresponds to. Return none
/// on error.
pub fn sock_gethostbyaddr(host: u32) -> Option<string> {
    s_init();
    s_gethostbyaddr(host)
}

/// Get loopback address, in network byte order
pub fn sock_get_loopback_address() -> u32 {
    0x7F000001u32.to_be()
}

/// Get (and cache for faster follow-up retrievals) the address of local host
pub fn sock_get_local_host_address(reget: ESwitch) -> u32 {
    s_init();
    s_getlocalhostaddress(reget)
}

/// Read (skipping leading blanks) "\[host\]\[:port\]" from a string stopping at EOL or a blank character.
///
/// On success, return the length of the host:port string, which is 0 if it is none. If "flag", an unknown host is not an error, but gets the
/// address -1.
pub fn sock_string_to_host_port_ex(str: &[u8], host: &mut u32, port: &mut u16, flag: bool) -> Option<usize> {
    *host = 0;
    *port = 0;
    let str = cut0(str);
    if str.is_empty() {
        return None;
    }

    /* initialize internals */
    s_init();

    let len = str.iter().position(|&c| isspace(c) || c == b':').unwrap_or(str.len());
    if len > CONN_HOST_LEN {
        return None;
    }
    let mut p = 0;
    let mut end = len;
    if at(str, len) == b':' {
        let s = &str[len + 1..];
        if isspace(at(s, 0)) {
            return Some(0);
        }
        let (Some(i @ 0..=0xFFFF), n @ 1..) = strtol(s) else {
            return Some(0);
        };
        if n < s.len() && !isspace(s[n]) {
            return Some(0);
        }
        p = i as u16;
        end += 1 + n;
    }
    if len != 0 {
        let mut h = inet_addr(&str[..len]);
        if h == u32::MAX {
            h = s_gethostbyname(&str[..len], true /* not-IP */, false);
            if h == 0 {
                if !flag {
                    return Some(0);
                }
                h = u32::MAX;
            }
        }
        *host = h;
    }
    *port = p;
    Some(end)
}

/// Print numeric string "\[host\]\[:port\]".
pub fn sock_host_port_to_string(host: u32, port: u16) -> String {
    let mut x_buf = String::new();
    if host != 0 {
        x_buf = sock_ntoa(host);
    }
    if port != 0 || host == 0 {
        x_buf += &format!(":{port}");
    }
    x_buf
}
