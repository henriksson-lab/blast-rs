//! connect/ncbi_socket: Plain portable TCP/IP socket API
//!
//! Only the client's side of a stream socket is here, which is all that BLAST uses. Left out: listening and datagram sockets, UNIX sockets,
//! triggers, waiting for many sockets at once (`SOCK_Poll()`), sockets on top of OS handles, hooks for errors and approval, logging of the
//! transferred data (a debugging output), and sending out-of-band data.
//!
//! The original waits with `poll()`, or with `select()` on macOS and where it is asked for; here it is always `poll()`.
//! IPv6 addresses are parsed but can't be connected to, as in the original.
use super::ncbi_ansi_ext::ncbi_has_spaces;
use super::ncbi_buffer::*;
use super::ncbi_connssl::*;
use super::ncbi_connutil::CONN_HOST_LEN;
use super::ncbi_core::*;
use super::ncbi_ipv6::libc_errno;
use super::ncbi_priv::*;
use super::ncbi_types::*;
use super::ncbi_util::{ncbi_message_plus_error, strerror};
use crate::corelib::string;
use crate::{CORE_LOG_X, STR};
use core::ffi::{CStr, c_char, c_int, c_long, c_void};
use core::ptr::{null, null_mut};
use libc::timeval;
use std::ffi::CString;
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering::Relaxed};
use std::sync::{Once, OnceLock};

/// Minimal size of the data buffer chunk in the socket internal buffer(s)
const SOCK_BUF_CHUNK_SIZE: usize = 16384;

type TSOCK_Handle = c_int;
const SOCK_INVALID: TSOCK_Handle = -1;

pub static g_kNcbiSockNameAbbr: &CStr = c"SOCK";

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
    sslctx: Option<Box<SNcbiSSLctx>>,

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

    /* statistics */
    /// total # of bytes read (in all completed connections and in the current one)
    n_read: TNCBI_BigCount,
    /// total # of bytes written
    n_written: TNCBI_BigCount,
}

pub type SOCK = *mut SOCK_struct;

/// Initial data for a new socket
#[derive(Default)]
pub struct SSOCK_Init<'a> {
    pub data: &'a [u8],
    pub host: Option<&'a CStr>,
}

/// What `s_Select()` waits for, and what it found
struct SSOCK_Poll {
    sock: SOCK,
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

unsafe fn s_str_error(sock: SOCK, error: i32) -> string {
    if error == 0 {
        return string::new();
    }
    if !sock.is_null()
        && error < 0
        && let (Some(ctx), Some(Some(ssl))) = (&(*sock).sslctx, s_SSL.get())
    {
        let strerr = (ssl.Error)(ctx.sess, error);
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
unsafe fn log_errno(sock: SOCK, subcode: i32, level: ELOG_Level, error: i32, message: &[u8]) {
    if level == eLOG_Trace {
        return;
    }
    let descr = s_str_error(sock, error);
    CORE_LOG_X!(Connect_Socket, subcode, level, ncbi_message_plus_error(&STR!(s_id(sock), message), error, &descr));
}

unsafe fn errno() -> i32 {
    *libc_errno()
}

fn x_id_counter() -> u32 {
    s_ID_Counter.fetch_add(1, Relaxed) + 1
}

/// The start of each message about a socket
unsafe fn s_id(sock: SOCK) -> string {
    if sock.is_null() {
        return string::new();
    }
    let s = &*sock;
    let mut addr = [0 as c_char; 40];
    if s.host != 0 || s.port != 0 {
        sock_host_port_to_string(s.host, s.port, addr.as_mut_ptr(), addr.len());
    }
    let sname = if s.sslctx.is_some() { "SSOCK" } else { "SOCK" };
    let fd = if s.sock != SOCK_INVALID { s.sock.to_string() } else { "?".into() };
    let cp = cs(addr.as_ptr());
    let at = if cp.is_empty() { "" } else { "@" };
    STR!(format!("{sname}#{}[{fd}]{at}", s.id), cp, ": ")
}

/******************************************************************************
 *  STimeout <--> struct timeval CONVERSIONS
 */

unsafe fn s_to2tv(to: *const STimeout) -> Option<timeval> {
    if to.is_null() {
        return None;
    }
    Some(timeval { tv_sec: ((*to).usec / 1000000 + (*to).sec) as _, tv_usec: ((*to).usec % 1000000) as _ })
}

const kZero: Option<timeval> = Some(timeval { tv_sec: 0, tv_usec: 0 });

fn is_zero(tv: &Option<timeval>) -> bool {
    matches!(tv, Some(tv) if tv.tv_sec == 0 && tv.tv_usec == 0)
}

/******************************************************************************
 *  API INITIALIZATION, SHUTDOWN/CLEANUP, and UTILITY
 */

unsafe fn s_init() {
    static s_Initialized: Once = Once::new();
    s_Initialized.call_once(|| {
        let mut sa: libc::sigaction = core::mem::zeroed();
        if libc::sigaction(libc::SIGPIPE, null(), &mut sa) != 0 || sa.sa_sigaction == libc::SIG_DFL {
            sa = core::mem::zeroed();
            sa.sa_sigaction = libc::SIG_IGN;
            libc::sigaction(libc::SIGPIPE, &sa, null_mut());
        }
    });
}

/// Returns the functions for secure sockets if `secure` (an error if there are none)
unsafe fn s_init_api(secure: bool) -> EIO_Status {
    s_init();
    if !secure {
        return eIO_Success;
    }
    let ssl = s_SSL.get_or_init(|| {
        let mut status = eIO_NotSupported;
        let ssl = super::ncbi_tls::ncbi_setup_tls();
        if let Some(ssl) = ssl {
            status = (ssl.Init)(s_recv, s_send);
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

unsafe fn s_gethostname(name: *mut c_char, namesize: usize) -> i32 {
    let failed;
    *name = 0;
    *name.add(namesize - 1) = 0;
    if libc::gethostname(name, namesize) != 0 {
        let error = errno();
        log_errno(null_mut(), 103, eLOG_Error, error, b"[SOCK_gethostname]  Failed gethostname()");
        failed = true;
    } else if *name.add(namesize - 1) != 0 {
        let name = core::slice::from_raw_parts(name.cast::<u8>(), namesize);
        CORE_LOG_X!(Connect_Socket, 104, eLOG_Error, "[SOCK_gethostname]  Buffer too small (", namesize.to_string(), ") for \"", name, "\"");
        failed = true;
    } else if ncbi_has_spaces(name, libc::strlen(name)) {
        CORE_LOG_X!(Connect_Socket, 162, eLOG_Error, "[SOCK_gethostname]  Hostname with spaces \"", cs(name), "\"");
        failed = true;
    } else {
        failed = false;
    }

    if failed {
        *name = 0;
    }
    if *name != 0 { 0 } else { -1 }
}

fn x_is_apipa(addr: u32) -> bool {
    (addr & 0xFFFF0000) == 0xA9FE0000 /* 169.254/16 per IANA */
}

unsafe fn s_gethostbyname_(mut hostname: *const c_char, mut not_ip: bool, self_: bool, log: bool) -> u32 {
    let mut buf = [0 as c_char; CONN_HOST_LEN + 1];
    let mut host = 0;

    if hostname.is_null() {
        if s_gethostname(buf.as_mut_ptr(), buf.len()) != 0 {
            return 0;
        }
        not_ip = true;
        hostname = buf.as_ptr();
    }

    if cfg!(target_os = "macos") && cs(hostname).iter().all(|c| b".0123456789".contains(c)) {
        /* Darwin's inet_addr() does not care for integer overflows :-/ */
        if !sock_isip(hostname) {
            return 0;
        }
    }

    if !not_ip {
        host = inet_addr(hostname);
    }
    if not_ip || host == u32::MAX {
        let mut hints: libc::addrinfo = core::mem::zeroed();
        let mut out: *mut libc::addrinfo = null_mut();
        hints.ai_family = libc::AF_INET; /* currently, we only handle IPv4 */
        let mut error = libc::getaddrinfo(hostname, null(), &hints, &mut out);
        if error == 0 && !out.is_null() {
            let addr = |ai: *mut libc::addrinfo| (*(*ai).ai_addr.cast::<libc::sockaddr_in>()).sin_addr.s_addr;
            host = addr(out);
            if self_ && !(*out).ai_next.is_null() {
                /* x_ChooseSelfIP() */
                let mut tmp = out;
                while !tmp.is_null() {
                    let ip = addr(tmp);
                    if !sock_is_loopback_address(ip) && !x_is_apipa(u32::from_be(ip)) {
                        host = ip;
                        break;
                    }
                    tmp = (*tmp).ai_next;
                }
            }
        } else {
            if log {
                if error == libc::EAI_SYSTEM {
                    error = errno();
                } else if error != 0 {
                    error += EAI_BASE;
                } else {
                    error = libc::EFAULT;
                }
                let name = &cs(hostname)[..cs(hostname).len().min(CONN_HOST_LEN)];
                log_errno(null_mut(), 105, eLOG_Warning, error, &STR!("[SOCK_gethostbyname]  Failed getaddrinfo(\"", name, "\")"));
            }
            host = 0;
        }
        if !out.is_null() {
            libc::freeaddrinfo(out);
        }
    }

    host
}

/// `inet_addr()`
unsafe fn inet_addr(cp: *const c_char) -> u32 {
    unsafe extern "C" {
        fn inet_addr(cp: *const c_char) -> u32;
    }
    inet_addr(cp)
}

/// a non-standard helper
unsafe fn s_getlocalhostaddress(reget: ESwitch) -> u32 {
    static s_Once: AtomicBool = AtomicBool::new(false);
    /* cached IP address of the local host */
    static s_LocalHostAddress: AtomicU32 = AtomicU32::new(0);
    if reget == eOn || (s_LocalHostAddress.load(Relaxed) == 0 && reget != eOff) {
        s_LocalHostAddress.store(s_gethostbyname_(null(), false, true, false), Relaxed);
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

unsafe fn s_gethostbyname(mut hostname: *const c_char, not_ip: bool, log: bool) -> u32 {
    static s_Once: AtomicBool = AtomicBool::new(false);
    if !hostname.is_null() && *hostname == 0 {
        hostname = null();
    }
    let retval = s_gethostbyname_(hostname, not_ip, false, log);
    if retval != 0 && hostname.is_null() && sock_is_loopback_address(retval) && !s_Once.swap(true, Relaxed) {
        let mut addr = [0 as c_char; 40];
        sock_ntoa(retval, addr.as_mut_ptr(), addr.len());
        CORE_LOG_X!(Connect_Socket, 155, eLOG_Warning, "[SOCK::gethostbyname]  Got loopback address ", cs(addr.as_ptr()), " for local host name");
    }
    retval
}

unsafe fn s_gethostbyaddr(mut host: u32, name: *mut c_char, namesize: usize) -> *const c_char {
    static s_Once: AtomicBool = AtomicBool::new(false);
    let host0 = host;
    if host == 0 {
        host = s_getlocalhostaddress(eDefault);
    }
    if host == 0 {
        *name = 0;
        return null();
    }
    let mut sin = x_sockaddr_in(host, 0);
    let len = size_of::<libc::sockaddr_in>() as libc::socklen_t;
    if libc::getnameinfo((&raw mut sin).cast(), len, name, namesize as _, null_mut(), 0, 0) != 0 || *name == 0 {
        if sock_ntoa(host, name, namesize) != 0 {
            *name = 0;
            return null();
        }
    }
    let is_localhost = libc::strncasecmp(name, c"localhost".as_ptr(), 9) == 0;
    if ((host0 == sock_get_loopback_address() && !is_localhost) || (host0 == 0 && is_localhost)) && !s_Once.swap(true, Relaxed) {
        let what = if host0 != 0 { "loopback" } else { "local host" };
        CORE_LOG_X!(Connect_Socket, 10, eLOG_Warning, "[SOCK::gethostbyaddr]  Got \"", cs(name), "\" for ", what, " address");
    }
    name
}

/******************************************************************************
 *  STATIC SOCKET HELPERS
 */

/// Switch the specified socket I/O between blocking and non-blocking mode
unsafe fn s_set_nonblock(sock: TSOCK_Handle, nonblock: bool) -> bool {
    let flags = libc::fcntl(sock, libc::F_GETFL, 0);
    if flags == -1 {
        return false;
    }
    if nonblock == (flags & libc::O_NONBLOCK != 0) {
        return true;
    }
    libc::fcntl(sock, libc::F_SETFL, if nonblock { flags | libc::O_NONBLOCK } else { flags & !libc::O_NONBLOCK }) == 0
}

/// Set close-on-exec flag
unsafe fn s_set_cloexec(x_sock: TSOCK_Handle, cloexec: bool) -> bool {
    let flags = libc::fcntl(x_sock, libc::F_GETFD, 0);
    if flags == -1 {
        return false;
    }
    if cloexec == (flags & libc::FD_CLOEXEC != 0) {
        return true;
    }
    libc::fcntl(x_sock, libc::F_SETFD, if cloexec { flags | libc::FD_CLOEXEC } else { flags & !libc::FD_CLOEXEC }) == 0
}

unsafe fn x_setsockopt<T>(x_sock: TSOCK_Handle, level: c_int, name: c_int, value: T) -> bool {
    libc::setsockopt(x_sock, level, name, (&raw const value).cast(), size_of::<T>() as libc::socklen_t) == 0
}

unsafe fn x_sockaddr_in(host: u32, port: u16) -> libc::sockaddr_in {
    let mut sin: libc::sockaddr_in = core::mem::zeroed();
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
unsafe fn s_select(poll: &mut SSOCK_Poll, tv: Option<timeval>, asis: bool) -> EIO_Status {
    let sock = &mut *poll.sock;
    let event = poll.event;
    let fd = sock.sock;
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
            if sock.w_status != eIO_Closed {
                bitset |= POLL_WRITE;
            }
        }
        if !(event == eIO_Write && (asis || sock.r_on_w == eOff || (sock.r_on_w == eDefault && s_ReadOnWrite != eOn))) {
            if sock.r_status != eIO_Closed && !sock.eof {
                bitset |= POLL_READ;
            }
            if !(asis || event != eIO_Read || sock.w_status == eIO_Closed || !(sock.pending || sock.w_len != 0)) {
                bitset |= POLL_WRITE;
            }
        }

        let mut x_poll = libc::pollfd { fd, events: bitset, revents: 0 };
        let count = if bitset != 0 { 1 } else { 0 };
        let x_ready = libc::poll(&mut x_poll, count, wait);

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
            log_errno(sock, 147, eLOG_Error, error, b"[SOCK::Select]  Failed poll()");
            return eIO_Unknown;
        } else if sock.i_on_sig == eOn || (sock.i_on_sig == eDefault && s_InterruptOnSignal == eOn) {
            return eIO_Interrupt;
        }
    }
}

/// connect() could be async/interrupted by a signal or just cannot establish the connection immediately;  yet, it must have been in
/// progress (asynchronously), so wait here for it to succeed (become writeable).
unsafe fn s_is_connected_(sock: SOCK, tv: Option<timeval>, what: &mut &'static str, error: &mut i32, writeable: bool) -> EIO_Status {
    let s = &mut *sock;
    let mut status;
    let mut poll = SSOCK_Poll { sock, event: eIO_Write, revent: eIO_Open };

    *what = "";
    *error = 0;
    if s.w_status == eIO_Closed {
        return eIO_Closed;
    }

    *libc_errno() = 0;
    if !writeable {
        status = s_select(&mut poll, tv, true);
        if status == eIO_Timeout {
            return status;
        }
    } else {
        status = eIO_Success;
        poll.revent = eIO_Write;
    }

    if !s.connected && status == eIO_Success {
        let mut len = size_of::<i32>() as libc::socklen_t;
        if libc::getsockopt(s.sock, libc::SOL_SOCKET, libc::SO_ERROR, (&raw mut *error).cast(), &mut len) != 0 || *error != 0 {
            status = eIO_Unknown;
            /* if left zero, *error will be assigned errno just a bit later */
        }
    }

    if status != eIO_Success || poll.revent != eIO_Write {
        if *error == 0 {
            *error = errno();
        }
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
        if let Some(ctx) = &s.sslctx {
            let sess = ctx.sess;
            if let Some(ssl) = ssl() {
                let (rtv, wtv) = (s.r_tv, s.w_tv);
                s.r_tv = tv;
                s.w_tv = tv;
                status = (ssl.Open)(sess, error);
                let s = &mut *sock;
                s.w_tv = wtv;
                s.r_tv = rtv;
                if status == eIO_Success {
                    s.pending = false;
                } else {
                    *what = "SSL handshake";
                }
            } else {
                status = eIO_NotSupported;
            }
        } else {
            s.pending = false;
        }
    }

    status
}

/// Read as many as "size" bytes of data from the socket.  Return eIO_Success if at least one byte has been read or EOF has been reached (0
/// bytes read). Otherwise (nothing read), return an error code to indicate the problem.
/// NOTE:  This call is for stream sockets only.  Also, it can return the above mentioned EOF indicator only once, with all successive calls
/// to return an error (usually, eIO_Closed).
unsafe fn s_recv(sock: SOCK, buf: *mut c_void, size: usize, n_read: *mut usize) -> EIO_Status {
    let s = &mut *sock;

    if s.eof {
        return if s.r_status == eIO_Closed { eIO_Unknown } else { eIO_Closed };
    }
    if s.r_status == eIO_Closed {
        return eIO_Closed;
    }

    /* read from the socket */
    loop {
        /* optionally auto-resume if interrupted */
        let x_read = libc::recv(s.sock, buf, size, 0);
        let error = if x_read < 0 { errno() } else { 0 };

        /* success/EOF? */
        if x_read >= 0 || matches!(error, libc::ENOTCONN | libc::ETIMEDOUT | libc::ENETRESET | libc::ECONNRESET | libc::ECONNABORTED) {
            /* statistics & logging */
            if x_read < 0 && s.log != eOff && s.n_read != 0 && s.n_written != 0 {
                let strerr = s_str_error(sock, error);
                CORE_LOG_X!(Connect_Socket, 109, eLOG_Error, s_id(sock), strerr, " while reading at offset ", s.n_read.to_string());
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
            let mut poll = SSOCK_Poll { sock, event: eIO_Read, revent: eIO_Open };
            let status = s_select(&mut poll, s.r_tv, true);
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
unsafe fn s_read(sock: SOCK, buf: *mut c_void, size: usize, n_read: *mut usize, peek: i32) -> EIO_Status {
    let s = &mut *sock;
    let mut rtv = None;
    let mut status;

    if peek >= 0 {
        *n_read = 0;
        status = s_write_pending(sock, s.r_tv, false);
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
        *n_read = if peek != 0 { buf_peek(s.r_buf, buf, size) } else { buf_read(s.r_buf, buf, size) };
        if *n_read != 0 && (*n_read == size || peek == 0) {
            return eIO_Success;
        }
    } else {
        *n_read = 0;
    }

    status = s.r_status;
    if status == eIO_Closed || s.eof {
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
        let x_buf;
        let mut p_buf: *mut c_char = null_mut();
        let mut x_todo = size.wrapping_sub(*n_read);
        let mut x_read = 0;

        if !buf.is_null() && x_todo >= SOCK_BUF_CHUNK_SIZE {
            x_buf = buf.cast::<c_char>().add(*n_read);
        } else {
            p_buf = libc::malloc(SOCK_BUF_CHUNK_SIZE).cast();
            if p_buf.is_null() {
                status = eIO_Unknown;
                break;
            }
            x_todo = SOCK_BUF_CHUNK_SIZE;
            x_buf = p_buf;
        }
        if let Some(ctx) = &s.sslctx {
            let mut error = 0;
            let sess = ctx.sess;
            let Some(ssl) = ssl() else {
                libc::free(p_buf.cast());
                status = eIO_NotSupported;
                break; /* error */
            };
            status = (ssl.Read)(sess, x_buf.cast(), x_todo, &mut x_read, &mut error);

            if status == eIO_Closed && !(*sock).eof {
                (*sock).r_status = eIO_Closed;
            }
        } else {
            status = s_recv(sock, x_buf.cast(), x_todo, &mut x_read);
        }
        let s = &mut *sock;
        if status != eIO_Success || x_read == 0 {
            libc::free(p_buf.cast());
            if status == eIO_Success {
                status = eIO_Closed; /* EOF */
            }
            break;
        }

        if x_read < x_todo {
            done = true;
        }

        let x_save;
        if peek >= 0 {
            x_todo = size - *n_read;
            if x_todo > x_read {
                x_todo = x_read;
            }
            if !buf.is_null() && !p_buf.is_null() {
                core::ptr::copy_nonoverlapping(x_buf, buf.cast::<c_char>().add(*n_read), x_todo);
            }
            x_save = if peek != 0 { x_read } else { x_read - x_todo };
        } else {
            x_save = x_read;
        }
        if x_save != 0 {
            /* store the newly read/excess data in the internal input buffer */
            if p_buf.is_null() || x_save < SOCK_BUF_CHUNK_SIZE / 2 {
                s.eof = !buf_write(&mut s.r_buf, if peek != 0 { x_buf } else { x_buf.add(x_todo) }.cast(), x_save);
                libc::free(p_buf.cast());
            } else {
                s.eof = !buf_append_ex(
                    &mut s.r_buf,
                    p_buf.cast(),
                    if peek != 0 { SOCK_BUF_CHUNK_SIZE } else { SOCK_BUF_CHUNK_SIZE - x_todo },
                    if peek != 0 { p_buf } else { p_buf.add(x_todo) }.cast(),
                    x_save,
                );
                if s.eof {
                    libc::free(p_buf.cast());
                }
            }
            if s.eof {
                let plural = if x_save == 1 { "" } else { "s" };
                log_errno(sock, 8, eLOG_Critical, errno(), format!("[SOCK::Read]  Cannot save {x_save} byte{plural} of unread data").as_bytes());
                s.r_status = eIO_Closed; /* failure */
                x_read = if peek >= 0 { x_todo } else { 0 };
                status = eIO_Unknown;
            } else if peek >= 0 {
                x_read = x_todo;
            }
        } else {
            libc::free(p_buf.cast());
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
        if !(peek < 0 /* upread */ || (buf.is_null() && *n_read < size)) {
            break;
        }
    }
    if rtv_saved {
        (*sock).r_tv = rtv;
    }

    if *n_read != 0 { eIO_Success } else { status /* non-eIO_Success */ }
}

/// s_Select() with stall protection:  try pull incoming data from sockets.
/// "revent" is always compatible with the requested "event".  That is, it always strips additional events that s_Select() may have set to
/// indicate additional I/O events the socket is ready for.  Return eIO_Timeout if no compatible event was found within the specified
/// timeout. Return eIO_Success if the socket is ready. Return other error code to indicate an error condition.
unsafe fn s_select_stallsafe(poll: &mut SSOCK_Poll, tv: Option<timeval>) -> EIO_Status {
    loop {
        /* until ready, or one full "tv" term expires or error occurs */
        let status = s_select(poll, tv, false);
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
        let sock = poll.sock;
        if poll.event == eIO_Read && poll.revent == eIO_Write {
            /* try to push pending writes */
            s_write_pending(sock, kZero, true);
            if (*sock).r_status == eIO_Closed || (*sock).eof {
                poll.revent = eIO_Read;
                return eIO_Success; /* ready */
            }
            poll.revent = eIO_Open;
        } else if poll.event == eIO_Write && poll.revent == eIO_Read {
            /* try to upread immediately readable sockets */
            let mut dummy = 0;
            s_read(sock, null_mut(), 0, &mut dummy, -1 /* upread */);
            if (*sock).w_status == eIO_Closed {
                poll.revent = eIO_Write;
                return eIO_Success; /* ready */
            }
            poll.revent = eIO_Open;
        }
    }
}

unsafe fn s_wait(sock: SOCK, event: EIO_Event, timeout: *const STimeout) -> EIO_Status {
    let mut poll = SSOCK_Poll { sock, event, revent: eIO_Open };
    let status = s_select_stallsafe(&mut poll, s_to2tv(timeout));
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
unsafe fn s_send(sock: SOCK, data: *const c_void, size: usize, n_written: *mut usize) -> EIO_Status {
    let s = &mut *sock;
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
        let x_written = libc::send(s.sock, data, size, kFlags);
        let error = if x_written < 0 { errno() } else { 0 };

        if x_written >= 0 || matches!(error, libc::EPIPE | libc::ENOTCONN | libc::ETIMEDOUT | libc::ENETRESET | libc::ECONNRESET | libc::ECONNABORTED) {
            /* statistics & logging */
            if x_written <= 0 && s.log != eOff && s.n_read != 0 && s.n_written != 0 {
                let strerr = s_str_error(sock, error);
                CORE_LOG_X!(Connect_Socket, 109, eLOG_Error, s_id(sock), strerr, " while writing at offset ", s.n_written.to_string());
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
            let mut poll = SSOCK_Poll { sock, event: eIO_Write, revent: eIO_Open };
            /* stall protection:  try pulling incoming data from the socket */
            let status = s_select_stallsafe(&mut poll, s.w_tv);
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

unsafe fn s_write_data(sock: SOCK, data: *const c_void, size: usize, n_written: *mut usize) -> EIO_Status {
    *n_written = 0;
    if let Some(ctx) = &(*sock).sslctx {
        let mut error = 0;
        let sess = ctx.sess;
        let Some(ssl) = ssl() else {
            return eIO_NotSupported;
        };
        let status = (ssl.Write)(sess, data, size, n_written, &mut error);

        if status == eIO_Closed {
            (*sock).w_status = eIO_Closed;
        }
        return status;
    }
    s_send(sock, data, size, n_written)
}

struct XWriteBufCtx {
    sock: SOCK,
    status: EIO_Status,
}

unsafe fn x_write_buf(x_ctx: *mut c_void, mut data: *const c_void, mut size: usize) -> usize {
    let ctx = &mut *x_ctx.cast::<XWriteBufCtx>();
    let mut n_written = 0;

    loop {
        let mut x_written = 0;
        ctx.status = s_write_data(ctx.sock, data, size, &mut x_written);
        if ctx.status != eIO_Success {
            break;
        }
        n_written += x_written;
        size -= x_written;
        data = data.cast::<c_char>().add(x_written).cast();
        if size == 0 {
            break;
        }
    }

    n_written
}

unsafe fn s_write_pending(sock: SOCK, tv: Option<timeval>, writeable: bool) -> EIO_Status {
    if (*sock).pending {
        let mut what = "";
        let mut error = 0;
        let status = s_is_connected_(sock, tv, &mut what, &mut error, writeable);
        if status != eIO_Success {
            if status != eIO_Timeout {
                let level = if (*sock).log != eOff { eLOG_Error } else { eLOG_Trace };
                let what = if what.is_empty() { "pending connect()" } else { what };
                log_errno(sock, 12, level, error, &STR!("[SOCK::WritePending]  Failed ", what, ": ", io_status_str(status)));
                (*sock).w_status = status;
            }
            return status;
        }
    }
    let s = &mut *sock;
    if s.w_len == 0 {
        return eIO_Success;
    }
    if s.w_status == eIO_Closed {
        return eIO_Closed;
    }

    let wtv = s.w_tv;
    s.w_tv = tv;

    let mut ctx = XWriteBufCtx { sock, status: eIO_Success };
    let w_len = s.w_len;
    let done = buf_peek_at_cb(s.w_buf, buf_size(s.w_buf) - w_len, Some(x_write_buf), (&raw mut ctx).cast(), w_len);
    let s = &mut *sock;
    s.w_len -= done;

    s.w_tv = wtv;
    ctx.status
}

/// Write to the socket.  Return eIO_Success if some data have been written. Return other (error) code only if nothing at all can be written.
unsafe fn s_write(sock: SOCK, data: *const c_void, size: usize, n_written: *mut usize) -> EIO_Status {
    *n_written = 0;
    if (*sock).w_status == eIO_Closed {
        return eIO_Closed;
    }

    let status = s_write_pending(sock, (*sock).w_tv, false);
    if status != eIO_Success || size == 0 {
        if status == eIO_Timeout || status == eIO_Closed {
            return status;
        }
        return if size != 0 { status } else { eIO_Success };
    }

    s_write_data(sock, data, size, n_written)
}

unsafe fn s_shutdown(sock: SOCK, dir: EIO_Event, tv: Option<timeval>) -> EIO_Status {
    let s = &mut *sock;
    let mut error = 0;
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
            status = s_write_pending(sock, tv, false);
            let s = &mut *sock;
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
                            Connect_Socket, 13, eLOG_Warning, s_id(sock),
                            format!("[SOCK::{func}]  {what} with output ({} byte{plural}) still pending ({})", s.w_len, io_status_str(status))
                        );
                    }
                } else if dir & eIO_ReadWrite == 0 && s.w_len == 0 {
                    status = eIO_Success;
                }
            }
            if dir != eIO_Write && !s.pending && s.sslctx.is_some()
                && let Some(ssl) = ssl()
            {
                let sess = s.sslctx.as_ref().unwrap().sess;
                let (rtv, wtv) = (s.r_tv, s.w_tv);
                s.r_tv = tv;
                s.w_tv = tv;
                status = (ssl.Close)(sess, how, &mut error);
                let s = &mut *sock;
                s.w_tv = wtv;
                s.r_tv = rtv;
            }
            (*sock).w_status = eIO_Closed;
        }

        let s = &mut *sock;
        s.w_len = 0;
        buf_erase(s.w_buf);
        if dir != eIO_Write {
            s.eof = false;
            s.r_status = eIO_Closed;
            if dir & eIO_ReadWrite == 0 {
                return status;
            }
        }
    }

    /* Secure connection can use both READ and WRITE for any I/O */
    let s = &mut *sock;
    if dir != eIO_ReadWrite && s.sslctx.is_some() {
        return status;
    }

    if libc::shutdown(s.sock, how) != 0 {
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
unsafe fn s_close(sock: SOCK, mut abort: i32, mut keep: TSOCK_Keep) -> EIO_Status {
    let s = &mut *sock;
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
            buf_erase(s.r_buf);
            buf_erase(s.w_buf);
            s.w_status = eIO_Closed;
            s.r_status = eIO_Closed;
        } else {
            /* orderly shutdown in both directions */
            status = s_shutdown(sock, eIO_Close, s.c_tv);
        }
    } else if keep & fSOCK_KeepPending == 0 {
        /* flush everything out */
        status = s_shutdown(sock, eIO_Open, s.c_tv);
    } else {
        status = eIO_Success;
    }

    let s = &mut *sock;
    if keep & fSOCK_KeepSession == 0
        && let Some(ctx) = &mut s.sslctx
        && !ctx.sess.is_null()
    {
        if let Some(ssl) = ssl() {
            (ssl.Delete)(ctx.sess);
        }
        ctx.sess = null_mut();
        ctx.sock = null_mut();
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
            if libc::close(s.sock) == 0 {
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
                log_errno(sock, 21, if abort == 1 { eLOG_Warning } else { eLOG_Error }, error, func);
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
unsafe fn s_connect(sock: SOCK, host: *const c_char, port: u16, timeout: *const STimeout) -> EIO_Status {
    let s = &mut *sock;
    let mut error;

    /* initialize internals */
    if s_init_api(s.sslctx.is_some()) != eIO_Success {
        return eIO_NotSupported;
    }

    /* first, set the port to connect to (same port if zero) */
    if port != 0 {
        s.port = port;
    }
    /* get address of the remote host (assume the same host if NULL) */
    if !host.is_null() {
        s.host = s_gethostbyname(host, false, s.log != eOff);
        if s.host == 0 {
            CORE_LOG_X!(Connect_Socket, 22, eLOG_Error, s_id(sock), "[SOCK::Connect]  Failed SOCK_gethostbyname(\"", cs(host), "\")");
            return eIO_Unknown;
        }
    }
    let addr = x_sockaddr_in(s.host, s.port);

    /* create a new socket */
    let fd = libc::socket(libc::AF_INET, libc::SOCK_STREAM, 0);
    if fd == SOCK_INVALID {
        log_errno(sock, 23, eLOG_Error, errno(), b"[SOCK::Connect]  Cannot create socket");
        return eIO_Unknown;
    }
    s.sock = fd;

    /* set non-blocking mode */
    if !s_set_nonblock(fd, true) {
        log_errno(sock, 24, eLOG_Error, errno(), b"[SOCK::Connect]  Cannot set socket to non-blocking mode");
        s_close(sock, -2 /* silent abort */, fSOCK_KeepNone);
        return eIO_Unknown;
    }

    if s.keepalive && !x_setsockopt(fd, libc::SOL_SOCKET, libc::SO_KEEPALIVE, 1 as c_int) {
        log_errno(sock, 151, eLOG_Warning, errno(), b"[SOCK::Connect]  Failed setsockopt(KEEPALIVE)");
    }
    if !x_setsockopt(fd, libc::SOL_SOCKET, libc::SO_OOBINLINE, 1 as c_int) {
        log_errno(sock, 135, eLOG_Warning, errno(), b"[SOCK::Connect]  Failed setsockopt(OOBINLINE)");
    }

    if (!s.crossexec || s.sslctx.is_some()) && !s_set_cloexec(fd, true) {
        log_errno(sock, 129, eLOG_Warning, errno(), b"[SOCK::Connect]  Cannot set socket close-on-exec mode");
    }

    if s.sslctx.is_some() && !x_create_session(sock, 131, "Connect") {
        s_close(sock, -2 /* silent abort */, fSOCK_KeepNone);
        return eIO_NotSupported;
    }

    /* establish connection to the peer */
    let s = &mut *sock;
    s.eof = false;
    s.r_status = eIO_Success;
    s.w_status = eIO_Success;
    s.pending = true;
    s.connected = false;
    let mut n = 0;
    loop {
        /* optionally auto-resume if interrupted */
        if libc::connect(fd, (&raw const addr).cast(), size_of::<libc::sockaddr_in>() as libc::socklen_t) == 0 {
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
            log_errno(sock, 25, if s.log != eOff { eLOG_Error } else { eLOG_Trace }, error, b"[SOCK::Connect]  Failed connect()");
            status = if error == libc::ECONNREFUSED { eIO_Closed } else { eIO_Unknown };
        } else {
            status = eIO_Interrupt;
        }
        s_close(sock, -1 /* internal abort */, fSOCK_KeepNone);
        return status; /* error */
    }

    if error == 0 || timeout.is_null() || (*timeout).sec | (*timeout).usec != 0 {
        let mut what = "";
        let x_tv = s_to2tv(timeout);

        let writeable = error == 0;
        let status = s_is_connected_(sock, x_tv, &mut what, &mut error, writeable);
        if status != eIO_Success {
            let mut reason = io_status_str(status).to_string();
            if status == eIO_Timeout
                && let Some(tv) = x_tv
            {
                reason += &format!("[{}.{:06}]", tv.tv_sec, tv.tv_usec);
            }
            let level = if (*sock).log != eOff { eLOG_Error } else { eLOG_Trace };
            let what = if what.is_empty() { "pending connect()" } else { what };
            log_errno(sock, 26, level, error, &STR!("[SOCK::Connect]  Failed ", what, ": ", reason));
            s_close(sock, -1 /* internal abort */, fSOCK_KeepNone);
            return status;
        }
    }

    /* success: do not change any timeouts */
    (*sock).w_len = buf_size((*sock).w_buf);
    eIO_Success
}

/// Creates the session of a secure socket; the common part of `s_Connect_()` and `s_CreateOnTop()`
unsafe fn x_create_session(sock: SOCK, subcode: i32, func: &str) -> bool {
    let mut error = 0;
    let ctx: *mut SNcbiSSLctx = &mut **(*sock).sslctx.as_mut().unwrap();
    if let Some(ssl) = ssl() {
        (*ctx).sock = sock;
        (*ctx).sess = (ssl.Create)(ctx, &mut error);
    }
    if (*ctx).sess.is_null() {
        let what = if ssl().is_some() { "Failed" } else { "Unable" };
        let host = match &(*ctx).host {
            Some(host) => STR!(" with ", host),
            None => string::new(),
        };
        log_errno(sock, subcode, eLOG_Error, error, &STR!("[SOCK::", func, "]  ", what, " to initialize secure session", host));
        return false;
    }
    true
}

/// The name for the secure session: not an address
unsafe fn x_ssl_host(init: &SSOCK_Init) -> Option<string> {
    init.host.filter(|host| !host.is_empty() && !sock_isip(host.as_ptr())).map(|host| host.to_bytes().to_vec())
}

unsafe fn x_new_sock(x_id: u32, flags: TSOCK_Flags) -> Box<SOCK_struct> {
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
        r_buf: null_mut(),
        w_buf: null_mut(),
        w_len: 0,
        n_read: 0,
        n_written: 0,
    })
}

/// `SOCK_CreateInternal()`: \[CLIENT-side\]  Connect client to another(server-side, listening) socket (socket() + connect() \[+ select()\])
pub unsafe fn sock_create_internal(host: *const c_char, port: u16, timeout: *const STimeout, sock: *mut SOCK, init: &SSOCK_Init, flags: TSOCK_Flags) -> EIO_Status {
    *sock = null_mut();
    if host.is_null() || port == 0 {
        return eIO_InvalidArg;
    }

    /* allocate memory for the internal socket structure(s) */
    let x_sock = Box::into_raw(x_new_sock(x_id_counter() * 1000, flags));
    if flags & fSOCK_Secure != 0 {
        (*x_sock).sslctx = Some(Box::new(SNcbiSSLctx { sess: null_mut(), sock: null_mut(), host: x_ssl_host(init) }));
    }

    /* setup initial data */
    buf_set_chunk_size(&mut (*x_sock).r_buf, SOCK_BUF_CHUNK_SIZE);
    let size = init.data.len();
    if size != 0 && (buf_set_chunk_size(&mut (*x_sock).w_buf, size) < size || !buf_write(&mut (*x_sock).w_buf, init.data.as_ptr().cast(), size)) {
        let plural = if size == 1 { "" } else { "s" };
        log_errno(x_sock, 27, eLOG_Critical, errno(), format!("[SOCK::Create]  Cannot store initial data ({size} byte{plural})").as_bytes());
        sock_close(x_sock);
        return eIO_Unknown;
    }

    /* connect */
    let status = s_connect(x_sock, host, port, timeout);
    if status != eIO_Success {
        sock_close(x_sock);
    } else {
        *sock = x_sock;
    }
    status
}

/// `SOCK_CreateOnTopInternal()` with a SOCK handle: create a socket on top of another one, which gets emptied
pub unsafe fn sock_create_on_top_internal(x_orig: SOCK, sock: *mut SOCK, init: &SSOCK_Init, flags: TSOCK_Flags) -> EIO_Status {
    let x_id = x_id_counter() * 1000;
    *sock = null_mut();
    let orig = &mut *x_orig;

    let mut keep = fSOCK_KeepEvent;
    let mut keep_ctx = false;
    let fd = orig.sock;
    let mut oldfd = SOCK_INVALID;
    if fd == SOCK_INVALID {
        return eIO_Closed;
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
    s_close(x_orig, 0, keep);
    let orig = &mut *x_orig;
    if oldfd != SOCK_INVALID {
        orig.keep = false;
    }

    let errout = |status: EIO_Status| {
        if oldfd != SOCK_INVALID {
            (*x_orig).sock = oldfd;
            s_close(x_orig, 2 /* re-close */, fSOCK_KeepNone);
        }
        status
    };

    /* initialize internals */
    if s_init_api(flags & fSOCK_Secure != 0) != eIO_Success {
        return errout(eIO_NotSupported);
    }

    /* setup initial data */
    let mut w_buf: BUF = null_mut();
    let size = init.data.len();
    if size != 0 && (buf_set_chunk_size(&mut w_buf, size) < size || !buf_write(&mut w_buf, init.data.as_ptr().cast(), size)) {
        let plural = if size == 1 { "" } else { "s" };
        CORE_LOG_X!(
            Connect_Socket, 49, eLOG_Critical,
            format!("SOCK#{x_id}[{fd}]: [SOCK::CreateOnTop]  Cannot store initial data ({size} byte{plural})")
        );
        buf_destroy(w_buf);
        return errout(eIO_Unknown);
    }

    /* create and fill in a socket handle */
    let x_sock = Box::into_raw(x_new_sock(x_id, flags));
    let s = &mut *x_sock;
    s.sock = fd;
    s.host = orig.host;
    s.port = orig.port;
    s.myport = myport;
    s.pending = true; /* have to check at the nearest I/O */
    s.connected = orig.connected;
    /* all timeouts are infinite */
    s.w_buf = w_buf;
    if flags & fSOCK_Secure != 0 {
        let mut had_session = false;
        if keep_ctx {
            let mut ctx = orig.sslctx.take().unwrap();
            orig.sslctx = Some(Box::new(SNcbiSSLctx { sess: null_mut(), sock: null_mut(), host: ctx.host.clone() }));
            if ctx.sess.is_null() {
                ctx.host = x_ssl_host(init);
            } else {
                had_session = true;
            }
            ctx.sock = x_sock;
            s.sslctx = Some(ctx);
        } else {
            s.sslctx = Some(Box::new(SNcbiSSLctx { sess: null_mut(), sock: x_sock, host: x_ssl_host(init) }));
        }
        if !had_session {
            if !x_create_session(x_sock, 132, "CreateOnTop") {
                (*x_sock).sock = SOCK_INVALID;
                sock_close(x_sock);
                if oldfd != SOCK_INVALID {
                    /* SOCK_ABORT(oldfd) */
                    libc::close(oldfd);
                }
                return eIO_NotSupported;
            }
        } else {
            (*x_sock).pending = orig.pending;
        }
    }

    let s = &mut *x_sock;
    let w_len = buf_size(orig.w_buf) - orig.w_len;
    s.r_buf = orig.r_buf;
    orig.r_buf = null_mut();
    s.w_buf = orig.w_buf;
    orig.w_buf = null_mut();
    orig.w_len = 0;
    buf_read(s.w_buf, null_mut(), w_len);
    if !s.w_buf.is_null() {
        buf_splice(&mut s.w_buf, w_buf);
        buf_destroy(w_buf);
    } else {
        s.w_buf = w_buf;
    }
    s.w_len = buf_size(s.w_buf);

    let cloexec = !s.crossexec || s.sslctx.is_some();
    if (!orig.crossexec || orig.sslctx.is_some()) != cloexec && !s_set_cloexec(fd, cloexec) {
        log_errno(x_sock, 124, eLOG_Warning, errno(), b"[SOCK::CreateOnTop]  Cannot modify socket close-on-exec mode");
    }

    /* success */
    *sock = x_sock;
    eIO_Success
}

/// Shutdown the connection in only one or both directions
pub unsafe fn sock_shutdown(sock: SOCK, dir: EIO_Event) -> EIO_Status {
    if (*sock).sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 54, eLOG_Error, s_id(sock), "[SOCK::Shutdown]  Invalid socket");
        return eIO_Closed;
    }
    if dir == 0 || dir | eIO_ReadWrite != eIO_ReadWrite {
        CORE_LOG_X!(Connect_Socket, 15, eLOG_Error, s_id(sock), "[SOCK::Shutdown]  Invalid direction #", dir.to_string());
        return eIO_InvalidArg;
    }
    s_shutdown(sock, dir, (*sock).c_tv)
}

/// Destroy the SOCK handle, closing the socket: `SOCK_Close()`, aka `SOCK_Destroy()`
pub unsafe fn sock_close(sock: SOCK) -> EIO_Status {
    sock_close_ex(sock, true)
}

/// Close the SOCK handle, and destroy all relevant internal data if "destroy" is true
pub unsafe fn sock_close_ex(sock: SOCK, destroy: bool) -> EIO_Status {
    if sock.is_null() {
        return eIO_InvalidArg;
    }
    let status = if (*sock).sock == SOCK_INVALID { eIO_Closed } else { s_close(sock, 0, fSOCK_KeepNone) };
    /* likely NOOP */
    buf_erase((*sock).r_buf);
    buf_erase((*sock).w_buf);
    if destroy {
        buf_destroy((*sock).r_buf);
        buf_destroy((*sock).w_buf);
        drop(Box::from_raw(sock));
    }
    status
}

/// Block on the socket until either read/write (dep. on "event") is available or timeout expires (if "timeout" is NULL then assume it
/// infinite).
pub unsafe fn sock_wait(sock: SOCK, mut event: EIO_Event, timeout: *const STimeout) -> EIO_Status {
    if timeout == kDefaultTimeout {
        return eIO_InvalidArg;
    }
    let s = &mut *sock;
    if s.sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 56, eLOG_Error, s_id(sock), "[SOCK::Wait]  Invalid socket");
        return eIO_Unknown;
    }

    /* check against already shutdown socket there */
    match event {
        eIO_Open => {
            if !s.connected || s.pending {
                let mut what = "";
                let mut unused = 0;
                return s_is_connected_(sock, s_to2tv(timeout), &mut what, &mut unused, false);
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
            if buf_size(s.r_buf) != 0 {
                return eIO_Success;
            }
            if s.r_status == eIO_Closed {
                let how = if s.eof { "closed" } else { "shut down" };
                CORE_LOG_X!(Connect_Socket, 57, eLOG_Warning, s_id(sock), "[SOCK::Wait(R)]  Socket already ", how);
                return eIO_Closed;
            }
            if s.eof {
                return eIO_Closed;
            }
        }
        eIO_Write => {
            if s.w_status == eIO_Closed {
                CORE_LOG_X!(Connect_Socket, 58, eLOG_Warning, s_id(sock), "[SOCK::Wait(W)]  Socket already shut down");
                return eIO_Closed;
            }
        }
        eIO_ReadWrite => {
            if buf_size(s.r_buf) != 0 {
                return eIO_Success;
            }
            if (s.r_status == eIO_Closed || s.eof) && s.w_status == eIO_Closed {
                if s.r_status == eIO_Closed {
                    CORE_LOG_X!(Connect_Socket, 59, eLOG_Warning, s_id(sock), "[SOCK::Wait(RW)]  Socket already shut down");
                }
                return eIO_Closed;
            }
            if s.r_status == eIO_Closed || s.eof {
                if s.r_status == eIO_Closed {
                    let how = if s.eof { "closed" } else { "shut down for reading" };
                    CORE_LOG_X!(Connect_Socket, 60, eLOG_Warning, s_id(sock), "[SOCK::Wait(RW)]  Socket already ", how);
                }
                event = eIO_Write;
            } else if s.w_status == eIO_Closed {
                CORE_LOG_X!(Connect_Socket, 61, eLOG_Warning, s_id(sock), "[SOCK::Wait(RW)]  Socket already shut down for writing");
                event = eIO_Read;
            }
        }
        _ => {
            CORE_LOG_X!(Connect_Socket, 62, eLOG_Error, s_id(sock), "[SOCK::Wait]  Invalid event #", event.to_string());
            return eIO_InvalidArg;
        }
    }

    s_wait(sock, event, timeout)
}

/// Specify timeout for the socket I/O.
pub unsafe fn sock_set_timeout(sock: SOCK, event: EIO_Event, timeout: *const STimeout) -> EIO_Status {
    if timeout == kDefaultTimeout {
        return eIO_InvalidArg;
    }
    let tv = s_to2tv(timeout);
    match event {
        eIO_Read => (*sock).r_tv = tv,
        eIO_Write => (*sock).w_tv = tv,
        eIO_ReadWrite => {
            (*sock).r_tv = tv;
            (*sock).w_tv = tv;
        }
        eIO_Close => (*sock).c_tv = tv,
        _ => {
            CORE_LOG_X!(Connect_Socket, 63, eLOG_Error, s_id(sock), "[SOCK::SetTimeout]  Invalid event #", event.to_string());
            return eIO_InvalidArg;
        }
    }
    eIO_Success
}

/// Get the timeout for reading; None is infinite
pub unsafe fn sock_get_read_timeout(sock: SOCK) -> Option<STimeout> {
    (*sock).r_tv.map(|tv| STimeout { sec: tv.tv_sec as u32, usec: tv.tv_usec as u32 })
}

/// Read/peek up to "size" bytes from the socket
pub unsafe fn sock_read(sock: SOCK, buf: *mut c_void, mut size: usize, n_read: *mut usize, how: EIO_ReadMethod) -> EIO_Status {
    let mut status;
    let mut x_read = 0;

    if (*sock).sock != SOCK_INVALID {
        match how {
            eIO_ReadPeek => status = s_read(sock, buf, size, &mut x_read, 1),
            eIO_ReadPlain => status = s_read(sock, buf, size, &mut x_read, 0),
            eIO_ReadPersist => {
                let mut x_buf = buf.cast::<c_char>();
                loop {
                    let mut xx_read = 0;
                    status = s_read(sock, x_buf.cast(), size, &mut xx_read, 0);
                    x_read += xx_read;
                    if !x_buf.is_null() {
                        x_buf = x_buf.add(xx_read);
                    }
                    size -= xx_read;
                    if !(size != 0 && status == eIO_Success) {
                        break;
                    }
                }
            }
            _ => {
                CORE_LOG_X!(Connect_Socket, 65, eLOG_Error, s_id(sock), "[SOCK::Read]  Unsupported read method #", how.to_string());
                status = eIO_NotSupported;
            }
        }
    } else {
        CORE_LOG_X!(Connect_Socket, 66, eLOG_Error, s_id(sock), "[SOCK::Read]  Invalid socket");
        status = eIO_Unknown;
    }

    if !n_read.is_null() {
        *n_read = x_read;
    }
    status
}

/// Push the specified data back to the socket input queue (in the socket's internal read buffer).
pub unsafe fn sock_pushback(sock: SOCK, data: *const c_void, size: usize) -> EIO_Status {
    if size != 0 && data.is_null() {
        return eIO_InvalidArg;
    }
    if (*sock).sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 67, eLOG_Error, s_id(sock), "[SOCK::Pushback]  Invalid socket");
        return eIO_Closed;
    }
    if buf_pushback(&mut (*sock).r_buf, data, size) { eIO_Success } else { eIO_Unknown }
}

/// Return low-level socket I/O status of *last* socket operation.
pub unsafe fn sock_status(sock: SOCK, direction: EIO_Event) -> EIO_Status {
    if !sock.is_null() && matches!(direction, eIO_Open | eIO_Read | eIO_Write) {
        let s = &*sock;
        if s.sock == SOCK_INVALID {
            return if direction != eIO_Open { eIO_Unknown } else { eIO_Closed };
        }
        if !s.connected || s.pending {
            return eIO_Timeout;
        }
        if direction == eIO_Read {
            if !s.eof {
                return s.r_status;
            }
            return if s.r_status == eIO_Closed { eIO_Unknown } else { eIO_Closed };
        }
        if direction == eIO_Write {
            return s.w_status;
        }
        return eIO_Success;
    }
    eIO_InvalidArg
}

/// Write "size" bytes of "data" to the socket.
pub unsafe fn sock_write(sock: SOCK, data: *const c_void, mut size: usize, n_written: *mut usize, how: EIO_WriteMethod) -> EIO_Status {
    let mut status;
    let mut x_written = 0;

    if size != 0 && data.is_null() {
        if !n_written.is_null() {
            *n_written = 0;
        }
        return eIO_InvalidArg;
    }
    if (*sock).sock != SOCK_INVALID {
        match how {
            eIO_WritePlain => status = s_write(sock, data, size, &mut x_written),
            eIO_WritePersist => {
                let mut x_data = data.cast::<c_char>();
                loop {
                    let mut xx_written = 0;
                    status = s_write(sock, x_data.cast(), size, &mut xx_written);
                    x_written += xx_written;
                    x_data = x_data.add(xx_written);
                    size -= xx_written;
                    if !(size != 0 && status == eIO_Success) {
                        break;
                    }
                }
            }
            _ => {
                CORE_LOG_X!(Connect_Socket, 69, eLOG_Error, s_id(sock), "[SOCK::Write]  Unsupported write method #", how.to_string());
                status = eIO_NotSupported;
            }
        }
    } else {
        CORE_LOG_X!(Connect_Socket, 70, eLOG_Error, s_id(sock), "[SOCK::Write]  Invalid socket");
        status = eIO_Closed;
    }

    if !n_written.is_null() {
        *n_written = x_written;
    }
    status
}

/// If there is outstanding connection or output data pending, cancel it.
pub unsafe fn sock_abort(sock: SOCK) -> EIO_Status {
    if (*sock).sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 71, eLOG_Warning, s_id(sock), "[SOCK::Abort]  Invalid socket");
        return eIO_Closed;
    }
    s_close(sock, 1 /* abort */, fSOCK_KeepNone)
}

/// By default, TCP/IP stack is allowed to delay the sending of incomplete packets; "on_off" disables (or enables) that.
pub unsafe fn sock_disable_os_send_delay(sock: SOCK, on_off: bool) {
    if (*sock).sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 156, eLOG_Warning, s_id(sock), "[SOCK::DisableOSSendDelay]  Invalid socket");
        return;
    }
    if !x_setsockopt((*sock).sock, libc::IPPROTO_TCP, libc::TCP_NODELAY, on_off as c_int) {
        let what: &[u8] = if on_off { b"[SOCK::DisableOSSendDelay]  Failed setsockopt(TCP_NODELAY)" } else { b"[SOCK::DisableOSSendDelay]  Failed setsockopt(!TCP_NODELAY)" };
        log_errno(sock, 75, eLOG_Warning, errno(), what);
    }
}

/// Hold off incomplete packets while "on_off" is set
pub unsafe fn sock_set_cork(sock: SOCK, on_off: bool) {
    if (*sock).sock == SOCK_INVALID {
        CORE_LOG_X!(Connect_Socket, 158, eLOG_Warning, s_id(sock), "[SOCK::SetCork]  Invalid socket");
        return;
    }
    #[cfg(target_os = "linux")]
    const TCP_CORK: c_int = libc::TCP_CORK;
    #[cfg(not(target_os = "linux"))]
    const TCP_CORK: c_int = libc::TCP_NOPUSH; /* BSDism */
    if !x_setsockopt((*sock).sock, libc::IPPROTO_TCP, TCP_CORK, on_off as c_int) {
        let what: &[u8] = if on_off { b"[SOCK::SetCork]  Failed setsockopt(TCP_CORK)" } else { b"[SOCK::SetCork]  Failed setsockopt(!TCP_CORK)" };
        log_errno(sock, 160, eLOG_Warning, errno(), what);
    }
    /* try to avoid 5 second delay on BSD systems (incl. Darwin) */
    #[cfg(not(target_os = "linux"))]
    if !on_off {
        libc::send((*sock).sock, b"".as_ptr().cast(), 0, 0);
    }
}

/// Address of the peer of the connection, and its port (host byte order)
pub unsafe fn sock_get_peer_address(sock: SOCK) -> (u32, u16) {
    if (*sock).sock != SOCK_INVALID { ((*sock).host, (*sock).port) } else { (0, 0) }
}

/// Return true iff the socket is secure
pub unsafe fn sock_is_secure(sock: SOCK) -> bool {
    !sock.is_null() && (*sock).sslctx.is_some()
}

/******************************************************************************
 *  GENERIC UTILITIES
 */

/// Convert IPv4 address to the dotted notation. Return 0 on success, -1 if the buffer is too small.
pub unsafe fn sock_ntoa(host: u32, buf: *mut c_char, bufsize: usize) -> i32 {
    if !buf.is_null() && bufsize != 0 {
        let b = host.to_ne_bytes();
        let x_buf = format!("{}.{}.{}.{}", b[0], b[1], b[2], b[3]);
        if x_buf.len() < bufsize {
            core::ptr::copy_nonoverlapping(x_buf.as_ptr(), buf.cast(), x_buf.len());
            *buf.add(x_buf.len()) = 0;
            return 0; /* success */
        }
        *buf = 0;
    }
    -1 /* failed */
}

/// Check whether the given string represents a valid (or partial) IPv4 address
pub unsafe fn sock_isip_ex(mut str: *const c_char, fullquad: bool) -> bool {
    let mut val;

    if str.is_null() || *str == 0 {
        return false;
    }

    let mut dots = 0;
    loop {
        let mut e: *mut c_char = null_mut();
        if !isdigit(*str) {
            return false;
        }
        *libc_errno() = 0;
        val = libc::strtoul(str, &mut e, 0);
        if errno() != 0 || str == e {
            return false;
        }
        str = e;
        if *str as u8 != b'.' {
            break;
        }
        dots += 1;
        if dots > 3 {
            return false;
        }
        if val > 255 {
            return false;
        }
        str = str.add(1);
    }

    *str == 0 && (!fullquad || dots == 3) && val <= (0xFFFFFFFF >> (dots << 3))
}

pub unsafe fn sock_isip(str: *const c_char) -> bool {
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

/// Return zero on success, non-zero on error. BSD-like except for the name of a host that is too long.
pub unsafe fn sock_gethostname(buf: *mut c_char, bufsize: usize) -> i32 {
    s_init();
    s_gethostname(buf, bufsize)
}

/// Return INET host address (in network byte order) of the specified host (or local host, if hostname is passed as NULL); 0 on error
pub unsafe fn sock_gethostbyname(hostname: *const c_char) -> u32 {
    s_init();
    s_gethostbyname(hostname, false, false)
}

/// Take INET host address (in network byte order) and fill out the the provided buffer with the name, which the address corresponds to.
/// Return NULL on error.
pub unsafe fn sock_gethostbyaddr(host: u32, buf: *mut c_char, bufsize: usize) -> *const c_char {
    s_init();
    s_gethostbyaddr(host, buf, bufsize)
}

/// Get loopback address, in network byte order
pub fn sock_get_loopback_address() -> u32 {
    0x7F000001u32.to_be()
}

/// Get (and cache for faster follow-up retrievals) the address of local host
pub unsafe fn sock_get_local_host_address(reget: ESwitch) -> u32 {
    s_init();
    s_getlocalhostaddress(reget)
}

/// Read (skipping leading blanks) "\[host\]\[:port\]" from a string stopping at EOL or a blank character.
///
/// On success, return the advanced pointer past the host:port string. If "flag", an unknown host is not an error, but gets the address -1.
pub unsafe fn sock_string_to_host_port_ex(str: *const c_char, host: *mut u32, port: *mut u16, flag: bool) -> *const c_char {
    let p;
    let n;

    if !host.is_null() {
        *host = 0;
    }
    if !port.is_null() {
        *port = 0;
    }
    if *str == 0 {
        return null();
    }

    /* initialize internals */
    s_init();

    let mut s = str;
    while *s != 0 && !isspace(*s) && *s as u8 != b':' {
        s = s.add(1);
    }
    let len = s.offset_from(str) as usize;
    if len > CONN_HOST_LEN {
        return null();
    }
    if *s as u8 == b':' {
        let mut e: *mut c_char = null_mut();
        if isspace(*s.add(1)) {
            return str;
        }
        *libc_errno() = 0;
        s = s.add(1);
        let i: c_long = libc::strtol(s, &mut e, 10);
        if errno() != 0 || s == e || i != (i & 0xFFFF) || (*e != 0 && !isspace(*e)) {
            return str;
        }
        p = i as u16;
        n = e.cast_const().offset_from(s) as usize;
    } else {
        p = 0;
        n = 0;
    }
    if len != 0 {
        let x_buf = CString::from_vec_unchecked(core::slice::from_raw_parts(str.cast::<u8>(), len).to_vec());
        let mut h = inet_addr(x_buf.as_ptr());
        if h == u32::MAX {
            h = s_gethostbyname(x_buf.as_ptr(), true /* not-IP */, false);
            if h == 0 {
                if !flag {
                    return str;
                }
                h = u32::MAX;
            }
        }
        if !host.is_null() {
            *host = h;
        }
    }
    if !port.is_null() && p != 0 {
        *port = p;
    }
    s.add(n)
}

pub unsafe fn sock_string_to_host_port(str: *const c_char, host: *mut u32, port: *mut u16) -> *const c_char {
    sock_string_to_host_port_ex(str, host, port, false)
}

/// Print numeric string "\[host\]\[:port\]". Return the number of characters printed; 0 on error.
pub unsafe fn sock_host_port_to_string(host: u32, port: u16, buf: *mut c_char, size: usize) -> usize {
    if buf.is_null() || size == 0 {
        return 0;
    }
    let mut x_buf = String::new();
    if host != 0 {
        let b = host.to_ne_bytes();
        x_buf = format!("{}.{}.{}.{}", b[0], b[1], b[2], b[3]);
    }
    if port != 0 || host == 0 {
        x_buf += &format!(":{port}");
    }
    let x_len = x_buf.len();
    if x_len >= size {
        *buf = 0;
        return 0;
    }
    core::ptr::copy_nonoverlapping(x_buf.as_ptr(), buf.cast(), x_len);
    *buf.add(x_len) = 0;
    x_len
}
