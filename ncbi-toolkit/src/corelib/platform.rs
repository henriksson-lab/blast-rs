//! What the standard library doesn't have and the operating systems do differently. Not in the original, which has it in many places.
use std::fs::Metadata;
use std::path::Path;

/// `struct tm` of a local time, without the day of the week
pub struct SLocalTime {
    pub year: u32,
    /// 1 to 12
    pub month: u8,
    pub day: u8,
    pub hour: u8,
    pub min: u8,
    pub sec: u8,
}

#[cfg(unix)]
mod os {
    use super::*;
    use std::os::unix::fs::{MetadataExt, OpenOptionsExt, PermissionsExt};

    pub fn local_time() -> SLocalTime {
        // Safety: both get valid pointers
        let t = unsafe {
            let timer = libc::time(std::ptr::null_mut());
            let mut t: libc::tm = std::mem::zeroed();
            libc::localtime_r(&timer, &mut t);
            t
        };
        SLocalTime { year: t.tm_year as u32 + 1900, month: t.tm_mon as u8 + 1, day: t.tm_mday as u8, hour: t.tm_hour as u8, min: t.tm_min as u8, sec: t.tm_sec as u8 }
    }

    /// `uname()`; `None` if it fails
    pub fn host_name() -> Option<Vec<u8>> {
        // Safety: the structure has zeros, and then texts that end with one
        unsafe {
            let mut buf: libc::utsname = std::mem::zeroed();
            (libc::uname(&mut buf) >= 0).then(|| std::ffi::CStr::from_ptr(buf.nodename.as_ptr()).to_bytes().to_vec())
        }
    }

    /// 0 if not known
    pub fn total_physical_memory() -> u64 {
        // Safety: takes numbers
        let (pages, size) = unsafe { (libc::sysconf(libc::_SC_PHYS_PAGES), libc::sysconf(libc::_SC_PAGESIZE)) };
        if pages <= 0 || size <= 0 { 0 } else { pages as u64 * size as u64 }
    }

    /// Ends the process as an access to memory it doesn't have would
    pub fn raise_segv() {
        // Rust's handler would only return.
        // Safety: these take numbers
        unsafe {
            libc::signal(libc::SIGSEGV, libc::SIG_DFL);
            libc::raise(libc::SIGSEGV);
        }
    }

    /// Whether a directory or file can be written to, without trying to
    pub fn check_write_access(path: &Path) -> bool {
        let Ok(path) = std::ffi::CString::new(path.as_os_str().as_encoded_bytes()) else { return false };
        // Safety: the path ends with a zero
        unsafe { libc::access(path.as_ptr(), libc::F_OK | libc::W_OK) == 0 }
    }

    /// Device and number
    pub type TFileId = (u64, u64);

    /// What tells two files apart
    pub fn file_id(_path: &Path, m: &Metadata) -> Option<TFileId> {
        Some((m.dev(), m.ino()))
    }

    /// A new file that only the user can read
    pub fn private_file(options: &mut std::fs::OpenOptions) -> &mut std::fs::OpenOptions {
        options.mode(0o600)
    }

    /// A new file with the permissions of another, but not its special bits
    pub fn like_file<'a>(options: &'a mut std::fs::OpenOptions, m: &Metadata) -> &'a mut std::fs::OpenOptions {
        options.mode(m.mode() & 0o777)
    }

    /// Give a directory the permissions 755
    pub fn set_default_dir_mode(path: &Path) -> std::io::Result<()> {
        std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o755))
    }

    /// Gives a file the owner and permissions of another
    pub fn copy_owner_and_permissions(st: &Metadata, to: &Path, owner: bool, permissions: bool) -> bool {
        const EPERM: i32 = 1;
        let mut mode = st.mode();
        // Changing the ownership will probably fail, unless we're root. The setuid/gid bits can be cleared by OS. If chown()
        // fails, strip the setuid/gid bits.
        if owner && let Err(e) = std::os::unix::fs::chown(to, Some(st.uid()), Some(st.gid())) {
            if e.raw_os_error() != Some(EPERM) {
                return false;
            }
            mode &= !0o6000;
        }
        !permissions || std::fs::set_permissions(to, std::fs::Permissions::from_mode(mode & 0o7777)).is_ok()
    }
}

/// What `connect/ncbi_socket.rs` needs besides the crate `socket2`. Addresses are in the order of the network.
#[cfg(unix)]
pub mod net {
    use socket2::Socket;
    use std::ffi::{CStr, CString};
    use std::io::{Error, Result};
    use std::os::fd::{AsRawFd, IntoRawFd};
    use std::ptr::{null, null_mut};

    pub use libc::{EAGAIN, EALREADY, ECONNABORTED, ECONNREFUSED, ECONNRESET, EINPROGRESS, EINTR, ENETRESET, ENOTCONN, EPIPE, ETIMEDOUT, EWOULDBLOCK};
    pub const SEND_FLAGS: i32 = if cfg!(target_os = "linux") { 0x4000 /* MSG_NOSIGNAL */ } else { 0 };

    pub const POLL_READ: i16 = libc::POLLIN | libc::POLLRDNORM | libc::POLLRDBAND | libc::POLLPRI;
    pub const POLL_WRITE: i16 = libc::POLLOUT | libc::POLLWRNORM | libc::POLLWRBAND;
    const _POLL_READY: i16 = libc::POLLERR | libc::POLLHUP;
    pub const POLL_READ_READY: i16 = _POLL_READY | POLL_READ;
    pub const POLL_WRITE_READY: i16 = _POLL_READY | POLL_WRITE;
    pub const POLL_ERROR: i16 = libc::POLLNVAL;

    /// The events of a socket, 0 if there are none before the time is over. `wait` is in milliseconds, -1 for ever.
    pub fn poll(sock: &Socket, events: i16, wait: i32) -> Result<i16> {
        let mut x_poll = libc::pollfd { fd: sock.as_raw_fd(), events, revents: 0 };
        // Safety: there is one structure, or none is used
        if unsafe { libc::poll(&mut x_poll, (events != 0) as _, wait) } < 0 { Err(Error::last_os_error()) } else { Ok(x_poll.revents) }
    }

    /// For messages
    pub fn number(sock: &Socket) -> i32 {
        sock.as_raw_fd()
    }

    pub fn close(sock: Socket) -> Result<()> {
        // Safety: nothing else has the descriptor
        if unsafe { libc::close(sock.into_raw_fd()) } == 0 { Ok(()) } else { Err(Error::last_os_error()) }
    }

    pub fn set_cloexec(sock: &Socket, cloexec: bool) -> Result<()> {
        sock.set_cloexec(cloexec)
    }

    /// No time in the state FIN_WAIT2; only on Linux
    pub fn set_no_linger2(_sock: &Socket) {
        #[cfg(target_os = "linux")]
        // Safety: the size is that of the value, which is only read
        unsafe {
            let value: i32 = -1;
            libc::setsockopt(_sock.as_raw_fd(), libc::IPPROTO_TCP, libc::TCP_LINGER2, (&raw const value).cast(), size_of::<i32>() as libc::socklen_t);
        }
    }

    /// Writing to a closed connection is an error and not the end of the program
    pub fn ignore_sigpipe() {
        // Safety: all pointers are to variables here
        unsafe {
            let mut sa: libc::sigaction = std::mem::zeroed();
            if libc::sigaction(libc::SIGPIPE, null(), &mut sa) != 0 || sa.sa_sigaction == libc::SIG_DFL {
                sa = std::mem::zeroed();
                sa.sa_sigaction = libc::SIG_IGN;
                libc::sigaction(libc::SIGPIPE, &sa, null_mut());
            }
        }
    }

    const EAI_BASE: i32 = 100000;

    /// The text of an error of `getaddrinfo()`
    pub fn eai_text(error: i32) -> Option<&'static str> {
        Some(match error - EAI_BASE {
            libc::EAI_AGAIN => "Temporary failure in name resolution",
            libc::EAI_BADFLAGS => "Invalid value for lookup flags",
            libc::EAI_FAIL => "Non-recoverable failure in name resolution",
            libc::EAI_FAMILY => "Address family not supported",
            libc::EAI_MEMORY => "Memory allocation failure",
            libc::EAI_NONAME => "Host and/or service name unknown",
            libc::EAI_OVERFLOW => "Argument buffer overflow",
            libc::EAI_SERVICE => "Service name not supported for socket type",
            libc::EAI_SOCKTYPE => "Socket type not supported",
            _ => return None,
        })
    }

    /// The IPv4 addresses of a host, or the error. (`std::net::ToSocketAddrs` doesn't tell which error it was.)
    pub fn getaddrinfo(hostname: &[u8]) -> std::result::Result<Vec<u32>, i32> {
        let hostname = CString::new(hostname).unwrap_or_default();
        let mut addrs = Vec::new();
        // Safety: zeroes are valid for the structure; all pointers are to variables here, and the list is valid until it is freed
        unsafe {
            let mut hints: libc::addrinfo = std::mem::zeroed();
            let mut out: *mut libc::addrinfo = null_mut();
            hints.ai_family = libc::AF_INET; /* currently, we only handle IPv4 */
            let error = match libc::getaddrinfo(hostname.as_ptr(), null(), &hints, &mut out) {
                0 => libc::EFAULT,
                libc::EAI_SYSTEM => Error::last_os_error().raw_os_error().unwrap_or(0),
                error => error + EAI_BASE,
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

    /// The name of a host, if it has one of less than `size` bytes
    pub fn getnameinfo(host: u32, size: usize) -> Option<Vec<u8>> {
        let sin = socket2::SockAddr::from(std::net::SocketAddrV4::new(host.to_ne_bytes().into(), 0));
        let mut buf = vec![0u8; size];
        // Safety: the sizes are those of the variables
        let error = unsafe { libc::getnameinfo(sin.as_ptr().cast(), sin.len() as _, buf.as_mut_ptr().cast(), buf.len() as _, null_mut(), 0, 0) };
        if error != 0 { None } else { CStr::from_bytes_until_nul(&buf).ok().map(|name| name.to_bytes().to_vec()) }
    }
}

#[cfg(windows)]
mod os {
    use super::*;

    #[repr(C)]
    #[derive(Default)]
    struct SYSTEMTIME {
        wYear: u16,
        wMonth: u16,
        wDayOfWeek: u16,
        wDay: u16,
        wHour: u16,
        wMinute: u16,
        wSecond: u16,
        wMilliseconds: u16,
    }
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GetLocalTime(time: *mut SYSTEMTIME);
        fn GetPhysicallyInstalledSystemMemory(kilobytes: *mut u64) -> i32;
    }

    pub fn local_time() -> SLocalTime {
        let mut t = SYSTEMTIME::default();
        // Safety: it fills in the structure
        unsafe { GetLocalTime(&mut t) };
        SLocalTime { year: t.wYear as u32, month: t.wMonth as u8, day: t.wDay as u8, hour: t.wHour as u8, min: t.wMinute as u8, sec: t.wSecond as u8 }
    }

    /// `None` if not known
    pub fn host_name() -> Option<Vec<u8>> {
        std::env::var_os("COMPUTERNAME").map(|name| name.to_string_lossy().into_owned().into_bytes())
    }

    /// 0 if not known
    pub fn total_physical_memory() -> u64 {
        let mut kilobytes = 0;
        // Safety: it fills in the number
        if unsafe { GetPhysicallyInstalledSystemMemory(&mut kilobytes) } == 0 { 0 } else { kilobytes * 1024 }
    }

    /// Ends the process as an access to memory it doesn't have would
    pub fn raise_segv() {
        const STATUS_ACCESS_VIOLATION: u32 = 0xC0000005;
        std::process::exit(STATUS_ACCESS_VIOLATION as i32)
    }

    /// Whether a directory or file can be written to, as far as its attributes tell
    pub fn check_write_access(path: &Path) -> bool {
        std::fs::metadata(path).is_ok_and(|m| m.is_dir() || !m.permissions().readonly())
    }

    /// The whole path
    pub type TFileId = std::path::PathBuf;

    /// What tells two files apart
    pub fn file_id(path: &Path, _m: &Metadata) -> Option<TFileId> {
        std::fs::canonicalize(path).ok()
    }

    /// A new file, with what the directory allows
    pub fn private_file(options: &mut std::fs::OpenOptions) -> &mut std::fs::OpenOptions {
        options
    }

    pub fn like_file<'a>(options: &'a mut std::fs::OpenOptions, _m: &Metadata) -> &'a mut std::fs::OpenOptions {
        options
    }

    pub fn set_default_dir_mode(_path: &Path) -> std::io::Result<()> {
        Ok(())
    }

    /// Gives a file the permissions of another
    pub fn copy_owner_and_permissions(st: &Metadata, to: &Path, _owner: bool, permissions: bool) -> bool {
        !permissions || std::fs::set_permissions(to, st.permissions()).is_ok()
    }
}

/// What `connect/ncbi_socket.rs` needs besides the crate `socket2`. Addresses are in the order of the network.
#[cfg(windows)]
pub mod net {
    use socket2::Socket;
    use std::io::{Error, Result};
    use std::os::windows::io::AsRawSocket;

    pub const EINTR: i32 = 10004;
    pub const EWOULDBLOCK: i32 = 10035;
    /// The same as `EWOULDBLOCK` in the original too
    pub const EAGAIN: i32 = -10035;
    pub const EINPROGRESS: i32 = 10036;
    pub const EALREADY: i32 = 10037;
    pub const ENETRESET: i32 = 10052;
    pub const ECONNABORTED: i32 = 10053;
    pub const ECONNRESET: i32 = 10054;
    pub const ENOTCONN: i32 = 10057;
    /// `WSAESHUTDOWN`
    pub const EPIPE: i32 = 10058;
    pub const ETIMEDOUT: i32 = 10060;
    pub const ECONNREFUSED: i32 = 10061;
    pub const SEND_FLAGS: i32 = 0;

    /// `POLLRDNORM | POLLRDBAND`
    pub const POLL_READ: i16 = 0x0300;
    /// `POLLWRNORM`
    pub const POLL_WRITE: i16 = 0x0010;
    /// `POLLERR | POLLHUP`
    const _POLL_READY: i16 = 0x0003;
    pub const POLL_READ_READY: i16 = _POLL_READY | POLL_READ;
    pub const POLL_WRITE_READY: i16 = _POLL_READY | POLL_WRITE;
    /// `POLLNVAL`
    pub const POLL_ERROR: i16 = 0x0004;

    #[repr(C)]
    struct WSAPOLLFD {
        fd: usize,
        events: i16,
        revents: i16,
    }
    #[link(name = "ws2_32")]
    unsafe extern "system" {
        fn WSAPoll(fds: *mut WSAPOLLFD, count: u32, timeout: i32) -> i32;
        #[link_name = "getnameinfo"]
        fn sys_getnameinfo(addr: *const std::ffi::c_void, len: i32, host: *mut u8, hostlen: u32, serv: *mut u8, servlen: u32, flags: i32) -> i32;
    }

    /// The events of a socket, 0 if there are none before the time is over. `wait` is in milliseconds, -1 for ever.
    pub fn poll(sock: &Socket, events: i16, wait: i32) -> Result<i16> {
        if events == 0 {
            std::thread::sleep(u64::try_from(wait).map_or(std::time::Duration::MAX, std::time::Duration::from_millis));
            return Ok(0);
        }
        let mut x_poll = WSAPOLLFD { fd: sock.as_raw_socket() as usize, events, revents: 0 };
        // Safety: there is one structure
        if unsafe { WSAPoll(&mut x_poll, 1, wait) } < 0 { Err(Error::last_os_error()) } else { Ok(x_poll.revents) }
    }

    /// For messages
    pub fn number(sock: &Socket) -> u64 {
        sock.as_raw_socket() as u64
    }

    pub fn close(sock: Socket) -> Result<()> {
        drop(sock);
        Ok(())
    }

    /// Sockets aren't inherited
    pub fn set_cloexec(_sock: &Socket, _cloexec: bool) -> Result<()> {
        Ok(())
    }

    pub fn set_no_linger2(_sock: &Socket) {}

    pub fn ignore_sigpipe() {}

    /// These errors have ordinary numbers
    pub fn eai_text(_error: i32) -> Option<&'static str> {
        None
    }

    /// The IPv4 addresses of a host, or the error
    pub fn getaddrinfo(hostname: &[u8]) -> std::result::Result<Vec<u32>, i32> {
        const WSAHOST_NOT_FOUND: i32 = 11001;
        let hostname = String::from_utf8_lossy(hostname);
        let found = std::net::ToSocketAddrs::to_socket_addrs(&(&hostname[..], 0)).map_err(|error| error.raw_os_error().unwrap_or(WSAHOST_NOT_FOUND))?;
        let addrs: Vec<u32> = found.filter_map(|addr| if let std::net::SocketAddr::V4(addr) = addr { Some(u32::from_ne_bytes(addr.ip().octets())) } else { None }).collect();
        if addrs.is_empty() { Err(WSAHOST_NOT_FOUND) } else { Ok(addrs) }
    }

    /// The name of a host, if it has one of less than `size` bytes
    pub fn getnameinfo(host: u32, size: usize) -> Option<Vec<u8>> {
        let sin = socket2::SockAddr::from(std::net::SocketAddrV4::new(host.to_ne_bytes().into(), 0));
        let mut buf = vec![0u8; size];
        // Safety: the sizes are those of the variables
        let error = unsafe { sys_getnameinfo(sin.as_ptr().cast(), sin.len(), buf.as_mut_ptr(), buf.len() as u32, std::ptr::null_mut(), 0, 0) };
        if error != 0 { None } else { buf.split(|c| *c == 0).next().map(|name| name.to_vec()) }
    }
}

pub use os::*;

/// When a file was changed: seconds since 1970, and nanoseconds
pub fn modification_time(m: &Metadata) -> Option<(i64, u32)> {
    Some(match m.modified().ok()?.duration_since(std::time::UNIX_EPOCH) {
        Ok(t) => (t.as_secs() as i64, t.subsec_nanos()),
        Err(before) => {
            let t = before.duration();
            if t.subsec_nanos() == 0 { (-(t.as_secs() as i64), 0) } else { (-(t.as_secs() as i64) - 1, 1_000_000_000 - t.subsec_nanos()) }
        }
    })
}
