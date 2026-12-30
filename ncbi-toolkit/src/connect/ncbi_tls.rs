//! connect/ncbi_tls: TLS support for the connection library
//!
//! The original uses the library mbedTLS, with a copy of it in the toolkit, or GnuTLS. Here it is the crate `rustls`, with the feature
//! `remote`; without the feature a secure connection is an error. `ncbi_mbedtls.c`, the part that connects the library to the sockets, has
//! its translation here as `s_tls_*()`.
//!
//! Difference: the original doesn't check the server's certificate (`MBEDTLS_SSL_VERIFY_NONE`). Here it must be valid, by the certificates
//! that this computer trusts.
//!
//! Left out: certificates of the client, which BLAST never uses.
use super::ncbi_connssl::*;
use super::ncbi_connutil::{conn_net_info_boolean, conn_net_info_get_value_internal};
use super::ncbi_core::*;
use super::ncbi_priv::*;
use crate::CORE_LOG_X;
use core::ffi::{CStr, c_char};
use core::ptr::null;
use std::sync::OnceLock;

#[cfg(feature = "remote")]
use provider::kTlsOps;

fn ncbi_setup_default_tls() -> Option<SOCKSSL> {
    #[cfg(feature = "remote")]
    return Some(&kTlsOps);
    #[cfg(not(feature = "remote"))]
    {
        CORE_LOG_X!(Connect_TLS, 44, eLOG_Critical, "No TLS support included in this build");
        None
    }
}

type FSSLSetup = fn() -> Option<SOCKSSL>;

fn x_setup_no_tls() -> Option<SOCKSSL> {
    CORE_LOG_X!(Connect_TLS, 41, eLOG_Critical, "SSL has been explicitly disabled");
    None
}

fn x_unknown_tls() -> Option<SOCKSSL> {
    None
}

unsafe fn x_ncbi_setup_tls() -> FSSLSetup {
    let mut str = [0 as c_char; 32];
    conn_net_info_get_value_internal(null(), c"USESSL".as_ptr(), str.as_mut_ptr(), str.len(), null());
    let value = CStr::from_ptr(str.as_ptr()).to_bytes().to_ascii_lowercase();
    if value.is_empty() || value == b"mbedtls" || value == b"gnutls" || (value != b"none" && conn_net_info_boolean(str.as_ptr())) {
        ncbi_setup_default_tls
    } else if matches!(&value[..], b"none" | b"0" | b"no" | b"off" | b"false") {
        x_setup_no_tls
    } else {
        CORE_LOG_X!(Connect_TLS, 43, eLOG_Critical, "Unknown TLS provider \"", cs(str.as_ptr()), "\"");
        x_unknown_tls
    }
}

/// Setup TLS support in SOCK
pub unsafe fn ncbi_setup_tls() -> Option<SOCKSSL> {
    static s_Setup: OnceLock<FSSLSetup> = OnceLock::new();
    s_Setup.get_or_init(|| x_ncbi_setup_tls())()
}

#[cfg(feature = "remote")]
mod provider {
    use super::*;
    use crate::corelib::string;
    use core::ffi::c_void;
    use core::ptr::null_mut;
    use rustls::pki_types::{IpAddr, ServerName};
    use rustls::{ClientConfig, ClientConnection, RootCertStore};
    use std::io::{self, Read, Write};
    use std::sync::Arc;

    pub static kTlsOps: SOCKSSL_struct = SOCKSSL_struct {
        Name: "RUSTLS",
        Init: s_tls_init,
        Create: s_tls_create,
        Open: s_tls_open,
        Read: s_tls_read,
        Write: s_tls_write,
        Close: s_tls_close,
        Delete: s_tls_delete,
        Error: s_tls_error,
    };

    static s_PullPush: OnceLock<(FSSLPull, FSSLPush)> = OnceLock::new();
    static s_TlsConf: OnceLock<Arc<ClientConfig>> = OnceLock::new();

    /// The library keeps the text of an error; the number is only a sign that there is one
    const kError: i32 = -1;

    struct STlsSession {
        conn: ClientConnection,
        ctx: *mut SNcbiSSLctx,
        /// of the last failure
        error: string,
    }

    /// `x_MbedTlsPull()` and `x_MbedTlsPush()`
    struct CTransport {
        ctx: *mut SNcbiSSLctx,
        status: EIO_Status,
    }

    /// `x_StatusToError()`
    fn x_status_to_error(status: EIO_Status) -> io::Error {
        match status {
            eIO_Timeout => io::ErrorKind::WouldBlock.into(),
            /* not `Interrupted`, after which the standard library tries again */
            eIO_Interrupt => io::Error::other("interrupted"),
            eIO_NotSupported => io::ErrorKind::Unsupported.into(),
            eIO_Closed => io::ErrorKind::NotConnected.into(),
            _ => io::Error::other(io_status_str(status)),
        }
    }

    impl Read for CTransport {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let mut x_read = 0;
            self.status = unsafe { s_PullPush.get().unwrap().0((*self.ctx).sock, buf.as_mut_ptr().cast(), buf.len(), &mut x_read) };
            if x_read > 0 || self.status == eIO_Success { Ok(x_read) } else { Err(x_status_to_error(self.status)) }
        }
    }

    impl Write for CTransport {
        fn write(&mut self, data: &[u8]) -> io::Result<usize> {
            let mut x_written = 0;
            self.status = unsafe { s_PullPush.get().unwrap().1((*self.ctx).sock, data.as_ptr().cast(), data.len(), &mut x_written) };
            if x_written > 0 { Ok(x_written) } else { Err(x_status_to_error(self.status)) }
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    impl STlsSession {
        fn failed(&mut self, error: &dyn std::fmt::Display, status: EIO_Status) -> EIO_Status {
            self.error = error.to_string().into_bytes();
            status
        }

        /// Sends all that waits to be sent
        fn push(&mut self) -> EIO_Status {
            while self.conn.wants_write() {
                let mut t = CTransport { ctx: self.ctx, status: eIO_Success };
                if let Err(e) = self.conn.write_tls(&mut t) {
                    let status = if t.status != eIO_Success { t.status } else { eIO_Unknown };
                    return self.failed(&e, status);
                }
            }
            eIO_Success
        }

        /// Receives and decrypts what comes next
        fn pull(&mut self) -> EIO_Status {
            let mut t = CTransport { ctx: self.ctx, status: eIO_Success };
            match self.conn.read_tls(&mut t) {
                Ok(0) => return self.failed(&"the connection was closed", eIO_Closed),
                Ok(_) => {}
                Err(e) => {
                    let status = if t.status != eIO_Success { t.status } else { eIO_Unknown };
                    return self.failed(&e, status);
                }
            }
            if let Err(e) = self.conn.process_new_packets() {
                /* tell the server why */
                self.push();
                return self.failed(&e, eIO_Unknown);
            }
            eIO_Success
        }
    }

    unsafe fn s_tls_init(pull: FSSLPull, push: FSSLPush) -> EIO_Status {
        let mut roots = RootCertStore::empty();
        let certs = rustls_native_certs::load_native_certs();
        roots.add_parsable_certificates(certs.certs);
        if roots.is_empty() {
            let why = certs.errors.first().map(|e| crate::STR!(": ", e.to_string())).unwrap_or_default();
            CORE_LOG_X!(Connect_TLS, 6, eLOG_Critical, "No trusted certificates found on this computer", why);
            return eIO_Unknown;
        }
        #[allow(deprecated)] // it lacks post-quantum key exchange
        let config = ClientConfig::builder_with_provider(Arc::new(rustls::crypto::ring::default_provider()))
            .with_safe_default_protocol_versions()
            .expect("the provider has all protocol versions")
            .with_root_certificates(roots)
            .with_no_client_auth();
        let _ = s_TlsConf.set(Arc::new(config));
        let _ = s_PullPush.set((pull, push));
        eIO_Success
    }

    unsafe fn s_tls_create(ctx: *mut SNcbiSSLctx, error: *mut i32) -> *mut c_void {
        *error = kError;
        let name = match &(*ctx).host {
            Some(host) => ServerName::try_from(String::from_utf8_lossy(host).into_owned()).ok(),
            None => {
                let ip = (*(*ctx).sock).host.to_ne_bytes();
                Some(ServerName::IpAddress(IpAddr::from(std::net::IpAddr::from(ip))))
            }
        };
        let conn = name.and_then(|name| ClientConnection::new(s_TlsConf.get()?.clone(), name).ok());
        match conn {
            Some(conn) => {
                *error = 0;
                Box::into_raw(Box::new(STlsSession { conn, ctx, error: string::new() })).cast()
            }
            None => null_mut(),
        }
    }

    unsafe fn s_tls_open(session: *mut c_void, error: *mut i32) -> EIO_Status {
        let s = &mut *session.cast::<STlsSession>();
        while s.conn.is_handshaking() {
            let mut status = s.push();
            if status == eIO_Success && s.conn.is_handshaking() {
                status = s.pull();
            }
            if status != eIO_Success {
                *error = kError;
                return status;
            }
        }
        let status = s.push();
        if status != eIO_Success {
            *error = kError;
        }
        status
    }

    unsafe fn s_tls_read(session: *mut c_void, buf: *mut c_void, n_todo: usize, n_done: *mut usize, error: *mut i32) -> EIO_Status {
        let s = &mut *session.cast::<STlsSession>();
        /* the buffer may not have been written to before */
        buf.cast::<u8>().write_bytes(0, n_todo);
        let buf = core::slice::from_raw_parts_mut(buf.cast::<u8>(), n_todo);
        *n_done = 0;
        loop {
            match s.conn.reader().read(buf) {
                Ok(0) => {
                    *error = kError;
                    return s.failed(&"the server closed the session", eIO_Closed);
                }
                Ok(n) => {
                    *n_done = n;
                    return eIO_Success;
                }
                Err(e) if e.kind() == io::ErrorKind::WouldBlock => {
                    let mut status = s.pull();
                    if status == eIO_Success {
                        status = s.push();
                    }
                    if status != eIO_Success {
                        *error = kError;
                        return status;
                    }
                }
                Err(e) => {
                    *error = kError;
                    return s.failed(&e, eIO_Closed);
                }
            }
        }
    }

    unsafe fn s_tls_write(session: *mut c_void, data: *const c_void, n_todo: usize, n_done: *mut usize, error: *mut i32) -> EIO_Status {
        let s = &mut *session.cast::<STlsSession>();
        *n_done = 0;
        /* first what couldn't be sent the last time: that was counted as written */
        let mut status = s.push();
        if status == eIO_Success {
            match s.conn.writer().write(core::slice::from_raw_parts(data.cast(), n_todo)) {
                Ok(n) => {
                    *n_done = n;
                    status = s.push();
                    if *n_done != 0 && status == eIO_Timeout {
                        /* the rest goes with the next transfer */
                        return eIO_Success;
                    }
                    if status != eIO_Success {
                        *n_done = 0;
                    }
                }
                Err(e) => status = s.failed(&e, eIO_Unknown),
            }
        }
        if status != eIO_Success {
            *error = kError;
        }
        status
    }

    unsafe fn s_tls_close(session: *mut c_void, _how: i32, error: *mut i32) -> EIO_Status {
        let s = &mut *session.cast::<STlsSession>();
        s.conn.send_close_notify();
        if s.push() != eIO_Success {
            *error = kError;
            return eIO_Unknown;
        }
        eIO_Success
    }

    unsafe fn s_tls_delete(session: *mut c_void) {
        drop(Box::from_raw(session.cast::<STlsSession>()));
    }

    unsafe fn s_tls_error(session: *mut c_void, _error: i32) -> string {
        if session.is_null() { b"cannot create a session for this host".to_vec() } else { (*session.cast::<STlsSession>()).error.clone() }
    }
}
