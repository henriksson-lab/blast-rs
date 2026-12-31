//! connect/ncbi_connssl: Private types and hooks for SSL support in SOCK
use super::ncbi_core::*;
use super::ncbi_socket::SOCK_struct;
use crate::corelib::string;

/// A secure session. It isn't in the socket while it is used, so that it can be given the socket: it reads with `s_pull()` and writes with
/// `s_send()`.
pub trait SSSLSession: Send {
    fn open(&mut self, sock: &mut SOCK_struct, error: &mut i32) -> EIO_Status;
    fn read(&mut self, sock: &mut SOCK_struct, buf: &mut [u8], done: &mut usize) -> EIO_Status;
    fn write(&mut self, sock: &mut SOCK_struct, data: &[u8], done: &mut usize) -> EIO_Status;
    fn close(&mut self, sock: &mut SOCK_struct) -> EIO_Status;
    /// Text of the session's last error
    fn error(&self) -> string;
}

/// Context that a secure session belongs to
pub struct SNcbiSSLctx {
    /// secure session, if it was created and isn't in use
    pub sess: Option<Box<dyn SSSLSession>>,
    /// for SNI (server name indication)
    pub host: Option<string>,
}

/// Creates a session with the address (network byte order) and the name of a host
pub type FSSLCreate = fn(ip: u32, host: Option<&[u8]>, error: &mut i32) -> Option<Box<dyn SSSLSession>>;

/// What makes sessions
pub struct SOCKSSL_struct {
    pub Name: &'static str,
    pub Init: fn() -> EIO_Status,
    pub Create: FSSLCreate,
}
pub type SOCKSSL = &'static SOCKSSL_struct;
