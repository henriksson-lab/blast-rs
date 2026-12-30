//! connect/ncbi_connssl: Private types and hooks for SSL support in SOCK
use super::ncbi_core::*;
use super::ncbi_socket::SOCK;
use crate::corelib::string;
use core::ffi::c_void;

/// Context that a secure session belongs to
pub struct SNcbiSSLctx {
    /// secure session handle if SSL, or NULL
    pub sess: *mut c_void,
    /// session SOCK back pointer
    pub sock: SOCK,
    /// for SNI (server name indication)
    pub host: Option<string>,
}

pub type FSSLPull = unsafe fn(sock: SOCK, buf: *mut c_void, size: usize, done: *mut usize) -> EIO_Status;
pub type FSSLPush = unsafe fn(sock: SOCK, data: *const c_void, size: usize, done: *mut usize) -> EIO_Status;

pub type FSSLInit = unsafe fn(pull: FSSLPull, push: FSSLPush) -> EIO_Status;
pub type FSSLCreate = unsafe fn(ctx: *mut SNcbiSSLctx, error: *mut i32) -> *mut c_void;
pub type FSSLOpen = unsafe fn(session: *mut c_void, error: *mut i32) -> EIO_Status;
pub type FSSLRead = unsafe fn(session: *mut c_void, buf: *mut c_void, size: usize, done: *mut usize, error: *mut i32) -> EIO_Status;
pub type FSSLWrite = unsafe fn(session: *mut c_void, data: *const c_void, size: usize, done: *mut usize, error: *mut i32) -> EIO_Status;
pub type FSSLClose = unsafe fn(session: *mut c_void, how: i32, error: *mut i32) -> EIO_Status;
pub type FSSLDelete = unsafe fn(session: *mut c_void);
/// Text of the session's last error
pub type FSSLError = unsafe fn(session: *mut c_void, error: i32) -> string;

/// Table of operations: all mandatory
pub struct SOCKSSL_struct {
    pub Name: &'static str,
    pub Init: FSSLInit,
    pub Create: FSSLCreate,
    pub Open: FSSLOpen,
    pub Read: FSSLRead,
    pub Write: FSSLWrite,
    pub Close: FSSLClose,
    pub Delete: FSSLDelete,
    pub Error: FSSLError,
}
pub type SOCKSSL = &'static SOCKSSL_struct;
