//! connect/ncbi_socket_connector: Implement CONNECTOR for a network socket(based on the NCBI "SOCK").
//!
//! Left out: a connector that makes its own socket (`SOCK_CreateConnector[Ex]()`), which BLAST never uses.
use super::ncbi_connector::*;
use super::ncbi_core::*;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use crate::CONN_SET_METHOD;
use core::ffi::{CStr, c_char, c_void};
use core::ptr::null_mut;
use std::ffi::CString;

/// All internal data necessary to perform the (re)connect and I/O
struct SSockConnector {
    /// socket;  NULL if not yet connected
    sock: SOCK,
    /// description: host and port
    host: CString,
}

unsafe fn handle<'a>(connector: CONNECTOR) -> &'a mut SSockConnector {
    &mut *(*connector).handle.cast()
}

unsafe fn s_vt_get_type(_connector: CONNECTOR) -> *const c_char {
    g_kNcbiSockNameAbbr.as_ptr()
}

unsafe fn s_vt_descr(connector: CONNECTOR) -> *mut c_char {
    libc::strdup(handle(connector).host.as_ptr())
}

unsafe fn s_vt_open(connector: CONNECTOR, _timeout: *const STimeout) -> EIO_Status {
    if handle(connector).sock.is_null() { eIO_InvalidArg } else { eIO_Success }
}

unsafe fn s_vt_wait(connector: CONNECTOR, event: EIO_Event, timeout: *const STimeout) -> EIO_Status {
    sock_wait(handle(connector).sock, event, timeout)
}

unsafe fn s_vt_write(connector: CONNECTOR, buf: *const c_void, size: usize, n_written: *mut usize, timeout: *const STimeout) -> EIO_Status {
    let xxx = handle(connector);
    sock_set_timeout(xxx.sock, eIO_Write, timeout);
    sock_write(xxx.sock, buf, size, n_written, eIO_WritePlain)
}

unsafe fn s_vt_read(connector: CONNECTOR, buf: *mut c_void, size: usize, n_read: *mut usize, timeout: *const STimeout) -> EIO_Status {
    let xxx = handle(connector);
    sock_set_timeout(xxx.sock, eIO_Read, timeout);
    sock_read(xxx.sock, buf, size, n_read, eIO_ReadPlain)
}

unsafe fn s_vt_status(connector: CONNECTOR, dir: EIO_Event) -> EIO_Status {
    sock_status(handle(connector).sock, dir)
}

unsafe fn s_vt_close(connector: CONNECTOR, timeout: *const STimeout) -> EIO_Status {
    let xxx = handle(connector);
    sock_set_timeout(xxx.sock, eIO_Close, timeout);
    let status = sock_close(xxx.sock);
    xxx.sock = null_mut();
    status
}

unsafe fn s_setup(connector: CONNECTOR) {
    let meta = (*connector).meta;
    /* initialize virtual table */
    CONN_SET_METHOD!(meta, get_type, c_get_type, Some(s_vt_get_type), connector);
    CONN_SET_METHOD!(meta, descr, c_descr, Some(s_vt_descr), connector);
    CONN_SET_METHOD!(meta, open, c_open, Some(s_vt_open), connector);
    CONN_SET_METHOD!(meta, wait, c_wait, Some(s_vt_wait), connector);
    CONN_SET_METHOD!(meta, write, c_write, Some(s_vt_write), connector);
    CONN_SET_METHOD!(meta, flush, c_flush, None, null_mut());
    CONN_SET_METHOD!(meta, read, c_read, Some(s_vt_read), connector);
    CONN_SET_METHOD!(meta, status, c_status, Some(s_vt_status), connector);
    CONN_SET_METHOD!(meta, close, c_close, Some(s_vt_close), connector);
    (*meta).default_timeout = kInfiniteTimeout;
}

unsafe fn s_destroy(connector: CONNECTOR) {
    drop(Box::from_raw((*connector).handle.cast::<SSockConnector>()));
    libc::free(connector.cast());
}

/// `SOCK_CreateConnectorOnTopEx()`: a connector on top of an open socket, which it owns; "hostport" is its description.
pub unsafe fn sock_create_connector_on_top_ex(sock: SOCK, hostport: &CStr) -> CONNECTOR {
    let xxx = Box::new(SSockConnector { sock, host: hostport.to_owned() });
    x_new_connector(s_setup, s_destroy, Box::into_raw(xxx).cast())
}
