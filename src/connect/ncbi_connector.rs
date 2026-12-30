//! connect/ncbi_connector: This is generally not for the public use. It is to be used by CONNECTOR developers only.
use super::ncbi_connection::*;
use super::ncbi_core::*;
use super::ncbi_priv::Connect_Conn;
use super::ncbi_types::*;
use crate::CORE_LOG_X;
use core::ffi::{c_char, c_void};
use core::ptr::null_mut;

/// Get the name of the connector
pub type FConnectorGetType = unsafe fn(connector: CONNECTOR) -> *const c_char;
/// Get the human readable connector's description, allocated
pub type FConnectorDescr = unsafe fn(connector: CONNECTOR) -> *mut c_char;
/// Open connection.  Used to setup all related data structures, but not necessarily has to actually open the data channel.
pub type FConnectorOpen = unsafe fn(connector: CONNECTOR, timeout: *const STimeout) -> EIO_Status;
/// Wait until either read or write is available
pub type FConnectorWait = unsafe fn(connector: CONNECTOR, event: EIO_Event, timeout: *const STimeout) -> EIO_Status;
/// The passed "n_written" is always non-NULL, and "*n_written" always 0
pub type FConnectorWrite = unsafe fn(connector: CONNECTOR, buf: *const c_void, size: usize, n_written: *mut usize, timeout: *const STimeout) -> EIO_Status;
/// Flush yet unwritten output data, if any.
pub type FConnectorFlush = unsafe fn(connector: CONNECTOR, timeout: *const STimeout) -> EIO_Status;
/// The passed "n_read" is always non-NULL, and "*n_read" always 0
pub type FConnectorRead = unsafe fn(connector: CONNECTOR, buf: *mut c_void, size: usize, n_read: *mut usize, timeout: *const STimeout) -> EIO_Status;
/// Obtain last I/O completion code from the transport level (connector).
pub type FConnectorStatus = unsafe fn(connector: CONNECTOR, direction: EIO_Event) -> EIO_Status;
/// Close data link (if any) and cleanup related data structures.
pub type FConnectorClose = unsafe fn(connector: CONNECTOR, timeout: *const STimeout) -> EIO_Status;

/// Standard set of connector methods to handle a connection (corresponding connectors are also here), part of a connection handle.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SMetaConnector {
    pub get_type: Option<FConnectorGetType>,
    pub c_get_type: CONNECTOR,
    pub descr: Option<FConnectorDescr>,
    pub c_descr: CONNECTOR,
    pub open: Option<FConnectorOpen>,
    pub c_open: CONNECTOR,
    pub wait: Option<FConnectorWait>,
    pub c_wait: CONNECTOR,
    pub write: Option<FConnectorWrite>,
    pub c_write: CONNECTOR,
    pub flush: Option<FConnectorFlush>,
    pub c_flush: CONNECTOR,
    pub read: Option<FConnectorRead>,
    pub c_read: CONNECTOR,
    pub status: Option<FConnectorStatus>,
    pub c_status: CONNECTOR,
    pub close: Option<FConnectorClose>,
    pub c_close: CONNECTOR,
    /// default timeout pointer
    pub default_timeout: *const STimeout,
    /// storage for the default timeout
    pub default_tmo: STimeout,
    /// Linked list of connectors
    pub list: CONNECTOR,
}

/// CONN_SET_METHOD: set a method (with its connector) in the meta connector, or clear it
#[doc(hidden)]
#[macro_export]
macro_rules! CONN_SET_METHOD {
    ($meta:expr, $method:ident, $c_method:ident, $function:expr, $connector:expr) => {
        (*$meta).$method = $function;
        (*$meta).$c_method = $connector;
    };
}

/// CONN_SET_DEFAULT_TIMEOUT: set default timeout in the meta connector
pub unsafe fn conn_set_default_timeout(meta: *mut SMetaConnector, timeout: *const STimeout) {
    if !timeout.is_null() {
        if (*meta).default_timeout == kDefaultTimeout {
            (*meta).default_tmo = *timeout;
            (*meta).default_timeout = &raw const (*meta).default_tmo;
        }
    } else {
        (*meta).default_timeout = kInfiniteTimeout;
    }
}

/// Get the meta connector ready
pub type FSetupVTable = unsafe fn(connector: CONNECTOR);
/// Destroy connector and its data handle.
pub type FDestroy = unsafe fn(connector: CONNECTOR);

/// Connector specification.
#[repr(C)]
pub struct SConnectorTag {
    /// used at connector registration
    pub setup: Option<FSetupVTable>,
    /// used to free resources
    pub destroy: Option<FDestroy>,
    /// data handle of the connector
    pub handle: *mut c_void,
    /// linked list
    pub next: CONNECTOR,
    /// back link to CONNECTION
    pub meta: *mut SMetaConnector,
}

pub type CONNECTOR = *mut SConnectorTag;

/// A new connector that isn't in a connection
pub(super) unsafe fn x_new_connector(setup: FSetupVTable, destroy: FDestroy, handle: *mut c_void) -> CONNECTOR {
    let ccc: CONNECTOR = libc::malloc(size_of::<SConnectorTag>()).cast();
    if !ccc.is_null() {
        ccc.write(SConnectorTag { setup: Some(setup), destroy: Some(destroy), handle, next: null_mut(), meta: null_mut() });
    }
    ccc
}

/// Standardized logging message
#[track_caller]
unsafe fn metaconn_log(meta: *mut SMetaConnector, subcode: i32, level: ELOG_Level, message: &str, status: EIO_Status) {
    let type_ = match (*meta).get_type {
        Some(get_type) => super::ncbi_priv::cs(get_type((*meta).c_get_type)),
        None => b"UNDEF",
    };
    CORE_LOG_X!(Connect_Conn, subcode, level, message, " (\"", type_, "\"): ", io_status_str(status));
}

/// Delete given "connector" all its descendants (all connectors if "connector" is 0) from the connections's list of connectors.
pub unsafe fn metaconn_remove(meta: *mut SMetaConnector, connector: CONNECTOR) -> EIO_Status {
    if !connector.is_null() {
        let mut x_conn = (*meta).list;
        while !x_conn.is_null() {
            if x_conn == connector {
                break;
            }
            x_conn = (*x_conn).next;
        }
        if x_conn.is_null() {
            let status = eIO_InvalidArg;
            metaconn_log(meta, 34, eLOG_Error, "[METACONN_Remove]  Connector is not in connection", status);
            return status;
        }
    }

    while !(*meta).list.is_null() {
        let x_conn = (*meta).list;
        (*meta).list = (*x_conn).next;
        (*x_conn).meta = null_mut();
        (*x_conn).next = null_mut();
        if let Some(destroy) = (*x_conn).destroy {
            destroy(x_conn);
        }
        if x_conn == connector {
            break;
        }
    }

    eIO_Success
}

/// Insert a connector in the beginning of the connection's list of connectors.
pub unsafe fn metaconn_insert(meta: *mut SMetaConnector, connector: CONNECTOR) -> EIO_Status {
    let in_use = !(*connector).next.is_null();
    let setup = match (*connector).setup {
        Some(setup) if !in_use => setup,
        _ => {
            let status = if in_use { eIO_Unknown } else { eIO_InvalidArg };
            metaconn_log(
                meta,
                33,
                if in_use { eLOG_Error } else { eLOG_Critical },
                if in_use { "[METACONN_Insert]  Connector is in use" } else { "[METACONN_Insert]  Connector is not initable" },
                status,
            );
            return status;
        }
    };

    (*connector).meta = meta;
    setup(connector);
    if (*meta).default_timeout == kDefaultTimeout {
        (*meta).default_timeout = &raw const g_NcbiDefConnTimeout;
    }
    (*connector).next = (*meta).list;
    (*meta).list = connector;

    eIO_Success
}
