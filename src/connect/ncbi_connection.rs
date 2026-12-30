//! connect/ncbi_connection: Generic API to open and handle connection to an abstract I/O service. Several methods can be used to establish
//! the connection, and each of them yields in a simple handle(of type "CONN") that contains a handle(of type "CONNECTOR") to a data and
//! methods implementing the generic connection I/O operations.
//!
//! Left out: `CONN_GetPosition()`, `CONN_ReadLine()` and the user data, which nothing calls.
use super::ncbi_buffer::*;
use super::ncbi_connector::*;
use super::ncbi_core::*;
use super::ncbi_priv::*;
use super::ncbi_socket::{SOCK, g_kNcbiSockNameAbbr};
use super::ncbi_types::*;
use crate::CORE_LOG_X;
use core::ffi::{CStr, c_char, c_void};
use core::ptr::{null, null_mut};

/// `g_NcbiDefConnTimeout`: DEF_CONN_TIMEOUT
pub static g_NcbiDefConnTimeout: STimeout = STimeout { sec: 30, usec: 0 };

const CONNECTION_MAGIC: u32 = 0xEFCDAB09;

pub type TCONN_Flags = u32;
/// do not call flush method prior to every read
pub const fCONN_Untie: TCONN_Flags = 1;
/// supplement I/O with extended return codes
pub const fCONN_Supplement: TCONN_Flags = 64;
/* Private flags, MUST NOT cross with ECONN_Flags defined in the header */
/// auto-flush was successful
const fCONN_Flush: TCONN_Flags = 1024;

/// Connection state
type ECONN_State = i32;
/// iff !conn->meta.list (uninited state)
const eCONN_Unusable: ECONN_State = -1;
/// "Open" can be attempted
const eCONN_Closed: ECONN_State = 0;
/// operational state (I/O allowed)
const eCONN_Open: ECONN_State = 1;
/// non-operational (I/O not allowed)
const eCONN_Bad: ECONN_State = 2;
/// NB: |= eCONN_Open|eCONN_Bad, no more I/O
const eCONN_Corrupt: ECONN_State = 3;
/// NB: |= eCONN_Open, user-canceled
const eCONN_Canceled: ECONN_State = 5;

/// Set user callback function to be called upon an event specified by the callback type.
pub type ECONN_Callback = u32;
/// NB: CONN has been flushed prior to the call
pub const eCONN_OnClose: ECONN_Callback = 0;
/// Read from connector is about to occur
pub const eCONN_OnRead: ECONN_Callback = 1;
/// Write to connector is about to occur
pub const eCONN_OnWrite: ECONN_Callback = 2;
/// Connector is about to be flushed
pub const eCONN_OnFlush: ECONN_Callback = 3;
/// Connector I/O has timed out
pub const eCONN_OnTimeout: ECONN_Callback = 4;
/// Connector is about to be opened
pub const eCONN_OnOpen: ECONN_Callback = 8;
const CONN_N_CALLBACKS: usize = 6;
/// Bitwise-OR of ECONN_Callback and EIO_Event
pub type TCONN_Callback = u32;

pub type FCONN_Callback = unsafe fn(conn: CONN, type_: TCONN_Callback, data: *mut c_void) -> EIO_Status;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct SCONN_Callback {
    /// function to call on the event
    pub func: Option<FCONN_Callback>,
    /// data to pass to the callback
    pub data: *mut c_void,
}

/// Connection internal data.
///
/// NOTE:  "meta" *must* come first!  (see ncbi_conn_streambuf.cpp)
#[repr(C)]
pub struct SConnection {
    /// VTable of operations and list
    pub(super) meta: SMetaConnector,

    /// connection state
    state: ECONN_State,
    /// connection flags
    flags: TCONN_Flags,
    /// I/O status of last read
    r_status: EIO_Status,
    /// I/O status of last write
    w_status: EIO_Status,

    /// storage for peek/pushback data
    buf: BUF,

    /* "[o|r|w|c]_timeout" is either 0 (kInfiniteTimeout), kDefaultTimeout (to use connector-specific one), or points to
    "[oo|rr|ww|cc]_timeout"; timeouts are "as is" (may be not normalized) for performance reasons */
    /// timeout on open
    o_timeout: *const STimeout,
    /// timeout on read
    r_timeout: *const STimeout,
    /// timeout on write
    w_timeout: *const STimeout,
    /// timeout on close
    c_timeout: *const STimeout,
    oo_timeout: STimeout,
    rr_timeout: STimeout,
    ww_timeout: STimeout,
    cc_timeout: STimeout,

    /// read and write positions
    r_pos: TNCBI_BigCount,
    w_pos: TNCBI_BigCount,

    /// +1 includes catchall callback
    cb: [SCONN_Callback; CONN_N_CALLBACKS + 1],

    /// magic cookie for integrity checks
    magic: u32,
}

/// Connection handle
pub type CONN = *mut SConnection;

/// `CONN_LOG_EX()`: standard logging message
#[track_caller]
unsafe fn conn_log(conn: CONN, subcode: i32, func_name: &str, level: ELOG_Level, message: &str, status: EIO_Status, timeout: *const STimeout) {
    let mut ststr = if status != eIO_Success { io_status_str(status).to_string() } else { String::new() };
    let mut ctype = null();
    let mut descr = null_mut();
    if !conn.is_null() {
        if let Some(get_type) = (*conn).meta.get_type {
            ctype = get_type((*conn).meta.c_get_type);
        }
        if let Some(d) = (*conn).meta.descr {
            descr = d((*conn).meta.c_descr);
        }
    }
    if status == eIO_Timeout && !timeout.is_null() {
        ststr = format!("{ststr}[{}.{:06}]", (*timeout).usec / 1000000 + (*timeout).sec, (*timeout).usec % 1000000);
    }
    let ctype = if cs(ctype).is_empty() { b"UNDEF" } else { cs(ctype) };
    let sep: &str = if cs(descr).is_empty() { "" } else { "; " };
    let colon = if ststr.is_empty() { "" } else { ": " };
    CORE_LOG_X!(Connect_Conn, subcode, level, "[CONN_", func_name, "(", ctype, sep, cs(descr), ")]  ", message, colon, ststr);
    libc::free(descr.cast());
}

/// `CONN_NOT_NULL()`: verify that the connection handle is not NULL and valid
#[track_caller]
unsafe fn conn_not_null(conn: CONN, subcode: i32, func_name: &str) -> bool {
    if conn.is_null() {
        conn_log(conn, subcode, func_name, eLOG_Error, "NULL connection handle", eIO_InvalidArg, null());
        return false;
    }
    if (*conn).magic != CONNECTION_MAGIC {
        conn_log(null_mut(), subcode, func_name, eLOG_Critical, &format!("Corrupt connection handle {conn:p}"), eIO_Success, null());
        return false;
    }
    true
}

unsafe fn x_catchall_callback(conn: CONN, type_: TCONN_Callback, _data: *mut c_void) -> EIO_Status {
    conn_log(conn, 37, "CALLBACK", eLOG_Critical, &format!("Unknown callback #{type_} for {conn:p}, assume corruption"), eIO_Success, null());
    (*conn).state = eCONN_Corrupt;
    eIO_InvalidArg
}

fn x_cb2idx(type_: ECONN_Callback) -> usize {
    match type_ {
        eCONN_OnClose => 0,
        eCONN_OnRead => 1,
        eCONN_OnWrite => 2,
        eCONN_OnFlush => 3,
        eCONN_OnTimeout => 4,
        eCONN_OnOpen => 5,
        /* to flag an API error via x_CatchallCallback() */
        _ => CONN_N_CALLBACKS,
    }
}

unsafe fn x_callback(conn: CONN, type_: ECONN_Callback, flag: EIO_Event) -> EIO_Status {
    let io = (type_ | flag as u32) & eIO_ReadWrite as u32 != 0;
    let idx = x_cb2idx(type_);

    if (*conn).state != eCONN_Open && io {
        return eIO_Unknown;
    }
    let Some(func) = (*conn).cb[idx].func else {
        return if type_ == eCONN_OnTimeout { eIO_Timeout } else { eIO_Success };
    };
    let data = (*conn).cb[idx].data;
    let mut status = func(conn, type_ | flag as u32, data);
    if status == eIO_Success {
        if type_ == eCONN_OnOpen {
            status = eIO_Reserved;
        } else if (*conn).state != eCONN_Open && io {
            status = eIO_Unknown;
        }
    } else if status == eIO_Interrupt {
        (*conn).state = eCONN_Canceled;
    }
    status
}

unsafe fn x_flush(conn: CONN, mut timeout: *const STimeout, isflush: bool) -> EIO_Status {
    loop {
        let mut status = x_callback(conn, eCONN_OnFlush, 0);
        if status != eIO_Success {
            return status;
        }

        let Some(flush) = (*conn).meta.flush else {
            break;
        };
        /* call current connector's "FLUSH" method */
        if timeout == kDefaultTimeout {
            timeout = (*conn).meta.default_timeout;
        }
        status = flush((*conn).meta.c_flush, timeout);
        if isflush {
            (*conn).w_status = status;
        }
        if status == eIO_Success {
            break;
        }

        if status == eIO_Timeout {
            status = x_callback(conn, eCONN_OnTimeout, eIO_ReadWrite);
        }
        if status != eIO_Success {
            return status;
        }
    }
    (*conn).flags |= fCONN_Flush;
    eIO_Success
}

unsafe fn x_reinit(conn: CONN, connector: CONNECTOR, close: bool) -> EIO_Status {
    let mut timeout = null();

    /* flush connection first, if open & not flushed */
    let mut status = if !(*conn).meta.list.is_null() && (*conn).state == eCONN_Open && (*conn).flags & fCONN_Flush == 0 {
        x_flush(conn, (*conn).c_timeout, false /* no-flush */)
    } else {
        eIO_Success
    };

    let mut x_conn = (*conn).meta.list;
    while !x_conn.is_null() {
        if x_conn == connector {
            /* re-init with the same and the only connector is allowed */
            if (*x_conn).next.is_null() && x_conn == (*conn).meta.list {
                break;
            }
            status = eIO_NotSupported;
            conn_log(conn, 4, "ReInit", eLOG_Critical, "Partial re-init not allowed", status, timeout);
            (*conn).state = eCONN_Corrupt;
            return status;
        }
        x_conn = (*x_conn).next;
    }

    if !(*conn).meta.list.is_null() {
        /* erase unread data */
        buf_erase((*conn).buf);

        if x_conn.is_null() {
            status = x_callback(conn, eCONN_OnClose, 0);
        }
        /* else: re-init with same connector does not cause the callback */

        if (*conn).state & eCONN_Open != 0 {
            /* call current connector's "CLOSE" method */
            if let Some(m_close) = (*conn).meta.close {
                timeout = if (*conn).c_timeout == kDefaultTimeout { (*conn).meta.default_timeout } else { (*conn).c_timeout };
                let closed = m_close((*conn).meta.c_close, timeout);
                if closed != eIO_Success {
                    status = closed;
                }
            }
            if status != eIO_Success && (status != eIO_Closed || !connector.is_null()) {
                if close {
                    let level = if !connector.is_null() { eLOG_Error } else { eLOG_Warning };
                    conn_log(conn, 3, "Close", level, "Connection failed to close properly", status, timeout);
                } else {
                    conn_log(conn, 3, "ReInit", eLOG_Error, "Connection failed to close properly", status, timeout);
                }
            }
        }
        /* HERE: conn->state = eCONN_Closed; */

        if x_conn.is_null() {
            /* entirely new connector - remove the old connector stack first */
            metaconn_remove(&mut (*conn).meta, null_mut()); /* NB: always succeeds with "0" */
            (&raw mut (*conn).meta).write_bytes(0, 1);
            (*conn).state = eCONN_Unusable;
        } else if status != eIO_Success {
            /* the incumbent connector's re-init failed */
            (*conn).state = eCONN_Bad;
            return status;
        } else {
            (*conn).state = eCONN_Closed;
        }
    } else if connector.is_null() {
        status = eIO_Closed; /*NB: conn->state == eCONN_Unusable */
    }

    if x_conn.is_null() && !connector.is_null() {
        /* setup the new connector */
        status = metaconn_insert(&mut (*conn).meta, connector);
        if status != eIO_Success {
            return status;
        }
        (*conn).state = eCONN_Closed;
    }

    status
}

unsafe fn s_open(conn: CONN) -> EIO_Status {
    let mut timeout = null();
    let mut status;

    match (*conn).state {
        eCONN_Unusable => return eIO_InvalidArg,
        eCONN_Canceled => return eIO_Interrupt,
        eCONN_Corrupt => return eIO_Unknown,
        eCONN_Bad => return eIO_Closed,
        _ => {}
    }
    (*conn).r_pos = 0;
    (*conn).w_pos = 0;

    if let Some(open) = (*conn).meta.open {
        loop {
            let mut nocb = true; /* no callback */
            status = x_callback(conn, eCONN_OnOpen, 0);
            if status == eIO_Reserved {
                status = eIO_Success;
                nocb = false;
            } else if status != eIO_Success {
                break;
            }

            /* call current connector's "OPEN" method */
            timeout = if (*conn).o_timeout == kDefaultTimeout { (*conn).meta.default_timeout } else { (*conn).o_timeout };
            status = open((*conn).meta.c_open, timeout);
            if status != eIO_Timeout || nocb {
                break;
            }

            /* eCONN_OnTimeout gets called only if eCONN_OnOpen was there */
            status = x_callback(conn, eCONN_OnTimeout, eIO_Open);
            if status != eIO_Success {
                break;
            }
        }
    } else {
        status = eIO_NotSupported;
    }
    if status == eIO_Success {
        (*conn).flags |= fCONN_Flush;
        (*conn).r_status = eIO_Success;
        (*conn).w_status = eIO_Success;
        (*conn).state = eCONN_Open;
    } else {
        conn_log(conn, 5, "Open", eLOG_Error, "Failed to open connection", status, timeout);
        if (*conn).state == eCONN_Closed {
            (*conn).state = eCONN_Bad;
        }
    }
    status
}

/// Create all data necessary to establish a new connection (merely bind it to the specified CONNECTOR). Unsuccessful completion sets conn
/// to 0, and leaves connector intact (can be used again).
pub unsafe fn conn_create_ex(connector: CONNECTOR, flags: TCONN_Flags, connection: *mut CONN) -> EIO_Status {
    let mut status;
    let mut conn: CONN;

    if !connector.is_null() {
        conn = libc::calloc(1, size_of::<SConnection>()).cast();

        if !conn.is_null() {
            (*conn).flags = flags & !fCONN_Flush;
            (*conn).state = eCONN_Unusable;
            (*conn).o_timeout = kDefaultTimeout;
            (*conn).r_timeout = kDefaultTimeout;
            (*conn).w_timeout = kDefaultTimeout;
            (*conn).c_timeout = kDefaultTimeout;
            (*conn).magic = CONNECTION_MAGIC;
            (*conn).cb[CONN_N_CALLBACKS].func = Some(x_catchall_callback);
            status = x_reinit(conn, connector, false);
            if status != eIO_Success {
                (*conn).magic = u32::MAX;
                libc::free(conn.cast());
                conn = null_mut();
            }
        } else {
            status = eIO_Unknown;
        }
    } else {
        conn = null_mut();
        status = eIO_InvalidArg;
        conn_log(conn, 2, "Create", eLOG_Error, "NULL connector", status, null());
    }

    *connection = conn;
    status
}

/// Same as CONN_CreateEx() called with 0 in the "flags" parameter
pub unsafe fn conn_create(connector: CONNECTOR, conn: *mut CONN) -> EIO_Status {
    conn_create_ex(connector, 0, conn)
}

/// Reinit, using "connector".
pub unsafe fn conn_reinit(conn: CONN, connector: CONNECTOR) -> EIO_Status {
    if !conn_not_null(conn, 1, "ReInit") {
        return eIO_InvalidArg;
    }
    x_reinit(conn, connector, false)
}

/// Get verbal representation of connection type as a character string.
pub unsafe fn conn_get_type(conn: CONN) -> *const c_char {
    if !conn_not_null(conn, 6, "GetType") {
        return null();
    }
    match (*conn).meta.get_type {
        Some(get_type) if !(*conn).meta.list.is_null() => get_type((*conn).meta.c_get_type),
        _ => null(),
    }
}

/// Return a human-readable description of the connection as a character '\0'-terminated string; to be free()'d by the caller
pub unsafe fn conn_description(conn: CONN) -> *mut c_char {
    if !conn_not_null(conn, 7, "Description") {
        return null_mut();
    }
    match (*conn).meta.descr {
        Some(descr) if !(*conn).meta.list.is_null() => descr((*conn).meta.c_descr),
        _ => null_mut(),
    }
}

/// Retrieve current timeout. The returned pointer is guaranteed to point to a valid timeout structure, or to be either NULL (infinite) or
/// kDefaultTimeout.
pub unsafe fn conn_get_timeout(conn: CONN, event: EIO_Event) -> *const STimeout {
    if !conn_not_null(conn, 10, "GetTimeout") {
        return null();
    }
    match event {
        eIO_Open => (*conn).o_timeout,
        eIO_Read => (*conn).r_timeout,
        eIO_Write => (*conn).w_timeout,
        eIO_Close => (*conn).c_timeout,
        _ => {
            conn_log(conn, 12, "GetTimeout", eLOG_Error, &format!("Unknown event #{event}"), eIO_Success, null());
            null()
        }
    }
}

/// Specify timeout for the connection I/O, including "Connect" (aka "Open") and "Close".
pub unsafe fn conn_set_timeout(conn: CONN, event: EIO_Event, timeout: *const STimeout) -> EIO_Status {
    if !conn_not_null(conn, 8, "SetTimeout") {
        return eIO_InvalidArg;
    }

    unsafe fn set(timeout: *const STimeout, to: &mut *const STimeout, storage: *mut STimeout) {
        if !timeout.is_null() && timeout != kDefaultTimeout {
            if storage.cast_const() != timeout {
                *storage = *timeout;
            }
            *to = storage;
        } else {
            *to = timeout;
        }
    }
    let c = &mut *conn;
    match event {
        eIO_Open => set(timeout, &mut c.o_timeout, &mut c.oo_timeout),
        eIO_Read => set(timeout, &mut c.r_timeout, &mut c.rr_timeout),
        eIO_ReadWrite => {
            set(timeout, &mut c.r_timeout, &mut c.rr_timeout);
            set(timeout, &mut c.w_timeout, &mut c.ww_timeout);
        }
        eIO_Write => set(timeout, &mut c.w_timeout, &mut c.ww_timeout),
        eIO_Close => set(timeout, &mut c.c_timeout, &mut c.cc_timeout),
        _ => {
            conn_log(conn, 9, "SetTimeout", eLOG_Error, &format!("Unknown event #{event}"), eIO_InvalidArg, null());
            return eIO_InvalidArg;
        }
    }

    eIO_Success
}

/// Block on the connection until it becomes available for either reading or writing (depending on "event"), or until the timeout expires,
/// or until any error.
pub unsafe fn conn_wait(conn: CONN, event: EIO_Event, mut timeout: *const STimeout) -> EIO_Status {
    let mut status;

    if !conn_not_null(conn, 13, "Wait") {
        return eIO_InvalidArg;
    }

    if event != eIO_Read && event != eIO_Write {
        return eIO_InvalidArg;
    }

    /* perform open, if not opened yet */
    if (*conn).state != eCONN_Open {
        status = s_open(conn);
        if status != eIO_Success {
            return status;
        }
    }

    /* check if there is a PEEK'ed data in the input */
    if event == eIO_Read && buf_size((*conn).buf) != 0 {
        return eIO_Success;
    }

    /* call current connector's "WAIT" method */
    if timeout == kDefaultTimeout {
        timeout = (*conn).meta.default_timeout;
    }
    status = match (*conn).meta.wait {
        Some(wait) => wait((*conn).meta.c_wait, event, timeout),
        None => eIO_NotSupported,
    };

    if status != eIO_Success {
        let level = match status {
            eIO_Timeout => {
                if timeout.is_null() {
                    eLOG_Critical
                } else if (*timeout).sec | (*timeout).usec != 0 {
                    eLOG_Trace
                } else {
                    return status;
                }
            }
            eIO_Closed => {
                if event == eIO_Read {
                    eLOG_Trace
                } else {
                    eLOG_Error
                }
            }
            eIO_Interrupt => eLOG_Warning,
            _ => eLOG_Error,
        };
        let (subcode, msg) = if event != eIO_Read { (15, "Write event failed") } else { (14, "Read event failed") };
        conn_log(conn, subcode, "Wait", level, msg, status, timeout);
    }
    status
}

unsafe fn s_conn_write(conn: CONN, data: *const c_void, size: usize, n_written: *mut usize) -> EIO_Status {
    let mut timeout;
    let mut status;

    loop {
        timeout = null();
        status = x_callback(conn, eCONN_OnWrite, 0);
        if status != eIO_Success {
            break;
        }

        /* call current connector's "WRITE" method */
        let Some(writefunc) = (*conn).meta.write else {
            status = eIO_NotSupported;
            conn_log(conn, 16, "Write", eLOG_Critical, "Cannot write data", status, timeout);
            return status;
        };
        timeout = if (*conn).w_timeout == kDefaultTimeout { (*conn).meta.default_timeout } else { (*conn).w_timeout };
        status = writefunc((*conn).meta.c_write, data, size, n_written, timeout);
        (*conn).w_status = status;

        if *n_written != 0 {
            (*conn).w_pos += *n_written as u64;
            (*conn).flags &= !fCONN_Flush;
            break;
        }
        if size == 0 || status != eIO_Timeout {
            break;
        }

        status = x_callback(conn, eCONN_OnTimeout, eIO_Write);
        if status != eIO_Success {
            break;
        }
    }

    if status != eIO_Success && *n_written == 0 && size != 0 {
        let level = if status != eIO_Timeout || (*conn).w_timeout == kDefaultTimeout {
            eLOG_Error
        } else if timeout.is_null() || (*timeout).sec | (*timeout).usec != 0 {
            eLOG_Warning
        } else {
            eLOG_Trace
        };
        conn_log(conn, 17, "Write", level, "Unable to write data", status, timeout);
    }
    status
}

unsafe fn s_conn_write_persist(conn: CONN, data: *const c_void, size: usize, n_written: *mut usize) -> EIO_Status {
    let mut status;

    loop {
        let mut x_written = 0;
        status = s_conn_write(conn, data.cast::<c_char>().add(*n_written).cast(), size - *n_written, &mut x_written);
        *n_written += x_written;
        if size == 0 {
            break;
        }
        if *n_written == size {
            return if (*conn).flags & fCONN_Supplement != 0 { status } else { eIO_Success };
        }
        if status != eIO_Success {
            break;
        }
    }

    status
}

/// Write up to "size" bytes from the buffer "data" to the connection. Return the number of actually written bytes in "*n_written".
pub unsafe fn conn_write(conn: CONN, data: *const c_void, size: usize, n_written: *mut usize, how: EIO_WriteMethod) -> EIO_Status {
    let mut status;

    if n_written.is_null() {
        return eIO_InvalidArg;
    }
    *n_written = 0;
    if size != 0 && data.is_null() {
        return eIO_InvalidArg;
    }

    if !conn_not_null(conn, 18, "Write") {
        return eIO_InvalidArg;
    }

    /* perform open, if not opened yet */
    if (*conn).state != eCONN_Open {
        status = s_open(conn);
        if status != eIO_Success {
            return status;
        }
    }

    match how {
        eIO_WritePlain => status = s_conn_write(conn, data, size, n_written),
        eIO_WritePersist => return s_conn_write_persist(conn, data, size, n_written),
        _ => return eIO_NotSupported,
    }

    if (*conn).flags & fCONN_Supplement != 0 {
        return status;
    }
    if *n_written != 0 { eIO_Success } else { status }
}

/// Push back "size" bytes from the buffer "data" into the connection.
pub unsafe fn conn_pushback(conn: CONN, data: *const c_void, size: usize) -> EIO_Status {
    if size != 0 && data.is_null() {
        return eIO_InvalidArg;
    }

    if !conn_not_null(conn, 19, "Pushback") {
        return eIO_InvalidArg;
    }

    if (*conn).state == eCONN_Unusable {
        return eIO_InvalidArg;
    }

    if (*conn).state == eCONN_Canceled {
        return eIO_Interrupt;
    }

    if (*conn).state != eCONN_Open {
        return eIO_Closed;
    }

    if buf_pushback(&mut (*conn).buf, data, size) { eIO_Success } else { eIO_Unknown }
}

/// Explicitly flush connection from any pending data written by "CONN_Write()".
pub unsafe fn conn_flush(conn: CONN) -> EIO_Status {
    let mut status;

    if !conn_not_null(conn, 20, "Flush") {
        return eIO_InvalidArg;
    }

    /* perform open, if not opened yet */
    if (*conn).state != eCONN_Open {
        status = s_open(conn);
        if status != eIO_Success {
            return status;
        }
    }

    status = x_flush(conn, (*conn).w_timeout, true);
    if status != eIO_Success {
        /* this is only for the log message */
        let timeout = if status != eIO_Timeout {
            null()
        } else if (*conn).w_timeout == kDefaultTimeout {
            (*conn).meta.default_timeout
        } else {
            (*conn).w_timeout
        };
        conn_log(conn, 21, "Flush", if status == eIO_Timeout { eLOG_Trace } else { eLOG_Warning }, "Failed to flush", status, timeout);
    }
    status
}

/// Read or peek data from the input queue, see CONN_Read()
unsafe fn s_conn_read(conn: CONN, mut buf: *mut c_void, size: usize, n_read: *mut usize, peek: bool) -> EIO_Status {
    let mut timeout;
    let mut status;

    loop {
        timeout = null();
        let mut x_read;

        /* keep flushing pending unwritten output data, if any */
        if (*conn).flags & (fCONN_Untie | fCONN_Flush) == 0 {
            status = x_flush(conn, (*conn).r_timeout, false /* no-flush */);
            if status == eIO_Interrupt {
                break;
            }
            /* else ignore any other status here (success or error) */
        }

        /* read data from the internal peek/pushback buffer, if any */
        if size != 0 {
            x_read = if peek { buf_peek((*conn).buf, buf, size - *n_read) } else { buf_read((*conn).buf, buf, size - *n_read) };
            *n_read += x_read;
            if x_read != 0 && (*n_read == size || !peek) {
                status = eIO_Success;
                break;
            }
            buf = buf.cast::<c_char>().add(x_read).cast();
        }

        status = x_callback(conn, eCONN_OnRead, 0);
        if status != eIO_Success {
            break;
        }

        /* call current connector's "READ" method */
        let Some(readfunc) = (*conn).meta.read else {
            if *n_read == 0 {
                status = eIO_NotSupported;
                conn_log(conn, 22, "Read", eLOG_Critical, "Cannot read data", status, timeout);
            } else {
                status = eIO_Closed;
            }
            break;
        };
        timeout = if (*conn).r_timeout == kDefaultTimeout { (*conn).meta.default_timeout } else { (*conn).r_timeout };
        x_read = 0;
        status = readfunc((*conn).meta.c_read, buf, size - *n_read, &mut x_read, timeout);
        (*conn).r_status = status;

        if x_read != 0 {
            *n_read += x_read;
            (*conn).r_pos += x_read as u64;
            /* save data in the internal peek buffer */
            if (*conn).state == eCONN_Open && peek && !buf_write(&mut (*conn).buf, buf, x_read) {
                status = eIO_Unknown;
                conn_log(conn, 32, "Read", eLOG_Critical, "Cannot save peek data", eIO_Success, timeout);
                (*conn).state = eCONN_Corrupt;
            }
            break;
        }
        if size == 0 || *n_read != 0 || status != eIO_Timeout {
            break;
        }

        status = x_callback(conn, eCONN_OnTimeout, eIO_Read);
        if status != eIO_Success {
            break;
        }
    }

    if status != eIO_Success && *n_read == 0 && size != 0 && status != eIO_Closed {
        let level = if status != eIO_Timeout || (*conn).r_timeout == kDefaultTimeout {
            eLOG_Error
        } else if timeout.is_null() || (*timeout).sec | (*timeout).usec != 0 {
            eLOG_Warning
        } else {
            eLOG_Trace
        };
        conn_log(conn, 23, "Read", level, "Unable to read data", status, timeout);
    }
    status
}

/// Persistently read data from the input queue, see CONN_Read()
unsafe fn s_conn_read_persist(conn: CONN, buf: *mut c_void, size: usize, n_read: *mut usize) -> EIO_Status {
    let mut status;

    loop {
        let mut x_read = 0;
        status = s_conn_read(conn, buf.cast::<c_char>().add(*n_read).cast(), size - *n_read, &mut x_read, false);
        *n_read += x_read;
        if size == 0 {
            break;
        }
        if *n_read == size {
            return if (*conn).flags & fCONN_Supplement != 0 { status } else { eIO_Success };
        }
        if status != eIO_Success {
            break;
        }
    }

    status
}

/// Read up to "size" bytes from a connection to the buffer to pointed by "buf". Return the number of actually read bytes in "*n_read".
pub unsafe fn conn_read(conn: CONN, buf: *mut c_void, size: usize, n_read: *mut usize, how: EIO_ReadMethod) -> EIO_Status {
    let mut status;

    if n_read.is_null() {
        return eIO_InvalidArg;
    }
    *n_read = 0;
    if size != 0 && buf.is_null() {
        return eIO_InvalidArg;
    }

    if !conn_not_null(conn, 24, "Read") {
        return eIO_InvalidArg;
    }

    /* perform open, if not opened yet */
    if (*conn).state != eCONN_Open {
        status = s_open(conn);
        if status != eIO_Success {
            return if status == eIO_Closed { eIO_Unknown } else { status };
        }
    }

    /* now do read */
    match how {
        eIO_ReadPeek => status = s_conn_read(conn, buf, size, n_read, true),
        eIO_ReadPlain => status = s_conn_read(conn, buf, size, n_read, false),
        eIO_ReadPersist => return s_conn_read_persist(conn, buf, size, n_read),
        _ => return eIO_NotSupported,
    }

    if (*conn).flags & fCONN_Supplement != 0 {
        return status;
    }
    if *n_read != 0 { eIO_Success } else { status }
}

/// Obtain status of the last I/O operation.
pub unsafe fn conn_status(conn: CONN, dir: EIO_Event) -> EIO_Status {
    if !conn_not_null(conn, 26, "Status") {
        return eIO_InvalidArg;
    }

    if dir != eIO_Open && dir & !eIO_ReadWrite != 0 {
        return eIO_InvalidArg;
    }

    if (*conn).state == eCONN_Unusable {
        return eIO_InvalidArg;
    }

    if (*conn).state == eCONN_Canceled {
        return eIO_Interrupt;
    }

    if (*conn).state == eCONN_Corrupt {
        return eIO_Unknown;
    }

    if (*conn).state != eCONN_Open {
        return if dir == eIO_Read { eIO_Unknown } else { eIO_Closed };
    }

    match dir {
        eIO_ReadWrite => {
            (*conn).r_status = eIO_Success;
            (*conn).w_status = eIO_Success;
            return eIO_Success;
        }
        eIO_Open => return eIO_Success,
        eIO_Read => {
            if (*conn).r_status != eIO_Success {
                return (*conn).r_status;
            }
        }
        _ => {
            if (*conn).w_status != eIO_Success {
                return (*conn).w_status;
            }
        }
    }
    match (*conn).meta.status {
        Some(status) => status((*conn).meta.c_status, dir),
        None => eIO_Success,
    }
}

/// Close the connection and destroy all relevant internal data.
pub unsafe fn conn_close(conn: CONN) -> EIO_Status {
    if !conn_not_null(conn, 27, "Close") {
        return eIO_InvalidArg;
    }

    let status = x_reinit(conn, null_mut(), true);
    buf_destroy((*conn).buf);
    (*conn).magic = 0;
    (*conn).buf = null_mut();
    libc::free(conn.cast());
    if status == eIO_Closed { eIO_Success } else { status }
}

/// Set user callback function to be called upon an event specified by the callback type. The former callback (if any) is returned in
/// "old_cb".
pub unsafe fn conn_set_callback(conn: CONN, type_: ECONN_Callback, newcb: *const SCONN_Callback, oldcb: *mut SCONN_Callback) -> EIO_Status {
    if !conn_not_null(conn, 28, "SetCallback") {
        return eIO_InvalidArg;
    }

    let idx = x_cb2idx(type_);
    if idx >= CONN_N_CALLBACKS {
        conn_log(conn, 29, "SetCallback", eLOG_Critical, &format!("Unknown callback type #{type_}"), eIO_InvalidArg, null());
        return eIO_InvalidArg;
    }

    /* NB: oldcb and newcb may point to the same address */
    if !newcb.is_null() || !oldcb.is_null() {
        let cb = (*conn).cb[idx];
        if !newcb.is_null() {
            (*conn).cb[idx] = *newcb;
        }
        if !oldcb.is_null() {
            *oldcb = cb;
        }
    }
    eIO_Success
}

/// Get an internal SOCK handle, if the connection is SOCK-based at the lowest level.
pub unsafe fn conn_get_sock(conn: CONN, sock: *mut SOCK) -> EIO_Status {
    if sock.is_null() {
        return eIO_InvalidArg;
    }
    *sock = null_mut();

    if !conn_not_null(conn, 36, "GetSOCK") {
        return eIO_InvalidArg;
    }

    /* perform open, if not opened yet */
    if (*conn).state != eCONN_Open {
        let status = s_open(conn);
        if status != eIO_Success {
            return status;
        }
    }

    let x_conn = (*conn).meta.list;
    if !(*x_conn).meta.is_null()
        && let Some(get_type) = (*(*x_conn).meta).get_type
    {
        /* check to see if it's SOCK-based at the lowest level */
        let type_ = CStr::from_ptr(get_type((*(*x_conn).meta).c_get_type)).to_bytes();
        if type_.rsplit(|&c| c == b'/').next() == Some(g_kNcbiSockNameAbbr.to_bytes()) {
            /* HACK * HACK * HACK */
            let x_sock: *mut SOCK = (*x_conn).handle.cast();
            if !x_sock.is_null() {
                *sock = *x_sock;
                return eIO_Success;
            }
        }
    }
    eIO_Closed
}

/// Set connection flags.
pub unsafe fn conn_set_flags(conn: CONN, mut flags: TCONN_Flags) -> EIO_Status {
    if conn.is_null() {
        return eIO_InvalidArg;
    }

    flags &= !fCONN_Flush;
    flags |= (*conn).flags & fCONN_Flush;
    (*conn).flags = flags;
    eIO_Success
}

/// Get connection flags.
pub unsafe fn conn_get_flags(conn: CONN) -> TCONN_Flags {
    if !conn.is_null() { (*conn).flags & !fCONN_Flush } else { 0 }
}
