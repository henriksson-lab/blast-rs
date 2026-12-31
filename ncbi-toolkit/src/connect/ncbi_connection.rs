//! connect/ncbi_connection: Generic API to open and handle connection to an abstract I/O service. Several methods can be used to establish
//! the connection, and each of them yields in a simple handle(of type "CONN") that contains a handle(of type "CONNECTOR") to a data and
//! methods implementing the generic connection I/O operations.
//!
//! Left out, as nothing calls them: `CONN_GetPosition()`, `CONN_ReadLine()`, `CONN_Pushback()`, `CONN_ReInit()`, the user data, and
//! `CONN_SetCallback()` with everything that calls the callbacks.
use super::ncbi_buffer::*;
use super::ncbi_connector::*;
use super::ncbi_core::*;
use super::ncbi_priv::*;
use super::ncbi_types::*;
use crate::CORE_LOG_X;
use crate::corelib::string;

/// `g_NcbiDefConnTimeout`: DEF_CONN_TIMEOUT
pub const g_NcbiDefConnTimeout: STimeout = STimeout { sec: 30, usec: 0 };

pub type TCONN_Flags = u32;
/// do not call flush method prior to every read
pub const fCONN_Untie: TCONN_Flags = 1;
/// supplement I/O with extended return codes
pub const fCONN_Supplement: TCONN_Flags = 64;
/* Private flags, MUST NOT cross with ECONN_Flags defined in the header */
/// auto-flush was successful
const fCONN_Flush: TCONN_Flags = 1024;

/// Connection state
#[derive(Clone, Copy, PartialEq)]
enum ECONN_State {
    /// "Open" can be attempted
    eCONN_Closed,
    /// operational state (I/O allowed)
    eCONN_Open,
    /// non-operational (I/O not allowed)
    eCONN_Bad,
}
use ECONN_State::*;

/// Connection internal data.
pub struct SConnection<'a> {
    connector: CONNECTOR<'a>,

    /// connection state
    state: ECONN_State,
    /// connection flags
    flags: TCONN_Flags,
    /// I/O status of last read
    r_status: EIO_Status,
    /// I/O status of last write
    w_status: EIO_Status,

    /// storage for peek data
    buf: BUF,

    /// timeout on open
    o_timeout: TTimeout,
    /// timeout on read
    r_timeout: TTimeout,
    /// timeout on write
    w_timeout: TTimeout,
    /// timeout on close
    c_timeout: TTimeout,
}

/// Connection handle
pub type CONN<'a> = Box<SConnection<'a>>;

/// `CONN_LOG_EX()`: standard logging message
#[track_caller]
fn conn_log(conn: &SConnection, subcode: i32, func_name: &str, level: ELOG_Level, message: &str, status: EIO_Status, timeout: Option<STimeout>) {
    let mut ststr = if status != eIO_Success { io_status_str(status).to_string() } else { String::new() };
    if status == eIO_Timeout
        && let Some(timeout) = timeout
    {
        ststr += &timeout.text();
    }
    let mut ctype = conn.connector.get_type();
    if ctype.is_empty() {
        ctype = b"UNDEF".to_vec();
    }
    let descr = conn.connector.descr().unwrap_or_default();
    let sep = if descr.is_empty() { "" } else { "; " };
    let colon = if ststr.is_empty() { "" } else { ": " };
    CORE_LOG_X!(Connect_Conn, subcode, level, "[CONN_", func_name, "(", ctype, sep, descr, ")]  ", message, colon, ststr);
}

/// How a timeout is reported for reading and writing
fn x_timeout_level(status: EIO_Status, set: TTimeout, timeout: Option<STimeout>) -> ELOG_Level {
    if status != eIO_Timeout || set == kDefaultTimeout {
        eLOG_Error
    } else if !is_zero(timeout) {
        eLOG_Warning
    } else {
        eLOG_Trace
    }
}

fn x_flush(conn: &mut SConnection, timeout: TTimeout, isflush: bool) -> EIO_Status {
    /* call current connector's "FLUSH" method */
    let timeout = timeout.or(conn.connector.default_timeout());
    if let Some(status) = conn.connector.flush(timeout) {
        if isflush {
            conn.w_status = status;
        }
        if status != eIO_Success {
            return status;
        }
    }
    conn.flags |= fCONN_Flush;
    eIO_Success
}

fn s_open(conn: &mut SConnection) -> EIO_Status {
    if conn.state == eCONN_Bad {
        return eIO_Closed;
    }

    /* call current connector's "OPEN" method */
    let timeout = conn.o_timeout.or(conn.connector.default_timeout());
    let status = conn.connector.open(timeout);
    if status == eIO_Success {
        conn.flags |= fCONN_Flush;
        conn.r_status = eIO_Success;
        conn.w_status = eIO_Success;
        conn.state = eCONN_Open;
    } else {
        conn_log(conn, 5, "Open", eLOG_Error, "Failed to open connection", status, timeout);
        conn.state = eCONN_Bad;
    }
    status
}

/// Perform open, if not opened yet
pub fn conn_open(conn: &mut SConnection) -> EIO_Status {
    if conn.state != eCONN_Open { s_open(conn) } else { eIO_Success }
}

/// Create all data necessary to establish a new connection (merely bind it to the specified CONNECTOR).
pub fn conn_create_ex(connector: CONNECTOR, flags: TCONN_Flags) -> CONN {
    Box::new(SConnection {
        connector,
        flags: flags & !fCONN_Flush,
        state: eCONN_Closed,
        r_status: eIO_Success,
        w_status: eIO_Success,
        buf: BUF::default(),
        o_timeout: kDefaultTimeout,
        r_timeout: kDefaultTimeout,
        w_timeout: kDefaultTimeout,
        c_timeout: kDefaultTimeout,
    })
}

/// Same as CONN_CreateEx() called with 0 in the "flags" parameter
pub fn conn_create(connector: CONNECTOR) -> CONN {
    conn_create_ex(connector, 0)
}

/// Get verbal representation of connection type as a character string.
pub fn conn_get_type(conn: &SConnection) -> string {
    conn.connector.get_type()
}

/// Return a human-readable description of the connection
pub fn conn_description(conn: &SConnection) -> Option<string> {
    conn.connector.descr()
}

/// Retrieve current timeout.
pub fn conn_get_timeout(conn: &SConnection, event: EIO_Event) -> TTimeout {
    match event {
        eIO_Open => conn.o_timeout,
        eIO_Read => conn.r_timeout,
        eIO_Write => conn.w_timeout,
        eIO_Close => conn.c_timeout,
        _ => {
            conn_log(conn, 12, "GetTimeout", eLOG_Error, &format!("Unknown event #{event}"), eIO_Success, None);
            kInfiniteTimeout
        }
    }
}

/// The timeout for reading, where the default one is that of the connector
pub fn conn_get_read_timeout(conn: &SConnection) -> Option<STimeout> {
    conn.r_timeout.or(conn.connector.default_timeout())
}

/// Specify timeout for the connection I/O, including "Connect" (aka "Open") and "Close".
pub fn conn_set_timeout(conn: &mut SConnection, event: EIO_Event, timeout: impl Into<TTimeout>) -> EIO_Status {
    let timeout = timeout.into();
    match event {
        eIO_Open => conn.o_timeout = timeout,
        eIO_Read => conn.r_timeout = timeout,
        eIO_ReadWrite => {
            conn.r_timeout = timeout;
            conn.w_timeout = timeout;
        }
        eIO_Write => conn.w_timeout = timeout,
        eIO_Close => conn.c_timeout = timeout,
        _ => {
            conn_log(conn, 9, "SetTimeout", eLOG_Error, &format!("Unknown event #{event}"), eIO_InvalidArg, None);
            return eIO_InvalidArg;
        }
    }
    eIO_Success
}

/// Block on the connection until it becomes available for either reading or writing (depending on "event"), or until the timeout expires,
/// or until any error.
pub fn conn_wait(conn: &mut SConnection, event: EIO_Event, timeout: impl Into<TTimeout>) -> EIO_Status {
    if event != eIO_Read && event != eIO_Write {
        return eIO_InvalidArg;
    }

    let mut status = conn_open(conn);
    if status != eIO_Success {
        return status;
    }

    /* check if there is a PEEK'ed data in the input */
    if event == eIO_Read && buf_size(&conn.buf) != 0 {
        return eIO_Success;
    }

    /* call current connector's "WAIT" method */
    let timeout = timeout.into().or(conn.connector.default_timeout());
    status = conn.connector.wait(event, timeout);

    if status != eIO_Success {
        let level = match (status, timeout) {
            (eIO_Timeout, None) => eLOG_Critical,
            (eIO_Timeout, Some(timeout)) if !timeout.is_zero() => eLOG_Trace,
            (eIO_Timeout, _) => return status,
            (eIO_Closed, _) if event == eIO_Read => eLOG_Trace,
            (eIO_Interrupt, _) => eLOG_Warning,
            _ => eLOG_Error,
        };
        let (subcode, msg) = if event != eIO_Read { (15, "Write event failed") } else { (14, "Read event failed") };
        conn_log(conn, subcode, "Wait", level, msg, status, timeout);
    }
    status
}

fn s_conn_write(conn: &mut SConnection, data: &[u8], n_written: &mut usize) -> EIO_Status {
    /* call current connector's "WRITE" method */
    let timeout = conn.w_timeout.or(conn.connector.default_timeout());
    let status = conn.connector.write(data, n_written, timeout);
    conn.w_status = status;

    if *n_written != 0 {
        conn.flags &= !fCONN_Flush;
    } else if status != eIO_Success && !data.is_empty() {
        conn_log(conn, 17, "Write", x_timeout_level(status, conn.w_timeout, timeout), "Unable to write data", status, timeout);
    }
    status
}

fn s_conn_write_persist(conn: &mut SConnection, data: &[u8], n_written: &mut usize) -> EIO_Status {
    let mut status;

    loop {
        let mut x_written = 0;
        status = s_conn_write(conn, &data[*n_written..], &mut x_written);
        *n_written += x_written;
        if data.is_empty() {
            break;
        }
        if *n_written == data.len() {
            return if conn.flags & fCONN_Supplement != 0 { status } else { eIO_Success };
        }
        if status != eIO_Success {
            break;
        }
    }

    status
}

/// Write up to "size" bytes from the buffer "data" to the connection. Return the number of actually written bytes in "*n_written".
pub fn conn_write(conn: &mut SConnection, data: &[u8], n_written: &mut usize, how: EIO_WriteMethod) -> EIO_Status {
    *n_written = 0;

    let mut status = conn_open(conn);
    if status != eIO_Success {
        return status;
    }

    match how {
        eIO_WritePlain => status = s_conn_write(conn, data, n_written),
        eIO_WritePersist => return s_conn_write_persist(conn, data, n_written),
        _ => return eIO_NotSupported,
    }

    if conn.flags & fCONN_Supplement != 0 {
        return status;
    }
    if *n_written != 0 { eIO_Success } else { status }
}

/// Explicitly flush connection from any pending data written by "CONN_Write()".
pub fn conn_flush(conn: &mut SConnection) -> EIO_Status {
    let mut status = conn_open(conn);
    if status != eIO_Success {
        return status;
    }

    status = x_flush(conn, conn.w_timeout, true);
    if status != eIO_Success {
        /* this is only for the log message */
        let timeout = conn.w_timeout.or(conn.connector.default_timeout());
        conn_log(conn, 21, "Flush", if status == eIO_Timeout { eLOG_Trace } else { eLOG_Warning }, "Failed to flush", status, timeout);
    }
    status
}

/// Read or peek data from the input queue, see CONN_Read()
fn s_conn_read(conn: &mut SConnection, buf: &mut [u8], n_read: &mut usize, peek: bool) -> EIO_Status {
    let size = buf.len();

    /* keep flushing pending unwritten output data, if any */
    if conn.flags & (fCONN_Untie | fCONN_Flush) == 0 && x_flush(conn, conn.r_timeout, false /* no-flush */) == eIO_Interrupt {
        if size != 0 {
            conn_log(conn, 23, "Read", eLOG_Error, "Unable to read data", eIO_Interrupt, None);
        }
        return eIO_Interrupt;
        /* else ignore any other status here (success or error) */
    }

    /* read data from the internal peek buffer, if any */
    if size != 0 {
        *n_read = if peek { buf_peek(&conn.buf, buf) } else { buf_read(&mut conn.buf, buf) };
        if *n_read != 0 && (*n_read == size || !peek) {
            return eIO_Success;
        }
    }

    /* call current connector's "READ" method */
    let timeout = conn.r_timeout.or(conn.connector.default_timeout());
    let mut x_read = 0;
    let status = conn.connector.read(&mut buf[*n_read..], &mut x_read, timeout);
    conn.r_status = status;

    if x_read != 0 {
        *n_read += x_read;
        /* save data in the internal peek buffer */
        if peek {
            buf_write(&mut conn.buf, &buf[*n_read - x_read..*n_read]);
        }
    } else if status != eIO_Success && *n_read == 0 && size != 0 && status != eIO_Closed {
        conn_log(conn, 23, "Read", x_timeout_level(status, conn.r_timeout, timeout), "Unable to read data", status, timeout);
    }
    status
}

/// Persistently read data from the input queue, see CONN_Read()
fn s_conn_read_persist(conn: &mut SConnection, buf: &mut [u8], n_read: &mut usize) -> EIO_Status {
    let mut status;

    loop {
        let mut x_read = 0;
        status = s_conn_read(conn, &mut buf[*n_read..], &mut x_read, false);
        *n_read += x_read;
        if buf.is_empty() {
            break;
        }
        if *n_read == buf.len() {
            return if conn.flags & fCONN_Supplement != 0 { status } else { eIO_Success };
        }
        if status != eIO_Success {
            break;
        }
    }

    status
}

/// Read up to "size" bytes from a connection to the buffer to pointed by "buf". Return the number of actually read bytes in "*n_read".
pub fn conn_read(conn: &mut SConnection, buf: &mut [u8], n_read: &mut usize, how: EIO_ReadMethod) -> EIO_Status {
    *n_read = 0;

    let mut status = conn_open(conn);
    if status != eIO_Success {
        return if status == eIO_Closed { eIO_Unknown } else { status };
    }

    /* now do read */
    match how {
        eIO_ReadPeek => status = s_conn_read(conn, buf, n_read, true),
        eIO_ReadPlain => status = s_conn_read(conn, buf, n_read, false),
        eIO_ReadPersist => return s_conn_read_persist(conn, buf, n_read),
        _ => return eIO_NotSupported,
    }

    if conn.flags & fCONN_Supplement != 0 {
        return status;
    }
    if *n_read != 0 { eIO_Success } else { status }
}

/// Obtain status of the last I/O operation.
pub fn conn_status(conn: &mut SConnection, dir: EIO_Event) -> EIO_Status {
    if dir != eIO_Open && dir & !eIO_ReadWrite != 0 {
        return eIO_InvalidArg;
    }

    if conn.state != eCONN_Open {
        return if dir == eIO_Read { eIO_Unknown } else { eIO_Closed };
    }

    match dir {
        eIO_ReadWrite => {
            conn.r_status = eIO_Success;
            conn.w_status = eIO_Success;
            return eIO_Success;
        }
        eIO_Open => return eIO_Success,
        eIO_Read => {
            if conn.r_status != eIO_Success {
                return conn.r_status;
            }
        }
        _ => {
            if conn.w_status != eIO_Success {
                return conn.w_status;
            }
        }
    }
    conn.connector.status(dir)
}

/// Close the connection and destroy all relevant internal data.
pub fn conn_close(mut conn: CONN) -> EIO_Status {
    let mut status = eIO_Success;

    if conn.state == eCONN_Open {
        /* flush connection first, if not flushed */
        if conn.flags & fCONN_Flush == 0 {
            let c_timeout = conn.c_timeout;
            x_flush(&mut conn, c_timeout, false /* no-flush */);
        }

        /* call current connector's "CLOSE" method */
        let timeout = conn.c_timeout.or(conn.connector.default_timeout());
        status = conn.connector.close(timeout);
        if status != eIO_Success && status != eIO_Closed {
            conn_log(&conn, 3, "Close", eLOG_Warning, "Connection failed to close properly", status, timeout);
        }
    }
    if status == eIO_Closed { eIO_Success } else { status }
}
