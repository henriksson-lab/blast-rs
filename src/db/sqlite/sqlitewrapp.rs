//! db/sqlite/sqlitewrapp: the read-only part of NCBI's wrapper around SQLite, which is the same C library here.
//!
//! The original keeps a pool of connection handles for its threads. BLAST uses a connection in one
//! thread and one statement at a time, so here a connection has one handle.
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use libsqlite3_sys::*;
use std::ffi::{CStr, CString};
use std::ptr::{null, null_mut};

pub struct CSQLITE_Exception;
impl CSQLITE_Exception {
    pub const eUnknown: i32 = 0;
    pub const eWrongFlags: i32 = 1;
    pub const eDBOpen: i32 = 2;
    pub const eStmtPrepare: i32 = 3;
    pub const eStmtFinalize: i32 = 4;
    pub const eStmtBind: i32 = 5;
    pub const eStmtStep: i32 = 6;
    pub const eStmtReset: i32 = 7;
    pub const eConstraint: i32 = 12;
}

const kSQLITE_DefPageSize: i32 = 32768;

unsafe fn s_process_error_code(handle: *mut sqlite3, sqlite3_code: i32, ex_code: i32) -> Result<i32, CException> {
    let throw = |code: i32, msg: &str| {
        let errmsg = CStr::from_ptr(sqlite3_errmsg(handle)).to_bytes();
        let errcode = sqlite3_errcode(handle).to_string();
        Err(CException::new(file!(), line!(), "CSQLITE_Exception", code, STR!(msg, ": [", errcode, "] ", errmsg)))
    };
    match sqlite3_code {
        SQLITE_OK | SQLITE_DONE | SQLITE_ROW => {}
        SQLITE_BUSY => std::thread::sleep(std::time::Duration::from_millis(1)),
        SQLITE_CONSTRAINT => return throw(CSQLITE_Exception::eConstraint, "Constraint violation in statement"),
        _ => return throw(ex_code, "Error from sqlite3"),
    }
    Ok(sqlite3_code)
}

/// `SQLITE_SAFE_CALL_EX`: repeats the call while the database is busy.
macro_rules! SQLITE_SAFE_CALL_EX {
    ($call:expr, $handle:expr, $ex_type:ident, $err_msg:expr, $retry:expr) => {
        loop {
            let sql_ret = $call;
            match s_process_error_code($handle, sql_ret, CSQLITE_Exception::$ex_type) {
                Ok(SQLITE_BUSY) => $retry,
                Ok(sql_ret) => break sql_ret,
                Err(ex) => {
                    // NCBI_RETHROW_SAME
                    let mut e = CException::new(file!(), line!(), ex.class, ex.m_err_code, $err_msg);
                    e.m_predecessor = Some(Box::new(ex));
                    return Err(e);
                }
            }
        }
    };
}

/// Connection to a database file, opened as `CTaxonomy4BlastSQLite` asks for it: external
/// multi-threading, no vacuuming, journal or synchronisation, temporary tables in memory, read-only.
pub struct CSQLITE_Connection {
    m_file_name: string,
    m_handle: *mut sqlite3,
}
unsafe impl Send for CSQLITE_Connection {}

impl CSQLITE_Connection {
    pub fn new(file_name: &string) -> Result<Self, CException> {
        // CSQLITE_Global::Initialize() is called by the original's users that want no memory statistics.
        let mut result = null_mut();
        let c_name = CString::new(file_name.split(|c| *c == 0).next().unwrap()).unwrap();
        // Taking ownership first closes the handle on errors.
        let mut conn = CSQLITE_Connection { m_file_name: file_name.clone(), m_handle: null_mut() };
        unsafe {
            SQLITE_SAFE_CALL_EX!(
                {
                    let r = sqlite3_open_v2(c_name.as_ptr(), &mut result, SQLITE_OPEN_READONLY | SQLITE_OPEN_NOMUTEX, null());
                    conn.m_handle = result;
                    r
                },
                conn.m_handle,
                eDBOpen,
                STR!("Error opening database '", conn.m_file_name, "'"),
                ()
            );
        }
        conn.setup_new_connection()?;
        Ok(conn)
    }

    fn x_execute_sql(&self, sql: &[u8]) -> Result<(), CException> {
        CSQLITE_Statement::new(self, sql)?.execute()
    }

    fn setup_new_connection(&self) -> Result<(), CException> {
        unsafe { sqlite3_extended_result_codes(self.m_handle, 1) };
        self.x_execute_sql(b"PRAGMA read_uncommitted = 1")?;
        self.x_execute_sql(b"PRAGMA count_changes = 0")?;
        self.x_execute_sql(b"PRAGMA legacy_file_format = OFF")?;
        self.x_execute_sql(&STR!("PRAGMA page_size = ", kSQLITE_DefPageSize.to_string()))?;
        self.x_execute_sql(b"PRAGMA temp_store = MEMORY")?;
        self.x_execute_sql(b"PRAGMA journal_mode = OFF")?;
        self.x_execute_sql(b"PRAGMA synchronous = OFF")?;
        self.x_execute_sql(b"PRAGMA auto_vacuum = NONE")
    }
}

impl Drop for CSQLITE_Connection {
    fn drop(&mut self) {
        if !self.m_handle.is_null() {
            unsafe { sqlite3_close(self.m_handle) };
        }
    }
}

/// Prepared statement. It must not outlive its connection.
pub struct CSQLITE_Statement {
    m_conn_handle: *mut sqlite3,
    m_stmt_handle: *mut sqlite3_stmt,
}
unsafe impl Send for CSQLITE_Statement {}

impl CSQLITE_Statement {
    pub fn new(conn: &CSQLITE_Connection, sql: &[u8]) -> Result<Self, CException> {
        let mut s = CSQLITE_Statement { m_conn_handle: conn.m_handle, m_stmt_handle: null_mut() };
        unsafe {
            SQLITE_SAFE_CALL_EX!(
                sqlite3_prepare_v2(s.m_conn_handle, sql.as_ptr() as *const _, sql.len() as i32, &mut s.m_stmt_handle, null_mut()),
                s.m_conn_handle,
                eStmtPrepare,
                STR!("Error preparing statement for \"", sql, "\""),
                ()
            );
        }
        Ok(s)
    }

    pub fn bind_int(&mut self, index: i32, val: i32) -> Result<(), CException> {
        unsafe {
            SQLITE_SAFE_CALL_EX!(
                sqlite3_bind_int(self.m_stmt_handle, index, val),
                self.m_conn_handle,
                eStmtBind,
                STR!("Error binding int parameter N ", index.to_string()),
                ()
            );
        }
        Ok(())
    }

    pub fn bind_string(&mut self, index: i32, val: &[u8]) -> Result<(), CException> {
        unsafe {
            SQLITE_SAFE_CALL_EX!(
                sqlite3_bind_text(self.m_stmt_handle, index, val.as_ptr() as *const _, val.len() as i32, SQLITE_TRANSIENT()),
                self.m_conn_handle,
                eStmtBind,
                STR!("Error binding string parameter N ", index.to_string()),
                ()
            );
        }
        Ok(())
    }

    /// Steps through all results without looking at them.
    pub fn execute(&mut self) -> Result<(), CException> {
        while self.step()? {}
        Ok(())
    }

    /// Step to the next row; false when there are no more. The next step after that starts anew.
    pub fn step(&mut self) -> Result<bool, CException> {
        unsafe {
            let sql_ret = SQLITE_SAFE_CALL_EX!(
                sqlite3_step(self.m_stmt_handle),
                self.m_conn_handle,
                eStmtStep,
                b"Error stepping through statement results".to_vec(),
                {
                    sqlite3_reset(self.m_stmt_handle);
                }
            );
            Ok(sql_ret == SQLITE_ROW)
        }
    }

    pub fn reset(&mut self) -> Result<(), CException> {
        unsafe {
            SQLITE_SAFE_CALL_EX!(sqlite3_reset(self.m_stmt_handle), self.m_conn_handle, eStmtStep, b"Error reseting statement".to_vec(), ());
        }
        Ok(())
    }

    pub fn clear_bindings(&mut self) -> Result<(), CException> {
        unsafe {
            SQLITE_SAFE_CALL_EX!(sqlite3_clear_bindings(self.m_stmt_handle), self.m_conn_handle, eStmtStep, b"Error clearing bindings".to_vec(), ());
        }
        Ok(())
    }

    pub fn get_int(&self, col_ind: i32) -> i32 {
        unsafe { sqlite3_column_int(self.m_stmt_handle, col_ind) }
    }
}

impl Drop for CSQLITE_Statement {
    fn drop(&mut self) {
        unsafe { sqlite3_finalize(self.m_stmt_handle) };
    }
}
