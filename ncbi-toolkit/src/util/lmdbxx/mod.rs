//! include/util/lmdbxx/lmdb++.h: the classes around the LMDB library that the database reader and writer use.
//! LMDB itself is the same C library (0.9.24) as in the original.
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use lmdb_sys::*;
use std::ffi::{CStr, CString};
use std::ptr::{null, null_mut};

pub use lmdb_sys::{MDB_APPENDDUP, MDB_CREATE, MDB_DUPFIXED, MDB_DUPSORT, MDB_INTEGERKEY, MDB_GET_CURRENT, MDB_NEXT, MDB_NEXT_DUP, MDB_NOTFOUND, MDB_SET, MDB_dbi};

/// Name of the error class; its code is LMDB's.
pub const LMDB_ERROR: &str = "lmdb::error";

fn raise(origin: &str, rc: i32) -> CException {
    let what = unsafe { CStr::from_ptr(mdb_strerror(rc)) }.to_bytes();
    CException::new(file!(), line!(), LMDB_ERROR, rc, STR!(origin, ": ", what))
}

macro_rules! LMDB_CALL {
    ($f:ident($($x:expr),*)) => {{
        let rc = $f($($x),*);
        if rc != MDB_SUCCESS as i32 {
            return Err(raise(stringify!($f), rc));
        }
    }};
}

/// Environment. Closing is left to `drop`.
pub struct env {
    handle: *mut MDB_env,
}
unsafe impl Send for env {}
unsafe impl Sync for env {}

impl env {
    pub fn create() -> Result<env, CException> {
        let mut handle = null_mut();
        unsafe { LMDB_CALL!(mdb_env_create(&mut handle)) };
        Ok(env { handle })
    }

    pub fn handle(&self) -> *mut MDB_env {
        self.handle
    }

    pub fn set_max_dbs(&self, count: MDB_dbi) -> Result<(), CException> {
        unsafe { LMDB_CALL!(mdb_env_set_maxdbs(self.handle, count)) };
        Ok(())
    }

    pub fn set_mapsize(&self, size: u64) -> Result<(), CException> {
        unsafe { LMDB_CALL!(mdb_env_set_mapsize(self.handle, size as _)) };
        Ok(())
    }

    pub fn open(&self, path: &string, flags: u32, mode: u32) -> Result<(), CException> {
        let path = CString::new(path.split(|c| *c == 0).next().unwrap()).unwrap();
        unsafe { LMDB_CALL!(mdb_env_open(self.handle, path.as_ptr(), flags, mode as _)) };
        if flags & MDB_RDONLY != 0 {
            // LMDB doesn't notice that a file was cut off until it reads there, which ends the process.
            let pages = env_info(self.handle)?.me_last_pgno as u64 + 1;
            let size = std::fs::metadata(std::path::Path::new(<std::ffi::OsStr as std::os::unix::ffi::OsStrExt>::from_bytes(path.to_bytes()))).map_or(0, |m| m.len());
            if size < pages.saturating_mul(env_stat(self.handle)?.ms_psize as u64) {
                return Err(raise("mdb_env_open", MDB_CORRUPTED));
            }
        }
        Ok(())
    }
}

/// `lmdb::env_set_mapsize`
pub fn env_set_mapsize(env: *mut MDB_env, size: usize) -> Result<(), CException> {
    unsafe { LMDB_CALL!(mdb_env_set_mapsize(env, size as _)) };
    Ok(())
}

/// `lmdb::env_stat`
pub fn env_stat(env: *mut MDB_env) -> Result<MDB_stat, CException> {
    unsafe {
        let mut stat: MDB_stat = std::mem::zeroed();
        LMDB_CALL!(mdb_env_stat(env, &mut stat));
        Ok(stat)
    }
}

/// `lmdb::env_info`
pub fn env_info(env: *mut MDB_env) -> Result<MDB_envinfo, CException> {
    unsafe {
        let mut info: MDB_envinfo = std::mem::zeroed();
        LMDB_CALL!(mdb_env_info(env, &mut info));
        Ok(info)
    }
}

impl Drop for env {
    fn drop(&mut self) {
        unsafe { mdb_env_close(self.handle) }
    }
}

/// Transaction, aborted by `drop` if it was not committed.
pub struct txn {
    handle: *mut MDB_txn,
}

impl txn {
    pub fn begin_rdonly(env: *mut MDB_env) -> Result<txn, CException> {
        let mut handle = null_mut();
        unsafe { LMDB_CALL!(mdb_txn_begin(env, null_mut(), MDB_RDONLY, &mut handle)) };
        Ok(txn { handle })
    }

    /// For writing
    pub fn begin(env: *mut MDB_env) -> Result<txn, CException> {
        let mut handle = null_mut();
        unsafe { LMDB_CALL!(mdb_txn_begin(env, null_mut(), 0, &mut handle)) };
        Ok(txn { handle })
    }

    /// `lmdb::dbi_put`: false if the entry exists.
    pub fn dbi_put(&self, dbi: MDB_dbi, key: &[u8], val: &[u8], flags: u32) -> Result<bool, CException> {
        let mut k = MDB_val { mv_size: key.len() as _, mv_data: key.as_ptr() as *mut _ };
        let mut v = MDB_val { mv_size: val.len() as _, mv_data: val.as_ptr() as *mut _ };
        let rc = unsafe { mdb_put(self.handle, dbi, &mut k, &mut v, flags) };
        if rc != MDB_SUCCESS as i32 && rc != MDB_KEYEXIST {
            return Err(raise("mdb_put", rc));
        }
        Ok(rc == MDB_SUCCESS as i32)
    }

    pub fn commit(mut self) -> Result<(), CException> {
        let handle = std::mem::replace(&mut self.handle, null_mut());
        unsafe { LMDB_CALL!(mdb_txn_commit(handle)) };
        Ok(())
    }

    /// `lmdb::dbi::open(txn, name, flags).handle()`
    pub fn dbi_open(&self, name: &str, flags: u32) -> Result<MDB_dbi, CException> {
        let name = CString::new(name).unwrap();
        let mut dbi = 0;
        unsafe { LMDB_CALL!(mdb_dbi_open(self.handle, name.as_ptr(), flags, &mut dbi)) };
        Ok(dbi)
    }

    /// Number of entries of a table, from `lmdb::dbi_stat`.
    pub fn dbi_entries(&self, dbi: MDB_dbi) -> Result<usize, CException> {
        unsafe {
            let mut stat: MDB_stat = std::mem::zeroed();
            LMDB_CALL!(mdb_stat(self.handle, dbi, &mut stat));
            Ok(stat.ms_entries as usize)
        }
    }
}

impl Drop for txn {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe { mdb_txn_abort(self.handle) }
        }
    }
}

/// Cursor. What it returns points into the mapped file and lives as long as the transaction.
pub struct cursor<'a> {
    handle: *mut MDB_cursor,
    _txn: &'a txn,
}

impl<'a> cursor<'a> {
    pub fn open(txn: &'a txn, dbi: MDB_dbi) -> Result<cursor<'a>, CException> {
        let mut handle = null_mut();
        unsafe { LMDB_CALL!(mdb_cursor_open(txn.handle, dbi, &mut handle)) };
        Ok(cursor { handle, _txn: txn })
    }

    /// `cursor.get(key, op)`: false if there is no such entry.
    pub fn find(&self, key: &[u8], op: MDB_cursor_op) -> Result<bool, CException> {
        let mut k = MDB_val { mv_size: key.len() as _, mv_data: key.as_ptr() as *mut _ };
        let rc = unsafe { mdb_cursor_get(self.handle, &mut k, null_mut(), op) };
        if rc != MDB_SUCCESS as i32 && rc != MDB_NOTFOUND {
            return Err(raise("mdb_cursor_get", rc));
        }
        Ok(rc == MDB_SUCCESS as i32)
    }

    /// `cursor.get(key, val, op)`: none if there is no such entry.
    pub fn get(&self, op: MDB_cursor_op) -> Result<Option<(&'a [u8], &'a [u8])>, CException> {
        let mut k = MDB_val { mv_size: 0, mv_data: null::<u8>() as *mut _ };
        let mut v = MDB_val { mv_size: 0, mv_data: null::<u8>() as *mut _ };
        let rc = unsafe { mdb_cursor_get(self.handle, &mut k, &mut v, op) };
        if rc != MDB_SUCCESS as i32 && rc != MDB_NOTFOUND {
            return Err(raise("mdb_cursor_get", rc));
        }
        if rc == MDB_NOTFOUND {
            return Ok(None);
        }
        unsafe fn bytes<'a>(v: &MDB_val) -> &'a [u8] {
            if v.mv_data.is_null() { &[] } else { unsafe { std::slice::from_raw_parts(v.mv_data as *const u8, v.mv_size as usize) } }
        }
        Ok(Some(unsafe { (bytes(&k), bytes(&v)) }))
    }
}

impl Drop for cursor<'_> {
    fn drop(&mut self) {
        unsafe { mdb_cursor_close(self.handle) }
    }
}
