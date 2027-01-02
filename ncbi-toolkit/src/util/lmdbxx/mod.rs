//! include/util/lmdbxx/lmdb++.h: the classes around the LMDB library that the database reader and writer use.
//! LMDB itself is a translation of the C library to Rust, `rlmdb`, which reads and writes the same files.
use crate::c_compat::path_of_bytes;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use rlmdb::{CursorOp, EnvironmentBuilder, MdbError, RoCursor, RoTxn, RwTxn, Transaction};
use std::sync::Arc;

pub use rlmdb::{DatabaseFlags, Dbi as MDB_dbi, Environment as MDB_env, EnvironmentFlags, WriteFlags};
pub const MDB_GET_CURRENT: CursorOp = CursorOp::GetCurrent;
pub const MDB_NEXT: CursorOp = CursorOp::Next;
pub const MDB_NEXT_DUP: CursorOp = CursorOp::NextDup;
pub use rlmdb::consts::MDB_NOTFOUND;

/// Name of the error class; its code is LMDB's.
pub const LMDB_ERROR: &str = "lmdb::error";

/// `origin` is the function of the C library.
fn raise(origin: &str, e: rlmdb::Error) -> CException {
    let rc = e.to_err_code();
    CException::new(file!(), line!(), LMDB_ERROR, rc, STR!(origin, ": ", rlmdb::strerror(rc)))
}

/// Environment. Closing is left to `drop`, when nobody uses it any more.
pub struct env {
    builder: EnvironmentBuilder,
    /// once it is open
    handle: Option<Arc<MDB_env>>,
}

impl env {
    pub fn create() -> env {
        env { builder: MDB_env::builder(), handle: None }
    }

    pub fn handle(&self) -> Arc<MDB_env> {
        self.handle.clone().expect("the environment is open")
    }

    pub fn set_max_dbs(&mut self, count: u32) {
        self.builder.max_dbs(count);
    }

    /// Before it is opened; later see `env_set_mapsize`
    pub fn set_mapsize(&mut self, size: u64) {
        self.builder.map_size(size as usize);
    }

    pub fn open(&mut self, path: &string, flags: EnvironmentFlags, mode: u32) -> Result<(), CException> {
        let path = path_of_bytes(path.split(|c| *c == 0).next().unwrap());
        let handle = self.builder.flags(flags).open_with_permissions(&path, mode).map_err(|e| raise("mdb_env_open", e))?;
        if flags.contains(EnvironmentFlags::READ_ONLY) {
            // A file that was cut off is otherwise noticed only where it is read.
            let pages = env_info(&handle)?.last_pgno as u64 + 1;
            let size = std::fs::metadata(&path).map_or(0, |m| m.len());
            if size < pages.saturating_mul(env_stat(&handle)?.page_size as u64) {
                return Err(raise("mdb_env_open", MdbError::Corrupted.into()));
            }
        }
        self.handle = Some(Arc::new(handle));
        Ok(())
    }
}

/// `lmdb::env_set_mapsize`
pub fn env_set_mapsize(env: &MDB_env, size: usize) -> Result<(), CException> {
    env.set_map_size(size).map_err(|e| raise("mdb_env_set_mapsize", e))
}

/// `lmdb::env_stat`
pub fn env_stat(env: &MDB_env) -> Result<rlmdb::Stat, CException> {
    env.stat().map_err(|e| raise("mdb_env_stat", e))
}

/// `lmdb::env_info`
pub fn env_info(env: &MDB_env) -> Result<rlmdb::Info, CException> {
    env.info().map_err(|e| raise("mdb_env_info", e))
}

/// Transaction for reading or writing, aborted by `drop` if it was not committed.
pub struct txn<T> {
    handle: T,
}

impl<'a> txn<RoTxn<'a>> {
    pub fn begin_rdonly(env: &'a MDB_env) -> Result<Self, CException> {
        Ok(txn { handle: env.begin_ro_txn().map_err(|e| raise("mdb_txn_begin", e))? })
    }

    /// `lmdb::dbi::open(txn, name).handle()`
    pub fn dbi_open(&self, name: &str) -> Result<MDB_dbi, CException> {
        self.handle.open_db(Some(name)).map_err(|e| raise("mdb_dbi_open", e))
    }

    /// Number of entries of a table, from `lmdb::dbi_stat`.
    pub fn dbi_entries(&self, dbi: MDB_dbi) -> Result<usize, CException> {
        Ok(self.handle.stat(dbi).map_err(|e| raise("mdb_stat", e))?.entries)
    }

    pub fn commit(self) -> Result<(), CException> {
        self.handle.commit().map_err(|e| raise("mdb_txn_commit", e))
    }
}

impl<'a> txn<RwTxn<'a>> {
    /// For writing
    pub fn begin(env: &'a MDB_env) -> Result<Self, CException> {
        Ok(txn { handle: env.begin_rw_txn().map_err(|e| raise("mdb_txn_begin", e))? })
    }

    /// `lmdb::dbi::open(txn, name, flags).handle()`
    pub fn dbi_open(&mut self, name: &str, flags: DatabaseFlags) -> Result<MDB_dbi, CException> {
        self.handle.create_db(Some(name), flags).map_err(|e| raise("mdb_dbi_open", e))
    }

    /// `lmdb::dbi_put`: false if the entry exists.
    pub fn dbi_put(&mut self, dbi: MDB_dbi, key: &[u8], val: &[u8], flags: WriteFlags) -> Result<bool, CException> {
        match self.handle.put(dbi, key, val, flags) {
            Ok(()) => Ok(true),
            Err(rlmdb::Error::Mdb(MdbError::KeyExist)) => Ok(false),
            Err(e) => Err(raise("mdb_put", e)),
        }
    }

    pub fn commit(self) -> Result<(), CException> {
        self.handle.commit().map_err(|e| raise("mdb_txn_commit", e))
    }
}

/// Cursor. What it returns is in the mapped file, and lives as long as the transaction.
pub struct cursor<'a> {
    handle: RoCursor<'a>,
}

impl<'a> cursor<'a> {
    pub fn open(txn: &'a txn<RoTxn<'_>>, dbi: MDB_dbi) -> Result<cursor<'a>, CException> {
        Ok(cursor { handle: txn.handle.cursor(dbi).map_err(|e| raise("mdb_cursor_open", e))? })
    }

    /// `cursor.find(key, MDB_SET)`: false if there is no such entry.
    pub fn find(&mut self, key: &[u8]) -> Result<bool, CException> {
        Ok(self.handle.set(key).map_err(|e| raise("mdb_cursor_get", e))?.is_some())
    }

    /// `cursor.get(key, val, op)`: none if there is no such entry.
    pub fn get(&mut self, op: CursorOp) -> Result<Option<(&'a [u8], &'a [u8])>, CException> {
        self.handle.get(None, None, op).map_err(|e| raise("mdb_cursor_get", e))
    }
}
