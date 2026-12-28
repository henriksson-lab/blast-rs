//! algo/blast/api/blast_dbindex: searches with an index of the database (megablast, `-use_index`).
//!
//! NOT TRANSLATED YET: the index itself, which needs algo/blast/dbindex. `db_index_init` fails with
//! an error that says so, instead of a search without the index. The callbacks are always those that
//! the original has when no index is loaded, so they do nothing and are left out here.
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;

pub struct CIndexedDbException;
impl CIndexedDbException {
    /// Index initialization error.
    pub const eIndexInitError: i32 = 0;
    /// index-db inconsistency
    pub const eDBMismatch: i32 = 1;
}

/// Load and initialize an index
pub fn db_index_init(_indexname: &string, _old_style: bool, _partial: &mut bool, _word_size: i32) -> Result<string, CException> {
    let msg = b"searches with a megablast database index are not translated to Rust yet".to_vec();
    Err(CException::new(file!(), line!(), "CIndexedDbException", CIndexedDbException::eIndexInitError, msg).code_string("eIndexInitError"))
}
