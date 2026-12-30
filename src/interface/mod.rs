//! The public interface, on top of the translated modules. No `unsafe` and no names of the original here.
mod database;
mod error;
mod results;
mod search;
mod sequence;

pub use database::{Database, DatabaseBuilder, Sequences};
pub use error::{Error, ErrorKind, Result};
pub use results::{Hit, Hsp, QueryHits, SearchResults, Strand};
pub use search::{Search, Subjects, Task};
pub use sequence::{Molecule, Sequence, read_fasta};

use ncbi_toolkit::corelib::ncbidiag::{CDiagHandler, SDiagMessage, eDiag_Warning, set_thread_diag_handler};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::{Arc, Mutex};

fn text(s: &[u8]) -> String {
    String::from_utf8_lossy(s).into_owned()
}

/// Keeps the messages that the programs would print
#[derive(Default)]
struct Messages(Mutex<Vec<String>>);

impl CDiagHandler for Messages {
    fn post(&self, message: &SDiagMessage) {
        if message.m_Severity >= eDiag_Warning {
            self.0.lock().unwrap_or_else(|e| e.into_inner()).push(text(&message.m_Text).trim_end().to_string());
        }
    }
}

/// Runs `f` with its messages collected instead of printed, also those of the threads it starts for a search. A panic is an error too.
fn collect_messages<T, E: Into<Error>>(f: impl FnOnce() -> Result<T, E>) -> (Result<T>, Vec<String>) {
    let messages = Arc::new(Messages::default());
    let guard = set_thread_diag_handler(Some(messages.clone()));
    // What `f` changes is its own, or behind locks of the original, which it releases on the way out.
    let r = match catch_unwind(AssertUnwindSafe(f)) {
        Ok(r) => r.map_err(Into::into),
        Err(panic) => Err(Error::internal(panic)),
    };
    drop(guard);
    let messages = std::mem::take(&mut *messages.0.lock().unwrap_or_else(|e| e.into_inner()));
    (r, messages)
}
