use ncbi_toolkit::corelib::ncbiexpt::CException;

/// What went wrong, in general terms
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[non_exhaustive]
pub enum ErrorKind {
    /// A setting that doesn't exist for the task, or that has a value that isn't possible
    InvalidOption,
    /// A sequence with letters that don't belong there, without letters, of the wrong kind ...
    InvalidSequence,
    /// A database can't be found, read or written
    Database,
    /// Reading from a file or another source
    Io,
    /// Anything else that stopped a search
    Search,
    /// A fault of this crate: a check failed or a state came up that should never happen. Later calls work as usual, but some memory
    /// may be lost. Please report it.
    Internal,
}

/// The error of all functions of this crate
#[derive(Clone, Debug)]
pub struct Error {
    kind: ErrorKind,
    message: String,
}

pub type Result<T, E = Error> = std::result::Result<T, E>;

impl Error {
    pub(super) fn new(kind: ErrorKind, message: impl Into<String>) -> Self {
        Error { kind, message: message.into() }
    }

    pub fn kind(&self) -> ErrorKind {
        self.kind
    }

    /// From an error while options were set
    pub(super) fn option(e: impl Into<Error>) -> Self {
        let e = e.into();
        if e.kind == ErrorKind::Search { Error { kind: ErrorKind::InvalidOption, ..e } } else { e }
    }

    /// From an error while a database was read or written
    pub(super) fn database(e: impl Into<Error>) -> Self {
        let e = e.into();
        if e.kind == ErrorKind::Internal { e } else { Error { kind: ErrorKind::Database, ..e } }
    }

    /// From what a panic gives
    pub(super) fn internal(panic: Box<dyn std::any::Any + Send>) -> Self {
        let panic = match panic.downcast::<CException>() {
            Ok(e) => return Error::from(*e),
            Err(panic) => panic,
        };
        let message = match panic.downcast::<String>() {
            Ok(s) => *s,
            Err(panic) => panic.downcast_ref::<&str>().map_or("unknown", |s| s).to_string(),
        };
        Error::new(ErrorKind::Internal, format!("internal error: {message}"))
    }
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for Error {}

impl From<CException> for Error {
    fn from(e: CException) -> Self {
        let kind = match e.class {
            "CArgException" | "CInputException" => ErrorKind::InvalidOption,
            "CSeqDBException" | "CWriteDBException" => ErrorKind::Database,
            "CBlastException" if e.is("CBlastException", crate::algo::blast::api::blast_exception::CBlastException::eInvalidOptions) => ErrorKind::InvalidOption,
            "CFileException" | "CIOException" => ErrorKind::Io,
            _ => ErrorKind::Search,
        };
        let message = super::text(e.get_msg()).trim().to_string();
        Error { kind, message: if message.is_empty() { e.class.to_string() } else { message } }
    }
}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::new(ErrorKind::Io, e.to_string())
    }
}
