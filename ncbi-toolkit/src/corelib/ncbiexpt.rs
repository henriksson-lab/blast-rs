//! corelib/ncbiexpt: exceptions. A C++ function that can throw returns `Result<_, CException>`.
use super::ncbithr::CThread;
use super::string;

/// Any exception class of the toolkit; `class` says which one was thrown.
#[derive(Debug, Clone)]
pub struct CException {
    pub m_file: &'static str,
    pub m_line: u32,
    pub class: &'static str,
    pub m_err_code: i32,
    /// `GetErrCodeString()`; empty where the thrower doesn't give it
    pub m_err_code_string: &'static str,
    pub m_msg: string,
    /// `GetPos()` of the exceptions made from `CParseTemplException`
    pub m_pos: Option<u64>,
    /// `GetErrno()` of the exceptions made from `CErrnoTemplException`
    pub m_errno: Option<i32>,
    /// What `ReportExtra` of `CSraException` tells: the return code of the VDB library, in words
    pub m_extra: string,
    /// `GetParam()` of `CSraException`: what else it tells
    pub m_param: string,
    pub m_predecessor: Option<Box<CException>>,
    /// `HasMainText()`: false after `rethrow_same`
    pub m_main_text: bool,
    /// What `CSerialException` has more, and what a stream was reading
    pub m_serial: Option<Box<SSerialInfo>>,
}

#[derive(Debug, Clone, Default)]
pub struct SSerialInfo {
    /// `m_FrameStack`
    pub m_frame_stack: string,
    /// What is still to be told, see `serial::frames`
    pub m_frames: Vec<crate::serial::frames::EFrame>,
}

/// For users of the library: `?` in functions that return `Box<dyn Error>`
impl std::fmt::Display for CException {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.class, String::from_utf8_lossy(&self.m_msg))
    }
}

impl std::error::Error for CException {}

impl CException {
    /// To be used ONLY as a return value; please, NEVER throw an exception with this code
    pub const eInvalid: i32 = -1;
    pub const eUnknown: i32 = 0;

    pub fn new(file: &'static str, line: u32, class: &'static str, err_code: i32, msg: string) -> Self {
        CException { m_file: file, m_line: line, class, m_err_code: err_code, m_err_code_string: "", m_msg: msg, m_pos: None, m_errno: None, m_extra: string::new(), m_param: string::new(), m_predecessor: None, m_main_text: true, m_serial: None }
    }

    /// What the constructor of `CParseTemplException` does with the position. It also puts "{pos} " before the
    /// message, but the constructors of the classes made from it set the message again.
    pub fn parse_pos(mut self, pos: u64) -> Self {
        self.m_pos = Some(pos);
        self
    }

    /// What the constructor of `CErrnoTemplException` keeps
    pub fn errno(mut self, errno: i32) -> Self {
        self.m_errno = Some(errno);
        self
    }

    /// Sets what the exception tells besides the message.
    pub fn extra(mut self, extra: string) -> Self {
        self.m_extra = extra;
        self
    }

    /// Adds the name of the error code.
    pub fn code_string(mut self, name: &'static str) -> Self {
        self.m_err_code_string = name;
        self
    }

    /// The message, or if it is empty the one of the exception before.
    pub fn get_msg(&self) -> &string {
        match &self.m_predecessor {
            Some(prev) if self.m_msg.is_empty() => prev.get_msg(),
            _ => &self.m_msg,
        }
    }

    /// `NCBI_RETHROW_SAME(e, message)`: the same class and code with a new message; the old one is kept as predecessor.
    pub fn rethrow_same(self, file: &'static str, line: u32, message: string) -> Self {
        CException { m_file: file, m_line: line, class: self.class, m_err_code: self.m_err_code, m_err_code_string: self.m_err_code_string, m_msg: message, m_pos: self.m_pos, m_errno: self.m_errno, m_extra: self.m_extra.clone(), m_param: self.m_param.clone(), m_serial: self.m_serial.clone(), m_predecessor: Some(Box::new(self)), m_main_text: false }
    }

    /// `NCBI_RETHROW(e, Class, code, message)`: another class and code; the old exception is kept as predecessor.
    pub fn rethrow(self, file: &'static str, line: u32, class: &'static str, err_code: i32, code_string: &'static str, message: string) -> Self {
        CException { m_predecessor: Some(Box::new(self)), ..CException::new(file, line, class, err_code, message).code_string(code_string) }
    }

    /// `GetSeverity()`: only `ThrowNullPointerException` sets it
    fn get_severity(&self) -> &'static str {
        if self.class == "CCoreException" { "Critical" } else { "Error" }
    }

    /// `GetErrCodeString()`. `CBlastException` and `CSeqDBException` don't have their own, and the one of
    /// `CException` only knows its own codes.
    pub fn get_err_code_string(&self) -> &'static str {
        if matches!(self.class, "CBlastException" | "CSeqDBException") { "eInvalid" } else { self.m_err_code_string }
    }

    /// `ReportThis()`: this exception only. File and line are those of the Rust source, and the original
    /// names the throwing function also.
    pub fn report_this(&self) -> string {
        // the code made from the ASN.1 specifications throws without the name of the function, and there is none for the template
        // CPluginManager
        let dash = if matches!(self.class, "CInvalidChoiceSelection" | "CPluginManagerException") { "" } else { "- " };
        let mut r = format!("T{} \"{}\", line {}: {}: ({}::{}) {}", CThread::get_self(), self.m_file, self.m_line, self.get_severity(), self.class, self.get_err_code_string(), dash).into_bytes();
        r.extend_from_slice(&self.get_text());
        r
    }

    /// `s_GetExceptionText`: the message with what `ReportExtra` adds
    pub fn get_text(&self) -> string {
        let mut r = self.get_msg().clone();
        if let Some(pos) = self.m_pos {
            r.extend_from_slice(format!(" (m_Pos = {pos})").as_bytes());
        }
        if let Some(serial) = &self.m_serial
            && !serial.m_frame_stack.is_empty()
        {
            r.extend_from_slice(&[b" ( at ", serial.m_frame_stack.as_slice(), b")"].concat());
        }
        if !self.m_extra.is_empty() || !self.m_param.is_empty() {
            let separator: &[u8] = if self.m_extra.is_empty() || self.m_param.is_empty() { b"" } else { b": " };
            r.extend_from_slice(&[b" (", self.m_extra.as_slice(), separator, self.m_param.as_slice(), b")"].concat());
        }
        if let Some(errno) = self.m_errno {
            r.extend_from_slice(format!(" (errno = {errno}: {})", strerror(errno)).as_bytes());
        }
        r
    }

    /// `ReportAll()`: with the exceptions before, the oldest first.
    pub fn report_all(&self) -> string {
        let mut pile = vec![self];
        while let Some(prev) = &pile[pile.len() - 1].m_predecessor {
            pile.push(prev);
        }
        let mut os = b"NCBI C++ Exception:\n".to_vec();
        for e in pile.iter().rev() {
            os.extend_from_slice(b"    ");
            os.extend_from_slice(&e.report_this());
            os.push(b'\n');
        }
        os
    }

    /// Whether this stands for an exception of the C++ standard library, which has no toolkit report.
    pub fn is_std(&self) -> bool {
        matches!(self.class, "runtime_error" | "logic_error" | "out_of_range") || self.class.starts_with("std::")
    }

    /// `what()`
    pub fn what(&self) -> string {
        if self.is_std() { self.m_msg.clone() } else { self.report_all() }
    }

    /// C++ `catch (const Class&)`: whether this is of the class, or of one derived from it.
    pub fn is_a(&self, class: &str) -> bool {
        let mut own = self.class;
        while own != class {
            own = match own {
                "CPssmEngineException" | "CRemoteBlastException" => "CBlastException",
                "CEofException" => "CIOException",
                "CIO_Exception" => "CConnException",
                "CIOException" => "CUtilException",
                "CUnassignedMember" | "CInvalidChoiceSelection" | "CSerialFacetException" => "CSerialException",
                "CObjReaderParseException" => "CObjReaderException",
                "CFileErrnoException" => "CFileException",
                "CArgHelpException" => "CArgException",
                "CArgException" | "CFileException" | "CStringException" | "CAppException" | "CObjectException" | "CTimeException" | "CRegistryException" | "CConfigException" | "CParamException" | "CCompressionException" | "CPluginManagerException" => "CCoreException",
                "CSeqVectorException" | "CSeqMapException" | "CObjmgrUtilException" | "CAnnotException" | "CLoaderException" | "CBlobStateException" => "CObjMgrException",
                _ => return false,
            };
        }
        true
    }

    /// Which of several `catch (const Class&)`, in their order, takes this.
    pub fn catch_class<'a>(&self, classes: &[&'a str]) -> &'a str {
        classes.iter().find(|c| self.is_a(c)).copied().unwrap_or("")
    }

    /// C++ `catch (const Class&)` with a test of `GetErrCode()`, which for a derived class is `eInvalid`.
    pub fn is(&self, class: &str, err_code: i32) -> bool {
        self.class == class && self.m_err_code == err_code
    }
}

/// `NcbiSys_strerror(errno)`
pub fn strerror(errno: i32) -> String {
    let mut text = std::io::Error::from_raw_os_error(errno).to_string();
    // Without the number that Rust adds
    if let Some(end) = text.rfind(" (os error ") {
        text.truncate(end);
    }
    text
}

static s_IsProgram: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// The process is one of the programs, so that `abort`, `exit` and `terminate_on_error` end it, as in the original. In other processes
/// they only end the call into the library: they unwind like a panic, without its message, to where somebody catches it.
pub fn set_is_program() {
    s_IsProgram.store(true, std::sync::atomic::Ordering::Relaxed);
}

pub fn is_program() -> bool {
    s_IsProgram.load(std::sync::atomic::Ordering::Relaxed)
}

/// C's `abort()`, for states that should never happen
#[cold]
#[track_caller]
pub fn abort() -> ! {
    if is_program() {
        std::process::abort();
    }
    std::panic::resume_unwind(Box::new(format!("a state that should never happen, at {}", std::panic::Location::caller())))
}

/// C's `exit()`
#[cold]
#[track_caller]
pub fn exit(status: i32) -> ! {
    if is_program() {
        std::process::exit(status);
    }
    std::panic::resume_unwind(Box::new(format!("the original ends the process with status {status}, at {}", std::panic::Location::caller())))
}

/// `throw` in a function that C code calls. It unwinds through the C code like a panic, without its message, up to `catch_thrown`.
#[cold]
pub fn throw(e: CException) -> ! {
    std::panic::resume_unwind(Box::new(e))
}

/// Calls C code that calls functions that `throw`.
pub fn catch_thrown<T>(f: impl FnOnce() -> T) -> Result<T, CException> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)).map_err(|panic| match panic.downcast::<CException>() {
        Ok(e) => *e,
        Err(panic) => std::panic::resume_unwind(panic),
    })
}

/// An exception that `main` doesn't catch: `std::terminate()`.
pub fn terminate_on_error<T>(r: Result<T, CException>) -> T {
    r.unwrap_or_else(|e| {
        let what = e.what();
        let what = String::from_utf8_lossy(&what);
        if is_program() {
            eprintln!("terminating due to uncaught exception of type ncbi::{}: {what}", e.class);
            std::process::abort()
        }
        std::panic::resume_unwind(Box::new(what.into_owned()))
    })
}

/// An exception thrown in a destructor: `std::terminate()`. In a library it is left out if the thread is unwinding already.
pub fn terminate_in_destructor(r: Result<(), CException>) {
    if is_program() || !std::thread::panicking() {
        terminate_on_error(r)
    }
}

/// `NCBI_THROW(CSeqDBException, eFileErr, msg)`: returns the error from the calling function.
#[doc(hidden)]
#[macro_export]
macro_rules! NCBI_THROW {
    ($class:ident, $code:ident, $msg:expr) => {
        return Err($crate::corelib::ncbiexpt::CException::new(
            file!(),
            line!(),
            stringify!($class),
            $class::$code,
            ::std::convert::Into::<Vec<u8>>::into($msg),
        )
        .code_string(stringify!($code)))
    };
    // for a class whose GetErrCodeString() isn't the name of the code
    ($class:ident, $code:ident = $name:literal, $msg:expr) => {
        return Err($crate::corelib::ncbiexpt::CException::new(
            file!(),
            line!(),
            stringify!($class),
            $class::$code,
            ::std::convert::Into::<Vec<u8>>::into($msg),
        )
        .code_string($name))
    };
}

/// `NCBI_THROW2(CObjReaderParseException, eFormat, msg, pos)`: an exception with a position.
#[doc(hidden)]
#[macro_export]
macro_rules! NCBI_THROW2 {
    ($class:ident, $code:ident, $msg:expr, $pos:expr) => {
        return Err($crate::corelib::ncbiexpt::CException::new(
            file!(),
            line!(),
            stringify!($class),
            $class::$code,
            ::std::convert::Into::<Vec<u8>>::into($msg),
        )
        .code_string(stringify!($code))
        .parse_pos($pos as u64))
    };
}
