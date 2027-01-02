//! corelib/ncbistre: input streams, with the `std::istream` operations the readers use, output streams, and
//! `NcbiGetline`.
//!
//! Left out: positions in the stream, which only the readers that index a FASTA file ask for.
use crate::c_compat::path_of_bytes;
use super::ncbiexpt::CException;
use super::string;
use std::io::{BufRead, Read, Write};
use std::sync::{Arc, Mutex, OnceLock};

const NcbiEofbit: u8 = 1;
const NcbiFailbit: u8 = 2;
const NcbiBadbit: u8 = 4;

/// `std::ios_base::failure`, thrown by the buffer of a stream
#[derive(Debug)]
pub struct SIosFailure;

impl std::fmt::Display for SIosFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("eStatus_Error")
    }
}

impl std::error::Error for SIosFailure {}

/// The device of a stream. It decides how much its buffer has at a time, see `CPushback_Streambuf`.
#[derive(Clone, Copy, PartialEq, Eq)]
enum EDevice {
    eMemory,
    eFile,
    eStdin,
}

/// The characters of a `streambuf`, read up to `m_Pos`
#[derive(Default)]
struct SGetArea {
    m_Buf: Vec<u8>,
    m_Pos: usize,
    /// size of the buffer of a `CPushback_Streambuf`
    m_BufSize: usize,
}

/// `CNcbiIstream`
pub struct CNcbiIstream {
    m_Src: Box<dyn Read + Send>,
    m_Device: EDevice,
    /// What was read from the device; or if characters were pushed back, the last `CPushback_Streambuf`
    m_Buf: Vec<u8>,
    m_Pos: usize,
    m_BufSize: usize,
    /// The other ones under it, of which the first is the device
    m_Lower: Vec<SGetArea>,
    /// How many characters came before those of the device's buffer
    m_Offset: usize,
    m_State: u8,
    /// The device threw an `ios_base::failure`. Functions of `std::istream` catch it, those of its buffer don't.
    m_Failure: bool,
    /// `tellg()` works
    m_Seekable: bool,
}

fn s_is_failure(e: &std::io::Error) -> bool {
    e.get_ref().is_some_and(|e| e.is::<SIosFailure>())
}

const kBufSize: usize = 64 * 1024;
/// `CPushback_Streambuf::kMinBufSize`
const kMinBufSize: usize = 4096;

impl CNcbiIstream {
    fn x_new(src: Box<dyn Read + Send>, device: EDevice, buf: Vec<u8>) -> Self {
        CNcbiIstream { m_Src: src, m_Device: device, m_Buf: buf, m_Pos: 0, m_BufSize: 0, m_Lower: Vec::new(), m_Offset: 0, m_State: 0, m_Failure: false, m_Seekable: device == EDevice::eMemory }
    }

    /// `ifstream`
    pub fn new(src: Box<dyn Read + Send>) -> Self {
        Self::x_new(src, EDevice::eFile, Vec::new())
    }

    /// `ifstream` of an open file
    pub fn from_file(f: std::fs::File) -> Self {
        let seekable = std::io::Seek::stream_position(&mut &f).is_ok();
        let mut r = Self::new(Box::new(f));
        r.m_Seekable = seekable;
        r
    }

    /// `ifstream(name)`. If the file can't be opened the stream is in the state of a failure.
    pub fn ifstream(name: &string) -> Self {
        match std::fs::File::open(path_of_bytes(name)) {
            Ok(f) => Self::from_file(f),
            Err(_) => {
                let mut r = Self::new(Box::new(std::io::empty()));
                r.m_State |= NcbiFailbit;
                r
            }
        }
    }

    /// `tellg() >= 0`
    pub fn is_seekable(&self) -> bool {
        self.m_Seekable && self.good()
    }

    /// Whether there are only white-space characters left. They stay in the stream. Only for a stream without characters
    /// that were pushed back.
    pub fn is_blank(&mut self) -> bool {
        debug_assert!(self.m_Lower.is_empty());
        let mut pos = self.m_Pos;
        loop {
            if self.m_Buf[pos..].iter().any(|c| !matches!(c, b' ' | b'\t'..=b'\r')) {
                return false;
            }
            pos = self.m_Buf.len();
            let mut more = vec![0; kBufSize];
            match self.m_Src.read(&mut more) {
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Ok(n) if n > 0 => self.m_Buf.extend_from_slice(&more[..n]),
                _ => return true,
            }
        }
    }

    /// `cin`
    pub fn cin() -> Self {
        Self::x_new(Box::new(std::io::stdin()), EDevice::eStdin, Vec::new())
    }

    /// `istringstream`
    pub fn from_string(s: string) -> Self {
        Self::x_new(Box::new(std::io::empty()), EDevice::eMemory, s)
    }

    pub fn good(&self) -> bool {
        self.m_State == 0
    }

    pub fn eof(&self) -> bool {
        self.m_State & NcbiEofbit != 0
    }

    pub fn fail(&self) -> bool {
        self.m_State & (NcbiFailbit | NcbiBadbit) != 0
    }

    pub fn bad(&self) -> bool {
        self.m_State & NcbiBadbit != 0
    }

    /// The exception that `sgetn()` or `ncbi_getline_delims()` threw. It must be looked for after them.
    pub fn check_failure(&mut self) -> Result<(), CException> {
        if std::mem::take(&mut self.m_Failure) {
            return Err(CException::new(file!(), line!(), "std::ios::failure", 0, b"eStatus_Error".to_vec()));
        }
        Ok(())
    }

    /// What `std::istream` does with an exception of the buffer
    fn x_catch(&mut self) -> bool {
        if std::mem::take(&mut self.m_Failure) {
            self.m_State |= NcbiBadbit;
            return true;
        }
        false
    }

    /// `clear()`
    pub fn clear(&mut self) {
        self.m_State = 0;
    }

    /// All that is left
    pub fn read_rest(&mut self) -> string {
        let mut data = self.m_Buf[self.m_Pos..].to_vec();
        self.m_Pos = self.m_Buf.len();
        for area in self.m_Lower.iter_mut().rev() {
            data.extend_from_slice(&area.m_Buf[area.m_Pos..]);
            area.m_Pos = area.m_Buf.len();
        }
        // an error of the device ends the data, as it does for `std::filebuf`
        match self.m_Src.read_to_end(&mut data) {
            Err(e) if s_is_failure(&e) => self.m_State |= NcbiBadbit,
            _ => self.m_State |= NcbiEofbit,
        }
        data
    }

    /// Makes sure that there are characters in the buffer; false at the end of the file.
    fn underflow(&mut self) -> bool {
        if self.m_Pos < self.m_Buf.len() {
            return true;
        }
        if self.m_Lower.is_empty() { Self::x_read(&mut *self.m_Src, &mut self.m_Buf, &mut self.m_Pos, &mut self.m_Offset, &mut self.m_Failure) } else { self.x_fill_buffer() }
    }

    /// Reads from the device to its buffer.
    fn x_read(src: &mut dyn Read, buf: &mut Vec<u8>, pos: &mut usize, offset: &mut usize, failure: &mut bool) -> bool {
        // the last character stays for unget()
        let keep = buf.last().copied();
        *offset += buf.len() - keep.is_some() as usize;
        buf.clear();
        buf.extend(keep);
        *pos = buf.len();
        buf.resize(*pos + kBufSize, 0);
        let n = loop {
            match src.read(&mut buf[*pos..]) {
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => {
                    *failure = s_is_failure(&e);
                    break 0;
                }
                Ok(n) => break n,
            }
        };
        buf.truncate(*pos + n);
        n > 0
    }

    /// `CPushback_Streambuf::x_FillBuffer(in_avail())`. How much it takes matters for `pushback()`. For that the
    /// buffers of the C++ library (libc++) are followed: `cin` has none, and that of a file has 4096 characters at
    /// first and then 4092 at a time.
    fn x_fill_buffer(&mut self) -> bool {
        // take over the buffer under this one
        while self.m_Lower.len() > 1 {
            let area = self.m_Lower.pop().unwrap();
            if area.m_Pos < area.m_Buf.len() {
                (self.m_Buf, self.m_Pos, self.m_BufSize) = (area.m_Buf, area.m_Pos, area.m_BufSize);
                return true;
            }
        }

        let device = &mut self.m_Lower[0];
        if device.m_Pos == device.m_Buf.len() && !Self::x_read(&mut *self.m_Src, &mut device.m_Buf, &mut device.m_Pos, &mut self.m_Offset, &mut self.m_Failure) {
            return false;
        }
        let left = &device.m_Buf[device.m_Pos..];
        let in_avail = match self.m_Device {
            EDevice::eMemory => left.len(),
            EDevice::eStdin => 0,
            EDevice::eFile => {
                let pos = self.m_Offset + device.m_Pos;
                let end = if pos <= 4096 { 4096 } else { 4096 + (pos - 4096).div_ceil(4092) * 4092 };
                end - pos
            }
        };
        self.m_BufSize = self.m_BufSize.max(kMinBufSize);
        let n = in_avail.max(1).min(self.m_BufSize).min(left.len());
        self.m_Buf = left[..n].to_vec();
        self.m_Pos = 0;
        device.m_Pos += n;
        true
    }

    /// `rdbuf()->sgetn()` with what `CStreamReader::Read()` does with the state: 0 at the end or if the stream isn't good.
    /// See `check_failure()`.
    pub fn sgetn(&mut self, buf: &mut [u8]) -> usize {
        if !self.good() {
            self.m_State |= NcbiFailbit;
            return 0;
        }
        let mut n = 0;
        while n < buf.len() && self.underflow() {
            let part = (self.m_Buf.len() - self.m_Pos).min(buf.len() - n);
            buf[n..n + part].copy_from_slice(&self.m_Buf[self.m_Pos..self.m_Pos + part]);
            self.m_Pos += part;
            n += part;
        }
        if n == 0 && !self.m_Failure {
            self.m_State |= NcbiEofbit;
        }
        n
    }

    /// `read()` and `gcount()`
    pub fn read(&mut self, buf: &mut [u8]) -> usize {
        if buf.is_empty() && self.good() {
            return 0;
        }
        let n = self.sgetn(buf);
        if self.x_catch() {
            return 0;
        }
        if n < buf.len() {
            self.m_State |= NcbiFailbit | NcbiEofbit;
        }
        n
    }

    pub fn peek(&mut self) -> Option<u8> {
        if !self.good() {
            self.m_State |= NcbiFailbit;
            return None;
        }
        if !self.underflow() {
            if !self.x_catch() {
                self.m_State |= NcbiEofbit;
            }
            return None;
        }
        Some(self.m_Buf[self.m_Pos])
    }

    pub fn get(&mut self) -> Option<u8> {
        let c = self.peek();
        match c {
            Some(_) => self.m_Pos += 1,
            None => self.m_State |= NcbiFailbit,
        }
        c
    }

    /// `getline(buf, n)` with `gcount()`: at most n - 1 characters. The end of the line is counted, but isn't in the result.
    pub fn getline_n(&mut self, n: usize) -> (string, usize) {
        let mut buf = string::new();
        if !self.good() {
            self.m_State |= NcbiFailbit;
            return (buf, 0);
        }
        let mut gcount = 0;
        while let Some(c) = self.peek() {
            if c == b'\n' {
                self.m_Pos += 1;
                gcount += 1;
                break;
            }
            if gcount >= n - 1 {
                self.m_State |= NcbiFailbit;
                break;
            }
            buf.push(c);
            self.m_Pos += 1;
            gcount += 1;
        }
        if gcount == 0 {
            self.m_State |= NcbiFailbit;
        }
        (buf, gcount)
    }

    pub fn unget(&mut self) {
        self.m_State &= !NcbiEofbit;
        if !self.good() || self.m_Pos == 0 {
            self.m_State |= NcbiFailbit;
        } else {
            self.m_Pos -= 1;
        }
    }

    /// `CStreamUtils::Pushback`. Few characters go to the buffer of an earlier push-back if they fit in what was
    /// read from there. Else they get a new buffer, and only that clears the state of the stream.
    pub fn pushback(&mut self, mut data: &[u8]) {
        if !self.m_Lower.is_empty() && data.len() <= kMinBufSize >> 4 {
            let take = self.m_Pos.min(data.len());
            let (rest, taken) = data.split_at(data.len() - take);
            self.m_Pos -= take;
            self.m_Buf[self.m_Pos..self.m_Pos + take].copy_from_slice(taken);
            data = rest;
        }
        if data.is_empty() {
            return;
        }
        let area = SGetArea { m_Buf: std::mem::replace(&mut self.m_Buf, data.to_vec()), m_Pos: self.m_Pos, m_BufSize: self.m_BufSize };
        self.m_Lower.push(area);
        self.m_Pos = 0;
        self.m_BufSize = data.len();
        self.m_State = 0;
    }

    /// Appends to `str` up to the first character of `delims`, which is not taken. False at the end of the file.
    fn x_append_until(&mut self, str: &mut string, delims: &[u8]) -> bool {
        while self.underflow() {
            let rest = &self.m_Buf[self.m_Pos..];
            let found = match *delims {
                [d] => {
                    // (The standard library searches faster than a loop, but only has it in this form.)
                    let n = (&mut &rest[..]).read_until(d, str).unwrap_or_default();
                    let found = n > 0 && rest[n - 1] == d;
                    if found {
                        str.pop();
                    }
                    self.m_Pos += n - found as usize;
                    found
                }
                _ => {
                    let found = rest.iter().position(|c| delims.contains(c));
                    let n = found.unwrap_or(rest.len());
                    str.extend_from_slice(&rest[..n]);
                    self.m_Pos += n;
                    found.is_some()
                }
            };
            if found {
                return true;
            }
        }
        if self.m_Failure {
            return false;
        }
        self.m_State |= NcbiEofbit;
        if str.is_empty() {
            self.m_State |= NcbiFailbit;
        }
        false
    }
}

/// `CNcbiIstream&`, or the pointer to one, that is kept: all copies are the same stream.
#[derive(Clone)]
pub struct CNcbiIstreamRef(std::sync::Arc<std::sync::Mutex<CNcbiIstream>>);

impl From<CNcbiIstream> for CNcbiIstreamRef {
    fn from(is: CNcbiIstream) -> Self {
        CNcbiIstreamRef(std::sync::Arc::new(std::sync::Mutex::new(is)))
    }
}

impl CNcbiIstreamRef {
    /// The stream, for functions that take one. Nothing else may use a copy of this until the result is dropped: that would wait forever.
    pub fn lock(&self) -> std::sync::MutexGuard<'_, CNcbiIstream> {
        self.0.lock().unwrap_or_else(|e| e.into_inner())
    }

    // The same as in the stream; each has the lock only for itself

    pub fn is_seekable(&self) -> bool {
        self.lock().is_seekable()
    }

    pub fn is_blank(&self) -> bool {
        self.lock().is_blank()
    }

    pub fn good(&self) -> bool {
        self.lock().good()
    }

    pub fn eof(&self) -> bool {
        self.lock().eof()
    }

    pub fn fail(&self) -> bool {
        self.lock().fail()
    }

    pub fn bad(&self) -> bool {
        self.lock().bad()
    }

    pub fn check_failure(&self) -> Result<(), CException> {
        self.lock().check_failure()
    }

    pub fn clear(&self) {
        self.lock().clear();
    }

    pub fn read_rest(&self) -> string {
        self.lock().read_rest()
    }

    pub fn sgetn(&self, buf: &mut [u8]) -> usize {
        self.lock().sgetn(buf)
    }

    pub fn read(&self, buf: &mut [u8]) -> usize {
        self.lock().read(buf)
    }

    pub fn peek(&self) -> Option<u8> {
        self.lock().peek()
    }

    pub fn get(&self) -> Option<u8> {
        self.lock().get()
    }

    pub fn getline_n(&self, n: usize) -> (string, usize) {
        self.lock().getline_n(n)
    }

    pub fn unget(&self) {
        self.lock().unget();
    }

    pub fn pushback(&self, data: &[u8]) {
        self.lock().pushback(data);
    }
}

/// `NcbiGetline(is, str, delims)`: a line ends at any of `delims`, or at two of them in the given order.
/// See `CNcbiIstream::check_failure()`.
pub fn ncbi_getline_delims(is: &mut CNcbiIstream, str: &mut string, delims: &[u8]) {
    str.clear();
    if !is.good() {
        is.m_State |= NcbiFailbit;
        return;
    }
    if is.x_append_until(str, delims) {
        let delim_pos = delims.iter().position(|&d| d == is.m_Buf[is.m_Pos]).unwrap();
        is.m_Pos += 1;
        if is.underflow() && delims[delim_pos + 1..].contains(&is.m_Buf[is.m_Pos]) {
            is.m_Pos += 1;
        }
    }
}

/// `NcbiGetline(is, str, delim)`
pub fn ncbi_getline(is: &mut CNcbiIstream, str: &mut string, delim: u8) {
    str.clear();
    if !is.good() {
        is.m_State |= NcbiFailbit;
        return;
    }
    if is.x_append_until(str, &[delim]) {
        is.m_Pos += 1;
    } else {
        is.x_catch();
    }
}

/// `NcbiGetlineEOL(is, str)`: takes the ends of lines of the platform.
pub fn ncbi_getline_eol(is: &mut CNcbiIstream, str: &mut string) {
    if cfg!(target_os = "macos") {
        ncbi_getline_delims(is, str, b"\r\n");
    } else {
        ncbi_getline(is, str, b'\n');
    }
}

pub struct CIOException;
impl CIOException {
    pub const eRead: i32 = 0;
    pub const eWrite: i32 = 1;
    pub const eFlush: i32 = 2;
    pub const eCanceled: i32 = 3;
    pub const eOverflow: i32 = 4;
}

/// `CNcbiOfstream`, a binary one. As in the original an error is only seen by asking for it; nothing is written after it.
#[derive(Default)]
pub struct CNcbiOfstream {
    m_File: Option<std::io::BufWriter<std::fs::File>>,
    m_Bad: bool,
}

impl CNcbiOfstream {
    pub fn new(name: &string) -> Self {
        let mut r = Self::default();
        r.open(name);
        r
    }

    /// Opened with `IOS_BASE::out | IOS_BASE::app`
    pub fn new_append(name: &string) -> Self {
        let m_File = std::fs::OpenOptions::new().append(true).create(true).open(path_of_bytes(name)).ok().map(std::io::BufWriter::new);
        CNcbiOfstream { m_Bad: m_File.is_none(), m_File }
    }

    pub fn open(&mut self, name: &string) {
        self.m_File = std::fs::File::create(path_of_bytes(name)).ok().map(std::io::BufWriter::new);
        self.m_Bad = self.m_File.is_none();
    }

    pub fn good(&self) -> bool {
        !self.m_Bad
    }

    fn x_do(&mut self, f: impl FnOnce(&mut std::io::BufWriter<std::fs::File>) -> std::io::Result<()>) {
        if !self.m_Bad {
            self.m_Bad = !self.m_File.as_mut().is_some_and(|file| f(file).is_ok());
        }
    }

    pub fn write(&mut self, data: &[u8]) {
        self.x_do(|f| f.write_all(data));
    }

    pub fn flush(&mut self) {
        self.x_do(|f| f.flush());
    }

    /// `seekp(pos)`
    pub fn seekp(&mut self, pos: u64) {
        self.x_do(|f| std::io::Seek::seek(f, std::io::SeekFrom::Start(pos)).map(|_| ()));
    }

    /// `seekp(0, ios_base::end)`
    pub fn seekp_end(&mut self) {
        self.x_do(|f| std::io::Seek::seek(f, std::io::SeekFrom::End(0)).map(|_| ()));
    }

    /// `tellp()`; -1 after an error
    pub fn tellp(&mut self) -> i64 {
        let mut pos = -1;
        self.x_do(|f| {
            pos = std::io::Seek::stream_position(f)? as i64;
            Ok(())
        });
        pos
    }

    pub fn close(&mut self) {
        self.flush();
        if let Some(f) = self.m_File.take() {
            // what couldn't be written is dropped
            drop(f.into_parts());
        }
    }
}

impl Drop for CNcbiOfstream {
    fn drop(&mut self) {
        self.close();
    }
}

struct SOstreamBuf {
    m_Dst: Box<dyn Write + Send>,
    m_Buf: Vec<u8>,
    m_Good: bool,
}

impl SOstreamBuf {
    fn sync(&mut self) {
        if self.m_Good && !self.m_Buf.is_empty() {
            self.m_Good = self.m_Dst.write_all(&self.m_Buf).is_ok();
        }
        self.m_Buf.clear();
    }
}

impl Drop for SOstreamBuf {
    fn drop(&mut self) {
        self.sync();
    }
}

/// `CNcbiOstream`. Copies write to the same stream, like references in the original.
#[derive(Clone)]
pub struct CNcbiOstream {
    m_Buf: Arc<Mutex<SOstreamBuf>>,
}

impl CNcbiOstream {
    pub fn new(dst: Box<dyn Write + Send>) -> Self {
        CNcbiOstream { m_Buf: Arc::new(Mutex::new(SOstreamBuf { m_Dst: dst, m_Buf: Vec::new(), m_Good: true })) }
    }

    /// `ofstream(name)`. If the file can't be opened the stream is in the state of a failure.
    pub fn ofstream(name: &string) -> Self {
        match std::fs::File::create(path_of_bytes(name)) {
            Ok(f) => Self::new(Box::new(f)),
            Err(_) => Self::new_failed(),
        }
    }

    /// `cerr`
    pub fn cerr() -> Self {
        Self::new(Box::new(std::io::stderr()))
    }

    /// A stream whose file could not be opened
    pub fn new_failed() -> Self {
        let r = Self::new(Box::new(std::io::sink()));
        r.m_Buf.lock().unwrap_or_else(|e| e.into_inner()).m_Good = false;
        r
    }

    /// `std::cout`. The program must flush it before it ends.
    pub fn cout() -> &'static Self {
        static COUT: OnceLock<CNcbiOstream> = OnceLock::new();
        COUT.get_or_init(|| Self::new(Box::new(std::io::stdout())))
    }

    /// `out << s`
    pub fn write(&self, s: impl AsRef<[u8]>) {
        let mut buf = self.m_Buf.lock().unwrap_or_else(|e| e.into_inner());
        buf.m_Buf.extend_from_slice(s.as_ref());
        if buf.m_Buf.len() >= kBufSize {
            buf.sync();
        }
    }

    pub fn flush(&self) {
        let mut buf = self.m_Buf.lock().unwrap_or_else(|e| e.into_inner());
        buf.sync();
        if buf.m_Dst.flush().is_err() {
            buf.m_Good = false;
        }
    }

    pub fn good(&self) -> bool {
        self.m_Buf.lock().unwrap_or_else(|e| e.into_inner()).m_Good
    }
}

/// `EEncodingForm`, those that a byte order mark tells
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EEncodingForm {
    eEncodingForm_Unknown,
    eEncodingForm_Utf8,
    eEncodingForm_Utf16Native,
    eEncodingForm_Utf16Foreign,
}

/// `GetTextEncodingForm(input, eBOM_Discard)`: looks for a byte order mark, and skips it
pub fn get_text_encoding_form(input: &mut CNcbiIstream) -> EEncodingForm {
    let mut tmp = [0; 3];
    let mut n = 0;
    if !input.good() {
        return EEncodingForm::eEncodingForm_Unknown;
    }
    while n < tmp.len() {
        let Some(c) = input.get() else {
            input.clear();
            break;
        };
        tmp[n] = c;
        n += 1;
        match &tmp[..n] {
            [0xEF | 0xFE | 0xFF] | [0xEF, 0xBB] => {}
            [0xFF, 0xFE] => return EEncodingForm::eEncodingForm_Utf16Native,
            [0xFE, 0xFF] => return EEncodingForm::eEncodingForm_Utf16Foreign,
            [0xEF, 0xBB, 0xBF] => return EEncodingForm::eEncodingForm_Utf8,
            _ => break,
        }
    }
    input.pushback(&tmp[..n]);
    EEncodingForm::eEncodingForm_Unknown
}

/// `ReadIntoUtf8` for UTF-16
pub fn read_into_utf8(input: &mut CNcbiIstream, ef: EEncodingForm) -> string {
    let data = input.read_rest();
    let swap = ef == EEncodingForm::eEncodingForm_Utf16Foreign;
    let units = data.as_chunks().0.iter().map(|x| if swap { u16::from_be_bytes(*x) } else { u16::from_le_bytes(*x) });
    char::decode_utf16(units).map(|x| x.unwrap_or(char::REPLACEMENT_CHARACTER)).collect::<String>().into_bytes()
}
