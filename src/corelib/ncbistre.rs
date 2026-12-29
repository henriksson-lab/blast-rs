//! corelib/ncbistre: input streams, with the `std::istream` operations the readers use, output streams, and
//! `NcbiGetline`.
//!
//! Left out: positions in the stream, which only the readers that index a FASTA file ask for.
use super::string;
use std::io::{Read, Write};
use std::sync::{Arc, Mutex, OnceLock};

const NcbiEofbit: u8 = 1;
const NcbiFailbit: u8 = 2;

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
    /// `tellg()` works
    m_Seekable: bool,
}

const kBufSize: usize = 64 * 1024;
/// `CPushback_Streambuf::kMinBufSize`
const kMinBufSize: usize = 4096;

impl CNcbiIstream {
    fn x_new(src: Box<dyn Read + Send>, device: EDevice, buf: Vec<u8>) -> Self {
        CNcbiIstream { m_Src: src, m_Device: device, m_Buf: buf, m_Pos: 0, m_BufSize: 0, m_Lower: Vec::new(), m_Offset: 0, m_State: 0, m_Seekable: device == EDevice::eMemory }
    }

    /// `ifstream`
    pub fn new(src: Box<dyn Read + Send>) -> Self {
        Self::x_new(src, EDevice::eFile, Vec::new())
    }

    /// `ifstream` of an open file
    pub fn from_file(f: std::fs::File) -> Self {
        use std::os::fd::AsRawFd;
        let seekable = unsafe { libc::lseek(f.as_raw_fd(), 0, libc::SEEK_CUR) } >= 0;
        let mut r = Self::new(Box::new(f));
        r.m_Seekable = seekable;
        r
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
        self.m_State & NcbiFailbit != 0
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
        let _ = self.m_Src.read_to_end(&mut data);
        self.m_State |= NcbiEofbit;
        data
    }

    /// Makes sure that there are characters in the buffer; false at the end of the file.
    fn underflow(&mut self) -> bool {
        if self.m_Pos < self.m_Buf.len() {
            return true;
        }
        if self.m_Lower.is_empty() { Self::x_read(&mut *self.m_Src, &mut self.m_Buf, &mut self.m_Pos, &mut self.m_Offset) } else { self.x_fill_buffer() }
    }

    /// Reads from the device to its buffer.
    fn x_read(src: &mut dyn Read, buf: &mut Vec<u8>, pos: &mut usize, offset: &mut usize) -> bool {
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
                r => break r.unwrap_or(0),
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
        if device.m_Pos == device.m_Buf.len() && !Self::x_read(&mut *self.m_Src, &mut device.m_Buf, &mut device.m_Pos, &mut self.m_Offset) {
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

    pub fn peek(&mut self) -> Option<u8> {
        if !self.good() {
            self.m_State |= NcbiFailbit;
            return None;
        }
        if !self.underflow() {
            self.m_State |= NcbiEofbit;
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
        loop {
            let Some(c) = self.peek() else { break };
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
                    let p = unsafe { libc::memchr(rest.as_ptr().cast(), d as i32, rest.len()) };
                    (!p.is_null()).then(|| p as usize - rest.as_ptr() as usize)
                }
                _ => rest.iter().position(|c| delims.contains(c)),
            };
            let n = found.unwrap_or(rest.len());
            str.extend_from_slice(&rest[..n]);
            self.m_Pos += n;
            if found.is_some() {
                return true;
            }
        }
        self.m_State |= NcbiEofbit;
        if str.is_empty() {
            self.m_State |= NcbiFailbit;
        }
        false
    }
}

/// `CNcbiIstream&`, or the pointer to one, that is kept: all copies are the same stream. As in the original only one
/// thread may use it.
#[derive(Clone)]
pub struct CNcbiIstreamRef(std::sync::Arc<std::cell::UnsafeCell<CNcbiIstream>>);

unsafe impl Send for CNcbiIstreamRef {}
unsafe impl Sync for CNcbiIstreamRef {}

impl From<CNcbiIstream> for CNcbiIstreamRef {
    fn from(is: CNcbiIstream) -> Self {
        CNcbiIstreamRef(std::sync::Arc::new(std::cell::UnsafeCell::new(is)))
    }
}

impl std::ops::Deref for CNcbiIstreamRef {
    type Target = CNcbiIstream;
    fn deref(&self) -> &CNcbiIstream {
        unsafe { &*self.0.get() }
    }
}

impl std::ops::DerefMut for CNcbiIstreamRef {
    fn deref_mut(&mut self) -> &mut CNcbiIstream {
        unsafe { &mut *self.0.get() }
    }
}

/// `NcbiGetline(is, str, delims)`: a line ends at any of `delims`, or at two of them in the given order.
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

    /// A stream whose file could not be opened
    pub fn new_failed() -> Self {
        let r = Self::new(Box::new(std::io::sink()));
        r.m_Buf.lock().unwrap().m_Good = false;
        r
    }

    /// `std::cout`. The program must flush it before it ends.
    pub fn cout() -> &'static Self {
        static COUT: OnceLock<CNcbiOstream> = OnceLock::new();
        COUT.get_or_init(|| Self::new(Box::new(std::io::stdout())))
    }

    /// `out << s`
    pub fn write(&self, s: impl AsRef<[u8]>) {
        let mut buf = self.m_Buf.lock().unwrap();
        buf.m_Buf.extend_from_slice(s.as_ref());
        if buf.m_Buf.len() >= kBufSize {
            buf.sync();
        }
    }

    pub fn flush(&self) {
        let mut buf = self.m_Buf.lock().unwrap();
        buf.sync();
        if buf.m_Dst.flush().is_err() {
            buf.m_Good = false;
        }
    }

    pub fn good(&self) -> bool {
        self.m_Buf.lock().unwrap().m_Good
    }
}
