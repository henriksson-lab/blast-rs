//! objtools/blast/seqdb_reader/seqdbblob: typed reading and writing of a block of bytes.
use super::seqdbcommon::CSeqDBException;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::{NCBI_THROW, SEQDB_FILE_ASSERT};

/// String termination style.
#[derive(Clone, Copy, PartialEq)]
pub enum EStringFormat {
    /// Write the string as-is.
    eNone,
    /// Write a NUL terminated string.
    eNUL,
    /// Write string length as Int4, then string data.
    eSize4,
    /// Write string length as VarInt, then string data.
    eSizeVar,
}
use EStringFormat::*;

/// Padding style.
#[derive(Clone, Copy, PartialEq)]
pub enum EPadding {
    /// Just write bytes until aligned.
    eSimple,
    /// Pad using a NUL terminated string of '#' bytes.
    eString,
}
use EPadding::*;

/// Blob of data, either its own or a reference to someone else's (usually a mapped file). Big
/// endian unless a function says otherwise.
pub struct CBlastDbBlob {
    m_owner: bool,
    m_read_offset: i32,
    m_write_offset: i32,
    m_data_here: Vec<u8>,
    /// The caller of `refer_to` sees to it that the data lives long enough.
    m_data_ref: *const [u8],
}
unsafe impl Send for CBlastDbBlob {}

const kEmpty: *const [u8] = &[];

/// The pairs of functions that use the internal offset or a given one.
macro_rules! DEFINE_BLOB_INT {
    ($t:ty, $bytes:literal, $read:ident, $read_at:ident, $write:ident, $write_at:ident, $write_le:ident, $write_le_at:ident) => {
        pub fn $read(&mut self) -> Result<$t, CException> {
            let mut offset = self.m_read_offset;
            let r = self.x_read_int_fixed::<$bytes>(&mut offset)?;
            self.m_read_offset = offset;
            Ok(r as $t)
        }
        pub fn $read_at(&self, mut offset: i32) -> Result<$t, CException> {
            Ok(self.x_read_int_fixed::<$bytes>(&mut offset)? as $t)
        }
        pub fn $write(&mut self, x: $t) {
            self.x_write_int_fixed::<$bytes>(x as i64, None)
        }
        pub fn $write_at(&mut self, x: $t, mut offset: i32) {
            self.x_write_int_fixed::<$bytes>(x as i64, Some(&mut offset))
        }
        pub fn $write_le(&mut self, x: $t) {
            self.x_write_int_fixed_le::<$bytes>(x as i64, None)
        }
        pub fn $write_le_at(&mut self, x: $t, mut offset: i32) {
            self.x_write_int_fixed_le::<$bytes>(x as i64, Some(&mut offset))
        }
    };
}

impl CBlastDbBlob {
    /// Create a new empty writable blob; `size` is a hint.
    pub fn new(size: i32) -> Self {
        CBlastDbBlob { m_owner: true, m_read_offset: 0, m_write_offset: 0, m_data_here: Vec::with_capacity(size as usize), m_data_ref: kEmpty }
    }

    /// Create a readable blob with a copy of the data.
    pub fn from_data(data: &[u8]) -> Self {
        CBlastDbBlob { m_owner: true, m_read_offset: 0, m_write_offset: 0, m_data_here: data.to_vec(), m_data_ref: kEmpty }
    }

    pub fn clear(&mut self) {
        self.m_owner = true;
        self.m_read_offset = 0;
        self.m_write_offset = 0;
        self.m_data_here.clear();
        self.m_data_ref = kEmpty;
    }

    /// Refer to existing memory. The offsets stay.
    pub unsafe fn refer_to(&mut self, data: *const [u8]) {
        self.m_owner = false;
        self.m_data_ref = data;
    }

    pub fn str(&self) -> &[u8] {
        if self.m_owner { &self.m_data_here } else { unsafe { &*self.m_data_ref } }
    }

    pub fn size(&self) -> i32 {
        self.str().len() as i32
    }

    DEFINE_BLOB_INT!(i32, 1, read_int1, read_int1_at, write_int1, write_int1_at, write_int1_le, write_int1_le_at);
    DEFINE_BLOB_INT!(i32, 2, read_int2, read_int2_at, write_int2, write_int2_at, write_int2_le, write_int2_le_at);
    DEFINE_BLOB_INT!(i32, 4, read_int4, read_int4_at, write_int4, write_int4_at, write_int4_le, write_int4_le_at);
    DEFINE_BLOB_INT!(i64, 8, read_int8, read_int8_at, write_int8, write_int8_at, write_int8_le, write_int8_le_at);

    /// Sign-extended.
    fn x_read_int_fixed<const TBytes: usize>(&self, offsetp: &mut i32) -> Result<i64, CException> {
        let buf = self.x_read_raw(TBytes as i32, offsetp)?;
        let mut x: u64 = 0;
        for b in buf {
            x = x << 8 | *b as u64;
        }
        let bits = (8 - TBytes) * 8;
        Ok((x << bits) as i64 >> bits)
    }

    fn x_write_int_fixed<const TBytes: usize>(&mut self, x: i64, offsetp: Option<&mut i32>) {
        self.x_write_raw(&x.to_be_bytes()[8 - TBytes..], offsetp);
    }

    fn x_write_int_fixed_le<const TBytes: usize>(&mut self, x: i64, offsetp: Option<&mut i32>) {
        self.x_write_raw(&x.to_le_bytes()[..TBytes], offsetp);
    }

    /// Read a variable length integer from the blob.
    pub fn read_var_int(&mut self) -> Result<i64, CException> {
        let mut offset = self.m_read_offset;
        let r = self.x_read_var_int(&mut offset)?;
        self.m_read_offset = offset;
        Ok(r)
    }

    pub fn read_var_int_at(&self, mut offset: i32) -> Result<i64, CException> {
        self.x_read_var_int(&mut offset)
    }

    fn x_read_var_int(&self, offsetp: &mut i32) -> Result<i64, CException> {
        let all = self.str();
        let mut rv: i64 = 0;

        for i in *offsetp as usize..all.len() {
            let ch = all[i] as i64;

            if ch & 0x80 != 0 {
                // Middle
                rv = (rv << 7) | (ch & 0x7F);
            } else {
                // End
                rv = (rv << 6) | (ch & 0x3F);
                *offsetp = (i + 1) as i32;

                return Ok(if ch & 0x40 != 0 { rv.wrapping_neg() } else { rv });
            }
        }

        // The end of the integer was not found.
        NCBI_THROW!(CSeqDBException, eFileErr, "CBlastDbBlob::ReadVarInt: eof while reading integer.");
    }

    pub fn read_string(&mut self, fmt: EStringFormat) -> Result<string, CException> {
        let mut offset = self.m_read_offset;
        let r = self.x_read_string(fmt, &mut offset)?.to_vec();
        self.m_read_offset = offset;
        Ok(r)
    }

    pub fn read_string_at(&self, fmt: EStringFormat, mut offset: i32) -> Result<string, CException> {
        Ok(self.x_read_string(fmt, &mut offset)?.to_vec())
    }

    fn x_read_string(&self, fmt: EStringFormat, offsetp: &mut i32) -> Result<&[u8], CException> {
        let mut sz = 0;

        if fmt == eSize4 {
            sz = self.x_read_int_fixed::<4>(offsetp)? as i32;
        } else if fmt == eSizeVar {
            sz = self.x_read_var_int(offsetp)? as i32;
        }

        if fmt == eNUL {
            let ts = self.str();
            let begin = *offsetp as usize;
            let Some(len) = ts.get(begin..).and_then(|s| s.iter().position(|c| *c == 0)) else {
                NCBI_THROW!(CSeqDBException, eFileErr, "CBlastDbBlob::ReadString: Unterminated string.");
            };
            *offsetp += len as i32 + 1;
            Ok(&ts[begin..begin + len])
        } else {
            self.x_read_raw(sz, offsetp)
        }
    }

    fn x_read_raw(&self, size: i32, offsetp: &mut i32) -> Result<&[u8], CException> {
        debug_assert!(size >= 0);

        let s = self.str();

        let begin = *offsetp;
        let end = begin.wrapping_add(size);

        if begin > end || end > s.len() as i32 {
            NCBI_THROW!(CSeqDBException, eFileErr, "CBlastDbBlob::x_ReadRaw: hit end of data");
        }

        *offsetp = end;
        Ok(&s[begin as usize..end as usize])
    }

    /// Write a variable length integer; returns the offset after it.
    pub fn write_var_int(&mut self, x: i64) -> i32 {
        self.x_write_var_int(x, None)
    }

    pub fn write_var_int_at(&mut self, x: i64, mut offset: i32) -> i32 {
        self.x_write_var_int(x, Some(&mut offset))
    }

    fn x_write_var_int(&mut self, x: i64, mut offsetp: Option<&mut i32>) -> i32 {
        debug_assert!(((x >> 62) == -1) || ((x >> 62) == 0));

        // The integer is written from the end of the buffer to the front.
        let mut buf = [0u8; 16];
        let end_ptr = buf.len();
        let mut ptr = end_ptr;
        let mut ux = x.unsigned_abs();

        ptr -= 1;
        buf[ptr] = (ux & 0x3F) as u8;
        ux >>= 6;

        if x < 0 {
            // Decimal 40 in the original too, although the reader tests bit 0x40.
            buf[ptr] |= 40;
        }

        while ux != 0 {
            ptr -= 1;
            buf[ptr] = (ux & 0x7F) as u8 | 0x80;
            ux >>= 7;
        }

        let bytes = (end_ptr - ptr) as i32;

        self.x_write_raw(&buf[ptr..], offsetp.as_deref_mut());

        // The original adds the length to an offset that was advanced already.
        match offsetp {
            Some(offset) => bytes + *offset,
            None => self.m_write_offset,
        }
    }

    /// Compute bytes used for a variable length integer.
    pub fn var_int_size(x: i64) -> i32 {
        let mut bytes = 1;
        let mut ux = x.unsigned_abs() >> 6;

        while ux != 0 {
            ux >>= 7;
            bytes += 1;
        }

        bytes
    }

    /// Write string data to the blob; returns the number of bytes.
    pub fn write_string(&mut self, str: &[u8], fmt: EStringFormat) -> i32 {
        self.x_write_string(str, fmt, None)
    }

    pub fn write_string_at(&mut self, str: &[u8], fmt: EStringFormat, mut offset: i32) -> i32 {
        self.x_write_string(str, fmt, Some(&mut offset))
    }

    fn x_write_string(&mut self, str: &[u8], fmt: EStringFormat, mut offsetp: Option<&mut i32>) -> i32 {
        let start_off = offsetp.as_deref().copied().unwrap_or(self.m_write_offset);

        if fmt == eSize4 {
            self.x_write_int_fixed::<4>(str.len() as i64, offsetp.as_deref_mut());
        } else if fmt == eSizeVar {
            self.x_write_var_int(str.len() as i64, offsetp.as_deref_mut());
        }

        self.x_write_raw(str, offsetp.as_deref_mut());

        if fmt == eNUL {
            self.x_write_raw(&[0], offsetp.as_deref_mut());
        }

        let end_off = offsetp.as_deref().copied().unwrap_or(self.m_write_offset);

        end_off - start_off
    }

    pub fn read_raw(&mut self, size: i32) -> Result<&[u8], CException> {
        let mut offset = self.m_read_offset;
        self.x_read_raw(size, &mut offset)?;
        let begin = self.m_read_offset;
        self.m_read_offset = offset;
        Ok(&self.str()[begin as usize..offset as usize])
    }

    pub fn write_raw(&mut self, data: &[u8]) {
        self.x_write_raw(data, None);
    }

    pub fn write_raw_at(&mut self, data: &[u8], mut offset: i32) {
        self.x_write_raw(data, Some(&mut offset));
    }

    fn x_write_raw(&mut self, data: &[u8], offsetp: Option<&mut i32>) {
        let off = offsetp.as_deref().copied().unwrap_or(self.m_write_offset);
        debug_assert!(off >= 0);

        if !self.m_owner {
            self.x_copy();
        }

        // Overwrite what is there, extend for the rest; a gap is filled with zeros.
        let end = off as usize + data.len();
        if self.m_data_here.len() < end {
            self.m_data_here.resize(end, 0);
        }
        self.m_data_here[off as usize..end].copy_from_slice(data);

        *offsetp.unwrap_or(&mut self.m_write_offset) += data.len() as i32;
    }

    /// Copy referenced data to the blob itself.
    fn x_copy(&mut self) {
        debug_assert!(!self.m_owner);

        self.m_data_here = self.str().to_vec();
        self.m_owner = true;
        self.m_data_ref = kEmpty;
    }

    pub fn seek_write(&mut self, offset: i32) {
        self.m_write_offset = offset;
    }
    pub fn seek_read(&mut self, offset: i32) {
        self.m_read_offset = offset;
    }
    pub fn get_write_offset(&self) -> i32 {
        self.m_write_offset
    }
    pub fn get_read_offset(&self) -> i32 {
        self.m_read_offset
    }

    /// Align the blob to a multiple of a number of bytes.
    pub fn write_pad_bytes(&mut self, align: i32, fmt: EPadding) {
        let mut pads = if align != 0 { self.m_write_offset % align } else { 0 };

        if fmt == eSimple {
            // If no pads are needed, write no pads.
            pads = if pads != 0 { align - pads } else { 0 };

            for _ in 0..pads {
                self.x_write_raw(b"#", None);
            }
        } else {
            // With the string format there is at least the NUL.
            pads = align - pads;

            for _ in 1..pads {
                self.x_write_raw(b"#", None);
            }

            self.x_write_raw(&[0], None);
        }

        debug_assert!(self.m_write_offset % align == 0);
    }

    /// Skip bytes until the read offset is aligned.
    pub fn skip_pad_bytes(&mut self, align: i32, fmt: EPadding) -> Result<(), CException> {
        if fmt == eString {
            // This format makes alignment superfluous when reading.
            self.read_string(eNUL)?;
        } else {
            let mut pads = if align != 0 { self.m_read_offset % align } else { 0 };
            pads = if pads != 0 { align - pads } else { 0 };

            let ok = self.read_raw(pads)?.iter().all(|c| *c == b'#');
            SEQDB_FILE_ASSERT!(ok);
        }
        Ok(())
    }
}
