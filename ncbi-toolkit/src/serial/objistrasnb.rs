//! serial/objistrasnb: reading of binary ASN.1 (BER with NCBI's automatic tagging).
use super::frames::*;
use super::*;
use crate::corelib::ncbidiag::{eDiag_Error, eDiag_Warning, err_post_x};
use crate::corelib::ncbistr::NStr;
use std::sync::Once;

const NCBI_ERRCODE_Serial_IStream: i32 = 803;

pub(super) const eBoolean: u8 = 1;
pub(super) const eInteger: u8 = 2;
pub(super) const eBitString: u8 = 3;
pub(super) const eOctetString: u8 = 4;
pub(super) const eNull: u8 = 5;
pub(super) const eReal: u8 = 9;
pub(super) const eEnumerated: u8 = 10;
pub(super) const eUTF8String: u8 = 12;
pub(super) const eSequence: u8 = 16;
pub(super) const eSet: u8 = 17;
pub(super) const eVisibleString: u8 = 26;
pub(super) const eLongTag: u8 = 31;
pub(super) const eApplication: u8 = 0x40;
pub(super) const eConstructed: u8 = 0x20;
pub(super) const eContextSpecific: u8 = 0x80;
/// `MakeTagByte(eApplication, ePrimitive, eStringStore)`
pub(super) const STRING_STORE_TAG: u8 = eApplication | 1;
pub(super) const eIndefiniteLengthByte: u8 = 0x80;

pub(super) const eDecimalEncoding: u8 = 0xC0;
pub(super) const ePositiveInfinity: u8 = 0x40;
pub(super) const eNegativeInfinity: u8 = 0x41;
pub(super) const eNotANumber: u8 = 0x42;
pub(super) const eNegativeZero: u8 = 0x43;

const kMaxDoubleLength: usize = 256;

/// What to do with characters that a VisibleString can't have.
#[derive(Clone, Copy, PartialEq)]
pub enum EFixNonPrint {
    /// skip, post no error message
    eFNP_Skip,
    /// pass through unchanged, post no error message
    eFNP_Allow,
    /// replace with '#' silently
    eFNP_Replace,
    /// replace with '#', post an error of severity ERROR
    eFNP_ReplaceAndWarn,
    /// throw an exception
    eFNP_Throw,
}
pub use EFixNonPrint::*;
/// Built-in value of the parameters SERIAL/WRONG_CHARS_READ and _WRITE.
pub const eFNP_Default: EFixNonPrint = eFNP_ReplaceAndWarn;

pub(super) fn good_visible_char(c: u8) -> bool {
    (b' '..=b'~').contains(&c)
}

/// None if the character is to be left out. The original's message also tells where it was found.
pub(super) fn replace_visible_char(c: u8, fix_method: EFixNonPrint, str: &[u8]) -> Result<Option<u8>, CException> {
    let message = || [format!("Bad char [0x{c:X}] in string\n").as_bytes(), str].concat();
    match fix_method {
        eFNP_Skip => return Ok(None),
        eFNP_Allow => return Ok(Some(c)),
        eFNP_Replace => {}
        eFNP_ReplaceAndWarn => err_post_x(NCBI_ERRCODE_Serial_IStream, 7, eDiag_Error, &message()),
        eFNP_Throw => crate::NCBI_THROW!(CSerialException, eFormatError, message()),
    }
    Ok(Some(b'#'))
}

fn tag_to_string(byte: u8) -> String {
    let cls = ["", "application/", "contextspecific/", "private/"][(byte >> 6) as usize];
    let con = if byte & eConstructed != 0 { "constructed/" } else { "" };
    let v = byte & 0x1f;
    let v = if byte >> 6 == 0 {
        match v {
            0 => "None",
            1 => "Boolean",
            2 => "Integer",
            3 => "BitString",
            4 => "OctetString",
            5 => "Null",
            6 => "ObjectIdentifier",
            7 => "ObjectDescriptor",
            8 => "External",
            9 => "Real",
            10 => "Enumerated",
            12 => "UTF8String",
            16 => "Sequence",
            17 => "Set",
            18 => "NumericString",
            19 => "PrintableString",
            20 => "TeletextString",
            21 => "VideotextString",
            22 => "IA5String",
            23 => "UTCTime",
            24 => "GeneralizedTime",
            25 => "GraphicString",
            26 => "VisibleString",
            27 => "GeneralString",
            _ => "unknown",
        }
        .to_string()
    } else {
        v.to_string()
    };
    format!("{cls}{con}{v} ({byte})")
}

/// Reads from a buffer that holds all input.
pub struct CObjectIStreamAsnBinary<'a> {
    m_input: &'a [u8],
    m_pos: usize,
    m_fix_method: EFixNonPrint,
    /// End of the innermost element with a definite length, 0 if its length is indefinite.
    m_current_data_limit: usize,
    m_data_limits: Vec<usize>,
    /// `SetSkipUnknownMembers()`, `SetSkipUnknownVariants()`
    m_skip_unknown: bool,
    m_bad: bool,
}

type R<T> = Result<T, CException>;

impl<'a> CObjectIStreamAsnBinary<'a> {
    /// The same reader with its data somewhere else
    pub fn with_buffer(self, buffer: &[u8]) -> CObjectIStreamAsnBinary<'_> {
        let CObjectIStreamAsnBinary { m_input: _, m_pos, m_fix_method, m_current_data_limit, m_data_limits, m_skip_unknown, m_bad } = self;
        CObjectIStreamAsnBinary { m_input: buffer, m_pos, m_fix_method, m_current_data_limit, m_data_limits, m_skip_unknown, m_bad }
    }

    pub fn new(buffer: &'a [u8], how: EFixNonPrint) -> Self {
        CObjectIStreamAsnBinary { m_input: buffer, m_pos: 0, m_fix_method: how, m_current_data_limit: 0, m_data_limits: Vec::with_capacity(16), m_skip_unknown: false, m_bad: false }
    }

    /// `SetSkipUnknownMembers(eSerialSkipUnknown_Yes)`, `SetSkipUnknownVariants(eSerialSkipUnknown_Yes)`
    pub fn set_skip_unknown(&mut self) {
        self.m_skip_unknown = true;
    }

    /// `GetStreamPos()`
    pub fn get_stream_pos(&self) -> usize {
        self.m_pos
    }

    pub fn end_of_data(&self) -> bool {
        self.m_pos >= self.m_input.len()
    }

    /// `in >> object`
    pub fn read<T: CSerialObject>(&mut self) -> R<T> {
        // ReadFileHeader: there must be something
        self.peek().and_then(|_| T::read_object(self)).map_err(|e| e.frame(eFrameNamed(T::NAME)).end_of_frames(0, None, |code, msg| self.throw_error(code, String::from_utf8_lossy(&msg).into())))
    }

    /// The stream that the data are from failed at their end.
    pub fn set_bad(&mut self) {
        self.m_bad = true;
    }

    #[inline]
    fn peek(&self) -> R<u8> {
        match self.m_input.get(self.m_pos) {
            Some(&b) => Ok(b),
            None => Err(end_of_buffer(self.m_bad)),
        }
    }

    #[inline]
    fn read_byte(&mut self) -> R<u8> {
        let b = self.peek()?;
        self.m_pos += 1;
        Ok(b)
    }

    fn read_bytes(&mut self, count: usize) -> R<&'a [u8]> {
        if count > self.m_input.len() - self.m_pos {
            self.m_pos = self.m_input.len();
            return Err(end_of_buffer(self.m_bad));
        }
        let b = &self.m_input[self.m_pos..self.m_pos + count];
        self.m_pos += count;
        Ok(b)
    }

    fn format_error<T>(&self, msg: String) -> R<T> {
        Err(self.throw_error(CSerialException::eFormatError, msg))
    }

    fn expect_sys_tag_byte(&mut self, tag: u8) -> R<()> {
        let got = self.peek()?;
        if got != tag {
            return self.format_error(format!("unexpected tag: {}, should be: {}", tag_to_string(got), tag_to_string(tag)));
        }
        self.m_pos += 1;
        Ok(())
    }

    /// `ExpectTag()` for the tag of a class or container
    fn expect_container_tag(&mut self, tag: u8) -> R<()> {
        let got = self.peek()?;
        if got != tag {
            let first = self.read_tag(eConstructed)?;
            return self.format_error(format!("Unexpected tag: {first}, expected: {}", tag & 0x1f));
        }
        self.m_pos += 1;
        Ok(())
    }

    /// Reads a member or variant tag: `[n]`, context specific and constructed.
    #[inline]
    fn read_context_tag(&mut self) -> R<usize> {
        self.read_tag(eContextSpecific | eConstructed)
    }

    fn read_tag(&mut self, class: u8) -> R<usize> {
        let first = self.peek()?;
        if first & 0xE0 != class {
            return self.format_error(format!("unexpected tag: {}, should be {}", tag_to_string(first), tag_to_string(class)));
        }
        self.m_pos += 1;
        if first & 0x1f != eLongTag {
            return Ok((first & 0x1f) as usize);
        }
        let mut tag = 0usize;
        loop {
            if tag >= 1 << 24 {
                return Err(self.throw_error(CSerialException::eOverflow, format!("tag number is too big: {tag}")));
            }
            let byte = self.read_byte()?;
            tag = (tag << 7) | (byte & 0x7f) as usize;
            if byte & 0x80 == 0 {
                return Ok(tag);
            }
        }
    }

    fn read_length(&mut self) -> R<usize> {
        let byte = self.read_byte()?;
        if byte < 0x80 {
            return Ok(byte as usize);
        }
        self.read_length_long(byte)
    }

    fn read_length_long(&mut self, byte: u8) -> R<usize> {
        let mut length_length = (byte - 0x80) as usize;
        if length_length == 0 {
            return self.format_error("unexpected indefinite length".into());
        }
        if length_length > size_of::<usize>() {
            return Err(self.throw_error(CSerialException::eOverflow, "length overflow".into()));
        }
        let mut length = self.read_byte()? as usize;
        if length == 0 {
            return self.format_error("illegal length start".into());
        }
        length_length -= 1;
        while length_length > 0 {
            length = (length << 8) | self.read_byte()? as usize;
            length_length -= 1;
        }
        Ok(length)
    }

    fn read_short_length(&mut self) -> R<usize> {
        let byte = self.read_byte()?;
        if byte >= 0x80 {
            return self.format_error("ShortLength expected".into());
        }
        Ok(byte as usize)
    }

    fn expect_short_length(&mut self, length: usize) -> R<()> {
        let got = self.read_short_length()?;
        if got != length {
            return self.format_error(format!("unexpected length: {got}, should be: {length}"));
        }
        Ok(())
    }

    /// Despite the name, a definite length is accepted as well.
    fn expect_indefinite_length(&mut self) -> R<()> {
        let len = self.read_byte()?;
        self.m_data_limits.push(self.m_current_data_limit);
        self.m_current_data_limit = if len == eIndefiniteLengthByte {
            0
        } else {
            let length = if len > eIndefiniteLengthByte { self.read_length_long(len)? } else { len as usize };
            self.m_pos.saturating_add(length)
        };
        Ok(())
    }

    fn have_more_elements(&self) -> R<bool> {
        if self.m_current_data_limit != 0 {
            return Ok(self.m_current_data_limit > self.m_pos);
        }
        Ok(self.peek()? != 0)
    }

    fn expect_end_of_content(&mut self) -> R<()> {
        let ok = if self.m_current_data_limit != 0 {
            self.m_current_data_limit == self.m_pos
        } else if self.m_input[self.m_pos..].starts_with(&[0, 0]) {
            self.m_pos += 2;
            true
        } else {
            false
        };
        if !ok {
            return self.format_error("EndOfContentsByte expected".into());
        }
        self.m_current_data_limit = self.m_data_limits.pop().unwrap();
        Ok(())
    }

    /// `PeekAnyTagFirstByte()`, whether the tag is constructed
    fn read_any_tag(&mut self) -> R<bool> {
        let first = self.read_byte()?;
        if first & 0x1f == eLongTag {
            while self.read_byte()? & 0x80 != 0 {}
        }
        Ok(first & eConstructed != 0)
    }

    fn skip_any_content(&mut self) -> R<()> {
        let mut depth = 0;
        loop {
            if depth != 0 && !self.have_more_elements()? {
                self.expect_end_of_content()?;
                depth -= 1;
            } else if self.read_any_tag()? && self.peek()? == eIndefiniteLengthByte {
                self.expect_indefinite_length()?;
                depth += 1;
            } else {
                let length = self.read_length()?;
                self.read_bytes(length)?;
            }
            if depth == 0 {
                return Ok(());
            }
        }
    }

    fn unexpected_member<T>(&self, tag: usize, names: &[&'static str]) -> R<T> {
        let mut message = format!("unexpected member: [{tag}], should be one of: ");
        for (i, n) in names.iter().enumerate() {
            message += &format!("{n}[{i}] ");
        }
        self.format_error(message)
    }

    /// `ReadStdSigned` and `ReadStdUnsigned`
    fn read_std(&mut self, size: usize, signed: bool) -> R<i128> {
        let mut length = self.read_short_length()?;
        if length == 0 {
            return self.format_error("zero length of number".into());
        }
        let overflow = |s: &Self| Err(s.throw_error(CSerialException::eOverflow, "overflow error".into()));
        let mut n: i128;
        if signed {
            if length > size {
                // skip
                let c = self.read_byte()? as i8;
                if c != 0 && c != -1 {
                    return overflow(self);
                }
                length -= 1;
                while length > size {
                    length -= 1;
                    if self.read_byte()? as i8 != c {
                        return overflow(self);
                    }
                }
                n = self.read_byte()? as i8 as i128;
                if (n ^ c as i128) & 0x80 != 0 {
                    return overflow(self);
                }
            } else {
                n = self.read_byte()? as i8 as i128;
            }
            length -= 1;
        } else {
            n = 0;
            if length == size && self.peek()? & 0x80 != 0 {
                return overflow(self);
            }
            while length > size {
                length -= 1;
                if self.read_byte()? != 0 {
                    return overflow(self);
                }
            }
        }
        while length > 0 {
            length -= 1;
            n = (n << 8) | self.read_byte()? as i128;
        }
        Ok(n)
    }

    fn read_string_value(&mut self, fix_method: EFixNonPrint) -> R<string> {
        let length = self.read_length()?;
        let s = self.read_bytes(length)?;
        if fix_method == eFNP_Allow || s.iter().all(|&c| good_visible_char(c)) {
            return Ok(s.to_vec());
        }
        let mut fixed = string::with_capacity(length);
        for &c in s {
            if good_visible_char(c) {
                fixed.push(c);
            } else if let Some(c) = replace_visible_char(c, fix_method, s)? {
                fixed.push(c);
            }
        }
        Ok(fixed)
    }
}

impl CObjectIStream for CObjectIStreamAsnBinary<'_> {
    fn begin_class(&mut self, _: &'static str, random_order: bool) -> R<()> {
        self.expect_container_tag(eConstructed | if random_order { eSet } else { eSequence })?;
        self.expect_indefinite_length()
    }

    fn begin_class_member(&mut self, names: &[&'static str], _items: TItems, pos: usize) -> R<Option<usize>> {
        if !self.have_more_elements()? {
            return Ok(None);
        }
        let tag = self.read_context_tag()?;
        self.expect_indefinite_length()?;
        if tag < pos || tag >= names.len() {
            if self.m_skip_unknown {
                self.skip_any_content()?;
                self.expect_end_of_content()?;
                return self.begin_class_member(names, _items, pos);
            }
            return self.unexpected_member(tag, names);
        }
        Ok(Some(tag))
    }

    fn end_class_member(&mut self) -> R<()> {
        self.expect_end_of_content()
    }

    fn end_class(&mut self) -> R<()> {
        self.expect_end_of_content()
    }

    fn begin_choice_variant(&mut self, names: &[&'static str], _items: TItems) -> R<usize> {
        let tag = self.read_context_tag()?;
        self.expect_indefinite_length()?;
        if tag >= names.len() {
            if self.m_skip_unknown {
                // no variant will be set
                self.skip_any_content()?;
                return Ok(usize::MAX);
            }
            return self.unexpected_member(tag, names);
        }
        Ok(tag)
    }

    fn end_choice_variant(&mut self) -> R<()> {
        self.expect_end_of_content()
    }

    fn begin_container(&mut self, random_order: bool, _: &CTypeInfo) -> R<()> {
        self.begin_class("", random_order)
    }

    fn begin_container_element(&mut self, _: &CTypeInfo) -> R<bool> {
        self.have_more_elements()
    }

    fn end_container(&mut self, _: &CTypeInfo) -> R<()> {
        self.expect_end_of_content()
    }

    fn read_number(&mut self, size: usize, signed: bool) -> R<i128> {
        // C-toolkit programs tag big integers differently.
        if self.peek()? == eApplication | eInteger {
            self.m_pos += 1;
        } else {
            self.expect_sys_tag_byte(eInteger)?;
        }
        self.read_std(size, signed)
    }

    fn read_enum<V: CEnumeratedTypeValues>(&mut self) -> R<i32> {
        if V::IS_INTEGER {
            // allow any integer
            return Ok(self.read_number(4, true)? as i32);
        }
        // enum element by value
        self.expect_sys_tag_byte(eEnumerated)?;
        let value = self.read_std(4, true)? as i32;
        if V::find_name(value).is_none() {
            return Err(self.throw_error(CSerialException::eInvalidData, format!("invalid value of enumerated type {}: {value}", V::NAME)));
        }
        Ok(value)
    }

    fn read_bool(&mut self) -> R<bool> {
        self.expect_sys_tag_byte(eBoolean)?;
        self.expect_short_length(1)?;
        Ok(self.read_byte()? != 0)
    }

    fn read_double(&mut self) -> R<f64> {
        self.expect_sys_tag_byte(eReal)?;
        let length = self.read_length()?;
        if length == 0 {
            return Ok(0.0);
        }
        if length == 1 {
            return match self.read_byte()? {
                ePositiveInfinity => Ok(f64::INFINITY),
                eNegativeInfinity => Ok(f64::NEG_INFINITY),
                eNotANumber => Ok(f64::NAN),
                eNegativeZero => Ok(-0.0),
                _ => self.format_error("Unrecognized REAL data".into()),
            };
        }
        if length > kMaxDoubleLength {
            return self.format_error(format!("too long REAL data: length > {kMaxDoubleLength}"));
        }
        let t = self.read_byte()?;
        if t & eDecimalEncoding != 0 {
            return Err(self.throw_error(CSerialException::eNotImplemented, format!("Unsupported encoding of REAL data: encoding = {t}")));
        }
        let buffer = self.read_bytes(length - 1)?;
        let (result, used) = NStr::string_to_double_posix(buffer, NStr::fDecimalPosixFinite);
        if used != buffer.len() && buffer[used] != 0 {
            return self.format_error("bad REAL data string".into());
        }
        Ok(result)
    }

    fn read_null(&mut self) -> R<()> {
        self.expect_sys_tag_byte(eNull)?;
        self.expect_short_length(0)
    }

    fn read_string(&mut self, t: EStringType) -> R<string> {
        let (tag, other) = if t == eStringTypeUTF8 { (eUTF8String, eVisibleString) } else { (eVisibleString, eUTF8String) };
        if self.peek()? == other {
            if t == eStringTypeVisible {
                static ONCE: Once = Once::new();
                ONCE.call_once(|| {
                    err_post_x(
                        NCBI_ERRCODE_Serial_IStream,
                        10,
                        eDiag_Warning,
                        b"CObjectIStreamAsnBinary: UTF8String data for VisibleString member, ASN.1 specification may need an update",
                    )
                });
            }
            self.m_pos += 1;
        } else {
            self.expect_sys_tag_byte(tag)?;
        }
        self.read_string_value(if t == eStringTypeVisible { self.m_fix_method } else { eFNP_Allow })
    }

    fn read_string_store(&mut self) -> R<string> {
        self.expect_sys_tag_byte(STRING_STORE_TAG)?;
        self.read_string_value(eFNP_Allow)
    }

    fn read_byte_block(&mut self) -> R<Vec<u8>> {
        match self.peek()? {
            eOctetString => {
                self.m_pos += 1;
                let length = self.read_length()?;
                Ok(self.read_bytes(length)?.to_vec())
            }
            eBitString => {
                self.m_pos += 1;
                let length = self.read_length()?;
                Ok(self.read_bytes(length)?.get(1..).unwrap_or_default().to_vec())
            }
            _ => self.format_error("Unable to identify the type of byte block".into()),
        }
    }

    fn read_bit_string(&mut self) -> R<Vec<bool>> {
        self.expect_sys_tag_byte(eBitString)?;
        let length = self.read_length()?;
        let b = self.read_bytes(length)?;
        if length == 0 {
            return Ok(Vec::new());
        }
        let bits = (length - 1) * 8;
        let unused = b[0] as usize;
        Ok((0..bits.saturating_sub(unused)).map(|i| b[1 + i / 8] >> (7 - i % 8) & 1 != 0).collect())
    }

    fn throw_error(&self, code: i32, msg: String) -> CException {
        CException::new(file!(), line!(), "CSerialException", code, format!("byte {}: {msg}", self.m_pos).into_bytes()).code_string(CSerialException::get_err_code_string(code))
    }
}
