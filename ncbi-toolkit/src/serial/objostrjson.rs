//! serial/objostrjson: writing of objects as JSON.
//!
//! Left out: what only types from a DTD or an XML schema have (attribute lists, members without a tag, any content, nil
//! values), JSONP, and other forms of bytes than hexadecimal text.
use super::objostrasn::COStreamBuffer;
use super::*;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistr_utf8::{CUtf8, EEncoding, EEncoding::*};

const DBL_DIG: u32 = 15;
const HEX: &[u8; 16] = b"0123456789ABCDEF";

pub struct CObjectOStreamJson {
    m_output: COStreamBuffer,
    m_block_start: bool,
    m_expect_value: bool,
    m_string_encoding: EEncoding,
    m_preserve_key_names: bool,
}

impl Default for CObjectOStreamJson {
    fn default() -> Self {
        Self::new()
    }
}

impl CObjectOStreamJson {
    pub fn new() -> Self {
        CObjectOStreamJson { m_output: COStreamBuffer::new(), m_block_start: false, m_expect_value: false, m_string_encoding: eEncoding_UTF8, m_preserve_key_names: false }
    }

    pub fn set_default_string_encoding(&mut self, enc: EEncoding) {
        self.m_string_encoding = enc;
    }

    /// `PreserveKeyNames()`: a dash in a name stays a dash.
    pub fn preserve_key_names(&mut self) {
        self.m_preserve_key_names = true;
    }

    /// `Write()`
    pub fn write<T: CSerialObject>(&mut self, object: &T) -> Result<(), CException> {
        // WriteFileHeader
        self.start_block();
        self.m_output.put_eol(true);
        self.write_key(T::NAME)?;
        object.write_object(self)?;
        // EndOfWrite
        self.end_block();
        self.m_output.put_eol(true);
        self.m_output.flush_buffer(true);
        Ok(())
    }

    /// `WriteObject()`: without a header
    pub fn write_object<T: CSerialObject>(&mut self, object: &T) -> Result<(), CException> {
        object.write_object(self)?;
        self.m_output.flush_buffer(true);
        Ok(())
    }

    /// `Write()` of `CBlastOStreamJson` in blastxml2_format.cpp, which has another header and end
    pub fn write_indented<T: CSerialObject>(&mut self, object: &T) -> Result<(), CException> {
        self.m_output.inc_indent_level();
        object.write_object(self)?;
        self.m_output.dec_indent_level();
        self.m_output.put_eol(true);
        self.m_output.flush_buffer(true);
        Ok(())
    }

    pub fn into_bytes(self) -> Vec<u8> {
        self.m_output.m_output
    }

    fn write_escaped_char(&mut self, c: u8, enc_in: EEncoding) {
        match c {
            b'"' => self.m_output.put_string(b"\\\""),
            b'\\' => self.m_output.put_string(b"\\\\"),
            _ if c < 0x20 || (c >= 0x80 && enc_in != eEncoding_UTF8) => {
                self.m_output.put_string(b"\\u00");
                self.m_output.put_char(HEX[c as usize >> 4]);
                self.m_output.put_char(HEX[c as usize & 0xF]);
            }
            _ => self.m_output.put_char(c),
        }
    }

    fn write_encoded_char(&mut self, c: u8, t: EStringType) -> Result<(), CException> {
        let enc_in = if t == eStringTypeUTF8 { eEncoding_UTF8 } else { self.m_string_encoding };
        if enc_in == eEncoding_UTF8 || enc_in == eEncoding_Unknown || c & 0x80 == 0 {
            self.write_escaped_char(c, enc_in);
        } else {
            for t in CUtf8::char_as_utf8(c, enc_in)? {
                self.m_output.put_char(t);
            }
        }
        Ok(())
    }

    fn x_write_string(&mut self, value: &[u8], t: EStringType) -> Result<(), CException> {
        self.m_output.put_char(b'"');
        // up to a NUL, like c_str()
        for &c in value.iter().take_while(|&&c| c != 0) {
            self.write_encoded_char(c, t)?;
        }
        self.m_output.put_char(b'"');
        Ok(())
    }

    fn write_key(&mut self, key: &str) -> Result<(), CException> {
        if self.m_preserve_key_names {
            self.x_write_string(key.as_bytes(), eStringTypeVisible)?;
        } else {
            self.x_write_string(key.replace('-', "_").as_bytes(), eStringTypeVisible)?;
        }
        self.name_separator();
        Ok(())
    }

    fn write_keyword_value(&mut self, value: &[u8]) {
        self.m_output.put_string(value);
        self.m_expect_value = false;
    }

    fn start_block(&mut self) {
        self.begin(b'{');
    }

    fn end_block(&mut self) {
        self.end(b'}');
    }

    /// `StartBlock()` and `BeginArray()`
    fn begin(&mut self, c: u8) {
        self.m_output.put_char(c);
        self.m_output.inc_indent_level();
        self.m_block_start = true;
        self.m_expect_value = false;
    }

    /// `EndBlock()` and `EndArray()`
    fn end(&mut self, c: u8) {
        self.m_output.dec_indent_level();
        self.m_output.put_eol(true);
        self.m_output.put_char(c);
        self.m_block_start = false;
        self.m_expect_value = false;
    }

    fn next_element(&mut self) {
        if self.m_block_start {
            self.m_block_start = false;
        } else {
            self.m_output.put_char(b',');
        }
        self.m_output.put_eol(true);
        self.m_expect_value = true;
    }

    fn name_separator(&mut self) {
        self.m_output.put_char(b':');
        self.m_output.put_char(b' ');
        self.m_expect_value = true;
    }

    /// `WriteMemberId()`; names from a specification are ASCII.
    fn write_member_id(&mut self, name: &'static str) {
        self.m_output.put_char(b'"');
        if self.m_preserve_key_names {
            self.m_output.put_string(name.as_bytes());
        } else {
            self.m_output.put_string(name.replace('-', "_").as_bytes());
        }
        self.m_output.put_char(b'"');
        self.name_separator();
    }

    fn throw_error(&self, message: &str) -> CException {
        let msg = format!("line {}: {message}", self.m_output.get_line());
        CException::new(file!(), line!(), "CSerialException", CSerialException::eInvalidData, msg.into_bytes())
    }
}

impl CObjectOStream for CObjectOStreamJson {
    const WRITING_DEFAULT_VALUES_ENFORCED: bool = true;

    fn begin_class(&mut self, _name: &'static str, _random_order: bool) {
        self.start_block();
    }

    fn end_class(&mut self) {
        self.end_block();
    }

    fn begin_class_member(&mut self, name: &'static str, _index: usize, _member_type: &CTypeInfo) {
        if self.m_expect_value {
            return;
        }
        self.next_element();
        self.write_member_id(name);
    }

    fn end_class_member(&mut self) {
        self.m_expect_value = false;
    }

    fn begin_choice(&mut self, _name: &'static str) {
        self.start_block();
    }

    fn end_choice(&mut self) {
        self.end_block();
    }

    fn begin_choice_variant(&mut self, name: &'static str, _index: usize, _variant_type: &CTypeInfo) {
        self.next_element();
        self.write_member_id(name);
    }

    fn end_choice_variant(&mut self) {
        self.m_expect_value = false;
    }

    fn begin_container(&mut self, _random_order: bool) {
        self.begin(b'[');
    }

    fn begin_container_element(&mut self, _element_type: &CTypeInfo) {
        self.next_element();
    }

    fn end_container(&mut self) {
        self.end(b']');
    }

    fn write_number(&mut self, v: i128) {
        self.write_keyword_value(v.to_string().as_bytes());
    }

    fn write_enum<V: CEnumeratedTypeValues>(&mut self, value: i32) -> Result<(), CException> {
        if V::IS_INTEGER {
            // m_WriteNamedIntegersByValue
            self.write_number(value as i128);
            return Ok(());
        }
        match V::find_name(value) {
            Some(name) => self.write_string(&name.into(), eStringTypeVisible),
            None => crate::NCBI_THROW!(CSerialException, eInvalidData, format!("invalid value of enumerated type {}: {value}", V::NAME)),
        }
    }

    fn write_bool(&mut self, v: bool) {
        self.write_keyword_value(if v { b"true" } else { b"false" });
    }

    fn write_double(&mut self, data: f64) -> Result<(), CException> {
        if data.is_nan() {
            return Err(self.throw_error("invalid double: not a number"));
        }
        if data.is_infinite() {
            return Err(self.throw_error("invalid double: infinite"));
        }
        self.write_keyword_value(&NStr::double_to_string_posix(data, DBL_DIG));
        Ok(())
    }

    fn write_null(&mut self) {
        if self.m_expect_value {
            self.write_keyword_value(b"null");
        }
    }

    fn write_string(&mut self, v: &string, t: EStringType) -> Result<(), CException> {
        self.x_write_string(v, t)?;
        self.m_expect_value = false;
        Ok(())
    }

    fn write_string_store(&mut self, v: &string) -> Result<(), CException> {
        self.write_string(v, eStringTypeVisible)
    }

    fn write_byte_block(&mut self, v: &[u8]) {
        self.m_output.put_char(b'"');
        for &c in v {
            self.m_output.put_char(HEX[c as usize >> 4]);
            self.m_output.put_char(HEX[c as usize & 0xf]);
        }
        self.m_output.put_char(b'"');
    }

    fn write_bit_string(&mut self, v: &[bool]) {
        self.m_output.put_char(b'"');
        for &b in v {
            self.m_output.put_char(if b { b'1' } else { b'0' });
        }
        self.m_output.put_string(b"B\"");
    }
}
