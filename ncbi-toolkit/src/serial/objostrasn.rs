//! serial/objostrasn: writing of text ASN.1, with `COStreamBuffer` of util/strbuffer.
//!
//! Left out: type aliases, attribute lists and object references, which BLAST's types don't have.
use super::objistrasnb::{EFixNonPrint, eFNP_Allow, good_visible_char, replace_visible_char};
use super::*;
use crate::corelib::ncbistr::NStr;

const DBL_DIG: usize = 15;
const KInitialBufferSize: usize = 4096;

/// Where lines are broken depends on what is still in the buffer, so its borders are kept,
/// although all output stays in memory.
pub(super) struct COStreamBuffer {
    pub(super) m_output: Vec<u8>,
    /// Start of the buffer in `m_output`.
    m_buffer: usize,
    m_buffer_size: usize,
    pub(super) m_indent_level: usize,
    m_line_length: usize,
    pub(super) m_back_limit: usize,
}

impl COStreamBuffer {
    pub(super) fn new() -> Self {
        COStreamBuffer { m_output: Vec::new(), m_buffer: 0, m_buffer_size: KInitialBufferSize, m_indent_level: 0, m_line_length: 0, m_back_limit: 0 }
    }

    pub(super) fn flush_buffer(&mut self, full_buffer: bool) {
        let used = self.m_output.len() - self.m_buffer;
        if full_buffer {
            self.m_buffer += used;
        } else if used >= self.m_back_limit {
            self.m_buffer += used - self.m_back_limit;
        }
    }

    #[inline]
    fn reserve(&mut self, count: usize) {
        if self.m_output.len() + count > self.m_buffer + self.m_buffer_size {
            self.do_reserve(count);
        }
    }

    fn do_reserve(&mut self, count: usize) {
        self.flush_buffer(false);
        // realloc too small buffer
        let need_size = self.m_output.len() - self.m_buffer + count;
        while self.m_buffer_size < need_size {
            self.m_buffer_size *= 2;
        }
    }

    #[inline]
    pub(super) fn put_char(&mut self, c: u8) {
        self.reserve(1);
        self.m_line_length += 1;
        self.m_output.push(c);
    }

    pub(super) fn put_string(&mut self, s: &[u8]) {
        if s.len() < 1024 {
            self.reserve(s.len());
            self.m_line_length += s.len();
            self.m_output.extend_from_slice(s);
        } else {
            self.write(s);
        }
    }

    /// Long text doesn't count for the length of the line.
    fn write(&mut self, mut data: &[u8]) {
        while !data.is_empty() {
            let mut available = self.m_buffer + self.m_buffer_size - self.m_output.len();
            if available == 0 {
                self.flush_buffer(false);
                available = self.m_buffer + self.m_buffer_size - self.m_output.len();
            }
            let n = available.min(data.len());
            self.m_output.extend_from_slice(&data[..n]);
            data = &data[n..];
        }
    }

    pub(super) fn put_eol(&mut self, indent: bool) {
        self.reserve(1);
        self.m_output.push(b'\n');
        self.m_line_length = 0;
        if indent {
            self.put_indent();
        }
    }

    pub(super) fn put_indent(&mut self) {
        let count = self.m_indent_level;
        self.reserve(count);
        self.m_line_length += count;
        self.m_output.resize(self.m_output.len() + count, b' ');
    }

    pub(super) fn inc_indent_level(&mut self) {
        self.m_indent_level += 2;
    }

    pub(super) fn dec_indent_level(&mut self) {
        self.m_indent_level -= 2;
    }

    /// Takes back the last character, which is `c`.
    pub(super) fn back_char(&mut self, c: u8) {
        let last = self.m_output.pop();
        debug_assert!(last == Some(c));
    }

    /// `GetLine()`
    pub(super) fn get_line(&self) -> usize {
        1 + self.m_output.iter().filter(|&&c| c == b'\n').count()
    }

    fn put_eol_at_word_end(&mut self, line_length: usize) {
        self.reserve(1);
        let mut line_pos = self.m_line_length;
        let mut pos = self.m_output.len();
        let mut good_place = false;
        let b = &self.m_output;
        while pos > self.m_buffer && line_pos > 0 {
            pos -= 1;
            line_pos -= 1;
            if line_pos <= line_length && (matches!(b[pos], b' ' | 9..=13) || b[pos] == b'\'') {
                good_place = true;
                break;
            } else if b[pos] == b'\n' || b[pos] == b'"' {
                // no suitable space found
                break;
            }
        }
        // Prevent insertion of more than one '\n'
        if pos > self.m_buffer && b[pos - 1] == b'\n' {
            good_place = false;
        }
        if !good_place {
            // no suitable space found
            if line_pos < line_length {
                pos += line_length - line_pos;
                line_pos = line_length;
            }
            // assure we will not break double ""
            while pos > self.m_buffer && b[pos - 1] == b'"' {
                pos -= 1;
                line_pos = line_pos.wrapping_sub(1);
            }
            if pos == self.m_buffer {
                // it's possible that whole buffer consists of quotes
                while pos < b.len() && b[pos] == b'"' {
                    pos += 1;
                }
            }
        }
        // split there: insert '\n'
        self.m_line_length = self.m_output.len() - pos;
        self.m_output.insert(pos, b'\n');
    }

    #[inline]
    fn wrap_at(&mut self, line_length: usize, keep_word: bool) {
        if keep_word {
            if self.m_line_length > line_length {
                self.put_eol_at_word_end(line_length);
            }
        } else if self.m_line_length >= line_length {
            self.put_eol(false);
        }
    }
}

pub struct CObjectOStreamAsn {
    m_output: COStreamBuffer,
    m_fix_method: EFixNonPrint,
    m_block_start: bool,
}

const HEX: &[u8; 16] = b"0123456789ABCDEF";

impl CObjectOStreamAsn {
    pub fn new(how: EFixNonPrint) -> Self {
        let mut m_output = COStreamBuffer::new();
        m_output.m_back_limit = 80;
        CObjectOStreamAsn { m_output, m_fix_method: how, m_block_start: false }
    }

    /// `out << object`
    pub fn write<T: CSerialObject>(&mut self, object: &T) -> Result<(), CException> {
        self.write_file_header(T::NAME);
        self.write_no_file_header(object)
    }

    /// `Write(object, eNoFileHeader)`
    pub fn write_no_file_header<T: CSerialObject>(&mut self, object: &T) -> Result<(), CException> {
        object.write_object(self)?;
        // EndOfWrite
        self.m_output.flush_buffer(true);
        self.m_output.put_string(b"\n");
        self.m_output.flush_buffer(true);
        Ok(())
    }

    pub fn into_bytes(self) -> Vec<u8> {
        self.m_output.m_output
    }

    fn write_file_header(&mut self, name: &str) {
        self.m_output.put_string(name.as_bytes());
        self.m_output.put_string(b" ::= ");
    }

    fn write_name(&mut self, name: &'static str) {
        self.m_output.put_string(name.as_bytes());
        self.m_output.put_char(b' ');
    }

    fn start_block(&mut self) {
        self.m_output.put_char(b'{');
        self.m_output.m_indent_level += 2;
        self.m_block_start = true;
    }

    fn end_block(&mut self) {
        self.m_output.m_indent_level -= 2;
        self.m_output.put_eol(true);
        self.m_output.put_char(b'}');
        self.m_block_start = false;
    }

    fn next_element(&mut self) {
        if self.m_block_start {
            self.m_block_start = false;
        } else {
            self.m_output.put_char(b',');
        }
        self.m_output.put_eol(true);
    }

    fn write_string_data(&mut self, s: &[u8], fix_method: EFixNonPrint) {
        self.m_output.put_char(b'"');
        for &ch in s {
            let mut c = ch;
            if fix_method != eFNP_Allow && !good_visible_char(c) {
                // eFNP_Throw is not used for writing.
                c = replace_visible_char(c, fix_method, s).unwrap_or(Some(b'#')).unwrap_or(0);
            }
            if c == 0 {
                continue;
            }
            self.m_output.wrap_at(78, true);
            self.m_output.put_char(c);
            if c == b'"' {
                self.m_output.put_char(b'"');
            }
        }
        self.m_output.put_char(b'"');
    }
}

impl CObjectOStream for CObjectOStreamAsn {
    fn begin_class(&mut self, _name: &'static str, _random_order: bool) {
        self.start_block();
    }

    fn begin_class_member(&mut self, name: &'static str, _index: usize, _member_type: &CTypeInfo) {
        self.next_element();
        self.write_name(name);
    }

    fn end_class_member(&mut self) {}

    fn end_class(&mut self) {
        self.end_block();
    }

    fn begin_choice_variant(&mut self, name: &'static str, _index: usize, _variant_type: &CTypeInfo) {
        self.m_block_start = false;
        self.write_name(name);
    }

    fn end_choice_variant(&mut self) {
        self.m_block_start = false;
    }

    fn begin_container(&mut self, _random_order: bool) {
        self.start_block();
    }

    fn begin_container_element(&mut self, _element_type: &CTypeInfo) {
        self.next_element();
    }

    fn end_container(&mut self) {
        self.end_block();
    }

    fn write_number(&mut self, v: i128) {
        self.m_output.put_string(v.to_string().as_bytes());
    }

    fn write_enum<V: CEnumeratedTypeValues>(&mut self, v: i32) -> Result<(), CException> {
        match V::find_name(v) {
            Some(name) => self.m_output.put_string(name.as_bytes()),
            None if V::IS_INTEGER => self.write_number(v as i128),
            None => crate::NCBI_THROW!(CSerialException, eInvalidData, format!("invalid value of enumerated type {}: {v}", V::NAME)),
        }
        Ok(())
    }

    fn write_bool(&mut self, v: bool) {
        self.m_output.put_string(if v { b"TRUE" } else { b"FALSE" });
    }

    fn write_double(&mut self, v: f64) -> Result<(), CException> {
        if v.is_nan() {
            self.m_output.put_string(b"NOT-A-NUMBER");
            return Ok(());
        }
        if v.is_infinite() {
            self.m_output.put_string(if v > 0. { b"PLUS-INFINITY" } else { b"MINUS-INFINITY" });
            return Ok(());
        }
        if v == 0.0 {
            self.m_output.put_string(if v.is_sign_positive() { b"{ 0, 10, 0 }" } else { b"{ -0, 10, 0 }" });
            return Ok(());
        }
        let (digits, dec, sign) = NStr::double_to_string_ecvt(v, DBL_DIG);
        self.m_output.put_string(b"{ ");
        if sign < 0 {
            self.m_output.put_string(b"-");
        }
        self.m_output.put_string(&digits);
        self.m_output.put_string(b", 10, ");
        self.write_number((dec - (digits.len() as i32 - 1)) as i128);
        self.m_output.put_string(b" }");
        Ok(())
    }

    fn write_null(&mut self) {
        self.m_output.put_string(b"NULL");
    }

    fn write_string(&mut self, v: &string, t: EStringType) -> Result<(), CException> {
        self.write_string_data(v, if t == eStringTypeUTF8 { eFNP_Allow } else { self.m_fix_method });
        Ok(())
    }

    fn write_string_store(&mut self, v: &string) -> Result<(), CException> {
        self.write_string_data(v, self.m_fix_method);
        Ok(())
    }

    fn write_byte_block(&mut self, v: &[u8]) {
        self.m_output.put_char(b'\'');
        for &c in v {
            self.m_output.wrap_at(78, false);
            self.m_output.put_char(HEX[c as usize >> 4]);
            self.m_output.put_char(HEX[c as usize & 0xf]);
        }
        self.m_output.wrap_at(78, false);
        self.m_output.put_string(b"'H");
    }

    fn write_bit_string(&mut self, v: &[bool]) {
        let hex = v.len() % 8 == 0;
        self.m_output.put_char(b'\'');
        if hex {
            for four in v.chunks(4) {
                let data = four.iter().fold(0, |d, &b| d << 1 | b as usize);
                self.m_output.wrap_at(78, false);
                self.m_output.put_char(HEX[data]);
            }
        } else {
            for &b in v {
                self.m_output.wrap_at(78, false);
                self.m_output.put_char(if b { b'1' } else { b'0' });
            }
        }
        self.m_output.put_char(b'\'');
        self.m_output.put_char(if hex { b'H' } else { b'B' });
    }
}
