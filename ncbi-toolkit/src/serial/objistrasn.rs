//! serial/objistrasn: reading of text ASN.1, with the parts of util/strbuffer that it uses.
//!
//! Left out: skipping of unknown members (off unless asked for), type aliases and attribute lists, which
//! only types made from XML specifications have.
use super::objistrasnb::{EFixNonPrint, eFNP_Allow, good_visible_char, replace_visible_char};
use super::frames::*;
use super::*;
use crate::corelib::ncbistr::NStr;

type R<T> = Result<T, CException>;

/// Reads from a buffer that holds all input.
pub struct CObjectIStreamAsn<'a> {
    m_input: &'a [u8],
    m_pos: usize,
    m_line: usize,
    m_fix_method: EFixNonPrint,
    m_block_start: bool,
    /// Past the file header: the end of the data is an error in the object.
    m_bad: bool,
}

fn first_id_char(c: u8) -> bool {
    c.is_ascii_alphabetic() || c == b'_'
}

fn id_char(c: u8) -> bool {
    c.is_ascii_alphanumeric() || c == b'_' || c == b'.'
}

impl<'a> CObjectIStreamAsn<'a> {
    pub fn new(buffer: &'a [u8], how: EFixNonPrint) -> Self {
        CObjectIStreamAsn { m_input: buffer, m_pos: 0, m_line: 1, m_fix_method: how, m_block_start: false, m_bad: false }
    }

    /// The same reader with its data somewhere else
    pub fn with_buffer(self, buffer: &[u8]) -> CObjectIStreamAsn<'_> {
        let CObjectIStreamAsn { m_input: _, m_pos, m_line, m_fix_method, m_block_start, m_bad } = self;
        CObjectIStreamAsn { m_input: buffer, m_pos, m_line, m_fix_method, m_block_start, m_bad }
    }

    /// `GetStreamPos()`
    pub fn get_stream_pos(&self) -> usize {
        self.m_pos
    }

    pub fn end_of_data(&mut self) -> bool {
        self.m_pos >= self.m_input.len() || self.skip_white_space().is_err()
    }

    /// `in >> object`
    pub fn read<T: CSerialObject>(&mut self) -> R<T> {
        self.skip_file_header(T::NAME).map_err(|e| self.end_of_frames::<T>(e))?;
        self.read_no_file_header()
    }

    /// `Read(object, eNoFileHeader)`
    pub fn read_no_file_header<T: CSerialObject>(&mut self) -> R<T> {
        T::read_object(self).map_err(|e| self.end_of_frames::<T>(e))
    }

    #[cold]
    fn end_of_frames<T: CSerialObject>(&self, e: CException) -> CException {
        e.frame(eFrameNamed(T::NAME)).end_of_frames(0, None, |code, msg| self.throw_error(code, String::from_utf8_lossy(&msg).into()))
    }

    /// The stream that the data are from failed at their end.
    pub fn set_bad(&mut self) {
        self.m_bad = true;
    }

    fn skip_file_header(&mut self, tname: &str) -> R<()> {
        let name = self.read_file_header()?;
        if !name.is_empty() && name != tname.as_bytes() {
            return self.format_error(format!("incompatible type {}<>{tname}", String::from_utf8_lossy(&name)));
        }
        Ok(())
    }

    /// The name before `::=`.
    pub fn read_file_header(&mut self) -> R<string> {
        let c = self.skip_white_space()?;
        let id = self.read_type_id(c)?.to_vec();
        if self.skip_white_space()? == b':' && self.peek_char_no_eof(1) == b':' && self.peek_char_no_eof(2) == b'=' {
            self.m_pos += 3;
            return Ok(id);
        }
        self.format_error("'::=' expected".into())
    }

    // CIStreamBuffer

    #[inline]
    fn peek_char(&self, offset: usize) -> R<u8> {
        match self.m_input.get(self.m_pos + offset) {
            Some(&c) => Ok(c),
            None => Err(self.eof()),
        }
    }

    #[cold]
    fn eof(&self) -> CException {
        end_of_buffer(self.m_bad)
    }

    #[inline]
    fn peek_char_no_eof(&self, offset: usize) -> u8 {
        self.m_input.get(self.m_pos + offset).copied().unwrap_or(0)
    }

    #[inline]
    fn get_char(&mut self) -> R<u8> {
        let c = self.peek_char(0)?;
        self.m_pos += 1;
        Ok(c)
    }

    fn skip_end_of_line(&mut self, last_char: u8) {
        self.m_line += 1;
        let next_char = self.peek_char_no_eof(0);
        // lines may end with "\r\n" or "\n\r"
        if last_char as u32 + next_char as u32 == b'\r' as u32 + b'\n' as u32 {
            self.m_pos += 1;
        }
    }

    fn bad_number<T>(&self, what: &str) -> R<T> {
        Err(CException::new(file!(), line!(), "CUtilException", 2, format!("{what} in line {}", self.m_line).into_bytes()).code_string("eWrongData"))
    }

    /// `GetInt4`, `GetUint4`, `GetInt8`, `GetUint8`
    fn get_int(&mut self, max: u64, signed: bool) -> R<i128> {
        let mut c = self.get_char()?;
        while matches!(c, b' ' | 9..=13) {
            c = self.get_char()?;
        }
        let mut sign = false;
        if c == b'+' || c == b'-' && signed {
            sign = c == b'-';
            c = self.get_char()?;
        }
        if !c.is_ascii_digit() {
            return self.bad_number("bad number");
        }
        let limit = max as i128 + sign as i128;
        let mut n = (c - b'0') as i128;
        while self.peek_char_no_eof(0).is_ascii_digit() {
            n = n * 10 + (self.m_input[self.m_pos] - b'0') as i128;
            self.m_pos += 1;
            if n > limit {
                return self.bad_number("number overflow");
            }
        }
        Ok(if sign { -n } else { n })
    }

    // CObjectIStreamAsn

    fn format_error<T>(&self, msg: String) -> R<T> {
        Err(self.throw_error(CSerialException::eFormatError, msg))
    }

    /// `GetChar(expect, skipWhiteSpace)`
    fn get_char_if(&mut self, expect: u8, skip_white_space: bool) -> R<bool> {
        let c = if skip_white_space { self.skip_white_space()? } else { self.peek_char(0)? };
        if c != expect {
            return Ok(false);
        }
        self.m_pos += 1;
        Ok(true)
    }

    fn expect(&mut self, expect: u8, skip_white_space: bool) -> R<()> {
        if !self.get_char_if(expect, skip_white_space)? {
            return self.format_error(format!("'{}' expected", expect as char));
        }
        Ok(())
    }

    /// The next character that is neither space nor comment, which stays in the input.
    fn skip_white_space(&mut self) -> R<u8> {
        loop {
            let c = self.peek_char(0)?;
            match c {
                b' ' | b'\t' => self.m_pos += 1,
                b'\r' | b'\n' => {
                    self.m_pos += 1;
                    self.skip_end_of_line(c);
                }
                b'-' => {
                    // check next char
                    if self.peek_char(1)? != b'-' {
                        return Ok(b'-');
                    }
                    self.m_pos += 2;
                    self.skip_comments();
                }
                _ => return Ok(c),
            }
        }
    }

    /// A comment ends with its line, with `--` or with the data.
    fn skip_comments(&mut self) {
        while let Ok(c) = self.get_char() {
            match c {
                b'\r' | b'\n' => return self.skip_end_of_line(c),
                b'-' => match self.get_char() {
                    Ok(c @ (b'\r' | b'\n')) => return self.skip_end_of_line(c),
                    Ok(b'-') | Err(_) => return,
                    _ => {}
                },
                _ => {}
            }
        }
    }

    fn scan_end_of_id(&mut self, is_id: bool) -> R<&'a [u8]> {
        if !is_id {
            return Ok(b"");
        }
        let mut i = 1;
        loop {
            let c = self.peek_char_no_eof(i);
            if !id_char(c) && (c != b'-' || !id_char(self.peek_char(i + 1)?)) {
                let id = &self.m_input[self.m_pos..self.m_pos + i];
                self.m_pos += i;
                return Ok(id);
            }
            i += 1;
        }
    }

    /// The text in brackets.
    fn read_bracket_id(&mut self) -> R<&'a [u8]> {
        let mut i = 1;
        loop {
            match self.peek_char(i)? {
                b'\r' | b'\n' => return self.format_error("end of line: expected ']'".into()),
                b']' => {
                    let id = &self.m_input[self.m_pos + 1..self.m_pos + i];
                    self.m_pos += i + 1;
                    return Ok(id);
                }
                _ => i += 1,
            }
        }
    }

    fn read_type_id(&mut self, c: u8) -> R<&'a [u8]> {
        if c == b'[' { self.read_bracket_id() } else { self.scan_end_of_id(first_id_char(c)) }
    }

    fn read_member_id(&mut self, c: u8) -> R<&'a [u8]> {
        if c == b'[' { self.read_bracket_id() } else { self.scan_end_of_id(c.is_ascii_lowercase()) }
    }

    fn read_number_text(&mut self) -> R<&'a [u8]> {
        let c = self.skip_white_space()?;
        if c != b'-' && c != b'+' && !c.is_ascii_digit() {
            return self.format_error("invalid number".into());
        }
        let mut i = 1;
        while self.peek_char(i)?.is_ascii_digit() {
            i += 1;
        }
        let s = &self.m_input[self.m_pos..self.m_pos + i];
        self.m_pos += i;
        Ok(s)
    }

    /// `GetMemberIndex` and `GetChoiceIndex`: by name, or by number.
    fn get_index(names: &[&'static str], id: &[u8], pos: usize) -> Option<usize> {
        if id.first().is_some_and(|c| c.is_ascii_digit()) {
            let tag: usize = std::str::from_utf8(id).ok()?.parse().ok()?;
            return (tag >= pos && tag < names.len()).then_some(tag);
        }
        (pos..names.len()).find(|&i| names[i].as_bytes() == id)
    }

    fn unexpected_member<T>(&self, id: &[u8], names: &[&'static str]) -> R<T> {
        let mut message = format!("\"{}\": unexpected member, should be one of: ", String::from_utf8_lossy(id));
        for n in names {
            message += &format!("\"{n}\" ");
        }
        self.format_error(message)
    }

    fn is_word(&self, word: &[u8]) -> bool {
        self.m_input[self.m_pos..].starts_with(word) && !id_char(self.peek_char_no_eof(word.len()))
    }

    fn start_block(&mut self) -> R<()> {
        self.expect(b'{', true)?;
        self.m_block_start = true;
        Ok(())
    }

    fn next_element(&mut self) -> R<bool> {
        let c = self.skip_white_space()?;
        if self.m_block_start {
            // first element
            self.m_block_start = false;
            return Ok(c != b'}');
        }
        // next element
        if c == b',' {
            self.m_pos += 1;
            return Ok(true);
        }
        if c != b'}' {
            return self.format_error("',' or '}' expected".into());
        }
        Ok(false)
    }

    fn end_block(&mut self) -> R<()> {
        self.expect(b'}', false)
    }

    fn append_string_data(&mut self, s: &mut string, count: usize, fix_method: EFixNonPrint) -> R<()> {
        let data = &self.m_input[self.m_pos..self.m_pos + count];
        if fix_method == eFNP_Allow || data.iter().all(|&c| good_visible_char(c)) {
            s.extend_from_slice(data);
        } else {
            for &c in data {
                if good_visible_char(c) {
                    s.push(c);
                } else if let Some(c) = replace_visible_char(c, fix_method, data)? {
                    s.push(c);
                }
            }
        }
        self.m_pos += count;
        Ok(())
    }

    fn read_string_value(&mut self, fix_method: EFixNonPrint) -> R<string> {
        self.expect(b'"', true)?;
        let start_line = self.m_line;
        let mut s = string::new();
        let mut i = 0;
        loop {
            let Ok(c) = self.peek_char(i) else {
                return self.format_error(format!("unclosed string starts at line {start_line}"));
            };
            match c {
                b'\r' | b'\n' => {
                    // flush string
                    self.append_string_data(&mut s, i, fix_method)?;
                    self.m_pos += 1;
                    i = 0;
                    // skip end of line
                    self.skip_end_of_line(c);
                }
                b'"' => {
                    self.append_string_data(&mut s, i, fix_method)?;
                    self.m_pos += 1;
                    if self.peek_char_no_eof(0) != b'"' {
                        // end of string
                        return Ok(s);
                    }
                    // double quote -> one quote
                    i = 1;
                }
                _ => {
                    i += 1;
                    if i == 128 {
                        // too long string -> flush it
                        self.append_string_data(&mut s, i, fix_method)?;
                        i = 0;
                    }
                }
            }
        }
    }

    /// None at the closing quote.
    fn get_hex_char(&mut self) -> R<Option<u8>> {
        loop {
            let c = self.get_char()?;
            match c {
                b'0'..=b'9' => return Ok(Some(c - b'0')),
                b'A'..=b'F' => return Ok(Some(c - b'A' + 10)),
                b'a'..=b'f' => return Ok(Some(c - b'a' + 10)),
                b'\'' => return Ok(None),
                b'\r' | b'\n' => self.skip_end_of_line(c),
                _ => {
                    self.m_pos -= 1;
                    return self.format_error(format!("bad char in octet string: #{}", c as i8));
                }
            }
        }
    }
}

impl CObjectIStream for CObjectIStreamAsn<'_> {
    fn begin_class(&mut self, _: &'static str, _random_order: bool) -> R<()> {
        self.start_block()
    }

    fn begin_class_member(&mut self, names: &[&'static str], _items: TItems, pos: usize) -> R<Option<usize>> {
        if !self.next_element()? {
            return Ok(None);
        }
        let c = self.skip_white_space()?;
        let id = self.read_member_id(c)?;
        match Self::get_index(names, id, pos) {
            None => self.unexpected_member(id, names),
            index => Ok(index),
        }
    }

    fn end_class_member(&mut self) -> R<()> {
        Ok(())
    }

    fn end_class(&mut self) -> R<()> {
        self.end_block()
    }

    fn begin_choice_variant(&mut self, names: &[&'static str], _items: TItems) -> R<usize> {
        self.m_block_start = false;
        if self.skip_white_space()? == b'}' {
            return self.format_error("choice variant id expected".into());
        }
        let c = self.skip_white_space()?;
        let id = self.read_member_id(c)?;
        if id.is_empty() {
            return self.format_error("choice variant id expected".into());
        }
        match Self::get_index(names, id, 0) {
            None => self.unexpected_member(id, names),
            Some(index) => Ok(index),
        }
    }

    fn end_choice_variant(&mut self) -> R<()> {
        self.m_block_start = false;
        Ok(())
    }

    fn begin_container(&mut self, _random_order: bool, _: &CTypeInfo) -> R<()> {
        self.start_block()
    }

    fn begin_container_element(&mut self, _: &CTypeInfo) -> R<bool> {
        self.next_element()
    }

    fn end_container(&mut self, _: &CTypeInfo) -> R<()> {
        self.end_block()
    }

    fn read_number(&mut self, size: usize, signed: bool) -> R<i128> {
        self.skip_white_space()?;
        // Smaller types are read as Int4 or Uint4 and checked afterwards.
        let bits = 8 * size.max(4) as u32 - signed as u32;
        let v = self.get_int(u64::MAX >> (64 - bits), signed)?;
        if size < 4 {
            let bits = 8 * size as u32 - signed as u32;
            if v >> bits != 0 && v >> bits != -1 {
                return Err(self.throw_error(CSerialException::eOverflow, "integer overflow".into()));
            }
        }
        Ok(v)
    }

    fn read_enum<V: CEnumeratedTypeValues>(&mut self) -> R<i32> {
        // not integer
        let c = self.skip_white_space()?;
        let id = self.scan_end_of_id(c.is_ascii_lowercase())?;
        if !id.is_empty() {
            return match V::VALUES.iter().find(|v| v.0.as_bytes() == id) {
                Some(v) => Ok(v.1),
                None => Err(self.throw_error(
                    CSerialException::eInvalidData,
                    format!("invalid value of enumerated type {}: {}", V::NAME, String::from_utf8_lossy(id)),
                )),
            };
        }
        // enum element by value
        let value = self.get_int(i32::MAX as u64, true)? as i32;
        if !V::IS_INTEGER && V::find_name(value).is_none() {
            return Err(self.throw_error(CSerialException::eInvalidData, format!("invalid value of enumerated type {}: {value}", V::NAME)));
        }
        Ok(value)
    }

    fn read_bool(&mut self) -> R<bool> {
        self.skip_white_space()?;
        if self.is_word(b"TRUE") {
            self.m_pos += 4;
            return Ok(true);
        }
        if self.is_word(b"FALSE") {
            self.m_pos += 5;
            return Ok(false);
        }
        self.format_error("TRUE or FALSE expected".into())
    }

    fn read_double(&mut self) -> R<f64> {
        if self.skip_white_space()? != b'{' {
            let tmp = self.scan_end_of_id(true)?;
            let is = |s: &[u8]| tmp.len() >= s.len() && tmp[..s.len()].eq_ignore_ascii_case(s);
            if is(b"PLUS-INFINITY") {
                return Ok(f64::INFINITY);
            } else if is(b"MINUS-INFINITY") {
                return Ok(f64::NEG_INFINITY);
            } else if is(b"NOT-A-NUMBER") {
                return Ok(f64::NAN);
            }
            return Ok(NStr::string_to_double_posix(tmp, NStr::fDecimalPosixFinite).0);
        }
        self.expect(b'{', true)?;
        let is_negative = self.skip_white_space()? == b'-';
        let mantissa_str = self.read_number_text()?;
        if mantissa_str.len() >= 127 {
            return Err(self.throw_error(CSerialException::eOverflow, "buffer overflow".into()));
        }
        let (mut mantissa, used) = NStr::string_to_double_posix(mantissa_str, 0);
        if used != mantissa_str.len() {
            return self.format_error(format!("bad double in line {}", self.m_line));
        }
        self.expect(b',', true)?;
        let base = self.read_number(4, false)?;
        self.expect(b',', true)?;
        let exp = self.read_number(4, true)? as i32;
        self.expect(b'}', true)?;
        if base != 2 && base != 10 {
            return self.format_error("illegal REAL base (must be 2 or 10)".into());
        }
        if mantissa == 0. {
            return Ok(mantissa);
        }
        if is_negative {
            mantissa = -mantissa;
        }
        let mut result = if base == 10 { mantissa * crate::c_compat::pow(10.0, exp as f64) } else { crate::c_compat::ldexp(mantissa, exp) };
        if (0.0..=f64::MIN_POSITIVE).contains(&result) {
            result = f64::MIN_POSITIVE;
        } else if !result.is_finite() {
            // exponent is probably too large
            result = f64::MAX;
        }
        Ok(if is_negative { -result } else { result })
    }

    fn read_null(&mut self) -> R<()> {
        self.skip_white_space()?;
        if !self.is_word(b"NULL") {
            return self.format_error("'NULL' expected".into());
        }
        self.m_pos += 4;
        Ok(())
    }

    fn read_string(&mut self, t: EStringType) -> R<string> {
        self.read_string_value(if t == eStringTypeUTF8 { eFNP_Allow } else { self.m_fix_method })
    }

    fn read_string_store(&mut self) -> R<string> {
        self.read_string(eStringTypeVisible)
    }

    fn read_byte_block(&mut self) -> R<Vec<u8>> {
        self.expect(b'\'', true)?;
        let mut v = Vec::new();
        while let Some(c1) = self.get_hex_char()? {
            match self.get_hex_char()? {
                Some(c2) => v.push(c1 << 4 | c2),
                None => {
                    v.push(c1 << 4);
                    break;
                }
            }
        }
        self.expect(b'H', false)?;
        Ok(v)
    }

    fn read_bit_string(&mut self) -> R<Vec<bool>> {
        self.expect(b'\'', true)?;
        let mut data = Vec::new();
        while let Some(c) = self.get_hex_char()? {
            data.push(c);
        }
        if data.iter().any(|&c| c > 1) || self.peek_char(0)? == b'H' {
            self.expect(b'H', false)?;
            return Ok(data.iter().flat_map(|&byte| (0..4).map(move |i| byte & 8 >> i != 0)).collect());
        }
        self.expect(b'B', false)?;
        Ok(data.iter().map(|&c| c != 0).collect())
    }

    fn throw_error(&self, code: i32, msg: String) -> CException {
        CException::new(file!(), line!(), "CSerialException", code, format!("line {}: {msg}", self.m_line).into_bytes()).code_string(CSerialException::get_err_code_string(code))
    }
}
