//! serial/objistrxml: reading of XML, with the parts of util/strbuffer that it uses.
//!
//! Left out: what only types from a DTD or an XML schema have (attribute lists, members without a tag, any content, nil
//! values, members that take their default from an empty tag, types that share the tag of the type they name), base64 for
//! bytes, and skipping of unknown members (off unless asked for). BLAST's types all come from ASN.1 specifications, so `m_StdXml`
//! is always false, and tags without the name of their class are only expected after `set_enforced_std_xml()`.
//! The original keeps some members as pieces of the input until they are asked for. It then can't read an empty `names` of
//! Auth-list with `set_enforced_std_xml()`, where nothing is left of the piece.
//! An object in a list that has an empty tag (`<X_E/>`) is an error here; the original leaves a null pointer.
use super::objistrasnb::{EFixNonPrint, replace_visible_char};
use super::*;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistr_utf8::{CUtf8, EEncoding, EEncoding::*};
use std::collections::BTreeMap;

type R<T> = Result<T, CException>;

const s_SchemaInstanceNamespace: &[u8] = b"http://www.w3.org/2001/XMLSchema-instance";

#[derive(Clone, Copy, PartialEq)]
enum ETagState {
    eTagOutside,
    eTagInsideOpening,
    eTagInsideClosing,
    eTagSelfClosed,
}
use ETagState::*;

#[derive(Clone, Copy, PartialEq)]
enum EFrameType {
    eFrameNamed,
    eFrameArrayElement,
    eFrameClass,
    eFrameClassMember,
    eFrameChoice,
    eFrameChoiceVariant,
}
use EFrameType::*;

struct TFrame {
    frame_type: EFrameType,
    /// Of the type, or of the member or variant
    name: &'static str,
    notag: bool,
    /// For the class: a SET
    random_order: bool,
    /// For elements: the next one follows in the same tag.
    more: bool,
}

/// Reads from a buffer that holds all input.
pub struct CObjectIStreamXml<'a> {
    m_input: &'a [u8],
    m_pos: usize,
    m_line: usize,
    m_fix_method: EFixNonPrint,
    m_stack: Vec<TFrame>,
    m_enforced_std_xml: bool,
    m_bad: bool,
    m_tag_state: ETagState,
    m_last_tag: string,
    m_rejected_tag: string,
    m_leading_ws: usize,
    m_attlist: bool,
    m_last_primitive: string,
    m_encoding: EEncoding,
    m_curr_ns_prefix: string,
    m_ns_prefix_to_name: BTreeMap<string, string>,
    m_utf8_buf: string,
    m_utf8_pos: usize,
}

fn is_base_char(c: u8) -> bool {
    matches!(c, b'A'..=b'Z' | b'a'..=b'z' | 0xC0..=0xD6 | 0xD8..=0xF6 | 0xF8..=0xFF)
}

fn is_first_name_char(c: u8) -> bool {
    is_base_char(c) || c == b'_' || c == b':'
}

fn is_name_char(c: u8) -> bool {
    is_first_name_char(c) || c.is_ascii_digit() || c == b'.' || c == b'-' || c == 0xB7
}

fn is_white_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\r')
}

fn is_end_of_tag_char(c: u8) -> bool {
    c == b'>' || c == b'/'
}

fn lossy(s: &[u8]) -> std::borrow::Cow<'_, str> {
    String::from_utf8_lossy(s)
}

/// `CItemsInfo::Find(name, pos)`
fn find(names: &[&'static str], name: &[u8], pos: usize) -> Option<usize> {
    (pos..names.len()).find(|&i| names[i].as_bytes() == name)
}

/// `CItemsInfo::Find(name)` in the class that the type stands for
fn find_in_type(t: &CTypeInfo, name: &[u8]) -> bool {
    t.items.is_some_and(|items| items().iter().any(|i| i.name.as_bytes() == name))
}

/// `CItemsInfo::FindDeep(name, pos)`, if no item has the name itself
fn find_deep(items: &[CItemInfo], name: &[u8], pos: usize) -> Option<usize> {
    (pos..items.len()).find(|&i| find_in_type(&items[i].type_info, name))
}

/// `CEnumeratedTypeValues::FindValue()`
fn find_value<V: CEnumeratedTypeValues>(name: &[u8]) -> R<i32> {
    let look = |name: &[u8]| V::VALUES.iter().find(|v| v.0.as_bytes() == name).map(|v| v.1);
    if let Some(v) = look(name) {
        return Ok(v);
    }
    let mut name_alt = name.to_vec();
    if let Some(c) = name_alt.first_mut() {
        c.make_ascii_uppercase();
    }
    match look(&name_alt) {
        Some(v) => Ok(v),
        None => crate::NCBI_THROW!(CSerialException, eInvalidData, format!("invalid value of enumerated type: {}", lossy(name))),
    }
}

impl<'a> CObjectIStreamXml<'a> {
    /// The same reader with its data somewhere else
    pub fn with_buffer(self, buffer: &[u8]) -> CObjectIStreamXml<'_> {
        let CObjectIStreamXml { m_input: _, m_pos, m_line, m_fix_method, m_stack, m_enforced_std_xml, m_bad, m_tag_state, m_last_tag, m_rejected_tag, m_leading_ws, m_attlist, m_last_primitive, m_encoding, m_curr_ns_prefix, m_ns_prefix_to_name, m_utf8_buf, m_utf8_pos } = self;
        CObjectIStreamXml { m_input: buffer, m_pos, m_line, m_fix_method, m_stack, m_enforced_std_xml, m_bad, m_tag_state, m_last_tag, m_rejected_tag, m_leading_ws, m_attlist, m_last_primitive, m_encoding, m_curr_ns_prefix, m_ns_prefix_to_name, m_utf8_buf, m_utf8_pos }
    }

    pub fn new(buffer: &'a [u8], how: EFixNonPrint) -> Self {
        CObjectIStreamXml {
            m_input: buffer,
            m_pos: 0,
            m_line: 1,
            m_fix_method: how,
            m_stack: Vec::new(),
            m_enforced_std_xml: false,
            m_bad: false,
            m_tag_state: eTagOutside,
            m_last_tag: string::new(),
            m_rejected_tag: string::new(),
            m_leading_ws: 0,
            m_attlist: false,
            m_last_primitive: string::new(),
            m_encoding: eEncoding_Unknown,
            m_curr_ns_prefix: string::new(),
            m_ns_prefix_to_name: BTreeMap::new(),
            m_utf8_buf: string::new(),
            m_utf8_pos: 0,
        }
    }

    /// Tags of members without the name of their class
    pub fn set_enforced_std_xml(&mut self, set: bool) {
        self.m_enforced_std_xml = set;
    }

    fn reset_state(&mut self) {
        self.m_tag_state = eTagOutside;
        self.m_leading_ws = 0;
        self.m_last_tag.clear();
        self.m_rejected_tag.clear();
        self.m_attlist = false;
        self.m_last_primitive.clear();
        self.m_curr_ns_prefix.clear();
        self.m_utf8_buf.clear();
        self.m_utf8_pos = 0;
    }

    pub fn end_of_data(&mut self) -> bool {
        self.m_pos >= self.m_input.len() || self.skip_ws_and_comments().is_err()
    }

    /// `in >> object`
    pub fn read<T: CSerialObject>(&mut self) -> R<T> {
        let r = self.x_read();
        let notags: Vec<bool> = self.m_stack.drain(..).rev().map(|x| x.notag).collect();
        r.map_err(|e| e.frame(frames::eFrameNamed(T::NAME)).end_of_frames(0, Some(&notags), |code, msg| self.throw_error(code, lossy(&msg).into())))
    }

    /// The stream that the data are from failed at their end.
    pub fn set_bad(&mut self) {
        self.m_bad = true;
    }

    fn x_read<T: CSerialObject>(&mut self) -> R<T> {
        // SkipFileHeader
        self.reset_state();
        self.push_frame(eFrameNamed, T::NAME);
        let name = self.read_file_header()?;
        if !name.is_empty() && !T::NAME.is_empty() && name != T::NAME.as_bytes() {
            return self.format_error(format!("incompatible type {}<>{}", lossy(&name), T::NAME));
        }
        self.m_stack.pop();
        // Read
        self.push_frame(eFrameNamed, T::NAME);
        let r = T::read_object(self)?;
        self.reset_state();
        self.m_stack.pop();
        Ok(r)
    }

    fn push_frame(&mut self, frame_type: EFrameType, name: &'static str) {
        self.m_stack.push(TFrame { frame_type, name, notag: false, random_order: false, more: false });
    }

    fn top_frame(&mut self) -> &mut TFrame {
        self.m_stack.last_mut().expect("the frame of the object being read")
    }

    /// `GetNotag()` and `SetNotag(false)` of the top frame
    fn take_notag(&mut self) -> bool {
        std::mem::take(&mut self.top_frame().notag)
    }

    // CIStreamBuffer

    #[cold]
    fn eof(&self) -> CException {
        frames::end_of_buffer(self.m_bad)
    }

    #[inline]
    fn peek_char(&self, offset: usize) -> R<u8> {
        match self.m_input.get(self.m_pos + offset) {
            Some(&c) => Ok(c),
            None => Err(self.eof()),
        }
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

    /// `SkipSpaces()`: the next character that isn't a space, which stays in the input
    fn skip_spaces(&mut self) -> R<u8> {
        loop {
            let c = self.peek_char(0)?;
            if c != b' ' {
                return Ok(c);
            }
            self.m_pos += 1;
        }
    }

    fn find_char(&mut self, c: u8) -> R<()> {
        match self.m_input[self.m_pos.min(self.m_input.len())..].iter().position(|&x| x == c) {
            Some(n) => {
                self.m_pos += n;
                Ok(())
            }
            None => {
                self.m_pos = self.m_input.len();
                Err(self.eof())
            }
        }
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

    fn get_int4(&mut self) -> R<i32> {
        Ok(self.get_int(i32::MAX as u64, true)? as i32)
    }

    // CObjectIStreamXml

    fn format_error<T>(&self, msg: impl Into<String>) -> R<T> {
        Err(self.throw_error(CSerialException::eFormatError, msg.into()))
    }

    fn inside_tag(&self) -> bool {
        self.m_tag_state == eTagInsideOpening || self.m_tag_state == eTagInsideClosing
    }

    fn inside_opening_tag(&self) -> bool {
        self.m_tag_state == eTagInsideOpening
    }

    fn self_closed_tag(&self) -> bool {
        self.m_tag_state == eTagSelfClosed
    }

    fn found_lt(&mut self) {
        self.m_tag_state = eTagInsideOpening;
        self.m_leading_ws = 0;
    }

    fn found_gt(&mut self) {
        self.m_tag_state = eTagOutside;
        self.m_leading_ws = 0;
    }

    fn end_self_closed_tag(&mut self) {
        self.m_tag_state = eTagOutside;
        self.m_leading_ws = 0;
    }

    fn begin_data(&mut self) -> R<()> {
        if self.inside_opening_tag() { self.end_tag() } else { Ok(()) }
    }

    fn skip_ws(&mut self) -> R<u8> {
        loop {
            let c = self.skip_spaces()?;
            match c {
                b'\t' => self.m_pos += 1,
                b'\r' | b'\n' => {
                    self.m_pos += 1;
                    self.skip_end_of_line(c);
                }
                _ => return Ok(c),
            }
        }
    }

    fn skip_ws_and_comments(&mut self) -> R<u8> {
        loop {
            let before = self.m_pos;
            let c = self.skip_spaces()?;
            self.m_leading_ws += self.m_pos - before;
            match c {
                b'\t' => self.m_pos += 1,
                b'\r' | b'\n' => {
                    self.m_pos += 1;
                    self.skip_end_of_line(c);
                }
                b'<' => {
                    if self.peek_char(1)? == b'?' {
                        self.m_pos += 1;
                        self.found_lt();
                        self.skip_q_decl()?;
                        continue;
                    }
                    if self.peek_char(1)? == b'!' && self.peek_char(2)? == b'-' && self.peek_char(3)? == b'-' {
                        // start of comment
                        self.m_pos += 4;
                        if self.peek_char(0)? == b'-' && self.peek_char(1)? == b'-' {
                            return self.format_error("double-hyphen '--' is not allowed in XML comments");
                        }
                        loop {
                            self.find_char(b'-')?;
                            if self.peek_char(1)? == b'-' {
                                // --
                                if self.peek_char(2)? == b'>' {
                                    // -->
                                    self.m_pos += 3;
                                    break;
                                }
                                // --[^>]
                                return self.format_error("double-hyphen '--' is not allowed in XML comments");
                            }
                            // -[^-]
                            self.m_pos += 2;
                        }
                        continue; // skip the next WS or comment
                    }
                    return Ok(b'<');
                }
                _ => return Ok(c),
            }
        }
    }

    fn end_tag(&mut self) -> R<()> {
        let mut c = self.skip_ws()?;
        if c != b'>' {
            c = self.read_undefined_attributes()?;
            if c != b'>' {
                return self.format_error("'>' expected");
            }
        }
        self.m_pos += 1;
        self.found_gt();
        Ok(())
    }

    /// True if `/>` was found, false if `>`
    fn end_opening_tag_self_closed(&mut self) -> R<bool> {
        if self.inside_opening_tag() {
            let mut c = self.skip_ws()?;
            if c == b'/' && self.peek_char(1)? == b'>' {
                // end of self closed tag
                self.m_pos += 2;
                self.m_tag_state = eTagSelfClosed;
                return Ok(true);
            }
            if c != b'>' {
                c = self.read_undefined_attributes()?;
                if c == b'/' && self.peek_char(1)? == b'>' {
                    // end of self closed tag
                    self.m_pos += 2;
                    self.m_tag_state = eTagSelfClosed;
                    return Ok(true);
                }
                if c != b'>' {
                    return self.format_error("end of tag expected");
                }
            }
            // end of open tag
            self.m_pos += 1; // '>'
            self.found_gt();
        }
        Ok(self.self_closed_tag())
    }

    fn begin_opening_tag(&mut self) -> R<u8> {
        self.begin_data()?;
        // find beginning '<'
        if self.skip_ws_and_comments()? != b'<' {
            return self.format_error("'<' expected");
        }
        let c = self.peek_char(1)?;
        if c == b'/' {
            return self.format_error("unexpected '</'");
        }
        self.m_pos += 1;
        self.found_lt();
        Ok(c)
    }

    fn begin_closing_tag(&mut self) -> R<u8> {
        self.begin_data()?;
        // find beginning '<'
        if self.skip_ws_and_comments()? != b'<' || self.peek_char(1)? != b'/' {
            return self.format_error("'</' expected");
        }
        self.m_pos += 2;
        self.m_tag_state = eTagInsideClosing;
        self.peek_char(0)
    }

    /// The name of a tag or an attribute without its namespace, which is also left in `m_last_tag`. Declarations of
    /// namespaces are taken in on the way; empty if only they were left in the tag.
    fn read_name(&mut self, c: u8) -> R<string> {
        if !is_first_name_char(c) {
            return self.format_error(format!("Name begins with an invalid character: #{}", c as i8 as i32 as u32));
        }
        // find end of tag name
        let (mut i, mut i_colon) = (1, 0);
        let mut c;
        loop {
            c = self.peek_char(i)?;
            if !is_name_char(c) {
                break;
            }
            if c == b':' {
                i_colon = i + 1;
            }
            i += 1;
        }
        // save beginning of tag name
        let name = &self.m_input[self.m_pos..self.m_pos + i];
        self.m_last_tag = name[i_colon..].to_vec();
        let ns_prefix = if i_colon > 1 { name[..i_colon - 1].to_vec() } else { string::new() };
        self.m_pos += i;
        // check end of tag name
        if c == b'\n' || c == b'\r' {
            self.m_pos += 1;
            self.skip_end_of_line(c);
        }
        if i_colon > 1 {
            if ns_prefix == b"xmlns" {
                return self.read_namespace();
            } else if ns_prefix != b"xml" {
                self.m_curr_ns_prefix = ns_prefix;
            }
        } else {
            if !self.m_attlist {
                self.m_curr_ns_prefix.clear();
            }
            if self.m_attlist && self.m_last_tag == b"xmlns" {
                return self.read_namespace();
            }
        }
        if self.m_attlist && self.m_last_tag == b"nil" && self.m_ns_prefix_to_name.get(&self.m_curr_ns_prefix).is_none_or(|n| n == s_SchemaInstanceNamespace) {
            let mut value = string::new();
            self.read_attribute_value(&mut value, true)?;
            NStr::string_to_bool(&value)?;
            let ch = self.skip_ws()?;
            return if is_end_of_tag_char(ch) { Ok(string::new()) } else { self.read_name(ch) };
        }
        Ok(self.m_last_tag.clone())
    }

    /// The value of `xmlns` or `xmlns:prefix`, then the next name
    fn read_namespace(&mut self) -> R<string> {
        let prefix = self.m_last_tag.clone();
        let mut value = string::new();
        self.read_attribute_value(&mut value, true)?;
        self.m_ns_prefix_to_name.insert(prefix, value);
        let ch = self.skip_ws()?;
        if is_end_of_tag_char(ch) { Ok(string::new()) } else { self.read_name(ch) }
    }

    fn rejected_name(&mut self) -> string {
        self.m_last_tag = std::mem::take(&mut self.m_rejected_tag);
        self.m_tag_state = eTagInsideOpening;
        self.m_last_tag.clone()
    }

    fn skip_attribute_value(&mut self, c: u8) -> R<()> {
        self.m_pos += 1;
        self.find_char(c)?;
        self.m_pos += 1;
        Ok(())
    }

    fn skip_q_decl(&mut self) -> R<()> {
        self.m_pos += 1;
        let c = self.skip_ws()?;
        self.read_name(c)?;
        loop {
            let ch = self.skip_ws()?;
            if ch == b'?' {
                break;
            }
            let tag_name = self.read_name(ch)?;
            let mut value = string::new();
            self.read_attribute_value(&mut value, false)?;
            if tag_name == b"encoding" {
                self.m_encoding = CUtf8::string_to_encoding(&value);
                if self.m_encoding == eEncoding_Unknown || self.m_encoding == eEncoding_CESU8 {
                    return self.format_error(format!("unsupported encoding: {}", lossy(&value)));
                }
                break;
            }
        }
        loop {
            self.find_char(b'?')?;
            if self.peek_char(1)? == b'>' {
                // ?>
                self.m_pos += 2;
                self.found_gt();
                return Ok(());
            }
            self.m_pos += 1;
        }
    }

    /// The name of the first tag, which stays to be read
    fn read_file_header(&mut self) -> R<string> {
        // check for UTF8 Byte Order Mark (EF BB BF)
        if self.peek_char(0)? == 0xEF && self.peek_char(1)? == 0xBB && self.peek_char(2)? == 0xBF {
            self.m_pos += 3;
            self.m_encoding = eEncoding_UTF8;
        }
        loop {
            match self.begin_opening_tag()? {
                b'?' => self.skip_q_decl()?,
                b'!' => {
                    self.m_pos += 1;
                    let c = self.peek_char(0)?;
                    let tag_name = self.read_name(c)?;
                    if tag_name != b"DOCTYPE" {
                        return self.format_error(format!("unknown tag in file header: {}", lossy(&tag_name)));
                    }
                    let c = self.skip_ws()?;
                    self.read_name(c)?;
                    // skip the rest of !DOCTYPE
                    loop {
                        let c = self.skip_ws()?;
                        if c == b'>' {
                            self.m_pos += 1;
                            self.found_gt();
                            break;
                        } else if c == b'"' || c == b'\'' {
                            self.skip_attribute_value(c)?;
                        } else {
                            self.read_name(c)?;
                        }
                    }
                }
                _ => {
                    let c = self.peek_char(0)?;
                    let type_name = self.read_name(c)?;
                    self.undo_class_member();
                    return Ok(type_name);
                }
            }
        }
    }

    /// None at `ending_char`; also whether the character was written as an entity
    fn read_escaped_char(&mut self, ending_char: u8) -> R<Option<(u32, bool)>> {
        let c = self.peek_char(0)?;
        if c == b'&' {
            self.m_pos += 1;
            let limit = 32;
            let rest = &self.m_input[self.m_pos..];
            let Some(offset) = rest[..rest.len().min(limit)].iter().position(|&c| c == b';') else {
                return self.format_error("entity reference is too long");
            };
            let e = &rest[..offset];
            self.m_pos += offset + 1; // skip it
            if offset == 0 {
                return self.format_error("invalid entity reference");
            }
            if e[0] == b'#' {
                // char ref
                let hex = e.get(1) == Some(&b'x');
                let digits = &e[1 + hex as usize..];
                if digits.is_empty() {
                    return self.format_error("invalid char reference");
                }
                let mut v = 0u32;
                for &c in digits {
                    let Some(d) = (c as char).to_digit(if hex { 16 } else { 10 }) else {
                        return self.format_error("invalid symbol in char reference");
                    };
                    v = v.wrapping_mul(if hex { 16 } else { 10 }).wrapping_add(d);
                }
                // The original returns an int, and a negative one ends the text.
                return Ok((v as i32 >= 0).then_some((v, true)));
            }
            return match e {
                b"lt" => Ok(Some((b'<' as u32, true))),
                b"gt" => Ok(Some((b'>' as u32, true))),
                b"amp" => Ok(Some((b'&' as u32, true))),
                b"apos" => Ok(Some((b'\'' as u32, true))),
                b"quot" => Ok(Some((b'"' as u32, true))),
                _ => self.format_error(format!("unknown entity name: {}", lossy(e))),
            };
        } else if c == ending_char {
            return Ok(None);
        }
        self.m_pos += 1;
        Ok(Some((c as u32, false)))
    }

    /// The next byte of a text in UTF-8, 0 if it is to be left out. All strings are UTF-8 (`m_StringEncoding`).
    fn read_encoded_char(&mut self, ending_char: u8) -> R<Option<u8>> {
        let Some(x) = self.x_read_encoded_char(ending_char)? else { return Ok(None) };
        let bad_char = x < 0x20 && x > 0x0 && x != 0x9 && x != 0xA && x != 0xD;
        Ok(Some(if bad_char { replace_visible_char(x, self.m_fix_method, b"")?.unwrap_or(0) } else { x }))
    }

    fn x_read_encoded_char(&mut self, ending_char: u8) -> R<Option<u8>> {
        if !self.m_utf8_buf.is_empty() {
            self.m_utf8_pos += 1;
            if let Some(&c) = self.m_utf8_buf.get(self.m_utf8_pos) {
                return Ok(Some(c));
            }
            self.m_utf8_buf.clear();
        }
        let Some((c, encoded)) = self.read_escaped_char(ending_char)? else { return Ok(None) };
        if encoded {
            CUtf8::x_append_char(&mut self.m_utf8_buf, c);
        } else if c & 0x80 == 0 || matches!(self.m_encoding, eEncoding_Unknown | eEncoding_UTF8) {
            return Ok(Some(c as u8));
        } else {
            self.m_utf8_buf = CUtf8::char_as_utf8(c as u8, self.m_encoding)?;
        }
        self.m_utf8_pos = 0;
        Ok(Some(self.m_utf8_buf[0]))
    }

    fn read_attribute_name(&mut self) -> R<string> {
        if !self.inside_tag() {
            return self.format_error("attribute expected");
        }
        let c = self.skip_ws()?;
        self.read_name(c)
    }

    fn read_attribute_value(&mut self, value: &mut string, skip_closing: bool) -> R<()> {
        if self.skip_ws()? != b'=' {
            return self.format_error("'=' expected");
        }
        self.m_pos += 1; // '='
        let start_char = self.skip_ws()?;
        if start_char != b'\'' && start_char != b'"' {
            return self.format_error("attribute value must start with ' or \"");
        }
        self.m_pos += 1;
        while let Some(c) = self.read_encoded_char(start_char)? {
            if c != 0 {
                value.push(c);
            }
        }
        if !self.m_attlist || skip_closing {
            self.m_pos += 1;
        }
        Ok(())
    }

    /// Skips the attributes; the character that ends the tag stays.
    fn read_undefined_attributes(&mut self) -> R<u8> {
        self.m_attlist = true;
        loop {
            let c = self.skip_ws()?;
            if is_end_of_tag_char(c) {
                self.m_attlist = false;
                return Ok(c);
            }
            if !self.read_name(c)?.is_empty() {
                self.read_attribute_value(&mut string::new(), true)?;
            }
        }
    }

    fn read_cd_section(&mut self, s: &mut string) -> R<bool> {
        if self.peek_char(0)? != b'<' || self.peek_char(1)? != b'!' {
            return Ok(false);
        }
        self.m_pos += 2;
        for &c in b"[CDATA[" {
            if self.peek_char(0)? != c {
                return self.format_error("CDATA section expected");
            }
            self.m_pos += 1;
        }
        while self.peek_char(0)? != b']' || self.peek_char(1)? != b']' || self.peek_char(2)? != b'>' {
            s.push(self.get_char()?);
        }
        self.m_pos += 3;
        Ok(true)
    }

    /// The text up to the next tag, or to the end of the data
    fn read_tag_data(&mut self) -> R<string> {
        let mut s = vec![b' '; std::mem::take(&mut self.m_leading_ws)];
        self.begin_data()?;
        match self.x_read_tag_data(&mut s) {
            Err(e) if !e.is_a("CEofException") => Err(e),
            _ => Ok(s),
        }
    }

    fn x_read_tag_data(&mut self, s: &mut string) -> R<()> {
        let mut cr = false;
        loop {
            let Some(mut c) = self.read_encoded_char(b'<')? else {
                if !self.read_cd_section(s)? {
                    return Ok(());
                }
                cr = false;
                continue;
            };
            if c == 0 {
                continue;
            }
            if cr {
                if c == b'\n' {
                    cr = false;
                } else if c == b'\r' {
                    c = b'\n';
                }
            } else if c == b'\r' {
                cr = true;
                continue;
            }
            s.push(c);
        }
    }

    fn read_word(&mut self) -> R<string> {
        self.begin_data()?;
        self.skip_ws()?;
        let mut s = string::new();
        loop {
            match self.read_encoded_char(b'<') {
                Ok(Some(c)) if !is_white_space(c) => {
                    if c != 0 {
                        s.push(c);
                    }
                }
                Err(e) if !e.is_a("CEofException") => return Err(e),
                _ => return Ok(s),
            }
        }
    }

    fn skip_tag_name<'t>(&self, tag: &'t [u8], name: &[u8]) -> R<&'t [u8]> {
        match tag.strip_prefix(name) {
            Some(rest) => Ok(rest),
            None => self.format_error(format!("invalid tag name: {}", lossy(tag))),
        }
    }

    /// What follows in the tag after the name that belongs to the frame. `level` counts from the top frame.
    fn skip_stack_tag_name<'t>(&self, tag: &'t [u8], level: usize) -> R<&'t [u8]> {
        let frame = &self.m_stack[self.m_stack.len() - 1 - level];
        match frame.frame_type {
            eFrameNamed | eFrameClass | eFrameChoice => {
                if !frame.name.is_empty() {
                    self.skip_tag_name(tag, frame.name.as_bytes())
                } else {
                    self.skip_stack_tag_name(tag, level + 1)
                }
            }
            eFrameClassMember | eFrameChoiceVariant => {
                let tag = self.skip_stack_tag_name_and(tag, level + 1, b'_')?;
                self.skip_tag_name(tag, frame.name.as_bytes())
            }
            eFrameArrayElement => {
                if self.m_stack.len() > level + 1 {
                    let tag = self.skip_stack_tag_name(tag, level + 1)?;
                    return self.skip_tag_name(tag, b"_E");
                }
                Ok(b"")
            }
        }
    }

    fn skip_stack_tag_name_and<'t>(&self, tag: &'t [u8], level: usize, c: u8) -> R<&'t [u8]> {
        let tag = self.skip_stack_tag_name(tag, level)?;
        if tag.first() != Some(&c) {
            return self.format_error(format!("invalid tag name: {}", lossy(tag)));
        }
        Ok(&tag[1..])
    }

    fn next_opening_tag(&mut self) -> R<string> {
        if !self.m_rejected_tag.is_empty() {
            return Ok(self.rejected_name());
        }
        let c = self.begin_opening_tag()?;
        self.read_name(c)
    }

    fn open_tag(&mut self, e: &str) -> R<()> {
        let tag_name = self.next_opening_tag()?;
        if tag_name != e.as_bytes() {
            return self.format_error(format!("tag '{e}' expected: {}", lossy(&tag_name)));
        }
        Ok(())
    }

    fn close_tag(&mut self, e: &str) -> R<()> {
        if self.self_closed_tag() {
            self.end_self_closed_tag();
            return Ok(());
        }
        let c = self.begin_closing_tag()?;
        let tag_name = self.read_name(c)?;
        if tag_name != e.as_bytes() {
            return self.format_error(format!("tag '{e}' expected: {}", lossy(&tag_name)));
        }
        self.end_tag()
    }

    fn check_stack_tag(&self, tag_name: &[u8]) -> R<()> {
        if !self.m_enforced_std_xml {
            let rest = self.skip_stack_tag_name(tag_name, 0)?;
            if !rest.is_empty() {
                return self.format_error(format!("unexpected tag: {}{}", lossy(tag_name), lossy(rest)));
            }
        }
        Ok(())
    }

    fn open_stack_tag(&mut self) -> R<()> {
        if !self.m_rejected_tag.is_empty() {
            self.rejected_name();
            return Ok(());
        }
        let c = self.begin_opening_tag()?;
        let tag_name = self.read_name(c)?;
        self.check_stack_tag(&tag_name)
    }

    fn close_stack_tag(&mut self) -> R<()> {
        if self.self_closed_tag() {
            self.end_self_closed_tag();
            return Ok(());
        }
        let c = self.begin_closing_tag()?;
        let tag_name = self.read_name(c)?;
        self.check_stack_tag(&tag_name)?;
        self.end_tag()
    }

    fn open_tag_if_named(&mut self, name: &str) -> R<()> {
        if name.is_empty() { Ok(()) } else { self.open_tag(name) }
    }

    fn close_tag_if_named(&mut self, name: &str) -> R<()> {
        if name.is_empty() { Ok(()) } else { self.close_tag(name) }
    }

    fn has_attlist(&mut self) -> R<bool> {
        Ok(self.inside_tag() && !is_end_of_tag_char(self.skip_ws()?))
    }

    fn next_is_tag(&mut self) -> R<bool> {
        self.begin_data()?;
        Ok(self.skip_ws_and_comments()? == b'<' && self.peek_char(1)? != b'/' && self.peek_char(1)? != b'!')
    }

    fn next_tag_is_closing(&mut self) -> R<bool> {
        self.begin_data()?;
        Ok(self.skip_ws_and_comments()? == b'<' && self.peek_char(1)? == b'/')
    }

    fn this_tag_is_self_closed(&mut self) -> R<bool> {
        if self.inside_opening_tag() { self.end_opening_tag_self_closed() } else { Ok(self.self_closed_tag()) }
    }

    fn no_more_elements(&mut self) -> R<bool> {
        Ok(self.this_tag_is_self_closed()? || self.next_tag_is_closing()?)
    }

    fn has_more_elements(&mut self, element_type: &CTypeInfo) -> R<bool> {
        let no_more = match self.no_more_elements() {
            Err(e) if e.is_a("CEofException") => true,
            r => r?,
        };
        if no_more {
            self.m_last_primitive.clear();
            return Ok(false);
        }
        if !self.m_enforced_std_xml || element_type.family == eTypeFamilyContainer {
            return Ok(true);
        }
        if element_type.family == eTypeFamilyPrimitive {
            // this is to handle STL containers of primitive types
            if !self.m_rejected_tag.is_empty() {
                self.m_last_primitive = self.m_rejected_tag.clone();
                return Ok(true);
            }
            let c = self.begin_opening_tag()?;
            let tag_name = self.read_name(c)?;
            self.undo_class_member();
            let res = self.m_last_primitive.is_empty() || tag_name == self.m_last_primitive || tag_name == element_type.name.as_bytes();
            if !res {
                self.m_last_primitive.clear();
            }
            return Ok(res);
        }
        if self.m_rejected_tag.is_empty() && !self.next_is_tag()? {
            return Ok(true);
        }
        let tag_name = self.next_opening_tag()?;
        self.undo_class_member();
        if element_type.name.is_empty() {
            return Ok(find_in_type(element_type, &tag_name));
        }
        Ok(tag_name == element_type.name.as_bytes())
    }

    fn begin_array_element(&mut self, element_type: &CTypeInfo) -> R<()> {
        if self.m_enforced_std_xml && element_type.family != eTypeFamilyPrimitive {
            self.top_frame().notag = true;
            return Ok(());
        }
        self.open_stack_tag()
    }

    fn end_array_element(&mut self) -> R<()> {
        if self.take_notag() { Ok(()) } else { self.close_stack_tag() }
    }

    fn unexpected_member<T>(&self, id: &[u8], items: &[CItemInfo]) -> R<T> {
        let mut message = format!("\"{}\": unexpected member, should be one of: ", lossy(id));
        for i in items {
            message += &format!("\"{}\" ", i.name);
        }
        self.format_error(message)
    }

    /// The tag that was opened last is to be read again.
    fn undo_class_member(&mut self) {
        if self.inside_opening_tag() {
            self.m_rejected_tag = self.m_last_tag.clone();
            self.m_tag_state = eTagOutside;
            self.m_leading_ws = 0;
        }
    }

    /// For a member or variant found by its tag without the class: a list of simple values has no tag of its own.
    fn undo_if_simple_list(&mut self, t: &CTypeInfo) {
        if let Some((elem_family, elem_name)) = t.element
            && elem_family == eTypeFamilyPrimitive && elem_name == t.name {
                self.top_frame().notag = true;
                self.undo_class_member();
            }
    }

    /// `BeginClassMember(classType)`
    fn begin_random_member(&mut self, names: &[&'static str], items: &[CItemInfo]) -> R<Option<usize>> {
        if self.m_rejected_tag.is_empty() && self.next_tag_is_closing()? {
            return Ok(None);
        }
        let tag_name = self.next_opening_tag()?;
        if self.m_enforced_std_xml
            && let Some(ind) = find(names, &tag_name, 0) {
                return Ok(Some(ind));
            }
        let id = self.skip_stack_tag_name_and(&tag_name, 1, b'_')?;
        match find(names, id, 0) {
            None => self.unexpected_member(id, items),
            index => Ok(index),
        }
    }

    /// `BeginClassMember(classType, pos)`
    fn begin_sequential_member(&mut self, names: &[&'static str], items: &[CItemInfo], pos: usize) -> R<Option<usize>> {
        if self.m_rejected_tag.is_empty() {
            // if class spec defines no attributes, but there are some - skip them
            if pos == 0 && self.has_attlist()? {
                self.read_undefined_attributes()?;
            }
            if self.this_tag_is_self_closed()? || self.next_tag_is_closing()? || pos >= items.len() || !self.next_is_tag()? {
                return Ok(None);
            }
        }
        let tag_name = self.next_opening_tag()?;
        // Names in ASN.1 have no '_', but tags with the name of the class do.
        if self.m_enforced_std_xml || !tag_name.contains(&b'_') {
            match find(names, &tag_name, 0) {
                None => {
                    if let Some(ind) = find_deep(items, &tag_name, pos) {
                        self.top_frame().notag = true;
                        self.undo_class_member();
                        return Ok(Some(ind));
                    }
                }
                Some(ind) if self.m_enforced_std_xml => {
                    self.undo_if_simple_list(&items[ind].type_info);
                    return Ok(Some(ind));
                }
                _ => {}
            }
        }
        if self.m_enforced_std_xml {
            self.undo_class_member();
            return Ok(None);
        }
        let id = self.skip_stack_tag_name_and(&tag_name, 1, b'_')?;
        match find(names, id, pos) {
            None => self.unexpected_member(id, items),
            index => Ok(index),
        }
    }

    /// None at `<`
    fn get_hex_char(&mut self) -> R<Option<u8>> {
        let c = self.get_char()?;
        match c {
            b'0'..=b'9' => Ok(Some(c - b'0')),
            b'A'..=b'Z' => Ok(Some(c - b'A' + 10)),
            b'a'..=b'z' => Ok(Some(c - b'a' + 10)),
            _ => {
                self.m_pos -= 1;
                if c != b'<' { self.format_error("invalid char in octet string") } else { Ok(None) }
            }
        }
    }
}

impl CObjectIStream for CObjectIStreamXml<'_> {
    fn begin_class(&mut self, name: &'static str, random_order: bool) -> R<()> {
        self.push_frame(eFrameClass, name);
        self.top_frame().random_order = random_order;
        if self.m_enforced_std_xml && self.has_attlist()? {
            // if class spec defines no attributes, but there are some - skip them
            self.read_undefined_attributes()?;
        }
        self.open_tag_if_named(name)?;
        self.push_frame(eFrameClassMember, "");
        Ok(())
    }

    fn begin_class_member(&mut self, names: &[&'static str], items: TItems, pos: usize) -> R<Option<usize>> {
        let random_order = self.m_stack[self.m_stack.len() - 2].random_order;
        let index = if random_order { self.begin_random_member(names, items())? } else { self.begin_sequential_member(names, items(), pos)? };
        if let Some(index) = index {
            self.top_frame().name = items()[index].name;
        }
        Ok(index)
    }

    /// `ReadPointerType()`
    fn is_null_pointer(&mut self) -> R<bool> {
        Ok(!self.has_attlist()? && (self.inside_opening_tag() && self.end_opening_tag_self_closed()? || self.self_closed_tag()))
    }

    fn end_class_member(&mut self) -> R<()> {
        if self.take_notag() { Ok(()) } else { self.close_stack_tag() }
    }

    fn end_class(&mut self) -> R<()> {
        self.m_stack.pop();
        let name = self.top_frame().name;
        self.close_tag_if_named(name)?;
        self.m_stack.pop();
        Ok(())
    }

    fn begin_choice(&mut self, name: &'static str) -> R<()> {
        self.push_frame(eFrameChoice, name);
        self.open_tag_if_named(name)?;
        self.push_frame(eFrameChoiceVariant, "");
        Ok(())
    }

    fn begin_choice_variant(&mut self, names: &[&'static str], items: TItems) -> R<usize> {
        const NO_VARIANT: &str = "choice variant id expected";
        if self.m_rejected_tag.is_empty() {
            // if spec defines no attributes, but there are some - skip them
            if self.has_attlist()? {
                self.read_undefined_attributes()?;
            }
            if self.self_closed_tag() {
                return self.format_error(NO_VARIANT);
            }
            if self.next_tag_is_closing()? {
                // FindEmpty: a container may be empty
                let Some(ind) = items().iter().position(|i| i.type_info.family == eTypeFamilyContainer) else {
                    return self.format_error(NO_VARIANT);
                };
                self.top_frame().notag = true;
                self.top_frame().name = items()[ind].name;
                return Ok(ind);
            }
        }
        let tag_name = self.next_opening_tag()?;
        let ind = if self.m_enforced_std_xml {
            let Some(ind) = find(names, &tag_name, 0) else {
                self.undo_class_member();
                return self.unexpected_member(&tag_name, items());
            };
            self.undo_if_simple_list(&items()[ind].type_info);
            ind
        } else {
            let id = self.skip_stack_tag_name_and(&tag_name, 1, b'_')?;
            match find(names, id, 0) {
                None => return self.unexpected_member(&tag_name, items()),
                Some(ind) => ind,
            }
        };
        self.top_frame().name = items()[ind].name;
        Ok(ind)
    }

    fn end_choice_variant(&mut self) -> R<()> {
        if self.take_notag() { Ok(()) } else { self.close_stack_tag() }
    }

    fn end_choice(&mut self) -> R<()> {
        self.m_stack.pop();
        let name = self.top_frame().name;
        self.close_tag_if_named(name)?;
        self.m_stack.pop();
        Ok(())
    }

    fn begin_named_type(&mut self, name: &'static str) -> R<()> {
        self.push_frame(eFrameNamed, name);
        self.open_tag(name)
    }

    fn end_named_type(&mut self) -> R<()> {
        let name = self.top_frame().name;
        self.close_tag(name)?;
        self.m_stack.pop();
        Ok(())
    }

    // ReadContainerContents: containers have no names.
    fn begin_container(&mut self, _random_order: bool, element_type: &CTypeInfo) -> R<()> {
        if !element_type.will_have_name() {
            self.push_frame(eFrameArrayElement, "");
        }
        Ok(())
    }

    fn begin_container_element(&mut self, element_type: &CTypeInfo) -> R<bool> {
        if element_type.will_have_name() {
            return self.has_more_elements(element_type);
        }
        if std::mem::take(&mut self.top_frame().more) {
            return Ok(true);
        }
        if !self.has_more_elements(element_type)? {
            return Ok(false);
        }
        self.begin_array_element(element_type)?;
        Ok(true)
    }

    fn end_container_element(&mut self, element_type: &CTypeInfo) -> R<()> {
        if element_type.will_have_name() {
            return Ok(());
        }
        if !self.m_rejected_tag.is_empty() && find_in_type(element_type, &self.m_rejected_tag) {
            self.top_frame().more = true;
            return Ok(());
        }
        self.end_array_element()
    }

    fn end_container(&mut self, element_type: &CTypeInfo) -> R<()> {
        if !element_type.will_have_name() {
            self.m_stack.pop();
        }
        Ok(())
    }

    fn read_number(&mut self, size: usize, signed: bool) -> R<i128> {
        self.begin_data()?;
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
        if !V::NAME.is_empty() {
            // global enum
            self.open_tag(V::NAME)?;
        }
        let value;
        if self.inside_opening_tag() {
            // try to read attribute 'value'
            if is_end_of_tag_char(self.skip_ws()?) {
                // no attribute
                if !V::IS_INTEGER {
                    return self.format_error("attribute 'value' expected");
                }
                self.m_pos += 1;
                self.found_gt();
                value = self.get_int4()?;
            } else {
                let mut found = false;
                while self.has_attlist()? {
                    if self.read_attribute_name()? == b"value" {
                        found = true;
                        break;
                    }
                    self.read_attribute_value(&mut string::new(), false)?;
                }
                if !found {
                    self.end_opening_tag_self_closed()?;
                    return Err(self.throw_error(CSerialException::eMissingValue, "attribute 'value' is missing".into()));
                }
                let mut value_name = string::new();
                self.read_attribute_value(&mut value_name, false)?;
                value = find_value::<V>(value_name.trim_ascii())?;
                if !self.end_opening_tag_self_closed()? && V::IS_INTEGER {
                    // read integer value
                    self.skip_ws_and_comments()?;
                    if value != self.get_int4()? {
                        return Err(self.throw_error(CSerialException::eInvalidData, "incompatible name and value of named integer".into()));
                    }
                }
            }
        } else {
            // outside of tag
            if !V::IS_INTEGER {
                return self.format_error("attribute 'value' expected");
            }
            value = self.get_int4()?;
        }
        if !V::NAME.is_empty() {
            // global enum
            self.close_tag(V::NAME)?;
        }
        Ok(value)
    }

    fn read_bool(&mut self) -> R<bool> {
        // accept both   <a>true</a>   and   <a value="true"/>
        let mut value = string::new();
        let mut haveattr = false;
        while self.has_attlist()? {
            if self.read_attribute_name()? == b"value" {
                self.read_attribute_value(&mut value, false)?;
                haveattr = true;
                continue;
            }
            self.read_attribute_value(&mut string::new(), false)?;
        }
        if !haveattr {
            value = self.read_word()?;
        }
        let r = match value.trim_ascii() {
            b"true" | b"1" => true,
            b"false" | b"0" => false,
            v => return self.format_error(format!("'true' or 'false' value expected: {}", lossy(v))),
        };
        if !self.end_opening_tag_self_closed()? && !self.next_tag_is_closing()? {
            return self.format_error("boolean tag must have empty contents");
        }
        Ok(r)
    }

    fn read_double(&mut self) -> R<f64> {
        let s = self.read_word()?;
        let (result, used) = NStr::string_to_double_posix(&s, NStr::fDecimalPosixFinite);
        if s[used..].iter().any(|&c| !is_white_space(c)) {
            return self.format_error("invalid float number");
        }
        Ok(result)
    }

    fn read_null(&mut self) -> R<()> {
        if !self.end_opening_tag_self_closed()? && !self.next_tag_is_closing()? {
            return self.format_error("empty tag expected");
        }
        Ok(())
    }

    fn read_string(&mut self, _: EStringType) -> R<string> {
        if self.end_opening_tag_self_closed()? { Ok(string::new()) } else { self.read_tag_data() }
    }

    fn read_string_store(&mut self) -> R<string> {
        self.read_string(eStringTypeVisible)
    }

    fn read_byte_block(&mut self) -> R<Vec<u8>> {
        self.begin_data()?;
        let mut v = Vec::new();
        while let Some(c1) = self.get_hex_char()? {
            match self.get_hex_char()? {
                Some(c2) => v.push(((c1 as u32) << 4 | c2 as u32) as u8),
                None => {
                    v.push(((c1 as u32) << 4) as u8);
                    break;
                }
            }
        }
        Ok(v)
    }

    fn read_bit_string(&mut self) -> R<Vec<bool>> {
        let mut v = Vec::new();
        if self.end_opening_tag_self_closed()? {
            return Ok(v);
        }
        loop {
            match self.get_char()? {
                b'1' => v.push(true),
                b'0' => v.push(false),
                c if is_white_space(c) => {}
                c => {
                    self.m_pos -= 1;
                    if c == b'<' {
                        return Ok(v);
                    }
                    return self.format_error("invalid char in bit string");
                }
            }
        }
    }

    fn get_stack_depth(&self) -> usize {
        self.m_stack.len()
    }

    fn unwind(&mut self, depth: usize) {
        self.m_stack.truncate(depth);
    }

    fn throw_error(&self, code: i32, msg: String) -> CException {
        CException::new(file!(), line!(), "CSerialException", code, format!("line {}: {msg}", self.m_line).into_bytes()).code_string(CSerialException::get_err_code_string(code))
    }
}
