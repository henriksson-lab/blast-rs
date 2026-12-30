//! serial/objostrxml: writing of objects as XML.
//!
//! Left out: what only types from a DTD or an XML schema have (attribute lists, members without a tag, any content, nil
//! values, namespaces of single types), base64 for bytes, and the fixed format of real numbers. BLAST's types all come
//! from ASN.1 specifications.
use super::objistrasnb::{eFNP_ReplaceAndWarn, replace_visible_char};
use super::objostrasn::COStreamBuffer;
use super::*;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistr_utf8::{CUtf8, EEncoding, EEncoding::*};
use std::collections::BTreeMap;
use std::sync::RwLock;

static sm_DefaultDTDFilePrefix: RwLock<string> = RwLock::new(string::new());
const sm_DefaultSchemaNamespace: &str = "http://www.ncbi.nlm.nih.gov";
const s_SchemaInstanceNamespace: &str = "http://www.w3.org/2001/XMLSchema-instance";
const DBL_DIG: u32 = 15;
const HEX: &[u8; 16] = b"0123456789ABCDEF";

#[derive(Clone, Copy, PartialEq, Debug)]
enum ETagAction {
    eTagOpen,
    eTagClose,
    eTagSelfClosed,
}
use ETagAction::*;

#[derive(Clone, Copy, PartialEq)]
enum ESpecRef {
    eSpecRefNotSet,
    eSpecRefNone,
    eSpecRefDTD,
    eSpecRefSchema,
}
use ESpecRef::*;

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
}

pub struct CObjectOStreamXml {
    m_output: COStreamBuffer,
    m_stack: Vec<TFrame>,
    m_last_tag_action: ETagAction,
    m_spec_ref: ESpecRef,
    m_end_tag: bool,
    m_dtd_file_prefix: Option<string>,
    m_enforced_std_xml: bool,
    m_encoding: EEncoding,
    m_string_encoding: EEncoding,
    m_use_schema_loc: bool,
    m_default_schema_namespace: string,
    m_ns_name_to_prefix: BTreeMap<string, string>,
    m_skip_indent: bool,
    /// `GetModuleName()` of the type that names the schema
    m_root_module: string,
}

impl Default for CObjectOStreamXml {
    fn default() -> Self {
        Self::new()
    }
}

impl CObjectOStreamXml {
    pub fn new() -> Self {
        let mut m_output = COStreamBuffer::new();
        m_output.m_back_limit = 1;
        CObjectOStreamXml {
            m_output,
            m_stack: Vec::new(),
            m_last_tag_action: eTagClose,
            m_spec_ref: eSpecRefNotSet,
            m_end_tag: true,
            m_dtd_file_prefix: None,
            m_enforced_std_xml: false,
            m_encoding: eEncoding_Unknown,
            m_string_encoding: eEncoding_UTF8,
            m_use_schema_loc: true,
            m_default_schema_namespace: sm_DefaultSchemaNamespace.into(),
            m_ns_name_to_prefix: BTreeMap::new(),
            m_skip_indent: false,
            m_root_module: string::new(),
        }
    }

    pub fn set_encoding(&mut self, enc: EEncoding) {
        self.m_encoding = enc;
    }

    pub fn set_default_string_encoding(&mut self, enc: EEncoding) {
        self.m_string_encoding = enc;
    }

    pub fn set_reference_schema(&mut self, use_schema: bool) {
        self.m_spec_ref = if use_schema { eSpecRefSchema } else { eSpecRefNone };
    }

    fn get_reference_schema(&self) -> bool {
        self.m_spec_ref == eSpecRefSchema
    }

    pub fn set_reference_dtd(&mut self, use_dtd: bool) {
        self.m_spec_ref = if use_dtd { eSpecRefDTD } else { eSpecRefNone };
    }

    pub fn set_use_schema_location(&mut self, use_loc: bool) {
        self.m_use_schema_loc = use_loc;
    }

    /// Tags of members without the name of their class
    pub fn set_enforced_std_xml(&mut self, set: bool) {
        self.m_enforced_std_xml = set;
    }

    pub fn set_dtd_file_prefix(&mut self, prefix: &str) {
        self.m_dtd_file_prefix = Some(prefix.into());
    }

    /// For all streams of the program
    pub fn set_default_dtd_file_prefix(def_prefix: &str) {
        *sm_DefaultDTDFilePrefix.write().unwrap_or_else(|e| e.into_inner()) = def_prefix.into();
    }

    fn get_dtd_file_prefix(&self) -> string {
        self.m_dtd_file_prefix.clone().unwrap_or_else(|| sm_DefaultDTDFilePrefix.read().unwrap_or_else(|e| e.into_inner()).clone())
    }

    pub fn set_default_schema_namespace(&mut self, schema_ns: &str) {
        self.m_default_schema_namespace = schema_ns.into();
    }

    /// `Write()`
    pub fn write<T: CSerialObject>(&mut self, object: &T) -> Result<(), CException> {
        self.push_frame(eFrameNamed, T::NAME);
        self.write_file_header::<T>()?;
        object.write_object(self)?;
        self.end_of_write();
        self.m_stack.pop();
        Ok(())
    }

    /// `Write()` of a stream whose `WriteFileHeader()` does nothing
    pub fn write_no_file_header<T: CSerialObject>(&mut self, object: &T) -> Result<(), CException> {
        self.push_frame(eFrameNamed, T::NAME);
        object.write_object(self)?;
        self.end_of_write();
        self.m_stack.pop();
        Ok(())
    }

    /// `WriteObject()`: only the object, without header and last end of line
    pub fn write_bare_object<T: CSerialObject>(&mut self, object: &T) -> Result<(), CException> {
        object.write_object(self)
    }

    pub fn into_bytes(self) -> Vec<u8> {
        self.m_output.m_output
    }

    fn write_file_header<T: CSerialObject>(&mut self) -> Result<(), CException> {
        self.m_output.put_string(b"<?xml version=\"1.0");
        if self.m_encoding != eEncoding_Unknown {
            self.m_output.put_string(b"\" encoding=\"");
            self.m_output.put_string(CUtf8::encoding_to_string(self.m_encoding)?.as_bytes());
        }
        self.m_output.put_string(b"\"?>");
        if self.m_spec_ref == eSpecRefNotSet {
            self.m_spec_ref = if !self.m_enforced_std_xml { eSpecRefDTD } else { eSpecRefSchema };
        }
        if self.m_spec_ref == eSpecRefDTD {
            self.m_output.put_eol(true);
            self.m_output.put_string(b"<!DOCTYPE ");
            self.m_output.put_string(T::NAME.as_bytes());
            self.m_output.put_string(b" PUBLIC \"");
            self.m_output.put_string(b"-//NCBI//");
            // GetPublicModuleName
            let name: string = T::MODULE.bytes().map(|c| if c.is_ascii_alphanumeric() { c } else { b' ' }).collect();
            self.m_output.put_string(&name);
            self.m_output.put_string(b"/EN");
            self.m_output.put_string(b"\"");
            self.m_output.put_string(b" \"");
            let prefix = self.get_dtd_file_prefix();
            self.m_output.put_string(&prefix);
            self.m_output.put_string(&Self::get_module_name::<T>());
            self.m_output.put_string(b".dtd\">");
        }
        self.m_last_tag_action = eTagClose;
        self.m_ns_name_to_prefix.clear();
        self.m_root_module = Self::get_module_name::<T>();
        Ok(())
    }

    fn get_module_name<T: CSerialObject>() -> string {
        T::MODULE.bytes().map(|c| if c == b'-' { b'_' } else { c }).collect()
    }

    fn end_of_write(&mut self) {
        self.m_output.put_eol(false);
        self.m_output.flush_buffer(true);
    }

    /// The first type written names the namespaces, all others are in the same ones.
    fn x_write_class_namespace(&mut self) {
        self.open_tag_end_back();
        let ns_name = self.m_default_schema_namespace.clone();
        if !self.m_ns_name_to_prefix.contains_key(&ns_name) {
            self.m_output.put_eol(true);
            self.m_output.put_string(b"    xmlns");
            self.m_output.put_string(b"=\"");
            self.m_output.put_string(&[&ns_name[..], b"\""].concat());
            self.m_ns_name_to_prefix.insert(ns_name.clone(), string::new());
        }
        if self.m_use_schema_loc {
            let xs_name: string = s_SchemaInstanceNamespace.into();
            let xs_prefix: string = b"xs".to_vec();
            if !self.m_ns_name_to_prefix.contains_key(&xs_name) {
                self.m_ns_name_to_prefix.insert(xs_name.clone(), xs_prefix.clone());
                self.m_output.put_eol(true);
                self.m_output.put_string(b"    xmlns:");
                self.m_output.put_string(&[&xs_prefix[..], b"=\""].concat());
                self.m_output.put_string(&[&xs_name[..], b"\""].concat());
                self.m_output.put_eol(true);
                self.m_output.put_string(b"    ");
                self.m_output.put_string(&xs_prefix);
                self.m_output.put_string(b":schemaLocation=\"");
                self.m_output.put_string(&[&ns_name[..], b" "].concat());
                let file = [self.get_dtd_file_prefix(), self.m_root_module.clone()].concat();
                self.m_output.put_string(&file);
                self.m_output.put_string(b".xsd\"");
                self.m_output.put_eol(true);
            }
        }
        self.open_tag_end();
    }

    fn write_escaped_char(&mut self, c: u8) {
        match c {
            b'&' => self.m_output.put_string(b"&amp;"),
            b'<' => self.m_output.put_string(b"&lt;"),
            b'>' => self.m_output.put_string(b"&gt;"),
            b'\'' => self.m_output.put_string(b"&apos;"),
            b'"' => self.m_output.put_string(b"&quot;"),
            0..0x20 => {
                self.m_output.put_string(b"&#x");
                let (hi, lo) = (c >> 4, c & 0xF);
                if hi != 0 {
                    self.m_output.put_char(b"0123456789abcdef"[hi as usize]);
                }
                self.m_output.put_char(b"0123456789abcdef"[lo as usize]);
                self.m_output.put_char(b';');
            }
            _ => self.m_output.put_char(c),
        }
    }

    fn x_verify_char(x: u8) -> Result<u8, CException> {
        let bad_char = x < 0x20 && x > 0x0 && x != 0x9 && x != 0xA && x != 0xD;
        Ok(if bad_char { replace_visible_char(x, eFNP_ReplaceAndWarn, b"")?.unwrap_or(0) } else { x })
    }

    fn write_encoded_char(&mut self, str: &[u8], src: &mut usize, t: EStringType) -> Result<(), CException> {
        let enc_in = if t == eStringTypeUTF8 { eEncoding_UTF8 } else { self.m_string_encoding };
        let enc_out = if self.m_encoding == eEncoding_Unknown { eEncoding_UTF8 } else { self.m_encoding };
        if enc_in == enc_out || enc_in == eEncoding_Unknown || str[*src] & 0x80 == 0 {
            let s = Self::x_verify_char(str[*src])?;
            if s != 0 {
                self.write_escaped_char(s);
            }
        } else if enc_out != eEncoding_UTF8 {
            let ch_u = if enc_in == eEncoding_UTF8 { CUtf8::decode(str, src)? } else { CUtf8::char_to_symbol(str[*src], enc_in)? };
            let s = Self::x_verify_char(CUtf8::symbol_to_char(ch_u, enc_out)?)?;
            if s != 0 {
                self.write_escaped_char(s);
            }
        } else {
            for t in CUtf8::char_as_utf8(str[*src], enc_in)? {
                let s = Self::x_verify_char(t)?;
                if s != 0 {
                    self.write_escaped_char(s);
                }
            }
        }
        Ok(())
    }

    fn push_frame(&mut self, frame_type: EFrameType, name: &'static str) {
        self.m_stack.push(TFrame { frame_type, name, notag: false });
    }

    fn top_frame(&mut self) -> &mut TFrame {
        self.m_stack.last_mut().expect("the frame of the object being written")
    }

    /// Leaves the top frame; true if it had no tag.
    fn pop_notag(&mut self) -> bool {
        self.m_stack.pop().is_some_and(|f| f.notag)
    }

    fn open_tag_start(&mut self) {
        if self.m_skip_indent {
            self.m_skip_indent = false;
        } else {
            self.m_output.put_eol(false);
            self.m_output.put_indent();
        }
        self.m_output.put_char(b'<');
        self.m_last_tag_action = eTagOpen;
        self.m_end_tag = false;
    }

    fn open_tag_end(&mut self) {
        if self.m_last_tag_action == eTagOpen {
            self.m_output.put_char(b'>');
            self.m_output.inc_indent_level();
            self.m_last_tag_action = eTagClose;
        }
    }

    fn open_tag_end_back(&mut self) {
        debug_assert!(self.m_last_tag_action == eTagClose);
        self.m_last_tag_action = eTagOpen;
        self.m_output.back_char(b'>');
        self.m_output.dec_indent_level();
    }

    fn self_close_tag_end(&mut self) {
        debug_assert!(self.m_last_tag_action == eTagOpen);
        self.m_output.put_string(b"/>");
        self.m_last_tag_action = eTagSelfClosed;
        self.m_end_tag = true;
        self.m_skip_indent = false;
    }

    fn eol_if_empty_tag(&mut self) {
        debug_assert!(self.m_last_tag_action != eTagSelfClosed);
        if self.m_last_tag_action == eTagOpen {
            self.m_last_tag_action = eTagClose;
        }
    }

    fn close_tag_start(&mut self) {
        debug_assert!(self.m_last_tag_action != eTagSelfClosed);
        self.m_output.dec_indent_level();
        if self.m_end_tag && !self.m_skip_indent {
            self.m_output.put_eol(false);
            self.m_output.put_indent();
        }
        self.m_output.put_string(b"</");
        self.m_last_tag_action = eTagOpen;
    }

    fn close_tag_end(&mut self) {
        self.m_output.put_char(b'>');
        self.m_last_tag_action = eTagClose;
        self.m_end_tag = true;
        self.m_skip_indent = false;
    }

    /// `level` counts from the top frame.
    fn print_tag_name(&mut self, level: usize) {
        let frame = &self.m_stack[self.m_stack.len() - 1 - level];
        let (frame_type, name) = (frame.frame_type, frame.name);
        match frame_type {
            eFrameNamed | eFrameClass | eFrameChoice => {
                if !name.is_empty() {
                    self.m_output.put_string(name.as_bytes());
                } else {
                    self.print_tag_name(level + 1);
                }
            }
            eFrameClassMember | eFrameChoiceVariant => {
                if !self.m_enforced_std_xml {
                    self.print_tag_name(level + 1);
                    self.m_output.put_char(b'_');
                }
                self.m_output.put_string(name.as_bytes());
            }
            eFrameArrayElement => {
                self.print_tag_name(level + 1);
                if !self.m_enforced_std_xml {
                    self.m_output.put_string(b"_E");
                }
            }
        }
    }

    fn open_stack_tag(&mut self) {
        self.open_tag_start();
        self.print_tag_name(0);
        self.open_tag_end();
    }

    fn close_stack_tag(&mut self) {
        if self.m_last_tag_action == eTagSelfClosed {
            self.m_last_tag_action = eTagClose;
        } else {
            self.close_tag_start();
            self.print_tag_name(0);
            self.close_tag_end();
        }
    }

    fn open_tag(&mut self, name: &str) {
        self.open_tag_start();
        self.m_output.put_string(name.as_bytes());
        self.open_tag_end();
    }

    fn close_tag(&mut self, name: &str) {
        if self.m_last_tag_action == eTagSelfClosed {
            self.m_last_tag_action = eTagClose;
        } else {
            self.close_tag_start();
            self.m_output.put_string(name.as_bytes());
            self.close_tag_end();
        }
    }

    fn open_tag_if_named(&mut self, name: &str) {
        if !name.is_empty() {
            self.open_tag(name);
        }
    }

    fn close_tag_if_named(&mut self, name: &str) {
        if !name.is_empty() {
            self.close_tag(name);
        }
    }

    /// What `BeginClassMember()` and `BeginChoiceVariant()` have in common
    fn begin_item(&mut self, item_type: &CTypeInfo) {
        if self.m_enforced_std_xml {
            let mut need_tag = true;
            if let Some((elem_family, elem_name)) = item_type.element {
                need_tag = elem_family != eTypeFamilyPrimitive || elem_name != item_type.name;
            }
            if need_tag {
                self.open_stack_tag();
            } else {
                self.top_frame().notag = true;
            }
            if item_type.family == eTypeFamilyPrimitive {
                self.m_skip_indent = false;
            }
        } else {
            self.open_stack_tag();
        }
    }
}

impl CObjectOStream for CObjectOStreamXml {
    fn begin_class(&mut self, name: &'static str, _random_order: bool) {
        // WriteClass
        self.push_frame(eFrameClass, name);
        if name.is_empty() {
            return;
        }
        self.open_tag_if_named(name);
        if self.get_reference_schema() {
            self.x_write_class_namespace();
        }
    }

    fn end_class(&mut self) {
        let name = self.top_frame().name;
        if !name.is_empty() {
            if self.m_last_tag_action != eTagSelfClosed {
                self.eol_if_empty_tag();
            }
            if self.m_last_tag_action == eTagSelfClosed {
                self.m_last_tag_action = eTagClose;
            } else {
                self.close_tag_if_named(name);
            }
        }
        self.m_stack.pop();
    }

    fn begin_class_member(&mut self, name: &'static str, _index: usize, member_type: &CTypeInfo) {
        self.push_frame(eFrameClassMember, name);
        self.begin_item(member_type);
    }

    fn end_class_member(&mut self) {
        if self.top_frame().notag {
            if self.m_last_tag_action == eTagOpen {
                self.open_tag_end();
            }
        } else {
            self.close_stack_tag();
        }
        self.m_stack.pop();
    }

    fn begin_choice(&mut self, name: &'static str) {
        self.push_frame(eFrameChoice, name);
        self.open_tag_if_named(name);
        if self.get_reference_schema() {
            self.x_write_class_namespace();
        }
    }

    fn end_choice(&mut self) {
        let name = self.top_frame().name;
        self.close_tag_if_named(name);
        self.m_stack.pop();
    }

    fn begin_choice_variant(&mut self, name: &'static str, _index: usize, variant_type: &CTypeInfo) {
        self.push_frame(eFrameChoiceVariant, name);
        self.begin_item(variant_type);
    }

    fn end_choice_variant(&mut self) {
        if !self.top_frame().notag {
            self.close_stack_tag();
        }
        self.m_stack.pop();
    }

    fn begin_named_type(&mut self, name: &'static str) {
        self.push_frame(eFrameNamed, name);
        self.open_tag(name);
        if self.get_reference_schema() {
            self.x_write_class_namespace();
        }
    }

    fn end_named_type(&mut self) {
        let name = self.top_frame().name;
        self.close_tag(name);
        self.m_stack.pop();
    }

    // WriteContainer: containers have no names.
    fn begin_container(&mut self, _random_order: bool) {}

    fn end_container(&mut self) {}

    fn begin_container_element(&mut self, element_type: &CTypeInfo) {
        if element_type.will_have_name() {
            return;
        }
        self.push_frame(eFrameArrayElement, "");
        // BeginArrayElement
        if self.m_enforced_std_xml && element_type.family != eTypeFamilyPrimitive {
            self.top_frame().notag = true;
            return;
        }
        self.open_stack_tag();
    }

    fn end_container_element(&mut self, element_type: &CTypeInfo) {
        if element_type.will_have_name() {
            return;
        }
        if !self.top_frame().notag {
            self.close_stack_tag();
        }
        self.pop_notag();
    }

    fn write_number(&mut self, v: i128) {
        self.m_output.put_string(v.to_string().as_bytes());
    }

    fn write_enum<V: CEnumeratedTypeValues>(&mut self, value: i32) -> Result<(), CException> {
        let value_name = match V::find_name(value) {
            Some(name) => name,
            None if V::IS_INTEGER => "",
            None => crate::NCBI_THROW!(CSerialException, eInvalidData, format!("invalid value of enumerated type {}: {value}", V::NAME)),
        };
        if !V::NAME.is_empty() {
            self.open_tag_start();
            self.m_output.put_string(V::NAME.as_bytes());
            if !value_name.is_empty() {
                self.m_output.put_string(b" value=\"");
                self.m_output.put_string(value_name.as_bytes());
                self.m_output.put_char(b'"');
            }
            if V::IS_INTEGER {
                self.open_tag_end();
                self.write_number(value as i128);
                self.close_tag_start();
                self.m_output.put_string(V::NAME.as_bytes());
                self.close_tag_end();
            } else {
                self.self_close_tag_end();
                self.m_last_tag_action = eTagClose;
            }
        } else if value_name.is_empty() {
            self.write_number(value as i128);
        } else {
            self.open_tag_end_back();
            self.m_output.put_string(b" value=\"");
            self.m_output.put_string(value_name.as_bytes());
            self.m_output.put_char(b'"');
            if V::IS_INTEGER {
                self.open_tag_end();
                self.write_number(value as i128);
            } else {
                self.self_close_tag_end();
            }
        }
        Ok(())
    }

    fn write_bool(&mut self, data: bool) {
        if !self.m_enforced_std_xml {
            self.open_tag_end_back();
            self.m_output.put_string(if data { b" value=\"true\"" } else { b" value=\"false\"" });
            self.self_close_tag_end();
        } else {
            self.m_output.put_string(if data { b"true" } else { b"false" });
        }
    }

    fn write_double(&mut self, data: f64) -> Result<(), CException> {
        if data.is_nan() {
            self.m_output.put_string(b"NaN");
        } else if data.is_infinite() {
            if data < 0. {
                self.m_output.put_char(b'-');
            }
            self.m_output.put_string(b"INF");
        } else {
            self.m_output.put_string(&NStr::double_to_string_posix(data, DBL_DIG));
        }
        Ok(())
    }

    fn write_null(&mut self) {
        self.open_tag_end_back();
        self.self_close_tag_end();
    }

    fn write_string(&mut self, str: &string, t: EStringType) -> Result<(), CException> {
        // up to a NUL, like c_str()
        let mut src = 0;
        while src < str.len() && str[src] != 0 {
            self.write_encoded_char(str, &mut src, t)?;
            src += 1;
        }
        Ok(())
    }

    fn write_string_store(&mut self, str: &string) -> Result<(), CException> {
        for &c in str {
            self.write_escaped_char(c);
        }
        Ok(())
    }

    fn write_byte_block(&mut self, bytes: &[u8]) {
        for &c in bytes {
            self.m_output.put_char(HEX[c as usize >> 4]);
            self.m_output.put_char(HEX[c as usize & 0xf]);
        }
    }

    fn write_bit_string(&mut self, obj: &[bool]) {
        for &b in obj {
            self.m_output.put_char(if b { b'1' } else { b'0' });
        }
    }
}
