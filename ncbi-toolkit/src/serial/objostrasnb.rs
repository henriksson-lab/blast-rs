//! serial/objostrasnb: writing of binary ASN.1 (BER with NCBI's automatic tagging).
use super::objistrasnb::*;
use super::*;
use crate::corelib::ncbistr::NStr;

const DBL_DIG: u32 = 15;

pub struct CObjectOStreamAsnBinary {
    m_output: Vec<u8>,
    m_fix_method: EFixNonPrint,
}

impl CObjectOStreamAsnBinary {
    pub fn new(how: EFixNonPrint) -> Self {
        CObjectOStreamAsnBinary { m_output: Vec::new(), m_fix_method: how }
    }

    /// `out << object`
    pub fn write<T: CSerialObject>(&mut self, object: &T) -> Result<(), CException> {
        object.write_object(self)
    }

    pub fn into_bytes(self) -> Vec<u8> {
        self.m_output
    }

    fn write_length(&mut self, length: usize) {
        if length <= 127 {
            self.m_output.push(length as u8);
        } else {
            let b = length.to_be_bytes();
            let skip = length.leading_zeros() as usize / 8;
            self.m_output.push(0x80 + (b.len() - skip) as u8);
            self.m_output.extend_from_slice(&b[skip..]);
        }
    }

    fn write_context_tag(&mut self, index: usize) {
        if index < eLongTag as usize {
            self.m_output.push(eContextSpecific | eConstructed | index as u8);
        } else {
            self.m_output.push(eContextSpecific | eConstructed | eLongTag);
            // find first non zero 7bits
            let mut shift = 28;
            while (index >> shift) & 0x7f == 0 {
                shift -= 7;
            }
            while shift != 0 {
                self.m_output.push((index >> shift) as u8 | 0x80);
                shift -= 7;
            }
            self.m_output.push(index as u8 & 0x7f);
        }
        self.m_output.push(eIndefiniteLengthByte);
    }

    fn write_end_of_content(&mut self) {
        self.m_output.extend_from_slice(&[0, 0]);
    }

    /// Fewest bytes that hold the number with its sign.
    fn write_number_value(&mut self, v: i128) {
        let mut n = 1;
        while n < 16 && (v >> (8 * n - 1)) != 0 && (v >> (8 * n - 1)) != -1 {
            n += 1;
        }
        self.m_output.push(n as u8);
        self.m_output.extend_from_slice(&v.to_be_bytes()[16 - n..]);
    }
}

impl CObjectOStream for CObjectOStreamAsnBinary {
    fn begin_class(&mut self, _name: &'static str, random_order: bool) {
        self.m_output.push(eConstructed | if random_order { eSet } else { eSequence });
        self.m_output.push(eIndefiniteLengthByte);
    }

    fn begin_class_member(&mut self, _name: &'static str, index: usize, _member_type: &CTypeInfo) {
        self.write_context_tag(index);
    }

    fn end_class_member(&mut self) {
        self.write_end_of_content();
    }

    fn end_class(&mut self) {
        self.write_end_of_content();
    }

    fn begin_choice_variant(&mut self, _name: &'static str, index: usize, _variant_type: &CTypeInfo) {
        self.write_context_tag(index);
    }

    fn end_choice_variant(&mut self) {
        self.write_end_of_content();
    }

    fn begin_container(&mut self, random_order: bool) {
        self.begin_class("", random_order);
    }

    fn begin_container_element(&mut self, _element_type: &CTypeInfo) {}

    fn end_container(&mut self) {
        self.write_end_of_content();
    }

    fn write_number(&mut self, v: i128) {
        self.m_output.push(eInteger);
        self.write_number_value(v);
    }

    fn write_enum<V: CEnumeratedTypeValues>(&mut self, v: i32) -> Result<(), CException> {
        if V::IS_INTEGER {
            self.m_output.push(eInteger);
        } else {
            if V::find_name(v).is_none() {
                crate::NCBI_THROW!(CSerialException, eInvalidData, format!("invalid value of enumerated type {}: {v}", V::NAME));
            }
            self.m_output.push(eEnumerated);
        }
        self.write_number_value(v as i128);
        Ok(())
    }

    fn write_bool(&mut self, v: bool) {
        self.m_output.extend_from_slice(&[eBoolean, 1, v as u8]);
    }

    fn write_double(&mut self, v: f64) -> Result<(), CException> {
        self.m_output.push(eReal);
        let special = if v.is_nan() {
            eNotANumber
        } else if v == f64::INFINITY {
            ePositiveInfinity
        } else if v == f64::NEG_INFINITY {
            eNegativeInfinity
        } else {
            let s = NStr::double_to_string_posix(v, DBL_DIG);
            self.write_length(s.len() + 1);
            self.m_output.push(0);
            self.m_output.extend_from_slice(&s);
            return Ok(());
        };
        self.m_output.extend_from_slice(&[1, special]);
        Ok(())
    }

    fn write_null(&mut self) {
        self.m_output.extend_from_slice(&[eNull, 0]);
    }

    /// UTF8 strings get the tag of visible ones, unless SERIAL/WRITE_UTF8STRING_TAG is set.
    fn write_string(&mut self, v: &string, t: EStringType) -> Result<(), CException> {
        self.m_output.push(eVisibleString);
        if t != eStringTypeVisible || self.m_fix_method == eFNP_Allow || v.iter().all(|&c| good_visible_char(c)) {
            self.write_length(v.len());
            self.m_output.extend_from_slice(v);
            return Ok(());
        }
        let mut fixed = string::with_capacity(v.len());
        for &c in v {
            // eFNP_Throw is not used for writing.
            match if good_visible_char(c) { Some(c) } else { replace_visible_char(c, self.m_fix_method, v).unwrap_or(Some(b'#')) } {
                Some(c) => fixed.push(c),
                None => {}
            }
        }
        self.write_length(fixed.len());
        self.m_output.extend_from_slice(&fixed);
        Ok(())
    }

    fn write_string_store(&mut self, v: &string) -> Result<(), CException> {
        self.m_output.push(STRING_STORE_TAG);
        self.write_length(v.len());
        self.m_output.extend_from_slice(v);
        Ok(())
    }

    fn write_byte_block(&mut self, v: &[u8]) {
        self.m_output.push(eOctetString);
        self.write_length(v.len());
        self.m_output.extend_from_slice(v);
    }

    fn write_bit_string(&mut self, v: &[bool]) {
        self.m_output.push(eBitString);
        if v.is_empty() {
            self.write_length(0);
            return;
        }
        self.write_length(v.len().div_ceil(8) + 1);
        self.m_output.push(((8 - v.len() % 8) % 8) as u8);
        for byte in v.chunks(8) {
            self.m_output.push(byte.iter().enumerate().fold(0, |a, (i, &b)| a | (b as u8) << (7 - i)));
        }
    }
}
