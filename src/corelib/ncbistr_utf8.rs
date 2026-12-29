//! corelib/ncbistr, part: `NStr::HtmlDecode`, and what it needs of `CUtf8`.
use super::ncbiexpt::CException;
use super::ncbistr::{CStringException, NStr};
use super::string;
use crate::NCBI_THROW2;

pub type TUnicodeSymbol = u32;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum EEncoding {
    eEncoding_Unknown,
    eEncoding_UTF8,
    eEncoding_Ascii,
    /// Note: the encoding of Windows 1252 without the characters 0x80-0x9f
    eEncoding_ISO8859_1,
    eEncoding_Windows_1252,
    eEncoding_CESU8,
}
use EEncoding::*;

#[rustfmt::skip]
const s_cp1252_table: [TUnicodeSymbol; 32] = [
    0x20AC, 0x003F, 0x201A, 0x0192, 0x201E, 0x2026, 0x2020, 0x2021,
    0x02C6, 0x2030, 0x0160, 0x2039, 0x0152, 0x003F, 0x017D, 0x003F,
    0x003F, 0x2018, 0x2019, 0x201C, 0x201D, 0x2022, 0x2013, 0x2014,
    0x02DC, 0x2122, 0x0161, 0x203A, 0x0153, 0x003F, 0x017E, 0x0178,
];

#[rustfmt::skip]
const s_HtmlEntities: &[(TUnicodeSymbol, &str)] = &[
    (9, "Tab"), (10, "NewLine"), (33, "excl"), (34, "quot"), (35, "num"), (36, "dollar"), (37, "percnt"), (38, "amp"),
    (39, "apos"), (40, "lpar"), (41, "rpar"), (42, "ast"), (43, "plus"), (44, "comma"), (46, "period"), (47, "sol"),
    (58, "colon"), (59, "semi"), (60, "lt"), (61, "equals"), (62, "gt"), (63, "quest"), (64, "commat"), (91, "lsqb"),
    (92, "bsol"), (93, "rsqb"), (94, "Hat"), (95, "lowbar"), (96, "grave"), (123, "lcub"), (124, "verbar"),
    (125, "rcub"), (160, "nbsp"), (161, "iexcl"), (162, "cent"), (163, "pound"), (164, "curren"), (165, "yen"),
    (166, "brvbar"), (167, "sect"), (168, "uml"), (169, "copy"), (170, "ordf"), (171, "laquo"), (172, "not"),
    (173, "shy"), (174, "reg"), (175, "macr"), (176, "deg"), (177, "plusmn"), (178, "sup2"), (179, "sup3"),
    (180, "acute"), (181, "micro"), (182, "para"), (183, "middot"), (184, "cedil"), (185, "sup1"), (186, "ordm"),
    (187, "raquo"), (188, "frac14"), (189, "frac12"), (190, "frac34"), (191, "iquest"), (192, "Agrave"),
    (193, "Aacute"), (194, "Acirc"), (195, "Atilde"), (196, "Auml"), (197, "Aring"), (198, "AElig"), (199, "Ccedil"),
    (200, "Egrave"), (201, "Eacute"), (202, "Ecirc"), (203, "Euml"), (204, "Igrave"), (205, "Iacute"), (206, "Icirc"),
    (207, "Iuml"), (208, "ETH"), (209, "Ntilde"), (210, "Ograve"), (211, "Oacute"), (212, "Ocirc"), (213, "Otilde"),
    (214, "Ouml"), (215, "times"), (216, "Oslash"), (217, "Ugrave"), (218, "Uacute"), (219, "Ucirc"), (220, "Uuml"),
    (221, "Yacute"), (222, "THORN"), (223, "szlig"), (224, "agrave"), (225, "aacute"), (226, "acirc"),
    (227, "atilde"), (228, "auml"), (229, "aring"), (230, "aelig"), (231, "ccedil"), (232, "egrave"), (233, "eacute"),
    (234, "ecirc"), (235, "euml"), (236, "igrave"), (237, "iacute"), (238, "icirc"), (239, "iuml"), (240, "eth"),
    (241, "ntilde"), (242, "ograve"), (243, "oacute"), (244, "ocirc"), (245, "otilde"), (246, "ouml"),
    (247, "divide"), (248, "oslash"), (249, "ugrave"), (250, "uacute"), (251, "ucirc"), (252, "uuml"),
    (253, "yacute"), (254, "thorn"), (255, "yuml"), (338, "OElig"), (339, "oelig"), (352, "Scaron"), (353, "scaron"),
    (376, "Yuml"), (402, "fnof"), (710, "circ"), (732, "tilde"), (913, "Alpha"), (914, "Beta"), (915, "Gamma"),
    (916, "Delta"), (917, "Epsilon"), (918, "Zeta"), (919, "Eta"), (920, "Theta"), (921, "Iota"), (922, "Kappa"),
    (923, "Lambda"), (924, "Mu"), (925, "Nu"), (926, "Xi"), (927, "Omicron"), (928, "Pi"), (929, "Rho"),
    (931, "Sigma"), (932, "Tau"), (933, "Upsilon"), (934, "Phi"), (935, "Chi"), (936, "Psi"), (937, "Omega"),
    (945, "alpha"), (946, "beta"), (947, "gamma"), (948, "delta"), (949, "epsilon"), (950, "zeta"), (951, "eta"),
    (952, "theta"), (953, "iota"), (954, "kappa"), (955, "lambda"), (956, "mu"), (957, "nu"), (958, "xi"),
    (959, "omicron"), (960, "pi"), (961, "rho"), (962, "sigmaf"), (963, "sigma"), (964, "tau"), (965, "upsilon"),
    (966, "phi"), (967, "chi"), (968, "psi"), (969, "omega"), (977, "thetasym"), (978, "upsih"), (982, "piv"),
    (8194, "ensp"), (8195, "emsp"), (8201, "thinsp"), (8204, "zwnj"), (8205, "zwj"), (8206, "lrm"), (8207, "rlm"),
    (8211, "ndash"), (8212, "mdash"), (8216, "lsquo"), (8217, "rsquo"), (8218, "sbquo"), (8220, "ldquo"),
    (8221, "rdquo"), (8222, "bdquo"), (8224, "dagger"), (8225, "Dagger"), (8226, "bull"), (8230, "hellip"),
    (8240, "permil"), (8242, "prime"), (8243, "Prime"), (8249, "lsaquo"), (8250, "rsaquo"), (8254, "oline"),
    (8260, "frasl"), (8364, "euro"), (8472, "weierp"), (8465, "image"), (8476, "real"), (8482, "trade"),
    (8501, "alefsym"), (8592, "larr"), (8593, "uarr"), (8594, "rarr"), (8595, "darr"), (8596, "harr"),
    (8629, "crarr"), (8656, "lArr"), (8657, "uArr"), (8658, "rArr"), (8659, "dArr"), (8660, "hArr"), (8704, "forall"),
    (8706, "part"), (8707, "exist"), (8709, "empty"), (8711, "nabla"), (8712, "isin"), (8713, "notin"), (8715, "ni"),
    (8719, "prod"), (8721, "sum"), (8722, "minus"), (8727, "lowast"), (8730, "radic"), (8733, "prop"),
    (8734, "infin"), (8736, "ang"), (8743, "and"), (8744, "or"), (8745, "cap"), (8746, "cup"), (8747, "int"),
    (8756, "there4"), (8764, "sim"), (8773, "cong"), (8776, "asymp"), (8800, "ne"), (8801, "equiv"), (8804, "le"),
    (8805, "ge"), (8834, "sub"), (8835, "sup"), (8836, "nsub"), (8838, "sube"), (8839, "supe"), (8853, "oplus"),
    (8855, "otimes"), (8869, "perp"), (8901, "sdot"), (8968, "lceil"), (8969, "rceil"), (8970, "lfloor"),
    (8971, "rfloor"), (9001, "lang"), (9002, "rang"), (9674, "loz"), (9824, "spades"), (9827, "clubs"),
    (9829, "hearts"), (9830, "diams"),
];

pub struct CUtf8;

impl CUtf8 {
    pub fn encoding_to_string(encoding: EEncoding) -> Result<&'static str, CException> {
        Ok(match encoding {
            eEncoding_UTF8 => "UTF-8",
            eEncoding_CESU8 => "CESU-8",
            eEncoding_Ascii => "US-ASCII",
            eEncoding_ISO8859_1 => "ISO-8859-1",
            eEncoding_Windows_1252 => "windows-1252",
            eEncoding_Unknown => NCBI_THROW2!(CStringException, eBadArgs, "Cannot convert encoding to string", 0),
        })
    }

    pub fn string_to_encoding(str: &[u8]) -> EEncoding {
        let is = |names: &[&str]| names.iter().any(|n| str.eq_ignore_ascii_case(n.as_bytes()));
        if is(&["UTF-8"]) {
            return eEncoding_UTF8;
        }
        if is(&["windows-1252"]) {
            return eEncoding_Windows_1252;
        }
        if is(&["ANSI_X3.4-1968", "iso-ir-6", "ANSI_X3.4-1986", "ISO_646.irv:1991", "ASCII", "ISO646-US", "US-ASCII", "us", "IBM367", "cp367", "csASCII"]) {
            return eEncoding_Ascii;
        }
        if is(&["ISO_8859-1:1987", "iso-ir-100", "ISO_8859-1", "ISO-8859-1", "latin1", "l1", "IBM819", "CP819", "csISOLatin1"]) {
            return eEncoding_ISO8859_1;
        }
        // The original means to find CESU-8 as well, but compares with the names of ISO 8859-1 again.
        eEncoding_Unknown
    }

    pub fn char_to_symbol(ch: u8, encoding: EEncoding) -> Result<TUnicodeSymbol, CException> {
        match encoding {
            eEncoding_Unknown | eEncoding_UTF8 | eEncoding_CESU8 => {
                NCBI_THROW2!(CStringException, eBadArgs, "Unacceptable character encoding", 0)
            }
            eEncoding_Windows_1252 if ch > 0x7F && ch < 0xA0 => Ok(s_cp1252_table[ch as usize - 0x80]),
            _ => Ok(ch as TUnicodeSymbol),
        }
    }

    pub fn symbol_to_char(cp: TUnicodeSymbol, encoding: EEncoding) -> Result<u8, CException> {
        if matches!(encoding, eEncoding_UTF8 | eEncoding_CESU8 | eEncoding_Unknown) {
            NCBI_THROW2!(CStringException, eBadArgs, "Unacceptable character encoding", 0);
        }
        if cp <= 0x7F {
            return Ok(cp as u8);
        }
        if encoding == eEncoding_Windows_1252 {
            if let Some(i) = s_cp1252_table.iter().position(|&c| c == cp) {
                return Ok(0x80 + i as u8);
            }
        }
        if cp > 0xFF || encoding == eEncoding_Ascii {
            NCBI_THROW2!(CStringException, eConvert, "Failed to convert symbol to requested encoding", 0);
        }
        Ok(cp as u8)
    }

    /// `Decode(const char*& src)`: `pos` is left at the last byte of the character. A string ends like one with a NUL.
    pub fn decode(src: &[u8], pos: &mut usize) -> Result<TUnicodeSymbol, CException> {
        let mut more = 0;
        let mut ch_res = Self::decode_first(src[*pos], &mut more)?;
        while more > 0 {
            more -= 1;
            *pos += 1;
            ch_res = Self::decode_next(ch_res, src.get(*pos).copied().unwrap_or(0))?;
        }
        Ok(ch_res)
    }

    pub fn decode_first(ch: u8, more: &mut usize) -> Result<TUnicodeSymbol, CException> {
        *more = 0;
        Ok(if ch & 0x80 == 0 {
            ch as TUnicodeSymbol
        } else if ch & 0xE0 == 0xC0 {
            *more = 1;
            (ch & 0x1F) as TUnicodeSymbol
        } else if ch & 0xF0 == 0xE0 {
            *more = 2;
            (ch & 0x0F) as TUnicodeSymbol
        } else if ch & 0xF8 == 0xF0 {
            *more = 3;
            (ch & 0x07) as TUnicodeSymbol
        } else {
            NCBI_THROW2!(CStringException, eBadArgs, "Source string is not in UTF8 format", 0)
        })
    }

    pub fn decode_next(ch_u: TUnicodeSymbol, ch: u8) -> Result<TUnicodeSymbol, CException> {
        if ch & 0xC0 != 0x80 {
            NCBI_THROW2!(CStringException, eBadArgs, "Source string is not in UTF8 format", 0);
        }
        Ok(ch_u << 6 | (ch & 0x3F) as TUnicodeSymbol)
    }

    /// Guess the encoding of the string
    pub fn guess_encoding(src: &[u8]) -> EEncoding {
        let mut more = 0;
        let (mut cp1252, mut iso1, mut ascii, mut utf8, mut cesu8) = (true, true, true, true, false);
        for (i, &ch) in src.iter().enumerate() {
            let mut skip = false;
            if more != 0 {
                if Self::x_eval_next(ch) {
                    more -= 1;
                    if more == 0 {
                        ascii = false;
                    }
                    skip = true;
                } else {
                    more = 0;
                    utf8 = false;
                }
            }
            if ch > 0x7F {
                ascii = false;
                if ch < 0xA0 {
                    iso1 = false;
                    if matches!(ch, 0x81 | 0x8D | 0x8F | 0x90 | 0x9D) {
                        cp1252 = false;
                    }
                }
                if !skip && utf8 {
                    match Self::x_eval_first(ch) {
                        Some(n) => more = n,
                        None => {
                            more = 0;
                            utf8 = false;
                        }
                    }
                }
                if utf8 && !cesu8 && ch == 0xED && src.len() - i > 5 {
                    let (c1, c3, c4) = (src[i + 1], src[i + 3], src[i + 4]);
                    if c1 & 0xA0 == 0xA0 && c3 == 0xED && c4 & 0xB0 == 0xB0 {
                        cesu8 = true;
                    }
                }
            }
        }
        if more != 0 {
            utf8 = false;
        }
        if ascii {
            eEncoding_Ascii
        } else if utf8 {
            if cesu8 { eEncoding_CESU8 } else { eEncoding_UTF8 }
        } else if cp1252 {
            if iso1 { eEncoding_ISO8859_1 } else { eEncoding_Windows_1252 }
        } else {
            eEncoding_Unknown
        }
    }

    /// `AsUTF8()` of a single character
    pub fn char_as_utf8(ch: u8, encoding: EEncoding) -> Result<string, CException> {
        // x_Append() copies these as they are.
        if matches!(encoding, eEncoding_UTF8 | eEncoding_Ascii) {
            return Ok(vec![ch]);
        }
        let mut out = string::new();
        Self::x_append_char(&mut out, Self::char_to_symbol(ch, encoding)?);
        Ok(out)
    }

    pub(crate) fn x_append_char(out: &mut string, ch: TUnicodeSymbol) {
        if ch < 0x80 {
            out.push(ch as u8);
        } else if ch < 0x800 {
            out.extend([(ch >> 6) as u8 | 0xC0, (ch & 0x3F) as u8 | 0x80]);
        } else if ch < 0x10000 {
            out.extend([(ch >> 12) as u8 | 0xE0, ((ch >> 6) & 0x3F) as u8 | 0x80, (ch & 0x3F) as u8 | 0x80]);
        } else {
            out.extend([(ch >> 18) as u8 | 0xF0, ((ch >> 12) & 0x3F) as u8 | 0x80, ((ch >> 6) & 0x3F) as u8 | 0x80, (ch & 0x3F) as u8 | 0x80]);
        }
    }

    /// How many more bytes the character has; none if it cannot be the first byte
    fn x_eval_first(ch: u8) -> Option<usize> {
        match ch {
            0..=0x7F => Some(0),
            0xC2..=0xDF => Some(1),
            0xE0..=0xEF => Some(2),
            0xF0..=0xF4 => Some(3),
            _ => None,
        }
    }

    fn x_eval_next(ch: u8) -> bool {
        ch & 0xC0 == 0x80
    }
}

impl NStr {
    /// Decode HTML entities and character references; the result is in UTF-8.
    pub fn html_decode(str: &[u8]) -> Result<string, CException> {
        let encoding = CUtf8::guess_encoding(str);
        if encoding == eEncoding_Unknown {
            NCBI_THROW2!(CStringException, eBadArgs, "Unable to guess the source string encoding", 0);
        }
        let mut ustr = string::with_capacity(str.len());
        let e = str.len();
        let mut i = 0;
        while i != e {
            let ch = str[i];
            i += 1;
            if i != e && ch == b'&' {
                let mut end_of_entity = i;
                let mut itmp = i;
                let mut ent = str[itmp].is_ascii_alphabetic();
                let mut dec = !ent
                    && str[itmp] == b'#'
                    && {
                        itmp += 1;
                        itmp != e
                    }
                    && str[itmp].is_ascii_digit();
                let mut hex = !dec
                    && itmp != e
                    && matches!(str[itmp], b'x' | b'X')
                    && {
                        itmp += 1;
                        itmp != e
                    }
                    && str[itmp].is_ascii_hexdigit();
                let start_of_entity = itmp;
                if itmp != e && (ent || dec || hex) {
                    for _ in 0..16 {
                        if itmp == e || matches!(str[itmp], b'&' | b'#') {
                            break;
                        }
                        if str[itmp] == b';' {
                            end_of_entity = itmp;
                            break;
                        }
                        ent &= str[itmp].is_ascii_alphanumeric();
                        dec &= str[itmp].is_ascii_digit();
                        hex &= str[itmp].is_ascii_hexdigit();
                        itmp += 1;
                    }
                    if end_of_entity != i && (ent || dec || hex) {
                        let entity = &str[start_of_entity..end_of_entity];
                        let uch = if ent {
                            s_HtmlEntities.iter().find(|(_, s)| s.as_bytes() == entity).map(|(u, _)| *u)
                        } else {
                            Some(entity.iter().fold(0u32, |uch, &c| {
                                if dec { uch.wrapping_mul(10).wrapping_add((c - b'0') as u32) } else { uch.wrapping_mul(16).wrapping_add((c as char).to_digit(16).unwrap_or(0)) }
                            }))
                        };
                        if let Some(uch) = uch {
                            CUtf8::x_append_char(&mut ustr, uch);
                            i = end_of_entity + 1;
                            continue;
                        }
                    }
                }
            }
            if matches!(encoding, eEncoding_UTF8 | eEncoding_Ascii | eEncoding_CESU8) {
                ustr.push(ch);
            } else {
                CUtf8::x_append_char(&mut ustr, CUtf8::char_to_symbol(ch, encoding)?);
            }
        }
        Ok(ustr)
    }
}
