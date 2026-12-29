//! util/format_guess: guesses whether a sequence is nucleotide or protein, and the format of a file by its first
//! 8096 bytes.
//!
//! Only the formats a PSSM can have: XML, text and binary ASN.1, tried in the original's order. The original knows 35
//! more, some of which it tries first. Also left out: reading on when all of the 8096 bytes are comments.
use crate::corelib::ncbistr::{NStr, isspace};
use crate::corelib::ncbistre::{CNcbiIstream, ncbi_getline_delims};
use crate::corelib::string;

pub struct CFormatGuess;

/// `CFormatGuess::EFormat`
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EFormat {
    /// unknown format
    eUnknown,
    /// Text ASN.1
    eTextASN,
    /// Binary ASN.1
    eBinaryASN,
    /// XML
    eXml,
}

/// `CFormatGuess::ESequenceType`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ESequenceType {
    eUndefined,
    eNucleotide,
    eProtein,
}

/// `CFormatGuess::ESTStrictness`: the type is guessed ...
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ESTStrictness {
    /// Implement historic behavior, risking false positives.
    eST_Lax,
    /// Be relatively strict, but still allow for typos.
    eST_Default,
    /// Insist that input validate fully.
    eST_Strict,
}

const fDNA_Main_Alphabet: u8 = 1 << 0; // Just ACGTUN-.
const fDNA_Ambig_Alphabet: u8 = 1 << 1; // Anything else representable in ncbi4na.
const fProtein_Alphabet: u8 = 1 << 2; // Allows BZX*-, but not JOU.
const fLineEnd: u8 = 1 << 3;
const fAlpha: u8 = 1 << 4;
const fDigit: u8 = 1 << 5;
const fSpace: u8 = 1 << 6;
const fInvalid: u8 = 1 << 7;

const fn init_symbol_type_table() -> [u8; 256] {
    const fn add(table: &mut [u8; 256], symbols: &[u8], flag: u8) {
        let mut i = 0;
        while i < symbols.len() {
            table[symbols[i] as usize] |= flag;
            if symbols[i].is_ascii_uppercase() {
                table[symbols[i].to_ascii_lowercase() as usize] |= flag;
            }
            i += 1;
        }
    }
    let mut table = [0; 256];
    add(&mut table, b"ACGNTU", fDNA_Main_Alphabet);
    add(&mut table, b"BDHKMRSVWY", fDNA_Ambig_Alphabet);
    add(&mut table, b"ACDEFGHIKLMNPQRSTVWYBZX", fProtein_Alphabet);
    add(&mut table, b"-", fDNA_Main_Alphabet | fProtein_Alphabet);
    add(&mut table, b"*", fProtein_Alphabet);
    add(&mut table, b"\r\n", fLineEnd);
    add(&mut table, b" \t\n\x0b\x0c\r", fSpace);
    let mut c = 1;
    while c < 256 {
        if (c as u8).is_ascii_alphabetic() {
            table[c] |= fAlpha;
        }
        if (c as u8).is_ascii_digit() {
            table[c] |= fDigit;
        }
        c += 1;
    }
    table[0] |= fInvalid;
    table
}

static symbol_type_table: [u8; 256] = init_symbol_type_table();

impl CFormatGuess {
    /// Guess sequence type. The original's default for `strictness` is eST_Default.
    pub fn sequence_type(str: &[u8], strictness: ESTStrictness) -> ESequenceType {
        use ESTStrictness::*;
        use ESequenceType::*;
        let length = str.len() as u32;
        let (mut main_nuc_content, mut ambig_content, mut bad_nuc_content) = (0u32, 0u32, 0u32);
        let (mut amino_acid_content, mut exotic_aa_content, mut bad_aa_content) = (0u32, 0u32, 0u32);

        for c in str {
            let type_ = symbol_type_table[*c as usize];
            if type_ & fDNA_Main_Alphabet != 0 {
                main_nuc_content += 1;
            } else if type_ & fDNA_Ambig_Alphabet != 0 {
                ambig_content += 1;
            } else if type_ & (fSpace | fDigit) == 0 {
                bad_nuc_content += 1;
            }

            if type_ & fProtein_Alphabet != 0 {
                amino_acid_content += 1;
            } else if type_ & fAlpha != 0 {
                exotic_aa_content += 1;
            } else if type_ & (fSpace | fDigit) == 0 {
                bad_aa_content += 1;
            }
        }

        if strictness == eST_Lax {
            let dna_content = main_nuc_content as f64 / length as f64;
            let prot_content = amino_acid_content as f64 / length as f64;
            if dna_content > 0.7 {
                return eNucleotide;
            }
            if prot_content > 0.7 {
                return eProtein;
            }
        }

        if strictness != eST_Strict {
            if bad_nuc_content + ambig_content <= main_nuc_content / 9 || (bad_nuc_content + ambig_content <= main_nuc_content / 3 && bad_nuc_content <= (main_nuc_content + ambig_content) / 19) {
                // >=90% main alph. (ACGTUN-) or >=75% main and >=95% 4na-encodable
                return eNucleotide;
            } else if bad_aa_content + exotic_aa_content <= amino_acid_content / 9 {
                // >=90% relatively standard protein residues.  (JOU don't count.)
                return eProtein;
            }
        }

        // Must be 100% encodable
        if bad_nuc_content == 0 && ambig_content <= main_nuc_content / 3 {
            return eNucleotide;
        } else if bad_aa_content == 0 && exotic_aa_content <= amino_acid_content / 9 {
            return eProtein;
        }
        eUndefined
    }

    /// `CFormatGuess().Format(input)`. The stream is as before.
    pub fn format(input: &mut CNcbiIstream) -> EFormat {
        const k_TestBufferGranularity: usize = 8096;
        let mut buffer = Vec::new();
        while buffer.len() < k_TestBufferGranularity
            && let Some(c) = input.get()
        {
            buffer.push(c);
        }
        input.clear();
        input.pushback(&buffer);
        if buffer.is_empty() {
            EFormat::eUnknown
        } else if Self::test_format_xml(&buffer) {
            EFormat::eXml
        } else if Self::test_format_text_asn(&buffer) {
            EFormat::eTextASN
        } else if Self::test_format_binary_asn(&buffer) {
            EFormat::eBinaryASN
        } else {
            EFormat::eUnknown
        }
    }

    fn test_format_binary_asn(buffer: &[u8]) -> bool {
        // Criterion: Presence of any non-printing characters. Value 1 has to appear with others.
        buffer.iter().any(|&c| !c.is_ascii_graphic() && !isspace(c) && c != 1)
    }

    fn test_format_xml(buffer: &[u8]) -> bool {
        let start = buffer.iter().position(|&c| !isspace(c)).unwrap_or(buffer.len());
        let input = &buffer[start..];
        let starts_with_nocase = |s: &[u8]| input.len() >= s.len() && input[..s.len()].eq_ignore_ascii_case(s);
        // Test 1: If it starts with typical XML decorations such as "<?xml..." then respect that
        // Test 2: In the absence of decoration, take a stab at the leading tag
        starts_with_nocase(b"<?XML") || starts_with_nocase(b"<!DOCTYPE") || input.starts_with(b"<Blast4-request>")
    }

    fn test_format_text_asn(buffer: &[u8]) -> bool {
        // Criterion: Presence of "::=" as the 2nd field of the first line that is neither blank nor all comment
        if buffer[0] == b'>' {
            return false;
        }
        // The lines without their ends, and one newline for each that isn't empty
        let (mut al_num_chars, mut braces) = (0, 0);
        let mut lines = CNcbiIstream::from_string(buffer.to_vec());
        let mut line = string::new();
        while !lines.fail() {
            ncbi_getline_delims(&mut lines, &mut line, b"\r\n");
            if !line.is_empty() {
                line.push(b'\n');
            }
            for &c in &line {
                if symbol_type_table[c as usize] & (fAlpha | fDigit | fSpace) != 0 {
                    al_num_chars += 1;
                } else if c == b'{' || c == b'}' {
                    braces += 1;
                }
            }
        }
        // reject obvious misfits
        if ((al_num_chars + braces) as f64) / (buffer.len() as f64) < 0.80 {
            return false;
        }

        let mut lines = CNcbiIstream::from_string(buffer.to_vec());
        while !lines.fail() {
            ncbi_getline_delims(&mut lines, &mut line, b"\r\n");
            let fields = NStr::split_views(&line, b" \t", NStr::fSplit_Tokenize);
            if fields.is_empty() || fields[0].starts_with(b"--") {
                continue;
            }
            return fields.len() >= 2 && fields[1] == b"::=" && fields[0].first().is_some_and(|c| c.is_ascii_alphabetic());
        }
        false
    }
}
