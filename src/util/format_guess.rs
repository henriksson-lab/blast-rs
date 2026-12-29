//! util/format_guess: guesses whether a sequence is nucleotide or protein, and the format of a file by its first
//! 8096 bytes.
//!
//! Only the formats that BLAST programs read: XML, FASTA, text and binary ASN.1, tried in the original's order. The original
//! knows 34 more, some of which `CFormatGuess::format` would try first there; `guess_format` is told which ones to try.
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
    /// FASTA format sequence record, CFastaReader
    eFasta,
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

    pub fn get_format_name(format: EFormat) -> &'static str {
        match format {
            EFormat::eUnknown => "unknown",
            EFormat::eBinaryASN => "binary ASN.1",
            EFormat::eXml => "XML",
            EFormat::eFasta => "FASTA",
            EFormat::eTextASN => "text ASN.1",
        }
    }

    /// `CFormatGuess().Format(input)`. The stream is as before.
    pub fn format(input: &mut CNcbiIstream) -> EFormat {
        Self::guess_format(input, &[EFormat::eXml, EFormat::eTextASN, EFormat::eBinaryASN])
    }

    /// `GuessFormat()` with these formats as preferred ones and all others disabled. The stream is as before.
    pub fn guess_format(input: &mut CNcbiIstream, preferred: &[EFormat]) -> EFormat {
        const sm_CheckOrder: [EFormat; 4] = [EFormat::eXml, EFormat::eFasta, EFormat::eTextASN, EFormat::eBinaryASN];

        // x_TestInput
        if input.fail() {
            return EFormat::eUnknown;
        }
        let Some(buffer) = Self::ensure_test_buffer(input) else {
            // The original looks here whether it is a Newick tree, which would be `eUnknown` for us too.
            for sample_size in [8096, 8191] {
                let mut buffer = vec![0; sample_size];
                let n = input.read(&mut buffer);
                input.clear();
                input.pushback(&buffer[..n]);
            }
            return EFormat::eUnknown;
        };
        for fmt in sm_CheckOrder {
            if preferred.contains(&fmt)
                && match fmt {
                    EFormat::eXml => Self::test_format_xml(&buffer),
                    EFormat::eFasta => Self::test_format_fasta(&buffer),
                    EFormat::eTextASN => Self::test_format_text_asn(&buffer),
                    EFormat::eBinaryASN => Self::test_format_binary_asn(&buffer),
                    EFormat::eUnknown => false,
                }
            {
                return fmt;
            }
        }
        EFormat::eUnknown
    }

    /// The start of the stream: more than 8096 bytes only if those are comments
    fn ensure_test_buffer(input: &mut CNcbiIstream) -> Option<Vec<u8>> {
        if !input.good() {
            return None;
        }
        const k_TestBufferGranularity: usize = 8096;
        let mut Multiplier = 1;
        loop {
            let size = Multiplier * k_TestBufferGranularity;
            let mut buffer = vec![0; size];
            let n = input.read(&mut buffer);
            buffer.truncate(n);
            if n == 0 {
                return None;
            }
            input.clear();
            input.pushback(&buffer);
            if !Self::is_all_comment(&buffer, size) || Multiplier >= 1024 {
                // this is how far we will go and no further. if it's indeed all comments the format-specific tests will sort
                // it out.
                return Some(buffer);
            }
            Multiplier *= 2;
            if n < size {
                return None;
            }
        }
    }

    /// `EnsureSplitLines`, of a buffer with this size
    fn split_lines(data: &[u8], buffer_size: usize) -> Vec<&[u8]> {
        // If the given file has relatively few high-bit characters, it is still text
        const MIN_HIGH_RATIO: usize = 20;
        let high_count = data.iter().filter(|&&c| c & 0x80 != 0).count();
        if 0 < high_count && data.len() / high_count < MIN_HIGH_RATIO {
            return vec![];
        }

        let delim: &[u8] = if data.windows(2).any(|w| w == b"\r\n") {
            b"\r\n"
        } else if data.contains(&b'\n') {
            b"\n"
        } else if data.contains(&b'\r') {
            b"\r"
        } else if data.len() == buffer_size {
            // one truncated line
            return vec![];
        } else {
            // this is the whole file
            return vec![data];
        };
        let mut lines = NStr::split_views(data, delim, NStr::fSplit_Tokenize);
        if data.len() == buffer_size && lines.len() > 1 {
            // throw away the last line, it may be truncated
            lines.pop();
        }
        lines
    }

    fn is_all_comment(data: &[u8], buffer_size: usize) -> bool {
        // IsAsciiText
        const REQUIRED_ASCII_RATIO: f64 = 0.9;
        let count_print = data.iter().filter(|&&c| (b' '..=b'~').contains(&c)).count();
        if (count_print as f64) < data.len() as f64 * REQUIRED_ASCII_RATIO {
            return false;
        }

        // things that are "obvious comments"
        Self::split_lines(data, buffer_size).iter().all(|it| it.is_empty() || it.starts_with(b"#") || it.starts_with(b"--"))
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

    fn test_format_fasta(buffer: &[u8]) -> bool {
        let stats = SStats::new(buffer);

        // reject obvious misfits: skip comments and blanks first
        let mut header = buffer;
        loop {
            header = &header[header.iter().position(|&c| !isspace(c)).unwrap_or(header.len())..];
            if !matches!(header.first(), Some(b';' | b'#' | b'!')) {
                break;
            }
            let pos = header.iter().skip(1).position(|c| matches!(c, b'\r' | b'\n')).map_or(header.len(), |p| p + 1);
            header = &header[pos..];
        }
        if header.first() != Some(&b'>') {
            return false;
        }

        if stats.m_iStatsCountData == 0 {
            if 0.75 > stats.m_iStatsCountAlNumChars as f64 / buffer.len() as f64 {
                return false;
            }
            return buffer.iter().position(|&c| c == b'|').is_some_and(|p| p <= 10);
        }

        let dAlNumFraction = stats.m_iStatsCountAlNumChars as f64 / buffer.len() as f64;
        let dDnaFraction = stats.m_iStatsCountDnaChars as f64 / stats.m_iStatsCountData as f64;
        let dAaFraction = stats.m_iStatsCountAaChars as f64 / stats.m_iStatsCountData as f64;

        // want at least 80% text-ish overall
        if dAlNumFraction < 0.8 {
            return false;
        }

        // and more than 91 percent of either DNA content or AA content in what we think is data
        dDnaFraction > 0.91 || dAaFraction > 0.91
    }

    fn test_format_text_asn(buffer: &[u8]) -> bool {
        // Criterion: Presence of "::=" as the 2nd field of the first line that is neither blank nor all comment
        if buffer[0] == b'>' {
            return false;
        }
        let stats = SStats::new(buffer);
        // reject obvious misfits
        if ((stats.m_iStatsCountAlNumChars + stats.m_iStatsCountBraces) as f64) / (buffer.len() as f64) < 0.80 {
            return false;
        }

        let mut lines = CNcbiIstream::from_string(buffer.to_vec());
        let mut line = string::new();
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

/// `EnsureStats`: numbers of characters of several kinds; the last four are of the lines that don't start with '>', but for
/// the braces
#[derive(Default)]
struct SStats {
    m_iStatsCountAlNumChars: u32,
    m_iStatsCountBraces: u32,
    m_iStatsCountData: u32,
    m_iStatsCountDnaChars: u32,
    m_iStatsCountAaChars: u32,
}

impl SStats {
    fn new(buffer: &[u8]) -> Self {
        let mut r = Self::default();
        // The lines without their ends, and one newline for each that isn't empty
        let mut lines = CNcbiIstream::from_string(buffer.to_vec());
        let mut line = string::new();
        while !lines.fail() {
            ncbi_getline_delims(&mut lines, &mut line, b"\r\n");
            if !line.is_empty() {
                line.push(b'\n');
            }
            let is_header = line.first() == Some(&b'>');
            for &c in &line {
                let type_ = symbol_type_table[c as usize];
                if type_ & (fAlpha | fDigit | fSpace) != 0 {
                    r.m_iStatsCountAlNumChars += 1;
                } else if c == b'{' || c == b'}' {
                    r.m_iStatsCountBraces += 1;
                }
                if !is_header {
                    if type_ & fSpace == 0 {
                        r.m_iStatsCountData += 1;
                    }
                    if type_ & fDNA_Main_Alphabet != 0 {
                        r.m_iStatsCountDnaChars += 1;
                    }
                    if type_ & fProtein_Alphabet != 0 {
                        r.m_iStatsCountAaChars += 1;
                    }
                }
            }
        }
        r
    }
}
