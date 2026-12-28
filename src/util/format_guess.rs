//! util/format_guess: only the guess whether a sequence is nucleotide or protein.

pub struct CFormatGuess;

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
}
