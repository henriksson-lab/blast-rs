use super::{Error, ErrorKind, Result, text};
use std::io::BufRead;

/// The two kinds of sequences
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Molecule {
    Nucleotide,
    Protein,
}

/// A sequence with its name
#[derive(Clone, PartialEq, Eq, Hash, Debug, Default)]
pub struct Sequence {
    /// The first word of a FASTA header. Any text without white space; it doesn't have to be unique, except in a database with
    /// [`index_ids`](super::DatabaseBuilder::index_ids).
    pub id: String,
    /// The rest of the FASTA header, may be empty
    pub description: String,
    /// The letters, in upper or lower case: IUPAC codes. A protein may also have `*`.
    pub residues: Vec<u8>,
}

impl Sequence {
    pub fn new(id: impl Into<String>, residues: impl Into<Vec<u8>>) -> Self {
        Sequence { id: id.into(), description: String::new(), residues: residues.into() }
    }

    pub fn with_description(mut self, description: impl Into<String>) -> Self {
        self.description = description.into();
        self
    }

    pub fn len(&self) -> usize {
        self.residues.len()
    }

    pub fn is_empty(&self) -> bool {
        self.residues.is_empty()
    }

    fn check(&self, molecule: Molecule) -> Result<()> {
        let error = |what: String| Err(Error::new(ErrorKind::InvalidSequence, format!("sequence \"{}\": {what}", self.id)));
        if self.residues.is_empty() {
            return error("it has no residues".into());
        }
        let valid = |c: u8| match molecule {
            Molecule::Nucleotide => b"ACGTUNRYSWKMBDHV".contains(&c.to_ascii_uppercase()),
            Molecule::Protein => c.is_ascii_alphabetic() || c == b'*',
        };
        if let Some(i) = self.residues.iter().position(|&c| !valid(c)) {
            let kind = if molecule == Molecule::Protein { "protein" } else { "nucleotide" };
            return error(format!("'{}' at position {} is not a {kind} code", self.residues[i].escape_ascii(), i + 1));
        }
        Ok(())
    }
}

/// FASTA text with numbers for names, so that no name can be mistaken for something else. In the results they are replaced by the real ones.
pub(super) fn numbered_fasta(sequences: &[Sequence], molecule: Molecule) -> Result<Vec<u8>> {
    let mut fasta = Vec::with_capacity(sequences.iter().map(|s| s.len() + 12).sum());
    for (i, s) in sequences.iter().enumerate() {
        s.check(molecule)?;
        fasta.extend_from_slice(format!(">{}\n", i + 1).as_bytes());
        fasta.extend_from_slice(&s.residues);
        fasta.push(b'\n');
    }
    Ok(fasta)
}

/// FASTA text with the names
pub(super) fn named_fasta(s: &Sequence, molecule: Molecule) -> Result<Vec<u8>> {
    s.check(molecule)?;
    let error = |what: &str| Err(Error::new(ErrorKind::InvalidSequence, format!("sequence {:?}: {what}", s.id)));
    if s.id.is_empty() || s.id.contains(|c: char| c.is_whitespace() || c.is_control()) {
        return error("an id needs at least one character, and no white space");
    }
    if s.description.contains(|c: char| c.is_control() && c != '\t') {
        return error("a description must be a single line without control characters");
    }
    let mut fasta = format!(">{} {}", s.id, s.description).trim_end().as_bytes().to_vec();
    fasta.push(b'\n');
    fasta.extend_from_slice(&s.residues);
    fasta.push(b'\n');
    Ok(fasta)
}

/// Reads all sequences of a FASTA file, or of anything else that can be read. White space between the letters and lines that start with
/// `;` are skipped. The letters are checked when the sequences are used.
///
/// ```
/// let sequences = blast_rs::read_fasta(&b">a first one\nMKV\nLAA\n>b\nMST\n"[..])?;
/// assert_eq!((&sequences[0].id[..], &sequences[0].description[..], &sequences[0].residues[..]), ("a", "first one", &b"MKVLAA"[..]));
/// # Ok::<(), blast_rs::Error>(())
/// ```
pub fn read_fasta(mut source: impl BufRead) -> Result<Vec<Sequence>> {
    let mut sequences: Vec<Sequence> = Vec::new();
    let mut line = Vec::new();
    while source.read_until(b'\n', &mut line)? != 0 {
        if let Some(header) = line.strip_prefix(b">") {
            let header = text(header);
            let (id, description) = header.trim().split_once(char::is_whitespace).unwrap_or((header.trim(), ""));
            sequences.push(Sequence::new(id, "").with_description(description.trim_start()));
        } else if !line.starts_with(b";") {
            let mut residues = line.iter().copied().filter(|c| !c.is_ascii_whitespace()).peekable();
            match sequences.last_mut() {
                Some(s) => s.residues.extend(residues),
                None if residues.peek().is_none() => {}
                None => return Err(Error::new(ErrorKind::InvalidSequence, "FASTA text has to start with a line that begins with '>'")),
            }
        }
        line.clear();
    }
    Ok(sequences)
}
