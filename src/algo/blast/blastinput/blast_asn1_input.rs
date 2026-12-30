//! algo/blast/blastinput/blast_asn1_input: reads for Magic-BLAST as `Seq-entry` in ASN.1, one after the other.
//!
//! The readers of ASN.1 take data in memory. So a part of the file is there, and if an entry isn't complete in it then the
//! part is made larger. An error in an entry makes the original lose what it had read of it: the next one starts there.
use super::blast_input::{CBlastInputSourceOMF, CInputException};
use crate::algo::blast::core::blast_query_info::{eFirstSegment, eLastSegment};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstreamRef;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objects::general::{CObject_id, CUser_object};
use ncbi_toolkit::objects::seq::CSeqdesc;
use ncbi_toolkit::objects::seqset::{CBioseq_set, CSeq_entry};
use ncbi_toolkit::serial::CInvalidChoiceSelection;
use ncbi_toolkit::serial::objistrasn::CObjectIStreamAsn;
use ncbi_toolkit::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use ncbi_toolkit::{NCBI_THROW, STR};

const kPartSize: usize = 1 << 20;

/// A stream, and the part of it that is in memory
struct SAsnStream {
    m_Stream: CNcbiIstreamRef,
    m_Buf: Vec<u8>,
    m_Pos: usize,
    /// All of the stream was read
    m_AtEnd: bool,
    /// `eof()`
    m_Eof: bool,
}

impl SAsnStream {
    fn new(stream: CNcbiIstreamRef) -> Self {
        SAsnStream { m_Stream: stream, m_Buf: vec![], m_Pos: 0, m_AtEnd: false, m_Eof: false }
    }

    /// Adds as much as there is already of the data that was not used, at least `kPartSize`.
    fn x_read_more(&mut self) {
        self.m_Buf.drain(..self.m_Pos);
        self.m_Pos = 0;
        let old = self.m_Buf.len();
        let size = old.max(kPartSize);
        self.m_Buf.resize(old + size, 0);
        let n = self.m_Stream.read(&mut self.m_Buf[old..]);
        self.m_Buf.truncate(old + n);
        self.m_AtEnd = n < size;
    }

    /// `stream >> MSerial_... >> seq_entry`; None if this is the end of the file
    fn read(&mut self, is_binary: bool) -> Option<Result<CSeq_entry, CException>> {
        loop {
            if self.m_Pos == self.m_Buf.len() && !self.m_AtEnd {
                self.x_read_more();
            }
            let data = &self.m_Buf[self.m_Pos..];
            let (entry, pos) = if is_binary {
                let mut is = CObjectIStreamAsnBinary::new(data, eFNP_Default);
                (is.read::<CSeq_entry>(), is.get_stream_pos())
            } else {
                let mut is = CObjectIStreamAsn::new(data, eFNP_Default);
                (is.read::<CSeq_entry>(), is.get_stream_pos())
            };
            if entry.is_err() && !self.m_AtEnd {
                self.x_read_more();
                continue;
            }
            self.m_Pos += pos;
            // characters that are left are put back, which makes the stream good again
            self.m_Eof = entry.is_err() && self.m_Pos >= self.m_Buf.len();
            return if self.m_Eof { None } else { Some(entry) };
        }
    }
}

/// Class for reading ASN.1 formatted sequences
pub struct CASN1InputSourceOMF {
    /// Number of bases added so far
    m_BasesAdded: TSeqPos,
    m_InputStream: SAsnStream,
    /// for reading paired reads from two FASTA files
    m_SecondInputStream: Option<SAsnStream>,
    /// Are queries paired
    m_IsPaired: bool,
    /// Is input binary ASN1
    m_IsBinary: bool,
}

/// Tag to indicate paired sequences
fn s_push_seqdesc(entry: &mut CSeq_entry, segment: i32) {
    let mut user = CUser_object { type_: CObject_id::e_Str(b"Mapping".to_vec()), ..Default::default() };
    user.add_field_int(b"has_pair", segment);
    let CSeq_entry::e_Seq(bioseq) = entry else { unreachable!("x_read_one_seq gives only those") };
    let descr = &mut bioseq.descr.get_or_insert_default().0;
    descr.reserve_exact(1);
    descr.push(CSeqdesc::e_User(user));
}

impl CASN1InputSourceOMF {
    pub fn new(infile: CNcbiIstreamRef, is_bin: bool, is_paired: bool) -> Self {
        CASN1InputSourceOMF { m_BasesAdded: 0, m_InputStream: SAsnStream::new(infile), m_SecondInputStream: None, m_IsPaired: is_paired, m_IsBinary: is_bin }
    }

    /// Constructor for reading sequences from two files for paired short reads
    pub fn from_two_files(infile1: CNcbiIstreamRef, infile2: CNcbiIstreamRef, is_bin: bool) -> Self {
        CASN1InputSourceOMF { m_SecondInputStream: Some(SAsnStream::new(infile2)), ..Self::new(infile1, is_bin, true) }
    }

    /// Read one sequence from
    fn x_read_one_seq(instream: &mut SAsnStream, is_binary: bool, bases_added: &mut TSeqPos) -> Result<Option<CSeq_entry>, CException> {
        let seq_entry = match instream.read(is_binary) {
            None => return Ok(None),
            Some(Err(_)) => NCBI_THROW!(CInputException, eInvalidInput, "Problem reading ASN1 entry"),
            Some(Ok(entry)) => entry,
        };
        let CSeq_entry::e_Seq(bioseq) = &seq_entry else {
            NCBI_THROW!(CInvalidChoiceSelection, eFail, "CSeq_entry::GetSeq(): Invalid choice selection: NCBI-Seqset::Seq-entry.set");
        };
        let Some(length) = bioseq.inst.length else {
            let mut message = b"Sequence length not set".to_vec();
            if let Some(id) = bioseq.get_first_id() {
                message = STR!(message, " in the instance of ", id.get_seq_id_string(false));
            }
            NCBI_THROW!(CInputException, eInvalidInput, message);
        };
        *bases_added = bases_added.wrapping_add(length);
        Ok(Some(seq_entry))
    }

    /// Read sequences from one stream
    fn x_read_from_single_file(&mut self, bioseq_set: &mut CBioseq_set) -> Result<bool, CException> {
        let mut first = Self::x_read_one_seq(&mut self.m_InputStream, self.m_IsBinary, &mut self.m_BasesAdded)?;

        // if paired rest the next sequence and mark a pair
        if self.m_IsPaired {
            let mut second = Self::x_read_one_seq(&mut self.m_InputStream, self.m_IsBinary, &mut self.m_BasesAdded)?;
            if let (Some(first), Some(second)) = (&mut first, &mut second) {
                s_push_seqdesc(first, eFirstSegment as i32);
                s_push_seqdesc(second, eLastSegment as i32);
            }
            bioseq_set.seq_set.extend(first);
            bioseq_set.seq_set.extend(second);
        } else {
            // otherwise just add the read sequence
            bioseq_set.seq_set.extend(first);
        }
        Ok(true)
    }

    /// Read sequences from two streams
    fn x_read_from_two_files(&mut self, bioseq_set: &mut CBioseq_set) -> Result<bool, CException> {
        let mut first = Self::x_read_one_seq(&mut self.m_InputStream, self.m_IsBinary, &mut self.m_BasesAdded)?;
        let second_stream = self.m_SecondInputStream.as_mut().expect("there are two files");
        let mut second = Self::x_read_one_seq(second_stream, self.m_IsBinary, &mut self.m_BasesAdded)?;

        // if both sequences were read, the pair in the first one
        if let (Some(first), Some(second)) = (&mut first, &mut second) {
            s_push_seqdesc(first, eFirstSegment as i32);
            s_push_seqdesc(second, eLastSegment as i32);
        }
        // otherwise mark incomplete pair for the sequence that was read
        bioseq_set.seq_set.extend(first);
        bioseq_set.seq_set.extend(second);
        Ok(true)
    }
}

impl CBlastInputSourceOMF for CASN1InputSourceOMF {
    fn get_next_sequence(&mut self, bioseq_set: &mut CBioseq_set) -> Result<i32, CException> {
        self.m_BasesAdded = 0;
        if self.m_SecondInputStream.is_some() {
            self.x_read_from_two_files(bioseq_set)?;
        } else {
            self.x_read_from_single_file(bioseq_set)?;
        }
        Ok(self.m_BasesAdded as i32)
    }

    fn end(&mut self) -> bool {
        self.m_InputStream.m_Eof
    }
}
