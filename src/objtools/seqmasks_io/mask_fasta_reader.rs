//! objtools/seqmasks_io/mask_fasta_reader: sequences to mask from a FASTA file.
use super::mask_reader::{CMaskReader, Exception};
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistre::CNcbiIstreamRef;
use crate::objects::CSeq_entry;
use crate::objtools::readers::fasta::{CFastaReader, IFastaReader, TFlags};
use crate::util::line_reader::CBufferedLineReader;

const CONST_FLAGS: TFlags = CFastaReader::fForceType | CFastaReader::fOneSeq | CFastaReader::fParseRawID;

/// `CFastaReader` itself
struct CReader(CFastaReader);

impl IFastaReader for CReader {
    fn fasta(&mut self) -> &mut CFastaReader {
        &mut self.0
    }
}

pub struct CMaskFastaReader {
    input_stream: CNcbiIstreamRef,
    /// are we reading nucleotides?
    is_nucleotide_: bool,
    fasta_reader_: CReader,
}

impl CMaskFastaReader {
    /// By default `is_nucl` is true and `parse_seqids` false in the original.
    pub fn new(new_input_stream: CNcbiIstreamRef, is_nucl: bool, parse_seqids: bool) -> Result<Self, CException> {
        let flags = CONST_FLAGS | if is_nucl { CFastaReader::fAssumeNuc } else { CFastaReader::fAssumeProt } | if parse_seqids { 0 } else { CFastaReader::fNoParseID };
        let r = CMaskFastaReader {
            is_nucleotide_: is_nucl,
            fasta_reader_: CReader(CFastaReader::new(Box::new(CBufferedLineReader::new(new_input_stream.clone())?), flags)),
            input_stream: new_input_stream,
        };
        if r.input_stream.fail() && !r.input_stream.eof() {
            NCBI_THROW!(Exception, eBadStream = "input stream failure", "bad stream state at fasta mask reader initialization");
        }
        Ok(r)
    }
}

impl CMaskReader for CMaskFastaReader {
    fn get_next_sequence(&mut self) -> Result<Option<CSeq_entry>, CException> {
        // a loop in the original, which ends in the first round
        if !self.fasta_reader_.fasta().at_eof() {
            let a_seq_entry = self.fasta_reader_.read_set(1)?;

            if self.input_stream.fail() && !self.input_stream.eof() {
                NCBI_THROW!(Exception, eBadStream = "input stream failure", "error reading input stream");
            }

            if let CSeq_entry::e_Seq(seq) = &a_seq_entry
                && seq.is_na() == self.is_nucleotide_
            {
                return Ok(Some(a_seq_entry));
            }
        }
        Ok(None)
    }
}
