//! algo/blast/dbindex/sequence_istream_fasta: sequences of an index from a FASTA file.
use super::sequence_istream::*;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::CSeq_entry;
use ncbi_toolkit::objtools::readers::fasta::{CFastaReader, IFastaReader, TFlags};
use ncbi_toolkit::util::line_reader::{CStreamLineReader, EEOLStyle};
use std::os::unix::ffi::OsStrExt;
use std::sync::Arc;

/// The original has the flag fAllSeqIds too, which its reader no longer uses.
const CFASTAREADER_FLAGS: TFlags = CFastaReader::fForceType | CFastaReader::fAssumeNuc | CFastaReader::fNoParseID;

/// `CFastaReader` itself
struct CReader(CFastaReader);

impl IFastaReader for CReader {
    fn fasta(&mut self) -> &mut CFastaReader {
        &mut self.0
    }
}

/// Class to read nucleotide sequences from a FASTA formatted file.
pub struct CSequenceIStreamFasta {
    /// fasta reader object
    fasta_reader_: CReader,
    /// last read sequence data (for putback)
    cache_: TSeqData,
    /// when reading the next sequence, use the cached version
    use_cache_: bool,
}

impl CSequenceIStreamFasta {
    /// Object constructor: reads the file `name`. (The original doesn't use its argument `pos`.)
    pub fn from_file(name: &string) -> Result<Self, CException> {
        match std::fs::File::open(std::ffi::OsStr::from_bytes(name)) {
            Ok(f) => Self::from_stream(CNcbiIstream::from_file(f)),
            Err(_) => NCBI_THROW!(CSequenceIStream_Exception, eIO = "I/O error", "failed to open input stream"),
        }
    }

    pub fn from_stream(input_stream: CNcbiIstream) -> Result<Self, CException> {
        if input_stream.fail() {
            NCBI_THROW!(CSequenceIStream_Exception, eIO = "I/O error", "failed to open input stream");
        }
        let line_reader = CStreamLineReader::new(input_stream, EEOLStyle::eEOL_unknown);
        let fasta_reader = CFastaReader::new(Box::new(line_reader), CFASTAREADER_FLAGS);
        Ok(CSequenceIStreamFasta { fasta_reader_: CReader(fasta_reader), cache_: TSeqData::default(), use_cache_: false })
    }
}

impl CSequenceIStream for CSequenceIStreamFasta {
    fn next(&mut self) -> Result<TSeqData, CException> {
        if self.use_cache_ {
            self.use_cache_ = false;
            return Ok(self.cache_.clone());
        }

        let mut result = TSeqData::default();
        // an exception ends the input, as in the original
        while !self.fasta_reader_.0.at_eof() {
            self.fasta_reader_.0.save_mask();
            let Ok(entry) = self.fasta_reader_.read_one_seq() else { break };
            result.mask_locs_.extend(self.fasta_reader_.0.take_mask().map(Arc::new));
            let is_seq = matches!(entry, CSeq_entry::e_Seq(_));
            result.seq_entry_ = Some(Arc::new(entry));
            if is_seq {
                break;
            }
        }
        self.cache_ = result.clone();
        Ok(result)
    }

    fn putback(&mut self) {
        self.use_cache_ = true;
    }
}
