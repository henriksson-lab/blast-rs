//! objtools/seqmasks_io/mask_writer_fasta: writes sequences as FASTA with masks in lower case, or as N.
use super::mask_writer::{CMaskWriter, TMaskList, id_to_string};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::string;
use crate::objects::eNa_strand_unknown;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::bioseq_handle::EVectorCoding::eCoding_Iupac;

pub struct CMaskWriterFasta {
    os: CNcbiOstream,
    m_HardMasking: bool,
}

impl CMaskWriterFasta {
    /// `hard_masking` is false by default in the original
    pub fn new(arg_os: CNcbiOstream, hard_masking: bool) -> Self {
        CMaskWriterFasta { os: arg_os, m_HardMasking: hard_masking }
    }
}

impl CMaskWriter for CMaskWriterFasta {
    fn print(&mut self, bsh: &CBioseq_Handle, mask: &TMaskList, parsed_id: bool) -> Result<(), CException> {
        self.os.write(id_to_string(bsh, parsed_id)?);
        self.os.write("\n");
        self.os.flush();
        let data = bsh.get_seq_vector(eCoding_Iupac, eNa_strand_unknown)?;

        let mut accumulator = string::new();
        let mut imask = 0;

        for i in 0..data.size() {
            let mut letter = data.at(i)?;

            if imask < mask.len() && i >= mask[imask].0 {
                if i <= mask[imask].1 {
                    letter = if self.m_HardMasking { b'N' } else { letter.to_ascii_lowercase() };
                } else {
                    imask += 1;

                    if imask < mask.len() && i >= mask[imask].0 && i <= mask[imask].1 {
                        letter = if self.m_HardMasking { b'N' } else { letter.to_ascii_lowercase() };
                    }
                }
            }

            accumulator.push(letter);

            if (i + 1) % 60 == 0 {
                accumulator.push(b'\n');
                self.os.write(&accumulator);
                accumulator.clear();
            }
        }

        if !accumulator.is_empty() {
            accumulator.push(b'\n');
            self.os.write(&accumulator);
        }
        Ok(())
    }
}
