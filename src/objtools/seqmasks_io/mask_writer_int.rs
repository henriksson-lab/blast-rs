//! objtools/seqmasks_io/mask_writer_int: writes masks as a list of intervals.
use super::mask_writer::{CMaskWriter, TMaskList, id_to_string};
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::objmgr::bioseq_handle::CBioseq_Handle;

pub struct CMaskWriterInt {
    os: CNcbiOstream,
}

impl CMaskWriterInt {
    pub fn new(arg_os: CNcbiOstream) -> Self {
        CMaskWriterInt { os: arg_os }
    }

    /// Print the masks in interval format
    pub fn print_masks(os: &CNcbiOstream, mask: &TMaskList) {
        for (from, to) in mask {
            os.write(STR!(from.to_string(), " - ", to.to_string(), "\n"));
        }
    }
}

impl CMaskWriter for CMaskWriterInt {
    fn print(&mut self, bsh: &CBioseq_Handle, mask: &TMaskList, parsed_id: bool) -> Result<(), CException> {
        self.os.write(id_to_string(bsh, parsed_id)?);
        self.os.write("\n");
        self.os.flush();
        Self::print_masks(&self.os, mask);
        Ok(())
    }
}
