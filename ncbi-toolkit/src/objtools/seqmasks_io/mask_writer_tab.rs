//! objtools/seqmasks_io/mask_writer_tab: writes masks as lines with id, start and stop.
use super::mask_writer::{CMaskWriter, TMaskList, id_to_string};
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::objmgr::bioseq_handle::CBioseq_Handle;

pub struct CMaskWriterTabular {
    os: CNcbiOstream,
}

impl CMaskWriterTabular {
    pub fn new(arg_os: CNcbiOstream) -> Self {
        CMaskWriterTabular { os: arg_os }
    }
}

impl CMaskWriter for CMaskWriterTabular {
    fn print(&mut self, bsh: &CBioseq_Handle, mask: &TMaskList, parsed_id: bool) -> Result<(), CException> {
        let id = id_to_string(bsh, parsed_id)?;
        for (from, to) in mask {
            self.os.write(STR!(id, "\t", from.to_string(), "\t", to.to_string(), "\n"));
        }
        Ok(())
    }
}
