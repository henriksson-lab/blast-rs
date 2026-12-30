//! objtools/seqmasks_io/mask_writer: the base of the writers of masks.
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::{CSeq_id, TSeqPos};
use crate::objects::seqloc::seq_id::eFormat_FastA;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::util::create_defline::generate_defline;

/// Represents a masked interval: start and stop
pub type TMaskedInterval = (TSeqPos, TSeqPos);
/// Type of the list of masked intervals
pub type TMaskList = Vec<TMaskedInterval>;

/// The streams of the writers (`os` in the original) are their own.
pub trait CMaskWriter {
    /// Output masked sequence data. `parsed_id` is true if the ids of the sequence are parsed (false by default in the
    /// original).
    fn print(&mut self, bsh: &CBioseq_Handle, mask: &TMaskList, parsed_id: bool) -> Result<(), CException>;
}

/// Convert sequence id to a string, with `>` at the start.
pub fn id_to_string(bsh: &CBioseq_Handle, parsed_id: bool) -> Result<string, CException> {
    let mut oss = STR!(">");

    if parsed_id {
        oss.extend(CSeq_id::get_string_descr(bsh.get_complete_bioseq()?, eFormat_FastA));
        oss.push(b' ');
    }

    oss.extend(generate_defline(bsh, 0)?);
    Ok(oss)
}
