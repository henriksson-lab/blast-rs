//! objmgr/seqdesc_ci, seq_descr_ci: descriptions of a sequence and of the sets it is in.
use super::scope::CBioseq_Handle;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;

/// `CSeqdesc_CI(handle, choice, search_depth)`: all descriptions of a kind (`e_not_set` for any), first
/// those of the sequence, then those of the sets around it. `search_depth` 0 is for all levels.
///
/// The original looks them up one by one; here they are found at once.
pub fn seqdesc_ci(handle: &CBioseq_Handle, choice: CSeqdesc_E_Choice, search_depth: usize) -> Result<Vec<CSeqdesc>, CException> {
    let mut choices = CChoice { any: choice == CSeqdesc_E_Choice::e_not_set, only: choice, no_title: false, no_source: false };
    let mut ret = vec![];
    let mut handle = handle.clone();
    loop {
        let reference = x_check_ref(&handle)?;
        let info = handle.x_get_info();
        let mut have_title = false;
        let levels = std::iter::once(info.bioseq().descr.as_ref()).chain(info.parents().map(|set| set.descr.as_ref()));
        let depth = if search_depth == 0 { usize::MAX } else { search_depth };
        for desc in levels.take(depth).flatten().flat_map(|descr| &descr.0) {
            if choices.requested(desc.which()) {
                have_title |= matches!(desc, CSeqdesc::e_Title(_));
                ret.push(desc.clone());
            }
        }
        // Switch to the next referenced sequence
        let Some(next) = reference else { return Ok(ret) };
        choices.no_title |= have_title;
        choices.no_source = true;
        handle = next;
    }
}

struct CChoice {
    any: bool,
    only: CSeqdesc_E_Choice,
    no_title: bool,
    no_source: bool,
}

impl CChoice {
    fn requested(&self, which: CSeqdesc_E_Choice) -> bool {
        (self.any || self.only == which)
            && !(self.no_title && which == CSeqdesc_E_Choice::e_Title)
            && !(self.no_source && which == CSeqdesc_E_Choice::e_Source)
    }
}

/// Handle reference sequences
fn x_check_ref(handle: &CBioseq_Handle) -> Result<Option<CBioseq_Handle>, CException> {
    let inst = handle.get_inst();
    if inst.repr != CSeq_inst::eRepr_ref {
        return Ok(None);
    }
    let Some(CSeq_ext::e_Ref(r)) = &inst.ext else { return Ok(None) };
    // Bad reference location or multiple ids.
    let Some(ref_id) = r.0.get_id() else { return Ok(None) };
    handle.get_scope().get_bioseq_handle(ref_id)
}
