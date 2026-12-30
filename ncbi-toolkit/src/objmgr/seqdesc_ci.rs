//! objmgr/seqdesc_ci, seq_descr_ci: descriptions of a sequence and of the sets it is in.
use super::bioseq_base_info::{TDescTypeMask, s_desc_mask};
use super::scope::CBioseq_Handle;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;

/// All descriptions of a kind (`e_not_set` for any), first those of the sequence, then those of the sets around it. Parts of
/// the entry are loaded when the next one is asked for.
pub struct CSeqdesc_CI {
    m_Choice: TDescTypeMask,
    m_Handle: CBioseq_Handle,
    /// 0 for the sequence
    m_Entry: usize,
    m_Desc_CI: Option<usize>,
    m_Started: bool,
    m_Ref: Option<CBioseq_Handle>,
    m_HaveTitle: bool,
    m_Depth: usize,
}

impl CSeqdesc_CI {
    /// `CSeqdesc_CI(handle, choice, search_depth)`. `search_depth` 0 is for all levels.
    pub fn new(handle: &CBioseq_Handle, choice: CSeqdesc_E_Choice, search_depth: usize) -> Result<Self, CException> {
        let m_Choice = if choice == CSeqdesc_E_Choice::e_not_set { !0 } else { s_desc_mask(choice) };
        let m_Ref = x_check_ref(handle)?;
        Ok(CSeqdesc_CI { m_Choice, m_Handle: handle.clone(), m_Entry: 0, m_Desc_CI: None, m_Started: false, m_Ref, m_HaveTitle: false, m_Depth: search_depth })
    }

    /// Of several kinds, on all levels
    pub fn with_choices(handle: &CBioseq_Handle, choices: &[CSeqdesc_E_Choice]) -> Result<Self, CException> {
        let m_Choice = choices.iter().fold(0, |mask, x| mask | s_desc_mask(*x));
        Ok(CSeqdesc_CI { m_Choice, ..Self::new(handle, CSeqdesc_E_Choice::e_not_set, 0)? })
    }

    /// `GetSeq_entry_Handle().IsSeq()` for the last one
    pub fn is_seq(&self) -> bool {
        self.m_Entry == 0
    }

    pub fn next(&mut self) -> Result<Option<CSeqdesc>, CException> {
        loop {
            let level = if self.m_Depth == 0 || self.m_Entry < self.m_Depth { self.m_Handle.x_get_info().get_base_info(self.m_Entry) } else { None };
            if let Some(level) = level {
                self.m_Desc_CI = match self.m_Desc_CI {
                    Some(iter) => level.x_get_next_desc(iter, self.m_Choice)?,
                    None if !self.m_Started && level.is_set_descr() => level.x_get_first_desc(self.m_Choice)?,
                    None => None,
                };
                self.m_Started = true;
                if let Some(desc) = self.m_Desc_CI.and_then(|iter| level.x_get_desc(iter)) {
                    self.m_HaveTitle |= matches!(desc, CSeqdesc::e_Title(_));
                    return Ok(Some(desc.clone()));
                }
                self.m_Entry += 1;
                self.m_Started = false;
                continue;
            }
            // Switch to the next referenced sequence
            let Some(next) = self.m_Ref.take() else { return Ok(None) };
            if self.m_HaveTitle {
                self.m_Choice &= !s_desc_mask(CSeqdesc_E_Choice::e_Title);
            }
            self.m_HaveTitle = false;
            self.m_Choice &= !s_desc_mask(CSeqdesc_E_Choice::e_Source);
            self.m_Ref = x_check_ref(&next)?;
            self.m_Handle = next;
            self.m_Entry = 0;
            self.m_Started = false;
        }
    }
}

/// The first one, if there is one
pub fn seqdesc_ci_first(handle: &CBioseq_Handle, choice: CSeqdesc_E_Choice, search_depth: usize) -> Result<Option<CSeqdesc>, CException> {
    CSeqdesc_CI::new(handle, choice, search_depth)?.next()
}

/// All of them
pub fn seqdesc_ci(handle: &CBioseq_Handle, choice: CSeqdesc_E_Choice, search_depth: usize) -> Result<Vec<CSeqdesc>, CException> {
    let mut it = CSeqdesc_CI::new(handle, choice, search_depth)?;
    let mut ret = vec![];
    while let Some(desc) = it.next()? {
        ret.push(desc);
    }
    Ok(ret)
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
