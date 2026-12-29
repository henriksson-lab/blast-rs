//! objmgr/util/sequence: `GetTaxId`, and `GetId` for the types of ids that BLAST asks for.
use crate::STR;
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiutil::find_best_choice;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::scope::CScope;
use crate::objmgr::seqdesc_ci::seqdesc_ci;

/// return the tax-id associated with a given sequence: of the first source or organism; 0 if there is none
pub fn get_tax_id(handle: &CBioseq_Handle) -> Result<TTaxId, CException> {
    let descriptions = seqdesc_ci(handle, CSeqdesc_E_Choice::e_not_set, 0)?;
    Ok(descriptions
        .iter()
        .find_map(|desc| match desc {
            CSeqdesc::e_Source(src) => Some(src.org.get_tax_id()),
            CSeqdesc::e_Org(org) => Some(org.get_tax_id()),
            _ => None,
        })
        .unwrap_or(0))
}

/// `GetId(handle, eGetId_Best)`: return the "best" id of a sequence, by `CSeq_id::Score`
pub fn get_id_best(handle: &CBioseq_Handle) -> Option<&CSeq_id> {
    find_best_choice(handle.get_ids(), CSeq_id::text_score)
}

/// `GetId(id, scope, eGetId_ForceAcc)`: return only an accession based seq-id
pub fn get_id_force_acc(id: &CSeq_id, scope: &CScope) -> Option<CSeq_id> {
    scope.get_acc_ver(id).unwrap_or_else(|e| {
        err_post(eDiag_Error, &STR!("sequence::GetId(): exception: ", e.what()));
        None
    })
}
