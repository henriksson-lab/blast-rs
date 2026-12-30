//! objmgr/bioseq_handle: a sequence found in a scope.
use super::objmgr_exception::CObjMgrException;
use super::scope::{CBioseq_Info, CScope, CTSE_Info};
use super::seq_map::*;
use super::seq_vector::CSeqVector;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use crate::serial::CUnassignedMember;
use std::borrow::Cow;
use std::sync::Arc;

/// CSeqVector constructor flags
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EVectorCoding {
    /// Use original coding - DANGEROUS!
    eCoding_NotSet,
    /// Set coding to binary coding (Ncbi4na or Ncbistdaa)
    eCoding_Ncbi,
    /// Set coding to printable coding (Iupacna or Iupacaa)
    eCoding_Iupac,
}

#[derive(Clone)]
pub struct CBioseq_Handle {
    /// The id it was found by
    m_Handle_Seq_id: Option<CSeq_id>,
    m_Scope: CScope,
    m_Info: Arc<CBioseq_Info>,
}

impl PartialEq for CBioseq_Handle {
    /// The same sequence, found by any of its ids
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.m_Info, &other.m_Info)
    }
}

impl Eq for CBioseq_Handle {}

impl std::hash::Hash for CBioseq_Handle {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        Arc::as_ptr(&self.m_Info).hash(state);
    }
}

impl CBioseq_Handle {
    pub(super) fn new(id: Option<CSeq_id>, scope: CScope, info: Arc<CBioseq_Info>) -> Self {
        CBioseq_Handle { m_Handle_Seq_id: id, m_Scope: scope, m_Info: info }
    }

    pub(super) fn x_get_info(&self) -> &CBioseq_Info {
        &self.m_Info
    }

    pub(super) fn x_get_info_arc(&self) -> &Arc<CBioseq_Info> {
        &self.m_Info
    }

    /// `GetTSE_Handle`
    pub fn get_tse_info(&self) -> &Arc<CTSE_Info> {
        self.m_Info.get_tse_info()
    }

    pub fn get_scope(&self) -> &CScope {
        &self.m_Scope
    }

    /// `GetCompleteBioseq`: loads all parts of the sequence, except for that of BLAST databases, which may lack the
    /// sequence data
    pub fn get_complete_bioseq(&self) -> Result<&CBioseq, CException> {
        self.m_Info.get_complete_bioseq()
    }

    /// `GetBioseqCore`: what is not loaded may be missing
    pub fn get_bioseq_core(&self) -> Cow<'_, CBioseq> {
        self.m_Info.get_bioseq_core()
    }

    /// `GetId`
    pub fn get_ids(&self) -> &[CSeq_id] {
        &self.m_Info.bioseq().id
    }

    /// Get id which can be used to access this bioseq handle. `GetSeqId()` of the original returns this too.
    pub fn get_access_seq_id_handle(&self) -> Result<CSeq_id, CException> {
        // First try original id
        if let Some(id) = &self.m_Handle_Seq_id {
            return Ok(id.clone());
        }
        // Then try to find gi, accession, any other id
        let ids = self.get_ids();
        let kinds: [fn(&CSeq_id) -> bool; 3] =
            [|id| id.is_gi(), |id| !id.is_gi() && id.get_textseq_id().is_some(), |id| !id.is_gi() && id.get_textseq_id().is_none()];
        for kind in kinds {
            for it in ids.iter().filter(|id| kind(id)) {
                if self.m_Scope.get_bioseq_handle_from_tse(it, self.get_tse_info())?.is_some_and(|bh| bh == *self) {
                    return Ok(it.clone());
                }
            }
        }
        NCBI_THROW!(CObjMgrException, eOtherError, "CBioseq_Handle::GetAccessSeq_id_Handle can not find seq-id to access this bioseq")
    }

    /// `GetInitialSeqIdOrNull()`: get id which was used to obtain this bioseq handle
    pub fn get_seq_id(&self) -> Option<&CSeq_id> {
        self.m_Handle_Seq_id.as_ref()
    }

    /// `GetExactComplexityLevel`: the set of this class around the sequence
    pub fn get_exact_complexity_level(&self, cls: CBioseq_set_EClass) -> Option<&CBioseq_set> {
        // CBioseq_set_Handle::sx_GetComplexityTable()
        let ctab = |cls: CBioseq_set_EClass| match cls {
            CBioseq_set::eClass_nuc_prot | CBioseq_set::eClass_pir | CBioseq_set::eClass_swissprot | CBioseq_set::eClass_pdb_entry => 3,
            CBioseq_set::eClass_segset | CBioseq_set::eClass_conset => 2,
            CBioseq_set::eClass_parts | CBioseq_set::eClass_gibb | CBioseq_set::eClass_gi => 1,
            CBioseq_set::eClass_genbank => 5,
            CBioseq_set::eClass_not_set | CBioseq_set::eClass_other => 0,
            _ => 4,
        };
        let get_class = |set: &CBioseq_set| set.class.unwrap_or(CBioseq_set::eClass_not_set);
        let mut last: Option<&CBioseq_set> = None;
        for e in self.m_Info.parents() {
            // Found good level
            if last.is_some_and(|last| ctab(get_class(last)) == ctab(cls)) {
                break;
            }
            // Gone too high
            if ctab(get_class(e)) > ctab(cls) {
                break;
            }
            // Go up one level
            last = Some(e);
        }
        last.filter(|last| last.class == Some(cls))
    }

    pub fn can_get_descr(&self) -> bool {
        self.m_Info.x_get_base_info().is_set_descr()
    }

    pub fn is_set_descr(&self) -> bool {
        self.can_get_descr()
    }

    pub fn get_descr(&self) -> Result<Cow<'_, CSeq_descr>, CException> {
        let info = self.m_Info.x_get_base_info();
        if info.x_get_base().is_some() && info.is_set_descr() {
            return Ok(Cow::Owned(CSeq_descr(info.get_descr()?.into_iter().cloned().collect())));
        }
        CUnassignedMember::get(&self.m_Info.bioseq().descr, "CBioseq::GetDescr()", "NCBI-Sequence::Bioseq.descr").map(Cow::Borrowed)
    }

    pub fn get_inst(&self) -> &CSeq_inst {
        &self.m_Info.bioseq().inst
    }

    /// Get sequence's molecule type; also `GetBioseqMolType`
    pub fn get_sequence_type(&self) -> CSeq_inst_EMol {
        self.get_inst().mol
    }

    pub fn is_protein(&self) -> bool {
        self.get_inst().is_aa()
    }

    pub fn is_aa(&self) -> bool {
        self.get_inst().is_aa()
    }

    pub fn is_na(&self) -> bool {
        self.get_inst().is_na()
    }

    pub fn is_nucleotide(&self) -> bool {
        self.get_inst().is_na()
    }

    pub fn get_bioseq_length(&self) -> Result<TSeqPos, CException> {
        match self.get_inst().length {
            Some(length) => Ok(length),
            None => self.get_seq_map()?.get_length(Some(&self.m_Scope)),
        }
    }

    /// `IsSetInst_Topology() && GetInst_Topology() == eTopology_circular`
    pub fn is_circular(&self) -> bool {
        self.get_inst().topology == Some(CSeq_inst::eTopology_circular)
    }

    pub fn get_seq_map(&self) -> Result<Arc<CSeqMap>, CException> {
        self.m_Info.get_seq_map()
    }

    /// Get sequence: Iupacna or Iupacaa if use_iupac_coding is true
    pub fn get_seq_vector(&self, coding: EVectorCoding, strand: ENa_strand) -> Result<CSeqVector, CException> {
        CSeqVector::from_handle(self, coding, strand)
    }
}
