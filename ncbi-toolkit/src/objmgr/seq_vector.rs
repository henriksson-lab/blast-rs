//! objmgr/seq_vector: random access to the residues of a sequence or location.
//!
//! Left out, as BLAST never calls them: packed output (`GetPackedSeqData`) and random bases for
//! ambiguities. The iterator behind `operator[]` is in a `RefCell`, so a vector is for one thread.
use super::shared_part::CPart;
use super::bioseq_handle::EVectorCoding::{self, *};
use super::scope::{CBioseq_Handle, CScope};
use super::seq_map::CSeqMap;
use super::seq_vector_ci::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::CSeq_data_E_Choice as E;
use crate::objects::*;
use std::cell::RefCell;
use std::sync::Arc;

pub struct CSeqVector {
    pub(super) m_Scope: Option<CScope>,
    pub(super) m_SeqMap: Arc<CSeqMap>,
    pub(super) m_HasTSE: bool,
    m_Size: TSeqPos,
    m_Mol: CSeq_inst_EMol,
    pub(super) m_Strand: ENa_strand,
    pub(super) m_Coding: TCoding,
    m_Iterator: RefCell<Option<CSeqVector_CI>>,
}

impl Clone for CSeqVector {
    fn clone(&self) -> Self {
        CSeqVector { m_Scope: self.m_Scope.clone(), m_SeqMap: self.m_SeqMap.clone(), m_Iterator: RefCell::new(None), ..*self }
    }
}

impl CSeqVector {
    fn x_new(scope: Option<CScope>, seq_map: Arc<CSeqMap>, has_tse: bool, size: TSeqPos, mol: CSeq_inst_EMol, coding: EVectorCoding, strand: ENa_strand) -> Self {
        let mut ret = CSeqVector {
            m_Scope: scope,
            m_SeqMap: seq_map,
            m_HasTSE: has_tse,
            m_Size: size,
            m_Mol: mol,
            m_Strand: strand,
            m_Coding: E::e_not_set,
            m_Iterator: RefCell::new(None),
        };
        ret.set_vector_coding(coding);
        ret
    }

    /// `CSeqVector(const CBioseq_Handle&, coding, strand)`
    pub fn from_handle(bioseq: &CBioseq_Handle, coding: EVectorCoding, strand: ENa_strand) -> Result<Self, CException> {
        Ok(Self::x_new(Some(bioseq.get_scope().clone()), bioseq.get_seq_map()?, true, bioseq.get_bioseq_length()?, bioseq.get_sequence_type(), coding, strand))
    }

    /// `CSeqVector(const CBioseq&, CScope*, coding, strand)`
    pub fn from_bioseq(bioseq: &Arc<CBioseq>, scope: Option<&CScope>, coding: EVectorCoding, strand: ENa_strand) -> Result<Self, CException> {
        let seq_map = Arc::new(CSeqMap::create_seq_map_for_bioseq(&CPart::new(bioseq.clone()), Vec::new())?);
        let size = seq_map.get_length(scope)?;
        Ok(Self::x_new(scope.cloned(), seq_map, false, size, bioseq.inst.mol, coding, strand))
    }

    /// `CSeqVector(const CSeq_loc&, CScope&, coding, strand)`
    pub fn from_loc(loc: &CSeq_loc, scope: &CScope, coding: EVectorCoding, strand: ENa_strand) -> Result<Self, CException> {
        let seq_map = CSeqMap::get_seq_map_for_seq_loc(loc, Some(scope))?;
        let has_tse = match loc.get_id() {
            Some(id) => scope.get_bioseq_handle(id)?.is_some(),
            None => false,
        };
        let size = seq_map.get_length(Some(scope))?;
        let mol = seq_map.get_mol();
        Ok(Self::x_new(Some(scope.clone()), seq_map, has_tse, size, mol, coding, strand))
    }

    fn x_reset_iterator(&mut self) {
        *self.m_Iterator.get_mut() = None;
    }

    fn x_with_iterator<T>(&self, pos: TSeqPos, f: impl FnOnce(&mut CSeqVector_CI) -> Result<T, CException>) -> Result<T, CException> {
        let mut iter = self.m_Iterator.borrow_mut();
        match &mut *iter {
            Some(iter) => {
                iter.set_pos(pos)?;
                f(iter)
            }
            None => f(iter.insert(CSeqVector_CI::new(self, pos)?)),
        }
    }

    /// `operator[]`
    #[inline]
    pub fn at(&self, pos: TSeqPos) -> Result<u8, CException> {
        self.x_with_iterator(pos, |iter| iter.get())
    }

    /// true if sequence at 0-based position 'pos' has gap
    pub fn is_in_gap(&self, pos: TSeqPos) -> Result<bool, CException> {
        self.x_with_iterator(pos, |iter| Ok(iter.is_in_gap()))
    }

    pub fn get_gap_size_forward(&self, pos: TSeqPos) -> Result<TSeqPos, CException> {
        self.x_with_iterator(pos, |iter| Ok(iter.get_gap_size_forward()))
    }

    /// Check if the sequence data is available for the interval [start, stop).
    pub fn can_get_range(&self, start: TSeqPos, stop: TSeqPos) -> bool {
        self.x_with_iterator(start, |iter| Ok(iter.can_get_range(start, stop))).unwrap_or(false)
    }

    /// Fill the buffer string with the sequence data for the interval [start, stop).
    pub fn get_seq_data(&self, start: TSeqPos, stop: TSeqPos, buffer: &mut string) -> Result<(), CException> {
        self.x_with_iterator(start, |iter| iter.get_seq_data_range(start, stop, buffer))
    }

    pub fn size(&self) -> TSeqPos {
        self.m_Size
    }

    pub fn empty(&self) -> bool {
        self.m_Size == 0
    }

    pub fn get_sequence_type(&self) -> CSeq_inst_EMol {
        self.m_Mol
    }

    pub fn is_protein(&self) -> bool {
        CSeq_inst::mol_is_aa(self.m_Mol)
    }

    pub fn is_nucleotide(&self) -> bool {
        CSeq_inst::mol_is_na(self.m_Mol)
    }

    pub fn get_scope(&self) -> Option<&CScope> {
        self.m_Scope.as_ref()
    }

    pub fn get_seq_map(&self) -> &Arc<CSeqMap> {
        &self.m_SeqMap
    }

    pub fn get_strand(&self) -> ENa_strand {
        self.m_Strand
    }

    pub fn get_coding(&self) -> TCoding {
        self.m_Coding
    }

    pub fn get_gap_char(&self, case_cvt: ECaseConversion) -> Result<u8, CException> {
        CSeqVectorTypes::sx_get_gap_char(self.m_Coding, case_cvt)
    }

    pub fn begin(&self) -> Result<CSeqVector_CI, CException> {
        CSeqVector_CI::new(self, 0)
    }

    pub fn end(&self) -> Result<CSeqVector_CI, CException> {
        CSeqVector_CI::new(self, self.size())
    }

    pub fn set_strand(&mut self, strand: ENa_strand) {
        if strand != self.m_Strand {
            self.m_Strand = strand;
            self.x_reset_iterator();
        }
    }

    pub fn set_coding(&mut self, coding: TCoding) {
        if self.m_Coding != coding {
            self.m_Coding = coding;
            self.x_reset_iterator();
        }
    }

    pub fn set_iupac_coding(&mut self) {
        self.set_coding(if self.is_protein() { E::e_Iupacaa } else { E::e_Iupacna });
    }

    pub fn set_ncbi_coding(&mut self) {
        self.set_coding(if self.is_protein() { E::e_Ncbistdaa } else { E::e_Ncbi4na });
    }

    /// `SetCoding(EVectorCoding)`
    pub fn set_vector_coding(&mut self, coding: EVectorCoding) {
        match coding {
            eCoding_Iupac => self.set_iupac_coding(),
            eCoding_Ncbi => self.set_ncbi_coding(),
            eCoding_NotSet => self.set_coding(E::e_not_set),
        }
    }
}
