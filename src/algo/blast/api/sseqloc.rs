//! algo/blast/api/sseqloc.hpp: sequences given by a Seq-loc and a scope.
//!
//! The original changes the masks and genetic codes of its caller's objects while it only reads the
//! rest; here these two have cells of their own, so the vectors can be shared.
use super::blast_aux_priv::masked_query_regions_to_packed_seq_loc;
use super::blast_exception::CBlastException;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_options::BLAST_GENETIC_CODE;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::seq_loc_util as sequence;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};
use std::sync::{Arc, RwLock};

/// Structure to represent a single sequence to be fed to BLAST
pub struct SSeqLoc {
    /// Seq-loc describing the sequence to use as query/subject to BLAST.
    /// The types of Seq-loc currently supported are: whole and seq-interval
    pub seqloc: Arc<CSeq_loc>,
    /// Scope where the sequence referenced can be found by the toolkit's object manager
    pub scope: CScope,
    /// Seq-loc describing regions to mask in the seqloc field.
    /// Acceptable types of Seq-loc are Seq-interval and Packed-int
    m_Mask: RwLock<Option<Arc<CSeq_loc>>>,
    /// This member dictates how the strand in the mask member is interpreted. If true, it means that
    /// the Seq-loc in mask is assumed to be on the plus strand of the query AND that the complement
    /// of this should also be applied (i.e.: the strand specification of the mask member will be ignored).
    /// If it's false, then the strand specification of the mask member will be obeyed and only those
    /// regions on specific strands will be masked.
    pub ignore_strand_in_mask: bool,
    /// Genetic code id if this sequence should be translated. The sentinel value BLAST_GENETIC_CODE
    /// (use default) means that translation is either not applicable or not known
    m_GeneticCodeId: AtomicU32,
}

impl SSeqLoc {
    pub fn new(sl: Arc<CSeq_loc>, s: CScope) -> Self {
        Self::with_mask(sl, s, None, true)
    }

    pub fn with_mask(sl: Arc<CSeq_loc>, s: CScope, mut m: Option<Arc<CSeq_loc>>, ignore_mask_strand: bool) -> Self {
        if let (Some(mask), true) = (&mut m, ignore_mask_strand) {
            Arc::make_mut(mask).reset_strand();
        }
        SSeqLoc { seqloc: sl, scope: s, m_Mask: RwLock::new(m), ignore_strand_in_mask: ignore_mask_strand, m_GeneticCodeId: AtomicU32::new(BLAST_GENETIC_CODE as u32) }
    }

    pub fn mask(&self) -> Option<Arc<CSeq_loc>> {
        self.m_Mask.read().unwrap_or_else(|e| e.into_inner()).clone()
    }

    pub fn set_mask(&self, mask: Option<Arc<CSeq_loc>>) {
        *self.m_Mask.write().unwrap_or_else(|e| e.into_inner()) = mask;
    }

    pub fn genetic_code_id(&self) -> u32 {
        self.m_GeneticCodeId.load(Relaxed)
    }

    pub fn set_genetic_code_id(&self, id: u32) {
        self.m_GeneticCodeId.store(id, Relaxed);
    }
}

impl Clone for SSeqLoc {
    fn clone(&self) -> Self {
        SSeqLoc {
            seqloc: self.seqloc.clone(),
            scope: self.scope.clone(),
            m_Mask: RwLock::new(self.mask()),
            ignore_strand_in_mask: self.ignore_strand_in_mask,
            m_GeneticCodeId: AtomicU32::new(self.genetic_code_id()),
        }
    }
}

/// Vector of sequence locations
pub type TSeqLocVector = Vec<SSeqLoc>;

/// Search Query: a class for a query sequence, its masks and its genetic code
pub struct CBlastSearchQuery {
    /// The Seq-loc representing the query.
    seqloc: Arc<CSeq_loc>,
    /// This scope contains the query.
    scope: CScope,
    /// These regions of the query are masked.
    mask: RwLock<TMaskedQueryRegions>,
    /// Genetic code id if this sequence should be translated.
    genetic_code_id: AtomicU32,
}

impl CBlastSearchQuery {
    /// Create a CBlastSearchQuery without masks
    pub fn new(sl: Arc<CSeq_loc>, sc: CScope) -> Result<Self, CException> {
        Self::with_mask(sl, sc, TMaskedQueryRegions::default())
    }

    pub fn with_mask(sl: Arc<CSeq_loc>, sc: CScope, m: TMaskedQueryRegions) -> Result<Self, CException> {
        let r = CBlastSearchQuery { seqloc: sl, scope: sc, mask: RwLock::new(m), genetic_code_id: AtomicU32::new(BLAST_GENETIC_CODE as u32) };
        r.x_validate()?;
        Ok(r)
    }

    /// Get the query Seq-loc.
    pub fn get_query_seq_loc(&self) -> &Arc<CSeq_loc> {
        &self.seqloc
    }

    /// Get the query CSeq_id.
    pub fn get_query_id(&self) -> Option<&CSeq_id> {
        self.seqloc.get_id()
    }

    /// Get the query CScope.
    pub fn get_scope(&self) -> &CScope {
        &self.scope
    }

    /// Set the genetic code id
    pub fn set_genetic_code_id(&self, gc_id: u32) {
        self.genetic_code_id.store(gc_id, Relaxed);
    }

    /// Get the genetic code id
    pub fn get_genetic_code_id(&self) -> u32 {
        self.genetic_code_id.load(Relaxed)
    }

    /// Get the masked query regions.
    pub fn get_masked_regions(&self) -> TMaskedQueryRegions {
        self.mask.read().unwrap_or_else(|e| e.into_inner()).clone()
    }

    /// Set the masked query regions.
    pub fn set_masked_regions(&self, mqr: TMaskedQueryRegions) {
        *self.mask.write().unwrap_or_else(|e| e.into_inner()) = mqr;
    }

    /// Masked region is added to the query.
    pub fn add_mask(&self, sli: CSeqLocInfo) {
        self.mask.write().unwrap_or_else(|e| e.into_inner()).push(sli);
    }

    pub fn get_length(&self) -> Result<TSeqPos, CException> {
        sequence::get_length(&self.seqloc, Some(&self.scope))
    }

    /// currently we only support whole or int. Throw exception otherwise
    fn x_validate(&self) -> Result<(), CException> {
        if matches!(*self.seqloc, CSeq_loc::e_Whole(_) | CSeq_loc::e_Int(_)) {
            return Ok(());
        }
        NCBI_THROW!(CBlastException, eInvalidArgument, "Only whole or int typed seq_loc is supported for CBlastQueryVector")
    }
}

/// Query Vector: the queries of a search
#[derive(Clone, Default)]
pub struct CBlastQueryVector {
    /// The set of queries used for a search.
    m_Queries: Vec<Arc<CBlastSearchQuery>>,
}

impl CBlastQueryVector {
    pub fn new() -> Self {
        Self::default()
    }

    /// Add a query to the set.
    pub fn add_query(&mut self, q: Arc<CBlastSearchQuery>) {
        self.m_Queries.push(q);
    }

    /// Returns true if this query vector is empty.
    pub fn empty(&self) -> bool {
        self.m_Queries.is_empty()
    }

    /// Returns the number of queries found in this query vector.
    pub fn size(&self) -> usize {
        self.m_Queries.len()
    }

    /// Get the query Seq-loc for a query by index.
    pub fn get_query_seq_loc(&self, i: usize) -> &Arc<CSeq_loc> {
        self.m_Queries[i].get_query_seq_loc()
    }

    /// Get the scope containing a query by index.
    pub fn get_scope(&self, i: usize) -> &CScope {
        self.m_Queries[i].get_scope()
    }

    /// Get the masked regions for a query by number.
    pub fn get_masked_regions(&self, i: usize) -> TMaskedQueryRegions {
        self.m_Queries[i].get_masked_regions()
    }

    /// Convenience method to get a CSeq_loc representing the masking locations
    pub fn get_masks(&self, i: usize) -> Option<CSeq_loc> {
        masked_query_regions_to_packed_seq_loc(&self.get_masked_regions(i))
    }

    /// Assign a list of masked regions to one query.
    pub fn set_masked_regions(&self, i: usize, mqr: TMaskedQueryRegions) {
        self.m_Queries[i].set_masked_regions(mqr);
    }

    /// Add a masked region to the set for a query.
    pub fn add_mask(&self, i: usize, sli: CSeqLocInfo) {
        self.m_Queries[i].add_mask(sli);
    }

    /// Get the CBlastSearchQuery object at index i
    pub fn get_blast_search_query(&self, i: usize) -> &Arc<CBlastSearchQuery> {
        &self.m_Queries[i]
    }

    pub fn iter(&self) -> std::slice::Iter<'_, Arc<CBlastSearchQuery>> {
        self.m_Queries.iter()
    }

    /// Clears the data from this object
    pub fn clear(&mut self) {
        self.m_Queries.clear();
    }
}
