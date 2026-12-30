//! algo/blast/api/psiblast_iteration: keeps track of the iterations of a PSI-BLAST search.
use super::blast_exception::CBlastException;
use super::blast_options_handle::CBlastOptionsHandle;
use super::psiblast_aux_priv::CPsiBlastAlignmentProcessor;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::seq::seq_id_handle::CSeq_id_Handle;
use ncbi_toolkit::objects::seqalign::CSeq_align_set;
use std::collections::BTreeSet;

/// List of CSeq_ids which qualified for a given iteration
pub type TSeqIds = BTreeSet<CSeq_id_Handle>;

/// Represents the iteration state in PSI-BLAST
pub struct CPsiBlastIterationState {
    /// Number of iterations to perform, 0 until convergence
    m_TotalNumIterationsToDo: u32,
    /// Number of iterations already done
    m_IterationsDone: u32,
    /// Identifiers for sequences found in the previous iteration
    m_PreviousData: TSeqIds,
    /// Identifiers for sequences found in the current iteration
    m_CurrentData: TSeqIds,
}

impl CPsiBlastIterationState {
    /// The original's default for `num_iterations` is 1; 0 means until convergence.
    pub fn new(num_iterations: u32) -> Self {
        CPsiBlastIterationState { m_TotalNumIterationsToDo: num_iterations, m_IterationsDone: 0, m_PreviousData: TSeqIds::new(), m_CurrentData: TSeqIds::new() }
    }

    /// `operator bool`: Allow implicit conversion to a boolean value, returning true if there are more
    /// iterations to perform or false if iterations are done.
    pub fn is_active(&self) -> bool {
        self.has_more_iterations() && !self.has_converged()
    }

    /// Determines if the PSI-BLAST search has converged (i.e.: no more new sequences have been found
    /// since the last iteration)
    pub fn has_converged(&self) -> bool {
        // For an object that hasn't been 'advanced' or one that has only been through a single iteration,
        // it is impossible to have converged.
        if self.m_IterationsDone <= 1 {
            return false;
        }
        // Obviously the search has converged if on the current iteration nothing was found
        if !self.m_PreviousData.is_empty() && self.m_CurrentData.is_empty() {
            return true;
        }
        self.m_CurrentData.is_subset(&self.m_PreviousData)
    }

    /// Determines if more iterations are still needed
    pub fn has_more_iterations(&self) -> bool {
        self.m_TotalNumIterationsToDo == 0 || self.m_IterationsDone < self.m_TotalNumIterationsToDo
    }

    /// Retrieve the set of Seq-ids found in the previous iteration
    pub fn get_previously_found_seq_ids(&self) -> &TSeqIds {
        &self.m_CurrentData
    }

    /// Advance the iterator by passing it the list of Seq-ids which passed the inclusion criteria for
    /// the current iteration
    pub fn advance(&mut self, list: TSeqIds) -> Result<(), CException> {
        if !self.is_active() {
            NCBI_THROW!(CBlastException, eNotSupported, "Should not modify a PSI-BLAST iteration after it has converged or exhausted its iterations");
        }
        self.m_PreviousData = std::mem::replace(&mut self.m_CurrentData, list);
        self.m_IterationsDone += 1;
        Ok(())
    }

    /// Extract the sequence ids from the sequence alignment which represent those hits which had alignments
    /// with e-values below the inclusion threshold in the options
    pub fn get_seq_ids(seqalign: &CSeq_align_set, opts: &CBlastOptionsHandle) -> Result<TSeqIds, CException> {
        CPsiBlastAlignmentProcessor::run(seqalign, opts.get_options().get_inclusion_threshold())
    }

    /// Return the number of the current iteration
    pub fn get_iteration_number(&self) -> u32 {
        self.m_IterationsDone + 1
    }
}
