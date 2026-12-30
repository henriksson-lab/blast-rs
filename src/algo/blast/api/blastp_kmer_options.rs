//! algo/blast/api/blastp_kmer_options: options of blastp with a KMER screening stage.
use super::blast_advprot_options::CBlastAdvancedProteinOptionsHandle;
use super::blast_options::EAPILocality;
use crate::OPTIONS_HANDLE;
use ncbi_toolkit::corelib::ncbiexpt::CException;

OPTIONS_HANDLE! {
    /// Handle to the KMER BLASTP options. Its members are in `CBlastOptionsHandle::m_Kmer`.
    CBlastpKmerOptionsHandle: CBlastAdvancedProteinOptionsHandle {
        set_remote_program_and_service_blast3 = set_remote_program_and_service_blast3_impl,
    }
}

impl CBlastpKmerOptionsHandle {
    /// Creates object with default options set. Like the original, it leaves the program at blastp.
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastAdvancedProteinOptionsHandle::new(locality)?);
        retval.set_thresh(0.1);
        retval.set_min_hits(1);
        retval.set_candidate_seqs(1000);
        retval.set_defaults()?;
        Ok(retval)
    }

    /// Returns threshold for Jaccard distance (range: 0-1)
    pub fn get_thresh(&self) -> f64 {
        self.m_Kmer.get().0
    }

    /// Sets Threshold for Jaccard distance
    pub fn set_thresh(&self, thresh: f64) {
        self.m_Kmer.set((thresh, self.m_Kmer.get().1, self.m_Kmer.get().2));
    }

    /// Returns the number of hits to initiate calculation of Jaccard distance
    pub fn get_min_hits(&self) -> i32 {
        self.m_Kmer.get().1
    }

    /// Sets the number of hits ot initiate calculation of Jaccard distance
    pub fn set_min_hits(&self, minhits: i32) {
        self.m_Kmer.set((self.m_Kmer.get().0, minhits, self.m_Kmer.get().2));
    }

    /// Gets the max number of candidate matches to process with BLAST
    pub fn get_candidate_seqs(&self) -> i32 {
        self.m_Kmer.get().2
    }

    /// Sets the max number of candidate matches to process with BLAST
    pub fn set_candidate_seqs(&self, candidates: i32) {
        self.m_Kmer.set((self.m_Kmer.get().0, self.m_Kmer.get().1, candidates));
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("kblastp", "plain");
        Ok(())
    }
}
