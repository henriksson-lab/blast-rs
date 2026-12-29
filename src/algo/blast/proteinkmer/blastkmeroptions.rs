//! algo/blast/proteinkmer/blastkmeroptions: options of a KMER search.

/// Class of options for the KMEr search.
#[derive(Clone)]
pub struct CBlastKmerOptions {
    /// Threshold for Jaccard distance (range: 0-1)
    m_Thresh: f64,
    /// Number of hits to initiate calculation of Jaccard distance
    m_MinHits: i32,
    /// Maximum number of target sequences to return (0 means all).
    m_NumTargetSeqs: i32,
}

impl Default for CBlastKmerOptions {
    fn default() -> Self {
        Self::new()
    }
}

impl CBlastKmerOptions {
    /// Constructor
    pub fn new() -> Self {
        CBlastKmerOptions { m_Thresh: 0.10, m_MinHits: 1, m_NumTargetSeqs: 500 }
    }

    /// Checks that options are valid
    pub fn validate(&self) -> bool {
        if self.m_Thresh <= 0.0 || self.m_Thresh > 1.0 {
            return false;
        }

        if self.m_MinHits < 0 {
            return false;
        }

        if self.m_NumTargetSeqs < 0 {
            return false;
        }

        true
    }

    /// Get the threshold
    pub fn get_thresh(&self) -> f64 {
        self.m_Thresh
    }

    /// Set the threshold
    pub fn set_thresh(&mut self, thresh: f64) {
        self.m_Thresh = thresh;
    }

    /// Get the minimum number of LSH hits
    pub fn get_min_hits(&self) -> i32 {
        self.m_MinHits
    }

    /// Set the minimum number of LSH hits. Zero (0) indicates that the value should be set by the index.
    pub fn set_min_hits(&mut self, minhits: i32) {
        self.m_MinHits = minhits;
    }

    /// Get the number of target sequences.
    pub fn get_num_target_seqs(&self) -> i32 {
        self.m_NumTargetSeqs
    }

    /// Set the number of target sequences.
    pub fn set_num_target_seqs(&mut self, matches: i32) {
        self.m_NumTargetSeqs = matches;
    }
}
