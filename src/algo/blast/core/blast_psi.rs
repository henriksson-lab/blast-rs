//! Port of `include/algo/blast/core/blast_psi.h` and `src/algo/blast/core/blast_psi.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/blast_psi.h =====

/// Structure to describe the characteristics of a position in the multiple
/// sequence alignment data structure
#[repr(C)]
#[derive(Clone, Copy)]
pub struct PSIMsaCell {
    /// Preferred letter at this position, in
    /// ncbistdaa encoding
    pub letter: u8,
    /// Is this letter part of the alignment?
    pub is_aligned: Boolean,
}

/// Structure representing the dimensions of the multiple sequence alignment
/// data structure
#[repr(C)]
#[derive(Clone, Copy)]
pub struct PSIMsaDimensions {
    /// Length of the query
    pub query_length: u32,
    /// Number of distinct sequences aligned with the
    /// query (does not include the query)
    pub num_seqs: u32,
}

/// Multiple sequence alignment (msa) data structure containing the raw data
/// needed by the PSSM engine to create a PSSM. By convention, the first row of
/// the data field contains the query sequence
#[repr(C)]
#[derive(Clone, Copy)]
pub struct PSIMsa {
    /// dimensions of the msa
    pub dimensions: *mut PSIMsaDimensions,
    /// actual data, dimensions are
    /// (dimensions->num_seqs+1) by
    /// (dimensions->query_length)
    pub data: *mut *mut PSIMsaCell,
}

/// Data needed for PSSM computation stored in MSA cell for single column in
///  CD aligned to a position in the query
#[repr(C)]
#[derive(Clone, Copy)]
pub struct PSICdMsaCellData {
    /// Frequencies for each residue in
    /// CD column
    pub wfreqs: *mut f64,
    /// Effective number of independent
    /// observations in a CD column
    pub iobsr: f64,
}

/// Alignment cell that represents one column of CD aligned to a position
///  in the query
#[repr(C)]
#[derive(Clone, Copy)]
pub struct PSICdMsaCell {
    /// Does this cell represent column aligned
    /// to a CD
    pub is_aligned: u8,
    /// Data needed for PSSM computation
    pub data: *mut PSICdMsaCellData,
}

/// Data structure representing multiple alignemnt of CDs and query sequence
/// along with data needed for PSSM computation
#[repr(C)]
#[derive(Clone, Copy)]
pub struct PSICdMsa {
    /// Query sequence as Ncbistdaa
    pub query: *mut u8,
    /// Query length and number of aligned cds
    pub dimensions: *mut PSIMsaDimensions,
    /// Multiple alignment of CDs
    pub msa: *mut *mut PSICdMsaCell,
}

/// This is the main return value from the PSSM engine
#[repr(C)]
#[derive(Clone, Copy)]
pub struct PSIMatrix {
    /// Number of columns in PSSM (query_length)
    pub ncols: u32,
    /// Number of rows in PSSM (alphabet_size)
    pub nrows: u32,
    /// Position-specific score matrix
    pub pssm: *mut *mut i32,
    /// Lambda Karlin-Altschul parameter
    pub lambda: f64,
    /// Kappa Karlin-Altschul parameter
    pub kappa: f64,
    /// H Karlin-Altschul parameter
    pub h: f64,
    /// Ungapped Lambda Karlin-Altschul parameter
    pub ung_lambda: f64,
    /// Ungapped Kappa Karlin-Altschul parameter
    pub ung_kappa: f64,
    /// Ungapped H Karlin-Altschul parameter
    pub ung_h: f64,
}

/// Structure to allow requesting various diagnostics data to be collected by
/// PSSM engine
#[repr(C)]
#[derive(Clone, Copy)]
pub struct PSIDiagnosticsRequest {
    /// request information content
    pub information_content: Boolean,
    /// request observed residue
    /// frequencies
    pub residue_frequencies: Boolean,
    /// request observed weighted
    /// residue frequencies
    pub weighted_residue_frequencies: Boolean,
    /// request frequency ratios
    pub frequency_ratios: Boolean,
    /// request gapless column weights
    pub gapless_column_weights: Boolean,
    /// request sigma
    pub sigma: Boolean,
    /// request interval sizes
    pub interval_sizes: Boolean,
    /// request number of matching
    /// sequences
    pub num_matching_seqs: Boolean,
    /// request number of independent
    /// observations
    pub independent_observations: Boolean,
}

/// This structure contains the diagnostics information requested using the
/// PSIDiagnosticsRequest structure
#[repr(C)]
#[derive(Clone, Copy)]
pub struct PSIDiagnosticsResponse {
    /// position information content
    /// (query_length elements)
    pub information_content: *mut f64,
    /// observed residue frequencies
    /// per position of the PSSM
    /// (Dimensions are query_length by
    /// alphabet_size)
    pub residue_freqs: *mut *mut u32,
    /// Weighted observed residue
    /// frequencies per position of the
    /// PSSM. (Dimensions are query_length
    /// by alphabet_size)
    pub weighted_residue_freqs: *mut *mut f64,
    /// PSSM's frequency ratios
    /// (Dimensions are query_length by
    /// alphabet_size)
    pub frequency_ratios: *mut *mut f64,
    /// Weights for columns without
    /// gaps (query_length elements)
    pub gapless_column_weights: *mut f64,
    /// sigma (query_length elements)
    pub sigma: *mut f64,
    /// interval sizes of aligned
    /// regions (query_length elements)
    pub interval_sizes: *mut u32,
    /// number of matching sequences
    /// per query position (query_length
    /// elements)
    pub num_matching_seqs: *mut u32,
    /// Specifies the number of
    /// positions in the PSSM
    pub query_length: u32,
    /// Specifies length of alphabet
    pub alphabet_size: u32,
    /// Effective number of
    /// observations per column
    pub independent_observations: *mut f64,
}
