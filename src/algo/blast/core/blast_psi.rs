//! Port of `include/algo/blast/core/blast_psi.h` and `src/algo/blast/core/blast_psi.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::composition_adjustment::nlm_linear_algebra::Nlm_DenseMatrix;
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::blast_options::{PSIBlastOptions, kPSSM_NoImpalaScaling};
use crate::algo::blast::core::blast_psi_priv::{PSI_SUCCESS, _PSIInternalPssmData, _impala_scale_matrix, _psi_aligned_block_new, _psi_compute_alignment_blocks, _psi_compute_freq_ratios, _psi_compute_freq_ratios_from_c_ds, _psi_compute_frequencies_from_c_ds, _psi_compute_sequence_weights, _psi_convert_freq_ratios_to_pssm, _psi_copy_matrix_double, _psi_copy_matrix_int, _psi_internal_pssm_data_new, _psi_msa_new, _psi_packed_msa_new, _psi_purge_biased_segments, _psi_save_cd_diagnostics, _psi_save_diagnostics, _psi_scale_matrix, _psi_sequence_weights_new, _psi_structure_group_customization, _psi_validate_cd_msa, _psi_validate_msa, _psi_validate_msa_structure_group};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, karlin_blk};
use crate::algo::blast::core::blast_util::blast_get_standard_aa_probabilities;
use crate::algo::blast::core::ncbi_std::{Boolean, TRUE};

// ===== include/algo/blast/core/blast_psi.h =====

/// Structure to describe the characteristics of a position in the multiple
/// sequence alignment data structure
#[repr(C)]
#[derive(Clone, Copy, Default)]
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
#[derive(Clone, Copy, Default)]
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
#[derive(Clone)]
pub struct PSIMsa {
    /// dimensions of the msa
    pub dimensions: PSIMsaDimensions,
    /// actual data, dimensions are
    /// (dimensions.num_seqs+1) by
    /// (dimensions.query_length)
    pub data: Nlm_DenseMatrix<PSIMsaCell>,
}

/// Data needed for PSSM computation stored in MSA cell for single column in
///  CD aligned to a position in the query
#[derive(Clone, Copy)]
pub struct PSICdMsaCellData<'a> {
    /// Frequencies for each residue in
    /// CD column
    pub wfreqs: &'a [f64],
    /// Effective number of independent
    /// observations in a CD column
    pub iobsr: f64,
}

/// Alignment cell that represents one column of CD aligned to a position
///  in the query
#[derive(Clone, Copy, Default)]
pub struct PSICdMsaCell<'a> {
    /// Does this cell represent column aligned
    /// to a CD
    pub is_aligned: u8,
    /// Data needed for PSSM computation
    pub data: Option<PSICdMsaCellData<'a>>,
}

/// Data structure representing multiple alignemnt of CDs and query sequence
/// along with data needed for PSSM computation
#[derive(Clone)]
pub struct PSICdMsa<'a> {
    /// Query sequence as Ncbistdaa
    pub query: &'a [u8],
    /// Query length and number of aligned cds
    pub dimensions: PSIMsaDimensions,
    /// Multiple alignment of CDs, a row for each
    pub msa: Nlm_DenseMatrix<PSICdMsaCell<'a>>,
}

/// This is the main return value from the PSSM engine
#[derive(Clone)]
pub struct PSIMatrix {
    /// Number of columns in PSSM (query_length)
    pub ncols: u32,
    /// Number of rows in PSSM (alphabet_size)
    pub nrows: u32,
    /// Position-specific score matrix
    pub pssm: Nlm_DenseMatrix<i32>,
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
#[derive(Clone, Copy, Default)]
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
#[derive(Clone, Default)]
pub struct PSIDiagnosticsResponse {
    /// position information content
    /// (query_length elements)
    pub information_content: Option<Vec<f64>>,
    /// observed residue frequencies
    /// per position of the PSSM
    /// (Dimensions are query_length by
    /// alphabet_size)
    pub residue_freqs: Option<Nlm_DenseMatrix<u32>>,
    /// Weighted observed residue
    /// frequencies per position of the
    /// PSSM. (Dimensions are query_length
    /// by alphabet_size)
    pub weighted_residue_freqs: Option<Nlm_DenseMatrix<f64>>,
    /// PSSM's frequency ratios
    /// (Dimensions are query_length by
    /// alphabet_size)
    pub frequency_ratios: Option<Nlm_DenseMatrix<f64>>,
    /// Weights for columns without
    /// gaps (query_length elements)
    pub gapless_column_weights: Option<Vec<f64>>,
    /// sigma (query_length elements)
    pub sigma: Option<Vec<f64>>,
    /// interval sizes of aligned
    /// regions (query_length elements)
    pub interval_sizes: Option<Vec<u32>>,
    /// number of matching sequences
    /// per query position (query_length
    /// elements)
    pub num_matching_seqs: Option<Vec<u32>>,
    /// Specifies the number of
    /// positions in the PSSM
    pub query_length: u32,
    /// Specifies length of alphabet
    pub alphabet_size: u32,
    /// Effective number of
    /// observations per column
    pub independent_observations: Option<Vec<f64>>,
}

/// The same without diagnostics
///
/// # Safety
/// `sbp` has to be set up for a search with this query: with a matrix, its name and Karlin-Altschul parameters.
pub unsafe fn psi_create_pssm(msap: &PSIMsa, options: &PSIBlastOptions, sbp: &mut BlastScoreBlk) -> Result<PSIMatrix, i32> {
    psi_create_pssm_with_diagnostics(msap, options, sbp, None).map(|(pssm, _)| pssm)
}

/// Main entry point to core PSSM engine which allows to request diagnostics
/// information.
/// @param msap multiple sequence alignment data structure [in]
/// @param options options to the PSSM engine [in]
/// @param sbp BLAST score block structure [in|out]
/// @param request diagnostics information request [in]
/// @return PSSM and statistical information (the latter is also returned
/// in the sbp->kbp_gap_psi[0]), and the diagnostics that were requested,
/// otherwise one of the PSIERR_* constants
///
/// # Safety
/// `sbp` has to be set up for a search with this query: with a matrix, its name and Karlin-Altschul parameters.
pub unsafe fn psi_create_pssm_with_diagnostics(
    msap: &PSIMsa,
    options: &PSIBlastOptions,
    sbp: &mut BlastScoreBlk,
    request: Option<&PSIDiagnosticsRequest>,
) -> Result<(PSIMatrix, Option<PSIDiagnosticsResponse>), i32> {
    let mut packed_msa = _psi_packed_msa_new(msap);

    /* Run the engine's stages ***/
    s_check(_psi_purge_biased_segments(&mut packed_msa))?;

    /* Allocate data structures ***/
    let alphabet_size = sbp.alphabet_size as u32;
    let mut msa = _psi_msa_new(&packed_msa, alphabet_size);
    let query_length = msa.dimensions.query_length;
    let mut aligned_block = _psi_aligned_block_new(query_length);
    let mut seq_weights = _psi_sequence_weights_new(&msa.dimensions, sbp);
    let mut internal_pssm = _psi_internal_pssm_data_new(query_length, alphabet_size);
    let mut pssm = psi_matrix_new(query_length, alphabet_size);
    drop(packed_msa);

    /* Enable structure group customization if needed and validate the
     * multiple sequence alignment data ***/
    if options.nsg_compatibility_mode != 0 {
        _psi_structure_group_customization(&mut msa);
        s_check(_psi_validate_msa_structure_group(&msa))?;
    } else {
        s_check(_psi_validate_msa(&msa, options.ignore_unaligned_positions))?;
    }

    s_check(_psi_compute_alignment_blocks(&mut msa, &mut aligned_block))?;

    s_check(_psi_compute_sequence_weights(&msa, &aligned_block, options.nsg_compatibility_mode, &mut seq_weights))?;

    s_check(_psi_compute_freq_ratios(
        &msa,
        &mut seq_weights,
        sbp,
        &aligned_block,
        options.pseudo_count,
        options.nsg_compatibility_mode,
        &mut internal_pssm,
    ))?;

    s_check(_psi_create_and_scale_pssm_from_frequency_ratios(
        &mut internal_pssm,
        &msa.query,
        &seq_weights.std_prob,
        sbp,
        options.impala_scaling_factor,
    ))?;
    /* Save the pssm outgoing parameter ***/
    s_psi_save_pssm(&internal_pssm, sbp, &mut pssm);

    /* Save diagnostics if required ***/
    let mut diagnostics = request.map(|request| psi_diagnostics_response_new(query_length, alphabet_size, request));
    if let Some(diagnostics) = &mut diagnostics {
        s_check(_psi_save_diagnostics(&msa, &aligned_block, &seq_weights, &internal_pssm, diagnostics))?;
    }

    Ok((pssm, diagnostics))
}

/// The status of a stage as a result
fn s_check(status: i32) -> Result<(), i32> {
    if status == PSI_SUCCESS { Ok(()) } else { Err(status) }
}

/// Main entry point to core PSSM engine for computing CDD-based PSSMs
/// @param cd_msa information about CDs that match to query sequence [in]
/// @param options options to PSSM engine [in]
/// @param sbp BLAST score block structure [in|out]
/// @param request diagnostics information request [in]
/// @return PSSM and the diagnostics that were requested, otherwise one of the PSIERR_* constants
///
/// # Safety
/// `sbp` has to be set up for a search with this query: with a matrix, its name and Karlin-Altschul parameters.
pub unsafe fn psi_create_pssm_from_cdd(
    cd_msa: &PSICdMsa,
    options: &PSIBlastOptions,
    sbp: &mut BlastScoreBlk,
    request: Option<&PSIDiagnosticsRequest>,
) -> Result<(PSIMatrix, Option<PSIDiagnosticsResponse>), i32> {
    let query_length = cd_msa.dimensions.query_length;
    let alphabet_size = sbp.alphabet_size as u32;

    /* Run the engine's stages ***/
    /* Allocate data structures ***/
    let mut seq_weights = _psi_sequence_weights_new(&cd_msa.dimensions, sbp);
    let mut internal_pssm = _psi_internal_pssm_data_new(query_length, alphabet_size);
    let mut pssm = psi_matrix_new(query_length, alphabet_size);

    s_check(_psi_validate_cd_msa(cd_msa, alphabet_size))?;

    s_check(_psi_compute_frequencies_from_c_ds(cd_msa, sbp, options, &mut seq_weights))?;

    s_check(_psi_compute_freq_ratios_from_c_ds(cd_msa, &seq_weights, sbp, options.pseudo_count, &mut internal_pssm))?;

    s_check(_psi_create_and_scale_pssm_from_frequency_ratios(
        &mut internal_pssm,
        cd_msa.query,
        &seq_weights.std_prob,
        sbp,
        options.impala_scaling_factor,
    ))?;
    /* Save the pssm outgoing parameter ***/
    s_psi_save_pssm(&internal_pssm, sbp, &mut pssm);

    /* Save diagnostics if required ***/
    let mut diagnostics = request.map(|request| psi_diagnostics_response_new(query_length, alphabet_size, request));
    if let Some(diagnostics) = &mut diagnostics {
        s_check(_psi_save_cd_diagnostics(cd_msa, &seq_weights, &internal_pssm, diagnostics))?;
    }

    Ok((pssm, diagnostics))
}

/// Top-level function to create a PSSM given a matrix of frequency ratios
/// and perform scaling on the resulting PSSM (i.e.: performs the last two
/// stages of the algorithm)
/// Note that no diagnostics can be returned as those are calculated in earlier
/// stages of the algorithm.
/// @param query query sequence in ncbistdaa format, no sentinels needed [in]
/// @param sbp BLAST score block structure [in|out]
/// @param freq_ratios matrix of frequency ratios, dimensions are query_length
/// by BLASTAA_SIZE [in]
/// @param impala_scaling_factor scaling factor used in IMPALA-style scaling if
/// its value is NOT kPSSM_NoImpalaScaling (otherwise it performs standard
/// PSI-BLAST scaling) [in]
/// @return PSSM and statistical information, otherwise one of the PSIERR_* constants
/// @todo FIXME change scalePosMatrix (blast_kappa.c) to use this function
///
/// # Safety
/// `sbp` has to be set up for a search with this query: with a matrix, its name and Karlin-Altschul parameters.
pub unsafe fn psi_create_pssm_from_frequency_ratios(
    query: &[u8],
    sbp: &mut BlastScoreBlk,
    freq_ratios: &Nlm_DenseMatrix<f64>,
    impala_scaling_factor: f64,
) -> Result<PSIMatrix, i32> {
    let query_length = query.len() as u32;
    let alphabet_size = sbp.alphabet_size as u32;

    let std_prob = blast_get_standard_aa_probabilities();
    let mut pssm = psi_matrix_new(query_length, alphabet_size);
    let mut internal_pssm = _psi_internal_pssm_data_new(query_length, alphabet_size);

    _psi_copy_matrix_double(&mut internal_pssm.freq_ratios, freq_ratios, query_length, alphabet_size);

    s_check(_psi_create_and_scale_pssm_from_frequency_ratios(
        &mut internal_pssm,
        query,
        &std_prob,
        sbp,
        impala_scaling_factor,
    ))?;
    /* Save the pssm outgoing parameter ***/
    s_psi_save_pssm(&internal_pssm, sbp, &mut pssm);

    Ok(pssm)
}

/// The last two stages
///
/// # Safety
/// That of `psi_create_pssm()`
pub unsafe fn _psi_create_and_scale_pssm_from_frequency_ratios(
    internal_pssm: &mut _PSIInternalPssmData,
    query: &[u8],
    std_prob: &[f64; BLASTAA_SIZE as usize],
    sbp: &mut BlastScoreBlk,
    impala_scaling_factor: f64,
) -> i32 {
    let status: i32 = _psi_convert_freq_ratios_to_pssm(internal_pssm, query, sbp, std_prob);
    if status != PSI_SUCCESS {
        return status;
    }

    if impala_scaling_factor == kPSSM_NoImpalaScaling {
        _psi_scale_matrix(query, std_prob, internal_pssm, sbp)
    } else {
        _impala_scale_matrix(query, std_prob, internal_pssm, sbp, impala_scaling_factor)
    }
}

/// # Safety
/// The Karlin-Altschul parameters of `sbp` for PSI-BLAST have to be set.
pub unsafe fn s_psi_save_pssm(internal_pssm: &_PSIInternalPssmData, sbp: &BlastScoreBlk, pssm: &mut PSIMatrix) {
    let (ncols, nrows) = (pssm.ncols, pssm.nrows);
    _psi_copy_matrix_int(&mut pssm.pssm, &internal_pssm.pssm, ncols, nrows);

    let (kbp_gap_psi, kbp_psi) = (karlin_blk(&sbp.kbp_gap_psi, 0).unwrap(), karlin_blk(&sbp.kbp_psi, 0).unwrap());
    pssm.lambda = kbp_gap_psi.lambda;
    pssm.kappa = kbp_gap_psi.k;
    pssm.h = kbp_gap_psi.h;
    pssm.ung_lambda = kbp_psi.lambda;
    pssm.ung_kappa = kbp_psi.k;
    pssm.ung_h = kbp_psi.h;
}

/// A multiple sequence alignment without aligned letters
pub fn psi_msa_new(dimensions: &PSIMsaDimensions) -> PSIMsa {
    PSIMsa {
        dimensions: *dimensions,
        data: Nlm_DenseMatrix::new(dimensions.num_seqs as i32 + 1, dimensions.query_length as i32),
    }
}

/// Allocates a new PSIMatrix structure
/// @param query_length number of columns allocated for the PSSM [in]
/// @param alphabet_size number of rows allocated for the PSSM [in]
pub fn psi_matrix_new(query_length: u32, alphabet_size: u32) -> PSIMatrix {
    PSIMatrix {
        ncols: query_length,
        nrows: alphabet_size,
        pssm: Nlm_DenseMatrix::new(query_length as i32, alphabet_size as i32),
        lambda: 0.0,
        kappa: 0.0,
        h: 0.0,
        ung_lambda: 0.0,
        ung_kappa: 0.0,
        ung_h: 0.0,
    }
}

/// Allocates a PSIDiagnosticsRequest structure, setting fields to their
/// default values for their use in the context of the PSI-BLAST application.
/// @param save_ascii_pssm corresponds to the command line argument to save the
/// PSSM in ASCII format [in]
pub fn psi_diagnostics_request_new_ex(save_ascii_pssm: Boolean) -> PSIDiagnosticsRequest {
    let mut retval = PSIDiagnosticsRequest { frequency_ratios: TRUE, ..Default::default() };
    if save_ascii_pssm != 0 {
        retval.information_content = TRUE;
        retval.weighted_residue_frequencies = TRUE;
        retval.gapless_column_weights = TRUE;
        retval.sigma = TRUE;
        retval.interval_sizes = TRUE;
        retval.num_matching_seqs = TRUE;
    }
    retval
}

/// Allocates a new PSI-BLAST diagnostics structure based on which fields of
/// the PSIDiagnosticsRequest structure are TRUE. Note: this is declared
/// here for consistency - this does not need to be called by client code of
/// this API, it is called in the PSICreatePssm* functions to allocate the
/// diagnostics response structure.
/// @param query_length length of the query sequence [in]
/// @param alphabet_size length of the alphabet [in]
/// @param request diagnostics to retrieve from PSSM engine [in]
pub fn psi_diagnostics_response_new(
    query_length: u32,
    alphabet_size: u32,
    wants: &PSIDiagnosticsRequest,
) -> PSIDiagnosticsResponse {
    let vector = |wanted: Boolean| (wanted != 0).then(|| vec![0.0; query_length as usize]);
    let counts = |wanted: Boolean| (wanted != 0).then(|| vec![0; query_length as usize]);
    let matrix = |wanted: Boolean| (wanted != 0).then(|| Nlm_DenseMatrix::new(query_length as i32, alphabet_size as i32));

    PSIDiagnosticsResponse {
        information_content: vector(wants.information_content),
        residue_freqs: (wants.residue_frequencies != 0).then(|| Nlm_DenseMatrix::new(query_length as i32, alphabet_size as i32)),
        weighted_residue_freqs: matrix(wants.weighted_residue_frequencies),
        frequency_ratios: matrix(wants.frequency_ratios),
        gapless_column_weights: vector(wants.gapless_column_weights),
        sigma: vector(wants.sigma),
        interval_sizes: counts(wants.interval_sizes),
        num_matching_seqs: counts(wants.num_matching_seqs),
        query_length,
        alphabet_size,
        independent_observations: vector(wants.independent_observations),
    }
}

