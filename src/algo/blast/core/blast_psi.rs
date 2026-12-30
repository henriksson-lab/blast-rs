//! Port of `include/algo/blast/core/blast_psi.h` and `src/algo/blast/core/blast_psi.c` (NCBI BLAST+ 2.17.0).

use core::ptr::{null, null_mut};
use libc::{calloc, malloc, memcpy};
use crate::algo::blast::core::blast_def::sfree;
use crate::algo::blast::core::blast_options::{PSIBlastOptions, kPSSM_NoImpalaScaling};
use crate::algo::blast::core::blast_psi_priv::{PSIERR_BADPARAM, PSIERR_OUTOFMEM, PSI_SUCCESS, _PSIAlignedBlock, _PSIInternalPssmData, _PSIMsa, _PSIPackedMsa, _PSISequenceWeights, _impala_scale_matrix, _psi_aligned_block_free, _psi_aligned_block_new, _psi_allocate_matrix, _psi_compute_alignment_blocks, _psi_compute_freq_ratios, _psi_compute_freq_ratios_from_c_ds, _psi_compute_frequencies_from_c_ds, _psi_compute_sequence_weights, _psi_convert_freq_ratios_to_pssm, _psi_copy_matrix_double, _psi_copy_matrix_int, _psi_deallocate_matrix, _psi_internal_pssm_data_free, _psi_internal_pssm_data_new, _psi_msa_free, _psi_msa_new, _psi_packed_msa_free, _psi_packed_msa_new, _psi_purge_biased_segments, _psi_save_cd_diagnostics, _psi_save_diagnostics, _psi_scale_matrix, _psi_sequence_weights_free, _psi_sequence_weights_new, _psi_structure_group_customization, _psi_validate_cd_msa, _psi_validate_msa, _psi_validate_msa_structure_group};
use crate::algo::blast::core::blast_stat::BlastScoreBlk;
use crate::algo::blast::core::blast_util::blast_get_standard_aa_probabilities;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, TRUE};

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

/// /
pub unsafe extern "C-unwind" fn psi_create_pssm(
    msap: *const PSIMsa,
    options: *const PSIBlastOptions,
    sbp: *mut BlastScoreBlk,
    pssm: *mut *mut PSIMatrix,
) -> i32 {
    psi_create_pssm_with_diagnostics(msap, options, sbp, null(), pssm, null_mut())
}

/// Main entry point to core PSSM engine which allows to request diagnostics
/// information.
/// @param msap multiple sequence alignment data structure [in]
/// @param options options to the PSSM engine [in]
/// @param sbp BLAST score block structure [in|out]
/// @param request diagnostics information request [in]
/// @param pssm PSSM and statistical information (the latter is also returned
/// in the sbp->kbp_gap_psi[0]) [out]
/// @param diagnostics diagnostics information response, expects a pointer to an
/// uninitialized structure which will be populated with data requested in
/// requests [in|out]
/// @return PSI_SUCCESS on success, otherwise one of the PSIERR_* constants
pub unsafe extern "C-unwind" fn psi_create_pssm_with_diagnostics(
    msap: *const PSIMsa,
    options: *const PSIBlastOptions,
    sbp: *mut BlastScoreBlk,
    request: *const PSIDiagnosticsRequest,
    pssm: *mut *mut PSIMatrix,
    diagnostics: *mut *mut PSIDiagnosticsResponse,
) -> i32 {
    let mut msa: *mut _PSIMsa = null_mut();
    let mut aligned_block: *mut _PSIAlignedBlock = null_mut();
    let mut seq_weights: *mut _PSISequenceWeights = null_mut();
    let mut internal_pssm: *mut _PSIInternalPssmData = null_mut();
    let mut packed_msa: *mut _PSIPackedMsa = null_mut();
    let mut status: i32 = 0;

    if msap.is_null() || options.is_null() || sbp.is_null() || pssm.is_null() {
        return PSIERR_BADPARAM;
    }

    packed_msa = _psi_packed_msa_new(msap);

    /* Run the engine's stages ***/
    status = _psi_purge_biased_segments(packed_msa);
    if status != PSI_SUCCESS {
        s_psi_create_pssm_clean_up(pssm, packed_msa, msa, aligned_block, seq_weights, internal_pssm);
        return status;
    }

    /* Allocate data structures ***/
    msa = _psi_msa_new(packed_msa, (*sbp).alphabet_size as u32);
    aligned_block = _psi_aligned_block_new((*(*msa).dimensions).query_length);
    seq_weights = _psi_sequence_weights_new((*msa).dimensions, sbp);
    internal_pssm =
        _psi_internal_pssm_data_new((*(*msa).dimensions).query_length, (*sbp).alphabet_size as u32);
    *pssm = psi_matrix_new((*(*msa).dimensions).query_length, (*sbp).alphabet_size as u32);
    if msa.is_null()
        || aligned_block.is_null()
        || seq_weights.is_null()
        || internal_pssm.is_null()
        || (*pssm).is_null()
    {
        s_psi_create_pssm_clean_up(pssm, packed_msa, msa, aligned_block, seq_weights, internal_pssm);
        return PSIERR_OUTOFMEM;
    }
    packed_msa = _psi_packed_msa_free(packed_msa);

    /* Enable structure group customization if needed and validate the
     * multiple sequence alignment data ***/
    if (*options).nsg_compatibility_mode != 0 {
        _psi_structure_group_customization(msa);
        status = _psi_validate_msa_structure_group(msa);
    } else {
        status = _psi_validate_msa(msa, (*options).ignore_unaligned_positions);
    }
    if status != PSI_SUCCESS {
        s_psi_create_pssm_clean_up(pssm, packed_msa, msa, aligned_block, seq_weights, internal_pssm);
        return status;
    }

    status = _psi_compute_alignment_blocks(msa, aligned_block);
    if status != PSI_SUCCESS {
        s_psi_create_pssm_clean_up(pssm, packed_msa, msa, aligned_block, seq_weights, internal_pssm);
        return status;
    }

    status =
        _psi_compute_sequence_weights(msa, aligned_block, (*options).nsg_compatibility_mode, seq_weights);
    if status != PSI_SUCCESS {
        s_psi_create_pssm_clean_up(pssm, packed_msa, msa, aligned_block, seq_weights, internal_pssm);
        return status;
    }

    status = _psi_compute_freq_ratios(
        msa,
        seq_weights,
        sbp,
        aligned_block,
        (*options).pseudo_count,
        (*options).nsg_compatibility_mode,
        internal_pssm,
    );
    if status != PSI_SUCCESS {
        s_psi_create_pssm_clean_up(pssm, packed_msa, msa, aligned_block, seq_weights, internal_pssm);
        return status;
    }

    status = _psi_create_and_scale_pssm_from_frequency_ratios(
        internal_pssm,
        (*msa).query,
        (*(*msa).dimensions).query_length,
        (*seq_weights).std_prob,
        sbp,
        (*options).impala_scaling_factor,
    );
    if status != PSI_SUCCESS {
        s_psi_create_pssm_clean_up(pssm, packed_msa, msa, aligned_block, seq_weights, internal_pssm);
        return status;
    }
    /* Save the pssm outgoing parameter ***/
    s_psi_save_pssm(internal_pssm, sbp, *pssm);

    /* Save diagnostics if required ***/
    if !request.is_null() && !diagnostics.is_null() {
        *diagnostics = psi_diagnostics_response_new(
            (*(*msa).dimensions).query_length,
            (*sbp).alphabet_size as u32,
            request,
        );
        if (*diagnostics).is_null() {
            /* FIXME: This could be changed to return a warning and not
             * deallocate PSSM data */
            s_psi_create_pssm_clean_up(pssm, packed_msa, msa, aligned_block, seq_weights, internal_pssm);
            return PSIERR_OUTOFMEM;
        }
        status = _psi_save_diagnostics(msa, aligned_block, seq_weights, internal_pssm, *diagnostics);
        if status != PSI_SUCCESS {
            *diagnostics = psi_diagnostics_response_free(*diagnostics);
            s_psi_create_pssm_clean_up(pssm, packed_msa, msa, aligned_block, seq_weights, internal_pssm);
            return status;
        }
    }
    s_psi_create_pssm_clean_up(null_mut(), packed_msa, msa, aligned_block, seq_weights, internal_pssm);

    PSI_SUCCESS
}

/// Main entry point to core PSSM engine for computing CDD-based PSSMs
/// @param cd_msa information about CDs that match to query sequence [in]
/// @param options options to PSSM engine [in]
/// @param sbp BLAST score block structure [in|out]
/// @param request diagnostics information request [in]
/// @param pssm PSSM [out]
/// @param diagnostics diagnostics information response, expects a pointer to
/// uninitialized structure [in|out]
pub unsafe extern "C-unwind" fn psi_create_pssm_from_cdd(
    cd_msa: *const PSICdMsa,
    options: *const PSIBlastOptions,
    sbp: *mut BlastScoreBlk,
    request: *const PSIDiagnosticsRequest,
    pssm: *mut *mut PSIMatrix,
    diagnostics: *mut *mut PSIDiagnosticsResponse,
) -> i32 {
    let mut seq_weights: *mut _PSISequenceWeights = null_mut();
    let mut internal_pssm: *mut _PSIInternalPssmData = null_mut();
    let mut status: i32 = 0;

    if cd_msa.is_null() || options.is_null() || sbp.is_null() || pssm.is_null() {
        return PSIERR_BADPARAM;
    }

    /* Run the engine's stages ***/
    /* Allocate data structures ***/
    seq_weights = _psi_sequence_weights_new((*cd_msa).dimensions, sbp);
    internal_pssm =
        _psi_internal_pssm_data_new((*(*cd_msa).dimensions).query_length, (*sbp).alphabet_size as u32);
    *pssm = psi_matrix_new((*(*cd_msa).dimensions).query_length, (*sbp).alphabet_size as u32);
    if seq_weights.is_null() || internal_pssm.is_null() || (*pssm).is_null() {
        s_psi_create_pssm_clean_up(pssm, null_mut(), null_mut(), null_mut(), seq_weights, internal_pssm);
        return PSIERR_OUTOFMEM;
    }

    status = _psi_validate_cd_msa(cd_msa, (*sbp).alphabet_size as u32);
    if status != PSI_SUCCESS {
        s_psi_create_pssm_clean_up(pssm, null_mut(), null_mut(), null_mut(), seq_weights, internal_pssm);
        return status;
    }

    status = _psi_compute_frequencies_from_c_ds(cd_msa, sbp, options, seq_weights);

    if status != PSI_SUCCESS {
        s_psi_create_pssm_clean_up(pssm, null_mut(), null_mut(), null_mut(), seq_weights, internal_pssm);
        return status;
    }

    status =
        _psi_compute_freq_ratios_from_c_ds(cd_msa, seq_weights, sbp, (*options).pseudo_count, internal_pssm);
    if status != PSI_SUCCESS {
        s_psi_create_pssm_clean_up(pssm, null_mut(), null_mut(), null_mut(), seq_weights, internal_pssm);
        return status;
    }

    status = _psi_create_and_scale_pssm_from_frequency_ratios(
        internal_pssm,
        (*cd_msa).query,
        (*(*cd_msa).dimensions).query_length,
        (*seq_weights).std_prob,
        sbp,
        (*options).impala_scaling_factor,
    );
    if status != PSI_SUCCESS {
        s_psi_create_pssm_clean_up(pssm, null_mut(), null_mut(), null_mut(), seq_weights, internal_pssm);
        return status;
    }
    /* Save the pssm outgoing parameter ***/
    s_psi_save_pssm(internal_pssm, sbp, *pssm);

    /* Save diagnostics if required ***/
    if !request.is_null() && !diagnostics.is_null() {
        *diagnostics = psi_diagnostics_response_new(
            (*(*cd_msa).dimensions).query_length,
            (*sbp).alphabet_size as u32,
            request,
        );
        if (*diagnostics).is_null() {
            /* FIXME: This could be changed to return a warning and not
             * deallocate PSSM data */
            s_psi_create_pssm_clean_up(pssm, null_mut(), null_mut(), null_mut(), seq_weights, internal_pssm);
            return PSIERR_OUTOFMEM;
        }
        status = _psi_save_cd_diagnostics(cd_msa, seq_weights, internal_pssm, *diagnostics);
        if status != PSI_SUCCESS {
            *diagnostics = psi_diagnostics_response_free(*diagnostics);
            s_psi_create_pssm_clean_up(pssm, null_mut(), null_mut(), null_mut(), seq_weights, internal_pssm);
            return status;
        }
    }
    s_psi_create_pssm_clean_up(null_mut(), null_mut(), null_mut(), null_mut(), seq_weights, internal_pssm);

    PSI_SUCCESS
}

/// Convenience function to deallocate data structures allocated in
/// PSICreatePssmFromFrequencyRatios
/// @param pssm PSSM and statistical information [in|out]
/// @param internal_pssm PSSM being computed [in]
/// @param std_prob array containing the standard background residue
/// probabilities [in]
pub unsafe extern "C-unwind" fn s_psi_create_pssm_from_frequency_ratios_clean_up(
    pssm: *mut *mut PSIMatrix,
    internal_pssm: *mut _PSIInternalPssmData,
    mut std_prob: *mut f64,
) {
    if !pssm.is_null() {
        *pssm = psi_matrix_free(*pssm);
    }
    _psi_internal_pssm_data_free(internal_pssm);
    sfree!(std_prob);
}

/// Top-level function to create a PSSM given a matrix of frequency ratios
/// and perform scaling on the resulting PSSM (i.e.: performs the last two
/// stages of the algorithm)
/// Note that no diagnostics can be returned as those are calculated in earlier
/// stages of the algorithm.
/// @param query query sequence in ncbistdaa format, no sentinels needed [in]
/// @param query_length length of the query sequence [in]
/// @param sbp BLAST score block structure [in|out]
/// @param freq_ratios matrix of frequency ratios, dimensions are query_length
/// by BLASTAA_SIZE [in]
/// @param impala_scaling_factor scaling factor used in IMPALA-style scaling if
/// its value is NOT kPSSM_NoImpalaScaling (otherwise it performs standard
/// PSI-BLAST scaling) [in]
/// @param pssm PSSM and statistical information [in|out]
/// @return PSI_SUCCESS on success, otherwise one of the PSIERR_* constants
/// @todo FIXME change scalePosMatrix (blast_kappa.c) to use this function
pub unsafe extern "C-unwind" fn psi_create_pssm_from_frequency_ratios(
    query: *const u8,
    query_length: u32,
    sbp: *mut BlastScoreBlk,
    freq_ratios: *mut *mut f64,
    impala_scaling_factor: f64,
    pssm: *mut *mut PSIMatrix,
) -> i32 {
    let mut status: i32 = PSI_SUCCESS;
    let mut std_prob: *mut f64 = null_mut();
    let mut internal_pssm: *mut _PSIInternalPssmData = null_mut();

    std_prob = blast_get_standard_aa_probabilities();
    *pssm = psi_matrix_new(query_length, (*sbp).alphabet_size as u32);
    internal_pssm = _psi_internal_pssm_data_new(query_length, (*sbp).alphabet_size as u32);

    if std_prob.is_null() || (*pssm).is_null() || internal_pssm.is_null() {
        s_psi_create_pssm_from_frequency_ratios_clean_up(pssm, internal_pssm, std_prob);
        return PSIERR_OUTOFMEM;
    }

    _psi_copy_matrix_double(
        (*internal_pssm).freq_ratios,
        freq_ratios,
        (*internal_pssm).ncols,
        (*internal_pssm).nrows,
    );

    status = _psi_create_and_scale_pssm_from_frequency_ratios(
        internal_pssm,
        query,
        query_length,
        std_prob,
        sbp,
        impala_scaling_factor,
    );
    if status != PSI_SUCCESS {
        s_psi_create_pssm_from_frequency_ratios_clean_up(pssm, internal_pssm, std_prob);
        return status;
    }
    /* Save the pssm outgoing parameter ***/
    s_psi_save_pssm(internal_pssm, sbp, *pssm);

    s_psi_create_pssm_from_frequency_ratios_clean_up(null_mut(), internal_pssm, std_prob);
    status
}

pub unsafe extern "C-unwind" fn _psi_create_and_scale_pssm_from_frequency_ratios(
    internal_pssm: *mut _PSIInternalPssmData,
    query: *const u8,
    _query_length: u32,
    std_prob: *mut f64,
    sbp: *mut BlastScoreBlk,
    impala_scaling_factor: f64,
) -> i32 {
    let mut status: i32 = PSI_SUCCESS;

    debug_assert!(!internal_pssm.is_null());
    debug_assert!(!query.is_null());
    debug_assert!(!std_prob.is_null());
    debug_assert!(!sbp.is_null());

    status = _psi_convert_freq_ratios_to_pssm(internal_pssm, query, sbp, std_prob);
    if status != PSI_SUCCESS {
        /* clean up is done in calling code */
        return status;
    }

    if impala_scaling_factor == kPSSM_NoImpalaScaling {
        status = _psi_scale_matrix(query, std_prob, internal_pssm, sbp);
    } else {
        status = _impala_scale_matrix(query, std_prob, internal_pssm, sbp, impala_scaling_factor);
    }
    if status != PSI_SUCCESS {
        /* clean up is done in calling code */
        return status;
    }

    status
}

/// /
pub unsafe extern "C-unwind" fn s_psi_create_pssm_clean_up(
    pssm: *mut *mut PSIMatrix,
    packed_msa: *mut _PSIPackedMsa,
    msa: *mut _PSIMsa,
    aligned_block: *mut _PSIAlignedBlock,
    seq_weights: *mut _PSISequenceWeights,
    internal_pssm: *mut _PSIInternalPssmData,
) {
    if !pssm.is_null() {
        *pssm = psi_matrix_free(*pssm);
    }
    _psi_packed_msa_free(packed_msa);
    _psi_msa_free(msa);
    _psi_aligned_block_free(aligned_block);
    _psi_sequence_weights_free(seq_weights);
    _psi_internal_pssm_data_free(internal_pssm);
}

pub unsafe extern "C-unwind" fn s_psi_save_pssm(
    internal_pssm: *const _PSIInternalPssmData,
    sbp: *const BlastScoreBlk,
    pssm: *mut PSIMatrix,
) {
    debug_assert!(!internal_pssm.is_null());
    debug_assert!(!sbp.is_null());
    debug_assert!(!pssm.is_null());

    _psi_copy_matrix_int((*pssm).pssm, (*internal_pssm).pssm, (*pssm).ncols, (*pssm).nrows);

    (*pssm).lambda = (**(*sbp).kbp_gap_psi.add(0)).lambda;
    (*pssm).kappa = (**(*sbp).kbp_gap_psi.add(0)).k;
    (*pssm).h = (**(*sbp).kbp_gap_psi.add(0)).h;
    (*pssm).ung_lambda = (**(*sbp).kbp_psi.add(0)).lambda;
    (*pssm).ung_kappa = (**(*sbp).kbp_psi.add(0)).k;
    (*pssm).ung_h = (**(*sbp).kbp_psi.add(0)).h;
}

/// /
pub unsafe extern "C-unwind" fn psi_msa_new(dimensions: *const PSIMsaDimensions) -> *mut PSIMsa {
    let mut retval: *mut PSIMsa = null_mut();

    if dimensions.is_null() {
        return null_mut();
    }

    retval = calloc(1, size_of::<PSIMsa>()).cast();
    if retval.is_null() {
        return psi_msa_free(retval);
    }

    (*retval).dimensions = malloc(size_of::<PSIMsaDimensions>()).cast();
    if (*retval).dimensions.is_null() {
        return psi_msa_free(retval);
    }
    memcpy((*retval).dimensions.cast(), dimensions.cast_mut().cast(), size_of::<PSIMsaDimensions>());

    (*retval).data = _psi_allocate_matrix(
        (*dimensions).num_seqs + 1,
        (*dimensions).query_length,
        size_of::<PSIMsaCell>() as u32,
    )
    .cast();
    if (*retval).data.is_null() {
        return psi_msa_free(retval);
    }
    {
        let mut s: u32 = 0; /* index on sequences */
        let mut p: u32 = 0; /* index on positions */

        s = 0;
        while s < (*dimensions).num_seqs + 1 {
            p = 0;
            while p < (*dimensions).query_length {
                (*(*(*retval).data.add(s as usize)).add(p as usize)).letter = 0;
                (*(*(*retval).data.add(s as usize)).add(p as usize)).is_aligned = FALSE;
                p += 1;
            }
            s += 1;
        }
    }
    /* DEBUG_PSSM_ENGINE */
    retval
}

/// Deallocates the PSIMsa structure
/// @param msa multiple sequence alignment structure to deallocate [in]
/// @return NULL
pub unsafe extern "C-unwind" fn psi_msa_free(mut msa: *mut PSIMsa) -> *mut PSIMsa {
    if msa.is_null() {
        return null_mut();
    }

    if !(*msa).data.is_null() && !(*msa).dimensions.is_null() {
        _psi_deallocate_matrix((*msa).data.cast(), (*(*msa).dimensions).num_seqs + 1);
        (*msa).data = null_mut();
    }

    if !(*msa).dimensions.is_null() {
        sfree!((*msa).dimensions);
    }
    /* DEBUG_PSSM_ENGINE */
    sfree!(msa);

    null_mut()
}

/// Allocates a new PSIMatrix structure
/// @param query_length number of columns allocated for the PSSM [in]
/// @param alphabet_size number of rows allocated for the PSSM [in]
/// @return pointer to allocated PSIMatrix structure or NULL if out of memory
pub unsafe extern "C-unwind" fn psi_matrix_new(query_length: u32, alphabet_size: u32) -> *mut PSIMatrix {
    let mut retval: *mut PSIMatrix = null_mut();

    retval = malloc(size_of::<PSIMatrix>()).cast();
    if retval.is_null() {
        return null_mut();
    }
    (*retval).ncols = query_length;
    (*retval).nrows = alphabet_size;

    (*retval).pssm = _psi_allocate_matrix(query_length, alphabet_size, size_of::<i32>() as u32).cast();
    if (*retval).pssm.is_null() {
        return psi_matrix_free(retval);
    }

    (*retval).lambda = 0.0;
    (*retval).kappa = 0.0;
    (*retval).h = 0.0;
    (*retval).ung_lambda = 0.0;
    (*retval).ung_kappa = 0.0;
    (*retval).ung_h = 0.0;

    retval
}

/// Deallocates the PSIMatrix structure passed in.
/// @param matrix structure to deallocate [in]
/// @return NULL
pub unsafe extern "C-unwind" fn psi_matrix_free(mut matrix: *mut PSIMatrix) -> *mut PSIMatrix {
    if matrix.is_null() {
        return null_mut();
    }

    if !(*matrix).pssm.is_null() {
        _psi_deallocate_matrix((*matrix).pssm.cast(), (*matrix).ncols);
    }

    sfree!(matrix);

    null_mut()
}

/// Allocates a PSIDiagnosticsRequest structure, setting all fields to false
/// @return newly allocated structure or NULL in case of memory allocation
/// failure
pub unsafe extern "C-unwind" fn psi_diagnostics_request_new() -> *mut PSIDiagnosticsRequest {
    calloc(1, size_of::<PSIDiagnosticsRequest>()).cast()
}

/// Allocates a PSIDiagnosticsRequest structure, setting fields to their
/// default values for their use in the context of the PSI-BLAST application.
/// @param save_ascii_pssm corresponds to the command line argument to save the
/// PSSM in ASCII format [in]
/// @return newly allocated structure or NULL in case of memory allocation
/// failure
pub unsafe extern "C-unwind" fn psi_diagnostics_request_new_ex(
    save_ascii_pssm: Boolean,
) -> *mut PSIDiagnosticsRequest {
    let retval: *mut PSIDiagnosticsRequest = psi_diagnostics_request_new();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).frequency_ratios = TRUE;
    if save_ascii_pssm != 0 {
        (*retval).information_content = TRUE;
        (*retval).weighted_residue_frequencies = TRUE;
        (*retval).gapless_column_weights = TRUE;
        (*retval).sigma = TRUE;
        (*retval).interval_sizes = TRUE;
        (*retval).num_matching_seqs = TRUE;
    }
    retval
}

/// Deallocates the PSIDiagnosticsRequest structure passed in
/// @param diags_request structure to deallocate [in]
/// @return NULL
pub unsafe extern "C-unwind" fn psi_diagnostics_request_free(
    mut diags_request: *mut PSIDiagnosticsRequest,
) -> *mut PSIDiagnosticsRequest {
    sfree!(diags_request);
    null_mut()
}

/// Allocates a new PSI-BLAST diagnostics structure based on which fields of
/// the PSIDiagnosticsRequest structure are TRUE. Note: this is declared
/// here for consistency - this does not need to be called by client code of
/// this API, it is called in the PSICreatePssm* functions to allocate the
/// diagnostics response structure.
/// @param query_length length of the query sequence [in]
/// @param alphabet_size length of the alphabet [in]
/// @param request diagnostics to retrieve from PSSM engine [in]
/// @return pointer to allocated PSIDiagnosticsResponse or NULL if dimensions or
/// request are NULL
pub unsafe extern "C-unwind" fn psi_diagnostics_response_new(
    query_length: u32,
    alphabet_size: u32,
    wants: *const PSIDiagnosticsRequest,
) -> *mut PSIDiagnosticsResponse {
    let mut retval: *mut PSIDiagnosticsResponse = null_mut();

    if wants.is_null() {
        return null_mut();
    }

    /* MUST use calloc to allocate structure because code that uses this
     * structure assumes that non-NULL members will require to be populated */
    retval = calloc(1, size_of::<PSIDiagnosticsResponse>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).query_length = query_length;
    (*retval).alphabet_size = alphabet_size;

    if (*wants).information_content != 0 {
        (*retval).information_content = calloc(query_length as usize, size_of::<f64>()).cast();
        if (*retval).information_content.is_null() {
            return psi_diagnostics_response_free(retval);
        }
    }

    if (*wants).residue_frequencies != 0 {
        (*retval).residue_freqs =
            _psi_allocate_matrix(query_length, alphabet_size, size_of::<u32>() as u32).cast();
        if (*retval).residue_freqs.is_null() {
            return psi_diagnostics_response_free(retval);
        }
    }

    if (*wants).weighted_residue_frequencies != 0 {
        (*retval).weighted_residue_freqs =
            _psi_allocate_matrix(query_length, alphabet_size, size_of::<f64>() as u32).cast();
        if (*retval).weighted_residue_freqs.is_null() {
            return psi_diagnostics_response_free(retval);
        }
    }

    if (*wants).frequency_ratios != 0 {
        (*retval).frequency_ratios =
            _psi_allocate_matrix(query_length, alphabet_size, size_of::<f64>() as u32).cast();
        if (*retval).frequency_ratios.is_null() {
            return psi_diagnostics_response_free(retval);
        }
    }

    if (*wants).gapless_column_weights != 0 {
        (*retval).gapless_column_weights = calloc(query_length as usize, size_of::<f64>()).cast();
        if (*retval).gapless_column_weights.is_null() {
            return psi_diagnostics_response_free(retval);
        }
    }

    if (*wants).sigma != 0 {
        (*retval).sigma = calloc(query_length as usize, size_of::<f64>()).cast();
        if (*retval).sigma.is_null() {
            return psi_diagnostics_response_free(retval);
        }
    }

    if (*wants).interval_sizes != 0 {
        (*retval).interval_sizes = calloc(query_length as usize, size_of::<u32>()).cast();
        if (*retval).interval_sizes.is_null() {
            return psi_diagnostics_response_free(retval);
        }
    }

    if (*wants).num_matching_seqs != 0 {
        (*retval).num_matching_seqs = calloc(query_length as usize, size_of::<u32>()).cast();
        if (*retval).num_matching_seqs.is_null() {
            return psi_diagnostics_response_free(retval);
        }
    }

    if (*wants).independent_observations != 0 {
        (*retval).independent_observations = calloc(query_length as usize, size_of::<f64>()).cast();
        if (*retval).independent_observations.is_null() {
            return psi_diagnostics_response_free(retval);
        }
    }

    retval
}

/// Deallocates the PSIDiagnosticsResponse structure passed in.
/// @param diags structure to deallocate [in]
/// @return NULL
pub unsafe extern "C-unwind" fn psi_diagnostics_response_free(
    mut diags: *mut PSIDiagnosticsResponse,
) -> *mut PSIDiagnosticsResponse {
    if diags.is_null() {
        return null_mut();
    }

    if !(*diags).information_content.is_null() {
        sfree!((*diags).information_content);
    }

    if !(*diags).residue_freqs.is_null() {
        _psi_deallocate_matrix((*diags).residue_freqs.cast(), (*diags).query_length);
    }

    if !(*diags).weighted_residue_freqs.is_null() {
        _psi_deallocate_matrix((*diags).weighted_residue_freqs.cast(), (*diags).query_length);
    }

    if !(*diags).frequency_ratios.is_null() {
        _psi_deallocate_matrix((*diags).frequency_ratios.cast(), (*diags).query_length);
    }

    if !(*diags).gapless_column_weights.is_null() {
        sfree!((*diags).gapless_column_weights);
    }

    if !(*diags).sigma.is_null() {
        sfree!((*diags).sigma);
    }

    if !(*diags).interval_sizes.is_null() {
        sfree!((*diags).interval_sizes);
    }

    if !(*diags).num_matching_seqs.is_null() {
        sfree!((*diags).num_matching_seqs);
    }

    if !(*diags).independent_observations.is_null() {
        sfree!((*diags).independent_observations);
    }

    sfree!(diags);

    null_mut()
}
