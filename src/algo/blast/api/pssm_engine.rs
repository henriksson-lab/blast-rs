//! algo/blast/api/pssm_engine: C++ API for the PSI-BLAST PSSM engine.
//!
//! `CScorematPssmConverter`, whose functions are in psiblast_aux_priv.cpp, is in psiblast_aux_priv.rs.
use super::blast_aux::*;
use super::blast_exception::{CBlastException, CBlastSystemException};
use super::blast_results::CBlastAncillaryData;
use super::blast_setup::{blast_find_matrix_path, get_sentinel_byte};
use super::cdd_pssm_input::IPssmInputCdd;
use super::pssm_input::*;
use crate::algo::blast::core::blast_encoding::eBlastEncodingProtein;
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::blast_message::Blast_Message;
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_program::{eBlastTypeBlastp, eBlastTypePsiBlast};
use crate::algo::blast::core::blast_psi::*;
use crate::algo::blast::core::blast_psi_priv::*;
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_query_info_new};
use crate::algo::blast::core::blast_setup::blast_setup_score_blk_init;
use crate::algo::blast::core::blast_stat::Blast_KarlinBlk;
use crate::algo::blast::core::blast_util::{blast_seq_blk_new, blast_seq_blk_set_sequence};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::scoremat::*;
use ncbi_toolkit::objects::seqset::CSeq_entry;
use ncbi_toolkit::{NCBI_THROW, STR};
use core::ffi::CStr;
use libc::malloc;

/// Exception class for the CPssmEngine class
pub struct CPssmEngineException;
impl CPssmEngineException {
    /// NULL input data
    pub const eNullInputData: i32 = 0;
    /// Data provided is invalid
    pub const eInvalidInputData: i32 = 1;
}

/// The input data to create the PSSM
enum EInput<'a> {
    Data(&'a mut dyn IPssmInputData),
    FreqRatios(&'a mut dyn IPssmInputFreqRatios),
    Cdd(&'a mut dyn IPssmInputCdd),
}

/// Computes a PSSM as specified in PSI-BLAST.
///
/// This class must be configured with a concrete strategy for it to actually perform its job.
pub struct CPssmEngine<'a> {
    m_PssmInput: EInput<'a>,
    /// Blast score block structure
    m_ScoreBlk: CBlastScoreBlk,
}

/// Performs validation on data provided before invoking the CORE PSSM engine. Should be called after
/// invoking IPssmInputData::Process()
unsafe fn s_check_against_null_data(pssm_input_msa: &dyn IPssmInputData) -> Result<(), CException> {
    if pssm_input_msa.get_options().is_null() {
        NCBI_THROW!(CPssmEngineException, eNullInputData, "IPssmInputData returns NULL PSIBlastOptions");
    }
    if pssm_input_msa.get_query_length() == 0 {
        NCBI_THROW!(CPssmEngineException, eNullInputData, "Query length provided by IPssmInputData is 0");
    }
    Ok(())
}

fn s_check_against_null_data_freq_ratios(pssm_input_freqratios: &dyn IPssmInputFreqRatios) -> Result<(), CException> {
    let kQueryLength = pssm_input_freqratios.get_query_length() as usize;
    if kQueryLength == 0 {
        NCBI_THROW!(CPssmEngineException, eInvalidInputData, "Query length provided by IPssmInputFreqRatiosFreqRatios is 0");
    }
    if pssm_input_freqratios.get_data().get_cols() != kQueryLength {
        NCBI_THROW!(CPssmEngineException, eInvalidInputData, "Number of columns returned by IPssmInputFreqRatiosFreqRatios does not match query length");
    }
    if pssm_input_freqratios.get_data().get_rows() != BLASTAA_SIZE as usize {
        NCBI_THROW!(CPssmEngineException, eInvalidInputData, format!("Number of rows returned by IPssmInputFreqRatiosFreqRatios differs from {BLASTAA_SIZE}"));
    }
    Ok(())
}

/// The message of `errors`
unsafe fn s_message(errors: &CBlast_Message) -> string {
    CStr::from_ptr((*errors.get()).message).to_bytes().to_vec()
}

unsafe fn s_validate(no_data: bool, options: *const PSIBlastOptions) -> Result<(), CException> {
    if no_data {
        NCBI_THROW!(CPssmEngineException, eNullInputData, "IPssmInputData returns NULL multiple sequence alignment");
    }
    let errors = CBlast_Message::default();
    if psi_blast_options_validate(options, errors.as_ptr()) != 0 {
        NCBI_THROW!(CBlastException, eInvalidOptions, STR!("IPssmInputData returns invalid PSIBlastOptions: ", s_message(&errors)));
    }
    Ok(())
}

impl<'a> CPssmEngine<'a> {
    /// Constructor to configure the PSSM engine with a PSSM input data strategy object
    pub fn from_data(input: &'a mut dyn IPssmInputData) -> Result<Self, CException> {
        unsafe { s_check_against_null_data(input)? };
        let m_ScoreBlk = Self::x_initialize_score_block(input.get_query(), input.get_matrix_name(), input.get_gap_existence(), input.get_gap_extension())?;
        Ok(CPssmEngine { m_PssmInput: EInput::Data(input), m_ScoreBlk })
    }

    /// Constructor to perform the last 2 stages of the PSSM creation algorithm
    pub fn from_freq_ratios(input: &'a mut dyn IPssmInputFreqRatios) -> Result<Self, CException> {
        s_check_against_null_data_freq_ratios(input)?;
        let m_ScoreBlk = Self::x_initialize_score_block(input.get_query(), input.get_matrix_name(), input.get_gap_existence(), input.get_gap_extension())?;
        Ok(CPssmEngine { m_PssmInput: EInput::FreqRatios(input), m_ScoreBlk })
    }

    /// Constructor to configure the PSSM engine to compute PSSM from CDs
    pub fn from_cdd(input: &'a mut dyn IPssmInputCdd) -> Result<Self, CException> {
        let m_ScoreBlk = Self::x_initialize_score_block(input.get_query(), input.get_matrix_name(), input.get_gap_existence(), input.get_gap_extension())?;
        Ok(CPssmEngine { m_PssmInput: EInput::Cdd(input), m_ScoreBlk })
    }

    /// Convert a PSSM return status into a string
    fn x_error_code_to_string(error_code: i32) -> string {
        STR!(match error_code {
            PSI_SUCCESS => "No error detected",
            PSIERR_BADPARAM => "Bad argument to function detected",
            PSIERR_OUTOFMEM => "Out of memory",
            PSIERR_BADSEQWEIGHTS => "Error computing sequence weights",
            PSIERR_NOFREQRATIOS => "No matrix frequency ratios were found for requested matrix",
            PSIERR_POSITIVEAVGSCORE => "PSSM has positive average score",
            PSIERR_NOALIGNEDSEQS => "No sequences left after purging biased sequences in multiple sequence alignment",
            PSIERR_GAPINQUERY => "Gap found in query sequence",
            PSIERR_UNALIGNEDCOLUMN => "Found column with no sequences aligned in it",
            PSIERR_COLUMNOFGAPS => "Found column with only GAP residues",
            PSIERR_STARTINGGAP => "Found flanking gap at start of alignment",
            PSIERR_ENDINGGAP => "Found flanking gap at end of alignment",
            PSIERR_BADPROFILE => "Errors in conserved domain profile",
            _ => return format!("Unknown error code returned from PSSM engine: {error_code}").into_bytes(),
        })
    }

    /// Runs the PSSM engine to compute the PSSM
    pub fn run(&mut self) -> Result<CPssmWithParameters, CException> {
        let sbp = self.m_ScoreBlk.get();
        let check = |status| {
            if status != PSI_SUCCESS {
                NCBI_THROW!(CBlastException, eCoreBlastError, Self::x_error_code_to_string(status));
            }
            Ok(())
        };
        let pssm = CPSIMatrix::default();
        let diagnostics = CPSIDiagnosticsResponse::default();
        let (mut retval, query) = unsafe {
            match &mut self.m_PssmInput {
                // x_CreatePssmFromMsa
                EInput::Data(input) => {
                    input.process()?;
                    s_validate(input.get_data().is_null(), input.get_options())?;
                    check(psi_create_pssm_with_diagnostics(input.get_data(), input.get_options(), sbp, input.get_diagnostics_request(), pssm.as_ptr(), diagnostics.as_ptr()))?;
                    (Self::x_psi_matrix2_asn1(&*pssm.get(), input.get_matrix_name(), input.get_options().as_ref(), diagnostics.get().as_ref()), input.get_query_for_pssm())
                }
                // x_CreatePssmFromFreqRatios
                EInput::FreqRatios(input) => {
                    input.process()?;
                    let data = input.get_data();
                    if data.get_data().iter().any(|f| *f < 0.0) {
                        NCBI_THROW!(CPssmEngineException, eInvalidInputData, "PSSM frequency ratios cannot have negative values");
                    }
                    // the matrix by columns, as the core has it
                    let mut columns: Vec<Vec<f64>> = (0..data.get_cols()).map(|c| (0..data.get_rows()).map(|r| data[(r, c)]).collect()).collect();
                    let mut freq_ratios: Vec<*mut f64> = columns.iter_mut().map(|c| c.as_mut_ptr()).collect();
                    check(psi_create_pssm_from_frequency_ratios(input.get_query().as_ptr(), input.get_query_length(), sbp, freq_ratios.as_mut_ptr(), input.get_impala_scale_factor(), pssm.as_ptr()))?;
                    (Self::x_psi_matrix2_asn1(&*pssm.get(), input.get_matrix_name(), None, None), input.get_query_for_pssm())
                }
                // x_CreatePssmFromCDD
                EInput::Cdd(input) => {
                    input.process()?;
                    s_validate(input.get_data().is_null(), input.get_options())?;
                    check(psi_create_pssm_from_cdd(input.get_data(), input.get_options(), sbp, input.get_diagnostics_request(), pssm.as_ptr(), diagnostics.as_ptr()))?;
                    (Self::x_psi_matrix2_asn1(&*pssm.get(), input.get_matrix_name(), input.get_options().as_ref(), diagnostics.get().as_ref()), input.get_query_for_pssm())
                }
            }
        };
        if let Some(query) = query {
            retval.pssm.query = Some(CSeq_entry::e_Seq(query.clone().into()));
        }
        Ok(retval)
    }

    /// Copies query sequence and adds protein sentinel bytes at the beginning and at the end of the
    /// sequence.
    unsafe fn x_guard_protein_query(query: &[u8]) -> Result<*mut u8, CException> {
        let retval: *mut u8 = malloc(query.len() + 2).cast();
        if retval.is_null() {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "Query with sentinels");
        }
        let sentinel = get_sentinel_byte(eBlastEncodingProtein)?;
        *retval = sentinel;
        *retval.add(query.len() + 1) = sentinel;
        core::ptr::copy_nonoverlapping(query.as_ptr(), retval.add(1), query.len());
        Ok(retval)
    }

    /// Initialiazes the core BlastQueryInfo structure for a single protein sequence.
    unsafe fn x_initialize_query_info(query_length: u32) -> Result<*mut BlastQueryInfo, CException> {
        let retval = blast_query_info_new(eBlastTypeBlastp, 1);
        if retval.is_null() {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "BlastQueryInfo");
        }
        (*(*retval).contexts).query_offset = 0;
        (*(*retval).contexts).query_length = query_length as i32;
        (*retval).max_length = query_length;
        Ok(retval)
    }

    /// Set the ungapped statistical parameters of the score block, which are used to compute the PSSM
    pub fn set_ungapped_statistical_params(&mut self, ancillary_data: &CBlastAncillaryData) {
        unsafe fn copy(to: *mut Blast_KarlinBlk, from: *const Blast_KarlinBlk) {
            (*to).lambda = (*from).lambda;
            (*to).k = (*from).k;
            (*to).log_k = (*to).k.ln();
            (*to).h = (*from).h;
        }
        unsafe {
            let sbp = &*self.m_ScoreBlk.get();
            if !ancillary_data.get_psi_ungapped_karlin_blk().is_null() {
                copy(*sbp.kbp_psi, ancillary_data.get_psi_ungapped_karlin_blk());
            }
            if !ancillary_data.get_psi_gapped_karlin_blk().is_null() {
                copy(*sbp.kbp_gap_psi, ancillary_data.get_psi_gapped_karlin_blk());
            }
        }
    }

    /// Initializes the BlastScoreBlk data member required to run the PSSM engine.
    fn x_initialize_score_block(query: &[u8], matrix_name: &CStr, gap_existence: i32, gap_extension: i32) -> Result<CBlastScoreBlk, CException> {
        const kProgramType: u32 = eBlastTypePsiBlast;
        unsafe {
            let opts = CBlastScoringOptions::default();
            if blast_scoring_options_new(kProgramType, opts.as_ptr()) != 0 {
                NCBI_THROW!(CBlastSystemException, eOutOfMemory, "BlastScoringOptions");
            }
            blast_scoring_options_set_matrix(opts.get(), matrix_name.as_ptr());
            (*opts.get()).gap_open = gap_existence;
            (*opts.get()).gap_extend = gap_extension;

            // Setup the sequence block structure, which owns the guarded query then
            let query_blk = CBLAST_SequenceBlk::default();
            if blast_seq_blk_new(query_blk.as_ptr()) != 0 {
                NCBI_THROW!(CBlastSystemException, eOutOfMemory, "BLAST_SequenceBlk");
            }
            let status = blast_seq_blk_set_sequence(query_blk.get(), Self::x_guard_protein_query(query)?, query.len() as i32);
            if status != 0 {
                // it should never get here
                ncbi_toolkit::corelib::ncbiexpt::abort();
            }

            // Setup the query info structure
            let query_info = CBlastQueryInfo::new(Self::x_initialize_query_info(query.len() as u32)?);

            let retval = CBlastScoreBlk::default();
            let errors = CBlast_Message::default();
            let msg: *mut *mut Blast_Message = errors.as_ptr();
            const kScaleFactor: f64 = 1.0;
            let status = blast_setup_score_blk_init(query_blk.get(), query_info.get(), opts.get(), kProgramType, retval.as_ptr(), kScaleFactor, msg, Some(blast_find_matrix_path));
            if status != 0 {
                if !errors.get().is_null() {
                    NCBI_THROW!(CBlastException, eCoreBlastError, s_message(&errors));
                }
                NCBI_THROW!(CBlastException, eCoreBlastError, "Unknown error when setting up BlastScoreBlk");
            }

            debug_assert!(!(*retval.get()).kbp_ideal.is_null());
            debug_assert!((*retval.get()).kbp == (*retval.get()).kbp_psi);
            debug_assert!((*retval.get()).kbp_gap == (*retval.get()).kbp_gap_psi);
            Ok(retval)
        }
    }

    /// Convert the PSIMatrix structure into a CPssmWithParameters object
    unsafe fn x_psi_matrix2_asn1(pssm: &PSIMatrix, matrix_name: &CStr, opts: Option<&PSIBlastOptions>, diagnostics: Option<&PSIDiagnosticsResponse>) -> CPssmWithParameters {
        let (nrows, ncols) = (pssm.nrows as usize, pssm.ncols as usize);
        /// All values by columns, as ByRow is false
        unsafe fn matrix<T: Copy, U>(data: *mut *mut T, ncols: usize, nrows: usize, convert: impl Fn(T) -> U) -> Vec<U> {
            (0..ncols).flat_map(|i| (0..nrows).map(move |j| *(*data.add(i)).add(j))).map(convert).collect()
        }
        unsafe fn vector<T: Copy, U>(data: *mut T, len: usize, convert: impl Fn(T) -> U) -> Option<Vec<U>> {
            if data.is_null() { None } else { Some((0..len).map(|i| convert(*data.add(i))).collect()) }
        }

        let mut retval = CPssmWithParameters::default();
        // Record the parameters; save the matrix name in all capital letters
        let params = retval.params.get_or_insert_default();
        params.rpsdbparams.get_or_insert_default().matrix_name = matrix_name.to_bytes().to_ascii_uppercase();
        if let Some(opts) = opts {
            params.pseudocount = Some(opts.pseudo_count);
        }

        let asn1_pssm = &mut retval.pssm;
        asn1_pssm.is_protein = Some(true);
        // number of rows is alphabet size
        asn1_pssm.num_rows = pssm.nrows as i32;
        // number of columns is query length
        asn1_pssm.num_columns = pssm.ncols as i32;
        asn1_pssm.by_row = Some(false); // this is the default

        asn1_pssm.set_lambda(pssm.lambda);
        asn1_pssm.set_kappa(pssm.kappa);
        asn1_pssm.set_h(pssm.h);
        asn1_pssm.set_lambda_ungapped(pssm.ung_lambda);
        asn1_pssm.set_kappa_ungapped(pssm.ung_kappa);
        asn1_pssm.set_h_ungapped(pssm.ung_h);
        let final_data = asn1_pssm.final_data.get_or_insert_default();
        final_data.scores = matrix(pssm.pssm, ncols, nrows, |x| x);
        if let Some(opts) = opts
            && opts.impala_scaling_factor != kPSSM_NoImpalaScaling
        {
            final_data.scaling_factor = Some(opts.impala_scaling_factor as i32);
        }

        let Some(diagnostics) = diagnostics else {
            return retval;
        };
        debug_assert!(pssm.nrows == diagnostics.alphabet_size);
        debug_assert!(pssm.ncols == diagnostics.query_length);

        let intermediate = CPssmIntermediateData {
            information_content: vector(diagnostics.information_content, ncols, |x| x),
            res_freqs_per_pos: if diagnostics.residue_freqs.is_null() { None } else { Some(matrix(diagnostics.residue_freqs, ncols, nrows, |x| x as i32)) },
            weighted_res_freqs_per_pos: if diagnostics.weighted_residue_freqs.is_null() { None } else { Some(matrix(diagnostics.weighted_residue_freqs, ncols, nrows, |x| x)) },
            freq_ratios: if diagnostics.frequency_ratios.is_null() { vec![] } else { matrix(diagnostics.frequency_ratios, ncols, nrows, |x| x) },
            gapless_column_weights: vector(diagnostics.gapless_column_weights, ncols, |x| x),
            sigma: vector(diagnostics.sigma, ncols, |x| x),
            interval_sizes: vector(diagnostics.interval_sizes, ncols, |x| x as i32),
            num_matching_seqs: vector(diagnostics.num_matching_seqs, ncols, |x| x as i32),
            num_indept_obsr: vector(diagnostics.independent_observations, ncols, |x| x),
        };
        if intermediate != CPssmIntermediateData::default() {
            asn1_pssm.intermediate_data = Some(intermediate);
        }
        retval
    }
}
