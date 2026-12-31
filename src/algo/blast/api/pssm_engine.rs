//! algo/blast/api/pssm_engine: C++ API for the PSI-BLAST PSSM engine.
//!
//! `CScorematPssmConverter`, whose functions are in psiblast_aux_priv.cpp, is in psiblast_aux_priv.rs.
use super::blast_aux::*;
use super::blast_exception::{CBlastException, CBlastSystemException};
use super::blast_results::CBlastAncillaryData;
use super::blast_setup::{blast_find_matrix_path, get_sentinel_byte};
use super::cdd_pssm_input::IPssmInputCdd;
use super::core_own::TAutoUint1Ptr;
use super::core_ref::*;
use super::pssm_input::*;
use crate::algo::blast::core::blast_encoding::eBlastEncodingProtein;
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_program::{eBlastTypeBlastp, eBlastTypePsiBlast};
use crate::algo::blast::core::blast_psi::*;
use crate::algo::blast::core::blast_psi_priv::*;
use crate::algo::blast::core::blast_setup::blast_setup_score_blk_init;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::scoremat::*;
use ncbi_toolkit::objects::seqset::CSeq_entry;
use ncbi_toolkit::{NCBI_THROW, STR};
use core::ffi::CStr;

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
fn s_check_against_null_data(pssm_input_msa: &dyn IPssmInputData) -> Result<(), CException> {
    if pssm_input_msa.get_options().is_none() {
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

fn s_ptr<T>(p: Option<&T>) -> *const T {
    p.map_or(core::ptr::null(), |p| p)
}

/// The message of `errors`
fn s_message(errors: &CBlast_Message) -> string {
    errors.view().map_or(string::new(), |m| m.text().to_vec())
}

fn s_validate(no_data: bool, options: Option<&PSIBlastOptions>) -> Result<(), CException> {
    if no_data {
        NCBI_THROW!(CPssmEngineException, eNullInputData, "IPssmInputData returns NULL multiple sequence alignment");
    }
    let errors = CBlast_Message::default();
    // Safety: it reads the options, and says if they are null
    if unsafe { psi_blast_options_validate(s_ptr(options), errors.as_ptr()) } != 0 {
        NCBI_THROW!(CBlastException, eInvalidOptions, STR!("IPssmInputData returns invalid PSIBlastOptions: ", s_message(&errors)));
    }
    Ok(())
}

impl<'a> CPssmEngine<'a> {
    /// Constructor to configure the PSSM engine with a PSSM input data strategy object
    pub fn from_data(input: &'a mut dyn IPssmInputData) -> Result<Self, CException> {
        s_check_against_null_data(input)?;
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
        // Safety: the inputs have valid structures after `process()`
        let (mut retval, query) = unsafe {
            match &mut self.m_PssmInput {
                // x_CreatePssmFromMsa
                EInput::Data(input) => {
                    input.process()?;
                    s_validate(input.get_data().is_none(), input.get_options())?;
                    check(psi_create_pssm_with_diagnostics(s_ptr(input.get_data()), s_ptr(input.get_options()), sbp, s_ptr(input.get_diagnostics_request()), pssm.as_ptr(), diagnostics.as_ptr()))?;
                    (Self::x_psi_matrix2_asn1(deref(pssm.view())?, input.get_matrix_name(), input.get_options(), diagnostics.view()), input.get_query_for_pssm())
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
                    (Self::x_psi_matrix2_asn1(deref(pssm.view())?, input.get_matrix_name(), None, None), input.get_query_for_pssm())
                }
                // x_CreatePssmFromCDD
                EInput::Cdd(input) => {
                    input.process()?;
                    s_validate(input.get_data().is_none(), input.get_options())?;
                    check(psi_create_pssm_from_cdd(s_ptr(input.get_data()), s_ptr(input.get_options()), sbp, s_ptr(input.get_diagnostics_request()), pssm.as_ptr(), diagnostics.as_ptr()))?;
                    (Self::x_psi_matrix2_asn1(deref(pssm.view())?, input.get_matrix_name(), input.get_options(), diagnostics.view()), input.get_query_for_pssm())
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
    fn x_guard_protein_query(query: &[u8]) -> Result<TAutoUint1Ptr, CException> {
        let Some(mut retval) = TAutoUint1Ptr::new(query.len() + 2) else {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "Query with sentinels");
        };
        let sentinel = get_sentinel_byte(eBlastEncodingProtein)?;
        retval[0] = sentinel;
        retval[query.len() + 1] = sentinel;
        retval[1..=query.len()].copy_from_slice(query);
        Ok(retval)
    }

    /// Initialiazes the core BlastQueryInfo structure for a single protein sequence.
    fn x_initialize_query_info(query_length: u32) -> Result<CBlastQueryInfo, CException> {
        let Some(mut retval) = CBlastQueryInfo::with_queries(eBlastTypeBlastp, 1) else {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "BlastQueryInfo");
        };
        let mut query_info = deref(retval.view_mut())?;
        query_info.contexts_mut()[0].query_offset = 0;
        query_info.contexts_mut()[0].query_length = query_length as i32;
        let min_length = query_info.min_length;
        query_info.set_lengths(query_length, min_length);
        Ok(retval)
    }

    /// Set the ungapped statistical parameters of the score block, which are used to compute the PSSM
    pub fn set_ungapped_statistical_params(&mut self, ancillary_data: &CBlastAncillaryData) {
        let Some(mut sbp) = self.m_ScoreBlk.view_mut() else {
            return;
        };
        let from = [ancillary_data.get_psi_ungapped_karlin_blk(), ancillary_data.get_psi_gapped_karlin_blk()];
        for (to, from) in sbp.psi_karlin_blks_mut().into_iter().zip(from) {
            if let (Some(to), Some(from)) = (to, from) {
                to.lambda = from.lambda;
                to.k = from.k;
                to.log_k = to.k.ln();
                to.h = from.h;
            }
        }
    }

    /// Initializes the BlastScoreBlk data member required to run the PSSM engine.
    fn x_initialize_score_block(query: &[u8], matrix_name: &CStr, gap_existence: i32, gap_extension: i32) -> Result<CBlastScoreBlk, CException> {
        const kProgramType: u32 = eBlastTypePsiBlast;
        // Safety: the options are only used here
        let opts = unsafe {
            let opts = CBlastScoringOptions::default();
            if blast_scoring_options_new(kProgramType, opts.as_ptr()) != 0 {
                NCBI_THROW!(CBlastSystemException, eOutOfMemory, "BlastScoringOptions");
            }
            blast_scoring_options_set_matrix(opts.get(), matrix_name.as_ptr());
            (*opts.get()).gap_open = gap_existence;
            (*opts.get()).gap_extend = gap_extension;

            opts
        };

        // Setup the sequence block structure, which owns the guarded query then
        let Some(mut query_blk) = CBLAST_SequenceBlk::with_nothing() else {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "BLAST_SequenceBlk");
        };
        query_blk.set_sequence(Self::x_guard_protein_query(query)?, query.len() as i32);

        // Setup the query info structure
        let query_info = Self::x_initialize_query_info(query.len() as u32)?;

        let retval = CBlastScoreBlk::default();
        let errors = CBlast_Message::default();
        const kScaleFactor: f64 = 1.0;
        // Safety: the structures were made above
        let status = unsafe { blast_setup_score_blk_init(query_blk.get(), query_info.get(), opts.get(), kProgramType, retval.as_ptr(), kScaleFactor, errors.as_ptr(), Some(blast_find_matrix_path)) };
        if status != 0 {
            if !errors.get().is_null() {
                NCBI_THROW!(CBlastException, eCoreBlastError, s_message(&errors));
            }
            NCBI_THROW!(CBlastException, eCoreBlastError, "Unknown error when setting up BlastScoreBlk");
        }

        Ok(retval)
    }

    /// Convert the PSIMatrix structure into a CPssmWithParameters object
    fn x_psi_matrix2_asn1(pssm: CCoreRef<PSIMatrix>, matrix_name: &CStr, opts: Option<&PSIBlastOptions>, diagnostics: Option<CCoreRef<PSIDiagnosticsResponse>>) -> CPssmWithParameters {
        /// All values by columns, as ByRow is false
        fn matrix<T: Copy, U>(data: Option<Vec<&[T]>>, convert: impl Fn(T) -> U) -> Option<Vec<U>> {
            data.map(|data| data.into_iter().flatten().map(|x| convert(*x)).collect())
        }
        fn vector<T: Copy, U>(data: Option<&[T]>, convert: impl Fn(T) -> U) -> Option<Vec<U>> {
            data.map(|data| data.iter().map(|x| convert(*x)).collect())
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
        final_data.scores = matrix(pssm.columns(), |x| x).unwrap_or_default();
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
            information_content: vector(diagnostics.information_content(), |x| x),
            res_freqs_per_pos: matrix(diagnostics.residue_freqs(), |x| x as i32),
            weighted_res_freqs_per_pos: matrix(diagnostics.weighted_residue_freqs(), |x| x),
            freq_ratios: matrix(diagnostics.frequency_ratios(), |x| x).unwrap_or_default(),
            gapless_column_weights: vector(diagnostics.gapless_column_weights(), |x| x),
            sigma: vector(diagnostics.sigma(), |x| x),
            interval_sizes: vector(diagnostics.interval_sizes(), |x| x as i32),
            num_matching_seqs: vector(diagnostics.num_matching_seqs(), |x| x as i32),
            num_indept_obsr: vector(diagnostics.independent_observations(), |x| x),
        };
        if intermediate != CPssmIntermediateData::default() {
            asn1_pssm.intermediate_data = Some(intermediate);
        }
        retval
    }
}
