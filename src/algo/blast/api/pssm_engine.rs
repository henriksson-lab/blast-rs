//! algo/blast/api/pssm_engine: C++ API for the PSI-BLAST PSSM engine.
//!
//! `CScorematPssmConverter`, whose functions are in psiblast_aux_priv.cpp, is in psiblast_aux_priv.rs.
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_query_info_new};
use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use super::blast_exception::{CBlastException, CBlastSystemException};
use super::blast_results::CBlastAncillaryData;
use super::blast_setup::{blast_find_matrix_path, get_sentinel_byte};
use super::cdd_pssm_input::IPssmInputCdd;
use super::core_own::TAutoUint1Ptr;
use super::pssm_input::*;
use crate::algo::blast::core::blast_stat::BlastScoreBlk;
use crate::algo::blast::api::core_ref::CCoreMut;
use crate::algo::blast::composition_adjustment::nlm_linear_algebra::Nlm_DenseMatrix;
use crate::algo::blast::core::blast_message::Blast_Message;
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
    m_ScoreBlk: Box<BlastScoreBlk>,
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

/// The message of `errors`
fn s_message(errors: &[Blast_Message]) -> string {
    errors.first().map_or(string::new(), |m| m.message.to_bytes().to_vec())
}

fn s_validate(no_data: bool, options: Option<&PSIBlastOptions>) -> Result<(), CException> {
    if no_data {
        NCBI_THROW!(CPssmEngineException, eNullInputData, "IPssmInputData returns NULL multiple sequence alignment");
    }
    let mut errors = vec![];
    // Safety: it reads the options, and says if they are null
    if psi_blast_options_validate(options, Some(&mut errors)) != 0 {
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
        let sbp: *mut BlastScoreBlk = &raw mut *self.m_ScoreBlk;
        fn check<T>(pssm: Result<T, i32>) -> Result<T, CException> {
            match pssm {
                Ok(pssm) => Ok(pssm),
                Err(status) => NCBI_THROW!(CBlastException, eCoreBlastError, CPssmEngine::x_error_code_to_string(status)),
            }
        }
        let (mut retval, query) = match &mut self.m_PssmInput {
            // x_CreatePssmFromMsa
            EInput::Data(input) => {
                input.process()?;
                s_validate(input.get_data().is_none(), input.get_options())?;
                let (data, options) = (deref(input.get_data())?, deref(input.get_options())?);
                // Safety: the score block was made for the query of the input
                let (pssm, diagnostics) = check(unsafe { psi_create_pssm_with_diagnostics(data, options, &mut *sbp, input.get_diagnostics_request()) })?;
                (Self::x_psi_matrix2_asn1(pssm, input.get_matrix_name(), Some(options), diagnostics), input.get_query_for_pssm())
            }
            // x_CreatePssmFromFreqRatios
            EInput::FreqRatios(input) => {
                input.process()?;
                let data = input.get_data();
                if data.get_data().iter().any(|f| *f < 0.0) {
                    NCBI_THROW!(CPssmEngineException, eInvalidInputData, "PSSM frequency ratios cannot have negative values");
                }
                // the matrix by columns, as the core has it
                let mut freq_ratios = Nlm_DenseMatrix::new(data.get_cols() as i32, data.get_rows() as i32);
                for (c, column) in freq_ratios.rows_mut().into_iter().enumerate() {
                    for (r, ratio) in column.iter_mut().enumerate() {
                        *ratio = data[(r, c)];
                    }
                }
                // Safety: the score block was made for the query of the input
                let pssm = check(unsafe { psi_create_pssm_from_frequency_ratios(input.get_query(), &mut *sbp, &freq_ratios, input.get_impala_scale_factor()) })?;
                (Self::x_psi_matrix2_asn1(pssm, input.get_matrix_name(), None, None), input.get_query_for_pssm())
            }
            // x_CreatePssmFromCDD
            EInput::Cdd(input) => {
                input.process()?;
                let data = input.get_data();
                s_validate(data.is_none(), input.get_options())?;
                let (data, options) = (deref(data)?, deref(input.get_options())?);
                // Safety: the score block was made for the query of the input
                let (pssm, diagnostics) = check(unsafe { psi_create_pssm_from_cdd(&data, options, &mut *sbp, input.get_diagnostics_request()) })?;
                (Self::x_psi_matrix2_asn1(pssm, input.get_matrix_name(), Some(options), diagnostics), input.get_query_for_pssm())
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
        let Some(mut retval) = TAutoUint1Ptr::zeroed(query.len() + 2) else {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "Query with sentinels");
        };
        let sentinel = get_sentinel_byte(eBlastEncodingProtein)?;
        retval[0] = sentinel;
        retval[query.len() + 1] = sentinel;
        retval[1..=query.len()].copy_from_slice(query);
        Ok(retval)
    }

    /// Initialiazes the core BlastQueryInfo structure for a single protein sequence.
    fn x_initialize_query_info(query_length: u32) -> Result<Box<BlastQueryInfo>, CException> {
        let Some(mut retval) = blast_query_info_new(eBlastTypeBlastp, 1) else {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "BlastQueryInfo");
        };
        let mut query_info = CCoreMut::from(&mut *retval);
        query_info.contexts_mut()[0].query_offset = 0;
        query_info.contexts_mut()[0].query_length = query_length as i32;
        let min_length = query_info.min_length;
        query_info.set_lengths(query_length, min_length);
        Ok(retval)
    }

    /// Set the ungapped statistical parameters of the score block, which are used to compute the PSSM
    pub fn set_ungapped_statistical_params(&mut self, ancillary_data: &CBlastAncillaryData) {
        // Safety: the core made it
        let mut sbp = unsafe { CCoreMut::new(&raw mut *self.m_ScoreBlk) }.expect("not null");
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
    fn x_initialize_score_block(query: &[u8], matrix_name: &CStr, gap_existence: i32, gap_extension: i32) -> Result<Box<BlastScoreBlk>, CException> {
        const kProgramType: u32 = eBlastTypePsiBlast;
        let mut opts = None;
        if blast_scoring_options_new(kProgramType, &mut opts) != 0 {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "BlastScoringOptions");
        }
        let mut opts = opts.unwrap_or_default();
        blast_scoring_options_set_matrix(&mut opts, Some(matrix_name.into()));
        opts.gap_open = gap_existence;
        opts.gap_extend = gap_extension;

        // Setup the sequence block structure, which owns the guarded query then
        let Some(mut query_blk) = BLAST_SequenceBlk::with_nothing() else {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "BLAST_SequenceBlk");
        };
        query_blk.set_sequence(Self::x_guard_protein_query(query)?, query.len() as i32);

        // Setup the query info structure
        let mut query_info = Self::x_initialize_query_info(query.len() as u32)?;

        let mut retval = None;
        let mut errors = vec![];
        const kScaleFactor: f64 = 1.0;
        // Safety: the structures were made above
        let status = unsafe { blast_setup_score_blk_init(Some(&query_blk), &mut query_info, &*opts, kProgramType, &mut retval, kScaleFactor, &mut errors, Some(blast_find_matrix_path)) };
        if status != 0 {
            if !errors.is_empty() {
                NCBI_THROW!(CBlastException, eCoreBlastError, s_message(&errors));
            }
            NCBI_THROW!(CBlastException, eCoreBlastError, "Unknown error when setting up BlastScoreBlk");
        }

        Ok(retval.expect("the core made the structure"))
    }

    /// Convert the PSIMatrix structure into a CPssmWithParameters object
    fn x_psi_matrix2_asn1(pssm: PSIMatrix, matrix_name: &CStr, opts: Option<&PSIBlastOptions>, diagnostics: Option<PSIDiagnosticsResponse>) -> CPssmWithParameters {
        /// All values by columns, as ByRow is false
        fn matrix<T: Copy + Default, U>(data: Option<Nlm_DenseMatrix<T>>, convert: impl Fn(T) -> U) -> Option<Vec<U>> {
            data.map(|data| data.data().iter().map(|x| convert(*x)).collect())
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
        final_data.scores = pssm.pssm.data().to_vec();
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
            information_content: diagnostics.information_content,
            res_freqs_per_pos: matrix(diagnostics.residue_freqs, |x| x as i32),
            weighted_res_freqs_per_pos: matrix(diagnostics.weighted_residue_freqs, |x| x),
            freq_ratios: matrix(diagnostics.frequency_ratios, |x| x).unwrap_or_default(),
            gapless_column_weights: diagnostics.gapless_column_weights,
            sigma: diagnostics.sigma,
            interval_sizes: diagnostics.interval_sizes.map(|data| data.into_iter().map(|x| x as i32).collect()),
            num_matching_seqs: diagnostics.num_matching_seqs.map(|data| data.into_iter().map(|x| x as i32).collect()),
            num_indept_obsr: diagnostics.independent_observations,
        };
        if intermediate != CPssmIntermediateData::default() {
            asn1_pssm.intermediate_data = Some(intermediate);
        }
        retval
    }
}
