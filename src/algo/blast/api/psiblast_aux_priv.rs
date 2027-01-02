//! algo/blast/api/psiblast_aux_priv: auxiliary functions for PSI-BLAST, and `CScorematPssmConverter`.
use super::blast_exception::CBlastException;
use super::blast_options::CBlastOptions;
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_types::*;
use super::core_ref::*;
use super::objmgrfree_query_data::CObjMgrFree_QueryFactory;
use super::psi_pssm_input::CPsiBlastInputFreqRatios;
use super::psiblast_iteration::TSeqIds;
use super::pssm_engine::CPssmEngine;
use super::query_data::IQueryFactory;
use crate::algo::blast::composition_adjustment::composition_constants::{eCompositionBasedStats, eNoCompositionBasedStats};
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::blast_message::eBlastSevWarning;
use crate::algo::blast::core::blast_options::BLAST_EXPECT_VALUE;
use crate::algo::blast::core::blast_psi_priv::kEpsilon;
use crate::algo::blast::core::blast_stat::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::general::CObject_id;
use ncbi_toolkit::objects::scoremat::*;
use ncbi_toolkit::objects::seq::seq_id_handle::CSeq_id_Handle;
use ncbi_toolkit::objects::seqalign::*;
use ncbi_toolkit::objects::seqset::CSeq_entry;
use ncbi_toolkit::util::format_guess::{CFormatGuess, ESTStrictness, ESequenceType};
use ncbi_toolkit::util::math::matrix::CNcbiMatrix;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::sync::Arc;

/// Setup CORE BLAST score block structure with data from the scoremat PSSM.
pub fn psi_blast_setup_score_block(mut score_blk: CCoreMut<BlastScoreBlk>, pssm: &CPssmWithParameters, messages: &mut TSearchMessages, options: &CBlastOptions) -> Result<(), CException> {
    if score_blk.protein_alphabet == 0 {
        NCBI_THROW!(CBlastException, eInvalidArgument, "BlastScoreBlk is not configured for a protein alphabet");
    }
    let asn1_pssm = &pssm.pssm;
    let kbp_std = *deref(score_blk.as_ref().karlin_blk(EKarlinBlk::eStd, 0))?;
    let kbp_gap_std = *deref(score_blk.as_ref().karlin_blk(EKarlinBlk::eGapStd, 0))?;
    let [kbp_psi, kbp_gap_psi] = score_blk.psi_karlin_blks_mut();
    let (kbp_psi, kbp_gap_psi) = (deref(kbp_psi)?, deref(kbp_gap_psi)?);

    // Assign the ungapped Karlin-Altschul block
    if asn1_pssm.get_lambda_ungapped() != CPssm::kInvalidStat {
        kbp_psi.lambda = asn1_pssm.get_lambda_ungapped();
    } else if kbp_std.lambda > 0.0 {
        kbp_psi.lambda = kbp_std.lambda;
    }
    if asn1_pssm.get_kappa_ungapped() != CPssm::kInvalidStat {
        kbp_psi.k = asn1_pssm.get_kappa_ungapped();
    } else if kbp_std.k > 0.0 {
        kbp_psi.k = kbp_std.k;
    }
    kbp_psi.log_k = kbp_psi.k.ln();
    if asn1_pssm.get_h_ungapped() != CPssm::kInvalidStat {
        kbp_psi.h = asn1_pssm.get_h_ungapped();
    } else if kbp_std.k > 0.0 {
        kbp_psi.h = kbp_std.h;
    }

    // Assign the gapped Karlin-Altschul block
    if asn1_pssm.get_lambda() != CPssm::kInvalidStat {
        kbp_gap_psi.lambda = asn1_pssm.get_lambda();
    } else if kbp_gap_std.lambda > 0.0 {
        kbp_gap_psi.lambda = kbp_gap_std.lambda;
    }
    if asn1_pssm.get_kappa() != CPssm::kInvalidStat {
        kbp_gap_psi.k = asn1_pssm.get_kappa();
    } else if kbp_gap_std.k > 0.0 {
        kbp_gap_psi.k = kbp_gap_std.k;
    }
    kbp_gap_psi.log_k = kbp_gap_psi.k.ln();
    if asn1_pssm.get_h() != CPssm::kInvalidStat {
        kbp_gap_psi.h = asn1_pssm.get_h();
    } else if kbp_gap_std.h > 0.0 {
        kbp_gap_psi.h = kbp_gap_std.h;
    }

    // Assign the matrix scores/frequency ratios
    let kQueryLength = asn1_pssm.num_columns as usize;
    let (mut psi_scores, mut psi_freq_ratios) = deref(score_blk.make_psi_matrix(kQueryLength))?;

    // Get the scores
    let mut missing_scores = false;
    match CScorematPssmConverter::get_scores(pssm) {
        Ok(scores) => {
            for c in 0..scores.get_cols() {
                for r in 0..scores.get_rows() {
                    psi_scores[c][r] = scores[(r, c)];
                }
            }
        }
        Err(e) if e.class == "runtime_error" => missing_scores = true,
        Err(e) => return Err(e),
    }

    // Get the frequency ratios
    let mut missing_freq_ratios = false;
    // are all of the frequency ratios zeros? if so, issue a warning
    let mut freq_ratios_all_zeros = true;
    match CScorematPssmConverter::get_freq_ratios(pssm) {
        Ok(freq_ratios) => {
            for c in 0..freq_ratios.get_cols() {
                for r in 0..freq_ratios.get_rows() {
                    psi_freq_ratios[c][r] = freq_ratios[(r, c)];
                    if freq_ratios[(r, c)] > kEpsilon {
                        freq_ratios_all_zeros = false;
                    }
                }
            }
        }
        Err(e) if e.class == "runtime_error" => missing_freq_ratios = true,
        Err(e) => return Err(e),
    }

    if missing_scores && missing_freq_ratios {
        NCBI_THROW!(CBlastException, eInvalidArgument, "Missing scores and frequency ratios in PSSM");
    }

    let mut warn = |text| {
        // PSI-BLAST only works with one query
        debug_assert!(messages.len() == 1);
        messages[0].push(Arc::new(CSearchMessage::new(eBlastSevWarning, 0, text)));
    };
    if options.get_program() != eDeltaBlast && options.get_composition_based_stats() != eNoCompositionBasedStats && freq_ratios_all_zeros {
        let matrix_name = options.get_matrix_name().map_or(vec![], |m| m.to_bytes().to_vec());
        warn(STR!("Frequency ratios for PSSM are all zeros, frequency ratios for ", matrix_name, " will be used during traceback in composition based statistics"));
    }

    if options.get_composition_based_stats() > eCompositionBasedStats {
        // ugly, but necessary
        options.set_composition_based_stats(eCompositionBasedStats)?;
        warn(STR!("Composition-based score adjustment conditioned on sequence properties and unconditional composition-based score adjustment is not supported with PSSMs, resetting to default value of standard composition-based statistics"));
    }
    Ok(())
}

/// Wrapper class to convert the PssmWithParameters ASN.1 object to other formats
pub struct CScorematPssmConverter;

/// Convert a list of values into a CNcbiMatrix
fn convert2_matrix<T: Copy>(source: &[T], pssm: &CPssm, val: T) -> CNcbiMatrix<T> {
    let (num_rows, num_columns) = (pssm.num_rows as usize, pssm.num_columns as usize);
    debug_assert!(source.len() == num_rows * num_columns);
    let mut dest = CNcbiMatrix::new(BLASTAA_SIZE as usize, num_columns, val);
    let mut itr = source.iter().copied();
    // The original reads past the end of a list that is too short. Here the rest keeps its first value.
    if pssm.get_by_row() {
        for r in 0..num_rows {
            for c in 0..num_columns {
                dest[(r, c)] = itr.next().unwrap_or(val);
            }
        }
    } else {
        for c in 0..num_columns {
            for r in 0..num_rows {
                dest[(r, c)] = itr.next().unwrap_or(val);
            }
        }
    }
    dest
}

fn s_runtime_error<T>(line: u32, msg: &str) -> Result<T, CException> {
    Err(CException::new(file!(), line, "runtime_error", 0, msg.into()))
}

impl CScorematPssmConverter {
    /// Returns matrix of BLASTAA_SIZE by query size (dimensions are opposite of what is stored in the
    /// BlastScoreBlk) containing scores. Throws std::runtime_error if scores are not available
    pub fn get_scores(pssm_asn: &CPssmWithParameters) -> Result<CNcbiMatrix<i32>, CException> {
        match &pssm_asn.pssm.final_data {
            Some(data) if !data.scores.is_empty() => Ok(convert2_matrix(&data.scores, &pssm_asn.pssm, BLAST_SCORE_MIN)),
            _ => s_runtime_error(line!(), "Cannot obtain scores from ASN.1 PSSM"),
        }
    }

    /// Returns matrix of BLASTAA_SIZE by query size containing frequency ratios. Throws std::runtime_error
    /// if frequency ratios are not available
    pub fn get_freq_ratios(pssm_asn: &CPssmWithParameters) -> Result<CNcbiMatrix<f64>, CException> {
        match &pssm_asn.pssm.intermediate_data {
            Some(data) if !data.freq_ratios.is_empty() => Ok(convert2_matrix(&data.freq_ratios, &pssm_asn.pssm, 0.0)),
            _ => s_runtime_error(line!(), "Cannot obtain frequency ratios from ASN.1 PSSM"),
        }
    }

    /// Returns matrix of BLASTAA_SIZE by query size containing the residue frequencies per position of the
    /// query, if there are any
    pub fn get_residue_frequencies(pssm_asn: &CPssmWithParameters) -> Option<CNcbiMatrix<i32>> {
        let freqs = pssm_asn.pssm.intermediate_data.as_ref()?.res_freqs_per_pos.as_ref()?;
        if freqs.is_empty() { None } else { Some(convert2_matrix(freqs, &pssm_asn.pssm, 0)) }
    }

    /// Returns matrix of BLASTAA_SIZE by query size containing the weighted residue frequencies per
    /// position of the query, if there are any
    pub fn get_weighted_residue_frequencies(pssm_asn: &CPssmWithParameters) -> Option<CNcbiMatrix<f64>> {
        let freqs = pssm_asn.pssm.intermediate_data.as_ref()?.weighted_res_freqs_per_pos.as_ref()?;
        if freqs.is_empty() { None } else { Some(convert2_matrix(freqs, &pssm_asn.pssm, 0.0)) }
    }

    /// Retrieve the information content if available, otherwise returns an empty vector
    pub fn get_information_content(pssm_asn: &CPssmWithParameters) -> Vec<f64> {
        Self::x_intermediate(pssm_asn, |data| data.information_content.as_ref())
    }

    /// Retrieve the gapless column weights if available, otherwise returns an empty vector
    pub fn get_gapless_column_weights(pssm_asn: &CPssmWithParameters) -> Vec<f64> {
        Self::x_intermediate(pssm_asn, |data| data.gapless_column_weights.as_ref())
    }

    /// Retrieve the effective observations, if available, otherwise returns an empty vector
    pub fn get_sigma(pssm_asn: &CPssmWithParameters) -> Vec<f64> {
        Self::x_intermediate(pssm_asn, |data| data.sigma.as_ref())
    }

    /// Data used in sequence weights computation
    pub fn get_interval_sizes(pssm_asn: &CPssmWithParameters) -> Vec<i32> {
        Self::x_intermediate(pssm_asn, |data| data.interval_sizes.as_ref())
    }

    /// Gets the number of matching sequences per position of the PSSM
    pub fn get_num_matching_seqs(pssm_asn: &CPssmWithParameters) -> Vec<i32> {
        Self::x_intermediate(pssm_asn, |data| data.num_matching_seqs.as_ref())
    }

    fn x_intermediate<T: Clone>(pssm_asn: &CPssmWithParameters, field: impl Fn(&CPssmIntermediateData) -> Option<&Vec<T>>) -> Vec<T> {
        pssm_asn.pssm.intermediate_data.as_ref().and_then(field).cloned().unwrap_or_default()
    }
}

/// Even though the query sequence and the matrix gap costs are not a product of the PSSM engine, some
/// blast services need them in the resulting PSSM object, so set those fields of it.
pub fn psi_blast_add_ancillary_pssm_data(pssm: &mut CPssmWithParameters, gap_open: i32, gap_extend: i32) {
    let rpsdbparams = pssm.params.get_or_insert_default().rpsdbparams.get_or_insert_default();
    rpsdbparams.gap_open = Some(gap_open);
    rpsdbparams.gap_extend = Some(gap_extend);
}

/// Adjusts the number of rows of the matrix of frequency ratios to match those of the score matrix
/// (BLASTAA_SIZE), as PSSMs of older versions have fewer
fn s_adjust_frequency_ratios_matrix_to_match_score_matrix(pssm: &mut CPssmWithParameters) {
    let pssm = &mut pssm.pssm;
    let kSize = BLASTAA_SIZE as usize;
    let (num_rows, num_columns) = (pssm.num_rows as usize, pssm.num_columns as usize);
    debug_assert!(num_rows < kSize);
    let by_row = pssm.get_by_row();
    let freq_ratios = &mut pssm.intermediate_data.get_or_insert_default().freq_ratios;
    if by_row {
        freq_ratios.resize(num_columns * kSize, 0.0);
    } else {
        *freq_ratios = freq_ratios.chunks(num_rows).flat_map(|column| column.iter().copied().chain(std::iter::repeat_n(0.0, kSize - num_rows))).collect();
    }
    pssm.num_rows = BLASTAA_SIZE;
}

/// Given a PSSM with frequency ratios and options, invoke the PSSM engine to compute the scores.
pub fn psi_blast_compute_pssm_scores(pssm: &mut CPssmWithParameters, opts: &Arc<CBlastOptions>) -> Result<(), CException> {
    let Some(CSeq_entry::e_Seq(query)) = pssm.get_query() else {
        NCBI_THROW!(CBlastException, eInvalidArgument, "Query sequence in ASN.1 PSSM is not a single Bioseq");
    };
    // the query as the core has it, without sentinels
    let seq_fetcher = CObjMgrFree_QueryFactory::from_bioseq(query);
    let query_data = seq_fetcher.make_local_query_data(opts)?;
    let query_blk = query_data.get_sequence_blk()?;
    let query = CCoreRef::from(&*query_blk).residues();
    debug_assert!(query_data.get_seq_length(0)? == query.len());
    debug_assert!(query.len() == pssm.pssm.num_columns as usize);
    let freq_ratios = CScorematPssmConverter::get_freq_ratios(pssm)?;

    let mut pssm_engine_input = CPsiBlastInputFreqRatios::new(query, freq_ratios, opts.get_matrix_name().as_deref(), 0, 0, 0.0);
    let pssm_with_scores = CPssmEngine::from_freq_ratios(&mut pssm_engine_input)?.run()?;

    if pssm.pssm.num_rows != pssm_with_scores.pssm.num_rows {
        debug_assert!(pssm_with_scores.pssm.num_rows == BLASTAA_SIZE);
        s_adjust_frequency_ratios_matrix_to_match_score_matrix(pssm);
    }
    let from = deref(pssm_with_scores.pssm.final_data)?;
    let to = pssm.pssm.final_data.get_or_insert_default();
    to.scores = from.scores;
    to.lambda = from.lambda;
    to.kappa = from.kappa;
    to.h = from.h;
    psi_blast_add_ancillary_pssm_data(pssm, opts.get_gap_opening_cost(), opts.get_gap_extension_cost());
    Ok(())
}

/// Returns the evalue from this score object
fn s_get_evalue(score: &CScore) -> f64 {
    match (&score.id, &score.value) {
        (Some(CObject_id::e_Str(score_type)), CScore_C_Value::e_Real(value)) if score_type == b"e_value" || score_type == b"sum_e" => *value,
        _ => f64::MAX,
    }
}

/// Returns the bit_score from this score object
fn s_get_bit_score(score: &CScore) -> f64 {
    match (&score.id, &score.value) {
        (Some(CObject_id::e_Str(score_type)), CScore_C_Value::e_Real(value)) if score_type == b"bit_score" => *value,
        _ => BLAST_EXPECT_VALUE,
    }
}

/// Returns the lowest score from the list of scores in CDense_seg::TScores, and the highest bit score
pub fn get_lowest_evalue(scores: &[CScore], bit_score: Option<&mut f64>) -> f64 {
    if let Some(bit_score) = bit_score {
        *bit_score = scores.iter().map(s_get_bit_score).fold(BLAST_EXPECT_VALUE, |best, tmp| if tmp > best { tmp } else { best });
    }
    scores.iter().map(s_get_evalue).fold(BLAST_EXPECT_VALUE, |best, tmp| if tmp < best { tmp } else { best })
}

/// Functor to determine which sequence identifiers have hits with an e-value below the threshold
pub struct CPsiBlastAlignmentProcessor;

impl CPsiBlastAlignmentProcessor {
    /// `operator()`: extract all sequence identifiers which are below the threshold
    pub fn run(alignments: &CSeq_align_set, evalue_inclusion_threshold: f64) -> Result<TSeqIds, CException> {
        let mut output = TSeqIds::new();
        for hsp in alignments.iter() {
            // Note: Std-seg can be converted to Denseg, will need conversion from Dendiag to Denseg too
            let e = get_lowest_evalue(hsp.score.as_deref().unwrap_or(&[]), None);
            if e < evalue_inclusion_threshold {
                output.insert(CSeq_id_Handle::get_handle(hsp.get_seq_id(1)?));
            }
        }
        Ok(output)
    }
}

/// Auxiliary class to retrieve sequence identifiers and validate input for PSI-BLAST
pub struct CPsiBlastValidate;

/// `CPsiBlastValidate::EQueryFactoryType`: Enumeration to specify the different uses of the query factory
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EQueryFactoryType {
    eQFT_Query,
    eQFT_Subject,
}

impl CPsiBlastValidate {
    /// Perform validation on the PSSM. The original's default for `require_scores` is false.
    pub fn pssm(pssm: &CPssmWithParameters, require_scores: bool) -> Result<(), CException> {
        let matrix = &pssm.pssm;
        let missing_scores = matrix.final_data.as_ref().is_none_or(|d| d.scores.is_empty());
        let missing_freq_ratios = matrix.intermediate_data.as_ref().is_none_or(|d| d.freq_ratios.is_empty());

        if missing_freq_ratios && missing_scores {
            NCBI_THROW!(CBlastException, eInvalidArgument, "PSSM data must contain either scores or frequency ratios");
        }
        if missing_scores && require_scores {
            NCBI_THROW!(CBlastException, eInvalidArgument, "PSSM data must contain scores (did you run the PSSM engine?)");
        }
        // if we have scores, make sure they are not scaled
        if let Some(final_data) = &matrix.final_data
            && !missing_scores
            && final_data.get_scaling_factor() != 1
        {
            NCBI_THROW!(CBlastException, eInvalidArgument, format!("PSSM has a scaling factor of {}. PSI-BLAST does not accept scaled PSSMs", final_data.get_scaling_factor()));
        }
        if !pssm.has_query() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Missing query sequence in PSSM");
        }
        if !matches!(pssm.get_query(), Some(CSeq_entry::e_Seq(_))) {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Query sequence in ASN.1 PSSM is not a single Bioseq");
        }
        if !matrix.get_is_protein() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "PSSM does not represent protein scoring matrix");
        }
        // Not in the original: the dimensions have to fit
        let Some(CSeq_entry::e_Seq(query)) = pssm.get_query() else { unreachable!() };
        if !(1..=BLASTAA_SIZE).contains(&matrix.num_rows) || matrix.num_columns < 1 || query.inst.length != Some(matrix.num_columns as u32) {
            NCBI_THROW!(CBlastException, eInvalidArgument, format!("PSSM has invalid dimensions: {} rows, {} columns", matrix.num_rows, matrix.num_columns));
        }
        Ok(())
    }

    /// Function to perform sanity checks on the query factory
    pub fn query_factory(query_factory: &dyn IQueryFactory, opts_handle: &CBlastOptionsHandle, qf_type: EQueryFactoryType) -> Result<(), CException> {
        let query_data = query_factory.make_local_query_data(opts_handle.set_options())?;
        let is_query = qf_type == EQueryFactoryType::eQFT_Query;

        // Compose the exception error message
        let excpt_msg = STR!("PSI-BLAST only accepts ", if is_query { "one protein sequence as query" } else { "protein sequences as subjects" });
        if is_query && query_data.get_num_queries() != 1 {
            NCBI_THROW!(CBlastException, eInvalidArgument, excpt_msg);
        }

        let sblk = match query_data.get_sequence_blk() {
            Ok(sblk) => sblk,
            Err(e) if e.is_a("CBlastException") => {
                if e.get_msg().windows(29).any(|w| w == b"Incompatible sequence codings") {
                    NCBI_THROW!(CBlastException, eInvalidArgument, excpt_msg);
                }
                // The original goes on without the sequence here, and crashes
                return Err(e);
            }
            Err(e) => return Err(e),
        };
        // the original starts at the sentinel byte
        let sequence = CCoreRef::from(&*sblk).residues_from_start();

        if CFormatGuess::sequence_type(sequence, ESTStrictness::eST_Default) == ESequenceType::eNucleotide {
            NCBI_THROW!(CBlastException, eInvalidArgument, STR!("PSI-BLAST cannot accept nucleotide ", if is_query { "queries" } else { "subjects" }));
        }
        Ok(())
    }
}
