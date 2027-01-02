//! algo/blast/blastinput/blast_input_aux: auxiliary classes and functions for the BLAST input library.
use ncbi_toolkit::c_compat::path_of_bytes;
use super::blast_fasta_input::CBlastFastaInputSource;
use super::blast_input::{CBlastBioseqMaker, CBlastInput, CBlastInputSourceConfig, CInputException};
use super::blast_scope_src::SDataLoaderConfig;
use super::cmdline_flags::kDfltArgMaxTargetSequences;
use crate::algo::blast::api::blast_aux::e_program_to_task_name;
use crate::algo::blast::api::blast_exception::CBlastException;
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::sseqloc::{CBlastQueryVector, TSeqLocVector};
use ncbi_toolkit::corelib::ncbiargs::CArgAllow;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstreamRef, CNcbiOstream};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::seq_loc_util as sequence;
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::fs::File;

/// Auxiliary class to store the name of an output file, which is reset every time its GetStream method is invoked.
/// This is needed to save the PSSM and ASCII PSSM files in PSI-BLAST.
pub struct CAutoOutputFileReset {
    m_FileName: string,
    m_FileStream: Option<CNcbiOstream>,
    m_Version: i32,
}

impl CAutoOutputFileReset {
    /// `use_versions`: true if the output stream should be a new file with the number of the version appended each
    /// time, instead of overwriting one file
    pub fn new(file_name: &[u8], use_versions: bool) -> Self {
        CAutoOutputFileReset { m_FileName: file_name.to_vec(), m_FileStream: None, m_Version: use_versions as i32 }
    }

    /// Get the stream
    pub fn get_stream(&mut self) -> CNcbiOstream {
        let mut filename = self.m_FileName.clone();
        if self.m_Version == 0 {
            // delete the file if it exists
            _ = std::fs::remove_file(path_of_bytes(&self.m_FileName));
        } else {
            filename = STR!(self.m_FileName, ".", self.m_Version.to_string());
            self.m_Version += 1;
        }
        // drop the old stream first, which writes the rest of its data
        self.m_FileStream = None;
        let stream = match File::create(path_of_bytes(&filename)) {
            Ok(f) => CNcbiOstream::new(Box::new(f)),
            Err(_) => CNcbiOstream::new_failed(),
        };
        self.m_FileStream = Some(stream.clone());
        stream
    }
}

/// Class to constrain the length of the file name passed to a given CArgDescriptions key
pub struct CArgAllowMaximumFileNameLength {
    m_MaxLength: u32,
}

impl CArgAllowMaximumFileNameLength {
    pub const kDfltMaxLength: u32 = 256;

    pub fn new() -> Self {
        CArgAllowMaximumFileNameLength { m_MaxLength: Self::kDfltMaxLength }
    }
}

impl Default for CArgAllowMaximumFileNameLength {
    fn default() -> Self {
        Self::new()
    }
}

impl CArgAllow for CArgAllowMaximumFileNameLength {
    fn verify(&self, value: &[u8]) -> Result<bool, CException> {
        let name = value.rsplit(|&c| c == b'/').next().unwrap_or_default();
        Ok(name.len() < self.m_MaxLength as usize)
    }
    fn get_usage(&self) -> string {
        format!("file name length < {}", self.m_MaxLength).into()
    }
}

/// Class to constrain the values of an argument to those greater than or equal to the value specified
pub struct CArgAllowValuesGreaterThanOrEqual {
    m_MinValue: f64,
}

impl CArgAllowValuesGreaterThanOrEqual {
    pub fn new(min: impl Into<f64>) -> Self {
        CArgAllowValuesGreaterThanOrEqual { m_MinValue: min.into() }
    }
}

impl CArgAllow for CArgAllowValuesGreaterThanOrEqual {
    fn verify(&self, value: &[u8]) -> Result<bool, CException> {
        Ok(NStr::string_to_double(value, 0)? >= self.m_MinValue)
    }
    fn get_usage(&self) -> string {
        STR!(">=", NStr::double_to_string(self.m_MinValue))
    }
}

/// Class to constrain the values of an argument to those less than or equal to the value specified
pub struct CArgAllowValuesLessThanOrEqual {
    m_MaxValue: f64,
}

impl CArgAllowValuesLessThanOrEqual {
    pub fn new(max: impl Into<f64>) -> Self {
        CArgAllowValuesLessThanOrEqual { m_MaxValue: max.into() }
    }
}

impl CArgAllow for CArgAllowValuesLessThanOrEqual {
    fn verify(&self, value: &[u8]) -> Result<bool, CException> {
        Ok(NStr::string_to_double(value, 0)? <= self.m_MaxValue)
    }
    fn get_usage(&self) -> string {
        STR!("<=", NStr::double_to_string(self.m_MaxValue))
    }
}

/// Class to constrain the values of an argument to those in between the values specified
pub struct CArgAllowValuesBetween {
    m_MinValue: f64,
    m_MaxValue: f64,
    m_Inclusive: bool,
}

impl CArgAllowValuesBetween {
    pub fn new(min: impl Into<f64>, max: impl Into<f64>, inclusive: bool) -> Self {
        CArgAllowValuesBetween { m_MinValue: min.into(), m_MaxValue: max.into(), m_Inclusive: inclusive }
    }
}

impl CArgAllow for CArgAllowValuesBetween {
    fn verify(&self, value: &[u8]) -> Result<bool, CException> {
        let val = NStr::string_to_double(value, 0)?;
        Ok(if !self.m_Inclusive { val > self.m_MinValue && val < self.m_MaxValue } else { val >= self.m_MinValue && val <= self.m_MaxValue })
    }
    fn get_usage(&self) -> string {
        let (min, max) = (NStr::double_to_string(self.m_MinValue), NStr::double_to_string(self.m_MaxValue));
        if !self.m_Inclusive { STR!("(>", min, " and <", max, ")") } else { STR!("(>=", min, " and =<", max, ")") }
    }
}

/// Macro to create a subclass of CArgAllow that allows the specification of sets of data
macro_rules! DEFINE_CARGALLOW_SET_CLASS {
    ($(#[$doc:meta])* $ClassName:ident, $DataType:ty, $String2DataTypeFn:expr) => {
        $(#[$doc])*
        pub struct $ClassName {
            /// Set containing the permissible values
            m_AllowedValues: BTreeSet<$DataType>,
        }

        impl $ClassName {
            pub fn new(values: BTreeSet<$DataType>) -> Result<Self, CException> {
                if values.is_empty() {
                    return Err(CException::new(file!(), line!(), "runtime_error", 0, "Allowed values set must not be empty".into()));
                }
                Ok($ClassName { m_AllowedValues: values })
            }
        }

        impl CArgAllow for $ClassName {
            fn verify(&self, value: &[u8]) -> Result<bool, CException> {
                let value2check: $DataType = $String2DataTypeFn(value)?;
                Ok(self.m_AllowedValues.contains(&value2check))
            }
            fn get_usage(&self) -> string {
                let mut os = b"Permissible values: ".to_vec();
                for v in &self.m_AllowedValues {
                    os.extend_from_slice(format!("'{v}' ").as_bytes());
                }
                os
            }
        }
    };
}

DEFINE_CARGALLOW_SET_CLASS!(CArgAllowIntegerSet, i32, |s| NStr::string_to_int(s, 0, 10));
DEFINE_CARGALLOW_SET_CLASS!(CArgAllowStringSet, String, |s: &[u8]| Ok::<_, CException>(String::from_utf8_lossy(s).into_owned()));

/// Retrieve the appropriate batch size for the specified task
pub fn get_query_batch_size(program: EProgram, _is_ungapped: bool, is_remote: bool, use_default: bool, task_name: &[u8], mt_mode: bool) -> Result<i32, CException> {
    // used for experimentation purposes
    if let Some(batch_sz_str) = std::env::var_os("BATCH_SIZE") {
        return NStr::string_to_int(batch_sz_str.as_encoded_bytes(), 0, 10);
    }
    if is_remote {
        return Ok(10000);
    }
    if !use_default {
        return Ok(0);
    }
    let task_name = if task_name.is_empty() { e_program_to_task_name(program).as_bytes() } else { task_name };
    Ok(match program {
        eBlastn => 100000,
        eDiscMegablast => 500000,
        eMegablast => 5000000,
        eMapper => 50000000,
        eTblastn => 20000,
        // if the query will be translated, round the chunk size up to the next multiple of 3, that way, when the
        // nucleotide sequence(s) get(s) split, context N%6 in one chunk will have the same frame as context N%6 in
        // the next chunk
        eBlastx if task_name == b"blastx-fast" && mt_mode => 20004,
        eBlastx | eTblastx => 10002,
        _ => 10000,
    })
}

const kDfltErrorPrefix: &str = "Failed to parse sequence range";

/// Parse and extract a sequence range from argument provided to the function. The format is N-M, where N and M are
/// positive integers in 1-based offsets and N < M.
pub fn parse_sequence_range(range_str: &[u8], error_prefix: Option<&str>) -> Result<TSeqRange, CException> {
    let error_msg = error_prefix.unwrap_or(kDfltErrorPrefix);
    let mut tokens = Vec::new();
    NStr::split(range_str, b"-", &mut tokens, 0)?;
    if tokens.len() != 2 || tokens[0].is_empty() || tokens[1].is_empty() {
        NCBI_THROW!(CBlastException, eInvalidArgument, STR!(error_msg, " (Format: start-stop)"));
    }
    let from = NStr::string_to_int(&tokens[0], 0, 10)?;
    let to = NStr::string_to_int(&tokens[1], 0, 10)?;
    if from <= 0 || to <= 0 {
        NCBI_THROW!(CBlastException, eInvalidArgument, STR!(error_msg, " (range elements cannot be less than or equal to 0)"));
    }
    if from == to {
        NCBI_THROW!(CBlastException, eInvalidArgument, STR!(error_msg, " (range cannot be empty)"));
    }
    if from > to {
        NCBI_THROW!(CBlastException, eInvalidArgument, STR!(error_msg, " (start cannot be larger than stop)"));
    }
    // decrement to make range 0-based
    let mut retval = TSeqRange::default();
    retval.set_from(from as u32 - 1);
    retval.set_to(to as u32 - 1);
    Ok(retval)
}

/// Parse and extract a sequence range, where the end may be missing: N-M or N-
pub fn parse_sequence_range_open_end(range_str: &[u8], error_prefix: Option<&str>) -> Result<TSeqRange, CException> {
    let error_msg = error_prefix.unwrap_or(kDfltErrorPrefix);
    let mut tokens = Vec::new();
    NStr::split(range_str, b"-", &mut tokens, 0)?;
    // the original reads the first of no tokens if the text is empty
    let front = tokens.first().cloned().unwrap_or_default();
    let back = tokens.last().cloned().unwrap_or_default();
    if front.is_empty() {
        NCBI_THROW!(CBlastException, eInvalidArgument, STR!(error_msg, " (start cannot be empty)"));
    }
    let mut retval = TSeqRange::default();
    let from = NStr::string_to_int(&front, 0, 10)?;
    if !back.is_empty() {
        let to = NStr::string_to_int(&back, 0, 10)?;
        if from <= 0 || to <= 0 {
            NCBI_THROW!(CBlastException, eInvalidArgument, STR!(error_msg, " (range elements cannot be less than or equal to 0)"));
        }
        if from > to {
            NCBI_THROW!(CBlastException, eInvalidArgument, STR!(error_msg, " (start cannot be larger than stop)"));
        }
        retval.set_to(to as u32 - 1);
    }
    retval.set_from((from as u32).wrapping_sub(1));
    Ok(retval)
}

/// Read sequence input for BLAST. Returns the scope and the sequences.
pub fn read_sequences_to_blast(in_: impl Into<CNcbiIstreamRef>, read_proteins: bool, range: TSeqRange, parse_deflines: bool, use_lcase_masking: bool, gaps_to_Ns: bool) -> Result<(CScope, CBlastQueryVector), CException> {
    let mut dlconfig = SDataLoaderConfig::new(read_proteins, SDataLoaderConfig::eDefault);
    dlconfig.optimize_for_whole_large_sequence_retrieval(true);

    let mut iconfig = CBlastInputSourceConfig::new(&dlconfig);
    iconfig.set_range(range);
    iconfig.set_believe_deflines(parse_deflines);
    iconfig.set_lowercase_mask(use_lcase_masking);
    iconfig.set_subject_local_id_mode();
    if !read_proteins && gaps_to_Ns {
        iconfig.set_convert_gaps_to_ns(true);
    }

    let fasta = CBlastFastaInputSource::new(in_, &iconfig);
    let mut input = CBlastInput::new(Box::new(fasta), i32::MAX);
    let scope = CScope::new();
    let sequences = input.get_all_seqs(&scope)?;
    Ok((scope, sequences))
}

/// Calculates the formatting parameters based on the max target sequences selected (a.k.a.: hitlist size). Returns a
/// string with the warnings.
pub fn calculate_formatting_params(max_target_seqs: u32, num_descriptions: Option<&mut u32>, num_alignments: Option<&mut u32>, num_overview: Option<&mut u32>) -> string {
    let mut warnings = String::new();
    const kResetSeqNumMax: u32 = 1000;
    const kResetSeqNum250: u32 = 250;
    debug_assert!(max_target_seqs > 0);

    if let Some(num_descriptions) = num_descriptions {
        *num_descriptions = max_target_seqs;
        warnings += &format!("Number of descriptions overridden to {num_descriptions}");
    }
    if let Some(num_overview) = num_overview {
        *num_overview = max_target_seqs.min(kDfltArgMaxTargetSequences);
        warnings += if warnings.is_empty() { "Number " } else { ", number " };
        warnings += &format!("of overview alignments overridden to {num_overview}");
    }
    if let Some(num_alignments) = num_alignments {
        let half_hits = max_target_seqs / 2;
        *num_alignments = if max_target_seqs <= kDfltArgMaxTargetSequences {
            max_target_seqs
        } else if half_hits < kResetSeqNum250 {
            kDfltArgMaxTargetSequences
        } else if half_hits <= kResetSeqNumMax {
            half_hits
        } else {
            kResetSeqNumMax
        };
        warnings += if warnings.is_empty() { "Number " } else { ", number " };
        warnings += &format!("of alignments overridden to {num_alignments}");
    }
    if !warnings.is_empty() {
        warnings.push('.');
    }
    warnings.into()
}

/// Returns true if the Bioseq passed as argument has the full, raw sequence data in its Seq-inst field
pub fn has_raw_sequence_data(bioseq: &CBioseq) -> bool {
    let inst = &bioseq.inst;
    // CFastaReader returns empty Bioseqs as virtual, so handle this case by checking the length
    if CBlastBioseqMaker::is_empty_bioseq(bioseq) {
        return false;
    } else if (inst.repr == CSeq_inst::eRepr_virtual && inst.length == Some(0)) || inst.seq_data.is_some() {
        return true;
    } else if let Some(ext) = &inst.ext
        && inst.repr == CSeq_inst::eRepr_delta
            && let CSeq_ext::e_Delta(delta) = ext
        {
            return !delta.0.iter().any(|d| matches!(d, CDelta_seq::e_Loc(_)));
        }
    false
}

/// The common end of the three functions below
fn s_empty_sequence_warnings(all_empty: bool, empty_sequence_ids: Vec<string>) -> Result<string, CException> {
    if all_empty {
        NCBI_THROW!(CInputException, eEmptyUserInput, "Query contains no sequence data");
    }
    if empty_sequence_ids.is_empty() {
        return Ok(string::new());
    }
    Ok(STR!("The following sequences had no sequence data:", NStr::join(&empty_sequence_ids, b", ")))
}

/// Inspect the sequences parameter for empty sequences. Returns a warning naming them.
pub fn check_for_empty_sequences(sequences: &CBlastQueryVector) -> Result<string, CException> {
    if sequences.empty() {
        NCBI_THROW!(CInputException, eEmptyUserInput, "No sequences provided");
    }
    let mut empty_sequence_ids = Vec::new();
    let mut all_empty = true;
    for query in sequences.iter() {
        if query.get_length()? == 0 {
            empty_sequence_ids.push(deref(query.get_query_seq_loc().get_id())?.as_fasta_string());
        } else {
            all_empty = false;
        }
    }
    s_empty_sequence_warnings(all_empty, empty_sequence_ids)
}

pub fn check_for_empty_sequences_tseqloc(sequences: &TSeqLocVector) -> Result<string, CException> {
    if sequences.is_empty() {
        NCBI_THROW!(CInputException, eEmptyUserInput, "No sequences provided");
    }
    let mut empty_sequence_ids = Vec::new();
    let mut all_empty = true;
    for query in sequences {
        if sequence::get_length(&query.seqloc, Some(&query.scope))? == 0 {
            empty_sequence_ids.push(deref(query.seqloc.get_id())?.as_fasta_string());
        } else {
            all_empty = false;
        }
    }
    s_empty_sequence_warnings(all_empty, empty_sequence_ids)
}

pub fn check_for_empty_sequences_bioseq_set(sequences: &CBioseq_set) -> Result<string, CException> {
    let mut empty_sequence_ids = Vec::new();
    let mut all_empty = true;
    // CTypeConstIterator<CBioseq>
    fn collect<'a>(set: &'a CBioseq_set, out: &mut Vec<&'a CBioseq>) {
        for entry in &set.seq_set {
            match entry {
                CSeq_entry::e_Seq(seq) => out.push(seq),
                CSeq_entry::e_Set(set) => collect(set, out),
                CSeq_entry::e_not_set => {}
            }
        }
    }
    let mut bioseqs = Vec::new();
    collect(sequences, &mut bioseqs);
    for bioseq in bioseqs {
        if bioseq.inst.length.unwrap_or(0) == 0 {
            empty_sequence_ids.push(deref(bioseq.get_first_id())?.as_fasta_string());
        } else {
            all_empty = false;
        }
    }
    s_empty_sequence_warnings(all_empty, empty_sequence_ids)
}
