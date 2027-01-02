//! algo/blast/blastinput/blast_input: interface for converting sources of sequence data into BLAST sequence input.
use super::blast_scope_src::SDataLoaderConfig;
use crate::algo::blast::api::sseqloc::{CBlastQueryVector, CBlastSearchQuery, SSeqLoc, TSeqLocVector};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::{CBioseq_Handle, CScope};
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::util::seq_loc_util as sequence;
use ncbi_toolkit::objtools::readers::reader_exception::CObjReaderParseException;
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::sync::Arc;

/// Class that centralizes the configuration data for sequences to be converted
#[derive(Clone)]
pub struct CBlastInputSourceConfig {
    /// Strand to assign to sequences
    m_Strand: ENa_strand,
    /// Whether to save lowercase mask locs
    m_LowerCaseMask: bool,
    /// Whether to parse sequence IDs
    m_BelieveDeflines: bool,
    /// Whether sequence data checks should be skipped
    m_SkipSeqCheck: bool,
    /// Sequence range
    m_Range: TSeqRange,
    /// Configuration object for data loaders, used by CBlastInputReader
    m_DLConfig: SDataLoaderConfig,
    /// Configuration for CBlastInputReader
    m_RetrieveSeqData: bool,
    /// Initialization parameter to CSeqidGenerator
    m_LocalIdCounter: i32,
    /// The sequence length threshold to guess molecule type
    m_SeqLenThreshold2Guess: u32,
    /// Custom prefix string passed to CSeqidGenerator
    m_LocalIdPrefix: string,
    /// Convert gaps to Ns if true
    m_GapsToNs: bool,
}

impl CBlastInputSourceConfig {
    /// This value and the seqlen_thresh2guess argument to this class' constructor are related as follows: if the
    /// default parameter value is used, then no molecule type guessing will occur, instead the sequence type
    /// specified in dlconfig.m_IsLoadingProteins is assumed.
    pub const kSeqLenThreshold2Guess: u32 = 25;

    /// Constructor. The original has default arguments for everything but `dlconfig`; here the setters change them.
    pub fn new(dlconfig: &SDataLoaderConfig) -> Self {
        // Set an appropriate default for the strand
        let strand = if dlconfig.m_IsLoadingProteins { eNa_strand_unknown } else { eNa_strand_both };
        CBlastInputSourceConfig {
            m_Strand: strand,
            m_LowerCaseMask: false,
            m_BelieveDeflines: false,
            m_SkipSeqCheck: false,
            m_Range: TSeqRange::default(),
            m_DLConfig: dlconfig.clone(),
            m_RetrieveSeqData: true,
            m_LocalIdCounter: 1,
            m_SeqLenThreshold2Guess: u32::MAX,
            m_LocalIdPrefix: b"Query_".to_vec(),
            m_GapsToNs: false,
        }
    }

    /// Set the strand to a specified value; the constructor of the original replaces `eNa_strand_other`
    pub fn set_strand(&mut self, strand: ENa_strand) {
        self.m_Strand = strand;
    }
    /// Retrieve the current strand value
    pub fn get_strand(&self) -> ENa_strand {
        self.m_Strand
    }
    /// Turn lowercase masking on/off
    pub fn set_lowercase_mask(&mut self, mask: bool) {
        self.m_LowerCaseMask = mask;
    }
    pub fn get_lowercase_mask(&self) -> bool {
        self.m_LowerCaseMask
    }
    /// Turn parsing of sequence IDs on/off
    pub fn set_believe_deflines(&mut self, believe: bool) {
        self.m_BelieveDeflines = believe;
    }
    pub fn get_believe_deflines(&self) -> bool {
        self.m_BelieveDeflines
    }
    /// Turn on/off sequence validation
    pub fn get_skip_seq_check(&self) -> bool {
        self.m_SkipSeqCheck
    }
    pub fn set_skip_seq_check(&mut self, skip: bool) {
        self.m_SkipSeqCheck = skip;
    }
    /// Set range for all sequences
    pub fn set_range(&mut self, r: TSeqRange) {
        self.m_Range = r;
    }
    pub fn get_range(&self) -> &TSeqRange {
        &self.m_Range
    }
    /// Retrieve the data loader configuration object for manipulation
    pub fn set_data_loader_config(&mut self) -> &mut SDataLoaderConfig {
        &mut self.m_DLConfig
    }
    pub fn get_data_loader_config(&self) -> &SDataLoaderConfig {
        &self.m_DLConfig
    }
    /// Determine if this object is for configuring reading protein sequences
    pub fn is_protein_input(&self) -> bool {
        self.m_DLConfig.m_IsLoadingProteins
    }
    /// True if the sequence data must be fetched
    pub fn retrieve_seq_data(&self) -> bool {
        self.m_RetrieveSeqData
    }
    /// Turn on or off the retrieval of sequence data
    pub fn set_retrieve_seq_data(&mut self, value: bool) {
        self.m_RetrieveSeqData = value;
    }
    /// Retrieve the local id counter initial value
    pub fn get_local_id_counter_init_value(&self) -> i32 {
        self.m_LocalIdCounter
    }
    pub fn set_local_id_counter_init_value(&mut self, val: i32) {
        self.m_LocalIdCounter = val;
    }
    /// Retrieve the custom prefix string used for generating local ids
    pub fn get_local_id_prefix(&self) -> &string {
        &self.m_LocalIdPrefix
    }
    pub fn set_local_id_prefix(&mut self, prefix: &[u8]) {
        self.m_LocalIdPrefix = prefix.to_vec();
    }
    /// Append query-specific prefix codes to all generated local ids
    pub fn set_query_local_id_mode(&mut self) {
        self.m_LocalIdPrefix = b"Query_".to_vec();
    }
    /// Append subject-specific prefix codes to all generated local ids
    pub fn set_subject_local_id_mode(&mut self) {
        self.m_LocalIdPrefix = b"Subject_".to_vec();
    }
    /// Retrieve the sequence length threshold to guess the molecule type
    pub fn get_seq_len_threshold2_guess(&self) -> u32 {
        self.m_SeqLenThreshold2Guess
    }
    pub fn set_seq_len_threshold2_guess(&mut self, val: u32) {
        self.m_SeqLenThreshold2Guess = val;
    }
    /// Get gaps to Ns conversion option value
    pub fn get_convert_gaps_to_ns(&self) -> bool {
        self.m_GapsToNs
    }
    pub fn set_convert_gaps_to_ns(&mut self, val: bool) {
        self.m_GapsToNs = val;
    }
}

/// Defines user input exceptions
pub struct CInputException;

impl CInputException {
    /// Invalid strand specification
    pub const eInvalidStrand: i32 = 0;
    /// The sequence ID cannot be resolved
    pub const eSeqIdNotFound: i32 = 1;
    /// No input was provided
    pub const eEmptyUserInput: i32 = 2;
    /// Invalid range specification
    pub const eInvalidRange: i32 = 3;
    /// Expected sequence type isn't what was expected
    pub const eSequenceMismatch: i32 = 4;
    /// Invalid input data
    pub const eInvalidInput: i32 = 5;
}

/// Base class representing a source of biological sequences
pub trait CBlastInputSource: Send {
    /// Retrieve a single sequence (in an SSeqLoc container)
    fn get_next_s_seq_loc(&mut self, scope: &CScope) -> Result<SSeqLoc, CException>;
    /// Retrieve a single sequence (in a CBlastSearchQuery container)
    fn get_next_sequence(&mut self, scope: &CScope) -> Result<CBlastSearchQuery, CException>;
    /// Signal whether there are any unread sequence left
    fn end(&mut self) -> bool;
    /// `end`, with the error if finding out fails. It is an error of the whole batch, not of a sequence.
    fn check_end(&mut self) -> Result<bool, CException> {
        Ok(self.end())
    }
}

/// Generalized converter from an abstract source of biological sequence data to collections of blast input
pub struct CBlastInput {
    /// source of sequences
    m_Source: Box<dyn CBlastInputSource>,
    /// total size of one block of sequences
    m_BatchSize: TSeqPos,
    m_NumSeqs: i64,
    m_TotalLength: i64,
}

fn s_is_eof(e: &CException) -> bool {
    e.is("CObjReaderParseException", CObjReaderParseException::eEOF)
}

/// The length of a query, for the size of a batch
fn s_query_length(loc: &CSeq_loc, scope: &CScope) -> Result<TSeqPos, CException> {
    match loc {
        CSeq_loc::e_Int(int) => sequence::get_length_id(&int.id, Some(scope)),
        CSeq_loc::e_Whole(id) => sequence::get_length_id(id, Some(scope)),
        // programmer error, CBlastInputSource should only return Seq-locs of type interval or whole
        _ => ncbi_toolkit::corelib::ncbiexpt::abort(),
    }
}

impl CBlastInput {
    /// `batch_size`: a hint specifying how many letters should be in a batch of converted sequences; the default of
    /// the original is `kMax_Int`
    pub fn new(source: Box<dyn CBlastInputSource>, batch_size: i32) -> Self {
        CBlastInput { m_Source: source, m_BatchSize: batch_size as TSeqPos, m_NumSeqs: 0, m_TotalLength: 0 }
    }

    /// Read and convert all the sequences from the source
    pub fn get_all_seq_locs(&mut self, scope: &CScope) -> Result<TSeqLocVector, CException> {
        let mut retval = TSeqLocVector::new();
        while !self.end() {
            match self.m_Source.get_next_s_seq_loc(scope) {
                Ok(loc) => retval.push(loc),
                Err(e) if s_is_eof(&e) => break,
                Err(e) => return Err(e),
            }
        }
        Ok(retval)
    }

    /// Read and convert all the sequences from the source
    pub fn get_all_seqs(&mut self, scope: &CScope) -> Result<CBlastQueryVector, CException> {
        let mut retval = CBlastQueryVector::new();
        while !self.end() {
            match self.m_Source.get_next_sequence(scope) {
                Ok(q) => retval.add_query(Arc::new(q)),
                Err(e) if s_is_eof(&e) => break,
                Err(e) if e.is("CObjReaderParseException", CObjReaderParseException::eNoDefline) => {
                    NCBI_THROW!(
                        CInputException,
                        eInvalidInput,
                        format!("Query input doesn't start with a defline or comment, line {}\0", e.m_pos.unwrap_or_default())
                    );
                }
                Err(e) => return Err(e),
            }
        }
        Ok(retval)
    }

    /// Read and convert the next batch of sequences
    pub fn get_next_seq_loc_batch(&mut self, scope: &CScope) -> Result<TSeqLocVector, CException> {
        let mut retval = TSeqLocVector::new();
        let mut size_read: TSeqPos = 0;
        while size_read < self.get_batch_size() {
            if self.m_Source.check_end()? {
                break;
            }
            let loc = match self.m_Source.get_next_s_seq_loc(scope) {
                Ok(loc) => loc,
                Err(e) if s_is_eof(&e) => break,
                Err(e) => return Err(e),
            };
            size_read = size_read.wrapping_add(s_query_length(&loc.seqloc, &loc.scope)?);
            retval.push(loc);
        }
        Ok(retval)
    }

    /// Read and convert the next batch of sequences
    pub fn get_next_seq_batch(&mut self, scope: &CScope) -> Result<CBlastQueryVector, CException> {
        let mut retval = CBlastQueryVector::new();
        let mut size_read: TSeqPos = 0;
        while size_read < self.get_batch_size() {
            if self.m_Source.check_end()? {
                break;
            }
            let q = match self.m_Source.get_next_sequence(scope) {
                Ok(q) => q,
                Err(e) if s_is_eof(&e) => break,
                Err(e) if e.is_a("CObjReaderParseException") => return Err(e),
                Err(_) => continue, // SB-2307. ignore well formed, not found accession
            };
            size_read = size_read.wrapping_add(s_query_length(q.get_query_seq_loc(), q.get_scope())?);
            retval.add_query(Arc::new(q));
        }
        self.m_NumSeqs += retval.size() as i64;
        self.m_TotalLength += size_read as i64;
        Ok(retval)
    }

    /// Retrieve the target size of a batch of sequences
    pub fn get_batch_size(&self) -> TSeqPos {
        self.m_BatchSize
    }

    /// Set the desired total size of future batches
    pub fn set_batch_size(&mut self, batch_size: TSeqPos) {
        self.m_BatchSize = batch_size;
    }

    /// Determine if we have reached the end of the BLAST input
    pub fn end(&mut self) -> bool {
        self.m_Source.end()
    }

    pub fn get_num_seqs_processed(&self) -> i64 {
        self.m_NumSeqs
    }

    pub fn get_total_length_processed(&self) -> i64 {
        self.m_TotalLength
    }
}

/// Auxiliary class for creating Bioseqs given SeqIds
pub struct CBlastBioseqMaker {
    m_scope: CScope,
}

impl CBlastBioseqMaker {
    pub fn new(scope: CScope) -> Self {
        CBlastBioseqMaker { m_scope: scope }
    }

    /// Creates a Bioseq from a SeqId with or without sequence data. With the data the original returns the object of the
    /// data source itself, this is told by the handle.
    pub fn create_bioseq_from_id(&self, id: &CSeq_id, retrieve_seq_data: bool) -> Result<(CBioseq, Option<CBioseq_Handle>), CException> {
        // N.B.: this call fetches the Bioseq into the scope from its data sources (should be BLAST DB first, then
        // Genbank)
        let len = sequence::get_length_id(id, Some(&self.m_scope))?;
        let bh = self.m_scope.get_bioseq_handle(id)?;
        let Some(bh) = bh.filter(|_| len != TSeqPos::MAX) else {
            NCBI_THROW!(CInputException, eSeqIdNotFound, STR!("Sequence ID not found: '", id.as_fasta_string(), "'"));
        };
        if retrieve_seq_data {
            let retval = bh.get_complete_bioseq()?.clone();
            return Ok((retval, Some(bh)));
        }
        let mut retval = CBioseq { id: vec![id.clone()], ..Default::default() };
        retval.inst.repr = CSeq_inst::eRepr_raw;
        retval.inst.mol = if bh.is_protein() { CSeq_inst::eMol_aa } else { CSeq_inst::eMol_dna };
        retval.inst.length = Some(len);
        Ok((retval, None))
    }

    /// Check molecule type of a Bioseq
    pub fn is_protein(&self, id: &CSeq_id) -> Result<bool, CException> {
        match self.m_scope.get_bioseq_handle(id)? {
            Some(bh) => Ok(bh.is_protein()),
            None => NCBI_THROW!(CInputException, eSeqIdNotFound, STR!("Sequence ID not found: '", id.as_fasta_string(), "'")),
        }
    }

    /// Check whether a Bioseq has actual sequence. This is used to prevent searches with sequences that consist only
    /// of a gap.
    pub fn has_sequence(&self, id: &CSeq_id) -> Result<bool, CException> {
        let Some(bh) = self.m_scope.get_bioseq_handle(id)? else {
            return Ok(false);
        };
        let seq_vect = bh.get_seq_vector(EVectorCoding::eCoding_Ncbi, eNa_strand_unknown)?;
        Ok(seq_vect.get_gap_size_forward(0)? != seq_vect.size())
    }

    /// Returns true if the Bioseq passed as argument has the full, raw sequence data in its Seq-inst field
    pub fn is_empty_bioseq(bioseq: &CBioseq) -> bool {
        let inst = &bioseq.inst;
        inst.repr == CSeq_inst::eRepr_raw && inst.length.is_some() && inst.seq_data.is_none()
    }
}

/// Input of sequences in a form that needs no object manager, for Magic-BLAST
pub trait CBlastInputSourceOMF: Send {
    /// Get one sequence (or a pair for NGS reads); returns number of bases added
    fn get_next_sequence(&mut self, bioseq_set: &mut CBioseq_set) -> Result<i32, CException>;
    /// Return true if no more sequences are available
    fn end(&mut self) -> bool;
    /// `end`, with the error if finding out fails. It is an error of the whole batch, not of a sequence.
    fn check_end(&mut self) -> Result<bool, CException> {
        Ok(self.end())
    }
}

/// Generalized converter from an abstract source of biological sequence data to collections of blast input
pub struct CBlastInputOMF {
    m_Source: Box<dyn CBlastInputSourceOMF>,
    /// Number of bases in a batch
    m_BatchSize: TSeqPos,
    m_MaxNumSequences: TSeqPos,
    m_NumSeqs: i64,
    m_TotalLength: i64,
}

impl CBlastInputOMF {
    pub fn new(source: Box<dyn CBlastInputSourceOMF>, batch_size: TSeqPos) -> Self {
        CBlastInputOMF { m_Source: source, m_BatchSize: batch_size, m_MaxNumSequences: 5000000, m_NumSeqs: 0, m_TotalLength: 0 }
    }

    /// Get the next batch of sequences as Bioseq_set
    pub fn get_next_seq_batch(&mut self) -> Result<CBioseq_set, CException> {
        let mut bioseq_set = CBioseq_set::default();
        let mut bases_added: TSeqPos = 0;
        let mut num_sequences: TSeqPos = 0;
        while bases_added < self.m_BatchSize && num_sequences < self.m_MaxNumSequences && !self.m_Source.check_end()? {
            // get a single sequence or a pair
            let mut one_seq = CBioseq_set::default();
            bases_added = bases_added.wrapping_add(self.m_Source.get_next_sequence(&mut one_seq)? as TSeqPos);
            num_sequences += one_seq.seq_set.len() as TSeqPos;
            bioseq_set.seq_set.append(&mut one_seq.seq_set);
        }
        self.m_NumSeqs += num_sequences as i64;
        self.m_TotalLength += bases_added as i64;
        Ok(bioseq_set)
    }

    /// Set the batch size: number of bases
    pub fn set_batch_size(&mut self, num: TSeqPos) {
        self.m_BatchSize = num;
    }
    pub fn get_batch_size(&self) -> TSeqPos {
        self.m_BatchSize
    }
    /// Set maximum number of sequences per batch
    pub fn set_max_batch_num_seqs(&mut self, num: TSeqPos) {
        self.m_MaxNumSequences = num;
    }
    pub fn get_max_batch_num_seqs(&self) -> TSeqPos {
        self.m_MaxNumSequences
    }
    /// Have all queries been read?
    pub fn end(&mut self) -> bool {
        self.m_Source.end()
    }
    pub fn get_num_seqs_processed(&self) -> i64 {
        self.m_NumSeqs
    }
    pub fn get_total_length_processed(&self) -> i64 {
        self.m_TotalLength
    }
}
