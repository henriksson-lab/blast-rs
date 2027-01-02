//! algo/blast/blastinput/blast_fasta_input: converts FASTA-formatted files into blast sequence input.
use super::blast_input::*;
use super::blast_input_aux::has_raw_sequence_data;
use super::blast_scope_src::{CBlastScopeSource, SDataLoaderConfig};
use crate::algo::blast::api::blast_aux_priv::packed_seq_loc_to_masked_query_regions;
use crate::algo::blast::api::sseqloc::{CBlastSearchQuery, SSeqLoc};
use crate::algo::blast::core::blast_program::{eBlastTypeBlastn, eBlastTypeBlastp};
use crate::algo::blast::core::blast_query_info::{eFirstSegment, eLastSegment};
use ncbi_toolkit::corelib::ncbi_param::get_env;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::{CTempString, NStr};
use ncbi_toolkit::corelib::ncbistre::CNcbiIstreamRef;
use ncbi_toolkit::corelib::ncbiutil::find_best_choice;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::CBioseq_Handle;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::readers::fasta::{CFastaReader, EPosType::eRawPos, IFastaReader, TFlags};
use ncbi_toolkit::objtools::readers::fasta_reader_utils::CSeqIdGenerator;
use ncbi_toolkit::objtools::readers::line_error::ILineError;
use ncbi_toolkit::util::line_reader::*;
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::sync::Arc;

/// CFastaReader-derived class which contains customizations for processing BLAST sequence input.
///
/// 1) It allows for limiting the length of the sequence to guess the molecule type of
/// 2) It doesn't make gaps
struct CCustomizedFastaReader {
    m_Reader: CFastaReader,
    /// Sequence length threshold to guess the molecule type
    m_SeqLenThreshold: u32,
}

impl IFastaReader for CCustomizedFastaReader {
    fn fasta(&mut self) -> &mut CFastaReader {
        &mut self.m_Reader
    }

    /// Override this method to force the parser to ignore gaps completely
    fn x_close_gap(&mut self, _len: TSeqPos, _at_start_of_line: bool) {}

    /// Override logic for assigning the molecule type
    fn assign_mol_type(&mut self) -> Result<(), CException> {
        if self.m_Reader.get_current_pos(eRawPos) < self.m_SeqLenThreshold {
            let nuc = self.m_Reader.test_flag(CFastaReader::fAssumeNuc);
            debug_assert!(nuc ^ self.m_Reader.test_flag(CFastaReader::fAssumeProt));
            self.m_Reader.set_mol(if nuc { CSeq_inst::eMol_na } else { CSeq_inst::eMol_aa });
            Ok(())
        } else {
            self.fasta_assign_mol_type()
        }
    }
}

/// CFastaReader-derived class which allows for reading of FASTA as well as a list of Seq-ids: Accession, Accession.version, gi's
struct CBlastInputReader {
    m_Base: CCustomizedFastaReader,
    /// Configuration options for the CBlastScopeSource
    m_DLConfig: SDataLoaderConfig,
    /// True if we're supposed to be reading proteins, else false
    m_ReadProteins: bool,
    /// True if the sequence data must be fetched
    m_RetrieveSeqData: bool,
    /// Object that creates Bioseqs given SeqIds
    m_BioseqMaker: Option<CBlastBioseqMaker>,
    /// The object that creates Bioseqs given SeqIds
    m_QueryScopeSource: Option<CBlastScopeSource>,
    /// The sequence of a data source that the last one from `read_one_seq` is
    m_Object: Option<CBioseq_Handle>,
}

impl IFastaReader for CBlastInputReader {
    fn fasta(&mut self) -> &mut CFastaReader {
        self.m_Base.fasta()
    }

    fn x_close_gap(&mut self, len: TSeqPos, at_start_of_line: bool) {
        self.m_Base.x_close_gap(len, at_start_of_line)
    }

    fn assign_mol_type(&mut self) -> Result<(), CException> {
        self.m_Base.assign_mol_type()
    }

    /// Overloaded method to attempt to read non-FASTA sources, i.e. a line with an id
    fn read_one_seq(&mut self) -> Result<CSeq_entry, CException> {
        self.m_Object = None;
        let reader = self.fasta().get_line_reader();
        reader.advance();
        let line = NStr::truncate_spaces(reader.get_current_line());
        if line.first().is_some_and(|c| c.is_ascii_alphanumeric()) {
            let line = line.to_vec();
            let r = (|| {
                let mut id = CSeq_id::from_string(&line, CSeq_id::fParse_AnyRaw | CSeq_id::fParse_ValidLocal)?;
                if matches!(id, CSeq_id::e_Local(_)) && !line.starts_with(b"lcl|") {
                    // Expected to throw an exception.
                    id = CSeq_id::from_string(&line, CSeq_id::fParse_AnyRaw)?;
                }
                self.x_create_bioseq(id)
            })();
            match r {
                Ok(bioseq) => return Ok(CSeq_entry::e_Seq(bioseq)),
                // This is probably just FASTA data without a defline
                Err(e) if e.is_a("CSeqIdException") && s_contains(e.get_msg(), b"Malformatted ID") => {}
                Err(e) => return Err(e),
            }
        } // end if ( !line.empty() ...

        // If all fails, fall back to parent's implementation
        self.fasta().get_line_reader().unget_line();
        self.fasta_read_one_seq()
    }
}

fn s_contains(s: &[u8], what: &[u8]) -> bool {
    s.windows(what.len()).any(|w| w == what)
}

impl CBlastInputReader {
    /// Performs sanity checks to make sure that the sequence requested is of the expected type. If the tests fail, an
    /// exception is thrown.
    fn x_validate_molecule_type(&self, id: &CSeq_id) -> Result<(), CException> {
        let maker = self.m_BioseqMaker.as_ref().unwrap();
        let is_protein = maker.is_protein(id)?;
        if !is_protein && self.m_ReadProteins {
            NCBI_THROW!(CInputException, eSequenceMismatch, "GI/accession/sequence mismatch: protein input required but nucleotide provided");
        }
        if is_protein && !self.m_ReadProteins {
            NCBI_THROW!(CInputException, eSequenceMismatch, "GI/accession/sequence mismatch: nucleotide input required but protein provided");
        }
        // Never seen a virtual protein sequence.
        if !is_protein && !maker.has_sequence(id)? {
            NCBI_THROW!(CInputException, eInvalidInput, STR!("No sequence available for ", id.as_fasta_string()));
        }
        Ok(())
    }

    /// Auxiliary method to create a Bioseq given a CSeq_id ready to be added to a BlastObject, which does not contain
    /// its own version of the sequence
    fn x_create_bioseq(&mut self, mut id: CSeq_id) -> Result<CBioseq, CException> {
        if self.m_BioseqMaker.is_none() {
            let source = CBlastScopeSource::new(&self.m_DLConfig)?;
            self.m_BioseqMaker = Some(CBlastBioseqMaker::new(source.new_scope()?));
            self.m_QueryScopeSource = Some(source);
        }

        if let Err(e) = self.x_validate_molecule_type(&id) {
            if !e.is_a("CInputException") {
                return Err(e);
            }
            let is_protein = self.m_BioseqMaker.as_ref().unwrap().is_protein(&id)?;
            if !(!is_protein && self.m_ReadProteins && e.m_err_code == CInputException::eSequenceMismatch) {
                return Err(e);
            }
            // Try to resolve as PIR, SB-2221
            id = CSeq_id::from_string(&STR!("pir|", id.get_seq_id_string(false)), CSeq_id::fParse_AnyRaw)?;
            if let Err(e) = self.x_validate_molecule_type(&id) {
                if !e.is_a("CInputException") {
                    return Err(e);
                }
                NCBI_THROW!(CInputException, eSequenceMismatch, "GI/accession/sequence mismatch: protein input required but nucleotide provided");
            }
        }
        let (bioseq, object) = self.m_BioseqMaker.as_ref().unwrap().create_bioseq_from_id(&id, self.m_RetrieveSeqData)?;
        self.m_Object = object;
        Ok(bioseq)
    }
}

/// Stream line reader that converts gaps to Ns before returning each line
struct CStreamLineReaderConverter {
    m_Reader: CStreamLineReader,
    m_ConvLine: string,
}

impl ILineReader for CStreamLineReaderConverter {
    fn at_eof(&mut self) -> bool {
        self.m_Reader.at_eof()
    }

    fn peek_char(&mut self) -> u8 {
        self.m_Reader.peek_char()
    }

    fn advance(&mut self) {
        self.m_Reader.advance();
        self.m_ConvLine = self.m_Reader.get_current_line().to_vec();
        if !self.m_ConvLine.starts_with(b">") {
            self.m_ConvLine.iter_mut().filter(|c| **c == b'-').for_each(|c| *c = b'N');
        }
    }

    fn unget_line(&mut self) {
        self.m_Reader.unget_line()
    }

    fn get_current_line(&self) -> &[u8] {
        &self.m_ConvLine
    }

    fn get_line_number(&self) -> u64 {
        self.m_Reader.get_line_number()
    }
}

/// The two kinds of readers of `CBlastFastaInputSource`
#[allow(clippy::large_enum_variant)] // there is one for each input
enum EInputReader {
    Blast(CBlastInputReader),
    Customized(CCustomizedFastaReader),
}

impl EInputReader {
    fn get(&mut self) -> &mut dyn IFastaReader {
        match self {
            EInputReader::Blast(r) => r,
            EInputReader::Customized(r) => r,
        }
    }
}

/// Class representing a text file containing sequences in fasta format
pub struct CBlastFastaInputSource {
    /// Configuration for the sequences to be read
    m_Config: CBlastInputSourceConfig,
    /// Reader of FASTA sequences or identifiers. It has the line reader.
    m_InputReader: EInputReader,
    /// read protein sequences?
    m_ReadProteins: bool,
}

impl CBlastFastaInputSource {
    /// Constructor that reads from a stream
    pub fn new(infile: impl Into<CNcbiIstreamRef>, iconfig: &CBlastInputSourceConfig) -> Self {
        let reader = CStreamLineReader::new(infile, EEOLStyle::eEOL_unknown);
        Self::x_init(
            if iconfig.get_convert_gaps_to_ns() { Box::new(CStreamLineReaderConverter { m_Reader: reader, m_ConvLine: string::new() }) } else { Box::new(reader) },
            iconfig,
        )
    }

    /// Constructor that reads from a string: the user's input, which must not be empty
    pub fn from_string(user_input: &[u8], iconfig: &CBlastInputSourceConfig) -> Result<Self, CException> {
        if user_input.is_empty() {
            NCBI_THROW!(CInputException, eEmptyUserInput, "No sequence input was provided");
        }
        Ok(Self::x_init(Box::new(CMemoryLineReader::new(user_input.to_vec())), iconfig))
    }

    /// Initialization method for the input reader
    fn x_init(line_reader: Box<dyn ILineReader>, config: &CBlastInputSourceConfig) -> Self {
        let read_proteins = config.is_protein_input();
        let mut flags: TFlags = if config.get_believe_deflines() { CFastaReader::fParseRawID } else { CFastaReader::fNoParseID | CFastaReader::fDLOptional };
        flags += if config.get_skip_seq_check() { CFastaReader::fSkipCheck } else { 0 };
        flags += if read_proteins { CFastaReader::fAssumeProt } else { CFastaReader::fAssumeNuc };
        if get_env(b"BLASTINPUT_GEN_DELTA_SEQ").is_empty() {
            flags += CFastaReader::fNoSplit;
        }
        // necessary to enable the ignoring of gaps in classes derived from CFastaReader
        flags += CFastaReader::fHyphensIgnoreAndWarn;
        // Do not check more than few characters in local ID for illegal characters. Illegal characters can be things
        // like = and we want to let those through.
        flags += CFastaReader::fDisableNoResidues;
        flags += CFastaReader::fQuickIDCheck;

        let base = CCustomizedFastaReader { m_Reader: CFastaReader::new(line_reader, flags), m_SeqLenThreshold: config.get_seq_len_threshold2_guess() };
        let mut input_reader = if config.get_data_loader_config().use_data_loaders() {
            EInputReader::Blast(CBlastInputReader {
                m_Base: base,
                m_DLConfig: config.get_data_loader_config().clone(),
                m_ReadProteins: read_proteins,
                m_RetrieveSeqData: config.retrieve_seq_data(),
                m_BioseqMaker: None,
                m_QueryScopeSource: None,
                m_Object: None,
            })
        } else {
            EInputReader::Customized(base)
        };
        let reader = input_reader.get().fasta();
        reader.ignore_problem(ILineError::eProblem_ModifierFoundButNoneExpected);
        reader.ignore_problem(ILineError::eProblem_TooLong);
        reader.ignore_problem(ILineError::eProblem_TooManyAmbiguousResidues);
        reader.set_id_generator(CSeqIdGenerator::new(config.get_local_id_counter_init_value(), config.get_local_id_prefix(), b""));

        CBlastFastaInputSource { m_Config: config.clone(), m_InputReader: input_reader, m_ReadProteins: read_proteins }
    }

    /// Read a single sequence from file and convert to a Seq_loc
    fn x_fasta_to_seq_loc(&mut self, lcase_mask: &mut Option<CSeq_loc>, scope: &CScope) -> Result<CSeq_loc, CException> {
        let empty_range = TSeqRange::get_empty();

        if self.m_Config.get_lowercase_mask() {
            self.m_InputReader.get().fasta().save_mask();
        }

        let seq_entry = Arc::new(self.m_InputReader.get().read_one_seq()?);
        if self.m_Config.get_lowercase_mask() {
            // An entry made from an id doesn't go through the FASTA reader, whose mask then stays not set
            *lcase_mask = Some(self.m_InputReader.get().fasta().take_mask().unwrap_or_default());
        }
        if let Some(mask) = lcase_mask
            && !matches!(mask, CSeq_loc::e_not_set) {
                mask.set_strand(eNa_strand_plus);
            }
        match &self.m_InputReader {
            EInputReader::Blast(CBlastInputReader { m_Object: Some(object), .. }) => scope.add_top_level_seq_entry_of(&seq_entry, object, CObjectManager::kPriority_Default)?,
            _ => scope.add_top_level_seq_entry(&seq_entry, CObjectManager::kPriority_Default)?,
        };

        let CSeq_entry::e_Seq(bioseq) = &*seq_entry else { unreachable!("the reader makes no sets") };

        if !has_raw_sequence_data(bioseq) {
            // the reader must have been able to resolve the id
            if let EInputReader::Blast(CBlastInputReader { m_QueryScopeSource: Some(source), .. }) = &self.m_InputReader {
                source.add_data_loaders(scope)?;
            }
        }

        if self.m_ReadProteins && bioseq.is_na() {
            NCBI_THROW!(CInputException, eSequenceMismatch, "Nucleotide FASTA provided for protein sequence");
        } else if !self.m_ReadProteins && bioseq.is_aa() {
            NCBI_THROW!(CInputException, eSequenceMismatch, "Protein FASTA provided for nucleotide sequence");
        }

        // set strand
        let strand = if self.m_Config.get_strand() == eNa_strand_other || self.m_Config.get_strand() == eNa_strand_unknown {
            if self.m_ReadProteins { eNa_strand_unknown } else { eNa_strand_both }
        } else {
            if self.m_ReadProteins {
                NCBI_THROW!(CInputException, eInvalidStrand, "Cannot assign nucleotide strand to protein sequence");
            }
            self.m_Config.get_strand()
        };

        // sanity checks for the range
        let range = self.m_Config.get_range();
        let from = if range.get_from() == empty_range.get_from() { 0 } else { range.get_from() };
        let to = if range.get_to() == empty_range.get_to() { 0 } else { range.get_to() };

        // Get the sequence length
        let seqlen = bioseq.inst.length.unwrap_or(0);
        debug_assert!(seqlen != TSeqPos::MAX);
        if to > 0 && to < from {
            NCBI_THROW!(CInputException, eInvalidRange, "Invalid sequence range");
        }
        if from > seqlen {
            NCBI_THROW!(CInputException, eInvalidRange, "Invalid from coordinate (greater than sequence length)");
        }

        // set sequence range
        let to = if to > 0 && to < seqlen { to } else { seqlen.wrapping_sub(1) };

        // set ID
        let id = find_best_choice(&bioseq.id, CSeq_id::best_rank_score).cloned().unwrap_or_default();
        Ok(CSeq_loc::e_Int(CSeq_interval { from, to, strand: Some(strand), id, ..Default::default() }))
    }
}

impl CBlastInputSource for CBlastFastaInputSource {
    fn end(&mut self) -> bool {
        self.m_InputReader.get().fasta().at_eof()
    }

    fn get_next_s_seq_loc(&mut self, scope: &CScope) -> Result<SSeqLoc, CException> {
        let mut lcase_mask = None;
        let seqloc = self.x_fasta_to_seq_loc(&mut lcase_mask, scope)?;
        let retval = SSeqLoc::new(Arc::new(seqloc), scope.clone());
        if self.m_Config.get_lowercase_mask() {
            retval.set_mask(lcase_mask.map(Arc::new));
        }
        Ok(retval)
    }

    fn get_next_sequence(&mut self, scope: &CScope) -> Result<CBlastSearchQuery, CException> {
        let mut lcase_mask = None;
        let seqloc = self.x_fasta_to_seq_loc(&mut lcase_mask, scope)?;

        let mut masks_in_query = TMaskedQueryRegions::default();
        if self.m_Config.get_lowercase_mask() {
            let program = if self.m_ReadProteins { eBlastTypeBlastp } else { eBlastTypeBlastn };
            // N.B.: we want to apply lower case masking to both strands
            let apply_mask_to_both_strands = true;
            masks_in_query = packed_seq_loc_to_masked_query_regions(lcase_mask.as_ref(), program, apply_mask_to_both_strands)?;
        }
        CBlastSearchQuery::with_mask(Arc::new(seqloc), scope.clone(), masks_in_query)
    }
}

/// `CShortReadFastaInputSource::EInputFormat`
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EInputFormat {
    eFasta = 0,
    eFastc,
    eFastq,
}
use EInputFormat::*;

/// Class for reading short reads for Magic-BLAST: simple FASTA, FASTC or FASTQ
pub struct CShortReadFastaInputSource {
    m_BasesAdded: TSeqPos,
    m_LineReader: CStreamLineReader,
    m_SecondLineReader: Option<CStreamLineReader>,
    m_IsPaired: bool,
    m_Format: EInputFormat,
    m_Id: u32,
    m_ParseSeqIds: bool,
}

/// `line[0]`: the original reads the terminating zero of an empty line
fn s_first(line: CTempString) -> u8 {
    line.first().copied().unwrap_or(0)
}

/// Constructor of a sequence from a C string, which ends at the first zero
fn s_iupacna(s: &[u8]) -> CSeq_data {
    let end = s.iter().position(|&c| c == 0).unwrap_or(s.len());
    CSeq_data::e_Iupacna(CIUPACna(s[..end].to_vec()))
}

/// Advances to the next line; when it is empty, to the next that isn't
fn s_next_nonempty(reader: &mut CStreamLineReader) {
    reader.advance();
    while !reader.at_eof() && reader.get_current_line().is_empty() {
        reader.advance();
    }
}

fn s_mapping_user() -> CUser_object {
    CUser_object { type_: CObject_id::e_Str(b"Mapping".to_vec()), ..Default::default() }
}

fn s_add_field(user: &mut CUser_object, label: &[u8], data: CUser_field_C_Data) {
    user.data.push(CUser_field { label: CObject_id::e_Str(label.to_vec()), num: None, data });
}

/// Finds or creates the description with the type "Mapping" of a sequence
fn s_set_seqdesc_user(entry: &mut CSeq_entry) -> &mut CUser_object {
    let CSeq_entry::e_Seq(bioseq) = entry else { unreachable!() };
    let descr = &mut bioseq.descr.get_or_insert_default().0;
    let i = descr.iter().position(|d| matches!(d, CSeqdesc::e_User(u) if matches!(&u.type_, CObject_id::e_Str(s) if s == b"Mapping"))).unwrap_or_else(|| {
        descr.reserve_exact(1); // there are many reads, and this is most of their memory
        descr.push(CSeqdesc::e_User(s_mapping_user()));
        descr.len() - 1
    });
    match &mut descr[i] {
        CSeqdesc::e_User(user) => user,
        _ => unreachable!(),
    }
}

impl CShortReadFastaInputSource {
    pub fn new(infile: impl Into<CNcbiIstreamRef>, format: EInputFormat, paired: bool) -> Result<Self, CException> {
        let mut r = CShortReadFastaInputSource {
            m_BasesAdded: 0,
            m_LineReader: CStreamLineReader::new(infile, EEOLStyle::eEOL_unknown),
            m_SecondLineReader: None,
            m_IsPaired: paired,
            m_Format: format,
            m_Id: 1,
            m_ParseSeqIds: false,
        };
        // read the first line for FASTA input
        if format == eFasta {
            Self::x_read_first_line(&mut r.m_LineReader)?;
        }
        Ok(r)
    }

    /// Constructor for reading sequences from two files for paired short reads
    pub fn from_two_files(infile1: impl Into<CNcbiIstreamRef>, infile2: impl Into<CNcbiIstreamRef>, format: EInputFormat) -> Result<Self, CException> {
        if format == eFastc {
            NCBI_THROW!(CInputException, eInvalidInput, "FASTC format cannot be used with two input files");
        }
        let mut r = Self::new(infile1, format, true)?;
        let mut second = CStreamLineReader::new(infile2, EEOLStyle::eEOL_unknown);
        if format == eFasta {
            Self::x_read_first_line(&mut second)?;
        }
        r.m_SecondLineReader = Some(second);
        Ok(r)
    }

    fn x_read_first_line(reader: &mut CStreamLineReader) -> Result<(), CException> {
        s_next_nonempty(reader);
        if s_first(reader.get_current_line()) != b'>' {
            NCBI_THROW!(CInputException, eInvalidInput, "FASTA parse error: defline expected");
        }
        Ok(())
    }

    /// Set sequence id parsing
    pub fn set_parse_seq_ids(&mut self, val: bool) {
        self.m_ParseSeqIds = val;
    }

    fn x_parse_defline(line: CTempString) -> string {
        // sequence id is the text between '>' and the first space
        let line = line.get(1..).unwrap_or_default();
        line.split(|&c| c == b' ').next().unwrap_or_default().to_vec()
    }

    /// Creates a sequence with its id, or with its title and a number as id
    fn x_new_bioseq(&mut self, defline_id: string, add_descr: bool) -> Result<CBioseq, CException> {
        let mut bioseq = CBioseq::default();
        if self.m_ParseSeqIds {
            bioseq.id.reserve_exact(1);
            bioseq.id.push(CSeq_id::from_string(&defline_id, CSeq_id::fParse_AnyLocal)?);
            if add_descr {
                bioseq.descr = Some(CSeq_descr::default());
            }
        } else {
            bioseq.descr = Some(CSeq_descr(vec![CSeqdesc::e_Title(defline_id)]));
            bioseq.id.reserve_exact(1);
            bioseq.id.push(CSeq_id::from_parts(CSeq_id_E_Choice::e_Local, self.m_Id.to_string().as_bytes(), b"", 0, b"")?);
            self.m_Id = self.m_Id.wrapping_add(1);
        }
        bioseq.inst.mol = CSeq_inst::eMol_na;
        bioseq.inst.repr = CSeq_inst::eRepr_raw;
        Ok(bioseq)
    }

    fn x_reader(&mut self, second: bool) -> &mut CStreamLineReader {
        if second { self.m_SecondLineReader.as_mut().unwrap() } else { &mut self.m_LineReader }
    }

    /// Read one sequence from a FASTA file; the current line is its definition line
    fn x_read_fasta_one_seq(&mut self, from_second: bool) -> Result<Option<CSeq_entry>, CException> {
        let reader = self.x_reader(from_second);
        // the first line should be the defline
        let defline_id = Self::x_parse_defline(reader.get_current_line());
        reader.advance();
        let mut sequence = string::new();
        while s_first(reader.get_current_line()) != b'>' {
            // ignore empty lines
            if reader.get_current_line().is_empty() && !reader.at_eof() {
                reader.advance();
                continue;
            }
            // copy the sequence
            sequence.extend_from_slice(reader.get_current_line());
            if reader.at_eof() {
                break;
            }
            // read next line
            reader.advance();
        }

        // set up sequence
        if sequence.is_empty() {
            return Ok(None);
        }
        let mut bioseq = self.x_new_bioseq(defline_id, true)?;
        bioseq.inst.length = Some(sequence.len() as TSeqPos);
        bioseq.inst.seq_data = Some(s_iupacna(&sequence));
        self.m_BasesAdded = self.m_BasesAdded.wrapping_add(sequence.len() as TSeqPos);
        Ok(Some(CSeq_entry::e_Seq(bioseq)))
    }

    /// Read one sequence from a FASTQ file
    fn x_read_fastq_one_seq(&mut self, from_second: bool) -> Result<Option<CSeq_entry>, CException> {
        let mut retval = None;
        let mut empty_sequence = false;

        // first read defline
        let reader = self.x_reader(from_second);
        s_next_nonempty(reader);
        if s_first(reader.get_current_line()) != b'@' {
            NCBI_THROW!(CInputException, eInvalidInput, format!("FASTQ parse error: defline expected at line: {}", reader.get_line_number()));
        }
        let defline_id = Self::x_parse_defline(reader.get_current_line());

        // read sequence
        s_next_nonempty(reader);
        let line = reader.get_current_line().to_vec();
        if !line.is_empty() {
            // set up sequence
            let mut bioseq = self.x_new_bioseq(defline_id, true)?;
            // if this is the second defline, then the sequence is empty
            if line[0] == b'+' {
                bioseq.inst.length = Some(0);
                bioseq.inst.seq_data = Some(s_iupacna(b""));
                empty_sequence = true;
            } else {
                bioseq.inst.length = Some(line.len() as TSeqPos);
                bioseq.inst.seq_data = Some(s_iupacna(&line));
                self.m_BasesAdded = self.m_BasesAdded.wrapping_add(line.len() as TSeqPos);
            }
            retval = Some(CSeq_entry::e_Seq(bioseq));
        }

        let reader = self.x_reader(from_second);
        if !empty_sequence {
            // read second defline
            s_next_nonempty(reader);
        }
        if s_first(reader.get_current_line()) != b'+' {
            NCBI_THROW!(CInputException, eInvalidInput, format!("FASTQ parse error: defline expected at line: {}", reader.get_line_number()));
        }

        if !empty_sequence {
            // read quality scores
            reader.advance();
            let line = reader.get_current_line().to_vec();
            if let (false, Some(entry)) = (line.is_empty(), &mut retval) {
                s_add_field(s_set_seqdesc_user(entry), b"quality", CUser_field_C_Data::e_Str(line));
            }
            // skip empty lines
            let reader = self.x_reader(from_second);
            while !reader.at_eof() && reader.get_current_line().is_empty() {
                reader.advance();
            }
        }
        Ok(retval)
    }

    fn x_read_one_seq(&mut self, from_second: bool) -> Result<Option<CSeq_entry>, CException> {
        match self.m_Format {
            eFasta => self.x_read_fasta_one_seq(from_second),
            eFastq => self.x_read_fastq_one_seq(from_second),
            eFastc => NCBI_THROW!(CInputException, eInvalidInput, "Invalid input file format x_ReadFastaOrFastq read either FASTA or FASTQ"),
        }
    }

    /// `x_ReadFastaOrFastq` and `x_ReadFromTwoFiles`: the pair is in one file or in two
    fn x_read_fasta_or_fastq(&mut self, bioseq_set: &mut CBioseq_set) -> Result<(), CException> {
        let mut first = self.x_read_one_seq(false)?;
        // if paired rest the next sequence and mark a pair
        let mut second = if self.m_IsPaired { self.x_read_one_seq(self.m_SecondLineReader.is_some())? } else { None };
        if let (Some(first), Some(second)) = (&mut first, &mut second) {
            s_add_field(s_set_seqdesc_user(first), b"has_pair", CUser_field_C_Data::e_Int(eFirstSegment as i32));
            s_add_field(s_set_seqdesc_user(second), b"has_pair", CUser_field_C_Data::e_Int(eLastSegment as i32));
        }
        bioseq_set.seq_set.extend(first);
        bioseq_set.seq_set.extend(second);
        Ok(())
    }

    /// Read sequences in FASTC format
    fn x_read_fastc(&mut self, bioseq_set: &mut CBioseq_set) -> Result<(), CException> {
        if self.m_LineReader.at_eof() {
            return Ok(());
        }
        // read defline, skip empty lines
        s_next_nonempty(&mut self.m_LineReader);
        if self.m_LineReader.at_eof() {
            return Ok(());
        }
        let line = self.m_LineReader.get_current_line();
        // make sure that a defline was read
        if s_first(line) != b'>' {
            NCBI_THROW!(CInputException, eInvalidInput, format!("Missing defline before line: {}", self.m_LineReader.get_line_number()));
        }
        let id = Self::x_parse_defline(line);
        if self.m_LineReader.at_eof() {
            NCBI_THROW!(CInputException, eInvalidInput, STR!("No sequence data for defline: ", id, "\nTruncated file?"));
        }

        // read sequence, skip empty lines
        s_next_nonempty(&mut self.m_LineReader);
        let line = self.m_LineReader.get_current_line().to_vec();
        // make sure this is a sequence line
        if s_first(&line) == b'>' || line.is_empty() {
            NCBI_THROW!(CInputException, eInvalidInput, STR!("No sequence data for defline: ", line));
        }

        // find '><' that separate reads of a pair
        let Some(p) = line.iter().position(|&c| c == b'>').filter(|&p| line.get(p + 1) == Some(&b'<')) else {
            NCBI_THROW!(
                CInputException,
                eInvalidInput,
                format!("FASTC parse error: Sequence separator '><' was not found in line: {}", self.m_LineReader.get_line_number())
            );
        };

        // set up reads, there are two sequences in the same line separated by '><'
        for (sequence, suffix, segment) in [(&line[..p], ".1", eFirstSegment as i32), (&line[p + 2..], ".2", eLastSegment as i32)] {
            let mut bioseq = self.x_new_bioseq(STR!(&id, suffix), false)?;
            bioseq.inst.length = Some(sequence.len() as TSeqPos);
            bioseq.inst.seq_data = Some(s_iupacna(sequence));
            let mut user = s_mapping_user();
            s_add_field(&mut user, b"has_pair", CUser_field_C_Data::e_Int(segment));
            let descr = &mut bioseq.descr.get_or_insert_default().0;
            descr.reserve_exact(1);
            descr.push(CSeqdesc::e_User(user));
            // add a sequence to the batch
            bioseq_set.seq_set.push(CSeq_entry::e_Seq(bioseq));
            self.m_BasesAdded = self.m_BasesAdded.wrapping_add(sequence.len() as TSeqPos);
        }
        Ok(())
    }
}

impl CBlastInputSourceOMF for CShortReadFastaInputSource {
    fn get_next_sequence(&mut self, bioseq_set: &mut CBioseq_set) -> Result<i32, CException> {
        self.m_BasesAdded = 0;
        // read sequence
        match self.m_Format {
            eFasta | eFastq => self.x_read_fasta_or_fastq(bioseq_set)?,
            eFastc => self.x_read_fastc(bioseq_set)?,
        }
        Ok(self.m_BasesAdded as i32)
    }

    fn end(&mut self) -> bool {
        self.m_LineReader.at_eof()
    }
}
