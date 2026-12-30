//! algo/winmask/win_mask_config: the options of `windowmasker`
//!
//! The getters of the original only return the members, so these are public here. `GetMetaData()` is `metadata`.
use super::win_mask_util::{CIdSet, CIdSet_SeqId, CIdSet_TextMatch};
use crate::algo::winmask::win_mask_config::EAppType::*;
use ncbi_toolkit::corelib::ncbiargs::EDependency::eExcludes;
use ncbi_toolkit::corelib::ncbiargs::EType::*;
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::find_first_of;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiIstreamRef, ncbi_getline_eol};
use ncbi_toolkit::corelib::{NPOS, string};
use ncbi_toolkit::objects::eBlast_filter_program_windowmasker;
use ncbi_toolkit::objtools::seqmasks_io::mask_bdb_reader::CMaskBDBReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_cmdline_args::*;
use ncbi_toolkit::objtools::seqmasks_io::mask_fasta_reader::CMaskFastaReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_reader::CMaskReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer::CMaskWriter;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_blastdb_maskinfo::{CMaskWriterBlastDbMaskInfo, build_algorithm_parameters_string};
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_fasta::CMaskWriterFasta;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_int::CMaskWriterInt;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_seqloc::CMaskWriterSeqLoc;
use ncbi_toolkit::{NCBI_THROW, STR};

const kMax_Int: i32 = i32::MAX;

pub struct CWinMaskConfigException;
impl CWinMaskConfigException {
    /// Can not open input file
    pub const eInputOpenFail: i32 = 0;
    /// Can not allocate memory for the fasta reader
    pub const eReaderAllocFail: i32 = 1;
    /// Option validation failure
    pub const eInconsistentOptions: i32 = 2;
}

/// Type of application to configure
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub enum EAppType {
    /// Any of the following; determine type from arguments
    eAny,
    eComputeCounts,
    eConvertCounts,
    eGenerateMasks,
    eGenerateMasksWithDuster,
}

/// Objects of this class contain winmasker configuration options.
pub struct CWinMaskConfig {
    /// type of application
    pub app_type: EAppType,
    /// input file resource manager (`CIstreamProxy` in the original)
    is: Option<CNcbiIstreamRef>,
    /// reader object to read data from
    reader: Option<Box<dyn CMaskReader>>,
    /// writer object used to print the results
    pub writer: Option<Box<dyn CMaskWriter>>,
    /// name of the length statistics file
    pub lstat_name: string,
    /// min, extension, threshold and max percentages
    pub t_low_pct: f64,
    pub t_extend_pct: f64,
    pub t_thres_pct: f64,
    pub t_high_pct: f64,
    /// t_extend value for extension of masked intervals
    pub textend: u32,
    /// window score that triggers masking
    pub cutoff_score: u32,
    /// maximum allowed unit score
    pub max_score: u32,
    /// minimum allowed unit score
    pub min_score: u32,
    /// score to use for units exceeding max_score
    pub set_max_score: u32,
    /// score to use for units below min_score
    pub set_min_score: u32,
    /// length of a window in base pairs
    pub window_size: u8,
    /// whether or not to run an interval merging pass
    pub merge_pass: bool,
    /// average unit score triggering interval merging
    pub merge_cutoff_score: u32,
    /// maximum distance at which to merge unconditionally
    pub abs_merge_cutoff_dist: u32,
    /// maximum distance to consider for merging
    pub mean_merge_cutoff_dist: u32,
    /// type of the event triggering masking
    pub trigger: string,
    /// number of units to count for min trigger
    pub tmin_count: u8,
    /// true, if using discontiguous units
    pub discontig: bool,
    /// base pattern to form a discontiguous unit
    pub pattern: u32,
    /// window step
    pub window_step: u32,
    /// unit step
    pub unit_step: u8,
    /// unit step to use when merging intervals
    pub merge_unit_step: u8,
    /// indicates whether input is a list of fasta file names
    pub fa_list: bool,
    /// memory available for unit counts generator
    pub mem: u32,
    /// unit size (used in unit counts generator)
    pub unit_size: u8,
    /// total size of the genome in bases
    pub genome_size: u64,
    /// input file name
    pub input: string,
    /// output file name (may be empty to indicate stdout)
    pub output: string,
    /// percetages used to determine thresholds
    pub th: string,
    /// window size for dusting
    pub dust_window: u32,
    /// level value used for dusting
    pub dust_level: u32,
    /// number of bases to use for linking
    pub dust_linker: u32,
    /// check for duplicate contigs
    pub checkdup: bool,
    /// input format
    pub iformatstr: string,
    /// counts format for counts generator
    sformat: string,
    /// memory (in megabytes available for masking stage)
    smem: u32,
    /// set of ids to process
    pub ids: Option<Box<dyn CIdSet>>,
    /// set of ids to exclude from processing
    pub exclude_ids: Option<Box<dyn CIdSet>>,
    /// use bit array based optimization
    pub use_ba: bool,
    /// identify seq ids by string matching
    text_match: bool,
    /// metadata string
    pub metadata: string,
}

impl CWinMaskConfig {
    /// Add the arguments of WindowMasker. `type` is `eAny` and `determine_input` true by default in the original.
    pub fn add_win_mask_args(arg_desc: &mut CArgDescriptions, r#type: EAppType, determine_input: bool) -> Result<(), CException> {
        arg_desc.set_current_group("WindowMasker options");
        // Adding command line arguments descriptions
        if r#type == eAny {
            arg_desc.add_optional_key("ustat", "unit_counts", "file with unit counts", eString)?;
        } else if r#type >= eGenerateMasks {
            arg_desc.add_key("ustat", "unit_counts", "file with unit counts", eString, 0)?;
        }
        if determine_input {
            arg_desc.add_default_key(kInput, "input_file_name", "input file name (not optional if used with -mk_counts or -convert options)", eInputFile, "-")?;
        }
        arg_desc.add_default_key(kOutput, "output_file_name", "output file name", eOutputFile, "-")?;
        if r#type == eAny || r#type == eComputeCounts {
        arg_desc.add_default_key("checkdup", "check_duplicates", "check for duplicate sequences", eBoolean, "false")?;
        if determine_input {
            arg_desc.add_default_key("fa_list", "input_is_a_list", "indicates that -input represents a file containing a list of names of fasta files to process, one name  per line", eBoolean, "false")?;
        }
        arg_desc.add_default_key("mem", "available_memory", "memory available for mk_counts option in megabytes", eInteger, "1536")?;
        arg_desc.add_default_key("meta", "info_string", "add metadata to the counts file", eString, "")?;
        arg_desc.add_optional_key("unit", "unit_length", "number of bases in a unit", eInteger)?;
        arg_desc.add_optional_key("genome_size", "genome_size", "total size of the genome", eInteger)?;
        arg_desc.set_constraint("mem", CArgAllow_Integers::new(1, kMax_Int))?;
        arg_desc.set_constraint("unit", CArgAllow_Integers::new(1, 16))?;
        }
        if r#type == eAny || r#type >= eGenerateMasks {
        arg_desc.add_optional_key("window", "window_size", "window size", eInteger)?;
        arg_desc.add_optional_key("t_extend", "T_extend", "window score above which it is allowed to extend masking", eInteger)?;
        arg_desc.add_optional_key("t_thres", "T_threshold", "window score threshold used to trigger masking", eInteger)?;
        arg_desc.add_optional_key("set_t_high", "score_value", "alternative high score for a unit if theoriginal unit score is more than highscore", eInteger)?;
        arg_desc.add_optional_key("set_t_low", "score_value", "alternative low score for a unit if theoriginal unit score is lower than lowscore", eInteger)?;
        arg_desc.set_constraint("window", CArgAllow_Integers::new(1, kMax_Int))?;
        arg_desc.set_constraint("t_extend", CArgAllow_Integers::new(0, kMax_Int))?;
        arg_desc.set_constraint("t_thres", CArgAllow_Integers::new(1, kMax_Int))?;
        arg_desc.set_constraint("set_t_high", CArgAllow_Integers::new(1, kMax_Int))?;
        arg_desc.set_constraint("set_t_low", CArgAllow_Integers::new(1, kMax_Int))?;
        arg_desc.add_flag("parse_seqids", "Parse Seq-ids in FASTA input", true)?;
        arg_desc.add_default_key(kOutputFormat, "output_format", "controls the format of the masker output (for masking stage only)", eString, kOutputFormats[0])?;
        let mut strings_allowed = CArgAllow_Strings::new(&[]);
        for format in kOutputFormats {
            strings_allowed.allow(format);
        }
        arg_desc.set_constraint(kOutputFormat, strings_allowed)?;
        }
        if r#type != eConvertCounts {
        arg_desc.add_optional_key("t_high", "T_high", "maximum useful unit score", eInteger)?;
        arg_desc.add_optional_key("t_high_pct", "T_high_pct", "maximum useful unit score as percentage", eDouble)?;
        arg_desc.add_optional_key("t_thres_pct", "T_threshold_pct", "window score threshold used to trigger masking as percentage", eDouble)?;
        arg_desc.add_optional_key("t_extend_pct", "T_extend_pct", "window score above which it is allowed to extend masking as percentage", eDouble)?;
        arg_desc.add_optional_key("t_low", "T_low", "minimum useful unit score", eInteger)?;
        arg_desc.add_optional_key("t_low_pct", "T_low_pct", "minimum useful unit score as percentage", eDouble)?;
        arg_desc.set_constraint("t_high", CArgAllow_Integers::new(1, kMax_Int))?;
        arg_desc.set_constraint("t_high_pct", CArgAllow_Doubles::new(0.0, 100.0))?;
        arg_desc.set_constraint("t_thres_pct", CArgAllow_Doubles::new(0.0, 100.0))?;
        arg_desc.set_constraint("t_extend_pct", CArgAllow_Doubles::new(0.0, 100.0))?;
        arg_desc.set_constraint("t_low", CArgAllow_Integers::new(1, kMax_Int))?;
        arg_desc.set_constraint("t_low_pct", CArgAllow_Doubles::new(0.0, 100.0))?;
        arg_desc.add_default_key(kInputFormat, "input_format", "controls the format of the masker input", eString, kInputFormats[0])?;
        arg_desc.add_default_key("exclude_ids", "exclude_id_list", "file containing the list of ids to exclude from processing", eString, "")?;
        arg_desc.add_default_key("ids", "id_list", "file containing the list of ids to process", eString, "")?;
        arg_desc.add_default_key("text_match", "text_match_ids", "match ids as strings", eBoolean, "T")?;
        let mut strings_allowed = CArgAllow_Strings::new(&[]);
        for format in kInputFormats {
            strings_allowed.allow(format);
        }
        strings_allowed.allow("seqids");
        arg_desc.set_constraint(kInputFormat, strings_allowed)?;
        }
        if r#type < eGenerateMasks {
        arg_desc.add_default_key("sformat", "unit_counts_format", "controls the format of the output file containing the unit counts (for counts generation and conversion only)", eString, "ascii")?;
        arg_desc.set_constraint("sformat", CArgAllow_Strings::new(&["ascii", "binary", "oascii", "obinary"]))?;
        arg_desc.add_default_key("smem", "available_memory", "target size of the output file containing the unit counts", eInteger, "512")?;
        }
        if r#type == eAny || r#type >= eGenerateMasksWithDuster {
        arg_desc.add_default_key("dust", "use_dust", "combine window masking with dusting", eBoolean, "F")?;
        arg_desc.add_default_key("dust_level", "dust_level", "dust minimum level", eInteger, "20")?;
        }
        if r#type == eAny {
        arg_desc.add_flag("mk_counts", "generate frequency counts for a database", true)?;
        arg_desc.add_flag("convert", "convert counts between different formats", true)?;
        arg_desc.set_dependency("mk_counts", eExcludes, "outfmt");
        arg_desc.set_dependency("mk_counts", eExcludes, "ustat");
        arg_desc.set_dependency("mk_counts", eExcludes, "window");
        arg_desc.set_dependency("mk_counts", eExcludes, "t_thres");
        arg_desc.set_dependency("mk_counts", eExcludes, "t_extend");
        arg_desc.set_dependency("mk_counts", eExcludes, "set_t_low");
        arg_desc.set_dependency("mk_counts", eExcludes, "set_t_high");
        arg_desc.set_dependency("mk_counts", eExcludes, "dust");
        arg_desc.set_dependency("mk_counts", eExcludes, "dust_level");
        arg_desc.set_dependency("mk_counts", eExcludes, "convert");
        arg_desc.set_dependency("ustat", eExcludes, "checkdup");
        if determine_input {
            arg_desc.set_dependency("ustat", eExcludes, "fa_list");
        }
        arg_desc.set_dependency("ustat", eExcludes, "mem");
        arg_desc.set_dependency("ustat", eExcludes, "unit");
        arg_desc.set_dependency("ustat", eExcludes, "genome_size");
        arg_desc.set_dependency("ustat", eExcludes, "sformat");
        arg_desc.set_dependency("ustat", eExcludes, "smem");
        arg_desc.set_dependency("ustat", eExcludes, "convert");
        arg_desc.set_dependency("convert", eExcludes, "checkdup");
        arg_desc.set_dependency("convert", eExcludes, "window");
        arg_desc.set_dependency("convert", eExcludes, "t_extend");
        arg_desc.set_dependency("convert", eExcludes, "t_thres");
        arg_desc.set_dependency("convert", eExcludes, "t_high");
        arg_desc.set_dependency("convert", eExcludes, "t_low");
        arg_desc.set_dependency("convert", eExcludes, "set_t_low");
        arg_desc.set_dependency("convert", eExcludes, "set_t_high");
        arg_desc.set_dependency("convert", eExcludes, "infmt");
        arg_desc.set_dependency("convert", eExcludes, "outfmt");
        arg_desc.set_dependency("convert", eExcludes, "parse_seqids");
        if determine_input {
            arg_desc.set_dependency("convert", eExcludes, "fa_list");
        }
        arg_desc.set_dependency("convert", eExcludes, "mem");
        arg_desc.set_dependency("convert", eExcludes, "unit");
        arg_desc.set_dependency("convert", eExcludes, "genome_size");
        arg_desc.set_dependency("convert", eExcludes, "dust");
        arg_desc.set_dependency("convert", eExcludes, "dust_level");
        arg_desc.set_dependency("convert", eExcludes, "exclude_ids");
        arg_desc.set_dependency("convert", eExcludes, "ids");
        arg_desc.set_dependency("convert", eExcludes, "text_match");
        }
        Ok(())
    }

    fn s_determine_app_type(args: &CArgs, user_specified_type: EAppType) -> Result<EAppType, CException> {
        let mut r#type = user_specified_type;
        if r#type == eAny {
            if args.get("mk_counts")?.has_value() {
                r#type = eComputeCounts;
            } else if args.get("convert")?.has_value() {
                r#type = eConvertCounts;
            } else if args.get("ustat")?.has_value() {
                r#type = eGenerateMasksWithDuster;
            } else {
                NCBI_THROW!(
                    CWinMaskConfigException,
                    eInconsistentOptions = "inconsistent program options",
                    "one of '-mk_counts', '-convert' or '-ustat <stat_file>' must be specified"
                );
            }
        }

        if r#type == eGenerateMasksWithDuster && !args.get("dust")?.as_boolean()? {
            r#type = eGenerateMasks;
        }
        Ok(r#type)
    }

    fn x_get_writer(args: &CArgs) -> Result<Box<dyn CMaskWriter>, CException> {
        let format = args.get(kOutputFormat)?.as_string()?;

        if format == b"interval" {
            let output = args.get(kOutput)?.as_output_file(0)?;
            Ok(Box::new(CMaskWriterInt::new(output)))
        } else if format == b"fasta" {
            let output = args.get(kOutput)?.as_output_file(0)?;
            Ok(Box::new(CMaskWriterFasta::new(output, false)))
        } else if format.starts_with(b"seqloc_asn1_binary") {
            let output = args.get(kOutput)?.as_output_file(CArgDescriptions::fBinary)?;
            Ok(Box::new(CMaskWriterSeqLoc::new(output, format)?))
        } else if format.starts_with(b"seqloc_") {
            let output = args.get(kOutput)?.as_output_file(0)?;
            Ok(Box::new(CMaskWriterSeqLoc::new(output, format)?))
        } else if format.starts_with(b"maskinfo_asn1_binary") {
            let output = args.get(kOutput)?.as_output_file(CArgDescriptions::fBinary)?;
            Ok(Box::new(CMaskWriterBlastDbMaskInfo::new(output, format, 3, eBlast_filter_program_windowmasker, &build_algorithm_parameters_string(args)?)?))
        } else if format.starts_with(b"maskinfo_") {
            let output = args.get(kOutput)?.as_output_file(0)?;
            Ok(Box::new(CMaskWriterBlastDbMaskInfo::new(output, format, 3, eBlast_filter_program_windowmasker, &build_algorithm_parameters_string(args)?)?))
        } else {
            Err(CException::new(file!(), line!(), "runtime_error", 0, b"Unknown output format".to_vec()))
        }
    }

    /// `type` is `eAny` and `determine_input` true by default in the original.
    pub fn new(args: &CArgs, r#type: EAppType, determine_input: bool) -> Result<Self, CException> {
        let app_type = Self::s_determine_app_type(args, r#type)?;
        let is: Option<CNcbiIstreamRef> = if app_type >= eGenerateMasks && args.get(kInputFormat)?.as_string()? != b"blastdb" && determine_input {
            let name = args.get(kInput)?.as_string()?;
            Some(if name != b"-" { CNcbiIstream::ifstream(name).into() } else { CNcbiIstream::cin().into() })
        } else {
            None
        };
        // `condition && args[name] ? args[name].As...() : otherwise`
        let double = |cond: bool, name: &str| -> Result<f64, CException> { if cond && args.get(name)?.has_value() { args.get(name)?.as_double() } else { Ok(-1.0) } };
        let integer = |cond: bool, name: &str| -> Result<i32, CException> { if cond && args.get(name)?.has_value() { args.get(name)?.as_integer() } else { Ok(0) } };
        let not_convert = app_type != eConvertCounts;
        let masks = app_type >= eGenerateMasks;
        let counts = app_type == eComputeCounts;

        let mut r = CWinMaskConfig {
            app_type,
            is,
            reader: None,
            writer: None,
            lstat_name: if masks { args.get("ustat")?.as_string()?.clone() } else { string::new() },
            t_low_pct: double(not_convert, "t_low_pct")?,
            t_extend_pct: double(not_convert, "t_extend_pct")?,
            t_thres_pct: double(not_convert, "t_thres_pct")?,
            t_high_pct: double(not_convert, "t_high_pct")?,
            textend: integer(masks, "t_extend")? as u32,
            cutoff_score: integer(masks, "t_thres")? as u32,
            max_score: integer(not_convert, "t_high")? as u32,
            min_score: integer(not_convert, "t_low")? as u32,
            set_max_score: 0,
            set_min_score: 0,
            window_size: integer(masks, "window")? as u8,
            merge_pass: false,
            merge_cutoff_score: 50,
            abs_merge_cutoff_dist: 8,
            mean_merge_cutoff_dist: 50,
            trigger: b"mean".to_vec(),
            tmin_count: 0,
            discontig: false,
            pattern: 0,
            window_step: 1,
            unit_step: 1,
            merge_unit_step: 1,
            fa_list: if counts && determine_input { args.get("fa_list")?.as_boolean()? } else { false },
            mem: if counts { args.get("mem")?.as_integer()? as u32 } else { 0 },
            unit_size: integer(counts, "unit")? as u8,
            genome_size: if counts && args.get("genome_size")?.has_value() { args.get("genome_size")?.as_int8()? as u64 } else { 0 },
            input: if determine_input { args.get(kInput)?.as_string()?.clone() } else { string::new() },
            output: args.get(kOutput)?.as_string()?.clone(),
            th: b"90,99,99.5,99.8".to_vec(),
            dust_window: 64,
            dust_level: if app_type == eGenerateMasksWithDuster { args.get("dust_level")?.as_integer()? as u32 } else { 0 },
            dust_linker: 1,
            checkdup: if counts { args.get("checkdup")?.as_boolean()? } else { false },
            iformatstr: string::new(),
            sformat: if app_type < eGenerateMasks { args.get("sformat")?.as_string()?.clone() } else { string::new() },
            smem: if app_type < eGenerateMasks { args.get("smem")?.as_integer()? as u32 } else { 0 },
            ids: None,
            exclude_ids: None,
            use_ba: not_convert,
            text_match: not_convert && args.get("text_match")?.as_boolean()?,
            metadata: string::new(),
        };

        if args.exist("meta") && args.get("meta")?.has_value() {
            r.metadata = args.get("meta")?.as_string()?.clone();
        }

        if app_type == eConvertCounts {
            return Ok(r);
        }

        r.iformatstr = args.get(kInputFormat)?.as_string()?.clone();

        if app_type == eComputeCounts {
            r.text_match = true;
        } else {
            if r.is.as_ref().is_some_and(|is| is.fail()) {
                NCBI_THROW!(CWinMaskConfigException, eInputOpenFail = "can not open input stream", args.get(kInput)?.as_string()?.clone());
            }

            if determine_input && r.iformatstr != b"seqids" {
                if r.iformatstr == b"fasta" {
                    let is = r.is.clone().expect("opened above");
                    r.reader = Some(Box::new(CMaskFastaReader::new(is, true, args.get("parse_seqids")?.has_value())?));
                } else if r.iformatstr == b"blastdb" {
                    r.reader = Some(Box::new(CMaskBDBReader::new(args.get(kInput)?.as_string()?, true)?));
                }

                if r.reader.is_none() {
                    NCBI_THROW!(CWinMaskConfigException, eReaderAllocFail = "can not allocate fasta sequence reader", "");
                }
            }

            r.writer = Some(Self::x_get_writer(args)?);

            r.set_max_score = integer(true, "set_t_high")? as u32;
            r.set_min_score = integer(true, "set_t_low")? as u32;
        }

        let ids_file_name = args.get("ids")?.as_string()?;
        let exclude_ids_file_name = args.get("exclude_ids")?.as_string()?;

        if !ids_file_name.is_empty() && !exclude_ids_file_name.is_empty() {
            NCBI_THROW!(CWinMaskConfigException, eInconsistentOptions = "inconsistent program options", "only one of -ids or -exclude_ids can be specified");
        }

        if !ids_file_name.is_empty() {
            let ids: &mut Box<dyn CIdSet>;
            if r.text_match {
                ids = r.ids.insert(Box::new(CIdSet_TextMatch::default()));
            } else if r.iformatstr == b"blastdb" {
                ids = r.ids.insert(Box::new(CIdSet_SeqId::default()));
            } else {
                NCBI_THROW!(
                    CWinMaskConfigException,
                    eInconsistentOptions = "inconsistent program options",
                    STR!("-text_match false can be used only with ", kInputFormat, " blastdb")
                );
            }

            Self::fill_id_list(ids_file_name, &mut **ids)?;
        }

        if !exclude_ids_file_name.is_empty() {
            let exclude_ids: &mut Box<dyn CIdSet>;
            if r.text_match {
                exclude_ids = r.exclude_ids.insert(Box::new(CIdSet_TextMatch::default()));
            } else if r.iformatstr == b"blastdb" {
                exclude_ids = r.exclude_ids.insert(Box::new(CIdSet_SeqId::default()));
            } else {
                NCBI_THROW!(
                    CWinMaskConfigException,
                    eInconsistentOptions = "inconsistent program options",
                    STR!("-text_match false can be used only with ", kInputFormat, " blastdb")
                );
            }

            Self::fill_id_list(exclude_ids_file_name, &mut **exclude_ids)?;
        }
        Ok(r)
    }

    /// `Reader()`: get the winmask reader object
    pub fn reader(&mut self) -> Result<Box<dyn CMaskReader>, CException> {
        let Some(reader) = self.reader.take() else {
            NCBI_THROW!(
                CWinMaskConfigException,
                eInconsistentOptions = "inconsistent program options",
                "User options caused reader not to be created; can't get reader"
            );
        };
        Ok(reader)
    }

    /// `SFormat()`: unit counts format, with the size
    pub fn sformat(&self) -> string {
        STR!(self.sformat, self.smem.to_string())
    }

    /// `MatchId()`: whether CSeq_id objects are compared instead of strings
    pub fn match_id(&self) -> bool {
        !self.text_match
    }

    /// Reads ids, one per line, up to the first blank or tab.
    fn fill_id_list(file_name: &string, id_list: &mut dyn CIdSet) -> Result<(), CException> {
        let mut file = CNcbiIstream::ifstream(file_name);
        let mut line = string::new();

        loop {
            ncbi_getline_eol(&mut file, &mut line);
            if file.fail() {
                break;
            }
            if !line.is_empty() {
                let stop = find_first_of(&line, b" \t", 0);
                let start = if line[0] == b'>' { 1 } else { 0 };
                // a line that starts with a blank has `stop - start` 0, and one with "> " too
                let id_str = if stop == NPOS { &line[start..] } else { &line[start..stop] };
                id_list.insert(id_str)?;
            }
        }
        Ok(())
    }
}
