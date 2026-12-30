//! app/segmasker/segmasker: `segmasker` masks low complexity regions of proteins by the SEG algorithm.
#![allow(non_camel_case_types, non_snake_case, non_upper_case_globals)]
use crate::algo::blast::core::blast_seg::{kSegHicut, kSegLocut, kSegWindow};
use crate::algo::segmask::segmask::CSegMasker;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::EType::*;
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::seqmasks_io::mask_bdb_reader::CMaskBDBReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_cmdline_args::*;
use ncbi_toolkit::objtools::seqmasks_io::mask_fasta_reader::CMaskFastaReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_reader::CMaskReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer::CMaskWriter;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_blastdb_maskinfo::{CMaskWriterBlastDbMaskInfo, build_algorithm_parameters_string};
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_fasta::CMaskWriterFasta;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_int::CMaskWriterInt;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_seqloc::CMaskWriterSeqLoc;
use std::sync::Arc;

const USAGE_LINE: &str = "Low complexity region masker based on the SEG algorithm";

struct SegMaskerApplication;

impl SegMaskerApplication {
    /// Retrieves the sequence reader interface for the application
    fn x_get_reader(&self, args: &CArgs) -> Result<Box<dyn CMaskReader>, CException> {
        let format = args.get(kInputFormat)?.as_string()?;

        if format == b"fasta" {
            let input = args.get(kInput)?.as_input_file()?;
            Ok(Box::new(CMaskFastaReader::new(input, false, args.get("parse_seqids")?.has_value())?))
        } else if format == b"blastdb" {
            Ok(Box::new(CMaskBDBReader::new(args.get(kInput)?.as_string()?, false)?))
        } else {
            unreachable!("Unknown input format")
        }
    }

    /// Retrieves the output writer interface for the application
    fn x_get_writer(&self, args: &CArgs) -> Result<Box<dyn CMaskWriter>, CException> {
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
        } else if format.starts_with(b"maskinfo_asn1_bin") {
            let output = args.get(kOutput)?.as_output_file(CArgDescriptions::fBinary)?;
            Ok(Box::new(CMaskWriterBlastDbMaskInfo::new(output, format, 1, eBlast_filter_program_seg, &build_algorithm_parameters_string(args)?)?))
        } else if format.starts_with(b"maskinfo_") {
            let output = args.get(kOutput)?.as_output_file(0)?;
            Ok(Box::new(CMaskWriterBlastDbMaskInfo::new(output, format, 1, eBlast_filter_program_seg, &build_algorithm_parameters_string(args)?)?))
        } else {
            Err(CException::new(file!(), line!(), "runtime_error", 0, b"Unknown output format".to_vec()))
        }
    }

    /// The `try` block of `Run()`
    fn x_run(&self, args: &CArgs) -> Result<(), CException> {
        let masker = CSegMasker::new(args.get("window")?.as_integer()?, args.get("locut")?.as_double()?, args.get("hicut")?.as_double()?)?;

        let mut reader = self.x_get_reader(args)?;
        let mut writer = self.x_get_writer(args)?;

        while let Some(seq_entry) = reader.get_next_sequence()? {
            if matches!(seq_entry, CSeq_entry::e_not_set) {
                continue;
            }

            let scope = CScope::new();
            let seh = scope.add_top_level_seq_entry(&Arc::new(seq_entry), CObjectManager::kPriority_Default)?;
            let bioseq_handle = &seh[0];
            let sequence_data = bioseq_handle.get_seq_vector(EVectorCoding::eCoding_Ncbi, eNa_strand_unknown)?;
            let masks = masker.mask(&sequence_data)?;
            writer.print(bioseq_handle, &masks, args.get("parse_seqids")?.has_value())?;
        }
        Ok(())
    }
}

impl CNcbiApplication for SegMaskerApplication {
    fn get_version(&self) -> string {
        b"1.0.0".to_vec()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideVersion | CArgDescriptions::fHideDryRun);

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), USAGE_LINE, 78);

        arg_desc.set_current_group("Input/output options");
        arg_desc.add_default_key(kInput, "input_file_name", "input file name", eInputFile, "-")?;
        arg_desc.add_default_key(kOutput, "output_file_name", "output file name", eOutputFile, "-")?;
        arg_desc.add_default_key(kInputFormat, "input_format", "controls the format of the masker input", eString, kInputFormats[0])?;
        let mut strings_allowed = CArgAllow_Strings::new(&[]);
        for format in kInputFormats {
            strings_allowed.allow(format);
        }
        arg_desc.set_constraint(kInputFormat, strings_allowed)?;
        arg_desc.add_flag("parse_seqids", "Parse Seq-ids in FASTA input", true)?;

        arg_desc.add_default_key(kOutputFormat, "output_format", "controls the format of the masker output", eString, kOutputFormats[0])?;
        let mut strings_allowed = CArgAllow_Strings::new(&[]);
        for format in kOutputFormats {
            strings_allowed.allow(format);
        }
        arg_desc.set_constraint(kOutputFormat, strings_allowed)?;

        arg_desc.set_current_group("SEG algorithm options");
        arg_desc.add_default_key("window", "integer_value", "SEG window", eInteger, kSegWindow.to_string())?;
        arg_desc.add_default_key("locut", "float_value", "SEG locut", eDouble, NStr::double_to_string(kSegLocut))?;
        arg_desc.add_default_key("hicut", "float_value", "SEG hicut", eDouble, NStr::double_to_string(kSegHicut))?;

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut retval = 0;

        if let Err(e) = self.x_run(args) {
            if e.is_std() {
                return Err(e);
            }
            eprintln!("{}", String::from_utf8_lossy(&e.what()));
            retval = 1;
        }
        Ok(retval)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    let status = app_main(&mut SegMaskerApplication);
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
