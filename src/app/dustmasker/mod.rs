//! app/dustmasker/main and dust_mask_app: `dustmasker` masks low complexity regions by the symmetric DUST algorithm.
#![allow(non_camel_case_types, non_snake_case, non_upper_case_globals)]
use ncbi_toolkit::NCBI_THROW;
use crate::algo::dustmask::symdust::CSymDustMasker;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::EType::*;
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use ncbi_toolkit::objtools::seqmasks_io::mask_bdb_reader::CMaskBDBReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_cmdline_args::*;
use ncbi_toolkit::objtools::seqmasks_io::mask_fasta_reader::CMaskFastaReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_reader::CMaskReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer::{CMaskWriter, TMaskList, TMaskedInterval};
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_blastdb_maskinfo::{CMaskWriterBlastDbMaskInfo, build_algorithm_parameters_string};
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_fasta::CMaskWriterFasta;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_int::CMaskWriterInt;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_seqloc::CMaskWriterSeqLoc;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_tab::CMaskWriterTabular;
use ncbi_toolkit::serial::CUnassignedMember;
use std::sync::Arc;

const USAGE_LINE: &str = "Low complexity region masker based on Symmetric DUST algorithm";

fn runtime_error(line: u32, msg: &str) -> CException {
    CException::new(file!(), line, "runtime_error", 0, msg.into())
}

struct CDustMaskApplication;

impl CDustMaskApplication {
    fn x_get_writer(&self, args: &CArgs) -> Result<Box<dyn CMaskWriter>, CException> {
        let format = args.get(kOutputFormat)?.as_string()?;

        if args.get("hard_masking")?.as_boolean()? && format != b"fasta" {
            return Err(runtime_error(line!(), "Hard masking can only be applied for fasta output"));
        }

        if format == b"interval" {
            let output = args.get(kOutput)?.as_output_file(0)?;
            Ok(Box::new(CMaskWriterInt::new(output)))
        } else if format == b"acclist" {
            let output = args.get(kOutput)?.as_output_file(0)?;
            Ok(Box::new(CMaskWriterTabular::new(output)))
        } else if format == b"fasta" {
            let output = args.get(kOutput)?.as_output_file(0)?;
            let hard_masking = args.get("hard_masking")?.as_boolean()?;
            Ok(Box::new(CMaskWriterFasta::new(output, hard_masking)))
        } else if format.starts_with(b"seqloc_asn1_binary") {
            let output = args.get(kOutput)?.as_output_file(CArgDescriptions::fBinary)?;
            Ok(Box::new(CMaskWriterSeqLoc::new(output, format)?))
        } else if format.starts_with(b"seqloc_") {
            let output = args.get(kOutput)?.as_output_file(0)?;
            Ok(Box::new(CMaskWriterSeqLoc::new(output, format)?))
        } else if format.starts_with(b"maskinfo_asn1_bin") {
            let output = args.get(kOutput)?.as_output_file(CArgDescriptions::fBinary)?;
            Ok(Box::new(CMaskWriterBlastDbMaskInfo::new(output, format, 2, eBlast_filter_program_dust, &build_algorithm_parameters_string(args)?)?))
        } else if format.starts_with(b"maskinfo_") {
            let output = args.get(kOutput)?.as_output_file(0)?;
            Ok(Box::new(CMaskWriterBlastDbMaskInfo::new(output, format, 2, eBlast_filter_program_dust, &build_algorithm_parameters_string(args)?)?))
        } else {
            Err(runtime_error(line!(), "Unknown output format"))
        }
    }

    fn x_get_reader(&self, args: &CArgs) -> Result<Box<dyn CMaskReader>, CException> {
        let format = args.get(kInputFormat)?.as_string()?;

        if format == b"fasta" {
            let input_stream = args.get(kInput)?.as_input_file()?;
            Ok(Box::new(CMaskFastaReader::new(input_stream, true, args.get("parse_seqids")?.has_value())?))
        } else if format == b"blastdb" {
            Ok(Box::new(CMaskBDBReader::new(args.get(kInput)?.as_string()?, true)?))
        } else {
            Err(runtime_error(line!(), "Unknown input format"))
        }
    }
}

/// The runs of more than `MAX_Ns` Ns, and one at the start or the end
fn s_FindSegmentWithLongNs(MAX_Ns: u32, seq: &CSeqVector) -> Result<TMaskList, CException> {
    let mut NsRange = TMaskList::new();
    let mut pos = 0u32;
    let mut Ns = 0u32;
    let mut itr = seq.begin()?;
    while itr.get_pos() != seq.size() {
        if itr.get()? == 78 {
            Ns += 1;
        } else {
            if Ns > 0 {
                if Ns > MAX_Ns || pos == 0 {
                    NsRange.push((pos, pos + Ns - 1));
                }
                pos += Ns;
                Ns = 0;
            }
            pos += 1;
        }
        itr.next()?;
    }
    if Ns > 0 {
        NsRange.push((pos, pos + Ns - 1));
    }
    Ok(NsRange)
}

fn s_InsertMerge(list: &mut TMaskList, new_mask: TMaskedInterval, linker: u32) {
    if let Some(back) = list.last_mut()
        && back.1.wrapping_add(linker) == new_mask.0
    {
        back.1 = new_mask.1;
        return;
    }
    list.push(new_mask);
}

fn GetDustMasks_SkipNs(seq: &CSeqVector, level: u32, window: u32, linker: u32) -> Result<TMaskList, CException> {
    let mut duster = CSymDustMasker::new(level, window, linker);
    let NsRange = s_FindSegmentWithLongNs(window, seq)?;
    if NsRange.is_empty() {
        return duster.mask(seq);
    }

    let mut rv = TMaskList::new();
    let mut seq_start: TSeqPos = 0;
    for itr in &NsRange {
        if itr.0 == 0 {
            seq_start = itr.1 + 1;
            rv.push(*itr);
            continue;
        } else {
            let s_mask = duster.mask_range(seq, seq_start, itr.0 - 1)?;
            if !s_mask.is_empty() {
                s_InsertMerge(&mut rv, s_mask[0], linker);
                if s_mask.len() > 1 {
                    rv.extend(&s_mask[1..]);
                }
                s_InsertMerge(&mut rv, *itr, linker);
            } else {
                rv.push(*itr);
            }
            seq_start = itr.1 + 1;
        }
    }

    if seq_start < seq.size() {
        let s_mask = duster.mask_range(seq, seq_start, seq.size() - 1)?;
        if !s_mask.is_empty() {
            s_InsertMerge(&mut rv, s_mask[0], linker);
            if s_mask.len() > 1 {
                rv.extend(&s_mask[1..]);
            }
        }
    }
    Ok(rv)
}

impl CNcbiApplication for CDustMaskApplication {
    fn get_version(&self) -> string {
        b"1.0.0".to_vec()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideVersion | CArgDescriptions::fHideDryRun);
        let mut arg_desc = CArgDescriptions::new();

        // Set the program description
        arg_desc.set_usage_context(app.get_program_basename(), USAGE_LINE, 78);

        // Adding command line arguments descriptions
        arg_desc.add_default_key(kInput, "input_file_name", "input file name", eInputFile, "-")?;
        arg_desc.add_default_key(kOutput, "output_file_name", "output file name", eOutputFile, "-")?;
        arg_desc.add_default_key("window", "window_size", "DUST window length", eInteger, "64")?;
        arg_desc.add_default_key("level", "level", "DUST level (score threshold for subwindows)", eInteger, "20")?;
        arg_desc.add_default_key("linker", "linker", "DUST linker (how close masked intervals should be to get merged together).", eInteger, "1")?;
        arg_desc.add_default_key(kInputFormat, "input_format", "input format (possible values: fasta, blastdb)", eString, kInputFormats[0])?;
        arg_desc.add_default_key(kOutputFormat, "output_format", "output format", eString, kOutputFormats[0])?;
        arg_desc.add_flag("parse_seqids", "Parse Seq-ids in FASTA input", true)?;
        arg_desc.add_flag("hard_masking", "Use hard masking for fasta outfmt", true)?;
        let mut strings_allowed = CArgAllow_Strings::new(&[]);
        for format in kOutputFormats {
            strings_allowed.allow(format);
        }
        strings_allowed.allow("acclist");
        arg_desc.set_constraint(kOutputFormat, strings_allowed)?;

        // Parse the arguments according to descriptions.
        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        // Set up the input and output streams.
        let output_stream = args.get(kOutput)?.as_output_file(0)?;

        // Set up the duster object. (The original makes one that it doesn't use.)
        let level = args.get("level")?.as_integer()? as u32;
        let window = args.get("window")?.as_integer()? as u32;
        let linker = args.get("linker")?.as_integer()? as u32;

        // Now process each input sequence in a loop.
        let mut writer = self.x_get_writer(args)?;
        let mut reader = self.x_get_reader(args)?;
        while let Some(a_seq_entry) = reader.get_next_sequence()? {
            // `CBioseq_CI` fails for the empty entry that the reader makes for a sequence that is not in the database
            if matches!(a_seq_entry, CSeq_entry::e_not_set) {
                NCBI_THROW!(CUnassignedMember, eGet = "eGet", "Seq_entry.set");
            }

            let scope = CScope::new();
            let seh = scope.add_top_level_seq_entry(&Arc::new(a_seq_entry), CObjectManager::kPriority_Default)?;

            for bsh in seh.iter().filter(|bsh| bsh.is_na()) {
                if bsh.get_bioseq_length()? == 0 {
                    continue;
                }

                let data = bsh.get_seq_vector(EVectorCoding::eCoding_Iupac, eNa_strand_unknown)?;
                let res = GetDustMasks_SkipNs(&data, level, window, linker)?;
                writer.print(bsh, &res, args.get("parse_seqids")?.has_value())?;
            }
        }

        output_stream.flush();
        Ok(0)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    let status = app_main(&mut CDustMaskApplication);
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
