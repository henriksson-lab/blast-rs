//! app/blastdb/convert2blastmask: converts lower-case masking in FASTA to the file formats that makeblastdb reads.
#![allow(non_camel_case_types, non_snake_case)]
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::EType::*;
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::{CTempString, NStr};
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstreamRef, CNcbiOstream};
use ncbi_toolkit::corelib::ncbitime::{CStopWatch, EStart};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::readers::fasta::{CFastaReader, EPosType::ePosWithGaps, IFastaReader};
use ncbi_toolkit::objtools::seqmasks_io::mask_writer::TMaskList;
use ncbi_toolkit::objtools::seqmasks_io::mask_writer_blastdb_maskinfo::CMaskWriterBlastDbMaskInfo;
use ncbi_toolkit::util::line_reader::CBufferedLineReader;
use std::sync::Arc;

/// Class to extract masks from a FASTA file
struct CMaskFromFasta {
    m_Reader: CFastaReader,
    m_hasMask: bool,
    m_mask: TMaskList,
    m_from: TSeqPos,
}

impl CMaskFromFasta {
    fn new(input: CNcbiIstreamRef, parse_seqids: bool) -> Result<Self, CException> {
        let flags = if parse_seqids { 0 } else { CFastaReader::fNoParseID };
        Ok(CMaskFromFasta { m_Reader: CFastaReader::new(Box::new(CBufferedLineReader::new(input)?), flags), m_hasMask: false, m_mask: TMaskList::new(), m_from: 0 })
    }

    fn has_mask(&self) -> bool {
        self.m_hasMask
    }

    fn get_mask(&self) -> &TMaskList {
        &self.m_mask
    }

    fn get_next_sequence(&mut self) -> Result<bool, CException> {
        self.m_hasMask = false;
        self.m_mask.clear();
        if self.m_Reader.at_eof() {
            return Ok(false);
        }
        self.m_Reader.save_mask();
        self.read_one_seq()?;
        Ok(true)
    }
}

impl IFastaReader for CMaskFromFasta {
    fn fasta(&mut self) -> &mut CFastaReader {
        &mut self.m_Reader
    }

    /// Lines with intervals are read too. As in the original each line that starts with a digit is one of these: its test
    /// `s.find('-') > 0` is also true if there is no `-`.
    fn parse_data_line(&mut self, s: CTempString) -> Result<(), CException> {
        if s[0].is_ascii_digit() && s.iter().position(|&c| c == b'-') != Some(0) {
            let (s1, s2, _) = NStr::split_in_two(s, b"-");
            self.m_hasMask = true;
            let from = NStr::string_to_uint(NStr::truncate_spaces(s1.as_ref()), 0, 10)?;
            let to = NStr::string_to_uint(NStr::truncate_spaces(s2.as_ref()), 0, 10)?;
            self.m_mask.push((from, to));
            self.fasta_parse_data_line(b"A")
        } else {
            self.fasta_parse_data_line(s)
        }
    }

    fn x_open_mask(&mut self) {
        self.fasta_x_open_mask();
        self.m_from = self.m_Reader.get_current_pos(ePosWithGaps);
    }

    fn x_close_mask(&mut self) {
        self.fasta_x_close_mask();
        self.m_hasMask = true;
        self.m_mask.push((self.m_from, self.m_Reader.get_current_pos(ePosWithGaps).wrapping_sub(1)));
    }
}

const USAGE_LINE: &str = "Convert masking information in lower-case masked FASTA input to file formats suitable for makeblastdb";

struct CConvert2BlastMaskApplication {
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

impl Drop for CConvert2BlastMaskApplication {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed());
    }
}

impl CConvert2BlastMaskApplication {
    fn new() -> Result<Self, CException> {
        let mut app = CConvert2BlastMaskApplication { m_UsageReport: CBlastUsageReport::new()?, m_StopWatch: CStopWatch::new(EStart::eStart) };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
            app.m_UsageReport.add_param(EUsageParams::eProgram, "convert2blastmask");
        }
        Ok(app)
    }

    /// Retrieves the sequence reader interface
    fn x_get_reader(&self, args: &CArgs) -> Result<CMaskFromFasta, CException> {
        let input = args.get("in")?.as_input_file()?;
        CMaskFromFasta::new(input, args.get("parse_seqids")?.has_value())
    }

    /// Retrieves the output writer interface
    fn x_get_writer(&self, args: &CArgs) -> Result<CMaskWriterBlastDbMaskInfo, CException> {
        let format = args.get("outfmt")?.as_string()?;
        let output = args.get("out")?.as_output_file(0)?;
        let algo = args.get("masking_algorithm")?.as_string()?.to_ascii_lowercase();
        let prog = match &algo[..] {
            b"not_set" => eBlast_filter_program_not_set,
            b"dust" => eBlast_filter_program_dust,
            b"seg" => eBlast_filter_program_seg,
            b"windowmasker" => eBlast_filter_program_windowmasker,
            b"repeat" => eBlast_filter_program_repeat,
            _ => eBlast_filter_program_other,
        };

        CMaskWriterBlastDbMaskInfo::new(
            output, format, 0, // default is 0
            prog, args.get("masking_options")?.as_string()?,
        )
    }

    fn x_run(&self, args: &CArgs) -> Result<(), CException> {
        let mut reader = self.x_get_reader(args)?;
        let mut writer = self.x_get_writer(args)?;

        while reader.get_next_sequence()? {
            if reader.has_mask() {
                writer.print_id(reader.m_Reader.get_best_id()?, reader.get_mask());
            }
        }
        Ok(())
    }

    fn x_add_cmd_options(&mut self, args: &CArgs) -> Result<(), CException> {
        if args.get("masking_algorithm")?.has_value() {
            self.m_UsageReport.add_param(EUsageParams::eMaskAlgo, args.get("masking_algorithm")?.as_string()?);
        }
        if args.get("outfmt")?.has_value() {
            self.m_UsageReport.add_param(EUsageParams::eOutputFmt, args.get("outfmt")?.as_string()?);
        }
        if args.get("parse_seqids")?.has_value() {
            self.m_UsageReport.add_param(EUsageParams::eParseSeqIDs, &true);
        }
        Ok(())
    }
}

impl CNcbiApplication for CConvert2BlastMaskApplication {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(
            CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun,
        );

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), USAGE_LINE, 78);

        arg_desc.add_default_key("in", "input_file_name", "Input file name", eInputFile, "-")?;
        arg_desc.add_default_key("out", "output_file_name", "Output file name", eOutputFile, "-")?;
        arg_desc.add_default_key("outfmt", "output_format", "Output file format", eString, "maskinfo_asn1_text")?;
        arg_desc.set_constraint("outfmt", CArgAllow_Strings::new(&["maskinfo_asn1_text", "maskinfo_asn1_bin", "maskinfo_xml", "interval"]))?;

        arg_desc.add_flag("parse_seqids", "Parse Seq-ids in FASTA input", true)?;

        arg_desc.add_key(
            "masking_algorithm",
            "mask_program_name",
            "Masking algorithm name (e.g.: dust, seg, windowmasker, repeat). Use 'other' for user-defined type",
            eString,
            0,
        )?;
        arg_desc.add_key(
            "masking_options",
            "mask_program_options",
            "Masking algorithm options to create the masked input (free text to describe/include (command line) options used to create the masking)",
            eString,
            0,
        )?;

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

        self.x_add_cmd_options(args)?;
        self.m_UsageReport.add_param(EUsageParams::eExitStatus, &retval);
        Ok(retval)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CConvert2BlastMaskApplication::new());
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
