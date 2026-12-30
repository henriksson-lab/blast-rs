//! algo/blast/dbindex/makeindex: the program makembindex
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use ncbi_toolkit::STR;
use crate::algo::blast::dbindex::dbindex::*;
use crate::algo::blast::dbindex::sequence_istream::CSequenceIStream;
use crate::algo::blast::dbindex::sequence_istream_bdb::CSequenceIStreamBlastDB;
use crate::algo::blast::dbindex::sequence_istream_fasta::CSequenceIStreamFasta;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiargs::{EDependency::*, EType::*};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiOstream};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use std::ffi::c_ulong;
use std::sync::Arc;

struct CMkIndexApplication;

const USAGE_LINE: &str = "Create a BLAST database index.";

/// `cerr << s`
fn s_cerr(s: impl AsRef<[u8]>) {
    use std::io::Write;
    let _ = std::io::stderr().write_all(s.as_ref());
}

type TSuperHeader = CIndexSuperHeader<{ CIndexSuperHeader_Base::INDEX_FORMAT_VERSION_1 }>;

impl CNcbiApplication for CMkIndexApplication {
    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        let mut arg_desc = CArgDescriptions::new();
        arg_desc.set_usage_context(app.get_program_basename(), USAGE_LINE, 78);
        arg_desc.add_optional_key("input", "input_file_name", "input file name", eString)?;
        arg_desc.add_optional_key("output", "output_file_name", "output file name", eString)?;
        arg_desc.add_default_key("verbosity", "reporting_level", "how much to report", eString, "normal")?;
        arg_desc.add_optional_key("iformat", "input_format", "type of input used (default is \"blastdb\" for new style index, \"fasta\" for old style index)", eString)?;
        arg_desc.add_default_key("legacy", "use_legacy_index_format", "use legacy (0-terminated offset lists) dbindex format", eBoolean, "true")?;
        arg_desc.add_default_key("idmap", "generate_idmap", "generate id map for the sequences in the index", eBoolean, "false")?;
        arg_desc.add_optional_key("db_mask", "filtering_algorithm", "use the specified filtering algorithm from BLAST DB", eString)?;
        arg_desc.add_flag("show_filters", "show the info about available database filtering algorithms and exit", true)?;
        arg_desc.add_optional_key("nmer", "nmer_size", "length of the indexed words", eInteger)?;
        arg_desc.add_optional_key("ws_hint", "word_size_hint", "most likely word size used in searches", eInteger)?;
        arg_desc.add_optional_key("volsize", "volume_size", "size of an index volume in MB", eInteger)?;
        arg_desc.add_optional_key("stat", "statistics_file", "write index statistics into file with that name (for testing and debugging purposes only).", eString)?;
        arg_desc.add_optional_key("stride", "stride", "distance between stored database positions", eInteger)?;
        arg_desc.add_default_key("old_style_index", "boolean", "Use old style index (deprecated)", eBoolean, "false")?;
        arg_desc.set_constraint("verbosity", CArgAllow_Strings::new(&["quiet", "normal", "verbose"]))?;
        arg_desc.set_constraint("iformat", CArgAllow_Strings::new(&["fasta", "blastdb"]))?;
        arg_desc.set_constraint("volsize", CArgAllow_Integers::new(1, i32::MAX))?;
        arg_desc.set_constraint("stride", CArgAllow_Integers::new(1, i32::MAX))?;
        arg_desc.set_constraint("ws_hint", CArgAllow_Integers::new(1, i32::MAX))?;
        arg_desc.set_constraint("nmer", CArgAllow_Integers::new(8, 15))?;
        arg_desc.set_dependency("show_filters", eExcludes, "output");
        arg_desc.set_dependency("db_mask", eRequires, "input");
        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        set_diag_post_level(eDiag_Warning);
        let mut options = CDbIndex::default_s_options();
        let verbosity = args.get("verbosity")?.as_string()?;
        let old_style = args.get("old_style_index")?.as_boolean()?;

        if verbosity == b"quiet" {
            options.report_level = REPORT_QUIET;
        } else if verbosity == b"verbose" {
            options.report_level = REPORT_VERBOSE;
        }

        if args.is_set("volsize") {
            options.max_index_size = args.get("volsize")?.as_integer()? as c_ulong;
        }

        if args.is_set("stat") {
            options.stat_file_name = args.get("stat")?.as_string()?.clone();
        }

        if args.is_set("nmer") {
            options.hkey_width = args.get("nmer")?.as_integer()? as c_ulong;
        }

        options.legacy = args.get("legacy")?.as_boolean()?;
        options.idmap = args.get("idmap")?.as_boolean()?;

        if args.is_set("stride") {
            if options.legacy {
                err_post(eDiag_Warning, b"-stride has no effect upon legacy index creation");
            } else {
                options.stride = args.get("stride")?.as_integer()? as c_ulong;
            }
        }

        if args.is_set("ws_hint") {
            if options.legacy {
                err_post(eDiag_Warning, b"-ws_hint has no effect upon legacy index creation");
            } else {
                let mut ws_hint = args.get("ws_hint")?.as_integer()? as c_ulong;

                if ws_hint < options.hkey_width + options.stride - 1 {
                    ws_hint = options.hkey_width + options.stride - 1;
                    err_post(eDiag_Warning, format!("-ws_hint requested is too low. Setting to the minimum value of {ws_hint}").as_bytes());
                }

                options.ws_hint = ws_hint;
            }
        }

        let mut vol_num = 0;

        const orig_stop: TSeqNum = u32::MAX;
        let mut stop: TSeqNum = 0;

        let mut seqstream: Option<Box<dyn CSequenceIStream>> = None;

        let iformat: &[u8] = if args.is_set("iformat") {
            args.get("iformat")?.as_string()?
        } else if old_style {
            b"fasta"
        } else {
            b"blastdb"
        };

        if !old_style && iformat == b"fasta" {
            err_post(eDiag_Error, b"new style index requires input format 'blastdb'");
            std::process::exit(1);
        }

        if iformat == b"fasta" {
            if args.is_set("db_mask") {
                err_post(eDiag_Error, b"-db_mask requires -iformat blastdb");
                std::process::exit(1);
            }

            seqstream = Some(Box::new(if args.is_set("input") {
                CSequenceIStreamFasta::from_file(args.get("input")?.as_string()?)?
            } else {
                CSequenceIStreamFasta::from_stream(CNcbiIstream::cin())?
            }));
        } else if iformat == b"blastdb" {
            if args.is_set("input") {
                let input = args.get("input")?.as_string()?;
                if args.is_set("show_filters") {
                    let cout = CNcbiOstream::cout();
                    cout.write(STR!(CSequenceIStreamBlastDB::show_supported_filters(input)?, "\n"));
                    cout.flush();
                    return Ok(0);
                }

                if old_style {
                    seqstream = Some(Box::new(if args.is_set("db_mask") {
                        CSequenceIStreamBlastDB::from_algo_name(input, true, args.get("db_mask")?.as_string()?)?
                    } else {
                        CSequenceIStreamBlastDB::from_algo_id(input, false, 0)?
                    }));
                }
            } else {
                err_post(eDiag_Error, b"input format 'blastdb' requires -input option");
                std::process::exit(1);
            }
        } else {
            debug_assert!(false); // input format is something unexpected
        }

        // (The original checks here once more that db_mask comes with the format blastdb. It has left before if not.)

        if !old_style && iformat == b"blastdb" {
            if args.is_set("output") {
                err_post(eDiag_Warning, b"option 'output' is ignored for new style indices");
            }

            let mut db_vols: Vec<string> = vec![];
            {
                let ifname = args.get("input")?.as_string()?;
                let db = CSeqDB::new_range(ifname, ESeqType::eNucleotide, 0, 0, None, None)?;
                db.find_volume_paths(&mut db_vols, true);
            }

            let enable_mask = args.is_set("db_mask");
            let filter = if enable_mask { args.get("db_mask")?.as_string()?.clone() } else { string::new() };

            for dbv_name in &db_vols {
                let mut seqstream = CSequenceIStreamBlastDB::from_algo_name(dbv_name, enable_mask, &filter)?;
                let mut stop: TSeqNum = 0;
                let vol_num_seq = {
                    let db = CSeqDB::new_range(dbv_name, ESeqType::eNucleotide, 0, 0, None, None)?;
                    db.get_num_oids() as u32
                };

                let mut num_seq = 0u32;
                let mut num_vol = 0u32;
                vol_num = 0;

                loop {
                    let start = stop;
                    stop = orig_stop;
                    let os = STR!(dbv_name, format!(".{vol_num:02}.idx"));
                    vol_num += 1;
                    s_cerr(STR!("creating ", os, "..."));
                    CDbIndex::make_index(&mut seqstream, &os, start, &mut stop, &options)?;
                    num_seq = num_seq.wrapping_add(stop - start);

                    if start == stop {
                        s_cerr("removed (empty)\n");
                        break;
                    }
                    num_vol += 1;
                    s_cerr("done\n");
                    err_post(eDiag_Info, format!("generated index volume with OIDs: {start}--{stop}").as_bytes());
                }

                if num_seq != vol_num_seq {
                    err_post(
                        eDiag_Error,
                        format!("number of sequence reported by BLAST database volume ({vol_num_seq}) is not the same as in the index ({num_seq})").as_bytes(),
                    );
                    return Ok(1);
                }

                let shdr = TSuperHeader::new(num_seq, num_vol);
                shdr.save(&STR!(dbv_name, ".shd"));
                err_post(eDiag_Info, &STR!("index generated for BLAST database volume ", dbv_name, format!(" with {num_seq} sequences")));
            }

            return Ok(0);
        }

        // From here on it is an old style index. (The original's code for new ones below can't be reached.)
        let ofname_base = if args.is_set("show_filters") { string::new() } else { args.get("output")?.as_string()?.clone() };
        let mut seqstream = seqstream.expect("the input format is one of two");

        loop {
            let start = stop;
            stop = orig_stop;
            let os = STR!(ofname_base, format!(".{vol_num:02}.idx"));
            vol_num += 1;
            s_cerr(STR!("creating ", os, "..."));
            CDbIndex::make_index(&mut *seqstream, &os, start, &mut stop, &options)?;

            if start == stop {
                s_cerr("removed (empty)\n");
                break;
            }
            s_cerr("done\n");
        }

        Ok(0)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    std::process::exit(app_main(&mut CMkIndexApplication));
}
