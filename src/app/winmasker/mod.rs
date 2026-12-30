//! app/winmasker/main and win_mask_app: `windowmasker` masks repeats by the counts of words in a genome, makes the files with
//! these counts, and converts them.
#![allow(non_camel_case_types, non_snake_case, non_upper_case_globals)]
mod win_mask_sdust_masker;

use crate::algo::winmask::seq_masker::CSeqMasker;
use crate::algo::winmask::seq_masker::TMaskList;
use crate::algo::winmask::win_mask_config::{CWinMaskConfig, EAppType::*};
use crate::algo::winmask::win_mask_counts_converter::CWinMaskCountsConverter;
use crate::algo::winmask::win_mask_gen_counts::CWinMaskCountsGenerator;
use crate::algo::winmask::win_mask_util::consider;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, eDiag_Warning, err_post, set_diag_post_level};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::object_manager::{CObjectManager, EIsDefault::eDefault};
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::data_loaders::genbank::gbloader::{CGBDataLoader, CGBLoaderParams};
use std::sync::Arc;
use win_mask_sdust_masker::CSDustMasker;

const USAGE_LINE: &str = "Window based sequence masker";

struct CWinMaskApplication;

impl CNcbiApplication for CWinMaskApplication {
    fn get_version(&self) -> string {
        b"1.0.0".to_vec()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideVersion | CArgDescriptions::fHideDryRun);
        let mut arg_desc = CArgDescriptions::new();

        // Set the program description
        arg_desc.set_usage_context(app.get_program_basename(), USAGE_LINE, 78);

        CWinMaskConfig::add_win_mask_args(&mut arg_desc, eAny, true)?;

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        set_diag_post_level(eDiag_Warning);
        // Read and validate configuration values.
        let mut a_config = CWinMaskConfig::new(args, eAny, true)?;

        if a_config.app_type == eConvertCounts {
            if a_config.output == b"-" {
                let converter = CWinMaskCountsConverter::new_stream(&a_config.input, CNcbiOstream::cout().clone(), &a_config.sformat(), &a_config.metadata)?;
                return converter.convert();
            } else {
                let converter = CWinMaskCountsConverter::new(&a_config.input, &a_config.output, &a_config.sformat(), &a_config.metadata)?;
                return converter.convert();
            }
        }

        if a_config.iformatstr == b"seqids" {
            CGBDataLoader::register_in_object_manager(CObjectManager::get_instance(), &CGBLoaderParams::default(), eDefault, CObjectManager::kPriority_NotSet)?;
        }

        // Branch away immediately if the statistics computation is requested.
        if a_config.app_type == eComputeCounts {
            let ids = a_config.ids.as_deref();
            let exclude_ids = a_config.exclude_ids.as_deref();
            if a_config.output == b"-" {
                let mut cg = CWinMaskCountsGenerator::new_stream(
                    &a_config.input,
                    CNcbiOstream::cout().clone(),
                    &a_config.iformatstr,
                    &a_config.sformat(),
                    &a_config.th,
                    a_config.mem,
                    a_config.unit_size,
                    a_config.genome_size,
                    a_config.min_score,
                    a_config.max_score,
                    a_config.checkdup,
                    a_config.fa_list,
                    ids,
                    exclude_ids,
                    a_config.use_ba,
                    &a_config.metadata,
                    a_config.t_low_pct,
                    a_config.t_extend_pct,
                    a_config.t_thres_pct,
                    a_config.t_high_pct,
                )?;
                cg.generate()?;
            } else {
                let mut cg = CWinMaskCountsGenerator::new(
                    &a_config.input,
                    &a_config.output,
                    &a_config.iformatstr,
                    &a_config.sformat(),
                    &a_config.th,
                    a_config.mem,
                    a_config.unit_size,
                    a_config.genome_size,
                    a_config.min_score,
                    a_config.max_score,
                    a_config.checkdup,
                    a_config.fa_list,
                    ids,
                    exclude_ids,
                    a_config.use_ba,
                    &a_config.metadata,
                    a_config.t_low_pct,
                    a_config.t_extend_pct,
                    a_config.t_thres_pct,
                    a_config.t_high_pct,
                )?;
                cg.generate()?;
            }
            return Ok(0);
        }

        if a_config.iformatstr == b"seqids" {
            err_post(eDiag_Error, b"windowmasker with seqids input not implemented yet");
            return Ok(1);
        }

        let mut the_reader = a_config.reader()?;
        let mut the_writer = a_config.writer.take().expect("made for masking");
        let the_masker = CSeqMasker::new(
            &a_config.lstat_name,
            a_config.window_size,
            a_config.window_step,
            a_config.unit_step,
            a_config.textend,
            a_config.cutoff_score,
            a_config.max_score,
            a_config.min_score,
            a_config.set_max_score,
            a_config.set_min_score,
            a_config.merge_pass,
            a_config.merge_cutoff_score,
            a_config.abs_merge_cutoff_dist,
            a_config.mean_merge_cutoff_dist,
            a_config.merge_unit_step,
            &a_config.trigger,
            a_config.tmin_count,
            a_config.discontig,
            a_config.pattern,
            a_config.use_ba,
            a_config.t_low_pct,
            a_config.t_extend_pct,
            a_config.t_thres_pct,
            a_config.t_high_pct,
        )?;
        let mut duster = None;
        let ids = a_config.ids.as_deref();
        let exclude_ids = a_config.exclude_ids.as_deref();

        if a_config.app_type == eGenerateMasksWithDuster {
            duster = Some(CSDustMasker::new(a_config.dust_window, a_config.dust_level, a_config.dust_linker));
        }

        let parse_seqids = args.get("parse_seqids")?.has_value();

        // The original also counts the positions, for messages of the debug version.
        while let Some(a_seq_entry) = the_reader.get_next_sequence()? {
            if matches!(a_seq_entry, CSeq_entry::e_not_set) {
                continue;
            }

            let scope = CScope::new();
            let seh = scope.add_top_level_seq_entry(&Arc::new(a_seq_entry), CObjectManager::kPriority_Default)?;
            for bsh in seh.iter().filter(|bsh| bsh.is_na()) {
                if bsh.get_bioseq_length()? == 0 {
                    continue;
                }

                if consider(bsh, ids, exclude_ids)? {
                    let data = bsh.get_seq_vector(EVectorCoding::eCoding_Iupac, eNa_strand_unknown)?;
                    let mut mask_info: TMaskList = the_masker.mask(&data)?;

                    if let Some(duster) = &mut duster {
                        // Dust and merge with mask_info
                        let dust_info = duster.mask(&data, &mask_info)?;
                        CSeqMasker::merge_mask_info(&mut mask_info, &dust_info);
                    }

                    the_writer.print(bsh, &mask_info, parse_seqids)?;
                }
            }
        }
        Ok(0)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    let status = app_main(&mut CWinMaskApplication);
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
