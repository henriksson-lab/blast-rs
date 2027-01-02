//! Options of all programs and tasks: defaults, setters, validation, filter strings, their remote form.
use blast_oracle_cxx::*;
use blast_rs::algo::blast::core::blast_options::*;
use common::{c_str, set};
use ncbi_toolkit::STR;
use blast_rs::algo::blast::api::blast_advprot_options::CBlastAdvancedProteinOptionsHandle;
use blast_rs::algo::blast::api::blast_aux::*;
use blast_rs::algo::blast::api::blast_memento_priv::CEffectiveSearchSpacesMemento;
use blast_rs::algo::blast::api::blast_nucl_options::CBlastNucleotideOptionsHandle;
use blast_rs::algo::blast::api::blast_options::*;
use blast_rs::algo::blast::api::blast_options_handle::*;
use blast_rs::algo::blast::api::blast_prot_options::CBlastProteinOptionsHandle;
use blast_rs::algo::blast::api::blast_types::*;
use blast_rs::algo::blast::api::blastp_kmer_options::CBlastpKmerOptionsHandle;
use blast_rs::algo::blast::api::disc_nucl_options::CDiscNucleotideOptionsHandle;
use blast_rs::algo::blast::api::magicblast_options::CMagicBlastOptionsHandle;
use blast_rs::algo::blast::core::blast_program::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::blast::*;
use ncbi_toolkit::serial::objistrasnb::eFNP_Allow;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use std::ffi::{CStr, CString};

mod common;

type R = Result<(), CException>;

/// All options with a getter and a setter. Kinds: Int, Double, Bool, String, Enum, Char, Unsigned, Long
const OPTIONS: &[(&str, u8)] = &[
    ("LookupTableType", b'E'),
    ("WordSize", b'I'),
    ("WordThreshold", b'D'),
    ("MBTemplateLength", b'C'),
    ("MBTemplateType", b'C'),
    ("LookupTableStride", b'U'),
    ("LookupDbFilter", b'B'),
    ("MaxDbWordCount", b'C'),
    ("MaskAtHash", b'B'),
    ("DustFiltering", b'B'),
    ("DustFilteringLevel", b'I'),
    ("DustFilteringWindow", b'I'),
    ("DustFilteringLinker", b'I'),
    ("SegFiltering", b'B'),
    ("SegFilteringWindow", b'I'),
    ("SegFilteringLocut", b'D'),
    ("SegFilteringHicut", b'D'),
    ("RepeatFiltering", b'B'),
    ("RepeatFilteringDB", b'S'),
    ("WindowMaskerTaxId", b'I'),
    ("WindowMaskerDatabase", b'S'),
    ("ReadQualityFiltering", b'B'),
    ("ReadMaxFractionAmbiguous", b'D'),
    ("ReadMinDimerEntropy", b'I'),
    ("StrandOption", b'E'),
    ("QueryGeneticCode", b'I'),
    ("WindowSize", b'I'),
    ("OffDiagonalRange", b'I'),
    ("XDropoff", b'D'),
    ("GapXDropoff", b'D'),
    ("GapXDropoffFinal", b'D'),
    ("GapTrigger", b'D'),
    ("GapExtnAlgorithm", b'E'),
    ("GapTracebackAlgorithm", b'E'),
    ("CompositionBasedStats", b'E'),
    ("SmithWatermanMode", b'B'),
    ("UnifiedP", b'I'),
    ("MaxMismatches", b'I'),
    ("MismatchWindow", b'I'),
    ("Chaining", b'B'),
    ("HitlistSize", b'I'),
    ("MaxNumHspPerSequence", b'I'),
    ("MaxHspsPerSubject", b'I'),
    ("CullingLimit", b'I'),
    ("BestHitOverhang", b'D'),
    ("BestHitScoreEdge", b'D'),
    ("EvalueThreshold", b'D'),
    ("CutoffScore", b'I'),
    ("PercentIdentity", b'D'),
    ("MaxEditDistance", b'I'),
    ("QueryCovHspPerc", b'D'),
    ("MinDiagSeparation", b'I'),
    ("SumStatisticsMode", b'B'),
    ("LongestIntronLength", b'I'),
    ("GappedMode", b'B'),
    ("MaskLevel", b'I'),
    ("ComplexityAdjMode", b'B'),
    ("LowScorePerc", b'D'),
    ("Paired", b'B'),
    ("SpliceAlignments", b'B'),
    ("MatrixName", b'S'),
    ("MatchReward", b'I'),
    ("MismatchPenalty", b'I'),
    ("GapOpeningCost", b'I'),
    ("GapExtensionCost", b'I'),
    ("FrameShiftPenalty", b'I'),
    ("OutOfFrameMode", b'B'),
    ("DbLength", b'L'),
    ("DbSeqNum", b'U'),
    ("EffectiveSearchSpace", b'L'),
    ("DbGeneticCode", b'I'),
    ("InclusionThreshold", b'D'),
    ("PseudoCount", b'I'),
    ("IgnoreMsaMaster", b'B'),
    ("DomainInclusionThreshold", b'D'),
];

fn num(v: f64) -> String {
    format!("{:016x}", v.to_bits())
}

fn string(s: Option<&CStr>) -> String {
    s.map_or("null".into(), |s| format!("'{}'", s.to_str().unwrap()))
}

fn line(out: &mut Vec<u8>, name: &str, v: String) {
    out.extend(format!("{name} {v}\n").bytes());
}

/// The memory of a structure: these members, and 0 for the others and between them
macro_rules! bytes {
    ($out:expr, $name:expr, $x:expr, $t:ident: $($f:ident),*) => {{
        let (x, mut memory): (&$t, _) = (&$x, [0u8; size_of::<$t>()]);
        $(std::ptr::copy_nonoverlapping((&raw const x.$f).cast::<u8>(), memory.as_mut_ptr().add(std::mem::offset_of!($t, $f)), size_of_val(&x.$f));)*
        line($out, $name, memory.iter().map(|b| format!("{b:02x}")).collect());
    }};
}

fn dump(out: &mut Vec<u8>, o: &CBlastOptions) {
    line(out, "Program", format!("{} {} {}", o.get_program(), o.get_program_type() as i32, o.is_iterative_search() as i32));
    line(out, "LookupTableType", o.get_lookup_table_type().to_string());
    line(out, "WordSize", o.get_word_size().to_string());
    line(out, "WordThreshold", num(o.get_word_threshold()));
    line(out, "MBTemplateLength", o.get_mb_template_length().to_string());
    line(out, "MBTemplateType", o.get_mb_template_type().to_string());
    line(out, "LookupTableStride", o.get_lookup_table_stride().to_string());
    line(out, "LookupDbFilter", (o.get_lookup_db_filter() as i32).to_string());
    line(out, "MaxDbWordCount", o.get_max_db_word_count().to_string());
    line(out, "MaskAtHash", (o.get_mask_at_hash() as i32).to_string());
    line(out, "DustFiltering", (o.get_dust_filtering() as i32).to_string());
    line(out, "DustFilteringLevel", o.get_dust_filtering_level().to_string());
    line(out, "DustFilteringWindow", o.get_dust_filtering_window().to_string());
    line(out, "DustFilteringLinker", o.get_dust_filtering_linker().to_string());
    line(out, "SegFiltering", (o.get_seg_filtering() as i32).to_string());
    line(out, "SegFilteringWindow", o.get_seg_filtering_window().to_string());
    line(out, "SegFilteringLocut", num(o.get_seg_filtering_locut()));
    line(out, "SegFilteringHicut", num(o.get_seg_filtering_hicut()));
    line(out, "RepeatFiltering", (o.get_repeat_filtering() as i32).to_string());
    line(out, "RepeatFilteringDB", string(o.get_repeat_filtering_db().as_deref()));
    line(out, "WindowMaskerTaxId", o.get_window_masker_tax_id().to_string());
    line(out, "WindowMaskerDatabase", string(o.get_window_masker_database().as_deref()));
    line(out, "ReadQualityFiltering", (o.get_read_quality_filtering() as i32).to_string());
    line(out, "ReadMaxFractionAmbiguous", num(o.get_read_max_fraction_ambiguous()));
    line(out, "ReadMinDimerEntropy", o.get_read_min_dimer_entropy().to_string());
    line(out, "StrandOption", o.get_strand_option().to_string());
    line(out, "QueryGeneticCode", o.get_query_genetic_code().to_string());
    line(out, "WindowSize", o.get_window_size().to_string());
    line(out, "OffDiagonalRange", o.get_off_diagonal_range().to_string());
    line(out, "XDropoff", num(o.get_x_dropoff()));
    line(out, "GapXDropoff", num(o.get_gap_x_dropoff()));
    line(out, "GapXDropoffFinal", num(o.get_gap_x_dropoff_final()));
    line(out, "GapTrigger", num(o.get_gap_trigger()));
    line(out, "GapExtnAlgorithm", o.get_gap_extn_algorithm().to_string());
    line(out, "GapTracebackAlgorithm", o.get_gap_traceback_algorithm().to_string());
    line(out, "CompositionBasedStats", o.get_composition_based_stats().to_string());
    line(out, "SmithWatermanMode", (o.get_smith_waterman_mode() as i32).to_string());
    line(out, "UnifiedP", o.get_unified_p().to_string());
    line(out, "MaxMismatches", o.get_max_mismatches().to_string());
    line(out, "MismatchWindow", o.get_mismatch_window().to_string());
    line(out, "Chaining", (o.get_chaining() as i32).to_string());
    line(out, "HitlistSize", o.get_hitlist_size().to_string());
    line(out, "MaxNumHspPerSequence", o.get_max_num_hsp_per_sequence().to_string());
    line(out, "MaxHspsPerSubject", o.get_max_hsps_per_subject().to_string());
    line(out, "CullingLimit", o.get_culling_limit().to_string());
    line(out, "BestHitOverhang", num(o.get_best_hit_overhang()));
    line(out, "BestHitScoreEdge", num(o.get_best_hit_score_edge()));
    line(out, "EvalueThreshold", num(o.get_evalue_threshold()));
    line(out, "CutoffScore", o.get_cutoff_score().to_string());
    line(out, "PercentIdentity", num(o.get_percent_identity()));
    line(out, "MaxEditDistance", o.get_max_edit_distance().to_string());
    line(out, "QueryCovHspPerc", num(o.get_query_cov_hsp_perc()));
    line(out, "MinDiagSeparation", o.get_min_diag_separation().to_string());
    line(out, "SumStatisticsMode", (o.get_sum_statistics_mode() as i32).to_string());
    line(out, "LongestIntronLength", o.get_longest_intron_length().to_string());
    line(out, "GappedMode", (o.get_gapped_mode() as i32).to_string());
    line(out, "MaskLevel", o.get_mask_level().to_string());
    line(out, "ComplexityAdjMode", (o.get_complexity_adj_mode() as i32).to_string());
    line(out, "LowScorePerc", num(o.get_low_score_perc()));
    line(out, "Paired", (o.get_paired() as i32).to_string());
    line(out, "SpliceAlignments", (o.get_splice_alignments() as i32).to_string());
    line(out, "MatrixName", string(o.get_matrix_name().as_deref()));
    line(out, "MatchReward", o.get_match_reward().to_string());
    line(out, "MismatchPenalty", o.get_mismatch_penalty().to_string());
    line(out, "GapOpeningCost", o.get_gap_opening_cost().to_string());
    line(out, "GapExtensionCost", o.get_gap_extension_cost().to_string());
    line(out, "FrameShiftPenalty", o.get_frame_shift_penalty().to_string());
    line(out, "OutOfFrameMode", (o.get_out_of_frame_mode() as i32).to_string());
    line(out, "DbLength", o.get_db_length().to_string());
    line(out, "DbSeqNum", o.get_db_seq_num().to_string());
    line(out, "EffectiveSearchSpace", o.get_effective_search_space().to_string());
    line(out, "DbGeneticCode", o.get_db_genetic_code().to_string());
    line(out, "InclusionThreshold", num(o.get_inclusion_threshold()));
    line(out, "PseudoCount", o.get_pseudo_count().to_string());
    line(out, "IgnoreMsaMaster", (o.get_ignore_msa_master() as i32).to_string());
    line(out, "DomainInclusionThreshold", num(o.get_domain_inclusion_threshold()));
    unsafe {
        line(out, "FilterString", string(o.get_filter_string().as_deref()));
        line(out, "PHIPattern", string(o.get_phi_pattern().as_deref()));
        line(out, "SubjectBestHit", (o.get_subject_best_hit() as i32).to_string());
        let c = o.get_cutoff_score_coeffs();
        line(out, "CutoffScoreCoeffs", format!("{} {}", num(c[0]), num(c[1])));
        let index = String::from_utf8(o.get_index_name()).unwrap();
        line(out, "Index", format!("{}{}{}{index}", o.get_use_index() as i32, o.get_force_index() as i32, o.get_mb_index_loaded() as i32));
        let (p, s) = o.x_remote_names();
        let (p, s) = (String::from_utf8(p).unwrap(), String::from_utf8(s).unwrap());
        line(out, "Remote", format!("{p} {s} {}{}", o.get_defaults_mode() as i32, o.get_locality() as i32));
        let opts = o.read();
        bytes!(out, "lut", opts.m_LutOpts, LookupTableOptions: threshold, lut_type, word_size, mb_template_length, mb_template_type, program_number, stride, db_filter, max_db_word_count);
        bytes!(out, "word", opts.m_InitWordOpts, BlastInitialWordOptions: gap_trigger, window_size, scan_range, x_dropoff, program_number);
        bytes!(out, "extn", opts.m_ExtnOpts, BlastExtensionOptions: gap_x_dropoff, gap_x_dropoff_final, e_prelim_gap_ext, e_tback_ext, composition_based_stats, unified_p, max_mismatches, mismatch_window, chaining, program_number);
        bytes!(out, "hit", opts.m_HitSaveOpts, BlastHitSavingOptions: expect_value, cutoff_score, cutoff_score_fun, percent_identity, max_edit_distance, hitlist_size, hsp_num_max, total_hsp_limit, culling_limit, mask_level, do_sum_stats, longest_intron, min_hit_length, min_diag_separation, program_number, low_score_perc, query_cov_hsp_perc, max_hsps_per_subject, paired, splice);
        if let Some(p) = &opts.m_HitSaveOpts.hsp_filt_opt {
            let s = p.subject_besthit_opts.as_ref().map_or(String::new(), |x| format!(" {}", x.max_range_diff));
            line(out, "filt", format!("{} {}{s}", p.best_hit_stage, p.culling_stage));
        }
        bytes!(out, "psi", opts.m_PSIBlastOpts, PSIBlastOptions: pseudo_count, inclusion_ethresh, use_best_alignment, nsg_compatibility_mode, impala_scaling_factor, ignore_unaligned_positions);
        bytes!(out, "delta", opts.m_DeltaBlastOpts, PSIBlastOptions: pseudo_count, inclusion_ethresh, use_best_alignment, nsg_compatibility_mode, impala_scaling_factor, ignore_unaligned_positions);
        bytes!(out, "db", opts.m_DbOpts, BlastDatabaseOptions: genetic_code);
        line(out, "path", string(opts.m_ScoringOpts.matrix_path.as_deref()));
        bytes!(out, "scoring", opts.m_ScoringOpts, BlastScoringOptions: reward, penalty, gapped_calculation, complexity_adjusted_scoring, gap_open, gap_extend, is_ooframe, shift_pen, program_number);
        for space in opts.m_EffLenOpts.searchsp_eff.iter().flat_map(|s| s.iter()) {
            out.extend(format!("{space} ").bytes());
        }
        out.push(b'\n');
    }
    if let Some(p) = o.get_blast4_algo_opts() {
        let mut os = CObjectOStreamAsn::new(eFNP_Allow);
        os.write(&*p).unwrap();
        out.extend(os.into_bytes());
    }
}

fn handle(out: &mut Vec<u8>, h: &CBlastOptionsHandle, n: &str, v: &str) -> R {
    let nucl = h.dynamic_cast::<CBlastNucleotideOptionsHandle>();
    let prot = h.dynamic_cast::<CBlastProteinOptionsHandle>();
    let disc = h.dynamic_cast::<CDiscNucleotideOptionsHandle>();
    let magic = h.dynamic_cast::<CMagicBlastOptionsHandle>();
    let kmer = h.dynamic_cast::<CBlastpKmerOptionsHandle>();
    let adv = h.dynamic_cast::<CBlastAdvancedProteinOptionsHandle>();
    let is = [nucl.is_some(), prot.is_some(), disc.is_some(), magic.is_some(), kmer.is_some(), adv.is_some()];
    line(out, "classes", is.iter().map(|x| if *x { '1' } else { '0' }).collect());
    match n {
        "Defaults" => h.set_defaults()?,
        "DoneDefaults" => h.done_defaults(),
        "WordSize" => {
            let ws = v.parse().unwrap();
            if let Some(x) = disc {
                x.set_word_size(ws)?
            } else if let Some(x) = nucl {
                x.set_word_size(ws)?
            } else if let Some(x) = prot {
                x.set_word_size(ws)?
            } else if let Some(x) = magic {
                x.set_word_size(ws)?
            }
        }
        "Blastn" => {
            if let Some(x) = disc {
                x.set_traditional_blastn_defaults()?
            } else if let Some(x) = nucl {
                x.set_traditional_blastn_defaults()?
            }
        }
        "Megablast" => nucl.map_or(Ok(()), |x| x.set_traditional_megablast_defaults())?,
        "VecScreen" => nucl.map_or(Ok(()), |x| x.set_vec_screen_defaults())?,
        "Kmer" => {
            if let Some(x) = kmer {
                out.extend(format!("{} {} {}\n", num(x.get_thresh()), x.get_min_hits(), x.get_candidate_seqs()).bytes());
            }
        }
        _ => panic!("{n}"),
    }
    Ok(())
}

fn locality(s: &str) -> EAPILocality {
    [EAPILocality::eLocal, EAPILocality::eRemote, EAPILocality::eBoth][s.parse::<usize>().unwrap()]
}

fn command(out: &mut Vec<u8>, h: &mut Option<CBlastOptionsHandle>, cmd: u8, a: &str, b: &str) -> R {
    match cmd {
        b'P' => return CBlastOptionsFactory::create(a.parse().unwrap(), locality(b)).map(|x| *h = Some(x)),
        b'T' => return CBlastOptionsFactory::create_task(a.as_bytes(), locality(b)).map(|x| *h = Some(x)),
        _ => {}
    }
    let h = h.as_ref().unwrap();
    let o = h.set_options();
    let bit = |i: usize| a.as_bytes()[i] == b'1';
    match cmd {
        b'S' => set(o, a, b)?,
        b'p' => o.set_program(a.parse().unwrap())?,
        b'H' => handle(out, h, a, b)?,
        b'F' => o.set_filter_string(Some(&CString::new(b).unwrap()), a == "1")?,
        b'Q' => o.set_phi_pattern(c_str(b).as_deref(), a == "1")?,
        b'B' => o.set_subject_best_hit()?,
        b'X' => {
            o.set_use_index(bit(0), b.as_bytes(), bit(1), bit(2))?;
            o.set_mb_index_loaded(bit(3));
        }
        b'c' => o.set_cutoff_score_coeffs(&[a.parse().unwrap(), b.parse().unwrap()])?,
        b'e' => o.set_effective_search_space_vector(&b.split(' ').map(|x| x.parse().unwrap()).collect::<Vec<i64>>())?,
        b'm' => {
            {
                let _m = CEffectiveSearchSpacesMemento::new(o);
                o.set_effective_search_space(12345)?;
                dump(out, o);
            }
            dump(out, o);
        }
        b'V' => {
            // Refused here only: the original's searches crash with these. The messages start with this.
            const REFUSED: [&[u8]; 5] = [
                b"Smith-Waterman alignments are not supported with an ungapped search",
                b"Ungapped searches are not supported with a database of profiles",
                b"Ungapped searches are not supported with a PSSM",
                b"Smith-Waterman alignments are not supported with a PSSM and translated subjects",
                b"The number of hits to save must not be larger than ",
            ];
            let valid = match h.validate() {
                Err(e) if REFUSED.iter().any(|r| e.get_msg().starts_with(r)) => true,
                r => r?,
            };
            out.extend(format!("{}\n", valid as i32).bytes())
        }
        b'D' => dump(out, o),
        b'C' => {
            let c = o.clone_options();
            dump(out, &c);
            out.extend((*c == **o).then_some(b'1').or(Some(b'0')));
            c.set_hitlist_size(c.get_hitlist_size() + 1)?;
            out.extend((*c == **o).then_some(b'1').or(Some(b'0')));
            out.push(b'\n');
        }
        _ => panic!("{cmd}"),
    }
    Ok(())
}

fn run(script: &str) -> Vec<u8> {
    let mut out = vec![];
    let mut h = None;
    for l in script.lines() {
        out.extend(format!("> {l}\n").bytes());
        let (a, b) = l.get(2..).unwrap_or("").split_once(' ').unwrap_or((l.get(2..).unwrap_or(""), ""));
        if let Err(e) = command(&mut out, &mut h, l.as_bytes()[0], a, b) {
            out.extend(STR!("throw ", e.class, " ", e.m_err_code.to_string(), " ", e.get_msg(), "\n"));
        }
    }
    out
}

fn check(script: &str) {
    if std::env::var("SHOW").is_ok() {
        eprintln!("{script}");
    }
    let want = text(|n| unsafe { cxx_options(script.as_ptr(), script.len(), n) });
    let got = run(script);
    if got != want {
        let (g, w) = (String::from_utf8_lossy(&got), String::from_utf8_lossy(&want));
        let i = g.lines().zip(w.lines()).position(|(a, b)| a != b).unwrap_or(g.lines().count().min(w.lines().count()));
        let at = g.lines().take(i).filter(|l| l.starts_with("> ")).last().unwrap_or("");
        panic!("script:\n{script}\nafter {at}, line {i}\nrust: {:?}\nncbi: {:?}", g.lines().nth(i), w.lines().nth(i));
    }
}

const TASKS: [&str; 26] = [
    "blastn", "blastn-short", "megablast", "dc-megablast", "vecscreen", "rmblastn", "blastp", "blastp-short", "blastp-fast", "psiblast", "phiblastp",
    "rpsblast", "rpstblastn", "blastx", "blastx-fast", "deltablast", "tblastn", "tblastn-fast", "psitblastn", "tblastx", "kblastp", "mapper", "mapr2g",
    "mapr2r", "mapg2g", "nonsense",
];

#[test]
fn defaults() {
    for l in 0..3 {
        for p in 0..18 {
            // Without an object, a program that throws leaves nothing to dump.
            let first = if l > 0 && p == 16 || p == 0 { "P 2 0\n" } else { "" };
            check(&format!("{first}P {p} {l}\nD\nV\nH Kmer\nC\nm\nH Defaults\nD\nH DoneDefaults\nD\n"));
        }
        for t in TASKS {
            let first = if l > 0 && t.starts_with("map") || t == "nonsense" { "P 2 0\n" } else { "" };
            check(&format!("{first}T {t} {l}\nD\nV\nH Kmer\nC\nm\nH Defaults\nD\nH DoneDefaults\nD\n"));
            check(&format!("{first}T {} {l}\nD\n", t.to_uppercase()));
        }
    }
}

fn value(r: &mut Rng, name: &str, kind: u8) -> String {
    match kind {
        b'B' => r.below(2).to_string(),
        b'E' => (match name {
            "LookupTableType" => r.below(11),
            "StrandOption" => r.below(5),
            "CompositionBasedStats" => r.below(6),
            _ => r.below(4),
        })
        .to_string(),
        b'S' if name == "MatrixName" => r.pick(&["BLOSUM62", "PAM30", "BLOSUM45", "blosum80", "XYZ", "-", "IDENTITY"]).to_string(),
        b'S' => r.pick(&["repeat/repeat_9606", "a", "-", "x y"]).to_string(),
        b'D' => r.pick(&["0", "1", "0.1", "0.25", "10", "0.002", "-1", "11", "50.5", "1e-30", "100", "7", "1000000"]).to_string(),
        b'C' => r.pick(&["0", "1", "2", "16", "18", "21", "255"]).to_string(),
        b'L' => r.pick(&["0", "1", "-1", "1000000", "5000000000", "1750000000000"]).to_string(),
        _ if name.ends_with("GeneticCode") => r.pick(&["1", "2", "4", "11", "0", "25", "33"]).to_string(),
        _ if r.below(3) == 0 => r.pick(&["0", "1", "-1", "2", "-3", "5", "32767", "2147483647", "-2147483648", "40000"]).to_string(),
        _ => r.below(40).to_string(),
    }
}

#[test]
fn random() {
    const FILTERS: [&str; 22] = [
        "F", "f", "T", "L", "m", "m L", "D", "S", "R", "D 20 64 1", "S 12 2.2 2.5", "S 10 1.0 1.5;m", "L;R", "m;D 10 30 2;R -d mydb", "R -d repeat/repeat_10090", "W -t 9606",
        "W -d wmdb", "D;W -d x -t 5;m", "", ";", "F;R", "m;",
    ];
    in_parallel(|mut r| {
        for _ in 0..1500 {
            let l = r.below(3);
            let mut s = if r.below(2) == 0 {
                let p = 1 + r.below(17);
                format!("P {p} {}\n", if p == 16 { 0 } else { l })
            } else {
                let t = TASKS[r.below(25)];
                format!("T {t} {}\n", if t.starts_with("map") { 0 } else { l })
            };
            for _ in 0..1 + r.below(12) {
                s += &match r.below(24) {
                    0 | 1 => format!("F {} {}\n", r.below(2), r.pick(&FILTERS)),
                    2 => format!("Q {} {}\n", r.below(2), r.pick(&["[LIVMF]-G-E-x-[GAS]", "-", "ACGT"])),
                    3 => "B\n".into(),
                    4 => format!("X {}{}{}{} {}\n", r.below(2), r.below(2), r.below(2), r.below(2), r.pick(&["", "idx"])),
                    5 => format!("e - {}\n", r.pick(&["1", "5 6 7", "100000000000 3"])),
                    6 => format!("c {} {}\n", r.pick(&["0", "1.5", "-2.337"]), r.pick(&["0.8", "20"])),
                    7 => format!("p {}\n", 1 + r.below(17)),
                    8 | 9 => format!("H WordSize {}\n", r.below(13)),
                    10 => format!("H {}\n", r.pick(&["Defaults", "DoneDefaults", "Blastn", "Megablast", "VecScreen", "Kmer"])),
                    11 => "V\n".into(),
                    12 => "D\n".into(),
                    13 => "m\n".into(),
                    14 => "C\n".into(),
                    _ => {
                        let (name, kind) = *r.pick(OPTIONS);
                        format!("S {name} {}\n", value(&mut r, name, kind))
                    }
                };
            }
            s += "V\nD\nC\n";
            if s.contains("\nB\n") {
                // A copy in the original shares the subject best hit options, and both objects free them.
                s = s.lines().filter(|l| *l != "C").map(|l| format!("{l}\n")).collect();
            }
            check(&s);
        }
    });
}

#[test]
fn names() {
    let mut out = vec![];
    for choice in [eNuclNucl, eProtProt, eMapping, eAll] {
        for t in CBlastOptionsFactory::get_tasks(choice) {
            let p = program_name_to_enum(&t).map_or_else(|e| e.get_msg().clone(), |x| x.to_string().into());
            out.extend(STR!(t, ": ", CBlastOptionsFactory::get_documentation(&t), " ", p, "\n"));
        }
    }
    for i in 0..eBlastProgramMax {
        out.extend(format!("{}\n", e_program_to_e_blast_program_type(i) as i32).bytes());
    }
    for i in 1..eKBlastp {
        out.extend(format!("{}\n", e_program_to_task_name(i)).bytes());
    }
    for t in [
        eBlastTypeBlastp, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeTblastn, eBlastTypeTblastx, eBlastTypePsiBlast, eBlastTypePsiTblastn, eBlastTypeRpsBlast,
        eBlastTypeRpsTblastn, eBlastTypePhiBlastp, eBlastTypePhiBlastn, eBlastTypeMapping, eBlastTypeUndefined,
    ] {
        out.extend(STR!(blast_program_name_from_type(t), "\n"));
    }
    for i in -1..40 {
        out.extend(find_genetic_code(i).unwrap().iter().flatten().map(|x| b'A' + x));
        out.push(b'\n');
    }
    for i in eBlastOpt_Program..eBlastOpt_MaxValue {
        out.extend(STR!(CBlast4Field::get_name_opt(i), " ", (CBlast4Field::get(i).get_type() as i32).to_string(), "\n"));
    }
    let want = text(|n| unsafe { cxx_option_names(n) });
    assert_eq!(String::from_utf8(out).unwrap(), String::from_utf8(want).unwrap());
}

/// `SCRIPT='T blastn 0;S WordSize 7;D'` runs one script and prints it.
#[test]
fn script() {
    if let Ok(s) = std::env::var("SCRIPT") {
        let s = s.replace(';', "\n") + "\n";
        println!("{}", String::from_utf8_lossy(&run(&s)));
        check(&s);
    }
}
