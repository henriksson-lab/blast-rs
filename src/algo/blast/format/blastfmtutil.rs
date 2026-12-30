//! algo/blast/format/blastfmtutil: BLAST formatter utilities.
//!
//! `CBlastFormatUtil` inherits from `CAlignFormatUtil` in the original; here callers name the class that has the function.
//! Left out: `PrintDbInformation`, which nothing calls.
use std::sync::Arc;
use ncbi_toolkit::STR;
use crate::algo::blast::api::blast_aux::{e_program_to_e_blast_program_type, e_program_to_task_name};
use crate::algo::blast::api::blast_results::CBlastAncillaryData;
use crate::algo::blast::api::blast_types::EProgram;
use crate::algo::blast::api::psiblast_aux_priv::CScorematPssmConverter;
use crate::algo::blast::api::version::{CReference, EPublication, EPublication::*, blast_version_print};
use crate::algo::blast::core::blast_encoding::{AMINOACID_TO_NCBISTDAA, NCBISTDAA_TO_AMINOACID};
use crate::algo::blast::core::blast_program::blast_subject_is_nucleotide;
use crate::algo::blast::core::blast_stat::{BLAST_SCORE_MIN, Blast_KarlinBlk};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbireg::CNcbiRegistry;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqlocinfo::*;
use ncbi_toolkit::objects::seq::seqport_util::CSeqportUtil;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::CBioseq_Handle;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::align_format::align_format_util::CAlignFormatUtil;
use ncbi_toolkit::objtools::align_format::showalign::{SeqLocCharOption, SeqLocCharOption::*};
use ncbi_toolkit::objtools::alnmgr::alnmap::ESearchDirection::eNone;
use ncbi_toolkit::objtools::alnmgr::alnvec::CAlnVec;
use ncbi_toolkit::util::math::matrix::CNcbiMatrix;
use ncbi_toolkit::util::range::{CRange, TSeqRange};
use std::borrow::Cow;

/// This class contains misc functions for displaying BLAST results.
pub struct CBlastFormatUtil;

/// Residues in the order of the columns of the PSSM
const RESIDUE_ORDER: [usize; 20] = [
    1,  /* A */
    16, /* R */
    13, /* N */
    4,  /* D */
    3,  /* C */
    15, /* Q */
    5,  /* E */
    7,  /* G */
    8,  /* H */
    9,  /* I */
    11, /* L */
    10, /* K */
    12, /* M */
    6,  /* F */
    14, /* P */
    17, /* S */
    18, /* T */
    20, /* W */
    22, /* Y */
    19, /* V */
];

fn s_aminoacid(residue: usize) -> char {
    NCBISTDAA_TO_AMINOACID[residue] as u8 as char
}

/// 256x256 matrix used for calculating positives etc. during formatting.
pub type CBlastFormattingMatrix = CNcbiMatrix<i32>;

/// `CBlastFormattingMatrix(int** data, unsigned int nrows, unsigned int ncols)`
pub fn cblast_formatting_matrix(data: &[[i32; 28]; 28]) -> Result<CBlastFormattingMatrix, CException> {
    const kAsciiSize: usize = 256;
    let mut retval = CBlastFormattingMatrix::new(kAsciiSize, kAsciiSize, i32::MIN);
    let kNumValues = data.len();
    // Create a CSeq_data object from a vector of values from 0 to the size of the matrix.
    let ncbistdaa_seq = CSeq_data::e_Ncbistdaa(CNCBIstdaa((0..kNumValues as u8).collect()));
    // Convert to IUPACaa using the CSeqportUtil::Convert method.
    let mut iupacaa_seq = CSeq_data::default();
    CSeqportUtil::convert(&ncbistdaa_seq, &mut iupacaa_seq, CSeq_data_E_Choice::e_Iupacaa, 0, 0)?;
    // Extract the IUPACaa values.
    let CSeq_data::e_Iupacaa(iupacaa_values) = &iupacaa_seq else { unreachable!() };
    let iupacaa_values: Vec<i8> = (0..kNumValues).map(|i| iupacaa_values.0[i] as i8).collect();
    // Fill the 256x256 output matrix.
    for row in 0..kNumValues {
        for col in 0..kNumValues {
            if iupacaa_values[row] >= 0 && iupacaa_values[col] >= 0 {
                retval[(iupacaa_values[row] as usize, iupacaa_values[col] as usize)] = data[row][col];
            }
        }
    }
    Ok(retval)
}

/// structure used for BLAST XML incremental output
#[derive(Default)]
pub struct SBlastXMLIncremental {
    /// counts iterations for the Iteration_iter-num element
    pub m_IterationNum: i32,
    /// end of the XML output: last lines, after all iterations
    pub m_SerialXmlEnd: string,
}

/// `s_MaskQuerySeq`: Masks a query sequence string corresponding to an alignment, given a list of mask locations.
/// `query_seq` is the query sequence string of the alignment, with gaps; masked on return.
fn s_mask_query_seq(alnvec: &CAlnVec, query_seq: &mut string, mask_info: &TMaskedQueryRegions, mask_char: SeqLocCharOption, query_frame: i32) -> Result<(), CException> {
    let segs_v: Vec<CRange<i32>> = (0..alnvec.get_num_segs()).map(|i| CRange::new(alnvec.get_aln_start(i) as i32, alnvec.get_aln_stop_of_seg(i) as i32)).collect();
    let mut masks_v: Vec<CRange<i32>> = Vec::new();
    let aln_stop = query_seq.len() as i32 - 1;

    for mask in mask_info.iter() {
        if mask.get_frame() != query_frame {
            continue;
        }
        let mut start = alnvec.get_aln_pos_from_seq_pos(0, mask.get_interval().from, eNone, true)?;
        let mut stop = alnvec.get_aln_pos_from_seq_pos(0, mask.get_interval().to, eNone, true)?;
        // For negative frames, start and stop must be swapped.
        if query_frame < 0 {
            std::mem::swap(&mut start, &mut stop);
        }
        if start >= 0 {
            if stop < 0 {
                stop = aln_stop;
            }
            masks_v.push(CRange::new(start, stop));
        }
    }
    // `sort` of the C++ library, whose order of masks with the same start isn't defined: they are written one after the
    // other in any case.
    masks_v.sort_by_key(|range| range.get_from());

    // Mask the sequence
    let mut mask_index = 0;
    let mut seg_index = 0;
    while seg_index < segs_v.len() && mask_index < masks_v.len() {
        let seg = &segs_v[seg_index];
        seg_index += 1;
        if seg.empty() {
            continue;
        }
        let seg_start = seg.get_from();
        let seg_stop = seg.get_to();
        while mask_index < masks_v.len() {
            let mut mask_pos = seg_start.max(masks_v[mask_index].get_from());
            if mask_pos > seg_stop {
                break;
            }
            let mask_stop = seg_stop.min(masks_v[mask_index].get_to());
            // Mask the respective part of the sequence
            while mask_pos <= mask_stop {
                let c = &mut query_seq[mask_pos as usize];
                if *c != b'-' {
                    match mask_char {
                        eX => *c = b'X',
                        eN => *c = b'N',
                        eLowerCase => *c = c.to_ascii_lowercase(),
                    }
                }
                mask_pos += 1;
            }
            // Advance to the next mask if there is still something left in this segment
            if mask_pos < seg_stop {
                mask_index += 1;
            } else {
                break;
            }
        }
    }
    Ok(())
}

fn s_get_query_and_subject_strings(aln_vec: &mut CAlnVec, query: &mut string, subject: &mut string, master_gen_code: i32, slave_gen_code: i32) -> Result<(), CException> {
    aln_vec.set_gen_code(slave_gen_code, -1);
    aln_vec.set_gen_code(master_gen_code, 0);
    aln_vec.set_gap_char(b'-');
    aln_vec.get_whole_aln_seq_string(0, query)?;
    aln_vec.get_whole_aln_seq_string(1, subject)
}

impl CBlastFormatUtil {
    /// Blast database coverage scores to add to alignments, `ESubjectScores`
    pub const eNoQuerySubjCov: u32 = 0;
    pub const eQueryCovPerSubj: u32 = 0x01;
    pub const eQueryCovPerUniqSubj: u32 = 0x02;

    /// Returns the version and release date, e.g. BLASTN 2.2.10 [Oct-19-2004]
    pub fn blast_get_version(program: &[u8]) -> string {
        STR!(program.to_ascii_uppercase(), " ", blast_version_print())
    }

    /// Print out blast engine version
    pub fn blast_print_version_info(program: &[u8], html: bool, out: &CNcbiOstream) {
        if html {
            out.write(STR!("<b>", Self::blast_get_version(program), "</b>", "\n"));
        } else {
            out.write(STR!(Self::blast_get_version(program), "\n"));
        }
    }

    /// Print out blast reference
    pub fn blast_print_reference(html: bool, line_len: usize, out: &CNcbiOstream, pub_: EPublication, is_psiblast: bool) -> Result<(), CException> {
        let mut reference = String::from("Reference");
        if pub_ == eCompAdjustedMatrices {
            reference += " for compositional score matrix adjustment";
        } else if pub_ == eCompBasedStats {
            reference += " for composition-based statistics";
            if is_psiblast {
                reference += " starting in round 2";
            }
        } else if pub_ == eIndexedMegablast {
            reference += " for database indexing";
        } else if pub_ == eDeltaBlast {
            reference += " for DELTA-BLAST";
        }

        if html {
            let config_reg = CNcbiRegistry::from_file(&b".ncbirc".to_vec())?;
            let mut http_prot: string = b"https:".to_vec();
            if config_reg.has_entry(b"BLASTFMTUTIL", b"PROTOCOL") {
                http_prot = config_reg.get(b"BLASTFMTUTIL", b"PROTOCOL");
            }
            let str = STR!("<b><a href=\"", http_prot, CReference::get_pubmed_url(pub_), "\">", reference, "</a>:</b>", "\n", CReference::get_string(pub_));
            CAlignFormatUtil::x_wrap_output_line(&str, line_len, out, false)?;
        } else {
            let str = STR!(reference, ": ", CReference::get_html_free_string(pub_));
            CAlignFormatUtil::x_wrap_output_line(&str, line_len, out, false)?;
        }
        out.write("\n");
        Ok(())
    }

    /// Prints a PSSM in ASCII format, similarly to blastpgp's -Q option
    pub fn print_ascii_pssm(pssm_with_params: &CPssmWithParameters, ancillary_data: &CBlastAncillaryData, out: &CNcbiOstream) -> Result<(), CException> {
        let kXResidue = AMINOACID_TO_NCBISTDAA[b'X' as usize];
        let info_content = CScorematPssmConverter::get_information_content(pssm_with_params);
        let gapless_col_weights = CScorematPssmConverter::get_gapless_column_weights(pssm_with_params);

        // We use whether the information content is available to make decisions about what to print.
        let pssm_calculation_done = !info_content.is_empty();
        let mut s = String::new();
        if pssm_calculation_done {
            s += "\nLast position-specific scoring matrix computed, weighted ";
            s += "observed percentages rounded down, information per position, ";
            s += "and relative weight of gapless real matches to pseudocounts\n";
        } else {
            s += "\nLast position-specific scoring matrix computed\n";
        }

        let kQueryLength = pssm_with_params.pssm.get_query_length();
        debug_assert!(kQueryLength == pssm_with_params.pssm.num_columns as usize);

        let pssm = CScorematPssmConverter::get_scores(pssm_with_params)?;
        let weighted_res_freqs = CScorematPssmConverter::get_weighted_residue_frequencies(pssm_with_params);
        let num_matching_seqs = CScorematPssmConverter::get_num_matching_seqs(pssm_with_params);

        // compute the maximum width for scores
        let mut max_score = 0;
        for &it in pssm.get_data() {
            if it <= BLAST_SCORE_MIN {
                continue;
            }
            max_score = max_score.max(it).max(-it);
        }
        let mut num_digits = 0;
        while max_score > 0 {
            max_score /= 10;
            num_digits += 1;
        }
        // for sign and white space between columns
        let width = num_digits + 2;

        // print the header for the last PSSM computed
        s += "         ";
        for residue in RESIDUE_ORDER {
            s += &format!("{:>width$}", s_aminoacid(residue));
        }
        if pssm_calculation_done {
            for residue in RESIDUE_ORDER {
                s += &format!("   {}", s_aminoacid(residue));
            }
        }

        // will need the query sequence
        let query_seq = pssm_with_params.pssm.get_query_sequence_data()?;
        for i in 0..kQueryLength {
            // print the residue for position i
            s += &format!("\n{:>5} {}  ", i + 1, s_aminoacid(query_seq[i] as usize));
            // print the PSSM
            for residue in RESIDUE_ORDER {
                if pssm[(residue, i)] == BLAST_SCORE_MIN {
                    s += "-I ";
                } else {
                    s += &format!("{:>width$}", pssm[(residue, i)]);
                }
            }
            s += " ";

            // Print the weighted residue frequencies
            if pssm_calculation_done {
                for residue in RESIDUE_ORDER {
                    if pssm[(residue, i)] != BLAST_SCORE_MIN {
                        let mut value = 100.0;
                        value *= deref(weighted_res_freqs.as_ref())?[(residue, i)];
                        // round to the nearest integer
                        value = (value + if value > 0. { 0.5 } else { -0.5 }) as i32 as f64;
                        s += &format!("{:>4}", value as i32);
                    }
                }
                // print the information content
                s += &format!("  {:.2} ", info_content[i]);

                // print the relative weight of gapless real matches to pseudocounts
                if num_matching_seqs[i] > 1 && query_seq[i] != kXResidue {
                    s += &format!("{:.2}", gapless_col_weights[i]);
                } else {
                    s += "    0.00";
                }
            }
        }

        s += "\n\n";
        s += "                      K         Lambda\n";
        let mut print_kbp = |title: &str, kbp: *const Blast_KarlinBlk| {
            if let Some(kbp) = unsafe { kbp.as_ref() } {
                s += &format!("{title}{:.4}     {:.4}\n", kbp.k, kbp.lambda);
            }
        };
        print_kbp("Standard Ungapped    ", ancillary_data.get_ungapped_karlin_blk());
        print_kbp("Standard Gapped      ", ancillary_data.get_gapped_karlin_blk());
        print_kbp("PSI Ungapped         ", ancillary_data.get_psi_ungapped_karlin_blk());
        print_kbp("PSI Gapped           ", ancillary_data.get_psi_gapped_karlin_blk());
        out.write(s);
        Ok(())
    }

    /// Creates and initializes the Seq-annot that is written for a set of alignments, with user objects about the search
    pub fn create_seq_annot_from_seq_align_set(alnset: &CSeq_align_set, program: EProgram, db_name: &[u8], db_title: &[u8], vdb_search: bool) -> CSeq_annot {
        let new_object = |type_: &[u8]| CUser_object { type_: CObject_id::e_Str(type_.to_vec()), ..Default::default() };

        const kHistSeqalign: &[u8] = b"Hist Seqalign";
        let mut hist_align_obj = new_object(kHistSeqalign);
        hist_align_obj.add_field_bool(kHistSeqalign, true);

        let mut blast_type = new_object(b"Blast Type");
        blast_type.add_field_int(e_program_to_task_name(program).as_bytes(), program as i32);

        let mut blast_db_info;
        if vdb_search {
            blast_db_info = new_object(b"Database Names");
            blast_db_info.add_field_bool(db_name, true);
        } else {
            blast_db_info = new_object(b"Blast Database Title");
            if db_name.is_empty() || NStr::equal_nocase(db_name, b"n/a") {
                blast_db_info.add_field_bool(b"n/a", false);
            } else if NStr::equal_nocase(db_name, b"SRA") {
                blast_db_info.add_field_bool(db_name, true);
            } else {
                let is_nucl = unsafe { blast_subject_is_nucleotide(e_program_to_e_blast_program_type(program)) } != 0;
                blast_db_info.add_field_bool(db_title, is_nucl);
            }
        }
        CSeq_annot {
            desc: Some(CAnnot_descr(vec![CAnnotdesc::e_User(hist_align_obj), CAnnotdesc::e_User(blast_type), CAnnotdesc::e_User(blast_db_info)])),
            data: CSeq_annot_C_Data::e_Align(alnset.iter().map(|align| (**align).clone()).collect()),
            ..Default::default()
        }
    }

    /// Get query and subject sequences in alignment
    pub fn get_whole_aln_seq_strings(query: &mut string, subject: &mut string, ds: &CDense_seg, scope: &CScope, master_gen_code: i32, slave_gen_code: i32) -> Result<(), CException> {
        let mut aln_vec = CAlnVec::new(Cow::Borrowed(ds), scope);
        aln_vec.set_aa_coding(CSeq_data_E_Choice::e_Ncbieaa);
        s_get_query_and_subject_strings(&mut aln_vec, query, subject, master_gen_code, slave_gen_code)
    }

    /// Get query, masked_query, and subject sequences in alignment
    pub fn get_whole_aln_seq_strings_masked(query: &mut string, masked_query: &mut string, subject: &mut string, ds: &CDense_seg, scope: &CScope, master_gen_code: i32, slave_gen_code: i32, mask_info: &TMaskedQueryRegions, mask_char: SeqLocCharOption, query_frame: i32) -> Result<(), CException> {
        let mut aln_vec = CAlnVec::new(Cow::Borrowed(ds), scope);
        aln_vec.set_aa_coding(CSeq_data_E_Choice::e_Ncbieaa);
        s_get_query_and_subject_strings(&mut aln_vec, query, subject, master_gen_code, slave_gen_code)?;
        *masked_query = query.clone();
        s_mask_query_seq(&aln_vec, masked_query, mask_info, mask_char, query_frame)
    }

    /// Insert subject scores to seq align set: coverage of the query by the subject, in the first alignment of each subject
    pub fn insert_subject_scores(org_align_set: &mut CSeq_align_set, query_handle: &CBioseq_Handle, query_range: &TSeqRange, score_type: u32) -> Result<(), CException> {
        let Some(first) = org_align_set.first() else { return Ok(()) };
        let mut check_type = score_type;
        if first.get_named_score_int(b"seq_percent_coverage").is_some() {
            check_type &= !Self::eQueryCovPerSubj;
        }
        if first.get_named_score_int(b"uniq_seq_percent_coverage").is_some() {
            check_type &= !Self::eQueryCovPerUniqSubj;
        }
        if check_type == Self::eNoQuerySubjCov {
            return Ok(());
        }
        let query_len = if query_range.not_empty() {
            query_range.get_length() as i32
        } else {
            query_handle.get_complete_bioseq()?.inst.length.unwrap_or(0) as i32
        };
        if query_len <= 0 {
            return Ok(());
        }

        let org_align_list = &mut org_align_set.0;
        let mut left_it = 0;
        while left_it != org_align_list.len() {
            let cur_id = org_align_list[left_it].get_seq_id(1)?;
            let mut right_it = left_it + 1;
            while right_it != org_align_list.len() {
                if !org_align_list[right_it].get_seq_id(1)?.r#match(cur_id) {
                    break;
                }
                right_it += 1;
            }
            let tmp_align_set = CSeq_align_set(org_align_list[left_it..right_it].to_vec());
            let percent = |coverage: i32| {
                let mut subj_coverage = 100.0 * coverage as f64 / query_len as f64;
                if subj_coverage < 99. {
                    subj_coverage += 0.5;
                }
                subj_coverage as i32
            };
            if check_type & Self::eQueryCovPerSubj != 0 {
                let master_coverage = CAlignFormatUtil::get_master_coverage(&tmp_align_set)?;
                if master_coverage != 0 {
                    Arc::make_mut(&mut org_align_list[left_it]).set_named_score_int(b"seq_percent_coverage", percent(master_coverage));
                }
            }
            if check_type & Self::eQueryCovPerUniqSubj != 0 {
                let uniq_coverage = CAlignFormatUtil::get_uniq_seq_coverage(&tmp_align_set)?;
                if uniq_coverage != 0 {
                    Arc::make_mut(&mut org_align_list[left_it]).set_named_score_int(b"uniq_seq_percent_coverage", percent(uniq_coverage));
                }
            }
            left_it = right_it;
        }
        Ok(())
    }
}
