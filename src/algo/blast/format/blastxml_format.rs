//! algo/blast/format/blastxml_format: Formatting of BLAST results in XML form, using the BLAST XML DTD.
use std::sync::Arc;
use super::blastfmtutil::*;
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::version::{CReference, EPublication};
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr_utf8::EEncoding::eEncoding_Ascii;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqlocinfo::TMaskedQueryRegions;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::create_defline::generate_defline;
use ncbi_toolkit::objmgr::util::seq_loc_util::{get_id, get_length, get_length_id};
use ncbi_toolkit::objmgr::util::sequence::get_id_best;
use ncbi_toolkit::objtools::align_format::align_format_util::*;
use ncbi_toolkit::objtools::align_format::showalign::{CDisplaySeqalign, SeqLocCharOption::*};
use ncbi_toolkit::objtools::align_format::showdefline::CShowBlastDefline;
use ncbi_toolkit::serial::CSerialObject;
use ncbi_toolkit::serial::objostrxml::CObjectOStreamXml;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::borrow::Cow;

/// Interface for obtaining data for BLAST XML report
pub trait IBlastXMLReportData {
    /// Returns BLAST program name as string.
    fn get_blast_program_name(&self) -> string;
    /// Returns BLAST task as an enumerated value.
    fn get_blast_task(&self) -> EProgram;
    /// Returns database name.
    fn get_database_name(&self) -> string;
    /// Returns e-value theshold used in search.
    fn get_evalue_threshold(&self) -> f64;
    /// Returns gap opening cost used in search.
    fn get_gap_opening_cost(&self) -> i32;
    /// Returns gap extension cost used in search.
    fn get_gap_extension_cost(&self) -> i32;
    /// Returns match reward, for blastn search only.
    fn get_match_reward(&self) -> i32;
    /// Returns mismatch penalty, for blastn search only.
    fn get_mismatch_penalty(&self) -> i32;
    /// Returns pattern string, for PHI BLAST search only.
    fn get_phi_pattern(&self) -> string;
    /// Returns filtering option string.
    fn get_filter_string(&self) -> string;
    /// Returns matrix name.
    fn get_matrix_name(&self) -> string;
    /// Returns a 256x256 ASCII-alphabet matrix, needed for formatting.
    fn get_matrix(&self) -> Result<CBlastFormattingMatrix, CException>;
    /// Returns number of queries included in report.
    fn get_num_queries(&self) -> u32;
    /// Returns list of mask locations for a given query.
    fn get_mask_locations(&self, query_index: usize) -> Option<&TMaskedQueryRegions>;
    /// Returns number of sequences in the BLAST database.
    fn get_db_num_seqs(&self) -> i32;
    /// Returns total length of the BLAST database.
    fn get_db_length(&self) -> i64;
    /// Returns length adjustment for a given query.
    fn get_length_adjustment(&self, query_index: usize) -> i32;
    /// Returns effective search space for a given query.
    fn get_effective_search_space(&self, query_index: usize) -> i64;
    /// Returns Karlin-Altschul Lambda parameter for a given query.
    fn get_lambda(&self, query_index: usize) -> f64;
    /// Returns Karlin-Altschul K parameter for a given query.
    fn get_kappa(&self, query_index: usize) -> f64;
    /// Returns Karlin-Altschul H parameter for a given query.
    fn get_entropy(&self, query_index: usize) -> f64;
    /// Returns a query Seq-loc for a given query index.
    fn get_query(&self, query_index: usize) -> Option<&CSeq_loc>;
    /// Returns scope for a given query index.
    fn get_scope(&self, query_index: usize) -> &CScope;
    /// Returns set of alignments found for a given query.
    fn get_alignment(&self, query_index: usize) -> Option<&CSeq_align_set>;
    /// Is search gapped?
    fn get_gapped_mode(&self) -> bool;
    /// Returns master (query) genetic code.
    fn get_master_genetic_code(&self) -> i32;
    /// Returns slave (database) genetic code.
    fn get_slave_genetic_code(&self) -> i32;
    /// Returns error messages.
    fn get_messages(&self) -> &[string];
}

/// Returns frame number computed from start, end, and strand of a sequence in an alignment
pub(super) fn s_get_translation_frame(plus_strand: bool, start: i32, end: i32, seq_length: i32) -> i32 {
    if plus_strand { (start - 1) % 3 + 1 } else { -((seq_length - end) % 3 + 1) }
}

/// The first 6 digits of a number, as `sprintf` and `atof` leave them
pub(super) fn s_round_double(value: f64) -> f64 {
    String::from_utf8(snprintf_double(c"%.6g", value)).unwrap().parse().unwrap()
}

/// Masks the query sequence and creates the list of Hsp's
fn s_seq_align_set_to_xml_hsps(xhsp_list: &mut Vec<CHsp>, alnset: &CSeq_align_set, scope: &CScope, matrix: Option<&CBlastFormattingMatrix>, mask_info: Option<&TMaskedQueryRegions>, master_gentic_code: i32, slave_genetic_code: i32) -> Result<(), CException> {
    let mut index = 1;
    for kAlign in alnset.iter() {
        let mut xhsp = CHsp { num: index, ..Default::default() };
        index += 1;
        let mut use_this_gi = Vec::new(); // Not used here.
        let scores = CAlignFormatUtil::get_aln_scores(kAlign, &mut use_this_gi)?;
        xhsp.bit_score = s_round_double(scores.bits);
        xhsp.score = scores.score as f64;
        xhsp.evalue = s_round_double(scores.evalue);

        // Extract the full list of subject ids
        let lengths = || -> Result<(bool, i32, bool, i32), CException> {
            let query = scope.get_bioseq_handle(kAlign.get_seq_id(0)?)?;
            let kQueryBioseqHandle = deref(query.as_ref())?;
            let query_length = kQueryBioseqHandle.get_bioseq_length()? as i32;
            let subject = scope.get_bioseq_handle(kAlign.get_seq_id(1)?)?;
            let kSubjBioseqHandle = deref(subject.as_ref())?;
            Ok((kQueryBioseqHandle.is_na(), query_length, kSubjBioseqHandle.is_na(), kSubjBioseqHandle.get_bioseq_length()? as i32))
        };
        let Ok((query_is_na, query_length, subject_is_na, subject_length)) = lengths() else {
            // Either query or subject sequence not found - the seqalign can't be formatted.
            xhsp.identity = Some(scores.num_ident);
            xhsp_list.push(xhsp);
            continue;
        };

        // Do not trust the identities count in the Seq-align, because if masking was used, then masked residues were not
        // counted as identities. Hence retrieve the sequences present in the alignment and count the identities again.
        let kTranslated = matches!(kAlign.segs, CSeq_align_C_Segs::e_Std(_));
        let kIsDendiag = matches!(kAlign.segs, CSeq_align_C_Segs::e_Dendiag(_));
        let mut final_aln: Option<CSeq_align> = None;
        if kTranslated {
            let denseg_aln = kAlign.create_denseg_from_stdseg()?;
            // When both query and subject are translated, i.e. tblastx, convert to a special type of Dense-seg.
            final_aln = Some(if query_is_na && subject_is_na { denseg_aln.create_translated_denseg_from_na_denseg()? } else { denseg_aln });
        } else if kIsDendiag {
            final_aln = Some(CAlignFormatUtil::create_denseg_from_dendiag(kAlign)?);
        }
        let kDenseg = get_denseg(final_aln.as_ref().unwrap_or(kAlign))?;

        // For non-transalted reverse strand alignments, show plus strand on query and minus strand on subject. To
        // accomplish this, Dense-seg must be reversed.
        let kIsBlastn = query_is_na && subject_is_na && !kTranslated;
        let mut ds_pt = Cow::Borrowed(kDenseg);
        if !kTranslated && kDenseg.strands.as_ref().is_some_and(|s| s[0] == eNa_strand_minus) {
            ds_pt.to_mut().reverse();
        }

        // Extract the query and subject frames and positions.
        let (mut q_frame, mut s_frame) = (0, 0);
        let mut num_gaps = 0;
        let mut align_length = 0;
        let ends_aln = if kIsDendiag {
            let final_aln = final_aln.as_ref().unwrap();
            align_length = final_aln.get_align_length(true)? as i32;
            final_aln
        } else {
            if !kTranslated {
                num_gaps = kAlign.get_total_gap_count(-1)?;
                align_length = kAlign.get_align_length(true)? as i32;
            }
            kAlign
        };
        let q_start = ends_aln.get_seq_start(0)? as i32 + 1;
        let q_end = ends_aln.get_seq_stop(0)? as i32 + 1;
        let mut s_start = ends_aln.get_seq_start(1)? as i32 + 1;
        let mut s_end = ends_aln.get_seq_stop(1)? as i32 + 1;

        if !kTranslated && query_is_na && subject_is_na {
            q_frame = 1;
            s_frame = 1;
            if eNa_strand_minus == kAlign.get_seq_strand(0)? {
                s_frame = -1;
                std::mem::swap(&mut s_start, &mut s_end);
            }
        } else if kTranslated {
            let final_aln = final_aln.as_ref().unwrap();
            align_length = final_aln.get_align_length(true)? as i32;
            num_gaps = final_aln.get_total_gap_count(-1)?;
            if query_is_na {
                q_frame = s_get_translation_frame(eNa_strand_minus != final_aln.get_seq_strand(0)?, q_start, q_end, query_length);
            }
            if subject_is_na {
                s_frame = s_get_translation_frame(eNa_strand_minus != final_aln.get_seq_strand(1)?, s_start, s_end, subject_length);
            }
        }
        xhsp.query_frame = Some(q_frame);
        xhsp.hit_frame = Some(s_frame);
        xhsp.query_from = q_start;
        xhsp.query_to = q_end;
        xhsp.hit_from = s_start;
        xhsp.hit_to = s_end;

        let mut query_seq = string::new();
        let mut masked_query_seq = string::new();
        let mut subject_seq = string::new();
        if let Some(mask_info) = mask_info {
            let kMaskCharOpt = if kIsBlastn { eN } else { eX };
            CBlastFormatUtil::get_whole_aln_seq_strings_masked(&mut query_seq, &mut masked_query_seq, &mut subject_seq, &ds_pt, scope, master_gentic_code, slave_genetic_code, mask_info, kMaskCharOpt, q_frame)?;
        } else {
            CBlastFormatUtil::get_whole_aln_seq_strings(&mut query_seq, &mut subject_seq, &ds_pt, scope, master_gentic_code, slave_genetic_code)?;
        }

        // Recalculate the number of identities and positives, and fill the middle line
        let mut num_ident = 0;
        let mut num_positives = 0;
        let mut middle_seq = query_seq.clone();
        for i in 0..query_seq.len().min(subject_seq.len()) {
            if query_seq[i] == subject_seq[i] {
                num_ident += 1;
                num_positives += 1;
                if kIsBlastn {
                    middle_seq[i] = b'|';
                }
            } else if !kIsBlastn && matrix.is_some_and(|matrix| matrix[(query_seq[i] as usize, subject_seq[i] as usize)] > 0) {
                num_positives += 1;
                middle_seq[i] = b'+';
            } else {
                middle_seq[i] = b' ';
            }
        }
        xhsp.identity = Some(num_ident);
        xhsp.gaps = Some(num_gaps as i32);
        xhsp.align_len = Some(align_length);
        xhsp.qseq = if mask_info.is_some() { masked_query_seq } else { query_seq };
        xhsp.hseq = subject_seq;
        xhsp.midline = Some(middle_seq);
        xhsp.positive = Some(num_positives);
        xhsp_list.push(xhsp);
    }
    Ok(())
}

/// Fills one BLAST hit, that is all the alignments of a query and one subject, given as a disc Seq-align. `None` if empty.
fn s_seq_align_to_xml_hit(kAlignSet: &CSeq_align_set, scope: &CScope, matrix: Option<&CBlastFormattingMatrix>, mask_info: Option<&TMaskedQueryRegions>, ungapped: bool, master_gentice_code: i32, slave_genetic_code: i32) -> Result<Option<CHit>, CException> {
    let Some(first) = kAlignSet.first() else { return Ok(None) };
    let mut hit = CHit::default();
    let kSeqId = first.get_seq_id(1)?;
    let mut describe = || -> Result<(), CException> {
        let handle = scope.get_bioseq_handle(kSeqId)?;
        let kSubjBioseqHandle = deref(handle.as_ref())?;
        let (seqid, mut defline) = CShowBlastDefline::get_bioseq_handle_defline_and_id(kSubjBioseqHandle, &[], true, -1)?;
        if defline.is_empty() {
            defline = b"No definition line".to_vec();
        }
        hit.id = seqid;
        hit.def = defline;
        hit.accession = CAlignFormatUtil::get_label(deref(get_id_best(kSubjBioseqHandle))?, false);
        hit.len = get_length_id(kSeqId, Some(scope))? as i32;
        Ok(())
    };
    if describe().is_err() {
        hit.id = kSeqId.as_fasta_string();
        hit.def = b"Unknown".to_vec();
        hit.accession = b"Unknown".to_vec();
        hit.len = 0;
    }

    let hsps = hit.hsps.insert(Vec::new());
    if ungapped {
        let expanded_align_set = CDisplaySeqalign::prepare_blast_ungapped_seqalign(kAlignSet);
        s_seq_align_set_to_xml_hsps(hsps, &expanded_align_set, scope, matrix, mask_info, master_gentice_code, slave_genetic_code)?;
    } else {
        s_seq_align_set_to_xml_hsps(hsps, kAlignSet, scope, matrix, mask_info, master_gentice_code, slave_genetic_code)?;
    }
    Ok(Some(hit))
}

/// Retrieves subject Seq-id from a Seq-align
pub(super) fn s_get_subject_id(align: &CSeq_align) -> Option<&CSeq_id> {
    match &align.segs {
        CSeq_align_C_Segs::e_Denseg(ds) => ds.ids.get(1),
        CSeq_align_C_Segs::e_Dendiag(diags) => diags.first()?.ids.get(1),
        // CStd_seg::GetIds has no Seq-ids if they are only in the locations: not in what BLAST makes.
        CSeq_align_C_Segs::e_Std(segs) => segs.first()?.ids.as_ref()?.get(1),
        _ => None,
    }
}

/// The alignments of `alnset` for one subject after another: those of a disc alignment, or several with the same subject
pub(super) fn s_next_subject<'a>(alnset: &'a [Arc<CSeq_align>], iter: &mut usize) -> Result<Cow<'a, CSeq_align_set>, CException> {
    if let CSeq_align_C_Segs::e_Disc(disc) = &alnset[*iter].segs {
        *iter += 1;
        return Ok(Cow::Borrowed(disc));
    }
    let start = *iter;
    let current_id = deref(s_get_subject_id(&alnset[start]))?;
    while *iter < alnset.len() && current_id.r#match(deref(s_get_subject_id(&alnset[*iter]))?) {
        *iter += 1;
    }
    Ok(Cow::Owned(CSeq_align_set(alnset[start..*iter].to_vec())))
}

/// Fills the list of BLAST hits, or writes them to `out_stream` if there is one
fn s_seq_align_set_to_xml_hits(hits: &mut Vec<CHit>, alnset: &CSeq_align_set, scope: &CScope, matrix: Option<&CBlastFormattingMatrix>, mask_info: Option<&TMaskedQueryRegions>, ungapped: bool, master_gentice_code: i32, slave_genetic_code: i32, out_stream: Option<&CNcbiOstream>) -> Result<(), CException> {
    let mut iter = 0;
    let mut index = 1;
    while iter < alnset.len() {
        let one_subject_alnset = s_next_subject(alnset, &mut iter)?;
        let new_hit = s_seq_align_to_xml_hit(&one_subject_alnset, scope, matrix, mask_info, ungapped, master_gentice_code, slave_genetic_code)?;
        // If returned hit is not empty, add it to the list.
        let Some(mut new_hit) = new_hit else { continue };
        new_hit.num = index;
        index += 1;
        let Some(out_stream) = out_stream else {
            hits.push(new_hit);
            continue;
        };
        let mut xml_one_hit_os = CObjectOStreamXml::new();
        xml_one_hit_os.set_encoding(eEncoding_Ascii);
        xml_one_hit_os.set_reference_dtd(false);
        xml_one_hit_os.write(&new_hit)?;
        let mut out_str = xml_one_hit_os.into_bytes();
        if find_bytes(&out_str, b"<?xml").is_some() {
            let end_xml_pos = out_str.iter().position(|c| b"\n\r".contains(c)).map_or(0, |p| p + 1);
            out_str.drain(..end_xml_pos);
        }
        out_stream.write(out_str);
    }
    Ok(())
}

pub(super) fn find_bytes(s: &[u8], what: &[u8]) -> Option<usize> {
    s.windows(what.len()).position(|w| w == what)
}

/// Create a CIteration object: results of one query
fn s_blast_xml_add_iteration(bxmlout: &mut CBlastOutput, alnset: Option<&CSeq_align_set>, seqloc: &CSeq_loc, scope: &CScope, matrix: Option<&CBlastFormattingMatrix>, mask_info: Option<&TMaskedQueryRegions>, index: usize, iteration: i32, stat: &CStatistics, is_ungapped: bool, master_gentice_code: i32, slave_genetic_code: i32, messages: &[string], out_stream: Option<&CNcbiOstream>) -> Result<(), CException> {
    let mut one_query_iter = CIteration { iter_num: iteration, ..Default::default() };
    let kSeqId = get_id(seqloc, Some(scope))?;
    let (query_id, query_def) = s_query_id_and_def(kSeqId, scope);
    one_query_iter.query_id = Some(query_id);
    one_query_iter.query_def = Some(query_def);
    one_query_iter.query_len = Some(get_length(seqloc, Some(scope))? as i32);
    one_query_iter.stat = Some(stat.clone());
    // Only add message if it is not empty.
    if !messages.is_empty() && !messages[index].is_empty() {
        one_query_iter.message = Some(messages[index].clone());
    }
    let mut serial_xml_end = string::new();
    if let Some(out_stream) = out_stream {
        let serial_xml_start;
        (serial_xml_start, serial_xml_end) = s_serialize_and_split_by(&one_query_iter, b"</Iteration_query-len>", false, false)?;
        out_stream.write(STR!(serial_xml_start, "\n<Iteration_hits>\n"));
    }
    if let Some(alnset) = alnset {
        let hits = one_query_iter.hits.insert(Vec::new());
        s_seq_align_set_to_xml_hits(hits, alnset, scope, matrix, mask_info, is_ungapped, master_gentice_code, slave_genetic_code, out_stream)?;
    }
    if let Some(out_stream) = out_stream {
        out_stream.write(STR!("</Iteration_hits>", serial_xml_end));
    } else {
        bxmlout.iterations.push(one_query_iter);
    }
    Ok(())
}

/// Id and definition line of a query. In the original this is part of the two functions that call it.
fn s_query_id_and_def(kSeqId: &CSeq_id, scope: &CScope) -> (string, string) {
    let mut query_id = None;
    let mut find = || -> Result<string, CException> {
        let bh = scope.get_bioseq_handle(kSeqId)?;
        let bh = deref(bh.as_ref())?;
        query_id = Some(CAlignFormatUtil::get_seq_id_string(&bh.get_bioseq_core().id, true));
        generate_defline(bh, 0)
    };
    let query_def = match find() {
        Ok(def) => def,
        Err(_) => {
            query_id = Some(kSeqId.as_fasta_string());
            string::new()
        }
    };
    (query_id.unwrap(), if query_def.is_empty() { b"No definition line".to_vec() } else { query_def })
}

/// Fills the search parameters data.
fn s_set_blast_xml_parameters(data: &dyn IBlastXMLReportData) -> CParameters {
    let non_zero = |val: i32| (val != 0).then_some(val);
    let non_empty = |str: string| (!str.is_empty()).then_some(str);
    CParameters {
        matrix: non_empty(data.get_matrix_name()),
        expect: data.get_evalue_threshold(),
        gap_open: data.get_gap_opening_cost(),
        gap_extend: data.get_gap_extension_cost(),
        sc_match: non_zero(data.get_match_reward()),
        sc_mismatch: non_zero(data.get_mismatch_penalty()),
        pattern: non_empty(data.get_phi_pattern()),
        filter: non_empty(data.get_filter_string()),
        ..Default::default()
    }
}

/// Fills the Karlin-Altschul parameters and other statistics for all queries.
fn s_blast_xml_get_statistics(data: &dyn IBlastXMLReportData) -> Vec<CStatistics> {
    let db_numseq = data.get_db_num_seqs();
    let db_length = data.get_db_length();
    (0..data.get_num_queries() as usize)
        .map(|index| CStatistics {
            db_num: db_numseq,
            db_len: db_length,
            hsp_len: data.get_length_adjustment(index),
            eff_space: data.get_effective_search_space(index) as f64,
            kappa: data.get_kappa(index),
            lambda: data.get_lambda(index),
            entropy: data.get_entropy(index),
        })
        .collect()
}

/// Returns publication enumeration, corresponding to a given BLAST program
pub(super) fn s_get_blast_publication(program: EProgram) -> EPublication {
    match program {
        eMegablast | eMapper => EPublication::eMegaBlast,
        ePHIBlastp | ePHIBlastn => EPublication::ePhiBlast,
        ePSIBlast => EPublication::eCompBasedStats,
        eDeltaBlast => EPublication::eDeltaBlast,
        _ => EPublication::eGappedBlast,
    }
}

/// Fills all fields in the data structure for a BLAST XML report. With `out_stream`, writes the report in parts.
pub fn blast_xml_format_report(bxmlout: &mut CBlastOutput, data: &dyn IBlastXMLReportData, out_stream: Option<&CNcbiOstream>, mut incremental_struct: Option<&mut SBlastXMLIncremental>) -> Result<(), CException> {
    let program_name = data.get_blast_program_name();
    bxmlout.version = CBlastFormatUtil::blast_get_version(&program_name);
    bxmlout.program = program_name;
    let blast_task = data.get_blast_task();
    bxmlout.reference = CReference::get_string(s_get_blast_publication(blast_task)).into();
    bxmlout.db = data.get_database_name();

    let Some(kSeqLoc) = data.get_query(0) else { NCBI_THROW!(CException, eUnknown, "Query Seq-loc is not available") };
    let scope = data.get_scope(0);
    let kSeqId = get_id(kSeqLoc, Some(scope))?;
    (bxmlout.query_id, bxmlout.query_def) = s_query_id_and_def(kSeqId, scope);
    bxmlout.query_len = get_length(kSeqLoc, Some(scope))? as i32;

    bxmlout.param = s_set_blast_xml_parameters(data);
    let matrix = data.get_matrix()?;
    let stat_vec = s_blast_xml_get_statistics(data);

    if let (Some(out_stream), Some(incremental_struct)) = (out_stream, incremental_struct.as_deref_mut())
        && incremental_struct.m_IterationNum == 0
    {
        let (serial_xml_start, mut serial_xml_end) = s_serialize_and_split_by(bxmlout, b"</BlastOutput_param>", true, true)?;
        // The original leaves out the member that isn't set: iterations.
        if let Some(pos) = find_bytes(&serial_xml_end, b"\n</BlastOutput>") {
            serial_xml_end.drain(..pos);
        }
        out_stream.write(STR!(serial_xml_start, "\n<BlastOutput_iterations>"));
        incremental_struct.m_SerialXmlEnd = STR!("\n</BlastOutput_iterations>", serial_xml_end);
    }

    for index in 0..data.get_num_queries() {
        let Some(seqloc) = data.get_query(index as usize) else {
            NCBI_THROW!(CException, eUnknown, STR!("Unable to retrieve query ", index.to_string()))
        };
        let mut iteration = 0;
        if let Some(incremental_struct) = incremental_struct.as_deref_mut() {
            incremental_struct.m_IterationNum += 1;
            iteration = incremental_struct.m_IterationNum;
        }
        let i = index as usize;
        let result = s_blast_xml_add_iteration(
            bxmlout, data.get_alignment(i), seqloc, data.get_scope(i), Some(&matrix), data.get_mask_locations(i), i, iteration, &stat_vec[i],
            !data.get_gapped_mode(), data.get_master_genetic_code(), data.get_slave_genetic_code(), data.get_messages(), out_stream,
        );
        if let Err(e) = result {
            err_post(eDiag_Error, &STR!("Failed s_BlastXMLAddIteration Q(", index.to_string(), "/", data.get_num_queries().to_string(), e.what()));
            return Ok(());
        }
    }
    Ok(())
}

/// Serializes an object, and splits the text after a tag
fn s_serialize_and_split_by<T: CSerialObject>(object: &T, tag: &[u8], add_reference_dtd: bool, add_xml_version: bool) -> Result<(string, string), CException> {
    let mut xml_one_iter_os = CObjectOStreamXml::new();
    xml_one_iter_os.set_encoding(eEncoding_Ascii);
    xml_one_iter_os.set_reference_dtd(add_reference_dtd);
    CObjectOStreamXml::set_default_dtd_file_prefix("http://www.ncbi.nlm.nih.gov/dtd/");
    if add_xml_version {
        xml_one_iter_os.write(object)?;
    } else {
        xml_one_iter_os.write_bare_object(object)?;
    }
    let mut start_part = xml_one_iter_os.into_bytes();
    let end_part = match find_bytes(&start_part, tag) {
        Some(pos) => start_part.split_off(pos + tag.len()),
        None => b"</NOT SET>".to_vec(),
    };
    Ok((start_part, end_part))
}
