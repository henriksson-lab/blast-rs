//! algo/blast/format/blastxml2_format: Formatting of BLAST results as XML2 and JSON, using the BLAST XML2 schema.
use super::blastfmtutil::*;
use super::blastxml_format::{find_bytes, s_get_blast_publication, s_get_translation_frame, s_next_subject, s_round_double};
use crate::algo::blast::api::blast_types::EProgram;
use crate::algo::blast::api::version::CReference;
use ncbi_toolkit::corelib::ncbiargs::CArgException;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr_utf8::EEncoding::eEncoding_Ascii;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::ncbiutil::find_best_choice;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::blastxml2::*;
use ncbi_toolkit::objects::seq::seqlocinfo::TMaskedQueryRegions;
use ncbi_toolkit::objects::{CDense_seg, CSeq_align, CSeq_align_C_Segs, CSeq_align_set, CSeq_id, CSeq_loc};
use ncbi_toolkit::objects::{eNa_strand_minus};
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::create_defline::generate_defline;
use ncbi_toolkit::objmgr::util::seq_loc_util::{get_length, get_length_id};
use ncbi_toolkit::objtools::align_format::align_format_util::*;
use ncbi_toolkit::objtools::align_format::showalign::{CDisplaySeqalign, SeqLocCharOption::*};
use ncbi_toolkit::objtools::align_format::showdefline::CShowBlastDefline;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::CSeqDB;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::SSeqDBTaxInfo;
use ncbi_toolkit::serial::objostrjson::CObjectOStreamJson;
use ncbi_toolkit::serial::objostrxml::CObjectOStreamXml;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::borrow::Cow;
use std::ffi::OsStr;
use std::fs::File;
use std::os::unix::ffi::OsStrExt;

/// Interface for obtaining data for BLAST XML2 report
pub trait IBlastXML2ReportData {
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
    fn get_matrix(&self) -> Option<&CBlastFormattingMatrix>;
    /// Returns query seq loc
    fn get_query_seq_loc(&self) -> &CSeq_loc;
    /// Returns list of mask locations for a given query.
    fn get_mask_locations(&self) -> &TMaskedQueryRegions;
    /// Returns number of sequences in the BLAST database.
    fn get_db_num_seqs(&self) -> i64;
    /// Returns total length of the BLAST database.
    fn get_db_length(&self) -> i64;
    /// Returns length adjustment for a given query.
    fn get_length_adjustment(&self, num: usize) -> Result<i32, CException>;
    /// Returns effective search space for a given query.
    fn get_effective_search_space(&self, num: usize) -> Result<i64, CException>;
    /// Returns Karlin-Altschul Lambda parameter for a given query.
    fn get_lambda(&self, num: usize) -> Result<f64, CException>;
    /// Returns Karlin-Altschul K parameter for a given query.
    fn get_kappa(&self, num: usize) -> Result<f64, CException>;
    /// Returns Karlin-Altschul H parameter for a given query.
    fn get_entropy(&self, num: usize) -> Result<f64, CException>;
    /// Returns scope
    fn get_scope(&self) -> &CScope;
    /// Returns set of alignments found for a given query.
    fn get_alignment_set(&self, num: usize) -> Result<Option<&CSeq_align_set>, CException>;
    /// Returns query genetic code, 0 if the query isn't translated.
    fn get_query_genetic_code(&self) -> i32;
    /// Returns database genetic code, 0 if the database isn't translated.
    fn get_db_genetic_code(&self) -> i32;
    /// Returns error messages.
    fn get_messages(&self, num: usize) -> string;
    /// Get Subject Ids for bl2seq
    fn get_subject_ids(&self) -> &[string];
    /// True if bl2seq
    fn is_bl2seq(&self) -> bool;
    /// Number of search results: iterations of psiblast, or subjects of bl2seq
    fn get_num_of_search_results(&self) -> usize;
    /// True if tax info can be retrieved
    fn can_get_tax_info(&self) -> bool;
    /// True if gapped search
    fn is_gapped_search(&self) -> bool;
    /// Composition based statistics mode
    fn get_composition_based_stats(&self) -> i32;
    /// Bl2seq mode; empty
    fn get_bl2seq_mode(&self) -> string;
    /// True if psiblast
    fn is_iterative_search(&self) -> bool;
    /// Entrez query; empty
    fn get_entrez_query(&self) -> string;
}

/// Masks the query sequence and creates the list of Hsp's
fn s_seq_align_set_to_xml_hsps(xhsp_list: &mut Vec<CHsp>, alnset: &CSeq_align_set, scope: &CScope, matrix: Option<&CBlastFormattingMatrix>, mask_info: &TMaskedQueryRegions, master_gentic_code: i32, slave_genetic_code: i32) -> Result<(), CException> {
    let mut index = 1;
    for kAlign in alnset.iter() {
        let mut xhsp = CHsp { num: index, ..Default::default() };
        index += 1;
        let mut use_this_gi = Vec::new(); // Not used here.
        let scores = CAlignFormatUtil::get_aln_scores(kAlign, &mut use_this_gi)?;
        xhsp.bit_score = s_round_double(scores.bits);
        xhsp.score = scores.score as f64;
        xhsp.evalue = s_round_double(scores.evalue);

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
        let mut ds_pt: Cow<CDense_seg> = Cow::Borrowed(kDenseg);
        if !kTranslated && kDenseg.strands.as_ref().is_some_and(|s| s[0] == eNa_strand_minus) {
            ds_pt.to_mut().reverse();
        }

        // Extract the query and subject frames and positions.
        let mut q_frame = 0;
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
            xhsp.query_strand = Some(b"Plus".to_vec());
            xhsp.hit_strand = Some(b"Plus".to_vec());
            if eNa_strand_minus == kAlign.get_seq_strand(0)? {
                xhsp.hit_strand = Some(b"Minus".to_vec());
                std::mem::swap(&mut s_start, &mut s_end);
            }
        } else if kTranslated {
            let final_aln = final_aln.as_ref().unwrap();
            align_length = final_aln.get_align_length(true)? as i32;
            num_gaps = final_aln.get_total_gap_count(-1)?;
            if query_is_na {
                q_frame = s_get_translation_frame(eNa_strand_minus != final_aln.get_seq_strand(0)?, q_start, q_end, query_length);
                xhsp.query_frame = Some(q_frame);
            }
            if subject_is_na {
                xhsp.hit_frame = Some(s_get_translation_frame(eNa_strand_minus != final_aln.get_seq_strand(1)?, s_start, s_end, subject_length));
            }
        }
        xhsp.query_from = q_start;
        xhsp.query_to = q_end;
        xhsp.hit_from = s_start;
        xhsp.hit_to = s_end;

        let mut query_seq = string::new();
        let mut masked_query_seq = string::new();
        let mut subject_seq = string::new();
        if mask_info.is_empty() {
            CBlastFormatUtil::get_whole_aln_seq_strings(&mut query_seq, &mut subject_seq, &ds_pt, scope, master_gentic_code, slave_genetic_code)?;
        } else {
            CBlastFormatUtil::get_whole_aln_seq_strings_masked(&mut query_seq, &mut masked_query_seq, &mut subject_seq, &ds_pt, scope, master_gentic_code, slave_genetic_code, mask_info, eLowerCase, q_frame)?;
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
        xhsp.qseq = if mask_info.is_empty() { query_seq } else { masked_query_seq };
        xhsp.hseq = subject_seq;
        xhsp.midline = Some(middle_seq);
        if !kIsBlastn {
            xhsp.positive = Some(num_positives);
        }
        xhsp_list.push(xhsp);
    }
    Ok(())
}

/// Fills one BLAST hit, that is all the alignments of a query and one subject, given as a disc Seq-align
fn s_seq_align_to_xml_hit(hit: &mut CHit, kAlignSet: &CSeq_align_set, scope: &CScope, matrix: Option<&CBlastFormattingMatrix>, mask_info: &TMaskedQueryRegions, ungapped: bool, master_gentice_code: i32, slave_genetic_code: i32, has_tax_db: bool) -> Result<(), CException> {
    let kSeqId = deref(kAlignSet.first())?.get_seq_id(1)?;
    let mut describe = || -> Result<(), CException> {
        let handle = scope.get_bioseq_handle(kSeqId)?;
        let subj_handle = deref(handle.as_ref())?;
        let bdl = extract_blast_deflines(subj_handle)?;
        if !bdl.is_empty() {
            for defline in &bdl {
                let mut hit_exp = CHitDescr { id: CShowBlastDefline::get_seq_id_list_string(&defline.seqid, true), ..Default::default() };
                let best_id = deref(find_best_choice(&defline.seqid, CSeq_id::text_score))?;
                let accession = CAlignFormatUtil::get_label(best_id, false);
                if !accession.is_empty() {
                    hit_exp.accession = Some(accession);
                }
                hit_exp.title = defline.title.clone();
                if let Some(tax_id) = defline.taxid.filter(|t| *t != 0) {
                    hit_exp.taxid = Some(tax_id);
                    if has_tax_db {
                        let mut taxinfo = SSeqDBTaxInfo::default();
                        CSeqDB::get_tax_info(tax_id, &mut taxinfo)?;
                        hit_exp.sciname = Some(taxinfo.scientific_name);
                    }
                }
                hit.description.push(hit_exp);
            }
        } else {
            let ids = CShowBlastDefline::get_seq_id_list(subj_handle)?;
            let mut hit_exp = CHitDescr { id: CShowBlastDefline::get_seq_id_list_string(&ids, true), ..Default::default() };
            let best_id = deref(find_best_choice(&ids, CSeq_id::text_score))?;
            if !matches!(best_id, CSeq_id::e_Local(_)) {
                let accession = CAlignFormatUtil::get_label(best_id, false);
                if !accession.is_empty() {
                    hit_exp.accession = Some(accession);
                }
            }
            hit_exp.title = Some(generate_defline(subj_handle, 0)?);
            hit.description.push(hit_exp);
        }
        hit.len = subj_handle.get_bioseq_length()? as i32;
        Ok(())
    };
    if describe().is_err() {
        // The descriptions made before the error stay.
        hit.description.push(CHitDescr { id: kSeqId.as_fasta_string(), ..Default::default() });
        hit.len = get_length_id(kSeqId, Some(scope))? as i32;
    }

    let hsps = hit.hsps.insert(Vec::new());
    if ungapped {
        let expanded_align_set = CDisplaySeqalign::prepare_blast_ungapped_seqalign(kAlignSet);
        s_seq_align_set_to_xml_hsps(hsps, &expanded_align_set, scope, matrix, mask_info, master_gentice_code, slave_genetic_code)
    } else {
        s_seq_align_set_to_xml_hsps(hsps, kAlignSet, scope, matrix, mask_info, master_gentice_code, slave_genetic_code)
    }
}

/// Fills the list of BLAST hits
fn s_set_blast_xml_hit_list(hits: &mut Vec<CHit>, data: &dyn IBlastXML2ReportData, num: usize) -> Result<(), CException> {
    let alnset = deref(data.get_alignment_set(num)?)?;
    let ungapped = !data.is_gapped_search();
    let mut iter = 0;
    let mut index = 1;
    while iter < alnset.len() {
        let mut new_hit = CHit { num: index, ..Default::default() };
        index += 1;
        let one_subject_alnset = s_next_subject(alnset, &mut iter)?;
        s_seq_align_to_xml_hit(
            &mut new_hit, &one_subject_alnset, data.get_scope(), data.get_matrix(), data.get_mask_locations(), ungapped,
            data.get_query_genetic_code(), data.get_db_genetic_code(), data.can_get_tax_info(),
        )?;
        hits.push(new_hit);
    }
    Ok(())
}

/// Fills the search parameters data.
fn s_set_blast_xml_parameters(data: &dyn IBlastXML2ReportData) -> CParameters {
    let non_zero = |val: i32| (val != 0).then_some(val);
    let non_empty = |str: string| (!str.is_empty()).then_some(str);
    let gapped = data.is_gapped_search();
    CParameters {
        matrix: non_empty(data.get_matrix_name()),
        expect: data.get_evalue_threshold(),
        sc_match: non_zero(data.get_match_reward()),
        sc_mismatch: non_zero(data.get_mismatch_penalty()),
        gap_open: gapped.then(|| data.get_gap_opening_cost()),
        gap_extend: gapped.then(|| data.get_gap_extension_cost()),
        pattern: non_empty(data.get_phi_pattern()),
        filter: non_empty(data.get_filter_string()),
        bl2seq_mode: non_empty(data.get_bl2seq_mode()),
        cbs: non_zero(data.get_composition_based_stats()),
        entrez_query: non_empty(data.get_entrez_query()),
        query_gencode: non_zero(data.get_query_genetic_code()),
        db_gencode: non_zero(data.get_db_genetic_code()),
        ..Default::default()
    }
}

/// Fills the Karlin-Altschul parameters and other statistics
fn s_set_blast_xml_statistics(data: &dyn IBlastXML2ReportData, num: usize) -> Result<CStatistics, CException> {
    let with_db = !data.is_bl2seq();
    Ok(CStatistics {
        db_num: with_db.then(|| data.get_db_num_seqs()),
        db_len: with_db.then(|| data.get_db_length()),
        hsp_len: data.get_length_adjustment(num)?,
        eff_space: data.get_effective_search_space(num)?,
        kappa: data.get_kappa(num)?,
        lambda: data.get_lambda(num)?,
        entropy: data.get_entropy(num)?,
    })
}

fn s_set_blast_xml_search(search: &mut CSearch, data: &dyn IBlastXML2ReportData, num: usize) -> Result<(), CException> {
    let q_loc = data.get_query_seq_loc();
    let q_id = deref(q_loc.get_id())?;
    let scope = data.get_scope();
    let mut describe = || -> Result<(), CException> {
        let bh = scope.get_bioseq_handle(q_id)?;
        let bh = deref(bh.as_ref())?;
        search.query_id = Some(CAlignFormatUtil::get_seq_id_string(&bh.get_bioseq_core().id, true));
        let q_title = generate_defline(bh, 0)?;
        if !q_title.is_empty() {
            search.query_title = Some(q_title);
        }
        Ok(())
    };
    if describe().is_err() {
        search.query_id = Some(q_id.as_fasta_string());
    }
    search.query_len = Some(get_length(q_loc, Some(scope))? as i32);

    let mask_locs = data.get_mask_locations();
    if !mask_locs.is_empty() {
        let masks = mask_locs.iter().filter(|loc| loc.get_strand() != eNa_strand_minus);
        search.query_masking = Some(masks.map(|loc| CRange { from: loc.get_interval().from as i32, to: loc.get_interval().to as i32 }).collect());
    }

    search.stat = Some(s_set_blast_xml_statistics(data, num)?);

    let mut msg = data.get_messages(num);
    if data.get_alignment_set(num)?.is_none() {
        msg.extend_from_slice(b" \n");
        msg.extend_from_slice(kNoHitsFound.as_bytes());
        search.message = Some(msg);
        return Ok(());
    }
    if !msg.is_empty() {
        search.message = Some(msg);
    }
    s_set_blast_xml_hit_list(search.hits.insert(Vec::new()), data, num)
}

fn s_fill_blast_output(data: &dyn IBlastXML2ReportData) -> Result<CBlastOutput2, CException> {
    let program_name = data.get_blast_program_name();
    let mut searches = Vec::new();
    // Without either, there is one result.
    let count = if data.is_bl2seq() || data.is_iterative_search() { data.get_num_of_search_results() } else { 1 };
    for i in 0..count {
        let mut search = CSearch::default();
        s_set_blast_xml_search(&mut search, data, i)?;
        searches.push(search);
    }
    let results = if data.is_bl2seq() {
        CResults::e_Bl2seq(searches)
    } else if data.is_iterative_search() {
        CResults::e_Iterations(searches.into_iter().enumerate().map(|(i, search)| CIteration { iter_num: i as i32 + 1, search }).collect())
    } else {
        CResults::e_Search(searches.pop().unwrap())
    };
    let report = CReport {
        version: CBlastFormatUtil::blast_get_version(&program_name),
        program: program_name,
        reference: CReference::get_string(s_get_blast_publication(data.get_blast_task())).into(),
        search_target: if data.get_subject_ids().is_empty() { CTarget::e_Db(data.get_database_name()) } else { CTarget::e_Subjects(data.get_subject_ids().to_vec()) },
        params: s_set_blast_xml_parameters(data),
        results,
    };
    Ok(CBlastOutput2 { report: Some(report), error: None })
}

fn s_write_xml2_object_no_header(bxmlout: &CBlastOutput2, out_stream: &CNcbiOstream) -> Result<(), CException> {
    let mut xml_out = CObjectOStreamXml::new();
    xml_out.set_encoding(eEncoding_Ascii);
    xml_out.set_enforced_std_xml(true);
    xml_out.write_no_file_header(bxmlout)?;
    out_stream.write(xml_out.into_bytes());
    Ok(())
}

/// The settings of the stream for whole files
fn s_new_xml2_stream() -> CObjectOStreamXml {
    let mut xml_out = CObjectOStreamXml::new();
    xml_out.set_encoding(eEncoding_Ascii);
    xml_out.set_reference_schema(true);
    xml_out.set_use_schema_location(true);
    xml_out.set_enforced_std_xml(true);
    xml_out.set_dtd_file_prefix("http://www.ncbi.nlm.nih.gov/data_specs/schema_alt/");
    xml_out.set_default_schema_namespace("http://www.ncbi.nlm.nih.gov");
    xml_out
}

fn s_write_xml2_object(bxmlout: &CBlastOutput2, out_stream: &CNcbiOstream) -> Result<(), CException> {
    let mut xml_out = s_new_xml2_stream();
    xml_out.write(bxmlout)?;
    out_stream.write(xml_out.into_bytes());
    Ok(())
}

/// `BlastXML2_FormatReport(data, CNcbiOstream*)`: Fills all fields in the data structure and writes it without header.
pub fn blast_xml2_format_report(data: &dyn IBlastXML2ReportData, out_stream: &CNcbiOstream) {
    let result = s_fill_blast_output(data).and_then(|bxmlout| s_write_xml2_object_no_header(&bxmlout, out_stream));
    if let Err(e) = result {
        err_post(eDiag_Error, &STR!(e.get_msg(), e.what()));
    }
}

fn s_open_output_file(file_name: &[u8]) -> Result<CNcbiOstream, CException> {
    match File::create(OsStr::from_bytes(file_name)) {
        Ok(file) => Ok(CNcbiOstream::new(Box::new(file))),
        Err(_) => NCBI_THROW!(CArgException, eInvalidArg, "Cannot open output file"),
    }
}

/// `BlastXML2_FormatReport(data, string file_name)`: the same, into a file of its own
pub fn blast_xml2_format_report_file(data: &dyn IBlastXML2ReportData, file_name: &[u8]) -> Result<(), CException> {
    let out_stream = s_open_output_file(file_name)?;
    let bxmlout = s_fill_blast_output(data)?;
    s_write_xml2_object(&bxmlout, &out_stream)
}

/// Writes the header for a file with several reports
pub fn blast_xml2_print_header(out_stream: &CNcbiOstream) -> Result<(), CException> {
    let mut xml_out = s_new_xml2_stream();
    xml_out.write(&CBlastXML2::default())?;
    let mut out_str = xml_out.into_bytes();
    if let Some(end_pos) = find_bytes(&out_str, b"</BlastXML2>") {
        out_str.truncate(end_pos);
    }
    out_stream.write(out_str);
    Ok(())
}

/// Writes an error as a report
pub fn blast_xml2_format_error(exit_code: i32, err_msg: &string, out_stream: &CNcbiOstream) -> Result<(), CException> {
    let error = CErr { code: exit_code, message: (!err_msg.is_empty()).then(|| err_msg.clone()) };
    s_write_xml2_object(&CBlastOutput2 { report: None, error: Some(error) }, out_stream)
}

pub fn blast_json_print_header(out_stream: &CNcbiOstream) {
    out_stream.write("{\n\"BlastOutput2\": [\n");
}

fn s_write_json_object_no_header(bxmlout: &CBlastOutput2, out_stream: &CNcbiOstream) -> Result<(), CException> {
    let mut json_out = CObjectOStreamJson::new();
    json_out.set_default_string_encoding(eEncoding_Ascii);
    json_out.write_indented(bxmlout)?;
    out_stream.write(json_out.into_bytes());
    Ok(())
}

fn s_write_json_object(bxmlout: &CBlastOutput2, out_stream: &CNcbiOstream) -> Result<(), CException> {
    let mut json_out = CObjectOStreamJson::new();
    json_out.set_default_string_encoding(eEncoding_Ascii);
    json_out.write(bxmlout)?;
    out_stream.write(json_out.into_bytes());
    Ok(())
}

/// `BlastJSON_FormatReport(data, string file_name)`
pub fn blast_json_format_report_file(data: &dyn IBlastXML2ReportData, file_name: &[u8]) -> Result<(), CException> {
    let out_stream = s_open_output_file(file_name)?;
    let bxmlout = s_fill_blast_output(data)?;
    s_write_json_object(&bxmlout, &out_stream)
}

/// `BlastJSON_FormatReport(data, CNcbiOstream*)`
pub fn blast_json_format_report(data: &dyn IBlastXML2ReportData, out_stream: &CNcbiOstream) {
    let result = s_fill_blast_output(data).and_then(|bxmlout| s_write_json_object_no_header(&bxmlout, out_stream));
    if let Err(e) = result {
        err_post(eDiag_Error, &STR!(e.get_msg(), e.what()));
    }
}
