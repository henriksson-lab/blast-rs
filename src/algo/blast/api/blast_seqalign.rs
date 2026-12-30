//! algo/blast/api/blast_seqalign: conversion of the results of the C core to Seq-aligns.
use super::blast_aux::CBlastHSPResults;
use super::blast_seqinfosrc::*;
use super::blast_types::*;
use super::query_data::ILocalQueryData;
use ncbi_toolkit::STR;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_encoding::BLASTNA_TO_IUPACNA;
use crate::algo::blast::core::blast_hits::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::gapinfo::*;
use crate::algo::blast::core::jumper::MAPPER_SPLICE_SIGNAL;
use crate::algo::blast::core::spliced_hits::HSPChain;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Info, log_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::general::{CObject_id, CUser_object};
use ncbi_toolkit::objects::seq::seqlocinfo::{TMaskedQueryRegions, TSeqLocInfoVector};
use ncbi_toolkit::objects::seqalign::*;
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objmgr::util::seq_align_util::remap_align_to_loc;
use ncbi_toolkit::util::range::TSeqRange;
use core::ptr::null;
use libc::free;
use std::sync::Arc;

const SMALLEST_EVALUE: f64 = 1.0e-180;
const GAP_VALUE: i32 = -1;

// All of the functions below create pairwise alignments
const kBlastAlignmentDim: i32 = 2;

/// Converts a frame into the appropriate strand
fn s_frame2_strand(frame: i16) -> ENa_strand {
    match frame {
        1.. => eNa_strand_plus,
        0 => eNa_strand_unknown,
        _ => eNa_strand_minus,
    }
}

/// Advances position in a sequence, according to an edit script instruction.
fn s_get_curr_pos(pos: &mut i32, pos2advance: i32) -> i32 {
    let retval = if *pos < 0 { -(*pos + pos2advance - 1) } else { *pos };
    *pos += pos2advance;
    retval
}

/// Finds the starting position of a sequence segment in an alignment, given an editing script.
fn s_get_alignment_start(curr_pos: &mut i32, num: i32, strand: ENa_strand, translate: bool, length: i32, original_length: i32, frame: i16) -> TSeqPos {
    let frame = frame as i32;
    let curr = s_get_curr_pos(curr_pos, num);
    let retval = if strand == eNa_strand_minus {
        if translate { original_length - CODON_LENGTH as i32 * (curr + num) + frame + 1 } else { length - curr - num }
    } else if translate {
        frame - 1 + CODON_LENGTH as i32 * curr
    } else {
        curr
    };
    retval as TSeqPos
}

/// Finds length of a protein frame given a nucleotide length and a frame number.
fn s_get_protein_frame_length(nuc_length: i32, frame: i16) -> i32 {
    (nuc_length - ((frame as i32).abs() - 1) % CODON_LENGTH as i32) / CODON_LENGTH as i32
}

/// Fills vectors of start positions, lengths and strands for all alignment segments.
unsafe fn s_collect_seq_align_data(hsp: *const BlastHSP, esp: *const GapEditScript, first: u32, nsegs: u32, starts: &mut Vec<i32>, lengths: &mut Vec<TSeqPos>, strands: &mut Vec<ENa_strand>, query_length: i32, subject_length: i32, translate1: bool, translate2: bool) {
    let hsp = &*hsp;
    let mut start1 = hsp.query.offset; // start of alignment on master sequence
    let mut start2 = hsp.subject.offset; // start of alignment on slave sequence

    lengths.reserve(nsegs as usize);
    starts.reserve(nsegs as usize * kBlastAlignmentDim as usize);
    strands.reserve(nsegs as usize * kBlastAlignmentDim as usize);

    let length1 = if translate1 { s_get_protein_frame_length(query_length, hsp.query.frame) } else { query_length };
    let length2 = if translate2 { s_get_protein_frame_length(subject_length, hsp.subject.frame) } else { subject_length };

    let m_strand = s_frame2_strand(hsp.query.frame);
    let s_strand = s_frame2_strand(hsp.subject.frame);

    let mut esp_index = first;
    while esp_index < (*esp).size as u32 && esp_index < first + nsegs {
        let num = *(*esp).num.add(esp_index as usize);
        let mut m_start = || s_get_alignment_start(&mut start1, num, m_strand, translate1, length1, query_length, hsp.query.frame) as i32;
        let mut s_start = || s_get_alignment_start(&mut start2, num, s_strand, translate2, length2, subject_length, hsp.subject.frame) as i32;
        match *(*esp).op_type.add(esp_index as usize) {
            eGapAlignDecline | eGapAlignSub => {
                strands.extend([m_strand, s_strand]);
                starts.extend([m_start(), s_start()]);
            }
            // Insertion on the master sequence (gap on slave)
            eGapAlignIns => {
                strands.extend([m_strand, if esp_index == 0 { eNa_strand_unknown } else { s_strand }]);
                starts.extend([m_start(), GAP_VALUE]);
            }
            // Deletion on master sequence (gap; insertion on slave)
            eGapAlignDel => {
                strands.extend([if esp_index == 0 { eNa_strand_unknown } else { m_strand }, s_strand]);
                starts.extend([GAP_VALUE, s_start()]);
            }
            _ => {}
        }
        lengths.push(num as TSeqPos);
        esp_index += 1;
    }

    // Make sure the vectors have the right size
    let nsegs = nsegs as usize;
    lengths.resize(nsegs, 0);
    starts.resize(nsegs * 2, 0);
    strands.resize(nsegs * 2, eNa_strand_unknown);
}

/// Creates a Dense-seg object from the starts, lengths and strands vectors and two Seq-ids.
fn s_create_denseg(master: &CSeq_id, slave: &CSeq_id, starts: Vec<i32>, lengths: Vec<TSeqPos>, strands: Vec<ENa_strand>) -> CDense_seg {
    CDense_seg { dim: Some(kBlastAlignmentDim), numseg: lengths.len() as i32, ids: vec![master.clone(), slave.clone()], starts, lens: lengths, strands: Some(strands), scores: None, widths: None }
}

/// Creates a Std-seg object from the starts, lengths and strands vectors and two Seq-ids for a translated search.
fn s_create_std_segs(master: &CSeq_id, slave: &CSeq_id, starts: &[i32], lengths: &[TSeqPos], strands: &[ENa_strand], translate_master: bool, translate_slave: bool) -> Vec<Arc<CStd_seg>> {
    let make_loc = |id: &CSeq_id, i: usize, row: usize, translate: bool| {
        let start = starts[2 * i + row];
        if start == GAP_VALUE {
            return CSeq_loc::e_Empty(id.clone());
        }
        let length = if translate { CODON_LENGTH as u32 * lengths[i] } else { lengths[i] };
        let stop = (start as u32).wrapping_add(length).wrapping_sub(1);
        s_make_int(id, start as u32, stop, strands[2 * i + row])
    };
    (0..lengths.len())
        .map(|i| CStd_seg {
            dim: Some(kBlastAlignmentDim),
            ids: Some(vec![master.clone(), slave.clone()]),
            loc: vec![make_loc(master, i, 0, translate_master), make_loc(slave, i, 1, translate_slave)],
            scores: None,
        })
        .map(Arc::new)
        .collect()
}

/// An interval whose strand is set, also if it is unknown
fn s_make_int(id: &CSeq_id, from: TSeqPos, to: TSeqPos, strand: ENa_strand) -> CSeq_loc {
    CSeq_loc::e_Int(CSeq_interval { id: id.clone(), from, to, strand: Some(strand), ..Default::default() })
}

/// Checks if any decline-to-align segments immediately follow an insertion or deletion, and swaps any
/// such segments so indels are always to the right of the decline-to-align segments.
unsafe fn s_correct_uasequence(hsp: *mut BlastHSP) {
    let esp = (*hsp).gap_info;
    for index in 1..(*esp).size.max(1) as usize {
        let op_type = (*esp).op_type;
        // if GAPALIGN_DECLINE immediately follows an insertion or deletion
        if *op_type.add(index) == eGapAlignDecline && (*op_type.add(index - 1) == eGapAlignIns || *op_type.add(index - 1) == eGapAlignDel) {
            // This is invalid condition and regions should be exchanged
            (*esp).num.add(index).swap((*esp).num.add(index - 1));
            op_type.add(index).swap(op_type.add(index - 1));
        }
    }
}

/// Create a Spliced-seg of a chain of HSPs of a mapped RNA read
pub unsafe fn make_spliced_seg(spliced_seg: &mut CSpliced_seg, product_id: &CSeq_id, genomic_id: &CSeq_id, product_length: i32, chain: *const HSPChain) {
    spliced_seg.product_id = Some(product_id.clone());
    spliced_seg.genomic_id = Some(genomic_id.clone());

    debug_assert!(!(*chain).hsps.is_null());
    let first_hsp = (*(*chain).hsps).hsp;
    let product_strand = s_frame2_strand((*first_hsp).query.frame);
    let genomic_strand = s_frame2_strand((*first_hsp).subject.frame);

    spliced_seg.product_type = CSpliced_seg::eProduct_type_transcript;
    spliced_seg.product_length = Some(product_length as TSeqPos);
    let exons = &mut spliced_seg.exons;

    const kGap: u8 = 15; // Gap in BLASTNA
    let has_signal = |edge: u8| edge as i32 & MAPPER_SPLICE_SIGNAL != 0;
    let bases = |edge: u8| CSplice_site { bases: vec![BLASTNA_TO_IUPACNA[(edge as usize >> 2) & 3] as u8, BLASTNA_TO_IUPACNA[edge as usize & 3] as u8] };

    let mut h = (*chain).hsps;
    while !h.is_null() {
        let hsp = (*h).hsp;

        // find the last HSP of this exon: only a splice signal ends it
        let mut last_h = h;
        while !(*last_h).next.is_null() && !has_signal((*(*(*last_h).hsp).map_info).right_edge) {
            last_h = (*last_h).next;
        }
        let last_hsp = (*last_h).hsp;

        let mut exon = CSpliced_exon {
            product_start: CProduct_pos::e_Nucpos((*hsp).query.offset as TSeqPos),
            product_end: CProduct_pos::e_Nucpos(((*last_hsp).query.end - 1) as TSeqPos),
            genomic_start: (*hsp).subject.offset as TSeqPos,
            genomic_end: ((*last_hsp).subject.end - 1) as TSeqPos,
            product_strand: Some(product_strand),
            genomic_strand: Some(genomic_strand),
            ..Default::default()
        };

        if has_signal((*(*hsp).map_info).left_edge) {
            exon.acceptor_before_exon = Some(bases((*(*hsp).map_info).left_edge));
        }
        if has_signal((*(*last_hsp).map_info).right_edge) {
            exon.donor_after_exon = Some(bases((*(*last_hsp).map_info).right_edge));
        }

        let mut parts = vec![];
        let mut hh = h;
        let mut prev: *const BlastHSP = null();
        while hh != (*last_h).next {
            let hh_hsp = &*(*hh).hsp;
            let mut query_pos = hh_hsp.query.offset;

            if !prev.is_null() {
                let prev_hsp: &BlastHSP = &*prev;
                if hh_hsp.query.offset > prev_hsp.query.end {
                    parts.push(CSpliced_exon_chunk::e_Product_ins((hh_hsp.query.offset - prev_hsp.query.end) as TSeqPos));
                }
                if hh_hsp.subject.offset > prev_hsp.subject.end {
                    parts.push(CSpliced_exon_chunk::e_Genomic_ins((hh_hsp.subject.offset - prev_hsp.subject.end) as TSeqPos));
                }
            }

            let hsp_edits = &*(*hh_hsp.map_info).edits;
            for i in 0..hsp_edits.num_edits as usize {
                let edit = &*hsp_edits.edits.add(i);
                let num_matches = edit.query_pos - query_pos;
                query_pos += num_matches;
                debug_assert!(num_matches >= 0);
                if num_matches > 0 {
                    parts.push(CSpliced_exon_chunk::e_Match(num_matches as TSeqPos));
                }

                debug_assert!(edit.query_base != kGap || edit.subject_base != kGap);
                parts.push(if edit.query_base == kGap {
                    CSpliced_exon_chunk::e_Genomic_ins(1)
                } else {
                    query_pos += 1;
                    if edit.subject_base == kGap { CSpliced_exon_chunk::e_Product_ins(1) } else { CSpliced_exon_chunk::e_Mismatch(1) }
                });
            }

            let num_matches = (hh_hsp.query.end - query_pos).max(0);
            if num_matches > 0 {
                parts.push(CSpliced_exon_chunk::e_Match(num_matches as TSeqPos));
            }
            prev = (*hh).hsp.cast_const();
            hh = (*hh).next;
        }
        if !parts.is_empty() {
            exon.parts = Some(parts);
        }
        exons.push(exon);
        h = (*last_h).next;
    }
    exons.shrink_to_fit(); // Magic-BLAST has many alignments with one exon at the same time
}

/// Creates a Dense-seg or Std-seg Seq-align
fn s_create_seq_align(master: &CSeq_id, slave: &CSeq_id, starts: Vec<i32>, lengths: Vec<TSeqPos>, strands: Vec<ENa_strand>, translate_master: bool, translate_slave: bool) -> CSeq_align {
    let segs = if translate_master || translate_slave {
        CSeq_align_C_Segs::e_Std(s_create_std_segs(master, slave, &starts, &lengths, &strands, translate_master, translate_slave))
    } else {
        CSeq_align_C_Segs::e_Denseg(s_create_denseg(master, slave, starts, lengths, strands))
    };
    CSeq_align { type_: CSeq_align::eType_partial, dim: Some(kBlastAlignmentDim), segs, ..Default::default() }
}

/// Converts a traceback editing block to a Seq-align, provided the 2 sequence identifiers.
unsafe fn s_blast_hsp2_seq_align(program: EBlastProgramType, hsp: *mut BlastHSP, id1: &CSeq_id, id2: &CSeq_id, query_length: i32, subject_length: i32) -> Option<CSeq_align> {
    let mut starts = vec![];
    let mut lengths = vec![];
    let mut strands = vec![];

    if (*hsp).score == 0 {
        return None;
    }

    // Is there a decline-to-align segment?
    let esp = (*hsp).gap_info;
    let size = (*esp).size;
    let op_type = |i: i32| *(*esp).op_type.add(i as usize);
    let is_disc_align = (0..size).any(|i| op_type(i) == eGapAlignDecline);

    let translate1 = program == eBlastTypeBlastx || program == eBlastTypeTblastx || program == eBlastTypeRpsTblastn;
    let translate2 = program == eBlastTypeTblastn || program == eBlastTypePsiTblastn || program == eBlastTypeTblastx;

    if is_disc_align {
        // By request of Steven Altschul - we need to have the unaligned part being to the left if it
        // is adjacent to the gap (insertion or deletion) - so this function will do shuffeling
        s_correct_uasequence(hsp);

        let mut disc = CSeq_align_set::default();
        let mut nsegs = 0;
        for first in 0..size {
            let mut skip_region = false;
            let mut index2 = first;
            while index2 < size {
                if op_type(index2) == eGapAlignDecline {
                    if nsegs != 0 {
                        // end of aligned region
                        break;
                    }
                    while index2 < size && op_type(index2) == eGapAlignDecline {
                        nsegs += 1;
                        index2 += 1;
                    }
                    skip_region = true;
                    break;
                }
                index2 += 1;
                nsegs += 1;
            }

            // build seqalign for required regions only
            if !skip_region {
                s_collect_seq_align_data(hsp, esp, 0, nsegs, &mut starts, &mut lengths, &mut strands, query_length, subject_length, translate1, translate2);
                disc.push(Arc::new(s_create_seq_align(id1, id2, starts.clone(), lengths.clone(), strands.clone(), translate1, translate2)));
            }
        }
        let segs = if disc.is_empty() { CSeq_align_C_Segs::e_not_set } else { CSeq_align_C_Segs::e_Disc(disc) };
        Some(CSeq_align { type_: CSeq_align::eType_partial, dim: Some(kBlastAlignmentDim), segs, ..Default::default() })
    } else {
        s_collect_seq_align_data(hsp, esp, 0, size as u32, &mut starts, &mut lengths, &mut strands, query_length, subject_length, translate1, translate2);
        Some(s_create_seq_align(id1, id2, starts, lengths, strands, translate1, translate2))
    }
}

/// This function is used for Out-Of-Frame traceback conversion. Converts an OOF editing script chain to
/// a Seq-align of type Std-seg.
unsafe fn s_oofblast_hsp2_seq_align(program: EBlastProgramType, hsp: *mut BlastHSP, query_id: &CSeq_id, subject_id: &CSeq_id, query_length: i32, subject_length: i32) -> CSeq_align {
    let hsp = &*hsp;
    let mut segs: Vec<Arc<CStd_seg>> = vec![];
    // Where the last intervals are that a frame shift can change: the segment that has them
    let mut seq_int1_last: Option<usize> = None;
    let mut seq_int2_last: Option<usize> = None;

    let reverse = program == eBlastTypeBlastx;
    let (seg1, seg2, original_length1, original_length2, id1, id2) =
        if reverse { (&hsp.subject, &hsp.query, subject_length, query_length, subject_id, query_id) } else { (&hsp.query, &hsp.subject, query_length, subject_length, query_id, subject_id) };
    let mut start1 = seg1.offset;
    let mut start2 = seg2.offset;
    let strand1 = s_frame2_strand(seg1.frame);
    let strand2 = s_frame2_strand(seg2.frame);
    let minus2 = strand2 == eNa_strand_minus;

    let add_seg = |segs: &mut Vec<Arc<CStd_seg>>, slp1: CSeq_loc, slp2: CSeq_loc| {
        let (ids, loc) = if reverse { (vec![id2.clone(), id1.clone()], vec![slp2, slp1]) } else { (vec![id1.clone(), id2.clone()], vec![slp1, slp2]) };
        segs.push(Arc::new(CStd_seg { dim: Some(kBlastAlignmentDim), ids: Some(ids), loc, scores: None }));
    };
    // on the minus strand the positions count from the other end
    let make_int2 = |from2: i32, to2: i32| {
        if minus2 { s_make_int(id2, (original_length2 - to2 - 1) as TSeqPos, (original_length2 - from2 - 1) as TSeqPos, strand2) } else { s_make_int(id2, from2 as TSeqPos, to2 as TSeqPos, strand2) }
    };

    let mut first_shift = false;
    let esp = &*hsp.gap_info;
    for index in 0..esp.size as usize {
        let num = *esp.num.add(index);
        let op = *esp.op_type.add(index);
        let this_seg = segs.len();
        let (slp1, slp2) = match op {
            // deletion of three nucleotides.
            eGapAlignDel => {
                first_shift = false;
                let from1 = s_get_curr_pos(&mut start1, num);
                let to1 = start1.min(original_length1) - 1;
                // Empty nucleotide piece
                seq_int1_last = Some(this_seg);
                // Keep previous seq_int2_last, in case there is a frame shift immediately after this gap
                (s_make_int(id1, from1 as TSeqPos, to1 as TSeqPos, strand1), CSeq_loc::e_Empty(id2.clone()))
            }
            // insertion of three nucleotides.
            eGapAlignIns => {
                // If gap is followed after frameshift - we have to add this element for the alignment to be correct
                let mut int1_seg = this_seg;
                if first_shift {
                    // Second frameshift in a row
                    // Protein coordinates
                    let from1 = s_get_curr_pos(&mut start1, 1);
                    let mut to1 = start1.min(original_length1) - 1;
                    // Nucleotide scale shifted by op_type
                    let from2 = s_get_curr_pos(&mut start2, 3);
                    let to2 = start2.min(original_length2) - 1;
                    if start2 > original_length2 {
                        to1 -= 1;
                    }
                    // Transfer to DNA minus strand coordinates
                    add_seg(&mut segs, s_make_int(id1, from1 as TSeqPos, to1 as TSeqPos, strand1), make_int2(from2, to2));
                    int1_seg += 1;
                }
                first_shift = false;

                // Protein piece is empty; nucleotide scale shifted by 3, protein gapped
                let from2 = s_get_curr_pos(&mut start2, num * 3);
                let to2 = start2.min(original_length2) - 1;
                seq_int1_last = None;
                seq_int2_last = Some(int1_seg); // Will be used to adjust "to" value
                (CSeq_loc::e_Empty(id1.clone()), make_int2(from2, to2))
            }
            // Substitution.
            eGapAlignSub => {
                first_shift = false;
                // Protein coordinates
                let from1 = s_get_curr_pos(&mut start1, num);
                let mut to1 = start1.min(original_length1) - 1;
                // Adjusting last segment and new start point in nucleotide coordinates
                let from2 = s_get_curr_pos(&mut start2, num * op as i32);
                let mut to2 = start2 - 1;
                // Chop off three bases and one residue at a time.
                // Why does this happen???
                while to2 >= original_length2 {
                    to2 -= 3;
                    to1 -= 1;
                }
                seq_int1_last = Some(this_seg); // Will be used to adjust "to" value
                seq_int2_last = Some(this_seg);
                (s_make_int(id1, from1 as TSeqPos, to1 as TSeqPos, strand1), make_int2(from2, to2))
            }
            // gap of two nucleotides, of one nucleotide; insertion of one nucleotide, of two nucleotides.
            eGapAlignDel2 | eGapAlignDel1 | eGapAlignIns1 | eGapAlignIns2 => {
                let shift = op as i32 - 3;
                if first_shift {
                    // Second frameshift in a row
                    // Protein coordinates
                    let from1 = s_get_curr_pos(&mut start1, 1);
                    let mut to1 = start1.min(original_length1) - 1;
                    // Nucleotide scale shifted by op_type
                    let from2 = s_get_curr_pos(&mut start2, op as i32);
                    let mut to2 = start2 - 1;
                    if to2 >= original_length2 {
                        to2 = original_length2 - 1;
                        to1 -= 1;
                    }
                    seq_int1_last = Some(this_seg);
                    seq_int2_last = Some(this_seg);
                    (s_make_int(id1, from1 as TSeqPos, to1 as TSeqPos, strand1), make_int2(from2, to2))
                } else {
                    first_shift = true;
                    // If this substitution is following simple frameshift we do not need to start new segment,
                    // but may continue old one
                    if let Some(last2) = seq_int2_last {
                        s_get_curr_pos(&mut start2, num * shift);
                        let seg2_loc = usize::from(!reverse);
                        let mut extend1 = false;
                        if let CSeq_loc::e_Int(int2) = &mut Arc::make_mut(&mut segs[last2]).loc[seg2_loc] {
                            // Transfer to DNA minus strand coordinates
                            if minus2 { int2.from = (original_length2 - start2) as TSeqPos } else { int2.to = (start2 - 1) as TSeqPos }

                            // Adjustment for multiple shifts - theoretically possible, but very improbable
                            if int2.from > int2.to {
                                if minus2 { int2.from = int2.from.wrapping_sub(3) } else { int2.to = int2.to.wrapping_add(3) }
                                extend1 = true;
                            }
                        }
                        if let (true, Some(last1)) = (extend1, seq_int1_last)
                            && let CSeq_loc::e_Int(int1) = &mut Arc::make_mut(&mut segs[last1]).loc[1 - seg2_loc]
                            && int1.to != 0
                        {
                            int1.to = int1.to.wrapping_add(1);
                        }
                        continue;
                    }
                    if shift <= 0 {
                        continue; // Main loop
                    }
                    // Protein piece is empty
                    // Simulating insertion of nucleotides
                    let from2 = s_get_curr_pos(&mut start2, num * shift);
                    let to2 = start2.min(original_length2) - 1;
                    let mut slp2 = make_int2(from2, to2);
                    slp2.reset_strand();
                    seq_int1_last = None;
                    seq_int2_last = Some(this_seg); // Will be used to adjust "to" value
                    (CSeq_loc::e_Empty(id1.clone()), slp2)
                }
            }
            _ => continue,
        };
        add_seg(&mut segs, slp1, slp2);
    }

    let segs = if segs.is_empty() { CSeq_align_C_Segs::e_not_set } else { CSeq_align_C_Segs::e_Std(segs) };
    CSeq_align { dim: Some(kBlastAlignmentDim), type_: CSeq_align::eType_partial, segs, ..Default::default() }
}

/// Creates and initializes CScore with i (if it's non-zero) or d
fn s_make_score(ident_string: &[u8], value: CScore_C_Value) -> CScore {
    CScore { id: Some(CObject_id::e_Str(ident_string.to_vec())), value }
}

/// Creates a list of score/value pairs for one HSP
unsafe fn s_build_score_list(hsp: *const BlastHSP, seqid_list: &[string], query_length: i32) -> Vec<CScore> {
    let mut scores = Vec::with_capacity(10 + seqid_list.len());
    if hsp.is_null() {
        return scores;
    }
    let hsp_ptr = hsp;
    let hsp = &*hsp;
    let int = |name: &str, i: i32| s_make_score(name.as_bytes(), CScore_C_Value::e_Int(i));
    let real = |name: &str, d: f64| s_make_score(name.as_bytes(), CScore_C_Value::e_Real(d));

    if hsp.score != 0 {
        scores.push(int("score", hsp.score));
        scores.push(int("blast_score", hsp.score));
    }
    if hsp.num > 1 {
        scores.push(int("sum_n", hsp.num));
    }

    // Set the E-Value
    let evalue = if hsp.evalue < SMALLEST_EVALUE { 0.0 } else { hsp.evalue };
    if evalue >= 0.0 {
        scores.push(real(if hsp.num <= 1 { "e_value" } else { "sum_e" }, evalue));
    }

    // Calculate the bit score from the raw score
    if hsp.bit_score >= 0.0 {
        scores.push(real("bit_score", hsp.bit_score));
    }

    // Set the identity score
    if hsp.num_ident >= 0 {
        scores.push(int("num_ident", hsp.num_ident));
    }

    // Set the compositional adjustment method
    if hsp.comp_adjustment_method > 0 {
        scores.push(int("comp_adjustment_method", hsp.comp_adjustment_method as i32));
    }

    for sid in seqid_list {
        scores.push(s_make_score(sid, CScore_C_Value::e_Int(0)));
    }

    // Set the num positives score
    if hsp.num_positives > 0 {
        scores.push(int("num_positives", hsp.num_positives));
    }

    if query_length > 0 {
        scores.push(real("hsp_percent_coverage", blast_hsp_get_query_coverage(hsp_ptr, query_length)));
    }
    scores
}

/// Given a list of seqids, add the user object "use_this_seqid" to the alignment
fn s_add_user_object_to_seq_align(seqalign: &mut CSeq_align, seqid_list: &[string]) {
    if seqid_list.is_empty() {
        return;
    }
    let mut userObject = CUser_object { type_: CObject_id::e_Str(b"use_this_seqid".to_vec()), ..Default::default() };
    userObject.add_field_strs("SEQIDS", seqid_list);
    seqalign.ext.get_or_insert_default().push(userObject);
}

/// Creates a Dense-diag object from HSP information and sequence identifiers for a non-translated ungapped search.
unsafe fn x_ungapped_hsp_to_dense_diag(hsp: *mut BlastHSP, query_id: &CSeq_id, subject_id: &CSeq_id, query_length: i32, subject_length: i32, seqid_list: &[string]) -> CDense_diag {
    let h = &*hsp;
    let start = |seg: &BlastSeg, length: i32| (if seg.frame >= 0 { seg.offset } else { length - seg.end }) as TSeqPos;
    CDense_diag {
        dim: Some(kBlastAlignmentDim),
        ids: vec![query_id.clone(), subject_id.clone()],
        starts: vec![start(&h.query, query_length), start(&h.subject, subject_length)],
        len: (h.query.end - h.query.offset) as TSeqPos,
        strands: Some(vec![s_frame2_strand(h.query.frame), s_frame2_strand(h.subject.frame)]),
        scores: Some(s_build_score_list(hsp, seqid_list, query_length)),
    }
}

unsafe fn s_hsp_to_std_seg(hsp: *mut BlastHSP, query_id: &CSeq_id, subject_id: &CSeq_id, query_length: i32, subject_length: i32, seqid_list: &[string], range: fn(&BlastSeg, i32) -> (i32, i32)) -> CStd_seg {
    let make_loc = |id: &CSeq_id, seg: &BlastSeg, length: i32| {
        let (from, to) = range(seg, length);
        s_make_int(id, from as TSeqPos, to as TSeqPos, s_frame2_strand(seg.frame))
    };
    CStd_seg {
        dim: Some(kBlastAlignmentDim),
        ids: Some(vec![query_id.clone(), subject_id.clone()]),
        loc: vec![make_loc(query_id, &(*hsp).query, query_length), make_loc(subject_id, &(*hsp).subject, subject_length)],
        scores: Some(s_build_score_list(hsp, seqid_list, query_length)),
    }
}

/// Creates a Std-seg object from HSP information and sequence identifiers for a translated ungapped search.
unsafe fn x_ungapped_hsp_to_std_seg(hsp: *mut BlastHSP, query_id: &CSeq_id, subject_id: &CSeq_id, query_length: i32, subject_length: i32, seqid_list: &[string]) -> CStd_seg {
    const kCodon: i32 = CODON_LENGTH as i32;
    s_hsp_to_std_seg(hsp, query_id, subject_id, query_length, subject_length, seqid_list, |seg, length| {
        let frame = seg.frame as i32;
        match frame {
            0 => (seg.offset, seg.end - 1),
            1.. => (kCodon * seg.offset + frame - 1, kCodon * seg.end + frame - 2),
            _ => (length - kCodon * seg.end + frame + 1, length - kCodon * seg.offset + frame),
        }
    })
}

/// Creates a Std-seg object from HSP information and sequence identifiers for a non-translated search.
unsafe fn x_non_translated_hsp_to_std_seg(hsp: *mut BlastHSP, query_id: &CSeq_id, subject_id: &CSeq_id, query_length: i32, subject_length: i32, seqid_list: &[string]) -> CStd_seg {
    s_hsp_to_std_seg(hsp, query_id, subject_id, query_length, subject_length, seqid_list, |seg, length| if seg.frame >= 0 { (seg.offset, seg.end - 1) } else { (length - seg.end, length - seg.offset - 1) })
}

/// Creates a Seq-align from an HSP list for an ungapped search: one Seq-align for the whole list
pub unsafe fn blast_ungapped_hsp_list_to_seq_align(program: EBlastProgramType, hsp_list: *mut BlastHSPList, query_id: &CSeq_id, subject_id: &CSeq_id, query_length: i32, subject_length: i32, seqid_list: &[string], sa_vector: &mut Vec<CSeq_align>) {
    let mut seqalign = CSeq_align { type_: CSeq_align::eType_diags, ..Default::default() };
    sa_vector.clear();
    let hsps = (0..(*hsp_list).hspcnt.max(0) as usize).map(|index| *(*hsp_list).hsp_array.add(index));

    // All HSPs are put in one seqalign, containing a list of DenseDiags for same molecule search, or
    // StdSegs for translated searches.
    if (*hsp_list).hspcnt > 0 {
        seqalign.segs = if program == eBlastTypeBlastn || program == eBlastTypeBlastp || program == eBlastTypeRpsBlast {
            CSeq_align_C_Segs::e_Dendiag(hsps.map(|hsp| x_ungapped_hsp_to_dense_diag(hsp, query_id, subject_id, query_length, subject_length, &[]).into()).collect())
        } else {
            // Translated search
            CSeq_align_C_Segs::e_Std(hsps.map(|hsp| x_ungapped_hsp_to_std_seg(hsp, query_id, subject_id, query_length, subject_length, &[]).into()).collect())
        };
    }
    s_add_user_object_to_seq_align(&mut seqalign, seqid_list);
    sa_vector.push(seqalign);
}

/// This is called for each query and each subject in the BLAST search. Always returns Seq-aligns of
/// partial alignments, one for each HSP
pub unsafe fn blast_hsp_list_to_seq_align(program: EBlastProgramType, hsp_list: *mut BlastHSPList, query_id: &CSeq_id, subject_id: &CSeq_id, query_length: i32, subject_length: i32, is_ooframe: bool, seqid_list: &[string], sa_vector: &mut Vec<CSeq_align>) {
    sa_vector.clear();
    sa_vector.reserve((*hsp_list).hspcnt.max(0) as usize);
    // create SeqAlign per each HSP
    for index in 0..(*hsp_list).hspcnt.max(0) as usize {
        let hsp = *(*hsp_list).hsp_array.add(index);
        let mut seqalign = if is_ooframe {
            s_oofblast_hsp2_seq_align(program, hsp, query_id, subject_id, query_length, subject_length)
        } else {
            match s_blast_hsp2_seq_align(program, hsp, query_id, subject_id, query_length, subject_length) {
                Some(seqalign) => seqalign,
                None => continue,
            }
        };
        if program == eBlastTypePsiBlast && (*hsp).num_ident == 0 {
            (*hsp).num_ident = -1;
        }
        let coverage_length = if blast_query_is_translated(program) != 0 { query_length / 3 } else { query_length };
        seqalign.score = Some(s_build_score_list(hsp, &[], coverage_length));
        s_add_user_object_to_seq_align(&mut seqalign, seqid_list);
        sa_vector.push(seqalign);
    }
}

/// Constructs an empty Seq-align-set
pub fn create_empty_seq_align_set() -> CSeq_align_set {
    CSeq_align_set::default()
}

/// Remaps Seq-align offsets relative to the query Seq-loc.
pub fn remap_to_query_loc(sar: &mut CSeq_align, query: &CSeq_loc) -> Result<(), CException> {
    const query_row: i32 = 0;
    let q_shift = if let CSeq_loc::e_Int(int) = query { int.from } else { 0 };
    if q_shift > 0 {
        sar.offset_row(query_row, q_shift as i32)?;
    }
    Ok(())
}

/// Remap subject alignment if its location specified the reverse strand or it is on a segment of a sequence
fn s_remap_to_subject_loc(subj_aligns: &mut CSeq_align, subj_loc: &CSeq_loc) -> Result<(), CException> {
    const kSubjDimension: usize = 1;
    debug_assert!(matches!(subj_loc, CSeq_loc::e_Int(_) | CSeq_loc::e_Whole(_)));
    if !matches!(subj_loc, CSeq_loc::e_Whole(_)) {
        *subj_aligns = remap_align_to_loc(subj_aligns, kSubjDimension, subj_loc)?;
    }
    Ok(())
}

/// Masks of a subject for the ranges that the HSPs have
unsafe fn s_get_subject_masks(hsp_list: *const BlastHSPList, seqinfo_src: &dyn IBlastSeqInfoSrc, oid: u32, subj_masks: &mut TSeqLocInfoVector) -> Result<(), CException> {
    let ranges: Vec<TSeqRange> = (0..(*hsp_list).hspcnt.max(0) as usize)
        .map(|i| {
            let hsp = *(*hsp_list).hsp_array.add(i);
            TSeqRange::new((*hsp).subject.offset as TSeqPos, (*hsp).subject.end as TSeqPos)
        })
        .collect();
    let mut masks = TMaskedQueryRegions::default();
    if !ranges.is_empty() && seqinfo_src.get_masks_ranges(oid, &ranges, &mut masks)? {
        subj_masks.push(masks);
    }
    Ok(())
}

/// Converts the hits of one query to a Seq-align-set, one alignment (gapped) per HSP, or per subject (ungapped)
unsafe fn blast_hit_list2_seq_align_omf(hit_list: *const BlastHitList, prog: EBlastProgramType, query_loc: &CSeq_loc, query_length: TSeqPos, seqinfo_src: &dyn IBlastSeqInfoSrc, is_gapped: bool, is_ooframe: bool, subj_masks: &mut TSeqLocInfoVector) -> Result<CSeq_align_set, CException> {
    let mut seq_aligns = create_empty_seq_align_set();
    if hit_list.is_null() {
        return Ok(seq_aligns);
    }
    let query_id = deref(query_loc.get_id())?;

    let mut hit_align = vec![];
    for index in 0..(*hit_list).hsplist_count.max(0) as usize {
        let hsp_list = *(*hit_list).hsplist_array.add(index);
        if hsp_list.is_null() {
            continue;
        }

        // Sort HSPs with e-values as first priority and scores as tie-breakers, since that is the order
        // we want to see them in in Seq-aligns.
        blast_hsp_list_sort_by_evalue(hsp_list);

        let oid = (*hsp_list).oid;
        let (subject_id, subj_length) = get_sequence_length_and_id(seqinfo_src, oid)?;
        let Some(subject_id) = subject_id else {
            log_post(eDiag_Info, &STR!("No unfiltered subject id for oid ", (oid as u32).to_string()));
            continue;
        };

        // Get masks for the ranges of the HSPs
        s_get_subject_masks(hsp_list, seqinfo_src, oid as u32, subj_masks)?;

        // Get seqids that share the sequence and are in the list that restricts the search
        let mut seqid_list = vec![];
        get_filtered_redundant_seqids(seqinfo_src, oid, &mut seqid_list, matches!(subject_id, CSeq_id::e_Gi(_)))?;

        if is_gapped {
            blast_hsp_list_to_seq_align(prog, hsp_list, query_id, &subject_id, query_length as i32, subj_length as i32, is_ooframe, &seqid_list, &mut hit_align);
        } else {
            blast_ungapped_hsp_list_to_seq_align(prog, hsp_list, query_id, &subject_id, query_length as i32, subj_length as i32, &seqid_list, &mut hit_align);
        }

        let subj_loc = if seqinfo_src.can_return_partial_sequence() { Some(seqinfo_src.get_seq_loc(oid as u32)?) } else { None };
        for mut align in hit_align.drain(..) {
            remap_to_query_loc(&mut align, query_loc)?;
            if let (Some(subj_loc), false) = (&subj_loc, is_ooframe) {
                s_remap_to_subject_loc(&mut align, subj_loc)?;
            }
            seq_aligns.push(Arc::new(align));
        }
    }
    Ok(seq_aligns)
}

unsafe fn phi_blast_results2_seq_align_omf(results: *const BlastHSPResults, prog: EBlastProgramType, query: &dyn ILocalQueryData, seqinfo_src: &dyn IBlastSeqInfoSrc, pattern_info: *const SPHIQueryInfo, subj_masks: &mut Vec<TSeqLocInfoVector>) -> Result<TSeqAlignVector, CException> {
    let mut retval = TSeqAlignVector::new();

    // Split results into an array of BlastHSPResults structures corresponding to different pattern occurrences.
    let phi_results = phi_blast_hsp_results_split(results, pattern_info);

    let num_patterns = (*pattern_info).num_patterns.max(0) as usize;
    subj_masks.clear();
    subj_masks.resize(num_patterns, TSeqLocInfoVector::default());

    if !phi_results.is_null() {
        // The results own themselves from here on
        let all: Vec<_> = (0..num_patterns).map(|i| CBlastHSPResults::new(*phi_results.add(i))).collect();
        free(phi_results.cast());
        for (one_phi_results, masks) in all.iter().zip(subj_masks) {
            let one = one_phi_results.get();
            // PHI BLAST does not work with multiple queries, so we only need to look at the first hit
            // list. Makes an empty SeqAlign set if this pattern had no hits.
            let hit_list = if one.is_null() { null() } else { (*(*one).hitlist_array).cast_const() };
            let query_loc = query.get_seq_loc(0)?;
            retval.push(Some(Arc::new(blast_hit_list2_seq_align_omf(hit_list, prog, &query_loc, query.get_seq_length(0)? as TSeqPos, seqinfo_src, true, false, masks)?)));
        }
    }
    Ok(retval)
}

/// Sets the frame of subjects on the minus strand, which blastn searches as if they were on the plus strand
unsafe fn s_adjust_negative_subj_frame_in_blastn(subj_strand: ENa_strand, program: EBlastProgramType, hsp_list: *mut BlastHSPList) {
    if subj_strand != eNa_strand_minus || (program != eBlastTypeBlastn && program != eBlastTypeMapping) {
        return;
    }
    for index in 0..(*hsp_list).hspcnt.max(0) as usize {
        (**(*hsp_list).hsp_array.add(index)).subject.frame = -1;
    }
}

/// Extracts from the BlastHSPResults structure results for only one subject sequence, identified by its
/// index, and converts them into a vector of CSeq_align_set objects. Returns one vector element per query
/// sequence; the CSeq_align_set (list of CSeq_align's) consists of exactly one empty element if no hits
/// were found for a given query-subject pair.
unsafe fn s_blast_one_subject_results2_cseq_align(results: *const BlastHSPResults, query_data: &dyn ILocalQueryData, seqinfo_src: &dyn IBlastSeqInfoSrc, prog: EBlastProgramType, subj_idx: u32, is_gapped: bool, is_ooframe: bool, subj_masks: &mut [TSeqLocInfoVector]) -> Result<TSeqAlignVector, CException> {
    let num_queries = (*results).num_queries.max(0) as usize;
    debug_assert!(num_queries == query_data.get_num_queries());

    let mut retval = TSeqAlignVector::with_capacity(num_queries);

    // Subject is the same for all queries, so retrieve its id right away
    let (subject_id, subj_length) = get_sequence_length_and_id(seqinfo_src, subj_idx as i32)?;
    let subj_loc = seqinfo_src.get_seq_loc(subj_idx)?;
    let kSubjStrand = subj_loc.get_strand()?;

    let mut hit_align = vec![];
    for (qindex, subj_masks) in subj_masks.iter_mut().enumerate().take(num_queries) {
        let mut seq_aligns = create_empty_seq_align_set();
        let hit_list = *(*results).hitlist_array.add(qindex);
        // Find the HSP list corresponding to this subject, if it exists
        let hsp_list = if hit_list.is_null() { None } else { (0..(*hit_list).hsplist_count.max(0) as usize).map(|sindex| *(*hit_list).hsplist_array.add(sindex)).find(|l| (**l).oid == subj_idx as i32) };

        if let Some(hsp_list) = hsp_list {
            let subject_id = deref(subject_id.as_ref())?;
            // Sort HSPs with e-values as first priority and scores as tie-breakers
            blast_hsp_list_sort_by_evalue(hsp_list);

            let seqloc = query_data.get_seq_loc(qindex)?;
            let query_id = deref(seqloc.get_id())?;
            let query_length = query_data.get_seq_length(qindex)? as TSeqPos;

            s_adjust_negative_subj_frame_in_blastn(kSubjStrand, prog, hsp_list);

            let mut seqid_list = vec![];
            get_filtered_redundant_seqids(seqinfo_src, (*hsp_list).oid, &mut seqid_list, matches!(subject_id, CSeq_id::e_Gi(_)))?;
            s_get_subject_masks(hsp_list, seqinfo_src, subj_idx, subj_masks)?;

            if is_gapped {
                blast_hsp_list_to_seq_align(prog, hsp_list, query_id, subject_id, query_length as i32, subj_length as i32, is_ooframe, &seqid_list, &mut hit_align);
            } else {
                blast_ungapped_hsp_list_to_seq_align(prog, hsp_list, query_id, subject_id, query_length as i32, subj_length as i32, &seqid_list, &mut hit_align);
            }
            for mut align in hit_align.drain(..) {
                remap_to_query_loc(&mut align, &seqloc)?;
                if !is_ooframe {
                    s_remap_to_subject_loc(&mut align, &subj_loc)?;
                }
                seq_aligns.push(Arc::new(align));
            }
        }
        retval.push(Some(Arc::new(seq_aligns)));
    }
    Ok(retval)
}

/// Transpose the (linearly organized) seqalign set matrix from (q1 s1 q2 s1 q3 s1 ...) to (q1 s1 q1 s2 q1 s3 ...)
fn s_transpose_seq_align_vector(alnvec: &TSeqAlignVector, num_queries: usize, num_subjects: usize) -> TSeqAlignVector {
    let mut result_alnvec = TSeqAlignVector::with_capacity(alnvec.len());
    for iQuery in 0..num_queries {
        for iSubject in 0..num_subjects {
            // the linear index into the original vector
            result_alnvec.push(alnvec[iSubject * num_queries + iQuery].clone());
        }
    }
    debug_assert!(result_alnvec.len() == alnvec.len());
    result_alnvec
}

/// Phi-blast results are not supported here: results of a BLAST 2 Sequences search
unsafe fn s_blast_results2_seq_align_sequence_cmp_omf(results: *const BlastHSPResults, prog: EBlastProgramType, query_data: &dyn ILocalQueryData, seqinfo_src: &dyn IBlastSeqInfoSrc, is_gapped: bool, is_ooframe: bool, subj_masks: &mut Vec<TSeqLocInfoVector>) -> Result<TSeqAlignVector, CException> {
    let seqinfo_size = seqinfo_src.size()?;
    let num_of_queries = (*results).num_queries.max(0) as usize;
    debug_assert!(num_of_queries == query_data.get_num_queries());
    let mut retval = TSeqAlignVector::with_capacity(num_of_queries * seqinfo_size);

    subj_masks.clear();
    subj_masks.resize(num_of_queries * seqinfo_size, TSeqLocInfoVector::default());

    for index in 0..seqinfo_size {
        let mut tmp_subj_masks = vec![TSeqLocInfoVector::default(); num_of_queries];
        let seqalign = s_blast_one_subject_results2_cseq_align(results, query_data, seqinfo_src, prog, index as u32, is_gapped, is_ooframe, &mut tmp_subj_masks)?;
        // Merge the new vector with the current. Assume that both vectors contain CSeq_align_sets for all queries
        for (i, (align, masks)) in seqalign.into_iter().zip(tmp_subj_masks).enumerate() {
            retval.push(align);
            subj_masks[seqinfo_size * i + index] = masks;
        }
    }
    Ok(s_transpose_seq_align_vector(&retval, num_of_queries, seqinfo_size))
}

unsafe fn s_blast_results2_seq_align_database_search_omf(results: *const BlastHSPResults, prog: EBlastProgramType, query: &dyn ILocalQueryData, seqinfo_src: &dyn IBlastSeqInfoSrc, is_gapped: bool, is_ooframe: bool, subj_masks: &mut Vec<TSeqLocInfoVector>) -> Result<TSeqAlignVector, CException> {
    let num_queries = (*results).num_queries.max(0) as usize;
    debug_assert!(num_queries == query.get_num_queries());

    subj_masks.clear();
    subj_masks.resize(num_queries, TSeqLocInfoVector::default());

    let mut retval = TSeqAlignVector::with_capacity(num_queries);
    for (index, masks) in subj_masks.iter_mut().enumerate() {
        let hit_list = *(*results).hitlist_array.add(index);
        let query_loc = query.get_seq_loc(index)?;
        retval.push(Some(Arc::new(blast_hit_list2_seq_align_omf(hit_list, prog, &query_loc, query.get_seq_length(index)? as TSeqPos, seqinfo_src, is_gapped, is_ooframe, masks)?)));
    }
    Ok(retval)
}

/// Convert traceback output into Seq-align format.
///
/// `subj_masks` gets one element per result, with the masks of its subjects. The original's default for
/// `result_type` is eDatabaseSearch.
pub unsafe fn local_blast_results2_seq_align(hsp_results: *mut BlastHSPResults, local_data: &dyn ILocalQueryData, seqinfo_src: &dyn IBlastSeqInfoSrc, program: EBlastProgramType, gapped: bool, oof_mode: bool, subj_masks: &mut Vec<TSeqLocInfoVector>, result_type: EResultType) -> Result<TSeqAlignVector, CException> {
    if hsp_results.is_null() {
        return Ok(TSeqAlignVector::new());
    }

    // For PHI BLAST, results need to be split by query pattern occurrence, which is done in a separate
    // function. Results for different pattern occurrences are put in separate discontinuous Seq_aligns,
    // and linked in a Seq_align_set.
    let query_info = local_data.get_query_info()?;
    if blast_program_is_phi_blast(program) != 0 {
        phi_blast_results2_seq_align_omf(hsp_results, program, local_data, seqinfo_src, (*query_info).pattern_info, subj_masks)
    } else if result_type == eSequenceComparison {
        s_blast_results2_seq_align_sequence_cmp_omf(hsp_results, program, local_data, seqinfo_src, gapped, oof_mode, subj_masks)
    } else {
        s_blast_results2_seq_align_database_search_omf(hsp_results, program, local_data, seqinfo_src, gapped, oof_mode, subj_masks)
    }
}

/// Converts the hits of the preliminary search for one query to Std-segs
pub unsafe fn blast_prelmin_search_hit_list_to_std_seg(program: EBlastProgramType, hit_list: *mut BlastHitList, query_loc: &CSeq_loc, query_length: TSeqPos, subject_seqinfo: &dyn IBlastSeqInfoSrc, seg_list: &mut Vec<CStd_seg>) -> Result<(), CException> {
    seg_list.clear();
    let query_id = deref(query_loc.get_id())?;

    let translated = (TRANSLATED_QUERY_MASK | TRANSLATED_SUBJECT_MASK) as u32 & program != 0;
    let fun_ptr = if translated { x_ungapped_hsp_to_std_seg } else { x_non_translated_hsp_to_std_seg };

    for i in 0..(*hit_list).hsplist_count.max(0) as usize {
        let hsp_list = *(*hit_list).hsplist_array.add(i);
        if hsp_list.is_null() || (*hsp_list).hspcnt <= 0 {
            continue;
        }
        let (subject_id, subject_length) = get_sequence_length_and_id(subject_seqinfo, (*hsp_list).oid)?;
        let subject_id = deref(subject_id)?;
        let mut seqid_list = vec![];
        get_filtered_redundant_seqids(subject_seqinfo, (*hsp_list).oid, &mut seqid_list, matches!(subject_id, CSeq_id::e_Gi(_)))?;

        for j in 0..(*hsp_list).hspcnt as usize {
            let hsp = *(*hsp_list).hsp_array.add(j);
            if !hsp.is_null() {
                seg_list.push(fun_ptr(hsp, query_id, &subject_id, query_length as i32, subject_length as i32, &seqid_list));
            }
        }
    }
    Ok(())
}
