//! objtools/alnmgr/alnmerger: see `alnmix` for what is left out. As BLAST always merges with `fQuerySeqMergeOnly`,
//! `x_SecondRowFits` only knows two answers.
use super::alnexception::CAlnException;
use super::alnmatch::*;
use super::alnmix::*;
use super::alnsegments::*;
use super::alnseq::*;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::objmgr::seq_map::kInvalidSeqPos;
use crate::objects::*;

#[derive(Clone, Copy, PartialEq)]
enum TSecondRowFits {
    eSecondRowFitsOk,
    eForceSeparateRow,
}
use TSecondRowFits::*;

#[derive(Default)]
pub struct CAlnMixMerger {
    m_DS: Option<CDense_seg>,
    m_MergeFlags: TMergeFlags,
    m_AlnMixSegments: CAlnMixSegments,
    m_SingleRefseq: bool,
    m_IndependentDSs: bool,
}

impl CAlnMixMerger {
    pub fn reset(&mut self, sequences: &mut CAlnMixSequences) {
        self.m_SingleRefseq = false;
        self.m_DS = None;
        self.m_AlnMixSegments = CAlnMixSegments::default();
        sequences.m_Rows.clear();
        sequences.m_ExtraRows.clear();
        for seq_i in &sequences.m_Seqs {
            let seq = &mut sequences.all[*seq_i];
            seq.m_Starts.clear();
            seq.m_ExtraRow = None;
        }
    }

    pub fn merge(&mut self, sequences: &mut CAlnMixSequences, matches: &mut CAlnMixMatches, flags: TMergeFlags) -> Result<(), CException> {
        if sequences.m_DsCnt == 0 {
            NCBI_THROW!(CAlnException, eMergeFailure, "CAlnMixMerger::Merge(): No alignments were added for merging.");
        }
        if self.m_DS.is_none() || self.m_MergeFlags != flags {
            self.reset(sequences);
            self.m_MergeFlags = flags;
            self.x_merge(sequences, matches)?;
        }
        Ok(())
    }

    pub fn get_denseg(&self) -> Result<&CDense_seg, CException> {
        match &self.m_DS {
            Some(ds) => Ok(ds),
            None => NCBI_THROW!(CAlnException, eMergeFailure, "CAlnMixMerger::GetDenseg(): Dense_seg is not available until after Merge()"),
        }
    }

    /// Goes to the next extra row of `seq`; makes one if there is none and says so.
    fn x_next_extra_row(&self, sequences: &mut CAlnMixSequences, seq: TSeqIdx, frame: i32, positive_strand: bool, ds_idx: i32) -> (TSeqIdx, bool) {
        let from = &sequences.all[seq];
        if let Some(row) = from.m_ExtraRow {
            return (row, false);
        }
        let row = CAlnMixSeq {
            m_PositiveStrand: positive_strand,
            m_Width: from.m_Width,
            m_Frame: frame,
            m_SeqIdx: from.m_SeqIdx,
            m_ChildIdx: from.m_ChildIdx + 1,
            m_DsIdx: if self.m_MergeFlags & fQuerySeqMergeOnly != 0 { ds_idx } else { 0 },
            m_ExtraRowIdx: from.m_ExtraRowIdx + 1,
            ..CAlnMixSeq::new(from.m_SeqId.clone())
        };
        let row = sequences.x_new_seq(row);
        sequences.m_ExtraRows.push(row);
        sequences.all[seq].m_ExtraRow = Some(row);
        (row, true)
    }

    /// Splits `prev_seg` after its first `len1` positions, as seen from a row of strand `plus1`: `seg`, which must
    /// have its length already, gets the rest. Changes the starts on all rows.
    fn x_split_seg(&mut self, sequences: &mut CAlnMixSequences, prev_seg: TSegIdx, seg: TSegIdx, len1: TSeqPos, plus1: bool) -> Result<(), CException> {
        let segs = &mut self.m_AlnMixSegments.all;
        let len2 = segs[seg].m_Len;
        for (seq, tmp_start_i) in segs[prev_seg].m_StartIts.values().copied().collect::<Vec<_>>() {
            let Some(tmp_start) = tmp_start_i else {
                NCBI_THROW!(CAlnException, eMergeFailure, "CAlnMixMerger::x_Merge(): Internal error: tmp_start_i == seq->GetStarts().end()");
            };
            let row = &mut sequences.all[seq];
            if row.m_PositiveStrand == plus1 {
                row.m_Starts.set(tmp_start.wrapping_add(len1.wrapping_mul(row.m_Width)), seg);
                let next = row.m_Starts.next(tmp_start_i);
                segs[seg].set_start_iterator(&sequences.all, seq, next);
            } else {
                row.m_Starts.set(tmp_start.wrapping_add(len2.wrapping_mul(row.m_Width)), prev_seg);
                row.m_Starts.set(tmp_start, seg);
                let next = row.m_Starts.next(tmp_start_i);
                segs[seg].set_start_iterator(&sequences.all, seq, tmp_start_i);
                segs[prev_seg].set_start_iterator(&sequences.all, seq, next);
            }
        }
        segs[prev_seg].m_Len = len1;
        Ok(())
    }

    fn x_merge(&mut self, sequences: &mut CAlnMixSequences, matches: &mut CAlnMixMatches) -> Result<(), CException> {
        // Find the refseq (if such exists)
        self.m_SingleRefseq = false;
        self.m_IndependentDSs = sequences.m_DsCnt > 1;
        for i in 0..sequences.m_Seqs.len() {
            let ds_cnt = sequences.all[sequences.m_Seqs[i]].m_DsCnt as usize;
            if ds_cnt > 1 {
                self.m_IndependentDSs = false;
            }
            if ds_cnt == sequences.m_DsCnt {
                self.m_SingleRefseq = true;
                // move it to the top
                sequences.m_Seqs[..=i].rotate_right(1);
                break;
            }
        }

        // Index the sequences
        for (seq_idx, seq_i) in sequences.m_Seqs.iter().enumerate() {
            sequences.all[*seq_i].m_SeqIdx = seq_idx as i32;
        }

        // Set the widths if the mix contains both AA & NA or in case we force translation
        let with_widths = sequences.m_ContainsNA && sequences.m_ContainsAA || matches.m_AddFlags & fForceTranslation != 0;
        if with_widths {
            for seq_i in &sequences.m_Seqs {
                let seq = &mut sequences.all[*seq_i];
                seq.m_Width = if seq.m_IsAA { 1 } else { 3 };
            }
        }

        self.x_merge_matches(sequences, matches)?;
        sequences.build_rows();
        // BuildRows leaves out the extra rows of a row that is empty itself. That happens when the query is its
        // own subject more than once, and the best match is not from the first of these alignments: x_Merge gives
        // the row the number of that alignment, though the match went to an extra row. The original then writes
        // before its tables, at row -1.
        let mut rows = self.m_AlnMixSegments.all.iter().flat_map(|seg| seg.m_StartIts.values());
        if rows.any(|(row, _)| sequences.all[*row].m_RowIdx < 0) {
            NCBI_THROW!(CAlnException, eInternalFailure, "CAlnMixMerger::x_Merge(): Internal error: Row without a number.");
        }
        self.m_AlnMixSegments.build(sequences, self.m_MergeFlags & fMinGap != 0, self.m_MergeFlags & fRemoveLeadTrailGaps != 0)?;
        if self.m_MergeFlags & fFillUnalignedRegions != 0 {
            self.m_AlnMixSegments.fill_unaligned_regions(sequences);
        }
        self.x_create_denseg(sequences, with_widths);
        Ok(())
    }

    /// The main loop of `x_Merge`
    fn x_merge_matches(&mut self, sequences: &mut CAlnMixSequences, matches: &mut CAlnMixMatches) -> Result<(), CException> {
        let mut refseq = *deref(sequences.m_Seqs.first())?;
        let mut match_i = 0;
        let mut match_list_i = None;
        let mut first_refseq = true; // mark the first loop

        loop {
            // reached the end?
            if if first_refseq {
                match_i == matches.m_Matches.len()
            } else {
                sequences.all[refseq].m_MatchList.empty() || match_list_i.is_none()
            } {
                // move on to the next refseq
                sequences.all[refseq].m_RefBy = None;

                // try to find the best scoring 'connected' candidate
                let connected = sequences.m_Seqs.iter().copied().find(|it| !sequences.all[*it].m_MatchList.empty() && sequences.all[*it].m_RefBy == Some(refseq));
                if let Some(it) = connected {
                    if refseq == it {
                        NCBI_THROW!(CAlnException, eMergeFailure, "CAlnMixMerger::x_Merge(): Infinitue loop detected while searching for a connected candidate.");
                    }
                    refseq = it;
                }
                if sequences.all[refseq].m_RefBy.is_none() {
                    // no candidate was found 'connected' to the refseq; continue with the highest scoring seq
                    if let Some(it) = sequences.m_Seqs.iter().copied().find(|it| !sequences.all[*it].m_MatchList.empty()) {
                        if refseq == it {
                            NCBI_THROW!(CAlnException, eMergeFailure, "CAlnMixMerger::x_Merge(): Infinitue loop detected while searching for a new candidate.");
                        }
                        refseq = it;
                    }
                }

                if sequences.all[refseq].m_MatchList.empty() {
                    return Ok(()); // done
                }
                first_refseq = false;
                match_list_i = sequences.all[refseq].m_MatchList.begin();
                continue;
            }

            // iterate
            let match_idx;
            if first_refseq {
                match_idx = match_i;
                match_i += 1;
            } else {
                let list = &sequences.all[refseq].m_MatchList;
                match_idx = deref(list.at(match_list_i))?;
                match_list_i = list.next(match_list_i);
                let m = &matches.m_Matches[match_idx];
                if m.m_AlnSeq2 == Some(refseq) && m.m_AlnSeq1 == refseq {
                    // Skip the next match since it's the same
                    match_list_i = list.next(match_list_i);
                }
            }
            let m = &mut matches.m_Matches[match_idx];

            // is it a match with this refseq?
            if m.m_AlnSeq1 == refseq {
            } else if m.m_AlnSeq2 == Some(refseq) {
                m.m_AlnSeq2 = Some(m.m_AlnSeq1);
                m.m_AlnSeq1 = refseq;
                std::mem::swap(&mut m.m_Start1, &mut m.m_Start2);
                std::mem::swap(&mut m.m_MatchIter1, &mut m.m_MatchIter2);
            } else {
                // this match has not been used yet: store it for later
                m.m_MatchIter1 = sequences.all[m.m_AlnSeq1].m_MatchList.push_back(match_idx);
                if let Some(seq2) = m.m_AlnSeq2 {
                    m.m_MatchIter2 = sequences.all[seq2].m_MatchList.push_back(match_idx);
                }
                continue;
            }

            // this match is used, erase from seq1 list
            if !first_refseq {
                let list = &mut sequences.all[m.m_AlnSeq1].m_MatchList;
                if !list.empty() {
                    list.erase(m.m_MatchIter1);
                    m.m_MatchIter1 = None;
                }
            }

            if sequences.all[m.m_AlnSeq1].m_Width == 3 {
                self.x_set_seq_frame(sequences, m, false)?;
            }
            // this match is used, look for the proper row of the reference
            if !first_refseq && self.m_MergeFlags & fQuerySeqMergeOnly != 0 {
                while sequences.all[m.m_AlnSeq1].m_DsIdx != m.m_DsIdx {
                    match sequences.all[m.m_AlnSeq1].m_ExtraRow {
                        Some(row) => m.m_AlnSeq1 = row,
                        None => NCBI_THROW!(CAlnException, eMergeFailure, "CAlnMixMerger::x_Merge(): Proper row not found for the match. Cannot use fQuerySeqMergeOnly?"),
                    }
                }
            }

            if let Some(seq2) = m.m_AlnSeq2 {
                // mark it as 'connected' and erase the match from its list as well
                let seq2 = &mut sequences.all[seq2];
                seq2.m_RefBy = Some(refseq);
                if !first_refseq && !seq2.m_MatchList.empty() {
                    seq2.m_MatchList.erase(m.m_MatchIter2);
                    m.m_MatchIter2 = None;
                }
            }

            // the original goes on with a copy as well
            let mut m = m.clone();
            if !self.x_merge_match(sequences, &mut m, first_refseq, matches.m_AddFlags)? {
                // wipe out all the matches
                for it in &sequences.m_Seqs {
                    sequences.all[*it].m_MatchList.clear();
                }
                return Ok(());
            }
        }
    }

    /// The part of `x_Merge` for one match. Returns whether to go on.
    fn x_merge_match(&mut self, sequences: &mut CAlnMixSequences, m: &mut CAlnMixMatch, first_refseq: bool, add_flags: TAddFlags) -> Result<bool, CException> {
        let seq1 = m.m_AlnSeq1;
        let start1 = m.m_Start1;
        let len = m.m_Len;
        let mut curr_len = len;
        let width1 = sequences.all[seq1].m_Width;

        // set the frame, and see if the second row fits
        let mut second_row_fits = eSecondRowFitsOk;
        if let Some(seq2) = m.m_AlnSeq2 {
            if sequences.all[seq2].m_Width == 3 {
                self.x_set_seq_frame(sequences, m, true)?;
            }
            second_row_fits = self.x_second_row_fits(sequences, m)?;
        }

        let mut lo_start_i: TStartIt = None;
        let mut hi_start_i: TStartIt = None;
        let mut start_i: TStartIt = None;

        macro_rules! starts {
            () => {
                sequences.all[seq1].m_Starts
            };
        }
        macro_rules! segs {
            () => {
                self.m_AlnMixSegments.all
            };
        }

        if starts!().empty() {
            // no starts exist yet
            if !self.m_IndependentDSs {
                // TEMPORARY, for the single refseq version of mix, clear all MatchLists and exit
                if !(self.m_SingleRefseq || first_refseq) {
                    return Ok(false);
                }
            }

            // this seq has not yet been used, set the strand
            sequences.all[seq1].m_PositiveStrand =
                if add_flags & fForceTranslation != 0 { sequences.all[seq1].m_StrandScore >= 0 } else { self.m_MergeFlags & fNegativeStrand == 0 };

            // create the first one
            let seg = self.m_AlnMixSegments.x_new_seg(len, m.m_DsIdx);
            starts!().set(start1, seg);
            lo_start_i = starts!().begin();
            hi_start_i = lo_start_i;
            segs!()[seg].set_start_iterator(&sequences.all, seq1, lo_start_i);

            // DS idx of the second row
            if self.m_MergeFlags & fQuerySeqMergeOnly != 0 {
                sequences.all[deref(m.m_AlnSeq2)?].m_DsIdx = m.m_DsIdx;
            }
        } else {
            // some starts exist already

            // look ahead
            start_i = starts!().lower_bound(start1);
            lo_start_i = start_i;
            if start_i.is_none_or(|first| start1 < first) {
                // the start position does not exist
                if lo_start_i != starts!().begin() {
                    lo_start_i = starts!().prev(lo_start_i);
                }
            }

            // look back
            if start_i != lo_start_i {
                let prev_seg = starts!().seg(lo_start_i)?;
                let lo_start = deref(lo_start_i)?;
                let prev_len = segs!()[prev_seg].m_Len;
                if lo_start.wrapping_add(prev_len.wrapping_mul(width1)) > start1 {
                    // x..   becomes  x.x..
                    //  x..             x.
                    let len1 = start1.wrapping_sub(lo_start) / width1;
                    let len2 = prev_len.wrapping_sub(len1);

                    // create the second seg
                    let seg = self.m_AlnMixSegments.x_new_seg(len2, m.m_DsIdx);
                    starts!().set(start1, seg);
                    let plus1 = sequences.all[seq1].m_PositiveStrand;
                    self.x_split_seg(sequences, prev_seg, seg, len1, plus1)?;
                    if start_i != starts!().begin() {
                        start_i = starts!().prev(start_i); // point to the newly created start
                    }
                }
                if lo_start_i.is_some() {
                    lo_start_i = starts!().next(lo_start_i);
                }
            }
        }

        // loop through overlapping segments
        let mut start = start1;
        while hi_start_i.is_none() {
            if start_i == Some(start) {
                let prev_seg = starts!().seg(start_i)?;
                let prev_len = segs!()[prev_seg].m_Len;
                if prev_len > curr_len {
                    // x-------)  becomes  x----)x--)
                    // x----)              x----)
                    let seg = self.m_AlnMixSegments.x_new_seg(prev_len - curr_len, 0);
                    start = start.wrapping_add(curr_len.wrapping_mul(width1));
                    let plus1 = sequences.all[seq1].m_PositiveStrand;
                    self.x_split_seg(sequences, prev_seg, seg, curr_len, plus1)?;
                    hi_start_i = start_i; // DONE!
                } else if curr_len == prev_len {
                    // x----)
                    // x----)
                    hi_start_i = start_i; // DONE!
                } else {
                    // x----)     becomes  x----)x--)
                    // x-------)           x----)
                    start = start.wrapping_add(prev_len.wrapping_mul(width1));
                    curr_len -= prev_len;
                    start_i = starts!().next(start_i);
                }
            } else {
                let seg = self.m_AlnMixSegments.x_new_seg(0, m.m_DsIdx);
                starts!().set(start, seg);
                let mut tmp_start_i = start_i;
                if tmp_start_i != starts!().begin() {
                    tmp_start_i = starts!().prev(tmp_start_i);
                }
                segs!()[seg].set_start_iterator(&sequences.all, seq1, tmp_start_i);
                let seg_len;
                match start_i {
                    Some(next) if start.wrapping_add(curr_len.wrapping_mul(width1)) > next => {
                        //       x--..   becomes  x---)x--..
                        // x--------)             x---)x--)
                        seg_len = next.wrapping_sub(start) / width1;
                    }
                    _ => {
                        //       x-----)     becomes  x---)x-----)
                        // x---)                      x---)
                        seg_len = curr_len;
                        hi_start_i = start_i;
                        if hi_start_i != starts!().begin() {
                            hi_start_i = starts!().prev(hi_start_i); // DONE!
                        }
                    }
                }
                segs!()[seg].m_Len = seg_len;
                start = start.wrapping_add(seg_len.wrapping_mul(width1));
                curr_len = curr_len.wrapping_sub(seg_len);
                if lo_start_i == start_i && lo_start_i != starts!().begin() {
                    lo_start_i = starts!().prev(lo_start_i);
                }
            }
        }

        // try to resolve the second row
        let Some(mut seq2) = m.m_AlnSeq2 else {
            return Ok(true);
        };
        while second_row_fits != eSecondRowFitsOk {
            let (row, is_new) = self.x_next_extra_row(sequences, seq2, (m.m_Start2 % 3) as i32, true, m.m_DsIdx);
            seq2 = row;
            m.m_AlnSeq2 = Some(row);
            if is_new {
                break;
            }
            second_row_fits = self.x_second_row_fits(sequences, m)?;
            seq2 = deref(m.m_AlnSeq2)?;
        }
        let start2 = m.m_Start2;
        let width2 = sequences.all[seq2].m_Width;

        // set the strand if first time
        if sequences.all[seq2].m_Starts.empty() {
            sequences.all[seq2].m_PositiveStrand = sequences.all[seq1].m_PositiveStrand != m.m_StrandsDiffer;
        }

        // create row 2, segs exist: just add the row or merge segments
        let mut start = start2;
        let mut start2_i = sequences.all[seq2].m_Starts.lower_bound(start2);
        start_i = if m.m_StrandsDiffer { hi_start_i } else { lo_start_i };

        while start < start2.wrapping_add(len.wrapping_mul(width2)) {
            let seg1 = starts!().seg(start_i)?;
            if start2_i == Some(start) {
                // this position already exists
                let tmp_seg = sequences.all[seq2].m_Starts.seg(start2_i)?;
                if tmp_seg != seg1 {
                    // merge the two segments: move all start iterators to the first
                    for (tmp_seq, tmp_start_i) in segs!()[tmp_seg].m_StartIts.values().copied().collect::<Vec<_>>() {
                        sequences.all[tmp_seq].m_Starts.set(deref(tmp_start_i)?, seg1);
                        segs!()[seg1].set_start_iterator(&sequences.all, tmp_seq, tmp_start_i);
                    }
                }
            } else {
                // this position does not exist, create it
                sequences.all[seq2].m_Starts.set(start, seg1);

                // start2_i != starts.begin() because we just made an insertion, so decrement is ok
                start2_i = sequences.all[seq2].m_Starts.prev(start2_i);

                // point this segment's row start iterator
                if segs!()[seg1].m_StartIts.contains_key(&sequences.all[seq2].order()) {
                    NCBI_THROW!(CAlnException, eMergeFailure, "CAlnMixMerger::x_Merge(): Internal error: Start iterator already exists for seq2.");
                }
                segs!()[seg1].set_start_iterator(&sequences.all, seq2, start2_i);
            }

            // increment values
            start = start.wrapping_add(segs!()[seg1].m_Len.wrapping_mul(width2));
            if start2_i.is_some() {
                start2_i = sequences.all[seq2].m_Starts.next(start2_i);
            }
            if m.m_StrandsDiffer {
                if start_i != starts!().begin() {
                    start_i = starts!().prev(start_i);
                }
            } else if start_i.is_some() {
                start_i = starts!().next(start_i);
            }
        }
        Ok(true)
    }

    fn x_second_row_fits(&self, sequences: &mut CAlnMixSequences, m: &CAlnMixMatch) -> Result<TSecondRowFits, CException> {
        let seq2 = &mut sequences.all[deref(m.m_AlnSeq2)?];
        // subject sequences go on separate rows if requested
        if seq2.m_DsIdx != 0 {
            Ok(if seq2.m_DsIdx == m.m_DsIdx { eSecondRowFitsOk } else { eForceSeparateRow })
        } else {
            seq2.m_DsIdx = m.m_DsIdx;
            Ok(eSecondRowFitsOk)
        }
    }

    fn x_create_denseg(&mut self, sequences: &CAlnMixSequences, with_widths: bool) {
        let rows = &sequences.m_Rows;
        let segments = &self.m_AlnMixSegments;
        let mut numrows = rows.len();
        let numsegs = segments.m_Segments.len();

        let mut ds = CDense_seg { numseg: numsegs as i32, ..Default::default() };
        let mut starts = vec![-1; numrows * numsegs];
        let mut strands = vec![eNa_strand_minus; numrows * numsegs];
        let mut row_empty = vec![true; numrows];

        // ids
        ds.ids = rows.iter().map(|row_i| sequences.all[*row_i].m_SeqId.clone()).collect();

        let mut offset = 0;
        for seg_i in &segments.m_Segments {
            let seg = &segments.all[*seg_i];
            // lens
            ds.lens.push(seg.m_Len);

            // starts
            for (row, start_it) in seg.m_StartIts.values() {
                let row_idx = sequences.all[*row].m_RowIdx as usize;
                let start = start_it.unwrap_or(kInvalidSeqPos);
                starts[offset + row_idx] = start as TSignedSeqPos;
                if start != kInvalidSeqPos {
                    row_empty[row_idx] = false;
                }
            }

            // strands
            for (numrow, row_i) in rows.iter().enumerate() {
                if sequences.all[*row_i].m_PositiveStrand {
                    strands[offset + numrow] = eNa_strand_plus;
                }
            }
            offset += numrows;
        }

        // widths
        let mut widths: Option<Vec<i32>> = with_widths.then(|| rows.iter().map(|row_i| sequences.all[*row_i].m_Width as i32).collect());

        // remove empty rows
        for row in (0..numrows).rev() {
            if row_empty[row] {
                ds.ids.remove(row);
                if let Some(widths) = &mut widths {
                    widths.remove(row);
                }
                let mut i = (numsegs as i64 - 1) * numrows as i64 + row as i64;
                while i > 0 {
                    starts.remove(i as usize);
                    strands.remove(i as usize);
                    i -= numrows as i64;
                }
                numrows -= 1;
            }
        }
        ds.dim = Some(numrows as i32);
        ds.starts = starts;
        ds.strands = Some(strands);
        ds.widths = widths;
        self.m_DS = Some(ds);
    }

    /// Finds, or makes, the row of the right frame for the first or the second sequence of the match.
    fn x_set_seq_frame(&mut self, sequences: &mut CAlnMixSequences, m: &mut CAlnMixMatch, second: bool) -> Result<(), CException> {
        let mut seq = if second { deref(m.m_AlnSeq2)? } else { m.m_AlnSeq1 };
        let frame = (if seq == m.m_AlnSeq1 { m.m_Start1 } else { m.m_Start2 } % 3) as i32;
        if sequences.all[seq].m_Starts.empty() {
            sequences.all[seq].m_Frame = frame;
        } else {
            while sequences.all[seq].m_Frame != frame {
                let positive_strand = sequences.all[seq].m_PositiveStrand;
                let (row, is_new) = self.x_next_extra_row(sequences, seq, frame, positive_strand, m.m_DsIdx);
                seq = row;
                if is_new {
                    break;
                }
            }
        }
        if second {
            m.m_AlnSeq2 = Some(seq);
        } else {
            m.m_AlnSeq1 = seq;
        }
        Ok(())
    }
}
