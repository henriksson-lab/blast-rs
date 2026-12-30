//! objtools/alnmgr/alnsegments: the segments of a mix of alignments.
//!
//! Left out, as BLAST never asks for it: joining gaps of equal length (`fGapJoin`).
use super::alnexception::CAlnException;
use super::alnseq::*;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::objects::*;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Bound::*;

/// `CAlnMixSegment*`
pub type TSegIdx = usize;
/// `CAlnMixStarts::iterator`: the key, or `None` for `end()`
pub type TStartIt = Option<TSeqPos>;

/// The segments of a row by their start
#[derive(Default)]
pub struct CAlnMixStarts {
    map: BTreeMap<TSeqPos, TSegIdx>,
    pub current: TStartIt,
}

impl CAlnMixStarts {
    pub fn empty(&self) -> bool {
        self.map.is_empty()
    }
    pub fn clear(&mut self) {
        self.map.clear();
        self.current = None;
    }
    pub fn begin(&self) -> TStartIt {
        self.map.keys().next().copied()
    }
    /// `++it`
    pub fn next(&self, it: TStartIt) -> TStartIt {
        self.map.range((Excluded(it?), Unbounded)).next().map(|x| *x.0)
    }
    /// `--it`
    pub fn prev(&self, it: TStartIt) -> TStartIt {
        match it {
            Some(k) => self.map.range(..k).next_back().map(|x| *x.0),
            None => self.map.keys().next_back().copied(),
        }
    }
    pub fn lower_bound(&self, start: TSeqPos) -> TStartIt {
        self.map.range(start..).next().map(|x| *x.0)
    }
    /// `it->second`
    pub fn seg(&self, it: TStartIt) -> Result<TSegIdx, CException> {
        deref(it.and_then(|k| self.map.get(&k)).copied())
    }
    /// `starts[start] = seg`
    pub fn set(&mut self, start: TSeqPos, seg: TSegIdx) {
        self.map.insert(start, seg);
    }
}

/// `TStartIterators`: by the order of the sequences, the sequence and the start of the segment on it
pub type TStartIterators = BTreeMap<(i32, i32), (TSeqIdx, TStartIt)>;

#[derive(Default)]
pub struct CAlnMixSegment {
    pub m_Len: TSeqPos,
    pub m_StartIts: TStartIterators,
    /// used by the truncate algorithm
    pub m_DsIdx: i32,
}

impl CAlnMixSegment {
    pub fn set_start_iterator(&mut self, all: &[CAlnMixSeq], seq: TSeqIdx, iter: TStartIt) {
        self.m_StartIts.entry(all[seq].order()).or_insert((seq, iter)).1 = iter;
    }
}

#[derive(Default)]
pub struct CAlnMixSegments {
    /// All segments; the other members, and the starts of the rows, have indices into it.
    pub(super) all: Vec<CAlnMixSegment>,
    pub(super) m_Segments: Vec<TSegIdx>,
}

impl CAlnMixSegments {
    pub fn x_new_seg(&mut self, len: TSeqPos, ds_idx: i32) -> TSegIdx {
        self.all.push(CAlnMixSegment { m_Len: len, m_DsIdx: ds_idx, ..Default::default() });
        self.all.len() - 1
    }

    pub fn build(&mut self, sequences: &mut CAlnMixSequences, min_gap: bool, remove_leading_and_trailing_gaps: bool) -> Result<(), CException> {
        sequences.init_rows_start_its();
        sequences.init_extra_rows_start_its();

        let mut gapped_segs: Vec<TSegIdx> = Vec::new();
        let mut orig_refseq = true;

        for i in 0..sequences.m_Rows.len() {
            let refseq = sequences.m_Rows[i];
            if sequences.all[refseq].m_Starts.current.is_none() {
                continue;
            }

            // for each refseq segment
            while let Some(current) = sequences.all[refseq].m_Starts.current {
                let first = sequences.all[refseq].m_Starts.seg(Some(current))?;
                let mut seg_stack = vec![first];
                let mut seg_set = BTreeSet::from([first]);

                while let Some(&top) = seg_stack.last() {
                    // check the gapped segments on the left
                    let mut pop_seg = true;
                    for (row, start_it) in self.all[top].m_StartIts.values() {
                        let starts = &sequences.all[*row].m_Starts;
                        if starts.current != *start_it {
                            let left = starts.seg(starts.current)?;
                            seg_stack.push(left);
                            if !seg_set.insert(left) {
                                NCBI_THROW!(CAlnException, eMergeFailure, "CAlnMixSegments::Build(): Internal error: Infinite loop detected.");
                            }
                            pop_seg = false;
                            break;
                        }
                    }

                    if pop_seg {
                        // inc/dec iterators for each row of the seg
                        for (row, _) in self.all[top].m_StartIts.values() {
                            let row = &mut sequences.all[*row];
                            let current = row.m_Starts.current;
                            row.m_Starts.current = if row.m_PositiveStrand {
                                row.m_Starts.next(current)
                            } else if current == row.m_Starts.begin() {
                                None
                            } else {
                                row.m_Starts.prev(current)
                            };
                        }

                        if seg_stack.len() > 1 {
                            // add to the gapped segments
                            gapped_segs.push(top);
                        } else {
                            // add the gapped segments if any
                            if !gapped_segs.is_empty() {
                                if min_gap {
                                    // request to try to align gapped segments
                                    self.x_minimize_gaps(sequences, &mut gapped_segs)?;
                                }
                                if orig_refseq {
                                    self.m_Segments.append(&mut gapped_segs);
                                }
                            }
                            // add the refseq segment
                            if orig_refseq {
                                self.m_Segments.push(top);
                            } else {
                                gapped_segs.push(top);
                            }
                        }
                        seg_stack.pop();
                    }
                }
            }
            orig_refseq = false;
        }

        // done; add the gapped segments if any
        if !gapped_segs.is_empty() {
            if min_gap {
                self.x_minimize_gaps(sequences, &mut gapped_segs)?;
            }
            self.m_Segments.append(&mut gapped_segs);
        }

        if remove_leading_and_trailing_gaps {
            let is_gapped = |seg: &TSegIdx| self.all[*seg].m_StartIts.len() < 2;
            let leading = self.m_Segments.iter().take_while(|s| is_gapped(s)).count();
            self.m_Segments.drain(..leading);
            let trailing = self.m_Segments.iter().rev().take_while(|s| is_gapped(s)).count();
            self.m_Segments.truncate(self.m_Segments.len() - trailing);
        }
        Ok(())
    }

    pub fn fill_unaligned_regions(&mut self, sequences: &mut CAlnMixSequences) {
        let mut starts: Vec<TSignedSeqPos> = vec![-1; sequences.m_Rows.len()];
        let mut lens: Vec<TSeqPos> = vec![0; sequences.m_Rows.len()];
        let mut segments = Vec::new();

        for seg_i in std::mem::take(&mut self.m_Segments) {
            let len = self.all[seg_i].m_Len;
            for (row_idx, start_it) in self.all[seg_i].m_StartIts.values().copied().collect::<Vec<_>>() {
                let row = &sequences.all[row_idx];
                let prev_start = starts[row.m_RowIdx as usize];
                let prev_len = lens[row.m_RowIdx as usize];
                let start = start_it.unwrap_or(0);
                let plus = row.m_PositiveStrand;
                let width = row.m_Width;
                let prev_start_plus_len = (prev_start as TSeqPos).wrapping_add(prev_len.wrapping_mul(width));
                let start_plus_len = start.wrapping_add(len.wrapping_mul(width));
                starts[row.m_RowIdx as usize] = start as TSignedSeqPos;
                lens[row.m_RowIdx as usize] = len;

                if prev_start >= 0 && (plus && prev_start_plus_len < start || !plus && start_plus_len < prev_start as TSeqPos) {
                    // create a new seg
                    let (new_start, new_len) =
                        if plus { (prev_start_plus_len, (start - prev_start_plus_len) / width) } else { (start_plus_len, (prev_start as TSeqPos - start_plus_len) / width) };
                    let seg = self.x_new_seg(new_len, 0);
                    let row_starts = &mut sequences.all[row_idx].m_Starts;
                    row_starts.set(new_start, seg);
                    let start_i = if plus { row_starts.prev(start_it) } else { row_starts.next(start_it) };
                    self.all[seg].set_start_iterator(&sequences.all, row_idx, start_i);
                    segments.push(seg); // before the current one
                }
            }
            segments.push(seg_i);
        }
        self.m_Segments = segments;
    }

    fn x_minimize_gaps(&mut self, sequences: &mut CAlnMixSequences, gapped_segs: &mut Vec<TSegIdx>) -> Result<(), CException> {
        let mut new_segs = Vec::new();
        let mut seg_i_begin = 0;
        let mut seg_i_end = 0;
        // new segments by the length at which they end
        let mut len_map: BTreeMap<TSeqPos, TSegIdx> = BTreeMap::new();

        while seg_i_end != gapped_segs.len() {
            let seg2 = gapped_segs[seg_i_end];
            len_map.insert(self.all[seg2].m_Len, 0);

            // check if this seg can possibly be minimized: no sequence in common with the ones before
            let possible = !gapped_segs[seg_i_begin..seg_i_end].iter().any(|seg1| self.all[seg2].m_StartIts.keys().any(|seq| self.all[*seg1].m_StartIts.contains_key(seq)));
            seg_i_end += 1;

            if !possible || seg_i_end == gapped_segs.len() {
                // use the accumulated len info to create the new segs

                // create new segs with appropriate len
                let mut len_so_far = 0;
                for (len, seg) in len_map.iter_mut() {
                    *seg = self.x_new_seg(len - len_so_far, 0);
                    len_so_far = *len;
                }

                // loop through the accumulated orig segs, copy info from them into the new segs
                for &seg_i in &gapped_segs[seg_i_begin..seg_i_end] {
                    let orig_len = self.all[seg_i].m_Len;

                    // loop through the sequences, and for each sequence through the new segs, up to the end of the old
                    for (seq, st_it) in self.all[seg_i].m_StartIts.values().copied().collect::<Vec<_>>() {
                        let orig_start = deref(st_it)?;
                        let mut len_so_far = 0;
                        for &seg in len_map.range(..=orig_len).map(|x| x.1) {
                            let len = self.all[seg].m_Len;
                            let row = &mut sequences.all[seq];
                            let before = if row.m_PositiveStrand { len_so_far } else { orig_len.wrapping_sub(len_so_far).wrapping_sub(len) };
                            let this_start = orig_start.wrapping_add(before.wrapping_mul(row.m_Width));

                            row.m_Starts.set(this_start, seg);
                            self.all[seg].set_start_iterator(&sequences.all, seq, Some(this_start));
                            len_so_far += len;
                        }
                    }
                }
                new_segs.extend(len_map.values());

                // cleanup
                len_map.clear();
                seg_i_begin = seg_i_end;
            }
        }
        *gapped_segs = new_segs;
        Ok(())
    }
}
