//! objtools/alnmgr/alnmatch: the pairwise matches of a mix of alignments.
//!
//! Left out, as BLAST never asks for them: scores by residues (`fCalcScore`) and of chains. The score of a match
//! is its length.
use super::alnexception::CAlnException;
use super::alnmix::*;
use super::alnseq::*;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;

/// `CAlnMixMatch*`
pub type TMatchIdx = usize;

#[derive(Clone)]
pub struct CAlnMixMatch {
    pub m_Score: i32,
    /// Always set
    pub m_AlnSeq1: TSeqIdx,
    pub m_AlnSeq2: Option<TSeqIdx>,
    pub m_Start1: TSeqPos,
    pub m_Start2: TSeqPos,
    pub m_Len: TSeqPos,
    pub m_StrandsDiffer: bool,
    pub m_DsIdx: i32,
    pub m_MatchIter1: Option<u64>,
    pub m_MatchIter2: Option<u64>,
}

#[derive(Default)]
pub struct CAlnMixMatches {
    m_DsCnt: usize,
    pub(super) m_Matches: Vec<CAlnMixMatch>,
    pub(super) m_AddFlags: TAddFlags,
}

impl CAlnMixMatches {
    pub fn sort_by_score(&mut self) {
        self.m_Matches.sort_by(|match1, match2| match2.m_Score.cmp(&match1.m_Score));
    }

    /// `ds_seq` is what `CAlnMixSequences::Add` returned for the same alignment.
    pub fn add(&mut self, sequences: &mut CAlnMixSequences, ds_seq: &[TSeqIdx], ds: &CDense_seg, flags: TAddFlags) -> Result<(), CException> {
        self.m_DsCnt += 1;
        self.m_AddFlags = flags;

        let dim = ds.get_dim() as usize;
        let all = &mut sequences.all;
        let strands = ds.get_strands();
        let strands_exist = strands.len() == ds.numseg as usize * dim;
        let is_minus = |i: usize| strands_exist && strands[i] == eNa_strand_minus;

        let mut seg_off = 0;
        for seg in 0..ds.numseg as usize {
            let len = ds.lens[seg];
            let mut single_chunk = true;
            let mut first_non_gapped_row_found = usize::MAX;

            for row1 in 0..dim {
                let start1 = ds.starts[seg_off + row1];
                if start1 < 0 {
                    continue;
                }
                // search for a match for the piece of seq on row1
                let aln_seq1 = ds_seq[row1];
                let minus1 = is_minus(seg_off + row1);

                for row2 in row1 + 1..dim {
                    let start2 = ds.starts[seg_off + row2];
                    if start2 < 0 {
                        continue;
                    }
                    // match found
                    if single_chunk {
                        single_chunk = false;
                        first_non_gapped_row_found = row1;
                    }

                    // determine the score
                    let score = len as i32;
                    let aln_seq2 = ds_seq[row2];
                    let minus2 = is_minus(seg_off + row2);

                    // add to the sequences' scores
                    all[aln_seq1].m_Score += score;
                    all[aln_seq2].m_Score += score;

                    // in case of fForceTranslation, check if strands are not mixed by comparing current
                    // strand to the prevailing one
                    let mixed = |score: i32, minus: bool| score > 0 && minus || score < 0 && !minus;
                    if flags & fForceTranslation != 0 && (mixed(all[aln_seq1].m_StrandScore, minus1) || mixed(all[aln_seq2].m_StrandScore, minus2)) {
                        NCBI_THROW!(CAlnException, eMergeFailure, "CAlnMixMatches::Add(): Unable to mix strands when forcing translation!");
                    }

                    // add to the prevailing strand
                    all[aln_seq1].m_StrandScore += if minus1 { -score } else { score };
                    all[aln_seq2].m_StrandScore += if minus2 { -score } else { score };

                    if row1 == first_non_gapped_row_found {
                        // add this match only for the first non-gapped row
                        self.m_Matches.push(CAlnMixMatch {
                            m_Score: score,
                            m_AlnSeq1: aln_seq1,
                            m_AlnSeq2: Some(aln_seq2),
                            m_Start1: start1 as TSeqPos,
                            m_Start2: start2 as TSeqPos,
                            m_Len: len,
                            m_StrandsDiffer: minus1 != minus2,
                            m_DsIdx: self.m_DsCnt as i32,
                            m_MatchIter1: None,
                            m_MatchIter2: None,
                        });
                    }
                }
                if single_chunk {
                    // record it
                    self.m_Matches.push(CAlnMixMatch {
                        m_Score: 0,
                        m_AlnSeq1: aln_seq1,
                        m_AlnSeq2: None,
                        m_Start1: start1 as TSeqPos,
                        m_Start2: 0,
                        m_Len: len,
                        m_StrandsDiffer: false,
                        m_DsIdx: self.m_DsCnt as i32,
                        m_MatchIter1: None,
                        m_MatchIter2: None,
                    });
                }
            }
            seg_off += dim;
        }
        Ok(())
    }
}
