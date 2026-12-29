//! objtools/alnmgr/alnmix: merges pairwise alignments into one with many rows.
//!
//! BLAST only merges Dense-segs, with a scope, by `fQuerySeqMergeOnly`, and never with overlaps truncated,
//! translocations, scores of residues or chains, or `fGapJoin`. Those are left out, and asking for them is an error;
//! left out as well are `Add(const CSeq_align&)` and `GetSeqAlign`. The original skips an alignment added a second
//! time, which it knows by its address; no caller does so.
use super::alnexception::CAlnException;
use super::alnmatch::CAlnMixMatches;
use super::alnmerger::CAlnMixMerger;
use super::alnseq::CAlnMixSequences;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use crate::objmgr::scope::CScope;
use std::borrow::Cow;

/// binary OR of EAddFlags
pub type TAddFlags = i32;
/// Calculate score for each aligned seg
pub const fCalcScore: TAddFlags = 0x01;
/// Force translation of nucleotides when all sequences are nucleotides
pub const fForceTranslation: TAddFlags = 0x02;
/// Used for mapping sequence to itself
pub const fPreserveRows: TAddFlags = 0x04;

/// binary OR of EMergeFlags
pub type TMergeFlags = i32;
/// otherwise put on separate rows
pub const fTruncateOverlaps: TMergeFlags = 0x0001;
pub const fNegativeStrand: TMergeFlags = 0x0002;
/// join equal len segs gapped on refseq
pub const fGapJoin: TMergeFlags = 0x0004;
/// minimize segs gapped on refseq
pub const fMinGap: TMergeFlags = 0x0008;
/// Remove all leading or trailing gaps
pub const fRemoveLeadTrailGaps: TMergeFlags = 0x0010;
/// Better scoring seqs go towards the top
pub const fSortSeqsByScore: TMergeFlags = 0x0020;
/// Process better scoring input alignments first
pub const fSortInputByScore: TMergeFlags = 0x0040;
/// Only put the query seq on same row, other seqs from diff densegs go to diff rows
pub const fQuerySeqMergeOnly: TMergeFlags = 0x0080;
pub const fFillUnalignedRegions: TMergeFlags = 0x0100;
/// allow translocations when truncating overlaps
pub const fAllowTranslocation: TMergeFlags = 0x0200;

pub struct CAlnMix {
    m_AlnMixSequences: CAlnMixSequences,
    m_AlnMixMatches: CAlnMixMatches,
    m_AlnMixMerger: CAlnMixMerger,
}

impl CAlnMix {
    pub fn new(scope: &CScope) -> Self {
        CAlnMix { m_AlnMixSequences: CAlnMixSequences::new(scope), m_AlnMixMatches: CAlnMixMatches::default(), m_AlnMixMerger: CAlnMixMerger::default() }
    }

    /// `Add(const CDense_seg&, flags)`
    pub fn add(&mut self, ds: &CDense_seg, flags: TAddFlags) -> Result<(), CException> {
        if flags & fCalcScore != 0 {
            NCBI_THROW!(CAlnException, eUnsupported, "CAlnMix::Add(): fCalcScore is not translated");
        }
        self.m_AlnMixMerger.reset(&mut self.m_AlnMixSequences);

        // translate (extend with widths) the dense-seg if necessary
        let dsp = if flags & fForceTranslation != 0 && ds.widths.is_none() { Cow::Owned(self.x_extend_ds_with_widths(ds)?) } else { Cow::Borrowed(ds) };

        let ds_seq = self.m_AlnMixSequences.add(&dsp, flags)?;
        self.m_AlnMixMatches.add(&mut self.m_AlnMixSequences, &ds_seq, &dsp, flags)
    }

    fn x_extend_ds_with_widths(&mut self, ds: &CDense_seg) -> Result<CDense_seg, CException> {
        let mut contains_AA = false;
        let mut contains_NA = false;
        for id in &ds.ids {
            let aln_seq = self.m_AlnMixSequences.x_identify_aln_mix_seq(id)?;
            if self.m_AlnMixSequences.all[aln_seq].m_IsAA {
                contains_AA = true;
            } else {
                contains_NA = true;
            }
        }
        if contains_AA && contains_NA {
            NCBI_THROW!(CAlnException, eMergeFailure, "CAlnMix::x_ExtendDSWithWidths(): Incorrect input Dense-seg: Contains both AAs and NAs but widths do not exist!");
        }

        let mut new_ds = ds.clone();

        // fix the lengths
        if contains_NA {
            for (numseg, len) in new_ds.lens.iter_mut().enumerate() {
                if *len % 3 != 0 {
                    let errstr = format!("CAlnMix::x_ExtendDSWithWidths(): Length of segment {numseg} is not divisible by 3.");
                    NCBI_THROW!(CAlnException, eMergeFailure, errstr);
                }
                *len /= 3;
            }
        }

        // add the widths
        new_ds.widths = Some(vec![if contains_NA { 3 } else { 1 }; ds.get_dim() as usize]);
        Ok(new_ds)
    }

    pub fn merge(&mut self, flags: TMergeFlags) -> Result<(), CException> {
        if flags & (fTruncateOverlaps | fGapJoin | fSortSeqsByScore | fSortInputByScore | fAllowTranslocation) != 0 || flags & fQuerySeqMergeOnly == 0 {
            NCBI_THROW!(CAlnException, eUnsupported, "CAlnMix::Merge(): these flags are not translated");
        }
        self.m_AlnMixMatches.sort_by_score();
        self.m_AlnMixMerger.merge(&mut self.m_AlnMixSequences, &mut self.m_AlnMixMatches, flags)
    }

    /// Obtain the resulting alignment
    pub fn get_denseg(&self) -> Result<&CDense_seg, CException> {
        self.m_AlnMixMerger.get_denseg()
    }
}
