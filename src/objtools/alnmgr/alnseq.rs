//! objtools/alnmgr/alnseq: the sequences, and rows, of a mix of alignments.
//!
//! The original links sequences, matches and segments by pointers and by iterators into maps and lists. Here
//! they are kept in vectors and linked by index, and an iterator is the key it points to (`None` for `end()`).
//!
//! Left out, as BLAST never calls them: mixing without a scope, scores of chains and of residues.
use super::alnexception::CAlnException;
use super::alnmap::TNumrow;
use super::alnsegments::CAlnMixStarts;
use super::{alnmatch::TMatchIdx, alnmix::*};
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::scope::CScope;
use std::collections::{BTreeMap, HashMap};
use std::ops::Bound::*;

/// `CAlnMixSeq*`
pub type TSeqIdx = usize;

/// `CAlnMixSeq::TMatchList`
#[derive(Default)]
pub struct TMatchList {
    items: BTreeMap<u64, TMatchIdx>,
    next: u64,
}

impl TMatchList {
    pub fn empty(&self) -> bool {
        self.items.is_empty()
    }
    pub fn begin(&self) -> Option<u64> {
        self.items.keys().next().copied()
    }
    /// `++iter`
    pub fn next(&self, iter: Option<u64>) -> Option<u64> {
        self.items.range((Excluded(iter?), Unbounded)).next().map(|x| *x.0)
    }
    /// `*iter`
    pub fn at(&self, iter: Option<u64>) -> Option<TMatchIdx> {
        self.items.get(&iter?).copied()
    }
    /// `insert(end(), match)`
    pub fn push_back(&mut self, m: TMatchIdx) -> Option<u64> {
        self.next += 1;
        self.items.insert(self.next, m);
        Some(self.next)
    }
    pub fn erase(&mut self, iter: Option<u64>) {
        if let Some(i) = iter {
            self.items.remove(&i);
        }
    }
    pub fn clear(&mut self) {
        self.items.clear();
    }
}

pub struct CAlnMixSeq {
    pub m_DsCnt: i32,
    pub m_SeqId: CSeq_id,
    pub m_Score: i32,
    pub m_StrandScore: i32,
    pub m_IsAA: bool,
    pub m_Width: u32,
    pub m_Frame: i32,
    pub m_PositiveStrand: bool,
    pub m_RefBy: Option<TSeqIdx>,
    pub m_ExtraRow: Option<TSeqIdx>,
    pub m_ExtraRowIdx: i32,
    pub m_AnotherRow: Option<TSeqIdx>,
    pub m_DsIdx: i32,
    pub m_SeqIdx: i32,
    pub m_ChildIdx: i32,
    pub m_RowIdx: i32,
    pub m_MatchList: TMatchList,
    pub m_Starts: CAlnMixStarts,
}

impl CAlnMixSeq {
    pub fn new(seq_id: CSeq_id) -> Self {
        CAlnMixSeq {
            m_DsCnt: 0,
            m_SeqId: seq_id,
            m_Score: 0,
            m_StrandScore: 0,
            m_IsAA: false,
            m_Width: 1,
            m_Frame: -1,
            m_PositiveStrand: true,
            m_RefBy: None,
            m_ExtraRow: None,
            m_ExtraRowIdx: 0,
            m_AnotherRow: None,
            m_DsIdx: 0,
            m_SeqIdx: -1,
            m_ChildIdx: 0,
            m_RowIdx: -1,
            m_MatchList: TMatchList::default(),
            m_Starts: CAlnMixStarts::default(),
        }
    }

    /// What `CAlnMixSegment::SSeqComp` compares
    pub fn order(&self) -> (i32, i32) {
        (self.m_SeqIdx, self.m_ChildIdx)
    }
}

pub struct CAlnMixSequences {
    pub(super) m_DsCnt: usize,
    m_Scope: CScope,
    /// All sequences and rows; the other members have indices into it.
    pub(super) all: Vec<CAlnMixSeq>,
    pub(super) m_Seqs: Vec<TSeqIdx>,
    m_BioseqHandles: HashMap<CBioseq_Handle, TSeqIdx>,
    pub(super) m_ContainsAA: bool,
    pub(super) m_ContainsNA: bool,
    pub(super) m_Rows: Vec<TSeqIdx>,
    pub(super) m_ExtraRows: Vec<TSeqIdx>,
}

impl CAlnMixSequences {
    pub fn new(scope: &CScope) -> Self {
        CAlnMixSequences {
            m_DsCnt: 0,
            m_Scope: scope.clone(),
            all: Vec::new(),
            m_Seqs: Vec::new(),
            m_BioseqHandles: HashMap::new(),
            m_ContainsAA: false,
            m_ContainsNA: false,
            m_Rows: Vec::new(),
            m_ExtraRows: Vec::new(),
        }
    }

    pub(super) fn x_new_seq(&mut self, seq: CAlnMixSeq) -> TSeqIdx {
        self.all.push(seq);
        self.all.len() - 1
    }

    /// Returns the sequence of every row, which the original keeps in `m_DsSeq`.
    pub fn add(&mut self, ds: &CDense_seg, flags: TAddFlags) -> Result<Vec<TSeqIdx>, CException> {
        self.m_DsCnt += 1;

        let mut ds_seq = Vec::new();
        for row in 0..ds.get_dim() as TNumrow {
            let mut aln_seq = self.x_identify_aln_mix_seq(&ds.ids[row as usize])?;

            // Set the width
            if let Some(widths) = &ds.widths {
                self.all[aln_seq].m_Width = widths[row as usize] as u32;
            }

            // Preserve the row of the the original sequences if requested. This is mostly used to allow a
            // sequence to itself. Create an additional sequence, pointed to by m_AntoherRow, if the row
            // index differs.
            if flags & fPreserveRows != 0 {
                let mut row_index = self.all[aln_seq].m_RowIdx;
                if row_index == -1 {
                    // initialization
                    self.all[aln_seq].m_RowIdx = row;
                } else {
                    while row_index != row {
                        if let Some(another) = self.all[aln_seq].m_AnotherRow {
                            aln_seq = another;
                            row_index = self.all[aln_seq].m_RowIdx;
                        } else {
                            let seq = &self.all[aln_seq];
                            let another_row = CAlnMixSeq {
                                m_Width: seq.m_Width,
                                m_SeqIdx: seq.m_SeqIdx,
                                m_ChildIdx: seq.m_ChildIdx + 1,
                                m_DsIdx: self.m_DsCnt as i32,
                                m_RowIdx: row,
                                ..CAlnMixSeq::new(seq.m_SeqId.clone())
                            };
                            let another_row = self.x_new_seq(another_row);
                            self.m_Seqs.push(another_row);
                            self.all[aln_seq].m_AnotherRow = Some(another_row);
                            aln_seq = another_row;
                            break;
                        }
                    }
                }
            }

            self.all[aln_seq].m_DsCnt += 1;
            ds_seq.push(aln_seq);
        }
        Ok(ds_seq)
    }

    pub(super) fn x_identify_aln_mix_seq(&mut self, seq_id: &CSeq_id) -> Result<TSeqIdx, CException> {
        let Some(bioseq_handle) = self.m_Scope.get_bioseq_handle(seq_id)? else {
            let mut errstr = b"CAlnMix::x_IdentifyAlnMixSeq(): Seq-id cannot be resolved: ".to_vec();
            errstr.extend(seq_id.as_fasta_string());
            NCBI_THROW!(CAlnException, eInvalidSeqId, errstr);
        };

        if let Some(aln_seq) = self.m_BioseqHandles.get(&bioseq_handle) {
            return Ok(*aln_seq);
        }

        // add this bioseq handle
        let mut seq = CAlnMixSeq::new(crate::corelib::ncbiobj::deref(bioseq_handle.get_seq_id())?.clone());

        // AA or NA?
        if bioseq_handle.is_protein() {
            seq.m_IsAA = true;
            self.m_ContainsAA = true;
        } else {
            self.m_ContainsNA = true;
        }
        let aln_seq = self.x_new_seq(seq);
        self.m_BioseqHandles.insert(bioseq_handle, aln_seq);

        // add this sequence
        self.m_Seqs.push(aln_seq);
        Ok(aln_seq)
    }

    pub fn build_rows(&mut self) {
        self.m_Rows.clear();
        let mut count = 0;
        for i in &self.m_Seqs {
            if !self.all[*i].m_Starts.empty() {
                let mut seq = Some(*i);
                while let Some(row) = seq {
                    self.m_Rows.push(row);
                    self.all[row].m_RowIdx = count;
                    count += 1;
                    seq = self.all[row].m_ExtraRow;
                }
            }
        }
    }

    fn x_init_start_it(&mut self, row: TSeqIdx) {
        let row = &mut self.all[row];
        row.m_Starts.current = if row.m_PositiveStrand { row.m_Starts.begin() } else { row.m_Starts.prev(None) };
    }

    pub fn init_rows_start_its(&mut self) {
        for i in 0..self.m_Rows.len() {
            self.x_init_start_it(self.m_Rows[i]);
        }
    }

    pub fn init_extra_rows_start_its(&mut self) {
        for i in 0..self.m_ExtraRows.len() {
            self.x_init_start_it(self.m_ExtraRows[i]);
        }
    }
}
