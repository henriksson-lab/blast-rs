//! Sequence blocks of either side: the original's have its layout, and its functions get them through pointers to the port's structure,
//! which nothing may look through.
#![allow(dead_code)]
use super::search::{Side, buffer};
use blast_rs::algo::blast::core::{blast_def::*, blast_stat::{BlastScoreBlk, Blast_KarlinBlk, score_matrix}, blast_extend::*, blast_util::*, c_array::SeqBytes};
use std::ffi::c_void;

/// `BLAST_SequenceBlk` of the original
#[repr(C)]
pub struct CSequenceBlk {
    pub sequence: *mut u8, pub sequence_start: *mut u8, pub length: i32, pub frame: i16, pub subject_strand: i16, pub oid: i32,
    pub sequence_allocated: u8, pub sequence_start_allocated: u8, pub sequence_start_nomask: *mut u8, pub sequence_nomask: *mut u8, pub nomask_allocated: u8,
    pub oof_sequence: *mut u8, pub oof_sequence_allocated: u8, pub compressed_nuc_seq: *mut u8, pub compressed_nuc_seq_start: *mut u8,
    pub lcase_mask: *mut BlastMaskLoc, pub lcase_mask_allocated: u8, pub chunk: i32, pub gen_code_string: *mut u8,
    pub seq_ranges: *mut SSeqRange, pub num_seq_ranges: u32, pub seq_ranges_allocated: u8, pub mask_type: ESubjectMaskingType, pub bases_offset: u8,
}

/// The original's view of a block that it made
pub unsafe fn c_blk<'a>(blk: *const BLAST_SequenceBlk) -> &'a mut CSequenceBlk { unsafe { &mut *blk.cast_mut().cast() } }

/// The residues of a block of either side
pub unsafe fn residues<'a>(side: Side, blk: *const BLAST_SequenceBlk) -> &'a [u8] {
    unsafe { match side { Side::C => { let b = c_blk(blk); std::slice::from_raw_parts(b.sequence, b.length as usize) } Side::Rust => (&*blk).residues() } }
}

/// `blk_fields!(side, pointer, |b| …)`: the same with the block of either side, for members that both have
#[macro_export]
macro_rules! blk_fields {
    ($side:expr, $blk:expr, |$b:ident| $e:expr) => {{
        let p: *mut blast_rs::algo::blast::core::blast_def::BLAST_SequenceBlk = $blk;
        match $side { $crate::common::search::Side::C => { let $b = $crate::common::blocks::c_blk(p); $e } $crate::common::search::Side::Rust => { let $b = &mut *p; $e } }
    }};
}

/// The block gets the mask and has to free it
pub unsafe fn set_lower(side: Side, blk: *mut BLAST_SequenceBlk, m: *mut BlastMaskLoc) {
    unsafe { match side { Side::C => { let b = c_blk(blk); (b.lcase_mask, b.lcase_mask_allocated) = (m, 1) } Side::Rust => (*blk).lcase_mask = Some(Box::from_raw(m)) } }
}

/// A new sequence with sentinels for a block
pub unsafe fn set_sequence(side: Side, blk: *mut BLAST_SequenceBlk, s: &[u8], edge: u8) {
    unsafe { crate::f!(side, blast_util::blast_seq_blk_set_sequence, oracle_blast_util__BlastSeqBlkSetSequence, (_, _, _))(&mut *blk, buffer(side, s, edge), s.len() as i32); }
}

/// The ranges become copies of `r`
pub unsafe fn set_ranges(side: Side, blk: *mut BLAST_SequenceBlk, r: &mut [SSeqRange], kind: ESubjectMaskingType) -> i16 {
    unsafe {
        if side == Side::C {
            crate::c_fn!(oracle_blast_util__BlastSeqBlkSetSeqRanges: unsafe extern "C-unwind" fn(*mut BLAST_SequenceBlk, *mut SSeqRange, u32, u8, ESubjectMaskingType) -> i16)(blk, r.as_mut_ptr(), r.len() as u32, 1, kind)
        } else {
            blast_seq_blk_set_seq_ranges(&mut *blk, Some(r), kind)
        }
    }
}

/// A block for both sides, with only a sequence, which the block doesn't own
pub struct Lent { c: CSequenceBlk, rust: BLAST_SequenceBlk }
impl Lent {
    /// # Safety
    /// The bytes must exist as long as this.
    pub unsafe fn new(bytes: &[u8], length: i32) -> Self {
        unsafe {
            let sequence = SeqBytes::lent(bytes.as_ptr(), bytes.len());
            let mut c: CSequenceBlk = std::mem::zeroed();
            (c.sequence, c.sequence_start, c.length) = (bytes.as_ptr().cast_mut(), bytes.as_ptr().cast_mut(), length);
            Lent { c, rust: BLAST_SequenceBlk { sequence_start: sequence.clone(), sequence, length, ..Default::default() } }
        }
    }
    pub fn get(&mut self, side: Side) -> &mut BLAST_SequenceBlk {
        match side { Side::C => unsafe { &mut *(&raw mut self.c).cast::<c_void>().cast() }, Side::Rust => &mut self.rust }
    }
}

/// `BlastCompressedAaLookupTable` of the original, as far as its function
#[repr(C)]
pub struct CCompressedAaLookupTable {
    pub threshold: i32, pub word_length: i32, pub alphabet_size: i32, pub compressed_alphabet_size: i32, pub reciprocal_alphabet_size: i32, pub longest_chain: i32, pub backbone_size: i32,
    pub backbone: *mut c_void, pub overflow_banks: *mut c_void, pub curr_overflow_cell: i32, pub curr_overflow_bank: i32,
    pub pv: *mut u32, pub pv_array_bts: i32, pub compress_table: *mut u8, pub scaled_compress_table: *mut i32, pub scansub_callback: blast_rs::algo::blast::core::blast_aascan::TAaScanSubjectFunction,
}

/// `BlastInitHSP` of the original
#[repr(C)]
pub struct CInitHSP { pub offsets: BlastOffsetPair, pub ungapped_data: *mut BlastUngappedData }

/// `BlastInitHitList` of the original
#[repr(C)]
pub struct CInitHitList { pub total: i32, pub allocated: i32, pub init_hsp_array: *mut CInitHSP, pub do_not_reallocate: u8 }

/// A list of initial hits of either side
pub enum InitHits { C(*mut CInitHitList), Rust(Box<BlastInitHitList>) }
type OnList = unsafe extern "C-unwind" fn(*mut CInitHitList);
impl InitHits {
    pub fn new(side: Side) -> InitHits {
        match side {
            Side::C => InitHits::C(crate::c_fn!(oracle_blast_extend__BLAST_InitHitListNew: extern "C-unwind" fn() -> *mut CInitHitList)()),
            Side::Rust => InitHits::Rust(blast_init_hit_list_new()),
        }
    }
    /// One hit: `v` = start in query and subject, offset in query and subject, length, score
    pub fn save(&mut self, v: [i32; 6]) {
        let [q, s, q_off, s_off, n, score] = v;
        match self {
            InitHits::C(l) => unsafe { crate::c_fn!(oracle_blast_extend__BlastSaveInitHsp: unsafe extern "C-unwind" fn(*mut CInitHitList, i32, i32, i32, i32, i32, i32))(*l, q, s, q_off, s_off, n, score) },
            InitHits::Rust(l) => blast_save_init_hsp(l, q, s, q_off, s_off, n, score),
        }
    }
    pub fn sort(&mut self) {
        match self { InitHits::C(l) => unsafe { crate::c_fn!(oracle_blast_extend__Blast_InitHitListSortByScore: OnList)(*l) }, InitHits::Rust(l) => blast_init_hit_list_sort_by_score(l) }
    }
    pub fn is_sorted(&self) -> u8 {
        match self {
            InitHits::C(l) => unsafe { crate::c_fn!(oracle_blast_extend__Blast_InitHitListIsSortedByScore: unsafe extern "C-unwind" fn(*mut CInitHitList) -> u8)(*l) },
            InitHits::Rust(l) => blast_init_hit_list_is_sorted_by_score(l),
        }
    }
    pub fn reset(&mut self) {
        match self { InitHits::C(l) => unsafe { crate::c_fn!(oracle_blast_extend__BlastInitHitListReset: OnList)(*l) }, InitHits::Rust(l) => blast_init_hit_list_reset(l) }
    }
    pub fn clean(&mut self) {
        match self { InitHits::C(l) => unsafe { crate::c_fn!(oracle_blast_extend__s_BlastInitHitListClean: OnList)(*l) }, InitHits::Rust(l) => s_blast_init_hit_list_clean(l) }
    }
    /// The hits of `from` come here
    pub fn take(&mut self, from: &mut InitHits) {
        match (self, from) {
            (InitHits::C(to), InitHits::C(from)) => unsafe { crate::c_fn!(oracle_blast_extend__BlastInitHitListMove: unsafe extern "C-unwind" fn(*mut CInitHitList, *mut CInitHitList))(*to, *from) },
            (InitHits::Rust(to), InitHits::Rust(from)) => blast_init_hit_list_move(to, from),
            _ => panic!("lists of different sides"),
        }
    }
    /// Offsets in query and subject, start in query and subject, length and score of each
    pub fn hits(&self) -> Vec<[i32; 6]> {
        let all = |o: &BlastOffsetPair, u: &BlastUngappedData| [o.qs().q_off as i32, o.qs().s_off as i32, u.q_start, u.s_start, u.length, u.score];
        match self {
            InitHits::C(l) => unsafe { (0..(**l).total as usize).map(|i| { let h = &*(**l).init_hsp_array.add(i); all(&h.offsets, &*h.ungapped_data) }).collect() },
            InitHits::Rust(l) => l.init_hsp_array.iter().map(|h| all(&h.offsets, h.ungapped())).collect(),
        }
    }
    /// Has it given its array away?
    pub fn is_empty(&self) -> bool {
        match self { InitHits::C(l) => unsafe { (**l).init_hsp_array.is_null() }, InitHits::Rust(l) => l.init_hsp_array.capacity() == 0 }
    }
}
impl Drop for InitHits {
    fn drop(&mut self) {
        if let InitHits::C(l) = self { unsafe { crate::c_fn!(oracle_blast_extend__BLAST_InitHitListFree: unsafe extern "C-unwind" fn(*mut CInitHitList) -> *mut c_void)(*l); } }
    }
}

/// `SBlastScoreMatrix` of the original, with the rows of the letters or positions
#[repr(C)]
pub struct CScoreMatrix { pub data: *mut *mut i32, pub ncols: usize, pub nrows: usize, pub freqs: *mut f64, pub lambda: f64 }

/// `SPsiBlastScoreMatrix` of the original
#[repr(C)]
pub struct CPsiMatrix { pub pssm: *mut CScoreMatrix, pub freq_ratios: *mut *mut f64, pub kbp: *mut Blast_KarlinBlk }

/// The matrix of a score block that the original made
pub unsafe fn c_matrix<'a>(sbp: *const BlastScoreBlk) -> &'a CScoreMatrix { unsafe { &*(&raw const (*sbp).matrix).cast::<*const CScoreMatrix>().read() } }

/// Lambda and scores of the matrix in a score block of either side
pub unsafe fn scores(side: Side, sbp: *const BlastScoreBlk) -> (f64, Vec<Vec<i32>>) {
    unsafe {
        match side {
            Side::C => { let m = c_matrix(sbp); (m.lambda, (0..m.ncols).map(|i| std::slice::from_raw_parts(*m.data.add(i), m.nrows).to_vec()).collect()) }
            Side::Rust => { let m = score_matrix(&*sbp); (m.lambda, m.data.iter().map(|r| r[..m.nrows].to_vec()).collect()) }
        }
    }
}
