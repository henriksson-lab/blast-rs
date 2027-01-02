//! Sequence blocks of either side: the original's have its layout, and its functions get them through pointers to the port's structure,
//! which nothing may look through.
#![allow(dead_code)]
use super::search::{Side, buffer};
use blast_rs::algo::blast::core::{blast_def::*, blast_util::*, c_array::SeqBytes};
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
