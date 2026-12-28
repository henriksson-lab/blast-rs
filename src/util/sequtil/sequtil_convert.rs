//! util/sequtil/sequtil_convert: conversion of sequences between encodings.
//!
//! `string` and `vector<char>` are the same type here, so that each function of the original is one for a slice
//! and one (`_ptr`) for memory.
use super::sequtil::CSeqUtil::{TCoding, TCodingType};
use super::sequtil_convert_imp::CSeqConvert_imp;
use crate::corelib::ncbiexpt::CException;
use crate::objects::TSeqPos;

pub struct CSeqConvert;

impl CSeqConvert {
    /// Writes `length` residues of `src` from `pos` to `dst`, which grows if need be. Returns their number.
    pub fn convert(src: &[u8], src_coding: TCoding, pos: TSeqPos, length: TSeqPos, dst: &mut Vec<u8>, dst_coding: TCoding) -> Result<usize, CException> {
        CSeqConvert_imp::convert(src, src_coding, pos, length, dst, dst_coding)
    }

    pub unsafe fn convert_ptr(src: *const u8, src_coding: TCoding, pos: TSeqPos, length: TSeqPos, dst: *mut u8, dst_coding: TCoding) -> Result<usize, CException> {
        CSeqConvert_imp::convert_ptr(src, src_coding, pos, length, dst, dst_coding)
    }

    pub fn subseq(src: &[u8], coding: TCoding, pos: TSeqPos, length: TSeqPos, dst: &mut Vec<u8>) -> usize {
        CSeqConvert_imp::subseq(src, coding, pos, length, dst)
    }

    pub unsafe fn subseq_ptr(src: *const u8, coding: TCoding, pos: TSeqPos, length: TSeqPos, dst: *mut u8) -> usize {
        CSeqConvert_imp::subseq_ptr(src, coding, pos, length, dst)
    }

    /// Converts to ncbi2na if there are no ambiguities, else to ncbi4na. `length`: `TSeqPos::MAX` for all.
    pub fn pack(src: &[u8], src_coding: TCoding, dst: &mut Vec<u8>, dst_coding: &mut TCoding, length: TSeqPos) -> Result<usize, CException> {
        CSeqConvert_imp::pack(src, src_coding, dst, dst_coding, length)
    }

    /// Splits the sequence into segments with the encodings that take the least space.
    pub fn pack_target(src: &[u8], src_coding: TCoding, dst: &mut dyn IPackTarget, length: TSeqPos) -> Result<usize, CException> {
        CSeqConvert_imp::pack_target(src, src_coding, dst, length)
    }
}

/// Receives the segments of `CSeqConvert::pack_target`.
pub trait IPackTarget {
    /// How much overhead (in bytes) does a new segment of this type entail?
    fn get_overhead(&self, coding: TCoding) -> usize;
    /// Should gaps get segments of their own?
    fn gaps_ok(&self, coding_type: TCodingType) -> bool;
    /// Makes a segment; `coding` is `e_not_set` for a gap. Returns where to put the data, null for a gap.
    fn new_segment(&mut self, coding: TCoding, length: TSeqPos) -> *mut u8;
}
