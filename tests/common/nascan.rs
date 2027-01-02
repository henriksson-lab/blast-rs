//! Real small-query lookup tables, built by the original C code.
use super::common::{Rng, blocks::*};
use blast_rs::algo::blast::core::{blast_def::*, c_array::CArray, blast_nalookup::*, blast_options::*, lookup_wrap::LookupTableWrap};

pub type Scan = unsafe extern "C-unwind" fn(&LookupTableWrap, &BLAST_SequenceBlk, *mut BlastOffsetPair, i32, *mut i32) -> i32;

/// `wrap` has the table of the original, and `ours` the same in arrays of the port, which know their length
pub struct Case { pub wrap: std::mem::ManuallyDrop<LookupTableWrap>, pub ours: std::mem::ManuallyDrop<LookupTableWrap>, pub subject: Lent, pub bases: i32, pub longest_chain: i32, _own: (Vec<u8>, Vec<u8>) }

/// `period` > 0 makes a repetitive query, which fills the overflow lists.
pub fn case(r: &mut Rng, word: i32, lut_width: i32, query_len: usize, period: usize, bases: usize, similar: bool) -> Case {
    type New = unsafe extern "C-unwind" fn(*mut BLAST_SequenceBlk, *mut BlastSeqLoc, *mut *mut BlastSmallNaLookupTable, *const LookupTableOptions, *const QuerySetUpOptions, i32) -> i32;
    let new = crate::c_fn!(oracle_blast_nalookup__BlastSmallNaLookupTableNew: New);
    let mut q: Vec<u8> = (0..query_len).map(|_| r.below(4) as u8).collect();
    if period > 0 {
        for i in period..query_len {
            if r.below(50) != 0 { q[i] = q[i - period]; }
        }
    }
    let mut seq = vec![15u8];
    seq.extend(&q);
    seq.push(15);
    let mut s: Vec<u8> = (0..bases).map(|_| r.below(4) as u8).collect();
    if similar {
        let mut p = 0;
        while p + 60 < bases {
            let n = (20 + r.below(200) as usize).min(bases - p).min(query_len);
            let a = r.below((query_len - n + 1) as u64) as usize;
            s[p..p + n].copy_from_slice(&q[a..a + n]);
            p += n + r.below(300) as usize;
        }
    }
    let mut packed: Vec<u8> = s.chunks(4).map(|c| (0..4).fold(0, |v, i| v << 2 | c.get(i).copied().unwrap_or(0))).collect();
    packed.push(0);
    unsafe {
        // the original allocates a compressed query, which the port must not free
        let mut query: CSequenceBlk = std::mem::zeroed();
        query.sequence_start = seq.as_mut_ptr();
        query.sequence = seq.as_mut_ptr().add(1);
        query.length = query_len as i32;
        let mut loc = BlastSeqLoc::new(0, query_len as i32 - 1);
        let mut opt: LookupTableOptions = std::mem::zeroed();
        opt.word_size = word;
        opt.lut_type = eSmallNaLookupTable;
        let mut lut = std::ptr::null_mut();
        assert_eq!(new((&raw mut query).cast(), &mut *loc, &mut lut, &opt, std::ptr::null(), lut_width), 0);
        // the table is that of the original
        let wrap = std::mem::ManuallyDrop::new(LookupTableWrap::from_raw(eSmallNaLookupTable, lut.cast()));
        let (l, copy) = (&*lut, |a: &Option<CArray<i16>>, n: i32| a.as_ref().filter(|_| n > 0).map(|a| std::slice::from_raw_parts(a.raw(), n as usize).into()));
        let table = Box::new(BlastSmallNaLookupTable {
            mask: l.mask, word_length: l.word_length, lut_word_length: l.lut_word_length, scan_step: l.scan_step, longest_chain: l.longest_chain,
            final_backbone: copy(&l.final_backbone, l.backbone_size), overflow: copy(&l.overflow, l.overflow_size), ..Default::default()
        });
        let ours = std::mem::ManuallyDrop::new(LookupTableWrap::from_raw(eSmallNaLookupTable, Box::into_raw(table).cast()));
        let subject = Lent::new(&packed, bases as i32);
        Case { wrap, ours, subject, bases: bases as i32, longest_chain: (*lut).longest_chain, _own: (seq, packed) }
    }
}
