//! algo/winmask/seq_masker_ostat_opt: base class for the writers of the optimized formats, which have a hash table
use super::seq_masker_ostat::{CSeqMaskerOstat, SOstat};
use super::seq_masker_util::{hash_code, reverse_complement};
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, log_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;

const MB: u64 = 1024 * 1024;
const GROW_CHUNK: usize = MB as usize;

pub struct Exception;
impl Exception {
    /// insufficient memory
    pub const eMemory: i32 = 0;
}

/// Parameters of the optimized data structure
pub struct params<'a> {
    /// number of units that share their hash key with others: the size of the secondary table
    pub M: u32,
    /// hash key size in bits
    pub k: u8,
    /// right offset of a hash key
    pub roff: u8,
    /// number of bits to represent a collision count
    pub bc: u8,
    /// hash table
    pub ht: &'a [u32],
    /// secondary table
    pub vt: &'a [u16],
    /// cache bit array
    pub cba: &'a [u32],
}

/// The data members of `CSeqMaskerOstatOpt`, and its base class
pub struct SOstatOpt {
    pub(super) b: SOstat,
    /// Requested upper limit on the size of the data structure, in megabytes
    size_requested: u16,
    /// Unit size in bits
    unit_bit_size: u8,
    /// units in ascending order
    units: Vec<u32>,
    /// counts of the units
    counts: Vec<u16>,
}

impl SOstatOpt {
    pub fn new(os: CNcbiOstream, sz: u16, metadata: string) -> Self {
        SOstatOpt { b: SOstat::new(os, metadata), size_requested: sz, unit_bit_size: 0, units: vec![], counts: vec![] }
    }

    /// Get the unit size value in bases.
    pub fn unit_size(&self) -> u8 {
        self.unit_bit_size / 2
    }

    /// Get the values of masking parameters.
    pub fn get_params(&self) -> &[u32; 4] {
        &self.b.pvalues
    }

    pub fn do_set_unit_size(&mut self, us: u32) {
        self.b.unit_size = us as u8;
        self.unit_bit_size = (2 * us) as u8;
    }

    pub fn do_set_unit_count(&mut self, unit: u32, count: u32) {
        if self.units.len() == self.units.capacity() {
            let grow = GROW_CHUNK.max(self.units.len() / 10);
            self.units.reserve_exact(grow);
            self.counts.reserve_exact(grow);
        }

        self.units.push(unit);
        self.counts.push(count as u16);
    }

    /// Make the bit array that shows which units have counts of at least t_extend. (The original goes on without it if the memory
    /// can't be had.)
    fn create_cache_bit_array(&self) -> Vec<u32> {
        let total: u64 = if self.unit_bit_size == 32 { 0x100000000 } else { 1 << self.unit_bit_size };
        let divisor: u64 = 8 * 4;
        let size = (total / divisor) as usize;
        let mut cba = vec![0u32; size];

        if size > 0 {
            for i in 0..self.units.len() {
                if self.counts[i] as u32 >= self.b.pvalues[1] {
                    let unit = self.units[i];
                    let rcunit = reverse_complement(unit, self.unit_bit_size / 2);
                    cba[(unit as u64 / divisor) as usize] |= 1 << (unit as u64 % divisor);
                    cba[(rcunit as u64 / divisor) as usize] |= 1 << (rcunit as u64 % divisor);
                }
            }
        }
        cba
    }

    /// Find the right offset for which units with the same hash key have the fewest others on average. Also gives the greatest number
    /// of units with the same key, and how many units share theirs.
    fn find_best_roff(&self, k: u8, max_coll: &mut u8, M: &mut u32, ht: &mut [u32]) -> u8 {
        let u = self.unit_bit_size;
        let sz: u32 = if k < 32 { 1u32 << k } else { 0x80000000 };
        let mut mxcoll = [0u8; 8];
        let mut ncoll = [0u32; 8];
        let mut avcoll = [0f64; 8];
        let ht = &mut ht[..sz as usize];

        for i in 0..=u - k {
            ht.fill(0);

            for j in &self.units {
                ht[hash_code(*j, k, i).0 as usize] += 1;
            }

            let i = i as usize;
            mxcoll[i] = *ht.iter().max().unwrap() as u8;
            let (mut t, mut tc) = (0u32, 0u32);

            for l in &*ht {
                if *l > 1 {
                    tc += 1;
                    t = t.wrapping_add(*l);
                }
            }

            avcoll[i] = if tc > 0 { t as f64 / tc as f64 } else { 0.0 };
            ncoll[i] = t;
        }

        // the first of the least ones
        let mut roff = 0;
        for i in 1..(u - k + 1) as usize {
            if avcoll[i] < avcoll[roff] {
                roff = i;
            }
        }
        *max_coll = mxcoll[roff];
        *M = ncoll[roff];
        roff as u8
    }
}

/// `CSeqMaskerOstatOpt`
pub trait CSeqMaskerOstatOpt: CSeqMaskerOstat {
    fn opt(&self) -> &SOstatOpt;

    /// Dump the unit counts data to the output stream according to the requested format.
    fn write_out(&self, p: &params);

    /// `CSeqMaskerOstatOpt::doFinalize()`: create the unit counts file.
    fn opt_do_finalize(&self) -> Result<(), CException> {
        let o = self.opt();
        let unit_bit_size = o.unit_bit_size;
        let least_k = unit_bit_size as i32 - 7;
        let size_requested = o.size_requested as u64;
        log_post(eDiag_Error, b"optimizing the data structure");
        let cba = o.create_cache_bit_array();
        let mut k = unit_bit_size - 1;
        let (mut roff, mut max_coll) = (0u8, 0u8);
        let mut M = 0u32;
        let mut emem = 1u64;

        for _ in 0..k as u32 + 2 {
            emem *= 2;
        }

        while k as i32 >= least_k {
            if emem <= size_requested * MB {
                break;
            }

            emem /= 2;
            // The original goes on with 255: BLAST-B041
            if k == 0 {
                NCBI_THROW!(Exception, eMemory = "insufficient memory", "Can not find parameters to satisfy memory requirements");
            }
            k -= 1;
        }

        // Here the original has a limit for processors with 32 bits.

        if (k as i32) < least_k {
            NCBI_THROW!(Exception, eMemory = "insufficient memory", "Can not find parameters to satisfy memory requirements");
        }

        let mut bc = 0u8;
        let sz: u32 = if k < 32 { (1u64 << k) as u32 } else { 0x80000000 };
        let mut ht = vec![];

        while k as i32 >= least_k {
            drop(std::mem::take(&mut ht));
            ht = vec![0u32; sz as usize];
            roff = o.find_best_roff(k, &mut max_coll, &mut M, &mut ht);
            bc = 0;

            while (1u64 << bc) <= max_coll as u64 {
                bc += 1;
            }

            if bc <= 7 {
                let mut b0 = 0u8;

                while (1u64 << b0) <= M as u64 {
                    b0 += 1;
                }

                if b0 + bc <= 32 && M.wrapping_mul(2) as u64 + (1u64 << (k + 2)) <= size_requested * MB {
                    break;
                }
            }

            // The original goes on with 255: BLAST-B041
            if k == 0 {
                NCBI_THROW!(Exception, eMemory = "insufficient memory", "Can not find parameters to satisfy memory requirements");
            }
            k -= 1;
        }

        if (k as i32) < least_k {
            NCBI_THROW!(Exception, eMemory = "insufficient memory", "Can not find parameters to satisfy memory requirements");
        }

        let htp = &mut ht[..];
        htp.fill(0);

        for j in &o.units {
            htp[hash_code(*j, k, roff).0 as usize] += 1;
        }

        let mut vt = vec![0u16; M as usize];
        let vtp = &mut vt[..];
        let mut vend = 0u32;
        let coll_mask = ((1u64 << bc) - 1) as u32;

        for i in 0..o.units.len() {
            let hash = hash_code(o.units[i], k, roff);
            let h = &mut htp[hash.0 as usize];
            let ccount = (*h & coll_mask) as u8;

            if ccount != 0 {
                if ccount == 1 {
                    let hsb = (hash.1 as u32) << 24;
                    *h = h.wrapping_add((o.counts[i] as u32) << bc);
                    *h = h.wrapping_add(hsb);
                } else {
                    if *h & !coll_mask == 0 {
                        vend = vend.wrapping_add(ccount as u32);
                        *h = h.wrapping_add((vend - 1) << bc);
                    } else {
                        *h = h.wrapping_sub((1u64 << bc) as u32);
                    }

                    vtp[(*h >> bc) as usize] = ((hash.1 as u16) << 9).wrapping_add(o.counts[i]);
                }
            }
        }

        let p = params { M, k, roff, bc, ht: htp, vt: vtp, cba: &cba };
        self.write_out(&p);
        Ok(())
    }
}
