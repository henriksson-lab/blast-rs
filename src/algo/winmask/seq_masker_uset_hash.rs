//! algo/winmask/seq_masker_uset_hash: counts of units in a hash table and a table of values
use super::seq_masker_util::{hash_code, reverse_complement};
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbiexpt::CException;

pub struct Exception;
impl Exception {
    /// inconsistent hash and values tables
    pub const eBadIndex: i32 = 0;
}

pub struct CSeqMaskerUsetHash {
    unit_size: u8,
    /// Size of hash key in bits
    k: u8,
    /// Right offset (in bits) of the hash key within a unit
    roff: u8,
    /// Number of bits used to encode collisions in the hash table
    bc: u8,
    /// Size of the secondary table
    M: u32,
    /// Mask to extract number of collisions
    cmask: u32,
    ht: Vec<u32>,
    vt: Vec<u16>,
}

impl CSeqMaskerUsetHash {
    pub fn new() -> Self {
        CSeqMaskerUsetHash { unit_size: 0, k: 0, roff: 0, bc: 0, M: 0, cmask: 0, ht: vec![], vt: vec![] }
    }

    pub fn add_ht_info(&mut self, arg_k: u8, arg_roff: u8, arg_bc: u8, arg_ht: Vec<u32>) {
        self.k = arg_k;
        self.roff = arg_roff;
        self.bc = arg_bc;
        self.cmask = ((1u64 << arg_bc) - 1) as u32;
        self.ht = arg_ht;
    }

    pub fn add_vt_info(&mut self, arg_M: u32, arg_vt: Vec<u16>) {
        self.M = arg_M;
        self.vt = arg_vt;
    }

    pub fn unit_size(&self) -> u8 {
        self.unit_size
    }

    pub fn set_unit_size(&mut self, us: u8) {
        self.unit_size = us;
    }

    pub fn get_info(&self, unit: u32) -> Result<u32, CException> {
        let unit = unit.min(reverse_complement(unit, self.unit_size));
        let hash = hash_code(unit, self.k, self.roff);
        let hval = self.ht[hash.0 as usize];
        let coll = hval & self.cmask;

        if coll == 0 {
            Ok(0)
        } else if coll == 1 {
            Ok(if hash.1 as u32 != hval >> 24 { 0 } else { (hval >> self.bc) & 0xFFF })
        } else {
            let from = hval >> self.bc;
            if from.wrapping_add(coll) > self.M {
                NCBI_THROW!(Exception, eBadIndex = "bad index", format!("bad index at key {} : {hval}", hash.0));
            }
            let values = &self.vt[from as usize..(from + coll) as usize];
            Ok(values.iter().find(|v| (**v >> 9) == hash.1 as u16).map_or(0, |v| (*v & 0x1FF) as u32))
        }
    }
}

impl Default for CSeqMaskerUsetHash {
    fn default() -> Self {
        Self::new()
    }
}
