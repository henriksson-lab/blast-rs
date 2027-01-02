//! algo/winmask/seq_masker_uset_array: counts of units as pairs of words, sorted by unit
use super::seq_masker_util::reverse_complement;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbiexpt::CException;

pub struct Exception;
impl Exception {
    /// Array size is not even
    pub const eSizeOdd: i32 = 0;
}

pub struct CSeqMaskerUsetArray {
    unit_size: u8,
    /// Number of entries: units with their counts
    asize: u32,
    unit_data: Vec<u32>,
}

impl CSeqMaskerUsetArray {
    pub fn new() -> Self {
        CSeqMaskerUsetArray { unit_size: 0, asize: 0, unit_data: vec![] }
    }

    pub fn get_unit_size(&self) -> u8 {
        self.unit_size
    }

    pub fn set_unit_size(&mut self, arg_unit_size: u8) {
        self.unit_size = arg_unit_size;
    }

    /// Set the unit counts: each unit is followed by its count, and they are sorted by unit.
    pub fn add_info(&mut self, arg_unit_data: Vec<u32>, sz: u32) -> Result<(), CException> {
        if sz % 2 != 0 {
            NCBI_THROW!(Exception, eSizeOdd = "wrong array size", "unit counts info must contain even number of words");
        }

        self.unit_data = arg_unit_data;
        self.asize = sz / 2;
        Ok(())
    }

    pub fn get_info(&self, mut unit: u32) -> u32 {
        let (ud, _) = self.unit_data.as_chunks::<2>();

        if ud.is_empty() {
            return 0;
        }

        let runit = reverse_complement(unit, self.unit_size);

        if runit < unit {
            unit = runit;
        }

        let ud = &ud[..self.asize as usize];
        let r = ud.partition_point(|e| e[0] < unit);
        if r == ud.len() || ud[r][0] != unit { 0 } else { ud[r][1] }
    }
}

impl Default for CSeqMaskerUsetArray {
    fn default() -> Self {
        Self::new()
    }
}
