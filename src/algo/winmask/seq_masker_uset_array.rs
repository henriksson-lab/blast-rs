//! algo/winmask/seq_masker_uset_array: counts of units as pairs of words, sorted by unit
use super::seq_masker_util::reverse_complement;

pub struct CSeqMaskerUsetArray {
    unit_size: u8,
    /// unit and its count
    unit_data: Vec<[u32; 2]>,
}

impl CSeqMaskerUsetArray {
    pub fn new() -> Self {
        CSeqMaskerUsetArray { unit_size: 0, unit_data: vec![] }
    }

    pub fn get_unit_size(&self) -> u8 {
        self.unit_size
    }

    pub fn set_unit_size(&mut self, arg_unit_size: u8) {
        self.unit_size = arg_unit_size;
    }

    pub fn add_info(&mut self, arg_unit_data: Vec<[u32; 2]>) {
        self.unit_data = arg_unit_data;
    }

    pub fn get_info(&self, unit: u32) -> u32 {
        let unit = unit.min(reverse_complement(unit, self.unit_size));
        let r = self.unit_data.partition_point(|e| e[0] < unit);
        self.unit_data.get(r).filter(|e| e[0] == unit).map_or(0, |e| e[1])
    }
}
