//! algo/winmask/seq_masker_uset_simple: counts of units, sorted by unit
use super::seq_masker_util::reverse_complement;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbiexpt::CException;

pub struct Exception;
impl Exception {
    /// Units are not being appended in the increasing order
    pub const eBadOrder: i32 = 0;
}

pub struct CSeqMaskerUsetSimple {
    unit_size: u8,
    units: Vec<u32>,
    counts: Vec<u32>,
}

impl CSeqMaskerUsetSimple {
    pub fn new() -> Self {
        CSeqMaskerUsetSimple { unit_size: 15, units: vec![], counts: vec![] }
    }

    pub fn get_unit_size(&self) -> u8 {
        self.unit_size
    }

    pub fn set_unit_size(&mut self, arg_unit_size: u8) {
        self.unit_size = arg_unit_size;
    }

    pub fn add_info(&mut self, unit: u32, count: u32) -> Result<(), CException> {
        if let Some(last) = self.units.last().filter(|last| unit <= **last) {
            NCBI_THROW!(Exception, eBadOrder = "bad unit order", format!("last unit: {last:x} ; adding {unit:x}"));
        }
        self.units.push(unit);
        self.counts.push(count);
        Ok(())
    }

    pub fn get_info(&self, unit: u32) -> u32 {
        let unit = unit.min(reverse_complement(unit, self.unit_size));
        self.units.binary_search(&unit).map_or(0, |i| self.counts[i])
    }
}

impl Default for CSeqMaskerUsetSimple {
    fn default() -> Self {
        Self::new()
    }
}
