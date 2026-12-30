//! algo/winmask/seq_masker_window_pattern_ambig: a window with discontiguous units that may have ambiguities
use super::seq_masker_window::{CSeqMaskerWindow, ISeqMaskerWindow, TUnit};
use super::seq_masker_window_pattern::CSeqMaskerWindowPattern;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;

/// The original also has a flag `ambig`, which it only sets to false.
pub struct CSeqMaskerWindowPatternAmbig<'a> {
    p: CSeqMaskerWindowPattern<'a>,
    /// Unit value that stands for units with ambiguities
    ambig_unit: TUnit,
}

impl<'a> CSeqMaskerWindowPatternAmbig<'a> {
    /// `window_start` is 0 and `arg_unit_step` 1 by default in the original.
    #[allow(clippy::too_many_arguments)]
    pub fn new(arg_data: &'a CSeqVector, arg_unit_size: u8, arg_window_size: u8, window_step: u32, arg_pattern: u32, arg_ambig_unit: TUnit, window_start: u32, arg_unit_step: u8) -> Result<Self, CException> {
        let mut r = CSeqMaskerWindowPatternAmbig { p: CSeqMaskerWindowPattern::new(arg_data, arg_unit_size, arg_window_size, window_step, arg_pattern, arg_unit_step, 0, 0)?, ambig_unit: arg_ambig_unit };
        r.fill_window(window_start)?;
        Ok(r)
    }

    fn fill_window(&mut self, mut winstart: u32) -> Result<(), CException> {
        self.p.b.first_unit = 0;
        let mut iter = 0i32;
        self.p.b.end = winstart.wrapping_add(self.p.b.unit_size as u32 - 1);

        while iter < self.p.b.num_units() as i32 && self.p.b.end < self.p.b.data.size() {
            self.p.b.units[iter as usize] = self.p.make_unit(winstart)?.unwrap_or(self.ambig_unit);
            iter += 1;
            self.p.b.end += self.p.b.unit_step as u32;
            winstart += self.p.b.unit_step as u32;
        }

        let b = &mut self.p.b;
        b.end = b.end.wrapping_sub(b.unit_step as u32);
        b.end = b.end.wrapping_add(((b.window_size - b.unit_size) % b.unit_step) as u32);
        b.start = b.end.wrapping_sub(b.window_size as u32).wrapping_add(1);
        b.state = iter == b.num_units() as i32;
        Ok(())
    }
}

impl<'a> ISeqMaskerWindow<'a> for CSeqMaskerWindowPatternAmbig<'a> {
    fn base(&self) -> &CSeqMaskerWindow<'a> {
        &self.p.b
    }

    fn advance(&mut self, step: u32) -> Result<(), CException> {
        self.fill_window(self.p.b.start.wrapping_add(step))
    }
}
