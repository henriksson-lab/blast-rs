//! algo/winmask/seq_masker_window_pattern: a window with discontiguous units, some of whose bases don't count
use super::seq_masker_util::bit_count;
use super::seq_masker_window::{CSeqMaskerWindow, ISeqMaskerWindow, LOOKUP, TUnit};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;

pub struct CSeqMaskerWindowPattern<'a> {
    pub(super) b: CSeqMaskerWindow<'a>,
    /// The bits that are set are the bases of a unit that don't count
    pattern: u32,
}

impl<'a> CSeqMaskerWindowPattern<'a> {
    /// `arg_unit_step` is 1, `begin` 0 and `stop` 0 by default in the original.
    #[allow(clippy::too_many_arguments)]
    pub fn new(arg_data: &'a CSeqVector, arg_unit_size: u8, arg_window_size: u8, window_step: u32, arg_pattern: u32, arg_unit_step: u8, begin: TSeqPos, stop: TSeqPos) -> Result<Self, CException> {
        let mut r = CSeqMaskerWindowPattern { b: CSeqMaskerWindow::new(arg_data, arg_unit_size, arg_window_size, window_step, arg_unit_step, begin, stop)?, pattern: arg_pattern };
        let cusz = r.b.unit_size.wrapping_sub(bit_count(r.pattern, 1));
        r.b.unit_mask = if cusz < 16 { ((1u64 << (2 * cusz)) - 1) as u32 } else { !0 };
        r.fill_window(begin)?;
        Ok(r)
    }

    /// Makes the unit that starts at `ustart`; nothing if it has an ambiguity
    pub(super) fn make_unit(&self, ustart: u32) -> Result<Option<TUnit>, CException> {
        let mut result = 0;
        for i in 0..self.b.unit_size as u32 {
            if (1u64 << i) & !self.pattern as u64 != 0 {
                let letter = LOOKUP(self.b.data.at(ustart + i)?);
                if letter == 0 {
                    return Ok(None);
                }
                result = ((result << 2) & self.b.unit_mask).wrapping_add(letter as u32 - 1);
            }
        }
        Ok(Some(result))
    }

    fn fill_window(&mut self, mut winstart: u32) -> Result<(), CException> {
        self.b.first_unit = 0;
        let mut iter = 0i32;
        self.b.end = winstart.wrapping_add(self.b.unit_size as u32 - 1);
        let mut wstart = winstart;

        while iter < self.b.num_units() as i32 && self.b.end < self.b.data.size() && self.b.end < self.b.winend {
            if let Some(unit) = self.make_unit(winstart)? {
                self.b.units[iter as usize] = unit;
                iter += 1;
                self.b.end += self.b.unit_step as u32;
                winstart += self.b.unit_step as u32;
            } else {
                iter = 0;
                wstart = wstart.wrapping_add(self.b.window_step);
                winstart = wstart;
                self.b.end = winstart.wrapping_add(self.b.unit_size as u32 - 1);
            }
        }

        let b = &mut self.b;
        b.end = b.end.wrapping_sub(b.unit_step as u32);
        b.end = b.end.wrapping_add(((b.window_size - b.unit_size) % b.unit_step) as u32);
        b.start = b.end.wrapping_sub(b.window_size as u32).wrapping_add(1);
        b.state = iter == b.num_units() as i32;
        Ok(())
    }
}

impl<'a> ISeqMaskerWindow<'a> for CSeqMaskerWindowPattern<'a> {
    fn base(&self) -> &CSeqMaskerWindow<'a> {
        &self.b
    }

    fn advance(&mut self, step: u32) -> Result<(), CException> {
        self.fill_window(self.b.start.wrapping_add(step))
    }
}
