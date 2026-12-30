//! algo/winmask/seq_masker_window_ambig: a window that may have ambiguities; the units with them are replaced by a given one
use super::seq_masker_window::{CSeqMaskerWindow, ISeqMaskerWindow, LOOKUP, TUnit};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;

pub struct CSeqMaskerWindowAmbig<'a> {
    b: CSeqMaskerWindow<'a>,
    /// Unit value that stands for units with ambiguities
    ambig_unit: TUnit,
    /// Flag showing that the current window has ambiguities
    ambig: bool,
}

impl<'a> CSeqMaskerWindowAmbig<'a> {
    /// `window_start` is 0 and `arg_unit_step` 1 by default in the original.
    pub fn new(arg_data: &'a CSeqVector, arg_unit_size: u8, arg_window_size: u8, arg_window_step: u32, arg_ambig_unit: TUnit, window_start: u32, arg_unit_step: u8) -> Result<Self, CException> {
        let mut r = CSeqMaskerWindowAmbig {
            b: CSeqMaskerWindow::new(arg_data, arg_unit_size, arg_window_size, arg_window_step, arg_unit_step, 0, 0)?,
            ambig_unit: arg_ambig_unit,
            ambig: false,
        };
        r.fill_window(window_start)?;
        Ok(r)
    }

    fn fill_window(&mut self, winstart: u32) -> Result<(), CException> {
        let b = &mut self.b;
        b.first_unit = 0;
        let mut unit: TUnit = 0;
        let mut iter = 0i32;
        let mut ambig_pos = -1i32;
        b.end = winstart;
        b.start = winstart;
        self.ambig = false;

        while iter < b.window_size as i32 && b.end < b.data.size() {
            let mut letter = LOOKUP(b.data.at(b.end)?);
            if letter == 0 {
                ambig_pos = b.unit_size as i32 - 1;
                self.ambig = true;
            }
            letter = letter.wrapping_sub(1);

            unit = ((unit << 2) & b.unit_mask).wrapping_add(letter as u32);

            if iter >= b.unit_size as i32 - 1 {
                let n = iter + 1 - b.unit_size as i32;
                if n % b.unit_step as i32 == 0 {
                    b.units[(n / b.unit_step as i32) as usize] = if ambig_pos >= 0 { self.ambig_unit } else { unit };
                }
            }
            iter += 1;
            b.end += 1;
            ambig_pos -= 1;
        }

        b.end = b.end.wrapping_sub(1);
        b.state = iter == b.window_size as i32;
        Ok(())
    }
}

impl<'a> ISeqMaskerWindow<'a> for CSeqMaskerWindowAmbig<'a> {
    fn base(&self) -> &CSeqMaskerWindow<'a> {
        &self.b
    }

    fn advance(&mut self, step: u32) -> Result<(), CException> {
        let b = &mut self.b;
        if self.ambig || step >= b.window_size as u32 || b.unit_step > 1 {
            let winstart = b.start.wrapping_add(step);
            return self.fill_window(winstart);
        }

        let num_units = b.num_units() as usize;
        let mut last_unit = if b.first_unit != 0 { b.first_unit - 1 } else { num_units - 1 };
        let mut unit = b.units[last_unit];
        let mut iter = 0;
        let newstart = b.start.wrapping_add(step);

        loop {
            b.end = b.end.wrapping_add(1);
            if !(b.end < b.data.size() && iter < step) {
                break;
            }
            let letter = LOOKUP(b.data.at(b.end)?);
            if letter == 0 {
                return self.fill_window(newstart);
            }

            unit = ((unit << 2) & b.unit_mask).wrapping_add(letter as u32 - 1);
            b.first_unit += 1;
            if b.first_unit == num_units {
                b.first_unit = 0;
            }
            last_unit += 1;
            if last_unit == num_units {
                last_unit = 0;
            }
            b.units[last_unit] = unit;
            iter += 1;
        }

        b.end = b.end.wrapping_sub(1);
        b.start = b.end.wrapping_sub(b.window_size as u32).wrapping_add(1);
        if iter != step {
            b.state = false;
        }
        Ok(())
    }
}
