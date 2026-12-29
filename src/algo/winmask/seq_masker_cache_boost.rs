//! algo/winmask/seq_masker_cache_boost: skips windows all of whose units have low counts, by a bit array
use super::seq_masker_istat::optimization_data;
use super::seq_masker_window::{CSeqMaskerWindow, TUnit};
use crate::corelib::ncbiexpt::CException;

/// The window is a parameter of `check` instead of a member.
pub struct CSeqMaskerCacheBoost<'a> {
    od_: &'a optimization_data,
    /// End of the last window that was checked
    last_checked_: u32,
}

impl<'a> CSeqMaskerCacheBoost<'a> {
    pub fn new(od: &'a optimization_data) -> Self {
        CSeqMaskerCacheBoost { od_: od, last_checked_: 0 }
    }

    #[inline]
    fn bit_at(&self, pos: TUnit) -> bool {
        let pos = pos / self.od_.divisor_;
        (self.od_.cba_[pos as usize / 32] >> (pos % 32)) & 0x1 != 0
    }

    #[inline]
    fn full_check(&self, window_: &CSeqMaskerWindow) -> bool {
        !(0..window_.num_units()).any(|i| self.bit_at(window_.at(i)))
    }

    /// Check if the window can be skipped; go on until one can't. False if the sequence ends first.
    pub fn check(&mut self, window_: &mut CSeqMaskerWindow) -> Result<bool, CException> {
        while window_.valid() {
            if self.last_checked_.wrapping_add(1) != window_.end() {
                if !self.full_check(window_) {
                    break;
                }
            } else if self.bit_at(window_.at(window_.num_units() - 1)) {
                break;
            }
            self.last_checked_ = window_.end();
            window_.next()?;
        }
        Ok(window_.valid())
    }
}
