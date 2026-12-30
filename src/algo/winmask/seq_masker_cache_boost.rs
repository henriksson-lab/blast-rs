//! algo/winmask/seq_masker_cache_boost: skips windows all of whose units have low counts, by a bit array
use super::seq_masker_istat::optimization_data;
use super::seq_masker_window::{CSeqMaskerWindow, ISeqMaskerWindow, TUnit};
use ncbi_toolkit::corelib::ncbiexpt::CException;

/// The window is a parameter of `check` instead of a member.
pub struct CSeqMaskerCacheBoost<'a> {
    od_: Option<&'a optimization_data>,
    /// End of the last window that was checked
    last_checked_: u32,
    /// Number of units in a window
    nu_: u64,
}

impl<'a> CSeqMaskerCacheBoost<'a> {
    pub fn new(window: &CSeqMaskerWindow, od: Option<&'a optimization_data>) -> Self {
        CSeqMaskerCacheBoost { od_: od, last_checked_: 0, nu_: window.num_units() as u64 }
    }

    /// The bit of a unit. For units of one or two bases the bit array has no words. The original reads behind it.
    #[inline]
    fn bit_at(od: &optimization_data, mut pos: TUnit) -> u8 {
        pos /= od.divisor_;
        let word = pos / 32;
        let bit = pos % 32;
        (od.cba_.get(word as usize).is_some_and(|w| (w >> bit) & 0x1 != 0)) as u8
    }

    #[inline]
    fn full_check(&self, od: &optimization_data, window_: &CSeqMaskerWindow) -> bool {
        for i in 0..self.nu_ {
            if Self::bit_at(od, window_.at(i as u8)) != 0 {
                return false;
            }
        }
        true
    }

    /// Check if the window can be skipped; go on until one can't. False if the sequence ends first.
    pub fn check(&mut self, window_: &mut dyn ISeqMaskerWindow) -> Result<bool, CException> {
        let Some(od) = self.od_ else {
            return Ok(true);
        };

        while window_.base().valid() {
            if self.last_checked_.wrapping_add(1) != window_.base().end() {
                if !self.full_check(od, window_.base()) {
                    break;
                }
            } else if Self::bit_at(od, window_.base().at((self.nu_ - 1) as u8)) != 0 {
                break;
            }

            self.last_checked_ = window_.base().end();
            window_.next()?;
        }
        Ok(window_.base().valid())
    }
}
