//! algo/winmask/seq_masker: the window masker
//!
//! Left out, as `blastn` always has them off: the merge pass, discontiguous units and the trigger by the least
//! score.
use super::seq_masker_cache_boost::CSeqMaskerCacheBoost;
use super::seq_masker_istat::{CSeqMaskerIstat, SIstat};
use super::seq_masker_istat_factory;
use super::seq_masker_score_mean::CSeqMaskerScoreMean;
use super::seq_masker_window::CSeqMaskerWindow;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::TSeqPos;
use crate::objmgr::seq_vector::CSeqVector;

pub struct CSeqMaskerException;
impl CSeqMaskerException {
    pub const eValidation: i32 = 5;
}

/// Type representing a list of masked intervals.
pub type TMaskList = Vec<(TSeqPos, TSeqPos)>;

pub struct CSeqMasker {
    /// Container of the unit counts
    ustat: Box<dyn CSeqMaskerIstat>,
    window_size: u8,
    window_step: u32,
    unit_step: u8,
}

impl CSeqMasker {
    /// `m` has the thresholds that replace those of the file, or 0.
    pub fn new(lstat_name: &string, arg_window_size: u8, arg_window_step: u32, arg_unit_step: u8, m: SIstat, arg_use_ba: bool) -> Result<Self, CException> {
        let ustat = seq_masker_istat_factory::create(lstat_name, m, arg_use_ba)?;
        let window_size = if arg_window_size == 0 { ustat.unit_size().wrapping_add(4) } else { arg_window_size };
        if window_size < ustat.unit_size() {
            NCBI_THROW!(CSeqMaskerException, eValidation = "validation error", format!("window size ({window_size}) must be greater or equal to unit size ({})", ustat.unit_size()));
        }
        Ok(CSeqMasker { ustat, window_size, window_step: arg_window_step, unit_step: arg_unit_step })
    }

    /// `operator()`: masks a sequence
    pub fn mask(&self, data: &CSeqVector) -> Result<TMaskList, CException> {
        self.do_mask(data, 0, data.size())
    }

    fn do_mask(&self, data: &CSeqVector, begin: TSeqPos, stop: TSeqPos) -> Result<TMaskList, CException> {
        let mut mask = TMaskList::new();
        let cutoff_score = self.ustat.base().threshold;
        let limit = self.ustat.base().textend;
        let mut window = CSeqMaskerWindow::new(data, self.ustat.unit_size(), self.window_size, self.window_step, self.unit_step, begin, stop)?;
        let mut score = CSeqMaskerScoreMean::new(&*self.ustat, &window)?;

        let (mut start, mut end, mut cend) = (0u32, 0u32, 0u32);
        let mut booster = self.ustat.base().opt_data_.as_ref().map(CSeqMaskerCacheBoost::new);

        while window.valid() {
            let s = score.score();
            let mut adv = self.window_step;

            if s < limit {
                if end > start && window.start() > cend {
                    mask.push((start, end));
                    (start, end, cend) = (0, 0, 0);
                }
                if let Some(booster) = &mut booster {
                    adv = window.start();
                    if !booster.check(&mut window)? {
                        break;
                    }
                    adv = self.window_step.wrapping_mul(1 + window.start() - adv);
                }
            } else if s < cutoff_score {
                if end > start {
                    if window.start() > cend + 1 {
                        mask.push((start, end));
                        (start, end, cend) = (0, 0, 0);
                    } else {
                        cend = window.end();
                    }
                }
            } else {
                if end > start {
                    if window.start() > cend + 1 {
                        mask.push((start, end));
                        start = window.start();
                    }
                } else {
                    start = window.start();
                }
                end = window.end();
                cend = end;
            }

            if adv == self.window_step {
                window.next()?;
            }
            score.post_advance(adv, &window)?;
        }

        if end > start {
            mask.push((start, end));
        }
        Ok(mask)
    }
}
