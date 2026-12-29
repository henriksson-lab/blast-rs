//! algo/winmask/seq_masker_score_mean, with its base class seq_masker_score: the average score of a window's units
use super::seq_masker_istat::CSeqMaskerIstat;
use super::seq_masker_window::CSeqMaskerWindow;
use crate::corelib::ncbiexpt::CException;

/// The window is a parameter of the methods instead of a member.
pub struct CSeqMaskerScoreMean<'a> {
    ustat: &'a dyn CSeqMaskerIstat,
    /// sum of the unit scores
    sum: u32,
    /// start of the last window
    start: u32,
    /// number of units in a window
    num: u32,
    /// scores of all units, a ring
    scores: Vec<u32>,
    scores_start: usize,
}

impl<'a> CSeqMaskerScoreMean<'a> {
    /// The constructor and `SetWindow`
    pub fn new(ustat: &'a dyn CSeqMaskerIstat, window: &CSeqMaskerWindow) -> Result<Self, CException> {
        let num = window.num_units() as u32;
        let mut r = CSeqMaskerScoreMean { ustat, sum: 0, start: window.start(), num, scores: vec![0; num as usize], scores_start: 0 };
        r.fill_scores(window)?;
        Ok(r)
    }

    /// `operator()`
    #[inline]
    pub fn score(&self) -> u32 {
        self.sum / self.num
    }

    /// Window advancement notification
    pub fn post_advance(&mut self, step: u32, window: &CSeqMaskerWindow) -> Result<(), CException> {
        if step == 1 && window.unit_step() == 1 && window.start().wrapping_sub(self.start) == 1 {
            self.sum = self.sum.wrapping_sub(self.scores[self.scores_start]);
            let score = self.ustat.at(window.at((self.num - 1) as u8))?;
            self.scores[self.scores_start] = score;
            self.sum = self.sum.wrapping_add(score);
            self.scores_start = if self.scores_start as u32 == self.num - 1 { 0 } else { self.scores_start + 1 };
            self.start = window.start();
            Ok(())
        } else {
            self.fill_scores(window)
        }
    }

    fn fill_scores(&mut self, window: &CSeqMaskerWindow) -> Result<(), CException> {
        self.sum = 0;
        self.scores_start = 0;
        for i in 0..self.num as usize {
            self.scores[i] = self.ustat.at(window.at(i as u8))?;
            self.sum = self.sum.wrapping_add(self.scores[i]);
        }
        self.start = window.start();
        Ok(())
    }
}
