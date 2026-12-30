//! algo/winmask/seq_masker_score_mean: the average score of a window's units
use super::seq_masker_istat::CSeqMaskerIstat;
use super::seq_masker_score::CSeqMaskerScore;
use super::seq_masker_window::CSeqMaskerWindow;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use std::rc::Rc;

pub struct CSeqMaskerScoreMean {
    ustat: Rc<dyn CSeqMaskerIstat>,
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

impl CSeqMaskerScoreMean {
    pub fn new(ustat: Rc<dyn CSeqMaskerIstat>) -> Self {
        CSeqMaskerScoreMean { ustat, sum: 0, start: 0, num: 0, scores: vec![], scores_start: 0 }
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

impl CSeqMaskerScore for CSeqMaskerScoreMean {
    #[inline]
    fn score(&mut self, _window: &CSeqMaskerWindow) -> Result<u32, CException> {
        Ok(self.sum / self.num)
    }

    fn pre_advance(&mut self, step: u32, window: &CSeqMaskerWindow) -> Result<(), CException> {
        if step == 1 && window.unit_step() == 1 {
            self.start = window.start();
            self.sum = self.sum.wrapping_sub(self.scores[self.scores_start]);
        }
        Ok(())
    }

    fn post_advance(&mut self, step: u32, window: &CSeqMaskerWindow) -> Result<(), CException> {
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

    fn init(&mut self, window: &CSeqMaskerWindow) -> Result<(), CException> {
        self.start = window.start();
        self.num = window.num_units() as u32;
        self.scores.resize(self.num as usize, 0);
        self.fill_scores(window)
    }
}
