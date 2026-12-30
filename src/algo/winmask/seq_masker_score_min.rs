//! algo/winmask/seq_masker_score_min: the score that at least `count` units of the window have
use super::seq_masker_istat::CSeqMaskerIstat;
use super::seq_masker_score::CSeqMaskerScore;
use super::seq_masker_window::CSeqMaskerWindow;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use std::rc::Rc;

pub struct CSeqMaskerScoreMin {
    ustat: Rc<dyn CSeqMaskerIstat>,
    /// how many units must have at least the score; 0 for all
    count: u8,
}

impl CSeqMaskerScoreMin {
    /// `cnt` is 0 by default in the original.
    pub fn new(ustat: Rc<dyn CSeqMaskerIstat>, cnt: u8) -> Self {
        CSeqMaskerScoreMin { ustat, count: cnt }
    }
}

impl CSeqMaskerScore for CSeqMaskerScoreMin {
    fn score(&mut self, window: &CSeqMaskerWindow) -> Result<u32, CException> {
        // the lowest scores, in ascending order
        let mut stats: Vec<u32> = Vec::new();
        let num = window.num_units() as u32;

        for i in 0..num {
            let result = self.ustat.at(window.at(i as u8))?;
            let mut j = 0;
            while j != stats.len() && result > stats[j] {
                j += 1;
            }
            stats.insert(j, result);

            if stats.len() as u32 > num - self.count as u32 + 1 {
                stats.pop();
            }
        }
        Ok(*stats.last().expect("a window has units"))
    }

    fn pre_advance(&mut self, _step: u32, _window: &CSeqMaskerWindow) -> Result<(), CException> {
        Ok(())
    }

    fn post_advance(&mut self, _step: u32, _window: &CSeqMaskerWindow) -> Result<(), CException> {
        Ok(())
    }

    fn init(&mut self, window: &CSeqMaskerWindow) -> Result<(), CException> {
        if self.count == 0 || self.count > window.num_units() {
            self.count = window.num_units();
        }
        Ok(())
    }
}
