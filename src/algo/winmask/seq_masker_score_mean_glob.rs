//! algo/winmask/seq_masker_score_mean_glob: the average score of all units from the start of the first window to the end of
//! the last
use super::seq_masker_istat::CSeqMaskerIstat;
use super::seq_masker_score::CSeqMaskerScore;
use super::seq_masker_window::CSeqMaskerWindow;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use std::rc::Rc;

pub struct CSeqMaskerScoreMeanGlob {
    ustat: Rc<dyn CSeqMaskerIstat>,
    /// number of units so far
    num: u32,
    /// running average
    avg: f64,
}

impl CSeqMaskerScoreMeanGlob {
    pub fn new(arg_ustat: Rc<dyn CSeqMaskerIstat>) -> Self {
        CSeqMaskerScoreMeanGlob { ustat: arg_ustat, num: 0, avg: 0.0 }
    }

    fn update(&mut self, unit: u32) -> Result<(), CException> {
        self.num = self.num.wrapping_add(1);
        self.avg += (self.ustat.at(unit)? as f64 - self.avg) / self.num as f64;
        Ok(())
    }
}

impl CSeqMaskerScore for CSeqMaskerScoreMeanGlob {
    fn score(&mut self, _window: &CSeqMaskerWindow) -> Result<u32, CException> {
        Ok(self.avg as u32)
    }

    fn pre_advance(&mut self, _step: u32, _window: &CSeqMaskerWindow) -> Result<(), CException> {
        Ok(())
    }

    fn post_advance(&mut self, mut step: u32, window: &CSeqMaskerWindow) -> Result<(), CException> {
        if !step.is_multiple_of(window.unit_step() as u32) {
            ncbi_toolkit::corelib::ncbiexpt::exit(1);
        }

        step /= window.unit_step() as u32;
        let num_units = window.num_units() as u32;
        let mut n = if step >= num_units { num_units } else { step };
        n = num_units - n;

        for _i in n..num_units {
            // the original takes the unit `n` each time
            self.update(window.at(n as u8))?;
        }
        Ok(())
    }

    fn init(&mut self, window: &CSeqMaskerWindow) -> Result<(), CException> {
        self.avg = 0.0;
        self.num = window.num_units() as u32;

        for i in 0..self.num {
            self.avg += self.ustat.at(window.at(i as u8))? as f64;
        }

        self.avg /= self.num as f64;
        Ok(())
    }
}
