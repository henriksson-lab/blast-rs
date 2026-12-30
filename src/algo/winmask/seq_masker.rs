//! algo/winmask/seq_masker: the window masker
use super::seq_masker_cache_boost::CSeqMaskerCacheBoost;
use super::seq_masker_istat::CSeqMaskerIstat;
use super::seq_masker_istat_factory::CSeqMaskerIstatFactory;
use super::seq_masker_score::CSeqMaskerScore;
use super::seq_masker_score_mean::CSeqMaskerScoreMean;
use super::seq_masker_score_mean_glob::CSeqMaskerScoreMeanGlob;
use super::seq_masker_score_min::CSeqMaskerScoreMin;
use super::seq_masker_util::bit_count;
use super::seq_masker_version::CSeqMaskerVersion;
use super::seq_masker_window::{CSeqMaskerWindow, ISeqMaskerWindow};
use super::seq_masker_window_ambig::CSeqMaskerWindowAmbig;
use super::seq_masker_window_pattern::CSeqMaskerWindowPattern;
use super::seq_masker_window_pattern_ambig::CSeqMaskerWindowPatternAmbig;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use std::cell::RefCell;
use std::rc::Rc;

const WIN_MASK_ALGO_NAME: &str = "window-masker-algorithm";
const WIN_MASK_ALGO_VER_MAJOR: i32 = 1;
const WIN_MASK_ALGO_VER_MINOR: i32 = 0;
const WIN_MASK_ALGO_VER_PATCH: i32 = 0;

/// The original's failures to allocate can't happen here.
pub struct CSeqMaskerException;
impl CSeqMaskerException {
    pub const eLstatStreamIpenFail: i32 = 0;
    pub const eLstatSyntax: i32 = 1;
    pub const eLstatParam: i32 = 2;
    pub const eScoreAllocFail: i32 = 3;
    pub const eScoreP3AllocFail: i32 = 4;
    pub const eValidation: i32 = 5;
}

/// Type representing a masked interval within a sequence: start and end
pub type TMaskedInterval = (TSeqPos, TSeqPos);
/// Type representing a list of masked intervals.
pub type TMaskList = Vec<TMaskedInterval>;

/// Represents different masking stages: a masked or unmasked piece, for the merge pass
#[derive(Clone)]
struct mitem {
    /// Start of the interval
    start: u32,
    /// End of the interval
    end: u32,
    /// Average unit score in the interval
    avg: f64,
}

/// A list in the original. Its iterators are indices here.
type TMList = Vec<mitem>;

/// How the score for the trigger is found
#[derive(Clone, Copy, PartialEq, Eq)]
enum ETrigger {
    /// Using the mean score of the window
    eTrigger_Mean = 0,
    /// Using the least score of the window
    eTrigger_Min,
}
use ETrigger::*;

pub struct CSeqMasker {
    /// Container of the unit counts
    ustat: Rc<dyn CSeqMaskerIstat>,
    /// Score function object to use for extensions
    score: RefCell<Box<dyn CSeqMaskerScore>>,
    /// Score function object to use for merging
    score_p3: Option<RefCell<Box<dyn CSeqMaskerScore>>>,
    /// Score function object to use for triggering; None if it is `score`
    trigger_score: Option<RefCell<Box<dyn CSeqMaskerScore>>>,
    /// Length of the sliding window
    window_size: u8,
    /// Window step
    window_step: u32,
    /// Unit step (distance between consequtive units within a window)
    unit_step: u8,
    /// Flag indicating whether the merge pass is needed
    merge_pass: bool,
    /// Average score that triggers merging of neighbouring masked intervals
    merge_cutoff_score: u32,
    /// Distance at which intervals are merged unconditionally
    abs_merge_cutoff_dist: u32,
    /// Distance at which intervals are merged if they satisfy the mean of scores test
    mean_merge_cutoff_dist: u32,
    /// Unit step to use for interval merging
    merge_unit_step: u8,
    trigger: ETrigger,
    /// Flag indicating the use of discontiguous units
    discontig: bool,
    /// Base pattern to form discontiguous units
    pattern: u32,
}

impl CSeqMasker {
    /// Winmasker algorithm version.
    pub fn algo_version() -> CSeqMaskerVersion {
        CSeqMaskerVersion::new(WIN_MASK_ALGO_NAME, WIN_MASK_ALGO_VER_MAJOR, WIN_MASK_ALGO_VER_MINOR, WIN_MASK_ALGO_VER_PATCH, "")
    }

    /// The last four are -1.0 by default in the original.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        lstat_name: &string,
        arg_window_size: u8,
        arg_window_step: u32,
        arg_unit_step: u8,
        arg_textend: u32,
        arg_cutoff_score: u32,
        arg_max_score: u32,
        arg_min_score: u32,
        arg_set_max_score: u32,
        arg_set_min_score: u32,
        arg_merge_pass: bool,
        arg_merge_cutoff_score: u32,
        arg_abs_merge_cutoff_dist: u32,
        arg_mean_merge_cutoff_dist: u32,
        arg_merge_unit_step: u8,
        arg_trigger: &string,
        tmin_count: u8,
        arg_discontig: bool,
        arg_pattern: u32,
        arg_use_ba: bool,
        min_pct: f64,
        extend_pct: f64,
        thres_pct: f64,
        max_pct: f64,
    ) -> Result<Self, CException> {
        let ustat = CSeqMaskerIstatFactory::create(
            lstat_name,
            arg_cutoff_score,
            arg_textend,
            arg_max_score,
            arg_set_max_score,
            arg_min_score,
            arg_set_min_score,
            arg_use_ba,
            min_pct,
            extend_pct,
            thres_pct,
            max_pct,
        )?;
        let ustat: Rc<dyn CSeqMaskerIstat> = Rc::from(ustat);
        let trigger = if arg_trigger == b"mean" { eTrigger_Mean } else { eTrigger_Min };

        let mut window_size = arg_window_size;
        if window_size == 0 {
            window_size = ustat.unit_size().wrapping_add(4);
        }
        if window_size < ustat.unit_size() {
            NCBI_THROW!(
                CSeqMaskerException,
                eValidation = "validation error",
                format!("window size ({window_size}) must be greater or equal to unit size ({})", ustat.unit_size())
            );
        }

        let score = Box::new(CSeqMaskerScoreMean::new(ustat.clone()));
        let trigger_score = (trigger == eTrigger_Min).then(|| RefCell::new(Box::new(CSeqMaskerScoreMin::new(ustat.clone(), tmin_count)) as Box<dyn CSeqMaskerScore>));
        let score_p3 = arg_merge_pass.then(|| RefCell::new(Box::new(CSeqMaskerScoreMeanGlob::new(ustat.clone())) as Box<dyn CSeqMaskerScore>));

        Ok(CSeqMasker {
            ustat,
            score: RefCell::new(score),
            score_p3,
            trigger_score,
            window_size,
            window_step: arg_window_step,
            unit_step: arg_unit_step,
            merge_pass: arg_merge_pass,
            merge_cutoff_score: arg_merge_cutoff_score,
            abs_merge_cutoff_dist: arg_abs_merge_cutoff_dist,
            mean_merge_cutoff_dist: arg_mean_merge_cutoff_dist,
            merge_unit_step: arg_merge_unit_step,
            trigger,
            discontig: arg_discontig,
            pattern: arg_pattern,
        })
    }

    /// `operator()`: masks a sequence
    pub fn mask(&self, data: &CSeqVector) -> Result<TMaskList, CException> {
        self.do_mask(data, 0, data.size())
    }

    fn do_mask(&self, data: &CSeqVector, begin: TSeqPos, stop: TSeqPos) -> Result<TMaskList, CException> {
        let mut mask = TMaskList::new();
        let cutoff_score = self.ustat.base().get_threshold();
        let textend = self.ustat.base().get_textend();
        let nbits = if self.discontig { bit_count(self.pattern, 1) } else { 0 };
        let unit_size = self.ustat.unit_size() as u32 + nbits as u32;
        let mut window_ptr: Box<dyn ISeqMaskerWindow> = if self.discontig {
            Box::new(CSeqMaskerWindowPattern::new(data, unit_size as u8, self.window_size, self.window_step, self.pattern, self.unit_step, 0, 0)?)
        } else {
            Box::new(CSeqMaskerWindow::new(data, unit_size as u8, self.window_size, self.window_step, self.unit_step, begin, stop)?)
        };
        let window = &mut *window_ptr;
        let score = &mut **self.score.borrow_mut();
        let mut trigger_score = self.trigger_score.as_ref().map(|s| s.borrow_mut());
        score.init(window.base())?;
        if self.trigger == eTrigger_Min
            && let Some(trigger_score) = &mut trigger_score
        {
            trigger_score.init(window.base())?;
        }

        let (mut start, mut end, mut cend) = (0u32, 0u32, 0u32);
        let limit = textend;
        let od = self.ustat.base().get_optimization_data();

        let mut booster = CSeqMaskerCacheBoost::new(window.base(), od);

        while window.base().valid() {
            let ts = match &mut trigger_score {
                Some(trigger_score) => trigger_score.score(window.base())?,
                None => score.score(window.base())?,
            };
            let s = score.score(window.base())?;
            let mut adv = self.window_step;

            if s < limit {
                if end > start && window.base().start() > cend {
                    mask.push((start, end));
                    (start, end, cend) = (0, 0, 0);
                }

                if od.is_some() {
                    adv = window.base().start();

                    if !booster.check(window)? {
                        break;
                    }

                    adv = self.window_step.wrapping_mul(window.base().start().wrapping_add(1).wrapping_sub(adv));
                }
            } else if ts < cutoff_score {
                if end > start {
                    if window.base().start() > cend + 1 {
                        mask.push((start, end));
                        (start, end, cend) = (0, 0, 0);
                    } else {
                        cend = window.base().end();
                    }
                }
            } else {
                if end > start {
                    if window.base().start() > cend + 1 {
                        mask.push((start, end));
                        start = window.base().start();
                    }
                } else {
                    start = window.base().start();
                }

                end = window.base().end();
                cend = end;
            }

            if adv == self.window_step {
                window.next()?;
            }

            score.post_advance(adv, window.base())?;
        }

        if end > start {
            mask.push((start, end));
        }

        drop(window_ptr);

        if self.merge_pass {
            let nbits = if self.discontig { bit_count(self.pattern, 1) } else { 0 };
            let unit_size = self.ustat.unit_size() as u32 + nbits as u32;

            if mask.len() < 2 {
                return Ok(mask);
            }

            let mut masked = TMList::new();
            let mut unmasked = TMList::new();
            for i in 0..mask.len() - 1 {
                masked.push(self.new_mitem(mask[i].0, mask[i].1, unit_size as u8, data)?);
                let nstart = mask[i].1.wrapping_sub(unit_size).wrapping_add(2);
                unmasked.push(self.new_mitem(nstart, mask[i + 1].0.wrapping_add(unit_size).wrapping_sub(2), unit_size as u8, data)?);
            }
            let last = mask[mask.len() - 1];
            masked.push(self.new_mitem(last.0, last.1, unit_size as u8, data)?);

            let mut count = 0i32;
            // k is the one before ii, and l the one behind it
            let mut ii = 0usize;
            let mut j = 0usize;

            while ii != masked.len() {
                let mut k = ii.wrapping_sub(1);
                let l = ii + 1;
                let ldist = if ii != 0 { masked[ii].start.wrapping_sub(masked[k].end).wrapping_sub(1) } else { 0 };
                let tmpend = masked.len() - 1;
                let rdist = if ii != tmpend { masked[l].start.wrapping_sub(masked[ii].end).wrapping_sub(1) } else { 0 };
                let (mut lavg, mut ravg) = (0.0, 0.0);
                let mut can_go_left = count != 0 && ldist != 0 && ldist <= self.mean_merge_cutoff_dist;
                let mut can_go_right = rdist != 0 && rdist <= self.mean_merge_cutoff_dist;

                if can_go_left {
                    let tmp = j - 1;
                    lavg = self.merge_avg(&masked, k, &unmasked[tmp], unit_size);
                    can_go_left = can_go_left && lavg >= self.merge_cutoff_score as f64;
                }

                if can_go_right {
                    ravg = self.merge_avg(&masked, ii, &unmasked[j], unit_size);
                    can_go_right = can_go_right && ravg >= self.merge_cutoff_score as f64;
                }

                if can_go_right {
                    if can_go_left {
                        if ravg >= lavg {
                            count += 1;
                            ii += 1;
                            j += 1;
                        } else {
                            // count must be greater than 0.
                            count -= 1;
                            j -= 1;
                            masked[k].avg = self.merge_avg(&masked, k, &unmasked[j], unit_size);
                            self.merge(&mut masked, k, &mut unmasked, j);

                            if count != 0 {
                                k -= 1;
                                ii = k;
                                j -= 1;
                                count -= 1;
                            } else {
                                ii = k;
                            }
                        }
                    } else {
                        count += 1;
                        ii += 1;
                        j += 1;
                    }
                } else if can_go_left {
                    count -= 1;
                    j -= 1;
                    masked[k].avg = self.merge_avg(&masked, k, &unmasked[j], unit_size);
                    self.merge(&mut masked, k, &mut unmasked, j);

                    if count != 0 {
                        k -= 1;
                        ii = k;
                        j -= 1;
                        count -= 1;
                    } else {
                        ii = k;
                    }
                } else {
                    ii += 1;
                    j += 1;
                    count = 0;
                }
            }

            let mut k = 0usize;
            let mut ii = 1usize;
            let mut j = 0usize;
            while ii != masked.len() {
                if masked[k].end.wrapping_add(self.abs_merge_cutoff_dist) >= masked[ii].start {
                    masked[k].avg = self.merge_avg(&masked, k, &unmasked[j], unit_size);
                    self.merge(&mut masked, k, &mut unmasked, j);
                    ii = k;
                    ii += 1;
                    if ii == masked.len() {
                        break;
                    }
                }
                k = ii;
                ii += 1;
                j += 1;
            }

            mask.clear();
            for iii in &masked {
                mask.push((iii.start, iii.end));
            }
        }

        Ok(mask)
    }

    /// The average score of two masked pieces and the one between them
    fn merge_avg(&self, m: &TMList, mut mi: usize, umi: &mitem, unit_size: u32) -> f64 {
        let step = self.merge_unit_step as u32;
        let tmp = &m[mi];
        mi += 1;
        let mi = &m[mi];
        let n = |end: u32, start: u32| end.wrapping_sub(start).wrapping_sub(unit_size).wrapping_add(2) / step;
        let n1 = n(tmp.end, tmp.start);
        let n2 = n(umi.end, umi.start);
        let n3 = n(mi.end, mi.start);
        let N = n(mi.end, tmp.start);
        let (a1, a2, a3) = (tmp.avg, umi.avg, mi.avg);
        (a1 * n1 as f64 + a2 * n2 as f64 + a3 * n3 as f64) / N as f64
    }

    /// Joins a masked piece with the next one. `umi`, the piece between them, is removed.
    fn merge(&self, m: &mut TMList, mi: usize, um: &mut TMList, umi: usize) {
        let tmp = mi;
        let mi = mi + 1;
        m[tmp].end = m[mi].end;
        m.remove(mi);
        um.remove(umi);
    }

    /// The constructor of `mitem`, which also finds the average score
    fn new_mitem(&self, arg_start: u32, arg_end: u32, unit_size: u8, data: &CSeqVector) -> Result<mitem, CException> {
        let mut r = mitem { start: arg_start, end: arg_end, avg: 0.0 };
        let window_size = self.window_size;
        let ambig_unit = self.ustat.base().ambig_unit();
        let mut score = self.score_p3.as_ref().expect("made for the merge pass").borrow_mut();
        let mut window: Box<dyn ISeqMaskerWindow> = if self.discontig {
            Box::new(CSeqMaskerWindowPatternAmbig::new(data, unit_size, window_size, self.merge_unit_step as u32, self.pattern, ambig_unit, r.start, self.merge_unit_step)?)
        } else {
            Box::new(CSeqMaskerWindowAmbig::new(data, unit_size, window_size, self.merge_unit_step as u32, ambig_unit, r.start, self.merge_unit_step)?)
        };

        score.init(window.base())?;
        let step = window.base().step();
        while window.base().end() < r.end {
            score.pre_advance(step, window.base())?;
            window.next()?;
            score.post_advance(step, window.base())?;
        }

        r.avg = score.score(window.base())? as f64;
        Ok(r)
    }

    /// Merge `src` mask info into `dest`.
    pub fn merge_mask_info(dest: &mut TMaskList, src: &TMaskList) {
        if src.is_empty() {
            return;
        }

        let (mut si, send) = (0, src.len());
        let (mut di, dend) = (0, dest.len());
        let mut res = TMaskList::new();
        let mut seg;
        let mut next_seg;
        if di != dend && dest[di].0 < src[si].0 {
            seg = dest[di];
            di += 1;
        } else {
            seg = src[si];
            si += 1;
        }

        loop {
            if si != send {
                if di != dend {
                    if src[si].0 < dest[di].0 {
                        next_seg = src[si];
                        si += 1;
                    } else {
                        next_seg = dest[di];
                        di += 1;
                    }
                } else {
                    next_seg = src[si];
                    si += 1;
                }
            } else if di != dend {
                next_seg = dest[di];
                di += 1;
            } else {
                break;
            }

            if seg.1.wrapping_add(1) < next_seg.0 {
                res.push(seg);
                seg = next_seg;
            } else if seg.1 < next_seg.1 {
                seg.1 = next_seg.1;
            }
        }
        res.push(seg);
        *dest = res;
    }
}
