//! algo/dustmask/symdust: the symmetric DUST algorithm, which finds low complexity in nucleotide sequences.
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use ncbi_toolkit::objmgr::seq_vector_ci::CSeqVector_CI;
use ncbi_toolkit::util::random_gen::CRandom;
use std::collections::VecDeque;

/// Function object converting iupac to ncbi2na. An N becomes a random base.
struct CIupac2Ncbi2na_converter {
    m_Random: CRandom,
}

impl CIupac2Ncbi2na_converter {
    #[inline]
    fn convert(&mut self, r: u8) -> u8 {
        match r {
            67 => 1,
            71 => 2,
            84 => 3,
            78 => (self.m_Random.get_rand() & 0x3) as u8,
            _ => 0,
        }
    }
}

type size_type = TSeqPos;
/// Type representing an interval of masked positions
pub type TMaskedInterval = (size_type, size_type);
/// A type representing the list of masked intervals
pub type TMaskList = Vec<TMaskedInterval>;

/// Default value of score threshold
pub const DEFAULT_LEVEL: u32 = 20;
/// Default window size
pub const DEFAULT_WINDOW: u32 = 64;
/// Default value of the longest distance between consequtive masked intervals at which they should be merged
pub const DEFAULT_LINKER: u32 = 1;

/// Structure representing information about perfect intervals
struct perfect {
    /// The actual interval
    bounds_: TMaskedInterval,
    /// The score of the interval
    score_: u32,
    /// The length of the interval
    len_: size_type,
}

/// List of perfect intervals within current window, the leftmost last
type perfect_list_type = VecDeque<perfect>;
type thres_table_type = Vec<u32>;
type triplet_type = u8;

/// Selects the significant bits in triplet_type.
const TRIPLET_MASK: triplet_type = 0x3F;

type counts_type = [u8; 64];

#[inline]
fn add_triplet_info(r: &mut u32, c: &mut counts_type, t: triplet_type) {
    *r = r.wrapping_add(c[t as usize] as u32);
    c[t as usize] = c[t as usize].wrapping_add(1);
}

#[inline]
fn rem_triplet_info(r: &mut u32, c: &mut counts_type, t: triplet_type) {
    c[t as usize] = c[t as usize].wrapping_sub(1);
    *r = r.wrapping_sub(c[t as usize] as u32);
}

/// Internal class representing the set of triplets in a window. The list of perfect intervals `P` and
/// the thresholds are parameters of its methods.
struct triplets {
    /// The triplet list; the last triplet is in front
    triplet_list_: VecDeque<triplet_type>,
    /// Position of the first triplet in the window
    start_: size_type,
    /// Position of the last triplet in the window
    stop_: size_type,
    /// Maximum window size
    max_size_: size_type,
    /// max triplet multiplicity that guarantees that the window score is not above the threshold
    low_k_: u8,
    /// position of the start of the window suffix corresponding to low_k_
    L: u32,
    /// triplet counts for the whole window and for the window suffix
    c_w: counts_type,
    c_v: counts_type,
    /// running scores of the window and of its suffix
    r_w: u32,
    r_v: u32,
    /// number of different triplet values
    num_diff: u32,
}

impl triplets {
    fn new(window: size_type, low_k: u8) -> Self {
        triplets {
            triplet_list_: VecDeque::with_capacity(window as usize),
            start_: 0,
            stop_: 0,
            max_size_: window - 2,
            low_k_: low_k,
            L: 0,
            c_w: [0; 64],
            c_v: [0; 64],
            r_w: 0,
            r_v: 0,
            num_diff: 0,
        }
    }

    /// Shift the window one base to the right using triplet value t, for windows with one repeated triplet
    fn shift_high(&mut self, t: triplet_type, P: &mut perfect_list_type) -> bool {
        let s = self.triplet_list_.pop_back().unwrap();
        rem_triplet_info(&mut self.r_w, &mut self.c_w, s);
        if self.c_w[s as usize] == 0 {
            self.num_diff -= 1;
        }
        self.start_ += 1;

        self.triplet_list_.push_front(t);
        if self.c_w[t as usize] == 0 {
            self.num_diff += 1;
        }
        add_triplet_info(&mut self.r_w, &mut self.c_w, t);
        self.stop_ += 1;

        if self.num_diff <= 1 {
            P.push_front(perfect { bounds_: (self.start_, self.stop_ + 1), score_: 0, len_: 0 });
            false
        } else {
            true
        }
    }

    /// Shift the window one base to the right using triplet value t. False if the window is all one triplet
    fn shift_window(&mut self, t: triplet_type, P: &mut perfect_list_type) -> bool {
        // shift the left end of the window, if necessary
        if self.triplet_list_.len() >= self.max_size_ as usize {
            if self.num_diff <= 1 {
                return self.shift_high(t, P);
            }

            let s = self.triplet_list_.pop_back().unwrap();
            rem_triplet_info(&mut self.r_w, &mut self.c_w, s);
            if self.c_w[s as usize] == 0 {
                self.num_diff -= 1;
            }

            if self.L == self.start_ {
                self.L += 1;
                rem_triplet_info(&mut self.r_v, &mut self.c_v, s);
            }

            self.start_ += 1;
        }

        self.triplet_list_.push_front(t);
        if self.c_w[t as usize] == 0 {
            self.num_diff += 1;
        }
        add_triplet_info(&mut self.r_w, &mut self.c_w, t);
        add_triplet_info(&mut self.r_v, &mut self.c_v, t);

        if self.c_v[t as usize] > self.low_k_ {
            let mut off = (self.triplet_list_.len() as u32).wrapping_sub(self.L - self.start_).wrapping_sub(1);
            loop {
                let s = self.triplet_list_[off as usize];
                rem_triplet_info(&mut self.r_v, &mut self.c_v, s);
                self.L += 1;
                off = off.wrapping_sub(1);
                if s == t {
                    break;
                }
            }
        }

        self.stop_ += 1;

        if self.triplet_list_.len() >= self.max_size_ as usize && self.num_diff <= 1 {
            P.clear();
            P.push_front(perfect { bounds_: (self.start_, self.stop_ + 1), score_: 0, len_: 0 });
            false
        } else {
            true
        }
    }

    /// Checks if the current window needs processing: if its suffix is not all of it, and it scores enough
    #[inline]
    fn needs_processing(&self, thresholds_: &thres_table_type) -> bool {
        let count = self.stop_ - self.L;
        (count as usize) < self.triplet_list_.len() && 10u32.wrapping_mul(self.r_w) > thresholds_[count as usize]
    }

    /// Consider all the window suffixes for being a perfect interval
    #[inline]
    fn find_perfect(&self, P: &mut perfect_list_type, thresholds_: &thres_table_type) {
        let mut count = self.stop_ - self.L; // count is the suffix length

        // we need a local copy of triplet counts and of the partial sum
        let mut counts = self.c_v;
        let mut score = self.r_v;

        let mut perfect_iter = 0;
        let mut max_perfect_score = 0u32;
        let mut max_len: size_type = 0;
        let mut pos = self.L.wrapping_sub(1); // skipping the suffix

        #[allow(clippy::explicit_counter_loop)] // the start is used before the loop
        for &it in self.triplet_list_.range(count as usize..) {
            let cnt = counts[it as usize];
            add_triplet_info(&mut score, &mut counts, it);

            if cnt > 0 && score.wrapping_mul(10) > thresholds_[count as usize] {
                // found the candidate for the perfect interval;
                // get the max score for the existing perfect intervals within current suffix
                while perfect_iter < P.len() && pos <= P[perfect_iter].bounds_.0 {
                    let p = &P[perfect_iter];
                    if max_perfect_score == 0 || max_len.wrapping_mul(p.score_) > max_perfect_score.wrapping_mul(p.len_) {
                        max_perfect_score = p.score_;
                        max_len = p.len_;
                    }
                    perfect_iter += 1;
                }

                // check if the current suffix score is at least as large
                if max_perfect_score == 0 || score.wrapping_mul(max_len) >= max_perfect_score.wrapping_mul(count) {
                    max_perfect_score = score;
                    max_len = count;
                    P.insert(perfect_iter, perfect { bounds_: (pos, self.stop_ + 1), score_: max_perfect_score, len_: count });
                }
            }
            count += 1;
            pos = pos.wrapping_sub(1);
        }
    }
}

/// Looks for the masked regions of a sequence
pub struct CSymDustMasker {
    /// Score threshold
    level_: u32,
    /// Max window size
    window_: size_type,
    /// Max distance at which to merge consequtive masked intervals
    linker_: size_type,
    /// max triplet multiplicity guaranteeing not to exceed score threshold
    low_k_: u8,
    /// thresholds for the scores, by length
    thresholds_: thres_table_type,
    /// iupac to ncbi2na converter object
    converter_: CIupac2Ncbi2na_converter,
}

impl CSymDustMasker {
    pub fn new(level: u32, window: size_type, linker: size_type) -> Self {
        let level_ = if (2..=64).contains(&level) { level } else { DEFAULT_LEVEL };
        let window_ = if (8..=64).contains(&window) { window } else { DEFAULT_WINDOW };
        let linker_ = if (1..=32).contains(&linker) { linker } else { DEFAULT_LINKER };
        let mut thresholds_ = Vec::with_capacity(window_ as usize - 2);
        thresholds_.push(1);
        thresholds_.extend((1..window_ - 2).map(|i| i * level_));
        CSymDustMasker { level_, window_, linker_, low_k_: (level_ / 5) as u8, thresholds_, converter_: CIupac2Ncbi2na_converter { m_Random: CRandom::new() } }
    }

    /// Merge perfect intervals into the result list
    #[inline]
    fn save_masked_regions(&self, res: &mut TMaskList, P: &mut perfect_list_type, wstart: size_type, start: size_type) {
        let Some(last) = P.back() else {
            return;
        };
        let b = last.bounds_;
        if b.0 < wstart {
            let b1 = (b.0 + start, b.1 + start);
            match res.last_mut() {
                Some(last) if last.1 + self.linker_ >= b1.0 => last.1 = last.1.max(b1.1),
                _ => res.push(b1),
            }
            while P.back().is_some_and(|p| p.bounds_.0 < wstart) {
                P.pop_back();
            }
        }
    }

    /// Mask a part of the sequence, from `start` to `stop` inclusive
    pub fn mask_range(&mut self, seq: &CSeqVector, mut start: size_type, mut stop: size_type) -> Result<TMaskList, CException> {
        let mut res = TMaskList::new();

        if seq.empty() {
            return Ok(res);
        }
        if stop >= seq.size() {
            stop = seq.size() - 1;
        }
        if start > stop {
            start = stop;
        }

        // there must be at least one triplet
        while stop > 2 + start {
            // initializations
            let mut P = perfect_list_type::new();
            let mut w = triplets::new(self.window_, self.low_k_);
            let mut it = CSeqVector_CI::new(seq, start)?;
            let c1 = it.get()?;
            it.next()?;
            let c2 = it.get()?;
            let c1 = self.converter_.convert(c1);
            let mut t: triplet_type = (c1 << 2).wrapping_add(self.converter_.convert(c2));

            it.set_pos(start + w.stop_ + 2)?;
            let mut done = false;
            while !done && it.get_pos() <= stop {
                self.save_masked_regions(&mut res, &mut P, w.start_, start);

                // shift the window
                t = ((t << 2) & TRIPLET_MASK).wrapping_add(self.converter_.convert(it.get()?) & 0x3);
                it.next()?;

                if w.shift_window(t, &mut P) {
                    if w.needs_processing(&self.thresholds_) {
                        w.find_perfect(&mut P, &self.thresholds_);
                    }
                } else {
                    while it.get_pos() <= stop {
                        self.save_masked_regions(&mut res, &mut P, w.start_, start);
                        t = ((t << 2) & TRIPLET_MASK).wrapping_add(self.converter_.convert(it.get()?) & 0x3);

                        if w.shift_window(t, &mut P) {
                            done = true;
                            break;
                        }
                        it.next()?;
                    }
                }
            }

            // append the rest of the perfect intervals to the result
            let mut wstart = w.start_;
            while !P.is_empty() {
                self.save_masked_regions(&mut res, &mut P, wstart, start);
                wstart += 1;
            }

            if w.start_ > 0 {
                start += w.start_;
            } else {
                break;
            }
        }
        Ok(res)
    }

    /// `operator()`: mask a sequence
    pub fn mask(&mut self, seq: &CSeqVector) -> Result<TMaskList, CException> {
        self.mask_range(seq, 0, seq.size().wrapping_sub(1))
    }

    /// Mask a sequence and return result as a sequence of CSeq_loc objects.
    pub fn get_masked_locs(&mut self, seq_id: &CSeq_id, seq: &CSeqVector) -> Result<Vec<CSeq_loc>, CException> {
        Ok(self.mask(seq)?.iter().map(|it| CSeq_loc::from_interval(seq_id, it.0, it.1, eNa_strand_unknown)).collect())
    }

    /// Mask a sequence and return result as a CPacked_seqint instance.
    pub fn get_masked_ints(&mut self, seq_id: &CSeq_id, seq: &CSeqVector) -> Result<CPacked_seqint, CException> {
        let mut result = CPacked_seqint::default();
        for it in self.mask(seq)? {
            result.add_interval(seq_id, it.0, it.1, eNa_strand_unknown);
        }
        Ok(result)
    }

    pub fn level(&self) -> u32 {
        self.level_
    }
}
