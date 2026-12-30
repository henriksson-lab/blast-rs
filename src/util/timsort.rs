//! Port of include/util/timsort.hpp
//!
//! As the original, this gives a definite order even with a comparison function that isn't consistent; the features of an
//! annotation are sorted with such a function. Elements are copied and not moved, so sort indexes instead of large objects.
//
// The original's notice:
//
// C++ implementation of timsort
//
// ported from Python's and OpenJDK's:
// - http://svn.python.org/projects/python/trunk/Objects/listobject.c
// - http://cr.openjdk.java.net/~martin/webrevs/openjdk7/timsort/raw_files/new/src/share/classes/java/util/TimSort.java
//
// Copyright (c) 2011 Fuji, Goro (gfx) <gfuji@cpan.org>.
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to
// deal in the Software without restriction, including without limitation the
// rights to use, copy, modify, merge, publish, distribute, sublicense, and/or
// sell copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
// FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS
// IN THE SOFTWARE.

const MIN_MERGE: usize = 32;
const MIN_GALLOP: usize = 7;

#[derive(Clone, Copy)]
struct run {
    base: usize,
    len: usize,
}

/// `TimSort`
struct TimSort<'a, T, F> {
    /// what is sorted
    v: &'a mut [T],
    comp_: F,
    minGallop_: i32,
    tmp_: Vec<T>, // temp storage for merges
    pending_: Vec<run>,
}

/// Same as `std::stable_sort(first, last, c)`
pub fn timsort<T: Copy>(v: &mut [T], compare: impl FnMut(&T, &T) -> bool) {
    TimSort { v, comp_: compare, minGallop_: MIN_GALLOP as i32, tmp_: Vec::new(), pending_: Vec::new() }.sort();
}

/// `std::upper_bound`: from `first`, `len` elements
fn upper_bound<T>(v: &[T], mut first: usize, mut len: usize, key: &T, less: &mut impl FnMut(&T, &T) -> bool) -> usize {
    while len > 0 {
        let half = len / 2;
        if less(key, &v[first + half]) {
            len = half;
        } else {
            first += half + 1;
            len -= half + 1;
        }
    }
    first
}

/// `std::lower_bound`
fn lower_bound<T>(v: &[T], mut first: usize, mut len: usize, key: &T, less: &mut impl FnMut(&T, &T) -> bool) -> usize {
    while len > 0 {
        let half = len / 2;
        if less(&v[first + half], key) {
            first += half + 1;
            len -= half + 1;
        } else {
            len = half;
        }
    }
    first
}

/// Position in `base` before the elements equal to `key`
fn gallop_left<T>(key: &T, base: &[T], hint: usize, less: &mut impl FnMut(&T, &T) -> bool) -> usize {
    let len = base.len() as isize;
    let hint = hint as isize;
    assert!(len > 0 && hint < len);

    let mut lastOfs = 0isize;
    let mut ofs = 1isize;
    let at = |i: isize| &base[i as usize];

    // `gt`
    let mut gt = |x: &T, y: &T| !less(x, y) && less(y, x);
    if gt(key, at(hint)) {
        let maxOfs = len - hint;
        while ofs < maxOfs && gt(key, at(hint + ofs)) {
            lastOfs = ofs;
            ofs = (ofs << 1) + 1;
        }
        ofs = ofs.min(maxOfs);
        lastOfs += hint;
        ofs += hint;
    } else {
        let mut le = |x: &T, y: &T| less(x, y) || !less(y, x);
        let maxOfs = hint + 1;
        while ofs < maxOfs && le(key, at(hint - ofs)) {
            lastOfs = ofs;
            ofs = (ofs << 1) + 1;
        }
        ofs = ofs.min(maxOfs);
        let tmp = lastOfs;
        lastOfs = hint - ofs;
        ofs = hint - tmp;
    }
    assert!(-1 <= lastOfs && lastOfs < ofs && ofs <= len);
    lower_bound(base, (lastOfs + 1) as usize, (ofs - lastOfs - 1) as usize, key, less)
}

/// Position in `base` after the elements equal to `key`
fn gallop_right<T>(key: &T, base: &[T], hint: usize, less: &mut impl FnMut(&T, &T) -> bool) -> usize {
    let len = base.len() as isize;
    let hint = hint as isize;
    assert!(len > 0 && hint < len);

    let mut ofs = 1isize;
    let mut lastOfs = 0isize;
    let at = |i: isize| &base[i as usize];

    if less(key, at(hint)) {
        let maxOfs = hint + 1;
        while ofs < maxOfs && less(key, at(hint - ofs)) {
            lastOfs = ofs;
            ofs = (ofs << 1) + 1;
        }
        ofs = ofs.min(maxOfs);
        let tmp = lastOfs;
        lastOfs = hint - ofs;
        ofs = hint - tmp;
    } else {
        let maxOfs = len - hint;
        // `ge`
        while ofs < maxOfs && !less(key, at(hint + ofs)) {
            lastOfs = ofs;
            ofs = (ofs << 1) + 1;
        }
        ofs = ofs.min(maxOfs);
        lastOfs += hint;
        ofs += hint;
    }
    assert!(-1 <= lastOfs && lastOfs < ofs && ofs <= len);
    upper_bound(base, (lastOfs + 1) as usize, (ofs - lastOfs - 1) as usize, key, less)
}

impl<T: Copy, F: FnMut(&T, &T) -> bool> TimSort<'_, T, F> {
    fn sort(&mut self) {
        let hi = self.v.len();
        let mut nRemaining = hi;
        if nRemaining < 2 {
            return; // nothing to do
        }

        if nRemaining < MIN_MERGE {
            let initRunLen = self.count_run_and_make_ascending(0, hi);
            self.binary_sort(0, hi, initRunLen);
            return;
        }

        let minRun = Self::min_run_length(nRemaining);
        let mut cur = 0;
        while nRemaining != 0 {
            let mut runLen = self.count_run_and_make_ascending(cur, hi);
            if runLen < minRun {
                let force = nRemaining.min(minRun);
                self.binary_sort(cur, cur + force, cur + runLen);
                runLen = force;
            }

            self.pending_.push(run { base: cur, len: runLen });
            self.merge_collapse();

            cur += runLen;
            nRemaining -= runLen;
        }
        self.merge_force_collapse();
    }

    fn binary_sort(&mut self, lo: usize, hi: usize, mut start: usize) {
        if start == lo {
            start += 1;
        }
        for start in start..hi {
            let pivot = self.v[start];
            let pos = upper_bound(self.v, lo, start - lo, &pivot, &mut self.comp_);
            self.v.copy_within(pos..start, pos + 1);
            self.v[pos] = pivot;
        }
    }

    fn count_run_and_make_ascending(&mut self, lo: usize, hi: usize) -> usize {
        let v = &mut *self.v;
        let mut runHi = lo + 1;
        if runHi == hi {
            return 1;
        }

        let descending = (self.comp_)(&v[runHi], &v[lo]);
        runHi += 1;
        if descending {
            while runHi < hi && (self.comp_)(&v[runHi], &v[runHi - 1]) {
                runHi += 1;
            }
            v[lo..runHi].reverse();
        } else {
            // ascending
            while runHi < hi && !(self.comp_)(&v[runHi], &v[runHi - 1]) {
                runHi += 1;
            }
        }
        runHi - lo
    }

    fn min_run_length(mut n: usize) -> usize {
        let mut r = 0;
        while n >= MIN_MERGE {
            r |= n & 1;
            n >>= 1;
        }
        n + r
    }

    fn merge_collapse(&mut self) {
        while self.pending_.len() > 1 {
            let mut n = self.pending_.len() - 2;
            let p = &self.pending_;
            if (n > 0 && p[n - 1].len <= p[n].len + p[n + 1].len) || (n > 1 && p[n - 2].len <= p[n - 1].len + p[n].len) {
                if p[n - 1].len < p[n + 1].len {
                    n -= 1;
                }
                self.merge_at(n);
            } else if p[n].len <= p[n + 1].len {
                self.merge_at(n);
            } else {
                break;
            }
        }
    }

    fn merge_force_collapse(&mut self) {
        while self.pending_.len() > 1 {
            let mut n = self.pending_.len() - 2;
            if n > 0 && self.pending_[n - 1].len < self.pending_[n + 1].len {
                n -= 1;
            }
            self.merge_at(n);
        }
    }

    fn merge_at(&mut self, i: usize) {
        let stackSize = self.pending_.len();
        let run { base: mut base1, len: mut len1 } = self.pending_[i];
        let run { base: base2, len: mut len2 } = self.pending_[i + 1];
        assert!(len1 > 0 && len2 > 0 && base1 + len1 == base2);

        self.pending_[i].len = len1 + len2;
        if i + 3 == stackSize {
            self.pending_[i + 1] = self.pending_[i + 2];
        }
        self.pending_.pop();

        let k = gallop_right(&self.v[base2], &self.v[base1..base1 + len1], 0, &mut self.comp_);
        base1 += k;
        len1 -= k;
        if len1 == 0 {
            return;
        }

        len2 = gallop_left(&self.v[base1 + (len1 - 1)], &self.v[base2..base2 + len2], len2 - 1, &mut self.comp_);
        if len2 == 0 {
            return;
        }

        if len1 <= len2 {
            self.merge_lo(base1, len1, base2, len2);
        } else {
            self.merge_hi(base1, len1, base2, len2);
        }
    }

    fn merge_lo(&mut self, base1: usize, mut len1: usize, base2: usize, mut len2: usize) {
        self.copy_to_tmp(base1, len1);
        let v = &mut *self.v;
        let tmp = &self.tmp_;
        let comp = &mut self.comp_;

        let mut cursor1 = 0;
        let mut cursor2 = base2;
        let mut dest = base1;

        v[dest] = v[cursor2];
        dest += 1;
        cursor2 += 1;
        len2 -= 1;
        if len2 == 0 {
            v[dest..dest + len1].copy_from_slice(&tmp[cursor1..cursor1 + len1]);
            return;
        }
        if len1 == 1 {
            v.copy_within(cursor2..cursor2 + len2, dest);
            v[dest + len2] = tmp[cursor1];
            return;
        }

        let mut minGallop = self.minGallop_;

        'outer: loop {
            let mut count1 = 0;
            let mut count2 = 0;

            loop {
                if comp(&v[cursor2], &tmp[cursor1]) {
                    v[dest] = v[cursor2];
                    dest += 1;
                    cursor2 += 1;
                    count2 += 1;
                    count1 = 0;
                    len2 -= 1;
                    if len2 == 0 {
                        break 'outer;
                    }
                } else {
                    v[dest] = tmp[cursor1];
                    dest += 1;
                    cursor1 += 1;
                    count1 += 1;
                    count2 = 0;
                    len1 -= 1;
                    if len1 == 1 {
                        break 'outer;
                    }
                }
                if (count1 | count2) as i32 >= minGallop {
                    break;
                }
            }

            loop {
                count1 = gallop_right(&v[cursor2], &tmp[cursor1..cursor1 + len1], 0, comp);
                if count1 != 0 {
                    v[dest..dest + count1].copy_from_slice(&tmp[cursor1..cursor1 + count1]);
                    dest += count1;
                    cursor1 += count1;
                    len1 -= count1;
                    if len1 <= 1 {
                        break 'outer;
                    }
                }
                v[dest] = v[cursor2];
                dest += 1;
                cursor2 += 1;
                len2 -= 1;
                if len2 == 0 {
                    break 'outer;
                }

                count2 = gallop_left(&tmp[cursor1], &v[cursor2..cursor2 + len2], 0, comp);
                if count2 != 0 {
                    v.copy_within(cursor2..cursor2 + count2, dest);
                    dest += count2;
                    cursor2 += count2;
                    len2 -= count2;
                    if len2 == 0 {
                        break 'outer;
                    }
                }
                v[dest] = tmp[cursor1];
                dest += 1;
                cursor1 += 1;
                len1 -= 1;
                if len1 == 1 {
                    break 'outer;
                }

                minGallop -= 1;
                if !((count1 >= MIN_GALLOP) | (count2 >= MIN_GALLOP)) {
                    break;
                }
            }

            minGallop = minGallop.max(0);
            minGallop += 2;
        }

        self.minGallop_ = minGallop.min(1);

        if len1 == 1 {
            v.copy_within(cursor2..cursor2 + len2, dest);
            v[dest + len2] = tmp[cursor1];
        } else {
            v[dest..dest + len1].copy_from_slice(&tmp[cursor1..cursor1 + len1]);
        }
    }

    fn merge_hi(&mut self, base1: usize, mut len1: usize, base2: usize, mut len2: usize) {
        self.copy_to_tmp(base2, len2);
        let v = &mut *self.v;
        let tmp = &self.tmp_;
        let comp = &mut self.comp_;

        let mut cursor1 = base1 + len1;
        let mut cursor2 = len2;
        let mut dest = base2 + len2;

        dest -= 1;
        cursor1 -= 1;
        v[dest] = v[cursor1];
        len1 -= 1;
        if len1 == 0 {
            v[dest - len2..dest].copy_from_slice(&tmp[..len2]);
            return;
        }
        if len2 == 1 {
            dest -= len1;
            cursor1 -= len1;
            v.copy_within(cursor1..cursor1 + len1, dest);
            v[dest - 1] = tmp[cursor2 - 1];
            return;
        }

        let mut minGallop = self.minGallop_;

        'outer: loop {
            let mut count1 = 0;
            let mut count2 = 0;

            loop {
                if comp(&tmp[cursor2 - 1], &v[cursor1 - 1]) {
                    dest -= 1;
                    cursor1 -= 1;
                    v[dest] = v[cursor1];
                    count1 += 1;
                    count2 = 0;
                    len1 -= 1;
                    if len1 == 0 {
                        break 'outer;
                    }
                } else {
                    dest -= 1;
                    cursor2 -= 1;
                    v[dest] = tmp[cursor2];
                    count2 += 1;
                    count1 = 0;
                    len2 -= 1;
                    if len2 == 1 {
                        break 'outer;
                    }
                }
                if (count1 | count2) as i32 >= minGallop {
                    break;
                }
            }

            loop {
                count1 = len1 - gallop_right(&tmp[cursor2 - 1], &v[base1..base1 + len1], len1 - 1, comp);
                if count1 != 0 {
                    dest -= count1;
                    cursor1 -= count1;
                    len1 -= count1;
                    v.copy_within(cursor1..cursor1 + count1, dest);
                    if len1 == 0 {
                        break 'outer;
                    }
                }
                dest -= 1;
                cursor2 -= 1;
                v[dest] = tmp[cursor2];
                len2 -= 1;
                if len2 == 1 {
                    break 'outer;
                }

                count2 = len2 - gallop_left(&v[cursor1 - 1], &tmp[..len2], len2 - 1, comp);
                if count2 != 0 {
                    dest -= count2;
                    cursor2 -= count2;
                    len2 -= count2;
                    v[dest..dest + count2].copy_from_slice(&tmp[cursor2..cursor2 + count2]);
                    if len2 <= 1 {
                        break 'outer;
                    }
                }
                dest -= 1;
                cursor1 -= 1;
                v[dest] = v[cursor1];
                len1 -= 1;
                if len1 == 0 {
                    break 'outer;
                }

                minGallop -= 1;
                if !((count1 >= MIN_GALLOP) | (count2 >= MIN_GALLOP)) {
                    break;
                }
            }

            minGallop = minGallop.max(0);
            minGallop += 2;
        }

        self.minGallop_ = minGallop.min(1);

        if len2 == 1 {
            dest -= len1;
            v.copy_within(cursor1 - len1..cursor1, dest);
            v[dest - 1] = tmp[cursor2 - 1];
        } else {
            v[dest - len2..dest].copy_from_slice(&tmp[..len2]);
        }
    }

    fn copy_to_tmp(&mut self, begin: usize, len: usize) {
        self.tmp_.clear();
        self.tmp_.extend_from_slice(&self.v[begin..begin + len]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sorts_stably() {
        let mut seed = 1u32;
        let mut next = || {
            seed = seed.wrapping_mul(1103515245).wrapping_add(12345);
            seed >> 16
        };
        for round in 0..3000usize {
            let len = if round % 10 == 0 { next() as usize % 2000 } else { next() as usize % 150 };
            let values = 1 + next() % 300;
            // runs, too
            let mut v: Vec<(u32, usize)> = Vec::new();
            while v.len() < len {
                let (start, n, step) = (next() % values, next() as usize % 60 + 1, next() % 3);
                v.extend((0..n).map(|i| (if step == 2 { next() % values } else { start + i as u32 * step }, 0)));
            }
            v.iter_mut().enumerate().for_each(|(i, x)| x.1 = i);
            let mut expected = v.clone();
            expected.sort_by_key(|x| x.0);
            timsort(&mut v, |x, y| x.0 < y.0);
            assert_eq!(v, expected);
        }
    }
}
