//! `qsort` of the C library. Which of two equal elements comes first is up to the library, and results of
//! BLAST depend on that, so NCBI's programs give different results on different systems. Each system gets
//! the order of its own library here: that of a merge sort on Linux, as in glibc, and elsewhere that of
//! Apple's Libc, whose `stdlib/FreeBSD/qsort.c` and `heapsort.c` are translated below
//! (see LICENSE-THIRD-PARTY). This module has no counterpart in the C tree.

/// Find the median of 3 elements
#[inline]
fn med3<T, F: FnMut(&T, &T) -> i32>(v: &[T], a: usize, b: usize, c: usize, cmp: &mut F) -> usize {
    if cmp(&v[a], &v[b]) < 0 {
        if cmp(&v[b], &v[c]) < 0 {
            b
        } else if cmp(&v[a], &v[c]) < 0 {
            c
        } else {
            a
        }
    } else if cmp(&v[b], &v[c]) > 0 {
        b
    } else if cmp(&v[a], &v[c]) < 0 {
        a
    } else {
        c
    }
}

/// Simple insertion sort routine. Returns false when it gave up after `swap_limit` exchanges (0: no limit).
#[inline]
fn isort<T, F: FnMut(&T, &T) -> i32>(v: &mut [T], cmp: &mut F, swap_limit: usize) -> bool {
    let mut swap_cnt = 0;
    for pm in 1..v.len() {
        let mut pl = pm;
        while pl > 0 && cmp(&v[pl - 1], &v[pl]) > 0 {
            v.swap(pl, pl - 1);
            if swap_limit != 0 {
                swap_cnt += 1;
                if swap_cnt > swap_limit {
                    return false;
                }
            }
            pl -= 1;
        }
    }
    true
}

/// Heapsort -- Knuth, Vol. 3, page 145. Items are numbered from 1. The original holds the displaced
/// element in a buffer; here it is exchanged along, which gives the same comparisons and order.
fn heapsort<T, F: FnMut(&T, &T) -> i32>(v: &mut [T], cmp: &mut F) {
    let mut nmemb = v.len();
    /* Build the list into a heap */
    for l in (1..=nmemb / 2).rev() {
        let mut par_i = l;
        while par_i * 2 <= nmemb {
            let mut child_i = par_i * 2;
            if child_i < nmemb && cmp(&v[child_i - 1], &v[child_i]) < 0 {
                child_i += 1;
            }
            if cmp(&v[child_i - 1], &v[par_i - 1]) <= 0 {
                break;
            }
            v.swap(par_i - 1, child_i - 1);
            par_i = child_i;
        }
    }
    /* For each element of the heap, save the largest element into its final slot, then recreate the heap:
    first move the larger child over its parent down to the bottom, then find the place of the
    displaced element from there. */
    while nmemb > 1 {
        v.swap(nmemb - 1, 0);
        nmemb -= 1;
        let mut par_i = 1;
        while par_i * 2 <= nmemb {
            let mut child_i = par_i * 2;
            if child_i < nmemb && cmp(&v[child_i - 1], &v[child_i]) < 0 {
                child_i += 1;
            }
            v.swap(par_i - 1, child_i - 1);
            par_i = child_i;
        }
        while par_i != 1 && cmp(&v[par_i - 1], &v[par_i / 2 - 1]) >= 0 {
            v.swap(par_i - 1, par_i / 2 - 1);
            par_i /= 2;
        }
    }
}

/// Exchanges the `n` elements from `a` on with those from `b` on.
#[inline]
fn vecswap<T>(v: &mut [T], a: usize, b: usize, n: usize) {
    for i in 0..n {
        v.swap(a + i, b + i);
    }
}

fn qsort_limited<T, F: FnMut(&T, &T) -> i32>(mut v: &mut [T], cmp: &mut F, mut depth_limit: i32) {
    loop {
        let n = v.len();
        let mut swapped = false;

        if depth_limit <= 0 {
            /* We've hit our recursion limit, switch to heapsort */
            return heapsort(v, cmp);
        }
        depth_limit -= 1;

        if n <= 7 {
            /* For sufficiently small inputs, we'll just insertion sort. */
            isort(v, cmp, 0);
            return;
        }

        /* Compute the pseudomedian. Small arrays use 3 samples, large ones use 9. */
        let mut pl = 0;
        let mut pm = n / 2;
        let mut pn = n - 1;
        if n > 40 {
            let d = n / 8;
            pl = med3(v, pl, pl + d, pl + 2 * d, cmp);
            pm = med3(v, pm - d, pm, pm + d, cmp);
            pn = med3(v, pn - 2 * d, pn - d, pn, cmp);
        }
        pm = med3(v, pl, pm, pn, cmp);

        /* Pull the median to the front */
        v.swap(0, pm);
        let mut pa = 1;
        let mut pb = 1;
        let mut pc = n - 1;
        let mut pd = n - 1;

        loop {
            /*
             * - Move b forward while it's less than the median
             * - Move c backwards while it's greater than the median
             * - When equal to the median, swap to the outside
             */
            while pb <= pc {
                let cmp_result = cmp(&v[pb], &v[0]);
                if cmp_result > 0 {
                    break;
                }
                if cmp_result == 0 {
                    swapped = true;
                    v.swap(pa, pb);
                    pa += 1;
                }
                pb += 1;
            }
            while pb <= pc {
                let cmp_result = cmp(&v[pc], &v[0]);
                if cmp_result < 0 {
                    break;
                }
                if cmp_result == 0 {
                    swapped = true;
                    v.swap(pc, pd);
                    pd -= 1;
                }
                pc -= 1;
            }
            if pb > pc {
                break;
            }
            v.swap(pb, pc);
            swapped = true;
            pb += 1;
            pc -= 1;
        }

        /* Now the elements equal to the median are at both ends; swap them into the middle */
        let d1 = pa.min(pb - pa);
        vecswap(v, 0, pb - d1, d1);
        let d1 = (pd - pc).min(n - pd - 1);
        vecswap(v, pb, n - d1, d1);

        /* Nothing moved: switch to insertion sort, unless that turns out to be much work */
        if !swapped && isort(v, cmp, 1 + n / 4) {
            return;
        }

        let d1 = pb - pa;
        let d2 = pd - pc;
        let (left, rest) = v.split_at_mut(d1);
        let middle = rest.len() - d2;
        let right = &mut rest[middle..];
        /* Recurse on the smaller partition, then iterate on the other */
        let (smaller, larger) = if d1 <= d2 { (left, right) } else { (right, left) };
        if smaller.len() > 1 {
            qsort_limited(smaller, cmp, depth_limit);
        }
        if larger.len() <= 1 {
            return;
        }
        v = larger;
    }
}

/// A merge sort from the top down: the first half is the shorter one, and of equal elements the one
/// of the first half is taken. `order` has the places of the elements.
fn merge_sort<T, F: FnMut(&T, &T) -> i32>(elements: &[T], order: &mut [usize], merged: &mut Vec<usize>, cmp: &mut F) {
    if order.len() <= 1 {
        return;
    }
    let (first, second) = order.split_at_mut(order.len() / 2);
    merge_sort(elements, first, merged, cmp);
    merge_sort(elements, second, merged, cmp);
    merged.clear();
    let (mut i, mut j) = (0, 0);
    while i < first.len() && j < second.len() {
        if cmp(&elements[first[i]], &elements[second[j]]) <= 0 {
            merged.push(first[i]);
            i += 1;
        } else {
            merged.push(second[j]);
            j += 1;
        }
    }
    merged.extend_from_slice(&first[i..]);
    // what is left of the second half is in its place
    order[..merged.len()].copy_from_slice(merged);
}

/// The order of `qsort` in glibc
fn qsort_merging<T, F: FnMut(&T, &T) -> i32>(elements: &mut [T], cmp: &mut F) {
    let mut order: Vec<usize> = (0..elements.len()).collect();
    merge_sort(elements, &mut order, &mut Vec::with_capacity(elements.len()), cmp);
    // move the elements along the cycles of the permutation
    for start in 0..order.len() {
        let mut i = start;
        while order[i] != start {
            let next = order[i];
            elements.swap(i, next);
            order[i] = i;
            i = next;
        }
        order[i] = i;
    }
}

/// Sorts `elements` as `qsort` does. `compare` returns less than, equal to or greater than 0.
#[inline(never)]
pub fn qsort_slice<T, F: FnMut(&T, &T) -> i32>(elements: &mut [T], mut compare: F) {
    if cfg!(target_os = "linux") {
        return qsort_merging(elements, &mut compare);
    }
    let depth = 2 * (usize::BITS as i32 - elements.len().leading_zeros() as i32 - 1);
    qsort_limited(elements, &mut compare, depth);
}

/// [`qsort_slice`] for an array given by a pointer and a comparison of pointers, as C's `qsort` takes them.
///
/// # Safety
/// `base` points to `nmemb` elements nobody else uses, and `compare` can be called with pointers to them.
#[inline]
pub unsafe fn qsort_array<T>(base: *mut T, nmemb: usize, compare: impl Fn(*const T, *const T) -> i32) {
    if nmemb > 1 {
        // SAFETY: the caller's promise
        let elements = unsafe { core::slice::from_raw_parts_mut(base, nmemb) };
        qsort_slice(elements, |a, b| compare(a, b));
    }
}

#[cfg(all(test, target_os = "macos"))]
mod tests {
    use super::qsort_slice;
    use core::cell::{Cell, RefCell};
    use core::ffi::c_void;

    thread_local! {
        static CALLS: Cell<u64> = const { Cell::new(0) };
        static KILLER: RefCell<(Vec<u32>, u32, usize)> = const { RefCell::new((Vec::new(), 0, 0)) };
    }

    type Item = (u32, u32);

    fn by_key(a: &Item, b: &Item) -> i32 {
        CALLS.set(CALLS.get() + 1);
        (a.0 > b.0) as i32 - (a.0 < b.0) as i32
    }

    /// Not an order at all, as some comparisons of BLAST aren't either
    fn odd(a: &Item, b: &Item) -> i32 {
        CALLS.set(CALLS.get() + 1);
        (a.0.wrapping_mul(7) ^ b.0.wrapping_mul(13)) as i32 % 3 - 1
    }

    /// McIlroy's adversary: decides the order while it is asked, so that quicksort needs its fallback
    fn adversary(a: &Item, b: &Item) -> i32 {
        CALLS.set(CALLS.get() + 1);
        KILLER.with_borrow_mut(|(val, solid, candidate)| {
            let gas = val.len() as u32;
            let (x, y) = (a.1 as usize, b.1 as usize);
            if val[x] == gas && val[y] == gas {
                let fixed = if x == *candidate { x } else { y };
                val[fixed] = *solid;
                *solid += 1;
            }
            if val[x] == gas {
                *candidate = x;
            } else if val[y] == gas {
                *candidate = y;
            }
            (val[x] > val[y]) as i32 - (val[x] < val[y]) as i32
        })
    }

    fn with_libc(v: &mut [Item], compare: fn(&Item, &Item) -> i32) {
        thread_local!(static COMPARE: Cell<fn(&Item, &Item) -> i32> = const { Cell::new(by_key) });
        unsafe extern "C" fn call(a: *const c_void, b: *const c_void) -> i32 {
            COMPARE.get()(unsafe { &*a.cast() }, unsafe { &*b.cast() })
        }
        COMPARE.set(compare);
        unsafe { libc::qsort(v.as_mut_ptr().cast(), v.len(), size_of::<Item>(), Some(call)) }
    }

    fn check(v: &[Item], compare: fn(&Item, &Item) -> i32) {
        let mut results = Vec::new();
        for ours in [false, true] {
            KILLER.set((vec![v.len() as u32; v.len()], 0, 0));
            CALLS.set(0);
            let mut w = v.to_vec();
            if ours { qsort_slice(&mut w, compare) } else { with_libc(&mut w, compare) }
            results.push((CALLS.get(), w));
        }
        assert!(results[0] == results[1], "{} elements, {} and {} comparisons", v.len(), results[0].0, results[1].0);
    }

    #[test]
    fn same_as_the_system() {
        let mut seed = 1u64;
        let mut random = move |n: u32| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 33) % n.max(1) as u64) as u32
        };
        for round in 0..30_000u32 {
            let n = if round % 100 == 0 { random(20_000) } else { random(if round % 2 == 0 { 12 } else { 300 }) };
            let range = [2, 5, 50, 1_000_000][random(4) as usize];
            let shape = random(6);
            let mut v: Vec<Item> = (0..n).map(|i| (match shape { 0..=2 => random(range), 3 => i / 3, 4 => n - i, _ => i.min(n - i) }, i)).collect();
            if shape >= 3 {
                for _ in 0..random(4) {
                    let (a, b) = (random(n) as usize, random(n) as usize);
                    if n > 0 { v.swap(a, b) }
                }
            }
            check(&v, by_key);
            check(&v, odd);
        }
        for n in [0, 1, 2, 7, 8, 9, 40, 41, 100, 1000, 5000] {
            check(&(0..n).map(|i| (0, i)).collect::<Vec<_>>(), adversary);
        }
    }

    #[test]
    fn merging_is_stable() {
        let mut seed = 7u32;
        for n in (0..300).chain([5000]) {
            let v: Vec<Item> = (0..n).map(|i| { seed = seed.wrapping_mul(1664525).wrapping_add(1013904223); (seed >> 16 & 31, i) }).collect();
            let (mut a, mut b) = (v.clone(), v);
            super::qsort_merging(&mut a, &mut by_key);
            b.sort_by_key(|x| x.0);
            assert!(a == b, "{n}");
        }
    }

    /// The fallback itself, which the original has as a function of its own
    #[test]
    fn heapsort_is_used() {
        let v: Vec<Item> = (0..5000).map(|i| (0, i)).collect();
        KILLER.set((vec![5000; 5000], 0, 0));
        CALLS.set(0);
        qsort_slice(&mut v.clone(), adversary);
        // without it, the adversary would cost millions
        assert!((60_000..400_000).contains(&CALLS.get()), "{}", CALLS.get());
    }
}
