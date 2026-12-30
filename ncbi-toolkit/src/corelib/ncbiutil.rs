//! corelib/ncbiutil.hpp

/// Find the best choice (lowest score) for values in a container; the first wins ties.
pub fn find_best_choice<T>(container: &[T], score_func: impl Fn(&T) -> i32) -> Option<&T> {
    let mut m_value = None;
    let mut m_score = i32::MAX;
    for x in container {
        let score = score_func(x);
        if score < m_score {
            m_value = Some(x);
            m_score = score;
        }
    }
    m_value
}

/// `std::list::sort(comp)`: a stable merge sort, split as libc++ does it. Unlike Rust's sort it
/// accepts a `less` that is not a consistent order, which some of NCBI's comparisons are not.
pub fn std_list_sort<T>(list: &mut Vec<T>, less: &mut impl FnMut(&T, &T) -> bool) {
    let n = list.len();
    if n < 2 {
        return;
    }
    let mut second = list.split_off(n / 2);
    std_list_sort(list, less);
    std_list_sort(&mut second, less);

    let mut merged = Vec::with_capacity(n);
    let mut f1 = std::mem::take(list).into_iter().peekable();
    let mut f2 = second.into_iter().peekable();
    while let (Some(a), Some(b)) = (f1.peek(), f2.peek()) {
        merged.push(if less(b, a) { f2.next() } else { f1.next() }.unwrap());
    }
    merged.extend(f1);
    merged.extend(f2);
    *list = merged;
}

/// `std::set_intersection(a, b, less)`: what `a` has that is in `b` too.
pub fn std_set_intersection<T: Clone>(a: &[T], b: &[T], less: &mut impl FnMut(&T, &T) -> bool) -> Vec<T> {
    let (mut i, mut j) = (0, 0);
    let mut result = Vec::new();
    while i < a.len() && j < b.len() {
        if less(&a[i], &b[j]) {
            i += 1;
        } else {
            if !less(&b[j], &a[i]) {
                result.push(a[i].clone());
                i += 1;
            }
            j += 1;
        }
    }
    result
}

/// `std::set_difference(a, b, less)`: what `a` has that is not in `b`.
pub fn std_set_difference<T: Clone>(a: &[T], b: &[T], less: &mut impl FnMut(&T, &T) -> bool) -> Vec<T> {
    let (mut i, mut j) = (0, 0);
    let mut result = Vec::new();
    while i < a.len() {
        if j == b.len() {
            result.extend_from_slice(&a[i..]);
            break;
        }
        if less(&a[i], &b[j]) {
            result.push(a[i].clone());
            i += 1;
        } else {
            if !less(&b[j], &a[i]) {
                i += 1;
            }
            j += 1;
        }
    }
    result
}
