//! `CArray`, which isn't in the original
use blast_rs::algo::blast::core::c_array::CArray;

#[derive(Clone, Copy, PartialEq, Debug)]
#[repr(align(32))]
struct Aligned(u8);

fn check<T: Copy + PartialEq + std::fmt::Debug>(elements: &[T], other: T) {
    for n in 0..=elements.len() {
        let mut a = CArray::from(&elements[..n]);
        let b = a.clone();
        assert_eq!(a[..], elements[..n]);
        assert_eq!(a.as_ptr().align_offset(align_of::<T>()), 0);
        a.iter_mut().for_each(|x| *x = other);
        assert_eq!(a[..], vec![other; n]);
        assert_eq!(CArray::new(other, n)[..], a[..]);
        drop(a);
        assert_eq!(b[..], elements[..n]);
    }
}

#[test]
fn arrays() {
    check(&[1u8, 2, 3, 4, 5], 9);
    check(&[1i32, 2, 3], -1);
    check(&[1.5f64, 2.5], 0.0);
    check(&[1i128, 2, 3], 7);
    check(&[Aligned(1), Aligned(2)], Aligned(3));
    check(&[(), ()], ());
}

#[test]
#[should_panic]
fn past_the_end() {
    let a = CArray::new(0i32, 3);
    let _ = std::hint::black_box(&a)[std::hint::black_box(3)];
}
