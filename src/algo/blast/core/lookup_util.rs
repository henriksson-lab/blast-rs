//! Port of `include/algo/blast/core/lookup_util.h` and `src/algo/blast/core/lookup_util.c` (NCBI BLAST+ 2.17.0).

use libc::calloc;
use crate::algo::blast::core::blast_def::{BlastSeqLoc, sfree};
use crate::algo::blast::core::ncbi_std::MAX;

/// Integer exponentiation using right to left binary algorithm.
///  See knuth TAOCP vol. 2, section 4.6.3.
///
/// @param x x
/// @param n n
/// @return x to the n-th power
pub unsafe extern "C-unwind" fn iexp(x: i32, mut n: i32) -> i32 {
    let mut r: i32;
    let mut y: i32;

    r = 1;
    y = x;

    if n == 0 {
        return 1;
    }
    if x == 0 {
        return 0;
    }

    while n > 1 {
        if n % 2 == 1 {
            r *= y;
        }
        n = n >> 1;
        y = y * y;
    }
    r = r * y;
    r
}

/// Integer base two logarithm.
///
/// @param x x
/// @return lg(x)
pub unsafe extern "C-unwind" fn ilog2(mut x: i64) -> i32 {
    let mut lg: i32 = 0;

    if x == 0 {
        return 0;
    }

    while {
        x = x >> 1;
        x != 0
    } {
        lg += 1;
    }

    lg
}

/// Output a Lyndon word as part of a de Bruijn sequence.
///
/// if the length of a lyndon word is divisible by n, print it.
/// @param a the shift register
/// @param p
/// @param n
/// @param output the output sequence
/// @param cursor current location in the output sequence
/// @param alphabet optional translation alphabet
pub unsafe extern "C-unwind" fn fkm_output(
    a: *mut i32,
    n: i32,
    p: i32,
    output: *mut u8,
    cursor: *mut i32,
    alphabet: *mut u8,
) {
    let mut i: i32;

    if n % p == 0 {
        i = 1;
        while i <= p {
            if !alphabet.is_null() {
                *output.offset(*cursor as isize) = *alphabet.offset(*a.offset(i as isize) as isize);
            } else {
                *output.offset(*cursor as isize) = *a.offset(i as isize) as u8;
            }
            *cursor = *cursor + 1;
            i += 1;
        }
    }
}

/// iterative fredricksen-kessler-maiorana algorithm
/// to generate de bruijn sequences.
///
/// generates all lyndon words, in lexicographic order.
/// the concatenation of all lyndon words whose length is
/// divisible by n yields a de bruijn sequence.
///
/// further, the sequence generated is of shortest lexicographic length.
///
/// references:
/// http://mathworld.wolfram.com/deBruijnSequence.html
/// http://www.theory.csc.uvic.ca/~cos/inf/neck/NecklaceInfo.html
/// http://www.cs.usyd.edu.au/~algo4301/ , chapter 7.2
/// http://citeseer.nj.nec.com/ruskey92generating.html
///
/// @param a the shift register
/// @param n the number of letters in each word
/// @param k the size of the alphabet
/// @param output the output sequence
/// @param cursor the current location in the output sequence
/// @param alphabet optional translation alphabet
pub unsafe extern "C-unwind" fn fkm(
    a: *mut i32,
    n: i32,
    k: i32,
    output: *mut u8,
    cursor: *mut i32,
    alphabet: *mut u8,
) {
    let mut i: i32;
    let mut j: i32;

    fkm_output(a, n, 1, output, cursor, alphabet);

    i = n;

    loop {
        *a.offset(i as isize) = *a.offset(i as isize) + 1;

        j = 1;
        while j <= n - i {
            *a.offset((j + i) as isize) = *a.offset(j as isize);
            j += 1;
        }

        fkm_output(a, n, i, output, cursor, alphabet);

        i = n;

        while *a.offset(i as isize) == k - 1 {
            i -= 1;
        }
        if !(i > 0) {
            break;
        }
    }
}

/// generates a de Bruijn sequence containing all substrings
/// of length n over an alphabet of size k.
/// if alphabet is not NULL, use it as a translation table
/// for the output.
/// expects that "output" has already been allocated and is at
/// least k^n in size.
///
/// @param n the number of letters in each word
/// @param k the size of the alphabet
/// @param output the output sequence
/// @param alphabet optional translation alphabet
pub unsafe extern "C-unwind" fn debruijn(n: i32, k: i32, output: *mut u8, alphabet: *mut u8) {
    let mut a: *mut i32;
    let mut cursor: i32 = 0;

    /* n+1 because the array is indexed from one, not zero */
    a = calloc((n + 1) as usize, size_of::<i32>()).cast();

    /* compute the (n,k) de Bruijn sequence and store it in output */
    fkm(a, n, k, output, &raw mut cursor, alphabet);

    sfree!(a);
}

/// Given a list of query locations, estimate the number of words
/// that would need to be added to a lookup table. The estimate is
/// currently intended for nucleotide locations, and ignores ambiguities
/// and the actual width of a lookup table word
/// @param location A linked list of locations to index [in]
/// @param max_off upper bound on the largest query offset
///               to be indexed [out]
/// @return The approximate number of lookup table entries
pub unsafe extern "C-unwind" fn estimate_num_table_entries(location: *mut BlastSeqLoc, max_off: *mut i32) -> i32 {
    let mut num_entries: i32 = 0;
    let mut curr_max: i32 = 0;
    let mut loc: *mut BlastSeqLoc = location;

    while !loc.is_null() {
        num_entries += (*(*loc).ssr).right - (*(*loc).ssr).left;
        curr_max = MAX(curr_max, (*(*loc).ssr).right);
        loc = (*loc).next;
    }

    *max_off = curr_max;
    num_entries
}
