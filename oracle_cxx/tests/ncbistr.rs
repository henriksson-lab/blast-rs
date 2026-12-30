use blast_oracle_cxx::*;
use ncbi_toolkit::corelib::ncbistr::NStr;
use std::ffi::CString;

fn check_print(v: f64, precision: u32) {
    let mut buf = [0u8; 300];
    let n = unsafe { cxx_double_to_string_posix(v, precision, buf.as_mut_ptr().cast(), buf.len()) };
    let got = NStr::double_to_string_posix(v, precision);
    assert_eq!(String::from_utf8_lossy(&got), String::from_utf8_lossy(&buf[..n]), "{v:e} with {precision} digits");
}

fn check_parse(s: &[u8]) {
    let c = CString::new(s).unwrap();
    for finite in [0, 1] {
        let mut used = 0;
        let want = unsafe { cxx_string_to_double_posix(c.as_ptr(), &mut used, finite) };
        let got = NStr::string_to_double_posix(s, if finite == 1 { NStr::fDecimalPosixFinite } else { 0 });
        assert!(got.1 == used && (got.0.to_bits() == want.to_bits() || got.0.is_nan() && want.is_nan()), "{:?}: {got:?}, should be {:?}", c, (want, used));
    }
}

#[test]
fn doubles() {
    let mut r = Rng(0x1234_5678_9abc_def1);
    for v in [0., -0., 1., -1., 10., 0.1, 1e-4, 1e-5, 9.9999999999999995, 999999999999999.9, 1e15, 1e16, 1e-16, 1e256, 1e-256, f64::MAX, f64::MIN_POSITIVE, 5e-324] {
        for p in 1..=17 {
            check_print(v, p);
            check_print(-v, p);
        }
    }
    for i in 0..2_000_000 {
        let x = r.next();
        let v = match i % 4 {
            0 => f64::from_bits(x),                          // any
            1 => (x % 2_000_001) as f64 / 1000. - 1000.,     // short decimals
            2 => (-((x >> 20) as f64 / 1e11)).exp(),         // like E-values
            _ => (x >> (x & 63)) as f64,
        };
        if v.is_finite() {
            let p = (r.next() % 17) as u32 + 1;
            check_print(v, p);
            check_parse(&NStr::double_to_string_posix(v, p));
            check_parse(format!("{v:e}").as_bytes());
        }
    }
    for s in ["", " ", "+", "-", ".", "1", "-0", " 7", "1e", "1e+", "1e+x", "1.5e3x", "nan", "-inf", "infinity", "infx", "1.2.3", "e5", ".5", "5.", "0x10", "1e999",
        "1e-999", "00012", "0.000", "123456789012345678901234567890", "1e99999999999"] {
        check_parse(s.as_bytes());
    }
    // random text from the characters that matter
    for _ in 0..500_000 {
        let n = r.next() % 14;
        let s: Vec<u8> = (0..n).map(|_| b"0123456789..eE+- naif"[(r.next() % 21) as usize]).collect();
        check_parse(&s);
    }
}

#[test]
fn integers() {
    in_parallel(integers_part);
}

fn integers_part(mut r: Rng) {
    for i in 0..150_000 {
        let s = match i % 3 {
            0 => {
                let n = r.below(9);
                r.string(b"0123456789+-,. xXaf\0", n)
            }
            1 => format!("{}{}", ["", "+", "-", " ", "0x", "$"][r.below(6)], r.next() >> r.below(64)).into_bytes(),
            _ => {
                let near = [i64::MAX as u64, u64::MAX, i32::MAX as u64, u32::MAX as u64, 1 << 63][r.below(5)];
                let v = near.wrapping_add(r.below(5) as u64).wrapping_sub(2);
                format!("{}{v}", ["", "-"][r.below(2)]).into_bytes()
            }
        };
        let flags = if r.below(2) == 0 { 0 } else { (r.below(64) as i32) << 17 };
        let base = [10, 10, 10, 0, 16, 8, 2, 36][r.below(8)];
        for which in 0..5 {
            let mut want = 0;
            let failed = unsafe { cxx_string_to_int(which, s.as_ptr(), s.len(), flags, base, &mut want) } != 0;
            let got = match which {
                0 => NStr::string_to_int8(&s, flags, base),
                1 => NStr::string_to_uint8(&s, flags, base).map(|v| v as i64),
                2 => NStr::string_to_int(&s, flags, base).map(|v| v as i64),
                3 => NStr::string_to_uint(&s, flags, base).map(|v| v as i64),
                _ => Ok(NStr::string_to_non_negative_int(&s) as i64),
            };
            let got = got.map_err(|e| String::from_utf8_lossy(&e.m_msg).into_owned());
            let want = if failed { Err(String::from_utf8_lossy(&text(|n| unsafe { cxx_last_result(n) })).into_owned()) } else { Ok(want) };
            assert_eq!(got, want, "kind {which} of {:?}, flags {flags:#x}, base {base}", String::from_utf8_lossy(&s));
        }
    }
}

#[test]
fn text_functions() {
    let mut r = Rng(0x2545_f491_4f6c_dd1d);
    for _ in 0..1_000_000 {
        let (n, m) = (r.below(8), r.below(8));
        let (s, mask) = (r.string(b"abAB1_", n), r.string(b"abAB1?*[]-!\\", m));
        let (cs, cm) = (CString::new(&s[..]).unwrap(), CString::new(&mask[..]).unwrap());
        for nocase in [false, true] {
            let want = unsafe { cxx_matches_mask(cs.as_ptr(), cm.as_ptr(), nocase as i32) } != 0;
            assert_eq!(NStr::matches_mask(&s, &mask, nocase), want, "{cs:?} with {cm:?}, nocase {nocase}");
        }
        let s: Vec<u8> = (0..n).map(|_| if r.below(2) == 0 { r.next() as u8 } else { *r.pick(b"??07\n\t'\"") }).collect();
        for mode in [0, 1, 2, 64] {
            let want = text(|len| unsafe { cxx_printable_string(s.as_ptr(), s.len(), mode, len) });
            assert_eq!(NStr::printable_string(&s, mode), want, "{s:?} in mode {mode}");
        }
    }
}
