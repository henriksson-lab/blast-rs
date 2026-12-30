//! connect/ncbi_base64: BASE-64 Encoding/Decoding
//!
//! Left out: the variant for URLs, and lines of a limited length.

/// Up to `src_size` bytes in BASE64, in one line
pub fn base64_encode(src: &[u8]) -> Vec<u8> {
    const kSyms: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut dst = Vec::with_capacity(src.len().div_ceil(3) * 4);
    let (mut bs, mut nb) = (0u32, 0);
    for &c in src {
        bs = bs << 8 | c as u32;
        nb += 8;
        loop {
            nb -= 6;
            dst.push(kSyms[(bs >> nb & 0x3F) as usize]);
            if nb < 6 {
                break;
            }
        }
    }
    if nb != 0 {
        let mut c = kSyms[(bs << (6 - nb) & 0x3F) as usize];
        loop {
            dst.push(c);
            c = b'=';
            nb += 2;
            if nb >= 8 {
                break;
            }
        }
    }
    dst
}

/// Returns the decoded bytes and how many characters were read; `None` if it is no BASE64
pub fn base64_decode(src: &[u8]) -> Option<(Vec<u8>, usize)> {
    let mut dst = Vec::new();
    let (mut bs, mut nb) = (0u32, 0);
    let mut pad = -1;
    let mut i = 0;
    while i < src.len() {
        let mut c = src[i];
        i += 1;
        if matches!(c, 12 | b'\n' | b'\r' | 11) {
            continue;
        }
        if pad < 0 {
            pad = 0;
        }
        if c == b'=' && pad == 0 {
            if nb == 0 {
                i -= 1;
                break;
            }
            if nb > 4 || bs & ((1 << nb) - 1) != 0 {
                break;
            }
            pad = 1;
        }
        if pad != 0 {
            if c != b'=' {
                i -= 1;
                break;
            }
            nb -= 2;
            if nb == 0 {
                break;
            }
            continue;
        } else if c.is_ascii_uppercase() {
            c -= b'A';
        } else if c.is_ascii_lowercase() {
            c -= b'a' - 26;
        } else if c.is_ascii_digit() {
            c = c - b'0' + 52;
        } else if c == b'+' {
            c = 62;
        } else if c == b'/' {
            c = 63;
        } else {
            i -= 1;
            break;
        }
        bs = bs << 6 | c as u32;
        nb += 6;
        if nb >= 8 {
            nb -= 8;
            dst.push((bs >> nb) as u8);
        }
    }
    if (i != 0 && !dst.is_empty() && nb == 0) || pad < 0 { Some((dst, i)) } else { None }
}
