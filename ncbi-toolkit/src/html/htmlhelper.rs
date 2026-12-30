//! html/htmlhelper: only `HTMLEncode`.
use crate::corelib::string;

/// Encode a string for use inside HTML, with `fEncodeAll`.
pub fn html_encode(input: &[u8]) -> string {
    let mut ret = string::with_capacity(input.len());
    for &c in input {
        match c {
            b'"' => ret.extend_from_slice(b"&quot;"),
            b'&' => ret.extend_from_slice(b"&amp;"),
            b'<' => ret.extend_from_slice(b"&lt;"),
            b'>' => ret.extend_from_slice(b"&gt;"),
            _ => ret.push(c),
        }
    }
    ret
}
