//! corelib/ncbistr: breaking text into lines.
use super::ncbiexpt::CException;
use super::ncbistr::{CStringException, NStr, find_first_not_of, find_first_of, isspace};
use super::{NPOS, string};
use crate::NCBI_THROW2;

pub type TWrapFlags = i32;

#[derive(Clone, Copy, PartialEq, PartialOrd)]
enum EScore {
    // worst to best
    eForced,
    ePunct,
    eComma,
    eSpace,
    eNewline,
}
use EScore::*;

/// Determines the end of an HTML <...> tag, accounting for attributes and comments (the latter allowed only within
/// <!...>).
fn s_end_of_tag(str: &[u8], start: usize) -> Result<usize, CException> {
    let comments_ok = str.get(start + 1) == Some(&b'!');
    let mut pos = start + 1;
    while pos < str.len() {
        match str[pos] {
            b'>' => return Ok(pos), // found the end
            b'"' => {
                // start of "string"; advance to end
                pos = find_first_of(str, b"\"", pos + 1);
                if pos == NPOS {
                    NCBI_THROW2!(CStringException, eFormat, "Unclosed string in HTML tag", start);
                }
            }
            b'-' if comments_ok && str.get(pos + 1) == Some(&b'-') => {
                match str.get(pos + 2..).and_then(|s| s.windows(2).position(|w| w == b"--")) {
                    Some(i) => pos += 2 + i + 1,
                    None => NCBI_THROW2!(CStringException, eFormat, "Unclosed comment in HTML tag", start),
                }
            }
            _ => {}
        }
        pos += 1;
    }
    NCBI_THROW2!(CStringException, eFormat, "Unclosed HTML tag", start)
}

/// Determines the end of an HTML &foo; character/entity reference (which might not actually end with a semicolon  :-/,
/// but we ignore that case)
fn s_end_of_reference(str: &[u8], start: usize) -> usize {
    let pos = find_first_not_of(str, b"#0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz", start + 1);
    if pos != NPOS && str[pos] == b';' {
        // found terminating semicolon, so it's valid, and we return that
        pos
    } else {
        // We consider it just a '&' by itself since it's invalid
        start
    }
}

fn s_visible_html_width(str: &[u8]) -> Result<usize, CException> {
    let (mut width, mut pos) = (0, 0);
    loop {
        let pos2 = find_first_of(str, b"<&", pos);
        if pos2 == NPOS {
            width += str.len() - pos;
            break;
        }
        width += pos2 - pos;
        // `pos`, not `pos2`, as in the original
        if str[pos2] == b'&' {
            width += 1;
            pos = s_end_of_reference(str, pos);
        } else {
            pos = s_end_of_tag(str, pos)?;
        }
        pos += 1;
    }
    Ok(width)
}

impl NStr {
    /// Add a hyphen when breaking words?
    pub const fWrap_Hyphenate: TWrapFlags = 0x1;
    /// Wrap as pre-formatted HTML?
    pub const fWrap_HTMLPre: TWrapFlags = 0x2;
    /// Wrap for flat file use.
    pub const fWrap_FlatFile: TWrapFlags = 0x4;

    /// Wrap the specified string into lines of a specified width. `prefix` goes before each line, and `prefix1`
    /// before the first.
    ///
    /// Without `fWrap_HTMLPre`, which is what can fail.
    pub fn wrap(str: &[u8], width: usize, dest: &mut Vec<string>, flags: TWrapFlags, prefix: &[u8], prefix1: &[u8]) {
        debug_assert!(flags & Self::fWrap_HTMLPre == 0);
        let _ = Self::wrap_it(str, width, dest, flags, prefix, prefix1);
    }

    /// `WrapIt`
    pub fn wrap_it<'a>(str: &[u8], width: usize, dest: &mut Vec<string>, flags: TWrapFlags, prefix: &'a [u8], mut prefix1: &'a [u8]) -> Result<(), CException> {
        let (mut pos, len, mut nl_pos) = (0, str.len(), 0);
        let is_html = flags & Self::fWrap_HTMLPre != 0;
        let do_flat = flags & Self::fWrap_FlatFile != 0;

        // To avoid copying parts of str when we need to store a substr of str, we store the substr as a pair
        // representing start (inclusive) and end (exclusive).
        // variables used for HTML links that cross line boundaries.
        let mut best_link = (0, 0); // last link found before current best_pos
        let mut latest_link = (0, 0); // last link found at all

        while pos < len {
            let mut hyphen = false; // "-" or empty
            let mut column = if is_html { s_visible_html_width(prefix1)? } else { prefix1.len() };
            let column0 = column;
            // the next line will start at best_pos
            let mut best_pos = NPOS;
            let mut best_score = eForced;

            // certain logic can be skipped if this part has no backspace, which is, by far, the most common case
            let mut this_part_has_backspace = false;

            // append any still-open links from previous lines
            let mut temp_back = prefix1.to_vec();
            if is_html && best_link.1 != 0 {
                temp_back.extend_from_slice(&str[best_link.0..best_link.1]);
            }

            // we can't do this in HTML mode because we might have to deal with link tags splitting lines
            let mut pos0 = pos;
            if !is_html {
                if nl_pos <= pos {
                    nl_pos = str[pos..].iter().position(|&c| c == b'\n').map_or(len, |i| i + pos);
                }
                if column + (nl_pos - pos) <= width {
                    pos0 = nl_pos;
                }
            }

            let mut pos2 = pos0;
            while pos2 < len && column <= width {
                let mut score = eForced;
                let mut score_pos = pos2;
                let c = str[pos2];

                if c == b'\n' {
                    best_pos = pos2;
                    best_score = eNewline;
                    best_link = latest_link;
                    break;
                } else if isspace(c) {
                    if !do_flat && pos2 > 0 && isspace(str[pos2 - 1]) {
                        if pos2 < len - 1 && str[pos2 + 1] == 8 {
                            this_part_has_backspace = true;
                        }
                        pos2 += 1;
                        column += 1;
                        continue; // take the first space of a group
                    }
                    score = eSpace;
                } else if is_html && c == b'<' {
                    // treat tags as zero-width...
                    let start_of_tag = pos2;
                    pos2 = s_end_of_tag(str, pos2)?;
                    column = column.wrapping_sub(1);

                    if str[start_of_tag + 1..=pos2].starts_with(b"a href") {
                        // remember current link in case of line wrap
                        latest_link = (start_of_tag, pos2 + 1);
                    }
                    if str[start_of_tag + 1..=pos2].starts_with(b"/a>") {
                        // link is closed
                        latest_link = (0, 0);
                    }
                } else if is_html && c == b'&' {
                    // ...and references as single characters
                    pos2 = s_end_of_reference(str, pos2);
                } else if c == b',' && column < width && score_pos < len - 1 {
                    score = eComma;
                    score_pos += 1;
                } else if if do_flat { c == b'-' } else { c.is_ascii_punctuation() } {
                    match c {
                        // For opening punctuation, break before
                        b'(' | b'[' | b'{' | b'<' | b'`' => score = ePunct,
                        // For anything else, break after
                        _ => {
                            if score_pos < len - 1 && column < width {
                                score = ePunct;
                                score_pos += 1;
                            }
                        }
                    }
                }

                if score >= best_score && score_pos > pos0 {
                    best_pos = score_pos;
                    best_score = score;
                    best_link = latest_link;
                }

                while pos2 < len - 1 && str[pos2 + 1] == 8 {
                    // Account for backspaces
                    pos2 += 1;
                    if column > column0 {
                        column -= 1;
                    }
                    this_part_has_backspace = true;
                }
                pos2 += 1;
                column = column.wrapping_add(1);
            }

            if best_score != eNewline && column <= width {
                if best_pos != len {
                    // If the whole remaining text can fit, don't split it...
                    best_pos = len;
                    best_link = latest_link;
                    // Force backspace checking, to play it safe
                    this_part_has_backspace = true;
                }
            } else if best_score == eForced && flags & Self::fWrap_Hyphenate != 0 {
                hyphen = true;
                best_pos = best_pos.wrapping_sub(1);
            }

            {
                let (mut begin, end) = (pos, best_pos);
                if this_part_has_backspace {
                    // eat backspaces and the characters (if any) that precede them
                    while let Some(i) = str[begin..end].iter().position(|&c| c == 8) {
                        let bs = begin + i; // position of next backspace
                        if bs != begin {
                            // add except for last one
                            temp_back.extend_from_slice(&str[begin..bs - 1]);
                        } else {
                            // count is one or more backspaces, remove a character from the text before
                            let size = temp_back.len();
                            if size > prefix1.len() {
                                // current size > prefix size
                                temp_back.truncate(size - 1);
                            }
                            // otherwise, we can't remove last symbol, so ignore
                        }
                        // skip over backspace
                        begin = bs + 1;
                    }
                }
                if begin != end {
                    // add remaining characters
                    temp_back.extend_from_slice(&str[begin..end]);
                }
            }

            // if we didn't close the link on this line, we close it here
            if is_html && best_link.1 != 0 {
                temp_back.extend_from_slice(b"</a>");
            }

            if hyphen {
                temp_back.push(b'-');
            }
            pos = best_pos;
            prefix1 = prefix;

            if do_flat {
                if best_score == eSpace {
                    while str.get(pos) == Some(&b' ') {
                        pos += 1;
                    }
                    if str.get(pos) == Some(&b'\n') {
                        pos += 1;
                    }
                }
                if best_score == eNewline {
                    pos += 1;
                }
            } else if best_score == eSpace || best_score == eNewline {
                pos += 1;
            }
            while pos < len && str[pos] == 8 {
                pos += 1;
            }

            dest.push(temp_back);
        }
        Ok(())
    }

    /// Wrap a list of strings, separated by `delim`, without breaking the strings if they fit on a line.
    /// Not for HTML.
    pub fn wrap_list(l: &[string], width: usize, delim: &[u8], arr: &mut Vec<string>, flags: TWrapFlags, prefix: &[u8], prefix1: &[u8]) {
        if l.is_empty() {
            return;
        }

        let mut pfx = prefix1;
        let mut s = pfx.to_vec();
        let mut column = s.len();
        let delwidth = delim.len();
        let mut at_start = true;
        let mut i = 0;
        while i < l.len() {
            let it = &l[i];
            let term_width = it.len();
            if at_start {
                if column + term_width <= width {
                    s.extend_from_slice(it);
                    column += term_width;
                    at_start = false;
                } else {
                    // Can't fit, even on its own line; break separately.
                    Self::wrap(it, width, arr, flags, prefix, pfx);
                    pfx = prefix;
                    s = prefix.to_vec();
                    column = s.len();
                    at_start = true;
                }
            } else if column + delwidth + term_width <= width {
                s.extend_from_slice(delim);
                s.extend_from_slice(it);
                column += delwidth + term_width;
                at_start = false;
            } else {
                // Can't fit on this line; break here and try again.
                arr.push(std::mem::take(&mut s));
                pfx = prefix;
                s = prefix.to_vec();
                column = s.len();
                at_start = true;
                continue;
            }
            i += 1;
        }
        arr.push(s);
    }
}
