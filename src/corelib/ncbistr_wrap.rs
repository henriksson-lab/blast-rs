//! corelib/ncbistr: breaking text into lines.
//!
//! Left out: the flags for HTML and for flat files.
use super::ncbistr::{NStr, isspace};
use super::{NPOS, string};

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

impl NStr {
    /// Add a hyphen when breaking words?
    pub const fWrap_Hyphenate: TWrapFlags = 0x1;

    /// Wrap the specified string into lines of a specified width. `prefix` goes before each line, and `prefix1`
    /// before the first.
    pub fn wrap<'a>(str: &[u8], width: usize, dest: &mut Vec<string>, flags: TWrapFlags, prefix: &'a [u8], mut prefix1: &'a [u8]) {
        let (mut pos, len, mut nl_pos) = (0, str.len(), 0);

        while pos < len {
            let mut hyphen = false; // "-" or empty
            let mut column = prefix1.len();
            let column0 = column;
            // the next line will start at best_pos
            let mut best_pos = NPOS;
            let mut best_score = eForced;

            // certain logic can be skipped if this part has no backspace, which is, by far, the most common case
            let mut this_part_has_backspace = false;

            let mut temp_back = prefix1.to_vec();

            // we can't do this in HTML mode because we might have to deal with link tags splitting lines
            let mut pos0 = pos;
            if nl_pos <= pos {
                nl_pos = str[pos..].iter().position(|&c| c == b'\n').map_or(len, |i| i + pos);
            }
            if column + (nl_pos - pos) <= width {
                pos0 = nl_pos;
            }

            let mut pos2 = pos0;
            while pos2 < len && column <= width {
                let mut score = eForced;
                let mut score_pos = pos2;
                let c = str[pos2];

                if c == b'\n' {
                    best_pos = pos2;
                    best_score = eNewline;
                    break;
                } else if isspace(c) {
                    if pos2 > 0 && isspace(str[pos2 - 1]) {
                        if pos2 < len - 1 && str[pos2 + 1] == 8 {
                            this_part_has_backspace = true;
                        }
                        pos2 += 1;
                        column += 1;
                        continue; // take the first space of a group
                    }
                    score = eSpace;
                } else if c == b',' && column < width && score_pos < len - 1 {
                    score = eComma;
                    score_pos += 1;
                } else if c.is_ascii_punctuation() {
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
                column += 1;
            }

            if best_score != eNewline && column <= width {
                if best_pos != len {
                    // If the whole remaining text can fit, don't split it...
                    best_pos = len;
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

            if hyphen {
                temp_back.push(b'-');
            }
            pos = best_pos;
            prefix1 = prefix;

            if best_score == eSpace || best_score == eNewline {
                pos += 1;
            }
            while pos < len && str[pos] == 8 {
                pos += 1;
            }

            dest.push(temp_back);
        }
    }

    /// Wrap a list of strings, separated by `delim`, without breaking the strings if they fit on a line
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
