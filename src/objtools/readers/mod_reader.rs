//! objtools/readers/mod_reader: only `CTitleParser`, which finds the modifiers, `[name=value]`, of a title.
use crate::corelib::NPOS;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;

pub struct CTitleParser;

/// The names and values of modifiers
pub type TModList = Vec<(string, string)>;

impl CTitleParser {
    /// Returns the modifiers of the title and the rest of it.
    pub fn apply(title: &[u8]) -> (TModList, string) {
        let mut mods = TModList::new();
        let mut remainder = string::new();
        let mut append = |text: &[u8]| {
            let text = NStr::truncate_spaces(text);
            if !text.is_empty() {
                if !remainder.is_empty() {
                    remainder.push(b' ');
                }
                remainder.extend_from_slice(text);
            }
        };

        let mut start_pos = 0;
        while start_pos < title.len() {
            let (mut lb_pos, mut end_pos, mut eq_pos) = (start_pos, 0, 0);
            if !Self::x_find_brackets(title, &mut lb_pos, &mut end_pos, &mut eq_pos) {
                append(&title[start_pos..]);
                break;
            }
            if eq_pos < end_pos {
                if lb_pos > start_pos {
                    append(&title[start_pos..lb_pos]);
                }
                let name = NStr::truncate_spaces(&title[lb_pos + 1..eq_pos]);
                let value = NStr::truncate_spaces(&title[eq_pos + 1..end_pos]);
                mods.push((name.to_vec(), value.to_vec()));
            }
            start_pos = end_pos + 1;
        }
        (mods, remainder)
    }

    pub fn has_mods(title: &[u8]) -> bool {
        let mut start_pos = 0;
        while start_pos < title.len() {
            let (mut lb_pos, mut end_pos, mut eq_pos) = (start_pos, 0, 0);
            if !Self::x_find_brackets(title, &mut lb_pos, &mut end_pos, &mut eq_pos) {
                return false;
            }
            if eq_pos < end_pos {
                return true;
            }
            start_pos = end_pos + 1;
        }
        false
    }

    fn x_find_brackets(line: &[u8], start: &mut usize, stop: &mut usize, eq_pos: &mut usize) -> bool {
        // Copied from CSourceModParser
        let mut i = *start;
        *eq_pos = NPOS;
        let mut num_unmatched_left_brackets = 0;
        while i < line.len() {
            match line[i] {
                b'[' => {
                    num_unmatched_left_brackets += 1;
                    if num_unmatched_left_brackets == 1 {
                        *start = i;
                    }
                }
                b'=' => {
                    if num_unmatched_left_brackets > 0 && *eq_pos == NPOS {
                        *eq_pos = i;
                    }
                }
                b']' => {
                    if num_unmatched_left_brackets == 1 {
                        *stop = i;
                        return *eq_pos < *stop;
                    } else if num_unmatched_left_brackets == 0 {
                        return false;
                    }
                    num_unmatched_left_brackets -= 1;
                }
                _ => {}
            }
            i += 1;
        }
        false
    }
}
