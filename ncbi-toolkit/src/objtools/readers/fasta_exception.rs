//! objtools/readers/fasta_exception: where the bad residues are.
//!
//! Left out: the exception itself, which only `CFastaReader::fValidate` throws.
use crate::corelib::string;
use crate::objects::TSeqPos;
use std::collections::BTreeMap;
use std::io::Write;

/// map lines to indexes of bad residues on the line
pub type TBadIndexMap = BTreeMap<i32, Vec<TSeqPos>>;

/// `CBadResiduesException::SBadResiduePositions`. Here without the id, which only the exception shows.
#[derive(Default)]
pub struct SBadResiduePositions {
    pub m_BadIndexMap: TBadIndexMap,
}

impl SBadResiduePositions {
    pub fn new(bad_indexes_on_line: Vec<TSeqPos>, line_num: i32) -> Self {
        let mut r = Self::default();
        if !bad_indexes_on_line.is_empty() {
            r.m_BadIndexMap.insert(line_num, bad_indexes_on_line);
        }
        r
    }

    pub fn convert_bad_indexes_to_string(&self, out: &mut string, max_ranges: u32) {
        let mut line_prefix = "";
        let mut i_ranges_found = 0;
        for (line_num, bad_indexes_on_line) in &self.m_BadIndexMap {
            // assert that bad_indexes_on_line is sorted in ascending order
            debug_assert!(bad_indexes_on_line.is_sorted());

            // first is start of range, second is inclusive end of range
            let mut ranges_found: Vec<(TSeqPos, TSeqPos)> = Vec::new();
            for &idx in bad_indexes_on_line {
                // first one
                let Some(back) = ranges_found.last_mut() else {
                    ranges_found.push((idx, idx));
                    i_ranges_found += 1;
                    continue;
                };
                if idx == back.1 + 1 {
                    // extend previous range
                    back.1 += 1;
                    continue;
                }
                if i_ranges_found >= max_ranges {
                    break;
                }
                // create new range
                ranges_found.push((idx, idx));
                i_ranges_found += 1;
            }

            // turn the ranges found on this line into a string
            _ = write!(out, "{line_prefix}On line {line_num}: ");
            line_prefix = ", ";
            let mut pos_prefix = "";
            for range in &ranges_found {
                _ = write!(out, "{pos_prefix}{}", range.0 + 1); // "+1" because 1-based for user
                if range.0 != range.1 {
                    _ = write!(out, "-{}", range.1 + 1);
                }
                pos_prefix = ", ";
            }
            if i_ranges_found > max_ranges {
                out.extend_from_slice(b", and more");
                return;
            }
        }
    }
}
