//! algo/winmask/seq_masker_istat_ascii: unit counts from the simple text format
use super::seq_masker_istat::*;
use super::seq_masker_uset_simple::CSeqMaskerUsetSimple;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::NPOS;
use crate::corelib::ncbistr::{NStr, find_first_not_of, find_first_of};
use crate::corelib::string;
use crate::{NCBI_THROW, STR};

pub struct Exception;
impl Exception {
    /// File open failure
    pub const eStreamOpenFail: i32 = 0;
    /// Bad syntax
    pub const eSyntax: i32 = 1;
    /// Can not deduce the value of one or more score parameters
    pub const eParam: i32 = 2;
}

pub struct CSeqMaskerIstatAscii {
    m: SIstat,
    uset: CSeqMaskerUsetSimple,
}

impl CSeqMaskerIstatAscii {
    pub fn new(name: &string, m: SIstat, start_line: usize) -> Result<Self, CException> {
        let mut r = CSeqMaskerIstatAscii { m, uset: CSeqMaskerUsetSimple::new() };
        let Some(lines) = read_lines(name) else {
            NCBI_THROW!(Exception, eStreamOpenFail = "open failed", STR!("could not open ", name));
        };

        let mut start = true;
        for (i, line) in lines.iter().enumerate().skip(start_line) {
            let linenum = i + 1;
            if line.is_empty() || line[0] == b'#' {
                continue;
            }

            if line[0] == b'>' {
                let name_end = find_first_of(line, b" \t", 0);
                let val_start = find_first_not_of(line, b" \t", name_end);
                if name_end == NPOS || val_start == NPOS {
                    NCBI_THROW!(Exception, eSyntax = "syntax error", format!("at line {linenum}"));
                }
                let value = |line: &[u8]| NStr::string_to_uint(&line[val_start..], 0, 0);
                match &line[1..name_end] {
                    b"t_threshold" if r.m.threshold == 0 => r.m.threshold = value(line)?,
                    b"t_extend" if r.m.textend == 0 => r.m.textend = value(line)?,
                    b"t_low" => r.m.set_min_count(value(line)?),
                    b"t_high" if r.m.max_count == 0 => r.m.max_count = value(line)?,
                    _ => {}
                }
                continue;
            }

            if start {
                start = false;
                r.uset.set_unit_size(NStr::string_to_uint(line, 0, 10)? as u8);
                continue;
            }

            let unit_start = find_first_not_of(line, b" \t", 0);
            let unit_end = find_first_of(line, b" \t", unit_start);
            let cnt_start = find_first_not_of(line, b" \t", unit_end);
            if unit_start == NPOS || unit_end == NPOS || cnt_start == NPOS {
                NCBI_THROW!(Exception, eSyntax = "syntax error", format!("at line {linenum}"));
            }
            let unit = NStr::string_to_uint(&line[unit_start..unit_end], 0, 16)?;
            let cnt = NStr::string_to_uint(&line[cnt_start..], 0, 10)?;
            if cnt >= r.m.min_count {
                r.uset.add_info(unit, cnt)?;
            }
        }

        let mut bad_param = string::new();
        for (v, name) in [(r.m.threshold, "t_threhold "), (r.m.textend, "t_extend "), (r.m.max_count, "t_high "), (r.m.min_count, "t_low ")] {
            if v == 0 {
                bad_param.extend_from_slice(name.as_bytes());
            }
        }
        if !bad_param.is_empty() {
            NCBI_THROW!(Exception, eParam = "bad parameter value", bad_param);
        }
        r.m.set_use_counts();
        Ok(r)
    }
}

impl CSeqMaskerIstat for CSeqMaskerIstatAscii {
    fn base(&self) -> &SIstat {
        &self.m
    }
    fn unit_size(&self) -> u8 {
        self.uset.get_unit_size()
    }
    fn trueat(&self, unit: u32) -> Result<u32, CException> {
        Ok(self.uset.get_info(unit))
    }
}
