//! algo/winmask/seq_masker_istat_ascii: unit counts from the simple text format
use super::seq_masker_istat::{CSeqMaskerIstat, SIstat};
use super::seq_masker_uset_simple::CSeqMaskerUsetSimple;
use ncbi_toolkit::corelib::NPOS;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::{NStr, find_first_not_of, find_first_of};
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, ncbi_getline};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::{NCBI_THROW, STR};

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
    /// Container of the unit counts
    uset: CSeqMaskerUsetSimple,
}

impl CSeqMaskerIstatAscii {
    /// `start_line` is 0 by default in the original.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        name: &string,
        arg_threshold: u32,
        arg_textend: u32,
        arg_max_count: u32,
        arg_use_max_count: u32,
        arg_min_count: u32,
        arg_use_min_count: u32,
        start_line: u32,
    ) -> Result<Self, CException> {
        let mut r = CSeqMaskerIstatAscii {
            m: SIstat::new(arg_threshold, arg_textend, arg_max_count, arg_use_max_count, arg_min_count, arg_use_min_count),
            uset: CSeqMaskerUsetSimple::new(),
        };
        let m = &mut r.m;
        let mut input_stream = CNcbiIstream::ifstream(name);

        if input_stream.fail() {
            NCBI_THROW!(Exception, eStreamOpenFail = "open failed", STR!("could not open ", name));
        }

        let mut start = true;
        let mut linenum = start_line;
        let mut ambig_len = u32::MAX;
        let mut line = string::new();

        for _ in 0..start_line {
            ncbi_getline(&mut input_stream, &mut line, b'\n');
        }

        while !input_stream.fail() {
            line.clear();
            ncbi_getline(&mut input_stream, &mut line, b'\n');
            linenum = linenum.wrapping_add(1);

            if line.is_empty() {
                continue;
            }

            if line[0] == b'#' {
                continue;
            }

            // Check if we have a precomputed parameter.
            if line[0] == b'>' {
                let name_end = find_first_of(&line, b" \t", 0);
                let val_start = find_first_not_of(&line, b" \t", name_end);

                if name_end == NPOS || val_start == NPOS {
                    NCBI_THROW!(Exception, eSyntax = "syntax error", format!("at line {linenum}"));
                }

                let name = &line[1..name_end];

                if name == b"t_threshold" && m.get_threshold() == 0 {
                    m.set_threshold(NStr::string_to_uint(&line[val_start..], 0, 0)?);
                }

                if name == b"t_extend" && m.get_textend() == 0 {
                    m.set_textend(NStr::string_to_uint(&line[val_start..], 0, 0)?);
                }

                if name == b"t_low" {
                    m.set_min_count(NStr::string_to_uint(&line[val_start..], 0, 0)?);
                }

                if name == b"t_high" && m.get_max_count() == 0 {
                    m.set_max_count(NStr::string_to_uint(&line[val_start..], 0, 0)?);
                }

                continue;
            }

            if start {
                start = false;
                r.uset.set_unit_size(NStr::string_to_uint(&line, 0, 10)? as u8);
                continue;
            }

            let unit_start = find_first_not_of(&line, b" \t", 0);
            let unit_end = find_first_of(&line, b" \t", unit_start);
            let cnt_start = find_first_not_of(&line, b" \t", unit_end);

            if unit_start == NPOS || unit_end == NPOS || cnt_start == NPOS {
                NCBI_THROW!(Exception, eSyntax = "syntax error", format!("at line {linenum}"));
            }

            let unit = NStr::string_to_uint(&line[unit_start..unit_end], 0, 16)?;
            let cnt = NStr::string_to_uint(&line[cnt_start..], 0, 10)?;

            if cnt < ambig_len {
                ambig_len = cnt;
                m.set_ambig_unit(unit);
            }

            if cnt >= m.get_min_count() {
                r.uset.add_info(unit, cnt)?;
            }
        }

        let mut bad_param = string::new();

        if m.get_threshold() == 0 {
            bad_param.extend(b"t_threhold ");
        }

        if m.get_textend() == 0 {
            bad_param.extend(b"t_extend ");
        }

        if m.get_max_count() == 0 {
            bad_param.extend(b"t_high ");
        }

        if m.get_min_count() == 0 {
            bad_param.extend(b"t_low ");
        }

        if !bad_param.is_empty() {
            NCBI_THROW!(Exception, eParam = "bad parameter value", bad_param);
        }

        if m.get_use_min_count() == 0 {
            m.set_use_min_count(m.get_min_count().wrapping_add(1) / 2);
        }

        if m.get_use_max_count() == 0 {
            m.set_use_max_count(m.get_max_count());
        }
        Ok(r)
    }
}

impl CSeqMaskerIstat for CSeqMaskerIstatAscii {
    fn base(&self) -> &SIstat {
        &self.m
    }

    fn base_mut(&mut self) -> &mut SIstat {
        &mut self.m
    }

    fn unit_size(&self) -> u8 {
        self.uset.get_unit_size()
    }

    fn trueat(&self, unit: u32) -> Result<u32, CException> {
        Ok(self.uset.get_info(unit))
    }

    #[inline]
    fn at(&self, unit: u32) -> Result<u32, CException> {
        let res = self.uset.get_info(unit);

        if res == 0 || res < self.m.get_min_count() {
            return Ok(self.m.get_use_min_count());
        }

        Ok(if res > self.m.get_max_count() { self.m.get_use_max_count() } else { res })
    }
}
