//! algo/winmask/seq_masker_istat_oascii: unit counts from the optimized text format
use super::seq_masker_istat::*;
use super::seq_masker_istat_obinary::{Exception, x_check_hash, x_check_unit_size};
use super::seq_masker_uset_hash::CSeqMaskerUsetHash;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::{NCBI_THROW, STR};

pub struct CSeqMaskerIstatOAscii {
    m: SIstat,
    uset: CSeqMaskerUsetHash,
}

impl CSeqMaskerIstatOAscii {
    pub fn new(name: &string, m: SIstat, start_line: usize) -> Result<Self, CException> {
        let mut r = CSeqMaskerIstatOAscii { m, uset: CSeqMaskerUsetHash::new() };
        let Some(lines) = read_lines(name) else {
            NCBI_THROW!(Exception, eStreamOpenFail = "open failed", STR!("could not open ", name));
        };
        let mut lines = lines.iter().skip(start_line);

        // The first line identifies the format, the others are parameters
        let mut line = |check: &mut dyn FnMut(&[u8]) -> Result<(), CException>| match lines.next() {
            Some(line) => check(line),
            None => NCBI_THROW!(Exception, eFormat = "format error", "file too short"),
        };
        line(&mut |_| Ok(()))?;
        let mut unit_size = 0;
        line(&mut |l| {
            unit_size = atoi(l) as u8;
            x_check_unit_size(unit_size)
        })?;
        r.uset.set_unit_size(unit_size);
        // hash table parameters
        let mut p = [0u32; 4];
        line(&mut |l| {
            for (p, x) in p.iter_mut().zip(l.split(|c| c.is_ascii_whitespace()).filter(|x| !x.is_empty())) {
                *p = atoi(x) as u32;
            }
            x_check_hash(unit_size, p[1], p[2], p[3])
        })?;
        let [M, k, roff, bc] = p;
        let mut t = [0u32; 4];
        for t in &mut t {
            line(&mut |l| {
                *t = atoi(l) as u32;
                Ok(())
            })?;
        }
        r.m.set_thresholds(t[0], t[1], t[2], t[3]);

        let ht: Vec<u32> = lines.by_ref().take(1 << k).map(|l| atoi(l) as u32).collect();
        if ht.len() < 1 << k {
            NCBI_THROW!(Exception, eFormat = "format error", "not enough lines to fill the hash table");
        }
        r.uset.add_ht_info(k as u8, roff as u8, bc as u8, ht);
        let vt: Vec<u16> = lines.take(M as usize).map(|l| atoi(l) as u16).collect();
        if vt.len() < M as usize {
            NCBI_THROW!(Exception, eFormat = "format error", "not enough lines to fill the values table");
        }
        r.uset.add_vt_info(M, vt);
        Ok(r)
    }
}

impl CSeqMaskerIstat for CSeqMaskerIstatOAscii {
    fn base(&self) -> &SIstat {
        &self.m
    }
    fn unit_size(&self) -> u8 {
        self.uset.unit_size()
    }
    fn trueat(&self, unit: u32) -> Result<u32, CException> {
        self.uset.get_info(unit)
    }
}
