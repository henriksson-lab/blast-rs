//! algo/winmask/seq_masker_istat_factory: finds the format of a file with unit counts and reads it
//!
//! Left out: settings in percent, and the meta data in front of the counts, which is only skipped.
use super::seq_masker_istat::*;
use super::seq_masker_istat_ascii::CSeqMaskerIstatAscii;
use super::seq_masker_istat_bin::CSeqMaskerIstatBin;
use super::seq_masker_istat_oascii::CSeqMaskerIstatOAscii;
use super::seq_masker_istat_obinary::CSeqMaskerIstatOBinary;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::{NCBI_THROW, STR};

/// Types of unit counts file format.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EStatType {
    eAscii,
    eBinary,
    eOAscii,
    eOBinary,
    eUnknown,
}
use EStatType::*;

pub struct Exception;
impl Exception {
    /// Unknown file format
    pub const eBadFormat: i32 = 0;
    /// Could not create a CSeqMaskerIstat derived object
    pub const eCreateFail: i32 = 1;
    /// Could not open file
    pub const eOpen: i32 = 2;
}

/// Finds the format, and the number of bytes (binary) or lines (text) of meta data in front.
pub fn discover_stat_type(name: &string) -> Result<(EStatType, usize), CException> {
    use std::io::Read;
    use std::os::unix::ffi::OsStrExt;
    let path = std::path::Path::new(std::ffi::OsStr::from_bytes(name));
    let Ok(mut check) = std::fs::File::open(path) else {
        NCBI_THROW!(Exception, eOpen = "open failed", STR!("could not open ", name));
    };

    let mut word = || {
        let mut w = [0; 4];
        check.read_exact(&mut w).ok().map(|_| u32::from_ne_bytes(w))
    };
    let mut first = word();
    let mut skip = 0;
    if first == Some(3) {
        // binary with meta data
        let n = word().unwrap_or(3);
        skip = 8 + n as usize;
        first = SWords::open(name, skip).filter(|s| !s.fail).and_then(|mut s| {
            let w = s.word();
            (!s.fail).then_some(w)
        });
    } else if first.is_some_and(|w| w > 3) {
        // text, maybe with meta data
        let lines = read_lines(name).unwrap_or_default();
        skip = lines.iter().take_while(|l| l.starts_with(b"##")).count();
        let rest = lines[skip..].join(&b'\n');
        first = rest.first_chunk::<4>().map(|x| u32::from_ne_bytes(*x));
    }
    let stat_type = match first {
        None => eUnknown,
        Some(0) => eBinary,
        Some(0x41414141) => eOAscii,
        Some(1 | 2) => eOBinary,
        Some(_) => eAscii,
    };
    Ok((stat_type, skip))
}

/// Create a unit counts container from a file. `m` has the values that replace those of the file, or 0.
pub fn create(name: &string, m: SIstat, use_ba: bool) -> Result<Box<dyn CSeqMaskerIstat>, CException> {
    let x_create = || -> Result<Box<dyn CSeqMaskerIstat>, CException> {
        let (stat_type, skip) = discover_stat_type(name)?;
        Ok(match stat_type {
            eAscii => Box::new(CSeqMaskerIstatAscii::new(name, m, skip)?),
            eBinary => Box::new(CSeqMaskerIstatBin::new(name, m, skip)?),
            eOAscii => Box::new(CSeqMaskerIstatOAscii::new(name, m, skip)?),
            eOBinary => Box::new(CSeqMaskerIstatOBinary::new(name, m, use_ba, skip)?),
            eUnknown => NCBI_THROW!(Exception, eCreateFail = "creation failure", "unrecognized unit counts format"),
        })
    };
    x_create().map_err(|e| {
        let mut r = CException::new(file!(), line!(), "Exception", Exception::eCreateFail, b"could not create a unit counts container".to_vec()).code_string("creation failure");
        r.m_predecessor = Some(Box::new(e));
        r
    })
}
