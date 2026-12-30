//! algo/winmask/seq_masker_istat_factory: finds the format of a file with unit counts and reads it
use super::seq_masker_istat::{CSeqMaskerIstat, SIstringstream};
use super::seq_masker_istat_ascii::CSeqMaskerIstatAscii;
use super::seq_masker_istat_bin::CSeqMaskerIstatBin;
use super::seq_masker_istat_oascii::CSeqMaskerIstatOAscii;
use super::seq_masker_istat_obinary::CSeqMaskerIstatOBinary;
use super::seq_masker_ostat::STAT_ALGO_COMPONENT_NAME;
use super::seq_masker_version::CSeqMaskerVersion;
use ncbi_toolkit::corelib::NPOS;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CFile;
use ncbi_toolkit::corelib::ncbistr::{NStr, find_first_not_of, find_first_of};
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, ncbi_getline};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::{NCBI_THROW, STR};

/// Types of unit counts file format.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EStatType {
    /// ASCII
    eAscii,
    /// binary
    eBinary,
    /// optimized ASCII
    eOAscii,
    /// optimized binary
    eOBinary,
    /// unknown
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

/// Reads the meta data of a binary file: strings that end with 0. `skip` becomes the number of bytes before the counts. False if
/// the file isn't binary.
fn CheckBin(name: &string, md: &mut Vec<string>, skip: &mut usize) -> bool {
    *skip = 0;
    let mut input_stream = CNcbiIstream::ifstream(name);

    if !input_stream.fail() {
        let mut word = [0u8; 4];
        input_stream.read(&mut word);

        if u32::from_ne_bytes(word) == 3 {
            *skip = 8;
            input_stream.read(&mut word);
            let word = u32::from_ne_bytes(word) as usize;
            *skip += word;
            let mut data = vec![0u8; word + 2];
            input_stream.read(&mut data[..word]);

            let mut d = &data[..];
            while d[0] != 0 {
                let len = d.iter().position(|c| *c == 0).expect("ends with zeros");
                md.push(d[..len].to_vec());
                d = &d[len + 1..];
            }
            return true;
        } else {
            return u32::from_ne_bytes(word) < 3;
        }
    }
    false
}

fn GetMetaDataLines(name: &string, md: &mut Vec<string>, skip: &mut usize) {
    if !CFile::new(name).exists() {
        return;
    }
    if CheckBin(name, md, skip) {
        return;
    }

    let mut check = CNcbiIstream::ifstream(name);
    let mut line = string::new();

    while !check.fail() {
        ncbi_getline(&mut check, &mut line, b'\n');

        if line.starts_with(b"##") {
            md.push(line.clone());
        } else {
            break;
        }
    }
}

fn ExtractStatAlgoVersion(md: &[string], ver: &mut CSeqMaskerVersion) -> Result<(), CException> {
    const DIGITS: &[u8] = b"0123456789";
    for i in md {
        let mut p = find_first_of(i, b":", 2);

        if p != NPOS && &i[2..p] == STAT_ALGO_COMPONENT_NAME.as_bytes() {
            let mut pp = p + 1;
            p = find_first_of(i, b".", pp);
            if p == NPOS {
                continue;
            }
            let t = &i[pp..p];
            if find_first_not_of(t, DIGITS, 0) != NPOS {
                continue;
            }
            let major = NStr::string_to_int(t, 0, 10)?;

            pp = p + 1;
            p = find_first_of(i, b".", pp);
            if p == NPOS {
                continue;
            }
            let t = &i[pp..p];
            if find_first_not_of(t, DIGITS, 0) != NPOS {
                continue;
            }
            let minor = NStr::string_to_int(t, 0, 10)?;

            let t = &i[p + 1..];
            if find_first_not_of(t, DIGITS, 0) != NPOS {
                continue;
            }
            let patch = NStr::string_to_int(t, 0, 10)?;
            *ver = CSeqMaskerVersion::new(STAT_ALGO_COMPONENT_NAME, major, minor, patch, "");
            return Ok(());
        }
    }
    Ok(())
}

fn ExtractMetaDataStr(md: &[string]) -> string {
    for i in md {
        let pos = find_first_of(i, b":", 2);

        if pos != NPOS && &i[2..pos] == b"note" {
            return i[pos + 1..].to_vec();
        }
    }
    string::new()
}

fn s_GetCountByPct(pct: f64, count_map: &[f64]) -> u32 {
    for (i, v) in count_map.iter().enumerate() {
        if *v >= pct {
            return i as u32;
        }
    }
    count_map.len() as u32 - 1
}

pub struct CSeqMaskerIstatFactory;

impl CSeqMaskerIstatFactory {
    /// `DiscoverStatType(name, md, skip)`: also gives the lines or strings of meta data, and their size in a binary file.
    fn discover_stat_type_md(name: &string, md: &mut Vec<string>, skip: &mut usize) -> Result<EStatType, CException> {
        GetMetaDataLines(name, md, skip);
        let mut check = CNcbiIstream::ifstream(name);

        if check.fail() {
            NCBI_THROW!(Exception, eOpen = "open failed", STR!("could not open ", name));
        }

        if *skip > 0 {
            check.read(&mut vec![0; *skip]);
        } else if !md.is_empty() {
            let mut line = string::new();
            for _ in 0..md.len() {
                ncbi_getline(&mut check, &mut line, b'\n');
            }
        }

        if !check.fail() {
            let mut data = [0u8; 4];
            check.read(&mut data);

            if !check.fail() {
                return Ok(match u32::from_ne_bytes(data) {
                    0 => eBinary,
                    0x41414141 => eOAscii,
                    1 | 2 => eOBinary,
                    _ => eAscii,
                });
            }
        }
        Ok(eUnknown)
    }

    /// Finds the format of a file with unit counts.
    pub fn discover_stat_type(name: &string) -> Result<EStatType, CException> {
        let mut skip = 0;
        let mut md = Vec::new();
        Self::discover_stat_type_md(name, &mut md, &mut skip)
    }

    /// Create a unit counts container from a file. The arguments replace the values of the file unless they are 0. The last four are
    /// -1.0 by default in the original.
    #[allow(clippy::too_many_arguments)]
    pub fn create(
        name: &string,
        threshold: u32,
        textend: u32,
        max_count: u32,
        use_max_count: u32,
        min_count: u32,
        use_min_count: u32,
        use_ba: bool,
        min_pct: f64,
        extend_pct: f64,
        thres_pct: f64,
        max_pct: f64,
    ) -> Result<Box<dyn CSeqMaskerIstat>, CException> {
        Self::x_create(name, threshold, textend, max_count, use_max_count, min_count, use_min_count, use_ba, min_pct, extend_pct, thres_pct, max_pct).map_err(|e| {
            if e.is_std() {
                CException::new(file!(), line!(), "Exception", Exception::eCreateFail, STR!("could not create a unit counts container: ", e.what())).code_string("creation failure")
            } else {
                e.rethrow(file!(), line!(), "Exception", Exception::eCreateFail, "creation failure", STR!("could not create a unit counts container"))
            }
        })
    }

    /// The `try` block of `create()`
    #[allow(clippy::too_many_arguments)]
    fn x_create(
        name: &string,
        mut threshold: u32,
        mut textend: u32,
        mut max_count: u32,
        use_max_count: u32,
        mut min_count: u32,
        use_min_count: u32,
        use_ba: bool,
        min_pct: f64,
        extend_pct: f64,
        thres_pct: f64,
        max_pct: f64,
    ) -> Result<Box<dyn CSeqMaskerIstat>, CException> {
        // `line.substr(7, line.size() - 7)`
        let substr7 = |line: &string| line.get(7..).map(|s| s.to_vec()).ok_or_else(|| CException::new(file!(), line!(), "out_of_range", 0, b"basic_string".to_vec()));

        let mut skip = 0;
        let mut md = Vec::new();
        let stat_type = Self::discover_stat_type_md(name, &mut md, &mut skip)?;

        let mut max_map_count = 0u32;
        let mut count_map: Vec<f64> = Vec::new();

        if stat_type == eAscii || stat_type == eOAscii {
            for line in &md {
                if line.starts_with(b"##pct:") {
                    let s = substr7(line)?;
                    let mut iss = SIstringstream::new(&s);
                    iss.get_uint4();
                    let pct = iss.get_double().unwrap_or(0.0);
                    count_map.push(pct);
                }
            }

            max_map_count = (count_map.len() as u32).wrapping_sub(1);
        }

        if stat_type == eBinary || stat_type == eOBinary {
            for line in &md {
                if line.starts_with(b"##pct:") {
                    let s = substr7(line)?;
                    let mut iss = SIstringstream::new(&s);
                    max_map_count = iss.get_uint4().unwrap_or(0);
                    count_map.resize(max_map_count.wrapping_add(1) as usize, 0.0);

                    for pct in &mut count_map {
                        if let Some(v) = iss.get_double() {
                            *pct = v;
                        }
                    }

                    break;
                }
            }
        }

        if count_map.is_empty() {
            let mut pname = "";

            if min_pct >= 0.0 {
                pname = " min_pct";
            } else if extend_pct >= 0.0 {
                pname = " extend_pct";
            } else if thres_pct >= 0.0 {
                pname = " thres_pct";
            } else if max_pct >= 0.0 {
                pname = " max_pct";
            }

            if !pname.is_empty() {
                err_post(eDiag_Warning, &STR!("counts file contains no percentage information;", pname, " settings will not be applied"));
            }
        } else {
            if min_pct >= 0.0 {
                min_count = s_GetCountByPct(min_pct, &count_map);
            }
            if extend_pct >= 0.0 {
                textend = s_GetCountByPct(extend_pct, &count_map);
            }
            if thres_pct >= 0.0 {
                threshold = s_GetCountByPct(thres_pct, &count_map);
            }
            if max_pct >= 0.0 {
                max_count = s_GetCountByPct(max_pct, &count_map);
            }
        }

        let mut res: Box<dyn CSeqMaskerIstat> = match stat_type {
            eAscii => Box::new(CSeqMaskerIstatAscii::new(name, threshold, textend, max_count, use_max_count, min_count, use_min_count, md.len() as u32)?),
            eBinary => Box::new(CSeqMaskerIstatBin::new(name, threshold, textend, max_count, use_max_count, min_count, use_min_count, skip as u32)?),
            eOAscii => Box::new(CSeqMaskerIstatOAscii::new(name, threshold, textend, max_count, use_max_count, min_count, use_min_count, md.len() as u32)?),
            eOBinary => Box::new(CSeqMaskerIstatOBinary::new(name, threshold, textend, max_count, use_max_count, min_count, use_min_count, use_ba, skip as u32)?),
            eUnknown => NCBI_THROW!(Exception, eCreateFail = "creation failure", "unrecognized unit counts format"),
        };

        {
            let md_str = ExtractMetaDataStr(&md);
            let mut ver = CSeqMaskerVersion::new(STAT_ALGO_COMPONENT_NAME, 1, 0, 0, "");
            ExtractStatAlgoVersion(&md, &mut ver)?;
            res.base_mut().set_stat_algo_version(ver);
            if !md_str.is_empty() {
                res.base_mut().set_metadata(md_str);
            }
        }

        res.base_mut().set_max_map_count(max_map_count);
        res.base_mut().set_count_map(count_map);
        Ok(res)
    }
}
