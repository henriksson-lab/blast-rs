//! corelib/ncbitime: `CTime` as far as BLAST databases need it: reading and comparing dates.
//!
//! Formats are simple ones; the time zone, weekday and fraction symbols are not here, and all of
//! year, month and day must be in the format.
use super::ncbiexpt::CException;
use super::ncbistr::NStr;
use crate::{NCBI_THROW, STR};

pub struct CTimeException;
impl CTimeException {
    pub const eArgument: i32 = 0;
    pub const eConvert: i32 = 1;
    pub const eInvalid: i32 = 2;
    pub const eFormat: i32 = 3;
}

/// The order of the members makes the derived comparison that of the original.
#[derive(Clone, Copy, Default, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct CTime {
    year: u32,
    month: u8,
    day: u8,
    hour: u8,
    min: u8,
    sec: u8,
}

const kFormatSymbolsTime: &[u8] = b"yYMbBDdhHmsSlrgGzZwWpPo";

const kMonthAbbr: [&[u8]; 12] = [b"Jan", b"Feb", b"Mar", b"Apr", b"May", b"Jun", b"Jul", b"Aug", b"Sep", b"Oct", b"Nov", b"Dec"];
const kMonthFull: [&[u8]; 12] = [
    b"January", b"February", b"March", b"April", b"May", b"June", b"July", b"August", b"September", b"October", b"November", b"December",
];
const s_DaysInMonth: [u8; 12] = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];

fn CHECK_RANGE2(value: i64, what: &str, min: i64, max: i64) -> Result<(), CException> {
    if value < min || value > max {
        NCBI_THROW!(CTimeException, eArgument, format!("{what} value '{value}' is out of range"));
    }
    Ok(())
}

fn isspace(c: Option<&u8>) -> bool {
    matches!(c, Some(b' ' | b'\t'..=b'\r'))
}

fn starts_nocase(s: &[u8], name: &[u8]) -> bool {
    s.len() >= name.len() && s[..name.len()].eq_ignore_ascii_case(name)
}

impl CTime {
    /// An empty string gives an empty time.
    pub fn from_string(str: &[u8], fmt: &[u8]) -> Result<Self, CException> {
        let mut t = CTime::default();
        if str.is_empty() {
            return Ok(t);
        }

        #[derive(PartialEq)]
        enum EHourFormat {
            e24,
            eAM,
            ePM,
        }
        let mut hour_format = EHourFormat::e24;
        let mut is_12hour = false;
        let mut is_format_space = false;
        let mut sss = str;
        let mut fff = 0;

        while fff < fmt.len() {
            let f = fmt[fff];

            // White space processing

            // Skip space symbols in format string
            if isspace(Some(&f)) {
                is_format_space = true;
                fff += 1;
                continue;
            }
            // match spaces
            if isspace(sss.first()) != is_format_space {
                break; // error: non-matching spaces
            }
            while isspace(sss.first()) {
                sss = &sss[1..];
            }
            is_format_space = false;

            // Each symbol can be a format symbol.
            if !kFormatSymbolsTime.contains(&f) {
                // Match non-format symbols
                if Some(&f) == sss.first() {
                    sss = &sss[1..];
                    fff += 1;
                    continue;
                }
                break; // error: non-matching symbols
            }

            // Process format symbols

            match f {
                // Month
                b'b' | b'B' => {
                    let names = if f == b'b' { &kMonthAbbr } else { &kMonthFull };
                    if let Some(i) = names.iter().position(|name| starts_nocase(sss, name)) {
                        sss = &sss[names[i].len()..];
                        t.month = i as u8 + 1;
                    }
                }
                // AM/PM modifier
                b'p' | b'P' => {
                    if starts_nocase(sss, b"AM") {
                        hour_format = EHourFormat::eAM;
                        sss = &sss[2..];
                    } else if starts_nocase(sss, b"PM") {
                        hour_format = EHourFormat::ePM;
                        sss = &sss[2..];
                    }
                }
                // Other format symbols -- read the next data ingredient
                _ => {
                    let max = if f == b'Y' { 4 } else { 2 };
                    let len = sss.iter().take(max).take_while(|c| c.is_ascii_digit()).count();
                    let mut value = NStr::string_to_int8(&sss[..len], 0, 10)?;
                    sss = &sss[len..];

                    match f {
                        b'Y' | b'y' => {
                            if f == b'y' {
                                value += if value < 50 { 2000 } else { 1900 };
                            }
                            CHECK_RANGE2(value, "Year", 1583, i32::MAX as i64)?;
                            t.year = value as u32 & 0xFFF;
                        }
                        b'M' => {
                            CHECK_RANGE2(value, "Month", 1, 12)?;
                            t.month = value as u8;
                        }
                        b'D' | b'd' => {
                            CHECK_RANGE2(value, "Day", 1, 31)?;
                            t.day = value as u8;
                        }
                        b'h' => {
                            CHECK_RANGE2(value, "Hour", 0, 23)?;
                            t.hour = value as u8;
                        }
                        b'H' => {
                            CHECK_RANGE2(value, "Hour", 0, 12)?;
                            t.hour = (value % 12) as u8;
                            is_12hour = true;
                        }
                        b'm' => {
                            CHECK_RANGE2(value, "Minute", 0, 59)?;
                            t.min = value as u8;
                        }
                        b's' => {
                            CHECK_RANGE2(value, "Second", 0, 61)?;
                            t.sec = value as u8;
                        }
                        _ => NCBI_THROW!(CTimeException, eFormat, STR!("Format '", fmt, "' has incorrect format symbol '", [f], "'")),
                    }
                }
            }
            fff += 1;
        }

        // Correct 12-hour time if needed
        if is_12hour && hour_format == EHourFormat::ePM {
            t.hour += 12;
        }

        // Skip all remaining white spaces in the string
        if is_format_space {
            while isspace(sss.first()) {
                sss = &sss[1..];
            }
        }

        if fff < fmt.len() {
            NCBI_THROW!(CTimeException, eFormat, STR!("Time string '", str, "' is too short for time format '", fmt, "'"));
        }
        if !sss.is_empty() {
            NCBI_THROW!(CTimeException, eFormat, STR!("Time string '", str, "' is too long for time format '", fmt, "'"));
        }

        // Validate time value
        if !t.is_valid() {
            NCBI_THROW!(CTimeException, eConvert, STR!("Unable to convert string '", str, "' to CTime"));
        }
        Ok(t)
    }

    pub fn is_empty(&self) -> bool {
        *self == CTime::default()
    }

    pub fn is_leap(&self) -> bool {
        self.year % 4 == 0 && self.year % 100 != 0 || self.year % 400 == 0
    }

    pub fn is_valid(&self) -> bool {
        if self.is_empty() {
            return true;
        }
        if self.year < 1583 || self.month < 1 || self.month > 12 {
            return false;
        }
        let days = if self.month == 2 && self.is_leap() { 29 } else { s_DaysInMonth[self.month as usize - 1] };
        self.day >= 1 && self.day <= days && self.hour <= 23 && self.min <= 59 && self.sec <= 61
    }

    /// Year, month, day, hour, minute, second.
    pub fn parts(&self) -> (u32, u8, u8, u8, u8, u8) {
        (self.year, self.month, self.day, self.hour, self.min, self.sec)
    }
}
