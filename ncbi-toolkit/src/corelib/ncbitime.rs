//! corelib/ncbitime: `CTime` as far as BLAST databases need it: reading, writing and comparing dates; `CStopWatch`.
//!
//! Formats are simple ones; the fraction symbols and offsets of time zones are not here, `Z` can only be read, and to read a date all of
//! year, month and day must be in the format.
use crate::c_compat::path_of_bytes;
use super::ncbiexpt::CException;
use super::ncbistr::NStr;
use super::string;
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
    nanosec: u32,
}

const kFormatSymbolsTime: &[u8] = b"yYMbBDdhHmsSlrgGzZwWpPo";

const kMonthAbbr: [&[u8]; 12] = [b"Jan", b"Feb", b"Mar", b"Apr", b"May", b"Jun", b"Jul", b"Aug", b"Sep", b"Oct", b"Nov", b"Dec"];
const kMonthFull: [&[u8]; 12] = [
    b"January", b"February", b"March", b"April", b"May", b"June", b"July", b"August", b"September", b"October", b"November", b"December",
];
const kWeekdayAbbr: [&[u8]; 7] = [b"Sun", b"Mon", b"Tue", b"Wed", b"Thu", b"Fri", b"Sat"];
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
                // Day of week
                b'w' => {
                    if let Some(name) = kWeekdayAbbr.iter().find(|name| starts_nocase(sss, name)) {
                        sss = &sss[name.len()..];
                    }
                }
                // Timezone (UTC time)
                b'Z' => {
                    if starts_nocase(sss, b"UTC") || starts_nocase(sss, b"GMT") {
                        sss = &sss[3..];
                    } else if sss.first() == Some(&b'Z') {
                        sss = &sss[1..];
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

    /// 0 for Sunday
    pub fn day_of_week(&self) -> usize {
        let (y, m) = if self.month <= 2 { (self.year - 1, self.month as u32 + 12) } else { (self.year, self.month as u32) };
        // Zeller's congruence, where 0 is Saturday
        ((self.day as u32 + 13 * (m + 1) / 5 + y + y / 4 - y / 100 + y / 400 + 6) % 7) as usize
    }

    /// `ctime()` of now: "Fri Jan  1 12:00:00 2027\n"
    pub fn ctime() -> string {
        let t = Self::current();
        let weekday = kWeekdayAbbr[t.day_of_week()];
        let month = kMonthAbbr[t.month as usize - 1];
        STR!(weekday, " ", month, format!(" {:>2} {:02}:{:02}:{:02} {}\n", t.day, t.hour, t.min, t.sec, t.year))
    }

    /// `CTime(CTime::eCurrent)`: local time
    pub fn current() -> Self {
        let t = super::platform::local_time();
        CTime { year: t.year, month: t.month, day: t.day, hour: t.hour, min: t.min, sec: t.sec, nanosec: 0 }
    }

    /// The time of `CDirEntry(path).GetTime()`, `ToUniversalTime()`
    pub fn from_file(path: &[u8]) -> Option<Self> {
        let st = std::fs::metadata(path_of_bytes(path)).ok()?;
        let (seconds, nanosec) = super::platform::modification_time(&st)?;
        Some(Self::from_seconds(seconds, nanosec))
    }

    /// `gmtime()`
    fn from_seconds(seconds: i64, nanosec: u32) -> Self {
        let (days, rest) = (seconds.div_euclid(86400), seconds.rem_euclid(86400) as u32);
        // Years from March on, in eras of 400 years, which have 146097 days
        let days = days + 719468;
        let (era, day) = (days.div_euclid(146097), days.rem_euclid(146097));
        let year = (day - day / 1460 + day / 36524 - day / 146096) / 365;
        let day = day - (365 * year + year / 4 - year / 100);
        let month = (5 * day + 2) / 153;
        let day = day - (153 * month + 2) / 5 + 1;
        let month = if month < 10 { month + 3 } else { month - 9 };
        let year = era * 400 + year + (month <= 2) as i64;
        CTime { year: year as u32, month: month as u8, day: day as u8, hour: (rest / 3600) as u8, min: (rest / 60 % 60) as u8, sec: (rest % 60) as u8, nanosec }
    }

    /// `AsString()`; the default format of the original is `kDefaultFormatTime`.
    pub fn as_string(&self, fmt: &[u8]) -> Result<string, CException> {
        if !self.is_valid() {
            NCBI_THROW!(CTimeException, eInvalid, format!("Invalid time {self:?}"));
        }
        if self.is_empty() {
            return Ok(string::new());
        }
        let mut str = string::with_capacity(64);
        let mut add = |s: String| str.extend_from_slice(s.as_bytes());
        for &it in fmt {
            match it {
                b'y' => add(format!("{:02}", self.year % 100)),
                b'Y' => add(format!("{:04}", self.year)),
                b'M' => add(format!("{:02}", self.month)),
                b'b' => add(String::from_utf8_lossy(kMonthAbbr[self.month as usize - 1]).into()),
                b'B' => add(String::from_utf8_lossy(kMonthFull[self.month as usize - 1]).into()),
                b'D' => add(format!("{:02}", self.day)),
                b'd' => add(format!("{}", self.day)),
                b'h' => add(format!("{:02}", self.hour)),
                b'H' => add(format!("{:02}", (self.hour + 11) % 12 + 1)),
                b'm' => add(format!("{:02}", self.min)),
                b's' => add(format!("{:02}", self.sec)),
                b'w' => add(String::from_utf8_lossy(kWeekdayAbbr[self.day_of_week()]).into()),
                b'p' => add(if self.hour < 12 { "am" } else { "pm" }.into()),
                b'P' => add(if self.hour < 12 { "AM" } else { "PM" }.into()),
                b'l' | b'r' | b'S' | b'G' | b'g' | b'o' | b'z' | b'Z' | b'W' => {
                    NCBI_THROW!(CTimeException, eFormat, "Format symbol is not supported here")
                }
                _ => add((it as char).into()),
            }
        }
        Ok(str)
    }
}

/// The default format of a time
pub const kDefaultFormatTime: &[u8] = b"M/D/Y h:m:s";

/// `CDeadline(seconds)`
#[derive(Clone, Copy)]
pub struct CDeadline(std::time::Instant);

impl CDeadline {
    pub fn new(seconds: u32) -> Self {
        CDeadline(std::time::Instant::now() + std::time::Duration::from_secs(seconds as u64))
    }

    pub fn is_expired(&self) -> bool {
        std::time::Instant::now() >= self.0
    }
}

/// The state of a `CStopWatch`
#[derive(Clone, Copy, PartialEq)]
pub enum EStart {
    /// Start timer immediately after creating.
    eStart,
    /// Do not start timer, just create it.
    eStop,
}

/// Measures the time between its starts and stops.
pub struct CStopWatch {
    m_Start: std::time::Instant,
    /// Accumulated elapsed time, in seconds
    m_Total: f64,
    m_State: EStart,
}

impl CStopWatch {
    pub fn new(state: EStart) -> Self {
        CStopWatch { m_Start: std::time::Instant::now(), m_Total: 0.0, m_State: state }
    }

    /// Start the timer. Does nothing if it runs already.
    pub fn start(&mut self) {
        if self.m_State == EStart::eStart {
            return;
        }
        self.m_Start = std::time::Instant::now();
        self.m_State = EStart::eStart;
    }

    /// Return time elapsed since the first start, without that when it was stopped, in seconds.
    pub fn elapsed(&self) -> f64 {
        if self.m_State == EStart::eStop {
            return self.m_Total;
        }
        self.m_Total + self.m_Start.elapsed().as_secs_f64()
    }

    /// Suspend the timer.
    pub fn stop(&mut self) {
        if self.m_State == EStart::eStop {
            return;
        }
        self.m_State = EStart::eStop;
        self.m_Total += self.m_Start.elapsed().as_secs_f64();
    }

    /// The elapsed time for a reader: `CTimeSpan(Elapsed()).AsSmartString(flags)`
    pub fn as_smart_string(&self, flags: TSmartStringFlags) -> Result<string, CException> {
        CTimeSpan::from_seconds(self.elapsed())?.as_smart_string(flags)
    }
}

/// `CTimeSpan::TSmartStringFlags`
pub type TSmartStringFlags = u32;
/// Be as smart as possible (the default)
pub const fSS_Smart: TSmartStringFlags = 1 << 16;
/// Mask of the precision flags; the others than `fSS_Smart` are not ported
const fSS_PrecisionMask: TSmartStringFlags = 0x1FFFF;
pub const fSS_Round: TSmartStringFlags = 1 << 20;
pub const fSS_Trunc: TSmartStringFlags = 1 << 21;
pub const fSS_NoSkipZero: TSmartStringFlags = 1 << 22;
pub const fSS_SkipZero: TSmartStringFlags = 1 << 23;
/// Use short names of units
pub const fSS_Short: TSmartStringFlags = 1 << 24;
/// Use full names of units
pub const fSS_Full: TSmartStringFlags = 1 << 25;

const kNanoSecondsPerSecond: i64 = 1000000000;
const kAverageSecondsPerYear: i64 = 31556952;
const kAverageSecondsPerMonth: i64 = kAverageSecondsPerYear / 12;

const eYear: usize = 0;
const eMonth: usize = 1;
const eDay: usize = 2;
const eHour: usize = 3;
const eMinute: usize = 4;
const eSecond: usize = 5;
const eMillisecond: usize = 6;
const eMicrosecond: usize = 7;
const eNanosecond: usize = 8;

/// Full and short names of the units
const kUnitNames: [(&str, &str); 9] = [
    ("year", "y"),
    ("month", "mo"),
    ("day", "d"),
    ("hour", "h"),
    ("minute", "m"),
    ("second", "s"),
    ("millisecond", "ms"),
    ("microsecond", "us"),
    ("nanosecond", "ns"),
];

/// Seconds in the units from the year to the second
const kTimeSpanUnitMultipliers: [i64; 6] = [kAverageSecondsPerYear, kAverageSecondsPerMonth, 24 * 3600, 3600, 60, 1];

/// A length of time. Only what `AsSmartString` needs without a fixed precision.
#[derive(Clone, Copy, PartialEq, PartialOrd)]
pub struct CTimeSpan {
    m_Sec: i64,
    m_NanoSec: i64,
}

impl CTimeSpan {
    /// `CTimeSpan(double seconds)`
    pub fn from_seconds(seconds: f64) -> Result<Self, CException> {
        if seconds < i64::MIN as f64 || seconds > i64::MAX as f64 {
            NCBI_THROW!(CTimeException, eConvert, format!("Value {seconds} is too big to convert to CTimeSpan"));
        }
        let sec = seconds as i64;
        Ok(CTimeSpan { m_Sec: sec, m_NanoSec: ((seconds - sec as f64) * kNanoSecondsPerSecond as f64) as i64 }.x_normalize())
    }

    fn x_normalize(mut self) -> Self {
        self.m_Sec += self.m_NanoSec / kNanoSecondsPerSecond;
        self.m_NanoSec %= kNanoSecondsPerSecond;
        // If signs are different then make timespan correct
        if self.m_Sec > 0 && self.m_NanoSec < 0 {
            self.m_Sec -= 1;
            self.m_NanoSec += kNanoSecondsPerSecond;
        } else if self.m_Sec < 0 && self.m_NanoSec > 0 {
            self.m_Sec += 1;
            self.m_NanoSec -= kNanoSecondsPerSecond;
        }
        self
    }

    fn x_add(self, sec: i64, nano: i64) -> Self {
        CTimeSpan { m_Sec: self.m_Sec + sec, m_NanoSec: self.m_NanoSec + nano }.x_normalize()
    }

    fn x_as_smart_string_smart_big(&self, flags: TSmartStringFlags) -> string {
        // Make a copy (for rounding)
        let mut ts = *self;

        // Round time span if necessary
        if flags & fSS_Round != 0 {
            let sec = self.m_Sec;
            // Find first significant value
            let mut adjust_level = eYear;
            while adjust_level < eSecond {
                if sec >= kTimeSpanUnitMultipliers[adjust_level] {
                    break;
                }
                adjust_level += 1;
            }
            // Smart mode for big time spans rounds to the next level
            adjust_level += 1;
            ts = match adjust_level {
                eMonth => ts.x_add(15 * 24 * 3600, 0),
                eDay => ts.x_add(12 * 3600, 0),
                eHour => ts.x_add(30 * 60, 0),
                eMinute => ts.x_add(30, 0),
                eSecond => ts.x_add(0, kNanoSecondsPerSecond / 2),
                _ => ts, // nothing to do
            };
        }

        // Prepare data
        let mut span = [0; 6];
        let mut sec = ts.m_Sec;
        for (value, seconds) in span.iter_mut().zip(kTimeSpanUnitMultipliers) {
            *value = sec / seconds;
            sec %= seconds;
        }

        // Result string
        let mut result = String::new();
        // Find first significant value
        let mut start = 0;
        while start < 5 {
            if span[start] != 0 {
                break;
            }
            start += 1;
        }
        // Max position to print: only two values
        let prec = if start == eSecond { start } else { start + 1 };

        while start <= prec {
            let val = span[start];
            // Skip all zero parts of the time span
            if val == 0 {
                start += 1;
                continue;
            }
            if !result.is_empty() {
                result += " ";
            }
            result += &val.to_string();
            if flags & fSS_Full != 0 {
                result += " ";
                result += kUnitNames[start].0;
                if val != 1 {
                    result += "s";
                }
            } else {
                result += kUnitNames[start].1;
            }
            start += 1;
        }
        result.into_bytes()
    }

    fn x_as_smart_string_smart_small(&self, flags: TSmartStringFlags) -> string {
        // Get timespan components
        let sec = self.m_Sec % 60;
        let nanoseconds = self.m_NanoSec;
        let milli = nanoseconds / 1000000;
        let micro = nanoseconds / 1000 % 1000;
        let nano = nanoseconds % 1000;

        // Find the first and second significant values, with 3 digits together
        let (mut unit, mut v1, mut v2);
        if sec != 0 {
            (unit, v1, v2) = (eSecond, sec, milli);
        } else if milli != 0 {
            (unit, v1, v2) = (eMillisecond, milli, micro);
        } else if micro != 0 {
            (unit, v1, v2) = (eMicrosecond, micro, nano);
        } else if nano != 0 {
            (unit, v1, v2) = (eNanosecond, nano, 0);
        } else {
            return if flags & fSS_Full != 0 { b"0 seconds".to_vec() } else { b"0s".to_vec() };
        }

        // Compose result string
        let mut result = v1.to_string();
        let mut plural = v1 != 1;
        let mut len = result.len();

        // Round time span if necessary
        if flags & fSS_Round != 0 {
            v2 += match len {
                1 => 5,
                2 => 50,
                _ => 500,
            };
            // Recalculate the first value
            if v2 > 999 {
                v1 += 1;
                v2 = 0;
                if unit == eSecond {
                    if v1 > 59 {
                        return if flags & fSS_Full != 0 { b"1 minute".to_vec() } else { b"1m".to_vec() };
                    }
                } else if v1 > 999 {
                    v1 = 1;
                    unit -= 1;
                }
                // Recompose the string
                result = v1.to_string();
                plural = v1 != 1;
                len = result.len();
            }
        }

        // Add second value if needed
        if v2 != 0 && len < 3 {
            let mut n = v2 / 10; // 2 digits after dot
            if len == 2 {
                n /= 10; // 1 digit after dot
            }
            if n != 0 {
                result += ".";
                result += &n.to_string();
                plural = true;
            }
        }

        // Add unit name
        if flags & fSS_Full != 0 {
            result += " ";
            result += kUnitNames[unit].0;
            if plural {
                result += "s";
            }
        } else {
            result += kUnitNames[unit].1;
        }
        result.into_bytes()
    }

    /// Get string representation of time span closest to what people would say, e.g. "1.25 seconds". The first number after the
    /// dot is lost if it is 0 ("1.5" for 1.05), as in the original. The flags for a fixed precision are not ported.
    pub fn as_smart_string(&self, mut flags: TSmartStringFlags) -> Result<string, CException> {
        // Check on negative value
        if self.m_Sec < 0 || self.m_NanoSec < 0 {
            NCBI_THROW!(CTimeException, eArgument, "Negative CTimeSpan cannot be converted to smart string");
        }

        // Check on flags compatibility
        let kMsg = "Incompatible flags specified together: ";

        // Precision flags
        let f = flags & fSS_PrecisionMask;
        if f == 0 {
            flags |= fSS_Smart;
        } else if f != fSS_Smart {
            NCBI_THROW!(CTimeException, eArgument, "Flags for a fixed precision are not supported here");
        }

        // Round flags
        let f = fSS_Trunc | fSS_Round;
        if flags & f == f {
            NCBI_THROW!(CTimeException, eArgument, STR!(kMsg, "fSS_Trunc | fSS_Round"));
        }
        if flags & f == 0 {
            flags |= fSS_Trunc;
        }

        // Skip zero flags
        let f = fSS_SkipZero | fSS_NoSkipZero;
        if flags & f == f {
            NCBI_THROW!(CTimeException, eArgument, STR!(kMsg, "fSS_SkipZero | fSS_NoSkipZero"));
        }
        let f = fSS_Smart | fSS_NoSkipZero;
        if flags & f == f {
            NCBI_THROW!(CTimeException, eArgument, STR!(kMsg, "fSS_Smart | fSS_NoSkipZero"));
        }
        if flags & f == 0 {
            flags |= fSS_SkipZero;
        }

        // Naming flags
        let f = fSS_Short | fSS_Full;
        if flags & f == f {
            NCBI_THROW!(CTimeException, eArgument, STR!(kMsg, "fSS_Short | fSS_Full"));
        }
        if flags & f == 0 {
            flags |= fSS_Full;
        }

        // Smart mode
        if self.m_Sec < 60 {
            return Ok(self.x_as_smart_string_smart_small(flags));
        }
        Ok(self.x_as_smart_string_smart_big(flags))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seconds() {
        for (seconds, time) in [
            (0, "1970-01-01 00:00:00"), (-1, "1969-12-31 23:59:59"), (951782399, "2000-02-28 23:59:59"), (951782400, "2000-02-29 00:00:00"), (951868800, "2000-03-01 00:00:00"),
            (4107542399, "2100-02-28 23:59:59"), (4107542400, "2100-03-01 00:00:00"), (1798761599, "2026-12-31 23:59:59"), (-2208988800, "1900-01-01 00:00:00"),
        ] {
            assert_eq!(CTime::from_seconds(seconds, 0).as_string(b"Y-M-D h:m:s").unwrap(), time.as_bytes(), "{seconds}");
        }
    }

    #[test]
    fn weekdays() {
        for (year, month, day, weekday) in [(2027, 1, 1, "Fri"), (2000, 2, 29, "Tue"), (1900, 3, 1, "Thu"), (1970, 1, 1, "Thu"), (2026, 12, 27, "Sun")] {
            let time = CTime { year, month, day, ..Default::default() };
            assert_eq!(time.as_string(b"w").unwrap(), weekday.as_bytes(), "{year}-{month}-{day}");
        }
    }
}
