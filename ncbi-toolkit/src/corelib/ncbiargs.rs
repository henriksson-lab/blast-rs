//! corelib/ncbiargs: command-line arguments' description, parsing, and help texts.
//!
//! Left out, as no BLAST program describes such arguments: positional, opening and extra arguments, aliases,
//! dependency groups, commands, CGI, the argument types IntId, IOFile, Directory, DataSize and DateTime, the flags for
//! separators, multiple values, confidential values and invalid values, own error handlers, negated constraints,
//! environment variables and display texts for defaults, and sorting of the help.
use super::ncbidiag::{eDiag_Warning, err_post_x};
use super::ncbiexpt::CException;
use super::ncbistr::NStr;
use super::ncbistre::{CNcbiIstream, CNcbiIstreamRef, CNcbiOstream};
use super::string;
use crate::{NCBI_THROW, STR};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{File, OpenOptions};
use std::os::unix::ffi::OsStrExt;
use std::sync::Mutex;

/// `NCBI_USE_ERRCODE_X`
const Corelib_Config: i32 = 102;

/// Exceptions for arguments
pub struct CArgException;

impl CArgException {
    /// Invalid argument
    pub const eInvalidArg: i32 = 0;
    /// Expecting an argument value
    pub const eNoValue: i32 = 1;
    /// The value is excluded by another argument
    pub const eExcludedValue: i32 = 2;
    /// Incorrect cast for an argument
    pub const eWrongCast: i32 = 3;
    /// Conversion problem
    pub const eConvert: i32 = 4;
    /// Expecting a file
    pub const eNoFile: i32 = 5;
    /// Argument value outside constraints
    pub const eConstraint: i32 = 6;
    /// Wrong argument type
    pub const eArgType: i32 = 7;
    /// No argument
    pub const eNoArg: i32 = 8;
    /// Synopsis error
    pub const eSynopsis: i32 = 9;
}

/// Thrown to ask for the help text
pub struct CArgHelpException;

impl CArgHelpException {
    /// Error code for short help message
    pub const eHelp: i32 = 0;
    /// Error code for detailed help message
    pub const eHelpFull: i32 = 1;
    /// Error code for detailed help message which includes hidden arguments
    pub const eHelpShowAll: i32 = 2;
    /// Error code for XML formatted help message
    pub const eHelpXml: i32 = 3;
    /// Show short help message and return error
    pub const eHelpErr: i32 = 4;
}

/// Include command's description in the help
const s_AutoHelp: &str = "h";
const s_AutoHelpFull: &str = "help";
const s_AutoHelpShowAll: &str = "help-full";
const s_AutoHelpXml: &str = "xmlhelp";
const s_ExtraName: &str = "....";
pub const s_ArgLogFile: &str = "-logfile";
pub const s_ArgCfgFile: &str = "-conffile";
pub const s_ArgVersion: &str = "-version";
pub const s_ArgFullVersion: &str = "-version-full";
pub const s_ArgFullVersionXml: &str = "-version-full-xml";
pub const s_ArgFullVersionJson: &str = "-version-full-json";
pub const s_ArgDryRun: &str = "-dryrun";
pub const s_ArgDelimiter: &str = "--";

fn s_arg_expt_msg(name: &[u8], what: &[u8], attr: &[u8]) -> string {
    let mut s = STR!("Argument \"", if name.is_empty() { s_ExtraName.as_bytes() } else { name }, "\". ", what);
    if !attr.is_empty() {
        s.extend_from_slice(&STR!(":  `", attr, "'"));
    }
    s
}

/// Unlike NStr::StringToInt8, also takes hexadecimal numbers
fn s_string_to_int8(value: &[u8]) -> Result<i64, CException> {
    NStr::string_to_int8(value, 0, 10).or_else(|e| {
        if value.len() >= 2 && value[..2].eq_ignore_ascii_case(b"0x") { NStr::string_to_int8(value, 0, 16) } else { Err(e) }
    })
}

/// The classes made from `CArgValue`
enum EArgValue {
    CArg_NoValue,
    CArg_ExcludedValue,
    CArg_String,
    CArg_Int8(i64),
    CArg_Integer(i64),
    CArg_Double(f64),
    CArg_Boolean(bool),
    CArg_Flag(bool),
    CArg_InputFile(Mutex<SInputIos>),
    CArg_OutputFile(Mutex<SOutputIos>),
}
use EArgValue::*;

/// The stream of an input file argument
#[derive(Default)]
struct SInputIos {
    m_Ios: Option<CNcbiIstreamRef>,
}

/// The stream of an output file argument
#[derive(Default)]
struct SOutputIos {
    m_Ios: Option<CNcbiOstream>,
    m_CurrentFlags: TFlags,
}

/// Generic (non-typed) argument value.
pub struct CArgValue {
    /// Argument name
    m_Name: string,
    /// The text on the command line; for a flag "true" or "false"
    m_String: string,
    m_Value: EArgValue,
    m_DescriptionFlags: TFlags,
}

macro_rules! AS_TYPE {
    ($(#[$doc:meta] $name:ident -> $t:ty, $text:literal { $($pat:pat => $val:expr),* })*) => { $(
        #[$doc]
        pub fn $name(&self) -> Result<$t, CException> {
            match self.m_Value {
                $($pat => Ok($val),)*
                _ => Err(self.x_wrong_cast($text)),
            }
        }
    )* };
}

impl CArgValue {
    fn new(name: &[u8], value: string, v: EArgValue, flags: TFlags) -> Self {
        CArgValue { m_Name: name.to_vec(), m_String: value, m_Value: v, m_DescriptionFlags: flags & CArgDescriptions::fFileFlags & !CArgDescriptions::fPreOpen }
    }

    /// Get argument name.
    pub fn get_name(&self) -> &string {
        &self.m_Name
    }

    /// Check if argument holds a value. A flag holds one if it is set.
    pub fn has_value(&self) -> bool {
        match self.m_Value {
            CArg_NoValue | CArg_ExcludedValue => false,
            CArg_Flag(b) => b,
            _ => true,
        }
    }

    /// The error of asking a value for another type than it has
    fn x_wrong_cast(&self, type_: &str) -> CException {
        let r = (|| -> Result<(), CException> {
            match self.m_Value {
                CArg_NoValue => NCBI_THROW!(CArgException, eNoValue, s_arg_expt_msg(&self.m_Name, b"The argument has no value", b"")),
                CArg_ExcludedValue => {
                    NCBI_THROW!(CArgException, eExcludedValue, s_arg_expt_msg(&self.m_Name, b"The value is excluded by other arguments.", b""))
                }
                _ => NCBI_THROW!(CArgException, eWrongCast, s_arg_expt_msg(&self.m_Name, &STR!("Attempt to cast to a wrong (", type_, ") type"), &self.m_String)),
            }
        })();
        r.unwrap_err()
    }

    /// Get the argument's string value.
    pub fn as_string(&self) -> Result<&string, CException> {
        match self.m_Value {
            CArg_NoValue | CArg_ExcludedValue => Err(self.x_wrong_cast("")),
            _ => Ok(&self.m_String),
        }
    }

    AS_TYPE! {
        /// Get the argument's integer (8-byte long) value.
        as_int8 -> i64, "Int8" { CArg_Int8(i) => i, CArg_Integer(i) => i }
        /// Get the argument's integer value.
        as_integer -> i32, "Integer" { CArg_Integer(i) => i as i32 }
        /// Get the argument's double value.
        as_double -> f64, "Double" { CArg_Double(d) => d }
        /// Get the argument's boolean value.
        as_boolean -> bool, "Boolean" { CArg_Boolean(b) => b, CArg_Flag(b) => b }
    }

    fn x_no_file<T>(&self) -> Result<T, CException> {
        NCBI_THROW!(CArgException, eNoFile, s_arg_expt_msg(&self.m_Name, b"File is not accessible", &self.m_String))
    }

    fn x_open_input(&self) -> Result<CNcbiIstream, CException> {
        if self.m_String == b"-" {
            return Ok(CNcbiIstream::cin());
        }
        match File::open(std::ffi::OsStr::from_bytes(&self.m_String)) {
            Ok(f) => Ok(CNcbiIstream::from_file(f)),
            Err(_) => self.x_no_file(),
        }
    }

    /// Get the argument as an input file stream: the same one every time.
    pub fn as_input_file(&self) -> Result<CNcbiIstreamRef, CException> {
        let CArg_InputFile(ios) = &self.m_Value else {
            return Err(self.x_wrong_cast("InputFile"));
        };
        let mut ios = ios.lock().unwrap_or_else(|e| e.into_inner());
        if ios.m_Ios.is_none() {
            ios.m_Ios = Some(self.x_open_input()?.into());
        }
        Ok(ios.m_Ios.clone().unwrap())
    }

    /// Get the argument as an output file stream. With other flags than before, the file is opened again.
    pub fn as_output_file(&self, flags: TFlags) -> Result<CNcbiOstream, CException> {
        let CArg_OutputFile(ios) = &self.m_Value else {
            return Err(self.x_wrong_cast("OutputFile"));
        };
        let mut ios = ios.lock().unwrap_or_else(|e| e.into_inner());
        if (flags != ios.m_CurrentFlags && flags != 0) || flags & CArgDescriptions::fTruncate != 0 {
            ios.m_Ios = None;
        }
        if let Some(f) = &ios.m_Ios {
            return Ok(f.clone());
        }
        ios.m_CurrentFlags = if flags != 0 { flags } else { self.m_DescriptionFlags };
        let f = if self.m_String == b"-" {
            CNcbiOstream::cout().clone()
        } else {
            let append = ios.m_CurrentFlags & CArgDescriptions::fAppend != 0;
            let mut options = OpenOptions::new();
            options.create(true).write(true).append(append).truncate(!append);
            match options.open(std::ffi::OsStr::from_bytes(&self.m_String)) {
                Ok(f) => CNcbiOstream::new(Box::new(f)),
                Err(_) => return self.x_no_file(),
            }
        };
        ios.m_Ios = Some(f.clone());
        Ok(f)
    }
}

/// Defines parsed arguments.
#[derive(Default)]
pub struct CArgs {
    /// Assoc. map of arguments' name/value
    m_Args: BTreeMap<string, CArgValue>,
    /// Names given to `remove`
    m_Removed: Mutex<Vec<string>>,
}

impl CArgs {
    /// Remove argument of name `name`
    pub fn remove(&self, name: impl AsRef<[u8]>) {
        if let Some(arg) = self.x_find(name.as_ref()) {
            self.m_Removed.lock().unwrap_or_else(|e| e.into_inner()).push(arg.m_Name.clone());
        }
    }

    fn x_find(&self, name: &[u8]) -> Option<&CArgValue> {
        self.x_find_any(name).filter(|arg| !self.m_Removed.lock().unwrap_or_else(|e| e.into_inner()).contains(&arg.m_Name))
    }

    fn x_find_any(&self, name: &[u8]) -> Option<&CArgValue> {
        self.m_Args.get(name).or_else(|| {
            if name.first().is_some_and(|&c| c != b'-' && s_is_arg_name_char(c)) { self.m_Args.get(&STR!("-", name)) } else { None }
        })
    }

    /// Check existence of argument description.
    pub fn exist(&self, name: impl AsRef<[u8]>) -> bool {
        self.x_find(name.as_ref()).is_some()
    }

    /// `args[name]`
    pub fn get(&self, name: impl AsRef<[u8]>) -> Result<&CArgValue, CException> {
        match self.x_find(name.as_ref()) {
            Some(a) => Ok(a),
            None => NCBI_THROW!(CArgException, eInvalidArg, STR!("Unknown argument requested: \"", name, "\"")),
        }
    }

    /// `args.Exist(name) && args[name]`: the argument is described and has a value
    pub fn is_set(&self, name: impl AsRef<[u8]>) -> bool {
        self.x_find(name.as_ref()).is_some_and(|a| a.has_value())
    }

    /// Get all arguments that hold a value, in the order of their names
    pub fn get_all(&self) -> Vec<&CArgValue> {
        self.m_Args.values().filter(|a| a.has_value()).collect()
    }

    /// Add new argument name and value.
    fn add(&mut self, arg: CArgValue) -> Result<(), CException> {
        if self.x_find(&arg.m_Name).is_some() {
            NCBI_THROW!(CArgException, eSynopsis, STR!("Argument with this name is defined already: ", arg.m_Name));
        }
        self.m_Args.insert(arg.m_Name.clone(), arg);
        Ok(())
    }

    /// Check if there are no arguments in this container.
    pub fn is_empty(&self) -> bool {
        self.m_Args.is_empty()
    }
}

fn s_is_arg_name_char(c: u8) -> bool {
    c.is_ascii_alphanumeric() || c == b'_' || c == b'-'
}

/// Available argument types.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EType {
    /// An arbitrary string
    eString = 0,
    /// {'true', 't', 'false', 'f'},  case-insensitive
    eBoolean,
    /// Convertible into an integer number (Int8 only)
    eInt8,
    /// Convertible into an integer number (int or Int8)
    eInteger,
    /// Convertible into a floating point number (double)
    eDouble,
    /// Name of file (must exist and be readable)
    eInputFile,
    /// Name of file (must be writable)
    eOutputFile,
}
use EType::*;

/// Bitwise OR of "CArgDescriptions::EFlags"
pub type TFlags = u32;

/// Dependencies between arguments.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EDependency {
    /// One argument requires another
    eRequires,
    /// One argument excludes another
    eExcludes,
}
use EDependency::*;

/// Binary OR of "CArgDescriptions::EHideStdArgs"
pub type THideStdArgs = i32;

/// The classes made from `CArgDesc`
#[derive(Clone, Copy, PartialEq, Eq)]
enum EArgDesc {
    CArgDesc_Key,
    CArgDesc_KeyOpt,
    CArgDesc_KeyDef,
    CArgDesc_Flag,
}
use EArgDesc::*;

/// Base class for the description of various types of argument.
struct CArgDesc {
    m_Class: EArgDesc,
    m_Name: string,
    m_Comment: string,
    m_Flags: TFlags,
    /// Not for a flag
    m_Type: EType,
    m_Constraint: Option<Box<dyn CArgAllow>>,
    m_Group: usize,
    m_Synopsis: string,
    m_DefaultValue: string,
    /// What a flag has if it is given
    m_SetValue: bool,
}

impl CArgDesc {
    fn new(class: EArgDesc, name: &[u8], comment: &[u8], flags: TFlags) -> Result<Self, CException> {
        if !CArgDescriptions::verify_name(name) {
            NCBI_THROW!(CArgException, eInvalidArg, STR!("Invalid argument name: ", name));
        }
        Ok(CArgDesc {
            m_Class: class,
            m_Name: name.to_vec(),
            m_Comment: comment.to_vec(),
            m_Flags: flags,
            m_Type: eBoolean,
            m_Constraint: None,
            m_Group: 0,
            m_Synopsis: string::new(),
            m_DefaultValue: string::new(),
            m_SetValue: true,
        })
    }

    /// The constructors of `CArgDescMandatory` and `CArgDescSynopsis`
    fn new_key(class: EArgDesc, name: &[u8], synopsis: &[u8], comment: &[u8], type_: EType, flags: TFlags) -> Result<Self, CException> {
        let mut r = Self::new(class, name, comment, flags)?;
        // verify if "flags" "type" are matching
        let ok = match type_ {
            eBoolean | eOutputFile => true,
            eInputFile => flags & (CArgDescriptions::fAppend | CArgDescriptions::fTruncate) == 0,
            _ => flags & CArgDescriptions::fFileFlags == 0,
        };
        if !ok {
            let attr = format!("(type={}, flags={flags})", CArgDescriptions::get_type_name(type_));
            NCBI_THROW!(CArgException, eArgType, s_arg_expt_msg(name, b"Argument type/flags mismatch", attr.as_bytes()));
        }
        if !synopsis.iter().all(|&c| c == b'_' || c.is_ascii_alphanumeric()) {
            NCBI_THROW!(CArgException, eSynopsis, STR!("Argument synopsis must be alphanumeric: ", synopsis));
        }
        r.m_Type = type_;
        r.m_Synopsis = synopsis.to_vec();
        Ok(r)
    }

    fn s_is_key(&self) -> bool {
        self.m_Class != CArgDesc_Flag
    }

    fn s_is_optional(&self) -> bool {
        matches!(self.m_Class, CArgDesc_KeyOpt | CArgDesc_KeyDef)
    }

    fn s_is_flag(&self) -> bool {
        self.m_Class == CArgDesc_Flag
    }

    fn get_usage_constraint(&self) -> string {
        self.m_Constraint.as_ref().map(|c| c.get_usage()).unwrap_or_default()
    }

    fn get_usage_synopsis(&self, name_only: bool) -> string {
        if self.s_is_flag() || name_only { STR!("-", self.m_Name) } else { STR!("-", self.m_Name, " ", self.m_Synopsis) }
    }

    fn get_usage_comment_attr(&self) -> string {
        if self.s_is_flag() {
            return string::new();
        }
        // Print type name
        let mut str = CArgDescriptions::get_type_name(self.m_Type).as_bytes().to_vec();
        // Print constraint info, if any
        let constr = self.get_usage_constraint();
        if !constr.is_empty() {
            str.extend_from_slice(b", ");
            str.extend_from_slice(&constr);
        }
        str
    }

    /// Printout functions. The tag of the role is open afterwards; it is returned.
    fn print_xml(&self, out: &mut string) -> &'static str {
        let role = if self.s_is_key() { "key" } else { "flag" };

        // name
        out.extend_from_slice(&STR!("<", role, " name=\"", NStr::xml_encode(&self.m_Name), "\""));
        // type
        if !self.s_is_flag() {
            out.extend_from_slice(&STR!(" type=\"", CArgDescriptions::get_type_name(self.m_Type), "\""));
        }
        // use (Flags are always optional)
        if self.s_is_optional() || self.s_is_flag() {
            out.extend_from_slice(b" optional=\"true\"");
        }
        out.extend_from_slice(b">\n");

        s_write_xml_line(out, "description", &self.m_Comment);
        if self.m_Group != 0 {
            s_write_xml_line(out, "group", self.m_Group.to_string().as_bytes());
        }
        if !self.m_Synopsis.is_empty() {
            s_write_xml_line(out, "synopsis", &self.m_Synopsis);
        }

        // constraint
        let constraint = self.get_usage_constraint();
        if !constraint.is_empty() {
            out.extend_from_slice(b"<constraint>\n");
            s_write_xml_line(out, "description", &constraint);
            self.m_Constraint.as_ref().expect("it has a text").print_usage_xml(out);
            out.extend_from_slice(b"</constraint>\n");
        }

        // flags
        let flags = self.m_Flags;
        if flags != 0 {
            out.extend_from_slice(b"<flags>");
            if flags & CArgDescriptions::fPreOpen != 0 {
                out.extend_from_slice(b"<preOpen/>");
            }
            if flags & CArgDescriptions::fBinary != 0 {
                out.extend_from_slice(b"<binary/>");
            }
            if flags & CArgDescriptions::fAppend != 0 {
                out.extend_from_slice(b"<append/>");
            }
            if flags & CArgDescriptions::fTruncate != 0 {
                out.extend_from_slice(b"<truncate/>");
            }
            if flags & CArgDescriptions::fHidden != 0 {
                out.extend_from_slice(b"<hidden/>");
            }
            out.extend_from_slice(b"</flags>\n");
        }
        if self.m_Class == CArgDesc_KeyDef {
            s_write_xml_line(out, "default", &self.m_DefaultValue);
        } else if self.s_is_flag() && !self.m_SetValue {
            s_write_xml_line(out, "setvalue", b"false");
        }
        role
    }

    fn process_argument(&self, value: &[u8]) -> Result<CArgValue, CException> {
        if self.s_is_flag() {
            return Ok(self.x_flag(self.m_SetValue));
        }
        let name = &self.m_Name;
        let convert = |e: CException| {
            e.rethrow(file!(), line!(), "CArgException", CArgException::eConvert, "eConvert", s_arg_expt_msg(name, b"Argument cannot be converted", value))
        };
        // Process according to the argument type
        let v = match self.m_Type {
            eString => CArg_String,
            eBoolean => CArg_Boolean(NStr::string_to_bool(value).map_err(convert)?),
            eInt8 => CArg_Int8(s_string_to_int8(value).map_err(convert)?),
            eInteger => {
                let i = s_string_to_int8(value).map_err(convert)?;
                if i < i32::MIN as i64 || i > i32::MAX as i64 {
                    NCBI_THROW!(CArgException, eConvert, s_arg_expt_msg(name, b"Integer value is out of range", value));
                }
                CArg_Integer(i)
            }
            eDouble => CArg_Double(NStr::string_to_double(value, NStr::fDecimalPosixOrLocal).map_err(convert)?),
            eInputFile => CArg_InputFile(Mutex::default()),
            eOutputFile => CArg_OutputFile(Mutex::default()),
        };
        let arg_value = CArgValue::new(name, value.to_vec(), v, self.m_Flags);
        if self.m_Flags & CArgDescriptions::fPreOpen != 0 {
            match &arg_value.m_Value {
                CArg_InputFile(ios) => ios.lock().unwrap_or_else(|e| e.into_inner()).m_Ios = Some(arg_value.x_open_input()?.into()),
                CArg_OutputFile(_) => _ = arg_value.as_output_file(0)?,
                _ => {}
            }
        }

        // Check against additional (user-defined) constraints, if any imposed
        if let Some(constraint) = &self.m_Constraint {
            if !constraint.verify(value).unwrap_or(false) {
                NCBI_THROW!(CArgException, eConstraint, s_arg_expt_msg(name, &STR!("Illegal value, expected ", constraint.get_usage()), value));
            }
        }
        Ok(arg_value)
    }

    fn x_flag(&self, value: bool) -> CArgValue {
        CArgValue::new(&self.m_Name, NStr::bool_to_string(value).into(), CArg_Flag(value), 0)
    }

    fn process_default(&self) -> Result<CArgValue, CException> {
        match self.m_Class {
            CArgDesc_Key => NCBI_THROW!(CArgException, eNoArg, s_arg_expt_msg(&self.m_Name, b"Mandatory value is missing", &self.get_usage_comment_attr())),
            CArgDesc_KeyOpt => Ok(CArgValue::new(&self.m_Name, string::new(), CArg_NoValue, 0)),
            CArgDesc_KeyDef => self.process_argument(&self.m_DefaultValue),
            CArgDesc_Flag => Ok(self.x_flag(!self.m_SetValue)),
        }
    }

    fn verify_default(&self) -> Result<(), CException> {
        if self.m_Class == CArgDesc_KeyDef && !matches!(self.m_Type, eInputFile | eOutputFile) {
            self.process_argument(&self.m_DefaultValue)?;
        }
        Ok(())
    }
}

struct SArgDependency {
    m_Arg: string,
    m_Dep: EDependency,
}

/// Description of unparsed arguments.
pub struct CArgDescriptions {
    /// Assoc.map of arguments' name/descr
    m_Args: BTreeMap<string, CArgDesc>,
    /// Key/flag  args, in order of insertion
    m_KeyFlagArgs: Vec<string>,
    /// Argument groups
    m_ArgGroups: Vec<string>,
    /// Currently selected group (0 = no group)
    m_CurrentGroup: usize,
    /// Arguments' dependencies
    m_Dependencies: BTreeMap<string, Vec<SArgDependency>>,
    /// Program name
    m_UsageName: string,
    /// Program description
    m_UsageDescription: string,
    /// Program long description
    m_DetailedDescription: string,
    /// Maximum length of a usage line
    m_UsageWidth: usize,
    /// Special flag "-h" activated
    m_AutoHelp: bool,
    /// Has hidden arguments
    m_HasHidden: bool,
}

impl CArgDescriptions {
    /// Open file right away; for eInputFile, eOutputFile
    pub const fPreOpen: TFlags = 1 << 0;
    /// Open as binary file; for eInputFile, eOutputFile
    pub const fBinary: TFlags = 1 << 1;
    /// Append to end-of-file; for eOutputFile
    pub const fAppend: TFlags = 1 << 2;
    /// Open file in truncate mode; for eOutputFile
    pub const fTruncate: TFlags = 1 << 12;
    /// Mask for all file-related flags
    pub const fFileFlags: TFlags = Self::fPreOpen | Self::fBinary | Self::fAppend | Self::fTruncate;
    /// Hide it in Usage
    pub const fHidden: TFlags = 1 << 10;

    /// Hide log file description
    pub const fHideLogfile: THideStdArgs = 0x01;
    /// Hide configuration file description
    pub const fHideConffile: THideStdArgs = 0x02;
    /// Hide version description
    pub const fHideVersion: THideStdArgs = 0x04;
    /// Hide full version description
    pub const fHideFullVersion: THideStdArgs = 0x08;
    /// Hide dryrun description
    pub const fHideDryRun: THideStdArgs = 0x10;
    /// Hide help description
    pub const fHideHelp: THideStdArgs = 0x20;
    /// Hide full help description
    pub const fHideFullHelp: THideStdArgs = 0x40;
    /// Hide XML help description
    pub const fHideXmlHelp: THideStdArgs = 0x80;
    /// Hide all standard argument descriptions
    pub const fHideAll: THideStdArgs = 0xFF;

    /// Constructor, with the help arguments
    pub fn new() -> Self {
        let mut r = CArgDescriptions {
            m_Args: BTreeMap::new(),
            m_KeyFlagArgs: Vec::new(),
            m_ArgGroups: vec![string::new()], // create default group #0
            m_CurrentGroup: 0,
            m_Dependencies: BTreeMap::new(),
            m_UsageName: b"NCBI_PROGRAM".to_vec(),
            m_UsageDescription: string::new(),
            m_DetailedDescription: string::new(),
            m_UsageWidth: 78,
            m_AutoHelp: true,
            m_HasHidden: false,
        };
        for (name, comment) in [
            (s_AutoHelp, "Print USAGE and DESCRIPTION;  ignore all other parameters"),
            (s_AutoHelpFull, "Print USAGE, DESCRIPTION and ARGUMENTS; ignore all other parameters"),
            (s_AutoHelpShowAll, "Print USAGE, DESCRIPTION and ARGUMENTS, including hidden ones; ignore all other parameters"),
            (s_AutoHelpXml, "Print USAGE, DESCRIPTION and ARGUMENTS in XML format; ignore all other parameters"),
        ] {
            r.add_flag(name, comment, true).expect("the names are good");
        }
        r
    }

    /// Get argument type's name.
    pub fn get_type_name(type_: EType) -> &'static str {
        match type_ {
            eString => "String",
            eBoolean => "Boolean",
            eInt8 => "Int8",
            eInteger => "Integer",
            eDouble => "Real",
            eInputFile => "File_In",
            eOutputFile => "File_Out",
        }
    }

    /// Add mandatory key.
    pub fn add_key(&mut self, name: impl AsRef<[u8]>, synopsis: impl AsRef<[u8]>, comment: impl AsRef<[u8]>, type_: EType, flags: TFlags) -> Result<(), CException> {
        self.x_add_desc(CArgDesc::new_key(CArgDesc_Key, name.as_ref(), synopsis.as_ref(), comment.as_ref(), type_, flags)?)
    }

    /// Add optional key without default value.
    pub fn add_optional_key(&mut self, name: impl AsRef<[u8]>, synopsis: impl AsRef<[u8]>, comment: impl AsRef<[u8]>, type_: EType) -> Result<(), CException> {
        self.add_optional_key_flags(name, synopsis, comment, type_, 0)
    }

    pub fn add_optional_key_flags(&mut self, name: impl AsRef<[u8]>, synopsis: impl AsRef<[u8]>, comment: impl AsRef<[u8]>, type_: EType, flags: TFlags) -> Result<(), CException> {
        self.x_add_desc(CArgDesc::new_key(CArgDesc_KeyOpt, name.as_ref(), synopsis.as_ref(), comment.as_ref(), type_, flags)?)
    }

    /// Add optional key with default value.
    pub fn add_default_key(&mut self, name: impl AsRef<[u8]>, synopsis: impl AsRef<[u8]>, comment: impl AsRef<[u8]>, type_: EType, default_value: impl AsRef<[u8]>) -> Result<(), CException> {
        self.add_default_key_flags(name, synopsis, comment, type_, default_value, 0)
    }

    pub fn add_default_key_flags(&mut self, name: impl AsRef<[u8]>, synopsis: impl AsRef<[u8]>, comment: impl AsRef<[u8]>, type_: EType, default_value: impl AsRef<[u8]>, flags: TFlags) -> Result<(), CException> {
        let mut arg = CArgDesc::new_key(CArgDesc_KeyDef, name.as_ref(), synopsis.as_ref(), comment.as_ref(), type_, flags)?;
        arg.m_DefaultValue = default_value.as_ref().to_vec();
        self.x_add_desc(arg)
    }

    /// Add description for flag argument. `set_value`: what the argument has if it is given; the default is true
    pub fn add_flag(&mut self, name: impl AsRef<[u8]>, comment: impl AsRef<[u8]>, set_value: bool) -> Result<(), CException> {
        self.add_flag_flags(name, comment, set_value, 0)
    }

    pub fn add_flag_flags(&mut self, name: impl AsRef<[u8]>, comment: impl AsRef<[u8]>, set_value: bool, flags: TFlags) -> Result<(), CException> {
        let mut arg = CArgDesc::new(CArgDesc_Flag, name.as_ref(), comment.as_ref(), flags)?;
        arg.m_SetValue = set_value;
        self.x_add_desc(arg)
    }

    /// Set additional user defined constraint on argument value.
    pub fn set_constraint(&mut self, name: impl AsRef<[u8]>, constraint: impl CArgAllow + 'static) -> Result<(), CException> {
        let name = name.as_ref();
        let Some(arg) = self.m_Args.get_mut(name) else {
            NCBI_THROW!(CArgException, eConstraint, STR!("Attempt to set constraint for undescribed argument: ", name));
        };
        if arg.s_is_flag() {
            NCBI_THROW!(CArgException, eConstraint, s_arg_expt_msg(name, b"No-value arguments may not be constrained", &constraint.get_usage()));
        }
        arg.m_Constraint = Some(Box::new(constraint));
        Ok(())
    }

    /// Define a dependency. If arg1 was specified and requires arg2, arg2 is treated as a mandatory one even if was
    /// defined as optional. If arg1 excludes arg2, arg2 must not be set even if it's mandatory.
    pub fn set_dependency(&mut self, arg1: impl AsRef<[u8]>, dep: EDependency, arg2: impl AsRef<[u8]>) {
        let (arg1, arg2) = (arg1.as_ref().to_vec(), arg2.as_ref().to_vec());
        self.m_Dependencies.entry(arg1.clone()).or_default().push(SArgDependency { m_Arg: arg2.clone(), m_Dep: dep });
        if dep == eExcludes {
            // Exclusions must work in both directions
            self.m_Dependencies.entry(arg2).or_default().push(SArgDependency { m_Arg: arg1, m_Dep: dep });
        }
    }

    /// Set current arguments group name. When printing descriptions for optional arguments (on -help command), they
    /// will be arranged by group name. Empty group name resets the group.
    pub fn set_current_group(&mut self, group: impl AsRef<[u8]>) {
        let group = group.as_ref();
        self.m_CurrentGroup = if group.is_empty() {
            0
        } else {
            match self.m_ArgGroups.iter().skip(1).position(|g| g.eq_ignore_ascii_case(group)) {
                Some(i) => i + 1,
                None => {
                    self.m_ArgGroups.push(group.to_vec());
                    self.m_ArgGroups.len() - 1
                }
            }
        };
    }

    /// Check if there is already an argument description with specified name.
    pub fn exist(&self, name: impl AsRef<[u8]>) -> bool {
        self.m_Args.contains_key(name.as_ref())
    }

    /// Delete description of argument with name "name".
    pub fn delete(&mut self, name: &str) -> Result<(), CException> {
        let name = name.as_bytes();
        // ...from the list of all args
        if self.m_Args.remove(name).is_none() {
            NCBI_THROW!(CArgException, eSynopsis, "Argument description is not found");
        }
        if name == s_AutoHelp.as_bytes() {
            self.m_AutoHelp = false;
        }
        // ...from the list of key/flag args
        self.m_KeyFlagArgs.retain(|a| a != name);
        Ok(())
    }

    /// Set extra info to be used by PrintUsage().
    pub fn set_usage_context(&mut self, usage_name: impl AsRef<[u8]>, usage_description: impl AsRef<[u8]>, mut usage_width: usize) {
        self.m_UsageName = usage_name.as_ref().to_vec();
        self.m_UsageDescription = usage_description.as_ref().to_vec();
        const kMinUsageWidth: usize = 30;
        if usage_width < kMinUsageWidth {
            usage_width = kMinUsageWidth;
            let msg = format!("CArgDescriptions::SetUsageContext() -- usage_width={usage_width} adjusted to {kMinUsageWidth}");
            err_post_x(Corelib_Config, 23, eDiag_Warning, msg.as_bytes());
        }
        self.m_UsageWidth = usage_width;
    }

    /// Set detailed usage description. In short help message, program will print short description defined in
    /// SetUsageContext method. In detailed help message, program will use detailed description defined here.
    pub fn set_detailed_description(&mut self, usage_description: impl AsRef<[u8]>) {
        self.m_DetailedDescription = usage_description.as_ref().to_vec();
    }

    /// Adds the arguments for the log and the configuration file.
    pub fn add_default_file_arguments(&mut self, default_config: &[u8]) -> Result<(), CException> {
        if !self.exist(&s_ArgLogFile[1..]) {
            self.add_optional_key(&s_ArgLogFile[1..], "File_Name", "File to which the program log should be redirected", eOutputFile)?;
        }
        if !self.exist(&s_ArgCfgFile[1..]) {
            let comment = "Program's configuration (registry) data file";
            if default_config.is_empty() {
                self.add_optional_key(&s_ArgCfgFile[1..], "File_Name", comment, eInputFile)?;
            } else {
                self.add_default_key(&s_ArgCfgFile[1..], "File_Name", comment, eInputFile, default_config)?;
            }
        }
        Ok(())
    }

    /// Add standard argument descriptions, but those in `mask`, which are deleted.
    pub fn add_std_arguments(&mut self, mask: THideStdArgs) -> Result<(), CException> {
        let has_hidden = self.m_HasHidden;
        for (name, hide) in [
            (s_AutoHelp, self.m_AutoHelp && mask & Self::fHideHelp != 0),
            (s_AutoHelpFull, mask & Self::fHideFullHelp != 0),
            (s_AutoHelpShowAll, mask & Self::fHideFullHelp != 0 || !has_hidden),
            (s_AutoHelpXml, mask & Self::fHideXmlHelp != 0),
        ] {
            if hide && self.exist(name) {
                self.delete(name)?;
            }
        }
        for (name, hide, type_, comment) in [
            (s_ArgLogFile, Self::fHideLogfile, Some(eOutputFile), "File to which the program log should be redirected"),
            (s_ArgCfgFile, Self::fHideConffile, Some(eInputFile), "Program's configuration (registry) data file"),
            (s_ArgVersion, Self::fHideVersion, None, "Print version number;  ignore other arguments"),
            (s_ArgFullVersion, Self::fHideFullVersion, None, "Print extended version data;  ignore other arguments"),
            (s_ArgFullVersionXml, Self::fHideFullVersion, None, "Print extended version data in XML format;  ignore other arguments"),
            (s_ArgFullVersionJson, Self::fHideFullVersion, None, "Print extended version data in JSON format;  ignore other arguments"),
            (s_ArgDryRun, Self::fHideDryRun, None, "Dry run the application: do nothing, only test all preconditions"),
        ] {
            let name = &name[1..];
            match (mask & hide != 0, self.exist(name)) {
                (true, true) => self.delete(name)?,
                (false, false) => match type_ {
                    Some(t) => self.add_optional_key(name, "File_Name", comment, t)?,
                    None => self.add_flag(name, comment, true)?,
                },
                _ => {}
            }
        }
        Ok(())
    }

    /// When creating documentation, show all arguments, including hidden ones
    pub fn show_all_arguments(&mut self, show_all: bool) {
        self.m_HasHidden = !show_all;
    }

    /// Verify if argument "name" is spelled correctly.
    fn verify_name(name: &[u8]) -> bool {
        // Prohibit names like "-" or "--foo".
        if name.first() == Some(&b'-') && (name.len() == 1 || name[1] == b'-') {
            return false;
        }
        name.iter().all(|&c| s_is_arg_name_char(c))
    }

    fn x_add_desc(&mut self, mut arg: CArgDesc) -> Result<(), CException> {
        let name = arg.m_Name.clone();
        if self.exist(&name) {
            NCBI_THROW!(CArgException, eSynopsis, STR!("Argument with this name is already defined: ", name));
        }
        self.m_HasHidden = self.m_HasHidden || arg.m_Flags & Self::fHidden != 0;
        // CArgDesc_Key has no group
        arg.m_Group = if arg.m_Class == CArgDesc_Key { 0 } else { self.m_CurrentGroup };
        self.m_KeyFlagArgs.push(name.clone());
        self.m_Args.insert(name, arg);
        Ok(())
    }

    /// Helper method for doing pre-processing consistency checks.
    fn x_pre_check(&self) -> Result<(), CException> {
        // Check for the validity of default values.
        for arg in self.m_Args.values() {
            if let Err(e) = arg.verify_default() {
                return Err(e.rethrow(file!(), line!(), "CArgException", CArgException::eConstraint, "eConstraint", "Invalid default argument value".into()));
            }
        }
        Ok(())
    }

    /// Convert argument map (key-value pairs) into arguments in accordance with the argument descriptions. `argv`
    /// starts with the name of the program.
    pub fn create_args(&mut self, argv: &[string]) -> Result<CArgs, CException> {
        self.set_current_group("");
        // Pre-processing consistency checks
        self.x_pre_check()?;
        // Create new "CArgs" to fill up, and parse cmd.-line args into it
        let mut args = CArgs::default();
        // Parse and extract arguments
        let mut n_plain = u32::MAX;
        let mut i = 1;
        while i < argv.len() {
            let arg2 = argv.get(i + 1);
            if self.x_create_arg_top(&argv[i], arg2, &mut n_plain, &mut args)? {
                i += 1;
            }
            i += 1;
        }
        // Extra checks for the consistency of resultant argument values
        self.x_post_check(&mut args)?;
        Ok(args)
    }

    /// Check for standard (auto) help arguments
    fn x_check_auto_help(&self, arg: &[u8]) -> Result<(), CException> {
        let Some(arg) = arg.strip_prefix(b"-") else { return Ok(()) };
        if arg == s_AutoHelp.as_bytes() {
            if self.m_AutoHelp {
                NCBI_THROW!(CArgHelpException, eHelp, "");
            }
        } else if arg == s_AutoHelpFull.as_bytes() {
            NCBI_THROW!(CArgHelpException, eHelpFull, "");
        } else if arg == s_AutoHelpXml.as_bytes() {
            NCBI_THROW!(CArgHelpException, eHelpXml, "");
        } else if arg == s_AutoHelpShowAll.as_bytes() {
            NCBI_THROW!(CArgHelpException, eHelpShowAll, "");
        }
        Ok(())
    }

    /// Helper method for creating an argument. (return TRUE if "arg2" was used)
    fn x_create_arg_top(&self, arg1: &string, arg2: Option<&string>, n_plain: &mut u32, args: &mut CArgs) -> Result<bool, CException> {
        // Argument name
        let mut name = string::new();

        // Check if to start processing the args as positional
        if *n_plain == u32::MAX {
            // Check for the "--" delimiter
            if arg1 == s_ArgDelimiter.as_bytes() {
                *n_plain = 0; // pos.args started
                return Ok(false);
            }
            // Check if argument has key/flag syntax
            if arg1.len() > 1 && arg1[0] == b'-' {
                // Extract name of flag or key; check for '=' in the arg1
                name = arg1[1..].split(|&c| c == b'=').next().unwrap_or_default().to_vec();
            } else {
                *n_plain = 0; // pos.args started
            }
        }

        // Whether the value of "arg2" is used
        if *n_plain != u32::MAX {
            *n_plain += 1;
            // Check for too many positional arguments
            NCBI_THROW!(CArgException, eSynopsis, STR!("Too many positional arguments (", n_plain.to_string(), "), the offending value: ", arg1));
        }
        self.x_create_arg(arg1, &name, arg2, *n_plain, args)
    }

    /// (return TRUE if "arg2" was used)
    fn x_create_arg(&self, arg1: &string, name: &string, arg2: Option<&string>, n_plain: u32, args: &mut CArgs) -> Result<bool, CException> {
        let mut arg2_used = false;

        // Get arg. description
        let Some(arg) = self.m_Args.get(name) else {
            if name.is_empty() {
                NCBI_THROW!(CArgException, eInvalidArg, format!("Unexpected extra argument, at position # {n_plain}"));
            } else {
                NCBI_THROW!(CArgException, eInvalidArg, STR!("Unknown argument: \"", name, "\""));
            }
        };

        // Check value separated by '='
        let eq_separator = arg1.get(name.len() + 1) == Some(&b'=');
        let value: &[u8];
        if arg.s_is_flag() {
            // Check for auto-help flags
            self.x_check_auto_help(arg1)?;
            if eq_separator {
                NCBI_THROW!(CArgException, eInvalidArg, STR!("Invalid argument: ", arg1));
            }
            value = arg1;
        } else if eq_separator {
            value = &arg1[name.len() + 2..];
        } else {
            // <key> <value> arg  -- advance from the arg.name to the arg.value
            let Some(arg2) = arg2 else {
                NCBI_THROW!(CArgException, eNoArg, s_arg_expt_msg(arg1, b"Value is missing", b""));
            };
            value = arg2;
            arg2_used = true;
        }

        // Process the "raw" argument value into "CArgValue" and add the value to "args"
        args.add(arg.process_argument(value)?)?;
        Ok(arg2_used)
    }

    /// Helper method for doing post-processing consistency checks.
    fn x_post_check(&self, args: &mut CArgs) -> Result<(), CException> {
        // Check dependencies, create set of exclusions
        let mut exclude = BTreeSet::new();
        let mut require = BTreeMap::new();
        for (first, deps) in &self.m_Dependencies {
            // Skip missing and empty arguments
            if !args.is_set(first) {
                continue;
            }
            for dep in deps {
                match dep.m_Dep {
                    eRequires => _ = require.entry(&dep.m_Arg).or_insert(first),
                    eExcludes => {
                        // Excluded exists and is not empty?
                        if args.is_set(&dep.m_Arg) {
                            NCBI_THROW!(CArgException, eConstraint, s_arg_expt_msg(&dep.m_Arg, b"Incompatible with argument", first));
                        }
                        exclude.insert(&dep.m_Arg);
                    }
                }
            }
        }

        // Check if all mandatory key arguments are provided, and set default values for the missing ones
        for name in &self.m_KeyFlagArgs {
            // Nothing to do if defined in the command-line
            if args.exist(name) {
                continue;
            }
            if let Some(requester) = require.get(name) {
                // Required argument must be present
                NCBI_THROW!(CArgException, eConstraint, s_arg_expt_msg(name, b"Must be specified, as it is required by argument", requester));
            }
            if exclude.contains(name) {
                // Set exclusion and proceed
                args.add(CArgValue::new(name, string::new(), CArg_ExcludedValue, 0))?;
                continue;
            }
            // Use default argument value
            args.add(self.m_Args[name].process_default()?)?;
        }
        Ok(())
    }

    fn s_print_comment_body(arr: &mut Vec<string>, s: &[u8], width: usize) {
        NStr::wrap(s, width, arr, NStr::fWrap_Hyphenate, b"   ", b"   ");
    }

    fn x_print_comment(&self, arr: &mut Vec<string>, arg: &CArgDesc, width: usize) {
        let mut intro = STR!(" ", arg.get_usage_synopsis(true));

        // Print type (and value constraint, if any)
        let attr = arg.get_usage_comment_attr();
        if !attr.is_empty() {
            intro.extend_from_slice(&STR!(" <", attr, ">"));
        }

        // Wrap intro if necessary...
        {
            let find = |s: &[u8]| intro.windows(2).position(|w| w == s).filter(|&i| i <= width / 2);
            let indent = find(b", ").or_else(|| find(b" <")).unwrap_or(0);
            NStr::wrap(&intro, width, arr, NStr::fWrap_Hyphenate, &vec![b' '; indent + 2], b"");
        }

        // Print description
        Self::s_print_comment_body(arr, &arg.m_Comment, width);

        // Print default value, if any
        if arg.m_Class == CArgDesc_KeyDef {
            Self::s_print_comment_body(arr, &STR!("Default = `", arg.m_DefaultValue, "'"), width);
        }

        // Print required/excluded args
        let deps = |dep: EDependency| {
            let l: Vec<&string> = self.m_Dependencies.get(&arg.m_Name).into_iter().flatten().filter(|d| d.m_Dep == dep).map(|d| &d.m_Arg).collect();
            NStr::join(&l, b", ")
        };
        let (require, exclude) = (deps(eRequires), deps(eExcludes));
        if !require.is_empty() {
            Self::s_print_comment_body(arr, &STR!(" * Requires:  ", require), width);
        }
        if !exclude.is_empty() {
            Self::s_print_comment_body(arr, &STR!(" * Incompatible with:  ", exclude), width);
        }
        if arg.s_is_flag() && !arg.m_SetValue {
            Self::s_print_comment_body(arr, b"When the flag is present, its value is FALSE", width);
        }
    }

    /// Print usage and exit. Appends to `str`.
    pub fn print_usage(&self, str: &mut string, detailed: bool) {
        let x = CPrintUsage::new(self);
        let mut arr = Vec::new();

        // SYNOPSIS
        arr.push(b"USAGE".to_vec());
        x.add_synopsis(&mut arr, &self.m_UsageName, b"    ");

        // DESCRIPTION
        arr.push(string::new());
        x.add_description(&mut arr, detailed);

        // details
        if detailed {
            x.add_details(&mut arr);
        } else {
            arr.push(string::new());
            arr.push(b"Use '-help' to print detailed descriptions of command line arguments".to_vec());
        }

        str.extend_from_slice(&NStr::join(&arr, b"\n"));
        str.push(b'\n');
    }

    /// Print argument description in XML format. `version` is the one of the program.
    pub fn print_usage_xml(&self, out: &mut string, version: &[u8]) {
        let mut x = CPrintUsageXml::new(self, out, version);
        x.print_arguments(self);
        // the destructor
        x.m_out.extend_from_slice(b"</ncbi_application>\n");
    }
}

impl Default for CArgDescriptions {
    fn default() -> Self {
        Self::new()
    }
}

struct CPrintUsage<'a> {
    m_desc: &'a CArgDescriptions,
    m_args: Vec<&'a CArgDesc>,
}

impl<'a> CPrintUsage<'a> {
    fn new(desc: &'a CArgDescriptions) -> Self {
        let show_all = !desc.m_HasHidden;
        // Keys and flags, unsorted, just the order they were described by user
        let args = desc.m_KeyFlagArgs.iter().map(|name| &desc.m_Args[name]).filter(|arg| show_all || arg.m_Flags & CArgDescriptions::fHidden == 0).collect();
        CPrintUsage { m_desc: desc, m_args: args }
    }

    fn add_synopsis(&self, arr: &mut Vec<string>, intro: &[u8], prefix: &[u8]) {
        let mut syn = Vec::new();
        if !intro.is_empty() {
            syn.push(intro.to_vec());
        }
        for arg in &self.m_args {
            let synopsis = arg.get_usage_synopsis(false);
            syn.push(if arg.s_is_optional() || arg.s_is_flag() { STR!("[", synopsis, "]") } else { synopsis });
        }
        NStr::wrap_list(&syn, self.m_desc.m_UsageWidth, b" ", arr, 0, prefix, b"  ");
    }

    fn add_description(&self, arr: &mut Vec<string>, detailed: bool) {
        let desc = self.m_desc;
        if desc.m_UsageDescription.is_empty() {
            arr.push(b"DESCRIPTION    -- none".to_vec());
        } else {
            arr.push(b"DESCRIPTION".to_vec());
            let text = if detailed && !desc.m_DetailedDescription.is_empty() { &desc.m_DetailedDescription } else { &desc.m_UsageDescription };
            CArgDescriptions::s_print_comment_body(arr, text, desc.m_UsageWidth);
        }
    }

    fn add_details(&self, arr: &mut Vec<string>) {
        let desc = self.m_desc;
        let (mut req, mut opt) = (Vec::new(), Vec::new());
        // Collect mandatory args
        for arg in self.m_args.iter().filter(|arg| arg.s_is_key() && !arg.s_is_optional()) {
            desc.x_print_comment(&mut req, arg, desc.m_UsageWidth);
        }
        // Collect optional args
        for (grp, group_name) in desc.m_ArgGroups.iter().enumerate() {
            let mut grp_opt = Vec::new();
            let mut group_not_empty = false;
            if !group_name.is_empty() {
                NStr::wrap(group_name, desc.m_UsageWidth, &mut grp_opt, NStr::fWrap_Hyphenate, b" *** ", b" *** ");
            }
            for arg in self.m_args.iter().filter(|arg| arg.s_is_optional() || arg.s_is_flag()) {
                if arg.m_Group == grp {
                    desc.x_print_comment(&mut grp_opt, arg, desc.m_UsageWidth);
                    group_not_empty = true;
                }
            }
            if group_not_empty {
                opt.append(&mut grp_opt);
                opt.push(string::new());
            }
        }
        if !req.is_empty() {
            arr.push(string::new());
            arr.push(b"REQUIRED ARGUMENTS".to_vec());
            arr.append(&mut req);
        }
        if !opt.is_empty() {
            arr.push(string::new());
            arr.push(b"OPTIONAL ARGUMENTS".to_vec());
            arr.append(&mut opt);
        }
    }
}

fn s_write_xml_line(out: &mut string, tag: &str, data: &[u8]) {
    // (the original converts Latin-1 to UTF-8; all texts are ASCII)
    out.extend_from_slice(&STR!("<", tag, ">", NStr::xml_encode(data), "</", tag, ">\n"));
}

struct CPrintUsageXml<'a> {
    m_out: &'a mut string,
}

impl<'a> CPrintUsageXml<'a> {
    fn new(desc: &CArgDescriptions, out: &'a mut string, version: &[u8]) -> Self {
        out.extend_from_slice(b"<?xml version=\"1.0\"?>\n");
        out.extend_from_slice(b"<ncbi_application xmlns=\"ncbi:application\"\n xmlns:xs=\"http://www.w3.org/2001/XMLSchema-instance\"\n xs:schemaLocation=\"ncbi:application ncbi_application.xsd\"\n>\n");
        out.extend_from_slice(b"<program type=\"regular\">\n");
        s_write_xml_line(out, "name", &desc.m_UsageName);
        s_write_xml_line(out, "version", version);
        s_write_xml_line(out, "description", &desc.m_UsageDescription);
        s_write_xml_line(out, "detailed_description", &desc.m_DetailedDescription);
        out.extend_from_slice(b"</program>\n");
        CPrintUsageXml { m_out: out }
    }

    /// Opening, positional and extra arguments, aliases and dependency groups don't exist here.
    fn print_arguments(&mut self, desc: &CArgDescriptions) {
        let out = &mut *self.m_out;
        out.extend_from_slice(b"<arguments>\n");
        // keys
        for a in desc.m_Args.values() {
            if a.s_is_key() {
                let tag = a.print_xml(out);
                out.extend_from_slice(&STR!("</", tag, ">\n"));
            }
        }
        // flags
        for a in desc.m_Args.values() {
            if a.s_is_flag() {
                let tag = a.print_xml(out);
                out.extend_from_slice(&STR!("</", tag, ">\n"));
            }
        }
        if !desc.m_Dependencies.is_empty() {
            out.extend_from_slice(b"<dependencies>\n");
            for (arg1, dep) in desc.m_Dependencies.iter().flat_map(|(arg1, deps)| deps.iter().map(move |dep| (arg1, dep))) {
                if dep.m_Dep == eRequires {
                    out.extend_from_slice(b"<first_requires_second>\n");
                    s_write_xml_line(out, "arg1", arg1);
                    s_write_xml_line(out, "arg2", &dep.m_Arg);
                    out.extend_from_slice(b"</first_requires_second>\n");
                }
            }
            for (arg1, dep) in desc.m_Dependencies.iter().flat_map(|(arg1, deps)| deps.iter().map(move |dep| (arg1, dep))) {
                if dep.m_Dep == eExcludes {
                    out.extend_from_slice(b"<first_excludes_second>\n");
                    s_write_xml_line(out, "arg1", arg1);
                    s_write_xml_line(out, "arg2", &dep.m_Arg);
                    out.extend_from_slice(b"</first_excludes_second>\n");
                }
            }
            out.extend_from_slice(b"</dependencies>\n");
        }
        out.extend_from_slice(b"</arguments>\n");
    }
}

/// Abstract base class for defining argument constraints. An error in `verify` means that the value is wrong.
pub trait CArgAllow: Send {
    /// Verify if specified value is allowed.
    fn verify(&self, value: &[u8]) -> Result<bool, CException>;
    /// Get usage information.
    fn get_usage(&self) -> string;
    /// Print constraints in XML format
    fn print_usage_xml(&self, _out: &mut string) {}
}

/// Define constraint to describe string argument.
pub struct CArgAllow_Strings {
    /// Set of allowed string values
    m_Strings: BTreeSet<string>,
}

impl CArgAllow_Strings {
    pub fn new(values: &[&str]) -> Self {
        CArgAllow_Strings { m_Strings: values.iter().map(|&s| s.into()).collect() }
    }

    /// Add allowed string values
    pub fn allow(&mut self, value: &str) {
        self.m_Strings.insert(value.into());
    }
}

impl CArgAllow for CArgAllow_Strings {
    fn verify(&self, value: &[u8]) -> Result<bool, CException> {
        Ok(self.m_Strings.contains(value))
    }

    fn get_usage(&self) -> string {
        if self.m_Strings.is_empty() {
            return b"ERROR:  Constraint with no values allowed(?!)".to_vec();
        }
        let l: Vec<string> = self.m_Strings.iter().map(|s| STR!("`", s, "'")).collect();
        NStr::join(&l, b", ")
    }

    fn print_usage_xml(&self, out: &mut string) {
        out.extend_from_slice(b"<Strings case_sensitive=\"true\">\n");
        for p in &self.m_Strings {
            s_write_xml_line(out, "value", p);
        }
        out.extend_from_slice(b"</Strings>\n");
    }
}

/// Define constraint to describe range of integer values.
pub struct CArgAllow_Integers {
    m_Min: i32,
    m_Max: i32,
}

impl CArgAllow_Integers {
    /// Constructor specifying range of allowed integer values.
    pub fn new(x_min: i32, x_max: i32) -> Self {
        CArgAllow_Integers { m_Min: x_min, m_Max: x_max }
    }
}

/// `GetUsage()` for one range; the arguments tell whether an end has the smallest or largest number
fn s_range_usage(x_min: string, x_max: string, no_min: bool, no_max: bool) -> string {
    if x_min == x_max {
        x_min
    } else {
        match (no_min, no_max) {
            (true, false) => STR!("less or equal to ", x_max),
            (false, true) => STR!("greater or equal to ", x_min),
            (true, true) => string::new(),
            (false, false) => STR!(x_min, "..", x_max),
        }
    }
}

impl CArgAllow for CArgAllow_Integers {
    fn verify(&self, value: &[u8]) -> Result<bool, CException> {
        let val = s_string_to_int8(value)?;
        Ok(self.m_Min as i64 <= val && val <= self.m_Max as i64)
    }

    fn get_usage(&self) -> string {
        s_range_usage(self.m_Min.to_string().into(), self.m_Max.to_string().into(), self.m_Min == i32::MIN, self.m_Max == i32::MAX)
    }

    fn print_usage_xml(&self, out: &mut string) {
        out.extend_from_slice(b"<Integers>\n");
        s_write_xml_line(out, "min", self.m_Min.to_string().as_bytes());
        s_write_xml_line(out, "max", self.m_Max.to_string().as_bytes());
        out.extend_from_slice(b"</Integers>\n");
    }
}

/// Define constraint to describe range of double values.
pub struct CArgAllow_Doubles {
    m_Min: f64,
    m_Max: f64,
}

impl CArgAllow_Doubles {
    /// Constructor specifying range of allowed double values.
    pub fn new(x_min: f64, x_max: f64) -> Self {
        CArgAllow_Doubles { m_Min: x_min, m_Max: x_max }
    }
}

impl CArgAllow for CArgAllow_Doubles {
    fn verify(&self, value: &[u8]) -> Result<bool, CException> {
        let val = NStr::string_to_double(value, NStr::fDecimalPosixOrLocal)?;
        Ok(self.m_Min <= val && val <= self.m_Max)
    }

    fn get_usage(&self) -> string {
        s_range_usage(NStr::double_to_string(self.m_Min), NStr::double_to_string(self.m_Max), self.m_Min == f64::MIN, self.m_Max == f64::MAX)
    }

    fn print_usage_xml(&self, out: &mut string) {
        out.extend_from_slice(b"<Doubles>\n");
        s_write_xml_line(out, "min", &NStr::double_to_string(self.m_Min));
        s_write_xml_line(out, "max", &NStr::double_to_string(self.m_Max));
        out.extend_from_slice(b"</Doubles>\n");
    }
}
