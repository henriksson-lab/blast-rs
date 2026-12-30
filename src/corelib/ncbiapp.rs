//! corelib/ncbiapp: the running application: its configuration, arguments and messages.
//!
//! Left out: the log of the application's start and stop, limits on memory and time, and `NCBI_CONFIG__LOG__*`.
//! `NCBI_CONFIG_OVERRIDES` is read with the configuration: a file with errors gives an error, where the original crashes.
use crate::corelib::ncbithr::CThread;
use super::ncbi_param::get_env;
use super::ncbiargs::{CArgDescriptions, CArgException, CArgHelpException, CArgs, THideStdArgs, s_ArgCfgFile, s_ArgDelimiter, s_ArgDryRun, s_ArgFullVersion, s_ArgFullVersionJson, s_ArgFullVersionXml, s_ArgLogFile, s_ArgVersion};
use super::ncbidiag::*;
use super::ncbiexpt::CException;
use super::ncbifile::*;
pub use super::ncbireg::CNcbiRegistry;
use super::metareg::ENameStyle::*;
use super::ncbistr::NStr;
use super::ncbistre::CNcbiOstream;
use super::version::CVersionAPI;
use super::string;
use crate::{NCBI_THROW, STR};
use std::os::unix::ffi::OsStrExt;
use std::sync::atomic::{AtomicPtr, Ordering};
use std::sync::{Arc, OnceLock};

const Corelib_App: i32 = 106;

/// `CAppException`
pub struct CAppException;

impl CAppException {
    /// Command-line argument description not found
    pub const eUnsetArgs: i32 = 0;
    /// Registry file cannot be opened
    pub const eNoRegistry: i32 = 4;
}

/// `CNcbiApplicationAPI`: what other code asks the running application for
#[derive(Default)]
pub struct CNcbiApplicationAPI {
    pub m_config: CNcbiRegistry,
    /// Name of the program
    pub m_ProgramDisplayName: string,
}

static m_Instance: AtomicPtr<CNcbiApplicationAPI> = AtomicPtr::new(std::ptr::null_mut());

impl CNcbiApplicationAPI {
    /// The running application; none when BLAST is used as a library.
    pub fn instance() -> Option<&'static CNcbiApplicationAPI> {
        unsafe { m_Instance.load(Ordering::Acquire).as_ref() }
    }

    /// Makes this the running application, for the rest of the process.
    pub fn set_instance(self) {
        m_Instance.store(Box::into_raw(Box::new(self)), Ordering::Release);
    }

    pub fn get_config(&self) -> &CNcbiRegistry {
        &self.m_config
    }

    /// Get the application's "display" name: the one it was started with, without directory and extension
    pub fn get_program_display_name(&self) -> string {
        self.m_ProgramDisplayName.clone()
    }

    /// `FindProgramExecutablePath`: as it was called, and with links followed
    pub fn find_program_executable_path(argv0: &string) -> (string, string) {
        if argv0.is_empty() {
            return Default::default();
        }
        let mut app_path = argv0.clone();
        if !CDirEntry::is_absolute_path(&app_path) {
            if CFile::new(&app_path).exists() {
                app_path = STR!(CDir::get_cwd(), "/", app_path);
            } else {
                // try to find it among the elements of PATH
                let (_, base, _) = CDirEntry::split_path(&app_path);
                let env_path = get_env(b"PATH");
                let mut dirs = env_path.split(|&c| c == b':').filter(|d| !d.is_empty());
                app_path = dirs.find_map(|d| Some(CDirEntry::make_path(d, &base, b"")).filter(|p| CFile::new(p).exists())).unwrap_or_else(|| argv0.clone());
            }
        }
        let normalize = |path: &string, links| CDirEntry::normalize_path(path, links).unwrap_or_else(|_| path.clone());
        let path = normalize(&app_path, eIgnoreLinks);
        let real_path = normalize(&path, eFollowLinks);
        (path, real_path)
    }
}

/// What the application's `Init` sets up
#[derive(Default)]
pub struct CAppSetup {
    m_HideArgs: THideStdArgs,
    m_ArgDesc: Option<CArgDescriptions>,
    m_Args: Option<CArgs>,
    m_Arguments: Vec<string>,
    m_DefaultConfig: string,
}

impl CAppSetup {
    /// Set the hide mask for the Hide Std Flags.
    pub fn hide_std_args(&mut self, hide_mask: THideStdArgs) {
        self.m_HideArgs = hide_mask;
    }

    /// `GetArguments().GetProgramBasename()`
    pub fn get_program_basename(&self) -> string {
        let name = self.m_Arguments.first().cloned().unwrap_or_default();
        match name.iter().rposition(|c| b"/\\:".contains(c)) {
            None => name,
            Some(base_pos) => name[base_pos + 1..].to_vec(),
        }
    }

    /// Setup the command line argument descriptions, and read the arguments.
    pub fn setup_arg_descriptions(&mut self, mut arg_desc: CArgDescriptions) -> Result<(), CException> {
        // Add logfile and conffile arguments
        let added = arg_desc.add_default_file_arguments(&self.m_DefaultConfig);
        let args = added.and_then(|()| arg_desc.create_args(&self.m_Arguments));
        self.m_ArgDesc = Some(arg_desc);
        self.m_Args = Some(args?);
        Ok(())
    }

    /// `GetArgs()`, for an `Init` that uses them after `setup_arg_descriptions`
    pub fn get_args(&self) -> Option<&CArgs> {
        self.m_Args.as_ref()
    }

    fn x_add_default_args(&mut self) {
        if let Some(desc) = &mut self.m_ArgDesc {
            desc.add_std_arguments(self.m_HideArgs).expect("the standard arguments are valid");
        }
    }
}

static m_Arguments: OnceLock<Vec<string>> = OnceLock::new();

/// `GetArguments()`: the command line, with the program's name first; empty if the program didn't start with `app_main`
pub fn get_arguments() -> &'static [string] {
    m_Arguments.get().map_or(&[], |a| a)
}

/// `CNcbiApplication`: a program
pub trait CNcbiApplication {
    /// `GetFullVersion()`: major, minor and patch level, and the component's name behind them. A program that doesn't set it has the one of the
    /// package.
    fn get_version(&self) -> string {
        b"2.17.0".to_vec()
    }

    /// The package that the program belongs to, and its version
    fn get_package(&self) -> string {
        b"blast 2.17.0".to_vec()
    }

    /// Initialize the application: describe the arguments
    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException>;

    /// Run the application; the result is the exit code.
    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException>;
}

/// `LoadConfig` with the flag `fWithNcbirc`. `conf`: the name of the file; empty for the default.
fn s_load_config(setup: &mut CAppSetup, conf: &string, exepath: &string, real_path: &string) -> Result<CNcbiRegistry, CException> {
    let split = |p: &string| match p.iter().rposition(|c| b"/\\:".contains(c)) {
        Some(pos) => (p[..pos + 1].to_vec(), p[pos + 1..].to_vec()),
        None => (string::new(), p.clone()),
    };
    let basename = split(exepath).1;
    let basename2 = split(real_path).1;
    let mut reg = CNcbiRegistry::new()?;
    let mut found = None;
    if conf.is_empty() {
        for name in [&basename, &basename2] {
            if found.is_none() && !(std::ptr::eq(name, &basename2) && basename == basename2) {
                found = reg.load(name, eName_Ini)?;
            }
        }
        if let Some(path) = &found {
            setup.m_DefaultConfig = split(path).1;
        }
    } else {
        found = reg.load(conf, eName_AsIs)?;
    }
    if found.is_none() {
        if conf.contains(&b'/') {
            NCBI_THROW!(CAppException, eNoRegistry, STR!("Registry file \"", conf, "\" cannot be opened"));
        }
        err_post_x(Corelib_App, 11, eDiag_Info, &STR!("Registry file of application \"", basename, "\" is not found"));
        reg.include_ncbirc_if_allowed(false);
    }
    Ok(reg)
}

/// `x_TryInit`
fn s_try_init(app: &mut dyn CNcbiApplication, setup: &mut CAppSetup, conf: &string, log_file: Option<&string>, exe: &(string, string)) -> Result<(), CException> {
    let reg = s_load_config(setup, conf, &exe.0, &exe.1)?;
    // the log is set up now
    if let Some(f) = log_file {
        set_log_file(f);
    }
    // they are there already, as the log is the same as before
    discard_messages();
    // x_HonorStandardSettings
    if let Some(sev) = str_to_severity_level(&reg.get(b"DEBUG", b"DIAG_POST_LEVEL")) {
        set_diag_fixed_post_level(sev);
    }
    CNcbiApplicationAPI { m_config: reg, m_ProgramDisplayName: CDirEntry::split_path(&exe.0).1 }.set_instance();
    app.init(setup)
}

/// `x_TryMain`: the exit code, or an exception for wrong arguments
fn s_try_main(app: &mut dyn CNcbiApplication, setup: &mut CAppSetup, conf: &string, log_file: Option<&string>, exe: &(string, string), dry_run: bool) -> Result<i32, CException> {
    if let Err(e) = s_try_init(app, setup, conf, log_file, exe) {
        if e.class == "CArgException" {
            return Err(e);
        } else if e.class != "CArgHelpException" {
            if e.is_std() {
                err_post_x(Corelib_App, 6, eDiag_Error, &STR!("Application's initialization failed: ", e.what()));
            } else {
                ncbi_report_exception_x(Corelib_App, 15, "Application's initialization failed", &e);
            }
            return Ok(2);
        }
        setup.x_add_default_args();
        let desc = setup.m_ArgDesc.as_mut().expect("the arguments were read with this");
        let code = e.m_err_code;
        if code == CArgHelpException::eHelpXml {
            let mut str = string::new();
            // `CVersionInfo::Print()` doesn't print the "+" that `CBlastVersion` adds
            let version = app.get_version();
            desc.print_usage_xml(&mut str, version.strip_suffix(b"+").unwrap_or(&version));
            CNcbiOstream::cout().write(&str);
            return Ok(0);
        }
        desc.show_all_arguments(code == CArgHelpException::eHelpShowAll);
        let mut str = string::new();
        desc.print_usage(&mut str, code == CArgHelpException::eHelpFull || code == CArgHelpException::eHelpShowAll);
        CNcbiOstream::cout().write(&str);
        return Ok(if code == CArgHelpException::eHelpErr { 2 } else { 0 });
    }
    if dry_run {
        err_post_x(Corelib_App, 1, eDiag_Info, b"DryRun: default implementation does nothing");
        return Ok(0);
    }
    let args = Arc::new(setup.m_Args.take().expect("Init reads the arguments"));
    match app.run(&args) {
        Ok(status) => Ok(status),
        Err(e) if e.is_a("CArgException") => Err(e.rethrow_same(file!(), line!(), "Application's execution failed".into())),
        Err(e) if e.is_std() => {
            err_post_x(Corelib_App, 7, eDiag_Error, &STR!("Application's execution failed: ", e.what()));
            Ok(3)
        }
        Err(e) => {
            ncbi_report_exception_x(Corelib_App, 16, "Application's execution failed", &e);
            Ok(3)
        }
    }
}

/// `AppMain`: runs the program with the arguments of the process. Returns the exit code. The first argument is the name of the
/// program, which in the original is that of the executable. The rest is as if it had been called by that name.
pub fn app_main(app: &mut dyn CNcbiApplication) -> i32 {
    use std::os::unix::ffi::OsStringExt;
    let mut argv: Vec<string> = std::env::args_os().map(|a| a.into_vec()).collect();
    let mut exe = CNcbiApplicationAPI::find_program_executable_path(&argv.remove(0));
    for path in [&mut exe.0, &mut exe.1] {
        path.truncate(path.iter().rposition(|&c| c == b'/').map_or(0, |i| i + 1));
        path.extend_from_slice(&argv[0]);
    }
    if cfg!(target_os = "macos") {
        s_mac_arg_munging(&mut argv, &exe.0);
    }
    // without a configuration until it is loaded
    CNcbiApplicationAPI { m_config: CNcbiRegistry::default(), m_ProgramDisplayName: CDirEntry::split_path(&exe.0).1 }.set_instance();
    // a failed check in a thread ends the program, as a crash does in the original, instead of leaving the others waiting
    let report = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        report(info);
        std::process::abort();
    }));
    // this is the main thread
    CThread::get_self();
    init_messages();
    let status = s_app_main(app, argv, exe);
    flush_messages();
    CNcbiOstream::cout().flush();
    status
}

/// What an argument prints that asks for the version
fn s_print_version(app: &dyn CNcbiApplication, arg: &[u8], appname: &[u8]) -> Option<string> {
    let (version, package) = (app.get_version(), app.get_package());
    let (name, package_version, _) = NStr::split_in_two(&package, b" ");
    let version = CVersionAPI { m_VersionInfo: &version, m_Package: (name, package_version) };
    match std::str::from_utf8(arg).ok()? {
        s_ArgVersion => Some(version.print_short(appname)),
        s_ArgFullVersion => Some(version.print(appname)),
        s_ArgFullVersionXml => Some(version.print_xml(appname)),
        s_ArgFullVersionJson => Some(version.print_json(appname)),
        _ => None,
    }
}

/// `s_MacArgMunging`: on macOS a program without arguments takes them from the file `<program>.args` next to it, if there is one.
fn s_mac_arg_munging(argv: &mut Vec<string>, exepath: &string) {
    // Process Serial Number, in situations where the application could have no other arguments
    if argv.len() == 2 && argv[1].starts_with(b"-psn_") {
        argv.pop();
    }
    if argv.len() > 1 {
        return;
    }
    // arguments are separated by whitespace. Can be on more than one line.
    if let Ok(text) = std::fs::read(std::ffi::OsStr::from_bytes(&STR!(exepath, ".args"))) {
        argv.extend(text.split(|c| b" \t\n\r\x0b\x0c".contains(c)).filter(|x| !x.is_empty()).map(|x| x.to_vec()));
    }
}

fn s_app_main(app: &mut dyn CNcbiApplication, mut argv: Vec<string>, exe: (string, string)) -> i32 {
    // `-name value` or `-name=value`
    let value_of = |argv: &[string], i: usize, name: &str| -> Option<string> {
        if argv[i] == name.as_bytes() {
            argv.get(i + 1).cloned()
        } else {
            argv[i].strip_prefix(name.as_bytes())?.strip_prefix(b"=").map(|v| v.to_vec())
        }
    };
    let mut log_file = None;
    let mut i = 1;
    while i < argv.len() && argv[i] != s_ArgDelimiter.as_bytes() {
        if let Some(f) = value_of(&argv, i, s_ArgLogFile) {
            i += (argv[i] == s_ArgLogFile.as_bytes()) as usize;
            log_file = Some(f);
        }
        i += 1;
    }
    // a file that can't be opened leaves the messages on stderr
    if let Some(f) = &log_file {
        set_log_file(f);
    }

    let appname = CDirEntry::split_path(&exe.0).1;

    // Scan command line for special arguments
    let mut conf = string::new();
    let mut dry_run = false;
    let mut i = 1;
    while i < argv.len() && argv[i] != s_ArgDelimiter.as_bytes() {
        if (argv[i] == s_ArgLogFile.as_bytes() || argv[i] == s_ArgCfgFile.as_bytes()) && i + 1 == argv.len() {
            // without a value it is dropped
            argv.pop();
            break;
        } else if argv[i] == s_ArgLogFile.as_bytes() {
            i += 1;
        } else if let Some(f) = value_of(&argv, i, s_ArgCfgFile) {
            i += (argv[i] == s_ArgCfgFile.as_bytes()) as usize;
            conf = f;
        } else if let Some(print) = s_print_version(app, &argv[i], &appname) {
            CNcbiOstream::cout().write(print);
            discard_messages();
            return 0;
        } else if argv[i] == s_ArgDryRun.as_bytes() {
            dry_run = true;
            argv.remove(i);
            continue;
        }
        i += 1;
    }
    if !conf.is_empty() && !CFile::new(&conf).exists() {
        err_post_x(Corelib_App, 23, eDiag_Critical, &STR!("Registry file \"", conf, "\" not found, aborting."));
        std::process::exit(255);
    }

    if let Some(sev) = str_to_severity_level(&get_env(b"DIAG_POST_LEVEL")) {
        set_diag_fixed_post_level(sev);
    }

    m_Arguments.get_or_init(|| argv.clone());
    let mut setup = CAppSetup { m_Arguments: argv, ..Default::default() };
    match s_try_main(app, &mut setup, &conf, log_file.as_ref(), &exe, dry_run) {
        Ok(status) => status,
        Err(e) => {
            // Print USAGE and the exception error message
            if e.m_err_code != CArgException::eNoValue && setup.m_ArgDesc.is_some() {
                setup.x_add_default_args();
                let mut str = string::new();
                setup.m_ArgDesc.as_ref().unwrap().print_usage(&mut str, false);
                CNcbiOstream::cout().flush();
                if log_file.is_some_and(|f| CFile::new(&f).exists()) {
                    str.extend_from_slice(b"Error in command-line arguments. See error logs for more details.\n");
                }
                str.extend_from_slice(&[b'='; 72]);
                str.extend_from_slice(b"\n\n");
                use std::io::Write;
                let _ = std::io::stderr().write_all(&str);
            }
            set_diag_post_all_flags_severity();
            ncbi_report_exception_x(Corelib_App, 18, "", &e);
            1
        }
    }
}
