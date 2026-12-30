//! corelib/ncbi_param: parameters from the environment or the configuration file.
//!
//! Left out: the parameter classes, which add a cache to these functions, and setting values.
use super::ncbiapp::CNcbiApplicationAPI;
use super::ncbidiag::{eDiag_Error, err_post};
use super::ncbiexpt::CException;
use super::ncbistr::NStr;
use super::string;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::os::unix::ffi::{OsStrExt, OsStringExt};
use std::sync::Mutex;

/// `CNcbiEnvironment::Get`: empty if missing.
pub fn get_env(name: &[u8]) -> string {
    std::env::var_os(std::ffi::OsStr::from_bytes(name)).map(|v| v.into_vec()).unwrap_or_default()
}

fn s_get_env_var_name(section: &str, variable: &str, env_var_name: &str) -> string {
    let env_var = if !env_var_name.is_empty() {
        env_var_name.to_string()
    } else if !section.is_empty() {
        format!("NCBI_CONFIG__{section}__{variable}")
    } else {
        format!("NCBI_CONFIG__{variable}")
    };
    env_var.to_ascii_uppercase().into_bytes()
}

pub fn g_get_config_string(section: &str, variable: &str, env_var_name: &str, default_value: &str) -> string {
    let str = get_env(&s_get_env_var_name(section, variable, env_var_name));
    if !str.is_empty() {
        return str;
    }
    if !section.is_empty()
        && let Some(app) = CNcbiApplicationAPI::instance()
    {
        let s = app.get_config().get(section.as_bytes(), variable.as_bytes());
        if !s.is_empty() {
            return s;
        }
    }
    default_value.into()
}

/// `CParam<...>::GetDefault()`: the value of a parameter that has a type. An invalid value is an error the first time (`eState_Error`),
/// and then the parameter has its default.
fn s_get_param<T>(section: &str, variable: &str, env_var_name: &str, default_value: T, parse: impl Fn(&[u8]) -> Result<T, CException>) -> Result<T, CException> {
    let config_value = g_get_config_string(section, variable, env_var_name, "");
    if config_value.is_empty() {
        return Ok(default_value);
    }
    static errors: Mutex<BTreeSet<String>> = Mutex::new(BTreeSet::new());
    parse(&config_value).or_else(|exc| {
        let name = format!("{section}/{variable}");
        let msg = format!("Error reading CParam value {name}");
        if !errors.lock().unwrap_or_else(|e| e.into_inner()).insert(name) {
            return Ok(default_value);
        }
        err_post(eDiag_Error, msg.as_bytes());
        Err(exc)
    })
}

pub fn get_param_bool(section: &str, variable: &str, env_var_name: &str, default_value: bool) -> Result<bool, CException> {
    s_get_param(section, variable, env_var_name, default_value, |s| NStr::string_to_bool(s).or_else(|_| Ok(NStr::string_to_int(s, 0, 10)? != 0)))
}

pub fn get_param_int(section: &str, variable: &str, env_var_name: &str, default_value: i32) -> Result<i32, CException> {
    s_get_param(section, variable, env_var_name, default_value, s_read_int)
}

pub fn get_param_int8(section: &str, variable: &str, env_var_name: &str, default_value: i64) -> Result<i64, CException> {
    s_get_param(section, variable, env_var_name, default_value, s_read_int)
}

/// `istream >> int`: what comes after the number doesn't matter
fn s_read_int<T: std::str::FromStr>(str: &[u8]) -> Result<T, CException> {
    let s = str.trim_ascii_start();
    let sign = usize::from(matches!(s.first(), Some(b'+' | b'-')));
    let digits = s[sign..].iter().take_while(|c| c.is_ascii_digit()).count();
    match std::str::from_utf8(&s[..sign + digits]).ok().and_then(|x| x.parse().ok()) {
        Some(value) => Ok(value),
        None => NCBI_THROW!(CParamException, eParserError, STR!("Can not initialize parameter from string: ", str)),
    }
}

pub struct CParamException;
impl CParamException {
    pub const eParserError: i32 = 0;
}
