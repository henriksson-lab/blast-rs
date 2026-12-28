//! corelib/ncbi_param: parameters from the environment or the configuration file.
//!
//! Left out: the parameter classes, which add a cache and a default to this function.
use super::ncbiapp::CNcbiApplicationAPI;
use super::string;
use std::os::unix::ffi::{OsStrExt, OsStringExt};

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
