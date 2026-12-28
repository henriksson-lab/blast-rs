//! The original C core, compiled for comparison. Test-only.
#![allow(non_upper_case_globals)]
use core::ffi::{c_char, c_void};

pub mod generated;

pub type Sink = extern "C" fn(*mut c_void, c_char, *const c_char, *const c_char, usize, usize, *const u8, usize);
