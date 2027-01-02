//! Lists of messages: NCBI's linked list, and the port's Vec.
use super::search::Side;
use blast_rs::algo::blast::core::blast_message::Blast_Message;
use blast_rs::algo::blast::core::blast_diagnostics::{BlastGappedStats, BlastRawCutoffs, BlastUngappedStats};
use std::ffi::{CStr, c_char, c_void};
use std::fmt::Write;
use std::ptr::null_mut;

#[repr(C)]
pub struct COrigin { pub filename: *mut c_char, pub lineno: i32 }
/// The structure of blast_message.h
#[repr(C)]
pub struct CMessage { pub next: *mut CMessage, pub severity: u32, pub message: *mut c_char, pub origin: *mut COrigin, pub context: i32 }

pub struct Messages { side: Side, pub c: *mut CMessage, pub rust: Vec<Blast_Message> }
/// Severity, code, text, and where it is from
pub type Listed = (u32, i32, String, Option<(String, i32)>);
impl Messages {
    pub fn new(side: Side) -> Self { Messages { side, c: null_mut(), rust: vec![] } }
    /// Severity, context, text and origin of each
    pub fn list(&self) -> Vec<Listed> {
        let text = |p: &CStr| p.to_string_lossy().into_owned();
        match self.side {
            Side::C => std::iter::successors(unsafe { self.c.as_ref() }, |m| unsafe { m.next.as_ref() })
                .map(|m| unsafe { (m.severity, m.context, text(CStr::from_ptr(m.message)), m.origin.as_ref().map(|o| (text(CStr::from_ptr(o.filename)), o.lineno))) }).collect(),
            Side::Rust => self.rust.iter().map(|m| (m.severity, m.context, text(&m.message), m.origin.as_ref().map(|o| (text(&o.filename), o.lineno)))).collect(),
        }
    }
    pub fn text(&self) -> String {
        let mut o = String::new();
        for (severity, context, message, origin) in self.list() {
            write!(o, "[{severity} {context} {message}").unwrap();
            if let Some((file, line)) = origin { write!(o, " {file}:{line}").unwrap() }
            o.push(']');
        }
        o
    }
}
impl Drop for Messages {
    fn drop(&mut self) {
        if let Side::C = self.side { unsafe { crate::c_fn!(oracle_blast_message__Blast_MessageFree: unsafe extern "C-unwind" fn(*mut CMessage) -> *mut CMessage)(self.c) }; }
    }
}

/// `swapped!(side, module::function, oracle function, (A first, B second; port's type, port's value; NCBI's type, NCBI's value; C fourth))`
/// calls NCBI's function or the port's, which differ in the type of one parameter.
#[macro_export]
macro_rules! swapped {
    ($side:expr, $($p:ident)::+, $sym:ident, ($($A:ident $a:expr),*; $t:ty, $r:expr; $ct:ty, $c:expr; $($B:ident $b:expr),*)) => {{
        /// NCBI's function, with the types of the port's
        unsafe fn typed<$($A,)* $($B,)* R>(_: unsafe fn($($A,)* $t $(, $B)*) -> R, p: *const std::ffi::c_void) -> unsafe extern "C-unwind" fn($($A,)* $ct $(, $B)*) -> R { unsafe { std::mem::transmute(p) } }
        let rust: unsafe fn($($crate::swapped!(_ $A),)* $t $(, $crate::swapped!(_ $B))*) -> _ = blast_rs::algo::blast::core::$($p)::+;
        match $side {
            $crate::common::search::Side::C => typed(rust, blast_oracle::generated::$sym as *const std::ffi::c_void)($($a,)* $c $(, $b)*),
            $crate::common::search::Side::Rust => rust($($a,)* $r $(, $b)*),
        }
    }};
    // two such parameters
    ($side:expr, $($p:ident)::+, $sym:ident, ($($A:ident $a:expr),*; $t:ty, $r:expr; $ct:ty, $c:expr; $($B:ident $b:expr),*; $t2:ty, $r2:expr; $ct2:ty, $c2:expr; $($C:ident $d:expr),*)) => {{
        unsafe fn typed<$($A,)* $($B,)* $($C,)* R>(_: unsafe fn($($A,)* $t, $($B,)* $t2 $(, $C)*) -> R, p: *const std::ffi::c_void) -> unsafe extern "C-unwind" fn($($A,)* $ct, $($B,)* $ct2 $(, $C)*) -> R { unsafe { std::mem::transmute(p) } }
        let rust: unsafe fn($($crate::swapped!(_ $A),)* $t, $($crate::swapped!(_ $B),)* $t2 $(, $crate::swapped!(_ $C))*) -> _ = blast_rs::algo::blast::core::$($p)::+;
        match $side {
            $crate::common::search::Side::C => typed(rust, blast_oracle::generated::$sym as *const std::ffi::c_void)($($a,)* $c, $($b,)* $c2 $(, $d)*),
            $crate::common::search::Side::Rust => rust($($a,)* $r, $($b,)* $r2 $(, $d)*),
        }
    }};
    (_ $A:ident) => { _ };
}
/// `with_messages!(side, module::function, oracle function, (A first, B second; messages; C fourth))` for a list of messages.
/// `; mut messages` if the port's function takes a list in any case.
#[macro_export]
macro_rules! with_messages {
    ($side:expr, $($p:ident)::+, $sym:ident, ($($A:ident $a:expr),*; mut $m:expr $(; $($B:ident $b:expr),*)?)) => {
        $crate::swapped!($side, $($p)::+, $sym, ($($A $a),*; &mut Vec<blast_rs::algo::blast::core::blast_message::Blast_Message>, &mut $m.rust; *mut *mut $crate::common::messages::CMessage, &mut $m.c; $($($B $b),*)?))
    };
    ($side:expr, $($p:ident)::+, $sym:ident, ($($A:ident $a:expr),*; $m:expr $(; $($B:ident $b:expr),*)?)) => {
        $crate::swapped!($side, $($p)::+, $sym, ($($A $a),*; Option<&mut Vec<blast_rs::algo::blast::core::blast_message::Blast_Message>>, Some(&mut $m.rust); *mut *mut $crate::common::messages::CMessage, &mut $m.c; $($($B $b),*)?))
    };
}

/// The structure of blast_diagnostics.h
#[repr(C)]
pub struct CDiagnostics { pub ungapped_stat: *mut BlastUngappedStats, pub gapped_stat: *mut BlastGappedStats, pub cutoffs: *mut BlastRawCutoffs, pub mt_lock: *mut c_void }
pub type NewDiagnostics = unsafe extern "C-unwind" fn() -> *mut CDiagnostics;
pub type FreeDiagnostics = unsafe extern "C-unwind" fn(*mut CDiagnostics) -> *mut CDiagnostics;
