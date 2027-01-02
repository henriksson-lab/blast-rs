//! The parts of the NCBI C++ toolkit's `corelib` that BLAST calls.
pub mod ncbi_bswap;
pub mod ncbi_config;
pub mod ncbi_param;
pub mod ncbi_system;
pub mod ncbi_url;
pub mod ncbiapp;
pub mod ncbireg;
pub mod metareg;
pub mod version;
pub mod ncbiargs;
pub mod ncbidiag;
pub mod ncbiexpt;
pub mod ncbifile;
pub mod ncbimtx;
pub mod ncbiobj;
pub mod ncbistr;
pub mod ncbistre;
mod ncbistr_double;
mod ncbistr_num;
pub mod ncbistr_utf8;
mod ncbistr_wrap;
pub mod ncbithr;
pub mod ncbitime;
pub mod request_ctx;
pub mod ncbiutil;
pub(crate) mod platform;

/// `std::string`: bytes, not UTF-8. File names and deflines can hold anything.
pub type string = Vec<u8>;
/// `string::npos`
pub const NPOS: usize = usize::MAX;

/// `NCBI_PACKAGE_VERSION` of the BLAST+ release
pub const kPackageVersion: &str = "2.17.0";

/// C++ `a + b + ...` on strings: joins anything that has bytes into a new `string`.
#[doc(hidden)]
#[macro_export]
macro_rules! STR {
    ($($x:expr),* $(,)?) => { [$(::std::convert::AsRef::<[u8]>::as_ref(&$x)),*].concat() };
}
