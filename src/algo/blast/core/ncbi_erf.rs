//! Port of `src/algo/blast/core/ncbi_erf.c` (NCBI BLAST+ 2.17.0).

use ncbi_toolkit::c_compat::{libm_erf, libm_erfc};

pub unsafe extern "C-unwind" fn blast_erf(x: f64) -> f64 {
    /* HAVE_ERF branch; the C fallback for systems without erf() is not compiled */
    libm_erf(x)
}

pub unsafe extern "C-unwind" fn blast_erf_c(x: f64) -> f64 {
    /* HAVE_ERF branch, as above */
    libm_erfc(x)
}
