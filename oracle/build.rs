//! Compiles the original C core, one wrapper per source file, with the same
//! language flags and optimisation NCBI uses. OpenMP is off, as in NCBI's Mac build.
use std::path::Path;

fn main() {
    let here = std::env::var("CARGO_MANIFEST_DIR").unwrap();
    let cxx = format!("{here}/../reference/src/ncbi-blast-2.17.0+-src/c++");
    assert!(Path::new(&cxx).exists(), "BLAST+ source missing at {cxx}");
    let mut b = cc::Build::new();
    for f in std::fs::read_dir(format!("{here}/generated")).unwrap() {
        let p = f.unwrap().path();
        if p.extension().is_some_and(|e| e == "c") {
            b.file(p);
        }
    }
    b.file(format!("{here}/support.c"));
    b.include(&here).include(format!("{here}/config")).include(format!("{cxx}/include")).include(&cxx);
    // a * b + c is rounded twice, as on baseline x86-64: with contraction on, the result
    // depends on which loops this version of clang happens to vectorise.
    b.flag("-ffp-contract=off").flag("-std=gnu18").flag("-fgnu89-inline").opt_level(3);
    // With BLAST_ASSERT the C checks its assertions as a Rust debug build does.
    println!("cargo:rerun-if-env-changed=BLAST_ASSERT");
    if std::env::var_os("BLAST_ASSERT").is_none() { b.define("NDEBUG", None); }
    b.define("_MT", None).define("_REENTRANT", None).define("_THREAD_SAFE", None);
    println!("cargo:rerun-if-env-changed=BLAST_COVERAGE");
    if std::env::var_os("BLAST_COVERAGE").is_some() {       // tools/coverage.sh
        b.flag("-fprofile-instr-generate").flag("-fcoverage-mapping");
    }
    b.warnings(false).compile("blast_oracle");
    println!("cargo:rustc-link-lib=pthread");
    for p in ["generated", "support.c", "oracle.h", "config", "build.rs"] {
        println!("cargo:rerun-if-changed={here}/{p}");
    }
}
