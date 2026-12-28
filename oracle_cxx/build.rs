use std::path::Path;

/// Libraries of the original, users before what they use.
const LIBS: &[&str] = &[
    "xblast", "utrtprof", "xalgoblastdbindex", "composition_adjustment", "xalgodustmask", "xalgowinmask", "seqmasks_io", "seqdb", "blast_services", "ncbi_xloader_blastdb", "xobjutil", "xobjread",
    "xobjreadex", "submit", "blast", "tables", "xnetblastcli", "xnetblast", "xobjmgr", "genome_collection", "seqedit", "seqsplit", "scoremat", "blastdb", "lmdb", "sqlitewrapp", "seqset", "seq", "seqcode", "sequtil", "pub", "medline", "biblio", "general", "xser", "xconnect", "xutil", "xncbi",
];

fn main() {
    let here = std::env::var("CARGO_MANIFEST_DIR").unwrap();
    let cxx = format!("{here}/../reference/src/ncbi-blast-2.17.0+-src/c++");
    let build = format!("{here}/../target/cxx/c++/ReleaseMT");
    assert!(Path::new(&build).exists(), "NCBI's libraries are missing: run target/cxx/build.sh");
    let mut b = cc::Build::new();
    b.cpp(true);
    for f in ["shim", "shim_serial", "shim_sequtil", "shim_options", "shim_setup", "shim_objmgr", "shim_loader", "shim_search"] {
        b.file(format!("{here}/{f}.cpp"));
        println!("cargo:rerun-if-changed={here}/{f}.cpp");
    }
    b.include(format!("{build}/inc")).include(format!("{build}/../include")).include(format!("{cxx}/include"));
    b.flag("-std=gnu++20").flag("-ffp-contract=off").opt_level(2);
    b.define("NDEBUG", None).define("_MT", None).define("_REENTRANT", None).define("_THREAD_SAFE", None);
    b.warnings(false).compile("blast_oracle_cxx");
    println!("cargo:rustc-link-search=native={build}/lib");
    for l in LIBS {
        println!("cargo:rustc-link-lib=static={l}");
        println!("cargo:rerun-if-changed={build}/lib/lib{l}.a");
    }
    for l in ["sqlite3", "bz2", "z", "resolv", "pthread"] {
        println!("cargo:rustc-link-lib={l}");
    }
}
