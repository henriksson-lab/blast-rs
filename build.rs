//! Finds NCBI's VDB library for the feature `vdb`: `libncbi-vdb.a` or a shared library, in the folder `NCBI_VDB_LIB_DIR` or where the linker looks.
fn main() {
    println!("cargo::rerun-if-env-changed=NCBI_VDB_LIB_DIR");
    println!("cargo::rerun-if-changed=build.rs");
    if std::env::var_os("CARGO_FEATURE_VDB").is_none() {
        return;
    }
    if let Some(dir) = std::env::var_os("NCBI_VDB_LIB_DIR") {
        let dir = std::path::PathBuf::from(dir);
        println!("cargo::rustc-link-search=native={}", dir.display());
        let kind = if dir.join("libncbi-vdb.a").exists() { "static" } else { "dylib" };
        println!("cargo::rustc-link-lib={kind}=ncbi-vdb");
    } else {
        println!("cargo::rustc-link-lib=ncbi-vdb");
    }
    // parts of it are C++
    let cpp = if std::env::var("CARGO_CFG_TARGET_VENDOR").as_deref() == Ok("apple") { "c++" } else { "stdc++" };
    println!("cargo::rustc-link-lib={cpp}");
}
