# Port status and rules

Verbatim port of the NCBI BLAST+ 2.17.0 C core. One C file = one Rust file at the
same path (`x.h` + `x.c` -> `x.rs`), one C function = one Rust function.

- Functions, fields, variables: `snake_case`, by `ident()` in `tools/cmodel.py`.
- Types, enum values, constants, tables: exact C names.
- `unsafe`, raw pointers and `#[repr(C)]` throughout the first pass.
- C enums are integer aliases. C bitfields are one `u32` with getters and setters.
- In hot loops, `int` counters and index sums use `unchecked_add` and friends. C's
  overflow is undefined, which lets clang keep counters in 64-bit registers; plain
  Rust `+` cost 9% in the first scanner. Debug builds still trap overflow.
- `fmuladd` exactly where clang emits `llvm.fmuladd` (`target/port/ir/*.ll`).
- A `goto` into an unrolled loop becomes a partial first pass plus the full loop,
  both from one macro.
- No stubs: a function waits until everything it calls or stores a pointer to is done.

## Files
- `exceptions.txt`: accepted differences from the C, each with a reason.
- `manifest.csv`: all functions, callees first. A stored function pointer counts as a call.
- `not_generated.txt`: macros and function tables to translate by hand with their file.
- `../oracle/`: the original C, compiled for tests, with static functions reachable.

## Commands
- `cargo test --test layout`: compares every struct, constant and table with C.
- `python3 tools/check_port.py`: which functions count as ported, and why others don't.
- `python3 tools/insert_fns.py module < fragment.rs`: adds functions in C order with docs.
- `cargo bench`: speed against the C.
- `python3 tools/gen_checks.py`: regenerates that comparison and the oracle wrappers.
- `tools/setup_ccc.sh && python3 tools/manifest.py`: regenerates the manifest.
- `python3 tools/gen_types.py`: made the first version of `src/`. It leaves existing
  files alone; `--force` would overwrite ported code.
