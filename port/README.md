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
- No fused multiply-add: the oracle is built with `-ffp-contract=off`, which is what NCBI's
  baseline x86-64 builds compute. NCBI's own arm64 build may fuse, and differ in last digits.
- A `goto` into an unrolled loop becomes a partial first pass plus the full loop,
  both from one macro.
- No stubs: a function waits until everything it calls or stores a pointer to is done.

## State
All 1,452 C functions (39,157 lines) are ported, and each is compared with the C by at least
one test. Checked on macOS arm64 only. Not covered: the C++ layers (DUST filtering is
one of them), NCBI's own unit tests, OpenMP threads (off, as in NCBI's Mac build).

"Compared" is per function, not per line. The tests run about 91% of the C lines and 82% of
the branches (`tools/coverage.sh`). `tools/uncovered.py` lists the rest: error exits,
rare mapper cases, and code that no option reaches. That code was only read.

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

## Checking
- `cargo test --release`: every comparison with C, including 60 random searches.
- `tools/trace_all.sh`: the same tests with every call, argument and result compared, and
  records in `compared.txt` which functions were reached. An entry expires when the body changes.
- `FUZZ_FROM=1000 FUZZ_N=500 cargo test --release --test diff_fuzz -- --nocapture`: more random
  searches. `FUZZ_PROGRAM=524` keeps to the mapper, `FUZZ_SHOW=1` describes each case,
  `FUZZ_NOFORK=1` runs one case in place for a debugger. Cases where C crashes, or
  reads unset memory and so differs from itself, are counted apart.
- `BLAST_ASSERT=1` (with its own `CARGO_TARGET_DIR`): builds the C with its assertions on. In a
  debug build, a Rust assertion that C doesn't trip is then a translation error.
- `tools/coverage.sh`, then `python3 tools/uncovered.py [function]`: C lines the tests miss.
- `cargo bench --bench searches`: whole searches, Rust against C.

## Faults in the original
The port keeps C's behaviour. Each entry says what the evidence is. A crash in our own test driver is
not evidence: it can set options that no NCBI program sets.

### Reproduced with NCBI's released programs (2.17.0, macOS arm64), valid input
Small made-up data sets. The same searches without the option named here run clean.
- `blastp -comp_based_stats 2u`: identical runs print different results (8 runs of one query: 7
  outputs, one empty). By the source: `Blast_RedoAlignmentCore_MT` passes `context_index` to
  `s_HitlistEvaluateAndPurge` after its loop has moved it past the query.
- `blastx -use_sw_tback -sum_stats false`: segfault. `Blast_RedoOneMatchSmithWaterman` indexes an array
  with one entry per query by reading frame. Clean with the default sum statistics, which skip
  that branch. NCBI's option code has a FIXME: Smith-Waterman is only for blastp and tblastn.
- `tblastn -in_pssm ... -use_sw_tback`: abort. `blast_kappa.c` tests for `eBlastTypeTblastn` only, so
  the subject of a PSSM search counts as not translated.
- `tblastn -in_pssm ... -ungapped`: segfault. Cause not traced.
- `rpsblast -sum_stats true`: segfault for one query that matches a profile more than once. Our build of
  the C stops in `s_BlastEvenGapLinkHSPs`. Not seen with several queries, nor with rpstblastn.
- `rpstblastn -ungapped`: segfault. Our build stops in `s_RPSComputeTraceback`.

### Seen in the source only, effect not shown
- `s_MBChooseScanSubject`: a missing `else` makes `s_MBScanSubject_9_1` unreachable. Harmless: the
  general routine does the work.
- `s_SaveSubjectOverhangs`: no check against the subject's length, so it can read up to 60 bases past the
  end. Not tried with a released Magic-BLAST.
- Assertions that fail in our build of the C with assertions on, with the same results as Rust when
  they are off: `HSPChainListTrim` (mapper), `BLAST_AffineGreedyAlign` (megablast, gap costs 0 and 2).

### Invalid input
- `BLAST_GetAlphaBeta`: frees pointers it never set when the matrix name is unknown. The programs refuse
  such names first. The Rust starts them as null, so it returns instead: the one deviation.
- `s_ParseDustOptions`: uses an unset variable when a value isn't a number.

### Not faults: states only our driver or the API can produce
The random tests leave these out.
- psitblastn with composition statistics (NCBI turns them off), and composition modes 2 and 3 with
  a PSSM (NCBI resets them to 1, with a warning).
- Out-of-frame alignment with composition statistics (NCBI refuses it) or partly fetched subjects;
  blastx and tblastn don't offer out-of-frame alignment.
- `hsp_num_max` in gapped searches: no NCBI program sets it.
- Greedy traceback after a dynamic programming first stage; PHI-BLAST for nucleotides; chaining or the best-hit
  filter with RPS: no program offers them.
- Reward and penalty both 0: only `s_GetNuclValuesArray` called directly divides by zero. blastn runs.
- `ShortRead_IndexedWordFinder`: needs an indexed lookup table, for which Magic-BLAST has no option we found.
- `JumperExtendLeftCompressed`: nothing calls it.
