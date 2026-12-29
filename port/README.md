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

The C++ side, in progress:
- `objtools/blast/seqdb_reader`: done. Compared by `oracle_cxx` tests `isam`, `seqdb`. Not run
  against the original: taxonomy names from SQLite, `CSeqDBIdSet`, `CIntersectionGiList`, PIG lists.
- Toolkit code it needs (`corelib`, `serial`, `objects`, `util`): binary and text ASN.1 with types
  generated from NCBI's specs, ids, locations, sequence encodings. Tests `serial`, `ncbistr`,
  `seq_id`, `sequtil`, `setup`. Left out: the read hook of `Variation-ref`.
- Object manager (`objmgr`), as far as BLAST uses it, and the loader for BLAST databases: tests `objmgr`, `loader`.
  Not compared: priorities and conflicts of data sources, functions for edit history.
- `algo/blast/api`: options and their handles (test `options`), sequence setup (test `setup`), and whole local searches
  (test `search`: `CLocalBlast` with random queries, options, databases, subject sequences and threads; alignments,
  messages, masks and statistics are equal to the last bit). PSSM engine, RPS files: written, not compared yet.
- An exception that has to pass through the C core (sequence sources call C++ from C) waits in a thread-local. Every caller
  of the core with a sequence source calls `take_seq_src_exception()?` when the core returns.
- The text of an exception's report has the Rust file and line, and no function name.
- Alignment mapper (`objects/seq/seq_loc_mapper_base`, `seq_align_mapper_base`): only what BLAST results need, an interval
  to an interval of the same length, and a whole sequence to one for DUST. The file heads list the rest.
- Query filters: `dustmask`, `segmask`, the repeat filter, and of `winmask` what `blastn` calls (reading counts and masking).
  All but `segmask` are in test `search`.

Open:
- A database index for megablast (`-use_index`) gives an error so far.

- Deviation: a copy of `CBlastOptions` also copies the subject best hit options; the original copies
  only the pointer. Hence copies after `SetSubjectBestHit()` are not compared.
- Inputs not compared, because the original itself reads or writes invalid memory in our test driver
  (NCBI's programs don't pass them): a translated query without a genetic code, PHI-BLASTn through
  `SetupQueries_OMF`, `GetStart()` of a `Seq-loc-mix` of nulls, locations past the end of a sequence, subjects from a
  query vector with masks.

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

## Next chunk: the C++ side (agreed 2026-12-28: about twice the core, 78,456 lines)
In this order: `objtools/blast/seqdb_reader` 20,779; `algo/blast/api` 34,675; `algo/blast/blastinput` 9,036;
`algo/dustmask` and `segmask` 417; `algo/blast/format` 6,627; `app/blast` 6,922. Toolkit code only as these
call it. Later: `align_format` (as far as `format` doesn't need it), `seqdb_writer`, `winmask`, `dbindex`,
`proteinkmer`, `blastdb` programs. Oracle: `target/cxx/build.sh` builds NCBI's own C++ from a copy of the source.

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
- `cargo test --release -p blast-oracle-cxx`: the C++ side against NCBI's library. `--test search` compares searches (`searches`,
  `other_searches`: psiblast, deltablast, rpsblast, bl2seq, seedtop), `--test input` FASTA and alignment files. `CASES`, `SEED`, `FROM`,
  `SHOW` and `SIDE` or `ONLY` (one of the two programs) narrow it down.
- `python3 port/check_args.py BIN ARGS_CHECK WORKDIR CASES SEED`: command lines, against NCBI's released programs.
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

- `blastp -db_hard_mask`: loops for ever or aborts when a database sequence has one mask, which reaches its end.
  `s_GetNextSubjectChunk` then takes its branch for "no chunking" and scans the full sequence, though the subject was
  shortened, so hits lie past its end. blastx aborts too. Clean with `-db_soft_mask`, or without masks at the end.
- `blastp -task blastp-short -use_sw_tback`: did not end in 20 seconds for sequences of a few hundred letters, which take no time without
  it. Our build is in `Blast_SmithWatermanScoreOnly`. Cause not traced. In our build `blastp` with Smith-Waterman and sum statistics is
  also there: `Blast_RedoOneMatchSmithWaterman` goes on while the next alignment reaches `cutoff_s`, with all of the dynamic
  programming for each. It may be very slow rather than endless.
- `blastp -use_sw_tback -comp_based_stats F -ungapped`: segfault. Cause not traced.
- `blastp -task blastp-fast -matrix IDENTITY -gapopen 15 -gapextend 2 -comp_based_stats 0`: segfault. Clean with BLOSUM62, and
  IDENTITY is clean with `-task blastp`. Cause not traced.
- `psiblast -num_iterations 3` with a database that has the same sequence ids twice (an alias of two databases): segfault in 3 of 3
  runs; each of the two alone works. `CPsiBlastInputData` counts the ids once but fills a row for each time. The same in the port.
- `deltablast` with a query that is all X among other queries: segfault every time (3 of 3); with one other residue in it, clean. Alone
  it gives an error message. The core stops in `_PSIUpdateLambdaK`, without the ungapped statistics of the query. The same in the port. In our
  build of the original also when SEG masks all of one query (not tried with the released program).
- `deltablast -query_loc` that doesn't start at 1: domains are lost. `-query_loc 84-205` found nothing where the same residues as a
  sequence of their own found 24 alignments (E-value 3e-46). With Apple's guarded allocator it crashes, and the control doesn't.
  The port gives an error instead (`deltablast.rs`).
- `tblastx -window_size 0 -sum_stats false`: segfault for one set of queries. Cause not traced.
- `psiblast -in_msa`, lower-case letters in the first sequence where only one other is aligned: `s_effectiveObservations` reads before
  the start of `posDistinctDistrib`. Crashes with Apple's guarded allocator, and the same file in upper case doesn't. Without it 30 of 30
  runs gave the same output, so an effect on results isn't shown. The same in the port.
- `psiblast -in_msa -msa_master_idx N`, if sequence N is the start of an earlier one: `x_ValidateQueryInMsa` takes the earlier one, and
  `x_CopyQueryToMsa` writes after the end of the row. Crashes with the guarded allocator, and a fragment from the middle doesn't.
  20 of 20 runs without it gave the same output. The port stops at the end of the row.
- `-num_threads 4` with `-culling_limit` (blastn), `-best_hit_overhang` (tblastx) or `-seg no` (blastx): results differ between
  identical runs. Always the same with one thread. For blastx one hit scored 33.1 or 29.6 bits (16 runs, 7 different outputs).
  Test `search` accepts a difference with threads only if the original also differs from itself, and then compares one thread.

### Invalid alignment files (`-in_msa`), seen in our build only
Nexus with a `;` alone or `begin;` without a name, Phylip of 0 sequences, rows of unequal length: memory outside of the arrays is used. The
port gives an error, or takes missing residues as gaps.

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
- Several threads with subject sequences: the programs ignore `-num_threads` with `-subject`.
- `SetUnifiedP`: results differ between identical runs. No program offers it.
- Word size 6 with the score threshold of word size 3: the programs raise the threshold.
- Greedy traceback after a dynamic programming first stage; PHI-BLAST for nucleotides; chaining or the best-hit
  filter with RPS: no program offers them.
- Reward and penalty both 0: only `s_GetNuclValuesArray` called directly divides by zero. blastn runs.
- `ShortRead_IndexedWordFinder`: needs an indexed lookup table, for which Magic-BLAST has no option we found.
- `JumperExtendLeftCompressed`: nothing calls it.
- `CSeqportUtil::Convert` from a position other than 0 with length 0 ("to the end"): position and length are added in
  32 bits, which wraps round, and the original reads past the end. No call in BLAST's own code does this.

### Conventions for C++

- `x.hpp` and `x.cpp` become one `x.rs` at the same path (a directory `impl` is `mod r#impl`).
- `std::string` is `corelib::string` (`Vec<u8>`: names and deflines need not be UTF-8), `CTempString` is `&[u8]`,
  and `a + b` on strings is `STR!(a, b)`.
- A function that can throw returns `Result<_, CException>`; `NCBI_THROW!(Class, eCode, msg)` returns the error.
  Parsers that report through `errno` return a `Result` as well.
- A class is a struct of the same name, with snake_case methods and `x_`, `s_`, `m_` prefixes kept. Overloads get a
  suffix. Setters that replace the whole value are constructors (`CSeq_id::Set(...)` is `CSeq_id::from_string` etc.).
- Inheritance is a `base` field or a trait; templates are generics; `mutable` members are `Cell`/`UnsafeCell`.
- Functions that follow raw pointers are `unsafe`. A function is not written before the ones it calls: no stubs.
- ASN.1 types: `tools/gen_asn.py` does what NCBI's datatool does, from the same `.asn` and `.def` files. It writes calls
  of the macros in `src/serial/macros.rs`, which make each type with its reader and writer. Optional members and members
  with a default are `Option` (`get_x()` gives the default); a CHOICE is an enum with NCBI's variant names, and
  `X_E_Choice` is its variant without the value. Values are owned, where the original shares them through `CRef`.
- What BLAST never calls in a toolkit file is left out, and the head of the Rust file says so.
- `long double` is `f64`, as on Apple arm64. On x86 the original has 80 bits, so text of real numbers in ASN.1 can differ
  there in the 15th digit.

### Checks for C++

`oracle_cxx/` links NCBI's own libraries, which `target/cxx/build.sh` compiles (this takes hours, once). Its tests give the
same input to the Rust and the C++ function: `cargo test --release -p blast-oracle-cxx`. They are not part of plain
`cargo test`, whose tests of the C++ side use files written by NCBI's released programs.

Test `search`: `CASES=1500` for more searches in each of the eight series, `TASK=blastx` for one kind, `SHOW=1` prints each.
`SEED=3 CASE=17` runs one, `SIDE=ncbi` or `SIDE=rust` only one side, and `SIDE=print OUT=file` writes sequences and results.
`SPEC=file QUERY=fasta SUBJECT=fasta` with test `one` runs a search from files.
