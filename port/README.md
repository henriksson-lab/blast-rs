# Port status and rules

Verbatim port of NCBI BLAST+ 2.17.0. One C file = one Rust file at the
same path (`x.h` + `x.c` -> `x.rs`), one C function = one Rust function.

- Functions, fields, variables: `snake_case`, by `ident()` in `tools/cmodel.py`.
- Types, enum values, constants, tables: exact C names.
- `unsafe`, raw pointers and `#[repr(C)]` throughout the first pass.
- C enums are integer aliases. C bitfields are one `u32` with getters and setters.
- In hot loops, `int` counters and index sums use `unchecked_add` and friends. C's
  overflow is undefined, which lets clang keep counters in 64-bit registers; plain
  Rust `+` cost 9% in the first scanner. Debug builds still trap overflow.
- Hot loops that differ from the text of the C, for speed, with the same results: `greedy_align.rs`, `blast_aascan.rs` (compressed
  scan), `link_hsps.rs`. Found with `tools/programs/profile.py` and measured in cycles with `speed.py`.
- No fused multiply-add: the oracle is built with `-ffp-contract=off`, which is what NCBI's
  baseline x86-64 builds compute. NCBI's own arm64 build may fuse, and differ in last digits.
- A `goto` into an unrolled loop becomes a partial first pass plus the full loop,
  both from one macro.
- `ncbi-toolkit/` is a crate of its own with the parts of the toolkit (`corelib`, `serial`, `objmgr` ...); `src/` has BLAST: `algo`, `app`
  and the interface. IgBLAST's half of `objtools/align_format/tabular` is `src/algo/blast/igblast/igblast_tabular.rs`, because it needs
  IgBLAST's types.
- `src/interface/` is the public interface and not in the original. For it, the original's files have: `set_thread_diag_handler`
  (messages of one search instead of the whole process), `forget_changed_files` (databases that are written again), and
  `add_data_loader_object` (a loader for one scope). `tests/api.rs` tests it, without the feature `internals`.
- The original ends the process in several places, and throws C++ exceptions through the C core. Here both unwind: `throw` and `catch_thrown`
  in `corelib/ncbiexpt.rs`, and `abort` and `exit` there, which end the process only in the programs (`set_is_program`). So the functions
  of the core are `extern "C-unwind"`, except comparators for `qsort`. `src/interface` returns what arrives there as an error.
- Checks that the original doesn't have, for the library: files of a damaged database (offsets, sizes, residues) in `seqdbfile.rs`,
  `seqdbvol.rs`, `lmdbxx/mod.rs` and `seqsrc_seqdb.rs`. The original crashes there, or uses what is in memory after the file.
- No stubs: a function waits until everything it calls or stores a pointer to is done.

## State
The C core: all 1,452 functions (39,157 lines) are ported, and each is compared with the C by at least
one test. Checked on macOS arm64 only. Not covered: OpenMP threads (off, as in NCBI's Mac build).

"Compared" is per function, not per line. The tests run about 91% of the C lines and 82% of
the branches (`tools/coverage.sh`). `tools/uncovered.py` lists the rest: error exits,
rare mapper cases, and code that no option reaches. That code was only read.

The C++ side: all modules of the list below are ported, with 28 programs: blastp, blastn, blastx, tblastn, tblastx, psiblast,
deltablast, rpsblast, rpstblastn, seedtop, blast_formatter, makeblastdb, makembindex, makeprofiledb, blastdbcmd, blastdbcheck,
blastdb_aliastool, convert2blastmask, dustmasker, segmasker, windowmasker, and four that NCBI builds but doesn't release:
blastdb_convert, blastdb_path, blastdbcp, makeclusterdb. And igblastn and igblastp of IgBLAST 1.22.0, and magicblast of Magic-BLAST 1.7.2. NCBI has one file for each program; here they are
subcommands of one, `blast-rs`, which is built only with the feature `cli`, as the crate is a library first.

| Module | Compared by |
|---|---|
| `objtools/blast/seqdb_reader` | tests `isam`, `seqdb`; `blastdbcmd`, `blastdbcheck` |
| `corelib`, `serial`, `objects`, `util` as far as needed | tests `serial`, `ncbistr`, `seq_id`, `sequtil`, `setup` |
| `objmgr`, loader for BLAST databases | tests `objmgr`, `loader` |
| `algo/blast/api`, `algo/blast/dbindex` | tests `options`, `setup`, `search`; all search programs; `makembindex` |
| `algo/blast/blastinput`, `objtools/readers` | test `input`; `port/check_args.py` |
| `objtools/alnmgr` | test `alnmgr` (1.6 million alignments) |
| `algo/blast/format`, `objtools/align_format`, `objtools/format` (SAM) | all search programs, `blast_formatter` |
| `objtools/blast/seqdb_writer` | `makeblastdb` and the other programs that write databases, byte by byte |
| `objtools/blast/blastdb_format`, `objtools/seqmasks_io` | `blastdbcmd`, the masking programs |
| `algo/winmask`, `algo/dustmask`, `algo/segmask` | the masking programs |
| `algo/blast/igblast`, `app/igblast` | `tools/programs/igblast`: 417 command lines |
| `app/magicblast` | set `magic` of `tools/programs/search`: 435 command lines, with data of `tools/programs/magicblast` |
| `sra/readers`, `sra/data_loaders`, `algo/blast/vdb`, `app/blastvdb` (feature `vdb`) | `tools/programs/vdb`: 833 command lines with SRA runs, 2,600 with WGS projects, 91 with reads as queries |
| `connect`, `algo/blast/api/remote_blast`, `objtools/blast/services` | `tools/programs/remote/cmp.py`: 313 command lines with a server of our own, 17 with TLS and the dispatcher |
| `objtools/data_loaders/genbank` | `tools/programs/remote/id2cmp.py`: 391 command lines with a server of our own |
| `objects/seq/seq_id_handle`, ids in `objmgr` | `tools/objmgr/ids.py` with `examples/id_match.rs`: which sequence is found for ids that match without being equal |
| `corelib/ncbireg`, `metareg` | `tools/programs/config/cmp.py`: configuration files, base registries, overrides |
| `corelib/version`, `ncbiapp` | `tools/programs/config/version.py`: version output, `<program>.args` |
| `algo/blast/proteinkmer` | test `proteinkmer`, NCBI's unit tests |

Where a program can reach something left out, it says so in an error. The head of each file lists what its original has beyond it.

Sequences from GenBank are loaded with the readers `id2` (the default), `id1` and `cache`. The cache is a plugin that no BLAST program
has, so here, too, its driver "is not available". An answer of the server that isn't valid ASN.1 can give another error message, since
ours reads an element to its end first.

NCBI's programs send a report about each run to NCBI unless `BLAST_USAGE_REPORT` is false. Ours can send the same, but only do so if it is
true (`kDefaultEnabled` in `blast_usage_report.rs`).

SRA runs and WGS projects are read with NCBI's C library ncbi-vdb, which is linked with the feature `vdb` (directory in
`NCBI_VDB_LIB_DIR`); its declarations are in `sra/readers/sra/sdk.rs`. The WGS projects for the comparisons are made by
`tools/programs/vdb/wgs.py` with `make_vdb.c`, which has to be linked with the library's writing half, `libncbi-wvdb.a`. No project from
NCBI's archive was read. Where NCBI's reader never ends, with a clipped sequence that has a table of gaps and more than 256 KiB (checked
with the released `blast_formatter_vdb`), ours gives an error. An archive that names the wrong one of GenBank, EMBL and DDBJ for a contig
gets that name back in NCBI's tables, and the right one in ours.

The released Magic-BLAST 1.7.2 has older libraries than BLAST+ 2.17.0. So magicblast here also has `-no_taxid_expansion`, and `-taxids`
needs the files of the taxonomy or that option. Its Mac build is for x86, where `long double` is larger: the last digit of real numbers in
ASN.1 can differ. Compared with its sources built with the libraries of 2.17.0 on arm64, only the package name of `-version` differs.
It needs about 1.35 times the memory for large batches of reads (`CBioseq` and `CSeqdesc` are large), at the same speed.

Conventions beyond the general ones:
- An exception that has to pass through the C core (sequence sources call C++ from C) waits in a thread-local. Every caller
  of the core with a sequence source calls `take_seq_src_exception()?` when the core returns.
- `CException::class` is the name of the class. `catch (const X&)` is `e.is_a("X")`, which knows the classes derived from X;
  a catch that also tests the code is `e.is("X", code)`.
- The getter of an unset ASN.1 member throws `CUnassignedMember` in the original, and `CUnassignedMember::get()` does here. An
  empty `CRef` is another error, `deref()`.
- `#pragma omp` in `proteinkmer` is `omp_parallel_for`. Matches of equal score stay in the order of the database; in the original
  their order depends on the threads.
- Compressed files: crates `flate2` (with `zlib-rs`) and `bzip2`.

Output that differs from NCBI's released programs, on purpose or by accepted choice:
- The last digit of some E-values and real numbers in ASN.1: NCBI's Mac programs are compiled with fused multiply-add. Against
  our own build of the same source without it there is no difference. If two hits tie but for that digit, their order can change too.
- IgBLAST: NCBI builds 1.22.0 on a toolkit older than that of BLAST+ 2.17.0, and the port follows 2.17.0. In 2,000 queries the only
  column that differs is `complete_vdj` of the AIRR format (78 times): 2.17.0 also accepts a J gene without its last base if the query goes on.
  Against IgBLAST 1.22.0's program linked with the library of 2.17.0 the reports are the same. After an exception in the
  formatter the original crashes (SIGSEGV), and so does ours. HTML, which no option of the programs offers, is an error.
- `-version` has no build date. Exception texts have the Rust file and line and no function name.
- `deltablast -query_loc` that doesn't start at 1, `blastdbcmd -ipg` without such an index, and `blastdbcmd -range ""` give an error
  (see the faults below).
- Damaged alignments, with fewer numbers than they should have: ours stops, where the original reads past the end of the list.
- `staxid` in tabular output for a sequence that isn't found is `N/A`; the original prints a variable it never set.
- A damaged `.bz2` file is noticed at another place.
- Titles with characters that aren't ASCII stop archives (`-outfmt 11`) and XML in both. NCBI's message also names the member and the line
  ("Seq-annot.desc.E.user.data.E.label.str ... at line 5"), and XML gets as far as its first tags. Ours has only "Bad char [0xC3] in string".

Not compared by running: priorities and conflicts of data sources in the object manager, `CSeqDBIdSet`, PIG lists, text with bytes
above 127 in all formats, most branches of `seqtitle.rs`.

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
- `cargo test --features internals --test layout`: compares every struct, constant and table with C.
- `python3 tools/check_port.py`: which functions count as ported, and why others don't.
- `python3 tools/insert_fns.py module < fragment.rs`: adds functions in C order with docs.
- `cargo bench --features internals`: speed against the C.
- `python3 tools/gen_checks.py`: regenerates that comparison and the oracle wrappers.
- `tools/setup_ccc.sh && python3 tools/manifest.py`: regenerates the manifest.
- `python3 tools/gen_types.py`: made the first version of the C core. It leaves existing
  files alone; `--force` would overwrite ported code.

## Checking
- `cargo test --features internals --release`: every comparison with C, including 60 random searches.
- `tools/trace_all.sh`: the same tests with every call, argument and result compared, and
  records in `compared.txt` which functions were reached. An entry expires when the body changes.
- `FUZZ_FROM=1000 FUZZ_N=500 cargo test --features internals --release --test diff_fuzz -- --nocapture`: more random
  searches. `FUZZ_PROGRAM=524` keeps to the mapper, `FUZZ_SHOW=1` describes each case,
  `FUZZ_NOFORK=1` runs one case in place for a debugger. Cases where C crashes, or
  reads unset memory and so differs from itself, are counted apart.
- `BLAST_ASSERT=1` (with its own `CARGO_TARGET_DIR`): builds the C with its assertions on. In a
  debug build, a Rust assertion that C doesn't trip is then a translation error.
- `cargo test --release -p blast-oracle-cxx`: the C++ side against NCBI's library. `--test search` compares searches (`searches`,
  `other_searches`: psiblast, deltablast, rpsblast, bl2seq, seedtop), `--test input` FASTA and alignment files. `CASES`, `SEED`, `FROM`,
  `SHOW` and `SIDE` or `ONLY` (one of the two programs) narrow it down.
- `python3 port/check_args.py BIN ARGS_CHECK WORKDIR CASES SEED`: command lines, against NCBI's released programs.
- `tools/programs/setup.sh WORK`, then `tools/programs/quick_build.sh` and `tools/programs/compare.sh WORK [set...]`: about 20,000
  command lines of all programs, each run with NCBI's program and ours; exit code, output, messages and all written files must be
  equal. NCBI's released programs belong in `WORK/ncbi-bin`; they and our build of NCBI's source are both used. `blast_formatter`
  runs without network, as NCBI's would ask GenBank.
- `tools/programs/igblast/setup.sh WORK`, then `cases.py` and `compare.py WORK CASES`: the same for IgBLAST.
- `tools/programs/links.sh DIR`: makes `blastp` etc. next to `blast-rs`, for tools that expect NCBI's file names.
- `tools/programs/speed.py WORK REPO`: cycles of the programs, ours and NCBI's. `builds.py` compares builds of ours, `profile.py`
  shows where the time goes.
- `tools/programs/search/damage.py`: cuts or changes archives, PSSMs and search strategies at random, and compares again.
- `tools/coverage.sh`, then `python3 tools/uncovered.py [function]`: C lines the tests miss.
- `cargo bench --features internals --bench searches`: whole searches, Rust against C.

## Faults in the original
The port keeps C's behaviour, except that crashes found so far are errors or give a result, where noted. Each entry says what the evidence is. A crash in our own test driver is
not evidence: it can set options that no NCBI program sets.

### Reproduced with NCBI's released programs (2.17.0, macOS arm64), valid input
Small made-up data sets. The same searches without the option named here run clean.
- `blastp -comp_based_stats 2u`: identical runs print different results (8 runs of one query: 7
  outputs, one empty). By the source: `Blast_RedoAlignmentCore_MT` passes `context_index` to
  `s_HitlistEvaluateAndPurge` after its loop has moved it past the query.
- `blastx -use_sw_tback -sum_stats false`: segfault. `Blast_RedoOneMatchSmithWaterman` indexes an array
  with one entry per query by reading frame. Clean with the default sum statistics, which skip
  that branch. NCBI's option code has a FIXME: Smith-Waterman is only for blastp and tblastn. The port uses the entry of the query.
- `tblastn -in_pssm ... -use_sw_tback`: abort. `blast_kappa.c` tests for `eBlastTypeTblastn` only, so
  the subject of a PSSM search counts as not translated. The port gives an error.
- `tblastn -in_pssm ... -ungapped`: segfault. `PsiBlastSetupScoreBlock` uses the statistics for gapped alignments, which aren't there. The
  port gives an error.
- `rpsblast -sum_stats true`: segfault for one query that matches a profile more than once. Our build of
  the C stops in `s_BlastEvenGapLinkHSPs`, which takes the statistics of the query by the number of the profile. The port takes the
  first valid ones, as `Blast_HSPListGetEvalues` does. Not seen with rpstblastn.
- `-max_target_seqs` from 1073741799 with `blastp`, or from 1073741824 with `blastn` and with `blastp -comp_based_stats 0`: segfault.
  `getPrelimHitlistSize` doubles the number, which overflows. Some numbers don't crash and lose hits, such as 2147483647 with
  `blastp`. The port gives an error for all of them; ungapped searches, which don't double it, take any number.
- `rpstblastn -ungapped`: segfault in `s_RPSComputeTraceback`, for the same reason as with a PSSM. The port gives an error.

- `blastp -db_hard_mask`: loops for ever or aborts when a database sequence has one mask, which reaches its end.
  `s_GetNextSubjectChunk` then takes its branch for "no chunking" and scans the full sequence, though the subject was
  shortened, so hits lie past its end. blastx aborts too. Clean with `-db_soft_mask`, or without masks at the end.
- `blastp -task blastp-short -use_sw_tback`: doesn't end. `Blast_RedoOneMatchSmithWaterman` goes on while the next alignment is
  significant, and with an E-value limit of 200000 so is a score of 0, which is all that's left in the end. Or it crashes: an error leaves
  matches in the heap, whose arrays are freed before `s_ClearHeap`. The port stops at a score of 0, and clears the heap first. In our build `blastp` with Smith-Waterman and sum statistics is
  also there: `Blast_RedoOneMatchSmithWaterman` goes on while the next alignment reaches `cutoff_s`, with all of the dynamic
  programming for each. It may be very slow rather than endless.
- `blastp -use_sw_tback -comp_based_stats F -ungapped`: segfault, for the same reason. The port gives an error.
- `blastp -task blastp-fast -matrix IDENTITY`: segfault. Clean with BLOSUM62, and IDENTITY is clean with `-task blastp`. The compressed
  lookup table can't be made for this matrix, and `LookupTableWrapInit_MT` ignores the status. The port gives an error.
- `blastn -gapopen 0 -gapextend 2` (or other costs that aren't supported), if one query is all N: segfault. Without that query there is an
  error message. `CreateScoreBlock` looks only at the first message, the warning about that query. The port gives the error.
- `psiblast -num_iterations 3` with a database that has the same sequence ids twice (an alias of two databases): segfault in 3 of 3
  runs; each of the two alone works. `CPsiBlastInputData` counts the ids once but fills a row for each time. The same in the port.
- `deltablast` with a query that is all X among other queries: segfault every time (3 of 3); with one other residue in it, clean. Alone
  it gives an error message. The core stops in `_PSIUpdateLambdaK`, without the ungapped statistics of the query. The same in the port. In our
  build of the original also when SEG masks all of one query (not tried with the released program).
- `deltablast -query_loc` that doesn't start at 1: domains are lost. `-query_loc 84-205` found nothing where the same residues as a
  sequence of their own found 24 alignments (E-value 3e-46). With Apple's guarded allocator it crashes, and the control doesn't.
  The port gives an error instead (`deltablast.rs`).
- `rpstblastn -strand plus` or `minus` with composition-based statistics (the default): the length of the query is computed as if both
  strands were there, so hits are lost or cut short. A hit of 98.7 % (E-value 4e-101) of the search with both strands is missing with
  `-strand plus`. The same in the port.
- `tblastx -window_size 0 -sum_stats false`: segfault for one set of queries. Cause not traced.
- `psiblast -in_msa`, lower-case letters in the first sequence where only one other is aligned: `s_effectiveObservations` reads before
  the start of `posDistinctDistrib`. Crashes with Apple's guarded allocator, and the same file in upper case doesn't. Without it 30 of 30
  runs gave the same output, so an effect on results isn't shown. The port takes it as no observations, which gave NCBI's result
  for all of 160,000 made-up alignments.
- `psiblast -in_msa -ignore_msa_master` with a query of one residue and `-matrix BLOSUM45 -gapopen 14 -gapextend 2`: doesn't end (stopped
  after 10 seconds). The loop of `_PSIScaleMatrix` that looks for a scale has no limit. The same in the port.
- `psiblast -in_msa -msa_master_idx N`, if sequence N is the start of an earlier one: `x_ValidateQueryInMsa` takes the earlier one, and
  `x_CopyQueryToMsa` writes after the end of the row. Crashes with the guarded allocator, and a fragment from the middle doesn't.
  20 of 20 runs without it gave the same output. The port stops at the end of the row.
- `-num_threads 4` with `-culling_limit` (blastn), `-best_hit_overhang` (tblastx) or `-seg no` (blastx): results differ between
  identical runs. Always the same with one thread. For blastx one hit scored 33.1 or 29.6 bits (16 runs, 7 different outputs).
  Test `search` accepts a difference with threads only if the original also differs from itself, and then compares one thread.

- `blastn -use_index true`, if a volume other than the first has no index (`makembindex -legacy false`): crash. The first volume without
  one gives an error message.
- `-mt_mode 1 -num_threads 2` with a database of several volumes made without `-parse_seqids`: "oid headers do not contain target
  gi/seq_id", no results, and exit code 0. The same in the port.
- `-import_search_strategy` with a strategy made with `-subject`, and `-num_threads` above 1: each thread searches all subjects. The
  released blastp, blastx and tblastx give each alignment 2 times with 2 threads and 4 times with 4 (12 of 12 runs, 1 time with one
  thread). tblastx crashed in 7 of 12 runs with 4 threads: `Blast_HSPStreamResultBatchInit` has room for one list per query, and
  gets one per thread (3 for 1 query in our build). `-subject` itself is safe, as the programs then ignore `-num_threads`. The port also gives
  each alignment several times, but makes room for the lists, so it doesn't crash.
- `psiblast -outfmt 16` (also 13, 14, 15): all alignments have coordinates 0, and no query has a title. `blast_formatter` with these formats
  loses all queries but the first of an archive of several iterations. The same in the port.
- `makembindex -legacy false -stride 200`: doesn't end. With `-ws_hint 700` it does.
- `makeblastdb` with several `Seq-entry` objects one after another in an ASN.1 file: only the first is added. The same in the port.
- `makeblastdb -parse_seqids`, version 5, if a sequence has only a bare `gi` or `bbs` id, and others have another kind: abort, "Input id
  list not in ascending oid order". The same in the port.
- `blastdbcmd -ipg` with a database without that index: prints a sequence that has nothing to do with it. The port says that it isn't found.
- `makeprofiledb` with a PSSM stored by row: `.freq` differs from that of the same PSSM by column, while `.rps`, `.loo` and `.aux` are
  the same. With `-dbtype delta` a valid domain is left out. The same in the port, up to the end of the data.
- `dustmasker -infmt blastdb` and `windowmasker -mk_counts` with an alias database that excludes sequences: stops with
  "CUnassignedMember::eGet". The database itself works. The same in the port.
- `windowmasker -mk_counts -sformat binary` to standard output starts with 4 bytes too many, and windowmasker can't read the file. With
  `-out` it can. Also the options `-t_low_pct` etc. are ignored without `-out`. The same in the port.

- `igblastn -query_loc 20-250` (IgBLAST 1.22.0): "Attempt to access NULL pointer", results for 68 of 150 queries, and exit code 0. Without it all
  150. Cause not traced. The same in the port.
- `igblastn -outfmt 19 -num_alignments_V 0`: the same message, or none, and a crash. Clean with `-outfmt 7`, or with 1 alignment. The port also ends
  with a crash or a panic.

### Invalid input, reproduced with the released programs
- `makeblastdb` with an ASN.1 file whose `.gz` is cut off: a warning, no database, exit code 0. The same in the port.
- `blastdbcmd -range ""`, `windowmasker -ids` with a line that is a bare `|`, `windowmasker -mk_counts -smem 0`: crash.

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
  of the macros in `ncbi-toolkit/src/serial/macros.rs`, which make each type with its reader and writer. Optional members and members
  with a default are `Option` (`get_x()` gives the default); a CHOICE is an enum with NCBI's variant names, and
  `X_E_Choice` is its variant without the value. Values are owned, where the original shares them through `CRef`; the exceptions, for speed, are
  `SHARED` (`Arc`) and `BOXED` in `gen_asn.py`.
- What BLAST never calls in a toolkit file is left out, and the head of the Rust file says so.
- `long double` is `f64`, as on Apple arm64. On x86 the original has 80 bits, so text of real numbers in ASN.1 can differ
  there in the 15th digit.

### Checks for C++

`oracle_cxx/` links NCBI's own libraries, which `target/cxx/build.sh` compiles (this takes hours, once). Its tests give the
same input to the Rust and the C++ function: `cargo test --release -p blast-oracle-cxx`. They are not part of plain
`cargo test --features internals`, whose tests of the C++ side use files written by NCBI's released programs.

Test `search`: `CASES=1500` for more searches in each of the eight series, `TASK=blastx` for one kind, `SHOW=1` prints each.
`SEED=3 CASE=17` runs one, `SIDE=ncbi` or `SIDE=rust` only one side, and `SIDE=print OUT=file` writes sequences and results.
`SPEC=file QUERY=fasta SUBJECT=fasta` with test `one` runs a search from files.
