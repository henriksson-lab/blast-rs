# Upstream bugs

Faults of the original that were found by this port. Unless an entry says otherwise, they were seen with NCBI's released programs for macOS arm64 and small made-up data. `sanitizer` stands here for Apple's guarded allocator (libgmalloc).

- Format: 1
- Upstream: NCBI BLAST+ 2.17.0, commit unknown (release archive); IgBLAST 1.22.0 and Magic-BLAST 1.7.2 where named
- Audited: 2026-12-31, unknown rounds
- Not covered: this is what was found while translating and comparing, not a full audit. Input files were fuzzed only for `-query`, `-in_msa`, `-in_pssm`, search strategies, `-seqidlist`, `-gilist`, `-taxidlist`, `-phi_pattern` and `blast_formatter -archive`, for a short time. Only macOS arm64.

### BLAST-B001: blastp -comp_based_stats 2u gives different results in identical runs
- Type: memory
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/blast_kappa.c:3675, Blast_RedoAlignmentCore_MT
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: partial

8 runs of one query gave 7 different outputs, one of them empty. By the source: `context_index` is passed to `s_HitlistEvaluateAndPurge` after the loop has moved it past the query. It depends on the data: another query gave the same output 4 of 4 times (2026-12-31).

The index is then that of the next query in the file, whose length, length adjustment and search space are used for the E-values. With a second query the outputs of two runs were the same, but the E-values of the first query changed with the second one: 5.8 and 7.0 for the same hit. After the last query it is memory behind the array: two runs with one query of 200 residues gave 5 hits and none (2027-01-02). The port uses the numbers of the query itself after the last one, and otherwise those the original uses. Suggested fix: pass `context_index - 1`, or the index from before the loop.

### BLAST-B002: blastx -use_sw_tback -sum_stats false crashes
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/composition_adjustment/redo_alignment.c:1310, Blast_RedoOneMatchSmithWaterman
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

Segfault. An array with one entry per query is indexed by reading frame. Clean with the default sum statistics, which skip that branch. NCBI's option code has a FIXME: Smith-Waterman is only for blastp and tblastn. The port uses the entry of the query.

### BLAST-B003: tblastn -in_pssm with -use_sw_tback aborts
- Type: logic
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/blast_kappa.c:493, unknown function
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

`blast_kappa.c` tests for `eBlastTypeTblastn` only, in several places, so the subject of a PSSM search counts as not translated. The port gives an error.

### BLAST-B004: tblastn -in_pssm with -ungapped crashes
- Type: logic
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/api/psiblast_aux_priv.cpp:76, PsiBlastSetupScoreBlock
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

Segfault. The function uses the statistics for gapped alignments, which are not there. The port gives an error.

### BLAST-B005: rpsblast -sum_stats true crashes if a query matches a profile more than once
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/link_hsps.c:415, s_BlastEvenGapLinkHSPs
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

Segfault for one query. The statistics of the query are taken by the number of the profile (place seen in our build of the source). The port takes the first valid ones, as `Blast_HSPListGetEvalues` does. Not seen with rpstblastn.

### BLAST-B006: Very large -max_target_seqs crashes or loses hits
- Type: integer (CWE-190)
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/blast_hits.c:44, GetPrelimHitlistSize
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

The number is doubled, which overflows. Segfault from 1073741799 with `blastp`, or from 1073741824 with `blastn` and with `blastp -comp_based_stats 0`. Some numbers don't crash and lose hits, such as 2147483647 with `blastp`. The port gives an error for all of them; ungapped searches, which don't double it, take any number.

### BLAST-B007: rpstblastn -ungapped crashes
- Type: logic
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/blast_traceback.c:1046, s_RPSComputeTraceback
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

Segfault: the statistics for gapped alignments are not there. The port gives an error.

### BLAST-B008: blastp -db_hard_mask loops for ever or aborts if the only mask reaches the end of a sequence
- Type: logic
- Effect: hang
- Trigger: option
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/blast_engine.c:221, s_GetNextSubjectChunk
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: unknown

For a database sequence with one mask, which reaches its end, the branch for "no chunking" is taken and the full sequence scanned, though the subject was shortened, so hits lie past its end. blastx aborts too. Clean with `-db_soft_mask`, or without masks at the end.

### BLAST-B009: blastp -task blastp-short -use_sw_tback does not end
- Type: logic
- Effect: hang
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/composition_adjustment/redo_alignment.c:1310, Blast_RedoOneMatchSmithWaterman
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

It goes on while the next alignment is significant, and with an E-value limit of 200000 so is a score of 0, which is all that is left in the end. The port stops at a score of 0. In our build of the source, `blastp` with Smith-Waterman and sum statistics is also there: it goes on while the next alignment reaches `cutoff_s`, with all of the dynamic programming for each. That may be very slow rather than endless.

### BLAST-B010: An error during Smith-Waterman traceback leads to a crash in the clean-up
- Type: memory (CWE-416)
- Effect: memory-error
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/blast_kappa.c, Blast_RedoAlignmentCore_MT
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

Seen with `blastp -task blastp-short -use_sw_tback`: an error leaves matches in the heap, whose arrays are freed before `s_ClearHeap`. The port clears the heap first.

### BLAST-B011: blastp -use_sw_tback -comp_based_stats F -ungapped crashes
- Type: logic
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

Segfault. The port gives an error.

### BLAST-B012: blastp -task blastp-fast -matrix IDENTITY crashes
- Type: error-handling
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/lookup_wrap.c:61, LookupTableWrapInit_MT
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

Segfault. Clean with BLOSUM62, and IDENTITY is clean with `-task blastp`. The compressed lookup table can't be made for this matrix, and the status is ignored. The port gives an error.

### BLAST-B013: blastn with unsupported gap costs crashes if one query is all N
- Type: error-handling
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: algo/blast/api/setup_factory.cpp:122, CSetupFactory::CreateScoreBlock
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

`-gapopen 0 -gapextend 2`, for example: segfault. Without that query there is an error message. Only the first message is looked at, the warning about that query. The port gives the error.

### BLAST-B014: psiblast -num_iterations crashes if the database has the same sequence ids twice
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: rare-valid-input
- Input: database
- Severity: high
- Security: possible
- Evidence: reproduced
- Location: algo/blast/api/psi_pssm_input.cpp:77, CPsiBlastInputData
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: unknown

An alias of two databases, 3 iterations: segfault in 3 of 3 runs; each of the two alone works. `CPsiBlastInputData` counts the ids once but fills a row for each time; that this writes outside of the matrix is from the source. The port had the same fault, but its matrix is now checked; not run again since.

### BLAST-B015: deltablast crashes if one of several queries is all X
- Type: error-handling (CWE-476)
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/blast_psi_priv.c:2732, _PSIUpdateLambdaK
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

Segfault every time (3 of 3; again 2026-12-31): the ungapped statistics of the query are missing. With one other residue in it, clean. Alone it gives an error message. In our build also when SEG masks all of one query (not tried with the released program). `psiblast -in_msa` with a master of only X reads the same null pointer. The port gives an error.

### BLAST-B016: deltablast -query_loc that does not start at 1 loses domains or crashes
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: sanitizer
- Location: algo/blast/api/cdd_pssm_input.cpp:152, CCddInputData
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

Alignments have places in the whole sequence, and `CCddInputData` takes them for places in the part that is searched, so it writes outside of its arrays. `-query_loc 84-205` found nothing where the same residues as a sequence of their own found 24 alignments (E-value 3e-46). `-query_loc 11-90` crashed in 5 of 9 runs without a guarded allocator (2026-12-31). The port gives an error.

### BLAST-B017: rpstblastn with one strand loses hits
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

`-strand plus` or `minus` with composition-based statistics (the default): the length of the query is computed as if both strands were there, so hits are lost or cut short. A hit of 98.7 % (E-value 4e-101) of the search with both strands is missing with `-strand plus`.

### BLAST-B018: tblastx -window_size 0 -sum_stats false crashes
- Type: memory
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: unknown

Segfault for one set of queries. Cause not traced, so the type is a guess from the signal.

### BLAST-B019: psiblast -in_msa reads before an array for lower-case letters in the master
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: algo/blast/core/blast_psi_priv.c:3121, s_effectiveObservations
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

For a position whose letter in the first sequence is in lower case (or `*`), if of the others only one is left there after near-identical ones are purged, `posDistinctDistrib` is read before its start. The same file in upper case is clean. 30 of 30 runs without the guarded allocator gave the same output. The port takes it as no observations, which gave NCBI's result for all of 160,000 made-up alignments.

### BLAST-B020: psiblast never finishes scaling the matrix of a query of one residue
- Type: logic
- Effect: hang
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: algo/blast/core/blast_psi_priv.c:2481, _PSIScaleMatrix
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: reproduced

`-in_msa` with a master of one residue, `-ignore_msa_master -matrix BLOSUM45 -gapopen 14 -gapextend 2`; stopped after 10 seconds. The loop that looks for a scale has no limit.

### BLAST-B021: psiblast -msa_master_idx writes after the end of a row
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: option
- Input: option
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: algo/blast/api/msa_pssm_input.cpp:311, CPsiBlastInputClustalW::x_CopyQueryToMsa
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

If sequence N is the start of an earlier one, `x_ValidateQueryInMsa` takes the earlier one, and `x_CopyQueryToMsa` writes after the end of the row. A fragment from the middle is clean. 20 of 20 runs without the guarded allocator gave the same output. The port stops at the end of the row.

### BLAST-B022: Results with several threads differ between identical runs for some options
- Type: nondeterminism
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

`-num_threads 4` with `-culling_limit` (blastn), `-best_hit_overhang` (tblastx) or `-seg no` (blastx). Always the same with one thread. For blastx one hit scored 33.1 or 29.6 bits (16 runs, 7 different outputs). Cause not traced; it may be more than one.

### BLAST-B023: blastn -use_index crashes if a volume other than the first has no index
- Type: memory
- Effect: memory-write
- Trigger: environment
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: algo/blast/api/blast_dbindex.cpp:826, CIndexedDb_New::UpdateIndex
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

With an index of `makembindex -legacy false`, and more queries than one batch. The first volume without an index gives an error message. Going to a volume without an index, the function returns before it releases the results of the volume before it. The next batch of queries gets these instead of its own. They were moved out, so the list of hits has room for 0; `BLAST_SaveInitialHit` doubles that, and writes past the array. The write is from the source; the crash was reproduced. The port gives for all queries together what NCBI's program gives for one query at a time.

### BLAST-B024: -mt_mode 1 fails with exit code 0 for a database of several volumes without parsed ids
- Type: error-handling
- Effect: false-success
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: objtools/blast/seqdb_reader/seqdbvol.cpp:1354, place of the message
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

With `-num_threads 2`: "oid headers do not contain target gi/seq_id", no results, and exit code 0.

### BLAST-B025: A search strategy with -subject and several threads gives each alignment several times
- Type: logic
- Effect: memory-write
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/blast_hspstream.c:617, Blast_HSPStreamResultBatchInit
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: partial

Each thread searches all subjects. The released blastp, blastx and tblastx give each alignment 2 times with 2 threads and 4 times with 4 (12 of 12 runs). tblastx crashed in 7 of 12 runs with 4 threads: there is room for one list per query, and it gets one per thread (3 for 1 query in our build). `-subject` itself is safe, as the programs then ignore `-num_threads`. The port also gives each alignment several times, but makes room for the lists.

### BLAST-B026: psiblast -outfmt 13 to 16 gives all coordinates as 0
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

And no query has a title.

### BLAST-B027: blast_formatter -outfmt 13 to 16 loses queries of an archive of several iterations
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

All queries but the first are lost.

### BLAST-B028: makembindex -legacy false -stride 200 does not end
- Type: logic
- Effect: hang
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: unknown

With `-ws_hint 700` it does.

### BLAST-B029: makeblastdb adds only the first of several Seq-entry objects in an ASN.1 file
- Type: logic
- Effect: false-success
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

The objects are one after another in the file.

### BLAST-B030: makeblastdb -parse_seqids aborts for a mix of bare gi or bbs ids and others
- Type: logic
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: objtools/blast/seqdb_writer/writedb_lmdb.cpp:390, place of the message
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

Version 5, if a sequence has only a bare `gi` or `bbs` id, and others have another kind: "Input id list not in ascending oid order".

### BLAST-B031: blastdbcmd -ipg prints an unrelated sequence if the database lacks that index
- Type: validation
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

The port says that it isn't found.

### BLAST-B032: makeprofiledb handles a PSSM stored by row wrongly
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

`.freq` differs from that of the same PSSM by column, while `.rps`, `.loo` and `.aux` are the same. With `-dbtype delta` a valid domain is left out. The port does the same, up to the end of the data.

### BLAST-B033: dustmasker and windowmasker stop on an alias database that excludes sequences
- Type: error-handling
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

`dustmasker -infmt blastdb` and `windowmasker -mk_counts`: "CUnassignedMember::eGet". The database itself works.

### BLAST-B034: windowmasker writes 4 bytes too many to standard output in binary format
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

`-mk_counts -sformat binary`: windowmasker can't read the file. With `-out` it can.

### BLAST-B035: windowmasker ignores -t_low_pct and similar options without -out
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

In `-mk_counts`.

### BLAST-B036: igblastn -query_loc loses queries with exit code 0
- Type: error-handling
- Effect: false-success
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in IgBLAST 1.22.0; latest checked: IgBLAST 1.22.0 (date unknown); reported: unknown
- Port: reproduced

IgBLAST 1.22.0, `-query_loc 20-250`: "Attempt to access NULL pointer", results for 68 of 150 queries. Without it all 150. Cause not traced.

### BLAST-B037: igblastn -outfmt 19 -num_alignments_V 0 crashes
- Type: logic
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in IgBLAST 1.22.0; latest checked: IgBLAST 1.22.0 (date unknown); reported: unknown
- Port: reproduced

IgBLAST 1.22.0. The same message as with `-query_loc`, or none, and a crash. Clean with `-outfmt 7`, or with 1 alignment. The port ends with a crash or a panic.

### BLAST-B038: makeblastdb ignores a cut-off compressed ASN.1 file with exit code 0
- Type: error-handling
- Effect: false-success
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

A `.gz` that is cut off: a warning, no database, exit code 0.

### BLAST-B039: blastdbcmd -range "" crashes
- Type: validation
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

The port gives an error.

### BLAST-B040: windowmasker -ids crashes on a line that is a bare "|"
- Type: memory
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

SIGBUS, after the message "bad id: |: ignoring" of `CWinMaskConfig::CIdSet_TextMatch::insert()`. Whether it reads or writes is not established. The port ignores the line.

### BLAST-B041: windowmasker -mk_counts -smem 0 crashes
- Type: integer
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: algo/winmask/seq_masker_ostat_opt.cpp:212, CSeqMaskerOstatOpt::doFinalize
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: fixed

With `-sformat oascii` or `obinary` and units of 1 to 3 bases. The number of bits of the hash key, `k`, is an unsigned byte that is counted down until it is less than `unit_bit_size - 7`. For these units that is never so: after 0 comes 255, and arrays of 8 elements are used with what follows from that. The port gives the error "Can not find parameters to satisfy memory requirements", as both programs do for longer units. Suggested fix: stop at 0.

### BLAST-B042: A Nexus alignment with an empty command makes the reader use the first of no tokens
- Type: memory (CWE-125)
- Effect: memory-error
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

`-in_msa` with a `;` alone. Seen in our build of NCBI's source only. The port gives an error.

### BLAST-B043: A Nexus alignment with "begin;" without a name makes the reader use a missing token
- Type: memory (CWE-125)
- Effect: memory-error
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

`-in_msa`. Seen in our build of NCBI's source only. The port gives an error.

### BLAST-B044: A Phylip alignment of 0 sequences makes the reader use a missing sequence
- Type: memory (CWE-125)
- Effect: memory-error
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

`-in_msa`. Seen in our build of NCBI's source only. The port gives an error.

### BLAST-B045: psiblast -in_msa reads past the end of rows of unequal length
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: algo/blast/api/msa_pssm_input.cpp:330, CPsiBlastInputClustalW::x_ExtractAlignmentData
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

The length of the first row is used for all. Without the guarded allocator the released program doesn't crash. Suggested fix: refuse rows of unequal length. The port takes missing residues as gaps.

### BLAST-B046: A PSSM file with too many rows causes writes outside of the matrix
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: malformed-file
- Input: user
- Severity: high
- Security: possible
- Evidence: sanitizer
- Location: algo/blast/api/psiblast_aux_priv.cpp:219, Convert2Matrix
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

`psiblast` and `tblastn -in_pssm`. `numRows` of the file says how many scores of a column are written to a matrix of 28 rows; only an assertion, which release builds leave out, compares the sizes. `CScorematPssmConverter::GetFreqRatios` does the same. Change `numRows 28` to 32768: the released programs crash on a write, also without the guarded allocator; with 61 there is a write outside and exit code 0. Suggested fix: check the dimensions in `CPsiBlastValidate::Pssm`. The port refuses the file.

### BLAST-B047: A PSSM file whose column count differs from its query causes reads outside of the matrix
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: algo/blast/core/blast_aalookup.c:413, BlastAaLookupIndexQuery
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

`psiblast` and `tblastn -in_pssm` with `numColumns` smaller than the query, or a `length` of the query of 32768: segfault. With `numColumns -1` they don't end (stopped after 20 seconds). Suggested fix: check the dimensions in `CPsiBlastValidate::Pssm`. The port refuses the file.

### BLAST-B048: A query whose length is smaller than its residues causes writes after the end of a buffer
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: malformed-file
- Input: user
- Severity: high
- Security: possible
- Evidence: sanitizer
- Location: algo/blast/api/blast_setup_cxx.cpp:485, SetupQueries_OMF
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

Seen with the query of a PSSM file (`psiblast -in_pssm`), `length 60` changed to 27: all residues are copied to a buffer that is made for the length. The released program is stopped by the system also without the guarded allocator. Suggested fix: compare the two. The port gives an error.

### BLAST-B049: A PSSM file whose query has no id crashes psiblast and tblastn
- Type: validation (CWE-476)
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

Segfault in `CSeq_id::Assign`. The port reports the null pointer as an error.

### BLAST-B050: A damaged binary seqidlist causes reads after the end of the file
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: objtools/blast/seqdb_reader/seqidlist_reader.cpp:51, CSeqidlistRead
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

`-seqidlist` and `-negative_seqidlist`. The lengths of the title, the dates, the names and the ids are taken from the file and not compared with its end. The released blastp crashes, also without the guarded allocator. What is read becomes the title or an id, so memory could be shown to the user; that hasn't been tried. The number of ids is also used unchecked: one file with a changed number ran for more than 20 seconds. Suggested fix: check each length against `m_EndPtr`. The port refuses the file.

### BLAST-B051: A PHI-BLAST pattern with a byte above 127 causes a read before a table
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: algo/blast/core/phi_lookup.c:388, SPHIPatternSearchBlkNew
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

`psiblast -phi_pattern`. The letter is a signed `char` and indexes `AMINOACID_TO_NCBISTDAA`; this cause is from the source. Without the guarded allocator the released program says that the pattern wasn't found, and so does the port.

### BLAST-B052: psiblast crashes if the query has no residues
- Type: error-handling (CWE-476)
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/api/psiblast_aux_priv.cpp:628, CPsiBlastValidate::QueryFactory
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2026-12-31); reported: unknown
- Port: fixed

Segfault for a FASTA file without sequence data. The exception of `GetSequenceBlk` is caught and dropped, and the null pointer used. The port gives the error "Sequence contains no data".

### BLAST-B053: Damaged database files cause reads outside of them
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: objtools/blast/seqdb_reader/seqdbfile.cpp, seqdbvol.cpp, and objtools/blast/seqdb_reader for LMDB
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

Offsets, sizes and residues of a database are not checked. The original crashes, or uses what is in memory after the file. The port checks them. There are several places; they were not recorded one by one.

### BLAST-B054: Alignments with fewer numbers than they should have cause reads after the end of the list
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: objtools/alnmgr/alnmap.cpp
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

For example `blast_formatter` with a damaged archive. The port stops with an internal error (a panic).

### BLAST-B055: staxid in tabular output is an uninitialized number if the sequence is not found
- Type: uninitialized (CWE-457)
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: objtools/align_format/tabular.cpp:266, CBlastTabularInfo::x_PrintSubjectTaxId
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

The port prints `N/A`.

### BLAST-B056: Reading an SRA contig with a clipped sequence and a table of gaps does not end
- Type: logic
- Effect: hang
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

WGS project with a clipped sequence that has a table of gaps and more than 256 KiB; checked with the released `blast_formatter_vdb` and made-up projects. The port gives an error.

### BLAST-B057: An unreachable scanner because of a missing else
- Type: logic
- Effect: none
- Trigger: option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: algo/blast/core/blast_nascan.c:2602, s_MBChooseScanSubject
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

`s_MBScanSubject_9_1` is never used. The general routine does the work.

### BLAST-B058: Magic-BLAST may read up to 60 bases after the end of a subject
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: unknown
- Input: user
- Severity: unknown
- Security: possible
- Evidence: read
- Location: algo/blast/core/jumper.c:2995, s_SaveSubjectOverhangs
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: unknown

No check against the length of the subject. Not tried with a released Magic-BLAST.

### BLAST-B059: Assertion on the trimmed list fails in the read mapper
- Type: logic
- Effect: none
- Trigger: unknown
- Input: unknown
- Severity: low
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/hspfilter_mapper.c:277, HSPChainListTrim
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

In our build of the source with assertions on. The results are the same with them off.

### BLAST-B060: Assertion fails in affine greedy alignment for gap costs 0 and 2
- Type: logic
- Effect: none
- Trigger: option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/greedy_align.c:755, BLAST_AffineGreedyAlign
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: reproduced

megablast, in our build of the source with assertions on. The results are the same with them off.

### BLAST-B061: BLAST_GetAlphaBeta frees pointers it never set for an unknown matrix
- Type: uninitialized (CWE-457)
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/blast_stat.c:3094, BLAST_GetAlphaBeta
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-01); reported: unknown
- Port: fixed

`blastp -ungapped -comp_based_stats 0 -matrix MYMAT`, with a matrix file `MYMAT` in the directory of `BLASTMAT`: abort, as `free()` gets what was on the stack. `Blast_GetMatrixValues` sets the pointers only for the matrices it knows. With gaps the programs refuse other names first. Suggested fix: start them as NULL. The port has no such arrays, and the search works.

### BLAST-B062: Options of dust that are not numbers use an unset variable
- Type: uninitialized (CWE-457)
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: unknown

In `s_ParseDustOptions`.

### BLAST-B063: CSeqportUtil::Convert reads after the end for a position with length 0
- Type: integer (CWE-190)
- Effect: memory-read
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: objects/seq/seqport_util.cpp, CSeqportUtil::Convert
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: unknown

Length 0 means "to the end"; position and length are added in 32 bits, which wraps round. No call in BLAST's own code does this.

### BLAST-B064: Copies of CBlastOptions share the subject best hit options
- Type: memory
- Effect: memory-error
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

The original copies only the pointer. The port copies the options.

### BLAST-B065: BlastFilteringOptionsToString writes one byte after the end of its text
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: sanitizer
- Location: algo/blast/core/blast_filter.c:307, s_SafeStrCat
- Upstream: found in 2.17.0; latest checked: 2.17.0 (date unknown); reported: unknown
- Port: fixed

If the text is as long as what is appended, and there is no room, n + n bytes are allocated for 2n characters and the 0. Seen with `BlastFilteringOptionsFromString`, then `BlastFilteringOptionsToString`, for `L;R -d <27 characters>;W -d <40 characters>;`: a crash in the guarded allocator, none with 42 characters. It was our build of NCBI's library (2027-01-01). The programs don't get there: they refuse `-filtering_db` together with `-window_masker_db`. Suggested fix: `+ 1` after the multiplication.

### BLAST-B066: PHI-BLAST loses most hits of a long pattern with several threads
- Type: concurrency
- Effect: false-success
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: algo/blast/core/pattern.c:384, s_FindHitsVeryLong
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-01); reported: unknown
- Port: fixed

`psiblast -phi_pattern` with the pattern `G-x-G-x-[FY]-G-x(10,40)-K-x(60,90)-H-[RG]-D-[LIVM]-K-x(2)-N`, a kinase (AAIP_WHEAT) against Swiss-Prot, `-outfmt 6 -max_target_seqs 5000`: 9753 lines with 1 thread, 5280 with 2, 3561 with 3, 2604 with 4, and with 8 from 1956 to 2307, different in each run. No message, exit code 0. A short pattern (`H-[RG]-D-[LIVM]-K-x(2)-N`) gives the same 2655 lines with 1 and 8 threads.

Patterns that are too long when all variants are written out (`eVeryLong`) are searched word by word, and the current word is put into `pattern_blk->one_word_items`, which all threads share. `phi_gapalign.c:451` (`s_PHIGetExtraLongPattern`) does the same. Workaround: `-num_threads 1`. Suggested fix: local copies of `SShortPatternItems` and, for DNA, of its `dna_items`.

Security: before it was fixed, the port stopped with several threads as an index passed the end of `hitArray1` (`PHI_MAX_HIT` elements, on the stack). C has no check there, so it may write past the array; that wasn't looked for.

### BLAST-B067: PHI-BLAST writes past an array if a long pattern has more than 10000 matches
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: rare-valid-input
- Input: user
- Severity: high
- Security: possible
- Evidence: reproduced
- Location: algo/blast/core/pattern.c:347, s_FindHitsLong
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-01); reported: unknown
- Port: fixed

`psiblast -phi_pattern` with `A-x(35)-A`, and a subject that has 11000 times `A` in a row: abort; 35000 times: segfault; 9000 times: fine. `hitArray` of `PHIBlastScanSubject` has `PHI_MAX_HIT` (20000) elements, two for each match, on the stack. Only the search for patterns of one word (`_PHIBlastFindHitsShort`) stops there; `A-x(5)-A` works. The sequence can come from a database of someone else. The pattern `A-x(0,400)-A`, and one with eight times `x(1,9)` and an `A` at both ends, crash with the 9000; by the source that is `hitArray1` of `s_FindHitsVeryLong`, which has no check either.

The port keeps the first 10000 matches of a subject, as the original does for short patterns. Suggested fix: the check of `_PHIBlastFindHitsShort` in all of them.

### BLAST-B068: A PHI-BLAST pattern with a bracket that is not closed is read past its end
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: algo/blast/core/phi_lookup.c:590, SPHIPatternSearchBlkNew
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-01); reported: unknown
- Port: fixed

`psiblast -phi_pattern` with `A-x(3`, `A(3` or `{A`. The loops at lines 477, 517, 572 and 590 look for the closing bracket without a check for the end, in whatever follows in memory. Without the guarded allocator the result depends on that: some are searched as if they were complete, some aren't found. Suggested fix: stop at the 0, as it does for `[`. The port gives an error.

### BLAST-B069: A PHI-BLAST pattern with a large repeat count writes past an array
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: malformed-file
- Input: user
- Severity: high
- Security: possible
- Evidence: sanitizer
- Location: algo/blast/core/phi_lookup.c:591, SPHIPatternSearchBlkNew
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-01); reported: unknown
- Port: fixed

`psiblast -phi_pattern` with `A(400)`, `A(5000)` or `A(200000)`: a crash in the guarded allocator. `inputPatternMasked` has 330 elements; the loop writes as many as the pattern says, and the check at line 602 comes after it. Without the guarded allocator the message "Pattern is too long" comes after the write. By the source, a pattern without letters (`-`) writes one byte before `localPattern` at line 635. Suggested fix: the check inside of the loop, as for `x(400,401)`.

### BLAST-B070: A PHI-BLAST pattern without numbers in a range uses variables that were not set
- Type: uninitialized (CWE-457)
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: algo/blast/core/phi_lookup.c:487, SPHIPatternSearchBlkNew
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-01); reported: unknown
- Port: fixed

`psiblast -phi_pattern` with `A-x(a,b)-A`: segfault. The result of `sscanf` isn't checked, and `minWildcard` and `maxWildcard` have no value; that this is the cause of the crash is from the source. The port takes them as 0. Suggested fix: an error unless `sscanf` returns 2.

### BLAST-B071: Magic-BLAST doesn't update the length of the right overhang when it trims an alignment
- Type: logic
- Effect: unknown
- Trigger: unknown
- Input: user
- Severity: unknown
- Security: no
- Evidence: read
- Location: algo/blast/core/hspfilter_mapper.c:899, s_TrimHSP
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-01); reported: unknown
- Port: reproduced

When the end of an alignment is trimmed, the subject bases that were removed are put in front of `overhangs->right`, but `right_len` stays as it was. For the start of an alignment `left_len` is updated (line 872). Later steps then use only the first `right_len` bases, and none if there was no overhang before. Whether this changes an alignment hasn't been tested. Suggested fix: `overhangs->right_len += delta_subject` after the copy.

### BLAST-B072: Magic-BLAST keeps the old length of the right overhang when it merges two alignments
- Type: logic
- Effect: unknown
- Trigger: unknown
- Input: user
- Severity: unknown
- Security: no
- Evidence: read
- Location: algo/blast/core/hspfilter_mapper.c:1855, s_MergeHSPs
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-01); reported: unknown
- Port: reproduced

The right overhang of the second alignment is copied over that of the first, but `right_len` of the merged alignment isn't set to the new length. If the new one is longer, its end isn't used; if it is shorter, old bases follow it. Whether this changes an alignment hasn't been tested. Suggested fix: set `right_len` to `new_right_len`.

### BLAST-B073: igblastn counts matches of a domain with letters of another alignment
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: objtools/align_format/tabular.cpp:3115, CIgBlastTabularInfo::x_ComputeIgDomain
- Upstream: found in IgBLAST 1.22.0 (line 3069) and 2.17.0; latest checked: 2.17.0 (2027-01-01); reported: unknown
- Port: partial

Where the query and the V gene differ, the function looks for a gap in `m_SubjectSeq[i]` instead of `m_VAlign[i]`. That is the subject of the alignment that was set last, and it may be shorter, so this also reads past its end. The answer decides whether a mismatch or a gap is counted and where the domain ends. That changes the identity.

IgBLAST 1.22.0, `-outfmt 19 -clonotype_out`, the same command 25 times: the minimum, maximum and mean identity of one clonotype were 87.6, 87.6, 87.6 in 21 runs, 87.1, 87.6, 87.5 in 2 and 87.1, 87.2, 87.2 in 2. That the line above is the cause follows from reading the code. The port uses the same string but takes a position after its end as no gap, and gave the first result in 25 of 25 runs. Suggested fix: use `m_VAlign[i]`.

### BLAST-B074: rpsblast and rpstblastn confuse a profile saved by psiblast with the query
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: unknown
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: reproduced

`psiblast -out_pssm` names the sequence of the profile `Query_1` (a local ID) if the query has none of its own. `makeprofiledb` keeps that name, and `rpsblast` and `rpstblastn` give their first query the same one. The sequence of the profile is then taken from the query.

`psiblast -query q.fa -db p -num_iterations 2 -out_pssm p.smp -save_pssm_after_last_round`, `makeprofiledb -in p.pn -dbtype rps`, then `rpsblast`: the subject line shows the residues of the query where the two differ. With `rpstblastn -outfmt 0` the subject line has nucleotides, and `-outfmt 6` ends with `CSeq_align::CreateTranslatedDensegFromNADenseg(): Widths already exist for the original alignment`. After a change of the name in the file to `profile1` all three are right. Suggested fix: another prefix for the local IDs of one of them, or an error from `makeprofiledb`.

### BLAST-B075: rpsblast -comp_based_stats 0 writes past an array if the scores of a profile are far apart
- Type: memory
- Effect: memory-write
- Trigger: malformed-file
- Input: database
- Severity: high
- Security: possible
- Evidence: reproduced
- Location: algo/blast/core/blast_stat.c:4673, RPSFillScores
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: fixed

`RPSRescalePssm` allocates an array for 65535 scores. `RPSFillScores` clears as many entries as the highest and the lowest score of the profile are apart, and then adds to the entries of the scores. The scores come from the `.rps` file as 32-bit numbers, and the argument `range`, which has the size of the array, isn't used.

A database of one profile, with three of its scores changed to 30000000: `rpsblast -comp_based_stats 0` ends with SIGTRAP, `detected buffer overflow` in `memset`, called at the line above. The check is Apple's; without it the heap would be overwritten. The default, `-comp_based_stats 1`, doesn't use the function. The port skips such a profile, like one for which no lambda is found. Suggested fix: return an error if `maxScore - minScore >= range`.

### BLAST-B076: The preliminary search reads past the unmasked ranges of a subject
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: algo/blast/core/blast_engine.c:579, s_BlastSearchEngineOneContext
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: fixed

`s_GetNextSubjectChunk` increments `hm_index` when a chunk reaches the end of its range. After the last range it is the number of ranges, and the line above reads `hard_ranges[hm_index].left` if the chunk has hits.

With `-db_hard_mask` the array has the ranges that the mask leaves of a subject, and 4 bytes behind them are read. Without it `hard_ranges` points to the member `full_range`, and the next member is read, which is a null pointer if there are no soft masks. The value only decides if the overlap of chunks is 0, and it isn't known to change a result. In all other cases the comparison is with the start of the next range, not of this one, so the overlap isn't 0 where it was meant to be. Suggested fix: remember the start of the current range before `hm_index` changes.

### BLAST-B077: Magic-BLAST's search for short exons to the left misses words that are there
- Type: logic
- Effect: wrong-result
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: algo/blast/core/jumper.c:4126, SubjectIndexIteratorPrev
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: reproduced

Only with the variable `MAPPER_USE_SMALL_WORDS` in the environment, which isn't documented. `SubjectIndexIteratorNew` looks for the first position of the word that is at least `from`. If there is none up to the end of the subject, `word_index` is `num_words`, and `SubjectIndexIteratorPrev` reads `lookup_pos[num_words]`, the number after the positions. That usually is less than `to`, which ends the search before the first position. In the same way a table without the word ends it, because there the number before the positions is read, which is 0.

Called directly with random subjects, and words that occur in the 5000 bases before `from`, the function found nothing in 79 of 130 cases for a subject of 300 bases, 10 of 251 for 1500 bases, and 3 of 284 for 30000 bases. From the source: for the last list of the overflow array the number read is behind the array. There the port ends the search; otherwise it gives what the original gives. Suggested fix: start with the last position if none is at least `from`, and go on to the table before as long as the list is empty.

### BLAST-B078: The check of masked seeds reads a byte after the subject
- Type: memory
- Effect: memory-read
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: algo/blast/core/na_ungapped.c:541, s_TypeOfWord
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: fixed

The extension functions for the small lookup table don't compare the letters to the right of a seed that ends with the query, so that such a seed goes on to `s_TypeOfWord` although it is shorter than a word. `s_TypeOfWord` then looks up the last letters of the whole word, which for a seed at the end of the subject too are behind it, in `s_IsSeedMasked`. The sequences of a BLAST database have another byte there, those that `blastn_vdb` gets from an SRA run don't. From the source this doesn't change results: no word of the query begins at the offset that is looked up, so that the seed is rejected whatever the byte is.

The port has the same calls and checks its reads: `blastn_vdb -db SRR1300019 -task blastn` with one of its reads as the query gets there. It takes 0 for what isn't there. The original wasn't run with a sanitizer. Suggested fix: reject the seed if `q_end` is greater than `q_range`, or `s_end` than `s_range`, before the lookup.

### BLAST-B079: blastn -use_index -db_hard_mask reads behind a database sequence
- Type: memory
- Effect: memory-read
- Trigger: option
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: algo/blast/core/na_ungapped.c:262, s_NuclUngappedExtend; called at algo/blast/core/na_ungapped.c:1697, MB_IndexedWordFinder
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: fixed

With a hard mask the engine searches the parts of a sequence between the masks one by one, with `subject->sequence` at the start of the part. The index knows nothing of these: its hits are those of the whole sequence, or of a chunk with the same number, and their offsets are not from the start of the part. `MB_IndexedWordFinder` extends them as they are, so that the extension to the left can begin behind the end of the sequence. The same happens with an index that is of another database (`-index_name`).

The port had the same calls and stopped there, in a check of the bounds, with `blastn -use_index true -db_hard_mask 40` for a small database; NCBI's program gives a result. The port now takes it that there is nothing to extend, and its output was the same as NCBI's in all cases of that kind that were run. Hits within the sequence but in another part are still extended, as in the original; if that gives wrong results wasn't examined. Suggested fix: refuse an index together with a hard mask, or subtract the start of the part and leave out the hits outside of it.

### BLAST-B080: An incomplete index file crashes blastn -use_index
- Type: validation
- Effect: memory-read
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: algo/blast/dbindex/dbindex.cpp:458, CSubjectMap::Load; also algo/blast/dbindex/dbindex.cpp:492, 505, 516, 532, 543, 557
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: fixed

The sizes in the index are not compared with the size of the file. With an index that is cut off after 1000 bytes, or empty, NCBI's blastn ends with a segmentation fault or bus error. The port gives the error "the index is incomplete", or doesn't use the index, with a warning, if that is found while its word size is read. Offsets in the lists are checked when they are used. Suggested fix: pass the end of the mapped memory along, and throw `CDbIndex_Exception::eBadData`.

### BLAST-B081: KMER-BLASTP reads behind a damaged index
- Type: validation
- Effect: memory-read
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: algo/blast/proteinkmer/mhfile.cpp:73, CMinHashFile::GetMinHits; also algo/blast/proteinkmer/mhfile.cpp:102, 112, 128, and algo/blast/proteinkmer/blastkmerutils.cpp:772
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: fixed

Only that the files of the index (`.pki`, `.pkd`) aren't empty is checked. The header, the numbers of hashes and of overrepresented KMERs, the offsets in the LSH array and the numbers of sequences are used as they are, so that an index that is cut off or changed leads to reads outside of the mapped files. The port checks each position, and the numbers of the header that the hashing of the query depends on, and gives a `CMinHashException`. Suggested fix: the same.

### BLAST-B082: BlastKmerVerifyIndex reads the fourth signature of an index with fewer
- Type: memory
- Effect: memory-read
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: possible
- Evidence: read
- Location: algo/blast/proteinkmer/blastkmerutils.cpp:895, s_BlastKmerVerifyVolume
- Upstream: found in 2.17.0; latest checked: 2.17.0 (2027-01-02); reported: unknown
- Port: fixed

The check reads the signature of number 3 without looking at how many there are. For a volume with one to three signatures that is behind the end of the file; within the last page of the mapping there are zeros, which pass as a good signature. None of the released programs calls the function. The port takes the last signature if there are fewer than four. Suggested fix: the same.
