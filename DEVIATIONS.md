# Deviations

Where this port differs from the original on purpose, though the original isn't wrong.

- Format: 1
- Upstream: NCBI BLAST+ 2.17.0, commit unknown (release archive); IgBLAST 1.22.0 and Magic-BLAST 1.7.2 where named
- Audited: 2026-12-31, unknown rounds
- Not covered: this is what was found while translating and comparing, not a full audit. Input files were fuzzed only for `-query`, `-in_msa`, `-in_pssm`, search strategies, `-seqidlist`, `-gilist`, `-taxidlist`, `-phi_pattern` and `blast_formatter -archive`, for a short time. Only macOS arm64.

### BLAST-D001: Last digit of some numbers
- Reason: precision
- Output: numeric
- Upstream: released Mac programs are compiled with fused multiply-add
- Here: no fused multiply-add, as in NCBI's x86-64 builds and in our build of the same source

Affects the last digit of some E-values and of real numbers in ASN.1. If two hits tie but for that digit, their order can change too.

### BLAST-D002: IgBLAST follows the toolkit of BLAST+ 2.17.0
- Reason: feature
- Output: content
- Upstream: 1.22.0 is built on an older toolkit
- Here: uses 2.17.0

In 2,000 queries the only column that differs is `complete_vdj` of the AIRR format (78 times): 2.17.0 also accepts a J gene without its last base if the query goes on.

### BLAST-D003: IgBLAST gives no HTML
- Reason: unsupported
- Output: none
- Upstream: has the code, but no option of the programs offers it
- Here: an error

### BLAST-D004: No build date in -version
- Reason: determinism
- Output: formatting
- Upstream: prints a build date
- Here: leaves it out

### BLAST-D005: Place in exception texts
- Reason: portability
- Output: none
- Upstream: C++ file, line and function name
- Here: Rust file and line, no function name

### BLAST-D006: Damage in a .bz2 file is noticed at another place
- Reason: portability
- Output: none
- Upstream: libbz2
- Here: the crate bzip2

### BLAST-D007: Error for letters outside ASCII in titles
- Reason: portability
- Output: formatting
- Upstream: the message also names the member and the line, and XML gets as far as its first tags
- Here: only "Bad char [0xC3] in string"

Archives (`-outfmt 11`) and XML stop in both.

### BLAST-D008: All programs are subcommands of one binary
- Reason: api
- Output: none
- Upstream: one binary for each program
- Here: `blast-rs blastp` and so on

`tools/programs/links.sh` makes files with NCBI's names.

### BLAST-D009: No usage reports unless asked for
- Reason: safety
- Output: none
- Upstream: sends a report about each run to NCBI unless `BLAST_USAGE_REPORT` is false
- Here: only if it is true

### BLAST-D010: Errors instead of ending the process
- Reason: api
- Output: none
- Upstream: ends the process in several places
- Here: an error for users of the library; the programs end as in the original

### BLAST-D011: Order of k-mer matches of equal score
- Reason: determinism
- Output: order
- Upstream: depends on the threads
- Here: the order of the database

In `algo/blast/proteinkmer`.

### BLAST-D012: Magic-BLAST has the libraries of BLAST+ 2.17.0
- Reason: feature
- Output: content
- Upstream: the released 1.7.2 has older ones
- Here: also has `-no_taxid_expansion`, and `-taxids` needs the files of the taxonomy or that option

Its Mac build is for x86, where `long double` is larger, so the last digit of real numbers in ASN.1 can differ.

### BLAST-D013: Name of the archive for a contig of a WGS project
- Reason: portability
- Output: content
- Upstream: an archive that names the wrong one of GenBank, EMBL and DDBJ gets that name back in tables
- Here: gives the right one
