# blast-rs

NCBI BLAST+ 2.17.0 and IgBLAST in Rust: a translation, function by function, of NCBI's C and C++ source. It is not made or endorsed by NCBI.
The aim is the same output as the original, so the code still follows its structure and names.

Updates:

- 2027-01-02: nearly all of the code is safe Rust now, at the same speed. One database can be used by several threads. In the toolkit,
  `CSeqDB::get_sequence` returns a slice instead of a pointer.

## As a library

```toml
[dependencies]
blast-rs = { git = "https://github.com/henriksson-lab/blast-rs" }

# much too slow otherwise in debug builds
[profile.dev.package.blast-rs]
opt-level = 3
[profile.dev.package.ncbi-toolkit]
opt-level = 3
```

```rust
use blast_rs::{Database, Molecule, Search, Sequence, Task, read_fasta};

let queries = read_fasta(std::io::BufReader::new(std::fs::File::open("queries.fa")?))?;

// a database made by makeblastdb, or by Database::builder
let db = Database::open("path/to/db", Molecule::Protein)?;
let results = Search::new(Task::Blastp).evalue(1e-5).max_hits(50).threads(8).run(&queries, &db)?;
for query in &results {
    for hit in &query.hits {
        let best = &hit.hsps[0];
        println!("{} {} {:e} {:.1}% {:?}", query.query_id, hit.accession, best.evalue, best.percent_identity(), best.query_range);
    }
}

// or sequences in memory
let subjects = [Sequence::new("a", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ")];
let results = Search::new(Task::BlastpShort).run(&queries, &subjects)?;
```

`cargo doc --open` shows the rest; [`examples/search.rs`](examples/search.rs) is a complete program.

- `Task` has the tasks of blastp, blastn (with megablast and dc-megablast), blastx, tblastn and tblastx. The other programs, such as psiblast, rpsblast and
  igblastn, are only available as programs so far.
- The defaults are those of NCBI's programs, and `Search::option("name", value)` sets any of their other options.
- Ranges count from 0 and leave out the end, also on the minus strand, so they can be used on the sequence as they are.
- Everything that can fail returns `blast_rs::Error`. States that the original treats as impossible, where it ends the process, are errors of
  the kind `ErrorKind::Internal`. That needs `panic = "unwind"`, the default. Searches with random options and damaged databases are run to find faults.
- Nothing is printed, no server is contacted, and searches can run in several threads at the same time.

The translated modules are private. The feature `internals` makes them public for the tests and tools here; they will change without notice.

### The toolkit

BLAST is built on the NCBI C++ Toolkit. The parts of it that BLAST uses are a crate of their own, [`ncbi-toolkit`](ncbi-toolkit): ASN.1, the
data model, the object manager, readers and writers of BLAST databases, and more. Its interface is that of the original, so low-level,
and not stable.

## As programs

The programs are subcommands of one binary, which is only built with the feature `cli`:

```
cargo build --release --features cli
target/release/blast-rs                     # lists them
target/release/blast-rs makeblastdb -in subjects.fa -dbtype prot -out db
target/release/blast-rs blastp -query queries.fa -db db -outfmt 6
```

They take the arguments of NCBI's programs. As with NCBI's programs, `-remote` searches at NCBI, and sequences given
by an id that is in no local database are loaded from GenBank. NCBI's programs also send a report about each run to NCBI; these only do so
if the environment has `BLAST_USAGE_REPORT=true`. igblastn and igblastp need NCBI's `internal_data` directory, found through `IGDATA`, as usual.

### SRA runs and WGS projects

`blastn_vdb`, `tblastn_vdb`, `blast_formatter_vdb`, `blast_vdb_cmd`, and `-sra` of `magicblast` and `igblastn` need NCBI's library
[ncbi-vdb](https://github.com/ncbi/ncbi-vdb), which is not translated. Build it, tested with version 3.2.0, and give the directory that
has `libncbi-vdb.a`:

```
NCBI_VDB_LIB_DIR=/path/to/ncbi-vdb/lib cargo build --release --features cli,vdb
```

Runs and projects that aren't there as files are read from NCBI's servers by that library.

## Benchmarks

Against NCBI's BLAST+ 2.17.0, as "blast-rs / NCBI = **ratio**": below 1, blast-rs takes less.

| Program | Query | Database | Time, s | CPU time, s | Peak memory, GB | Output |
|---|---|---|---|---|---|---|
| blastp | 100 proteins | Swiss-Prot | 22.8 / 23.2 = **0.98** | 123.2 / 122.5 = **1.01** | 0.38 / 0.36 = **1.04** | same |
| blastx | 40 mRNAs | Swiss-Prot | 10.5 / 10.9 = **0.96** | 66.6 / 64.6 = **1.03** | 0.31 / 0.30 = **1.04** | same |
| psiblast, 3 iterations | 1 protein | Swiss-Prot | 1.0 / 1.6 = **0.63** | 5.0 / 5.5 = **0.90** | 0.23 / 0.24 = **0.95** | same |
| tblastn | 30 proteins | chr1-3 | 24.4 / 25.9 = **0.94** | 61.0 / 63.6 = **0.96** | 1.64 / 1.62 = **1.01** | same |
| tblastx | 1 gene | chr1-3 | 20.3 / 23.9 = **0.85** | 45.8 / 53.0 = **0.86** | 1.64 / 1.65 = **0.99** | same |
| blastn -task megablast | 10 contigs | chr1-3 | 31.0 / 40.9 = **0.76** | 35.5 / 45.3 = **0.78** | 2.16 / 1.99 = **1.09** | same |
| blastn -task blastn | 5 genes | chr1-3 | 19.2 / 20.9 = **0.92** | 22.1 / 23.4 = **0.94** | 0.91 / 1.09 = **0.83** | same |
| magicblast ¹ | 200,000 reads | chr1-3 | 58.8 / 60.2 = **0.98** | 58.4 / 59.7 = **0.98** | 5.34 / 5.14 = **1.04** | same |

¹ NCBI's source built on the same computer, as NCBI has no Magic-BLAST for Macs with ARM processors. The others are NCBI's released programs.

Apple M5 Pro, 64 GB, macOS 27.3, 8 threads (`-num_threads 8`), 2027-01-01; the median of 3 runs of each, on an otherwise idle computer. CPU time is
user and system time of all threads; peak memory is the maximum resident set size, which includes the parts of the database in memory.
Swiss-Prot has 576,073 proteins, chr1-3 are the human chromosomes 1 to 3 (hg38, 689 million bases). The queries are made from
sequences of the same databases, with changes; the reads are simulated. "Same" means that the lines of the results are the same, except for
comments and, as the order of Magic-BLAST's depends on the threads, sorted. Larger databases such as nt and nr are not measured yet.
[`tools/programs/bench.py`](tools/programs/bench.py) makes the queries and this table.

## State

Compared with NCBI's programs on macOS arm64 only, not yet on Linux. Of 82 faults found in the original, 50 are fixed here, three are partly fixed, 22 are still
reproduced and 7 have not been checked (field `Port` in UPSTREAM_BUGS.md). `unsafe` is left in about 120 lines: calls of the system and of SQLite, arrays that have to be in
memory as in C for the tests, and three inner loops where checks cost time; the optional `vdb` parts, which call a C library, have more. [`port/README.md`](port/README.md) has the rules of the translation, how it is compared with NCBI's programs, and what
isn't covered. [`UPSTREAM_BUGS.md`](UPSTREAM_BUGS.md) has the faults of the original that were found, and [`DEVIATIONS.md`](DEVIATIONS.md) what differs on
purpose.

## Licence

NCBI's public domain notice applies, as for the original: [`LICENSE`](LICENSE). Parts translated from Boost, timsort and
[BitMagic](http://bitmagic.io) have their own terms: [`LICENSE-THIRD-PARTY`](LICENSE-THIRD-PARTY).
