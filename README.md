# blast-rs

NCBI BLAST+ 2.17.0 and IgBLAST in Rust: a translation, function by function, of NCBI's C and C++ source. It is not made or endorsed by NCBI.
The aim of this first pass is the same output as the original, so the code still follows its structure and names, and uses a lot of
`unsafe`.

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
  the kind `ErrorKind::Internal`. That needs `panic = "unwind"`, the default. The translated code still uses raw pointers, so a fault in it
  can also crash; searches with random options and damaged databases are run to find those.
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

## State

Compared with NCBI's programs on macOS arm64 only, not yet on Linux. Of 65 faults found in the original, 37 are fixed here, one is partly fixed, 18 are still
reproduced and 9 have not been checked (field `Port` in UPSTREAM_BUGS.md). Much of the code still uses `unsafe`. [`port/README.md`](port/README.md) has the rules of the translation, how it is compared with NCBI's programs, and what
isn't covered. [`UPSTREAM_BUGS.md`](UPSTREAM_BUGS.md) has the faults of the original that were found, and [`DEVIATIONS.md`](DEVIATIONS.md) what differs on
purpose.

## Licence

NCBI's public domain notice applies, as for the original: [`LICENSE`](LICENSE). Parts translated from Boost, timsort and
[BitMagic](http://bitmagic.io) have their own terms: [`LICENSE-THIRD-PARTY`](LICENSE-THIRD-PARTY).
