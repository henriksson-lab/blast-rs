# blast-rs

NCBI BLAST+ 2.17.0 and IgBLAST in Rust: a translation, function by function, of NCBI's C and C++ source. It is not made or endorsed by NCBI.
The aim of this first pass is the same output as the original, so the code still follows its structure and names, and uses a lot of
`unsafe`.

## As a library

```toml
[dependencies]
blast-rs = { path = "../blast-rs" }
```

[`examples/search.rs`](examples/search.rs) searches protein queries against a database or against sequences in memory:

```
cargo run --release --example search -- queries.fa subjects.fa
```

The modules are where NCBI has them: `algo/blast/api/local_blast.hpp` is `algo::blast::api::local_blast`.

| For | Start with |
|---|---|
| searches | `algo::blast::api::local_blast::CLocalBlast`; `psiblast::CPsiBlast`, `deltablast::CDeltaBlast`, `rpsblast_local::CLocalRPSBlast` in the same place |
| options of a task (`blastn`, `megablast`, `blastp-fast` ...) | `algo::blast::api::blast_options_handle::CBlastOptionsFactory::create_task` |
| reading FASTA | `algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource` |
| reading databases | `objtools::blast::seqdb_reader` (`CSeqDB`) |
| writing databases | `objtools::blast::seqdb_writer` |
| BLAST's report formats | `algo::blast::format::blast_format::CBlastFormat` |
| antibodies and T cell receptors | `algo::blast::igblast` |
| mapping of RNA or DNA reads to a genome | `algo::blast::api::magicblast::CMagicBlast` |

Things to know: errors are `CException`; text is `Vec<u8>`; a panic or `abort` marks a state the original treats as impossible; a few
settings are global, as in the original (diagnostics, the object manager).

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

Tested on macOS arm64 only. [`port/README.md`](port/README.md) has the rules of the translation, how it is compared with NCBI's programs, the
differences that remain, and the faults of the original that were found and kept.

## Licence

NCBI's public domain notice applies, as for the original: [`LICENSE`](LICENSE). Parts translated from Boost, timsort and
[BitMagic](http://bitmagic.io) have their own terms: [`LICENSE-THIRD-PARTY`](LICENSE-THIRD-PARTY).
