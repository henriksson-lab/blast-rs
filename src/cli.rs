//! All programs as subcommands: `blast-rs PROGRAM ...` takes the arguments that NCBI's program of that name takes.
use crate::algo::blast::dbindex::makeindex::mkindex_app;
use crate::app::{blast::*, blastdb::*, dustmasker, igblast::{igblastn_app, igblastp_app}, magicblast::magicblast_app, segmasker::segmasker, winmasker};
#[cfg(feature = "vdb")]
use crate::app::blastvdb::*;

type Program = (&'static str, fn(), &'static str);

const PROGRAMS: &[(&str, &[Program])] = &[
    (
        "Search",
        &[
            ("blastp", blastp_app::main, "protein queries, protein sequences"),
            ("blastn", blastn_app::main, "nucleotide queries, nucleotide sequences (megablast by default)"),
            ("blastx", blastx_app::main, "translated nucleotide queries, protein sequences"),
            ("tblastn", tblastn_app::main, "protein queries, translated nucleotide sequences"),
            ("tblastx", tblastx_app::main, "translated nucleotide queries, translated nucleotide sequences"),
            ("psiblast", psiblast_app::main, "iterated protein search with a position-specific matrix (PSSM)"),
            ("deltablast", deltablast_app::main, "protein search with a PSSM made from conserved domains"),
            ("rpsblast", rpsblast_app::main, "protein queries, conserved domains"),
            ("rpstblastn", rpstblastn_app::main, "translated nucleotide queries, conserved domains"),
            ("magicblast", magicblast_app::main, "RNA or DNA reads, a genome or transcripts"),
            ("seedtop", seedtop_app::main, "occurrences of a pattern"),
            ("blast_formatter", blast_formatter::main, "saved results (-outfmt 11) in another format"),
        ],
    ),
    (
        "Antibodies and T cell receptors",
        &[
            ("igblastn", igblastn_app::main, "nucleotide queries, germline V, D, J and C genes"),
            ("igblastp", igblastp_app::main, "protein queries, germline V genes"),
        ],
    ),
    (
        "Databases",
        &[
            ("makeblastdb", makeblastdb::main, "make a database"),
            ("blastdbcmd", blastdbcmd::main, "sequences and information from a database"),
            ("blastdbcheck", blastdbcheck::main, "check a database"),
            ("blastdb_aliastool", blastdb_aliastool::main, "combine or restrict databases, convert id lists"),
            ("blastdb_convert", blastdb_convert::main, "convert a database between versions"),
            ("blastdb_path", blastdb_path::main, "find the files of a database"),
            ("blastdbcp", blastdbcp::main, "copy a database or part of it"),
            ("makeclusterdb", makeclusterdb::main, "make a database of clusters"),
            ("makeprofiledb", makeprofiledb::main, "make a database for rpsblast"),
            ("makembindex", mkindex_app::main, "make an index for megablast"),
        ],
    ),
    #[cfg(feature = "vdb")]
    ("SRA runs and WGS projects", &[
            ("blastn_vdb", blastn_vdb::main, "nucleotide queries, runs and projects"),
            ("tblastn_vdb", tblastn_vdb::main, "protein queries, translated runs and projects"),
            ("blast_formatter_vdb", blast_formatter_vdb::main, "format an archive (-outfmt 11) of these searches"),
            ("blast_vdb_cmd", blast_vdb_cmd::main, "sequences and information from runs and projects"),
        ]),
    (
        "Masking",
        &[
            ("dustmasker", dustmasker::main, "low complexity in nucleotide sequences"),
            ("segmasker", segmasker::main, "low complexity in proteins"),
            ("windowmasker", winmasker::main, "words that are frequent in a genome"),
            ("convert2blastmask", convert2blastmask::main, "masks from lower-case letters"),
        ],
    ),
];

fn usage() -> String {
    let mut s = String::from("USAGE\n  blast-rs PROGRAM [arguments]\n  blast-rs PROGRAM -help\n");
    for (title, programs) in PROGRAMS {
        s += &format!("\n{title}\n");
        for (name, _, text) in *programs {
            s += &format!("  {name:<18} {text}\n");
        }
    }
    s
}

/// The `main` of the binary `blast-rs`: runs the program that the first argument of the process names.
pub fn main() {
    ncbi_toolkit::corelib::ncbiexpt::set_is_program();
    let name = std::env::args_os().nth(1).unwrap_or_default();
    if let Some((_, run, _)) = PROGRAMS.iter().flat_map(|(_, programs)| *programs).find(|p| name == p.0) {
        return run();
    }
    if ["-h", "-help", "--help", "help"].iter().any(|h| name == *h) {
        print!("{}", usage());
        return;
    }
    eprint!("{}", usage());
    if !name.is_empty() {
        eprintln!("\nError: unknown program \"{}\"", name.to_string_lossy());
    }
    std::process::exit(1);
}
