//! Searches with the library: protein queries against a BLAST database, or against sequences in memory.
//!
//!     cargo run --release --example search -- queries.fa path/to/db       (made by makeblastdb, or Database::builder)
//!     cargo run --release --example search -- queries.fa subjects.fa
use blast_rs::{Database, Molecule, Search, Task, read_fasta};
use std::error::Error;
use std::fs::File;
use std::io::BufReader;

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().collect();
    let [_, queries, subjects] = &args[..] else { return Err("usage: search QUERIES.fa DATABASE|SUBJECTS.fa".into()) };
    let queries = read_fasta(BufReader::new(File::open(queries)?))?;

    let search = Search::new(Task::Blastp).evalue(1e-3).max_hits(50).threads(4);
    let results = if std::path::Path::new(subjects).is_file() {
        let subjects = read_fasta(BufReader::new(File::open(subjects)?))?;
        search.run(&queries, &subjects)?
    } else {
        search.run(&queries, &Database::open(subjects, Molecule::Protein)?)?
    };

    for warning in &results.warnings {
        eprintln!("{warning}");
    }
    for query in &results {
        for warning in &query.warnings {
            eprintln!("{}: {warning}", query.query_id);
        }
        for hit in &query.hits {
            println!("{} hits {} ({}, {} residues)", query.query_id, hit.id, hit.description, hit.length);
            for hsp in &hit.hsps {
                println!("  E-value {:.2e}, {:.1} bits, {:.1}% identical, {:?} with {:?}", hsp.evalue, hsp.bit_score, hsp.percent_identity(), hsp.query_range, hsp.subject_range);
                println!("  {}\n  {}", hsp.aligned_query, hsp.aligned_subject);
            }
        }
    }
    Ok(())
}
