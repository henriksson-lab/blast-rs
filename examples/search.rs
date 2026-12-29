//! Searches with the library: protein queries against a BLAST database, or against sequences in memory.
//!
//!     cargo run --release --example search -- queries.fa path/to/db       (made by makeblastdb)
//!     cargo run --release --example search -- queries.fa subjects.fa
//!
//! For each alignment it prints query, subject, E-value, bit score, and where it starts and ends in both, like
//! `blastp -outfmt "6 qseqid sseqid evalue bitscore qstart qend sstart send" -parse_deflines`.
use blast_rs::algo::blast::api::blast_options::EAPILocality;
use blast_rs::algo::blast::api::blast_options_handle::CBlastOptionsFactory;
use blast_rs::algo::blast::api::local_blast::CLocalBlast;
use blast_rs::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use blast_rs::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use blast_rs::algo::blast::api::sseqloc::CBlastQueryVector;
use blast_rs::algo::blast::api::uniform_search::{CSearchDatabase, EMoleculeType};
use blast_rs::algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource;
use blast_rs::algo::blast::blastinput::blast_input::{CBlastInput, CBlastInputSourceConfig};
use blast_rs::algo::blast::blastinput::blast_scope_src::SDataLoaderConfig;
use blast_rs::corelib::ncbiexpt::CException;
use blast_rs::objmgr::scope::CScope;
use std::error::Error;
use std::rc::Rc;
use std::sync::Arc;

/// Protein sequences from FASTA text. The scope keeps them; the vector refers to them.
fn read_fasta(fasta: &[u8], scope: &CScope) -> Result<Arc<CBlastQueryVector>, CException> {
    let loader = SDataLoaderConfig::new(true, SDataLoaderConfig::eUseNoDataLoaders);
    let mut config = CBlastInputSourceConfig::new(&loader);
    config.set_believe_deflines(true);
    let source = CBlastFastaInputSource::from_string(fasta, &config)?;
    Ok(Arc::new(CBlastInput::new(Box::new(source), i32::MAX).get_all_seqs(scope)?))
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().collect();
    let [_, queries, subjects] = &args[..] else { return Err("usage: search QUERIES.fa DATABASE|SUBJECTS.fa".into()) };

    // The options of a task, as with `blastp -task blastp`
    let options = CBlastOptionsFactory::create_task(b"blastp", EAPILocality::eLocal)?;
    options.set_evalue_threshold(1e-3)?;
    options.set_hitlist_size(50)?;
    options.validate()?;
    let options = Arc::new(options);

    let scope = CScope::new();
    let queries = read_fasta(&std::fs::read(queries)?, &scope)?;
    let factory = Arc::new(CObjMgr_QueryFactory::from_query_vector(queries)?);

    let mut blast = if std::path::Path::new(subjects).is_file() {
        let subjects = read_fasta(&std::fs::read(subjects)?, &scope)?;
        let subjects = Arc::new(CObjMgr_QueryFactory::from_query_vector(subjects)?);
        // true: E-values for all subjects together, as with a database. false: for each subject by itself.
        let adapter = CLocalDbAdapter::from_subjects(Some(subjects), Some(options.clone()), true)?;
        CLocalBlast::from_adapter(factory, &options, Rc::new(adapter))?
    } else {
        let database = CSearchDatabase::new(&subjects.clone().into_bytes(), EMoleculeType::eBlastDbIsProtein);
        let mut blast = CLocalBlast::from_database(factory, &options, &database)?;
        blast.set_number_of_threads(4);
        blast
    };

    for result in blast.run()?.iter() {
        eprint!("{}{}", String::from_utf8_lossy(&result.get_error_strings()), String::from_utf8_lossy(&result.get_warning_strings()));
        for align in result.get_seq_align().iter().flat_map(|set| set.0.iter()) {
            println!(
                "{}\t{}\t{:.2e}\t{:.1}\t{}\t{}\t{}\t{}",
                String::from_utf8_lossy(&align.get_seq_id(0)?.get_seq_id_string(true)),
                String::from_utf8_lossy(&align.get_seq_id(1)?.get_seq_id_string(true)),
                align.get_named_score_real(b"e_value").unwrap_or(0.0),
                align.get_named_score_real(b"bit_score").unwrap_or(0.0),
                align.get_seq_start(0)? + 1,
                align.get_seq_stop(0)? + 1,
                align.get_seq_start(1)? + 1,
                align.get_seq_stop(1)? + 1,
            );
        }
    }
    Ok(())
}
