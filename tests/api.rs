//! The public interface, without the feature `internals`.
use blast_rs::*;

const PROTEIN: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLS";
const GENE: &str = "ATGAAAACCGCGTATATTGCGAAACAGCGTCAGATTAGCTTTGTGAAAAGCCATTTTAGCCGTCAGCTGGAAGAACGTCTGGGCCTGATTGAAGTGCAGGCGCCGATTCTGAGCCGTGTGGGCGATGGCACCCAGGATAACCTG";

fn is_shareable<T: Send + Sync + 'static>() {}

/// A path for a database, removed with all of its files
struct TempDb(std::path::PathBuf);
impl TempDb {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("blast-rs-{}-{name} x", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        TempDb(dir)
    }
    fn path(&self) -> std::path::PathBuf {
        self.0.join("db")
    }
}
impl Drop for TempDb {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn minus(s: &str) -> String {
    s.chars().rev().map(|c| match c { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).collect()
}

fn proteins() -> Vec<Sequence> {
    let mutated = PROTEIN.replace("SHFSR", "SRFSR").replace("GDGTQ", "GDTQ");
    let shuffled: String = PROTEIN.chars().rev().collect();
    vec![
        Sequence::new("other", shuffled).with_description("nothing here"),
        Sequence::new("weird|id>1", format!("GGG{PROTEIN}")).with_description("the same > twice"),
        Sequence::new("mutated", mutated),
    ]
}

#[test]
fn types_can_be_shared() {
    is_shareable::<Search>();
    is_shareable::<Database>();
    is_shareable::<SearchResults>();
    is_shareable::<Error>();
}

#[test]
fn fasta() {
    let s = read_fasta(&b"\n>a first one\r\nMKV\r\n; remark\r\nL AA\r\n>b\n>\nMST"[..]).unwrap();
    let all: Vec<_> = s.iter().map(|s| (&s.id[..], &s.description[..], &s.residues[..])).collect();
    assert_eq!(all, [("a", "first one", &b"MKVLAA"[..]), ("b", "", b""), ("", "", b"MST")]);
    assert_eq!(read_fasta(&b"MKV\n"[..]).unwrap_err().kind(), ErrorKind::InvalidSequence);
}

#[test]
fn sequences_in_memory() {
    let subjects = proteins();
    let queries = [Sequence::new("q>", PROTEIN), Sequence::new("nothing", "WWWWCWWWWHWWWW"), Sequence::new("q>", PROTEIN.to_lowercase())];
    let r = Search::new(Task::Blastp).evalue(1e-5).run(&queries, &subjects).unwrap();
    assert_eq!(r.queries.iter().map(|q| (&q.query_id[..], q.query_index, q.hits.len())).collect::<Vec<_>>(), [("q>", 0, 2), ("nothing", 1, 0), ("q>", 2, 2)]);
    let [same, mutated] = &r.queries[0].hits[..] else { panic!() };
    assert_eq!((&same.id[..], &same.description[..], same.subject_index, same.length), ("weird|id>1", "the same > twice", Some(1), PROTEIN.len() + 3));
    let hsp = &same.hsps[0];
    assert_eq!((hsp.query_range.clone(), hsp.subject_range.clone(), hsp.identities), (0..PROTEIN.len(), 3..PROTEIN.len() + 3, PROTEIN.len()));
    assert_eq!((&hsp.aligned_query[..], hsp.query_frame, hsp.query_strand), (PROTEIN, None, Strand::Plus));
    assert_eq!(hsp.percent_identity(), 100.0);
    let hsp = &mutated.hsps[0];
    assert_eq!((mutated.subject_index, hsp.gaps, hsp.gap_openings, hsp.mismatches()), (Some(2), 1, 1, 1));
    assert_eq!(hsp.aligned_subject.replace('-', "").as_bytes(), &subjects[2].residues[hsp.subject_range.clone()]);
}

#[test]
fn strands_and_frames() {
    let subjects = [Sequence::new("s", format!("CC{}TTAC", minus(GENE)))];
    let gene = [Sequence::new("g", GENE)];
    let r = Search::new(Task::Megablast).run(&gene, &subjects).unwrap();
    let hsp = &r.queries[0].hits[0].hsps[0];
    assert_eq!((hsp.query_strand, hsp.subject_strand, hsp.query_range.clone(), hsp.subject_range.clone()), (Strand::Plus, Strand::Minus, 0..GENE.len(), 2..GENE.len() + 2));

    let r = Search::new(Task::Tblastn).filter_low_complexity(false).run(&[Sequence::new("p", &PROTEIN[..48])], &subjects).unwrap();
    let hsp = &r.queries[0].hits[0].hsps[0];
    assert_eq!((hsp.query_frame, hsp.subject_strand, hsp.subject_range.end), (None, Strand::Minus, GENE.len() + 2));
    assert!(hsp.subject_frame.unwrap() < 0);

    let r = Search::new(Task::Blastx).query_strand(Strand::Plus).aligned_sequences(false).run(&gene, &[Sequence::new("p", PROTEIN)]).unwrap();
    let hsp = &r.queries[0].hits[0].hsps[0];
    assert_eq!((hsp.query_frame, hsp.subject_frame, hsp.aligned_query.is_empty()), (Some(1), None, true));
    let r = Search::new(Task::Blastx).query_strand(Strand::Minus).evalue(1e-3).run(&gene, &[Sequence::new("p", PROTEIN)]).unwrap();
    assert!(r.queries[0].hits.is_empty());
}

#[test]
fn every_task_finds_the_sequence() {
    for task in Task::ALL {
        let get = |m| [Sequence::new("x", if m == Molecule::Protein { &PROTEIN[..48] } else { GENE })];
        let r = Search::new(task).run(&get(task.query_molecule()), &get(task.subject_molecule())).unwrap();
        let hsp = &r.queries[0].hits[0].hsps[0];
        assert!(hsp.evalue < 1e-9 && hsp.percent_identity() == 100.0, "{task} {hsp:?}");
        assert_eq!(task.name().parse::<Task>().unwrap(), task);
    }
}

#[test]
fn databases() {
    let dir = TempDb::new("databases");
    let sequences: Vec<_> = proteins().into_iter().map(|s| Sequence { id: s.id.replace(['|', '>'], "_"), ..s }).collect();
    for index in [false, true] {
        let db = Database::builder(dir.path(), Molecule::Protein).title("Some proteins").taxid(9606).index_ids(index).build(&sequences).unwrap();
        assert_eq!((db.title().unwrap(), db.len(), db.total_length()), ("Some proteins".into(), 3, sequences.iter().map(|s| s.len() as u64).sum()));
        assert_eq!(db.sequences().collect::<Result<Vec<_>>>().unwrap(), sequences);
        if index {
            assert_eq!(db.get("mutated").unwrap().unwrap(), sequences[2]);
            assert!(db.get("absent").unwrap().is_none());
        }
        // several searches of one database at the same time
        std::thread::scope(|s| {
            for threads in [1, 2, 1, 3] {
                let (db, sequences) = (&db, &sequences);
                s.spawn(move || {
                    for _ in 0..5 {
                        let r = Search::new(Task::Blastp).evalue(1e-5).threads(threads).run(&[Sequence::new("q", PROTEIN)], db).unwrap();
                        let hits = &r.queries[0].hits;
                        assert_eq!(hits.iter().map(|h| (&h.id, &h.accession, &h.description)).collect::<Vec<_>>(), [1, 2].map(|i| (&sequences[i].id, &sequences[i].id, &sequences[i].description)));
                        assert_eq!((&hits[0].taxids[..], hits[0].subject_index, hits[0].length), (&[9606][..], None, sequences[1].len()));
                    }
                });
            }
        });
    }
}

#[test]
fn replaced_database() {
    let dir = TempDb::new("replaced");
    let query = [Sequence::new("q", PROTEIN)];
    // While any database is open the files of others stay mapped.
    let another = TempDb::new("another");
    let _open = Database::builder(another.path(), Molecule::Protein).build(&proteins()[..1]).unwrap();
    for (id, n) in [("first", 1), ("second", 2)] {
        let sequences: Vec<_> = (0..n).map(|i| Sequence::new(format!("{id}{i}"), PROTEIN)).collect();
        let db = Database::builder(dir.path(), Molecule::Protein).index_ids(true).build(&sequences).unwrap();
        let r = Search::new(Task::Blastp).run(&query, &db).unwrap();
        assert_eq!(r.queries[0].hits.len(), n);
        assert!(r.queries[0].hits[0].id.starts_with(id));
        assert_eq!(db.get(&sequences[n - 1].id).unwrap().unwrap(), sequences[n - 1]);
        assert!(Database::builder(dir.path(), Molecule::Protein).build(&sequences).unwrap_err().to_string().contains("is open"));
    }
}

#[test]
fn nucleotide_database() {
    let dir = TempDb::new("nucleotide");
    let sequences = [Sequence::new("n", format!("NNRYK{GENE}")).with_description("with ambiguities")];
    let db = Database::builder(dir.path(), Molecule::Nucleotide).build(&sequences).unwrap();
    assert_eq!(db.sequences().next().unwrap().unwrap(), sequences[0]);
    let r = Search::new(Task::Blastn).run(&[Sequence::new("q", GENE)], &db).unwrap();
    let rare = [Sequence::new("p", "MKUOBZJX*LV")];
    let proteins = Database::builder(dir.path(), Molecule::Protein).build(&rare).unwrap();
    assert_eq!(proteins.sequences().next().unwrap().unwrap(), rare[0]);
    assert_eq!(r.queries[0].hits[0].hsps[0].subject_range, 5..5 + GENE.len());
}

#[test]
fn errors() {
    let (q, s) = ([Sequence::new("q", PROTEIN)], proteins());
    let search = || Search::new(Task::Blastp);
    let kind = |r: Result<SearchResults>| r.unwrap_err().kind();
    for bad in [
        search().evalue(-1.0),
        search().evalue(f64::NAN),
        search().threads(0),
        search().max_hits(0),
        search().max_hits(i32::MAX as usize),
        search().max_hits(1 << 30).option("comp_based_stats", 0),
        Search::new(Task::Megablast).max_hits(i32::MAX as usize),
        search().matrix("NONSENSE"),
        search().gap_costs(1, 7),
        search().word_size(1000),
        search().match_scores(1, -2),
        search().option("nonsense", 1),
        search().option("evalue", "abc"),
        search().option("out", "file"),
        search().option("ungapped", "x"),
        search().option("gilist", "file"),
        search().flag("help"),
        search().flag("evalue"),
        search().flag(""),
        search().flag("-ungapped"),
        Search::new(Task::Megablast).matrix("BLOSUM62"),
    ] {
        let q = [Sequence::new("q", if bad.task() == Task::Blastp { PROTEIN } else { GENE })];
        let r = bad.run(&q, &if bad.task() == Task::Blastp { s.clone() } else { q.to_vec() });
        let e = r.expect_err(&format!("{bad:?}"));
        assert_eq!(e.kind(), ErrorKind::InvalidOption, "{bad:?}: {e}");
        assert!(!e.to_string().is_empty());
    }
    for bad in ["", "MKV\n>x\nMKV", "MK V", "MK-V", "MKV1"] {
        assert_eq!(kind(search().run(&[Sequence::new("q", bad)], &s)), ErrorKind::InvalidSequence, "{bad}");
        assert_eq!(kind(search().run(&q, &[Sequence::new("s", bad)])), ErrorKind::InvalidSequence, "{bad}");
    }
    assert_eq!(kind(Search::new(Task::Blastn).run(&q, &s)), ErrorKind::InvalidSequence);
    assert_eq!(kind(search().run(&q, &[])), ErrorKind::InvalidSequence);
    assert!(search().run(&[], &s).unwrap().queries.is_empty());
    assert!("nonsense".parse::<Task>().is_err());

    let dir = TempDb::new("errors");
    assert_eq!(Database::open(dir.path(), Molecule::Protein).unwrap_err().kind(), ErrorKind::Database);
    assert_eq!(Database::open("", Molecule::Protein).unwrap_err().kind(), ErrorKind::Database);
    let build = |s: &[Sequence], index| Database::builder(dir.path(), Molecule::Protein).index_ids(index).build(s);
    assert!(build(&[], false).is_err());
    assert_eq!(build(&[Sequence::new("a b", "MKV")], false).unwrap_err().kind(), ErrorKind::InvalidSequence);
    let twice = build(&[Sequence::new("a", "MKV"), Sequence::new("a", "MKL")], true);
    assert_eq!(twice.unwrap_err().kind(), ErrorKind::Database);
    let absent = Database::builder(dir.0.join("no/such/dir/db"), Molecule::Nucleotide).build(&[Sequence::new("a", GENE)]);
    assert!(absent.is_ok() || matches!(absent.unwrap_err().kind(), ErrorKind::Database));
    drop(build(&s[..1], false).unwrap());
    let db = Database::open(dir.path(), Molecule::Protein).unwrap();
    assert!(Database::open(dir.path(), Molecule::Nucleotide).is_err());
    assert_eq!(kind(Search::new(Task::Tblastn).run(&q, &db)), ErrorKind::InvalidOption);
    assert_eq!(kind(search().option("seqidlist", "/no/such/file").run(&q, &db)), ErrorKind::Io);
    // the names of databases can't bring in others
    assert!(Database::open(format!("{0} {0}", dir.path().display()), Molecule::Protein).is_err());
}

/// Searches that end NCBI's programs with a crash
#[test]
fn errors_instead_of_crashes() {
    let n = "N".repeat(50);
    let q = [Sequence::new("n", n), Sequence::new("q", GENE)];
    let e = Search::new(Task::Blastn).gap_costs(0, 2).run(&q, &q[1..]).unwrap_err();
    assert!(e.to_string().contains("Gap existence and extension values 0 and 2 are not supported"), "{e}");
    let e = Search::new(Task::BlastpFast).matrix("IDENTITY").run(&proteins(), &proteins()).unwrap_err();
    assert!(e.to_string().contains("scoring matrix"), "{e}");
    let q: Vec<_> = (0..3).map(|i| Sequence::new(format!("q{i}"), minus(GENE))).collect();
    let r = Search::new(Task::Blastx).flag("use_sw_tback").option("sum_stats", false).run(&q, &proteins()).unwrap();
    assert_eq!(r.queries.len(), 3);
    let search = Search::new(Task::Blastp).flag("use_sw_tback").flag("ungapped").option("comp_based_stats", "F");
    assert_eq!(search.run(&proteins(), &proteins()).unwrap_err().kind(), ErrorKind::InvalidOption);
}

/// Whatever the files have, there is a result or an error
#[test]
fn damaged_databases() {
    let dir = TempDb::new("damaged");
    let db = Database::builder(dir.path(), Molecule::Protein).index_ids(true).build(&proteins()).unwrap();
    let q = [Sequence::new("q", PROTEIN)];
    let run = |db: Result<Database>| db.and_then(|db| Search::new(Task::Blastp).run(&q, &db));
    let good = run(Ok(db)).unwrap();
    assert_eq!(good.queries[0].hits.len(), 2);
    let files: Vec<_> = std::fs::read_dir(&dir.0).unwrap().map(|f| f.unwrap().path()).collect();
    assert!(files.len() > 5);
    let (mut errors, mut results) = (0, 0);
    for file in files {
        let bytes = std::fs::read(&file).unwrap();
        let mut damaged = vec![Vec::new(), bytes[..bytes.len() / 2].to_vec()];
        for i in 0..12 {
            let mut b = bytes.clone();
            let at = b.len() * i / 12;
            let end = b.len().min(at + 4);
            b[at..end].fill(0xff);
            damaged.push(b);
        }
        for b in damaged {
            // a new file, as the old one may still be mapped
            std::fs::remove_file(&file).unwrap();
            std::fs::write(&file, b).unwrap();
            match run(Database::open(dir.path(), Molecule::Protein)) {
                Ok(_) => results += 1,
                Err(e) => {
                    assert!(!e.to_string().is_empty());
                    errors += 1
                }
            }
        }
        std::fs::remove_file(&file).unwrap();
        std::fs::write(&file, bytes).unwrap();
    }
    assert!(errors > 10 && results > 10, "{errors} {results}");
    assert_eq!(run(Database::open(dir.path(), Molecule::Protein)).unwrap().queries[0].hits.len(), 2);
}

#[test]
fn warnings_are_returned() {
    let q = [Sequence::new("q", PROTEIN)];
    let r = Search::new(Task::Blastp).max_hits(1).run(&q, &q).unwrap();
    assert_eq!(r.warnings, ["Examining 5 or more matches is recommended"]);
}
