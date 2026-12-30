//! algo/blast/proteinkmer: KMERs and hashes, index files and searches.
//!
//! Needs the databases that `make_databases.sh` makes. Index files go to the working directory, so all is one test, in one thread.
use blast_oracle_cxx::*;
use blast_rs::algo::blast::api::blast_options::EAPILocality;
use blast_rs::algo::blast::api::blast_types::TQueryMessages;
use blast_rs::algo::blast::api::blastp_kmer_options::CBlastpKmerOptionsHandle;
use blast_rs::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use blast_rs::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use blast_rs::algo::blast::api::sseqloc::*;
use blast_rs::algo::blast::api::uniform_search::*;
use blast_rs::algo::blast::proteinkmer::blastkmer::CBlastKmer;
use blast_rs::algo::blast::proteinkmer::blastkmerindex::*;
use blast_rs::algo::blast::proteinkmer::blastkmeroptions::CBlastKmerOptions;
use blast_rs::algo::blast::proteinkmer::blastkmerutils::*;
use blast_rs::algo::blast::proteinkmer::kblastapi::CBlastKmerSearch;
use blast_rs::algo::blast::proteinkmer::mhfile::CMinHashFile;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::serial::CSerialObject;
use ncbi_toolkit::serial::objistrasnb::eFNP_Allow;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use std::collections::BTreeMap;
use std::ffi::CString;
use std::fmt::{Display, Write};
use std::rc::Rc;
use std::sync::Arc;

fn string(x: &[u8]) -> String {
    x.iter().map(|c| char::from(*c)).collect()
}

fn asn<T: CSerialObject>(x: &T) -> Vec<u8> {
    let mut os = CObjectOStreamAsn::new(eFNP_Allow);
    os.write(x).unwrap();
    os.into_bytes()
}

fn list<T: Display>(out: &mut String, v: impl IntoIterator<Item = T>) {
    v.into_iter().for_each(|i| write!(out, "{i} ").unwrap());
    *out += "\n";
}

fn messages(out: &mut String, m: &TQueryMessages) {
    *out += &(string(&m.get_query_id()) + ":\n");
    m.iter().for_each(|m| *out += &(string(&m.get_message(true)) + "\n"));
}

fn utils(out: &mut String, w: &[&str], seq: &Vec<u8>) {
    let w: Vec<i32> = w.iter().map(|x| x.parse().unwrap()).collect();
    let [kmer, alphabet, chunk, hashes, samples] = w[..5] else { unreachable!() };
    let bad = &w[5..];
    let mut ranges = vec![];
    write!(out, "{} ", blast_kmer_break_up_sequence(seq.len() as i32, &mut ranges, chunk)).unwrap();
    list(out, ranges.iter().map(|i| format!("{}-{}", i.get_from(), i.get_to())));
    for i in &ranges {
        list(out, blast_kmer_get_kmer_set(seq, false, i, kmer, alphabet));
        list(out, blast_kmer_get_kmer_set(seq, true, i, kmer, alphabet));
        list(out, blast_kmer_get_kmer_set2(seq, i, kmer, alphabet, bad));
    }
    let (mut count, mut plus) = (BTreeMap::new(), BTreeMap::new());
    for k in 0..2 {
        list(out, blast_kmer_get_kmer_set_stats(seq, kmer, &mut count, &mut plus, alphabet, k == 0));
        list(out, count.iter().chain(&plus).map(|(k, v)| format!("{}={v}", string(k))));
    }
    let (mut a, mut b) = (vec![0; hashes as usize], vec![0; hashes as usize]);
    get_random_numbers(&mut a, &mut b, hashes);
    list(out, &a);
    list(out, &b);
    let mut k = vec![];
    get_k_values(&mut k, 2, samples, hashes);
    k.iter().for_each(|i| list(out, i));
    for which in 0..3 {
        let (mut hash, mut lsh) = (vec![], vec![]);
        let found = if which < 2 { minhash_query(seq, &mut hash, hashes, &a, &b, which, kmer, alphabet, chunk) } else { minhash_query2(seq, &mut hash, kmer, hashes, alphabet, bad, chunk) };
        writeln!(out, "{}", found as i32).unwrap();
        hash.iter().for_each(|i| list(out, i));
        match which {
            0 => get_lsh_hashes(&hash, &mut lsh, hashes / 2, 2),
            1 => get_lsh_hashes2(&hash, &mut lsh, 2, samples, &k),
            _ => get_lsh_hashes5(&hash, &mut lsh, hashes, 2),
        }
        lsh.iter().for_each(|i| list(out, i));
        if hash.len() > 1 {
            writeln!(out, "{}", blast_kmer_get_distance(&hash[0], &hash[1])).unwrap();
        }
    }
}

fn file(out: &mut String, name: &str) -> Result<(), CException> {
    let f = CMinHashFile::new(&name.as_bytes().to_vec())?;
    writeln!(
        out,
        "{} {} {} {} {} {} {} {} {} {} {} {} {}",
        f.get_version(), f.get_num_seqs(), f.get_num_hashes(), f.get_seg_status(), f.get_kmer_size(), f.get_rows(), f.get_data_width(),
        f.get_alphabet(), f.get_lsh_size(), f.get_lsh_start(), f.get_lsh_match_end(), f.get_chunk_size(), f.get_num_signatures()
    )
    .unwrap();
    let mut bad = vec![];
    f.get_bad_mers(&mut bad);
    list(out, bad);
    unsafe {
        (0..2 * f.get_num_hashes() as usize).for_each(|i| write!(out, "{} ", *f.get_random_numbers().add(i)).unwrap());
        (0..if f.get_version() == 2 { 2 * f.get_seg_status() as usize } else { 0 }).for_each(|i| write!(out, "{} ", *f.get_k_values().add(i)).unwrap());
        *out += "\n";
        for i in 0..f.get_num_signatures() {
            let (mut oid, mut hits) = (0, vec![]);
            f.get_min_hits(i, &mut oid, &mut hits);
            write!(out, "{oid}: ").unwrap();
            list(out, hits);
            if f.get_data_width() == 4 {
                writeln!(out, "{}", *f.get_min_hits_ptr(i).add(1)).unwrap();
            }
        }
    }
    Ok(())
}

fn search(out: &mut String, w: &[&str], queries_set: &CBioseq_set) -> Result<(), CException> {
    let db = w[1].as_bytes().to_vec();
    let (thresh, min_hits, targets, threads, kind) = (w[2].parse().unwrap(), w[3].parse().unwrap(), w[4].parse().unwrap(), w[5].parse().unwrap(), w[6]);
    let (gi_list, negative) = (CSeqDBGiList::new(), CSeqDBNegativeList::new());
    for gi in &w[8..] {
        gi_list.add_gi(gi.parse().unwrap());
        negative.add_gi(gi.parse().unwrap());
    }
    let (gi_list, negative) = (Arc::new(gi_list), Arc::new(negative));
    let scope = CScope::new();
    scope.add_top_level_seq_entry(&Arc::new(CSeq_entry::e_Set(queries_set.clone())), CObjectManager::kPriority_Default)?;
    let mut queries = TSeqLocVector::new();
    for e in &queries_set.seq_set {
        let CSeq_entry::e_Seq(s) = e else { unreachable!() };
        queries.push(SSeqLoc::new(Arc::new(CSeq_loc::e_Whole(s.id[0].clone())), scope.clone()));
    }
    if w[0] == "S" {
        let mut opts = CBlastKmerOptions::new();
        opts.set_thresh(thresh);
        opts.set_min_hits(min_hits);
        opts.set_num_target_seqs(targets);
        let file = if w[7] == "-" { vec![] } else { w[7].as_bytes().to_vec() };
        let mut search = CBlastKmer::new(&queries, Arc::new(opts), Arc::new(CSeqDB::new(&db, ESeqType::eProtein, None, None)?), &file)?;
        search.set_number_of_threads(threads);
        match kind {
            "1" => search.set_gi_list_limit(gi_list),
            "2" => search.set_gi_list_limit_negative(negative),
            _ => {}
        }
        let results = search.run_searches()?;
        for i in 0..results.get_num_queries() {
            let q = results.at(i);
            let s = q.get_stats();
            let id = q.get_seq_id().unwrap();
            let same = results.by_id(id)?.is_some_and(|x| Rc::ptr_eq(x, q));
            writeln!(
                out,
                "query {} {} {} {} {} {} {} {}{} {}",
                string(&id.as_fasta_string()), s.hit_count, s.jd_count, s.jd_oid_count, s.oids_considered, s.total_matches, s.num_sequences, q.has_errors() as i32, q.has_warnings() as i32, same as i32
            )
            .unwrap();
            messages(out, &q.get_errors(1));
            q.get_scores().iter().for_each(|j| writeln!(out, "hit {:016x} {}", j.1.to_bits(), string(&j.0.as_fasta_string())).unwrap());
        }
    } else {
        let h = Arc::new(CBlastpKmerOptionsHandle::new(EAPILocality::eLocal)?);
        h.set_thresh(thresh);
        h.set_min_hits(min_hits);
        h.set_candidate_seqs(targets);
        let adapter = CLocalDbAdapter::from_database(&CSearchDatabase::new(&db, EMoleculeType::eBlastDbIsProtein));
        let mut search = CBlastKmerSearch::new(Some(Arc::new(CObjMgr_QueryFactory::new(&queries)?)), h.clone(), Rc::new(adapter));
        match kind {
            "1" => search.set_gi_list_limit(gi_list),
            "2" => search.set_gi_list_limit_negative(negative),
            _ => {}
        }
        let results = search.run()?;
        writeln!(out, "{} {} {} {}", results.size(), results.get_num_queries(), results.get_result_type() as i32, h.get_db_length()).unwrap();
        for q in results.iter() {
            writeln!(out, "query {}", string(&q.get_seq_id().unwrap().as_fasta_string())).unwrap();
            messages(out, &q.get_errors(1));
            if let Some(d) = q.get_ancillary_data() {
                writeln!(out, "{} {}", d.get_search_space(), d.get_length_adjustment()).unwrap();
            }
            if let Some(a) = q.get_seq_align() {
                *out += &string(&asn(&*a));
            }
        }
    }
    Ok(())
}

fn run(out: &mut String, spec: &str, seq: &Vec<u8>, queries: &CBioseq_set) -> Result<(), CException> {
    let w: Vec<&str> = spec.split(' ').collect();
    let db = |name: &str| CSeqDB::new(&name.as_bytes().to_vec(), ESeqType::eProtein, None, None).map(Arc::new);
    match w[0] {
        "U" => utils(out, &w[1..], seq),
        "F" => file(out, w[1])?,
        "B" => {
            let v: Vec<i32> = w[2..].iter().map(|x| x.parse().unwrap()).collect();
            let args = SBuildIndexArgs { kmer_size: v[0], num_hash_fct: v[1], samples: v[2], compress: v[3], alphabet: v[4], version: v[5], chunk_size: v[6] };
            CBlastKmerBuildIndex::new(db(w[1])?, &args).build(v[7])?;
        }
        "V" => {
            let mut msg = vec![];
            let status = blast_kmer_verify_index(&*db(w[1])?, &mut msg);
            writeln!(out, "{status} {}", string(&msg)).unwrap();
        }
        _ => search(out, &w, queries)?,
    }
    Ok(())
}

/// Milliseconds of the original and the port, by operation
static TIMES: std::sync::Mutex<BTreeMap<(char, &str), f64>> = std::sync::Mutex::new(BTreeMap::new());

fn timed<T>(spec: &str, side: &'static str, f: impl FnOnce() -> T) -> T {
    let start = std::time::Instant::now();
    let retval = f();
    *TIMES.lock().unwrap().entry((spec.chars().next().unwrap(), side)).or_insert(0.0) += start.elapsed().as_secs_f64() * 1000.0;
    retval
}

fn rust(spec: &str, seq: &Vec<u8>, queries: &CBioseq_set) -> String {
    let mut out = String::new();
    if let Err(e) = timed(spec, "rust", || run(&mut out, spec, seq, queries)) {
        writeln!(out, "throw {} {} {}", e.class, string(e.get_err_code_string().as_ref()), string(e.get_msg())).unwrap();
    }
    out
}

fn cxx(spec: &str, data: &[u8]) -> String {
    let c_spec = CString::new(spec).unwrap();
    string(&timed(spec, "cxx", || text(|n| unsafe { cxx_kmer(c_spec.as_ptr(), data.as_ptr(), data.len(), n) })))
}

/// Matches with the same score in order of their ids, and without ids where the limit of target sequences may leave out others with
/// this score.
fn normalize(text: &str, targets: usize) -> String {
    let mut out: Vec<String> = vec![];
    let mut hits: Vec<&str> = vec![];
    for l in text.lines().chain(["end"]) {
        if l.starts_with("hit ") {
            hits.push(l);
            continue;
        }
        hits.sort_by(|a, b| b[4..20].cmp(&a[4..20]).then(a.cmp(b)));
        let last = hits.last().map(|x| &x[4..20]).filter(|_| targets > 0 && hits.len() == targets);
        out.extend(hits.iter().map(|h| if last == Some(&h[4..20]) { h[..20].to_string() } else { h.to_string() }));
        hits.clear();
        out.push(l.to_string());
    }
    out.join("\n")
}

fn bioseq(i: usize, s: Vec<u8>) -> CSeq_entry {
    let mut b = CBioseq::default();
    b.id.push(CSeq_id::from_string(format!("lcl|q{i}").as_bytes(), CSeq_id::fParse_AnyRaw).unwrap());
    b.inst.repr = CSeq_inst::eRepr_raw;
    b.inst.mol = CSeq_inst::eMol_aa;
    b.inst.length = Some(s.len() as u32);
    b.inst.seq_data = Some(CSeq_data::e_Ncbieaa(CNCBIeaa(s)));
    CSeq_entry::e_Seq(b)
}

/// The Seq-aligns of each query in order of their text: more than 23 subjects with the same score can come in another order, and the
/// alignments with the same e-value and score then too.
fn sort_aligns(text: &str) -> String {
    text.split("query ")
        .map(|q| {
            let q = q.replace("\n  },", "\n  }");
            let mut parts: Vec<&str> = q.split("\n  {").collect();
            parts[1..].iter_mut().for_each(|p| *p = p.trim_end().trim_end_matches("\n}"));
            parts[1..].sort();
            parts.join("\n  {")
        })
        .collect::<Vec<_>>()
        .join("query ")
}

struct Counts {
    cases: usize,
    different: usize,
}

impl Counts {
    fn check(&mut self, what: &str, a: &str, b: &str) {
        self.cases += 1;
        if a != b {
            self.different += 1;
            if self.different <= 10 {
                let at = a.lines().zip(b.lines()).position(|(x, y)| x != y).unwrap_or(a.lines().count().min(b.lines().count()));
                println!("DIFFERENT {what}\n line {at}\n  C++  {:.300}\n  Rust {:.300}", a.lines().nth(at).unwrap_or("(end)"), b.lines().nth(at).unwrap_or("(end)"));
            }
        }
    }
}

#[test]
fn proteinkmer() {
    let cases: usize = std::env::var("CASES").map_or(400, |x| x.parse().unwrap());
    let dir = std::fs::canonicalize(concat!(env!("CARGO_MANIFEST_DIR"), "/../target/oracle_db/kmer")).unwrap();
    let dbs = ["kmer_a", "kmer_b", "kmer_c", "kmer_all"];
    let fasta: Vec<Vec<u8>> = ["kmer_a", "kmer_b", "kmer_c"]
        .iter()
        .flat_map(|d| {
            let t = std::fs::read_to_string(dir.join(format!("{d}.fa"))).unwrap();
            t.split('>').skip(1).map(|x| x.split_once('\n').unwrap().1.replace('\n', "").into_bytes()).collect::<Vec<_>>()
        })
        .collect();
    let mut r = Rng(std::env::var("SEED").map_or(77, |x| x.parse().unwrap()));
    let none = CBioseq_set::default();

    let mut c = Counts { cases: 0, different: 0 };
    for _ in 0..cases * 5 {
        let from = r.pick(&fasta);
        let mut s: Vec<u8> = from.iter().map(|x| if r.below(50) == 0 { r.below(28) as u8 } else { b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ".iter().position(|a| a == x).unwrap() as u8 }).collect();
        if r.below(4) == 0 {
            s.truncate(r.below(12));
        }
        let kmer = 4 + r.below(4);
        let mut spec = format!("U {kmer} {} {} {} {}", r.below(2), r.pick(&[150, 150, 60, 51, 50, 30, 400]), r.pick(&[32, 64, 128, 40]), r.below(40));
        for _ in 0..r.below(3) * 20 {
            // KMERs that are there
            let mut range = vec![];
            blast_kmer_break_up_sequence(s.len() as i32, &mut range, 150);
            let set: Vec<u32> = blast_kmer_get_kmer_set(&s, false, &range[0], kmer as i32, r.below(2) as i32).into_iter().collect();
            write!(spec, " {}", if set.is_empty() { 7 } else { *r.pick(&set) as i32 }).unwrap();
        }
        c.check(&spec, &cxx(&spec, &s), &rust(&spec, &s, &none));
    }
    println!("utilities: {} cases, {} different", c.cases, c.different);
    let mut different = c.different;

    // Each side has its own directory with the databases, where it writes its index.
    let work = std::env::temp_dir().join(format!("proteinkmer_{}", std::process::id()));
    let sides = ["cxx", "rust"].map(|x| work.join(x));
    for s in &sides {
        std::fs::create_dir_all(s).unwrap();
        for f in std::fs::read_dir(&dir).unwrap() {
            let f = f.unwrap();
            std::fs::copy(f.path(), s.join(f.file_name())).unwrap();
        }
    }
    // kmer size, hashes, samples, bytes, alphabet, version, chunk, threads
    let mut indices: Vec<String> = ["5 32 0 2 0 0 150 1", "5 32 30 2 1 3 150 3", "5 32 30 2 0 2 150 1", "4 64 0 4 1 1 150 2", "6 32 0 1 0 3 150 1", "5 128 17 0 1 2 100 1", "5 32 0 4 1 3 60 1", "4 40 8 1 0 2 400 1"].map(String::from).to_vec();
    for _ in 0..cases / 50 {
        indices.push(format!("{} {} {} {} {} {} {} {}", 4 + r.below(4), r.pick(&[32, 40, 64, 100, 128]), r.below(50), r.pick(&[0, 1, 2, 4]), r.below(2), r.below(4), r.pick(&[150, 150, 75, 60, 300, 1000]), 1 + r.below(4)));
    }
    let mut order = 0;
    let mut errors: BTreeMap<String, usize> = BTreeMap::new();
    let (mut files, mut searches, mut blasts) = (Counts { cases: 0, different: 0 }, Counts { cases: 0, different: 0 }, Counts { cases: 0, different: 0 });
    for (i, index) in indices.iter().enumerate() {
        let env = if i >= 8 && r.below(3) == 0 { *r.pick(&["NOBADMERS", "LOADBADMERS"]) } else { "" };
        if !env.is_empty() {
            unsafe { std::env::set_var(env, "1") };
        }
        for db in ["kmer_all", "kmer_x"] {
            let spec = format!("B {db} {index}");
            let [a, b] = [0, 1].map(|side| {
                std::env::set_current_dir(&sides[side]).unwrap();
                std::fs::write("badMers.in", " 139810 +69905\n70161\t-5 77 x 6").unwrap();
                if side == 0 { cxx(&spec, b"") } else { rust(&spec, &vec![], &none) }
            });
            files.check(&format!("{spec} {env}"), &a, &b);
        }
        if !env.is_empty() {
            unsafe { std::env::remove_var(env) };
        }
        for name in ["kmer_a", "kmer_b", "kmer_c", "kmer_x"] {
            for ext in ["pki", "pkd"] {
                let [a, b] = [0, 1].map(|side| std::fs::read(sides[side].join(format!("{name}.{ext}"))).unwrap());
                files.cases += 1;
                if a != b {
                    files.different += 1;
                    println!("DIFFERENT file {name}.{ext} of {index} {env}: {} and {} bytes, from {:?}", a.len(), b.len(), a.iter().zip(&b).position(|(x, y)| x != y));
                }
            }
            for spec in [format!("F {name}"), format!("V {name}")] {
                files.check(&format!("{spec} {index}"), &cxx(&spec, b""), &rust(&spec, &vec![], &none));
            }
        }
        for _ in 0..cases / indices.len() {
            let mut set = CBioseq_set::default();
            for q in 0..1 + r.below(5) {
                let from = r.pick(&fasta).clone();
                let max = if r.below(8) == 0 { 8 } else { 700 };
                let len = from.len().min(1 + r.below(max));
                let start = r.below(from.len() - len + 1);
                let change = *r.pick(&[0, 2, 5, 15]);
                let s = from[start..start + len].iter().map(|x| if r.below(100) < change { *r.pick(b"ACDEFGHIKLMNPQRSTVWY") } else { *x }).collect();
                set.seq_set.push(bioseq(q, s));
            }
            let data = asn(&set);
            let db = *r.pick(&dbs);
            let targets = *r.pick(&[1000, 1000, 500, 0, 5, 1]);
            // A list of GIs applies after the limit, and so to matches that are among the first only by the order of equal scores.
            let kind = if targets == 5 || targets == 1 { 0 } else { *r.pick(&[0, 0, 1, 2]) };
            let rare = if r.below(3) == 0 { "1.5" } else { "0.1" };
            let thresh = *r.pick(&["0.1", "0.1", "0.1", "0.02", "0.02", "0.3", "0.3", "0.9", "0.9", "1", rare]);
            let mut spec = format!("{db} {thresh} {} {targets} {} {kind} {}", r.pick(&[1, 1, 1, 0, 0, 2, 2, 3, 3, if targets == 5 { -1 } else { 1 }]), 1 + r.below(4), if r.below(8) == 0 { "kmer_b" } else { "-" });
            for _ in 0..if kind > 0 { r.below(300) } else { 0 } {
                write!(spec, " {}", *r.pick(&[1000, 5000]) + r.below(460)).unwrap();
            }
            let s = format!("S {spec}");
            searches.check(&format!("{s} with {index}"), &normalize(&cxx(&s, &data), targets), &normalize(&rust(&s, &vec![], &set), targets));
            // With few targets, equal scores decide which sequences blastp gets.
            if r.below(2) == 0 && targets != 5 && targets != 1 {
                let s = format!("K {spec}");
                if std::env::var("SHOW").is_ok() {
                    println!("{s} with {index}\n{:.1500}", cxx(&s, &data));
                }
                let [a, b] = [cxx(&s, &data), rust(&s, &vec![], &set)].map(|x| {
                    // subjects that can't be read: only the text differs
                    let cut = x.contains("CObject::ThrowNullPointerException") || x.contains("Cannot resolve");
                    if cut { x.lines().next().unwrap().to_string() } else { x }
                });
                if a.starts_with("throw") {
                    *errors.entry(format!("{} (list {kind})", a.lines().next().unwrap())).or_insert(0) += 1;
                }
                if a != b && sort_aligns(&a) == sort_aligns(&b) {
                    order += 1;
                    blasts.cases += 1;
                } else {
                    blasts.check(&format!("{s} with {index}"), &a, &b);
                }
            }
        }
        println!("{index} {env}: files {} cases, {} different; searches {}, {}; with blastp {}, {}", files.cases, files.different, searches.cases, searches.different, blasts.cases, blasts.different);
    }
    println!("errors with blastp: {errors:?}; {order} only in another order");
    std::env::set_current_dir(&dir).unwrap();
    std::fs::remove_dir_all(&work).unwrap();
    println!("milliseconds: {:.0?}", TIMES.lock().unwrap());
    different += files.different + searches.different + blasts.different;
    assert_eq!(different, 0);
}
