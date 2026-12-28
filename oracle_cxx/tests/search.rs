//! Whole searches with CLocalBlast: random queries, options, databases and subject sequences.
//!
//! Needs the databases that `make_databases.sh` makes.
use blast_oracle_cxx::*;
use blast_rs::algo::blast::api::blast_options::EAPILocality;
use blast_rs::algo::blast::api::blast_options_handle::*;
use blast_rs::algo::blast::api::local_blast::CLocalBlast;
use blast_rs::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use blast_rs::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use blast_rs::algo::blast::api::objmgrfree_query_data::CObjMgrFree_QueryFactory;
use blast_rs::algo::blast::api::query_data::IQueryFactory;
use blast_rs::algo::blast::api::sseqloc::*;
use blast_rs::algo::blast::api::uniform_search::*;
use blast_rs::algo::blast::core::blast_program::blast_subject_is_protein;
use blast_rs::algo::blast::core::blast_stat::Blast_KarlinBlk;
use blast_rs::corelib::ncbiexpt::CException;
use blast_rs::objects::*;
use blast_rs::objmgr::object_manager::CObjectManager;
use blast_rs::objmgr::scope::CScope;
use blast_rs::serial::CSerialObject;
use blast_rs::serial::objistrasnb::eFNP_Allow;
use blast_rs::serial::objostrasn::CObjectOStreamAsn;
use std::ffi::CString;
use std::fmt::Write;
use std::rc::Rc;
use std::sync::Arc;

mod common;

fn string(x: &[u8]) -> String {
    x.iter().map(|c| char::from(*c)).collect()
}

fn asn<T: CSerialObject>(x: &T) -> Vec<u8> {
    let mut os = CObjectOStreamAsn::new(eFNP_Allow);
    os.write(x).unwrap();
    os.into_bytes()
}

fn karlin(k: *const Blast_KarlinBlk) -> String {
    match unsafe { k.as_ref() } {
        Some(k) => [k.lambda, k.k, k.log_k, k.h].iter().map(|x| format!("{:016x} ", x.to_bits())).collect(),
        None => "null ".into(),
    }
}

fn regions(out: &mut String, m: &TMaskedQueryRegions) {
    for i in m.iter() {
        let iv = i.get_interval();
        write!(out, "{} {} {} {} {}; ", string(&iv.id.as_fasta_string()), iv.from, iv.to, iv.strand.map_or(-1, |s| s as i32), i.get_frame()).unwrap();
    }
    *out += "\n";
}

fn search(out: &mut String, spec: &str, queries_set: &CBioseq_set, subjects_set: &CBioseq_set) -> Result<(), CException> {
    let scope = CScope::new();
    for s in [queries_set, subjects_set] {
        if !s.seq_set.is_empty() {
            scope.add_top_level_seq_entry(&Arc::new(CSeq_entry::e_Set(s.clone())), CObjectManager::kPriority_Default);
        }
    }
    let mut h: Option<CBlastOptionsHandle> = None;
    let (mut queries, mut subjects, mut query_vector) = (TSeqLocVector::new(), TSeqLocVector::new(), CBlastQueryVector::new());
    let mut db = None;
    let (mut threads, mut kind, mut scan) = (1, 0, false);
    for l in spec.lines() {
        let a = &l[2..];
        let w: Vec<&str> = a.split(' ').collect();
        match l.as_bytes()[0] {
            b'T' => h = Some(CBlastOptionsFactory::create_task(a.as_bytes(), EAPILocality::eLocal)?),
            b'S' => common::set(h.as_ref().unwrap().set_options(), w[0], w[1])?,
            b'Q' => h.as_ref().unwrap().set_options().set_phi_pattern(Some(&CString::new(a).unwrap()), false)?,
            b'D' => {
                let prot = unsafe { blast_subject_is_protein(h.as_ref().unwrap().get_options().get_program_type()) } != 0;
                let mut d = CSearchDatabase::new(&w[0].as_bytes().to_vec(), if prot { EMoleculeType::eBlastDbIsProtein } else { EMoleculeType::eBlastDbIsNucleotide });
                let algo: i32 = w[1].parse().unwrap();
                if algo >= 0 {
                    d.set_filtering_algorithm(algo, w[2].parse().unwrap())?;
                }
                db = Some(d);
            }
            b'J' => scan = a != "0",
            b'N' => threads = a.parse().unwrap(),
            b'K' => kind = a.parse().unwrap(),
            c => {
                let v: Vec<i64> = w.iter().map(|x| x.parse().unwrap()).collect();
                let id = CSeq_id::from_string(format!("lcl|{}{}", c as char, v[0]).as_bytes(), CSeq_id::fParse_AnyRaw)?;
                let loc = Arc::new(if v[2] < 0 {
                    CSeq_loc::e_Whole(id)
                } else {
                    CSeq_loc::e_Int(CSeq_interval { from: v[2] as u32, to: v[3] as u32, strand: (v[1] >= 0).then_some(v[1] as ENa_strand), id, ..Default::default() })
                });
                match (c, kind) {
                    (b's', _) => subjects.push(SSeqLoc::new(loc, scope.clone())),
                    (_, 1) => query_vector.add_query(Arc::new(CBlastSearchQuery::new(loc, scope.clone())?)),
                    _ => queries.push(SSeqLoc::new(loc, scope.clone())),
                }
            }
        }
    }
    let h = h.unwrap();
    h.validate()?;
    let qf: Arc<dyn IQueryFactory> = match kind {
        0 => Arc::new(CObjMgr_QueryFactory::new(&queries)?),
        1 => Arc::new(CObjMgr_QueryFactory::from_query_vector(Arc::new(query_vector))?),
        _ => Arc::new(CObjMgrFree_QueryFactory::from_set(Arc::new(queries_set.clone()))),
    };
    let mut blast = match &db {
        Some(db) => CLocalBlast::from_database(qf, &h, db)?,
        None => {
            let sf = Arc::new(CObjMgr_QueryFactory::new(&subjects)?);
            let copy = Arc::new(h);
            let adapter = CLocalDbAdapter::from_subjects(Some(sf), Some(copy.clone()), scan)?;
            CLocalBlast::from_adapter(qf, &copy, Rc::new(adapter))?
        }
    };
    blast.set_number_of_threads(threads);
    let results = blast.run()?;
    write!(out, "{} {} ", results.size(), results.get_num_queries()).unwrap();
    if threads == 1 {
        write!(out, "{}", blast.get_num_extensions()).unwrap();
    }
    *out += "\n";
    for it in blast.get_search_messages().iter() {
        *out += &(string(&it.get_query_id()) + ": ");
        it.iter().for_each(|m| *out += &(string(&m.get_message(true)) + "\n"));
    }
    for r in results.iter() {
        writeln!(out, "query {}", r.get_seq_id().map_or("none".into(), |id| string(&id.as_fasta_string()))).unwrap();
        r.get_errors(1).iter().for_each(|m| *out += &(string(&m.get_message(true)) + "\n"));
        regions(out, &r.get_masked_query_regions());
        r.get_subject_masks().iter().for_each(|m| regions(out, m));
        if let Some(d) = r.get_ancillary_data() {
            for k in [d.get_ungapped_karlin_blk(), d.get_gapped_karlin_blk(), d.get_psi_ungapped_karlin_blk(), d.get_psi_gapped_karlin_blk()] {
                *out += &karlin(k);
            }
            *out += &unsafe { d.get_gumbel_blk().as_ref() }.map_or("null ".into(), |g| format!("{:016x} ", g.lambda.to_bits()));
            writeln!(out, "{} {}", d.get_search_space(), d.get_length_adjustment()).unwrap();
        }
        if let Some(a) = r.get_seq_align() {
            *out += &string(&asn(&*a));
        }
    }
    Ok(())
}

const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
const CODONS: &[u8] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
const BASES: &[u8] = b"TCAG";

fn translate(s: &[u8]) -> Vec<u8> {
    s.chunks_exact(3).map(|c| c.iter().try_fold(0, |n, b| BASES.iter().position(|x| x == b).map(|i| n * 4 + i)).map_or(b'X', |i| CODONS[i])).collect()
}

fn untranslate(r: &mut Rng, s: &[u8]) -> Vec<u8> {
    let mut out = vec![];
    for a in s {
        let fitting: Vec<usize> = (0..64).filter(|i| CODONS[*i] == *a).collect();
        let c = if fitting.is_empty() { r.below(64) } else { *r.pick(&fitting) };
        out.extend([BASES[c / 16], BASES[c / 4 % 4], BASES[c % 4]]);
    }
    out
}

fn reverse(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|b| b"TGCAN"[b"ACGTN".iter().position(|x| x == b).unwrap_or(4)]).collect()
}

/// A related sequence of a part of `s`, which is a protein or not, as protein or not
fn relative(r: &mut Rng, s: &[u8], prot: bool, want_prot: bool, max: usize) -> Vec<u8> {
    let letters = if prot { AA } else { b"ACGT" };
    let len = s.len().min(12 + r.below(max));
    let from = r.below(s.len() - len + 1);
    let (change, gap) = (r.below(if prot { 40 } else { 14 }), r.below(4));
    let mut out = vec![];
    for c in &s[from..from + len] {
        if r.below(100) < gap {
            if r.below(2) == 0 {
                continue;
            }
            let n = 1 + r.below(6);
            out.extend(r.string(letters, n));
        }
        out.push(if r.below(100) < change { *r.pick(letters) } else { *c });
    }
    let n = [0, r.below(50), r.below(300)][r.below(3)];
    let start = r.string(letters, n);
    let n = [0, r.below(50), r.below(300)][r.below(3)];
    let end = r.string(letters, n);
    let mut out = [start, out, end].concat();
    if !prot && r.below(2) == 0 {
        out = reverse(&out);
    }
    match (prot, want_prot) {
        (true, false) => {
            out = untranslate(r, &out);
            if r.below(2) == 0 {
                out = reverse(&out);
            }
        }
        (false, true) => {
            out = translate(&out);
            out.iter_mut().filter(|c| **c == b'*').for_each(|c| *c = b'L');
        }
        _ => {}
    }
    match r.below(12) {
        0 if !out.is_empty() => {
            let at = r.below(out.len());
            let to = out.len().min(at + 1 + r.below(30));
            out[at..to].fill(if want_prot { b'X' } else { b'N' });
        }
        1 if !out.is_empty() => {
            let at = r.below(out.len());
            let to = out.len().min(at + 20 + r.below(60));
            out[at..to].fill(if want_prot { b'S' } else { b'A' });
        }
        2 if r.below(4) == 0 => out.fill(if want_prot { b'X' } else { b'N' }),
        3 if r.below(4) == 0 => out.truncate(1 + r.below(12)),
        _ => {}
    }
    if out.is_empty() { vec![letters[0]] } else { out }
}

fn entry(name: String, prot: bool, s: Vec<u8>) -> CSeq_entry {
    let mut b = CBioseq::default();
    b.id.push(CSeq_id::from_string(format!("lcl|{name}").as_bytes(), CSeq_id::fParse_AnyRaw).unwrap());
    // For a translated Bioseq without a genetic code the original follows a null pointer.
    b.descr = Some(CSeq_descr(vec![CSeqdesc::e_Title(b"a title".to_vec()), CSeqdesc::e_Source(CBioSource::default())]));
    b.inst.repr = CSeq_inst::eRepr_raw;
    b.inst.mol = if prot { CSeq_inst::eMol_aa } else { CSeq_inst::eMol_dna };
    b.inst.length = Some(s.len() as u32);
    b.inst.seq_data = Some(if prot { CSeq_data::e_Ncbieaa(CNCBIeaa(s)) } else { CSeq_data::e_Iupacna(CIUPACna(s)) });
    CSeq_entry::e_Seq(b)
}

fn fasta(name: &str) -> Vec<Vec<u8>> {
    let text = std::fs::read_to_string(name).unwrap();
    text.split('>').skip(1).map(|x| x.split_once('\n').unwrap().1.replace('\n', "").into_bytes()).filter(|s| s.len() > 30).collect()
}

/// (task, protein query, protein subjects, how often)
const TASKS: &[(&str, bool, bool, usize)] = &[
    ("blastn", false, false, 4), ("blastn-short", false, false, 1), ("megablast", false, false, 4), ("dc-megablast", false, false, 2), ("rmblastn", false, false, 1),
    ("vecscreen", false, false, 1), ("blastp", true, true, 5), ("blastp-short", true, true, 1), ("blastp-fast", true, true, 1), ("blastx", false, true, 4),
    ("blastx-fast", false, true, 1), ("tblastn", true, false, 4), ("tblastn-fast", true, false, 1), ("tblastx", false, false, 3), ("phiblastp", true, true, 2),
];

fn options(r: &mut Rng, task: &str, translated: bool, nucl: bool) -> String {
    let mut s = String::new();
    let mut set = |name: &str, v: &str| write!(s, "S {name} {v}\n").unwrap();
    let mut one_in = |n: usize, name: &str, v: &[&str]| {
        if r.below(n) == 0 {
            set(name, r.pick(v));
        }
    };
    one_in(2, "EvalueThreshold", &["10", "0.1", "100", "1e-6", "1000"]);
    one_in(4, "HitlistSize", &["1", "5", "50", "500"]);
    one_in(8, "CullingLimit", &["1", "3"]);
    one_in(8, "MaxHspsPerSubject", &["1", "3"]);
    one_in(10, "PercentIdentity", &["50", "70", "95"]);
    one_in(10, "QueryCovHspPerc", &["20", "80"]);
    one_in(12, "EffectiveSearchSpace", &["1000000", "123456789012"]);
    one_in(12, "DbLength", &["5000", "99999999999"]);
    one_in(12, "DbSeqNum", &["10"]);
    if task != "phiblastp" {
        one_in(8, "GappedMode", &["0"]);
    }
    one_in(6, "WindowSize", &["0", "40", "15"]);
    one_in(6, "XDropoff", &["7", "20"]);
    one_in(6, "GapXDropoff", &["15", "30"]);
    one_in(6, "GapXDropoffFinal", &["25", "100"]);
    one_in(12, "SumStatisticsMode", &["0", "1"]);
    one_in(12, "MinDiagSeparation", &["0", "6", "50"]);
    one_in(4, "MaskAtHash", &["0", "1"]);
    one_in(12, "LowScorePerc", &["0", "0.15"]);
    if nucl {
        one_in(3, "StrandOption", &["1", "2", "3"]);
        match task {
            "megablast" => one_in(3, "WordSize", &["12", "16", "20", "24", "64"]),
            "dc-megablast" => {
                one_in(3, "WordSize", &["11", "12"]);
                one_in(3, "MBTemplateLength", &["16", "18", "21"]);
                one_in(3, "MBTemplateType", &["0", "1", "2"]);
            }
            _ => one_in(3, "WordSize", &["4", "7", "9", "11", "15"]),
        }
        one_in(10, "OffDiagonalRange", &["0", "5"]);
        one_in(10, "LookupTableStride", &["1", "3"]);
    } else {
        if translated {
            one_in(3, "StrandOption", &["1", "2", "3"]);
            one_in(6, "QueryGeneticCode", &["2", "11"]);
            one_in(6, "DbGeneticCode", &["2", "11"]);
            if task != "tblastx" {
                one_in(6, "LongestIntronLength", &["0", "100", "2000"]);
            }
        }
        if task != "tblastx" && task != "phiblastp" {
            one_in(3, "CompositionBasedStats", &["0", "1", "2", "3"]);
        }
        one_in(3, "SegFiltering", &["0", "1"]);
        one_in(6, "SegFilteringWindow", &["20"]);
        one_in(6, "WordSize", &["2", "3", "4", "5", "6"]);
        one_in(6, "WordThreshold", &["9", "13", "21"]);
    }
    if nucl && r.below(4) == 0 {
        let v = r.pick(&["1 -2 5 2", "2 -3 5 2", "1 -1 3 2", "1 -3 2 2", "1 -2 0 0", "4 -5 12 8", "2 -7 2 4", "1 -4 9 9"]);
        for (name, x) in ["MatchReward", "MismatchPenalty", "GapOpeningCost", "GapExtensionCost"].iter().zip(v.split(' ')) {
            set(name, x);
        }
    }
    if !nucl && r.below(4) == 0 {
        let v = r.pick(&["BLOSUM62 9 2", "BLOSUM45 14 2", "BLOSUM80 10 1", "PAM30 9 1", "PAM70 10 1", "BLOSUM50 13 2", "BLOSUM90 10 1", "BLOSUM62 11 1", "BLOSUM62 6 2", "BLOSUM80 13 2", "PAM250 14 2", "BLOSUM62 3 3", "IDENTITY 15 2"]);
        for (name, x) in ["MatrixName", "GapOpeningCost", "GapExtensionCost"].iter().zip(v.split(' ')) {
            set(name, x);
        }
    }
    if s.contains("IDENTITY") {
        s += "S CompositionBasedStats 0\n";
        if task.ends_with("-fast") || s.contains("WordSize 5") || s.contains("WordSize 6") || task == "tblastn" {
            // crashes in the original
            s += "S MatrixName BLOSUM62\nS GapOpeningCost 11\nS GapExtensionCost 1\n";
        }
    }
    if s.contains("GappedMode") && !nucl && r.below(30) > 0 {
        s += "S CompositionBasedStats 0\n";
    }
    if s.contains("WordSize 5") || s.contains("WordSize 6") {
        // as the programs do; with a low threshold the tables get too large
        s += "S WordThreshold 21\n";
    }
    if s.contains("WindowSize 0") && task == "tblastx" {
        // crashes in the original
        s += "S WindowSize 40\n";
    }
    if !s.contains("CullingLimit") && r.below(8) == 0 {
        s += "S BestHitOverhang 0.1\nS BestHitScoreEdge 0.1\n";
    }
    if matches!(task, "blastp" | "blastp-fast") && !s.contains("GappedMode") && !["IDENTITY", "Evalue", "LowScore", "Word"].iter().any(|x| s.contains(x)) && r.below(8) == 0 {
        s += "S SmithWatermanMode 1\n";
    }
    s
}

/// A pattern that part of `s` has
fn pattern(r: &mut Rng, s: &[u8]) -> String {
    let at = r.below(s.len().saturating_sub(12).max(1));
    let mut p = String::new();
    for (i, c) in s[at..].iter().take(4 + r.below(6)).enumerate() {
        if i > 0 {
            p.push('-');
        }
        match r.below(5) {
            0 => p += "x",
            1 => write!(p, "[{}{}]", *c as char, *r.pick(AA) as char).unwrap(),
            _ => p.push(*c as char),
        }
    }
    p
}

struct SCase {
    spec: String,
    queries: CBioseq_set,
    subjects: CBioseq_set,
}

fn case(r: &mut Rng, prots: &[Vec<u8>], nucls: &[Vec<u8>], only: Option<&str>) -> SCase {
    let all: Vec<_> = TASKS.iter().filter(|t| only.is_none_or(|o| o == t.0)).flat_map(|t| std::iter::repeat_n(t, t.3)).collect();
    let (task, qprot, sprot, _) = **r.pick(&all);
    let nucl = !qprot && !sprot && task != "tblastx";
    let mut c = SCase { spec: format!("T {task}\n"), queries: CBioseq_set::default(), subjects: CBioseq_set::default() };
    c.spec += &options(r, task, qprot != sprot || task == "tblastx", nucl);
    let kind = r.below(3);
    if nucl && kind != 2 {
        c.spec += "S DustFiltering 0\n";
    }
    writeln!(c.spec, "K {kind}").unwrap();
    let pool = if sprot { prots } else { nucls };
    let use_db = r.below(5) < 2;
    let ancestors: Vec<&Vec<u8>> = (0..1 + r.below(3)).map(|_| r.pick(pool)).collect();
    if use_db {
        // The programs don't use threads for subject sequences. With a culling limit or best hits the original's results
        // depend on which thread is first.
        if r.below(3) == 0 && !c.spec.contains("CullingLimit") && !c.spec.contains("BestHit") {
            writeln!(c.spec, "N {}", 2 + r.below(3)).unwrap();
        }
        let name = match r.below(11) {
            0..5 => ["na5", "pa5"][sprot as usize],
            5 => ["na4", "pa4"][sprot as usize],
            6 => ["nal5_both", "pal5_both"][sprot as usize],
            7 => ["nal5_gi", "pal5_gi"][sprot as usize],
            8 => ["nal5_num", "pal5_num"][sprot as usize],
            9 => ["nm5", "pm5"][sprot as usize],
            _ => ["nax", "pax"][sprot as usize],
        };
        // Hard masks (2) that reach the end of a sequence make the original loop for ever.
        let hard = name.ends_with("m5") && r.below(3) > 0;
        let algo = if hard { 100 } else if r.below(4) == 0 && name.ends_with(['4', '5']) { *r.pick(&[100, 101, 100, 101, 100, 101, 7]) } else { -1 };
        writeln!(c.spec, "D {name} {algo} {}", 1 + hard as i32).unwrap();
    } else {
        writeln!(c.spec, "J {}", r.below(2)).unwrap();
    }
    let mut add = |r: &mut Rng, what: char, prot: bool, n: usize, max: usize| {
        let mut entries = vec![];
        for i in 0..n {
            let from = *r.pick(&ancestors);
            let mut s = relative(r, from, sprot, prot, max);
            if r.below(10) == 0 {
                s = r.string(if prot { AA } else { b"ACGT" }, 1 + s.len());
            }
            let len = s.len();
            let (a, b) = (r.below(len), r.below(len));
            let strand = if prot { -1 } else { *r.pick(&[-1, 1, 2, 3]) };
            let (from, to) = match r.below(4) {
                0 => (a.min(b) as i64, a.max(b)),
                1 => (0, len - 1),
                _ => (-1, 0),
            };
            writeln!(c.spec, "{what} {i} {strand} {from} {to}").unwrap();
            entries.push(entry(format!("{what}{i}"), prot, s));
        }
        entries
    };
    let n = 1 + if task == "phiblastp" { 0 } else { [0, r.below(3), r.below(12)][r.below(3)] };
    let queries = add(r, 'q', qprot, n, 400);
    let n = if use_db { 0 } else { 1 + r.below(5) };
    let subjects = add(r, 's', sprot, n, 800);
    if task == "phiblastp" {
        let CSeq_entry::e_Seq(b) = &queries[0] else { unreachable!() };
        let Some(CSeq_data::e_Ncbieaa(s)) = &b.inst.seq_data else { unreachable!() };
        // of the part that is searched
        let q: Vec<i64> = c.spec.lines().find(|l| l.starts_with('q')).unwrap()[2..].split(' ').map(|x| x.parse().unwrap()).collect();
        let part = if q[2] < 0 { &s.0[..] } else { &s.0[q[2] as usize..=q[3] as usize] };
        writeln!(c.spec, "Q {}", pattern(r, part)).unwrap();
    }
    c.queries.seq_set = queries;
    c.subjects.seq_set = subjects;
    c
}

fn number_of_cases() -> usize {
    std::env::var("CASES").map_or(300, |x| x.parse().unwrap())
}

/// Returns the number of alignments, or none for an exception.
fn check(c: &SCase) -> Option<usize> {
    if std::env::var("SHOW").is_ok() {
        eprintln!("{}", c.spec);
    }
    let (q, s) = (asn(&c.queries), asn(&c.subjects));
    let spec = CString::new(c.spec.clone()).unwrap();
    // SIDE=ncbi or SIDE=rust runs only one, to find out where a crash comes from; SIDE=print writes both results to OUT.
    let side = std::env::var("SIDE").unwrap_or_default();
    if side == "rust" {
        let _ = search(&mut String::new(), &c.spec, &c.queries, &c.subjects);
        return None;
    }
    if side == "print" {
        // the sequences and both results as files
        for (name, set) in [(".q.fa", &c.queries), (".s.fa", &c.subjects)] {
            let mut fasta = String::new();
            for (i, e) in set.seq_set.iter().enumerate() {
                let CSeq_entry::e_Seq(b) = e else { unreachable!() };
                if let Some(CSeq_data::e_Ncbieaa(CNCBIeaa(x)) | CSeq_data::e_Iupacna(CIUPACna(x))) = &b.inst.seq_data {
                    writeln!(fasta, ">s{i}\n{}", string(x)).unwrap();
                }
            }
            std::fs::write(std::env::var("OUT").unwrap() + name, fasta).unwrap();
        }
        let mut got = String::new();
        let _ = search(&mut got, &c.spec, &c.queries, &c.subjects);
        std::fs::write(std::env::var("OUT").unwrap() + ".rust", got).unwrap();
        let want = text(|n| unsafe { cxx_search(spec.as_ptr(), q.as_ptr(), q.len(), s.as_ptr(), s.len(), n) });
        std::fs::write(std::env::var("OUT").unwrap() + ".ncbi", want).unwrap();
        return None;
    }
    let want = string(&text(|n| unsafe { cxx_search(spec.as_ptr(), q.as_ptr(), q.len(), s.as_ptr(), s.len(), n) }));
    if side == "ncbi" {
        return None;
    }
    let mut got = String::new();
    if let Err(e) = search(&mut got, &c.spec, &c.queries, &c.subjects) {
        writeln!(got, "throw {} {} {}", string(e.class.as_bytes()), e.get_err_code_string(), string(e.get_msg())).unwrap();
    }
    assert!(got == want, "{}\n{}{}\nrust: {got}\nncbi: {want}", c.spec, string(&q), string(&s));
    if std::env::var("SHOW").is_ok() {
        eprintln!("result {}", got.lines().find(|l| l.starts_with("throw")).unwrap_or(if got.contains("type partial") { "alignments" } else { "no alignments" }));
    }
    if got.contains("throw ") { None } else { Some(got.matches("type partial").count()) }
}

#[test]
fn searches() {
    let d = format!("{}/../target/oracle_db/search", env!("CARGO_MANIFEST_DIR"));
    assert!(std::path::Path::new(&d).join("pa.fa").exists(), "run oracle_cxx/make_databases.sh");
    std::env::set_current_dir(&d).unwrap();
    let (prots, nucls) = (fasta("pa.fa"), fasta("na.fa"));
    let only = std::env::var("TASK").ok();
    // searches with alignments, without, exceptions, alignments
    let seen = std::sync::Mutex::new([0; 4]);
    in_parallel(|mut r| {
        // CASE=n runs only the nth.
        let number = |name| std::env::var(name).ok().map(|x| x.parse::<usize>().unwrap());
        for i in 0..number_of_cases() {
            let c = case(&mut r, &prots, &nucls, only.as_deref());
            if number("CASE").is_some_and(|n| n != i) {
                continue;
            }
            if std::env::var("SHOW").is_ok() {
                eprintln!("case {i}");
            }
            let n = check(&c);
            let mut seen = seen.lock().unwrap();
            seen[match n { Some(1..) => 0, Some(0) => 1, None => 2 }] += 1;
            seen[3] += n.unwrap_or(0);
        }
    });
    let n = seen.into_inner().unwrap();
    eprintln!("{} searches with {} alignments, {} without, {} exceptions", n[0], n[3], n[1], n[2]);
    assert!(number_of_cases() < 100 || std::env::var("SIDE").is_ok() || n[0] > n[1] + n[2]);
}

/// `SPEC=file QUERY=fasta SUBJECT=fasta` runs one search. The sequences get the names q0, q1, s0, s1.
#[test]
fn one() {
    let Ok(spec) = std::env::var("SPEC") else {
        return;
    };
    let mut c = SCase { spec: std::fs::read_to_string(spec).unwrap(), queries: CBioseq_set::default(), subjects: CBioseq_set::default() };
    for (name, what, set) in [("QUERY", 'q', &mut c.queries), ("SUBJECT", 's', &mut c.subjects)] {
        if let Ok(f) = std::env::var(name) {
            let text = std::fs::read_to_string(f).unwrap();
            for (i, x) in text.split('>').skip(1).enumerate() {
                let s = x.split_once('\n').unwrap().1.replace('\n', "").into_bytes();
                let prot = s.iter().any(|b| !b"ACGTN".contains(b));
                set.seq_set.push(entry(format!("{what}{i}"), prot, s));
                writeln!(c.spec, "{what} {i} -1 -1 0").unwrap();
            }
        }
    }
    std::env::set_current_dir(format!("{}/../target/oracle_db/search", env!("CARGO_MANIFEST_DIR"))).unwrap();
    check(&c);
}
