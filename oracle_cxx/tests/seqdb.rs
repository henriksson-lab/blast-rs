//! Everything CSeqDB tells about databases with several volumes, taxonomy ids, masks and all
//! kinds of alias file, compared with the original.
//! Needs the databases that `make_databases.sh` makes.
use blast_oracle_cxx::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::{ncbithr::CThread, string};
use ncbi_toolkit::objects::seqloc::CSeq_id;
use ncbi_toolkit::objtools::blast::seqdb_reader::{seqdb::*, seqdbblob::*, seqdbcommon::*};
use ncbi_toolkit::serial::{objistrasnb::eFNP_Replace, objostrasnb::CObjectOStreamAsnBinary};
use std::collections::{BTreeMap, BTreeSet};
use std::ffi::{CString, c_void};
use std::fmt::Display;
use std::sync::{Arc, RwLock, atomic::{AtomicUsize, Ordering::Relaxed}};

unsafe extern "C" {
    fn free(p: *mut c_void);
}

struct Out(Vec<u8>);

impl Out {
    fn put(&mut self, v: impl Display) {
        self.0.extend(format!("{v} ").bytes());
    }
    fn items<T: Display>(&mut self, v: impl IntoIterator<Item = T>) {
        v.into_iter().for_each(|i| self.put(i));
    }
    fn strings<'a>(&mut self, v: impl IntoIterator<Item = &'a string>) {
        v.into_iter().for_each(|i| self.0.extend([i, &b" "[..]].concat()));
    }
    fn map(&mut self, m: &BTreeMap<string, string>) {
        m.iter().for_each(|(k, v)| self.0.extend([k, &b"="[..], v, b"; "].concat()));
    }
    fn bytes(&mut self, v: &[u8]) {
        v.iter().for_each(|c| self.0.extend([b"0123456789ABCDEF"[(c >> 4) as usize], b"0123456789ABCDEF"[(c & 15) as usize]]));
    }
    fn ranges(&mut self, r: &TSequenceRanges) {
        (0..r.size()).for_each(|i| self.put(format!("{}-{}", r.at(i).first, r.at(i).second)));
    }
    fn step(&mut self, what: &str, f: impl FnOnce(&mut Self) -> Result<(), CException>) {
        self.0.extend(format!("{what}: ").bytes());
        if let Err(e) = f(self) {
            self.0.extend([b"error ", &e.get_msg()[..]].concat());
        }
        self.0.push(b'\n');
    }
}

macro_rules! hex {
    ($o:expr, $x:expr) => {{
        let mut b = CObjectOStreamAsnBinary::new(eFNP_Replace);
        b.write($x).unwrap();
        b.into_bytes().iter().for_each(|c| $o.put(format!("{c:X}")));
    }};
}

unsafe fn describe_oid(o: &mut Out, db: &CSeqDB, oid: i32, algos: &[i32]) {
    let nucl = db.get_sequence_type().unwrap() == ESeqType::eNucleotide;
    o.0.extend(format!("oid {oid}\n").bytes());
    o.step("length", |o| Ok(o.items([db.get_seq_length(oid)?, db.get_seq_length_approx(oid)?])));
    let mut last = None;
    o.step("ids", |o| {
        for id in db.get_seq_ids(oid)? {
            o.strings([&id.as_fasta_string()]);
            last = Some(id);
        }
        Ok(())
    });
    o.step("gi", |o| Ok(o.put(db.get_seq_gi(oid)?)));
    let mut gis = Vec::new();
    o.step("gis", |o| Ok({ db.get_gis(oid, &mut gis, false)?; o.items(&gis) }));
    o.step("oid to gi", |o| Ok({ let mut gi = -3; o.put(db.oid_to_gi(oid, &mut gi)?); o.put(gi) }));
    o.step("pig", |o| Ok({ let mut pig = -3; o.put(db.oid_to_pig(oid, &mut pig)?); o.put(pig) }));
    o.step("tax ids", |o| Ok({ let mut v = Vec::new(); db.get_tax_ids(oid, &mut v, false)?; o.items(v) }));
    o.step("tax ids by gi", |o| Ok({ let mut v = BTreeMap::new(); db.get_tax_ids_map(oid, &mut v, false)?; v.iter().for_each(|i| o.put(format!("{}={}", i.0, i.1))) }));
    o.step("leaf tax ids", |o| Ok({ let mut v = Vec::new(); db.get_leaf_tax_ids(oid, &mut v, false)?; o.items(v) }));
    o.step("leaf tax ids by gi", |o| {
        let mut v = BTreeMap::new();
        db.get_leaf_tax_ids_map(oid, &mut v, false)?;
        Ok(v.iter().for_each(|i| { o.put(format!("{}=", i.0)); o.0.pop(); o.items(i.1) }))
    });
    o.step("all tax ids", |o| Ok({ let mut v = BTreeSet::new(); db.get_all_tax_ids(oid, &mut v)?; o.items(v) }));
    o.step("header", |o| Ok(if let Some(h) = db.get_hdr(oid)? { hex!(o, &*h) }));
    o.step("bioseq", |o| Ok(if let Some(h) = db.get_bioseq(oid, 0, None)? { hex!(o, &h) }));
    if let Some(last) = &last {
        o.step("bioseq for id", |o| Ok(if let Some(h) = db.get_bioseq_no_data(oid, 0, Some(last))? { hex!(o, &h) }));
        if let CSeq_id::e_Gi(gi) = last {
            o.step("bioseq for gi", |o| Ok(if let Some(h) = db.get_bioseq_no_data(oid, *gi, None)? { hex!(o, &h) }));
        }
    }
    let slice = |p: *const u8, n: i32| unsafe { if p.is_null() { &[][..] } else { std::slice::from_raw_parts(p, n as usize) } };
    o.step("sequence", |o| {
        let mut p = std::ptr::null();
        let n = db.get_sequence(oid, &mut p)?;
        o.put(n);
        o.bytes(slice(p, if nucl { (n + 3) / 4 } else { n }));
        Ok(db.ret_sequence(&mut p))
    });
    o.step("raw", |o| {
        let (mut p, mut n, mut a) = (std::ptr::null(), 0, 0);
        db.get_raw_seq_and_ambig(oid, Some(&mut p), Some(&mut n), Some(&mut a))?;
        o.items([n, a]);
        o.bytes(slice(p, n + a));
        Ok(db.ret_sequence(&mut p))
    });
    for code in [kSeqDBNuclNcbiNA8, kSeqDBNuclBlastNA8] {
        o.step("residues", |o| {
            let mut p = std::ptr::null();
            let n = db.get_ambig_seq(oid, &mut p, code)?;
            o.put(n);
            o.bytes(slice(p, n));
            Ok(db.ret_ambig_seq(&mut p))
        });
        o.step("part", |o| {
            let mut p = std::ptr::null();
            let n = db.get_ambig_seq_range(oid, &mut p, code, 3, 5 + oid % 40)?;
            o.put(n);
            o.bytes(slice(p, n));
            Ok(db.ret_ambig_seq(&mut p))
        });
    }
    o.step("data", |o| Ok(hex!(o, &db.get_seq_data(oid, 2, 5)?)));
    for algo in algos {
        let mut r = TSequenceRanges::new();
        o.step("mask", |o| Ok({ db.get_mask_data(oid, *algo, &mut r)?; o.ranges(&r) }));
        o.step("masked", |o| {
            let mut p = std::ptr::null_mut();
            let n = db.get_ambig_seq_alloc(oid, &mut p, kSeqDBNuclBlastNA8, eMalloc, Some(&mut r))?;
            o.items([n as usize, r.size()]);
            o.bytes(slice(p, n));
            Ok(free(p as *mut c_void))
        });
        o.step("partial", |o| {
            let (mut parts, mut masks) = (TSequenceRanges::new(), TSequenceRanges::new());
            db.get_mask_data(oid, *algo, &mut masks)?;
            let len = db.get_seq_length(oid)?;
            parts.push_back(TOffsetPair { first: 0, second: len.min(4) as u32 });
            if len > 40 {
                parts.push_back(TOffsetPair { first: 17, second: 40 });
            }
            let mut p = std::ptr::null_mut();
            let n = db.get_ambig_partial_seq(oid, &mut p, kSeqDBNuclBlastNA8, eMalloc, &mut parts, Some(&mut masks))?;
            o.items([n as usize, masks.size()]);
            o.ranges(&parts);
            o.bytes(slice(p, len.min(4)));
            if len > 40 && !p.is_null() {
                o.bytes(slice(p.add(17), 23));
            }
            Ok(free(p as *mut c_void))
        });
    }
    let mut hash = 0;
    o.step("hash", |o| Ok({ hash = db.get_sequence_hash(oid)?; o.put(hash); o.0.pop(); }));
    o.step("hash to oids", |o| Ok({ let mut v = Vec::new(); db.hash_to_oids(hash, &mut v)?; o.items(v) }));
}

#[derive(Clone, Copy)]
struct Case<'a> {
    name: &'a str,
    seqtype: ESeqType,
    list: Option<(&'a str, EIdType, bool)>,
    range: (i32, i32),
    ids: &'a [u8],
    what: i32,
}

fn describe(o: &mut Out, c: &Case) -> Result<(), CException> {
    let name = c.name.as_bytes().to_vec();
    let (mut pos, mut neg) = (None, None);
    if let Some((file, t, positive)) = c.list {
        let l = CSeqDBFileGiList::new(&file.as_bytes().to_vec(), t)?;
        if positive {
            pos = Some(Arc::new(l));
        } else {
            let n = CSeqDBNegativeList::new();
            let (mut gis, mut tis, mut sis) = (Vec::new(), Vec::new(), Vec::new());
            l.get_gi_list(&mut gis);
            gis.iter().for_each(|i| n.add_gi(*i));
            l.get_ti_list(&mut tis);
            tis.iter().for_each(|i| n.add_ti(*i));
            l.get_si_list(&mut sis);
            if !sis.is_empty() {
                n.set_si_list(&sis);
            }
            n.set_list_info(l.get_list_info());
            n.add_tax_ids(l.get_tax_ids_list());
            neg = Some(Arc::new(n));
        }
    }
    let db = CSeqDB::new_range(&name, c.seqtype, c.range.0, c.range.1, pos, neg)?;
    let db = &db;
    o.step("title", |o| Ok(o.0.extend(db.get_title()?)));
    o.step("date", |o| Ok(o.0.extend(db.get_date()?)));
    o.step("type", |o| Ok({ o.put(CSeqDB::e_seq_type2_string(db.get_sequence_type()?)); o.put(db.get_blast_db_version() as i32); o.0.extend(db.get_db_name_list()) }));
    o.step("counts", |o| Ok(o.items([db.get_num_seqs(), db.get_num_seqs_stats(), db.get_num_oids()])));
    o.step("lengths", |o| Ok({ o.items([db.get_total_length(), db.get_total_length_stats(), db.get_volume_length()]); o.items([db.get_max_length(), db.get_min_length()]) }));
    o.step("exact", |o| Ok({ o.put(db.get_exact_total_length()?); o.items([db.get_num_seqs(), db.get_max_length(), db.get_min_length()]) }));
    for approx in [false, true] {
        for t in [ESummaryType::eUnfilteredAll, ESummaryType::eFilteredAll, ESummaryType::eFilteredRange] {
            o.step("totals", |o| Ok({ let (mut c, mut l) = (0, 0); db.get_totals(t, Some(&mut c), Some(&mut l), approx)?; o.put(c); o.put(l) }));
        }
    }
    for recursive in [false, true] {
        o.step("volumes", |o| Ok({ let mut v = Vec::new(); db.find_volume_paths(&mut v, recursive); o.strings(&v) }));
        o.step("paths", |o| {
            let (mut v, mut a) = (Vec::new(), Vec::new());
            CSeqDB::find_volume_paths_of(&name, c.seqtype, &mut v, Some(&mut a), recursive, true)?;
            o.strings(&v);
            o.put("|");
            Ok(o.strings(&a))
        });
    }
    o.step("alias files", |o| {
        let mut v = BTreeMap::new();
        db.get_alias_file_values(&mut v)?;
        for (name, versions) in &v {
            for e in versions {
                o.0.extend([name, &b" {"[..]].concat());
                o.map(e);
                o.put("}");
            }
        }
        Ok(())
    });
    o.step("id set", |o| {
        let s = db.get_id_set();
        o.items([s.blank(), s.is_positive()]);
        if !s.blank() && s.is_positive() {
            let l = s.get_positive_list()?;
            (0..l.get_num_gis()).for_each(|i| o.put(format!("{}={}", l.get_gi_oid(i).gi, l.get_gi_oid(i).oid)));
            (0..l.get_num_tis()).for_each(|i| o.put(format!("{}={}", l.get_ti_oid(i).ti, l.get_ti_oid(i).oid)));
        } else if !s.blank() {
            let l = s.get_negative_list()?;
            o.items(l.get_gi_list());
            o.items(l.get_ti_list());
            o.strings(l.get_si_list());
        }
        Ok(())
    });
    o.step("columns", |o| {
        let mut titles = Vec::new();
        db.list_columns(&mut titles)?;
        titles.push(b"none".to_vec());
        for t in &titles {
            let id = db.get_column_id(t)?;
            o.strings([t]);
            o.put(id);
            if id < 0 {
                continue;
            }
            o.map(db.get_column_meta_data(id)?);
            let mut v = Vec::new();
            db.find_volume_paths(&mut v, true);
            for vol in &v {
                o.map(db.get_column_meta_data_volume(id, vol)?);
            }
            for oid in (0..db.get_num_oids()).step_by(97) {
                let mut b = CBlastDbBlob::new(0);
                db.get_column_blob(id, oid, &mut b)?;
                o.bytes(b.str());
                o.0.push(b' ');
            }
        }
        Ok(())
    });
    let mut algos = Vec::new();
    o.step("algorithms", |o| Ok({ db.get_available_mask_algorithms(&mut algos)?; o.items(&algos); o.0.extend(db.get_available_mask_algorithm_descriptions()?) }));
    algos.push(12345);
    for a in &algos {
        o.step("algorithm", |o| {
            let (mut p, mut q, mut r) = (string::new(), string::new(), string::new());
            db.get_mask_algorithm_details(*a, &mut p, &mut q, &mut r)?;
            Ok(o.0.extend([p, q, r].join(&b'|')))
        });
    }
    for a in ["one", "two", "three", "first", "none"] {
        o.step("algorithm id", |o| Ok(o.put(db.get_mask_algorithm_id(&a.as_bytes().to_vec())?)));
    }
    o.step("gi bounds", |o| Ok({ let (mut a, mut b, mut c) = (0, 0, 0); db.get_gi_bounds(Some(&mut a), Some(&mut b), Some(&mut c))?; o.items([a, b, c as i64]) }));
    o.step("pig bounds", |o| Ok({ let (mut a, mut b, mut c) = (0, 0, 0); db.get_pig_bounds(Some(&mut a), Some(&mut b), Some(&mut c))?; o.items([a, b, c]) }));
    o.step("string bounds", |o| Ok({ let (mut a, mut b, mut c) = (string::new(), string::new(), 0); db.get_string_bounds(Some(&mut a), Some(&mut b), Some(&mut c))?; o.strings([&a, &b]); o.put(c) }));
    o.step("database tax ids", |o| Ok({ let mut v = BTreeSet::new(); db.get_db_tax_ids(&mut v)?; o.items(v) }));
    for t in [&[9606][..], &[562, 2, 77777], &[77777]] {
        let mut t: BTreeSet<i32> = t.iter().copied().collect();
        o.step("tax ids to oids", |o| Ok({ let mut v = Vec::new(); db.tax_ids_to_oids(&mut t, &mut v)?; o.items(v); o.put("|"); o.items(&t) }));
    }
    for first in [0, 50, 100000] {
        for at in [0, 30000, 1 << 40] {
            o.step("oid at offset", |o| Ok(o.put(db.get_oid_at_offset(first, at)?)));
        }
    }
    let mut all = Vec::new();
    o.step("all oids", |o| {
        let mut oid = 0;
        while db.check_or_find_oid(&mut oid)? {
            all.push(oid);
            oid += 1;
        }
        Ok(o.items(&all))
    });
    for size in [7, 1000] {
        o.step("chunks", |o| {
            let (mut state, mut b, mut e, mut v) = (0, 0, 0, Vec::new());
            for _ in 0..1000 {
                let list = db.get_next_oid_chunk(&mut b, &mut e, size, &mut v, Some(&mut state))? == EOidListType::eOidList;
                o.put(list);
                o.items([b, e, state]);
                if list {
                    o.items(&v);
                }
                if if list { v.is_empty() } else { b >= e } {
                    break;
                }
            }
            Ok(())
        });
    }
    if c.what & 1 != 0 {
        all.iter().for_each(|oid| unsafe { describe_oid(o, db, *oid, &algos) });
        for oid in [-1, db.get_num_oids()] {
            o.step("outside", |o| Ok(o.put(db.get_seq_length(oid)?)));
        }
    }
    if c.what & 4 != 0 {
        db.set_number_of_threads(3, false)?;
        o.step("sequences in slices", |o| {
            let mut sum = 0usize;
            for oid in &all {
                let mut p = std::ptr::null();
                let n = unsafe { db.get_sequence(*oid, &mut p)? };
                sum = sum.wrapping_mul(31).wrapping_add(n as usize).wrapping_add(unsafe { *p } as i8 as usize);
                db.ret_sequence(&mut p);
            }
            o.put(sum);
            let (mut b, mut e, mut v) = (0, 0, Vec::new());
            for _ in 0..100 {
                let t = db.get_next_oid_chunk(&mut b, &mut e, 5, &mut v, None)?;
                o.put(t == EOidListType::eOidList);
                o.items([b, e, v.len() as i32]);
                if b >= e {
                    break;
                }
            }
            Ok(())
        });
        db.set_number_of_threads(1, false)?;
    }
    if c.what & 2 != 0 {
        let names: Vec<string> = c.ids.split(|c| *c == b'\n').map(|s| s.to_vec()).collect();
        for id in &names {
            o.0.extend([b"id ", &id[..], b"\n"].concat());
            o.step("accession", |o| Ok({ let mut v = Vec::new(); db.accession_to_oids(id, &mut v)?; o.items(v) }));
            o.step("tax ids of", |o| Ok({ let mut v = Vec::new(); db.get_tax_ids_for_accession(id, &mut v)?; o.items(v) }));
            o.step("seq id", |o| {
                let si = CSeq_id::from_string(id, CSeq_id::fParse_RawText | CSeq_id::fParse_AnyLocal | CSeq_id::fParse_PartialOK)?;
                let mut v = Vec::new();
                db.seqid_to_oids(&si, &mut v)?;
                o.items(v);
                let mut oid = -9;
                o.put(db.seqid_to_oid(&si, &mut oid)?);
                o.put(oid);
                if let CSeq_id::e_Gi(gi) = si {
                    let (mut oid, mut pig) = (-9, -9);
                    o.put(db.gi_to_oid(gi, &mut oid)?);
                    o.put(oid);
                    o.put(db.gi_to_pig(gi, &mut pig)?);
                    o.put(pig);
                }
                Ok(())
            });
        }
        o.step("accessions", |o| Ok({ let mut v = Vec::new(); db.accessions_to_oids(&names, &mut v)?; o.items(v) }));
    }
    Ok(())
}

/// Lines without the spaces at their ends, which the two write differently.
fn lines(s: &[u8]) -> Vec<&[u8]> {
    s.split(|c| *c == b'\n').map(|l| l.trim_ascii_end()).collect()
}

static ALONE: RwLock<()> = RwLock::new(());

/// Compares one database; returns how many lines the original gave, or none if it didn't open.
fn compare(c: &Case) -> Option<usize> {
    // The size of buffers depends on all databases that are open.
    let (_shared, _alone);
    if c.what & 4 != 0 {
        _alone = ALONE.write().unwrap_or_else(|e| e.into_inner());
    } else {
        _shared = ALONE.read().unwrap_or_else(|e| e.into_inner());
    }
    let (name, ids) = (CString::new(c.name).unwrap(), CString::new(c.ids).unwrap());
    let (file, t, kind) = c.list.map_or(("", 0, 0), |l| (l.0, l.1 as i32, if l.2 { 1 } else { 2 }));
    let file = CString::new(file).unwrap();
    let want = text(|n| unsafe { cxx_seqdb(name.as_ptr(), c.seqtype as i32, file.as_ptr(), t, kind, c.range.0, c.range.1, ids.as_ptr(), c.what, n) });
    let mut o = Out(Vec::new());
    if let Err(e) = describe(&mut o, c) {
        o.0.extend([b"error ", e.class.as_bytes(), b" ", e.m_err_code.to_string().as_bytes(), b" ", &e.get_msg()[..], b"\n"].concat());
    }
    let (got, want) = (lines(&o.0), lines(&want));
    let mut context = &[][..];
    for (g, w) in got.iter().zip(&want) {
        if w.starts_with(b"oid ") || w.starts_with(b"id ") {
            context = w;
        }
        let at = g.iter().zip(w.iter()).take_while(|(a, b)| a == b).count().saturating_sub(40);
        let show = |s: &[u8]| String::from_utf8_lossy(&s[at.min(s.len())..s.len().min(at + 500)]).into_owned();
        assert!(g == w, "{} {:?} {:?} {:?}, {} at {at}:\n{}\n--- should be\n{}", c.name, c.seqtype, c.list, c.range, show(context), show(g), show(w));
    }
    assert_eq!(got.len(), want.len(), "{}", c.name);
    (want.len() > 3).then_some(want.len())
}

fn directory() {
    let d = format!("{}/../target/oracle_db/search", env!("CARGO_MANIFEST_DIR"));
    assert!(std::path::Path::new(&d).exists(), "run oracle_cxx/make_databases.sh");
    std::env::set_current_dir(&d).unwrap();
}

const NAMES: &[&str] = &["a4", "a5", "b4", "b5", "ax", "bx", "a4 #b4", "b5 #a5", "mixed", "nosuch"];
const ALIASES: &[&str] = &[
    "both", "twice", "gi", "gib", "ti", "si", "sivol", "tax", "vols", "range", "rangeb", "num", "ginum", "nest", "nest2", "loop", "missing", "empty", "twogil", "oid",
    "oidtype", "memb",
];

struct Database {
    name: String,
    seqtype: ESeqType,
    t: &'static str,
}

fn databases(t: &'static str, seqtype: ESeqType) -> impl Iterator<Item = Database> {
    let mut v: Vec<String> = NAMES.iter().map(|n| format!("{t}{}", n.replace('#', t))).collect();
    v.extend(ALIASES.iter().flat_map(|a| [format!("{t}al4_{a}"), format!("{t}al5_{a}")]));
    v.extend(["group/g1".into(), "group/g2".into()]);
    v.into_iter().map(move |name| Database { name, seqtype, t })
}

/// Compares a database with all kinds of lists.
fn check_database(d: &Database, count: &[AtomicUsize; 3]) {
    let ids = std::fs::read(format!("{}.ids", d.t)).unwrap();
    let some: Vec<&[u8]> = ids.trim_ascii_end().split(|c| *c == b'\n').collect();
    let few = some.iter().step_by(17).copied().collect::<Vec<_>>().join(&b'\n');
    let all = some.join(&b'\n');
    let name = &d.name;
    let none = Case { name, seqtype: d.seqtype, list: None, range: (0, 0), ids: &few, what: 0 };
    let check = |c: Case| match compare(&c) {
        Some(n) => {
            count[0].fetch_add(1, Relaxed);
            count[1].fetch_add(n, Relaxed);
        }
        None => _ = count[2].fetch_add(1, Relaxed),
    };
    let plain = !name.contains("al");
    check(Case { what: 3, ids: if plain { &all } else { &few }, ..none });
    check(Case { what: 4, ..none });
    check(Case { range: (30, 90), what: 2, ..none });
    check(Case { range: (100, 0), ..none });
    for (file, ty) in [
        (".gil", EIdType::eGiList), ("b.gil", EIdType::eGiList), (".til", EIdType::eTiList), (".sil", EIdType::eSiList), ("2.sil", EIdType::eSiList),
        ("5.bsl", EIdType::eSiList), (".txl", EIdType::eTaxIdList), ("none.txl", EIdType::eTaxIdList),
    ] {
        for positive in [true, false] {
            let file = format!("{}{file}", d.t);
            check(Case { list: Some((&file, ty, positive)), what: if name.contains("both") { 1 } else { 2 }, ..none });
        }
    }
}

/// Without a test harness: headers are cached on the main thread only, so that must be the same
/// one for both.
fn main() {
    assert!(unsafe { cxx_get_self() } == 0 && CThread::get_self() == 0);
    directory();
    let all: Vec<Database> = databases("p", ESeqType::eProtein).chain(databases("n", ESeqType::eNucleotide)).collect();
    let count = [const { AtomicUsize::new(0) }; 3];
    let next = AtomicUsize::new(0);
    let failed = AtomicUsize::new(0);
    let work = || {
        while let Some(d) = all.get(next.fetch_add(1, Relaxed)) {
            if std::panic::catch_unwind(|| check_database(d, &count)).is_err() {
                failed.fetch_add(1, Relaxed);
            }
        }
    };
    std::thread::scope(|s| {
        (0..11).for_each(|_| _ = s.spawn(&work));
        // On the main thread
        for name in ["pa5", "na4", "nosuch", "nal5_tax", "pal4_gi", ""] {
            compare(&Case { name, seqtype: ESeqType::eUnknown, list: None, range: (0, 0), ids: b"1", what: 3 });
        }
        for d in all.iter().filter(|d| d.name.contains("_gi") || d.name.contains("nest") || d.name.contains("_tax")) {
            check_database(d, &count);
        }
        work();
    });
    println!("{:?} opened with {:?} lines, {:?} not; {failed:?} databases differ", count[0], count[1], count[2]);
    assert!(failed.into_inner() == 0 && count[0].load(Relaxed) > 800);
}
