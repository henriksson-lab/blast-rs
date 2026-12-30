//! Sequences in a scope, read through sequence maps and vectors; locations; random numbers.
use blast_oracle_cxx::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use ncbi_toolkit::objmgr::seq_vector_ci::*;
use ncbi_toolkit::objmgr::seqdesc_ci::seqdesc_ci;
use ncbi_toolkit::objmgr::util::seq_loc_util as sequence;
use ncbi_toolkit::serial::CSerialObject;
use ncbi_toolkit::serial::objistrasnb::eFNP_Allow;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use ncbi_toolkit::util::random_gen::CRandom;
use std::ffi::CString;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

static CASES: AtomicUsize = AtomicUsize::new(0);
static SKIPPED: AtomicUsize = AtomicUsize::new(0);

fn asn<T: CSerialObject>(x: &T) -> Vec<u8> {
    let mut os = CObjectOStreamAsn::new(eFNP_Allow);
    os.write(x).unwrap();
    os.into_bytes()
}

fn error(out: &mut String, e: CException) {
    *out += &format!("throw {} {}\n", e.class, String::from_utf8_lossy(e.get_msg()));
}

fn add<T: ToString>(out: &mut String, x: Result<T, CException>) {
    match x {
        Ok(x) => *out += &(x.to_string() + " "),
        Err(e) => error(out, e),
    }
}

fn hex(out: &mut String, s: &[u8]) {
    s.iter().for_each(|b| *out += &format!("{b:02x}"));
    *out += "\n";
}

fn fasta(id: &CSeq_id) -> String {
    String::from_utf8(id.as_fasta_string()).unwrap()
}

fn run(out: &mut String, spec: &str, bss: &CBioseq_set, loc: &CSeq_loc) -> Result<(), CException> {
    let mut lines = spec.lines();
    let head: Vec<i32> = lines.next().unwrap().split(' ').map(|x| x.parse().unwrap()).collect();
    let coding = [eCoding_NotSet, eCoding_Ncbi, eCoding_Iupac][head[0] as usize];
    let scope = CScope::new();
    let prio = CObjectManager::kPriority_Default;
    if head[2] == 0 {
        scope.add_top_level_seq_entry(&Arc::new(CSeq_entry::e_Set(bss.clone())), prio).unwrap();
    } else {
        for e in &bss.seq_set {
            match e {
                CSeq_entry::e_Seq(s) => drop(scope.add_bioseq(&Arc::new(s.clone()), prio)?),
                e => drop(scope.add_top_level_seq_entry(&Arc::new(e.clone()), prio)),
            }
        }
    }
    let sc = Some(&scope);
    add(out, sequence::get_length(loc, sc));
    add(out, sequence::get_id(loc, sc).map(fasta));
    add(out, sequence::get_strand(loc, sc));
    add(out, sequence::get_start(loc, sc, eExtreme_Positional));
    add(out, sequence::get_stop(loc, sc, eExtreme_Positional));
    if let Some(id) = loc.get_id() {
        match scope.get_bioseq_handle(id)? {
            None => *out += "unknown ",
            Some(bh) => {
                *out += &(fasta(bh.get_bioseq_core().get_first_id().unwrap()) + " ");
                add(out, bh.get_bioseq_length());
                // Without the prefix: NCBI's gb and emb handles share a table, which depends on what ran before.
                let name = fasta(&bh.get_access_seq_id_handle()?);
                *out += &(name[name.find('|').unwrap()..].to_string() + " ");
                let titles = |depth| -> Result<String, CException> {
                    let v = seqdesc_ci(&bh, CSeqdesc_E_Choice::e_Title, depth)?;
                    Ok(v.iter().map(|d| if let CSeqdesc::e_Title(t) = d { String::from_utf8(t.clone()).unwrap() + "|" } else { unreachable!() }).collect())
                };
                *out += &titles(0)?;
                seqdesc_ci(&bh, CSeqdesc_E_Choice::e_not_set, 0)?.iter().for_each(|d| *out += &format!("{} ", d.which() as i32));
                *out += &titles(1)?;
            }
        }
    }
    *out += "\n";
    let mut v = CSeqVector::from_loc(loc, &scope, coding, head[1] as ENa_strand)?;
    *out += &format!("{} {} {} {} \n", v.size(), v.is_protein() as i32, v.is_nucleotide() as i32, v.get_coding() as i32);
    for l in lines {
        let x: Vec<i64> = l.split(' ').map(|x| x.parse().unwrap()).collect();
        if let Err(e) = op(out, &mut v, x[0], x[1] as u32, x[2] as u32, x[3] as ENa_strand) {
            error(out, e);
        }
    }
    Ok(())
}

fn op(out: &mut String, v: &mut CSeqVector, op: i64, a: u32, b: u32, c: ENa_strand) -> Result<(), CException> {
    match op {
        0 => *out += &format!("{} ", v.at(a)?),
        1 => {
            let mut s = vec![];
            v.get_seq_data(a, b, &mut s)?;
            hex(out, &s);
        }
        2 => {
            *out += &format!("{} ", v.is_in_gap(a)? as i32);
            *out += &format!("{} ", v.get_gap_size_forward(a)?);
        }
        3 => {
            let mut it = CSeqVector_CI::with_strand(v, c, a, eCaseConversion_none)?;
            let mut s = vec![];
            for _ in 0..b {
                if !it.is_valid() {
                    break;
                }
                s.push(it.get()?);
                s.push(it.is_in_gap() as u8);
                it.next()?;
            }
            *out += &format!("{} ", it.get_pos());
            for _ in 0..b / 2 + 1 {
                if it.get_pos() == 0 {
                    break;
                }
                it.prev()?;
                s.push(it.get()?);
            }
            hex(out, &s);
            *out += &format!("{} ", it.has_zero_gap_before()? as i32);
            *out += &format!("{} ", it.get_gap_size_backward());
        }
        4 => v.set_coding(CODINGS[a as usize]),
        5 => v.set_strand(a as ENa_strand),
        _ => *out += &format!("{} ", v.can_get_range(a, b) as i32),
    }
    Ok(())
}

use CSeq_data_E_Choice as E;
const CODINGS: [E; 9] = [E::e_not_set, E::e_Iupacna, E::e_Iupacaa, E::e_Ncbi2na, E::e_Ncbi4na, E::e_Ncbi8na, E::e_Ncbipna, E::e_Ncbi8aa, E::e_Ncbieaa];

fn seq_data(r: &mut Rng, prot: bool, n: usize) -> CSeq_data {
    if prot {
        match r.below(4) {
            0 => CSeq_data::e_Iupacaa(CIUPACaa(r.string(b"ACDEFGHIKLMNPQRSTVWXY", n))),
            1 => CSeq_data::e_Ncbieaa(CNCBIeaa(r.string(b"ACDEFGHIKLMNPQRSTVWY*-U", n))),
            2 => CSeq_data::e_Ncbi8aa(CNCBI8aa((0..n).map(|_| r.below(26) as u8).collect())),
            _ => CSeq_data::e_Ncbistdaa(CNCBIstdaa((0..n).map(|_| r.below(28) as u8).collect())),
        }
    } else {
        match r.below(4) {
            0 => CSeq_data::e_Iupacna(CIUPACna(r.string(b"ACGTNRYSWKMBDHV", n))),
            1 => CSeq_data::e_Ncbi2na(CNCBI2na((0..n.div_ceil(4)).map(|_| r.next() as u8).collect())),
            2 => CSeq_data::e_Ncbi8na(CNCBI8na((0..n).map(|_| r.below(16) as u8).collect())),
            _ => CSeq_data::e_Ncbi4na(CNCBI4na((0..n.div_ceil(2)).map(|_| r.next() as u8).collect())),
        }
    }
}

const IDS: [&[u8]; 8] = [b"lcl|a", b"gb|AAC12345.1|", b"gb|AAC12345.2|", b"gi|129295", b"ref|NM_000001.2|", b"sp|P01013|OVAX_CHICK", b"gnl|DB|x1", b"pdb|1ABC|A"];
/// Also ids that are not there, and some without a version
const ASKED: [&[u8]; 5] = [b"gb|AAC12345|", b"gb|AAC12345.3|", b"ref|NM_000001|", b"lcl|z", b"sp|P01013|"];

fn id(s: &[u8]) -> CSeq_id {
    CSeq_id::from_string(s, CSeq_id::fParse_AnyRaw).unwrap()
}

fn strand(r: &mut Rng) -> Option<ENa_strand> {
    *r.pick(&[None, Some(0), Some(1), Some(2), Some(2), Some(3)])
}

/// Part of a sequence with this id and length
fn part(r: &mut Rng, (name, n): (&[u8], usize)) -> CSeq_loc {
    let (a, b) = (r.below(n.max(1)) as u32, r.below(n.max(1)) as u32);
    match r.below(12) {
        0 | 1 => CSeq_loc::e_Whole(id(name)),
        2 => CSeq_loc::e_Pnt(Box::new(CSeq_point { point: a, strand: strand(r), id: id(name), ..Default::default() })),
        3 => CSeq_loc::e_Packed_pnt(Box::new(CPacked_seqpnt { strand: strand(r), id: id(name), points: vec![a, b], ..Default::default() })),
        4 => CSeq_loc::e_Null(()),
        5 | 6 => CSeq_loc::e_Int(CSeq_interval { from: 0, to: n.max(1) as u32 - 1, strand: strand(r), id: id(name), ..Default::default() }),
        _ => CSeq_loc::e_Int(CSeq_interval { from: a.min(b), to: a.max(b), strand: strand(r), id: id(name), ..Default::default() }),
    }
}

fn length(r: &mut Rng) -> usize {
    [r.below(6), r.below(40), r.below(300), r.below(3500)][r.below(4)]
}

/// The sequences refer only to those before them, and second ones with the same id to none, so there
/// are no circles.
fn entries(r: &mut Rng, prot: bool, known: &mut Vec<(&'static [u8], usize)>, unique: bool) -> CBioseq_set {
    let mut set = CBioseq_set::default();
    for i in 0..1 + r.below(5) {
        let name = if unique { IDS[i] } else { *r.pick(&IDS) };
        let mut b = CBioseq::default();
        b.id.push(id(name));
        b.inst.mol = if prot { CSeq_inst::eMol_aa } else { *r.pick(&[1, 2, 4]) };
        let mut n = length(r);
        if known.is_empty() || known.iter().any(|x| x.0 == name) || r.below(2) == 0 {
            b.inst.repr = CSeq_inst::eRepr_raw;
            b.inst.length = Some(n as u32);
            b.inst.seq_data = Some(seq_data(r, prot, n));
        } else if r.below(12) == 0 {
            b.inst.repr = CSeq_inst::eRepr_virtual;
            b.inst.length = Some(n as u32);
        } else {
            let mut parts = vec![];
            n = 0;
            for _ in 0..1 + r.below(5) {
                let l = length(r);
                let mut lit = CSeq_literal { length: l as u32, ..Default::default() };
                match r.below(5) {
                    0 => {
                        if r.below(2) == 0 {
                            lit.fuzz = Some(CInt_fuzz::e_Lim(0));
                        }
                    }
                    1 => {
                        lit.seq_data = Some(CSeq_data::e_Gap(CSeq_gap::default()));
                        lit.length = r.below(3) as u32;
                    }
                    2 | 3 => lit.seq_data = Some(seq_data(r, prot, l)),
                    _ => {
                        let k = *r.pick(known);
                        let loc = part(r, k);
                        n += match &loc {
                            CSeq_loc::e_Whole(_) => k.1,
                            CSeq_loc::e_Int(x) => x.get_length() as usize,
                            CSeq_loc::e_Pnt(_) => 1,
                            CSeq_loc::e_Packed_pnt(_) => 2,
                            _ => 0,
                        };
                        parts.push(CDelta_seq::e_Loc(loc));
                        continue;
                    }
                }
                n += lit.length as usize;
                parts.push(CDelta_seq::e_Literal(lit));
            }
            b.inst.repr = CSeq_inst::eRepr_delta;
            if r.below(3) > 0 {
                b.inst.length = Some(n as u32);
            }
            b.inst.ext = Some(CSeq_ext::e_Delta(CDelta_ext(parts)));
        }
        let titles = |r: &mut Rng, s: &str| {
            let mut d: Vec<CSeqdesc> = (0..r.below(3)).map(|k| CSeqdesc::e_Title(format!("{s} {i} {k}").into_bytes())).collect();
            if r.below(3) == 0 {
                d.push(CSeqdesc::e_Comment(b"a comment".to_vec()));
            }
            (!d.is_empty()).then_some(CSeq_descr(d))
        };
        b.descr = titles(r, "seq");
        // With equal ids the first one is found.
        if !known.iter().any(|x| x.0 == name) {
            known.push((name, n));
        }
        let mut e = CSeq_entry::e_Seq(b);
        if r.below(3) == 0 {
            e = CSeq_entry::e_Set(CBioseq_set { seq_set: vec![e], descr: titles(r, "set"), ..Default::default() });
        }
        set.seq_set.push(e);
    }
    set
}

#[test]
fn vectors() {
    in_parallel(|mut r| {
        for _ in 0..std::env::var("CASES").map_or(8000, |x| x.parse().unwrap()) {
            CASES.fetch_add(1, Relaxed);
            let mode = r.below(2);
            let mut known = vec![];
            let prot = r.below(3) == 0;
            let bss = entries(&mut r, prot, &mut known, mode == 0);
            let mut k = *r.pick(&known);
            if r.below(10) == 0 {
                k = (*r.pick(&ASKED), 20);
            }
            let loc = match r.below(6) {
                0 => CSeq_loc::e_Mix(CSeq_loc_mix((0..1 + r.below(3)).map(|_| {
                    let k = *r.pick(&known);
                    part(&mut r, k)
                }).collect())),
                _ => part(&mut r, k),
            };
            let n = k.1 + 3;
            let mut spec = format!("{} {} {mode}", r.below(3), r.pick(&[0, 1, 2, 3]));
            for _ in 0..r.below(12) {
                let (a, b) = (r.below(n), r.below(n));
                let op = *r.pick(&[0, 0, 1, 1, 2, 3, 3, 4, 5, 6]);
                spec += &match op {
                    1 | 6 => format!("\n{op} {} {} 0", a.min(b), a.max(b)),
                    3 => format!("\n3 {a} {b} {}", r.pick(&[0, 1, 2])),
                    4 => format!("\n4 {} 0 0", r.pick(&[1, 2, 3, 4, 5, 7, 8])),
                    5 => format!("\n5 {} 0 0", r.pick(&[1, 2])),
                    _ => format!("\n{op} {a} 0 0"),
                };
            }
            let (set_asn, loc_asn) = (asn(&bss), asn(&loc));
            let c_spec = CString::new(spec.clone()).unwrap();
            let want = text(|n| unsafe { cxx_objmgr(c_spec.as_ptr(), set_asn.as_ptr(), set_asn.len(), loc_asn.as_ptr(), loc_asn.len(), n) });
            let mut got = String::new();
            if let Err(e) = run(&mut got, &spec, &bss, &loc) {
                error(&mut got, e);
            }
            // The generated locations can reach after the end of their sequence (an id that is there twice,
            // one of ASKED, a point on a sequence of length 0). Up to three bases after it NCBI reads
            // outside its data, so there is nothing to compare.
            if got.contains("reference out of range of Seq-inst data") && got.as_bytes() != want {
                SKIPPED.fetch_add(1, Relaxed);
                continue;
            }
            if got.as_bytes() != want {
                let show = |x: &[u8]| String::from_utf8_lossy(x).chars().take(if std::env::var("SHOW").is_ok() { 6000 } else { 300 }).collect::<String>();
                let want = String::from_utf8_lossy(&want).into_owned();
                let (g, w) = got.split('\n').zip(want.split('\n')).find(|(a, b)| a != b).unwrap_or(("(shorter)", "(or longer)"));
                panic!("FIRST rust: {}\nFIRST ncbi: {}\n{spec}\n{}\n{}", show(g.as_bytes()), show(w.as_bytes()), show(&loc_asn), show(&set_asn));
            }
        }
    });
    let (skipped, cases) = (SKIPPED.load(Relaxed), CASES.load(Relaxed));
    println!("skipped {skipped} of {cases}");
    assert!(skipped * 1000 <= cases);
}

#[test]
fn random() {
    in_parallel(|mut r| {
        for _ in 0..3000 {
            let (seed, range) = (r.next() as u32, (r.next() as u32) >> (1 + r.below(31)));
            let want = text(|n| unsafe { cxx_random(seed, range, n) });
            let (mut a, mut b) = (CRandom::from_seed(seed), CRandom::new());
            let mut got = String::new();
            for _ in 0..40 {
                got += &format!("{} {} {} {} ", a.get_rand(), a.get_rand_range(3, 3 + range), a.get_rand_index(range + 1), b.get_rand());
                got += &format!("{} ", a.get_rand_index_uint8(((range as u64) << 20) + seed as u64 + 1));
            }
            assert!(got.as_bytes() == want, "{seed} {range}");
        }
    });
}
