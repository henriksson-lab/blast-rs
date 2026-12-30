//! Seq_id.cpp and the classes it uses, compared on accessions and ids of every format.
use blast_oracle_cxx::*;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seqloc::seq_id::*;
use ncbi_toolkit::objects::seqloc::CSeq_id;
use ncbi_toolkit::serial::{objistrasnb::eFNP_Replace, objostrasnb::CObjectOStreamAsnBinary};

fn line(o: &mut string, s: &[u8]) {
    o.extend_from_slice(s);
    o.push(b'\n');
}

fn describe(o: &mut string, id: &CSeq_id) {
    line(o, (id.which() as i32).to_string().as_bytes());
    line(o, &id.as_fasta_string());
    for t in [eType, eContent, eBoth, eFasta, eFastaContent] {
        for flags in [0, 0x10, 0x20, 0x30, 0x40, 0x90] {
            let mut label = string::new();
            id.get_label(&mut label, t, flags);
            line(o, &label);
        }
        let (mut label, mut ver) = (string::new(), -7);
        id.get_label_version(&mut label, &mut ver, t);
        line(o, &[&label[..], format!(" {ver}").as_bytes()].concat());
    }
    let scores = [id.text_score(), id.best_rank_score(), id.fasta_aa_score(), id.fasta_na_score(), id.blast_score(),
        id.adjust_score(id.base_blast_score(), CSeq_id::fRequireAccessions)];
    let info = id.identify(CSeq_id::fParse_AnyRaw | CSeq_id::fParse_AnyLocal);
    line(o, format!("{} {info}", scores.map(|s| s.to_string()).join(" ")).as_bytes());
    let mut second = Vec::new();
    line(o, &id.compose_oslt(Some(&mut second), 3));
    second.iter().for_each(|s| line(o, s));
    if *id != CSeq_id::e_not_set {
        let mut b = CObjectOStreamAsnBinary::new(eFNP_Replace);
        b.write(id).unwrap();
        line(o, b.into_bytes().iter().map(|c| format!("{c:X} ")).collect::<String>().as_bytes());
    }
}

fn check(s: &[u8], flags: i32) -> bool {
    let mut valid = false;
    for many in [false, true] {
        let mut o = string::new();
        let error = |o: &mut string, e: &[u8]| line(o, &[b"error ", e].concat());
        if many {
            let mut ids = Vec::new();
            match CSeq_id::parse_ids(&mut ids, s, flags) {
                Ok(n) => line(&mut o, n.to_string().as_bytes()),
                Err(e) => error(&mut o, &e.m_msg),
            }
            ids.iter().for_each(|id| describe(&mut o, id));
        } else {
            match CSeq_id::from_string(s, flags) {
                Ok(id) => {
                    describe(&mut o, &id);
                    valid = true;
                }
                Err(e) => error(&mut o, &e.m_msg),
            }
        }
        let want = text(|n| unsafe { cxx_seq_id(s.as_ptr(), s.len(), flags, many as i32, n) });
        assert!(o == want, "{:?}, flags {flags:#x}, many {many}:\n{}--- should be\n{}", String::from_utf8_lossy(s),
            String::from_utf8_lossy(&o), String::from_utf8_lossy(&want));
    }
    valid
}

const LETTERS: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZ";

/// An accession of some format of the guide, or nearly one.
fn accession(r: &mut Rng) -> string {
    let mut s = match r.below(8) {
        0..=3 => {
            let (n, d) = *r.pick(&[(1, 5), (2, 6), (2, 8), (3, 5), (3, 7), (4, 8), (4, 9), (4, 10), (6, 9), (6, 11), (5, 7), (3, 9)]);
            [r.string(LETTERS, n), r.string(b"0123456789", d)].concat()
        }
        4 => {
            let p = *r.pick(&["NM_", "NP_", "XP_", "WP_", "NC_", "NZ_", "NW_", "NT_", "AC_", "XM_", "YP_", "GPC_", "MAP_", "AT_", "NZ_CP", "NZ_ABCD"]);
            let n = *r.pick(&[6, 8, 9]);
            [p.as_bytes(), &r.string(b"0123456789", n)].concat()
        }
        5 => {
            let n = r.below(4);
            let third = [r.string(b"0123456789", 1), r.string(LETTERS, 1), r.string(b"AB0123456789", 2), r.string(b"0123456789", 1)].concat();
            [r.string(LETTERS, 1), third, r.string(b"A1", n)].concat()
        }
        6 => {
            let n = r.below(4);
            [r.string(b"123456789", 1), r.string(b"ABC123", 3), r.string(b"|_-AB", n)].concat()
        }
        _ => {
            let (n, d) = (r.below(8), r.below(10));
            [r.string(b"AZNP_SPabc019", n), r.string(b"0123456789", d)].concat()
        }
    };
    if r.below(6) == 0 && s.len() > 6 {
        s.insert(6, *r.pick(b"SPX")); // scaffold and protein forms of WGS
    }
    if r.below(3) == 0 {
        s.extend_from_slice(format!(".{}", r.below(4)).as_bytes());
    }
    if r.below(8) == 0 {
        s.make_ascii_lowercase();
    }
    s
}

#[test]
fn accessions() {
    // Every place where the guide's rules change: start and end of each range, and their neighbours.
    let guide = include_str!("../../ncbi-toolkit/src/objects/seqloc/accguide2.txt");
    let (mut fixed, mut acc) = (Vec::new(), string::new());
    for l in guide.lines() {
        let t: Vec<&str> = l.split('#').next().unwrap().split_whitespace().collect();
        match t.first().copied() {
            Some("special2") => {
                let (p, d) = t[1].split_once('+').unwrap();
                acc = [p.as_bytes(), &vec![b'0'; d.parse().unwrap()]].concat();
            }
            Some(":") => {
                for x in t[1..].iter().flat_map(|r| r.split('-')) {
                    let at = acc.len() - x.len();
                    acc[at..].copy_from_slice(x.as_bytes());
                    fixed.push(acc.clone());
                }
            }
            Some("special") => fixed.extend(t[1].split('-').map(|x| x.as_bytes().to_vec())),
            Some(f) if f.contains('+') => {
                let d: usize = f.split_once('+').unwrap().1.parse().unwrap();
                fixed.push([t[1].replace(['?', '*'], "Q").as_bytes(), &vec![b'7'; d]].concat());
            }
            _ => {}
        }
    }
    println!("{} accessions from the guide", fixed.len());
    assert!(fixed.len() > 200_000);
    let same = |s: &[u8]| {
        for flags in [6, 2, 0x5f] {
            let want = unsafe { cxx_identify_accession(s.as_ptr(), s.len(), flags) };
            assert_eq!(CSeq_id::identify_accession(s, flags), want, "{:?}, flags {flags:#x}", String::from_utf8_lossy(s));
        }
    };
    for s in &fixed {
        same(s);
        for up in [false, true] {
            let mut s = s.clone();
            for c in s.iter_mut().rev().take_while(|c| c.is_ascii_digit()) {
                let carry = *c == if up { b'9' } else { b'0' };
                *c = if carry { if up { b'0' } else { b'9' } } else if up { *c + 1 } else { *c - 1 };
                if !carry {
                    break;
                }
            }
            same(&s);
        }
    }
    let mut r = Rng(0xdead_beef_1234_5678);
    for _ in 0..500_000 {
        same(&accession(&mut r));
    }
}

#[test]
fn ids() {
    in_parallel(ids_part);
}

fn ids_part(mut r: Rng) {
    let tags = ["lcl", "bbs", "bbm", "gim", "gb", "emb", "pir", "sp", "pat", "ref", "gnl", "gi", "dbj", "prf", "pdb", "tpg", "tpe", "tpd", "gpp",
        "nat", "tr", "pgp", "???", "xyz", "GB", "not_set", "gibbsq", "oth"];
    let words = ["", " ", "US", "1234567", "0", "-1", "+5", "12", "007", "1ABC", "1ABC_A", "1abc", "A", "AB", "b", "|", "dbSNP", "ATCC", "BankIt", "SRA",
        "SRA:x", "sra:SRR1.2", "TRACE", "99999999999", "9999999999999999999", "foo bar", "a>b", "HUMAN", "P12345", "seq1", "seq.1", "chr1",
        "\u{e9}t\u{e9}", "a.b.c", "x.0", "NM_000001.2", "\"q\"", "[z]", "a:b", "UNKNOWN:7", "TMSMART",
        "a_local_identifier_that_is_longer_than_fifty_characters_in_all"];
    let mut valid = 0;
    let n = 100_000;
    for _ in 0..n {
        let mut s = string::new();
        let parts = r.below(6);
        if r.below(4) > 0 {
            s.extend_from_slice(r.pick(&tags).as_bytes());
            s.push(b'|');
        }
        for i in 0..=parts {
            if i > 0 {
                s.push(b'|');
            }
            match r.below(5) {
                0 => s.extend_from_slice(r.pick(&tags).as_bytes()),
                1 | 2 => s.extend_from_slice(&accession(&mut r)),
                _ => s.extend_from_slice(r.pick(&words).as_bytes()),
            }
        }
        let flags = *r.pick(&[6, 2, 0xa, 0x1a, 0x1b, 0x1f, 0x3f, 0, 0x18, 1]);
        valid += check(&s, flags) as usize;
    }
    println!("{valid} of {n} are valid single ids");
    assert!(valid > n / 10);
}

#[test]
fn comparison() {
    let mut r = Rng(0x7777_1111_3333_9999);
    let ids = ["gi|5", "gi|7", "lcl|5", "lcl|05", "lcl|abc", "lcl|ABC", "lcl|0", "lcl|-3", "lcl|+3", "lcl|99999999999", "gb|AB000001", "gb|AB000001.1",
        "gb|ab000001.2|X", "emb|AB000001.1", "gb||X", "gb||x", "ref|NM_000001.1", "ref|NM_000001", "sp|P12345", "sp|P12345|N", "tr|P12345",
        "pdb|1ABC|A", "pdb|1ABC|a", "pdb|1abc|A", "pdb|1ABC|AA", "pdb|1ABC", "gnl|DB|1", "gnl|db|1", "gnl|DB|x", "gnl|db2|x",
        "pat|US|123|4", "pgp|US|123|4", "pat|US|123|5", "pat|us|123|4", "bbs|1", "bbs|2", "gim|1", "gim|2", "prf||a", "pir||a", "tpg|BK000001", ""];
    for _ in 0..200_000 {
        let (a, b) = (r.pick(&ids).as_bytes(), r.pick(&ids).as_bytes());
        // Different patents are ordered by address, which can't be compared.
        let patents = (a.starts_with(b"pat") || a.starts_with(b"pgp")) && (b.starts_with(b"pat") || b.starts_with(b"pgp"));
        let got = match (CSeq_id::from_string(a, 0x1f), CSeq_id::from_string(b, 0x1f)) {
            (Ok(x), Ok(y)) => x.compare(&y) as i32 * 4 + x.compare_ordered(&y).signum() + 1,
            _ => -1,
        };
        let want = unsafe { cxx_seq_id_compare(a.as_ptr(), a.len(), b.as_ptr(), b.len(), 0x1f) };
        let (got, want) = if patents { (got / 4, want / 4) } else { (got, want) };
        assert_eq!(got, want, "{:?} and {:?}", String::from_utf8_lossy(a), String::from_utf8_lossy(b));
    }
}
