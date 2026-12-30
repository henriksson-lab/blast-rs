//! Conversion of sequences between encodings, code tables, genetic codes.
use blast_oracle_cxx::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::util::sequtil::{CSeqUtil::*, *};

const CODINGS: [ECoding; 11] = [e_not_set, e_Iupacna, e_Ncbi2na, e_Ncbi2na_expand, e_Ncbi4na, e_Ncbi4na_expand, e_Ncbi8na, e_Iupacaa, e_Ncbi8aa, e_Ncbieaa, e_Ncbistdaa];

/// A sequence with the bytes that the encoding can have, now and then ambiguities, gaps and wrong letters.
fn residues(r: &mut Rng, c: ECoding, n: usize) -> Vec<u8> {
    let mut s: Vec<u8> = vec![];
    while s.len() < n {
        let most = if r.below(3) == 0 { 90 } else { 4 };
        let run = 1 + r.below(most);
        let kind = r.below(4);
        let gap = r.below(6) == 0;
        for _ in 0..run {
            s.push(match c {
                e_Iupacna if gap => b'N',
                e_Iupacna => *r.pick([&b"ACGT"[..], b"acgtU", b"ACGTRYSWKMBDHVN", b"ACGT-Zx7n"][kind]),
                e_Ncbi2na => r.next() as u8,
                e_Ncbi2na_expand => r.below(4) as u8,
                e_Ncbi4na if gap => 0xff,
                e_Ncbi4na => [*r.pick(b"\x11\x12\x14\x18\x21\x22\x42\x81\x88"), *r.pick(b"\x11\x1f\xf1\xff"), r.next() as u8, 0x24][kind],
                e_Ncbi8na | e_Ncbi4na_expand if gap => 15,
                e_Ncbi8na | e_Ncbi4na_expand => [*r.pick(b"\x01\x02\x04\x08"), r.below(16) as u8, 0, 8][kind],
                e_Iupacaa | e_Ncbieaa if gap => b'X',
                e_Iupacaa | e_Ncbieaa => *r.pick([&b"ACDEFGHIKLMNPQRSTVWY"[..], b"acdefghik", b"ABCXYZUOJ*-", b"MKV19 "][kind]),
                _ if gap => 21,
                _ => r.below([40, 28, 28, 28][kind]) as u8,
            });
        }
    }
    s.truncate(n);
    s
}

fn per_byte(c: ECoding) -> usize {
    match c {
        e_Ncbi2na => 4,
        e_Ncbi4na => 2,
        _ => 1,
    }
}

#[derive(Default)]
struct CTarget {
    overhead: usize,
    gaps: bool,
    segments: Vec<(ECoding, u32, Vec<u8>)>,
}

impl IPackTarget for CTarget {
    fn get_overhead(&self, coding: ECoding) -> usize {
        if coding == e_not_set { self.overhead / 2 } else { self.overhead }
    }
    fn gaps_ok(&self, _: ECodingType) -> bool {
        self.gaps
    }
    fn new_segment(&mut self, coding: ECoding, length: u32) -> *mut u8 {
        let n = if coding == e_not_set { 0 } else { (length as usize).div_ceil(per_byte(coding)) };
        self.segments.push((coding, length, vec![0; n]));
        self.segments.last_mut().unwrap().2.as_mut_ptr()
    }
}

fn result(r: Result<usize, CException>, dst: Vec<u8>) -> Vec<u8> {
    match r {
        Ok(n) => [n.to_string().as_bytes(), b" ", &dst].concat(),
        Err(e) => [b"0 exception ", &e.get_msg()[..]].concat(),
    }
}

fn check_sequtil(mut r: Rng) {
    for i in 0..400_000 {
        let from = 1 + r.below(10);
        let c = CODINGS[from];
        let aa = from >= 7;
        let n = 1 + if r.below(5) == 0 { r.below(300) } else { r.below(24) };
        let s = residues(&mut r, c, n);
        let bases = s.len() * per_byte(c);
        let pos = r.below(bases) as u32;
        let length = if r.below(8) == 0 { 1000 } else { r.below(bases + 2) as u32 };
        let op = i % 5;
        let (mut to, mut p, mut len) = (from, pos, length);
        let mut dst = vec![];
        let got = match op {
            0 => {
                to = if aa { 7 + r.below(4) } else { 1 + r.below(6) };
                let n = CSeqConvert::convert(&s, c, pos, length, &mut dst, CODINGS[to]);
                result(n, dst)
            }
            1 => {
                let n = CSeqManip::reverse_complement(&s, c, pos, length, &mut dst);
                result(n, dst)
            }
            2 if matches!(c, e_Ncbi2na | e_Ncbi2na_expand | e_Ncbi4na) => continue,
            2 => {
                dst = s.clone();
                let n = CSeqManip::reverse_complement_in_place(&mut dst, c, pos, length);
                result(n, dst)
            }
            3 if aa => continue,
            3 => {
                len = if r.below(2) == 0 { u32::MAX } else { length };
                let mut coding = e_not_set;
                let n = CSeqConvert::pack(&s, c, &mut dst, &mut coding, len);
                dst.push(coding as u8);
                to = 0;
                result(n, dst)
            }
            _ => {
                if c == e_Ncbi2na {
                    continue;
                }
                len = if r.below(2) == 0 { u32::MAX } else { length };
                let mut t = CTarget { overhead: *r.pick(&[0, 1, 2, 7, 12, 20]), gaps: r.below(2) == 0, segments: vec![] };
                let n = CSeqConvert::pack_target(&s, c, &mut t, len);
                (p, to) = (t.overhead as u32, t.gaps as usize);
                for (c, l, x) in t.segments {
                    dst.extend(format!("{} {l} ", c as i32).bytes().chain(x).chain(*b"\n"));
                }
                result(n, dst)
            }
        };
        let want = text(|n| unsafe { cxx_sequtil(op, s.as_ptr(), s.len(), from as i32, to as i32, p, len, n) });
        assert!(got == want, "op {op} {c:?} to {to} pos {p} length {len}\n{s:?}\n{got:?}\nshould be\n{want:?}");
    }
}

#[test]
fn conversions() {
    in_parallel(check_sequtil);
}

fn show(d: &CSeq_data) -> Vec<u8> {
    let s: &[u8] = match d {
        CSeq_data::e_Iupacna(x) => &x.0,
        CSeq_data::e_Iupacaa(x) => &x.0,
        CSeq_data::e_Ncbi2na(x) => &x.0,
        CSeq_data::e_Ncbi4na(x) => &x.0,
        CSeq_data::e_Ncbi8na(x) => &x.0,
        CSeq_data::e_Ncbi8aa(x) => &x.0,
        CSeq_data::e_Ncbieaa(x) => &x.0,
        CSeq_data::e_Ncbistdaa(x) => &x.0,
        _ => b"",
    };
    [(d.which() as i32).to_string().as_bytes(), b" ", s].concat()
}

const CHOICES: [CSeq_data_E_Choice; 11] = {
    use CSeq_data_E_Choice::*;
    [e_not_set, e_Iupacna, e_Iupacaa, e_Ncbi2na, e_Ncbi4na, e_Ncbi8na, e_Ncbipna, e_Ncbi8aa, e_Ncbieaa, e_Ncbipaa, e_Ncbistdaa]
};

fn check_seqport(mut r: Rng) {
    let coding = [e_not_set, e_Iupacna, e_Iupacaa, e_Ncbi2na, e_Ncbi4na, e_Ncbi8na, e_not_set, e_Ncbi8aa, e_Ncbieaa, e_not_set, e_Ncbistdaa];
    let na = [1, 3, 4, 5];
    let aa = [2, 7, 8, 10];
    for i in 0..200_000 {
        let set: &[usize] = if r.below(2) == 0 { &na } else { &aa };
        let from = *r.pick(set);
        let n = 1 + r.below(40);
        let s = residues(&mut r, coding[from], n);
        let bases = s.len() * per_byte(coding[from]);
        let op = i % 4;
        let mut to = 0;
        let mut pos = 0;
        let length = match r.below(3) {
            0 => 0,
            1 => u32::MAX >> 1,
            _ => r.below(bases + 3) as u32,
        };
        let mut d = CSeq_data::new(s.clone(), CHOICES[from]).unwrap();
        let got = match op {
            0 => {
                // from the middle to an open end, the original's sum of position and length wraps round and it crashes
                pos = if length == 0 { 0 } else { r.below(bases) as u32 };
                to = *r.pick(set);
                let mut out = CSeq_data::default();
                CSeqportUtil::convert(&d, &mut out, CHOICES[to], pos, length).map(|n| [n.to_string().as_bytes(), b" ", &show(&out)].concat())
            }
            // packing to nothing is an error in NCBI's program
            1 if length == 0 => continue,
            1 => CSeqportUtil::pack(&mut d, length).map(|n| [n.to_string().as_bytes(), b" ", &show(&d)].concat()),
            2 => {
                pos = r.below(s.len() + 3) as u32;
                CSeqportUtil::fast_validate(&d, pos, length).map(|v| if v { b"valid".to_vec() } else { b"invalid".to_vec() })
            }
            _ => {
                pos = r.below(s.len() + 3) as u32;
                let mut bad = vec![];
                CSeqportUtil::validate(&d, &mut bad, pos, length).map(|_| bad.iter().map(|x| format!("{x} ")).collect::<String>().into_bytes())
            }
        }
        .unwrap_or_else(|e| [b"exception ", &e.get_msg()[..]].concat());
        let want = text(|n| unsafe { cxx_seqport(op, s.as_ptr(), s.len(), from as i32, to as i32, pos, length, n) });
        assert!(got == want, "op {op} {:?} to {to} pos {pos} length {length}\n{s:?}\n{got:?}\nshould be\n{want:?}", CHOICES[from]);
    }
}

#[test]
fn seq_data() {
    in_parallel(check_seqport);
}

#[test]
fn code_tables() {
    let mut o = vec![];
    let mut line = |r: Result<String, CException>| {
        o.extend(r.map_or_else(|e| e.get_msg().clone(), |s| s.into_bytes()));
        o.push(b'\n');
    };
    for from in CHOICES {
        line(CSeqportUtil::is_code_available(from).map(|x| (x as i32).to_string()));
        line(CSeqportUtil::get_code_index_from_to(from).map(|p| format!("{} {}", p.0, p.1)));
        for i in 0..260 {
            line(CSeqportUtil::get_index_complement(from, i).map(|x| x.to_string()));
        }
        for to in CHOICES {
            for i in 0..260 {
                line(CSeqportUtil::get_map_to_index(from, to, i).map(|x| x.to_string()));
            }
        }
    }
    for id in -1..40 {
        o.extend([&CGen_code_table::get_ncbieaa(id)[..], b" ", CGen_code_table::get_sncbieaa(id), b"\n"].concat());
    }
    for gc in &CGen_code_table::get_code_table().0 {
        o.extend([gc.get_id().to_string().as_bytes(), b" ", gc.get_name(), b"\n"].concat());
    }
    let bases = b"ACGTUNacgtu-";
    for i in 0..12 * 12 * 12 {
        o.extend(format!("{} ", CGen_code_table::codon_to_index(&[bases[i / 144], bases[i / 12 % 12], bases[i % 12]])).bytes());
    }
    let want = text(|n| unsafe { cxx_code_tables(n) });
    for (i, (a, b)) in o.split(|c| *c == b'\n').zip(want.split(|c| *c == b'\n')).enumerate() {
        assert_eq!(String::from_utf8_lossy(a), String::from_utf8_lossy(b), "line {i}");
    }
    assert_eq!(o.len(), want.len());
}
