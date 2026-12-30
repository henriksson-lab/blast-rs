//! Id lists, simplification of accessions and ISAM lookup, compared with the original.
//! Needs the databases that `make_databases.sh` makes.
use blast_oracle_cxx::*;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seqloc::CSeq_id;
use ncbi_toolkit::objtools::blast::seqdb_reader::r#impl::{seqdbatlas::*, seqdbisam::*};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use std::ffi::CString;

fn show(s: &[u8]) -> String {
    String::from_utf8_lossy(s).into_owned()
}

fn db(name: &str) -> string {
    let p = format!("{}/../target/oracle_db/{name}", env!("CARGO_MANIFEST_DIR"));
    assert!(std::path::Path::new(&format!("{p}.fa")).exists() || name.contains('_'), "run oracle_cxx/make_databases.sh");
    p.into_bytes()
}

/// All ids in the deflines of a FASTA file.
fn fasta_ids(name: &str) -> Vec<string> {
    let text = std::fs::read(format!("{}.fa", show(&db(name)))).unwrap();
    let lines = text.split(|&c| c == b'\n').filter(|l| l.first() == Some(&b'>'));
    lines.flat_map(|l| l[1..].split(|&c| c == 1)).map(|d| d.split(|&c| c == b' ').next().unwrap().to_vec()).collect()
}

/// An id of the database, changed in one of the ways users write ids.
fn vary(r: &mut Rng, id: &string) -> string {
    let mut s = id.clone();
    let parts: Vec<&[u8]> = id.split(|&c| c == b'|').collect();
    match r.below(9) {
        0 => {}
        1 | 2 => s = parts[1].to_vec(),
        3 => s = parts[parts.len() / 2 + 1..].join(&b'|'),
        4 => s = parts.iter().rev().find(|p| !p.is_empty()).unwrap().to_vec(),
        5 => s = parts[parts.len().min(4) - 1].to_vec(),
        6 => s = s.split(|&c| c == b'.').next().unwrap().to_vec(),
        7 => {
            let at = r.below(s.len());
            s[at] = *r.pick(b"aAZ019.|_ ");
        }
        _ => {
            s = parts[1..].join(&b'_');
        }
    }
    match r.below(8) {
        0 => s.make_ascii_lowercase(),
        1 => s.extend_from_slice(b".1"),
        2 => {
            s.pop();
        }
        _ => {}
    }
    s
}

#[test]
fn simplify() {
    let mut r = Rng(77);
    let ids = [fasta_ids("prot"), fasta_ids("nucl")].concat();
    for i in 0..200_000 {
        let mut s = if i < ids.len() { ids[i].clone() } else { vary(&mut r, r_pick(&ids, i)) };
        if r.below(20) == 0 {
            s = [&b"gnl|"[..], *r.pick(&[&b"BL_ORD_ID"[..], b"PIG", b"ti", b"Gnomon"]), b"|", if r.below(2) == 0 { b"12" } else { b"x9" }].concat();
        }
        let mut o = string::new();
        let line = |o: &mut string, l: string| o.extend([&l[..], b"\n"].concat());
        let result = |t: ESeqDBIdType, num: i64, str: &string, simpler: bool| {
            [format!("{} {num} ", t as i32).as_bytes(), str, format!(" {}", simpler as i32).as_bytes()].concat()
        };
        let (mut num, mut str, mut simpler) = (-5, string::new(), false);
        match seq_db_simplify_accession(&s, &mut num, &mut str, &mut simpler) {
            Ok(t) => {
                line(&mut o, result(t, num, &str, simpler));
                line(&mut o, seq_db_simplify_accession_string(&s).unwrap());
            }
            Err(e) => line(&mut o, [b"error ", &e.m_msg[..]].concat()),
        }
        match CSeq_id::from_string(&s, 0x1a) {
            Ok(id) => {
                let (a, b) = (get_blast_seq_id_string(&id, true), get_blast_seq_id_string(&id, false));
                line(&mut o, [format!("{} ", is_string_id(&id) as i32).as_bytes(), &a, b" ", &b].concat());
                let (mut num, mut str, mut simpler) = (-5, string::new(), false);
                match seq_db_simplify_seqid(&id, None, &mut num, &mut str, &mut simpler) {
                    Ok(t) => line(&mut o, result(t, num, &str, simpler)),
                    Err(e) => line(&mut o, [b"error ", &e.m_msg[..]].concat()),
                }
            }
            Err(e) => line(&mut o, [b"error ", &e.m_msg[..]].concat()),
        }
        let want = text(|n| unsafe { cxx_simplify(s.as_ptr(), s.len(), n) });
        assert!(o == want, "{}:\n{}--- should be\n{}", show(&s), show(&o), show(&want));
    }
}

fn r_pick(ids: &[string], i: usize) -> &string {
    &ids[i.wrapping_mul(7919) % ids.len()]
}

fn print(l: &CSeqDBGiList) -> string {
    let mut o = string::new();
    for i in 0..l.get_num_gis() {
        o.extend(format!("{}={} ", l.get_gi_oid(i).gi, l.get_gi_oid(i).oid).bytes());
    }
    for i in 0..l.get_num_tis() {
        o.extend(format!("{}={} ", l.get_ti_oid(i).ti, l.get_ti_oid(i).oid).bytes());
    }
    for i in 0..l.get_num_sis() {
        o.extend([&l.get_si_oid(i).si[..], format!("={} ", l.get_si_oid(i).oid).as_bytes()].concat());
    }
    for i in 0..l.get_num_pigs() {
        o.extend(format!("{}={} ", l.get_pig_oid(i).pig, l.get_pig_oid(i).oid).bytes());
    }
    o
}

fn rust_read_list(fname: &string, t: EIdType) -> string {
    let mut o = string::new();
    let mut read = || {
        let l = CSeqDBFileGiList::new(fname, t)?;
        o.extend(print(&l));
        l.get_tax_ids_list().iter().for_each(|t| o.extend(format!("{t} ").bytes()));
        l.insure_order(ESortOrder::eGi)?;
        o.push(b'\n');
        o.extend(print(&l));
        let info = l.get_list_info();
        o.extend([b"\n", &info.title[..], &info.db_vol_names, info.num_ids.to_string().as_bytes(), b"\n"].concat());
        l.preprocess_ids_for_isam_si_lookup()?;
        o.extend(print(&l));
        Ok(())
    };
    let r: Result<(), ncbi_toolkit::corelib::ncbiexpt::CException> = read();
    if let Err(e) = r {
        o.extend([b"error ", &e.m_msg[..]].concat());
    }
    o.push(b'\n');
    match (seq_db_is_binary_gi_list(fname), seq_db_is_binary_ti_list(fname)) {
        (Ok(a), Ok(b)) => o.extend(format!("{}{}\n", a as i32, b as i32).bytes()),
        (Err(e), _) | (_, Err(e)) => o.extend([b"error ", &e.m_msg[..], b"\n"].concat()),
    }
    o
}

#[test]
fn list_files() {
    let mut r = Rng(4242);
    let ids = [fasta_ids("prot"), fasta_ids("nucl")].concat();
    let dir = std::env::temp_dir().join(format!("blast_rs_lists_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("list");
    let fname = path.to_str().unwrap().as_bytes().to_vec();
    let mut read = 0;
    for i in 0..6000 {
        let n = r.below(30);
        let mut data = string::new();
        let sorted = r.below(2) == 0;
        let mut numbers: Vec<u64> = (0..n).map(|_| r.next() >> (30 + r.below(30))).collect();
        if sorted {
            numbers.sort();
        }
        match i % 4 {
            // binary, with 4 or 8 bytes per id
            0 => {
                let marker = *r.pick(b"\xff\xff\xfd\xfc\xfe");
                data.extend([0xff, 0xff, 0xff, marker]);
                data.extend((n as u32 + (r.below(20) == 0) as u32).to_be_bytes());
                for x in numbers {
                    if marker == 0xfc { data.extend(x.to_be_bytes()) } else { data.extend((x as u32).to_be_bytes()) }
                }
            }
            1 => {
                for x in numbers {
                    data.extend(x.to_string().bytes());
                    data.extend_from_slice(*r.pick(&[&b"\n"[..], b"\r\n", b" ", b"\n\n", b"\n"]));
                }
                if r.below(20) == 0 {
                    data.extend_from_slice(*r.pick(&[&b"#x\n"[..], b"abc", b"-4", b"\t5"]));
                }
            }
            2 => {
                for _ in 0..n {
                    data.extend(vary(&mut r, &ids[(i * 131 + data.len()) % ids.len()]));
                    data.extend_from_slice(*r.pick(&[&b"\n"[..], b"\r\n", b" # comment\n", b"\t", b"\n>", b"\n"]));
                }
            }
            // binary list of Seq-ids
            _ => {
                let mut body = string::new();
                body.extend((n as u64).to_le_bytes());
                body.extend(5u32.to_le_bytes());
                body.extend(b"title\x04date");
                body.extend((i as u64 % 3).to_le_bytes());
                if i % 3 != 0 {
                    body.extend(b"\x03day\x03\0\0\0a b");
                }
                for k in 0..n {
                    let id = if k == 5 { vec![b'x'; 300] } else { ids[(i * 7 + k * 13) % ids.len()].clone() };
                    if id.len() >= 255 {
                        body.push(255);
                        body.extend((id.len() as u32).to_le_bytes());
                    } else {
                        body.push(id.len() as u8);
                    }
                    body.extend(id);
                }
                data.push(0);
                data.extend((body.len() as u64 + 9).to_le_bytes());
                data.extend(body);
            }
        }
        // A new file each time, because the old one may still be mapped.
        let _ = std::fs::remove_file(&path);
        std::fs::write(&path, &data).unwrap();
        let types = [EIdType::eGiList, EIdType::eTiList, EIdType::eSiList, EIdType::eMixList, EIdType::ePigList, EIdType::eTaxIdList];
        for (k, t) in types.into_iter().enumerate() {
            if data.first() == Some(&0) && t != EIdType::eSiList {
                continue;
            }
            if data.first() == Some(&0xff) && (t == EIdType::eSiList || t == EIdType::eMixList) {
                continue;
            }
            let c = CString::new(&fname[..]).unwrap();
            let want = text(|n| unsafe { cxx_read_list(c.as_ptr(), k as i32, n) });
            let got = rust_read_list(&fname, t);
            assert!(got == want, "{t:?} of {}:\n{}--- should be\n{}", show(&data), show(&got), show(&want));
            read += !want.starts_with(b"error") as usize;
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
    println!("{read} lists read");
    assert!(read > 8000);
}

#[test]
fn strings_and_hashes() {
    let mut found = 0;
    for (name, mol) in [("prot", b'p'), ("nucl", b'n')] {
        unsafe {
            let holder = CSeqDBAtlasHolder::new(true).unwrap();
            let file = db(&format!("{name}_v4"));
            let c = CString::new(&file[..]).unwrap();
            assert!(CSeqDBIsam::index_exists(&file, mol, b's').unwrap() && !CSeqDBIsam::index_exists(&file, mol, b't').unwrap());
            let isam = CSeqDBIsam::new(holder.get(), &file, mol, b's', eStringId).unwrap();
            let orig = cxx_isam_new(c.as_ptr(), mol, b's', eStringId as i32);
            let (mut a, mut b, mut count) = (string::new(), string::new(), -1);
            isam.get_id_bounds_string(&mut a, &mut b, &mut count);
            let bounds = [&a[..], b" ", &b, format!(" {count}").as_bytes()].concat();
            assert_eq!(show(&bounds), show(&text(|n| cxx_isam_bounds(orig, 0, n))));
            let mut r = Rng(99);
            let ids = fasta_ids(name);
            for i in 0..200_000 {
                let s = if i < ids.len() { ids[i].clone() } else { vary(&mut r, r_pick(&ids, i)) };
                let s = if r.below(3) == 0 { seq_db_simplify_accession_string(&s).unwrap_or(s) } else { s };
                let adjusted = r.below(3) == 0;
                let mut check = r.below(2) == 0;
                let want = text(|n| cxx_isam_string(orig, s.as_ptr(), s.len(), adjusted as i32, check as i32, n));
                let mut oids = Vec::new();
                let e = isam.string_to_oids(&s, &mut oids, adjusted, &mut check).err().map(|e| [b"error ", &e.m_msg[..]].concat());
                let mut got = e.unwrap_or_default();
                got.extend((check as i32).to_string().bytes());
                oids.iter().for_each(|o| got.extend(format!(" {o}").bytes()));
                assert_eq!(show(&got), show(&want), "{}, adjusted {adjusted}", show(&s));
                found += !oids.is_empty() as usize;
            }
            let hashes = CSeqDBIsam::new(holder.get(), &file, mol, b'h', eHashId).unwrap();
            let orig = cxx_isam_new(c.as_ptr(), mol, b'h', eHashId as i32);
            let data = std::fs::read(show(&[&file[..], b".", &[mol], b"hd"].concat())).unwrap();
            let mut n = 0;
            for l in data.split(|&c| c == b'\n').filter(|l| !l.is_empty()) {
                let hash: u32 = show(l.split(|&c| c == 2).next().unwrap()).parse().unwrap();
                for hash in [hash, hash.wrapping_add(1)] {
                    let mut oids = Vec::new();
                    hashes.hash_to_oids(hash, &mut oids).unwrap();
                    let got: String = oids.iter().map(|o| format!("{o} ")).collect();
                    assert_eq!(got, show(&text(|n| cxx_isam_hash(orig, hash, n))));
                    n += oids.len();
                }
            }
            assert!(n > 2000);
        }
    }
    println!("{found} of 400000 strings found");
    assert!(found > 100_000);
}

#[test]
fn numbers_and_lists() {
    let mut r = Rng(31337);
    for (name, mol) in [("prot", b'p'), ("nucl", b'n')] {
        unsafe {
            let holder = CSeqDBAtlasHolder::new(true).unwrap();
            let file = db(&format!("{name}_v4"));
            let c = CString::new(&file[..]).unwrap();
            let numeric = CSeqDBIsam::new(holder.get(), &file, mol, b'n', eGiId).unwrap();
            let orig = cxx_isam_new(c.as_ptr(), mol, b'n', eGiId as i32);
            // The files of GIs opened as one of TIs, since makeblastdb makes none of those.
            let tis = CSeqDBIsam::new(holder.get(), &file, mol, b'n', eTiId).unwrap();
            let orig_tis = cxx_isam_new(c.as_ptr(), mol, b'n', eTiId as i32);
            let strings = CSeqDBIsam::new(holder.get(), &file, mol, b's', eStringId).unwrap();
            let orig_strings = cxx_isam_new(c.as_ptr(), mol, b's', eStringId as i32);
            let (mut a, mut b, mut count) = (-1, -1, -1);
            numeric.get_id_bounds(&mut a, &mut b, &mut count);
            assert_eq!(format!("{a} {b} {count}"), show(&text(|n| cxx_isam_bounds(orig, 1, n))));
            let ids = fasta_ids(name);
            let gis: Vec<i64> = ids.iter().filter(|i| i.starts_with(b"gi|")).map(|i| show(i.split(|&c| c == b'|').nth(1).unwrap()).parse().unwrap()).collect();
            let mut found = 0;
            for &gi in &gis {
                for gi in [gi, gi + 1, gi - 1, gi / 2] {
                    let mut oid = -9;
                    let ok = numeric.id_to_oid(gi, &mut oid).unwrap();
                    found += ok as usize;
                    assert_eq!(if ok { oid } else { oid - 10 }, cxx_isam_id(orig, gi), "gi {gi}");
                }
            }
            println!("{found} GIs found");
            assert!(found > 300);
            for i in 0..3000 {
                let n = 1 << r.below(9);
                let n = r.below(n) + 1;
                let (negative, start, end) = (r.below(2) == 0, r.below(3) as i32 * 1000, if r.below(4) == 0 { 700 } else { 100_000 });
                let (mut numbers, mut lines) = (Vec::new(), Vec::new());
                let kind = i % 3;
                for _ in 0..n {
                    if kind == 0 {
                        let s = r.pick(&ids).clone();
                        let s = if r.below(3) > 0 { seq_db_simplify_accession_string(&s).unwrap() } else { vary(&mut r, &s).to_ascii_lowercase() };
                        if !s.is_empty() {
                            lines.push(s);
                        }
                    } else {
                        numbers.push(*r.pick(&gis) + (r.below(4) == 0) as i64);
                    }
                }
                let as_ti = kind == 2 && r.below(2) == 0;
                let (isam, orig) = [(&strings, orig_strings), (&numeric, orig), (&tis, orig_tis)][kind];
                let lines_text = lines.join(&b'\n');
                let want = text(|n| {
                    cxx_isam_list(orig, numbers.as_ptr(), numbers.len(), lines_text.as_ptr(), lines_text.len(), as_ti as i32, negative as i32, start, end, n)
                });
                let got = if negative {
                    let l = CSeqDBNegativeList::new();
                    numbers.iter().for_each(|&x| if as_ti { l.add_ti(x as u64) } else { l.add_gi(x) });
                    lines.iter().for_each(|s| l.add_si(s));
                    isam.ids_to_oids_negative(start, end, &l).unwrap();
                    let status: String = (0..l.get_num_oids() + 3).map(|i| if l.get_oid_status(i) { '1' } else { '0' }).collect();
                    format!("{} {status}", l.get_num_oids()).into_bytes()
                } else {
                    let l = CSeqDBGiList::new();
                    numbers.iter().for_each(|&x| if as_ti { l.add_ti(x as u64) } else { l.add_gi(x) });
                    lines.iter().for_each(|s| l.add_si(s));
                    isam.ids_to_oids(start, end, &l).unwrap();
                    print(&l)
                };
                assert!(got == want, "kind {kind}, negative {negative}, as_ti {as_ti}:\n{}\n--- should be\n{}", show(&got), show(&want));
            }
        }
    }
}
