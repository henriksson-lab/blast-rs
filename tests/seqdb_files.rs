//! Reads databases made by NCBI's makeblastdb 2.17.0 and compares them with the FASTA they came
//! from and with what `blastdbcmd -info` prints.
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::r#impl::{seqdbatlas::*, seqdbfile::*, seqdbgeneral::*};
use ncbi_toolkit::objtools::blast::seqdb_reader::{seqdb::*, seqdbcommon::*};

fn path(name: &str) -> string {
    format!("{}/tests/data/seqdb/{name}", env!("CARGO_MANIFEST_DIR")).into_bytes()
}

fn fasta(name: &str) -> Vec<Vec<u8>> {
    let text = std::fs::read(String::from_utf8(path(name)).unwrap()).unwrap();
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    for l in text.split(|&c| c == b'\n') {
        if l.first() == Some(&b'>') {
            seqs.push(Vec::new());
        } else if let Some(s) = seqs.last_mut() {
            s.extend(l.to_ascii_uppercase());
        }
    }
    seqs
}

#[test]
fn protein_volume() {
    let holder = CSeqDBAtlasHolder::new(true).unwrap();
    let idx = CSeqDBIdxFile::new(holder.get(), &path("prot"), b'p').unwrap();
    let sq = CSeqDBSeqFile::new(holder.get(), &path("prot"), b'p').unwrap();
    let hr = CSeqDBHdrFile::new(holder.get(), &path("prot"), b'p').unwrap();
    assert_eq!((idx.get_num_oids(), idx.get_volume_length(), idx.get_max_length()), (400, 147_622, 473));
    assert_eq!(idx.get_title(), b"data/prot.fa");
    assert!(idx.get_date().starts_with(b"Dec 28, 2026  6:44 PM"));
    assert_eq!(idx.get_lmdb_file_name(), b"prot.pdb");
    assert_eq!(idx.get_seq_type(), b'p');
    let want = fasta("prot.fa");
    assert_eq!(want.len(), 400);
    let (mut start, mut end, mut hdr_end) = (0, 0, 0);
    for (oid, want) in want.iter().enumerate() {
        idx.get_seq_start_end(oid as i32, &mut start, &mut end).unwrap();
        // One NUL ends each sequence.
        let mut buf = vec![0xffu8; (end - start) as usize];
        sq.read_bytes(&mut buf, start, end).unwrap();
        assert_eq!(buf.pop(), Some(0));
        assert_eq!(&buf[..], sq.get_file_data(start, end - 1).unwrap());
        let got: Vec<u8> = buf.iter().map(|&c| b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ"[c as usize]).collect();
        assert!(got == *want, "sequence {oid}");
        // Headers follow each other without gaps; each is an ASN.1 SEQUENCE OF.
        idx.get_hdr_start_end(oid as i32, &mut start, &mut end).unwrap();
        assert!(start == hdr_end && end > start);
        hdr_end = end;
        assert_eq!(hr.get_file_data(start, end).unwrap()[0], 0x30);
    }
    assert_eq!(hdr_end as u64, std::fs::metadata(String::from_utf8(path("prot.phr")).unwrap()).unwrap().len());
    assert!(!idx.get_amb_start_end(0, &mut start, &mut end).unwrap());
}

#[test]
fn nucleotide_volume() {
    let holder = CSeqDBAtlasHolder::new(true).unwrap();
    let idx = CSeqDBIdxFile::new(holder.get(), &path("nuc"), b'n').unwrap();
    let sq = CSeqDBSeqFile::new(holder.get(), &path("nuc"), b'n').unwrap();
    assert_eq!((idx.get_num_oids(), idx.get_volume_length(), idx.get_max_length()), (150, 227_715, 1_740));
    let (mut start, mut end) = (0, 0);
    for (oid, want) in fasta("nuc.fa").iter().enumerate() {
        idx.get_seq_start_end(oid as i32, &mut start, &mut end).unwrap();
        let s = sq.get_file_data(start, end).unwrap();
        // The last byte holds the number of bases in it.
        let n = (s.len() - 1) * 4 + (s[s.len() - 1] & 3) as usize;
        assert_eq!(n, want.len());
        let ambiguous = want.iter().any(|c| !b"ACGT".contains(c));
        for i in 0..n {
            if b"ACGT".contains(&want[i]) {
                assert_eq!(b"ACGT"[(s[i / 4] >> (6 - 2 * (i % 4)) & 3) as usize], want[i], "sequence {oid} base {i}");
            }
        }
        assert!(idx.get_amb_start_end(oid as i32, &mut start, &mut end).unwrap());
        assert_eq!(end > start, ambiguous);
    }
}

#[test]
fn errors_and_lookup() {
    let holder = CSeqDBAtlasHolder::new(true).unwrap();
    let atlas = holder.get();
    let e = CSeqDBIdxFile::new(atlas, &b"/nowhere/x".to_vec(), b'p').err().unwrap();
    assert_eq!(e.get_msg(), b"Error: File (/nowhere/x.pin) not found.");
    assert!(e.is("CSeqDBException", CSeqDBException::eFileErr));
    let e = CSeqDBIdxFile::new(atlas, &path("prot"), b'x').err().unwrap();
    assert_eq!(e.get_msg(), b"Error: Invalid sequence type requested.");

    // An absolute name wins over every directory of the search path.
    assert_eq!(seq_db_find_blast_db_path(&path("prot"), b'p', None, false, atlas).unwrap(), path("prot"));
    assert_eq!(seq_db_find_blast_db_path(&path("prot"), b'n', None, false, atlas).unwrap(), b"");
    assert_eq!(seq_db_resolve_db_path(&path("nuc.nin")).unwrap(), path("nuc.nin"));
    // cargo runs tests in the package directory, which the search path starts with.
    assert_eq!(seq_db_resolve_db_path_no_extension(&b"tests/data/seqdb/nuc".to_vec(), b'n').unwrap(), path("nuc"));
}

/// Cases worked out by hand from the C++ source.
#[test]
fn names() {
    let p = CSeqDB_Path::new(&b"/a/b.c/nr.00.pin".to_vec());
    assert_eq!(p.find_dir_name().as_slice(), b"/a/b.c");
    assert_eq!(p.find_file_name().as_slice(), b"nr.00.pin");
    assert_eq!(p.find_base_name().as_slice(), b"nr.00");
    assert_eq!(p.find_base_path().as_slice(), b"/a/b.c/nr.00");
    assert_eq!(seq_db_remove_extn(CSeqDB_Substring::from_string(b"nr.00.psq")).as_slice(), b"nr.00.psq");

    let split = |s: &[u8], keep| {
        let s = s.to_vec();
        let mut v = Vec::new();
        seq_db_split_quoted_temp(&s, &mut v, keep);
        v.iter().map(|x| String::from_utf8(x.to_vec()).unwrap()).collect::<Vec<_>>()
    };
    assert_eq!(split(b"nr \"my db\"  nt", false), ["nr", "my db", "nt"]);
    assert_eq!(split(b"nr \"my db\"  nt", true), ["nr", "\"my db\"", "nt"]);

    let mut all = string::new();
    seq_db_combine_and_quote(&[b"nr".to_vec(), b"my db".to_vec()], &mut all);
    assert_eq!(all, b"nr \"my db\"");
}

/// Everything that a database keeps for later is made by threads that the library didn't start, at the same time.
#[test]
fn one_database_in_many_threads() {
    use std::sync::Arc;
    let describe = |db: &CSeqDB| {
        let mut all = Vec::new();
        let mut oid = 0;
        while db.check_or_find_oid(&mut oid).unwrap() {
            let (length, data) = db.get_sequence(oid).unwrap();
            let ids: Vec<_> = db.get_seq_ids(oid).unwrap().iter().map(|id| id.as_fasta_string()).collect();
            all.push((oid, length, data.to_vec(), ids, db.get_bioseq(oid, 0, None).unwrap().is_some()));
            oid += 1;
        }
        (all, db.get_num_seqs(), db.get_total_length(), db.get_title().unwrap(), db.get_date().unwrap())
    };
    let check = |open: &dyn Fn() -> CSeqDB, sequences: i32| {
        let want = describe(&open());
        assert_eq!(want.0.len() as i32, sequences);
        for _ in 0..10 {
            let db = open();
            std::thread::scope(|s| {
                for _ in 0..8 {
                    s.spawn(|| assert!(describe(&db) == want));
                }
            });
        }
    };
    check(&|| CSeqDB::new(&path("prot"), ESeqType::eProtein, None, None).unwrap(), 400);
    check(&|| CSeqDB::new(&path("nuc"), ESeqType::eNucleotide, None, None).unwrap(), 150);

    // with lists of every third sequence's GIs, out of order
    let name = path("../proteinkmer/nr_test");
    let open = |list, not| CSeqDB::new(&name, ESeqType::eProtein, list, not).unwrap();
    let all = open(None, None);
    let listed: Vec<i32> = (0..all.get_num_oids()).rev().filter(|oid| oid % 3 == 0).collect();
    let mut gis = Vec::new();
    listed.iter().for_each(|oid| all.get_gis(*oid, &mut gis, true).unwrap());
    assert!(gis.len() >= listed.len() && listed.len() > 1);
    let list = || {
        let list = CSeqDBGiList::new();
        gis.iter().for_each(|gi| list.add_gi(*gi));
        Some(Arc::new(list))
    };
    let not = || {
        let not = CSeqDBNegativeList::new();
        gis.iter().for_each(|gi| not.add_gi(*gi));
        Some(Arc::new(not))
    };
    check(&|| open(list(), None), listed.len() as i32);
    check(&|| open(None, not()), all.get_num_oids() - listed.len() as i32);
}
