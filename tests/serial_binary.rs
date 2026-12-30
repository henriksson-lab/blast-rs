//! Reads binary ASN.1 written by NCBI's 2.17.0 programs and writes it back: the bytes must agree.
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::r#impl::{seqdbatlas::*, seqdbfile::*};
use ncbi_toolkit::serial::{objistrasnb::*, objostrasnb::*, *};

fn dir(name: &str) -> String {
    format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"))
}

/// Reads all objects in `data`, each of which must be written back unchanged.
fn round_trip<T: CSerialObject>(data: &[u8], what: &str) -> Vec<T> {
    let mut i = CObjectIStreamAsnBinary::new(data, eFNP_Default);
    let mut all = Vec::new();
    while !i.end_of_data() {
        let start = i.get_stream_pos();
        let x: T = i.read().unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let mut o = CObjectOStreamAsnBinary::new(eFNP_Default);
        o.write(&x).unwrap();
        let (got, want) = (o.into_bytes(), &data[start..i.get_stream_pos()]);
        if got != want {
            let at = got.iter().zip(want).take_while(|(a, b)| a == b).count();
            let show = |b: &[u8]| String::from_utf8_lossy(&b[at.saturating_sub(20)..b.len().min(at + 20)]).into_owned();
            panic!("{what}: object at {start} differs at {at}: {:?}, should be {:?}", show(&got), show(want));
        }
        all.push(x);
    }
    all
}

#[test]
fn deflines() {
    unsafe {
        let holder = CSeqDBAtlasHolder::new(true).unwrap();
        for (db, t, n) in [("prot", b'p', 400), ("nuc", b'n', 150)] {
            let name = dir(&format!("seqdb/{db}")).into_bytes();
            let idx = CSeqDBIdxFile::new(holder.get(), &name, t).unwrap();
            let hr = CSeqDBHdrFile::new(holder.get(), &name, t).unwrap();
            let fasta = std::fs::read_to_string(dir(&format!("seqdb/{db}.fa"))).unwrap();
            let titles: Vec<&str> = fasta.lines().filter_map(|l| l.strip_prefix('>')).collect();
            assert_eq!(titles.len(), n);
            let (mut start, mut end) = (0, 0);
            for (oid, title) in titles.iter().enumerate() {
                idx.get_hdr_start_end(oid as i32, &mut start, &mut end).unwrap();
                let data = std::slice::from_raw_parts(hr.get_file_data_ptr(start), (end - start) as usize);
                let set = round_trip::<CBlast_def_line_set>(data, db);
                assert!(set.len() == 1 && set[0].len() == 1);
                let d = &set[0][0];
                let text = String::from_utf8(d.title.clone().unwrap_or_default()).unwrap();
                assert!(title.ends_with(&text), "{title}: {text}");
                assert_eq!(d.seqid.len(), 1);
            }
        }
    }
}

#[test]
fn alignments() {
    for (p, aligns) in [("blastp", 3), ("blastn", 2), ("tblastn", 3)] {
        let data = std::fs::read(dir(&format!("serial/{p}.seqalign"))).unwrap();
        let annots = round_trip::<CSeq_annot>(&data, p);
        println!("{p}: {} Seq-annots", annots.len());
        assert_eq!(annots.len(), aligns);
    }
}

#[test]
fn malformed() {
    let read = |d: &[u8]| CObjectIStreamAsnBinary::new(d, eFNP_Default).read::<CObject_id>().map_err(|e| e.m_err_code);
    // CHOICE id [0] INTEGER, str [1] VisibleString
    assert_eq!(read(&[0xA0, 0x80, 2, 1, 0xFF, 0, 0]), Ok(CObject_id::e_Id(-1)));
    // definite length
    assert_eq!(read(&[0xA1, 4, 0x1A, 2, b'h', b'i']), Ok(CObject_id::e_Str(b"hi".to_vec())));
    assert_eq!(read(&[0xA1, 0x80, 0x1A, 1, 7, 0, 0]), Ok(CObject_id::e_Str(b"#".to_vec())));
    assert_eq!(read(&[0xA0, 0x80, 2, 5, 1, 0, 0, 0, 0, 0, 0]), Err(CSerialException::eOverflow));
    assert_eq!(read(&[0xA2, 0x80, 2, 1, 1, 0, 0]), Err(CSerialException::eFormatError));
    assert_eq!(read(&[0xA0, 0x80, 2, 1]), Err(CSerialException::eEOF));
    assert_eq!(read(&[0xA0, 0x80, 2, 1, 1, 1, 0]), Err(CSerialException::eFormatError));
}
