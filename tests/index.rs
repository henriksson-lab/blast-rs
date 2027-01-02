//! Indexes of databases: damaged ones, and hits that are not in the part of a sequence that is searched
use blast_rs::algo::blast::core::blast_def::BLAST_SequenceBlk;
use blast_rs::algo::blast::core::blast_extend::BlastUngappedData;
use blast_rs::algo::blast::core::blast_stat::ScoreRow;
use blast_rs::algo::blast::core::c_array::CArray;
use blast_rs::algo::blast::core::na_ungapped::s_nucl_ungapped_extend;
use blast_rs::algo::blast::dbindex::dbindex::{CDbIndex, SSearchOptions};

/// Letters in BLASTNA
fn random(n: usize, mut seed: u32) -> Vec<u8> {
    (0..n).map(|_| { seed = seed.wrapping_mul(1664525).wrapping_add(1013904223); (seed >> 24 & 3) as u8 }).collect()
}

#[test]
fn incomplete_index() {
    let dir = std::env::temp_dir().join(format!("blast-rs-index-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = |name: &str| dir.join(name).to_str().unwrap().as_bytes().to_vec();
    let sequence = random(3000, 1);
    let text: String = sequence.iter().map(|&base| b"ACGT"[base as usize] as char).collect();
    std::fs::write(dir.join("s.fa"), format!(">s\n{text}\n")).unwrap();

    for legacy in [true, false] {
        // words of 8, as the table for those of 12 takes 64 MB
        let options = { let mut o = CDbIndex::default_s_options(); (o.legacy, o.hkey_width) = (legacy, 8); o };
        let (mut stop, mut stop_chunk) = (1, 0);
        CDbIndex::make_index_fasta(&path("s.fa"), &path("s.idx"), 0, 0, &mut stop, &mut stop_chunk, &options).ok().unwrap();
        let bytes = std::fs::read(dir.join("s.idx")).unwrap();
        for nomap in [false, true] {
            let index = CDbIndex::load(&path("s.idx"), nomap).ok().unwrap();
            let results = index.search(&sequence, None, &SSearchOptions { word_size: 28, two_hits: 0 });
            assert_eq!(results.num_seq(), 1);
            // the sequences are last, and what they need is known
            for len in [0, 1, 3, 20, 43, 44, 1000, bytes.len() / 2, bytes.len() - 900, bytes.len() - 8] {
                std::fs::write(dir.join("t.idx"), &bytes[..len]).unwrap();
                assert!(CDbIndex::load(&path("t.idx"), nomap).is_err(), "{len} of {} bytes", bytes.len());
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// BLAST-B079
#[test]
fn hit_behind_the_subject() {
    let block = |sequence: &[u8], length: usize| BLAST_SequenceBlk { sequence: CArray::from(sequence).into(), length: length as i32, ..Default::default() };
    let (query, subject) = (block(&random(200, 2), 200), block(&random(25, 3), 100));
    let mut matrix = [[-3; 28]; 16];
    (0..4).for_each(|i| matrix[i][i] = 1);
    let scores: [i32; 256] = std::array::from_fn(|x| (0..4).map(|i| if x >> (2 * i) & 3 == 0 { 1 } else { -3 }).sum());
    for s_off in [96, 100, 104, 105, 4000] {
        let mut found = BlastUngappedData::default();
        let matrix: &[ScoreRow] = &matrix;
        s_nucl_ungapped_extend(&query, &subject, matrix, 100, s_off + 28, s_off, -20, &mut found, &scores, 1000);
        if s_off > 100 {
            assert_eq!(found.score, 0);
        }
    }
}
