//! NCBI's unit tests of algo/blast/proteinkmer (proteinkmer_unit_test.cpp), with its data.
use blast_rs::algo::blast::api::blast_types::{TQueryMessages, TSearchMessages};
use blast_rs::algo::blast::api::sseqloc::{SSeqLoc, TSeqLocVector};
use blast_rs::algo::blast::proteinkmer::blastkmer::CBlastKmer;
use blast_rs::algo::blast::proteinkmer::blastkmerindex::*;
use blast_rs::algo::blast::proteinkmer::blastkmeroptions::CBlastKmerOptions;
use blast_rs::algo::blast::proteinkmer::blastkmerresults::*;
use blast_rs::algo::blast::proteinkmer::blastkmerutils::*;
use blast_rs::algo::blast::proteinkmer::mhfile::CMinHashFile;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::serial::objistrasn::CObjectIStreamAsn;
use ncbi_toolkit::serial::objistrasnb::eFNP_Default;
use ncbi_toolkit::util::random_gen::CRandom;
use ncbi_toolkit::util::sequtil::sequtil::CSeqUtil;
use ncbi_toolkit::util::sequtil::sequtil_convert::CSeqConvert;
use std::os::unix::fs::FileExt;
use std::rc::Rc;
use std::sync::Arc;

fn data(name: &str) -> Vec<u8> {
    format!("{}/tests/data/proteinkmer/{name}", env!("CARGO_MANIFEST_DIR")).into_bytes()
}

fn open_db(name: &str) -> Arc<CSeqDB> {
    Arc::new(CSeqDB::new(&data(name), ESeqType::eProtein, None, None).unwrap())
}

fn gi(id: &str) -> CSeq_id {
    CSeq_id::from_string(id.as_bytes(), CSeq_id::fParse_AnyRaw).unwrap()
}

/// A query from one of the files, in a scope of its own
fn query(name: &str) -> TSeqLocVector {
    let text = std::fs::read(String::from_utf8(data(name)).unwrap()).unwrap();
    let bioseq: CBioseq = CObjectIStreamAsn::new(&text, eFNP_Default).read().unwrap();
    let scope = CScope::new();
    let loc = CSeq_loc::e_Whole(bioseq.id[0].clone());
    scope.add_bioseq(&Arc::new(bioseq), CObjectManager::kPriority_Default).unwrap();
    vec![SSeqLoc::new(Arc::new(loc), scope)]
}

const SUBJID1: [i64; 6] = [129296, 385145541, 448824824, 510032768, 129295, 677974076];
const SUBJID2: [i64; 2] = [129295, 677974076];
const SCORES1: [f64; 6] = [0.359375, 0.710938, 0.242188, 0.234375, 0.28125, 0.234375];
const SCORES2: [f64; 2] = [0.359375, 0.710938];

fn stats(hit_count: i32, jd_count: i32, jd_oid_count: i32, oids_considered: i32, total_matches: i32) -> BlastKmerStats {
    BlastKmerStats { hit_count, jd_count, jd_oid_count, oids_considered, total_matches, num_sequences: 0 }
}

fn prelim(scores: &[f64], first: u32) -> TBlastKmerPrelimScoreVector {
    scores.iter().enumerate().map(|(i, s)| (first + i as u32, *s)).collect()
}

fn check_scores(results: &CBlastKmerResults, ids: &[i64], scores: &[f64]) {
    assert_eq!(results.get_scores().len(), ids.len());
    for (s, (id, score)) in results.get_scores().iter().zip(ids.iter().zip(scores)) {
        assert_eq!(s.0, gi(&format!("gi|{id}")));
        assert_eq!(s.1, *score);
    }
}

#[test]
fn kmer_results() {
    let stats = stats(3256, 506, 253, 77623, 27);
    let results = CBlastKmerResults::new(Some(gi("gi|129296")), &prelim(&SCORES1, 0), &stats, Some(open_db("nr_test")), &TQueryMessages::default()).unwrap();

    let mut tsl = TSeqLocVector::new();
    results.get_tsl(&mut tsl, &CScope::new());
    assert_eq!(tsl.len(), 6);
    for (t, id) in tsl.iter().zip(SUBJID1) {
        assert_eq!(*t.seqloc.get_id().unwrap(), gi(&format!("gi|{id}")));
    }
    check_scores(&results, &SUBJID1, &SCORES1);
    assert_eq!(*results.get_stats(), stats);
}

#[test]
fn kmer_results_set() {
    let vec_set = [prelim(&SCORES1, 0), prelim(&SCORES2, 4)];
    let id_vec = [Some(gi("gi|129296")), Some(gi("gi|129295"))];
    let stats_vec = [stats(3256, 506, 253, 77623, 27), stats(3255, 505, 255, 77625, 25)];
    let errs = TSearchMessages(vec![TQueryMessages::default(); 2]);
    let result_set = CBlastKmerResultsSet::from_results(&id_vec, &vec_set, &stats_vec, Some(open_db("nr_test")), &errs).unwrap();
    assert_eq!(result_set.get_num_queries(), 2);

    check_scores(result_set.at(0), &SUBJID1, &SCORES1);
    assert_eq!(*result_set.at(0).get_stats(), stats_vec[0]);
    check_scores(result_set.at(1), &SUBJID2, &SCORES2);

    // Check that call by Seq-id works.
    assert!(result_set.by_id(&gi("gi|129296")).unwrap().is_some());
    assert!(result_set.by_id(&gi("gi|555")).unwrap().is_none());
}

#[test]
fn kmer_results_set_push_back() {
    let seqdb = open_db("nr_test");
    let errs = TQueryMessages::default();
    let stats1 = stats(3256, 506, 253, 77623, 27);
    let results1 = CBlastKmerResults::new(Some(gi("gi|129296")), &prelim(&SCORES1, 0), &stats1, Some(seqdb.clone()), &errs).unwrap();
    let stats2 = stats(3255, 505, 255, 77625, 25);
    let results2 = CBlastKmerResults::new(Some(gi("gi|129295")), &prelim(&SCORES2, 4), &stats2, Some(seqdb), &errs).unwrap();
    let mut result_set = CBlastKmerResultsSet::new();
    result_set.push_back(Rc::new(results1));
    result_set.push_back(Rc::new(results2));
    assert_eq!(result_set.get_num_queries(), 2);

    check_scores(result_set.at(0), &SUBJID1, &SCORES1);
    assert_eq!(*result_set.at(0).get_stats(), stats1);
    check_scores(result_set.at(1), &SUBJID2, &SCORES2);
}

#[test]
fn search_with_bad_database() {
    let e = CBlastKmer::from_db_name(&query("129295.stdaa")[0], Arc::new(CBlastKmerOptions::new()), &b"JUNK".to_vec()).err().unwrap();
    assert_eq!(e.class, "CSeqDBException");
}

fn s_get_random_numbers(num_hashes: usize) -> (Vec<u32>, Vec<u32>) {
    let (mut a, mut b) = (vec![], vec![]);
    let mut random = CRandom::from_seed(1);
    for _ in 0..num_hashes {
        a.push(loop {
            let x = random.get_rand();
            if x != 0 {
                break x;
            }
        });
        b.push(random.get_rand());
    }
    (a, b)
}

fn queryseq_stdaa() -> Vec<u8> {
    let eaa = b"MDSISVTNAKFCFDVFNEMKVHHVNENILYCPLSILTALAMVYLGARGNTESQMKKVLHFDSITGAGSTTDSQCGSSEYV\
HNLFKELLSEITRPNATYSLEIADKLYVDKTFSVLPEYLSCARKFYTGGVEEVNFKTAAEEARQLINSWVEKETNGQIKD\
LLVSSSIDFGTTMVFINTIYFKGIWKIAFNTEDTREMPFSMTKEESKPVQMMCMNNSFNVATLPAEKMKILELPYASGDL";
    let mut stdaa = vec![];
    CSeqConvert::convert(eaa, CSeqUtil::e_Ncbieaa, 0, eaa.len() as u32, &mut stdaa, CSeqUtil::e_Ncbistdaa).unwrap();
    stdaa
}

#[test]
fn check_query_hashes() {
    let (a, b) = s_get_random_numbers(128);
    let mut seq_hash = vec![];
    minhash_query(&queryseq_stdaa(), &mut seq_hash, 128, &a, &b, 0, 5, 0, 150);
    assert_eq!(seq_hash.len(), 2);
    assert_eq!(seq_hash[0].len(), 128);
    assert_eq!([0, 1, 63, 83].map(|i| seq_hash[0][i]), [529895, 798115, 90979, 336201]);

    let mut lsh_hash_vec = vec![];
    get_lsh_hashes(&seq_hash, &mut lsh_hash_vec, 64, 2);
    assert_eq!(lsh_hash_vec[0][..13], [973119, 1097197, 1157729, 1681152, 1913970, 1933659, 2018075, 2123893, 2355301, 2800673, 2940688, 2941967, 3535701]);
}

#[test]
fn check_query_hashes_version3() {
    let mut seq_hash = vec![];
    minhash_query2(&queryseq_stdaa(), &mut seq_hash, 5, 32, 0, &[], 150);
    assert_eq!(seq_hash.len(), 2);
    assert_eq!(seq_hash[0].len(), 32);
    assert_eq!([0, 1, 2, 15].map(|i| seq_hash[0][i]), [2683052, 26519505, 45619224, 396863844]);
    assert!(seq_hash[1][0] < seq_hash[0][1]);
    assert!(seq_hash[1][1] < seq_hash[0][2]);
    assert!(seq_hash[1][3] < seq_hash[0][31]);

    let mut lsh_hash_vec = vec![];
    get_lsh_hashes5(&seq_hash, &mut lsh_hash_vec, 32, 2);
    assert_eq!(lsh_hash_vec[0][..13], [700168, 1293774, 1377419, 1712432, 1819660, 2314660, 2484152, 2944352, 2951476, 3273866, 3625878, 3709806, 3837843]);
}

fn s_get_num_lsh_hits(mhfile: &CMinHashFile) -> usize {
    assert_eq!(0x1000001, mhfile.get_lsh_size());
    (0..mhfile.get_lsh_size() as usize - 1).filter(|i| mhfile.get_lsh(*i).unwrap() != 0).count()
}

/// Indexes are written to the working directory, which all tests share.
fn in_directory(dir: &std::path::Path, f: impl FnOnce()) {
    static DIRECTORY: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _one = DIRECTORY.lock().unwrap_or_else(|e| e.into_inner());
    std::env::set_current_dir(dir).unwrap();
    f();
    std::env::set_current_dir(std::env::temp_dir()).unwrap();
}

/// The tests that make an index: BuildIndex, BuildIndexRepeats, BuildIndexNotValidSequence, BuildIndexWidth4Kmer4, BuildIndexFewerBands,
/// BuildIndex10letterAlphabet and BuildIndex10letterVersion3. They write files of the same names to the working directory.
#[test]
fn build_index() {
    let work = std::env::temp_dir().join(format!("proteinkmer_unit_{}", std::process::id()));
    std::fs::create_dir_all(&work).unwrap();
    in_directory(&work, build_indexes);
    std::fs::remove_dir_all(work).unwrap();
}

fn build_indexes() {
    let build = |db: &str, args: &SBuildIndexArgs| -> Result<CMinHashFile, CException> {
        CBlastKmerBuildIndex::new(open_db(db), args).build(1).unwrap();
        CMinHashFile::new(&db.as_bytes().to_vec())
    };
    let default = SBuildIndexArgs::default();
    let cases = [
        ("nr_test", default.clone(), 187),
        ("XP_001468867", default.clone(), 213),
        ("nr_test", SBuildIndexArgs { kmer_size: 4, compress: 4, ..default.clone() }, 172),
        ("nr_test", SBuildIndexArgs { kmer_size: 4, num_hash_fct: 64, ..default.clone() }, 339),
        ("nr_test", SBuildIndexArgs { alphabet: 1, ..default.clone() }, 173),
        ("nr_test", SBuildIndexArgs { samples: 30, alphabet: 1, version: 3, ..default.clone() }, 563),
    ];
    for (db, args, lsh_counts) in cases {
        let mhfile = build(db, &args).unwrap();
        assert_eq!(args.num_hash_fct, mhfile.get_num_hashes());
        assert_eq!(args.compress, mhfile.get_data_width());
        assert_eq!(args.kmer_size, mhfile.get_kmer_size());
        assert_eq!(args.alphabet, mhfile.get_alphabet());
        assert_eq!(args.version, mhfile.get_version());
        assert_eq!(lsh_counts, s_get_num_lsh_hits(&mhfile));
        if args.version == 3 {
            assert_eq!(312, mhfile.get_lsh_start());
            assert_eq!(150, mhfile.get_chunk_size());
        }
    }
    assert_eq!(build("manyXs", &default).err().unwrap().class, "CMinHashException");
}

/// BLAST-B081
#[test]
fn damaged_index() {
    let work = std::env::temp_dir().join(format!("proteinkmer_damaged_{}", std::process::id()));
    std::fs::create_dir_all(&work).unwrap();
    let path = |ext: &str| work.join(format!("t.{ext}"));
    let search = || {
        let name = work.join("t").to_str().unwrap().as_bytes().to_vec();
        CBlastKmer::new(&query("129295.ncbieaa"), Arc::new(CBlastKmerOptions::new()), open_db("nr_test"), &name).unwrap().run().map(|_| ())
    };
    for version in [1, 2, 3] {
        let args = SBuildIndexArgs { version, samples: if version == 2 { 30 } else { 0 }, alphabet: (version == 3) as i32, ..SBuildIndexArgs::default() };
        in_directory(&work, || CBlastKmerBuildIndex::new(open_db("nr_test"), &args).build(1).ok().unwrap());
        let (index, data) = (std::fs::read(work.join("nr_test.pki")).unwrap(), std::fs::read(work.join("nr_test.pkd")).unwrap());
        std::fs::write(path("pkd"), &data).unwrap();
        std::fs::write(path("pki"), &index).unwrap();
        search().ok().unwrap();
        for len in [0, 1, 40, 55, 60, 200, 400, 5000, index.len() / 2] {
            std::fs::write(path("pki"), &index[..len]).unwrap();
            assert_eq!(search().err().unwrap().class, "CMinHashException", "version {version}, {len} bytes");
        }
        // each number of the header
        std::fs::write(path("pki"), &index).unwrap();
        for field in 0..14 {
            for value in [-1i32, 0, 1, 7, i32::MAX, i32::MIN] {
                let file = std::fs::OpenOptions::new().write(true).open(path("pki")).unwrap();
                file.write_all_at(&value.to_ne_bytes(), 4 * field as u64).unwrap();
                let _ = search();
                file.write_all_at(&index[..56], 0).unwrap();
            }
        }
        for len in [1, 3] {
            std::fs::write(path("pkd"), &data[..len]).unwrap();
            let _ = search();
        }
    }
    std::fs::remove_dir_all(&work).unwrap();
}

#[test]
fn check_empty_index_name() {
    assert_eq!(CMinHashFile::new(&vec![]).err().unwrap().class, "CMinHashException");
}

#[test]
fn check_no_index() {
    let kmersearch = CBlastKmer::new(&query("129295.ncbieaa"), Arc::new(CBlastKmerOptions::new()), open_db("XP_001468867"), &vec![]).unwrap();
    assert_eq!(kmersearch.run().err().unwrap().class, "CFileException");
}

#[test]
fn check_option_validation() {
    let mut opts = CBlastKmerOptions::new();
    opts.set_thresh(0.1);
    assert_eq!(opts.get_thresh(), 0.1);
    opts.set_min_hits(373);
    assert_eq!(opts.get_min_hits(), 373);
    opts.set_num_target_seqs(234);
    assert_eq!(opts.get_num_target_seqs(), 234);
    assert!(opts.validate());
    opts.set_min_hits(0);
    assert!(opts.validate());
    opts.set_thresh(-0.707);
    assert!(!opts.validate());
    opts.set_min_hits(-1);
    assert!(!opts.validate());
}

#[test]
fn bad_options_throw() {
    let mut options = CBlastKmerOptions::new();
    options.set_thresh(1.3);
    let e = CBlastKmer::new(&query("129295.stdaa"), Arc::new(options), open_db("nr_test"), &vec![]).err().unwrap();
    assert_eq!(e.class, "CException");
}
