//! algo/blast/proteinkmer/blastkmerutils: KMERs of a sequence, their minimum hash values (signatures), and the search of an index for
//! similar signatures.
use super::mhfile::CMinHashFile;
use super::pearson::*;
use ncbi_toolkit::STR;
use crate::algo::blast::core::blast_def::BlastSeqLoc;
use crate::algo::blast::core::blast_encoding::AMINOACID_TO_NCBISTDAA;
use crate::algo::blast::core::blast_filter::blast_seq_loc_free;
use crate::algo::blast::core::blast_message::*;
use crate::algo::blast::core::blast_seg::*;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::CSeq_id;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::CSeqDB;
use ncbi_toolkit::util::random_gen::CRandom;
use ncbi_toolkit::util::range::TSeqRange;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Mutex;

/// From http://primes.utm.edu/lists/small/millions
pub const PKMER_PRIME: u32 = 1048583;

/// Structure for ancillary data on KMER search.
/// Describes how many hits were examined etc.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BlastKmerStats {
    /// How many hits to the hash array were there?
    pub hit_count: i32,
    /// How often was the Jaccard distance calculated.
    pub jd_count: i32,
    /// How many OIDs was the Jaccard distance calculated for.
    pub jd_oid_count: i32,
    /// How many OIDs were considered as candidates.
    pub oids_considered: i32,
    /// How many matches returned.
    pub total_matches: i32,
    /// Number of database sequences considered (in this volume)
    pub num_sequences: i32,
}

#[derive(Debug, Clone)]
pub struct SBlastKmerParameters {
    /// Number of hash functions per signature
    pub num_hashes: i32,
    /// Number of values sampled from signature.
    pub rows_per_band: i32,
    /// Number of samples of query signature are made?
    pub samples: i32,
    /// number of letters in KMER.
    pub kmer_num: i32,
    /// 15 or 10 letter alphabet (0 for 15, 1 for 10).
    pub alphabet_choice: i32,
    /// Version of index used (0 indicates default).
    pub version: i32,
    /// size of a query chunk to process (default is 150).
    pub chunk_size: i32,
}

/// Vector of pairs of database OIDs and scores.
/// ONLY for use during KMER search, not presentation of results
/// or communication with other modules (BLAST or not).
pub type TBlastKmerPrelimScoreVector = Vec<(u32, f64)>;

#[derive(Clone)]
pub struct SOneBlastKmerSearch {
    /// Seqid of the query.
    pub q_seqid: Option<CSeq_id>,
    /// Hashes for one query (multiple chunks)
    pub query_hash: Vec<Vec<u32>>,
    /// LSH Hashes for one query (multiple chunks)
    pub query_lsh_hash: Vec<Vec<u32>>,
    /// Scores for one query
    pub score_vector: Vec<TBlastKmerPrelimScoreVector>,
    /// Stats for one query
    pub kmer_stats_vector: Vec<BlastKmerStats>,
    /// Status of the query (0 is good, otherwise an error has occurred)
    pub status: i32,
    /// Error or warning (only use if status is non-zero).
    pub severity: EBlastSeverity,
    /// Error description
    pub err_description: string,
}

impl SOneBlastKmerSearch {
    /// `num_files`: Number of (alias) files to search
    pub fn new(num_files: i32) -> Self {
        SOneBlastKmerSearch {
            q_seqid: None,
            query_hash: vec![],
            query_lsh_hash: vec![],
            score_vector: vec![vec![]; num_files as usize],
            kmer_stats_vector: vec![BlastKmerStats::default(); num_files as usize],
            status: 0,
            severity: eBlastSevInfo,
            err_description: string::new(),
        }
    }
}

static randMutex: Mutex<()> = Mutex::new(());

/// universal hashing mod 1048583.
///
/// The original has this and `FNV_hash` here and in blastkmerindex.cpp.
#[inline]
pub(super) fn uhash(x: u64, a: u64, b: u64) -> u32 {
    let p = PKMER_PRIME;
    (a.wrapping_mul(x).wrapping_add(b) % p as u64) as u32
}

/// FNV hash, see http://www.isthe.com/chongo/tech/comp/fnv/index.html
pub(super) fn fnv_hash(num: u32) -> u32 {
    const fnv_prime: u32 = 16777619;
    const fnv_offset_basis: u32 = 2166136261;
    let key = num.to_le_bytes();
    let mut hash = fnv_offset_basis;
    for i in 0..4 {
        hash = hash.wrapping_mul(fnv_prime);
        hash ^= key[i] as u32;
    }
    hash
}

/// estimate Jaccard similarity using minhashes
#[inline]
fn estimate_jaccard(query_hash: &[u32], subject: &[u32], num_hashes: i32) -> f64 {
    let mut score = 0;

    // help the compiler vectorize
    let a = &query_hash[..num_hashes as usize];
    let b = &subject[..num_hashes as usize];

    for h in 0..num_hashes as usize {
        if a[h] == b[h] {
            score += 1;
        }
    }

    score as f64 / num_hashes as f64
}

/// estimate Jaccard similarity with one hash function
#[inline]
fn estimate_jaccard2(query_hash: &[u32], subject: &[u32], num_hashes: i32) -> f64 {
    let mut score = 0;

    let a = &query_hash[..num_hashes as usize];
    let b = &subject[..num_hashes as usize];

    let mut bindex = 0;
    for h in 0..num_hashes as usize {
        while bindex < num_hashes as usize && a[h] > b[bindex] {
            bindex += 1;
        }
        if bindex == num_hashes as usize {
            break;
        }

        if a[h] == b[bindex] {
            score += 1;
        }
    }

    score as f64 / num_hashes as f64
}

/// Simplified version of BlastKmerGetKmerSet.  Intended
/// for gathering statistics on KMERS in the database.
///
/// `kmer_count` counts the population of different KMERS, `kmer_count_plus` that of KMERS one longer than `kmer_num`;
/// `per_query`: Count kmers per query or total in database.
pub fn blast_kmer_get_kmer_set_stats(query_sequence: &string, kmer_num: i32, kmer_count: &mut BTreeMap<string, i32>, kmer_count_plus: &mut BTreeMap<string, i32>, alphabet_choice: i32, per_query: bool) -> BTreeSet<u32> {
    // the set of unique kmers
    let mut kmer_set = BTreeSet::new();
    let mut trans_table = vec![];
    blast_kmer_get_compressed_translation_table(&mut trans_table, alphabet_choice);

    let seq_length = query_sequence.len() as i32;
    let query = query_sequence;

    // bail out if the sequence is too short
    if seq_length < kmer_num {
        return kmer_set;
    }

    let mut kmer_count_priv: BTreeMap<string, i32> = BTreeMap::new();
    let mut kmer_count_plus_priv: BTreeMap<string, i32> = BTreeMap::new();

    for i in 0..seq_length - kmer_num + 1 {
        // compute its index
        let mut index: u32 = 0;
        for kindex in 0..kmer_num {
            // Check for X in the kmer
            if query[(i + kindex) as usize] == 21 {
                index = 0;
                break;
            }
            index <<= 4;
            index = index.wrapping_add(trans_table[query[(i + kindex) as usize] as usize] as u32);
        }

        if index != 0 {
            kmer_set.insert(index);
        }

        if index != 0 {
            let kmer_str = STR!(index.to_string(), " ");
            *kmer_count_priv.entry(kmer_str).or_insert(0) += 1;
        }
        if index != 0 && i < seq_length - kmer_num && query[(i + kmer_num) as usize] != 21 {
            let index_short = index as i32;
            index <<= 4;
            index = index.wrapping_add(trans_table[query[(i + kmer_num) as usize] as usize] as u32);
            let kmer_str = STR!(index.to_string(), " ", index_short.to_string());
            *kmer_count_plus_priv.entry(kmer_str).or_insert(0) += 1;
        }
    }
    if per_query {
        for i in kmer_count_priv {
            *kmer_count.entry(i.0).or_insert(0) += 1;
        }
        for i in kmer_count_plus_priv {
            *kmer_count_plus.entry(i.0).or_insert(0) += 1;
        }
    } else {
        for i in kmer_count_priv {
            *kmer_count.entry(i.0).or_insert(0) += i.1;
        }
        for i in kmer_count_plus_priv {
            *kmer_count_plus.entry(i.0).or_insert(0) += i.1;
        }
    }
    kmer_set
}

/// Get KMERs for a given sequence using a compressed alphabet.
///
/// `do_seg`: Should the sequence be segged (not recommended); `range`: portion of sequence to be processed;
/// `alphabet_choice`: 0 is 15 letter, 1 is 10 letter alphabet
pub fn blast_kmer_get_kmer_set(query_sequence: &string, do_seg: bool, range: &TSeqRange, kmer_num: i32, alphabet_choice: i32) -> BTreeSet<u32> {
    // the set of unique kmers
    let mut kmer_set = BTreeSet::new();
    let mut trans_table = vec![];
    blast_kmer_get_compressed_translation_table(&mut trans_table, alphabet_choice);

    let seq_length = query_sequence.len() as i32;
    let query = query_sequence;

    // bail out if the sequence is too short
    if seq_length < kmer_num {
        return kmer_set;
    }

    let chunk_length = range.get_length() as i32;
    let mut query_private = vec![0u8; chunk_length as usize];
    let mut private_index = 0;
    let mut i = range.get_from();
    while i <= range.get_to() {
        query_private[private_index] = query[i as usize];
        i += 1;
        private_index += 1;
    }

    // filter the query to remove overrepresented regions
    if do_seg {
        unsafe {
            let sp = seg_parameters_new_aa();
            let mut seq_locs: *mut BlastSeqLoc = std::ptr::null_mut();
            seq_buffer_seg(query_private.as_mut_ptr(), chunk_length, 0, sp, &mut seq_locs);
            seg_parameters_free(sp);
            // mask out low complexity regions with X residues
            let mut itr = seq_locs;
            while !itr.is_null() {
                for i in (*(*itr).ssr).left..=(*(*itr).ssr).right {
                    query_private[i as usize] = 21;
                }
                itr = (*itr).next;
            }
            blast_seq_loc_free(seq_locs);
        }
    }

    for i in 0..chunk_length - kmer_num + 1 {
        // compute its index
        let mut index: u32 = 0;
        for kindex in 0..kmer_num {
            // Check for X in the kmer
            if query_private[(i + kindex) as usize] == 21 {
                index = 0;
                break;
            }
            index <<= 4;
            index = index.wrapping_add(trans_table[query_private[(i + kindex) as usize] as usize] as u32);
        }

        if index != 0 {
            kmer_set.insert(index);
        }
    }

    kmer_set
}

/// Get KMERs for a given sequence using a compressed alphabet.
/// This version can read in overrepresented KMERs and extend them by one.
pub fn blast_kmer_get_kmer_set2(query_sequence: &string, range: &TSeqRange, kmer_num: i32, alphabet_choice: i32, bad_mers: &[i32]) -> BTreeSet<u32> {
    // the set of unique kmers
    let mut kmer_set = BTreeSet::new();
    let mut trans_table = vec![];
    blast_kmer_get_compressed_translation_table(&mut trans_table, alphabet_choice);

    let seq_length = query_sequence.len() as i32;
    let query = query_sequence;

    // bail out if the sequence is too short
    if seq_length < kmer_num {
        return kmer_set;
    }

    let chunk_length = range.get_length() as i32;
    let mut query_private = vec![0u8; chunk_length as usize];
    let mut private_index = 0;
    let mut i = range.get_from();
    while i <= range.get_to() {
        query_private[private_index] = query[i as usize];
        i += 1;
        private_index += 1;
    }

    for i in 0..chunk_length - kmer_num + 1 {
        // compute its index
        let mut index: u32 = 0;
        for kindex in 0..kmer_num {
            // Check for X in the kmer
            if query_private[(i + kindex) as usize] == 21 {
                index = 0;
                break;
            }
            index <<= 4;
            index = index.wrapping_add(trans_table[query_private[(i + kindex) as usize] as usize] as u32);
        }

        if index != 0 {
            if i < chunk_length - kmer_num && !bad_mers.is_empty() {
                let it = bad_mers.iter().any(|m| *m as u32 == index);
                if it && i < chunk_length - 1 {
                    index <<= 4;
                    index = index.wrapping_add(trans_table[query_private[(i + kmer_num) as usize] as usize] as u32);
                }
            }
            kmer_set.insert(index);
        }
    }

    kmer_set
}

/// Creates translation table for compressed alphabets
///
/// `alphabet_choice`: 0 is 15 letter, 1 is 10 letter alphabet
pub fn blast_kmer_get_compressed_translation_table(trans_table: &mut Vec<u8>, alphabet_choice: i32) {
    const kAlphabetLen: usize = 28;
    // Compressed alphabets taken from
    // Shiryev et al.(2007),  Bioinformatics, 23:2949-2951
    const kCompAlphabets: [&[u8]; 2] = [
        // 23-to-15 letter compressed alphabet. Based on SE_B(14)
        b"ST IJV LM KR EQZ A G BD P N F Y H C W",
        // 23-to-10 letter compressed alphabet. Based on SE-V(10)
        b"IJLMV AST BDENZ KQR G FY P H C W",
    ];

    // Use second alphabet only
    let trans_string = kCompAlphabets[alphabet_choice as usize];

    let mut compressed_letter: u32 = 1; // this allows for gaps
    trans_table.clear();
    trans_table.resize(kAlphabetLen + 1, 0);
    for i in 0..trans_string.len() {
        if trans_string[i].is_ascii_whitespace() {
            compressed_letter += 1;
        } else if trans_string[i].is_ascii_alphabetic() {
            let aa_letter = AMINOACID_TO_NCBISTDAA[trans_string[i] as usize];

            debug_assert!((aa_letter as usize) < trans_table.len());
            trans_table[aa_letter as usize] = compressed_letter as u8;
        }
    }
}

/// Breaks a sequences up into chunks if the sequences is above a certain length.
/// Each chunk has an overlap with the adjoining chunks.
/// Breaking sequences up into chunks makes the minhash procedure much more
/// effective two sequences of different lengths are being compared.
///
/// Returns the number of chunks.  Should be integer more than zero.
pub fn blast_kmer_break_up_sequence(length: i32, range_v: &mut Vec<TSeqRange>, mut chunk_size: i32) -> i32 {
    let mut num_chunks;
    let mut new_chunk_size;
    const kOverlap: i32 = 50;
    // Adjust chunk size so chunks are all about same length.
    if length <= chunk_size {
        num_chunks = 1;
        new_chunk_size = length;
    } else {
        if chunk_size <= kOverlap {
            num_chunks = 1;
        } else {
            num_chunks = 1.max((length - kOverlap) / (chunk_size - kOverlap));
        }
        new_chunk_size = (length + (num_chunks - 1) * kOverlap) / num_chunks;
        if new_chunk_size as f64 > 1.1 * chunk_size as f64 {
            num_chunks += 1;
            new_chunk_size = (length + (num_chunks - 1) * kOverlap) / num_chunks;
        }
    }
    chunk_size = new_chunk_size;

    let mut last: u32 = 0;
    for _ in 0..num_chunks {
        let mut end = last.wrapping_add(chunk_size as u32);
        end = end.min((length - 1) as u32);
        let mut range = TSeqRange::default();
        range.set_from(last);
        range.set_to(end);
        range_v.push(range);
        last = last.wrapping_add(chunk_size as u32).wrapping_sub(kOverlap as u32);
    }
    num_chunks
}

/// Calculates the number of differences between two minhash arrays.
/// Used to decide whether two arrays are similar enough.  The assumption
/// is made that both arrays are of the same size.
pub fn blast_kmer_get_distance(minhash1: &[u32], minhash2: &[u32]) -> i32 {
    let mut distance = 0;
    let num_hashes = minhash1.len();
    for index in 0..num_hashes {
        if minhash1[index] != minhash2[index] {
            distance += 1;
        }
    }
    distance
}

/// Hash the query for the minimum values, one hash function (`a` and `b`) for each value
pub fn minhash_query(query: &string, seq_hash: &mut Vec<Vec<u32>>, num_hashes: i32, a: &[u32], b: &[u32], do_seg: i32, kmer_num: i32, alphabet_choice: i32, chunk_size: i32) -> bool {
    let mut kmers_found = false; // return value;
    let seq_length = query.len() as i32;
    let mut range_v = vec![];
    let chunk_num = blast_kmer_break_up_sequence(seq_length, &mut range_v, chunk_size);
    seq_hash.resize(chunk_num as usize, vec![]);
    let seg = do_seg > 0;
    let num_hashes = num_hashes as usize;

    let mut idx_tmp = vec![0u32; num_hashes];
    let mut hash_tmp = vec![0u32; num_hashes];
    for (chunk_iter, iter) in range_v.iter().enumerate() {
        seq_hash[chunk_iter].resize(num_hashes, 0);
        let seq_kmer = blast_kmer_get_kmer_set(query, seg, iter, kmer_num, alphabet_choice);
        if seq_kmer.is_empty() {
            continue;
        }

        kmers_found = true;

        for h in 0..num_hashes {
            hash_tmp[h] = 0xffffffff;
            idx_tmp[h] = 0xffffffff;
        }

        // for each kmer in the sequence,
        for i in &seq_kmer {
            // compute hashes and track their minima
            for h in 0..num_hashes {
                let hashval = uhash(*i as u64, a[h] as u64, b[h] as u64);

                if hashval < hash_tmp[h] {
                    hash_tmp[h] = hashval;
                    idx_tmp[h] = *i;
                }
            }
        } // end each kmer

        // save the kmers with the minimum hash values
        for h in 0..num_hashes {
            seq_hash[chunk_iter][h] = idx_tmp[h];
        }
    }
    kmers_found
}

/// Hash of kmers by one hash function
///
/// `seq_hash`: hash values for all kmers; `num_hashes`: number of hashes in a signature; `bad_mers`: Overrepresented KMERS
pub fn minhash_query2(query: &string, seq_hash: &mut Vec<Vec<u32>>, kmer_num: i32, num_hashes: i32, alphabet_choice: i32, bad_mers: &[i32], chunk_size: i32) -> bool {
    let mut kmers_found = false; // return value;
    let seq_length = query.len() as i32;
    let mut range_v = vec![];
    let chunk_num = blast_kmer_break_up_sequence(seq_length, &mut range_v, chunk_size);
    seq_hash.resize(chunk_num as usize, vec![]);

    let mut hash_values: Vec<u32> = vec![];
    for (chunk_iter, iter) in range_v.iter().enumerate() {
        hash_values.clear();
        seq_hash[chunk_iter].resize(num_hashes as usize, 0);
        let seq_kmer = blast_kmer_get_kmer_set2(query, iter, kmer_num, alphabet_choice, bad_mers);
        if seq_kmer.is_empty() {
            continue;
        }

        kmers_found = true;

        // for each kmer in the sequence,
        for i in &seq_kmer {
            let hashval = fnv_hash(*i);
            hash_values.push(hashval);
        } // end each kmer
        if hash_values.len() < num_hashes as usize {
            let rem = 1 + num_hashes - hash_values.len() as i32;
            let hashval = 0xffffffff; // Fill in empties
            for _ in 0..rem {
                hash_values.push(hashval);
            }
        }
        hash_values.sort_unstable();

        // save the kmers with the minimum hash values
        for h in 0..num_hashes as usize {
            seq_hash[chunk_iter][h] = hash_values[h];
        }
    }
    kmers_found
}

/// Find candidate matches with LSH (based on array in index)
pub fn get_lsh_hashes(query_hash: &[Vec<u32>], lsh_hash_vec: &mut Vec<Vec<u32>>, num_bands: i32, rows_per_band: i32) {
    let num_chunks = query_hash.len();
    let rows_per_band = rows_per_band as usize;
    for n in 0..num_chunks {
        let mut lsh_chunk_vec = vec![];
        for b in 0..num_bands as usize {
            // LSH
            let mut key = [0u8; 9];
            for r in 0..rows_per_band {
                let temp_hash = query_hash[n][b * rows_per_band + r];
                key[r * 4..r * 4 + 4].copy_from_slice(&temp_hash.to_le_bytes());
            }
            key[8] = b as u8;
            let foo = do_pearson_hash(&key);
            lsh_chunk_vec.push(foo);
        }
        lsh_chunk_vec.sort_unstable();
        lsh_hash_vec.push(lsh_chunk_vec);
    }
}

/// Gets the LSH hash for one hash function.
pub fn get_lsh_hashes5(query_hash: &[Vec<u32>], lsh_hash_vec: &mut Vec<Vec<u32>>, num_hashes: i32, num_rows: i32) {
    let num_chunks = query_hash.len();
    let num_hash_max = num_hashes - num_rows + 1;
    let num_rows = num_rows as usize;

    for n in 0..num_chunks {
        let mut lsh_chunk_vec = vec![];
        for b in 0..num_hash_max {
            // LSH
            let mut key = [0u8; 8];
            for r in 0..num_rows {
                let temp_hash = query_hash[n][b as usize + r];
                key[r * 4..r * 4 + 4].copy_from_slice(&temp_hash.to_le_bytes());
            }
            let foo = do_pearson_hash(&key[..4 * num_rows]);
            lsh_chunk_vec.push(foo);
        }

        for b in 0..num_hash_max - 1 {
            let mut key = [0u8; 8];
            for r in 0..num_rows {
                let temp_hash = query_hash[n][b as usize + 2 * r];
                key[r * 4..r * 4 + 4].copy_from_slice(&temp_hash.to_le_bytes());
            }
            let foo = do_pearson_hash(&key[..4 * num_rows]);
            lsh_chunk_vec.push(foo);
        }
        lsh_chunk_vec.sort_unstable();
        lsh_hash_vec.push(lsh_chunk_vec);
    }
}

/// Get the random numbers for the hash function.
pub fn get_random_numbers(a: &mut [u32], b: &mut [u32], num_hashes: i32) {
    let _guard = randMutex.lock().unwrap_or_else(|e| e.into_inner());
    let mut random = CRandom::from_seed(1); // Always have the same random numbers.
    for i in 0..num_hashes as usize {
        loop {
            a[i] = random.get_rand() % PKMER_PRIME;
            if a[i] != 0 {
                break;
            }
        }

        b[i] = random.get_rand() % PKMER_PRIME;
    }
}

/// Function to read in KValues for Buhler approach
pub fn get_k_values(kvector: &mut Vec<Vec<i32>>, k_value: i32, l_value: i32, array_size: i32) {
    let _guard = randMutex.lock().unwrap_or_else(|e| e.into_inner());
    let mut random = CRandom::from_seed(10);
    for _ in 0..l_value {
        let mut ktemp = vec![];
        for _ in 0..k_value {
            // the cast to one byte comes before the remainder
            let temp = (random.get_rand() as u8 as i32 % array_size) as u8;
            ktemp.push(temp as i32);
        }
        kvector.push(ktemp);
    }
}

/// Find candidate matches with LSH.
/// Based on article by Buhler (PMID:11331236) but applied to our arrays
/// of hash functions rather than sequences.
pub fn get_lsh_hashes2(query_hash: &[Vec<u32>], lsh_hash_vec: &mut Vec<Vec<u32>>, num_k: i32, num_l: i32, kvector: &[Vec<i32>]) {
    let max = 4 * num_k as usize + 1;
    let mut key = vec![0u8; max];
    let num_chunks = query_hash.len();
    for n in 0..num_chunks {
        let mut lsh_chunk_vec = vec![];
        for r in 0..num_l as usize {
            for i in 0..num_k as usize {
                let temp_index = kvector[r][i];
                let temp_hash = query_hash[n][temp_index as usize];
                key[i * 4..i * 4 + 4].copy_from_slice(&temp_hash.to_le_bytes());
            }
            key[max - 1] = r as u8;
            let foo = do_pearson_hash(&key);
            lsh_chunk_vec.push(foo);
        }
        lsh_chunk_vec.sort_unstable();
        lsh_hash_vec.push(lsh_chunk_vec);
    }
}

/// Find candidate matches with LSH (based on array in index)
///
/// # Safety
/// `lsh_array` is that of a KMER index.
pub unsafe fn get_lsh_match_from_hash(query_lsh_hash: &[Vec<u32>], lsh_array: *const u64, candidates: &mut [BTreeSet<u32>]) {
    let num = query_lsh_hash.len();
    for i in 0..num {
        for iter in &query_lsh_hash[i] {
            if unsafe { *lsh_array.add(*iter as usize) } != 0 {
                candidates[i].insert(*iter);
            }
        }
    }
}

/// Hashes the values of the query's signatures like those in the index, if it has fewer than four bytes for each.
fn s_hash_hash_query(query_hash: &[Vec<u32>], query_hash_hash: &mut Vec<Vec<u32>>, compress: i32, version: i32) {
    let num_chunks = query_hash.len();
    const kBig: u32 = 0xffffffff;
    for n in 0..num_chunks {
        let mut tmp_hash = vec![];
        for i in &query_hash[n] {
            let hash_value = if compress == 2 {
                pearson_hash_int2short(*i, kSeed1, kSeed2) as i32
            } else if compress == 1 {
                pearson_hash_int2byte(*i, kSeed1) as i32
            } else {
                *i as i32
            };

            if version == 3 && *i == kBig {
                if compress == 2 {
                    tmp_hash.push(0xffff);
                } else if compress == 1 {
                    tmp_hash.push(0xff);
                } else {
                    tmp_hash.push(kBig);
                }
            } else {
                tmp_hash.push(hash_value as u32);
            }
        }

        if version == 3 {
            // kBig et al gets sorted to the end anyway.
            tmp_hash.sort_unstable();
        }

        query_hash_hash.push(tmp_hash);
    }
}

/// find candidate matches with LSH
///
/// # Safety
/// `lsh` is the array of `mhfile`.
pub unsafe fn neighbor_query(
    query_hash: &[Vec<u32>],
    lsh: *const u64,
    candidates: &[BTreeSet<u32>],
    mhfile: &CMinHashFile,
    num_hashes: i32,
    min_hits: i32,
    thresh: f64,
    score_vector: &mut TBlastKmerPrelimScoreVector,
    kmer_stats: &mut BlastKmerStats,
    kmer_ver: i32,
) {
    let num_chunks = query_hash.len();
    let mut candidate_oids: Vec<Vec<u32>> = vec![vec![]; num_chunks];
    for num in 0..num_chunks {
        for i in &candidates[num] {
            unsafe {
                let offset = *lsh.add(*i as usize);
                if offset != 0 {
                    let mut index = *i as usize + 1;
                    while *lsh.add(index) == 0 {
                        index += 1;
                    }
                    let read_size = (*lsh.add(index) - offset) / 4;
                    let remaining = read_size as i32;
                    let oid_offset = mhfile.get_hits(offset);
                    let mut index = 0;
                    while index < remaining {
                        let oid = *oid_offset.add(index as usize);
                        candidate_oids[num].push(oid as u32);
                        index += 1;
                    }
                }
            }
        }
    }

    for index in 0..num_chunks {
        kmer_stats.hit_count += candidates[index].len() as i32;
        kmer_stats.oids_considered += candidate_oids[index].len() as i32;
    }

    let mut query_hash_hash = vec![];
    s_hash_hash_query(query_hash, &mut query_hash_hash, mhfile.get_data_width(), mhfile.get_version());

    let mut subject_hash = vec![0u32; num_hashes as usize];

    let mut score_map: BTreeMap<i32, f64> = BTreeMap::new();

    // for each candidate with hits estimate Jaccard distance.
    for n in 0..num_chunks {
        candidate_oids[n].sort_unstable();
        let mut last_oid: i32 = -1;
        let mut oid_count = 1;
        for i in &candidate_oids[n] {
            // check that min_hits criteria satisfied.
            if last_oid as u32 == *i {
                oid_count += 1;
                if min_hits != oid_count {
                    continue;
                }
            } else {
                last_oid = *i as i32;
                oid_count = 1;
                if min_hits > 1 {
                    continue;
                }
            }

            kmer_stats.jd_oid_count += 1;
            let oid = *i as i32;
            let mut subject_oid = 0;
            mhfile.get_min_hits(oid, &mut subject_oid, &mut subject_hash);
            let current_score = if kmer_ver < 3 {
                estimate_jaccard(&query_hash_hash[n], &subject_hash, num_hashes)
            } else {
                estimate_jaccard2(&query_hash_hash[n], &subject_hash, num_hashes)
            };
            kmer_stats.jd_count += 1;
            if current_score < thresh {
                continue;
            }
            let score = score_map.entry(subject_oid).or_insert(current_score);
            if current_score > *score {
                *score = current_score;
            }
        }
    }

    for i in score_map {
        let total_score = i.1;
        if total_score > thresh {
            score_vector.push((i.0 as u32, i.1));
            kmer_stats.total_matches += 1;
        }
    }
}

fn s_blast_kmer_verify_volume(mhfile: &CMinHashFile, error_msg: &mut string, volume: i32) -> i32 {
    let volume = volume.to_string();
    let num_hashes = mhfile.get_num_hashes();
    if num_hashes < 32 {
        *error_msg = STR!("Only ", num_hashes.to_string(), " hashes in volume ", volume);
        return 1;
    }
    let kmer_num = mhfile.get_kmer_size();
    if kmer_num < 4 {
        *error_msg = STR!("Kmer size is only ", kmer_num.to_string(), " in volume ", volume);
        return 1;
    }
    let num_seqs = mhfile.get_num_seqs();
    if num_seqs < 1 {
        *error_msg = STR!("Only ", num_seqs.to_string(), " sequences in volume ", volume);
        return 1;
    }
    let lsh_size = mhfile.get_lsh_size();
    if lsh_size < 1000 {
        *error_msg = STR!("LSH size is only ", lsh_size.to_string(), " in volume ", volume);
        return 1;
    }
    let lsh_array = mhfile.get_lsh_array();
    let mut i = 0;
    while i < lsh_size {
        if unsafe { *lsh_array.add(i as usize) } > 0 {
            break;
        }
        i += 1;
    }
    if i == lsh_size {
        *error_msg = STR!("LSH array is empty in volume ", volume);
        return 1;
    }
    let mut subject_oid = 0;
    let mut hits = vec![];
    mhfile.get_min_hits(3, &mut subject_oid, &mut hits);
    if subject_oid < 0 {
        *error_msg = STR!("Subject OID is less than zero: ", subject_oid.to_string(), " in volume ", volume);
        return 1;
    }
    if hits.len() != num_hashes as usize {
        *error_msg = STR!("Signature array only has only ", hits.len().to_string(), " entries in volume ", volume);
        return 1;
    }
    if mhfile.get_version() == 3 {
        let mut last = 0;
        for iter in &hits {
            if last > *iter {
                *error_msg = STR!("Signature array for version 3 index not in ascending order in volume ", volume);
                return 1;
            }
            last = *iter;
        }
    }
    0
}

/// Verify the integrity of a KMER index. Returns 0 if it is good, or else 1 with the reason in `error_msg`.
pub fn blast_kmer_verify_index(seqdb: &CSeqDB, error_msg: &mut string) -> i32 {
    let mut status = 0;
    let mut kmer_files = vec![];
    seqdb.find_volume_paths(&mut kmer_files, false);
    let num_files = kmer_files.len();

    for i in 0..num_files {
        match CMinHashFile::new(&kmer_files[i]) {
            Ok(mhfile) => status = s_blast_kmer_verify_volume(&mhfile, error_msg, i as i32),
            Err(e) => {
                *error_msg = match e.class {
                    "CMinHashException" | "CFileException" | "CFileErrnoException" => e.get_msg().to_vec(),
                    _ => b"Unknown error".to_vec(),
                };
                status = 1;
            }
        }
        if status != 0 {
            break;
        }
    }
    status
}
