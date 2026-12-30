//! algo/blast/proteinkmer/blastkmerindex: makes the KMER index of a protein database, in files `.pki` and `.pkd` for each volume, which
//! are written to the working directory.
use super::blastkmerutils::*;
use super::mhfile::KMER_LSH_ARRAY_SIZE;
use super::omp_parallel_for;
use super::pearson::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::{CDirEntry, CFileException};
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiOfstream, CNcbiOstream};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::util::sequtil::sequtil::CSeqUtil;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::sync::Arc;

/// Class to build KMER index.
pub struct CBlastKmerBuildIndex {
    /// Number of hash functions.
    m_NumHashFct: i32,
    /// Number of LSH bands.
    m_NumBands: i32,
    /// Number of rows per band
    m_RowsPerBand: i32,
    /// Residues in kmer
    m_KmerSize: i32,
    /// BLAST database.
    m_SeqDB: Arc<CSeqDB>,
    /// Should Seg be run on sequences.
    m_DoSeg: bool,
    /// Number of samples (Buhler only)
    m_Samples: i32,
    /// Compress the arrays for Jaccard matches.
    m_Compress: i32,
    /// 0 for 15 letters, 1 for 10 letters.
    m_Alphabet: i32,
    /// version of index file
    m_Version: i32,
    /// # residues in a chunk.
    m_ChunkSize: i32,
}

/// The default arguments of the constructor of `CBlastKmerBuildIndex`
#[derive(Debug, Clone)]
pub struct SBuildIndexArgs {
    pub kmer_size: i32,
    pub num_hash_fct: i32,
    pub samples: i32,
    pub compress: i32,
    pub alphabet: i32,
    pub version: i32,
    pub chunk_size: i32,
}

impl Default for SBuildIndexArgs {
    fn default() -> Self {
        SBuildIndexArgs { kmer_size: 5, num_hash_fct: 32, samples: 0, compress: 2, alphabet: 0, version: 0, chunk_size: 150 }
    }
}

/// compute kmer set and minhash signature for a query
fn s_minhash_sequences(
    q_oid: u32,
    db: &CSeqDB,
    seq_hash: &mut [Vec<Vec<u32>>],
    num_hashes: i32,
    a: &[u32],
    b: &[u32],
    do_seg: bool,
    kmer_num: i32,
    oid_offset: i32,
    alphabet_choice: i32,
    version: i32,
    chunk_size: i32,
) -> Result<(), CException> {
    let full_oid = q_oid as i32 + oid_offset; // REAL OID in full db, not just volume.
    let seq_length = db.get_seq_length(full_oid)?;
    let mut range_v = vec![];
    let chunk_num = blast_kmer_break_up_sequence(seq_length, &mut range_v, chunk_size);
    let seq_hash = &mut seq_hash[q_oid as usize];
    seq_hash.resize(chunk_num as usize, vec![]); // chunk_num is max number that will be saved.
    let num_hashes = num_hashes as usize;

    let mut chunk_counter = 0;
    let mut query = string::new();
    let mut first_time = true;
    db.get_sequence_as_string_coding(full_oid, CSeqUtil::e_Ncbistdaa, &mut query, TSeqRange::default())?;
    for iter in &range_v {
        let seq_kmer = blast_kmer_get_kmer_set(&query, do_seg, iter, kmer_num, alphabet_choice);

        if seq_kmer.is_empty() {
            continue;
        }

        let mut idx_tmp = vec![0u32; num_hashes];
        let mut hash_tmp = vec![0u32; num_hashes];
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

        if !first_time {
            let distance = blast_kmer_get_distance(&idx_tmp, &seq_hash[chunk_counter]);
            if distance == 0 {
                continue;
            }
            chunk_counter += 1; // Last valid chunk iteration
        } else {
            first_time = false;
        }

        // save the kmers with the minimum hash values
        seq_hash[chunk_counter].resize(num_hashes + 1, 0);
        for h in 0..num_hashes {
            seq_hash[chunk_counter][h] = idx_tmp[h];
        }
        // Last spot is Query OID
        if version > 1 {
            seq_hash[chunk_counter][num_hashes] = q_oid;
        } else {
            seq_hash[chunk_counter][num_hashes] = full_oid as u32;
        }
    }
    // ERASE the end of the vector if not all chunks filled..
    if chunk_num as usize > chunk_counter + 1 {
        seq_hash.truncate(chunk_counter + 1);
    }
    if first_time {
        // NOthing found at all.
        seq_hash.clear();
    }
    Ok(())
}

/// compute kmer set and minhash signature for a query
fn s_minhash_sequences2(
    q_oid: u32,
    db: &CSeqDB,
    seq_hash: &mut [Vec<Vec<u32>>],
    num_hashes: i32,
    kmer_num: i32,
    oid_offset: i32,
    alphabet_choice: i32,
    version: i32,
    bad_mers: &[i32],
    chunk_size: i32,
) -> Result<(), CException> {
    let full_oid = q_oid as i32 + oid_offset; // REAL OID in full db, not just volume.
    let seq_length = db.get_seq_length(full_oid)?;
    let mut range_v = vec![];
    let chunk_num = blast_kmer_break_up_sequence(seq_length, &mut range_v, chunk_size);
    let seq_hash = &mut seq_hash[q_oid as usize];
    seq_hash.resize(chunk_num as usize, vec![]); // chunk_num is max number that will be saved.

    let mut chunk_counter = 0;
    let mut query = string::new();
    let mut first_time = true;
    db.get_sequence_as_string_coding(full_oid, CSeqUtil::e_Ncbistdaa, &mut query, TSeqRange::default())?;
    for iter in &range_v {
        let seq_kmer = blast_kmer_get_kmer_set2(&query, iter, kmer_num, alphabet_choice, bad_mers);

        if seq_kmer.is_empty() {
            continue;
        }

        let mut hash_values = vec![];
        let mut idx_tmp = vec![0u32; num_hashes as usize];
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
        for i in 0..num_hashes as usize {
            idx_tmp[i] = hash_values[i];
        }

        if !first_time {
            let distance = blast_kmer_get_distance(&idx_tmp, &seq_hash[chunk_counter]);
            if distance == 0 {
                continue;
            }
            chunk_counter += 1; // Last valid chunk iteration
        } else {
            first_time = false;
        }

        // save the kmers with the minimum hash values
        seq_hash[chunk_counter].resize(num_hashes as usize + 1, 0);
        for h in 0..num_hashes as usize {
            seq_hash[chunk_counter][h] = idx_tmp[h];
        }
        // Last spot is Query OID
        if version > 1 {
            seq_hash[chunk_counter][num_hashes as usize] = q_oid;
        } else {
            seq_hash[chunk_counter][num_hashes as usize] = full_oid as u32;
        }
    }
    // ERASE the end of the vector if not all chunks filled..
    if chunk_num as usize > chunk_counter + 1 {
        seq_hash.truncate(chunk_counter + 1);
    }
    if first_time {
        // NOthing found at all.
        seq_hash.clear();
    }
    Ok(())
}

/// LSH via Stanford PDF
fn s_get_lsh_index_hashes(seq_hash: &[Vec<Vec<u32>>], lsh: &mut [Vec<u32>], q_oid: i32, num_bands: i32, num_rows: i32, total_chunks: &mut i32, unique_hash: &mut [u8]) {
    let seq_hash = &seq_hash[q_oid as usize];
    let num_chunks = seq_hash.len();
    let num_rows = num_rows as usize;
    for n in 0..num_chunks {
        for b in 0..num_bands as usize {
            let mut key = [0u8; 9];
            for r in 0..num_rows {
                key[r * 4..r * 4 + 4].copy_from_slice(&seq_hash[n][b * num_rows + r].to_le_bytes());
            }
            key[8] = b as u8;
            let foo = do_pearson_hash(&key);
            unique_hash[foo as usize] = 1;
            if foo != 0 {
                lsh[foo as usize].push(*total_chunks as u32);
            }
        }
        *total_chunks += 1;
    }
}

/// LSH via Buhler
fn s_get_lsh_index_hashes2(seq_hash: &[Vec<Vec<u32>>], lsh: &mut [Vec<u32>], q_oid: i32, num_k: i32, num_l: i32, total_chunks: &mut i32, unique_hash: &mut [u8], kvector: &[Vec<i32>]) {
    let max = 4 * num_k as usize + 1;
    let mut key = vec![0u8; max];
    let seq_hash = &seq_hash[q_oid as usize];
    let num_chunks = seq_hash.len();
    for n in 0..num_chunks {
        for r in 0..num_l as usize {
            for i in 0..num_k as usize {
                let temp_index = kvector[r][i];
                let temp_hash = seq_hash[n][temp_index as usize];
                key[i * 4..i * 4 + 4].copy_from_slice(&temp_hash.to_le_bytes());
            }
            key[max - 1] = r as u8;
            let foo = do_pearson_hash(&key);
            unique_hash[foo as usize] = 1;
            if foo != 0 {
                lsh[foo as usize].push(*total_chunks as u32);
            }
        }
        *total_chunks += 1;
    }
}

/// One hash function LSH ala Stanford, but add extra rows
fn s_get_lsh_index_hashes5(seq_hash: &[Vec<Vec<u32>>], lsh: &mut [Vec<u32>], q_oid: i32, num_hashes: i32, num_rows: i32, total_chunks: &mut i32, unique_hash: &mut [u8]) {
    let seq_hash = &seq_hash[q_oid as usize];
    let num_chunks = seq_hash.len();
    let num_hash_max = num_hashes - num_rows + 1;
    let num_rows = num_rows as usize;

    for n in 0..num_chunks {
        for b in 0..num_hash_max {
            let mut key = [0u8; 12]; // 12 assumes numRows is 3 or less.
            for r in 0..num_rows {
                key[r * 4..r * 4 + 4].copy_from_slice(&seq_hash[n][b as usize + r].to_le_bytes());
            }
            let foo = do_pearson_hash(&key[..4 * num_rows]);
            unique_hash[foo as usize] = 1;
            if foo != 0 {
                lsh[foo as usize].push(*total_chunks as u32);
            }
        }
        for b in 0..num_hash_max - 1 {
            let mut key = [0u8; 8]; // 8 assumes 2 or less.
            for r in 0..num_rows {
                let temp_hash = seq_hash[n][b as usize + 2 * r];
                key[r * 4..r * 4 + 4].copy_from_slice(&temp_hash.to_le_bytes());
            }
            let foo = do_pearson_hash(&key[..4 * num_rows]);
            unique_hash[foo as usize] = 1;
            if foo != 0 {
                lsh[foo as usize].push(*total_chunks as u32);
            }
        }
        *total_chunks += 1;
    }
}

/// `in >> value` for an `int`: None if the stream has none, or one too large
fn s_read_int(is: &mut CNcbiIstream) -> Option<i32> {
    while is.peek()?.is_ascii_whitespace() || is.peek()? == 0x0b {
        is.get();
    }
    let mut text = string::new();
    if let Some(c @ (b'+' | b'-')) = is.peek() {
        text.push(c);
        is.get();
    }
    while let Some(c @ b'0'..=b'9') = is.peek() {
        text.push(c);
        is.get();
    }
    std::str::from_utf8(&text).ok()?.parse().ok()
}

fn s_blast_kmer_load_bad_mers(alphabet: i32) -> Vec<i32> {
    let load_bad_mers = std::env::var_os("LOADBADMERS");
    if load_bad_mers.is_some() {
        let mut r#in = CNcbiIstream::ifstream(&b"badMers.in".to_vec());

        let mut bad_mers = vec![];
        while let Some(bad_kmer) = s_read_int(&mut r#in) {
            bad_mers.push(bad_kmer);
            CNcbiOstream::cerr().write(STR!(bad_kmer.to_string(), "\n"));
        }
        return bad_mers;
    }

    let no_bad_mers = std::env::var_os("NOBADMERS");
    if no_bad_mers.is_some() {
        return vec![];
    }

    if alphabet == 1 {
        const kLength: usize = 10;
        const array: [i32; kLength] = [139810, 69905, 70161, 70177, 74257, 69921, 69906, 74001, 135441, 69922];
        return array.to_vec();
    }

    vec![]
}

impl CBlastKmerBuildIndex {
    /// Constructor
    ///
    /// In `args`: `samples` is the number of samples (Buhler only, version 2), `compress` the number of bytes for each value of a
    /// signature, `alphabet` 0 for 15 letters or 1 for 10.
    pub fn new(seqdb: Arc<CSeqDB>, args: &SBuildIndexArgs) -> Self {
        let mut r = CBlastKmerBuildIndex {
            m_NumHashFct: args.num_hash_fct,
            m_NumBands: 0,
            m_RowsPerBand: 0,
            m_KmerSize: args.kmer_size,
            m_SeqDB: seqdb,
            m_DoSeg: false,
            m_Samples: args.samples,
            m_Compress: args.compress,
            m_Alphabet: args.alphabet,
            m_Version: args.version,
            m_ChunkSize: args.chunk_size,
        };
        if r.m_Compress == 0 {
            r.m_Compress = 4;
        }

        // Used for version one LSH
        r.m_RowsPerBand = 2;
        r.m_NumBands = r.m_NumHashFct / r.m_RowsPerBand;

        if r.m_Version < 2 {
            r.m_Samples = 0; // Occupies the seg position in version 1
        }
        r
    }

    ///  Build the index
    pub fn build(&self, num_threads: i32) -> Result<(), CException> {
        self.m_SeqDB.set_number_of_threads(num_threads, false)?;

        let mut paths = vec![];
        let mut oid_offset = 0;
        CSeqDB::find_volume_paths_of(self.m_SeqDB.get_db_name_list(), ESeqType::eProtein, &mut paths, None, false, true)?;
        let mut range_vec = vec![];
        let mut volname_vec = vec![];
        let mut last = 0;
        for iter in &paths {
            let (_, base, ext) = CDirEntry::split_path(iter);
            let vol_name = STR!(base, ext);
            volname_vec.push(vol_name);
            let seqdb_vol = CSeqDB::new(iter, ESeqType::eProtein, None, None)?;
            oid_offset += seqdb_vol.get_num_seqs();
            let mut range = TSeqRange::default();
            range.set_from(last as u32);
            range.set_to(oid_offset as u32);
            range_vec.push(range);
            last = oid_offset;
        }

        let num_vols = paths.len() as i32;
        omp_parallel_for(num_threads, num_vols, |index| {
            let index = index as usize;
            self.x_build_index(&volname_vec[index], range_vec[index].get_from() as i32, range_vec[index].get_to() as i32)
        })?;
        Ok(())
    }

    /// BUild index for an individual BLAST volume.
    fn x_build_index(&self, name: &string, start: i32, stop: i32) -> Result<(), CException> {
        let start_lsh = if self.m_Version == 2 {
            let mut vector_rand_nums = self.m_Samples * self.m_RowsPerBand;
            vector_rand_nums += 8 - (self.m_Samples * self.m_RowsPerBand) % 8; // multiple of 8.
            56 + (2 * 4 * self.m_NumHashFct) + vector_rand_nums
        } else if self.m_Version == 3 {
            56 + (2 * 4 * self.m_NumHashFct)
        } else {
            48 + (2 * 4 * self.m_NumHashFct)
        };
        const kSizeLSH: i32 = KMER_LSH_ARRAY_SIZE; // 2**24 + 1 (sentinel at end)
        let index_file_name = STR!(name, ".pki");
        let data_file_name = STR!(name, ".pkd");

        // Output files
        let mut index_file = CNcbiOfstream::new(&index_file_name);
        let mut data_file = CNcbiOfstream::new(&data_file_name);

        if !index_file.good() {
            NCBI_THROW!(CFileException, eNotExists, STR!("Cannot open ", index_file_name));
        }
        if !data_file.good() {
            NCBI_THROW!(CFileException, eNotExists, STR!("Cannot open ", data_file_name));
        }

        let num_seqs = if stop != 0 { stop - start } else { self.m_SeqDB.get_num_seqs() };

        index_file.write(&self.m_Version.to_le_bytes()); // Add BLAST DB name?
        index_file.write(&num_seqs.to_le_bytes());
        index_file.write(&self.m_NumHashFct.to_le_bytes());
        index_file.write(&self.m_Samples.to_le_bytes());
        index_file.write(&self.m_KmerSize.to_le_bytes());
        index_file.write(&self.m_RowsPerBand.to_le_bytes());
        index_file.write(&self.m_Compress.to_le_bytes());
        index_file.write(&self.m_Alphabet.to_le_bytes());
        index_file.write(&start_lsh.to_le_bytes());
        index_file.write(&kSizeLSH.to_le_bytes());

        // hash coefficients
        let mut a = vec![0u32; self.m_NumHashFct as usize];
        let mut b = vec![0u32; self.m_NumHashFct as usize];
        get_random_numbers(&mut a, &mut b, self.m_NumHashFct);

        // The original has an array `dead` of sequences that contain no valid kmers, in which nothing is set.

        let bad_mers = s_blast_kmer_load_bad_mers(self.m_Alphabet);

        // mapping from a sequence (by oid) to
        // chunks of a sequence to the minhashes
        let mut seq_hash: Vec<Vec<Vec<u32>>> = vec![vec![]; num_seqs as usize];

        // compute minhash signatures for each sequence
        for q_oid in 0..num_seqs {
            if self.m_Version < 3 {
                s_minhash_sequences(q_oid as u32, &self.m_SeqDB, &mut seq_hash, self.m_NumHashFct, &a, &b, self.m_DoSeg, self.m_KmerSize, start, self.m_Alphabet, self.m_Version, self.m_ChunkSize)?;
            } else {
                s_minhash_sequences2(q_oid as u32, &self.m_SeqDB, &mut seq_hash, self.m_NumHashFct, self.m_KmerSize, start, self.m_Alphabet, self.m_Version, &bad_mers, self.m_ChunkSize)?;
            }
        }

        // The original counts the different hash values, and doesn't use the number.
        const kUniqueHash: usize = 0x1000000;
        let mut unique_hash = vec![0u8; kUniqueHash];

        let mut lsh: Vec<Vec<u32>> = vec![vec![]; kSizeLSH as usize];
        let mut total_chunks = 0;
        let mut kvector = vec![];
        if self.m_Version == 2 {
            get_k_values(&mut kvector, self.m_RowsPerBand, self.m_Samples, self.m_NumHashFct);
        }
        for q_oid in 0..num_seqs {
            if self.m_Version == 2 {
                s_get_lsh_index_hashes2(&seq_hash, &mut lsh, q_oid, self.m_RowsPerBand, self.m_Samples, &mut total_chunks, &mut unique_hash, &kvector);
            } else if self.m_Version == 3 {
                s_get_lsh_index_hashes5(&seq_hash, &mut lsh, q_oid, self.m_NumHashFct, self.m_RowsPerBand, &mut total_chunks, &mut unique_hash);
            } else {
                s_get_lsh_index_hashes(&seq_hash, &mut lsh, q_oid, self.m_NumBands, self.m_RowsPerBand, &mut total_chunks, &mut unique_hash);
            }
        }
        drop(unique_hash);

        let mut lsh_match_size: u64 = 0;
        for index in 0..kSizeLSH as usize - 1 {
            lsh_match_size += lsh[index].len() as u64;
        }
        // End of the LSH matches (NOT the LSH array)
        let lsh_match_end: u64 = 4 * lsh_match_size + start_lsh as u64 + 8 * kSizeLSH as u64;
        index_file.write(&lsh_match_end.to_le_bytes());

        if self.m_Version > 2 {
            index_file.write(&self.m_ChunkSize.to_le_bytes());
        }

        if self.m_Version > 1 {
            const kFutureUse: i32 = 0;
            index_file.write(&kFutureUse.to_le_bytes());
            if self.m_Version < 3 {
                index_file.write(&kFutureUse.to_le_bytes());
            }
        }

        if self.m_Version < 3 {
            // Random numbers used for the hash functions.
            for i in 0..self.m_NumHashFct as usize {
                index_file.write(&a[i].to_le_bytes());
            }
            for i in 0..self.m_NumHashFct as usize {
                index_file.write(&b[i].to_le_bytes());
            }
        } else {
            let mut i = 1; // i must be lower than 2*m_NumHashFct
            let mut num = bad_mers.len() as i32;
            if num > 2 * self.m_NumHashFct - 1 {
                num = 2 * self.m_NumHashFct - 1;
            }
            index_file.write(&num.to_le_bytes());
            for iter in &bad_mers {
                if i >= 2 * self.m_NumHashFct {
                    break;
                }
                index_file.write(&iter.to_le_bytes());
                i += 1;
            }
            if i < 2 * self.m_NumHashFct {
                const kZero: i32 = 0;
                while i < 2 * self.m_NumHashFct {
                    index_file.write(&kZero.to_le_bytes());
                    i += 1;
                }
            }
        }

        if self.m_Version == 2 {
            for i in 0..self.m_Samples as usize {
                let temp = &kvector[i];
                // values <= number of hash functions.
                for j in 0..self.m_RowsPerBand as usize {
                    index_file.write(&temp[j].to_le_bytes()[..1]);
                }
            }
            // Need to have multiple of 8 bytes.
            let extra = 8 - (self.m_Samples * self.m_RowsPerBand) % 8;
            let temp: u8 = 0;
            for _ in 0..extra {
                index_file.write(&[temp]);
            }
        }

        let mut lsh_offset: u64 = start_lsh as u64 + 8 * kSizeLSH as u64;
        const kNoValue: u64 = 0; // StartLSH is greater than zero, so this is OK.
        for index in 0..kSizeLSH as usize - 1 {
            if lsh[index].is_empty() {
                index_file.write(&kNoValue.to_le_bytes());
            } else {
                index_file.write(&lsh_offset.to_le_bytes());
            }
            lsh_offset += 4 * lsh[index].len() as u64;
        }
        index_file.write(&lsh_offset.to_le_bytes()); // Last one, sentinel
        for index in 0..kSizeLSH as usize - 1 {
            for i in &lsh[index] {
                index_file.write(&i.to_le_bytes());
            }
        }

        index_file.flush();
        index_file.close();

        self.x_write_data_file(&seq_hash, num_seqs, &mut data_file);

        data_file.flush();
        data_file.close();

        Ok(())
    }

    /// Writes out the data file
    fn x_write_data_file(&self, seq_hash: &[Vec<Vec<u32>>], num_seqs: i32, data_file: &mut CNcbiOfstream) {
        let mut width = self.m_Compress;
        if width == 0 {
            width = 4;
        }

        for q_oid in 0..num_seqs as usize {
            let num_chunks = seq_hash[q_oid].len();
            for n in 0..num_chunks {
                let mut tmp_hash: Vec<u32> = vec![];
                for b in 0..self.m_NumHashFct as usize {
                    if width == 2 {
                        let hash_val = pearson_hash_int2short(seq_hash[q_oid][n][b], kSeed1, kSeed2);
                        tmp_hash.push(hash_val as u32);
                    } else if width == 1 {
                        let hash_val = pearson_hash_int2byte(seq_hash[q_oid][n][b], kSeed1);
                        tmp_hash.push(hash_val as u32);
                    } else {
                        tmp_hash.push(seq_hash[q_oid][n][b]);
                    }
                }
                if self.m_Version == 3 {
                    tmp_hash.sort_unstable();
                }

                for b in 0..self.m_NumHashFct as usize {
                    data_file.write(&tmp_hash[b].to_le_bytes()[..width as usize]);
                }
                data_file.write(&seq_hash[q_oid][n][self.m_NumHashFct as usize].to_le_bytes()); // OID in the last slot
            }
        }
    }
}
