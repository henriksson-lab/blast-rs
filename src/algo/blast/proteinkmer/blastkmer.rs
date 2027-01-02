//! algo/blast/proteinkmer/blastkmer: searches KMER indices for the sequences most similar to the queries.
//!
//! Many matches have the same score. The original's `std::sort` leaves their order, and so which of them are within the number of
//! target sequences, to the C++ library; here they keep the order of the OIDs.
use super::blastkmeroptions::CBlastKmerOptions;
use super::blastkmerresults::*;
use super::blastkmerutils::*;
use super::mhfile::CMinHashFile;
use super::omp_parallel_for;
use crate::algo::blast::api::blast_types::TQueryMessages;
use crate::algo::blast::api::setup_factory::CThreadable;
use crate::algo::blast::api::sseqloc::{SSeqLoc, TSeqLocVector};
use crate::algo::blast::core::blast_message::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::{NPOS, ncbistr, string};
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::NCBI_THROW;
use std::collections::BTreeSet;
use std::rc::Rc;
use std::sync::Arc;

/// Class to perform a KMER-BLASTP search.
/// To run, first call the constructor, then RunSearches, then
/// access results through CBlastKmerResultsSet.
/// The Run method is deprecated and will be removed.
/// A few notes/caveats:
/// The CBlastKmerOptions constructor can be called and the resulting
/// object used as input.
/// The string kmerfile should be kEmptyStr so that the volumes for
/// the database in the seqdb parameter will be used.
/// If kEmptyStr is not used for the kmerfile, then, for nr, it would
/// be "nr.00 nr.01 nr.02 nr.03" etc.
/// These should correspond exactly to the database as they rely on the oids in
/// the database.  If the kmerfiles are derived from the BLAST database
/// then the BLASTDB paths etc. will be respected for the kmerfiles.
/// NOTE: recoverable errors (e.g., query shorter than KMER size) will NOT
/// trigger an exception but the CBlastKmerResults for that query will have
/// an error or warning.  Use the HasError or HasWarning message to check.
pub struct CBlastKmer {
    base: CThreadable,
    /// Holds the query seqloc and scope
    m_QueryVector: TSeqLocVector,
    /// Specifies values for some options (e.g., threshold)
    m_Opts: Arc<CBlastKmerOptions>,
    /// CSeqDB for BLAST db.
    m_SeqDB: Arc<CSeqDB>,
    /// Name of the kmer files.
    m_KmerFiles: Vec<string>,
    /// GIList to limit search by.
    m_GIList: Option<Arc<CSeqDBGiList>>,
    /// Negative GIList to limit search by.
    /// Only one of the gilist or negative GIlist should be set.
    m_NegGIList: Option<Arc<CSeqDBNegativeList>>,
}

fn s_get_query_sequence(query_vector: &TSeqLocVector, query_seq: &mut string, seqid: &mut Option<CSeq_id>, query_num: i32) -> Result<(), CException> {
    let query = &query_vector[query_num as usize];
    query_seq.clear();
    let mut seqvect = CSeqVector::from_loc(&query.seqloc, &query.scope, EVectorCoding::eCoding_NotSet, eNa_strand_unknown)?;
    seqvect.set_coding(CSeq_data_E_Choice::e_Ncbistdaa);
    seqvect.get_seq_data(0, seqvect.size(), query_seq)?;
    *seqid = Some(deref(query.seqloc.get_id())?.clone());
    Ok(())
}

fn s_adjust_prelim_score_vector_oid(score_vector: &mut TBlastKmerPrelimScoreVector, offset: i32) {
    for iter in score_vector {
        iter.0 = iter.0.wrapping_add(offset as u32);
    }
}

/// `operator<` of the sort, as an ordering
fn s_sort_final_results(one: &(u32, f64), two: &(u32, f64)) -> std::cmp::Ordering {
    two.1.total_cmp(&one.1)
}

fn s_get_all_gis(retvalue: &mut Vec<TGi>, results: &TBlastKmerPrelimScoreVector, seqdb: &CSeqDB) -> Result<(), CException> {
    for itr in results {
        seqdb.get_gis(itr.0 as i32, retvalue, true)?;
    }
    Ok(())
}

impl CBlastKmer {
    /// Constructor
    /// Processes all proteins in TSeqLocVector
    ///
    /// `kmerfile`: assume same names as seqdb volumes if empty
    pub fn new(query_vector: &TSeqLocVector, options: Arc<CBlastKmerOptions>, seqdb: Arc<CSeqDB>, kmerfile: &string) -> Result<Self, CException> {
        let mut r = CBlastKmer { base: CThreadable::default(), m_QueryVector: query_vector.clone(), m_Opts: options, m_SeqDB: seqdb, m_KmerFiles: vec![], m_GIList: None, m_NegGIList: None };
        if !kmerfile.is_empty() {
            r.m_KmerFiles.push(kmerfile.clone());
        } else {
            r.m_SeqDB.find_volume_paths(&mut r.m_KmerFiles, false);
        }

        if !r.m_Opts.validate() {
            NCBI_THROW!(CException, eUnknown, "ERROR: kmer options validation failed");
        }
        Ok(r)
    }

    /// Constructor with one protein query sequence and the name of a BLAST database
    pub fn from_db_name(query: &SSeqLoc, options: Arc<CBlastKmerOptions>, dbname: &string) -> Result<Self, CException> {
        let seqdb = Arc::new(CSeqDB::new(dbname, ESeqType::eProtein, None, None)?);
        Self::new(&vec![query.clone()], options, seqdb, &string::new())
    }

    pub fn set_number_of_threads(&mut self, nthreads: usize) {
        self.base.set_number_of_threads(nthreads);
    }

    pub fn get_number_of_threads(&self) -> usize {
        self.base.get_number_of_threads()
    }

    /// Limits output by GILIST
    pub fn set_gi_list_limit(&mut self, list: Arc<CSeqDBGiList>) {
        self.m_GIList = Some(list);
    }

    /// Limits output by negative GILIST
    pub fn set_gi_list_limit_negative(&mut self, list: Arc<CSeqDBNegativeList>) {
        self.m_NegGIList = Some(list);
    }

    /// Preprocess query to sequence hashes.
    ///
    /// `query_seq` contains query in ncbistdaa, `a` and `b` are arrays of num_hash hash values, `kvector` Buhler LSH points and
    /// `bad_mers` overrepresented KMERs. An error if the query has no KMERs.
    fn x_process_query(&self, query_seq: &string, kmer_search: &mut SOneBlastKmerSearch, kmer_params: &SBlastKmerParameters, a: &[u32], b: &[u32], kvector: &[Vec<i32>], bad_mers: &[i32]) -> Result<(), CException> {
        let num_bands = kmer_params.num_hashes / kmer_params.rows_per_band;
        let do_seg = 0; // FIXME
        let kmer_found = if kmer_params.version < 3 {
            minhash_query(query_seq, &mut kmer_search.query_hash, kmer_params.num_hashes, a, b, do_seg, kmer_params.kmer_num, kmer_params.alphabet_choice, kmer_params.chunk_size)
        } else {
            minhash_query2(query_seq, &mut kmer_search.query_hash, kmer_params.kmer_num, kmer_params.num_hashes, kmer_params.alphabet_choice, bad_mers, kmer_params.chunk_size)
        };

        if !kmer_found {
            NCBI_THROW!(CException, eUnknown, "WARNING: No KMERs in query");
        }

        if kmer_params.version < 2 {
            get_lsh_hashes(&kmer_search.query_hash, &mut kmer_search.query_lsh_hash, num_bands, kmer_params.rows_per_band);
        } else if kmer_params.version == 2 {
            // 2 and 30 should be variables
            get_lsh_hashes2(&kmer_search.query_hash, &mut kmer_search.query_lsh_hash, kmer_params.rows_per_band, kmer_params.samples, kvector);
        } else {
            get_lsh_hashes5(&kmer_search.query_hash, &mut kmer_search.query_lsh_hash, kmer_params.num_hashes, kmer_params.rows_per_band);
        }
        Ok(())
    }

    /// Search individual kmer file.
    fn x_run_kmer_file(opts: &CBlastKmerOptions, query_hash: &[Vec<u32>], query_lsh_hash: &[Vec<u32>], mhfile: &CMinHashFile, score_vector: &mut TBlastKmerPrelimScoreVector, kmer_stats: &mut BlastKmerStats) -> Option<()> {
        // LSH parameters per http://infolab.stanford.edu/~ullman/mmds/ch3.pdf
        let num_hashes = mhfile.get_num_hashes();
        // the signatures of the query are made for the first volume
        if num_hashes < 1 || query_hash.iter().any(|hashes| hashes.len() < num_hashes as usize) {
            return None;
        }

        // populate LSH tables
        let kmer_ver = mhfile.get_version();
        let mut candidates: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); query_hash.len()];
        get_lsh_match_from_hash(query_lsh_hash, mhfile, &mut candidates)?;

        let mut min_hits = opts.get_min_hits();
        if min_hits == 0 {
            // Choose value based upon alphabet
            if mhfile.get_alphabet() == 0 {
                min_hits = 1;
            } else {
                min_hits = 2;
            }
        }

        neighbor_query(query_hash, &candidates, mhfile, num_hashes, min_hits, opts.get_thresh(), score_vector, kmer_stats, kmer_ver)?;
        kmer_stats.num_sequences = mhfile.get_num_seqs();
        Some(())
    }

    /// Search multiple queries.
    fn x_search_multiple_queries(&self, first_query: i32, num_query: i32, kmer_params: &SBlastKmerParameters, a: &[u32], b: &[u32], k_values: &[Vec<i32>], bad_mers: &[i32]) -> Result<CBlastKmerResultsSet, CException> {
        let errs = TQueryMessages::default();

        let mut num_threads = self.get_number_of_threads() as i32;
        let num_files = self.m_KmerFiles.len() as i32;
        if num_threads > num_query {
            num_threads = num_files;
        }

        let mut kmer_search_vector: Vec<SOneBlastKmerSearch> = Vec::with_capacity(num_query as usize);
        for i in 0..num_query {
            let mut kmer_search = SOneBlastKmerSearch::new(num_files);
            let mut process = || {
                let mut query_seq = string::new();
                let mut qseqid = None;
                s_get_query_sequence(&self.m_QueryVector, &mut query_seq, &mut qseqid, i + first_query)?;
                if query_seq.len() < kmer_params.kmer_num as usize {
                    NCBI_THROW!(CException, eUnknown, "WARNING: Query shorter than KMER length");
                }
                kmer_search.q_seqid = qseqid;
                self.x_process_query(&query_seq, &mut kmer_search, kmer_params, a, b, k_values, bad_mers)
            };
            if let Err(e) = process() {
                kmer_search.status = 1;
                if e.is_std() {
                    kmer_search.err_description = e.what();
                    kmer_search.severity = eBlastSevError;
                } else {
                    let msg = e.get_msg().to_vec();
                    if ncbistr::find_str(&msg, b"WARNING:", 0) != NPOS {
                        kmer_search.severity = eBlastSevWarning;
                    } else {
                        kmer_search.severity = eBlastSevError;
                    }
                    kmer_search.err_description = msg;
                }
            }
            kmer_search_vector.push(kmer_search);
        }

        let opts = &*self.m_Opts;
        let kmer_files = &self.m_KmerFiles;
        let searches = &kmer_search_vector;
        let results = omp_parallel_for(num_threads, num_files, |index| {
            let mhfile = CMinHashFile::new(&kmer_files[index as usize])?;
            let mut retval = vec![];
            for i in 0..num_query as usize {
                let kmer_search = &searches[i];
                let mut score_vector = TBlastKmerPrelimScoreVector::new();
                let mut kmer_stats = BlastKmerStats::default();
                if kmer_search.status == 0 {
                    Self::x_run_kmer_file(opts, &kmer_search.query_hash, &kmer_search.query_lsh_hash, &mhfile, &mut score_vector, &mut kmer_stats).ok_or_else(|| mhfile.incomplete())?;
                }
                retval.push((score_vector, kmer_stats));
            }
            Ok(retval)
        })?;
        for (index, result) in results.into_iter().enumerate() {
            for (kmer_search, (score_vector, kmer_stats)) in kmer_search_vector.iter_mut().zip(result) {
                kmer_search.score_vector[index] = score_vector;
                kmer_search.kmer_stats_vector[index] = kmer_stats;
            }
        }

        let mut kmer_result_set = CBlastKmerResultsSet::new();
        for i in 0..num_query {
            let kmer_search = &kmer_search_vector[i as usize];
            if kmer_search.status != 0 {
                let kmer_results = make_empty_results(&self.m_QueryVector, i + first_query, &kmer_search.err_description, kmer_search.severity)?;
                kmer_result_set.push_back(kmer_results);
                continue;
            }
            let mut kmer_stats = BlastKmerStats::default();
            let final_size = kmer_search.score_vector.iter().map(|v| v.len()).sum(); // Total elements needed for all vectors.
            let mut final_results = TBlastKmerPrelimScoreVector::with_capacity(final_size);

            let mut offset = 0;
            for index in 0..num_files as usize {
                let mut score_vector = kmer_search.score_vector[index].clone();
                let stats = &kmer_search.kmer_stats_vector[index];
                if kmer_params.version > 1 {
                    s_adjust_prelim_score_vector_oid(&mut score_vector, offset);
                    offset += stats.num_sequences;
                }
                final_results.extend(score_vector);
                // Sum the statistics.
                kmer_stats.hit_count += stats.hit_count;
                kmer_stats.jd_count += stats.jd_count;
                kmer_stats.oids_considered += stats.oids_considered;
                kmer_stats.jd_oid_count += stats.jd_oid_count;
                kmer_stats.total_matches += stats.total_matches;
                kmer_stats.num_sequences += stats.num_sequences;
            }
            // Sort by score
            final_results.sort_by(s_sort_final_results);
            if self.m_Opts.get_num_target_seqs() > 0 {
                let num_matches = self.m_Opts.get_num_target_seqs() as usize;
                if final_results.len() > num_matches {
                    final_results.truncate(num_matches);
                }
            }

            let mut seqdb = None;
            if let Some(gi_list) = &self.m_GIList {
                let mut my_gis = vec![];
                s_get_all_gis(&mut my_gis, &final_results, &self.m_SeqDB)?;
                let intersect = CIntersectionGiList::from_gi_list(gi_list, &mut my_gis);
                let dbname = self.m_SeqDB.get_db_name_list();
                if intersect.size() > 0 {
                    seqdb = Some(Arc::new(CSeqDB::new(dbname, ESeqType::eProtein, Some(Arc::new(intersect)), None)?));
                } else {
                    // No matches that have proper GI
                    final_results.clear();
                }
            } else if let Some(neg_gi_list) = &self.m_NegGIList {
                let mut my_gis = vec![];
                s_get_all_gis(&mut my_gis, &final_results, &self.m_SeqDB)?;
                let intersect = CIntersectionGiList::from_negative_list(neg_gi_list, &mut my_gis);
                let dbname = self.m_SeqDB.get_db_name_list();
                if intersect.size() > 0 {
                    seqdb = Some(Arc::new(CSeqDB::new(dbname, ESeqType::eProtein, Some(Arc::new(intersect)), None)?));
                } else {
                    // No matches that have proper GI
                    final_results.clear();
                }
            }

            let seqdb = seqdb.unwrap_or_else(|| self.m_SeqDB.clone());
            let kmer_results = CBlastKmerResults::new(kmer_search.q_seqid.clone(), &final_results, &kmer_stats, Some(seqdb), &errs)?;
            kmer_result_set.push_back(Rc::new(kmer_results));
        }
        Ok(kmer_result_set)
    }

    /// Performs search on one or more queries. Just calls Run method.
    pub fn run_searches(&self) -> Result<CBlastKmerResultsSet, CException> {
        let retval = self.run()?;
        Ok(retval)
    }

    /// Performs search on one or more queries
    pub fn run(&self) -> Result<CBlastKmerResultsSet, CException> {
        let mhfile = CMinHashFile::new(deref(self.m_KmerFiles.first())?)?;

        let kmer_ver = mhfile.get_version();
        let num_hashes = mhfile.get_num_hashes();
        let samples = mhfile.get_seg_status();
        let kmer_num = mhfile.get_kmer_size();
        let alphabet_choice = mhfile.get_alphabet();
        let rows_per_band = mhfile.get_rows();

        // What the functions for the query need. The key of a band has room for two rows, and version 2 has the rows in its LSH points.
        let max_rows = if kmer_ver == 2 { num_hashes } else { num_hashes.min(2) };
        if mhfile.get_num_signatures() < 1 || !(1..=max_rows).contains(&rows_per_band) || kmer_num < 1 || !(0..=1).contains(&alphabet_choice) || (kmer_ver == 2 && samples < 0) {
            return Err(mhfile.incomplete());
        }

        let mut bad_mers = vec![];
        mhfile.get_bad_mers(&mut bad_mers).ok_or_else(|| mhfile.incomplete())?;

        let num_random = if kmer_ver == 3 { 2 } else { 2 * num_hashes as usize };
        let random_nums = mhfile.get_random_numbers(num_random).ok_or_else(|| mhfile.incomplete())?;

        // hash coefficients
        let mut a = vec![0u32; num_hashes as usize];
        let mut b = vec![0u32; num_hashes as usize];

        // obtain random coefficients for hashing
        let (random_a, random_b) = random_nums.split_at(num_random / 2);
        a[..random_a.len()].copy_from_slice(random_a);
        b[..random_b.len()].copy_from_slice(random_b);

        let mut k_values = vec![];
        if kmer_ver == 2 {
            let num = samples as usize * rows_per_band as usize;
            let kvalues_array = mhfile.get_k_values(num).ok_or_else(|| mhfile.incomplete())?;
            if kvalues_array.iter().any(|k| *k as i32 >= num_hashes) {
                return Err(mhfile.incomplete());
            }
            for temp in kvalues_array.chunks(rows_per_band as usize) {
                k_values.push(temp.iter().map(|k| *k as i32).collect());
            }
        }

        let mut kmer_params = SBlastKmerParameters { num_hashes, rows_per_band, samples, kmer_num, alphabet_choice, version: kmer_ver, chunk_size: 150 };
        if kmer_ver > 2 {
            kmer_params.chunk_size = mhfile.get_chunk_size();
        }

        let num_queries = self.m_QueryVector.len() as i32;
        self.x_search_multiple_queries(0, num_queries, &kmer_params, &a, &b, &k_values, &bad_mers)
    }
}
