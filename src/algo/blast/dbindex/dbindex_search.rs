//! algo/blast/dbindex/dbindex_search: finds the seeds of the queries in an index.
//!
//! The original's class templates over the number of hits (`ONE_HIT`, `TWO_HIT`) are generics over `NHits`, whose types
//! `OneHit` and `TwoHit` have what the specializations differ in. `CSearch_Base` and `CSearch`, which gives itself to its base
//! as an argument, are one struct. `std::list` is `CList`: the seeds of a sequence are kept with an iterator into them, which is the number of a node.
use super::dbindex::*;
use super::dbindex_sp::CDbIndex_Impl;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_extend::{BlastInitHitList, blast_init_hit_list_new, blast_save_initial_hit};
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, err_post};
use ncbi_toolkit::corelib::ncbifile::CMemoryFile;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TSeqPos;
use core::mem::take;

/// Memory map a file and return a pointer to the mapped area.
pub fn map_file(fname: &string) -> Option<CMemoryFile> {
    let result = CMemoryFile::new(fname).ok().filter(|m| !m.get_data().is_empty());
    if result.is_none() {
        err_post(
            eDiag_Error,
            b"Index memory mapping failed.\n\
              It is possible that an index volume is missing or is too large.\n\
              Please, consider using -volsize option of makeindex utility to\n\
              reduce the size of index volumes.",
        );
    }
    result
}

/// This class is used to iterate over subsequent Nmer values corresponding to the query sequence.
struct CNmerIterator<'a> {
    /// What is left of the query sequence encoded 1 base per byte.
    query_: core::slice::Iter<'a, u8>,
    /// false, if the iterator has reached the end of the sequence.
    state_: bool,
    /// Position in the query corresponding to the current state of the iterator object.
    pos_: TSeqPos,
    /// Nmer value reported at last call to `next()`.
    nmer_: TWord,
    /// Auxiliary data member used to track ambiguities.
    count_: TSeqPos,
    /// Hash key width.
    hkey_width_: u64,
    /// Hash key mask.
    hkey_mask_: TWord,
}

impl<'a> CNmerIterator<'a> {
    #[inline]
    fn new(hkey_width: u64, query: &'a [u8], start: TSeqPos, stop: TSeqPos) -> Self {
        let hkey_mask_ = (1i32.wrapping_shl(2 * hkey_width as u32) - 1) as TWord;
        CNmerIterator { query_: query[start as usize..stop as usize].iter(), state_: true, pos_: start, nmer_: 0, count_: 0, hkey_width_: hkey_width, hkey_mask_ }
    }

    /// Advance the iterator. Returns false if the end of the iterator range has been reached.
    #[inline]
    fn next(&mut self) -> bool {
        if self.state_ {
            while let Some(&letter) = self.query_.next() {
                let letter = letter as TWord;
                self.pos_ += 1;
                if letter < 4 {
                    self.nmer_ = ((self.nmer_ << 2) & self.hkey_mask_) + letter;
                    self.count_ += 1;
                    if self.count_ as u64 >= self.hkey_width_ {
                        return true;
                    }
                } else {
                    self.count_ = 0;
                    self.nmer_ = 0;
                }
            }
            self.state_ = false;
        }
        self.state_
    }

    /// Get the offset in the query sequence corresponding to the current state of the iterator.
    fn pos(&self) -> TSeqPos {
        self.pos_ - 1
    }

    /// Get the nmer value corresponding to the current state of the iterator.
    fn nmer(&self) -> TWord {
        self.nmer_
    }
}

/// Representation of a seed root: an initial match of the hash key width.
#[derive(Clone, Copy)]
struct SSeedRoot {
    /// Query offset.
    qoff_: TSeqPos,
    /// Subject offset.
    soff_: TSeqPos,
    /// Start of the corresponding query interval.
    qstart_: TSeqPos,
    /// One past the end of the corresponding query interval.
    qstop_: TSeqPos,
}

/// A root in memory, as the members in their order: an array of these begins as zeros, which takes no time
type TRoot = [TSeqPos; 4];

impl From<&TRoot> for SSeedRoot {
    #[inline(always)]
    fn from(&[qoff_, soff_, qstart_, qstop_]: &TRoot) -> Self {
        SSeedRoot { qoff_, soff_, qstart_, qstop_ }
    }
}

impl From<&SSeedRoot> for TRoot {
    #[inline(always)]
    fn from(r: &SSeedRoot) -> Self {
        [r.qoff_, r.soff_, r.qstart_, r.qstop_]
    }
}

type TRoots = Vec<TRoot>;

/// Information about the roots of one logical sequence: how many there are in the preallocated array, and those that
/// don't fit there
#[derive(Default)]
struct SSubjRootsInfo {
    len_: u32,
    extra_roots_: Option<Box<TRoots>>,
}

/// The collection of seed roots.
struct CSeedRoots {
    /// Total number of logical subjects.
    num_subjects_: TSeqNum,
    /// Log_2 of n_subj_roots_.
    subj_roots_len_bits_: u64,
    /// Space (in number of roots) in the preallocated storage per subject.
    n_subj_roots_: u64,
    /// Primary storage for seed roots.
    roots_: TRoots,
    /// Array of root information for each subject.
    rinfo_: Vec<SSubjRootsInfo>,
    /// Total number of roots currently stored.
    total_: u64,
    /// Max number of roots in the preallocated storage.
    total_roots_: u64,
}

impl CSeedRoots {
    /// The preallocated storage has at least this many bytes.
    const TOTAL_CACHE: u64 = 4 * 1024 * 1024;

    /// The number of roots after which they have to be processed.
    const LIMIT_ROOTS: u64 = 16 * 1024 * 1024;

    /// Allocates the storage.
    fn allocate(&mut self) {
        self.roots_ = vec![TRoot::default(); self.total_roots_ as usize];
        self.rinfo_ = (0..self.num_subjects_).map(|_| SSubjRootsInfo::default()).collect();
    }

    /// Reinitialize the structure.
    fn reset(&mut self) {
        self.roots_ = vec![];
        self.rinfo_ = vec![];
        self.total_ = 0;
        self.allocate();
    }

    fn new(num_subjects: TSeqNum) -> Self {
        let mut subj_roots_len_bits_ = 7;
        // the shift is of 32 bits in the original
        let mut total_roots_ = (num_subjects << subj_roots_len_bits_) as u64;
        while total_roots_ * (size_of::<SSeedRoot>() as u64) < Self::TOTAL_CACHE {
            subj_roots_len_bits_ += 1;
            total_roots_ <<= 1;
        }
        let mut r = CSeedRoots {
            num_subjects_: num_subjects,
            subj_roots_len_bits_,
            n_subj_roots_: 1 << subj_roots_len_bits_,
            roots_: vec![],
            rinfo_: vec![],
            total_: 0,
            total_roots_,
        };
        r.allocate();
        r
    }

    #[inline(always)]
    fn x_put(&mut self, root: &SSeedRoot, subject: TSeqNum) {
        let rinfo = &mut self.rinfo_[subject as usize];
        self.roots_[((subject << self.subj_roots_len_bits_) + rinfo.len_) as usize] = root.into();
        rinfo.len_ += 1;
    }

    #[cold]
    fn x_extra_roots(&mut self, subject: TSeqNum) -> &mut TRoots {
        self.rinfo_[subject as usize].extra_roots_.get_or_insert_with(|| Box::new(TRoots::with_capacity((self.n_subj_roots_ << 2) as usize)))
    }

    /// Add a normal seed root for the given subject.
    #[inline]
    fn add(&mut self, root: &SSeedRoot, subject: TSeqNum) {
        debug_assert!(subject < self.num_subjects_);
        if (self.rinfo_[subject as usize].len_ as u64) < self.n_subj_roots_ - 1 {
            self.x_put(root, subject);
        } else {
            self.x_extra_roots(subject).push(root.into());
        }
        self.total_ += 1;
    }

    /// Add a boundary seed root: `root1` has the information about the distance to the boundaries, `root2` is the root.
    #[inline]
    fn add2(&mut self, root1: &SSeedRoot, root2: &SSeedRoot, subject: TSeqNum) {
        debug_assert!(subject < self.num_subjects_);
        if (self.rinfo_[subject as usize].len_ as u64) < self.n_subj_roots_ - 1 {
            self.x_put(root1, subject);
            self.x_put(root2, subject);
        } else {
            let extra_roots = self.x_extra_roots(subject);
            extra_roots.push(root1.into());
            extra_roots.push(root2.into());
        }
        self.total_ += 2;
    }

    /// Check if the max number of roots is reached.
    fn overflow(&self) -> bool {
        self.total_ > Self::LIMIT_ROOTS
    }
}

struct SListNode<T> {
    prev: u32,
    next: u32,
    val: T,
}

/// `std::list`, with the numbers of nodes as iterators
struct CList<T> {
    /// The first one is before the first and behind the last element.
    nodes: Vec<SListNode<T>>,
    /// Removed nodes, which are used again
    free: Vec<u32>,
}

impl<T: Copy> CList<T> {
    const END: u32 = 0;

    /// `end`: any value, for the node that is no element
    fn new(end: T) -> Self {
        CList { nodes: vec![SListNode { prev: Self::END, next: Self::END, val: end }], free: vec![] }
    }

    #[inline(always)]
    fn begin(&self) -> u32 {
        self.next(Self::END)
    }

    #[inline(always)]
    fn end(&self) -> u32 {
        Self::END
    }

    #[inline(always)]
    fn next(&self, it: u32) -> u32 {
        self.nodes[it as usize].next
    }

    #[inline(always)]
    fn prev(&self, it: u32) -> u32 {
        self.nodes[it as usize].prev
    }

    #[inline(always)]
    fn get(&self, it: u32) -> &T {
        &self.nodes[it as usize].val
    }

    #[inline(always)]
    fn get_mut(&mut self, it: u32) -> &mut T {
        &mut self.nodes[it as usize].val
    }

    /// Inserts before `it`.
    #[inline]
    fn insert(&mut self, it: u32, val: &T) {
        let prev = self.prev(it);
        let new = SListNode { prev, next: it, val: *val };
        let node = match self.free.pop() {
            Some(node) => {
                self.nodes[node as usize] = new;
                node
            }
            None => {
                self.nodes.push(new);
                self.nodes.len() as u32 - 1
            }
        };
        self.nodes[prev as usize].next = node;
        self.nodes[it as usize].prev = node;
    }

    /// Returns the element behind the removed one.
    #[inline]
    fn erase(&mut self, it: u32) -> u32 {
        debug_assert!(it != Self::END);
        let SListNode { prev, next, .. } = self.nodes[it as usize];
        self.nodes[prev as usize].next = next;
        self.nodes[next as usize].prev = prev;
        self.free.push(it);
        next
    }
}

/// Structure describing the information about a hit found during a search.
#[derive(Clone, Copy)]
struct STrackedSeed<N: NHits> {
    /// Query offset.
    qoff_: TSeqPos,
    /// Subject offset.
    soff_: TSeqPos,
    /// Length.
    len_: TSeqPos,
    /// Position of the rightmost base of the seed in the query.
    qright_: TSeqPos,
    /// For two hits: position of the previous hit. Nothing for one.
    second_hit_: N::TSecondHit,
}

impl<N: NHits> STrackedSeed<N> {
    #[inline(always)]
    fn new(qoff: TSeqPos, soff: TSeqPos, len: TSeqPos, qright: TSeqPos) -> Self {
        STrackedSeed { qoff_: qoff, soff_: soff, len_: len, qright_: qright, second_hit_: Default::default() }
    }
}

/// What the specializations of the original's templates for one and for two hits have of their own
trait NHits: Copy + Sized {
    /// Type of `STrackedSeed::second_hit_`
    type TSecondHit: Copy + Default;
    /// The members of `CTrackedSeeds`
    type TParams: Copy;

    fn params(subject_map: &CSubjectMap, options: &SSearchOptions) -> Self::TParams;

    /// Process seeds on diagonals below or equal to that of `seed`. True if there may be a need to extend and save it.
    fn eval_and_update(seeds: &mut CTrackedSeeds<'_, Self>, seed: &mut STrackedSeed<Self>) -> bool;

    /// Save the remaining valid tracked seeds.
    fn finalize(seeds: &mut CTrackedSeeds<'_, Self>);
}

#[derive(Clone, Copy)]
struct OneHit;
#[derive(Clone, Copy)]
struct TwoHit;

#[derive(Clone, Copy)]
struct STwoHitParams {
    /// Window size for two-hit search.
    window_: u64,
    /// Min length of a seed that doesn't need a second hit.
    contig_len_: u64,
    /// Stride value used by the index.
    stride_: u64,
}

/// `CTrackedSeeds` and its base: the seeds of one logical sequence that may still be extended, in order of the diagonal
struct CTrackedSeeds<'a, N: NHits> {
    /// Hit lists for the chunks of the logical sequence.
    hitlists_: Vec<Option<Box<BlastInitHitList>>>,
    /// List of most recent seed candidates.
    seeds_: CList<STrackedSeed<N>>,
    /// Iterator pointing to the tracked seed that is about to be inspected.
    it_: u32,
    /// Object containing information about subject sequences.
    subject_map_: &'a CSubjectMap,
    /// Logical sequence number.
    lid_: TSeqNum,
    params: N::TParams,
}

impl<'a, N: NHits> CTrackedSeeds<'a, N> {
    fn new(subject_map: &'a CSubjectMap, options: &SSearchOptions) -> Self {
        let seeds_ = CList::new(STrackedSeed::new(0, 0, 0, 0));
        CTrackedSeeds { hitlists_: vec![], it_: seeds_.begin(), seeds_, subject_map_: subject_map, lid_: 0, params: N::params(subject_map, options) }
    }

    /// Set the correspondence between this object and a logical sequence.
    fn set_lid(&mut self, lid: TSeqNum) {
        self.lid_ = lid;
        self.hitlists_.resize_with(self.subject_map_.get_num_chunks_lid(lid) as usize, || None);
    }

    /// Prepare for processing of the next query position.
    #[inline]
    fn reset(&mut self) {
        self.it_ = self.seeds_.begin();
    }

    /// Save the given seed: add it to the hit list of its chunk.
    #[inline]
    fn save_seed(&mut self, seed: &STrackedSeed<N>) {
        if seed.len_ > 0 {
            let qoff = seed.qright_.wrapping_sub(seed.len_).wrapping_add(1);
            let soff = seed.soff_.wrapping_sub(seed.qoff_.wrapping_sub(qoff));
            let mapval = self.subject_map_.map_subj_off(self.lid_, soff);
            let hitlist = self.hitlists_[mapval.0 as usize].get_or_insert_with(blast_init_hit_list_new);
            blast_save_initial_hit(hitlist, qoff as i32, mapval.1 as i32, None);
        }
    }

    /// Append a hit without checking.
    #[inline]
    fn append_simple(&mut self, seed: &STrackedSeed<N>) {
        self.seeds_.insert(self.it_, seed);
    }

    /// Add a hit to the list of candidates, or correct the one before on the same diagonal.
    #[inline]
    fn append(&mut self, seed: &STrackedSeed<N>, word_size: u64) {
        if self.it_ != self.seeds_.begin() {
            let tmp_node = self.seeds_.prev(self.it_);
            let tmp_it = self.seeds_.get_mut(tmp_node);
            let step = seed.qoff_.wrapping_sub(tmp_it.qoff_);
            let bs_soff_corr = tmp_it.soff_.wrapping_add(step);

            if bs_soff_corr == seed.soff_ {
                if seed.qright_ < tmp_it.qright_ {
                    if tmp_it.len_ > 0 {
                        tmp_it.len_ = tmp_it.len_.wrapping_sub(tmp_it.qright_ - seed.qright_);
                    }

                    if (tmp_it.len_ as u64) < word_size {
                        self.seeds_.erase(tmp_node);
                    } else {
                        tmp_it.qright_ = seed.qright_;
                    }
                }
            } else if seed.len_ as u64 >= word_size {
                self.seeds_.insert(self.it_, seed);
            }
        } else if seed.len_ as u64 >= word_size {
            self.seeds_.insert(self.it_, seed);
        }
    }

    /// Hand over the hit list for the given relative chunk number.
    fn get_hit_list(&mut self, num: TSeqNum) -> Option<Box<BlastInitHitList>> {
        self.hitlists_[num as usize].take()
    }
}

impl NHits for OneHit {
    type TSecondHit = ();
    type TParams = ();

    fn params(_: &CSubjectMap, _: &SSearchOptions) {}

    fn finalize(seeds: &mut CTrackedSeeds<'_, Self>) {
        let mut cit = seeds.seeds_.begin();
        while cit != seeds.seeds_.end() {
            let seed = *seeds.seeds_.get(cit);
            seeds.save_seed(&seed);
            cit = seeds.seeds_.next(cit);
        }
    }

    #[inline]
    fn eval_and_update(seeds: &mut CTrackedSeeds<'_, Self>, seed: &mut STrackedSeed<Self>) -> bool {
        while seeds.it_ != seeds.seeds_.end() {
            let it = *seeds.seeds_.get(seeds.it_);
            let step = seed.qoff_.wrapping_sub(it.qoff_);
            let it_soff_corr = it.soff_.wrapping_add(step);

            if it_soff_corr > seed.soff_ {
                return true;
            }

            if it.qright_ < seed.qoff_ {
                seeds.save_seed(&it);
                seeds.it_ = seeds.seeds_.erase(seeds.it_);
            } else {
                seeds.it_ = seeds.seeds_.next(seeds.it_);
                if it_soff_corr == seed.soff_ {
                    return false;
                }
            }
        }
        true
    }
}

/// Verify two-hit criterion and save the seed if it is satisfied. True if it was saved.
#[inline]
fn check_and_save_seed(seeds: &mut CTrackedSeeds<'_, TwoHit>, seed: &STrackedSeed<TwoHit>) -> bool {
    if (seed.second_hit_ > 0
        && seed.qright_ >= seed.second_hit_.wrapping_add(seed.len_)
        && seed.qright_ as u64 <= seed.second_hit_.wrapping_add(seed.len_) as u64 + seeds.params.window_)
        || seed.len_ as u64 >= seeds.params.contig_len_
    {
        seeds.save_seed(seed);
        true
    } else {
        false
    }
}

impl NHits for TwoHit {
    type TSecondHit = TSeqPos;
    type TParams = STwoHitParams;

    fn params(subject_map: &CSubjectMap, options: &SSearchOptions) -> STwoHitParams {
        STwoHitParams { window_: options.two_hits, contig_len_: 2 * options.word_size, stride_: subject_map.get_stride() }
    }

    fn finalize(seeds: &mut CTrackedSeeds<'_, Self>) {
        let mut cit = seeds.seeds_.begin();
        while cit != seeds.seeds_.end() {
            let seed = *seeds.seeds_.get(cit);
            check_and_save_seed(seeds, &seed);
            cit = seeds.seeds_.next(cit);
        }
    }

    #[inline]
    fn eval_and_update(seeds: &mut CTrackedSeeds<'_, Self>, seed: &mut STrackedSeed<Self>) -> bool {
        while seeds.it_ != seeds.seeds_.end() {
            let it = *seeds.seeds_.get(seeds.it_);
            let step = seed.qoff_.wrapping_sub(it.qoff_);
            let it_soff_corr = it.soff_.wrapping_add(step);

            if it_soff_corr > seed.soff_ {
                return true;
            }

            if it.qright_.wrapping_add(seed.len_) as u64 + seeds.params.window_ + 3 * seeds.params.stride_ < seed.qright_ as u64 {
                check_and_save_seed(seeds, &it);
                seeds.it_ = seeds.seeds_.erase(seeds.it_);
            } else if it.qright_ < seed.qoff_ {
                if check_and_save_seed(seeds, &it) {
                    seeds.it_ = seeds.seeds_.erase(seeds.it_);
                } else if it_soff_corr == seed.soff_ && it.len_ > 0 {
                    seed.second_hit_ = it.qright_;
                    seeds.it_ = seeds.seeds_.next(seeds.it_);
                } else {
                    seeds.it_ = seeds.seeds_.next(seeds.it_);
                }
            } else {
                seeds.it_ = seeds.seeds_.next(seeds.it_);
                if it_soff_corr == seed.soff_ {
                    return false;
                }
            }
        }
        true
    }
}

/// `CSearch` and `CSearch_Base`: a search of an index
struct CSearch<'a, const LEGACY: bool, N: NHits> {
    /// The index implementation object.
    index_impl_: &'a CDbIndex_Impl<LEGACY>,
    /// The query sequence encoded in BLASTNA.
    query_: &'a [u8],
    /// Set of query locations to search.
    locs_: Option<&'a BlastSeqLoc>,
    /// Search options.
    options_: SSearchOptions,
    /// The set of candidate seeds of each logical sequence.
    seeds_: Vec<CTrackedSeeds<'a, N>>,
    /// Logical number of the current subject sequence.
    subject_: TSeqNum,
    /// Start of the current subject in the sequence store.
    subj_start_: TWord,
    /// End of the current subject in the sequence store.
    subj_end_: TWord,
    /// Current query offset.
    qoff_: TSeqPos,
    /// Current subject offset.
    soff_: TSeqPos,
    /// Start of the current query segment.
    qstart_: TSeqPos,
    /// One past the end of the current query segment.
    qstop_: TSeqPos,
    /// Collection of initial soff/qoff pairs.
    roots_: CSeedRoots,
    /// Number of bits to represent special offset prefix.
    code_bits_: u64,
    /// Min offset used by the index.
    min_offset_: u64,
}

impl<'a, const LEGACY: bool, N: NHits> CSearch<'a, LEGACY, N> {
    fn new(index_impl: &'a CDbIndex_Impl<LEGACY>, query: &'a [u8], locs: Option<&'a BlastSeqLoc>, options: &SSearchOptions) -> Self {
        let subject_map = index_impl.get_subject_map();
        let seeds_ = (0..index_impl.num_subjects() - 1)
            .map(|i| {
                let mut seeds = CTrackedSeeds::new(subject_map, options);
                seeds.set_lid(i);
                seeds
            })
            .collect();
        CSearch {
            index_impl_: index_impl,
            query_: query,
            locs_: locs,
            options_: *options,
            seeds_,
            subject_: 0,
            subj_start_: 0,
            subj_end_: 0,
            qoff_: 0,
            soff_: 0,
            qstart_: 0,
            qstop_: 0,
            roots_: CSeedRoots::new(index_impl.num_subjects()),
            code_bits_: get_code_bits(subject_map.get_stride()),
            min_offset_: get_min_offset(subject_map.get_stride()),
        }
    }

    /// Update the start and end of the current subject.
    #[inline]
    fn set_subj_info(&mut self) {
        self.index_impl_.get_subject_map().set_subj_info(self.subject_, &mut self.subj_start_, &mut self.subj_end_);
    }

    /// Decode the offset value into the subject, which becomes the current one, and the position in it.
    #[inline]
    fn decode_offset(&mut self, offset: TWord) -> TSeqPos {
        let decoded = self.index_impl_.get_subject_map().decode_offset(offset);
        self.subject_ = decoded.0;
        self.set_subj_info();
        decoded.1
    }

    /// Extend a seed candidate to the left. Does not extend beyond the word size.
    #[inline]
    fn extend_left(&self, seed: &mut STrackedSeed<N>, mut nmax: TSeqPos) {
        const CR: u32 = super::dbindex::CR as u32;
        let hkey_width = self.index_impl_.hkey_width();
        let (subject, query) = (self.index_impl_.get_seq_store_base(), self.query_);
        let sstart = self.subj_start_ as usize;
        let soff = (seed.soff_ as u64).wrapping_sub(hkey_width - 1);
        let mut spos = sstart.wrapping_add((soff / CR as u64) as usize);
        let qstart = self.qstart_ as usize;
        let mut qpos = (seed.qoff_ as usize).wrapping_sub(hkey_width as usize - 1);
        let mut incomplete = (soff % CR as u64) as u32;
        let limit = self.options_.word_size.wrapping_sub(hkey_width);
        nmax = if (nmax as u64) < limit { nmax } else { limit as TSeqPos };

        while nmax > 0 && incomplete > 0 && qpos > qstart {
            let sbyte = (subject[spos] >> (2 * (CR - incomplete))) & 0x3;
            incomplete -= 1;
            qpos -= 1;
            if query[qpos] != sbyte {
                return;
            }
            nmax -= 1;
            seed.len_ += 1;
        }

        nmax = nmax.min((qpos).wrapping_sub(qstart) as TSeqPos);
        nmax = nmax.min((spos).wrapping_sub(sstart).wrapping_mul(CR as usize) as TSeqPos);
        spos = spos.wrapping_sub(1);

        while nmax >= CR {
            let sbyte = subject[spos];
            spos = spos.wrapping_sub(1);
            let mut qbyte = 0u8;
            let mut i = 0;
            let mut ambig = false;

            while i < CR {
                qpos -= 1;
                qbyte = qbyte.wrapping_add(((query[qpos] as u32) << (2 * i)) as u8);

                if query[qpos] > 3 {
                    spos = spos.wrapping_add(1);
                    qpos += i as usize + 1;
                    nmax = i;
                    ambig = true;
                    break;
                }
                i += 1;
            }

            if ambig {
                break;
            }

            if sbyte != qbyte {
                spos = spos.wrapping_add(1);
                qpos += i as usize;
                break;
            }

            nmax -= CR;
            seed.len_ += CR;
        }

        let mut i = 0;
        while nmax > 0 {
            let sbyte = (subject[spos] >> (2 * i)) & 0x3;
            i += 1;
            qpos -= 1;
            if sbyte != query[qpos] {
                return;
            }
            seed.len_ += 1;
            nmax -= 1;
        }
    }

    /// Extend a seed candidate to the right. Extends as far right as possible, unless `nmax` parameter is non-zero.
    #[inline]
    fn extend_right(&self, seed: &mut STrackedSeed<N>, mut nmax: TSeqPos) {
        const CR: u32 = super::dbindex::CR as u32;
        let (subject, query) = (self.index_impl_.get_seq_store_base(), self.query_);
        let send = self.subj_end_ as usize;
        let mut spos = self.subj_start_ as usize + (seed.soff_ / CR) as usize;
        let qend = self.qstop_ as usize;
        let mut qpos = seed.qoff_ as usize + 1;
        let mut incomplete = seed.soff_ % CR;

        while nmax > 0 {
            incomplete += 1;
            if incomplete.is_multiple_of(CR) || qpos >= qend {
                break;
            }
            let sbyte = (subject[spos] >> (6 - 2 * incomplete)) & 0x3;
            let q = query[qpos];
            qpos += 1;
            if q != sbyte {
                return;
            }
            seed.len_ += 1;
            seed.qright_ += 1;
            nmax -= 1;
        }

        spos = spos.wrapping_add(1);
        nmax = nmax.min(qend.wrapping_sub(qpos) as TSeqPos);
        // a negative difference counts as a large number
        let smax = (send.wrapping_sub(spos) as u64).wrapping_mul(CR as u64);
        nmax = if nmax as u64 <= smax { nmax } else { smax as TSeqPos };

        while nmax >= CR {
            let sbyte = subject[spos];
            spos = spos.wrapping_add(1);
            let mut qbyte = 0u8;
            let mut ambig = false;

            for i in 0..CR {
                if query[qpos] > 3 {
                    nmax = i;
                    qpos -= i as usize;
                    spos = spos.wrapping_sub(1);
                    ambig = true;
                    break;
                }
                qbyte = (qbyte << 2).wrapping_add(query[qpos]);
                qpos += 1;
            }

            if ambig {
                break;
            }

            if sbyte != qbyte {
                spos = spos.wrapping_sub(1);
                qpos -= CR as usize;
                break;
            }

            seed.len_ += CR;
            seed.qright_ += CR;
            nmax -= CR;
        }

        let mut i = 2 * (CR - 1);
        while nmax > 0 {
            nmax -= 1;
            let sbyte = (subject[spos] >> i) & 0x3;
            let q = query[qpos];
            qpos += 1;
            if sbyte != q {
                break;
            }
            seed.len_ += 1;
            seed.qright_ += 1;
            i = i.wrapping_sub(2);
        }
    }

    /// Process a seed candidate that is close to the start or the end of a valid subject segment. `bounds`: the prefix with
    /// the distances to them
    #[inline]
    fn process_boundary_offset(&mut self, offset: TWord, bounds: TWord) {
        let nmaxleft = bounds >> self.code_bits_;
        let nmaxright = bounds & ((1 << self.code_bits_) - 1);
        let mut seed = STrackedSeed::new(self.qoff_, offset, self.index_impl_.hkey_width() as TSeqPos, self.qoff_);
        N::eval_and_update(&mut self.seeds_[self.subject_ as usize], &mut seed);

        if nmaxleft > 0 {
            self.extend_left(&mut seed, nmaxleft - 1);
        } else {
            self.extend_left(&mut seed, !0);
        }

        if nmaxright > 0 {
            self.extend_right(&mut seed, nmaxright - 1);
        } else {
            self.extend_right(&mut seed, !0);
        }

        let subj_seeds = &mut self.seeds_[self.subject_ as usize];
        if nmaxleft > 0 && nmaxright == 0 && (seed.len_ as u64) < self.options_.word_size {
            seed.len_ = 0;
            subj_seeds.append_simple(&seed);
        } else {
            subj_seeds.append(&seed, self.options_.word_size);
        }
    }

    /// Process a regular seed candidate.
    #[inline]
    fn process_offset(&mut self, offset: TWord) {
        let mut seed = STrackedSeed::new(self.qoff_, offset, self.index_impl_.hkey_width() as TSeqPos, self.qoff_);
        if N::eval_and_update(&mut self.seeds_[self.subject_ as usize], &mut seed) {
            self.extend_left(&mut seed, !0);
            self.extend_right(&mut seed, !0);
            if seed.len_ as u64 >= self.options_.word_size {
                self.seeds_[self.subject_ as usize].append_simple(&seed);
            }
        }
    }

    /// Process the first of these seed roots of the current subject. Returns how many roots were used: 2 for a boundary offset, else 1.
    #[inline]
    fn process_root(&mut self, roots: &[TRoot]) -> usize {
        let mut root = SSeedRoot::from(&roots[0]);
        if self.qoff_ != root.qoff_ {
            self.seeds_[self.subject_ as usize].reset();
            self.qoff_ = root.qoff_;
        } else if root.soff_ as u64 >= self.min_offset_ && root.soff_ < self.soff_ {
            self.seeds_[self.subject_ as usize].reset();
        }

        self.qstart_ = root.qstart_;
        self.qstop_ = root.qstop_;

        if (root.soff_ as u64) < self.min_offset_ {
            let boundary = root.soff_;
            root = SSeedRoot::from(&roots[1]);
            self.process_boundary_offset(root.soff_.wrapping_sub(self.min_offset_ as u32), boundary);
            self.soff_ = root.soff_;
            2
        } else {
            self.process_offset(root.soff_.wrapping_sub(self.min_offset_ as u32));
            self.soff_ = root.soff_;
            1
        }
    }

    /// Process the seed roots of all subjects.
    fn compute_seeds(&mut self) {
        let num_subjects = self.index_impl_.num_subjects() - 1;
        // not changed here; they are out of `self` because that is
        let (all_roots, all_rinfo) = (take(&mut self.roots_.roots_), take(&mut self.roots_.rinfo_));

        self.subject_ = 0;
        while self.subject_ < num_subjects {
            self.set_subj_info();
            let rinfo = &all_rinfo[self.subject_ as usize];

            if rinfo.len_ > 0 {
                let roots = &all_roots[(self.subject_ << self.roots_.subj_roots_len_bits_) as usize..][..rinfo.len_ as usize];
                self.qoff_ = 0;

                for mut roots in [roots, rinfo.extra_roots_.as_deref().map_or(&[][..], |r| r)] {
                    while !roots.is_empty() {
                        let used = self.process_root(roots);
                        roots = &roots[used..];
                    }
                }
            }

            self.seeds_[self.subject_ as usize].reset();
            self.subject_ += 1;
        }
        (self.roots_.roots_, self.roots_.rinfo_) = (all_roots, all_rinfo);
    }

    /// Search the current segment of the query.
    fn search_int(&mut self) {
        let mut nmer_it = CNmerIterator::new(self.index_impl_.hkey_width(), self.query_, self.qstart_, self.qstop_);

        while nmer_it.next() {
            let mut off_it = self.index_impl_.offset_iterator(nmer_it.nmer(), self.options_.word_size);
            self.qoff_ = nmer_it.pos();
            let (qoff_, qstart_, qstop_) = (self.qoff_, self.qstart_, self.qstop_);

            while off_it.more() {
                self.subject_ = 0;

                while off_it.next() {
                    let offset = off_it.offset();
                    if (offset as u64) < self.min_offset_ {
                        off_it.next();
                        let real_offset = off_it.offset();
                        let soff_ = self.decode_offset(real_offset);
                        let r1 = SSeedRoot { qoff_, soff_: offset, qstart_, qstop_ };
                        let r2 = SSeedRoot { qoff_, soff_, qstart_, qstop_ };
                        self.roots_.add2(&r1, &r2, self.subject_);
                    } else {
                        let soff_ = self.decode_offset(offset);
                        let r = SSeedRoot { qoff_, soff_, qstart_, qstop_ };
                        self.roots_.add(&r, self.subject_);
                    }
                }
            }

            if self.roots_.overflow() {
                let old_qstart = self.qstart_;
                let old_qstop = self.qstop_;
                self.compute_seeds();
                self.roots_.reset();
                self.qstart_ = old_qstart;
                self.qstop_ = old_qstop;
            }
        }
    }

    /// `operator()`: performs the search.
    fn run(&mut self) -> CSearchResults {
        for ssr in ranges(self.locs_) {
            self.qstart_ = ssr.left as TSeqPos;
            self.qstop_ = (ssr.right + 1) as TSeqPos;
            self.search_int();
        }

        self.compute_seeds();
        let subject_map = self.index_impl_.get_subject_map();
        let index = &self.index_impl_.base;
        let mut result = CSearchResults::new(
            self.options_.word_size,
            0,
            self.index_impl_.num_chunks(),
            &subject_map.get_subject_map()[..index.stop_seq().wrapping_sub(index.start_seq()) as usize],
        );

        let mut k = 1;
        for (i, seeds) in self.seeds_.iter_mut().enumerate() {
            N::finalize(seeds);
            let nchunks = subject_map.get_num_chunks_lid(i as TSeqNum);
            for j in 0..nchunks {
                result.set_results(k, seeds.get_hit_list(j));
                k += 1;
            }
        }
        result
    }
}

/// `CDbIndex::Search`
pub(super) fn s_search<const LEGACY: bool>(index: &CDbIndex_Impl<LEGACY>, query: &[u8], locs: Option<&BlastSeqLoc>, search_options: &SSearchOptions) -> CSearchResults {
    if search_options.two_hits == 0 {
        CSearch::<LEGACY, OneHit>::new(index, query, locs, search_options).run()
    } else {
        CSearch::<LEGACY, TwoHit>::new(index, query, locs, search_options).run()
    }
}
