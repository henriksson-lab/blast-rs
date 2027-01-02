//! Port of `include/algo/blast/core/spliced_hits.h` and `src/algo/blast/core/spliced_hits.c` (NCBI BLAST+ 2.17.0).

use core::num::NonZeroU32;
use core::ops::{Index, IndexMut};
use crate::algo::blast::core::blast_hits::{BlastHSP, blast_hsp_clone};

// ===== include/algo/blast/core/spliced_hits.h =====

/// A container to create a list of HSPs
#[repr(C)]
pub struct HSPContainer {
    pub hsp: Option<Box<BlastHSP>>,
    pub next: Option<Box<HSPContainer>>,
}

impl HSPContainer {
    pub fn hsp(&self) -> &BlastHSP {
        self.hsp.as_ref().unwrap()
    }

    pub fn hsp_mut(&mut self) -> &mut BlastHSP {
        self.hsp.as_mut().unwrap()
    }
}

/// A chain of HSPs: spliced alignment
pub struct HSPChain {
    /// Contex number of query sequence
    pub context: i32,
    /// Subject oid
    pub oid: i32,
    /// Alignment score for the chain
    pub score: i32,
    /// A list of HSPs that belong to this chain
    pub hsps: Option<Box<HSPContainer>>,
    /// Number of placements for the read
    pub count: i32,
    /// Mapped mate alignmemt
    /// (for paired reads)
    pub pair: Option<ChainId>,
    /// Pair configuration
    pub pair_conf: u8,
    /// Position of detected adapter sequence in the query
    pub adapter: i32,
    /// Position of detected PolyA sequence in the query
    pub poly_a: i32,
    /// The next chain in a list
    pub next: Option<ChainId>,
}

impl HSPChain {
    /// Its HSPs, of which there is at least one
    pub fn hits(&self) -> impl Iterator<Item = &BlastHSP> {
        core::iter::successors(self.hsps.as_deref(), |h| h.next.as_deref()).map(HSPContainer::hsp)
    }

    pub fn first(&self) -> &BlastHSP {
        self.hsps.as_ref().unwrap().hsp()
    }

    pub fn first_mut(&mut self) -> &mut BlastHSP {
        self.hsps.as_mut().unwrap().hsp_mut()
    }

    pub fn last(&self) -> &BlastHSP {
        self.hits().last().unwrap()
    }

    pub fn last_mut(&mut self) -> &mut BlastHSP {
        let mut h = self.hsps.as_mut().unwrap();
        while h.next.is_some() {
            h = h.next.as_mut().unwrap();
        }
        h.hsp_mut()
    }
}

/// Which one of `HSPChains`; the original has pointers to the chains
#[derive(Clone, Copy, PartialEq, Eq)]
pub struct ChainId(NonZeroU32);

impl ChainId {
    fn index(self) -> usize {
        self.0.get() as usize - 1
    }
}

/// The owner of chains, which are in lists and may refer to each other as pairs
#[derive(Default)]
pub struct HSPChains {
    chains: Vec<HSPChain>,
    /// Places of chains that are gone
    free: Vec<ChainId>,
}

impl Index<ChainId> for HSPChains {
    type Output = HSPChain;

    #[inline]
    fn index(&self, chain: ChainId) -> &HSPChain {
        &self.chains[chain.index()]
    }
}

impl IndexMut<ChainId> for HSPChains {
    #[inline]
    fn index_mut(&mut self, chain: ChainId) -> &mut HSPChain {
        &mut self.chains[chain.index()]
    }
}

impl HSPChains {
    /// Takes a chain
    pub fn add(&mut self, chain: HSPChain) -> ChainId {
        match self.free.pop() {
            Some(id) => {
                self[id] = chain;
                id
            }
            None => {
                self.chains.push(chain);
                ChainId(u32::try_from(self.chains.len()).ok().and_then(NonZeroU32::new).expect("too many chains"))
            }
        }
    }

    /// The chains of a list, from its first
    pub fn list(&self, first: Option<ChainId>) -> impl Iterator<Item = (ChainId, &HSPChain)> + Clone {
        core::iter::successors(first, |&id| self[id].next).map(|id| (id, &self[id]))
    }
}

/// Structure that contains BLAST mapping results
#[derive(Default)]
pub struct BlastMappingResults {
    /// The first chain of each query
    pub chain_array: Vec<Option<ChainId>>,
    /// All the chains
    pub chains: HSPChains,
}

/// Create HSPContainer and take ownership of the HSP
pub fn hsp_container_new(hsp: &mut Option<Box<BlastHSP>>) -> Box<HSPContainer> {
    /* take ownership of this HSP */
    Box::new(HSPContainer { hsp: hsp.take(), next: None })
}

/// Clone a list of HSP containers
pub fn hsp_container_dup(inh: Option<&HSPContainer>) -> Option<Box<HSPContainer>> {
    let mut retval = None;
    let mut ho = &mut retval;
    let mut hi = inh;
    while let Some(h) = hi {
        let mut new_hsp = blast_hsp_clone(Some(h.hsp()));
        ho = &mut ho.insert(hsp_container_new(&mut new_hsp)).next;
        hi = h.next.as_deref();
    }

    retval
}

pub fn hsp_chain_free(chains: &mut HSPChains, chain_list: Option<ChainId>) {
    let mut next = chain_list;
    while let Some(id) = next {
        let chain = &mut chains[id];
        next = chain.next;
        debug_assert!(chain.hsps.is_some());
        chain.hsps = None;
        if let Some(pair) = chain.pair {
            chains[pair].pair = None;
        }
        chains.free.push(id);
    }
}

pub fn hsp_chain_new(context: i32) -> HSPChain {
    HSPChain {
        context,
        oid: 0,
        score: 0,
        hsps: None,
        count: 0,
        pair: None,
        pair_conf: 0,
        adapter: -1,
        poly_a: 0,
        next: None,
    }
}

/// Clone a single HSP chain
pub fn clone_chain(chain: &HSPChain) -> HSPChain {
    let mut retval = hsp_chain_new(chain.context);
    retval.hsps = hsp_container_dup(chain.hsps.as_deref());
    retval.oid = chain.oid;
    retval.score = chain.score;
    retval.adapter = chain.adapter;
    retval.poly_a = chain.poly_a;

    retval
}
