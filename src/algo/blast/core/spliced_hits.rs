//! Port of `include/algo/blast/core/spliced_hits.h` and `src/algo/blast/core/spliced_hits.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use crate::algo::blast::core::c_array::{CArray, free_box};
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
#[repr(C)]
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
    /// Pointer to mapped mate alignmemt
    /// (for paired reads)
    pub pair: *mut HSPChain,
    /// Pair configuration
    pub pair_conf: u8,
    /// Position of detected adapter sequence in the query
    pub adapter: i32,
    /// Position of detected PolyA sequence in the query
    pub poly_a: i32,
    /// Pointer to the next chain in a list
    pub next: *mut HSPChain,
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

/// Structure that contains BLAST mapping results
#[repr(C)]
pub struct BlastMappingResults {
    pub num_queries: i32,
    pub chain_array: Option<CArray<*mut HSPChain>>,
}

impl Drop for BlastMappingResults {
    fn drop(&mut self) {
        for &chain in self.chain_array.iter().flat_map(|chains| chains.iter()) {
            // Safety: the results own the chains
            unsafe { hsp_chain_free(chain) };
        }
    }
}

/// Create HSPContainer and take ownership of the HSP
pub extern "C-unwind" fn hsp_container_new(hsp: &mut Option<Box<BlastHSP>>) -> Box<HSPContainer> {
    /* take ownership of this HSP */
    Box::new(HSPContainer { hsp: hsp.take(), next: None })
}

/// Clone a list of HSP containers
pub fn hsp_container_dup(inh: Option<&HSPContainer>) -> Option<Box<HSPContainer>> {
    let mut retval = None;
    let mut ho = &mut retval;
    let mut hi = inh;
    while let Some(h) = hi {
        // Safety: the HSP is valid, and the clone belongs to nobody else
        let mut new_hsp = Some(unsafe { Box::from_raw(blast_hsp_clone(h.hsp())) });
        ho = &mut ho.insert(hsp_container_new(&mut new_hsp)).next;
        hi = h.next.as_deref();
    }

    retval
}

pub unsafe extern "C-unwind" fn hsp_chain_free(chain_list: *mut HSPChain) -> *mut HSPChain {
    let mut chain: *mut HSPChain = chain_list;
    while !chain.is_null() {
        let next: *mut HSPChain = (*chain).next;
        if !(*chain).pair.is_null() {
            (*(*chain).pair).pair = null_mut();
        }
        debug_assert!((*chain).hsps.is_some());
        free_box(chain);
        chain = next;
    }

    null_mut()
}

pub unsafe extern "C-unwind" fn hsp_chain_new(context: i32) -> *mut HSPChain {
    Box::into_raw(Box::new(HSPChain {
        context,
        oid: 0,
        score: 0,
        hsps: None,
        count: 0,
        pair: null_mut(),
        pair_conf: 0,
        adapter: -1,
        poly_a: 0,
        next: null_mut(),
    }))
}

/// Clone a single HSP chain
pub unsafe extern "C-unwind" fn clone_chain(chain: *const HSPChain) -> *mut HSPChain {
    let mut retval: *mut HSPChain = null_mut();

    if chain.is_null() {
        return null_mut();
    }

    retval = hsp_chain_new((*chain).context);
    (*retval).hsps = hsp_container_dup((&(*chain).hsps).as_deref());
    (*retval).oid = (*chain).oid;
    (*retval).score = (*chain).score;
    (*retval).adapter = (*chain).adapter;
    (*retval).poly_a = (*chain).poly_a;

    retval
}

pub unsafe extern "C-unwind" fn blast_mapping_results_new() -> *mut BlastMappingResults {
    Box::into_raw(Box::new(BlastMappingResults { num_queries: 0, chain_array: None }))
}

pub unsafe extern "C-unwind" fn blast_mapping_results_free(results: *mut BlastMappingResults) -> *mut BlastMappingResults {
    if !results.is_null() {
        free_box(results);
    }

    null_mut()
}
