//! Port of `include/algo/blast/core/spliced_hits.h` and `src/algo/blast/core/spliced_hits.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::calloc;
use crate::algo::blast::core::blast_def::sfree;
use crate::algo::blast::core::blast_hits::{BlastHSP, blast_hsp_clone, blast_hsp_free};

// ===== include/algo/blast/core/spliced_hits.h =====

/// A container to create a list of HSPs
#[repr(C)]
#[derive(Clone, Copy)]
pub struct HSPContainer {
    pub hsp: *mut BlastHSP,
    pub next: *mut HSPContainer,
}

/// A chain of HSPs: spliced alignment
#[repr(C)]
#[derive(Clone, Copy)]
pub struct HSPChain {
    /// Contex number of query sequence
    pub context: i32,
    /// Subject oid
    pub oid: i32,
    /// Alignment score for the chain
    pub score: i32,
    /// A list of HSPs that belong to this chain
    pub hsps: *mut HSPContainer,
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

/// Structure that contains BLAST mapping results
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastMappingResults {
    pub num_queries: i32,
    pub chain_array: *mut *mut HSPChain,
}

/// Create HSPContainer and take ownership of the HSP
pub unsafe extern "C-unwind" fn hsp_container_new(hsp: *mut *mut BlastHSP) -> *mut HSPContainer {
    let retval: *mut HSPContainer = calloc(1, size_of::<HSPContainer>()).cast();
    if retval.is_null() {
        return null_mut();
    }
    (*retval).hsp = *hsp;
    /* take ownership of this HSP */
    *hsp = null_mut();

    retval
}

/// Free the list of HSPs, along with the stored HSPs
pub unsafe extern "C-unwind" fn hsp_container_free(hc: *mut HSPContainer) -> *mut HSPContainer {
    let mut h: *mut HSPContainer = hc;
    while !h.is_null() {
        let next: *mut HSPContainer = (*h).next;
        if !(*h).hsp.is_null() {
            blast_hsp_free((*h).hsp);
        }

        sfree!(h);
        h = next;
    }

    null_mut()
}

/// Clone a list of HSP containers
pub unsafe extern "C-unwind" fn hsp_container_dup(inh: *mut HSPContainer) -> *mut HSPContainer {
    let mut retval: *mut HSPContainer = null_mut();
    let mut hi: *mut HSPContainer = null_mut();
    let mut ho: *mut HSPContainer = null_mut();
    let mut new_hsp: *mut BlastHSP = null_mut();

    if inh.is_null() || (*inh).hsp.is_null() {
        return null_mut();
    }

    new_hsp = blast_hsp_clone((*inh).hsp);
    if new_hsp.is_null() {
        return null_mut();
    }
    retval = hsp_container_new(&raw mut new_hsp);
    if retval.is_null() {
        blast_hsp_free(new_hsp);
        return null_mut();
    }

    hi = (*inh).next;
    ho = retval;
    while !hi.is_null() {
        new_hsp = blast_hsp_clone((*hi).hsp);
        if new_hsp.is_null() {
            blast_hsp_free(new_hsp);
            hsp_container_free(retval);
            return null_mut();
        }
        (*ho).next = hsp_container_new(&raw mut new_hsp);
        if (*ho).next.is_null() {
            blast_hsp_free(new_hsp);
            hsp_container_free(retval);
            return null_mut();
        }
        hi = (*hi).next;
        ho = (*ho).next;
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
        debug_assert!(!(*chain).hsps.is_null());
        (*chain).hsps = hsp_container_free((*chain).hsps);
        sfree!(chain);
        chain = next;
    }

    null_mut()
}

pub unsafe extern "C-unwind" fn hsp_chain_new(context: i32) -> *mut HSPChain {
    let retval: *mut HSPChain = calloc(1, size_of::<HSPChain>()).cast();
    if retval.is_null() {
        return null_mut();
    }
    (*retval).context = context;
    (*retval).adapter = -1;

    retval
}

/// Clone a single HSP chain
pub unsafe extern "C-unwind" fn clone_chain(chain: *const HSPChain) -> *mut HSPChain {
    let mut retval: *mut HSPChain = null_mut();

    if chain.is_null() {
        return null_mut();
    }

    retval = hsp_chain_new((*chain).context);
    if retval.is_null() {
        return null_mut();
    }
    (*retval).hsps = hsp_container_dup((*chain).hsps);
    if (*retval).hsps.is_null() {
        hsp_chain_free(retval);
        return null_mut();
    }
    (*retval).oid = (*chain).oid;
    (*retval).score = (*chain).score;
    (*retval).adapter = (*chain).adapter;
    (*retval).poly_a = (*chain).poly_a;

    retval
}

pub unsafe extern "C-unwind" fn blast_mapping_results_new() -> *mut BlastMappingResults {
    let retval: *mut BlastMappingResults = calloc(1, size_of::<BlastMappingResults>()).cast();
    retval
}

pub unsafe extern "C-unwind" fn blast_mapping_results_free(
    mut results: *mut BlastMappingResults,
) -> *mut BlastMappingResults {
    if results.is_null() {
        return null_mut();
    }

    if !(*results).chain_array.is_null() {
        let mut i: i32;
        i = 0;
        while i < (*results).num_queries {
            hsp_chain_free(*(*results).chain_array.offset(i as isize));
            i += 1;
        }
        sfree!((*results).chain_array);
    }
    sfree!(results);

    null_mut()
}
