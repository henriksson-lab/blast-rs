//! Port of `include/algo/blast/core/link_hsps.h` and `src/algo/blast/core/link_hsps.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_hits::BlastHSP;
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== src/algo/blast/core/link_hsps.c =====

/// Describes the method for ordering HSPs. Note that these values
///  are used to index an array, so their values must linearly increase
pub type ELinkOrderingMethod = u32;
/// favor small gaps when linking an HSP
pub const eLinkSmallGaps: ELinkOrderingMethod = 0;
/// favor large gaps when linking an HSP
pub const eLinkLargeGaps: ELinkOrderingMethod = 1;
/// number of methods (last in list)
pub const eOrderingMethods: ELinkOrderingMethod = 2;

/// The following structure is used in "link_hsps" to decide between
/// two different "gapping" models.  Here link is used to hook up
/// a chain of HSP's, num is the number of links, and sum is the sum score.
/// Once the best gapping model has been found, this information is
/// transferred up to the LinkHSPStruct.  This structure should not be
/// used outside of the function Blast_EvenGapLinkHSPs.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPLink {
    /// Best
    /// choice of HSP to link with
    pub link: [*mut LinkHSPStruct; eOrderingMethods as usize],
    /// number of HSP in the ordering.
    pub num: [i16; eOrderingMethods as usize],
    /// Sum-Score of HSP.
    pub sum: [i32; eOrderingMethods as usize],
    /// Sum-Score of HSP,
    /// multiplied by the appropriate Lambda.
    pub xsum: [f64; eOrderingMethods as usize],
    /// Has the link been changed since previous access?
    pub changed: i32,
}

/// Structure containing all information internal to the process of linking
/// HSPs.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct LinkHSPStruct {
    /// Specific HSP this structure corresponds to
    pub hsp: *mut BlastHSP,
    /// Previous HSP in a set, if any
    pub prev: *mut LinkHSPStruct,
    /// Next HSP in a set, if any
    pub next: *mut LinkHSPStruct,
    /// Auxiliary structure for keeping track of sum
    /// scores, etc.
    pub hsp_link: BlastHSPLink,
    /// Is this HSp part of a linked set?
    pub linked_set: Boolean,
    /// If TRUE, this HSP starts a chain along the
    /// "link" pointer.
    pub start_of_chain: Boolean,
    /// Where this HSP is linked to?
    pub linked_to: i32,
    /// Normalized score of a set of HSPs
    pub xsum: f64,
    /// Which method (max or
    /// no max for gaps) was
    /// used for linking HSPs?
    pub ordering_method: ELinkOrderingMethod,
    /// Start of trimmed hsp in query
    pub q_offset_trim: i32,
    /// End of trimmed HSP in query
    pub q_end_trim: i32,
    /// Start of trimmed hsp in subject
    pub s_offset_trim: i32,
    /// End of trimmed HSP in subject
    pub s_end_trim: i32,
}

/// The helper array contains the info used frequently in the inner
/// for loops of the HSP linking algorithm.
/// One array of helpers will be allocated for each thread.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct LinkHelpStruct {
    /// The HSP to which the info belongs
    pub ptr: *mut LinkHSPStruct,
    /// query start of trimmed HSP
    pub q_off_trim: i32,
    /// subject start of trimmed HSP
    pub s_off_trim: i32,
    /// raw score of linked set containing HSP(?)
    pub sum: [i32; eOrderingMethods as usize],
    /// threshold for stopping link attempts (?)
    pub maxsum1: i32,
    /// offset into array of HelpStructs containing
    /// HSP with higher score, used in bailout
    /// calculations
    pub next_larger: i32,
}

/// Simple doubly linked list of HSPs, used for calculating sum statistics.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastLinkedHSPSet {
    /// HSP for the current link in the chain.
    pub hsp: *mut BlastHSP,
    /// Used for support of OOF linking
    pub query_id: u32,
    /// Next link in the chain.
    pub next: *mut BlastLinkedHSPSet,
    /// Previous link in the chain.
    pub prev: *mut BlastLinkedHSPSet,
    /// Sum bit score for the linked set.
    pub sum_score: f64,
}
