//! objtools/blast/seqdb_reader/itax4blast.hpp
use crate::corelib::ncbiexpt::CException;

/// Interface to look up taxonomy information.
pub trait ITaxonomy4Blast {
    /// Retrieve all descendants of `taxid`, not only the leaves of the tree. Cleared first, and
    /// left empty if there are none.
    fn get_leaf_node_taxids(&mut self, taxid: i32, descendants: &mut Vec<i32>) -> Result<(), CException>;
}
