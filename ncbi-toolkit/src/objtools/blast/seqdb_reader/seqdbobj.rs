//! objtools/blast/seqdb_reader/seqdbobj
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use crate::objmgr::bioseq_handle::EVectorCoding::eCoding_Ncbi;
use crate::objmgr::seq_vector::CSeqVector;
use std::sync::Arc;

/// Compute a sequence hash from a source of ncbi8na values.
pub fn seq_db_compute_sequence_hash(src: impl Iterator<Item = u8>) -> u32 {
    let mut retval = 0u32;

    for seq_i in src {
        retval = retval.wrapping_mul(1103515245);
        retval = retval.wrapping_add(seq_i as u32 + 12345);
    }

    retval
}

/// Compute the hash of a sequence in ncbi8na format.
pub fn seq_db_sequence_hash(sequence: &[u8]) -> u32 {
    seq_db_compute_sequence_hash(sequence.iter().copied())
}

/// `SeqDB_SequenceHash(const CBioseq & bs)`: compute the hash of a Bioseq.
pub fn seq_db_sequence_hash_bioseq(bs: &Arc<CBioseq>) -> Result<u32, CException> {
    let seqvector = CSeqVector::from_bioseq(bs, None, eCoding_Ncbi, eNa_strand_plus)?;
    let mut retval = 0u32;
    for index in 0..seqvector.size() {
        let seq_i = seqvector.at(index)?;
        retval = retval.wrapping_mul(1103515245);
        retval = retval.wrapping_add(seq_i as u32 + 12345);
    }
    Ok(retval)
}
