//! objtools/blast/seqdb_reader/seqdbobj
//!
//! The variant for a Bioseq needs the object manager and is only used to write databases.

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
