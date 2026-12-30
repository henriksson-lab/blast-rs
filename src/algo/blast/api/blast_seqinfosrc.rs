//! algo/blast/api/blast_seqinfosrc.hpp and blast_seqinfosrc_aux: information about the sequences searched.
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiutil::find_best_choice;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::util::range::TSeqRange;
use std::sync::Arc;

/// Abstract base class to encapsulate retrieval of sequence identifiers.
/// Used for processing of results coming directly from the core BLAST code
pub trait IBlastSeqInfoSrc {
    /// Method to retrieve a sequence identifier given its ordinal number.
    fn get_id(&self, index: u32) -> Result<Vec<CSeq_id>, CException>;
    /// Method to retrieve the sequence location given its ordinal number.
    fn get_seq_loc(&self, index: u32) -> Result<Arc<CSeq_loc>, CException>;
    /// Method to retrieve a sequence length given its ordinal number.
    fn get_length(&self, index: u32) -> Result<u32, CException>;
    /// Returns the size of the underlying container of sequences
    fn size(&self) -> Result<usize, CException>;
    /// Returns true if the subject is restricted by a GI list.
    fn has_gi_list(&self) -> bool;
    /// Retrieves the subject masks for the corresponding index; true if there were masks for the target range
    fn get_masks(&self, index: u32, target_range: &TSeqRange, retval: &mut TMaskedSubjRegions) -> Result<bool, CException>;
    /// The same for several ranges
    fn get_masks_ranges(&self, index: u32, target_ranges: &[TSeqRange], retval: &mut TMaskedSubjRegions) -> Result<bool, CException>;
    /// Return true if the implementation can return anything besides a seq-loc for the entire sequence.
    fn can_return_partial_sequence(&self) -> bool;
}

/// Retrieves subject sequence Seq-id and length; `None` instead of the id if there is none.
pub fn get_sequence_length_and_id(seqinfo_src: &dyn IBlastSeqInfoSrc, oid: i32) -> Result<(Option<CSeq_id>, TSeqPos), CException> {
    let seqid_list = seqinfo_src.get_id(oid as u32)?;
    let id = find_best_choice(&seqid_list, CSeq_id::best_rank_score);
    let seqid = id.map(|id| if matches!(id, CSeq_id::e_Gi(_)) { id.clone() } else { seqid_list[0].clone() });
    Ok((seqid, seqinfo_src.get_length(oid as u32)?))
}

/// The same, with the id that `rank_func` likes best
pub fn get_sequence_length_and_id_ranked(seqinfo_src: &dyn IBlastSeqInfoSrc, oid: i32, rank_func: fn(&CSeq_id) -> i32) -> Result<(Option<CSeq_id>, TSeqPos), CException> {
    let seqid_list = seqinfo_src.get_id(oid as u32)?;
    let seqid = find_best_choice(&seqid_list, rank_func).cloned();
    Ok((seqid, seqinfo_src.get_length(oid as u32)?))
}

/// Get GIs for the OID, if the sequences are restricted by a GI list
pub fn get_filtered_redundant_gis(seqinfo_src: &dyn IBlastSeqInfoSrc, oid: i32, gis: &mut Vec<TGi>) -> Result<(), CException> {
    gis.clear();
    if !seqinfo_src.has_gi_list() {
        return Ok(());
    }
    gis.extend(seqinfo_src.get_id(oid as u32)?.iter().filter_map(|id| if let CSeq_id::e_Gi(gi) = id { Some(*gi) } else { None }));
    gis.sort_unstable();
    Ok(())
}

/// Get Seqid list for the OID, if the sequences are restricted by a GI list
pub fn get_filtered_redundant_seqids(seqinfo_src: &dyn IBlastSeqInfoSrc, oid: i32, seqids: &mut Vec<string>, use_gi: bool) -> Result<(), CException> {
    seqids.clear();
    if !seqinfo_src.has_gi_list() {
        return Ok(());
    }
    for id in &seqinfo_src.get_id(oid as u32)? {
        let prefix: &[u8] = if use_gi {
            if !matches!(id, CSeq_id::e_Gi(_)) {
                continue;
            }
            b"gi:"
        } else {
            if !id.get_textseq_id().is_some_and(|tsid| tsid.accession.is_some()) && !matches!(id, CSeq_id::e_Pdb(_)) {
                continue;
            }
            b"seqid:"
        };
        seqids.push([prefix, &id.get_seq_id_string(true)].concat());
    }
    Ok(())
}
