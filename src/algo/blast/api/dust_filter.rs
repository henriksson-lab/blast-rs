//! algo/blast/api/dust_filter: masks low complexity in nucleotide queries.
use super::blast_aux_priv::packed_seq_loc_to_masked_query_regions;
use super::blast_nucl_options::CBlastNucleotideOptionsHandle;
use super::sseqloc::*;
use crate::algo::blast::core::blast_program::eBlastTypeBlastn;
use crate::algo::dustmask::symdust::CSymDustMasker;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::seq::seq_loc_mapper_base::CSeq_loc_Mapper_Base;
use ncbi_toolkit::objects::seqloc::seq_loc::*;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use ncbi_toolkit::objmgr::util::seq_loc_util as sequence;
use std::sync::Arc;

/// `Blast_FindDustFilterLoc(queries, nucl_handle)`
pub fn blast_find_dust_filter_loc_options(queries: &TSeqLocVector, nucl_handle: Option<&CBlastNucleotideOptionsHandle>) -> Result<(), CException> {
    // Either non-blastn search or dust filtering not desired.
    let Some(nucl_handle) = nucl_handle.filter(|h| h.get_dust_filtering()) else {
        return Ok(());
    };
    blast_find_dust_filter_loc(queries, nucl_handle.get_dust_filtering_level() as u32, nucl_handle.get_dust_filtering_window() as u32, nucl_handle.get_dust_filtering_linker() as u32)
}

/// Maps positions within the location to the sequence.
fn s_create_seq_loc_mapper(query_id: &CSeq_id, target_seqloc: &CSeq_loc, scope: &CScope) -> Result<CSeq_loc_Mapper_Base, CException> {
    CSeq_loc_Mapper_Base::from_whole(query_id, sequence::get_length_id(query_id, Some(scope))?, target_seqloc)
}

fn s_combine_dust_masks_with_user_provided_masks(
    data: &CSeqVector,
    seqloc: &CSeq_loc,
    scope: &CScope,
    query_id: &CSeq_id,
    orig_query_mask: &mut Option<Arc<CSeq_loc>>,
    level: u32,
    window: u32,
    linker: u32,
) -> Result<(), CException> {
    let mut duster = CSymDustMasker::new(level, window, linker);
    let locs = duster.get_masked_ints(query_id, data)?;
    if locs.0.is_empty() {
        return Ok(());
    }

    // The original switches off a warning of the mapper here (its lengths don't match); ours has no warnings.
    let mapper = s_create_seq_loc_mapper(query_id, seqloc, scope)?;
    let query_masks = mapper.map(&CSeq_loc::e_Packed_int(locs))?;

    const kTopFlags: TOpFlags = fStrand_Ignore | fMerge_All | fSort;
    let mut mask = match orig_query_mask {
        Some(orig) if !matches!(**orig, CSeq_loc::e_Null(_)) => orig.add_flags(&query_masks, kTopFlags)?,
        // The original calls Merge() here and ignores its result
        _ => query_masks,
    };

    if matches!(mask, CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_)) {
        *orig_query_mask = None;
        return Ok(());
    }

    if matches!(mask, CSeq_loc::e_Whole(_)) {
        // ChangeToPackedInt can process an interval
        mask = CSeq_loc::from_interval(query_id, 0, sequence::get_length_id(query_id, Some(scope))?.wrapping_sub(1), eNa_strand_unknown);
    }

    mask.change_to_packed_int()?;
    *orig_query_mask = Some(Arc::new(mask));
    Ok(())
}

/// `Blast_FindDustFilterLoc(TSeqLocVector&, ...)`: finds dust locations for a set of sequences and adds
/// them to their masks.
pub fn blast_find_dust_filter_loc(queries: &TSeqLocVector, level: u32, window: u32, linker: u32) -> Result<(), CException> {
    for query in queries {
        let data = CSeqVector::from_loc(&query.seqloc, &query.scope, EVectorCoding::eCoding_Iupac, eNa_strand_unknown)?;
        let query_id = deref(query.seqloc.get_id())?;
        let mut mask = query.mask();
        s_combine_dust_masks_with_user_provided_masks(&data, &query.seqloc, &query.scope, query_id, &mut mask, level, window, linker)?;
        query.set_mask(mask);
    }
    Ok(())
}

/// `Blast_FindDustFilterLoc(CBlastQueryVector&, ...)`
pub fn blast_find_dust_filter_loc_vector(queries: &CBlastQueryVector, level: u32, window: u32, linker: u32) -> Result<(), CException> {
    for i in 0..queries.size() {
        let seqloc = queries.get_query_seq_loc(i);
        let scope = queries.get_scope(i);
        let data = CSeqVector::from_loc(seqloc, scope, EVectorCoding::eCoding_Iupac, eNa_strand_unknown)?;
        let query_id = deref(seqloc.get_id())?;
        let mut masks = queries.get_masks(i).map(Arc::new);
        s_combine_dust_masks_with_user_provided_masks(&data, seqloc, scope, query_id, &mut masks, level, window, linker)?;

        if masks.is_some() {
            let mqr = packed_seq_loc_to_masked_query_regions(masks.as_deref(), eBlastTypeBlastn, false)?;
            queries.set_masked_regions(i, mqr);
        }
    }
    Ok(())
}
