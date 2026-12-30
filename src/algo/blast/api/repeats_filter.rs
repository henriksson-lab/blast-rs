//! algo/blast/api/repeats_filter_cxx: masks repeats in nucleotide queries by a search of a repeat database.
use super::blast_aux::c_seq_loc2_blast_seq_loc;
use super::blast_aux_priv::packed_seq_loc_to_masked_query_regions;
use super::blast_nucl_options::CBlastNucleotideOptionsHandle;
use super::blast_options::EAPILocality::eLocal;
use super::blast_results::CSearchResultSet;
use super::blast_setup::CBlastQueryFilteredFrames;
use super::local_blast::CLocalBlast;
use super::objmgr_query_data::CObjMgr_QueryFactory;
use super::sseqloc::*;
use super::uniform_search::EMoleculeType::eBlastDbIsNucleotide;
use super::uniform_search::*;
use crate::algo::blast::core::blast_def::BlastSeqLoc;
use crate::algo::blast::core::blast_filter::*;
use crate::algo::blast::core::blast_program::{EBlastProgramType, eBlastTypeBlastn};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::seq_loc_util as sequence;
use std::ptr::null_mut;
use std::sync::Arc;

/// Convert a list of mask locations to a CSeq_loc
unsafe fn s_blast_seq_loc2_cseqloc(query: &CSeq_loc, scope: &CScope, loc_list: *mut BlastSeqLoc) -> Result<Option<CSeq_loc>, CException> {
    if loc_list.is_null() {
        return Ok(None);
    }
    let mut ints = CPacked_seqint::default();
    let mut loc = loc_list;
    unsafe {
        while !loc.is_null() {
            ints.add_interval(sequence::get_id(query, Some(scope))?, (*(*loc).ssr).left as TSeqPos, (*(*loc).ssr).right as TSeqPos, eNa_strand_unknown);
            loc = (*loc).next;
        }
    }
    Ok(Some(CSeq_loc::e_Packed_int(ints)))
}

/// Convert a list of mask locations to a TMaskedQueryRegions object.
unsafe fn s_blast_seq_loc2_masked_regions(query: &CSeq_loc, scope: &CScope, loc_list: *mut BlastSeqLoc, program: EBlastProgramType) -> Result<TMaskedQueryRegions, CException> {
    let sloc = unsafe { s_blast_seq_loc2_cseqloc(query, scope, loc_list) }?;
    packed_seq_loc_to_masked_query_regions(sloc.as_ref(), program, false)
}

/// Build a list of BlastSeqLoc's from a set of Dense-seg contained in a Seq-align-set.
unsafe fn s_seq_align_to_blast_seq_loc(alignment: &CSeq_align_set, locs: &mut *mut BlastSeqLoc) {
    for itr in &alignment.0 {
        let CSeq_align_C_Segs::e_Denseg(seg) = &itr.segs else {
            debug_assert!(false);
            continue;
        };
        let k_num_segments = seg.numseg as usize;
        let starts = &seg.starts;
        let lengths = &seg.lens;
        let strands = seg.strands.as_deref().unwrap_or_default();
        debug_assert!(k_num_segments * 2 == starts.len());
        debug_assert!(k_num_segments == lengths.len());
        debug_assert!(k_num_segments * 2 == strands.len());

        let (left, right);
        if strands[0] == strands[1] {
            left = starts[0];
            right = starts[(k_num_segments - 1) * 2] + lengths[k_num_segments - 1] as i32 - 1;
        } else {
            left = starts[(k_num_segments - 1) * 2];
            right = starts[0] + lengths[0] as i32 - 1;
        }
        unsafe { blast_seq_loc_new(locs, left, right) };
    }
}

/// Fills the mask locations in the query SSeqLoc structures, as if it was a lower case mask, given the
/// results of a BLAST search against a database of repeats.
fn s_fill_mask_loc_from_blast_results(query: &TSeqLocVector, results: &CSearchResultSet) -> Result<(), CException> {
    debug_assert!(results.get_num_results() == query.len());

    for (query_index, q) in query.iter().enumerate() {
        let result = results.at(query_index);
        let Some(align) = result.get_seq_align().filter(|a| !a.0.is_empty()) else {
            continue;
        };

        // Get the previously existing mask, and append the repeats
        unsafe {
            let mut loc_list = c_seq_loc2_blast_seq_loc(q.mask().as_deref())?;
            s_seq_align_to_blast_seq_loc(&align, &mut loc_list);

            // Make the intervals unique
            blast_seq_loc_combine(&mut loc_list, REPEAT_MASK_LINK_VALUE);

            // Create a CSeq_loc with these locations and fill it for the respective query
            let filter_seqloc = s_blast_seq_loc2_cseqloc(&q.seqloc, &q.scope, loc_list);
            blast_seq_loc_free(loc_list);
            q.set_mask(filter_seqloc?.map(Arc::new));
        }
    }
    Ok(())
}

/// Fills the mask locations in the queries, as if it was a lower case mask, given the results of a BLAST
/// search against a database of repeats.
fn s_fill_mask_loc_from_blast_results_vector(query: &CBlastQueryVector, results: &CSearchResultSet, program: EBlastProgramType) -> Result<(), CException> {
    debug_assert!(results.get_num_results() == query.size());

    for qindex in 0..query.size() {
        let result = results.at(qindex);
        let Some(align) = result.get_seq_align().filter(|a| !a.0.is_empty()) else {
            continue;
        };

        // Get the previously existing masks, from both frames
        let mqr = query.get_masked_regions(qindex);
        let mut frames = CBlastQueryFilteredFrames::from_regions(program, &mqr)?;
        let used = frames.list_frames().clone();

        unsafe {
            let mut loc_list: *mut BlastSeqLoc = null_mut();
            for pframe in used {
                // Pick up the masks for this frame, and pull them out of the container
                let locs1 = *frames.at(pframe)?;
                frames.release(pframe);

                let mut pplast = &mut loc_list as *mut *mut BlastSeqLoc;
                while !(*pplast).is_null() {
                    pplast = &mut (**pplast).next;
                }
                *pplast = locs1;
            }

            s_seq_align_to_blast_seq_loc(&align, &mut loc_list);

            // Make the intervals unique
            blast_seq_loc_combine(&mut loc_list, REPEAT_MASK_LINK_VALUE);

            // Create a TMaskedQueryRegions with these locations and fill it for the respective query
            let filter_seqloc = s_blast_seq_loc2_masked_regions(query.get_query_seq_loc(qindex), query.get_scope(qindex), loc_list, program);
            blast_seq_loc_free(loc_list);
            query.set_masked_regions(qindex, filter_seqloc?);
        }
    }
    Ok(())
}

/// Create an options handle with the defaults set for a repeats filtering search.
fn s_create_repeats_search_options() -> Result<CBlastNucleotideOptionsHandle, CException> {
    let opts = CBlastNucleotideOptionsHandle::new(eLocal)?;
    opts.set_traditional_blastn_defaults()?;
    opts.set_mismatch_penalty(REPEATS_SEARCH_PENALTY)?;
    opts.set_match_reward(REPEATS_SEARCH_REWARD)?;
    opts.set_cutoff_score(REPEATS_SEARCH_MINSCORE)?;
    opts.set_gap_x_dropoff_final(REPEATS_SEARCH_XDROP_FINAL as f64)?;
    opts.set_x_dropoff(REPEATS_SEARCH_XDROP_UNGAPPED as f64)?;
    opts.set_gap_opening_cost(REPEATS_SEARCH_GAP_OPEN)?;
    opts.set_gap_extension_cost(REPEATS_SEARCH_GAP_EXTEND)?;
    opts.set_dust_filtering(false)?;
    opts.set_word_size(REPEATS_SEARCH_WORD_SIZE)?;
    Ok(opts)
}

/// `Blast_FindRepeatFilterLoc(TSeqLocVector&, const char*)`: finds repeats locations for a given set of
/// sequences.
pub fn blast_find_repeat_filter_loc(query: &TSeqLocVector, filter_db: &string) -> Result<(), CException> {
    let target_db = CSearchDatabase::new(filter_db, eBlastDbIsNucleotide);
    let repeat_opts = s_create_repeats_search_options()?;

    // Remove any lower case masks, because they should not be used for the repeats locations search.
    let lcase_mask_v: Vec<_> = query.iter().map(|q| q.mask()).collect();
    for q in query {
        q.set_mask(None);
    }

    let query_factory = Arc::new(CObjMgr_QueryFactory::new(query)?);
    let results = CLocalBlast::from_database(query_factory, &repeat_opts, &target_db)?.run()?;

    // Restore the lower case masks
    for (q, mask) in query.iter().zip(lcase_mask_v) {
        q.set_mask(mask);
    }

    // Extract the repeat locations and combine them with the previously existing mask in queries.
    s_fill_mask_loc_from_blast_results(query, &results)
}

/// `Blast_FindRepeatFilterLoc(CBlastQueryVector&, const char*)`
pub fn blast_find_repeat_filter_loc_vector(queries: &CBlastQueryVector, filter_db: &string) -> Result<(), CException> {
    let target_db = CSearchDatabase::new(filter_db, eBlastDbIsNucleotide);
    let repeat_opts = s_create_repeats_search_options()?;

    // Remove any lower case masks, because they should not be used for the repeats locations search.
    let mut temp_queries = CBlastQueryVector::new();
    for i in 0..queries.size() {
        temp_queries.add_query(Arc::new(CBlastSearchQuery::new(queries.get_query_seq_loc(i).clone(), queries.get_scope(i).clone())?));
    }

    let query_factory = Arc::new(CObjMgr_QueryFactory::from_query_vector(Arc::new(temp_queries))?);
    let results = CLocalBlast::from_database(query_factory, &repeat_opts, &target_db)?.run()?;

    // Extract the repeat locations and combine them with the previously existing mask in queries.
    s_fill_mask_loc_from_blast_results_vector(queries, &results, eBlastTypeBlastn)
}
