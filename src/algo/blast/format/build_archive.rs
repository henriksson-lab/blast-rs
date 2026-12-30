//! algo/blast/format/build_archive: Build archive format as ASN.1.
use ncbi_toolkit::STR;
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::api::blast_results::CSearchResultSet;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::remote_blast::convert_to_remote_masks;
use crate::algo::blast::api::search_strategy::CExportStrategy;
use crate::algo::blast::api::uniform_search::CSearchDatabase;
use crate::algo::blast::api::version::blast_version_print;
use crate::algo::blast::core::blast_stat::Blast_KarlinBlk;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::seq::seqlocinfo::*;
use ncbi_toolkit::objects::*;

fn s_convert_to_cblast_ka_block(kablk: *const Blast_KarlinBlk, gapped: bool) -> CBlast4_ka_block {
    match unsafe { kablk.as_ref() } {
        Some(kablk) => CBlast4_ka_block { lambda: kablk.lambda, k: kablk.k, h: kablk.h, gapped },
        None => CBlast4_ka_block { lambda: -1.0, k: -1.0, h: -1.0, gapped },
    }
}

fn s_build_archive_all(export_strategy: &CExportStrategy, options_handle: &CBlastOptionsHandle, results: &CSearchResultSet) -> Result<CBlast4_archive, CException> {
    // First add the request.
    let mut net_request = export_strategy.get_search_strategy();
    net_request.ident = Some(blast_version_print());
    let is_psiblast = matches!(&net_request.body, CBlast4_request_body::e_Queue_search(queue_search) if queue_search.service == b"psi");

    // Now add the results
    let mut seqalign_set = CSeq_align_set::default();
    let mut ka_blocks = None;
    let mut mask_vector = TSeqLocInfoVector::default();
    let mut effective_search_space = 0;
    let mut length_adjustment = 0;
    for result in results.iter() {
        if let Some(result_set) = result.get_seq_align() {
            seqalign_set.extend(result_set.iter().cloned());
        }
        if ka_blocks.is_none() {
            let ancill_data = deref(result.get_ancillary_data())?;
            let (ungapped, gapped) = if is_psiblast {
                (ancill_data.get_psi_ungapped_karlin_blk(), ancill_data.get_psi_gapped_karlin_blk())
            } else {
                (ancill_data.get_ungapped_karlin_blk(), ancill_data.get_gapped_karlin_blk())
            };
            ka_blocks = Some(vec![s_convert_to_cblast_ka_block(ungapped, false), s_convert_to_cblast_ka_block(gapped, true)]);
            effective_search_space = ancill_data.get_search_space();
            length_adjustment = ancill_data.get_length_adjustment();
        }
        mask_vector.push(result.get_masked_query_regions().clone());
    }
    let masks = convert_to_remote_masks(&mask_vector, options_handle.get_options().get_program_type())?;
    let search_stats = vec![
        STR!("Effective search space: ", effective_search_space.to_string()),
        STR!("Effective search space used: ", effective_search_space.to_string()),
        STR!("Length adjustment: ", length_adjustment.to_string()),
    ];
    let net_results = CBlast4_get_search_results_reply { alignments: Some(seqalign_set), masks: Some(masks), ka_blocks, search_stats: Some(search_stats), ..Default::default() };
    Ok(CBlast4_archive { request: net_request, results: net_results, ..Default::default() })
}

/// Function to build an archive (as a CRef<objects::CBlast4_archive>) from a query against a database.
/// `num_iters`: psiblast iteration number, 0 if not psiblast
pub fn blast_build_archive(queries: &dyn IQueryFactory, options_handle: &CBlastOptionsHandle, results: &CSearchResultSet, search_db: &CSearchDatabase, num_iters: u32) -> Result<CBlast4_archive, CException> {
    let export_strategy = CExportStrategy::with_database(Some(queries), options_handle, search_db, b"", num_iters)?;
    s_build_archive_all(&export_strategy, options_handle, results)
}

/// The same for bl2seq
pub fn blast_build_archive_subjects(queries: &dyn IQueryFactory, options_handle: &CBlastOptionsHandle, results: &CSearchResultSet, subjects: &dyn IQueryFactory) -> Result<CBlast4_archive, CException> {
    let export_strategy = CExportStrategy::with_subject(Some(queries), options_handle, subjects, b"")?;
    s_build_archive_all(&export_strategy, options_handle, results)
}

/// The same for a search with a PSSM
pub fn blast_build_archive_pssm(pssm: &CPssmWithParameters, options_handle: &CBlastOptionsHandle, results: &CSearchResultSet, search_db: &CSearchDatabase, num_iters: u32) -> Result<CBlast4_archive, CException> {
    let export_strategy = CExportStrategy::with_pssm(pssm, options_handle, search_db, b"", num_iters)?;
    s_build_archive_all(&export_strategy, options_handle, results)
}
