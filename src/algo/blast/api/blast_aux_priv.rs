//! algo/blast/api/blast_aux_priv: auxiliary functions of the C++ side.
use super::blast_dbindex::{clear_db_index_callbacks, set_up_db_index_callbacks};
use super::blast_aux::CSBlastProgress;
use super::blast_exception::CBlastException;
use super::blast_mtlock::blast_cmt_lockinit;
use super::blast_options::CBlastOptions;
use super::blast_results::{CBlastAncillaryData, CSearchResultSet, TAncillaryVector, TQueryIdVector};
use super::blast_types::*;
use super::psiblast_aux_priv::psi_blast_setup_score_block;
use super::query_data::IQueryFactory;
use super::setup_factory::*;
use super::split_query::CQuerySplitter;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_def::eTracebackSearch;
use crate::algo::blast::core::blast_diagnostics::blast_diagnostics_free;
use crate::algo::blast::core::blast_hspstream::*;
use crate::algo::blast::core::blast_message::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, blast_seq_src_get_name};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, blast_score_blk_free};
use crate::algo::blast::core::lookup_wrap::lookup_table_wrap_free;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::scoremat::CPssmWithParameters;
use ncbi_toolkit::objects::seq::seqlocinfo::*;
use ncbi_toolkit::objects::seqloc::*;
use core::ffi::CStr;
use core::ptr::null_mut;
use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;

/// Create a single CSeq_loc of type whole from the first id in the list.
pub fn create_whole_seq_loc_from_ids(seqids: &[CSeq_id]) -> Result<Arc<CSeq_loc>, CException> {
    debug_assert!(!seqids.is_empty());
    Ok(Arc::new(CSeq_loc::e_Whole(deref(seqids.first())?.clone())))
}

/// Converts a CSeq_loc into a TMaskedQueryRegions object. If the program type is a translated program
/// or `assume_both_strands`, masks go to both strands.
pub fn packed_seq_loc_to_masked_query_regions(sloc_in: Option<&CSeq_loc>, prog: EBlastProgramType, assume_both_strands: bool) -> Result<TMaskedQueryRegions, CException> {
    let psi = match sloc_in {
        None | Some(CSeq_loc::e_not_set | CSeq_loc::e_Empty(_) | CSeq_loc::e_Null(_)) => return Ok(TMaskedQueryRegions::default()),
        Some(CSeq_loc::e_Int(iv)) => std::slice::from_ref(iv),
        Some(CSeq_loc::e_Packed_int(psi)) => &psi.0[..],
        _ => NCBI_THROW!(CBlastException, eNotSupported, "Unsupported Seq-loc type used for mask"),
    };

    let mut mqr = TMaskedQueryRegions::default();
    for iv in psi {
        if unsafe { blast_query_is_protein(prog) } != 0 {
            mqr.push(CSeqLocInfo::new(iv.clone(), eFrameNotSet)?);
        } else {
            let (mut do_pos, mut do_neg) = match iv.strand {
                Some(eNa_strand_plus) => (true, false),
                Some(eNa_strand_minus) => (false, true),
                Some(eNa_strand_both) | None => (true, true),
                _ => NCBI_THROW!(CBlastException, eNotSupported, "Unsupported strand type used for query"),
            };
            if assume_both_strands {
                do_pos = true;
                do_neg = true;
            }
            if do_pos {
                mqr.push(CSeqLocInfo::new(iv.clone(), eFramePlus1)?);
            }
            if do_neg {
                mqr.push(CSeqLocInfo::new(iv.clone(), eFrameMinus1)?);
            }
        }
    }
    Ok(mqr)
}

/// Converts a TMaskedQueryRegions into a CSeq_loc
pub fn masked_query_regions_to_packed_seq_loc(sloc: &TMaskedQueryRegions) -> Option<CSeq_loc> {
    if sloc.is_empty() {
        return None;
    }
    sloc.convert_to_cpacked_seqint().map(CSeq_loc::e_Packed_int)
}

/// Converts the Blast_Message structure into a TSearchMessages object.
pub unsafe fn blast_message2_t_search_messages(mut blmsg: *const Blast_Message, query_info: *const BlastQueryInfo, messages: &mut TSearchMessages) {
    if blmsg.is_null() || query_info.is_null() {
        return;
    }

    let num_queries = (*query_info).num_queries as usize;
    if messages.len() != num_queries {
        messages.resize(num_queries, TQueryMessages::default());
    }

    while !blmsg.is_null() {
        let kContext = (*blmsg).context;
        let msg = CStr::from_ptr((*blmsg).message).to_bytes().to_vec();
        if kContext != kBlastMessageNoContext {
            // applies only to a single query
            let query_index = (*(*query_info).contexts.add(kContext as usize)).query_index;
            messages[query_index as usize].push(Arc::new(CSearchMessage::new((*blmsg).severity, query_index, msg)));
        } else {
            // applies to all queries
            let sm = Arc::new(CSearchMessage::new((*blmsg).severity, kBlastMessageNoContext, msg));
            for query_messages in messages.iter_mut() {
                query_messages.push(sm.clone());
            }
        }
        blmsg = (*blmsg).next;
    }
    messages.remove_duplicates();
}

/// Converts the return values from CORE functions into a string
pub fn blast_error_code2_string(error_code: i16) -> string {
    unsafe {
        let mut blast_msg: *mut Blast_Message = null_mut();
        blast_perror(&mut blast_msg, error_code, kBlastMessageNoContext);
        let retval = if blast_msg.is_null() { string::new() } else { CStr::from_ptr((*blast_msg).message).to_bytes().to_vec() };
        blast_message_free(blast_msg);
        retval
    }
}

/// Return type of the BlastSetupPreliminarySearch function
pub struct SBlastSetupData {
    pub m_InternalData: CRefInternalData,
    pub m_QuerySplitter: CQuerySplitter,
    /// Regions of the queries that were filtered
    pub m_Masks: TSeqLocInfoVector,
    /// Warnings and error messages
    pub m_Messages: TSearchMessages,
}

impl SBlastSetupData {
    pub fn new(qf: Arc<dyn IQueryFactory>, opts: Arc<CBlastOptions>) -> Result<Self, CException> {
        Ok(SBlastSetupData {
            m_InternalData: Rc::new(RefCell::new(SInternalData::default())),
            m_QuerySplitter: CQuerySplitter::new(qf, opts)?,
            m_Masks: TSeqLocInfoVector::default(),
            m_Messages: TSearchMessages::default(),
        })
    }
}

/// Set up internal data structures used by the BLAST CORE engine
pub fn blast_setup_preliminary_search(query_factory: &Arc<dyn IQueryFactory>, options: &Arc<CBlastOptions>, num_threads: usize) -> Result<SBlastSetupData, CException> {
    blast_setup_preliminary_search_ex(query_factory, options, None, null_mut(), num_threads)
}

/// Extended interface to set up internal data structures used by the BLAST CORE engine: with a PSSM for
/// PSI-BLAST, and the sequence source that the name of the database and data for the lookup table come from
pub fn blast_setup_preliminary_search_ex(qf: &Arc<dyn IQueryFactory>, options: &Arc<CBlastOptions>, pssm: Option<&CPssmWithParameters>, seqsrc: *mut BlastSeqSrc, num_threads: usize) -> Result<SBlastSetupData, CException> {
    let mut retval = SBlastSetupData::new(qf.clone(), options.clone())?;
    options.validate()?;

    let is_multi_threaded = num_threads > 1;

    // Try to open the index
    if options.get_use_index() {
        CSetupFactory::initialize_megablast_db_index(options)?;
        clear_db_index_callbacks();
    }

    // Set up the query data
    let query_data = qf.make_local_query_data(options)?;
    let queries = query_data.get_sequence_blk()?;
    let query_info = query_data.get_query_info()?;
    let internal_data = retval.m_InternalData.clone();
    let mut internal_data = internal_data.borrow_mut();
    internal_data.m_Queries = queries;
    internal_data.m_QueryInfo = query_info;

    // get any warning messages from instantiating the queries
    retval.m_Messages.resize(query_data.get_num_queries(), TQueryMessages::default());
    retval.m_Messages.combine(&query_data.get_messages());

    if unsafe { blast_program_is_rps_blast(options.get_program_type()) } != 0 {
        let name = unsafe { blast_seq_src_get_name(seqsrc) };
        let rps_dbname = if name.is_null() { string::new() } else { unsafe { CStr::from_ptr(name) }.to_bytes().to_vec() };
        internal_data.m_RpsData = Some(CSetupFactory::create_rps_structures(&rps_dbname, options)?);
    }

    let opts_memento = options.create_snapshot();

    let mut lookup_segments = null_mut();
    let sbp = match CSetupFactory::create_score_block(&opts_memento, &*query_data, &mut lookup_segments, &mut retval.m_Messages, Some(&mut retval.m_Masks), internal_data.m_RpsData.as_deref()) {
        Ok(sbp) => sbp,
        Err(e) if e.is_a("CBlastException") => {
            let kCatchThisError = unsafe { CStr::from_ptr(kBlastErrMsg_CantCalculateUngappedKAParams) }.to_bytes();
            if e.get_msg() == kCatchThisError {
                // work around so that the search with invalid queries goes on
                drop(internal_data);
                return Ok(retval);
            }
            let mut r = CException::new(file!(), line!(), "CBlastException", CBlastException::eCoreBlastError, e.get_msg().clone()).code_string("eCoreBlastError");
            r.m_predecessor = Some(Box::new(e));
            return Err(r);
        }
        Err(e) => return Err(e),
    };
    let lookup_segments_wrap = Arc::new(unsafe { CBlastSeqLocWrap::new(lookup_segments) });
    internal_data.m_ScoreBlk = Some(Arc::new(TBlastScoreBlk::new(sbp, Some(blast_score_blk_free))));
    if let Some(pssm) = pssm {
        if query_data.get_num_queries() > 1 {
            NCBI_THROW!(CBlastException, eNotSupported, "Multiple queries cannot be specified with a PSSM");
        }
        unsafe { psi_blast_setup_score_block(sbp, pssm, &mut retval.m_Messages, options)? };
    }

    // Initialize callbacks needed for indexed search.
    if options.get_use_index() {
        set_up_db_index_callbacks();
    }

    if !retval.m_QuerySplitter.is_query_split() {
        let lut = CSetupFactory::create_lookup_table(&*query_data, &opts_memento, sbp, &lookup_segments_wrap, internal_data.m_RpsData.as_deref(), seqsrc, num_threads)?;
        internal_data.m_LookupTable = Some(Arc::new(TLookupTableWrap::new(lut, Some(lookup_table_wrap_free))));
    }

    let diags = if is_multi_threaded { CSetupFactory::create_diagnostics_structure_mt() } else { CSetupFactory::create_diagnostics_structure() };
    internal_data.m_Diagnostics = Some(Arc::new(TBlastDiagnostics::new(diags, Some(blast_diagnostics_free))));

    let hsp_writer = CSetupFactory::create_hsp_writer(&opts_memento, queries, query_info);
    let hsp_stream = CSetupFactory::create_hsp_stream(&opts_memento, query_data.get_num_queries(), hsp_writer);
    unsafe {
        if is_multi_threaded {
            blast_hsp_stream_register_mt_lock(hsp_stream, blast_cmt_lockinit());
        }
        blast_hsp_stream_register_pipe(hsp_stream, CSetupFactory::create_hsp_pipe(&opts_memento, query_info), eTracebackSearch);
    }
    internal_data.m_HspStream = Some(Arc::new(TBlastHSPStream::new(hsp_stream, Some(blast_hsp_stream_free))));

    // get any warning messages from the setup
    retval.m_Messages.combine(&query_data.get_messages());

    if retval.m_QuerySplitter.is_query_split() {
        query_data.flush_sequence_data();
        internal_data.m_Queries = null_mut();
    }

    internal_data.m_FnInterrupt = None;
    internal_data.m_ProgressMonitor = Some(Arc::new(CSBlastProgress::new(null_mut())));
    drop(internal_data);
    Ok(retval)
}

/// Builds an CBlastAncillaryData for each result
pub unsafe fn build_blast_ancillary_data(program: EBlastProgramType, query_ids: &TQueryIdVector, sbp: *const BlastScoreBlk, qinfo: *const BlastQueryInfo, alignments: &TSeqAlignVector, result_type: EResultType, retval: &mut TAncillaryVector) {
    retval.clear();

    if blast_program_is_phi_blast(program) != 0 {
        let s = Arc::new(CBlastAncillaryData::from_core(program, 0, sbp, qinfo));
        // Since we don't support multiple queries, just add the same thing for every pattern
        retval.resize(alignments.len(), Some(s));
    } else if result_type == eSequenceComparison {
        let num_subjects = alignments.len() / query_ids.len();
        let mut i = 0;
        while i < alignments.len() {
            let s = Arc::new(CBlastAncillaryData::from_core(program, (i / num_subjects) as i32, sbp, qinfo));
            retval.extend((0..num_subjects).map(|_| Some(s.clone())));
            i += num_subjects;
        }
    } else {
        retval.extend((0..alignments.len()).map(|i| Some(Arc::new(CBlastAncillaryData::from_core(program, i as i32, sbp, qinfo)))));
    }
}

/// Assembles a result set from the results for all queries
pub unsafe fn blast_build_search_result_set(
    query_ids: &TQueryIdVector,
    sbp: *const BlastScoreBlk,
    qinfo: *const BlastQueryInfo,
    program: EBlastProgramType,
    alignments: TSeqAlignVector,
    messages: &mut TSearchMessages,
    subj_masks: &[TSeqLocInfoVector],
    query_masks: Option<&TSeqLocInfoVector>,
    result_type: EResultType,
) -> Result<CSearchResultSet, CException> {
    let is_phi = blast_program_is_phi_blast(program) != 0;

    // For PHI BLAST we need to make copies of the query Seq-id
    let mut qlocs = TQueryIdVector::new();
    if is_phi {
        qlocs.resize(alignments.len(), query_ids[0].clone());
    } else if result_type == eSequenceComparison {
        let num_subjects = alignments.len() / query_ids.len();
        let mut i = 0;
        while i < alignments.len() {
            qlocs.extend((0..num_subjects).map(|_| query_ids[i / num_subjects].clone()));
            i += num_subjects;
        }
    } else {
        qlocs.clone_from(query_ids);
    }

    let mut ancillary_data = TAncillaryVector::new();
    build_blast_ancillary_data(program, query_ids, sbp, qinfo, &alignments, result_type, &mut ancillary_data);

    // N.B.: the messages for PHI-BLAST are those of the only query
    if messages.len() < alignments.len() {
        messages.resize(alignments.len(), TQueryMessages::default());
    }

    let phi_query_info = if is_phi { (*qinfo).pattern_info } else { null_mut() };
    let retval = CSearchResultSet::new(qlocs, alignments, messages.clone(), ancillary_data, query_masks, result_type, phi_query_info)?;
    if subj_masks.len() == retval.size() {
        for (result, masks) in retval.iter().zip(subj_masks) {
            result.set_subject_masks(masks);
        }
    }
    Ok(retval)
}
