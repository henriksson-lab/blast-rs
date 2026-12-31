//! algo/blast/api/blast_aux: owners of the C core's structures, names of programs, messages, masks.
//!
//! Left out: the wrappers' `DebugDump`.
use super::blast_exception::CBlastException;
use super::blast_options_handle::{CBlastOptionsFactory, eAll};
use super::blast_types::*;
use crate::algo::blast::core::blast_filter::CBlastSeqLoc;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_extend::*;
use crate::algo::blast::core::blast_filter::*;
use crate::algo::blast::core::blast_gapalign::*;
use crate::algo::blast::core::blast_hits::*;
use crate::algo::blast::core::blast_message::*;
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_parameters::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_psi::*;
use crate::algo::blast::core::blast_query_info::*;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_seqsrc_impl::BlastSeqSrcIterator;
use crate::algo::blast::core::blast_stat::*;
use crate::algo::blast::core::blast_util::*;
use crate::algo::blast::core::gencode_singleton::*;
use crate::algo::blast::core::lookup_wrap::*;
use crate::algo::blast::core::pattern::sphi_query_info_free;
use crate::algo::blast::core::ncbi_std::INT1_MAX;
use ncbi_toolkit::corelib::ncbidiag::{CDiagHandler, SDiagMessage, get_diag_handler};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::seq_map::CSeqMap;
use ncbi_toolkit::objmgr::seq_map_ci::SSeqMapSelector;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::blast::CBlast4_error;
use ncbi_toolkit::objects::seq::*;
use ncbi_toolkit::objects::seq::seqport_util::CSeqportUtil;
use ncbi_toolkit::objects::seq::{CSeq_data, CSeq_data_E_Choice};
use ncbi_toolkit::objects::seqfeat::genetic_code_table::CGen_code_table;
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::util::range::{CRange, TSeqRange};
use ncbi_toolkit::{NCBI_THROW, STR};
use core::cell::Cell;
use core::ffi::{CStr, c_char};
use core::ptr::null_mut;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::{Arc, Mutex};

/// Declares class to handle deallocating of the structure using the appropriate function
#[doc(hidden)]
#[macro_export]
macro_rules! DECLARE_AUTO_CLASS_WRAPPER {
    ($($c:ident, $t:ty, $free:path;)*) => { $(
        /// Wrapper class for the structure of the same name in the C core
        pub struct $c {
            m_Ptr: Cell<*mut $t>,
        }

        unsafe impl Send for $c {}
        unsafe impl Sync for $c {}

        impl Default for $c {
            fn default() -> Self {
                $c { m_Ptr: Cell::new(null_mut()) }
            }
        }

        impl $c {
            /// Takes ownership of `p`, which can be null.
            ///
            /// # Safety
            /// The structure has to come from the core, and nothing else may free it.
            pub unsafe fn new(p: *mut $t) -> Self {
                $c { m_Ptr: Cell::new(p) }
            }

            /// # Safety
            /// As for `new()`. Nobody may use the structure there was.
            pub unsafe fn reset(&self, p: *mut $t) {
                let old = self.m_Ptr.replace(p);
                if !old.is_null() {
                    unsafe { $free(old) };
                }
            }

            pub fn release(&self) -> *mut $t {
                self.m_Ptr.replace(null_mut())
            }

            pub fn get(&self) -> *mut $t {
                self.m_Ptr.get()
            }

            /// The structure, for reading. None if there is none
            pub fn view(&self) -> Option<$crate::algo::blast::api::core_ref::CCoreRef<'_, $t>> {
                // Safety: this object owns the structure
                unsafe { $crate::algo::blast::api::core_ref::CCoreRef::new(self.get()) }
            }

            /// The same for changes
            pub fn view_mut(&mut self) -> Option<$crate::algo::blast::api::core_ref::CCoreMut<'_, $t>> {
                // Safety: this object owns the structure
                unsafe { $crate::algo::blast::api::core_ref::CCoreMut::new(self.get()) }
            }

            /// `operator&`: for functions that create the structure.
            pub fn as_ptr(&self) -> *mut *mut $t {
                self.m_Ptr.as_ptr()
            }
        }

        impl Drop for $c {
            fn drop(&mut self) {
                // Safety: this object owned the structure
                unsafe { self.reset(null_mut()) };
            }
        }
    )* };
}

DECLARE_AUTO_CLASS_WRAPPER! {
    CBLAST_SequenceBlk, BLAST_SequenceBlk, blast_sequence_blk_free;
    CBlastQueryInfo, BlastQueryInfo, blast_query_info_free;
    CQuerySetUpOptions, QuerySetUpOptions, blast_query_set_up_options_free;
    CLookupTableOptions, LookupTableOptions, lookup_table_options_free;
    CLookupTableWrap, LookupTableWrap, lookup_table_wrap_free;
    CBlastInitialWordOptions, BlastInitialWordOptions, blast_initial_word_options_free;
    CBlastInitialWordParameters, BlastInitialWordParameters, blast_initial_word_parameters_free;
    CBlast_ExtendWord, Blast_ExtendWord, blast_extend_word_free;
    CBlastExtensionOptions, BlastExtensionOptions, blast_extension_options_free;
    CBlastExtensionParameters, BlastExtensionParameters, blast_extension_parameters_free;
    CBlastHitSavingOptions, BlastHitSavingOptions, blast_hit_saving_options_free;
    CBlastHitSavingParameters, BlastHitSavingParameters, blast_hit_saving_parameters_free;
    CPSIBlastOptions, PSIBlastOptions, psi_blast_options_free;
    CBlastDatabaseOptions, BlastDatabaseOptions, blast_database_options_free;
    CBlastScoreBlk, BlastScoreBlk, blast_score_blk_free;
    CBlastScoringOptions, BlastScoringOptions, blast_scoring_options_free;
    CBlastScoringParameters, BlastScoringParameters, blast_scoring_parameters_free;
    CBlastEffectiveLengthsOptions, BlastEffectiveLengthsOptions, blast_effective_lengths_options_free;
    CBlastEffectiveLengthsParameters, BlastEffectiveLengthsParameters, blast_effective_lengths_parameters_free;
    CBlastGapAlignStruct, BlastGapAlignStruct, blast_gap_align_struct_free;
    CBlastHSPResults, BlastHSPResults, blast_hsp_results_free;
    CPSIMsa, PSIMsa, psi_msa_free;
    CPSIMatrix, PSIMatrix, psi_matrix_free;
    CPSIDiagnosticsRequest, PSIDiagnosticsRequest, psi_diagnostics_request_free;
    CPSIDiagnosticsResponse, PSIDiagnosticsResponse, psi_diagnostics_response_free;
    CBlastSeqSrc, BlastSeqSrc, blast_seq_src_free;
    CBlastSeqSrcIterator, BlastSeqSrcIterator, blast_seq_src_iterator_free;
    CBlast_Message, Blast_Message, blast_message_free;
    CBlastMaskLoc, BlastMaskLoc, blast_mask_loc_free;
    CSBlastProgress, SBlastProgress, s_blast_progress_free;
    CSPHIQueryInfo, SPHIQueryInfo, sphi_query_info_free;
}

/// Function object to assist in finding all CSeqLocInfo objects which corresponds to a given frame:
/// true if the frame is the one searched for.
pub fn c_frame_finder(frame: i32) -> impl Fn(&CSeqLocInfo) -> bool {
    move |seqlocinfo| seqlocinfo.get_frame() == frame
}

/// Converts a CSeq_loc into a BlastSeqLoc structure used in NewBlast.
pub fn c_seq_loc2_blast_seq_loc(slp: Option<&CSeq_loc>) -> Result<CBlastSeqLoc, CException> {
    let slp = match slp {
        None | Some(CSeq_loc::e_not_set | CSeq_loc::e_Empty(_) | CSeq_loc::e_Null(_)) => return Ok(CBlastSeqLoc::default()),
        Some(slp) => slp,
    };

    let mut retval = CBlastSeqLoc::default();
    let mut add = |from: u32, to: u32| retval.push(from as i32, to as i32);
    match slp {
        CSeq_loc::e_Int(int) => add(int.from, int.to),
        CSeq_loc::e_Packed_int(ints) => {
            for itr in ints.iter() {
                add(itr.from, itr.to);
            }
        }
        CSeq_loc::e_Mix(mix) => {
            for itr in mix.iter() {
                match itr {
                    CSeq_loc::e_Int(int) => add(int.from, int.to),
                    CSeq_loc::e_Pnt(pnt) => add(pnt.point, pnt.point),
                    _ => {}
                }
            }
        }
        _ => NCBI_THROW!(CBlastException, eNotSupported, "Unsupported CSeq_loc type"),
    }
    Ok(retval)
}

/// Retrieves the requested genetic code in Ncbistdaa format, `None` if there is no such code.
pub fn find_genetic_code(genetic_code: i32) -> Result<Option<Vec<u8>>, CException> {
    // handle the sentinel value which indicates that this is not applicable
    if genetic_code as u32 == u32::MAX {
        return Ok(None);
    }
    let gen_code = CGen_code_table::get_ncbieaa(genetic_code);
    if gen_code.is_empty() {
        return Ok(None);
    }
    let gc_ncbieaa = CSeq_data::new(gen_code.clone(), CSeq_data_E_Choice::e_Ncbieaa)?;
    let mut gc_ncbistdaa = CSeq_data::default();
    let nconv = CSeqportUtil::convert(&gc_ncbieaa, &mut gc_ncbistdaa, CSeq_data_E_Choice::e_Ncbistdaa, 0, 0)?;
    if nconv == 0 {
        return Ok(None);
    }
    let CSeq_data::e_Ncbistdaa(retval) = gc_ncbistdaa else { unreachable!() };
    debug_assert!(nconv as usize == retval.len());
    Ok(Some(retval.0))
}

/// Wrapper class around the utilities in gencode_singleton_priv.h: the singleton exists
/// while there are objects of this class.
pub struct CAutomaticGenCodeSingleton(());

/// Reference counter for this object so that the genetic code singleton is not deleted prematurely
static m_RefCounter: Mutex<u32> = Mutex::new(0);

impl CAutomaticGenCodeSingleton {
    /// Genetic code 0 is the default one. The original's constructor cannot fail for NCBI's own table.
    pub fn new(mut genetic_code: i32) -> Self {
        if genetic_code == 0 {
            genetic_code = BLAST_GENETIC_CODE;
        }
        let mut lock = m_RefCounter.lock().unwrap_or_else(|e| e.into_inner());
        *lock += 1;
        gen_code_singleton_init();
        Self::x_add(genetic_code);
        CAutomaticGenCodeSingleton(())
    }

    /// Add a genetic code to the singleton
    pub fn add_genetic_code(&self, genetic_code: i32) {
        let _lock = m_RefCounter.lock().unwrap_or_else(|e| e.into_inner());
        Self::x_add(genetic_code);
    }

    fn x_add(genetic_code: i32) {
        if gen_code_singleton_find(genetic_code as u32).is_none() {
            let gc = find_genetic_code(genetic_code).expect("genetic codes convert to Ncbistdaa");
            gen_code_singleton_add(genetic_code as u32, gc.as_ref().and_then(|x| x.first_chunk()));
        }
    }
}

impl Drop for CAutomaticGenCodeSingleton {
    fn drop(&mut self) {
        let mut lock = m_RefCounter.lock().unwrap_or_else(|e| e.into_inner());
        *lock -= 1;
        if *lock == 0 {
            gen_code_singleton_fini();
        }
    }
}

/// Validates that the task provided is indeed a valid task, otherwise throws a CBlastException
pub fn throw_if_invalid_task(task: &[u8]) -> Result<(), CException> {
    let valid_tasks = CBlastOptionsFactory::get_tasks(eAll);
    if !valid_tasks.contains(task) {
        NCBI_THROW!(CBlastException, eInvalidArgument, STR!("'", task, "' is not a supported task"));
    }
    Ok(())
}

/// Convert a EProgram enumeration value to a task name (as those used in the BLAST command line binaries)
pub fn e_program_to_task_name(p: EProgram) -> &'static str {
    match p {
        eBlastn => "blastn",
        eMegablast => "megablast",
        eDiscMegablast => "dc-megablast",
        eBlastp => "blastp",
        eBlastx => "blastx",
        eTblastn => "tblastn",
        eTblastx => "tblastx",
        eRPSBlast => "rpsblast",
        eRPSTblastn => "rpstblastn",
        ePSIBlast => "psiblast",
        ePSITblastn => "psitblastn",
        ePHIBlastp => "phiblastp",
        ePHIBlastn => "phiblastn",
        eDeltaBlast => "deltablast",
        eVecScreen => "vecscreen",
        eMapper => "mapr2g",
        _ => {
            eprintln!("Invalid EProgram value: {}", p as i32);
            ncbi_toolkit::corelib::ncbiexpt::abort();
        }
    }
}

/// Convert EProgram to EBlastProgramType.
pub fn e_program_to_e_blast_program_type(p: EProgram) -> EBlastProgramType {
    match p {
        eBlastn | eMegablast | eDiscMegablast | eVecScreen => eBlastTypeBlastn,
        eMapper => eBlastTypeMapping,
        eBlastp => eBlastTypeBlastp,
        eBlastx => eBlastTypeBlastx,
        eTblastn => eBlastTypeTblastn,
        eTblastx => eBlastTypeTblastx,
        eRPSBlast => eBlastTypeRpsBlast,
        eRPSTblastn => eBlastTypeRpsTblastn,
        ePSIBlast | eDeltaBlast => eBlastTypePsiBlast,
        ePSITblastn => eBlastTypePsiTblastn,
        ePHIBlastp => eBlastTypePhiBlastp,
        ePHIBlastn => eBlastTypePhiBlastn,
        _ => eBlastTypeUndefined,
    }
}

/// Map a string into an element of the EProgram enumeration (except eBlastProgramMax).
pub fn program_name_to_enum(program_name: &[u8]) -> Result<EProgram, CException> {
    debug_assert!(!program_name.is_empty());

    let lowercase_program_name = program_name.to_ascii_lowercase();
    Ok(match &lowercase_program_name[..] {
        x if x.starts_with(b"blastn") => eBlastn,
        // -RMH-
        x if x.starts_with(b"rmblastn") => eBlastn,
        x if x.starts_with(b"blastp") => eBlastp,
        b"blastx" => eBlastx,
        b"tblastn" => eTblastn,
        b"tblastx" => eTblastx,
        b"rpsblast" => eRPSBlast,
        b"rpstblastn" => eRPSTblastn,
        b"megablast" => eMegablast,
        b"psiblast" => ePSIBlast,
        b"psitblastn" => ePSITblastn,
        b"dc-megablast" => eDiscMegablast,
        b"deltablast" => eDeltaBlast,
        b"vecscreen" => eVecScreen,
        b"mapper" | b"mapr2g" | b"mapr2r" | b"mapg2g" => eMapper,
        _ => NCBI_THROW!(CBlastException, eNotSupported, STR!("Program type '", program_name, "' not supported")),
    })
}

/// Returns a string program name, given a blast::EBlastProgramType enumeration.
pub fn blast_program_name_from_type(program: EBlastProgramType) -> string {
    unsafe {
        let mut program_string: *mut c_char = null_mut();
        if blast_number2_program(program, &mut program_string) == 0 {
            let retval = CStr::from_ptr(program_string).to_bytes().to_vec();
            sfree!(program_string);
            retval
        } else {
            string::new()
        }
    }
}

/// Map a range within the target range to coordinates of the whole; the target itself if it lies outside.
fn map(target: &TSeqRange, range: &TSeqRange) -> Result<TSeqRange, CException> {
    if target.empty() {
        return Err(CException::new(file!(), line!(), "runtime_error", 0, b"Target range is empty".to_vec()));
    }
    if range.empty() || range.get_from() > target.get_to() || range.get_from().wrapping_add(target.get_from()) > target.get_to() {
        return Ok(*target);
    }
    let mut retval: TSeqRange = CRange::default();
    retval.set_from(target.get_from().wrapping_add(range.get_from()).max(target.get_from()));
    retval.set_to(target.get_from().wrapping_add(range.get_to()).min(target.get_to()));
    Ok(retval)
}

/// Retrieves the first non-null mask of a query of blastn, and whether it has to be reversed.
unsafe fn s_get_blastn_mask(mask: *const BlastMaskLoc, query_index: u32) -> (*mut BlastSeqLoc, bool) {
    let num_contexts = blast_get_number_of_contexts(eBlastTypeBlastn);
    debug_assert!(query_index * num_contexts < (*mask).total_size as u32);
    let context_index = (query_index * num_contexts) as usize;

    // Unless the first context (plus strand) is null, the second one (negative strand) is not used.
    let core_seqloc = *(*mask).seqloc_array.add(context_index);
    if core_seqloc.is_null() {
        return (*(*mask).seqloc_array.add(context_index + 1), true);
    }
    (core_seqloc, false)
}

/// One masked region of a query, unless it is the whole query or outside of it.
fn s_masked_region(query_interval: &CSeq_interval, target: &TSeqRange, loc: &SSeqRange) -> Result<Option<CSeq_interval>, CException> {
    let masked_range = TSeqRange::new(loc.left as u32, loc.right as u32);
    let range = map(target, &masked_range)?;
    if range.not_empty() && range != *target {
        return Ok(Some(CSeq_interval { id: query_interval.id.clone(), from: range.get_from(), to: range.get_to(), ..Default::default() }));
    }
    Ok(None)
}

/// Converts a BlastMaskLoc internal structure into an object returned by the C++ API, for blastn.
unsafe fn s_convert_blastn_masks(query_intervals: &[CSeq_interval], mask: *const BlastMaskLoc, retval: &mut TSeqLocInfoVector) -> Result<(), CException> {
    for (i, query_interval) in query_intervals.iter().enumerate() {
        let target = TSeqRange::new(query_interval.from, query_interval.to);
        let mut query_masks = TMaskedQueryRegions::default();
        let (mut loc, needs_reversing) = s_get_blastn_mask(mask, i as u32);
        while !loc.is_null() {
            if let Some(seqint) = s_masked_region(query_interval, &target, &*(*loc).ssr)? {
                query_masks.push(CSeqLocInfo::new(seqint, eFrameNotSet)?);
            }
            loc = (*loc).next;
        }
        if needs_reversing {
            query_masks.reverse();
        }
        retval.push(query_masks);
    }
    Ok(())
}

/// Converts a BlastMaskLoc internal structure into an object returned by the C++ API.
pub unsafe fn blast_get_seq_loc_info_vector(
    program: EBlastProgramType,
    queries: &CPacked_seqint,
    mask: *const BlastMaskLoc,
    mask_v: &mut TSeqLocInfoVector,
) -> Result<(), CException> {
    debug_assert!(!mask.is_null());
    let num_contexts = blast_get_number_of_contexts(program);
    let query_intervals: &[CSeq_interval] = queries;

    if query_intervals.len() != ((*mask).total_size as u32 / num_contexts) as usize {
        let msg = STR!(
            "Blast_GetSeqLocInfoVector: number of query ids ",
            query_intervals.len().to_string(),
            " not equal to number of queries in mask ",
            ((*mask).total_size as u32 / num_contexts).to_string()
        );
        NCBI_THROW!(CBlastException, eInvalidArgument, msg);
    }

    if program == eBlastTypeBlastn || program == eBlastTypeMapping {
        return s_convert_blastn_masks(query_intervals, mask, mask_v);
    }

    for (qindex, query_interval) in query_intervals.iter().enumerate() {
        let target = TSeqRange::new(query_interval.from, query_interval.to);
        let mut query_masks = TMaskedQueryRegions::default();
        for index in 0..num_contexts {
            let mut loc = *(*mask).seqloc_array.add(qindex * num_contexts as usize + index as usize);
            while !loc.is_null() {
                if let Some(seqint) = s_masked_region(query_interval, &target, &*(*loc).ssr)? {
                    let frame = blast_context_to_frame(program, index) as i32;
                    if frame == INT1_MAX as i32 {
                        let msg = STR!("Conversion from context to frame failed ", "for '", blast_program_name_from_type(program), "'");
                        NCBI_THROW!(CBlastException, eCoreBlastError, msg);
                    }
                    query_masks.push(CSeqLocInfo::new(seqint, frame)?);
                }
                loc = (*loc).next;
            }
        }
        mask_v.push(query_masks);
    }
    Ok(())
}

impl TQueryMessages {
    /// Set the query id as a string
    pub fn set_query_id(&mut self, id: string) {
        self.m_IdString = id;
    }

    /// Get the query id as a string
    pub fn get_query_id(&self) -> string {
        self.m_IdString.clone()
    }

    /// Combine other messages with these
    pub fn combine(&mut self, other: &TQueryMessages) {
        // Combine the Seq-id's
        if self.m_IdString.is_empty() {
            self.m_IdString = other.m_IdString.clone();
        } else if !other.m_IdString.is_empty() {
            debug_assert!(self.m_IdString == other.m_IdString);
        }

        if self.is_empty() {
            *self = other.clone();
            return;
        }
        self.base.extend(other.iter().cloned());
    }
}

/// `std::sort` with `CSearchMessage`'s `operator<`: an insertion sort, which is what the C++ libraries
/// use for the few messages there are. (The operator is no proper order, so the algorithm matters.)
fn s_sort_messages(v: &mut [Arc<CSearchMessage>]) {
    for i in 1..v.len() {
        let mut j = i;
        while j > 0 && v[j].less(&v[j - 1]) {
            v.swap(j, j - 1);
            j -= 1;
        }
    }
}

impl TSearchMessages {
    /// true if messages exist
    pub fn has_messages(&self) -> bool {
        self.iter().any(|qm| !qm.is_empty())
    }

    /// Converts messages to a string, which is returned.
    pub fn to_string(&self) -> string {
        let mut retval = string::new();
        for msg in self.iter().flat_map(|qm| qm.iter()) {
            retval.extend(msg.get_message(true));
            retval.push(b' ');
        }
        retval
    }

    /// Combine another set of search messages with this one.
    pub fn combine(&mut self, other: &TSearchMessages) {
        if self.is_empty() {
            *self = other.clone();
            return;
        }
        for (i, x) in other.iter().enumerate() {
            self[i].combine(x);
        }
        self.remove_duplicates();
    }

    /// Find and remove redundant messages.
    pub fn remove_duplicates(&mut self) {
        for sm in self.iter_mut() {
            if sm.is_empty() {
                continue;
            }
            s_sort_messages(sm);
            sm.dedup();
        }
    }

    /// Add a message for all queries. The original ignores severity and id as well.
    pub fn add_message_all_queries(&mut self, _severity: EBlastSeverity, _error_id: i32, message: string) {
        let sm = Arc::new(CSearchMessage::new(eBlastSevWarning, kBlastMessageNoContext, message));
        for query_messages in self.iter_mut() {
            query_messages.push(sm.clone());
        }
    }
}

/// Returns true if the Seq-id is a local id, or one of an unknown general database.
pub fn is_local_id(seqid: Option<&CSeq_id>) -> bool {
    let Some(seqid) = seqid else { return false };
    let id_info = seqid.identify(CSeq_id::fParse_AnyRaw | CSeq_id::fParse_AnyLocal);
    matches!(seqid, CSeq_id::e_Local(_)) || id_info == CSeq_id::eAcc_local || id_info == CSeq_id::eAcc_general
}

/// Load sequence data to scope for the ranges of the sequences. A range with from > to is on the minus strand.
pub fn load_sequences_to_scope(ids: &[CSeq_id], ranges: &[TSeqRange], scope: &CScope) -> Result<(), CException> {
    let bhs = scope.get_bioseq_handles(ids)?;
    // Per Eugene Vasilchenko's suggestion, via email on 6/8/10:
    // "With the current API you can make artificial delta sequence referencing several other sequences and use its CSeqMap to
    // load them all in one call. There is no straightforward way to do this"
    let mut delta = Vec::new();
    for (it, range) in bhs.iter().zip(ranges) {
        let it = deref(it.as_ref())?;
        let id = it.get_access_seq_id_handle()?;
        let (from, to) = if range.get_from() > range.get_to_open() {
            let length = it.get_bioseq_length()?;
            (length.wrapping_sub(range.get_from()), length.wrapping_sub(range.get_to()))
        } else {
            (range.get_from(), range.get_to())
        };
        delta.push(CDelta_seq::e_Loc(CSeq_loc::e_Int(CSeq_interval { from, to, id, ..Default::default() })));
    }
    let top_seq = CBioseq {
        inst: CSeq_inst { repr: CSeq_inst::eRepr_virtual, mol: CSeq_inst::eMol_not_set, ext: Some(CSeq_ext::e_Delta(CDelta_ext(delta))), ..Default::default() },
        ..Default::default()
    };
    let top_bh = scope.add_bioseq(&Arc::new(top_seq), CObjectManager::kPriority_Default)?;

    // prepare selector
    let mut sel = SSeqMapSelector::with_flags(CSeqMap::fFindAnyLeaf, usize::MAX);
    sel.set_link_used_tse(true);
    // and get all sequence data of the ranges
    top_bh.get_seq_map()?.can_resolve_range_sel(Some(scope), &sel);
    Ok(())
}

/// Posts messages to the handler there was, and keeps them for the archive format.
pub struct CBlastAppDiagHandler {
    m_handler: Arc<dyn CDiagHandler>,
    m_messages: Mutex<Vec<CBlast4_error>>,
    m_save: AtomicBool,
}

impl CBlastAppDiagHandler {
    /// Takes the present handler. The programs do this before they open a log file, so their messages still go to stderr.
    pub fn new() -> Arc<Self> {
        Arc::new(CBlastAppDiagHandler { m_handler: get_diag_handler(), m_messages: Mutex::default(), m_save: AtomicBool::new(true) })
    }

    /// Reset message buffer, erase all saved message
    pub fn reset_messages(&self) {
        self.m_messages.lock().unwrap_or_else(|e| e.into_inner()).clear();
    }

    /// Call to turn off saving diag message, discard all saved message
    pub fn do_not_save_messages(&self) {
        self.m_save.store(false, Relaxed);
        self.reset_messages();
    }

    /// Return list of saved diag messages
    pub fn get_messages(&self) -> Vec<CBlast4_error> {
        self.m_messages.lock().unwrap_or_else(|e| e.into_inner()).clone()
    }
}

impl CDiagHandler for CBlastAppDiagHandler {
    /// Save and post diag message
    fn post(&self, mess: &SDiagMessage) {
        self.m_handler.post(mess);
        if self.m_save.load(Relaxed) {
            let d = CBlast4_error { message: Some(NStr::sanitize(&mess.write())), code: mess.m_Severity, ..Default::default() };
            self.m_messages.lock().unwrap_or_else(|e| e.into_inner()).push(d);
        }
    }
}
