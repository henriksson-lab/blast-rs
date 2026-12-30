//! algo/blast/api/blast_objmgr_priv.hpp and blast_objmgr_tools.cpp: sequences of the object manager as
//! queries and subjects.
use super::blast_aux_priv::*;
use super::blast_exception::CBlastException;
use super::blast_options::CBlastOptions;
use super::blast_setup::*;
use super::blast_types::TSearchMessages;
use super::dust_filter::*;
use super::repeats_filter::*;
use super::sseqloc::*;
use super::winmask_filter::*;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_encoding::EBlastEncoding;
use crate::algo::blast::core::blast_options::BLAST_GENETIC_CODE;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use ncbi_toolkit::objmgr::seq_vector_ci::{CSeqVector_CI, eCaseConversion_none};
use ncbi_toolkit::objmgr::seqdesc_ci::seqdesc_ci;
use ncbi_toolkit::objmgr::util::seq_loc_util as sequence;
use ncbi_toolkit::util::random_gen::CRandom;
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use CSeq_data_E_Choice as E;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};

enum EQueries {
    /// If the first constructor is used, this field is used.
    m_QueryVector(Arc<CBlastQueryVector>),
    /// If the second is used, this one.
    m_TSeqLocVector(Arc<TSeqLocVector>),
}
use EQueries::*;

/// Implements the object manager dependant version of the IBlastQuerySource
pub struct CBlastQuerySourceOM {
    m_Queries: EQueries,
    /// BLAST algorithm options
    m_Options: Option<Arc<CBlastOptions>>,
    /// flag to determine if the masks have been calculated
    m_CalculatedMasks: AtomicBool,
    /// BLAST program variable
    m_Program: EBlastProgramType,
}

impl CBlastQuerySourceOM {
    /// Constructor which takes a TSeqLocVector; the masks are those that it has.
    pub fn from_seq_locs(v: Arc<TSeqLocVector>, program: EBlastProgramType) -> Result<Self, CException> {
        Self::x_new(m_TSeqLocVector(v), None, true, program)
    }

    /// With the filtering of the options
    pub fn from_seq_locs_options(v: Arc<TSeqLocVector>, opts: Arc<CBlastOptions>) -> Result<Self, CException> {
        let program = opts.get_program_type();
        Self::x_new(m_TSeqLocVector(v), Some(opts), false, program)
    }

    pub fn from_query_vector(v: Arc<CBlastQueryVector>, program: EBlastProgramType) -> Result<Self, CException> {
        Self::x_new(m_QueryVector(v), None, false, program)
    }

    pub fn from_query_vector_options(v: Arc<CBlastQueryVector>, opts: Arc<CBlastOptions>) -> Result<Self, CException> {
        let program = opts.get_program_type();
        Self::x_new(m_QueryVector(v), Some(opts), false, program)
    }

    fn x_new(queries: EQueries, opts: Option<Arc<CBlastOptions>>, calculated_masks: bool, program: EBlastProgramType) -> Result<Self, CException> {
        let r = CBlastQuerySourceOM { m_Queries: queries, m_Options: opts, m_CalculatedMasks: AtomicBool::new(calculated_masks), m_Program: program };
        r.x_auto_detect_genetic_codes()?;
        Ok(r)
    }

    /// Finds the genetic codes of the sequences that have none yet, if the program translates.
    fn x_auto_detect_genetic_codes(&self) -> Result<(), CException> {
        if unsafe { blast_query_is_translated(self.m_Program) == 0 && blast_subject_is_translated(self.m_Program) == 0 } {
            return Ok(());
        }

        let detect = |seqloc: &CSeq_loc, scope: &CScope, get: &dyn Fn() -> u32, set: &dyn Fn(u32)| -> Result<(), CException> {
            if let Some(opts) = &self.m_Options {
                if opts.get_query_genetic_code() != BLAST_GENETIC_CODE as i32 {
                    set(opts.get_query_genetic_code() as u32);
                }
            }
            if get() != BLAST_GENETIC_CODE as u32 {
                return Ok(()); // presumably this has already been set, so skip fetching it again
            }

            let id = deref(seqloc.get_id())?;
            let bh = deref(scope.get_bioseq_handle(id)?)?;
            if let Some(CSeqdesc::e_Source(source)) = seqdesc_ci(&bh, CSeqdesc_E_Choice::e_Source, 0)?.first() {
                set(source.get_gen_code(1) as u32);
            }
            Ok(())
        };
        match &self.m_Queries {
            m_QueryVector(v) => {
                for q in v.iter() {
                    detect(q.get_query_seq_loc(), q.get_scope(), &|| q.get_genetic_code_id(), &|x| q.set_genetic_code_id(x))?;
                }
            }
            m_TSeqLocVector(v) => {
                for q in v.iter() {
                    detect(&q.seqloc, &q.scope, &|| q.genetic_code_id(), &|x| q.set_genetic_code_id(x))?;
                }
            }
        }
        Ok(())
    }

    /// Performs filtering on the query sequence data to obtain filtered regions
    fn x_calculate_masks(&self) -> Result<(), CException> {
        // Don't bother recalculating masks if they've already been calculated
        if self.m_CalculatedMasks.load(Relaxed) {
            return Ok(());
        }
        if let Some(opts) = &self.m_Options {
            let program = opts.get_program_type();
            if unsafe { blast_query_is_nucleotide(program) != 0 && blast_query_is_translated(program) == 0 } {
                if opts.get_dust_filtering() {
                    let (level, window, linker) = (opts.get_dust_filtering_level() as u32, opts.get_dust_filtering_window() as u32, opts.get_dust_filtering_linker() as u32);
                    match &self.m_Queries {
                        m_QueryVector(v) => blast_find_dust_filter_loc_vector(v, level, window, linker)?,
                        m_TSeqLocVector(v) => blast_find_dust_filter_loc(v, level, window, linker)?,
                    }
                }
                if opts.get_repeat_filtering() {
                    let rep_db = opts.get_repeat_filtering_db().map_or(string::new(), |x| x.to_bytes().to_vec());
                    match &self.m_Queries {
                        m_QueryVector(v) => blast_find_repeat_filter_loc_vector(v, &rep_db)?,
                        m_TSeqLocVector(v) => blast_find_repeat_filter_loc(v, &rep_db)?,
                    }
                }
                if opts.get_window_masker_database().is_some() || opts.get_window_masker_tax_id() != 0 {
                    match &self.m_Queries {
                        m_QueryVector(v) => blast_find_window_masker_loc_vector_options(v, opts)?,
                        m_TSeqLocVector(v) => blast_find_window_masker_loc_options(v, opts)?,
                    }
                }
            }
        }
        self.m_CalculatedMasks.store(true, Relaxed);
        Ok(())
    }

    fn x_seqloc(&self, i: i32) -> &Arc<CSeq_loc> {
        match &self.m_Queries {
            m_QueryVector(v) => v.get_query_seq_loc(i as usize),
            m_TSeqLocVector(v) => &v[i as usize].seqloc,
        }
    }

    fn x_scope(&self, i: i32) -> &CScope {
        match &self.m_Queries {
            m_QueryVector(v) => v.get_scope(i as usize),
            m_TSeqLocVector(v) => &v[i as usize].scope,
        }
    }
}

impl IBlastQuerySource for CBlastQuerySourceOM {
    fn get_strand(&self, i: i32) -> Result<ENa_strand, CException> {
        sequence::get_strand(self.x_seqloc(i), Some(self.x_scope(i)))
    }

    fn get_masked_regions(&self, i: i32) -> Result<TMaskedQueryRegions, CException> {
        self.x_calculate_masks()?;
        match &self.m_Queries {
            m_QueryVector(v) => Ok(v.get_masked_regions(i as usize)),
            m_TSeqLocVector(v) => {
                let q = &v[i as usize];
                packed_seq_loc_to_masked_query_regions(q.mask().as_deref(), self.m_Program, q.ignore_strand_in_mask)
            }
        }
    }

    fn get_mask(&self, i: i32) -> Result<Option<Arc<CSeq_loc>>, CException> {
        self.x_calculate_masks()?;
        Ok(match &self.m_Queries {
            m_QueryVector(v) => masked_query_regions_to_packed_seq_loc(&v.get_masked_regions(i as usize)).map(Arc::new),
            m_TSeqLocVector(v) => v[i as usize].mask(),
        })
    }

    fn get_seq_loc(&self, i: i32) -> Result<Arc<CSeq_loc>, CException> {
        Ok(self.x_seqloc(i).clone())
    }

    fn get_seq_id(&self, i: i32) -> Result<Option<&CSeq_id>, CException> {
        sequence::get_id(self.x_seqloc(i), Some(self.x_scope(i))).map(Some)
    }

    fn get_genetic_code_id(&self, i: i32) -> Result<u32, CException> {
        Ok(match &self.m_Queries {
            m_QueryVector(v) => v.get_blast_search_query(i as usize).get_genetic_code_id(),
            m_TSeqLocVector(v) => v[i as usize].genetic_code_id(),
        })
    }

    fn get_blast_sequence(&self, i: i32, encoding: EBlastEncoding, strand: ENa_strand, sentinel: ESentinelType, warnings: Option<&mut string>) -> Result<SBlastSequence, CException> {
        get_sequence(self.x_seqloc(i), encoding, self.x_scope(i), strand, sentinel, warnings)
    }

    fn get_length(&self, i: i32) -> Result<TSeqPos, CException> {
        let rv = if self.size() > 0 { sequence::get_length(self.x_seqloc(i), Some(self.x_scope(i)))? } else { TSeqPos::MAX };
        if rv == TSeqPos::MAX {
            let id = deref(self.get_seq_id(i)?)?.as_fasta_string();
            NCBI_THROW!(CBlastException, eInvalidArgument, STR!("Could not find length of query # ", i.to_string(), " with Seq-id [", id, "]"));
        }
        Ok(rv)
    }

    fn get_title(&self, i: i32) -> Result<string, CException> {
        let Some(id) = self.x_seqloc(i).get_id() else {
            return Ok(string::new());
        };
        let Some(bh) = self.x_scope(i).get_bioseq_handle(id)? else {
            return Ok(string::new());
        };
        if bh.can_get_descr() {
            for desc in &bh.get_descr()?.0 {
                if let CSeqdesc::e_Title(title) = desc {
                    return Ok(title.clone());
                }
            }
        }
        Ok(string::new())
    }

    fn size(&self) -> TSeqPos {
        match &self.m_Queries {
            m_QueryVector(v) => v.size() as TSeqPos,
            m_TSeqLocVector(v) => v.len() as TSeqPos,
        }
    }

    fn is_first_of_a_pair(&self, _index: i32) -> Result<bool, CException> {
        NCBI_THROW!(CException, eInvalid, "Function CBlasyQuerySourceOM::IsFirstOfAPair was not implemented")
    }

    fn get_segment_info(&self, _index: i32) -> Result<i32, CException> {
        NCBI_THROW!(CException, eInvalid, "Function CBlasyQuerySourceOM::GetSegmentInfo was not implemented")
    }
}

/// Allocates the query information structure and fills the context offsets, in case of multiple
/// queries, frames, etc.
pub unsafe fn setup_query_info(queries: Arc<TSeqLocVector>, prog: EBlastProgramType, strand_opt: ENa_strand, qinfo: *mut *mut BlastQueryInfo) -> Result<(), CException> {
    unsafe { setup_query_info_omf(&CBlastQuerySourceOM::from_seq_locs(queries, prog)?, prog, strand_opt, qinfo) }
}

/// Populates BLAST_SequenceBlk with sequence data for use in CORE BLAST
pub unsafe fn setup_queries(
    queries: Arc<TSeqLocVector>,
    qinfo: *mut BlastQueryInfo,
    seqblk: *mut *mut BLAST_SequenceBlk,
    prog: EBlastProgramType,
    strand_opt: ENa_strand,
    messages: &mut TSearchMessages,
) -> Result<(), CException> {
    let query_src = CBlastQuerySourceOM::from_seq_locs(queries, prog)?;
    unsafe { setup_queries_omf(&query_src, qinfo, seqblk, prog, strand_opt, messages) }
}

/// Sets up internal subject data structure for the BLAST search.
pub unsafe fn setup_subjects(subjects: Arc<TSeqLocVector>, prog: EBlastProgramType, seqblk_vec: &mut Vec<*mut BLAST_SequenceBlk>, max_subjlen: &mut u32) -> Result<(), CException> {
    let subj_src = CBlastQuerySourceOM::from_seq_locs(subjects, prog)?;
    unsafe { setup_subjects_omf(&subj_src, prog, seqblk_vec, max_subjlen) }
}

const ctable: [u8; 16] = [0xFF, 0x00, 0x01, 0xFF, 0x02, 0xFF, 0xFF, 0xFF, 0x03, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF];

/// Ambiguous bases become random ones of those they stand for.
fn s_ncbi4na_to_ncbi2na(ncbi4na: &[u8], base_length: i32, ncbi2na: &mut [u8]) {
    let mut random = CRandom::from_seed(base_length as u32);
    for (out, inp) in ncbi2na.iter_mut().zip(ncbi4na) {
        // get lowest nibble, higher nibble should be 0
        let b = inp & 0xF;
        let c = ctable[b as usize];
        if c != 0xFF {
            // not an ambiguous base
            *out = c;
        } else if b == 0 || b == 0x0F {
            // N or gap: any base
            *out = (random.get_rand() & 0x3) as u8;
        } else {
            let mut pick = random.get_rand() as i32 % b.count_ones() as i32;
            for j in 0..4 {
                // Skip bits that aren't set in inp.
                if b & (1 << j) == 0 {
                    continue;
                }
                if pick == 0 {
                    *out = j;
                    break;
                }
                pick -= 1;
            }
        }
    }
}

/// Implementation of the IBlastSeqVector interface which obtains data from a CSeq_loc and a CScope
/// relying on the CSeqVector class
pub struct CBlastSeqVectorOM<'a> {
    m_Strand: ENa_strand,
    m_SeqLoc: &'a CSeq_loc,
    m_Scope: &'a CScope,
    m_SeqVector: CSeqVector,
}

impl<'a> CBlastSeqVectorOM<'a> {
    pub fn new(seqloc: &'a CSeq_loc, scope: &'a CScope) -> Result<Self, CException> {
        let m_SeqVector = CSeqVector::from_loc(seqloc, scope, EVectorCoding::eCoding_Ncbi, eNa_strand_unknown)?;
        Ok(CBlastSeqVectorOM { m_Strand: seqloc.get_strand()?, m_SeqLoc: seqloc, m_Scope: scope, m_SeqVector })
    }

    fn x_set_strand(&mut self, s: ENa_strand) -> Result<(), CException> {
        let s = self.x_fix_strand(s)?;
        if s != self.m_Strand {
            self.m_SeqVector = CSeqVector::from_loc(self.m_SeqLoc, self.m_Scope, EVectorCoding::eCoding_Ncbi, s)?;
        }
        Ok(())
    }

    /// If the location itself is on the minus strand, then its data already is
    fn x_fix_strand(&self, strand: ENa_strand) -> Result<ENa_strand, CException> {
        Ok(if eNa_strand_minus == strand && eNa_strand_minus == self.m_SeqLoc.get_strand()? { eNa_strand_plus } else { strand })
    }
}

impl IBlastSeqVector for CBlastSeqVectorOM<'_> {
    fn set_coding(&mut self, coding: E) -> Result<(), CException> {
        self.m_SeqVector.set_coding(coding);
        Ok(())
    }

    fn at(&self, pos: TSeqPos) -> Result<u8, CException> {
        self.m_SeqVector.at(pos)
    }

    unsafe fn get_strand_data(&mut self, strand: ENa_strand, mut buf: *mut u8) -> Result<(), CException> {
        let strand = self.x_fix_strand(strand)?;
        let mut itr = CSeqVector_CI::with_strand(&self.m_SeqVector, strand, 0, eCaseConversion_none)?;
        while itr.is_valid() {
            unsafe {
                // treat gaps within sequence as ambiguities
                *buf = if itr.is_in_gap() { 0xf } else { itr.get()? };
                buf = buf.add(1);
            }
            itr.next()?;
        }
        Ok(())
    }

    fn get_compressed_plus_strand(&mut self) -> Result<SBlastSequence, CException> {
        let size = self.size()?;
        let retval = SBlastSequence::new(size)?;
        let mut ncbi4na = string::new();
        self.m_SeqVector.get_seq_data(0, self.m_SeqVector.size(), &mut ncbi4na)?;
        s_ncbi4na_to_ncbi2na(&ncbi4na, size as i32, unsafe { core::slice::from_raw_parts_mut(retval.data.get(), size as usize) });
        Ok(retval)
    }

    fn get_strand(&self) -> ENa_strand {
        self.m_Strand
    }

    fn x_size(&self) -> TSeqPos {
        self.m_SeqVector.size()
    }

    fn x_set_plus_strand(&mut self) -> Result<(), CException> {
        self.x_set_strand(eNa_strand_plus)
    }

    fn x_set_minus_strand(&mut self) -> Result<(), CException> {
        self.x_set_strand(eNa_strand_minus)
    }

    fn m_strand(&mut self) -> &mut ENa_strand {
        &mut self.m_Strand
    }
}

/// Retrieves a sequence using the object manager
pub fn get_sequence(sl: &CSeq_loc, encoding: EBlastEncoding, scope: &CScope, strand: ENa_strand, sentinel: ESentinelType, warnings: Option<&mut string>) -> Result<SBlastSequence, CException> {
    // Retrieves the correct strand (plus or minus), but not both
    let mut sv = CBlastSeqVectorOM::new(sl, scope)?;
    get_sequence_omf(&mut sv, encoding, strand, sentinel, warnings)
}

/// Converts a TSeqLocVector into a CPacked_seqint. Note that the consumer of the data must be prepared
/// to handle whole ranges with their length as the last position.
pub fn t_seq_loc_vector2_packed_seqint(sequences: &TSeqLocVector) -> Result<Option<CPacked_seqint>, CException> {
    if sequences.is_empty() {
        return Ok(None);
    }

    let mut retval = CPacked_seqint::default();
    for seq in sequences {
        let scope = Some(&seq.scope);
        let id = sequence::get_id(&seq.seqloc, scope)?;
        let mut range = TSeqRange::get_whole();
        match &*seq.seqloc {
            CSeq_loc::e_Whole(_) => {
                if let Ok(length) = sequence::get_length(&seq.seqloc, scope) {
                    range.set(0, length);
                }
            }
            CSeq_loc::e_Int(_) => {
                let ends = (sequence::get_start(&seq.seqloc, scope, eExtreme_Positional), sequence::get_stop(&seq.seqloc, scope, eExtreme_Positional));
                if let (Ok(start), Ok(stop)) = ends {
                    range.set_from(start);
                    range.set_to(stop);
                }
            }
            _ => NCBI_THROW!(CBlastException, eNotSupported, "Unsupported Seq-loc type used for query"),
        }
        retval.add_interval(id, range.get_from(), range.get_to(), eNa_strand_unknown);
    }
    Ok(Some(retval))
}

