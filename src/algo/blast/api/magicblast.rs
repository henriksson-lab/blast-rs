//! algo/blast/api/magicblast: Magic-BLAST, the mapping of reads to a genome or transcripts, and its results.
//!
//! Left out: when the score block can't be made, the original collects messages for each query and then drops them (`FIXME`).
use super::blast_exception::CBlastException;
use super::blast_options::CBlastOptions;
use super::blast_seqalign::make_spliced_seg;
use super::blast_seqinfosrc::{IBlastSeqInfoSrc, get_sequence_length_and_id_ranked};
use super::blast_types::TSearchMessages;
use super::core_ref::CCoreRef;
use super::local_db_adapter::CLocalDbAdapter;
use super::magicblast_options::CMagicBlastOptionsHandle;
use super::prelim_stage::CBlastPrelimSearch;
use super::query_data::{ILocalQueryData, IQueryFactory};
use super::setup_factory::{CRefInternalData, CThreadable};
use crate::algo::blast::core::blast_def::NUM_STRANDS;
use crate::algo::blast::core::blast_encoding::BLASTNA_TO_IUPACNA;
use crate::algo::blast::core::blast_hits::BlastHSP;
use crate::algo::blast::core::blast_hspstream::blast_hsp_stream_mapping_close;
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, eFirstSegment, eLastSegment};
use crate::algo::blast::core::jumper::MAPPER_SPLICE_SIGNAL;
use crate::algo::blast::core::spliced_hits::{BlastMappingResults, HSPChain, blast_mapping_results_free, blast_mapping_results_new};
use ncbi_toolkit::corelib::ncbi_param::get_env;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objects::general::{CObject_id, CUser_object};
use ncbi_toolkit::objects::seq::seqlocinfo::TMaskedQueryRegions;
use ncbi_toolkit::objects::seqalign::{CSeq_align, CSeq_align_C_Segs, CSeq_align_set, CSpliced_seg};
use ncbi_toolkit::objects::seqloc::{CSeq_id, CSeq_loc, eNa_strand_minus, eNa_strand_plus};
use ncbi_toolkit::util::range::TSeqRange;
use std::rc::Rc;
use std::sync::Arc;

/// BLAST RNA-Seq mapper
pub struct CMagicBlast {
    base: CThreadable,
    /// Queries
    m_Queries: Arc<dyn IQueryFactory>,
    /// Reference to a BLAST subject/database object
    m_LocalDbAdapter: Rc<CLocalDbAdapter>,
    /// Options to configure the search
    m_Options: Arc<CBlastOptions>,
    /// Object that runs BLAST search
    m_PrelimSearch: Option<CBlastPrelimSearch>,
    /// Internal data strctures
    m_InternalData: Option<CRefInternalData>,
    /// Warning and error messages
    m_Messages: TSearchMessages,
    /// Should BTOP strings be formatted with splice signals
    m_BtopSpliceSignals: bool,
}

/// `CStructWrapper<BlastMappingResults>`
struct SMappingResults(*mut BlastMappingResults);

impl Drop for SMappingResults {
    fn drop(&mut self) {
        unsafe { blast_mapping_results_free(self.0) };
    }
}

impl SMappingResults {
    fn view(&self) -> Result<CCoreRef<'_, BlastMappingResults>, CException> {
        // Safety: this object owns the structure
        deref(unsafe { CCoreRef::new(self.0) })
    }
}

impl CMagicBlast {
    /// Constructor to map short reads as queries to a genome as BLAST database
    pub fn new(query_factory: Arc<dyn IQueryFactory>, blastdb: Rc<CLocalDbAdapter>, options: &CMagicBlastOptionsHandle) -> Self {
        CMagicBlast {
            base: CThreadable::default(),
            m_Queries: query_factory,
            m_LocalDbAdapter: blastdb,
            m_Options: options.set_options().clone(),
            m_PrelimSearch: None,
            m_InternalData: None,
            m_Messages: TSearchMessages::default(),
            m_BtopSpliceSignals: get_env(b"BTOP_NO_SPLICE_SIGNALS").is_empty(),
        }
    }

    pub fn get_number_of_threads(&self) -> usize {
        self.base.get_number_of_threads()
    }

    pub fn set_number_of_threads(&mut self, nthreads: usize) {
        self.base.set_number_of_threads(nthreads);
    }

    pub fn get_search_messages(&self) -> &TSearchMessages {
        &self.m_Messages
    }

    /// Closes the HSP stream and creates the internal results structure
    fn x_close_stream(&self) -> Result<SMappingResults, CException> {
        let results = SMappingResults(unsafe { blast_mapping_results_new() });
        let internal_data = deref(self.m_InternalData.as_ref())?.borrow();
        unsafe { blast_hsp_stream_mapping_close(deref(internal_data.m_HspStream.as_ref())?.get_pointer(), results.0) };
        Ok(results)
    }

    /// Run the RNA-Seq mapping
    pub fn run(&mut self) -> Result<CSeq_align_set, CException> {
        self.x_run()?;
        let results = self.x_close_stream()?;
        // build and return results
        self.x_build_seq_align_set(results.view()?)
    }

    pub fn run_ex(&mut self) -> Result<CMagicBlastResultSet, CException> {
        self.x_run()?;
        let results = self.x_close_stream()?;
        // build and return results
        self.x_build_result_set(results.view()?)
    }

    fn x_run(&mut self) -> Result<i32, CException> {
        let mut prelim_search = CBlastPrelimSearch::from_adapter(self.m_Queries.clone(), self.m_Options.clone(), self.m_LocalDbAdapter.clone(), self.get_number_of_threads())?;

        // FIXME: Report search messages
        prelim_search.check_internal_data()?;

        prelim_search.set_number_of_threads(self.get_number_of_threads());
        // do mapping
        match prelim_search.run() {
            Ok(internal_data) => self.m_InternalData = Some(internal_data),
            Err(e) if e.is_a("CIndexedDbException") => return Err(e),
            Err(e) if e.is("CBlastException", CBlastException::eCoreBlastError) => return Err(e),
            Err(_) => {}
        }
        self.m_PrelimSearch = Some(prelim_search);
        Ok(0)
    }

    /// Create results
    fn x_create_seq_align_set(chains: Option<CCoreRef<HSPChain>>, qdata: &dyn ILocalQueryData, seqinfo_src: &dyn IBlastSeqInfoSrc, query_info: CCoreRef<BlastQueryInfo>, btop_splice_signals: bool) -> Result<CSeq_align_set, CException> {
        let mut seq_aligns = CSeq_align_set::default();

        // single spliced alignment
        let mut chain = chains;
        while let Some(this) = chain {
            chain = this.next();

            // mate pairs are processed together when the first one is encountered, so skip the second of the pair
            if this.pair().is_some_and(|pair| this.context > pair.context) {
                continue;
            }

            // pairs are reported as disc seg alignment composed of two spliced segs
            let align = if let Some(pair) = this.pair() {
                let disc = vec![
                    Arc::new(s_create_seq_align(this, qdata, seqinfo_src, query_info, btop_splice_signals)?),
                    Arc::new(s_create_seq_align(pair, qdata, seqinfo_src, query_info, btop_splice_signals)?),
                ];
                CSeq_align { type_: CSeq_align::eType_partial, dim: Some(2), segs: CSeq_align_C_Segs::e_Disc(CSeq_align_set(disc)), ..Default::default() }
            } else {
                s_create_seq_align(this, qdata, seqinfo_src, query_info, btop_splice_signals)?
            };
            seq_aligns.push(Arc::new(align));
        }
        Ok(seq_aligns)
    }

    /// The queries that were searched. Needs the internal data
    fn x_query_info(&self) -> Result<CCoreRef<'_, BlastQueryInfo>, CException> {
        // Safety: the data of the queries, which `m_PrelimSearch` keeps, owns it
        deref(unsafe { CCoreRef::new(deref(self.m_InternalData.as_ref())?.borrow().m_QueryInfo) })
    }

    fn x_build_seq_align_set(&self, results: CCoreRef<BlastMappingResults>) -> Result<CSeq_align_set, CException> {
        let query_data = self.m_Queries.make_local_query_data(&self.m_Options)?;
        let query_info = self.x_query_info()?;
        let seqinfo_src = self.m_LocalDbAdapter.make_seq_info_src()?;
        debug_assert!(results.num_queries as usize == query_data.get_num_queries());

        let mut retval = CSeq_align_set::default();
        for chains in results.chains() {
            let mut seq_aligns = Self::x_create_seq_align_set(chains, &*query_data, &*seqinfo_src, query_info, self.m_BtopSpliceSignals)?;
            retval.append(&mut seq_aligns);
        }
        Ok(retval)
    }

    fn x_build_result_set(&self, results: CCoreRef<BlastMappingResults>) -> Result<CMagicBlastResultSet, CException> {
        let query_data = self.m_Queries.make_local_query_data(&self.m_Options)?;
        let seqinfo_src = self.m_LocalDbAdapter.make_seq_info_src()?;

        let query_info = self.x_query_info()?;
        let num_queries = results.num_queries as usize;
        let all_chains: Vec<_> = results.chains().collect();
        debug_assert!(num_queries == query_data.get_num_queries());
        let context = |index: usize| &query_info.contexts()[index * NUM_STRANDS as usize];
        let id = |index: usize| -> Result<CSeq_id, CException> { deref(query_data.get_seq_loc(index)?.get_id()).cloned() };

        let query_masks = deref(self.m_PrelimSearch.as_ref())?.get_filtered_query_regions();

        let mut retval = CMagicBlastResultSet::default();
        retval.m_Results.reserve(num_queries);

        let mut index = 0;
        while index < num_queries {
            let chains = all_chains[index];
            let query_id = id(index)?;
            let mut aligns = Self::x_create_seq_align_set(chains, &*query_data, &*seqinfo_src, query_info, self.m_BtopSpliceSignals)?;
            let query_length = context(index).query_length;

            let res = if context(index).segment_flags == eFirstSegment as i32 {
                debug_assert!(context(index + 1).segment_flags == eLastSegment as i32);
                let mate_id = id(index + 1)?;
                let mate_length = context(index + 1).query_length;

                let chains = all_chains[index + 1];
                let mut mate_aligns = Self::x_create_seq_align_set(chains, &*query_data, &*seqinfo_src, query_info, self.m_BtopSpliceSignals)?;
                aligns.append(&mut mate_aligns);

                // sort results so that pairs go first
                aligns.sort_by_key(|a| s_get_disc(a).is_none());

                let r = CMagicBlastResults::new_pair(query_id, mate_id, aligns, query_masks.get(index), query_masks.get(index + 1), query_length, mate_length)?;
                index += 1;
                r
            } else {
                CMagicBlastResults::new(query_id, aligns, query_masks.get(index), query_length)?
            };
            retval.m_Results.push(res);
            index += 1;
        }
        Ok(retval)
    }
}

/// Compute BTOP string and percent identity from JumperEdits structure that contains base mismatch infotmation
fn s_compute_btop_and_identity(hsps: &[CCoreRef<BlastHSP>], btop: &mut string, md_tag: &mut string, btop_splice_signals: bool) -> f64 {
    debug_assert!(!hsps.is_empty());
    const kGap: u8 = 15;
    let base = |b: u8| BLASTNA_TO_IUPACNA[b as usize] as u8;
    let signal = |edge: u8| [base((edge >> 2) & 3).to_ascii_lowercase(), base(edge & 3).to_ascii_lowercase()];
    let is_splice = |edge: u8| edge as i32 & MAPPER_SPLICE_SIGNAL != 0;
    let add_int = |s: &mut string, i: i32| s.extend_from_slice(i.to_string().as_bytes());

    let mut num_identical = 0;
    let mut len = 0;
    let mut md_matches = 0;
    let mut prev: Option<&CCoreRef<BlastHSP>> = None;
    let left_edge = |hsp: &CCoreRef<BlastHSP>| hsp.mapping().map_or(0, |info| info.left_edge);
    let right_edge = |hsp: &CCoreRef<BlastHSP>| hsp.mapping().map_or(0, |info| info.right_edge);
    for hsp in hsps {
        let hsp_edits = hsp.edits();

        if let Some(prev) = prev {
            let subject_gap = hsp.subject.offset - prev.subject.end;
            if subject_gap > 0 && is_splice(right_edge(prev)) && is_splice(left_edge(hsp)) {
                // intron
                btop.push(b'^');
                if btop_splice_signals {
                    btop.extend_from_slice(&signal(right_edge(prev)));
                    add_int(btop, subject_gap - 4);
                    btop.extend_from_slice(&signal(left_edge(hsp)));
                } else {
                    add_int(btop, subject_gap);
                }
                btop.push(b'^');
            } else if subject_gap > 0 {
                // gap in subject/reference
                btop.extend_from_slice(format!("%{subject_gap}%").as_bytes());
                md_tag.extend_from_slice(format!("!{subject_gap}!").as_bytes());
            }

            let query_gap = hsp.query.offset - prev.query.end;
            if query_gap > 0 {
                btop.extend_from_slice(format!("_{query_gap}_").as_bytes());
                len += hsp.query.offset - prev.query.end;
            } else if query_gap < 0 {
                btop.extend_from_slice(format!("({})", -query_gap).as_bytes());
            }
        }

        let mut query_pos = hsp.query.offset;
        for (i, edit) in hsp_edits.iter().enumerate() {
            let num_matches = edit.query_pos - query_pos;
            query_pos += num_matches;

            debug_assert!(num_matches >= 0);
            num_identical += num_matches;
            if num_matches > 0 {
                add_int(btop, num_matches);
            }

            let buff = [base(edit.query_base), base(edit.subject_base)];
            btop.extend_from_slice(&buff);

            // assemble SAM MD tag
            if buff[1] != b'-' {
                if i > 0 && hsp_edits[i - 1].query_base == kGap && buff[0] == b'-' && num_matches == 0 {
                    md_tag.push(buff[1]);
                } else {
                    add_int(md_tag, num_matches + md_matches);
                    if buff[0] == b'-' {
                        md_tag.push(b'^');
                    }
                    md_tag.push(buff[1]);
                    md_matches = 0;
                }
            } else {
                md_matches += num_matches;
            }

            len += 1;
            if edit.query_base != kGap {
                query_pos += 1;
            }
        }
        let num_matches = hsp.query.end - query_pos;
        num_identical += num_matches;
        if num_matches > 0 {
            add_int(btop, num_matches);
            md_matches += num_matches;
        }
        prev = Some(hsp);
    }
    if md_matches > 0 {
        add_int(md_tag, md_matches);
    }
    len += num_identical;

    num_identical.wrapping_mul(100) as f64 / len as f64
}

fn s_create_seq_align(chain: CCoreRef<HSPChain>, qdata: &dyn ILocalQueryData, seqinfo_src: &dyn IBlastSeqInfoSrc, query_info: CCoreRef<BlastQueryInfo>, btop_splice_signals: bool) -> Result<CSeq_align, CException> {
    let query_index = chain.context as usize / NUM_STRANDS as usize;
    let query_loc: Arc<CSeq_loc> = qdata.get_seq_loc(query_index)?;
    let query_id = deref(query_loc.get_id())?;
    let query_length = qdata.get_seq_length(query_index)? as i32;

    let (subject_id, _subj_length) = get_sequence_length_and_id_ranked(seqinfo_src, chain.oid, CSeq_id::blast_score)?;

    let hsps: Vec<_> = chain.hsps().collect();
    let mut spliced = CSpliced_seg::default();
    make_spliced_seg(&mut spliced, query_id, deref(subject_id.as_ref())?, query_length, &hsps);
    let mut align = CSeq_align { type_: CSeq_align::eType_partial, dim: Some(2), segs: CSeq_align_C_Segs::e_Spliced(Box::new(spliced)), ..Default::default() };

    // alignment score
    align.set_named_score_int(b"score", chain.score);

    // user objec stores auxiliary information needed for various output formats
    let mut user_object = CUser_object { type_: CObject_id::e_Str(b"Mapper Info".to_vec()), ..Default::default() };
    // for SAM
    // context is needed mostly for printing query sequences, mostly for convinience and fast lookup
    user_object.add_field_int(b"context", chain.context);
    user_object.add_field_int(b"num_hits", chain.count);

    // for tabular
    let mut btop = string::new();
    let mut md_tag = string::new();
    let perc_id = s_compute_btop_and_identity(&hsps, &mut btop, &mut md_tag, btop_splice_signals);
    user_object.add_field_str(b"btop", &btop);
    user_object.add_field_str(b"md_tag", &md_tag);
    align.set_named_score_real(b"pct_identity_gap", perc_id);

    // to diffierentiate between the first and last segment of a paired read if sequence ids cannot be trusted
    user_object.add_field_int(b"segment", query_info.contexts()[chain.context as usize].segment_flags);
    align.ext = Some(vec![user_object]);
    Ok(align)
}

/// `GetSegs().IsDisc()` and `GetDisc()`
fn s_get_disc(align: &CSeq_align) -> Option<&CSeq_align_set> {
    match &align.segs {
        CSeq_align_C_Segs::e_Disc(disc) => Some(disc),
        _ => None,
    }
}

/// Read is unaligned
pub const fUnaligned: TResultsInfo = 1;
/// Read did not pass quality filtering
pub const fFiltered: TResultsInfo = 1 << 1;
/// Information flags about mapping results
pub type TResultsInfo = i32;

/// Ordering of alignments
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EOrdering {
    eFwRevFirst = 0,
    eRevFwFirst,
}

/// Magic-BLAST results for a single query/read or a pair of reads
pub struct CMagicBlastResults {
    /// Query id
    m_QueryId: CSeq_id,
    /// Mate id if results are for paired reads
    m_MateId: Option<CSeq_id>,
    /// Alignments for a single or a pair of reads
    m_Aligns: CSeq_align_set,
    /// True if results are for paired reads
    m_Paired: bool,
    /// True if results are concordant pair
    m_Concordant: bool,
    /// Alignment flags for the query
    m_FirstInfo: TResultsInfo,
    /// Alignment flags for the mate
    m_LastInfo: TResultsInfo,
}

impl CMagicBlastResults {
    /// Constructor for a pair
    pub fn new_pair(query_id: CSeq_id, mate_id: CSeq_id, aligns: CSeq_align_set, query_mask: Option<&TMaskedQueryRegions>, mate_mask: Option<&TMaskedQueryRegions>, query_length: i32, mate_length: i32) -> Result<Self, CException> {
        let mut r = CMagicBlastResults { m_QueryId: query_id, m_MateId: Some(mate_id), m_Aligns: aligns, m_Paired: true, m_Concordant: false, m_FirstInfo: 0, m_LastInfo: 0 };
        r.x_set_info(query_length, query_mask, mate_length, mate_mask)?;
        Ok(r)
    }

    /// Constructor for a single read
    pub fn new(query_id: CSeq_id, aligns: CSeq_align_set, query_mask: Option<&TMaskedQueryRegions>, query_length: i32) -> Result<Self, CException> {
        let mut r = CMagicBlastResults { m_QueryId: query_id, m_MateId: None, m_Aligns: aligns, m_Paired: false, m_Concordant: false, m_FirstInfo: 0, m_LastInfo: 0 };
        r.x_set_info(query_length, query_mask, 0, None)?;
        Ok(r)
    }

    /// Get alignments
    pub fn get_seq_align(&self) -> &CSeq_align_set {
        &self.m_Aligns
    }
    /// Get non-const alignments
    pub fn set_seq_align(&mut self) -> &mut CSeq_align_set {
        &mut self.m_Aligns
    }
    /// Are alignments computed for paired reads
    pub fn is_paired(&self) -> bool {
        self.m_Paired
    }
    /// Are an aligned pair concordant?
    pub fn is_concordant(&self) -> bool {
        self.m_Concordant
    }
    /// Get alignment flags for the query
    pub fn get_first_info(&self) -> TResultsInfo {
        self.m_FirstInfo
    }
    /// Get alignment flags for the mate
    pub fn get_last_info(&self) -> TResultsInfo {
        self.m_LastInfo
    }
    /// Get query sequence id
    pub fn get_query_id(&self) -> &CSeq_id {
        &self.m_QueryId
    }
    /// Get sequence id of the first segment of a paired read
    pub fn get_first_id(&self) -> &CSeq_id {
        self.get_query_id()
    }
    /// Get sequence id of the last sequence of a paired read
    pub fn get_last_id(&self) -> Result<&CSeq_id, CException> {
        deref(self.m_MateId.as_ref())
    }
    /// Is the query aligned
    pub fn first_aligned(&self) -> bool {
        self.m_FirstInfo & fUnaligned == 0
    }
    /// Is the mate aligned
    pub fn last_aligned(&self) -> bool {
        self.m_LastInfo & fUnaligned == 0
    }

    /// Sort alignments by selected criteria (pair configuration): the pairs that have it go first, then other pairs.
    pub fn sort_alignments(&mut self, order: EOrdering) -> Result<(), CException> {
        let key = |align: &CSeq_align| -> Result<i32, CException> {
            let Some(disc) = s_get_disc(align) else { return Ok(2) };
            let (first, second) = (deref(disc.first())?, deref(disc.last())?);
            let (first, second) = if order == EOrdering::eFwRevFirst { (first, second) } else { (second, first) };
            let selected = first.get_seq_strand(0)? == eNa_strand_plus && second.get_seq_strand(0)? == eNa_strand_minus && first.get_seq_start(1)? <= second.get_seq_start(1)?;
            Ok(if selected { 0 } else { 1 })
        };
        let mut aligns = std::mem::take(&mut self.m_Aligns.0).into_iter().map(|a| Ok((key(&a)?, a))).collect::<Result<Vec<_>, CException>>()?;
        aligns.sort_by_key(|a| a.0);
        self.m_Aligns.0 = aligns.into_iter().map(|a| a.1).collect();
        Ok(())
    }

    fn x_set_info(&mut self, first_length: i32, first_mask: Option<&TMaskedQueryRegions>, last_length: i32, last_mask: Option<&TMaskedQueryRegions>) -> Result<(), CException> {
        self.m_FirstInfo = 0;
        self.m_LastInfo = 0;
        self.m_Concordant = false;

        let mut first_aligned = false;
        let mut last_aligned = false;

        if !self.m_Paired {
            first_aligned = !self.m_Aligns.is_empty();
            self.m_Concordant = true;
        } else {
            for it in self.m_Aligns.iter() {
                if let Some(sasd) = s_get_disc(it) {
                    first_aligned = true;
                    last_aligned = true;

                    debug_assert!(sasd.len() == 2);
                    let sa_q = deref(sasd.first())?;
                    let str_q = sa_q.get_seq_strand(0)?;
                    let sp_q: TSeqPos = sa_q.get_seq_start(1)?;

                    let sa_m = deref(sasd.last())?;
                    let str_m = sa_m.get_seq_strand(0)?;
                    let sp_m = sa_m.get_seq_start(1)?;

                    if str_q == eNa_strand_plus && str_m == eNa_strand_minus {
                        if sp_q <= sp_m {
                            self.m_Concordant = true;
                        }
                    } else if str_q == eNa_strand_minus && str_m == eNa_strand_plus && sp_q >= sp_m {
                        self.m_Concordant = true;
                    }
                    break;
                } else if it.get_seq_id(0)?.r#match(&self.m_QueryId) {
                    first_aligned = true;
                } else if it.get_seq_id(0)?.r#match(self.get_last_id()?) {
                    last_aligned = true;
                }
            }
        }

        if !first_aligned {
            self.m_FirstInfo |= fUnaligned;
        }
        if !last_aligned {
            self.m_LastInfo |= fUnaligned;
        }

        let is_filtered = |mask: Option<&TMaskedQueryRegions>, length: i32| {
            mask.and_then(|m| m.first()).is_some_and(|front| {
                let range: TSeqRange = front.to_range();
                range.get_length().wrapping_add(1) >= length as TSeqPos
            })
        };
        if is_filtered(first_mask, first_length) {
            self.m_FirstInfo |= fFiltered;
        }
        if is_filtered(last_mask, last_length) {
            self.m_LastInfo |= fFiltered;
        }
        Ok(())
    }
}

/// Results of Magic-BLAST mapping
#[derive(Default)]
pub struct CMagicBlastResultSet {
    pub m_Results: Vec<CMagicBlastResults>,
}

impl CMagicBlastResultSet {
    /// Get all results as a single Seq-align-set object. `no_discordant`: Report only paires aligned concordantly
    pub fn get_flat_results(&self, no_discordant: bool) -> CSeq_align_set {
        let mut retval = CSeq_align_set::default();
        for result in &self.m_Results {
            if no_discordant && result.is_paired() && !result.is_concordant() {
                continue;
            }
            retval.extend(result.m_Aligns.iter().cloned());
        }
        retval
    }
}
