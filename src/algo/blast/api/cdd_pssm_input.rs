//! algo/blast/api/cdd_pssm_input: PSSM engine input from a search of conserved domains (DELTA-BLAST).
//!
//! Hits and their segments are owned by vectors, not by pointers; those removed are taken out.
use super::blast_exception::CBlastException;
use super::psi_pssm_input::{s_gap_existence, s_gap_extension};
use super::pssm_input::*;
use super::rps_aux::*;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_encoding::AMINOACID_TO_NCBISTDAA;
use crate::algo::blast::core::blast_options::PSIBlastOptions;
use crate::algo::blast::core::blast_psi::*;
use crate::algo::blast::core::blast_rps::BlastRPSProfileHeader;
use crate::algo::blast::core::ncbi_std::{FALSE, TRUE};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objects::seq::*;
use ncbi_toolkit::objects::seqalign::*;
use ncbi_toolkit::objects::seqloc::CSeq_id;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::util::range::CRange;
use core::ffi::CStr;
use core::ptr::null_mut;
use std::ffi::CString;
use std::sync::Arc;

const GAP_IN_ALIGNMENT: i32 = -1;

/// Base class used to compute PSSM from conserved domains
pub trait IPssmInputCdd: IPssmInput_Base {
    /// Get data for PSSM computation
    fn get_data(&self) -> *const PSICdMsa;

    /// Get options for PSSM computation
    fn get_options(&self) -> *const PSIBlastOptions;

    /// Get diagnostics request for PSSM engine
    fn get_diagnostics_request(&self) -> *const PSIDiagnosticsRequest {
        core::ptr::null()
    }

    /// Pre-process CDs
    fn process(&mut self) -> Result<(), CException>;
}

type TRange = CRange<i32>;
/// type used for residue frequencies stored in CDD
type TFreqs = u32;
/// type used for number of independent observations stored in CDD
type TObsr = u32;

const kAlphabetSize: usize = 28;
/// Scale of residue frequencies and number of independent observations stored in CDD
const kRpsScaleFactor: f64 = 1000.0;

/// Represents one alignment segment of a RPS-BLAST hit
struct CHitSegment {
    /// Segment range on query
    m_QueryRange: TRange,
    /// Segment range on subject
    m_SubjectRange: TRange,
    /// Data used for PSSM computation; the pointers are to m_WFreqsData
    m_MsaData: Vec<PSICdMsaCellData>,
    m_WFreqsData: Vec<f64>,
}

impl Clone for CHitSegment {
    /// Copies the ranges only.
    fn clone(&self) -> Self {
        CHitSegment::new(self.m_QueryRange, self.m_SubjectRange)
    }
}

/// The offsets that follow a header, for `num_profiles` + 1 profiles, and the data after them
unsafe fn s_profile_data<'a>(header: *const BlastRPSProfileHeader) -> (&'a [i32], *const u32) {
    let num_offsets = (*header).num_profiles as usize + 1;
    let start = (&raw const (*header).start_offsets).cast::<i32>();
    (core::slice::from_raw_parts(start, num_offsets), start.add(num_offsets).cast())
}

impl CHitSegment {
    fn new(q: TRange, s: TRange) -> Self {
        CHitSegment { m_QueryRange: q, m_SubjectRange: s, m_MsaData: vec![], m_WFreqsData: vec![] }
    }

    /// Allocate and populate arrays for MSA data (weighted residue counts and effective observations used
    /// for PSSM computation)
    unsafe fn fill_data(&mut self, db_oid: i32, profile_data: &CBlastRPSInfo) {
        let d = PSICdMsaCellData { wfreqs: null_mut(), iobsr: -1.0 };
        self.m_MsaData.resize((self.m_QueryRange.get_to() - self.m_QueryRange.get_from()) as usize, d);
        self.x_fill_residue_counts(db_oid as usize, profile_data);
        self.x_fill_observations(db_oid as usize, profile_data);
    }

    /// Validate hit segment
    fn validate(&self) -> bool {
        debug_assert!(self.m_QueryRange.get_from() >= 0 && self.m_QueryRange.get_to() >= 0);
        debug_assert!(self.m_SubjectRange.get_from() >= 0 && self.m_SubjectRange.get_to() >= 0);
        let kQueryLength = self.m_QueryRange.get_to() - self.m_QueryRange.get_from();
        let kSubjectLength = self.m_SubjectRange.get_to() - self.m_SubjectRange.get_from();
        if kQueryLength != kSubjectLength {
            return false;
        }
        debug_assert!(self.m_WFreqsData.len() == kSubjectLength as usize * kAlphabetSize);
        debug_assert!(self.m_MsaData.len() == kSubjectLength as usize);
        debug_assert!(self.m_MsaData.iter().all(|d| !d.wfreqs.is_null()));
        true
    }

    /// Does the hit segment represent an empty range
    fn is_empty(&self) -> bool {
        self.m_QueryRange.get_from() > self.m_QueryRange.get_to() || self.m_SubjectRange.get_from() > self.m_SubjectRange.get_to()
    }

    /// Change ranges on query and subject by given values
    fn adjust_ranges(&mut self, d_from: i32, d_to: i32) {
        for range in [&mut self.m_QueryRange, &mut self.m_SubjectRange] {
            range.set_from(range.get_from() + d_from);
            range.set_to(range.get_to() + d_to);
        }
    }

    unsafe fn x_fill_residue_counts(&mut self, db_oid: usize, profile_data: &CBlastRPSInfo) {
        let header = (*profile_data.get()).freq_header;
        debug_assert!(!header.is_null());

        // Get weighted residue counts for CD
        let (db_seq_offsets, db_counts) = s_profile_data(header);
        let counts = db_counts.cast::<TFreqs>().add(db_seq_offsets[db_oid] as usize * kAlphabetSize);
        // correct for the extra sentinel column
        let db_seq_length = db_seq_offsets[db_oid + 1] - db_seq_offsets[db_oid] - 1;
        debug_assert!(db_seq_length > 0);
        debug_assert!(self.m_SubjectRange.get_to() <= db_seq_length);

        let num_columns = self.m_MsaData.len();
        self.m_WFreqsData.resize(num_columns * kAlphabetSize, 0.0);
        let wfreqs = self.m_WFreqsData.as_mut_ptr();
        for (i, cell) in self.m_MsaData.iter_mut().enumerate() {
            cell.wfreqs = wfreqs.add(i * kAlphabetSize);
            let column = core::slice::from_raw_parts(counts.add((self.m_SubjectRange.get_from() as usize + i) * kAlphabetSize), kAlphabetSize);

            // column-normalize residue counts
            let sum_freqs = column.iter().fold(0 as TFreqs, |sum, c| sum.wrapping_add(*c));
            for (j, count) in column.iter().enumerate() {
                *cell.wfreqs.add(j) = *count as f64 / sum_freqs as f64;
            }
        }
    }

    unsafe fn x_fill_observations(&mut self, db_oid: usize, profile_data: &CBlastRPSInfo) {
        // Get effective numbers of independent observations
        let header = (*profile_data.get()).obsr_header;
        debug_assert!(!header.is_null());

        // Obtain and decompress effective observations for CD: pairs of a value and how often it occurs
        let (offsets, data_start) = s_profile_data(header);
        let data = core::slice::from_raw_parts(data_start.add(offsets[db_oid] as usize), (offsets[db_oid + 1] - offsets[db_oid]) as usize);
        let mut obsr: Vec<TObsr> = vec![];
        for run in data.chunks_exact(2) {
            obsr.extend(std::iter::repeat_n(run[0], (run[1] as i32).max(0) as usize));
        }

        let num_columns = self.m_SubjectRange.get_to() - self.m_SubjectRange.get_from();
        for i in 0..num_columns as usize {
            self.m_MsaData[i].iobsr = obsr[self.m_SubjectRange.get_from() as usize + i] as f64 / kRpsScaleFactor;
        }
    }
}

/// Master of an intersection of hits
#[derive(Clone, Copy, PartialEq, Eq)]
#[allow(dead_code)]
enum EApplyTo {
    eQuery,
    eSubject,
}

/// Represents one RPS-BLAST hit
#[derive(Clone)]
struct CHit {
    /// Subject id
    m_SubjectId: CSeq_id,
    /// E-value
    m_Evalue: f64,
    /// Index in MSA
    m_MsaIdx: i32,
    /// Hit segments
    m_SegmentList: Vec<CHitSegment>,
}

impl CHit {
    fn new(denseg: &CDense_seg, evalue: f64) -> Result<Self, CException> {
        debug_assert!(denseg.get_dim() == 2);
        let mut m_SegmentList = vec![];
        for (starts, len) in denseg.starts.chunks(2).zip(&denseg.lens).take(denseg.numseg as usize) {
            let (query_offset, subject_offset, len) = (starts[0], starts[1], *len as i32);
            // for an aligned segment
            if query_offset != GAP_IN_ALIGNMENT && subject_offset != GAP_IN_ALIGNMENT {
                m_SegmentList.push(CHitSegment::new(TRange::new(query_offset, query_offset + len), TRange::new(subject_offset, subject_offset + len)));
            }
        }
        Ok(CHit { m_SubjectId: deref(denseg.ids.get(1))?.clone(), m_Evalue: evalue, m_MsaIdx: -1, m_SegmentList })
    }

    /// Allocate and populate arrays of data for PSSM computation
    fn fill_data(&mut self, seqdb: &CSeqDB, profile_data: &CBlastRPSInfo) -> Result<(), CException> {
        // get record index for the CD in CDD
        let mut db_oid = -1;
        seqdb.seqid_to_oid(&self.m_SubjectId, &mut db_oid)?;
        for seg in &mut self.m_SegmentList {
            unsafe { seg.fill_data(db_oid, profile_data) };
        }
        Ok(())
    }

    /// Is hit empty
    fn is_empty(&self) -> bool {
        self.m_SegmentList.iter().all(CHitSegment::is_empty)
    }

    /// Intersect hit segments with the ranges, which are sorted, and change the segments accordingly. It is
    /// assumed that neither overlap among themselves.
    fn intersect_with_ranges(&mut self, ranges: &[TRange], app: EApplyTo) {
        let mut r_itr = 0;
        let mut new_segs = vec![];
        let mut kept = vec![];
        let mut seg_it = std::mem::take(&mut self.m_SegmentList).into_iter();

        // Iterate over segments and ranges. Segments that come after the last range are dropped.
        while r_itr < ranges.len() {
            let Some(seg) = seg_it.next() else {
                break;
            };
            let seg_range = if app == EApplyTo::eSubject { seg.m_SubjectRange } else { seg.m_QueryRange };

            // skip all ranges strictly below current segment
            while r_itr < ranges.len() && ranges[r_itr].get_to() < seg_range.get_from() {
                r_itr += 1;
            }
            if r_itr == ranges.len() {
                break;
            }

            // intersect current hit segment with range
            let intersection = seg_range.intersection_with(&ranges[r_itr]);
            // if hit segment is contained in the range, keep it
            if intersection == seg_range {
                kept.push(seg);
                continue;
            }
            // if intersection is empty, delete hit segment and move on
            if intersection.empty() {
                continue;
            }

            // otherwise find intersections with current hit segment for each range that intersects with it
            while r_itr < ranges.len() && ranges[r_itr].get_from() < seg_range.get_to() {
                let d_from = seg_range.get_from().max(ranges[r_itr].get_from()) - seg_range.get_from();
                let d_to = seg_range.get_to().min(ranges[r_itr].get_to()) - seg_range.get_to();
                let mut new_seg = seg.clone();
                new_seg.adjust_ranges(d_from, d_to);
                debug_assert!(!new_seg.is_empty());
                new_segs.push(new_seg);
                r_itr += 1;
            }
            // current hit segment is replaced by the new ones
        }

        new_segs.extend(kept);
        new_segs.sort_by_key(|seg| seg.m_SubjectRange.get_from());
        self.m_SegmentList = new_segs;
    }

    /// Intersect hit segments with segments in another hit and change them accordingly
    fn intersect_with(&mut self, hit: &CHit, app: EApplyTo) {
        let mut ranges: Vec<TRange> = hit.m_SegmentList.iter().map(|s| if app == EApplyTo::eQuery { s.m_QueryRange } else { s.m_SubjectRange }).collect();
        ranges.sort_by_key(|r| (r.get_from(), r.get_to()));
        self.intersect_with_ranges(&ranges, app);
    }

    /// Subtract from another hit from this hit using query ranges: segments that intersect with the
    /// other hit's query range are shortened or removed
    fn subtract(&mut self, hit: &CHit) {
        // if either hit is empty than the result is the same as current object
        if self.is_empty() || hit.is_empty() {
            return;
        }

        // This function assumes that segments are sorted and mutually exclusive
        let from = hit.m_SegmentList[0].m_QueryRange.get_from();
        let to = hit.m_SegmentList[hit.m_SegmentList.len() - 1].m_QueryRange.get_to();

        // if alignments do not overlap on query, then nothing to do
        let list = &self.m_SegmentList;
        if list[0].m_QueryRange.get_from() >= to || list[list.len() - 1].m_QueryRange.get_to() <= from {
            return;
        }

        // keep all segments that do not intersect with the hit
        let Some(it) = list.iter().position(|seg| seg.m_QueryRange.get_to() > from) else {
            return;
        };
        // if all segments are either below or above the hit, nothing to do
        if list[it].m_QueryRange.get_from() > to {
            return;
        }

        let mut rest = self.m_SegmentList.split_off(it).into_iter();
        let mut new_segments = std::mem::take(&mut self.m_SegmentList);
        let Some(mut seg) = rest.next() else {
            return;
        };
        let not_empty = |seg: &CHitSegment| debug_assert!(seg.m_QueryRange.get_from() < seg.m_QueryRange.get_to());
        let q = seg.m_QueryRange;

        // if the hit is inside the segment
        if q.get_to() > to {
            let mut new_seg = seg.clone();
            if q.get_from() < from {
                let d_to = from - q.get_to();
                debug_assert!(d_to < 0);
                seg.adjust_ranges(0, d_to);
                not_empty(&seg);
                new_segments.push(seg);
            }
            let d_from = to - new_seg.m_QueryRange.get_from();
            debug_assert!(d_from >= 0);
            new_seg.adjust_ranges(d_from, 0);
            new_segments.push(new_seg);
            new_segments.extend(rest);
        } else {
            // otherwise the hit intersects with more segments
            if q.get_from() < from {
                let d_to = from - q.get_to();
                debug_assert!(d_to < 0);
                seg.adjust_ranges(0, d_to);
                not_empty(&seg);
                new_segments.push(seg);
            }

            // segments contained in the hit are deleted
            if let Some(mut seg) = rest.find(|seg| seg.m_QueryRange.get_to() > to) {
                // a segment that starts after the hit is deleted too, as in the original
                if seg.m_QueryRange.get_from() < to {
                    let d_from = to - seg.m_QueryRange.get_from();
                    debug_assert!(d_from > 0);
                    seg.adjust_ranges(d_from, 0);
                    not_empty(&seg);
                    new_segments.push(seg);
                }
                new_segments.extend(rest);
            }
        }
        self.m_SegmentList = new_segments;
    }
}

/// Strategy for computing PSSM from conserved domains
pub struct CCddInputData {
    m_QueryData: Vec<u8>,
    m_QueryTitle: string,
    m_DbName: string,
    m_SeqalignSet: Arc<CSeq_align_set>,
    /// RPS-BLAST hits in internal representation
    m_Hits: Vec<CHit>,
    /// Data for PSSM computation; the pointers are to the members below
    m_CddData: PSICdMsa,
    m_MsaDimensions: Box<PSIMsaDimensions>,
    /// MSA data
    m_MsaData: Vec<PSICdMsaCell>,
    /// Pointer to MSA
    m_Msa: Vec<*mut PSICdMsaCell>,
    /// Delta BLAST options for PSSM Engine
    m_Opts: PSIBlastOptions,
    /// Scoring matrix name
    m_MatrixName: CString,
    /// PSSM engine Diagnostics request
    m_DiagnosticsRequest: Option<PSIDiagnosticsRequest>,
    /// Min e-value threshold for all hits to be included in PSSM computation
    m_MinEvalue: f64,
    /// Query as Bioseq
    m_QueryBioseq: Option<CBioseq>,
    /// Gap existence and extension cost, 0 for the default
    m_GapExistence: i32,
    m_GapExtension: i32,
}

impl CCddInputData {
    /// The original's defaults are BLOSUM62, gap costs 0 (the default ones), no diagnostics, and no title.
    #[allow(clippy::too_many_arguments)]
    pub fn new(query: &[u8], seqaligns: Option<Arc<CSeq_align_set>>, opts: &PSIBlastOptions, dbname: &string, matrix_name: &CStr, gap_existence: i32, gap_extension: i32, diags: Option<&PSIDiagnosticsRequest>, query_title: &string) -> Result<Self, CException> {
        let Some(seqaligns) = seqaligns else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "NULL alignments");
        };
        Ok(CCddInputData {
            m_QueryData: query.to_vec(),
            m_QueryTitle: query_title.clone(),
            m_DbName: dbname.clone(),
            m_SeqalignSet: seqaligns,
            m_Hits: vec![],
            m_CddData: PSICdMsa { query: null_mut(), dimensions: null_mut(), msa: null_mut() },
            m_MsaDimensions: Box::new(PSIMsaDimensions { query_length: 0, num_seqs: 0 }),
            m_MsaData: vec![],
            m_Msa: vec![],
            m_Opts: *opts,
            m_MatrixName: matrix_name.to_owned(),
            m_DiagnosticsRequest: diags.copied(),
            m_MinEvalue: -1.0,
            m_QueryBioseq: None,
            m_GapExistence: gap_existence,
            m_GapExtension: gap_extension,
        })
    }

    /// Set e-value threshold: hits below it are left out
    pub fn set_min_cdd_evalue(&mut self, val: f64) {
        self.m_MinEvalue = val;
    }

    /// Read hits, which are Dense-segs, that are in the range of e-values
    fn x_process_alignments(&mut self, min_evalue: f64, max_evalue: f64) -> Result<(), CException> {
        for it in self.m_SeqalignSet.iter() {
            let Some(evalue) = it.get_named_score_real(b"e_value") else {
                NCBI_THROW!(CBlastException, eInvalidArgument, "Evalue not found in Seq-align");
            };
            if evalue >= min_evalue && evalue < max_evalue {
                let CSeq_align_C_Segs::e_Denseg(denseg) = &it.segs else {
                    NCBI_THROW!(CBlastException, eInvalidArgument, "Seq-align is not a Dense-seg");
                };
                self.m_Hits.push(CHit::new(denseg, evalue)?);
            }
        }
        Ok(())
    }

    /// Remove multiple hits to the same CD: parts of domains that hit the query more than once are kept
    /// for the hit with the best e-value only
    fn x_remove_multiple_cd_hits(&mut self) {
        // if less than 2 hits, do nothing
        if self.m_Hits.len() < 2 {
            return;
        }

        // sort by accession and e-value
        self.m_Hits.sort_by(|a, b| {
            if a.m_SubjectId.r#match(&b.m_SubjectId) { a.m_Evalue.total_cmp(&b.m_Evalue) } else { a.m_SubjectId.compare_ordered(&b.m_SubjectId).cmp(&0) }
        });

        let mut new_hits: Vec<CHit> = Vec::with_capacity(self.m_Hits.len());
        for mut hit in self.m_Hits.drain(..) {
            // for each kept hit to the same CD (hits are sorted by accession), from the last one
            let mut removed = false;
            for kept_hit in new_hits.iter().rev() {
                if !hit.m_SubjectId.r#match(&kept_hit.m_SubjectId) {
                    break;
                }
                // find intersection between hits on subjects; intersection needs to have the kept hit's query segments
                let mut intersection = kept_hit.clone();
                intersection.intersect_with(&hit, EApplyTo::eSubject);

                // subtract the from the lower scoring hit using query ranges
                hit.subtract(&intersection);
                if hit.is_empty() {
                    removed = true;
                    break;
                }
            }
            if !removed {
                new_hits.push(hit);
            }
        }
        self.m_Hits = new_hits;
    }

    /// Read data needed for PSSM computation from CDD and populate arrays
    fn x_fill_hits_data(&mut self) -> Result<(), CException> {
        // initialize seqdb
        let seqdb = CSeqDB::new(&self.m_DbName, ESeqType::eProtein, None, None)?;
        // load CDD data: residue frequencies and effective numbers of observations
        let profile_data = CBlastRPSInfo::new(&self.m_DbName, fDeltaBlast)?;

        // Set residue counts and effective numbers of observations for each hit
        self.m_Hits.iter_mut().try_for_each(|hit| hit.fill_data(&seqdb, &profile_data))
    }

    /// Create multiple alignment of CDs
    fn x_create_msa(&mut self) {
        let kQueryLength = self.m_QueryData.len();
        let kNumCds = self.m_Hits.len();

        // initialize msa map
        self.m_MsaData.resize(kQueryLength * kNumCds, PSICdMsaCell { is_aligned: FALSE, data: null_mut() });

        // fill in the rows
        for (hit_idx, hit) in self.m_Hits.iter_mut().enumerate() {
            let row = &mut self.m_MsaData[hit_idx * kQueryLength..][..kQueryLength];
            for seg in &mut hit.m_SegmentList {
                let q_from = seg.m_QueryRange.get_from();
                let kNumQueryColumns = seg.m_QueryRange.get_to() - q_from;
                for i in 0..kNumQueryColumns as usize {
                    row[q_from as usize + i] = PSICdMsaCell { is_aligned: TRUE, data: &mut seg.m_MsaData[i] };
                }
            }
            hit.m_MsaIdx = hit_idx as i32;
        }
        self.m_Msa = self.m_MsaData.chunks_mut(kQueryLength.max(1)).map(|row| row.as_mut_ptr()).collect();
        self.m_CddData.msa = self.m_Msa.as_mut_ptr();
    }

    /// Validate multiple alignment of CDs; the original does this in debug mode only
    fn x_validate_msa(&self) -> Result<bool, CException> {
        const kGapChar: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
        for row in self.m_MsaData.chunks(self.m_QueryData.len().max(1)) {
            if self.m_QueryData.contains(&kGapChar) {
                NCBI_THROW!(CBlastException, eInvalidArgument, "Query sequence cannot contain gaps");
            }
            for cell in row.iter().filter(|cell| cell.is_aligned != FALSE) {
                let data = unsafe { &*cell.data };
                if data.iobsr <= 0.0 {
                    NCBI_THROW!(CBlastException, eInvalidArgument, "Zero independent observations in domain model");
                }
                let wfreqs = unsafe { core::slice::from_raw_parts(data.wfreqs, kAlphabetSize) };
                if wfreqs.iter().any(|f| *f < 0.0) {
                    NCBI_THROW!(CBlastException, eInvalidArgument, "Negative residue frequency in a domain model");
                }
                if (wfreqs.iter().sum::<f64>() - 1.0).abs() > 1e-5 {
                    NCBI_THROW!(CBlastException, eInvalidArgument, "Domain residue frequencies do not sum to 1");
                }
            }
        }
        Ok(true)
    }

    /// Create query as Bioseq
    fn x_extract_query_for_pssm(&mut self) -> Result<(), CException> {
        // Test our pre-conditions
        debug_assert!(!self.m_QueryData.is_empty());
        debug_assert!(self.m_QueryBioseq.is_none());
        self.m_QueryBioseq = Some(CBioseq {
            // set target identifier
            id: match self.m_SeqalignSet.first() {
                Some(aln) => vec![aln.get_seq_id(0)?.clone()],
                None => vec![],
            },
            // set required Seq-inst fields and the sequence data in ncbistdaa format
            inst: CSeq_inst {
                repr: CSeq_inst::eRepr_raw,
                mol: CSeq_inst::eMol_aa,
                length: Some(self.m_QueryData.len() as TSeqPos),
                seq_data: Some(CSeq_data::e_Ncbistdaa(CNCBIstdaa(self.m_QueryData.clone()))),
                ..Default::default()
            },
            descr: if self.m_QueryTitle.is_empty() { None } else { Some(CSeq_descr(vec![CSeqdesc::e_Title(self.m_QueryTitle.clone())])) },
            ..Default::default()
        });
        Ok(())
    }
}

impl IPssmInput_Base for CCddInputData {
    fn get_query(&self) -> &[u8] {
        &self.m_QueryData
    }
    fn get_matrix_name(&self) -> &CStr {
        &self.m_MatrixName
    }
    fn get_gap_existence(&self) -> i32 {
        s_gap_existence(self.m_GapExistence)
    }
    fn get_gap_extension(&self) -> i32 {
        s_gap_extension(self.m_GapExtension)
    }
    fn get_query_for_pssm(&self) -> Option<&CBioseq> {
        self.m_QueryBioseq.as_ref()
    }
}

impl IPssmInputCdd for CCddInputData {
    fn get_data(&self) -> *const PSICdMsa {
        &self.m_CddData
    }
    fn get_options(&self) -> *const PSIBlastOptions {
        &self.m_Opts
    }
    fn get_diagnostics_request(&self) -> *const PSIDiagnosticsRequest {
        self.m_DiagnosticsRequest.as_ref().map_or(core::ptr::null(), |d| d)
    }

    fn process(&mut self) -> Result<(), CException> {
        if self.m_MinEvalue > self.m_Opts.inclusion_ethresh {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Minimum RPS-BLAST e-value is larger than the maximum one");
        }
        // &m_QueryData[0] of an empty vector is a null pointer
        self.m_CddData.query = if self.m_QueryData.is_empty() { null_mut() } else { self.m_QueryData.as_mut_ptr() };

        // process primary alignments
        self.x_process_alignments(self.m_MinEvalue, self.m_Opts.inclusion_ethresh)?;

        // remove overlaping mutliple hits to the same CD
        self.x_remove_multiple_cd_hits();

        *self.m_MsaDimensions = PSIMsaDimensions { query_length: self.m_QueryData.len() as u32, num_seqs: self.m_Hits.len() as u32 };
        self.m_CddData.dimensions = &mut *self.m_MsaDimensions;

        self.x_fill_hits_data()?;
        debug_assert!(self.m_Hits.iter().all(|hit| hit.m_SegmentList.iter().all(CHitSegment::validate)));
        self.x_create_msa();
        if cfg!(debug_assertions) {
            self.x_validate_msa()?;
        }
        self.x_extract_query_for_pssm()
    }
}
