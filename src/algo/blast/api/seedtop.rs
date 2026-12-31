//! algo/blast/api/seedtop: finds the places of a PHI-BLAST pattern in sequences.
use super::blast_aux::*;
use super::blast_exception::CBlastException;
use super::blast_options::EAPILocality;
use super::blast_options_handle::CBlastOptionsFactory;
use super::blast_seqinfosrc::get_sequence_length_and_id;
use super::blast_setup::blast_find_matrix_path;
use super::blast_types::eBlastp;
use super::core_ref::CCoreRef;
use super::local_db_adapter::CLocalDbAdapter;
use super::objmgr_query_data::CObjMgr_QueryFactory;
use super::seqsrc_multiseq::s_strdup;
use super::sseqloc::SSeqLoc;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_encoding::{NCBISTDAA_TO_AMINOACID, eBlastEncodingProtein};
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_query_info::blast_query_info_new;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_setup::blast_setup_score_blk_init;
use crate::algo::blast::core::blast_util::blast_sequence_blk_free;
use crate::algo::blast::core::lookup_wrap::*;
use crate::algo::blast::core::phi_lookup::phi_blast_scan_subject;
use ncbi_toolkit::corelib::ncbiexpt::{CException, catch_thrown};
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::{NPOS, string};
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::CBioseq_Handle;
use core::ptr::{null, null_mut};
use std::rc::Rc;
use std::sync::Arc;

/// One place of a pattern, with the number of times that it is repeated
pub struct SPatternUnit {
    pub allowed_letters: string,
    pub disallowed_letters: string,
    pub at_least: usize,
    /// One more than the most
    pub at_most: usize,
    pub is_x: bool,
}

impl SPatternUnit {
    pub fn new(unit: &[u8]) -> Result<Self, CException> {
        Self::x_parse(unit).map_or_else(|| NCBI_THROW!(CBlastException, eInvalidArgument, "Can not parse pattern file"), Ok)
    }

    fn x_parse(unit: &[u8]) -> Option<Self> {
        let mut r = SPatternUnit { allowed_letters: string::new(), disallowed_letters: string::new(), at_least: 1, at_most: 2, is_x: false };
        let tail = match unit[0] {
            b'[' => {
                let end = unit.iter().position(|c| *c == b']')?;
                r.allowed_letters = unit[1..end].to_vec();
                &unit[end + 1..]
            }
            b'{' => {
                let end = unit.iter().position(|c| *c == b'}')?;
                r.disallowed_letters = unit[1..end].to_vec();
                &unit[end + 1..]
            }
            b'X' => {
                r.is_x = true;
                &unit[1..]
            }
            b'A'..=b'Z' => {
                r.allowed_letters = unit[..1].to_vec();
                &unit[1..]
            }
            _ => return None,
        };

        if !tail.is_empty() {
            // Parse the (x,y) part of the pattern
            if tail[0] != b'(' || tail[tail.len() - 1] != b')' {
                return None;
            }
            let rep = &tail[1..tail.len() - 1];
            let number = |s: &[u8]| NStr::string_to_uint(s, 0, 10).ok();
            match rep.iter().position(|c| *c == b',') {
                None => {
                    r.at_least = number(rep)? as usize;
                    r.at_most = r.at_least + 1;
                }
                Some(pos_comma) => {
                    r.at_least = number(&rep[..pos_comma])? as usize;
                    r.at_most = if pos_comma == rep.len() - 1 { NPOS } else { number(&rep[pos_comma + 1..])?.wrapping_add(1) as usize };
                }
            }
        }
        Some(r)
    }

    pub fn test(&self, letter: u8) -> bool {
        if !self.allowed_letters.is_empty() { self.allowed_letters.contains(&letter) } else { !self.disallowed_letters.contains(&letter) }
    }
}

/// The places of the pattern, one location for each
pub type TSeedTopResults = Vec<CSeq_loc>;

pub struct CSeedTop {
    /// seedtop pattern
    m_Pattern: string,
    m_Lookup: CLookupTableWrap,
    m_ScoreBlk: CBlastScoreBlk,
    m_Units: Vec<SPatternUnit>,
}

const m_Program: EBlastProgramType = eBlastTypePhiBlastp;

impl CSeedTop {
    pub fn new(pattern: &string) -> Result<Self, CException> {
        let mut r = CSeedTop { m_Pattern: pattern.clone(), m_Lookup: CLookupTableWrap::default(), m_ScoreBlk: CBlastScoreBlk::default(), m_Units: vec![] };
        r.x_parse_pattern()?;
        r.x_make_score_blk();
        r.x_make_lookup_table();
        Ok(r)
    }

    /// parsing the pattern into units
    fn x_parse_pattern(&mut self) -> Result<(), CException> {
        let mut units = vec![];
        self.m_Pattern = NStr::truncate_spaces(&self.m_Pattern).to_vec();
        // the original changes the pattern itself to upper case
        self.m_Pattern.make_ascii_uppercase();
        NStr::split(&self.m_Pattern, b"-", &mut units, 0)?;
        for unit in units.iter().filter(|u| !u.is_empty()) {
            let ch = unit[0];
            if ch == b'[' || ch == b'{' || ch == b'X' || unit.len() == 1 || unit[1] == b'(' {
                self.m_Units.push(SPatternUnit::new(unit)?);
            } else {
                for i in 0..unit.len() {
                    self.m_Units.push(SPatternUnit::new(&unit[i..i + 1])?);
                }
            }
        }
        Ok(())
    }

    fn x_make_lookup_table(&self) {
        let lookup_options = CLookupTableOptions::default();
        // Safety: the table of PHI-BLAST needs the pattern and the scores only
        unsafe {
            lookup_table_options_new(m_Program, lookup_options.as_ptr());
            (*lookup_options.get()).phi_pattern = s_strdup(&self.m_Pattern);
            lookup_table_wrap_init(null_mut(), lookup_options.get(), null(), null_mut(), self.m_ScoreBlk.get(), self.m_Lookup.as_ptr(), null(), null_mut(), null_mut());
        }
    }

    fn x_make_score_blk(&self) {
        let score_options = CBlastScoringOptions::default();
        let msg = CBlast_Message::default();
        // Safety: there is no query, for which PHI-BLAST doesn't look here
        unsafe {
            blast_scoring_options_new(m_Program, score_options.as_ptr());
            let query_info = CBlastQueryInfo::new(blast_query_info_new(m_Program, 1));
            blast_setup_score_blk_init(null_mut(), query_info.get(), score_options.get(), m_Program, self.m_ScoreBlk.as_ptr(), 1.0, msg.as_ptr(), Some(blast_find_matrix_path));
        }
    }

    /// `Run(CRef<CLocalDbAdapter>)`: search in a database or in sequences
    pub fn run(&self, db: &CLocalDbAdapter) -> Result<TSeedTopResults, CException> {
        catch_thrown(|| self.x_run(db))?
    }

    fn x_run(&self, db: &CLocalDbAdapter) -> Result<TSeedTopResults, CException> {
        let mut retv = vec![];
        unsafe {
            let mut offset_pairs = vec![core::mem::zeroed::<BlastOffsetPair>(); get_offset_array_size(self.m_Lookup.get()) as usize];
            let mut seq_arg: BlastSeqSrcGetSeqArg = core::mem::zeroed();
            seq_arg.encoding = eBlastEncodingProtein;

            let seq_src = db.make_seq_src()?;
            let seq_info_src = db.make_seq_info_src()?;
            let itr = CBlastSeqSrcIterator::new(blast_seq_src_iterator_new_ex((blast_seq_src_get_num_seqs(seq_src) / 100).max(1) as u32));

            loop {
                seq_arg.oid = blast_seq_src_iterator_next(seq_src, itr.get());
                if seq_arg.oid == BLAST_SEQSRC_EOF || seq_arg.oid == BLAST_SEQSRC_ERROR {
                    break;
                }
                if blast_seq_src_get_sequence(seq_src, &mut seq_arg) < 0 {
                    continue;
                }
                let r = deref(CCoreRef::new(seq_arg.seq)).and_then(|seq| self.x_scan(seq, seq_arg.oid, &*seq_info_src, &mut offset_pairs, &mut retv));
                blast_seq_src_release_sequence(seq_src, &mut seq_arg);
                if r.is_err() {
                    blast_sequence_blk_free(seq_arg.seq);
                    r?;
                }
            }
            blast_sequence_blk_free(seq_arg.seq);
        }
        Ok(retv)
    }

    /// The part of `Run` for one sequence
    fn x_scan(&self, seq: CCoreRef<BLAST_SequenceBlk>, oid: i32, seq_info_src: &dyn super::blast_seqinfosrc::IBlastSeqInfoSrc, offset_pairs: &mut [BlastOffsetPair], retv: &mut TSeedTopResults) -> Result<(), CException> {
        let mut start_offset = 0;
        let (sid, _slen) = get_sequence_length_and_id(seq_info_src, oid)?;
        while start_offset < seq.length {
            // Safety: there are as many offset pairs as the table says
            let hit_count = unsafe { phi_blast_scan_subject(self.m_Lookup.get(), null(), seq.as_ptr(), &mut start_offset, offset_pairs.as_mut_ptr(), 0) };
            if hit_count == 0 {
                break;
            }

            let mut index = 0;
            while index < hit_count {
                let mut pos_list = vec![];
                let mut pos = vec![0; self.m_Units.len()];
                // Safety: the function for PHI-BLAST writes this member
                let hit = unsafe { offset_pairs[index as usize].phi_offsets };
                let start = hit.s_start;
                let end = hit.s_end + 1;
                self.x_get_pattern_ranges(&mut pos, 0, &seq.residues()[start as usize..], end.wrapping_sub(start), &mut pos_list);

                for it_pos in &pos_list {
                    let mut ranges: Vec<(i32, i32)> = vec![];
                    let mut r_start = start as i32;
                    let mut r_end = r_start;
                    for (uid, q) in it_pos.iter().enumerate() {
                        if self.m_Units[uid].is_x {
                            ranges.push((r_start, r_end - 1));
                            r_start = r_end + q;
                            r_end = r_start;
                        } else {
                            r_end += q;
                        }
                    }
                    ranges.push((r_start, r_end - 1));

                    // CSeq_loc(id, ranges)
                    let id = deref(sid.as_ref())?;
                    let mut ivals: Vec<_> = ranges.iter().map(|r| CSeq_interval::new(id, r.0 as TSeqPos, r.1 as TSeqPos, eNa_strand_unknown)).collect();
                    retv.push(if ivals.len() == 1 { CSeq_loc::e_Int(ivals.remove(0)) } else { CSeq_loc::e_Packed_int(CPacked_seqint(ivals)) });
                }
                // skip the next pos_list.size()-1 hits, which are the same place
                index = index.wrapping_add(pos_list.len() as i32 - 1).wrapping_add(1);
            }
        }
        Ok(())
    }

    /// `Run(CBioseq_Handle&)`: search in one sequence
    pub fn run_bioseq(&self, bhl: &CBioseq_Handle) -> Result<TSeedTopResults, CException> {
        let sl = CSeq_loc::e_Whole(bhl.get_access_seq_id_handle()?);
        let subjects = vec![SSeqLoc::new(Arc::new(sl), bhl.get_scope().clone())];
        let qf = Arc::new(CObjMgr_QueryFactory::new(&subjects)?);
        let opt_handle = Arc::new(CBlastOptionsFactory::create(eBlastp, EAPILocality::eLocal)?);
        let db = Rc::new(CLocalDbAdapter::from_subjects(Some(qf), Some(opt_handle), false)?);
        self.run(&db)
    }

    /// Finds all ways to divide `len` letters among the units from `off` on. `seq` goes on to the end of the sequence.
    fn x_get_pattern_ranges(&self, pos: &mut Vec<i32>, off: u32, seq: &[u8], len: u32, ranges: &mut Vec<Vec<i32>>) {
        let unit = &self.m_Units[off as usize];
        let test = |rep: u32| seq.get(rep as usize).is_some_and(|&residue| unit.test(NCBISTDAA_TO_AMINOACID[residue as usize] as u8));

        // sanity check
        if (len.wrapping_add(off) as usize).wrapping_add(unit.at_least) < self.m_Units.len() + 1 {
            return;
        }

        // at least test
        let mut rep: u32 = 0;
        while (rep as usize) < unit.at_least {
            if !test(rep) {
                return;
            }
            rep += 1;
        }

        // recursive call
        while (off as usize) < self.m_Units.len() - 1 {
            pos[off as usize] = rep as i32;
            self.x_get_pattern_ranges(pos, off + 1, &seq[rep as usize..], len.wrapping_sub(rep), ranges);
            rep += 1;
            if rep as usize >= unit.at_most {
                return;
            }
            if (len.wrapping_add(off).wrapping_add(1) as usize) < self.m_Units.len() + rep as usize {
                return;
            }
            if !test(rep) {
                return;
            }
        }

        // the last unit of the pattern
        if unit.at_most <= len as usize {
            return;
        }
        while rep < len {
            if !test(rep) {
                return;
            }
            rep += 1;
        }
        pos[off as usize] = rep as i32;
        ranges.push(pos.clone());
    }
}
