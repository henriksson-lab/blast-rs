//! algo/winmask/win_mask_dup_table: looks for sequences that are in the input twice
use super::win_mask_util::{CIdSet, CInputBioseq_CI, consider};
use ncbi_toolkit::STR;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, log_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seqloc::seq_id::eDefault;
use ncbi_toolkit::objects::{TSeqPos, eNa_strand_unknown};
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use ncbi_toolkit::objmgr::util::sequence::get_id_best;
use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

/// length of a sample segment
const SAMPLE_LENGTH: u32 = 100;
/// distance between samples
const SAMPLE_SKIP: u32 = 10000;
/// only sequences at least this long are checked
const MIN_SEQ_LENGTH: u32 = 50000;
/// maximum error of the offset of a match
const MAX_OFFSET_ERROR: u32 = 5;
/// lowest number of matches in a row that is reported
const MIN_MATCH_COUNT: u32 = 4;

/// Where a sample is: number of the sequence and offset in it
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct sample_loc {
    seqnum: usize,
    offset: u32,
}

/// Sample segments of the sequences so far. The class `sample` of the original is the list of locations here.
#[derive(Default)]
struct dup_lookup_table {
    /// Ids of the sequences
    seq_id_list: Vec<string>,
    /// Locations of each sample
    sample_set: BTreeMap<string, Vec<sample_loc>>,
}

impl dup_lookup_table {
    /// Add samples from the given sequence.
    fn add_seq_info(&mut self, seq_id: &string, seq_data: &CSeqVector) -> Result<(), CException> {
        // The samples are at the same distance in all sequences together.
        static NEXT_OFFSET: AtomicU32 = AtomicU32::new(0);
        let mut next_offset = NEXT_OFFSET.load(Relaxed);
        self.seq_id_list.push(seq_id.clone());
        let data_len = seq_data.size();
        let mut sample = string::new();

        while next_offset < data_len.wrapping_sub(SAMPLE_LENGTH) {
            sample.clear();
            seq_data.get_seq_data(next_offset, next_offset + SAMPLE_LENGTH, &mut sample)?;
            let loc = sample_loc { seqnum: self.seq_id_list.len() - 1, offset: next_offset };
            self.add_loc(&sample, loc);
            next_offset += SAMPLE_SKIP;
        }

        next_offset = if next_offset <= data_len { 0 } else { next_offset - data_len };
        NEXT_OFFSET.store(next_offset, Relaxed);
        Ok(())
    }

    /// Get the sequence id by number.
    fn seqid(&self, seqnum: u32) -> string {
        self.seq_id_list[seqnum as usize].clone()
    }

    /// `operator[]`: the locations of a sample
    fn get(&self, index: &string) -> Option<&Vec<sample_loc>> {
        self.sample_set.get(index)
    }

    fn add_loc(&mut self, sample: &string, loc: sample_loc) {
        self.sample_set.entry(sample.clone()).or_default().push(loc);
    }
}

/// A run of matches
#[derive(Clone)]
struct result {
    /// Number of matches
    count: u32,
    /// Where the next one is expected in the query (the earlier sequence)
    loc: sample_loc,
    /// Offset of the last one in the subject
    s_offset: usize,
}

/// Follows the matches of a sequence. The table is shared with `CheckDuplicates()`, which adds to it.
struct tracker<'a> {
    table: &'a RefCell<dup_lookup_table>,
    /// Sequence id of the subject
    subject_id: string,
    main_list: Vec<result>,
    aux_list: Vec<result>,
}

impl<'a> tracker<'a> {
    fn new(the_table: &'a RefCell<dup_lookup_table>, the_subject_id: &string) -> Self {
        tracker { table: the_table, subject_id: the_subject_id.clone(), main_list: vec![], aux_list: vec![] }
    }

    fn report_match(&self, queryseq: u32, match_count: u32, s_off: usize, q_off: usize) {
        let query_id = self.table.borrow().seqid(queryseq);
        let len = match_count.wrapping_mul(SAMPLE_SKIP) as usize;
        let skip = SAMPLE_SKIP as usize;

        log_post(
            eDiag_Warning,
            &STR!(
                "Possible duplication of sequences:\nsubject: ",
                self.subject_id,
                " and query: ",
                query_id,
                "\nat intervals\nsubject: ",
                s_off.wrapping_sub(len).to_string(),
                " --- ",
                s_off.wrapping_sub(skip).to_string(),
                "\nquery  : ",
                q_off.wrapping_sub(len).to_string(),
                " --- ",
                q_off.wrapping_sub(skip).to_string(),
                "\n"
            ),
        );
    }

    /// `operator()`: a sample was found at `subject_offset` that is at the locations `locs` in the table.
    fn matches(&mut self, _index: &string, _seqnum: u32, subject_offset: usize, locs: &[sample_loc]) {
        const SKIP: usize = SAMPLE_SKIP as usize;
        const ERROR: usize = MAX_OFFSET_ERROR as usize;
        let mut riter = 0;
        let rend = self.main_list.len();
        let mut iter = 0;
        let end = locs.len();
        let do_swap = iter != end;
        let next_loc = |l: &sample_loc| sample_loc { seqnum: l.seqnum, offset: l.offset.wrapping_add(SAMPLE_SKIP) };

        loop {
            if riter == rend {
                if iter == end {
                    break;
                } else {
                    // No more results, so the rest of the locations are new.
                    self.aux_list.push(result { loc: next_loc(&locs[iter]), s_offset: subject_offset, count: 1 });
                    iter += 1;
                }
            } else if iter == end {
                let r = &self.main_list[riter];
                if r.s_offset + SKIP + ERROR < subject_offset {
                    if r.count >= MIN_MATCH_COUNT {
                        self.report_match(r.loc.seqnum as u32, r.count, r.s_offset + SKIP, r.loc.offset as usize);
                    }
                } else {
                    self.aux_list.push(r.clone());
                }
                riter += 1;
            } else {
                match locs[iter].cmp(&self.main_list[riter].loc) {
                    Ordering::Less => {
                        self.aux_list.push(result { loc: next_loc(&locs[iter]), s_offset: subject_offset, count: 1 });
                        iter += 1;
                    }
                    Ordering::Greater => {
                        let r = &self.main_list[riter];
                        if r.s_offset + SKIP + ERROR < subject_offset {
                            if r.count >= MIN_MATCH_COUNT {
                                self.report_match(r.loc.seqnum as u32, r.count, r.s_offset + SKIP, r.loc.offset as usize);
                            }
                        } else {
                            self.aux_list.push(r.clone());
                        }
                        riter += 1;
                    }
                    Ordering::Equal => {
                        let mut count = 1;

                        while riter != rend && self.main_list[riter].loc == locs[iter] {
                            let r = &self.main_list[riter];
                            if subject_offset < r.s_offset + SKIP - ERROR {
                                self.aux_list.push(r.clone());
                            } else if subject_offset > r.s_offset + SKIP + ERROR {
                                if r.count >= MIN_MATCH_COUNT {
                                    self.report_match(r.loc.seqnum as u32, r.count, r.s_offset + SKIP, r.loc.offset as usize);
                                }
                            } else {
                                count = r.count + 1;
                            }
                            riter += 1;
                        }

                        self.aux_list.push(result { loc: next_loc(&locs[iter]), s_offset: subject_offset, count });
                        iter += 1;
                    }
                }
            }
        }

        if do_swap {
            self.main_list.clear();
            std::mem::swap(&mut self.main_list, &mut self.aux_list);
        }
    }
}

impl Drop for tracker<'_> {
    fn drop(&mut self) {
        for riter in &self.main_list {
            if riter.count >= MIN_MATCH_COUNT {
                self.report_match(riter.loc.seqnum as u32, riter.count, riter.s_offset + SAMPLE_SKIP as usize, riter.loc.offset as usize);
            }
        }
    }
}

/// Check for possibly duplicate sequences in the input, and warn about them.
pub fn CheckDuplicates(input: &[string], infmt: &string, ids: Option<&dyn CIdSet>, exclude_ids: Option<&dyn CIdSet>) -> Result<(), CException> {
    let table = RefCell::new(dup_lookup_table::default());

    for i in input {
        let mut seqnum = 0u32;

        let mut bs_iter = CInputBioseq_CI::new(i, infmt)?;
        while let Some(bsh) = bs_iter.current() {
            if consider(bsh, ids, exclude_ids)? {
                let mut data_len = bsh.get_bioseq_length()?;

                if data_len >= MIN_SEQ_LENGTH {
                    let mut id = string::new();
                    deref(get_id_best(bsh))?.get_label(&mut id, eDefault, 0);
                    data_len -= SAMPLE_SKIP;
                    let mut track = tracker::new(&table, &id);

                    let mut index = string::new();
                    let data = bsh.get_seq_vector(EVectorCoding::eCoding_Iupac, eNa_strand_unknown)?;

                    for i in 0..data_len as TSeqPos {
                        index.clear();
                        data.get_seq_data(i, i + SAMPLE_LENGTH, &mut index)?;
                        let sample = table.borrow().get(&index).cloned();

                        if let Some(sample) = sample {
                            track.matches(&index, seqnum, i as usize, &sample);
                        }
                    }

                    table.borrow_mut().add_seq_info(&id, &data)?;
                    seqnum += 1;
                }
            }
            bs_iter.next()?;
        }
    }
    Ok(())
}
