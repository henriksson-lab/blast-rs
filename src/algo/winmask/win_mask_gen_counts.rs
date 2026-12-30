//! algo/winmask/win_mask_gen_counts: counts the units of a genome, and finds the score thresholds
use super::seq_masker_ostat::{CSeqMaskerOstat, double_str};
use super::seq_masker_ostat_factory::CSeqMaskerOstatFactory;
use super::seq_masker_util;
use super::win_mask_dup_table::CheckDuplicates;
use super::win_mask_util::{CIdSet, CInputBioseq_CI, consider};
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, log_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::{NStr, find_first_of};
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiOstream, ncbi_getline};
use ncbi_toolkit::corelib::{NPOS, string};
use ncbi_toolkit::objects::eNa_strand_unknown;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::{NCBI_THROW, STR};

pub struct GenCountsException;
impl GenCountsException {
    /// The genome is empty
    pub const eNullGenome: i32 = 0;
}

fn letter(c: u8) -> u32 {
    match c {
        b'a' | b'A' => 0,
        b'c' | b'C' => 1,
        b'g' | b'G' => 2,
        b't' | b'T' => 3,
        _ => 0,
    }
}

#[inline]
fn ambig(c: u8) -> bool {
    c != b'a' && c != b'A' && c != b'c' && c != b'C' && c != b'g' && c != b'G' && c != b't' && c != b'T'
}

fn reverse_complement(seq: u32, size: u8) -> u32 {
    seq_masker_util::reverse_complement(seq, size)
}

pub struct CWinMaskCountsGenerator<'a> {
    /// Input file name or list of file names
    input: string,
    ustat: Box<dyn CSeqMaskerOstat>,
    /// Memory for the counts, in bytes
    max_mem: u64,
    unit_size: u32,
    genome_size: u64,
    /// Units with lower counts are not written
    min_count: u32,
    /// Greatest count that is told apart
    max_count: u32,
    /// Counts above this are written as this
    t_high: u32,
    has_min_count: bool,
    no_extra_pass: bool,
    check_duplicates: bool,
    use_list: bool,
    /// number of different units
    total_ecodes: u32,
    /// numbers of units by count
    score_counts: Vec<u32>,
    /// percentages for the four thresholds
    th: [f64; 4],
    ids: Option<&'a dyn CIdSet>,
    exclude_ids: Option<&'a dyn CIdSet>,
    infmt: string,
}

impl<'a> CWinMaskCountsGenerator<'a> {
    /// Writes to a stream. As in the original the thresholds in percent, which are -1.0 by default, are not used here.
    #[allow(clippy::too_many_arguments)]
    pub fn new_stream(
        arg_input: &string,
        os: CNcbiOstream,
        infmt_arg: &string,
        sformat: &string,
        arg_th: &string,
        mem_avail: u32,
        arg_unit_size: u8,
        arg_genome_size: u64,
        arg_min_count: u32,
        arg_max_count: u32,
        arg_check_duplicates: bool,
        arg_use_list: bool,
        arg_ids: Option<&'a dyn CIdSet>,
        arg_exclude_ids: Option<&'a dyn CIdSet>,
        use_ba: bool,
        metadata: &string,
        _min_pct: f64,
        _extend_pct: f64,
        _thres_pct: f64,
        _max_pct: f64,
    ) -> Result<Self, CException> {
        let ustat = CSeqMaskerOstatFactory::create_stream(sformat, os, use_ba, metadata)?;
        let max_count = 500;
        let mut r = CWinMaskCountsGenerator {
            input: arg_input.clone(),
            ustat,
            max_mem: mem_avail as u64 * 1024 * 1024,
            unit_size: arg_unit_size as u32,
            genome_size: arg_genome_size,
            min_count: if arg_min_count == 0 { 1 } else { arg_min_count },
            max_count,
            t_high: arg_max_count,
            has_min_count: arg_min_count != 0,
            no_extra_pass: arg_min_count != 0 && arg_max_count != 0,
            check_duplicates: arg_check_duplicates,
            use_list: arg_use_list,
            total_ecodes: 0,
            score_counts: vec![0; max_count as usize],
            th: [0.0; 4],
            ids: arg_ids,
            exclude_ids: arg_exclude_ids,
            infmt: infmt_arg.clone(),
        };
        // Parse arg_th to set up th[].
        let mut pos = 0;
        let mut count = 0;

        while pos != NPOS && count < 4 {
            let newpos = find_first_of(arg_th, b",", pos);
            r.th[count] = atof(&arg_th[pos..newpos.min(arg_th.len())]);
            count += 1;
            pos = if newpos == NPOS { newpos } else { newpos + 1 };
        }
        Ok(r)
    }

    /// Writes to a file.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        arg_input: &string,
        output: &string,
        infmt_arg: &string,
        sformat: &string,
        arg_th: &string,
        mem_avail: u32,
        arg_unit_size: u8,
        arg_genome_size: u64,
        arg_min_count: u32,
        arg_max_count: u32,
        arg_check_duplicates: bool,
        arg_use_list: bool,
        arg_ids: Option<&'a dyn CIdSet>,
        arg_exclude_ids: Option<&'a dyn CIdSet>,
        use_ba: bool,
        metadata: &string,
        min_pct: f64,
        extend_pct: f64,
        thres_pct: f64,
        max_pct: f64,
    ) -> Result<Self, CException> {
        let ustat = CSeqMaskerOstatFactory::create(sformat, output, use_ba, metadata)?;
        let max_count = 500;
        let mut r = CWinMaskCountsGenerator {
            input: arg_input.clone(),
            ustat,
            max_mem: mem_avail as u64 * 1024 * 1024,
            unit_size: arg_unit_size as u32,
            genome_size: arg_genome_size,
            min_count: if arg_min_count == 0 { 1 } else { arg_min_count },
            max_count,
            t_high: arg_max_count,
            has_min_count: arg_min_count != 0,
            no_extra_pass: arg_min_count != 0 && arg_max_count != 0,
            check_duplicates: arg_check_duplicates,
            use_list: arg_use_list,
            total_ecodes: 0,
            score_counts: vec![0; max_count as usize],
            th: [0.0; 4],
            ids: arg_ids,
            exclude_ids: arg_exclude_ids,
            infmt: infmt_arg.clone(),
        };
        // Parse arg_th to set up th[].
        let mut pos = 0;
        let mut count = 0;

        while pos != NPOS && count < 4 {
            let newpos = find_first_of(arg_th, b",", pos);
            r.th[count] = atof(&arg_th[pos..newpos.min(arg_th.len())]);
            count += 1;
            pos = if newpos == NPOS { newpos } else { newpos + 1 };
        }

        if min_pct >= 0.0 {
            r.th[0] = min_pct;
        }
        if extend_pct >= 0.0 {
            r.th[1] = extend_pct;
        }
        if thres_pct >= 0.0 {
            r.th[2] = thres_pct;
        }
        if max_pct >= 0.0 {
            r.th[3] = max_pct;
        }
        Ok(r)
    }

    /// Compute the total length of the sequences in a file.
    fn fastalen(&self, fname: &string) -> Result<u64, CException> {
        let mut result = 0;

        let mut bs_iter = CInputBioseq_CI::new(fname, &self.infmt)?;
        while let Some(bsh) = bs_iter.current() {
            if consider(bsh, self.ids, self.exclude_ids)? {
                result += bsh.get_bioseq_length()? as u64;
            }
            bs_iter.next()?;
        }
        Ok(result)
    }

    /// `operator()`: does the actual n-mer counting
    pub fn generate(&mut self) -> Result<(), CException> {
        // Generate a list of files to process.
        let mut file_list: Vec<string> = Vec::new();

        if !self.use_list {
            NStr::split(&self.input, b",", &mut file_list, 0)?;
        } else {
            let mut line = string::new();
            let mut fl_stream = CNcbiIstream::ifstream(&self.input);

            loop {
                ncbi_getline(&mut fl_stream, &mut line, b'\n');
                if fl_stream.fail() {
                    break;
                }
                if !line.is_empty() {
                    file_list.push(line.clone());
                }
            }
        }

        // Check for duplicates, if necessary.
        if self.check_duplicates {
            CheckDuplicates(&file_list, &self.infmt, self.ids, self.exclude_ids)?;
        }

        if self.unit_size == 0 {
            if self.genome_size == 0 {
                log_post(eDiag_Error, b"computing the genome length");
                let mut total = 0u64;

                for i in &file_list {
                    total += self.fastalen(i)?;
                }

                self.genome_size = total;

                if self.genome_size == 0 {
                    NCBI_THROW!(GenCountsException, eNullGenome = "empty genome", "");
                }
            }

            self.unit_size = 15;
            while self.unit_size > 0 {
                if (self.genome_size >> (2 * self.unit_size)) >= 5 {
                    break;
                }
                self.unit_size -= 1;
            }

            self.unit_size += 1;
        }

        // Estimate the length of the prefix. The units with a prefix are counted together, as many as there is memory for.
        let mut suffix_size = self.unit_size as u8;
        let n_units = self.max_mem / 4;

        while suffix_size > 0 {
            let units_needed = 1u64 << (2 * suffix_size);
            if units_needed <= n_units {
                break;
            }
            suffix_size -= 1;
        }

        debug_assert!(suffix_size > 0, "suffix size is 0");
        let prefix_size = self.unit_size as u8 - suffix_size;
        self.ustat.set_unit_size(self.unit_size as u8)?;

        // Now process for each prefix.
        let prefix_exp = 1u32 << (2 * prefix_size);
        let mut passno = 1;
        log_post(eDiag_Error, format!("pass {passno}").as_bytes());

        for prefix in 0..prefix_exp {
            self.process(prefix, prefix_size, &file_list, self.no_extra_pass)?;
        }

        passno += 1;

        // Now put the final statistics as comments at the end of the output.
        let max_count = self.max_count as usize;
        for i in 1..max_count {
            self.score_counts[i] = self.score_counts[i].wrapping_add(self.score_counts[i - 1]);
        }

        let mut offset = self.total_ecodes.wrapping_sub(self.score_counts[max_count - 1]);
        let mut index = [0u32; 4];
        let mut previous = 0.0f64;
        let mut current;

        if self.no_extra_pass {
            self.ustat.set_comment(&format!(" {} ecodes", self.total_ecodes).into());
        }

        self.ustat.set_max_count(self.max_count);

        for i in 1..=max_count {
            current = 100.0 * (self.score_counts[i - 1].wrapping_add(offset) as f64 / self.total_ecodes as f64);

            if self.no_extra_pass {
                let s = STR!(" ", i.to_string(), "\t", self.score_counts[i - 1].wrapping_add(offset).to_string(), "\t", double_str(current));
                self.ustat.set_comment(&s);
                self.ustat.set_count(i as u32, current);
            }

            for j in 0..4 {
                if previous < self.th[j] && current >= self.th[j] {
                    index[j] = i as u32;
                }
            }

            previous = current;
        }

        // If min_count or t_high must be deduced do it and reprocess.
        if !self.no_extra_pass {
            self.total_ecodes = 0;

            if !self.has_min_count {
                self.min_count = index[0];
            }

            if self.t_high == 0 {
                self.t_high = index[3];
            }

            if self.min_count == 0 {
                self.min_count = 1;
            }

            for i in 0..max_count {
                self.score_counts[i] = 0;
            }

            log_post(eDiag_Error, format!("pass {passno}").as_bytes());

            for prefix in 0..prefix_exp {
                self.process(prefix, prefix_size, &file_list, true)?;
            }

            for i in 1..max_count {
                self.score_counts[i] = self.score_counts[i].wrapping_add(self.score_counts[i - 1]);
            }

            offset = self.total_ecodes.wrapping_sub(self.score_counts[max_count - 1]);

            self.ustat.set_comment(&format!(" {} ecodes", self.total_ecodes).into());

            for i in 1..=max_count {
                current = 100.0 * (self.score_counts[i - 1].wrapping_add(offset) as f64 / self.total_ecodes as f64);
                let s = STR!(" ", i.to_string(), "\t", self.score_counts[i - 1].wrapping_add(offset).to_string(), "\t", double_str(current));
                self.ustat.set_comment(&s);
                self.ustat.set_count(i as u32, current);
            }
        }

        self.ustat.set_comment(&string::new());

        for i in 0..4 {
            let s = STR!(" ", double_str(self.th[i]), "%% threshold at ", index[i].to_string());
            self.ustat.set_comment(&s);
        }

        self.ustat.set_param(b"t_low      ", index[0])?;
        self.ustat.set_param(b"t_extend   ", index[1])?;
        self.ustat.set_param(b"t_threshold", index[2])?;
        self.ustat.set_param(b"t_high     ", index[3])?;
        self.ustat.finalize()
    }

    /// Counts the units with a given prefix.
    fn process(&mut self, mut prefix: u32, prefix_size: u8, input_list: &[string], do_output: bool) -> Result<(), CException> {
        let unit_size = self.unit_size;
        let suffix_size = unit_size as u8 - prefix_size;
        let vector_size = 1u64 << (2 * suffix_size);
        let mut counts = vec![0u32; vector_size as usize];
        let mut unit_mask = (1u32.wrapping_shl(2 * unit_size)).wrapping_sub(1);
        let mut prefix_mask = (1u32.wrapping_shl(2 * prefix_size as u32)).wrapping_sub(1).wrapping_shl(2 * suffix_size as u32);
        let mut suffix_mask = (1u32.wrapping_shl(2 * suffix_size as u32)).wrapping_sub(1);

        if unit_size == 16 {
            unit_mask = 0xFFFFFFFF;
        }

        if suffix_size == 16 {
            suffix_mask = 0xFFFFFFFF;
            prefix_mask = 0;
        }

        prefix = prefix.wrapping_shl(2 * suffix_size as u32);

        for it in input_list {
            let mut bs_iter = CInputBioseq_CI::new(it, &self.infmt)?;
            while let Some(bsh) = bs_iter.current() {
                if consider(bsh, self.ids, self.exclude_ids)? {
                    let data = bsh.get_seq_vector(EVectorCoding::eCoding_Iupac, eNa_strand_unknown)?;

                    if !data.empty() {
                        let length = data.size();
                        let mut count = 0u32;
                        let mut unit = 0u32;

                        for i in 0..length {
                            let c = data.at(i)?;
                            if ambig(c) {
                                count = 0;
                                unit = 0;
                                continue;
                            } else {
                                unit = ((unit << 2) & unit_mask).wrapping_add(letter(c));

                                if count >= unit_size - 1 {
                                    let runit = reverse_complement(unit, unit_size as u8);

                                    if unit <= runit && (unit & prefix_mask) == prefix {
                                        let c = &mut counts[(unit & suffix_mask) as usize];
                                        if *c < 0xffffffff {
                                            *c += 1;
                                        }
                                    }

                                    if runit <= unit && (runit & prefix_mask) == prefix {
                                        let c = &mut counts[(runit & suffix_mask) as usize];
                                        if *c < 0xffffffff {
                                            *c += 1;
                                        }
                                    }
                                }

                                count += 1;
                            }
                        }
                    }
                }
                bs_iter.next()?;
            }
        }

        let max_count = self.max_count;
        for i in 0..vector_size {
            let u = prefix.wrapping_add(i as u32);
            let mut ru = 0;
            let n = counts[i as usize];

            if n > 0 {
                ru = reverse_complement(u, unit_size as u8);

                if u == ru {
                    self.total_ecodes = self.total_ecodes.wrapping_add(1);
                } else {
                    self.total_ecodes = self.total_ecodes.wrapping_add(2);
                }
            }

            if n >= self.min_count {
                let by = if u == ru { 1 } else { 2 };
                if n >= max_count {
                    let s = &mut self.score_counts[max_count as usize - 1];
                    *s = s.wrapping_add(by);
                } else {
                    let s = &mut self.score_counts[n as usize - 1];
                    *s = s.wrapping_add(by);
                }

                if do_output {
                    self.ustat.set_unit_count(u, if n > self.t_high { self.t_high } else { n })?;
                }
            }
        }
        Ok(())
    }
}

/// C's `atof`, for the numbers of the thresholds
fn atof(s: &[u8]) -> f64 {
    str::from_utf8(s).ok().and_then(|s| s.parse().ok()).unwrap_or(0.0)
}
