//! app/winmasker/win_mask_sdust_masker: applies the symmetric DUST algorithm to what is left between masked intervals
//!
//! `iupacna_to_blastna` of the original is not used there.
use crate::algo::dustmask::symdust::CSymDustMasker;
use crate::algo::winmask::seq_masker::TMaskList;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;

pub struct CSDustMasker {
    /// Dust window
    window: u32,
    duster_: CSymDustMasker,
}

impl CSDustMasker {
    pub fn new(arg_window: u32, arg_level: u32, arg_linker: u32) -> Self {
        CSDustMasker { window: arg_window, duster_: CSymDustMasker::new(arg_level, arg_window, arg_linker) }
    }

    /// `operator()`: the intervals that dust finds. The iterators of the original are positions here.
    pub fn mask(&mut self, data: &CSeqVector, exclude_ranges: &TMaskList) -> Result<TMaskList, CException> {
        let window = self.window;
        let mut res = TMaskList::new();
        let mut e_it = 0;
        let e_end = exclude_ranges.len();
        let data_end = data.size();
        let mut current_it = 0u32;
        let mut end_it;

        if e_it != e_end && exclude_ranges[e_it].0 == 0 && exclude_ranges[e_it].1 + 1 > window {
            current_it = exclude_ranges[e_it].1 - window + 2;
            e_it += 1;
        }

        loop {
            let start_offset = current_it;

            while e_it != e_end && exclude_ranges[e_it].1 - exclude_ranges[e_it].0 + 1 <= window {
                e_it += 1;
            }

            end_it = if e_it == e_end { data_end } else { exclude_ranges[e_it].0 + window };
            let stop_offset = end_it;
            let result = self.duster_.mask_range(data, start_offset, stop_offset)?;
            res.extend(result);

            if e_it != e_end {
                current_it = exclude_ranges[e_it].1 - window + 2;
                e_it += 1;
            }

            if end_it == data_end {
                break;
            }
        }
        Ok(res)
    }
}
