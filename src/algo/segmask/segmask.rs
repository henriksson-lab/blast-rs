//! algo/segmask/segmask: the SEG algorithm for a protein sequence of the object manager.
use ncbi_toolkit::STR;
use crate::algo::blast::core::blast_def::BlastSeqLoc;
use crate::algo::blast::core::blast_filter::blast_seq_loc_free;
use crate::algo::blast::core::blast_seg::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use std::ptr::null_mut;

/// Defines a sequence of intervals representing filtered regions
pub type TMaskList = Vec<(TSeqPos, TSeqPos)>;

fn std_error(class: &'static str, line: u32, msg: string) -> CException {
    CException::new(file!(), line, class, 0, msg)
}

/// This class provides an interface to the SEG algorithm, which filters low complexity regions from
/// proteins. This is a thin wrapper around the C implementation.
pub struct CSegMasker {
    m_SegParameters: *mut SegParameters,
}

impl CSegMasker {
    pub fn new(window: i32, locut: f64, hicut: f64) -> Result<Self, CException> {
        unsafe {
            let params = seg_parameters_new_aa();
            if params.is_null() {
                return Err(std_error("runtime_error", line!(), b"Failed to allocate SegParameters structure".to_vec()));
            }
            (*params).window = window;
            (*params).locut = locut;
            (*params).hicut = hicut;
            Ok(CSegMasker { m_SegParameters: params })
        }
    }

    /// `operator()`: filters a protein sequence in ncbistdaa format.
    pub fn mask(&self, data: &CSeqVector) -> Result<TMaskList, CException> {
        if !data.is_protein() {
            return Err(std_error("logic_error", line!(), b"SEG can only filter protein sequences".to_vec()));
        }
        if data.get_coding() != CSeq_data_E_Choice::e_Ncbistdaa {
            return Err(std_error("logic_error", line!(), b"SEG expects protein sequences in ncbistdaa format".to_vec()));
        }

        let mut sequence = string::new();
        data.get_seq_data(0, data.size(), &mut sequence)?;
        unsafe {
            let mut seq_locs: *mut BlastSeqLoc = null_mut();
            let status = seq_buffer_seg(sequence.as_mut_ptr(), sequence.len() as i32, 0, self.m_SegParameters, &mut seq_locs);
            if status != 0 {
                blast_seq_loc_free(seq_locs);
                return Err(std_error("runtime_error", line!(), STR!("SEG internal error (check that input is protein) ", status.to_string())));
            }

            let mut retval = TMaskList::new();
            let mut itr = seq_locs;
            while !itr.is_null() {
                retval.push(((*(*itr).ssr).left as TSeqPos, (*(*itr).ssr).right as TSeqPos));
                itr = (*itr).next;
            }
            blast_seq_loc_free(seq_locs);
            Ok(retval)
        }
    }
}

impl Drop for CSegMasker {
    fn drop(&mut self) {
        unsafe { seg_parameters_free(self.m_SegParameters) }
    }
}
