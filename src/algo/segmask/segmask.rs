//! algo/segmask/segmask: the SEG algorithm for a protein sequence of the object manager.
use crate::algo::blast::core::blast_seg::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;

/// Defines a sequence of intervals representing filtered regions
pub type TMaskList = Vec<(TSeqPos, TSeqPos)>;

fn std_error(class: &'static str, line: u32, msg: string) -> CException {
    CException::new(file!(), line, class, 0, msg)
}

/// This class provides an interface to the SEG algorithm, which filters low complexity regions from
/// proteins. This is a thin wrapper around the C implementation.
pub struct CSegMasker {
    m_SegParameters: SegParameters,
}

impl CSegMasker {
    pub fn new(window: i32, locut: f64, hicut: f64) -> Result<Self, CException> {
        Ok(CSegMasker { m_SegParameters: SegParameters { window, locut, hicut, ..seg_parameters_new_aa() } })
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
        let seq_locs = seq_buffer_seg(&sequence, 0, &mut self.m_SegParameters.clone());
        Ok(seq_locs.iter().map(|range| (range.left as TSeqPos, range.right as TSeqPos)).collect())
    }
}
