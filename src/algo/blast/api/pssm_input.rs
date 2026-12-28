//! algo/blast/api/pssm_input: interfaces for the input of the PSSM engine.
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_psi::*;
use crate::corelib::ncbiexpt::CException;
use crate::objects::seq::CBioseq;
use crate::util::math::matrix::CNcbiMatrix;
use core::ffi::{CStr, c_char};
use core::ptr::null;

/// Base class for the interfaces of the input
pub trait IPssmInput_Base {
    /// Get the query sequence used as master for the multiple sequence alignment in ncbistdaa encoding.
    fn get_query(&self) -> &[u8];

    /// Get the query's length
    fn get_query_length(&self) -> u32 {
        self.get_query().len() as u32
    }

    /// Obtain the name of the underlying matrix to use when building the PSSM
    fn get_matrix_name(&self) -> &CStr {
        BLAST_DEFAULT_MATRIX
    }

    /// Obtain the gap existence value to use when building the PSSM
    fn get_gap_existence(&self) -> i32 {
        BLAST_GAP_OPEN_PROT
    }

    /// Obtain the gap extension value to use when building the PSSM
    fn get_gap_extension(&self) -> i32 {
        BLAST_GAP_EXTN_PROT
    }

    /// Get a Bioseq object for the query, to be put in the PSSM
    fn get_query_for_pssm(&self) -> Option<&CBioseq> {
        None
    }
}

/// Abstract base class to encapsulate the source(s) and pre-processing of PSSM input data as well as
/// options to the PSI-BLAST PSSM engine.
pub trait IPssmInputData: IPssmInput_Base {
    /// Algorithm to produce multiple sequence alignment data structure should be implemented in this method.
    /// This will be invoked by the CPssmEngine object before calling the other methods.
    fn process(&mut self) -> Result<(), CException>;

    /// Obtain the multiple sequence alignment structure
    fn get_data(&self) -> *const PSIMsa;

    /// Obtain the options for the PSSM engine
    fn get_options(&self) -> *const PSIBlastOptions;

    /// Obtain the diagnostics data that is requested from the PSSM engine. Its results will be populated
    /// in the PssmWithParameters ASN.1 object
    fn get_diagnostics_request(&self) -> *const PSIDiagnosticsRequest {
        null() // default is not requesting any diagnostics
    }
}

/// Interface to retrieve the PSSM's frequency ratios
pub trait IPssmInputFreqRatios: IPssmInput_Base {
    fn process(&mut self) -> Result<(), CException>;

    /// Obtain a matrix of frequency ratios with this->GetQueryLength() columns and BLASTAA_SIZE rows
    fn get_data(&self) -> &CNcbiMatrix<f64>;

    fn get_impala_scale_factor(&self) -> f64 {
        kPSSM_NoImpalaScaling
    }
}

/// The name as a C string; null for none
pub(super) fn s_c_str(name: Option<&CStr>) -> *const c_char {
    name.map_or(null(), CStr::as_ptr)
}
