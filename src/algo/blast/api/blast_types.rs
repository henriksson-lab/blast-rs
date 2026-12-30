//! algo/blast/api/blast_types: programs, messages of a search, and other basic types.
//!
//! The functions this header declares are in `blast_aux.rs`, as in the original.
use ncbi_toolkit::STR;
use crate::algo::blast::core::blast_def::BlastSeqLoc;
use crate::algo::blast::core::blast_filter::blast_seq_loc_free;
use crate::algo::blast::core::blast_message::{EBlastSeverity, eBlastSevError, eBlastSevFatal, eBlastSevInfo, eBlastSevWarning};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seqalign::CSeq_align_set;
use std::ops::{Deref, DerefMut};
use std::sync::Arc;

/// This enumeration is to evolve into a task/program specific list that
/// specifies sets of default parameters to easily conduct searches using BLAST.
pub type EProgram = u32;
/// Not yet set.
pub const eBlastNotSet: EProgram = 0;
/// Nucl-Nucl (traditional blastn)
pub const eBlastn: EProgram = 1;
/// Protein-Protein
pub const eBlastp: EProgram = 2;
/// Translated nucl-Protein
pub const eBlastx: EProgram = 3;
/// Protein-Translated nucl
pub const eTblastn: EProgram = 4;
/// Translated nucl-Translated nucl
pub const eTblastx: EProgram = 5;
/// protein-pssm (reverse-position-specific BLAST)
pub const eRPSBlast: EProgram = 6;
/// nucleotide-pssm (RPS blast with translated query)
pub const eRPSTblastn: EProgram = 7;
/// Nucl-Nucl (traditional megablast)
pub const eMegablast: EProgram = 8;
/// Nucl-Nucl using discontiguous megablast
pub const eDiscMegablast: EProgram = 9;
/// PSI Blast
pub const ePSIBlast: EProgram = 10;
/// PSI Tblastn
pub const ePSITblastn: EProgram = 11;
/// Protein PHI BLAST
pub const ePHIBlastp: EProgram = 12;
/// Nucleotide PHI BLAST
pub const ePHIBlastn: EProgram = 13;
/// Delta Blast
pub const eDeltaBlast: EProgram = 14;
/// Vector screening
pub const eVecScreen: EProgram = 15;
/// Jumper alignment for mapping
pub const eMapper: EProgram = 16;
/// KMER screening and BLASTP
pub const eKBlastp: EProgram = 17;
/// Undefined program
pub const eBlastProgramMax: EProgram = 18;

/// Error or Warning Message from search.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CSearchMessage {
    m_Severity: EBlastSeverity,
    m_ErrorId: i32,
    m_Message: string,
}

impl CSearchMessage {
    pub fn new(severity: EBlastSeverity, error_id: i32, message: string) -> Self {
        CSearchMessage { m_Severity: severity, m_ErrorId: error_id, m_Message: message }
    }

    pub fn get_severity(&self) -> EBlastSeverity {
        self.m_Severity
    }

    pub fn set_severity(&mut self, sev: EBlastSeverity) {
        self.m_Severity = sev;
    }

    pub fn get_severity_string(&self) -> &'static str {
        Self::get_severity_string_of(self.m_Severity)
    }

    /// `GetSeverityString(severity)`
    pub fn get_severity_string_of(severity: EBlastSeverity) -> &'static str {
        match severity {
            eBlastSevInfo => "Informational Message",
            eBlastSevWarning => "Warning",
            eBlastSevError => "Error",
            eBlastSevFatal => "Fatal Error",
            _ => "Message",
        }
    }

    pub fn get_error_id(&self) -> i32 {
        self.m_ErrorId
    }

    pub fn set_message(&mut self) -> &mut string {
        &mut self.m_Message
    }

    /// The original's default is `with_severity` = true.
    pub fn get_message(&self, with_severity: bool) -> string {
        if with_severity {
            return STR!(self.get_severity_string(), ": ", self.m_Message);
        }
        self.m_Message.clone()
    }

    /// `operator<`, which is no strict order: a < b and b < a can both hold.
    pub fn less(&self, rhs: &CSearchMessage) -> bool {
        self.m_ErrorId < rhs.m_ErrorId || self.m_Severity < rhs.m_Severity || self.m_Message < rhs.m_Message
    }
}

/// Class for the messages for an individual query sequence.
#[derive(Debug, Clone, Default)]
pub struct TQueryMessages {
    pub(super) base: Vec<Arc<CSearchMessage>>,
    /// The query identifier
    pub(super) m_IdString: string,
}

impl Deref for TQueryMessages {
    type Target = Vec<Arc<CSearchMessage>>;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}
impl DerefMut for TQueryMessages {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}

/// typedef for the messages for an entire BLAST search, which could be
/// comprised of multiple query sequences
#[derive(Debug, Clone, Default)]
pub struct TSearchMessages(pub Vec<TQueryMessages>);

impl Deref for TSearchMessages {
    type Target = Vec<TQueryMessages>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for TSearchMessages {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

/// Specifies the style of Seq-aligns that should be built from the
/// internal BLAST data structures
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EResultType {
    /// Seq-aligns in the style of a database search
    eDatabaseSearch,
    /// Seq-aligns in the BLAST 2 Sequence style (one alignment per query-subject pair)
    eSequenceComparison,
}
pub use EResultType::*;

/// Vector of Seq-align-sets
/// Elements are missing where a query could not be searched.
pub type TSeqAlignVector = Vec<Option<Arc<CSeq_align_set>>>;

/// Wrapper for BlastSeqLoc structure.
pub struct CBlastSeqLocWrap {
    locs_: *mut BlastSeqLoc,
}

unsafe impl Send for CBlastSeqLocWrap {}
unsafe impl Sync for CBlastSeqLocWrap {}

impl CBlastSeqLocWrap {
    /// Takes ownership of `locs`.
    pub unsafe fn new(locs: *mut BlastSeqLoc) -> Self {
        CBlastSeqLocWrap { locs_: locs }
    }

    pub fn get_locs(&self) -> *mut BlastSeqLoc {
        self.locs_
    }
}

impl Drop for CBlastSeqLocWrap {
    fn drop(&mut self) {
        unsafe { blast_seq_loc_free(self.locs_) };
    }
}
