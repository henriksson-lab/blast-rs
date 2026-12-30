//! algo/winmask/seq_masker_ostat_factory: makes the writer for a format of unit counts
use super::seq_masker_istat::atoi;
use super::seq_masker_ostat::CSeqMaskerOstat;
use super::seq_masker_ostat_ascii::CSeqMaskerOstatAscii;
use super::seq_masker_ostat_bin::CSeqMaskerOstatBin;
use super::seq_masker_ostat_opt_ascii::CSeqMaskerOstatOptAscii;
use super::seq_masker_ostat_opt_bin::CSeqMaskerOstatOptBin;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;

pub struct CSeqMaskerOstatFactoryException;
impl CSeqMaskerOstatFactoryException {
    /// unknown file format name
    pub const eBadName: i32 = 0;
    /// failed to create an object
    pub const eCreateFail: i32 = 1;
}

/// The `catch` blocks of `create()`. Nothing in these throws a standard exception here.
fn s_rethrow(e: CException) -> CException {
    e.rethrow(
        file!(),
        line!(),
        "CSeqMaskerOstatFactoryException",
        CSeqMaskerOstatFactoryException::eCreateFail,
        "creation failure",
        "could not create a unit counts container".into(),
    )
}

pub struct CSeqMaskerOstatFactory;

impl CSeqMaskerOstatFactory {
    /// Create a unit counts container that writes to a stream. `metadata` is empty by default in the original.
    pub fn create_stream(ustat_type: &string, os: CNcbiOstream, use_ba: bool, metadata: &string) -> Result<Box<dyn CSeqMaskerOstat>, CException> {
        let r#try = || -> Result<Box<dyn CSeqMaskerOstat>, CException> {
            if ustat_type.starts_with(b"ascii") {
                Ok(Box::new(CSeqMaskerOstatAscii::new_stream(os, metadata)))
            } else if ustat_type.starts_with(b"binary") {
                Ok(Box::new(CSeqMaskerOstatBin::new_stream(os, metadata)))
            } else if ustat_type.starts_with(b"oascii") {
                let size = atoi(&ustat_type[6..]) as u32;
                Ok(Box::new(CSeqMaskerOstatOptAscii::new_stream(os, size as u16, metadata)))
            } else if ustat_type.starts_with(b"obinary") {
                let size = atoi(&ustat_type[7..]) as u32;
                Ok(Box::new(CSeqMaskerOstatOptBin::new_stream(os, size as u16, use_ba, metadata)))
            } else {
                NCBI_THROW!(CSeqMaskerOstatFactoryException, eBadName = "bad name", "unkown unit counts format")
            }
        };
        r#try().map_err(s_rethrow)
    }

    /// Create a unit counts container that writes to a file. `metadata` is empty by default in the original.
    pub fn create(ustat_type: &string, name: &string, use_ba: bool, metadata: &string) -> Result<Box<dyn CSeqMaskerOstat>, CException> {
        let r#try = || -> Result<Box<dyn CSeqMaskerOstat>, CException> {
            if ustat_type.starts_with(b"ascii") {
                Ok(Box::new(CSeqMaskerOstatAscii::new(name, metadata)))
            } else if ustat_type.starts_with(b"binary") {
                Ok(Box::new(CSeqMaskerOstatBin::new(name, metadata)))
            } else if ustat_type.starts_with(b"oascii") {
                let size = atoi(&ustat_type[6..]) as u32;
                Ok(Box::new(CSeqMaskerOstatOptAscii::new(name, size as u16, metadata)))
            } else if ustat_type.starts_with(b"obinary") {
                let size = atoi(&ustat_type[7..]) as u32;
                Ok(Box::new(CSeqMaskerOstatOptBin::new(name, size as u16, use_ba, metadata)))
            } else {
                NCBI_THROW!(CSeqMaskerOstatFactoryException, eBadName = "bad name", "unkown unit counts format")
            }
        };
        r#try().map_err(s_rethrow)
    }
}
