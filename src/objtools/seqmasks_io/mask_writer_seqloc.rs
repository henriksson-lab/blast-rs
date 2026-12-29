//! objtools/seqmasks_io/mask_writer_seqloc: writes masks as Seq-loc objects.
use super::mask_writer::{CMaskWriter, TMaskList};
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::string;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::serial::CSerialObject;
use crate::serial::objistrasnb::eFNP_Default;
use crate::serial::objostrasn::CObjectOStreamAsn;
use crate::serial::objostrasnb::CObjectOStreamAsnBinary;
use crate::serial::objostrxml::CObjectOStreamXml;
use crate::util::range::TSeqRange;

/// `ESerialDataFormat`, as far as it is used for masks
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ESerialDataFormat {
    eSerial_None,
    eSerial_AsnText,
    eSerial_AsnBinary,
    eSerial_Xml,
}
use ESerialDataFormat::*;

/// `os << MSerial_AsnText << object` and so on
pub(super) fn s_write_object<T: CSerialObject>(obj: &T, os: &CNcbiOstream, fmt: ESerialDataFormat) -> Result<(), CException> {
    match fmt {
        eSerial_AsnBinary => {
            let mut o = CObjectOStreamAsnBinary::new(eFNP_Default);
            o.write(obj)?;
            os.write(o.into_bytes());
        }
        eSerial_AsnText => {
            let mut o = CObjectOStreamAsn::new(eFNP_Default);
            o.write(obj)?;
            os.write(o.into_bytes());
        }
        eSerial_Xml => {
            let mut o = CObjectOStreamXml::new();
            o.write(obj)?;
            os.write(o.into_bytes());
        }
        eSerial_None => return Err(CException::new(file!(), line!(), "runtime_error", 0, "Invalid output format!".into())),
    }
    Ok(())
}

/// The Seq-loc of a list of masks: `CSeq_loc(id, ranges)`
pub(super) fn s_make_seq_loc(id: &CSeq_id, mask: &TMaskList) -> CSeq_loc {
    let masked_ranges: Vec<TSeqRange> = mask.iter().map(|&(from, to)| TSeqRange::new(from, to)).collect();
    if masked_ranges.len() == 1 {
        CSeq_loc::e_Int(CSeq_interval::new(id, masked_ranges[0].get_from(), masked_ranges[0].get_to(), eNa_strand_unknown))
    } else {
        CSeq_loc::e_Packed_int(CPacked_seqint::new(id, &masked_ranges, eNa_strand_unknown))
    }
}

pub struct CMaskWriterSeqLoc {
    os: CNcbiOstream,
    m_OutputFormat: ESerialDataFormat,
}

impl CMaskWriterSeqLoc {
    pub fn new(arg_os: CNcbiOstream, format: &string) -> Result<Self, CException> {
        let output_format = match &format[..] {
            b"seqloc_asn1_bin" => eSerial_AsnBinary,
            b"seqloc_asn1_text" => eSerial_AsnText,
            b"seqloc_xml" => eSerial_Xml,
            _ => return Err(CException::new(file!(), line!(), "runtime_error", 0, STR!("Invalid output format: ", format))),
        };
        Ok(CMaskWriterSeqLoc { os: arg_os, m_OutputFormat: output_format })
    }
}

impl CMaskWriter for CMaskWriterSeqLoc {
    fn print(&mut self, bsh: &CBioseq_Handle, mask: &TMaskList, _parsed_id: bool) -> Result<(), CException> {
        if mask.is_empty() {
            return Ok(());
        }

        let seqloc = s_make_seq_loc(&bsh.get_access_seq_id_handle()?, mask);
        s_write_object(&seqloc, &self.os, self.m_OutputFormat)
    }
}
