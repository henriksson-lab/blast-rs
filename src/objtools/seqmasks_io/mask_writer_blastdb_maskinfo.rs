//! objtools/seqmasks_io/mask_writer_blastdb_maskinfo: writes masks as the Blast-db-mask-info objects that makeblastdb reads.
use super::mask_writer::{CMaskWriter, TMaskList};
use super::mask_writer_int::CMaskWriterInt;
use super::mask_writer_seqloc::{ESerialDataFormat, ESerialDataFormat::*, s_make_seq_loc, s_write_object};
use crate::STR;
use crate::corelib::ncbiargs::CArgs;
use crate::corelib::ncbidiag::{eDiag_Fatal, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::string;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objtools::align_format::align_format_util::snprintf_double;

/// The masks are written when this is dropped.
pub struct CMaskWriterBlastDbMaskInfo {
    os: CNcbiOstream,
    /// Contains the metadata for the masks to be written
    m_BlastDbMaskInfo: CBlast_db_mask_info,
    /// Contains the actual masks
    m_ListOfMasks: Vec<CBlast_mask_list>,
    /// Output format in which to print the masking data
    m_OutputFormat: ESerialDataFormat,
}

impl CMaskWriterBlastDbMaskInfo {
    pub fn new(arg_os: CNcbiOstream, format: &string, algo_id: i32, filt_program: EBlast_filter_program, algo_options: &string) -> Result<Self, CException> {
        let blast_db_mask_info = CBlast_db_mask_info { algo_id, algo_program: filt_program, algo_options: algo_options.clone(), ..Default::default() };

        let output_format = match &format[..] {
            b"maskinfo_asn1_bin" => eSerial_AsnBinary,
            b"maskinfo_asn1_text" => eSerial_AsnText,
            b"maskinfo_xml" => eSerial_Xml,
            b"interval" => eSerial_None,
            _ => return Err(CException::new(file!(), line!(), "runtime_error", 0, STR!("Invalid output format: ", format))),
        };
        Ok(CMaskWriterBlastDbMaskInfo { os: arg_os, m_BlastDbMaskInfo: blast_db_mask_info, m_ListOfMasks: Vec::new(), m_OutputFormat: output_format })
    }

    /// Consolidate all masks into one list
    fn x_consolidate_list_of_masks(&mut self) {
        let mut consolidated_list = vec![CBlast_mask_list::default()];
        let mut i = 0;
        while i < self.m_ListOfMasks.len() {
            if self.m_ListOfMasks[i].masks.is_empty() {
                debug_assert!(self.m_ListOfMasks.len() == 1);
                std::mem::swap(&mut consolidated_list, &mut self.m_ListOfMasks);
                break;
            }
            debug_assert!(self.m_ListOfMasks[i].masks.len() == 1);
            let sl = std::mem::take(&mut self.m_ListOfMasks[i].masks[0]);
            consolidated_list.last_mut().unwrap().masks.push(sl);
            i += 1;
        }
        std::mem::swap(&mut self.m_ListOfMasks, &mut consolidated_list);
        self.m_ListOfMasks.last_mut().unwrap().more = false;
        debug_assert!(self.m_ListOfMasks.len() == 1);
    }

    pub fn print_id(&mut self, id: &CSeq_id, mask: &TMaskList) {
        if mask.is_empty() {
            return;
        }

        if self.m_OutputFormat == eSerial_None {
            CMaskWriterInt::print_masks(&self.os, mask);
            return;
        }

        let seqloc = s_make_seq_loc(id, mask);
        self.m_ListOfMasks.push(CBlast_mask_list { masks: vec![seqloc], more: true });
        debug_assert!(!self.m_ListOfMasks.last().unwrap().masks.is_empty());
    }

    pub fn print_gi(&mut self, gi: i32, mask: &TMaskList) {
        self.print_id(&CSeq_id::e_Gi(gi as TGi), mask);
    }
}

impl CMaskWriter for CMaskWriterBlastDbMaskInfo {
    fn print(&mut self, bsh: &CBioseq_Handle, mask: &TMaskList, _parsed_id: bool) -> Result<(), CException> {
        self.print_id(&bsh.get_access_seq_id_handle()?, mask);
        Ok(())
    }
}

impl Drop for CMaskWriterBlastDbMaskInfo {
    fn drop(&mut self) {
        if self.m_OutputFormat == eSerial_None {
            return;
        }

        if self.m_ListOfMasks.is_empty() {
            self.m_ListOfMasks.push(CBlast_mask_list { masks: vec![], more: false });
        }

        self.x_consolidate_list_of_masks();
        self.m_BlastDbMaskInfo.masks = std::mem::take(&mut self.m_ListOfMasks[0]);
        if let Err(e) = s_write_object(&self.m_BlastDbMaskInfo, &self.os, self.m_OutputFormat) {
            // an exception in a destructor ends the program
            err_post(eDiag_Fatal, &e.what());
        }
    }
}

/// Build the parameters of the program from its arguments: those of segmasker or dustmasker.
pub fn build_algorithm_parameters_string(args: &CArgs) -> Result<string, CException> {
    let mut os = string::new();
    if args.exist("locut") && args.exist("hicut") && args.exist("window") {
        // these are options for segmasker
        os = STR!(
            "window=",
            args.get("window")?.as_integer()?.to_string(),
            "; locut=",
            snprintf_double(c"%g", args.get("locut")?.as_double()?),
            "; hicut=",
            snprintf_double(c"%g", args.get("hicut")?.as_double()?)
        );
    } else if args.exist("level") && args.exist("linker") && args.exist("window") {
        // these are options for dustmasker
        os = STR!(
            "window=",
            args.get("window")?.as_integer()?.to_string(),
            "; level=",
            args.get("level")?.as_integer()?.to_string(),
            "; linker=",
            args.get("linker")?.as_integer()?.to_string()
        );
    }
    Ok(os)
}
