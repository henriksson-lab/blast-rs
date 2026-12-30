//! objtools/readers/seqid_validate: checks of the ids in a definition line.
//!
//! Left out: `CSeqIdValidate`, which BLAST doesn't use.
use super::fasta::CFastaReader;
use crate::corelib::ncbidiag::{EDiagSev, eDiag_Error, eDiag_Warning};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::seqloc::CSeq_id;
use crate::objects::*;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EErrCode {
    eUnexpectedNucResidues,
    eUnexpectedAminoAcids,
    eIDTooLong,
    eBadLocalID,
}
use EErrCode::*;

/// `FReportError(severity, lineNum, idString, errCode, msg)`
pub type FReportError<'a> = &'a dyn Fn(EDiagSev, i32, &string, EErrCode, &[u8]) -> Result<(), CException>;

pub struct CFastaIdValidate {
    kWarnNumNucCharsAtEnd: usize,
    kErrNumNucCharsAtEnd: usize,
    kWarnNumAminoAcidCharsAtEnd: usize,
    pub kMaxLocalIDLength: usize,
    pub kMaxGeneralTagLength: usize,
    pub kMaxAccessionLength: usize,
    m_Flags: i64,
}

fn s_get_id_length_error_string(length: usize, id_type: &str, max_allowed_length: usize, line_num: i32) -> String {
    format!(
        "Near line {line_num}, the {id_type} is too long.  Its length is {length} but the maximum allowed {id_type} length is {max_allowed_length}.  Please find and correct all {id_type}s that are too long."
    )
}

fn s_is_possible_nuc(c: u8) -> bool {
    matches!(c, b'N' | b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')
}

impl CFastaIdValidate {
    pub fn new(flags: i64) -> Self {
        CFastaIdValidate {
            kWarnNumNucCharsAtEnd: 20,
            kErrNumNucCharsAtEnd: 25,
            kWarnNumAminoAcidCharsAtEnd: 50,
            kMaxLocalIDLength: CSeq_id::kMaxLocalIDLength,
            kMaxGeneralTagLength: CSeq_id::kMaxGeneralTagLength,
            kMaxAccessionLength: CSeq_id::kMaxAccessionLength,
            m_Flags: flags,
        }
    }

    /// `operator()`
    pub fn call(&self, ids: &[CSeq_id], line_num: i32, f_report_error: FReportError) -> Result<(), CException> {
        let Some(back) = ids.last() else {
            return Ok(());
        };
        if self.m_Flags & CFastaReader::fAssumeProt == 0 {
            self.check_for_excessive_nuc_data(back, line_num, f_report_error)?;
        }
        if self.m_Flags & CFastaReader::fAssumeNuc == 0 {
            self.check_for_excessive_prot_data(back, line_num, f_report_error)?;
        }
        for id in ids {
            if matches!(id, CSeq_id::e_Local(_)) && !self.is_valid_local_id(id) {
                let msg = crate::STR!("'", id.get_seq_id_string(false), "' is not a valid local ID");
                f_report_error(eDiag_Error, line_num, &id.get_seq_id_string(false), eBadLocalID, &msg)?;
            }
            self.check_id_length(id, line_num, f_report_error)?;
        }
        Ok(())
    }

    fn check_id_length(&self, id: &CSeq_id, line_num: i32, f_report_error: FReportError) -> Result<(), CException> {
        let (length, id_type, max) = match id {
            CSeq_id::e_Local(CObject_id::e_Str(s)) => (s.len(), "local id", self.kMaxLocalIDLength),
            CSeq_id::e_General(CDbtag { tag: CObject_id::e_Str(s), .. }) => (s.len(), "general id string", self.kMaxGeneralTagLength),
            CSeq_id::e_Local(_) | CSeq_id::e_General(_) => return Ok(()),
            _ => match id.get_textseq_id().and_then(|t| t.accession.as_ref()) {
                Some(accession) => (accession.len(), "accession", self.kMaxAccessionLength),
                None => return Ok(()),
            },
        };
        if length > max {
            f_report_error(eDiag_Error, line_num, &id.get_seq_id_string(false), eIDTooLong, s_get_id_length_error_string(length, id_type, max, line_num).as_bytes())?;
        }
        Ok(())
    }

    fn is_valid_local_id(&self, id: &CSeq_id) -> bool {
        match id {
            CSeq_id::e_Local(CObject_id::e_Id(_)) => true,
            CSeq_id::e_Local(CObject_id::e_Str(s)) => self.is_valid_local_string(s),
            _ => false,
        }
    }

    fn is_valid_local_string(&self, id_string: &[u8]) -> bool {
        let check_string = if self.m_Flags & CFastaReader::fQuickIDCheck != 0 { &id_string[..id_string.len().min(1)] } else { id_string };
        CSeq_id::check_local_id(check_string) & CSeq_id::fInvalidChar == 0
    }

    fn check_for_excessive_nuc_data(&self, id: &CSeq_id, line_num: i32, f_report_error: FReportError) -> Result<(), CException> {
        let id_string: string = id.get_seq_id_string(false);
        if id_string.len() > self.kWarnNumNucCharsAtEnd {
            let num_nuc_chars = id_string.iter().rev().take_while(|&&c| s_is_possible_nuc(c)).count();
            if num_nuc_chars > self.kWarnNumNucCharsAtEnd {
                let err_message = format!(
                    "Fasta Reader: sequence id ends with {num_nuc_chars} valid nucleotide characters.  Was the sequence accidentally placed in the definition line?"
                );
                let severity = if num_nuc_chars > self.kErrNumNucCharsAtEnd { eDiag_Error } else { eDiag_Warning };
                f_report_error(severity, line_num, &id_string, eUnexpectedNucResidues, err_message.as_bytes())?;
            }
        }
        Ok(())
    }

    fn check_for_excessive_prot_data(&self, id: &CSeq_id, line_num: i32, f_report_error: FReportError) -> Result<(), CException> {
        let id_string: string = id.get_seq_id_string(false);
        if id_string.len() > self.kWarnNumAminoAcidCharsAtEnd {
            let num_aa_chars = id_string.iter().rev().take_while(|c| c.is_ascii_alphabetic()).count();
            if num_aa_chars > self.kWarnNumAminoAcidCharsAtEnd {
                let err_message = format!(
                    "Fasta Reader: sequence id ends with {num_aa_chars} valid amino-acid characters.  Was the sequence accidentally placed in the definition line?"
                );
                f_report_error(eDiag_Warning, line_num, &id_string, eUnexpectedAminoAcids, err_message.as_bytes())?;
            }
        }
        Ok(())
    }
}
