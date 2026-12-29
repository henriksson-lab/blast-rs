//! objtools/readers/fasta_reader_utils: definition lines and generated ids.
//!
//! Left out: the message listener and the user's own id check, as BLAST has neither, and with them the maximum
//! lengths as global variables; `CFastaIdHandler`, whose only task besides holding the generator is
//! `CFastaReader::fUniqueIDs`.
use super::fasta::{CFastaReader, Objtools_Rd_Fasta};
use super::reader_exception::CObjReaderParseException;
use super::seqid_validate::{CFastaIdValidate, EErrCode};
use crate::corelib::ncbidiag::{EDiagSev, eDiag_Error, eDiag_Warning, log_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::{CTempString, NStr, isspace};
use crate::corelib::string;
use crate::objects::seqloc::{CSeq_id, CSeq_id_E_Choice};
use crate::objects::{CObject_id, TSeqPos};
use crate::{NCBI_THROW2, STR};

/// `CReaderBase::EFlags`
pub mod CReaderBase {
    pub type TReaderFlags = i32;
    pub const fNumericIdsAsLocal: TReaderFlags = 1 << 0;
    pub const fAllIdsAsLocal: TReaderFlags = 1 << 1;
}

pub struct SLineTextAndLoc {
    pub m_sLineText: string,
    pub m_iLineNum: TSeqPos,
}

#[derive(Default)]
pub struct SDeflineParseInfo {
    pub fBaseFlags: CReaderBase::TReaderFlags,
    pub fFastaFlags: i64,
    /// If maxIdLength is zero, the code uses the default values
    pub maxIdLength: TSeqPos,
    pub lineNumber: u64,
}

#[derive(Default)]
pub struct SDeflineData {
    pub ids: Vec<CSeq_id>,
    pub has_range: bool,
    pub range_start: TSeqPos,
    pub range_end: TSeqPos,
    pub titles: Vec<SLineTextAndLoc>,
}

fn s_post_error(line_number: u64, err_message: &[u8], err_code: i32) -> Result<(), CException> {
    Err(CException::new(file!(), line!(), "CObjReaderParseException", err_code, err_message.to_vec())
        .code_string(CObjReaderParseException::err_code_string(err_code))
        .parse_pos(line_number))
}

fn s_post_warning(err_message: &[u8]) {
    log_post_x(Objtools_Rd_Fasta, 1, eDiag_Warning, err_message);
}

pub struct CFastaDeflineReader;

impl CFastaDeflineReader {
    pub fn parse_defline(defline: CTempString, info: &SDeflineParseInfo, data: &mut SDeflineData) -> Result<(), CException> {
        let mut range_len = 0;
        data.has_range = false;
        let len = defline.len();
        if len <= 1 || NStr::is_blank(&defline[1..]) {
            return Ok(());
        }

        if defline[0] != b'>' {
            NCBI_THROW2!(CObjReaderParseException, eFormat, "Invalid defline. First character is not '>'", 0);
        }

        // ignore spaces between '>' and the sequence ID
        let mut start = 1;
        while start < len && isspace(defline[start]) {
            start += 1;
        }

        let mut title_start;
        if info.fFastaFlags & CFastaReader::fNoParseID != 0 {
            title_start = start;
        } else {
            // This loop finds the end of the sequence ID; chars are signed in the original
            let mut pos = start;
            while pos < len && defline[pos] as i8 > b' ' as i8 {
                pos += 1;
            }

            if info.fFastaFlags & CFastaReader::fDisableParseRange == 0 {
                range_len = Self::parse_range(&defline[start..pos], &mut data.range_start, &mut data.range_end) as usize;
            }

            let id_string = &defline[start..pos - range_len];
            if NStr::is_blank(id_string) {
                NCBI_THROW2!(CObjReaderParseException, eFormat, "Unable to locate sequence id in definition line", 0);
            }

            title_start = pos;
            Self::x_process_ids(id_string, info, &mut data.ids)?;
            data.has_range = range_len > 0;
        }

        // trim leading whitespace from title (is this appropriate?)
        while title_start < len && isspace(defline[title_start]) {
            title_start += 1;
        }

        if title_start < len {
            let mut pos = title_start + 1;
            while pos < len && defline[pos] >= b' ' {
                pos += 1;
            }
            data.titles.push(SLineTextAndLoc { m_sLineText: defline[title_start..pos].to_vec(), m_iLineNum: info.lineNumber as TSeqPos });
        }
        Ok(())
    }

    pub fn parse_range(s: CTempString, start: &mut TSeqPos, end: &mut TSeqPos) -> TSeqPos {
        if s.is_empty() {
            return 0;
        }

        let mut on_start = false;
        let mut negative = false;
        let mut mult: TSeqPos = 1;
        *start = 0;
        *end = 0;
        let mut pos = s.len() - 1;
        while pos > 0 {
            let c = s[pos];
            if c.is_ascii_digit() {
                let to = if on_start { &mut *start } else { &mut *end };
                *to = to.wrapping_add(((c - b'0') as TSeqPos).wrapping_mul(mult));
                mult = mult.wrapping_mul(10);
            } else if c == b'-' && !on_start && mult > 1 {
                on_start = true;
                mult = 1;
            } else if c == b':' && on_start && mult > 1 {
                break;
            } else if c == b'c' && s[pos - 1] == b':' && on_start && mult > 1 {
                pos -= 1;
                negative = true;
                break;
            } else {
                return 0; // syntax error
            }
            pos -= 1;
        }
        if (if negative { *end > *start } else { *start > *end }) || s[pos] != b':' {
            return 0;
        }
        *start = start.wrapping_sub(1);
        *end = end.wrapping_sub(1);
        (s.len() - pos) as TSeqPos
    }

    fn x_process_ids(id_string: CTempString, info: &SDeflineParseInfo, ids: &mut Vec<CSeq_id>) -> Result<(), CException> {
        if info.fBaseFlags & CReaderBase::fAllIdsAsLocal != 0 {
            ids.push(CSeq_id::from_parts(CSeq_id_E_Choice::e_Local, id_string, b"", 0, b"")?);
            return CSeqIdCheck(ids, info);
        }

        let mut flags = CSeq_id::fParse_PartialOK | CSeq_id::fParse_AnyLocal;
        if info.fFastaFlags & CFastaReader::fParseRawID != 0 {
            flags |= CSeq_id::fParse_RawText;
        }

        let local_copy: string;
        let mut to_parse = id_string;

        if id_string.contains(&b',') && !id_string.contains(&b'|') {
            s_post_warning(
                format!(
                    "Near line {}, the sequence id string contains 'comma' symbol, which has been replaced with 'underscore' symbol. Please correct the sequence id string.",
                    info.lineNumber
                )
                .as_bytes(),
            );
            local_copy = id_string.iter().map(|&c| if c == b',' { b'_' } else { c }).collect();
            to_parse = &local_copy;
        }

        match CSeq_id::parse_ids(ids, to_parse, flags) {
            Ok(_) => ids.retain(|id| !NStr::is_blank(&id.get_seq_id_string(false))),
            Err(_) => ids.clear(),
        }

        if ids.is_empty() {
            return s_post_error(info.lineNumber, &STR!("Could not construct seq-id from '", id_string, "'"), CObjReaderParseException::eNoIDs);
        }

        // Convert anything that looks like a GI to a local id
        if info.fBaseFlags & CReaderBase::fNumericIdsAsLocal != 0 {
            for id in ids.iter_mut() {
                if let CSeq_id::e_Gi(gi) = id {
                    *id = CSeq_id::e_Local(CObject_id::e_Str(gi.to_string().into_bytes()));
                }
            }
        }

        CSeqIdCheck(ids, info)
    }
}

/// `CIdErrorReporter`
fn s_report_id_error(severity: EDiagSev, line_num: i32, _id: &string, err_code: EErrCode, msg: &[u8]) -> Result<(), CException> {
    let parse_exception_code = match err_code {
        EErrCode::eIDTooLong => CObjReaderParseException::eIDTooLong,
        EErrCode::eBadLocalID => CObjReaderParseException::eInvalidID,
        EErrCode::eUnexpectedNucResidues | EErrCode::eUnexpectedAminoAcids => CObjReaderParseException::eFormat,
    };
    if severity == eDiag_Error {
        s_post_error(line_num as u32 as u64, msg, parse_exception_code)
    } else {
        s_post_warning(msg);
        Ok(())
    }
}

/// `CSeqIdCheck::operator()`
pub fn CSeqIdCheck(ids: &[CSeq_id], info: &SDeflineParseInfo) -> Result<(), CException> {
    if ids.is_empty() {
        return Ok(());
    }
    let mut id_validate = CFastaIdValidate::new(info.fFastaFlags);
    if info.maxIdLength != 0 {
        id_validate.kMaxLocalIDLength = info.maxIdLength as usize;
        id_validate.kMaxGeneralTagLength = info.maxIdLength as usize;
        id_validate.kMaxAccessionLength = info.maxIdLength as usize;
    }
    id_validate.call(ids, info.lineNumber as i32, &s_report_id_error)
}

/// Class for managing unique IDs: local ids with a counter.
pub struct CSeqIdGenerator {
    m_Prefix: string,
    m_Suffix: string,
    m_Counter: i32,
}

impl CSeqIdGenerator {
    pub fn new(count: i32, prefix: &[u8], suffix: &[u8]) -> Self {
        CSeqIdGenerator { m_Prefix: prefix.to_vec(), m_Suffix: suffix.to_vec(), m_Counter: count }
    }

    pub fn generate_id(&mut self, advance: bool) -> CSeq_id {
        let n = self.m_Counter;
        if advance {
            self.m_Counter = n.wrapping_add(1);
        }
        CSeq_id::e_Local(if self.m_Prefix.is_empty() && self.m_Suffix.is_empty() {
            CObject_id::e_Id(n)
        } else {
            CObject_id::e_Str(STR!(&self.m_Prefix, n.to_string(), &self.m_Suffix))
        })
    }

    pub fn get_counter(&self) -> i32 {
        self.m_Counter
    }

    pub fn set_counter(&mut self, count: i32) {
        self.m_Counter = count;
    }
}

