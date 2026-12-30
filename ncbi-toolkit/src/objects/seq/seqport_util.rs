//! objects/seq/seqport_util: sequence encodings and their code tables. `seqcode.prt` is the text that the
//! original holds as strings (`sm_StrAsnData`).
//!
//! Left out, as BLAST never calls them: random replacement of ambiguities (`bAmbig`, `ConvertWithBlastAmbig`),
//! `GetAmbigs`, `GetCopy`, `Keep`, `Append`, `Complement`, `Reverse`, `ReverseComplement`, `GetName`,
//! `GetIndex`. The exceptions are classes of their own in the original.
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::seqcode::*;
use crate::objects::TSeqPos;
use crate::serial::objistrasnb::eFNP_Allow;
use crate::serial::objistrasn::CObjectIStreamAsn;
use crate::util::sequtil::{CSeqConvert, CSeqUtil};
use std::sync::LazyLock;

pub struct CSeqportUtil;

pub type TIndex = u32;
pub type TPair = (TIndex, TIndex);

fn CBadIndex(idx: TIndex, method: &str) -> CException {
    let msg = format!("CSeqportUtil::{method} -- bad index specified: {idx}");
    CException::new(file!(), line!(), "CSeqportUtil::CBadIndex", 0, msg.into_bytes())
}

fn CBadType(method: &str) -> CException {
    let msg = format!("CSeqportUtil::{method} -- specified code or code combination not supported");
    CException::new(file!(), line!(), "CSeqportUtil::CBadType", 0, msg.into_bytes())
}

fn runtime_error(msg: &str) -> CException {
    CException::new(file!(), line!(), "runtime_error", 0, msg.into())
}

fn EChoiceToESeq(from_type: CSeq_data_E_Choice) -> Result<ESeq_code_type, CException> {
    use CSeq_data_E_Choice as E;
    Ok(match from_type {
        E::e_Iupacaa => eSeq_code_type_iupacaa,
        E::e_Ncbi2na => eSeq_code_type_ncbi2na,
        E::e_Ncbi4na => eSeq_code_type_ncbi4na,
        E::e_Iupacna => eSeq_code_type_iupacna,
        E::e_Ncbieaa => eSeq_code_type_ncbieaa,
        E::e_Ncbistdaa => eSeq_code_type_ncbistdaa,
        E::e_Ncbi8na => eSeq_code_type_ncbi8na,
        E::e_Ncbipna => eSeq_code_type_ncbipna,
        E::e_Ncbi8aa => eSeq_code_type_ncbi8aa,
        E::e_Ncbipaa => eSeq_code_type_ncbipaa,
        _ => return Err(CBadType("EChoiceToESeq")),
    })
}

fn s_SeqDataToSeqUtil(c: CSeq_data_E_Choice) -> CSeqUtil::TCoding {
    use CSeq_data_E_Choice as E;
    match c {
        E::e_Iupacna => CSeqUtil::e_Iupacna,
        E::e_Iupacaa => CSeqUtil::e_Iupacaa,
        E::e_Ncbi2na => CSeqUtil::e_Ncbi2na,
        E::e_Ncbi4na => CSeqUtil::e_Ncbi4na,
        E::e_Ncbi8na => CSeqUtil::e_Ncbi8na,
        E::e_Ncbi8aa => CSeqUtil::e_Ncbi8aa,
        E::e_Ncbieaa => CSeqUtil::e_Ncbieaa,
        E::e_Ncbistdaa => CSeqUtil::e_Ncbistdaa,
        // e_Ncbipna and e_Ncbipaa have no conversion
        _ => CSeqUtil::e_not_set,
    }
}

struct CMap_table {
    m_from: ESeq_code_type,
    m_to: ESeq_code_type,
    m_StartAt: i32,
    /// From `m_StartAt`
    m_Table: Vec<i32>,
}

struct CSeqportUtil_implementation {
    m_SeqCodeSet: CSeq_code_set,
    /// 255 for a letter that is not in the code
    m_Iupacna: [u8; 256],
    m_Ncbieaa: [u8; 256],
    m_Ncbistdaa: [u8; 256],
    m_Iupacaa: [u8; 256],
    m_Maps: Vec<CMap_table>,
}

static IMPLEMENTATION: LazyLock<CSeqportUtil_implementation> = LazyLock::new(CSeqportUtil_implementation::new);

impl CSeqportUtil_implementation {
    fn new() -> Self {
        let set: CSeq_code_set = CObjectIStreamAsn::new(include_bytes!("seqcode.prt"), eFNP_Allow).read().expect("seqcode.prt is valid");
        let init_codes = |code_type| Self::init_codes(&set, code_type);
        let (m_Iupacna, m_Ncbieaa) = (init_codes(eSeq_code_type_iupacna), init_codes(eSeq_code_type_ncbieaa));
        let (m_Ncbistdaa, m_Iupacaa) = (init_codes(eSeq_code_type_ncbistdaa), init_codes(eSeq_code_type_iupacaa));
        let init_maps = |from, to| Self::init_maps(&set, from, to);
        let m_Maps = vec![
            init_maps(eSeq_code_type_ncbi2na, eSeq_code_type_iupacna),
            init_maps(eSeq_code_type_ncbi2na, eSeq_code_type_ncbi4na),
            init_maps(eSeq_code_type_ncbi4na, eSeq_code_type_iupacna),
            init_maps(eSeq_code_type_iupacna, eSeq_code_type_ncbi2na),
            init_maps(eSeq_code_type_iupacna, eSeq_code_type_ncbi4na),
            init_maps(eSeq_code_type_ncbi4na, eSeq_code_type_ncbi2na),
            init_maps(eSeq_code_type_iupacaa, eSeq_code_type_ncbieaa),
            init_maps(eSeq_code_type_ncbieaa, eSeq_code_type_iupacaa),
            init_maps(eSeq_code_type_iupacaa, eSeq_code_type_ncbistdaa),
            init_maps(eSeq_code_type_ncbieaa, eSeq_code_type_ncbistdaa),
            init_maps(eSeq_code_type_ncbistdaa, eSeq_code_type_ncbieaa),
            init_maps(eSeq_code_type_ncbistdaa, eSeq_code_type_iupacaa),
        ];
        CSeqportUtil_implementation { m_SeqCodeSet: set, m_Iupacna, m_Ncbieaa, m_Ncbistdaa, m_Iupacaa, m_Maps }
    }

    fn init_codes(set: &CSeq_code_set, code_type: ESeq_code_type) -> [u8; 256] {
        let ct = set.codes.iter().flatten().find(|ct| ct.code == code_type).expect("Requested code table not found");
        let mut table = [0xff; 256];
        for (i, e) in ct.table.iter().enumerate() {
            table[ct.get_start_at() as usize + i] = e.symbol.first().copied().unwrap_or(0xff);
        }
        table
    }

    fn init_maps(set: &CSeq_code_set, from_type: ESeq_code_type, to_type: ESeq_code_type) -> CMap_table {
        let mt = set.maps.iter().flatten().find(|mt| mt.from == from_type && mt.to == to_type).expect("Requested map table not found");
        CMap_table { m_from: from_type, m_to: to_type, m_StartAt: mt.get_start_at(), m_Table: mt.table.clone() }
    }

    fn code_table(&self, code_type: ESeq_code_type) -> Option<&CSeq_code_table> {
        self.m_SeqCodeSet.codes.iter().flatten().find(|ct| ct.code == code_type)
    }

    /// The letters of `in_seq` and the table that says which are valid; `None`: all are.
    fn validation<'a>(&self, in_seq: &'a CSeq_data) -> Result<Option<(&'a [u8], &[u8; 256])>, CException> {
        Ok(match in_seq {
            CSeq_data::e_Ncbi2na(_) | CSeq_data::e_Ncbi4na(_) => None,
            CSeq_data::e_Iupacna(s) => Some((&s.0, &self.m_Iupacna)),
            CSeq_data::e_Ncbieaa(s) => Some((&s.0, &self.m_Ncbieaa)),
            CSeq_data::e_Ncbistdaa(s) => Some((&s.0, &self.m_Ncbistdaa)),
            CSeq_data::e_Iupacaa(s) => Some((&s.0, &self.m_Iupacaa)),
            _ => return Err(runtime_error("Sequence could not be validated")),
        })
    }
}

/// `Adjust` with one residue per byte: keeps the range inside of a sequence of `u_in_seq_bytes`.
fn adjust(u_begin_idx: TSeqPos, mut u_length: TSeqPos, u_in_seq_bytes: TSeqPos) -> std::ops::Range<usize> {
    if u_length == 0 {
        u_length = u_in_seq_bytes;
    }
    u_length = u_length.min(u_in_seq_bytes - u_begin_idx);
    u_begin_idx as usize..(u_begin_idx + u_length) as usize
}

/// `x_GetSeqFromSeqData`
fn x_get_seq_from_seq_data(data: &CSeq_data) -> Option<&Vec<u8>> {
    match data {
        CSeq_data::e_Iupacna(x) => Some(&x.0),
        CSeq_data::e_Ncbi2na(x) => Some(&x.0),
        CSeq_data::e_Ncbi4na(x) => Some(&x.0),
        CSeq_data::e_Ncbi8na(x) => Some(&x.0),
        CSeq_data::e_Iupacaa(x) => Some(&x.0),
        CSeq_data::e_Ncbi8aa(x) => Some(&x.0),
        CSeq_data::e_Ncbieaa(x) => Some(&x.0),
        CSeq_data::e_Ncbistdaa(x) => Some(&x.0),
        _ => None,
    }
}

impl CSeqportUtil {
    /// Converts `u_length` residues (0: all) from `u_begin_idx`. Returns how many were converted.
    pub fn convert(in_seq: &CSeq_data, out_seq: &mut CSeq_data, to_code: CSeq_data_E_Choice, u_begin_idx: TSeqPos, mut u_length: TSeqPos) -> Result<TSeqPos, CException> {
        let from_code = in_seq.which();
        // adjust uLength
        if u_length == 0 {
            u_length = TSeqPos::MAX;
        }
        if to_code == CSeq_data_E_Choice::e_not_set || from_code == CSeq_data_E_Choice::e_not_set {
            return Err(runtime_error("to_code or from_code not set"));
        }
        if s_SeqDataToSeqUtil(to_code) == CSeqUtil::e_not_set || s_SeqDataToSeqUtil(from_code) == CSeqUtil::e_not_set {
            return Err(runtime_error("Requested conversion not implemented"));
        }
        let mut retval = 0;
        if let Some(s) = x_get_seq_from_seq_data(in_seq) {
            let mut result = vec![];
            retval = CSeqConvert::convert(s, s_SeqDataToSeqUtil(from_code), u_begin_idx, u_length, &mut result, s_SeqDataToSeqUtil(to_code))?;
            *out_seq = CSeq_data::new(result, to_code)?;
        }
        Ok(retval as TSeqPos)
    }

    /// Changes a nucleotide sequence to ncbi2na, or to ncbi4na if it has ambiguities. `u_length`: `TSeqPos::MAX` for all.
    pub fn pack(in_seq: &mut CSeq_data, u_length: TSeqPos) -> Result<TSeqPos, CException> {
        let from_code = in_seq.which();
        debug_assert!(from_code != CSeq_data_E_Choice::e_not_set);
        // nothing to convert
        if s_SeqDataToSeqUtil(from_code) == CSeqUtil::e_not_set {
            return Err(runtime_error("Unable tp pack requested coding"));
        }
        match in_seq {
            CSeq_data::e_Iupacaa(CIUPACaa(s)) | CSeq_data::e_Ncbi8aa(CNCBI8aa(s)) | CSeq_data::e_Ncbieaa(CNCBIeaa(s)) | CSeq_data::e_Ncbistdaa(CNCBIstdaa(s)) => {
                return Ok(s.len() as TSeqPos);
            }
            // nothing to convert
            CSeq_data::e_Ncbi2na(CNCBI2na(s)) if s.len() * 4 <= u_length as usize => return Ok((s.len() * 4) as TSeqPos),
            _ => {}
        }
        let mut out_vec = vec![];
        let mut coding = CSeqUtil::e_not_set;
        let s = x_get_seq_from_seq_data(in_seq).unwrap();
        let retval = CSeqConvert::pack(s, s_SeqDataToSeqUtil(from_code), &mut out_vec, &mut coding, u_length)?;
        match coding {
            CSeqUtil::e_Ncbi2na => *in_seq = CSeq_data::e_Ncbi2na(CNCBI2na(out_vec)),
            CSeqUtil::e_Ncbi4na => *in_seq = CSeq_data::e_Ncbi4na(CNCBI4na(out_vec)),
            _ => {} // `_TROUBLE`: an empty sequence
        }
        Ok(retval as TSeqPos)
    }

    pub fn fast_validate(in_seq: &CSeq_data, u_begin_idx: TSeqPos, u_length: TSeqPos) -> Result<bool, CException> {
        let Some((data, table)) = IMPLEMENTATION.validation(in_seq)? else {
            return Ok(true); // ncbi2na and ncbi4na sequences are always valid
        };
        if u_begin_idx as usize >= data.len() {
            return Ok(true);
        }
        // Bitwise or: if there is an invalid letter, or by chance letters with all the bits
        let ch = data[adjust(u_begin_idx, u_length, data.len() as TSeqPos)].iter().fold(0, |ch, c| ch | table[*c as usize]);
        Ok(ch != 255)
    }

    /// Puts the positions of invalid letters into `bad_idx`.
    pub fn validate(in_seq: &CSeq_data, bad_idx: &mut Vec<TSeqPos>, u_begin_idx: TSeqPos, u_length: TSeqPos) -> Result<(), CException> {
        let Some((data, table)) = IMPLEMENTATION.validation(in_seq)? else {
            return Ok(()); // ncbi2na and ncbi4na sequences are always valid
        };
        bad_idx.clear();
        if u_begin_idx as usize >= data.len() {
            return Ok(());
        }
        for i in adjust(u_begin_idx, u_length, data.len() as TSeqPos) {
            if table[data[i] as usize] == 255 {
                bad_idx.push(i as TSeqPos);
            }
        }
        Ok(())
    }

    /// `GetCodeOrName`: the symbol of a code
    fn x_get_code(code_type: ESeq_code_type, idx: TIndex) -> Result<&'static string, CException> {
        let ct = IMPLEMENTATION.code_table(code_type).ok_or_else(|| CBadType("GetCodeOrName"))?;
        let idx = idx.wrapping_sub(ct.get_start_at() as TIndex);
        match ct.table.get(idx as usize) {
            Some(x) => Ok(&x.symbol),
            None => Err(CBadIndex(idx, "GetCodeOrName")),
        }
    }

    pub fn get_code(code_type: CSeq_data_E_Choice, idx: TIndex) -> Result<&'static string, CException> {
        Self::x_get_code(EChoiceToESeq(code_type)?, idx)
    }

    pub fn get_iupacaa3(ncbistdaa: TIndex) -> Result<&'static string, CException> {
        Self::x_get_code(eSeq_code_type_iupacaa3, ncbistdaa)
    }

    pub fn is_code_available(code_type: CSeq_data_E_Choice) -> Result<bool, CException> {
        if code_type == CSeq_data_E_Choice::e_not_set {
            return Ok(false);
        }
        Ok(IMPLEMENTATION.code_table(EChoiceToESeq(code_type)?).is_some())
    }

    /// First and last index of a code.
    pub fn get_code_index_from_to(code_type: CSeq_data_E_Choice) -> Result<TPair, CException> {
        let ct = IMPLEMENTATION.code_table(EChoiceToESeq(code_type)?).ok_or_else(|| CBadType("GetCodeIndexFromTo"))?;
        let first = ct.get_start_at() as TIndex;
        Ok((first, first + (ct.num - 1) as TIndex))
    }

    pub fn get_index_complement(code_type: CSeq_data_E_Choice, idx: TIndex) -> Result<TIndex, CException> {
        let ct = IMPLEMENTATION.code_table(EChoiceToESeq(code_type)?);
        let (Some(ct), Some(comps)) = (ct, ct.and_then(|ct| ct.comps.as_ref()).filter(|c| !c.is_empty())) else {
            return Err(CBadType("GetIndexComplement"));
        };
        let idx = idx.wrapping_sub(ct.get_start_at() as TIndex);
        match comps.get(idx as usize) {
            Some(c) => Ok(*c as TIndex),
            None => Err(CBadIndex(idx, "GetIndexComplement")),
        }
    }

    /// The letter `from_idx` of one code in another one.
    pub fn get_map_to_index(from_type: CSeq_data_E_Choice, to_type: CSeq_data_E_Choice, from_idx: TIndex) -> Result<TIndex, CException> {
        let (from_type, to_type) = (EChoiceToESeq(from_type)?, EChoiceToESeq(to_type)?);
        let Some(map) = IMPLEMENTATION.m_Maps.iter().find(|m| m.m_from == from_type && m.m_to == to_type) else {
            return Err(CBadType("GetMapToIndex"));
        };
        let idx = from_idx.wrapping_sub(map.m_StartAt as TIndex);
        match map.m_Table.get(idx as usize) {
            Some(x) => Ok(*x as TIndex),
            None => Err(CBadIndex(idx, "GetMapToIndex")),
        }
    }
}
