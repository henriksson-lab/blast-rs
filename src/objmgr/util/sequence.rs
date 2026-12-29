//! objmgr/util/sequence: `GetTaxId`, `GetId` for the types of ids that BLAST asks for, and the functions of
//! `CSeqTranslator` that translate to a string.
use crate::STR;
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiutil::find_best_choice;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::scope::CScope;
use crate::objmgr::bioseq_handle::EVectorCoding;
use crate::objmgr::seq_vector::CSeqVector;
use crate::corelib::string;
use crate::objects::seqfeat::{CGen_code_table, CTrans_table};
use crate::objmgr::seqdesc_ci::seqdesc_ci;

/// return the tax-id associated with a given sequence: of the first source or organism; 0 if there is none
pub fn get_tax_id(handle: &CBioseq_Handle) -> Result<TTaxId, CException> {
    let descriptions = seqdesc_ci(handle, CSeqdesc_E_Choice::e_not_set, 0)?;
    Ok(descriptions
        .iter()
        .find_map(|desc| match desc {
            CSeqdesc::e_Source(src) => Some(src.org.get_tax_id()),
            CSeqdesc::e_Org(org) => Some(org.get_tax_id()),
            _ => None,
        })
        .unwrap_or(0))
}

/// `GetId(handle, eGetId_Best)`: return the "best" id of a sequence, by `CSeq_id::Score`
pub fn get_id_best(handle: &CBioseq_Handle) -> Option<&CSeq_id> {
    find_best_choice(handle.get_ids(), CSeq_id::text_score)
}

/// `GetId(id, scope, eGetId_ForceAcc)`: return only an accession based seq-id
pub fn get_id_force_acc(id: &CSeq_id, scope: &CScope) -> Option<CSeq_id> {
    scope.get_acc_ver(id).unwrap_or_else(|e| {
        err_post(eDiag_Error, &STR!("sequence::GetId(): exception: ", e.what()));
        None
    })
}

/// `CSeqTranslator`
pub struct CSeqTranslator;

/// `CSeqTranslator::ETranslationFlags`
pub type TTranslationFlags = i32;
pub const fDefault: TTranslationFlags = 0;
/// = !include_stop
pub const fNoStop: TTranslationFlags = 1 << 0;
/// = remove_trailing_X
pub const fRemoveTrailingX: TTranslationFlags = 1 << 1;
/// = !is_5prime_complete
pub const fIs5PrimePartial: TTranslationFlags = 1 << 2;
/// = !is_3prime_complete
pub const fIs3PrimePartial: TTranslationFlags = 1 << 3;

impl CSeqTranslator {
    /// `Translate(const string& seq, string& prot, TTranslationFlags flags, code, alt_start)`
    pub fn translate_string(seq: &[u8], prot: &mut string, flags: TTranslationFlags, code: Option<&CGenetic_code>, alt_start: Option<&mut bool>) -> Result<(), CException> {
        x_translate(
            seq.len(),
            seq.iter().map(|c| Ok(*c)),
            prot,
            0,
            code,
            flags & fIs5PrimePartial == 0,
            flags & fIs3PrimePartial == 0,
            flags & fNoStop == 0,
            flags & fRemoveTrailingX != 0,
            alt_start,
        )
    }

    /// `Translate(const CSeq_loc& loc, CScope& scope, string& prot, code, include_stop, remove_trailing_X, alt_start)`
    pub fn translate_loc(loc: &CSeq_loc, scope: &CScope, prot: &mut string, code: Option<&CGenetic_code>, include_stop: bool, remove_trailing_X: bool, alt_start: Option<&mut bool>) -> Result<(), CException> {
        let seq = CSeqVector::from_loc(loc, scope, EVectorCoding::eCoding_Iupac, eNa_strand_unknown)?;
        let size = seq.size() as usize;
        x_translate(
            size,
            (0..size).map(|i| seq.at(i as TSeqPos)),
            prot,
            0,
            code,
            !loc.is_partial_start(eExtreme_Biological)?,
            !loc.is_partial_stop(eExtreme_Biological)?,
            include_stop,
            remove_trailing_X,
            alt_start,
        )
    }
}

/// `x_Translate(const Container& seq, …)`; `seq` are the letters of the container, and `size` is how many it has.
fn x_translate(
    size: usize,
    seq: impl Iterator<Item = Result<u8, CException>>,
    prot: &mut string,
    frame: usize,
    code: Option<&CGenetic_code>,
    is_5prime_complete: bool,
    is_3prime_complete: bool,
    include_stop: bool,
    remove_trailing_X: bool,
    alt_start: Option<&mut bool>,
) -> Result<(), CException> {
    // reserve our space
    let usable_size = size.saturating_sub(frame);
    let r#mod = usable_size % 3;
    prot.clear();
    prot.reserve((usable_size + 2) / 3);

    // get appropriate translation table
    let tbl = match code {
        Some(code) => CGen_code_table::get_trans_table_for(code)?,
        None => CGen_code_table::get_trans_table(1)?,
    };

    let mut aa = 0;
    let mut state = 0;
    let mut start_state = 0;
    let mut main_loop = || -> Result<(), CException> {
        // main loop through bases
        let mut start = seq.skip(frame);
        let mut next = || start.next().expect("the size of the sequence");

        let length = usable_size / 3;
        let check_start = is_5prime_complete && frame == 0;
        let mut first_time = true;

        for _ in 0..length {
            // loop through one codon at a time
            for _ in 0..3 {
                state = CTrans_table::next_codon_state(state, next()?);
            }

            if first_time {
                start_state = state;
            }

            // save translated amino acid
            aa = if first_time && check_start { tbl.get_start_residue(state) } else { tbl.get_codon_residue(state) };
            prot.push(aa);

            first_time = false;
        }

        if r#mod != 0 {
            for _ in 0..r#mod {
                state = CTrans_table::next_codon_state(state, next()?);
            }
            for _ in r#mod..3 {
                state = CTrans_table::next_codon_state(state, b'N');
            }

            if first_time {
                start_state = state;
            }

            // save translated amino acid
            let c = tbl.get_codon_residue(state);
            if first_time && check_start {
                aa = tbl.get_start_residue(state);
                prot.push(aa);
            } else if c != b'X' {
                // if padding was needed, trim ambiguous last residue
                aa = tbl.get_codon_residue(state);
                prot.push(aa);
            }
        }
        Ok(())
    };
    match main_loop() {
        // ran out of sequence
        Err(e) if e.is_a("CSeqVectorException") => {}
        r => r?,
    }

    if aa != b'*' && include_stop && r#mod == 0 && !prot.is_empty() && is_3prime_complete {
        // check for stop codon that normally encodes an amino acid
        aa = tbl.get_stop_residue(state);
        if aa == b'*' {
            *prot.last_mut().expect("not empty") = aa;
        }
    }

    // check for alternative start codon
    if let Some(alt_start) = alt_start {
        if is_5prime_complete {
            *alt_start = tbl.is_alt_start(start_state);
        }
    }

    if !include_stop {
        if let Some(sz) = prot.iter().position(|&c| c == b'*') {
            prot.truncate(sz);
        }
    }

    if remove_trailing_X {
        while prot.last() == Some(&b'X') {
            prot.pop();
        }
    }
    Ok(())
}
