//! objects/seqloc/PDB_seq_id
use super::CPDB_seq_id;
use crate::STR;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EConflictMode {
    eConflictMode_strict,
    eConflictMode_legacy,
}
pub const eConflictMode_default: EConflictMode = EConflictMode::eConflictMode_strict;

fn s_get_effective_chain_id(id: &CPDB_seq_id) -> string {
    match (&id.chain_id, id.chain) {
        (Some(c), _) => c.clone(),
        (None, Some(c)) => vec![c as u8],
        _ => string::new(),
    }
}

impl CPDB_seq_id {
    /// comparison function
    pub fn r#match(&self, psip2: &CPDB_seq_id) -> bool {
        if let (Some(a), Some(b)) = (self.chain, psip2.chain)
            && a != b
        {
            return false;
        }
        if let (Some(a), Some(b)) = (&self.chain_id, &psip2.chain_id)
            && a != b
        {
            return false;
        }
        self.mol == psip2.mol
    }

    pub fn compare(&self, psip2: &CPDB_seq_id) -> i32 {
        match NStr::compare_nocase(&self.mol, &psip2.mol) {
            0 => NStr::compare_case(&s_get_effective_chain_id(self), &s_get_effective_chain_id(psip2)),
            diff => diff,
        }
    }

    /// format a FASTA style string
    pub fn as_fasta_string(&self, s: &mut string) {
        if let Some(chain_id) = &self.chain_id {
            s.extend_from_slice(&STR!(*self.mol, "|", chain_id));
            return;
        }
        // no Upcase per Ostell - Karl 7/2001
        match self.get_chain() as u8 {
            b'|' => s.extend_from_slice(&STR!(*self.mol, "|")), // historically |VB
            0 => s.extend_from_slice(&STR!(*self.mol, "| ")),
            chain => s.extend_from_slice(&STR!(*self.mol, "|", [chain])),
        }
    }

    pub fn get_effective_chain_id(&self) -> string {
        s_get_effective_chain_id(self)
    }

    pub fn is_chain_conflict(&self, encoding_mode: EConflictMode) -> bool {
        let (Some(chain), Some(chain_id)) = (self.chain, &self.chain_id) else { return false };
        let chain_char = chain as u8;
        if encoding_mode == eConflictMode_default || chain_char.is_ascii_uppercase() || chain_char.is_ascii_digit() {
            return chain_id[..] != [chain_char];
        }
        //  Historic special case: the vertical bar character
        if chain_char == b'|' && chain_id == b"VB" {
            return false;
        }
        if chain_id[..] == [chain_char] {
            //  'a' == "a"
            false
        } else if chain_char.is_ascii_lowercase() {
            //  conflict unless 'a' == "AA"
            chain_id[..] != [chain_char.to_ascii_uppercase(); 2]
        } else {
            true //  unexpected type of conflict
        }
    }

    pub fn reset_chain_identifiers(&mut self) {
        self.chain_id = None;
        self.chain = None;
    }

    pub fn set_chain_identifiers(&mut self, chain_identifier: &[u8]) {
        let mut chain_id = NStr::truncate_spaces(chain_identifier);

        //  A single space is a valid chain identifier; multiple spaces are not.
        if chain_id.is_empty() && chain_identifier.len() == 1 {
            chain_id = b" ";
        }

        self.reset_chain_identifiers();
        if !chain_id.is_empty() {
            // multi-character chain codes don't fit in `chain`
            if chain_id.len() == 1 {
                self.chain = Some(chain_id[0] as i32);
            }
            self.chain_id = Some(chain_id.to_vec());
        }
    }
}
