//! objects/seqfeat/Genetic_code_table: NCBI's genetic codes. `gc.prt` is the text that `gc.inc` holds as strings.
//!
//! Left out, as BLAST never calls them: `CTrans_table` (translation by a state machine), `LoadTransTable`,
//! `IndexToCodon`.
use super::*;
use crate::corelib::string;
use crate::serial::objistrasn::CObjectIStreamAsn;
use crate::serial::objistrasnb::eFNP_Allow;
use std::sync::LazyLock;

pub struct CGen_code_table;

static sm_Implementation: LazyLock<CGenetic_code_table> =
    LazyLock::new(|| CObjectIStreamAsn::new(include_bytes!("gc.prt"), eFNP_Allow).read().expect("gc.prt is valid"));
static EMPTY: string = string::new();

fn s_valid_codon(codon: &[u8]) -> bool {
    codon.len() == 3 && codon.iter().all(|c| matches!(c.to_ascii_uppercase(), b'A' | b'G' | b'C' | b'T' | b'U'))
}

impl CGen_code_table {
    pub fn get_code_table() -> &'static CGenetic_code_table {
        &sm_Implementation
    }

    /// Empty if there is no such code.
    pub fn get_ncbieaa(id: i32) -> &'static string {
        sm_Implementation.0.iter().find(|gc| gc.get_id() == id).map_or(&EMPTY, |gc| gc.get_ncbieaa())
    }

    pub fn get_sncbieaa(id: i32) -> &'static string {
        sm_Implementation.0.iter().find(|gc| gc.get_id() == id).map_or(&EMPTY, |gc| gc.get_sncbieaa())
    }

    /// Index of a codon in a genetic code string, -1 if it is ambiguous or no codon.
    pub fn codon_to_index(codon: &[u8]) -> i32 {
        if !s_valid_codon(codon) {
            return -1;
        }
        let mut index = 0;
        let mut mul = 16;
        for c in codon {
            let weight = match c.to_ascii_uppercase() {
                b'A' => 2,
                b'C' => 1,
                b'G' => 3,
                _ => 0, // T, U
            };
            index += mul * weight;
            mul /= 4;
        }
        index
    }
}
