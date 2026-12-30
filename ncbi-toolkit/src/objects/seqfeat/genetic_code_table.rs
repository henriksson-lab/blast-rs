//! objects/seqfeat/Genetic_code_table: NCBI's genetic codes. `gc.prt` is the text that `gc.inc` holds as strings.
//!
//! Left out, as BLAST never calls them: `LoadTransTable`, `IndexToCodon`, `GetTransTable(const CGenetic_code&)`.
use super::*;
use crate::corelib::string;
use crate::serial::objistrasn::CObjectIStreamAsn;
use crate::serial::objistrasnb::eFNP_Allow;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use std::collections::BTreeMap;
use std::sync::{Arc, LazyLock, Mutex};

pub struct CGen_code_table;

static sm_Implementation: LazyLock<CGenetic_code_table> =
    LazyLock::new(|| CObjectIStreamAsn::new(include_bytes!("gc.prt"), eFNP_Allow).read().expect("gc.prt is valid"));
static EMPTY: string = string::new();

fn s_valid_codon(codon: &[u8]) -> bool {
    codon.len() == 3 && codon.iter().all(|c| matches!(c.to_ascii_uppercase(), b'A' | b'G' | b'C' | b'T' | b'U'))
}

// symbols of the finite state machine: a bit for each base
const eBase_gap: i32 = 0;
const eBase_A: i32 = 1;
const eBase_C: i32 = 2;
const eBase_G: i32 = 4;
const eBase_T: i32 = 8;
const eBase_N: i32 = 15;

/// Finite state machine tables, the same for all genetic codes
struct SFsaTable {
    sm_NextState: [i32; 4097],
    sm_RvCmpState: [i32; 4097],
    sm_BaseToIdx: [i32; 256],
}

static sm_FsaTable: LazyLock<SFsaTable> = LazyLock::new(x_init_fsa_table);

/// static instance initialized on demand: base-to-index, next-state, and reverse-complement-state tables
fn x_init_fsa_table() -> SFsaTable {
    let charToBase = b"-ACMGRSVTWYHKDBN";
    let baseToComp = b"-TGKCYSBAWRDMHVN";
    let mut t = SFsaTable { sm_NextState: [0; 4097], sm_RvCmpState: [0; 4097], sm_BaseToIdx: [0; 256] };

    // illegal characters map to 0; map iupacna alphabet characters to EBaseCode
    for i in eBase_gap..=eBase_N {
        let ch = charToBase[i as usize];
        t.sm_BaseToIdx[ch as usize] = i;
        t.sm_BaseToIdx[ch.to_ascii_lowercase() as usize] = i;
    }
    // also map RNA U and X
    t.sm_BaseToIdx[b'U' as usize] = eBase_T;
    t.sm_BaseToIdx[b'u' as usize] = eBase_T;
    t.sm_BaseToIdx[b'X' as usize] = eBase_N;
    t.sm_BaseToIdx[b'x' as usize] = eBase_N;
    // also map ncbi4na alphabet characters
    for i in eBase_gap..=eBase_N {
        t.sm_BaseToIdx[i as usize] = i;
    }

    // treat state 0 as already having seen NN, avoiding single and double letter states
    t.sm_NextState[0] = 4081;
    t.sm_RvCmpState[0] = 4096;

    // states 1 through 4096 are triple letter states (---, --A, ..., NNT, NNN)
    let mut st = 1;
    for i in eBase_gap..=eBase_N {
        let mut nx = 1;
        for j in eBase_gap..=eBase_N {
            for k in eBase_gap..=eBase_N {
                t.sm_NextState[st] = nx;
                let p = t.sm_BaseToIdx[baseToComp[k as usize] as usize];
                let q = t.sm_BaseToIdx[baseToComp[j as usize] as usize];
                let r = t.sm_BaseToIdx[baseToComp[i as usize] as usize];
                t.sm_RvCmpState[st] = 256 * p + 16 * q + r + 1;
                st += 1;
                nx += 16;
            }
        }
    }
    t
}

/// Translation of codons by a finite state machine, for one genetic code
pub struct CTrans_table {
    m_AminoAcid: [u8; 4097],
    m_OrfStart: [u8; 4097],
    m_OrfStop: [u8; 4097],
}

impl CTrans_table {
    fn new(ncbieaa: &[u8], sncbieaa: &[u8]) -> Self {
        let mut t = CTrans_table { m_AminoAcid: [0; 4097], m_OrfStart: [0; 4097], m_OrfStop: [0; 4097] };
        t.x_init_fsa_transl(ncbieaa, sncbieaa);
        t
    }

    /// initialize genetic code specific translation tables
    fn x_init_fsa_transl(&mut self, ncbieaa: &[u8], sncbieaa: &[u8]) {
        const expansions: [i32; 4] = [eBase_A, eBase_C, eBase_G, eBase_T];
        // T = 0, C = 1, A = 2, G = 3
        const codonIdx: [i32; 9] = [0, 2, 1, 0, 3, 0, 0, 0, 0];

        // return if unable to find ncbieaa and sncbieaa strings
        if ncbieaa.len() != 64 || sncbieaa.len() != 64 {
            return;
        }

        // ambiguous codons map to unknown amino acid or not start
        self.m_AminoAcid.fill(b'X');
        self.m_OrfStart.fill(b'-');
        self.m_OrfStop.fill(b'-');

        // lookup amino acid for each codon in genetic code table
        let mut st = 0;
        for i in eBase_gap..=eBase_N {
            for j in eBase_gap..=eBase_N {
                for k in eBase_gap..=eBase_N {
                    st += 1;
                    let mut aa = 0;
                    let mut orf = 0;

                    // expand ambiguous IJK nucleotide symbols into component bases XYZ
                    'go_on: for x in expansions.into_iter().filter(|x| x & i != 0) {
                        for y in expansions.into_iter().filter(|y| y & j != 0) {
                            for z in expansions.into_iter().filter(|z| z & k != 0) {
                                // calculate offset in genetic code string
                                let cd = (16 * codonIdx[x as usize] + 4 * codonIdx[y as usize] + codonIdx[z as usize]) as usize;

                                // lookup amino acid for codon XYZ
                                let ch = ncbieaa[cd];
                                if aa == 0 {
                                    aa = ch;
                                } else if aa != ch {
                                    // allow Asx (Asp or Asn), Glx (Glu or Gln) and Xle (Leu or Ile)
                                    aa = match (aa, ch) {
                                        (b'B' | b'D' | b'N', b'D' | b'N') => b'B',
                                        (b'Z' | b'E' | b'Q', b'E' | b'Q') => b'Z',
                                        (b'J' | b'I' | b'L', b'I' | b'L') => b'J',
                                        _ => b'X',
                                    };
                                }

                                // lookup translation start flag
                                let ch = sncbieaa[cd];
                                if orf == 0 {
                                    orf = ch;
                                } else if orf != ch {
                                    orf = b'X';
                                }

                                // drop out of loop as soon as answer is known
                                if aa == b'X' && orf == b'X' {
                                    break 'go_on;
                                }
                            }
                        }
                    }

                    // assign amino acid and orf start
                    if aa != 0 {
                        self.m_AminoAcid[st] = aa;
                    }
                    if orf == b'*' {
                        self.m_OrfStop[st] = orf;
                    } else if orf != 0 {
                        self.m_OrfStart[st] = orf;
                    }
                }
            }
        }
    }

    pub fn set_codon_state(ch1: u8, ch2: u8, ch3: u8) -> i32 {
        let t = &sm_FsaTable.sm_BaseToIdx;
        256 * t[ch1 as usize] + 16 * t[ch2 as usize] + t[ch3 as usize] + 1
    }

    pub fn next_codon_state(state: i32, ch: u8) -> i32 {
        if !(0..=4096).contains(&state) {
            return 0;
        }
        sm_FsaTable.sm_NextState[state as usize] + sm_FsaTable.sm_BaseToIdx[ch as usize]
    }

    pub fn rev_comp_state(state: i32) -> i32 {
        if !(0..=4096).contains(&state) {
            return 0;
        }
        sm_FsaTable.sm_RvCmpState[state as usize]
    }

    pub fn get_codon_residue(&self, state: i32) -> u8 {
        self.m_AminoAcid.get(state as usize).copied().unwrap_or(0)
    }

    pub fn get_start_residue(&self, state: i32) -> u8 {
        self.m_OrfStart.get(state as usize).copied().unwrap_or(0)
    }

    pub fn get_stop_residue(&self, state: i32) -> u8 {
        self.m_OrfStop.get(state as usize).copied().unwrap_or(0)
    }

    pub fn is_orf_start(&self, state: i32) -> bool {
        self.get_start_residue(state) == b'M'
    }

    pub fn is_ambig_start(&self, state: i32) -> bool {
        self.get_start_residue(state) == b'X'
    }

    pub fn is_any_start(&self, state: i32) -> bool {
        self.get_start_residue(state) != b'-'
    }

    pub fn is_alt_start(&self, state: i32) -> bool {
        const k_ATG_state: i32 = 389; // ATG initiation codon state
        self.is_orf_start(state) && state != k_ATG_state
    }

    pub fn is_orf_stop(&self, state: i32) -> bool {
        self.get_stop_residue(state) == b'*'
    }
}

static m_TransTablesById: Mutex<BTreeMap<i32, Arc<CTrans_table>>> = Mutex::new(BTreeMap::new());

impl CGen_code_table {
    /// `GetTransTable(int id)`
    pub fn get_trans_table(id: i32) -> Result<Arc<CTrans_table>, CException> {
        let mut tables = m_TransTablesById.lock().unwrap_or_else(|e| e.into_inner());
        // look for already created translation table
        if let Some(tbl) = tables.get(&id) {
            return Ok(tbl.clone());
        }
        // if not found, create a new one from the genetic code of that id
        for gcl in &sm_Implementation.0 {
            if gcl.0.iter().any(|gcd| matches!(gcd, CGenetic_code_C_E::e_Id(i) if *i == id)) {
                let tbl = Arc::new(CTrans_table::new(gcl.get_ncbieaa(), gcl.get_sncbieaa()));
                tables.insert(id, tbl.clone());
                return Ok(tbl);
            }
        }
        NCBI_THROW!(CException, eUnknown, format!("Unable to find genetic code number {id}"));
    }

    /// `GetTransTable(const CGenetic_code& gc)`
    pub fn get_trans_table_for(gc: &CGenetic_code) -> Result<Arc<CTrans_table>, CException> {
        let (mut ncbieaa, mut sncbieaa) = (false, false);
        for gcd in &gc.0 {
            match gcd {
                // lookup table by ID
                // code corrections: Genetic codes 7 and 8 have been removed; 0 means 1
                CGenetic_code_C_E::e_Id(7) => return Self::get_trans_table(4),
                CGenetic_code_C_E::e_Id(8 | 0) => return Self::get_trans_table(1),
                CGenetic_code_C_E::e_Id(id) => return Self::get_trans_table(*id),
                CGenetic_code_C_E::e_Ncbieaa(_) => ncbieaa = true,
                CGenetic_code_C_E::e_Sncbieaa(_) => sncbieaa = true,
                _ => {}
            }
        }
        if ncbieaa && sncbieaa {
            NCBI_THROW!(CException, eUnknown, "GetTransTable without ID not yet supported");
        }
        NCBI_THROW!(CException, eUnknown, "GetTransTable does not have sufficient information");
    }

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
