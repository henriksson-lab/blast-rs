//! objects/seqfeat/RNA_ref
//!
//! Left out, as BLAST never calls them: `SetRnaProductName`, and the names and types of non-coding RNAs.
use super::*;
use crate::corelib::string;

static sc_TrnaList: [&str; 28] = [
    "tRNA-Gap",
    "tRNA-Ala",
    "tRNA-Asx",
    "tRNA-Cys",
    "tRNA-Asp",
    "tRNA-Glu",
    "tRNA-Phe",
    "tRNA-Gly",
    "tRNA-His",
    "tRNA-Ile",
    "tRNA-Xle",
    "tRNA-Lys",
    "tRNA-Leu",
    "tRNA-Met",
    "tRNA-Asn",
    "tRNA-Pyl",
    "tRNA-Pro",
    "tRNA-Gln",
    "tRNA-Arg",
    "tRNA-Ser",
    "tRNA-Thr",
    "tRNA-Sec",
    "tRNA-Val",
    "tRNA-Trp",
    "tRNA-OTHER",
    "tRNA-Tyr",
    "tRNA-Glx",
    "tRNA-TERM",
];

fn s_aa_name(aa: i32) -> &'static str {
    let idx = if aa != b'*' as i32 { aa.wrapping_sub(64) } else { 27 };
    if idx > 0 && idx < sc_TrnaList.len() as i32 { sc_TrnaList[idx as usize] } else { "" }
}

fn s_get_trna_product(trna: &CTrna_ext) -> &'static str {
    let aa = match &trna.aa {
        Some(CTrna_ext_C_Aa::e_Ncbieaa(aa) | CTrna_ext_C_Aa::e_Iupacaa(aa)) => *aa,
        _ => 0,
    };
    s_aa_name(aa)
}

impl CRNA_ref {
    pub fn get_rna_product_name(&self) -> string {
        match &self.ext {
            Some(CRNA_ref_C_Ext::e_Name(name)) => name.clone(),
            Some(CRNA_ref_C_Ext::e_Gen(r#gen)) => r#gen.product.clone().unwrap_or_default(),
            Some(CRNA_ref_C_Ext::e_TRNA(trna)) => s_get_trna_product(trna).into(),
            _ => string::new(),
        }
    }
}
