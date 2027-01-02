//! objects/blastdb/Blast_def_line_set.cpp and defline_extra.hpp, without the linkout types.
use super::{CBlast_def_line, CBlast_def_line_set};
use crate::corelib::ncbiutil::{find_best_choice, std_list_sort};
use crate::objects::*;

pub const kAsnDeflineObjLabel: &[u8] = b"ASN1_BlastDefLine";
pub const kTaxDataObjLabel: &[u8] = b"TaxNamesData";

/// Comparison function for sorting deflines by the rank of their best Seq-ids.
#[allow(clippy::if_same_then_else)] // in the order of the original
fn s_defline_compare(d1: &CBlast_def_line, d2: &CBlast_def_line, rank_func: fn(&CSeq_id) -> i32) -> bool {
    let rv: bool;
    let (Some(c1), Some(c2)) = (find_best_choice(&d1.seqid, rank_func), find_best_choice(&d2.seqid, rank_func)) else {
        return false;
    };
    let diff = rank_func(c1).wrapping_sub(rank_func(c2));

    if diff < 0 {
        return true;
    }
    if diff > 0 {
        return false;
    }
    if let (CSeq_id::e_Other(c1), CSeq_id::e_Other(c2)) = (c1, c2) {
        let acc1 = c1.accession.as_deref().unwrap_or(b"");
        let acc2 = c2.accession.as_deref().unwrap_or(b"");
        // Order of preference: WP_, NP_, YP_, AP_, XP_; NM_, XM_
        if acc1.starts_with(b"WP") && acc2.starts_with(b"NP_") {
            return true;
        } else if acc1.starts_with(b"WP_") && acc2.starts_with(b"YP_") {
            return true;
        } else if acc1.starts_with(b"YP_") && acc2.starts_with(b"WP_") {
            return false;
        } else if acc1.starts_with(b"NP_") && acc2.starts_with(b"WP_") {
            return false;
        } else if (acc1.starts_with(b"WP_") || acc1.starts_with(b"NP_") || acc1.starts_with(b"YP_") || acc1.starts_with(b"AP_")) && acc2.starts_with(b"XP_") {
            return true;
        } else if (acc1.starts_with(b"WP_") || acc1.starts_with(b"NP_") || acc1.starts_with(b"YP_")) && acc2.starts_with(b"AP_") {
            return true;
        } else if acc1.starts_with(b"AP_") && (acc2.starts_with(b"NP_") || acc2.starts_with(b"YP_") || acc2.starts_with(b"WP_")) {
            return false;
        } else if acc1.starts_with(b"YP_") && acc2.starts_with(b"AP_") {
            return true;
        } else if acc1.starts_with(b"XP_") && (acc2.starts_with(b"NP_") || acc2.starts_with(b"AP_") || acc2.starts_with(b"YP_") || acc2.starts_with(b"WP")) {
            return false;
        } else if acc1.starts_with(b"NM_") && acc2.starts_with(b"XM_") {
            return true;
        } else if acc1.starts_with(b"XM_") && acc2.starts_with(b"NM_") {
            return false;
        }
    }
    // Same rank: sort by GI if there are any, or else by the FASTA string.
    let cs1 = &d1.seqid[0];
    let cs2 = &d2.seqid[0];

    if let CSeq_id::e_Gi(gi1) = cs1 {
        if let CSeq_id::e_Gi(gi2) = cs2 {
            rv = gi1 < gi2;
        } else {
            rv = true;
        }
    } else {
        if cs2.is_gi() {
            rv = false;
        } else {
            rv = cs1.as_fasta_string() < cs2.as_fasta_string();
        }
    }
    rv
}

impl CBlast_def_line_set {
    /// Sort the deflines according to the Toolkit established ranking of Seq-ids.
    pub fn sort_by_seq_id_rank(&mut self, is_protein: bool, use_blast_rank: bool) {
        let rank_func = if use_blast_rank && is_protein {
            CSeq_id::blast_score
        } else if is_protein {
            CSeq_id::fasta_aa_score
        } else {
            CSeq_id::fasta_na_score
        };
        std_list_sort(&mut self.0, &mut |d1, d2| s_defline_compare(d1, d2, rank_func));
    }

    /// Remove the GIs from all deflines.
    pub fn remove_gis(&mut self) {
        for defline in &mut self.0 {
            defline.seqid.retain(|id| !id.is_gi());
        }
    }

    /// Place the defline that has the GI first in the list, if there is one.
    pub fn put_target_gi_first(&mut self, gi: TGi) {
        if gi <= 0 {
            return;
        }
        let found = self.0.iter().position(|defline| defline.seqid.iter().any(|id| matches!(id, CSeq_id::e_Gi(g) if *g == gi)));
        if let Some(i) = found {
            let first_defline = self.0.remove(i);
            self.0.insert(0, first_defline);
        }
    }
}
