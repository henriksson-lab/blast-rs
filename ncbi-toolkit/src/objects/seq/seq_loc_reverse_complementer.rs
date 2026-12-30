//! objects/seq/seq_loc_reverse_complementer
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;

fn s_seq_int_rev_cmp(i: &CSeq_interval) -> CSeq_interval {
    CSeq_interval { strand: Some(reverse(i.strand.unwrap_or(eNa_strand_unknown))), ..i.clone() }
}

fn s_seq_pnt_rev_cmp(pnt: &CSeq_point) -> CSeq_point {
    CSeq_point { strand: Some(reverse(pnt.strand.unwrap_or(eNa_strand_unknown))), ..pnt.clone() }
}

/// Get reverse complement of the seq-loc (?)
pub fn get_reverse_complement(loc: &CSeq_loc) -> Result<CSeq_loc, CException> {
    Ok(match loc {
        // -- reverse is the same.
        CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_) | CSeq_loc::e_Whole(_) => loc.clone(),

        // -- just reverse the strand
        CSeq_loc::e_Int(i) => CSeq_loc::e_Int(s_seq_int_rev_cmp(i)),
        CSeq_loc::e_Pnt(pnt) => CSeq_loc::e_Pnt(s_seq_pnt_rev_cmp(pnt).into()),
        CSeq_loc::e_Packed_pnt(pnts) => {
            let mut rev = pnts.clone();
            rev.strand = Some(reverse(pnts.strand.unwrap_or(eNa_strand_unknown)));
            CSeq_loc::e_Packed_pnt(rev)
        }

        // -- possibly more than one sequence
        // reverse each interval and store them in reverse order
        CSeq_loc::e_Packed_int(ints) => CSeq_loc::e_Packed_int(CPacked_seqint(ints.0.iter().rev().map(s_seq_int_rev_cmp).collect())),
        // reverse each location and store them in reverse order
        CSeq_loc::e_Mix(mix) => {
            let mut rev = mix.0.iter().map(get_reverse_complement).collect::<Result<Vec<_>, _>>()?;
            rev.reverse();
            CSeq_loc::e_Mix(CSeq_loc_mix(rev))
        }
        // reverse each location (no need to reverse order)
        CSeq_loc::e_Equiv(equiv) => CSeq_loc::e_Equiv(CSeq_loc_equiv(equiv.0.iter().map(get_reverse_complement).collect::<Result<_, _>>()?)),

        // -- not supported; the original has code for bonds, but it goes on to this case
        CSeq_loc::e_Bond(_) | CSeq_loc::e_Feat(_) | CSeq_loc::e_not_set => {
            NCBI_THROW!(CException, eUnknown, "CSeq_loc::GetReverseComplement -- unsupported location type")
        }
    })
}
