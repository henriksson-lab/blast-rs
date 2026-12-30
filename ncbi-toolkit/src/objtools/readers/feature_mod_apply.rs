//! objtools/readers/feature_mod_apply: modifiers that make features.
use super::mod_reader::*;
use crate::corelib::ncbidiag::eDiag_Warning;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiutil::find_best_choice;
use crate::objects::*;

/// The bioseq, the reports and the skipped modifiers are passed with each call.
pub struct CFeatModApply;

impl CFeatModApply {
    pub fn apply(mod_entry: TModEntry, bioseq: &mut CBioseq, report_error: &mut FReportError, skipped_mods: &mut TModList) -> Result<bool, CException> {
        // A nucleotide sequence cannot have protein feature annotations
        let protein_quals: [&[u8]; 4] = [b"protein-desc", b"protein", b"ec-number", b"activity"];
        if bioseq.is_na() && protein_quals.contains(&&mod_entry.0[..]) {
            if let Some(mod_data) = mod_entry.1.first() {
                let msg = [&b"Cannot apply protein modifier to nucleotide sequence. The following modifier will be ignored: "[..], mod_data.get_name()].concat();
                report_error(mod_data, &msg, eDiag_Warning)?;
                skipped_mods.extend_from_slice(mod_entry.1);
                return Ok(true);
            }
        }
        Ok(Self::x_try_prot_ref_mod(mod_entry, bioseq))
    }

    fn x_try_prot_ref_mod(mod_entry: TModEntry, bioseq: &mut CBioseq) -> bool {
        let values = || mod_entry.1.iter().map(|m| m.get_value().clone()).collect();
        match &mod_entry.0[..] {
            b"protein-desc" => Self::x_set_protein(bioseq).desc = Some(CModHandler::assert_return_single_value(mod_entry).clone()),
            b"protein" => Self::x_set_protein(bioseq).name = Some(values()),
            b"ec-number" => Self::x_set_protein(bioseq).ec = Some(values()),
            b"activity" => Self::x_set_protein(bioseq).activity = Some(values()),
            _ => return false,
        }
        true
    }

    /// The data of the first protein feature, which `m_pProtein` keeps
    fn x_set_protein(bioseq: &mut CBioseq) -> &mut CProt_ref {
        let is_prot = |f: &CSeq_feat| matches!(f.data, CSeqFeatData::e_Prot(_));
        let found = bioseq.annot.iter().flatten().any(|a| matches!(&a.data, CSeq_annot_C_Data::e_Ftable(t) if t.iter().any(is_prot)));
        if !found {
            let feat_loc = Self::x_get_whole_seq_loc(bioseq);
            Self::x_create_seqfeat(CSeqFeatData::e_Prot(Default::default()), feat_loc, bioseq);
        }
        for annot in bioseq.annot.iter_mut().flatten() {
            if let CSeq_annot_C_Data::e_Ftable(ftable) = &mut annot.data {
                for f in ftable {
                    if let CSeqFeatData::e_Prot(prot) = &mut f.data {
                        return prot;
                    }
                }
            }
        }
        unreachable!("the feature was just added")
    }

    fn x_get_whole_seq_loc(bioseq: &CBioseq) -> CSeq_loc {
        match find_best_choice(&bioseq.id, |id| id.best_rank_score()) {
            Some(seq_id) => CSeq_loc::e_Whole(seq_id.clone()),
            None => Default::default(),
        }
    }

    fn x_create_seqfeat(data: CSeqFeatData, location: CSeq_loc, bioseq: &mut CBioseq) {
        let seqfeat = CSeq_feat { data, location, ..Default::default() };
        bioseq.annot.get_or_insert_default().push(CSeq_annot { data: CSeq_annot_C_Data::e_Ftable(vec![seqfeat]), ..Default::default() });
    }
}
