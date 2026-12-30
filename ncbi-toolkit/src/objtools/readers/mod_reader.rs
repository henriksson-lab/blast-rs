//! objtools/readers/mod_reader: finds the modifiers, `[name=value]`, of a title, and applies them to its sequence.
//!
//! Left out, as BLAST uses modifiers only for alignment files: modifiers that are to be excluded or ignored, other ways than
//! `eAppendReplace` to add to modifiers that are there, attributes, the message about those applied, and calls without a function
//! for reports, which throw `CModReaderException`.
use super::descr_mod_apply::{CDescrModApply, SDescrModState};
use super::feature_mod_apply::CFeatModApply;
use super::mod_to_enum::*;
use super::reader_exception::CObjReaderParseException;
use crate::corelib::NPOS;
use crate::corelib::ncbidiag::{EDiagSev, eDiag_Error, eDiag_Info, eDiag_Warning, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::*;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug, Default)]
pub struct CModData {
    m_name: string,
    m_value: string,
}

impl CModData {
    pub fn new(name: &[u8], value: &[u8]) -> Self {
        CModData { m_name: name.to_vec(), m_value: value.to_vec() }
    }
    pub fn get_name(&self) -> &string {
        &self.m_name
    }
    pub fn get_value(&self) -> &string {
        &self.m_value
    }
}

pub type TModList = Vec<CModData>;
pub type TMods = BTreeMap<string, TModList>;
/// The canonical name and the modifiers
pub type TModEntry<'a> = (&'a string, &'a TModList);
/// The modifier, the message and its severity. The subcode of the original is only for listeners.
pub type FReportError<'a> = dyn FnMut(&CModData, &[u8], EDiagSev) -> Result<(), CException> + 'a;

/// `s_ModNameMap`
fn s_mod_name_map(name: &[u8]) -> Option<&'static [u8]> {
    Some(match name {
        b"top" => b"topology",
        b"mol" => b"molecule",
        b"moltype" => b"mol-type",
        b"fwd-pcr-primer-name" | b"fwd-pcr-primer-names" | b"fwd-primer-names" => b"fwd-primer-name",
        b"fwd-pcr-primer-seq" | b"fwd-pcr-primer-seqs" | b"fwd-primer-seqs" => b"fwd-primer-seq",
        b"rev-pcr-primer-name" | b"rev-pcr-primer-names" | b"rev-primer-names" => b"rev-primer-name",
        b"rev-pcr-primer-seq" | b"rev-pcr-primer-seqs" | b"rev-primer-seqs" => b"rev-primer-seq",
        b"org" | b"organism" => b"taxname",
        b"div" => b"division",
        b"notes" => b"note",
        b"completedness" => b"completeness",
        b"gene-syn" | b"genesyn" | b"genesynonym" => b"gene-synonym",
        b"prot" => b"protein",
        b"prot-desc" => b"protein-desc",
        b"function" => b"activity",
        b"secondary" | b"secondary-accessions" => b"secondary-accession",
        b"keywords" => b"keyword",
        b"primary" | b"primary-accessions" => b"primary-accession",
        b"projects" => b"project",
        b"db-xref" => b"dbxref",
        b"pubmed" => b"pmid",
        b"ft-url-mod" => b"ft-mod",
        b"ft-url" => b"ft-map",
        b"geo-loc-name" => b"country",
        _ => return None,
    })
}

const sm_DeprecatedModifiers: [&[u8]; 10] =
    [b"dosage", b"transposon-name", b"plastid-name", b"insertion-seq-name", b"old-lineage", b"old-name", b"gene", b"gene-synonym", b"allele", b"locus-tag"];

const sm_MultipleValuesForbidden: [&[u8]; 20] = [
    b"topology", // Seq-inst
    b"molecule",
    b"strand",
    b"gene", // Gene-ref
    b"allele",
    b"locus-tag",
    b"protein-desc", // Protein-ref
    b"mol-type",     // MolInfo descriptor
    b"tech",
    b"completeness",
    b"location", // Biosource descriptor
    b"origin",
    b"focus",
    b"taxname", // Biosource - Org-ref
    b"common",
    b"lineage", // Biosource - Org-ref - OrgName
    b"division",
    b"gcode",
    b"mgcode",
    b"pgcode",
];

#[derive(Default)]
pub struct CModHandler {
    m_Mods: TMods,
}

impl CModHandler {
    /// Returns the modifiers that were rejected.
    pub fn add_mods(&mut self, mods: &TModList, post_message: &mut FReportError) -> Result<TModList, CException> {
        let mut rejected_mods = TModList::new();
        let mut current_set = BTreeSet::new();
        let mut accepted_mods = TMods::new();
        let mut conflicting_mods = TMods::new();

        for m in mods {
            let canonical_name = Self::get_canonical_name(m.get_name());
            let allow_multiple_values = Self::x_multiple_values_allowed(&canonical_name);

            if Self::x_is_deprecated(&canonical_name) {
                let message = [&b"Use of the following modifier in a sequence file is discouraged and the information will be ignored: "[..], m.get_name(), b"."].concat();
                post_message(m, &message, eDiag_Warning)?;
                rejected_mods.push(m.clone());
                continue;
            }

            if !current_set.insert(canonical_name.clone()) {
                if accepted_mods.get(&canonical_name).is_some_and(|a| NStr::equal_nocase(a[0].get_value(), m.get_value())) {
                    let msg = [&b"Duplicated modifier value detected, ignoring duplicate, no action required: "[..], m.get_name(), b"=", m.get_value(), b"."].concat();
                    post_message(m, &msg, eDiag_Warning)?;
                    continue;
                } else if !allow_multiple_values {
                    let msg = [&b"Conflicting modifiers detected. Provide one modifier with one value for: "[..], m.get_name(), b"."].concat();
                    if let Some(accepted) = accepted_mods.remove(&canonical_name) {
                        conflicting_mods.insert(canonical_name.clone(), accepted);
                    }
                    conflicting_mods.entry(canonical_name).or_default().push(m.clone());
                    post_message(&CModData::new(m.get_name(), b""), &msg, eDiag_Error)?;
                    continue;
                }
            }

            accepted_mods.entry(canonical_name).or_default().push(m.clone());
        }

        rejected_mods.extend(conflicting_mods.into_values().flatten());
        self.x_save_mods(accepted_mods);
        Ok(rejected_mods)
    }

    fn x_save_mods(&mut self, mods: TMods) {
        for (canonical_name, list) in mods {
            let multiple = Self::x_multiple_values_allowed(&canonical_name);
            let dest_mod_list = self.m_Mods.entry(canonical_name).or_default();
            if !multiple {
                dest_mod_list.clear();
            }
            dest_mod_list.extend(list);
        }
    }

    fn x_multiple_values_allowed(canonical_name: &[u8]) -> bool {
        !sm_MultipleValuesForbidden.contains(&canonical_name)
    }

    pub fn get_mods(&self) -> &TMods {
        &self.m_Mods
    }

    pub fn assert_return_single_value(mod_entry: TModEntry<'_>) -> &string {
        debug_assert!(mod_entry.1.len() == 1);
        mod_entry.1[0].get_value()
    }

    pub fn get_canonical_name(name: &[u8]) -> string {
        let normalized_name = Self::x_get_normalized_string(name);
        match s_mod_name_map(&normalized_name) {
            Some(canonical) => canonical.to_vec(),
            None => normalized_name,
        }
    }

    fn x_is_deprecated(canonical_name: &[u8]) -> bool {
        sm_DeprecatedModifiers.contains(&canonical_name)
    }

    fn x_get_normalized_string(name: &[u8]) -> string {
        let is_separator = |c: u8| c == b'-' || c == b'_' || c == b' ';
        let mut normalized = NStr::truncate_spaces(&name.to_ascii_lowercase()).to_vec();
        normalized.dedup_by(|b, a| is_separator(*a) && is_separator(*b));
        for c in &mut normalized {
            if is_separator(*c) {
                *c = b'-';
            }
        }
        normalized
    }
}

pub struct CModAdder;

impl CModAdder {
    /// Returns the modifiers that were skipped.
    pub fn apply(mod_handler: &CModHandler, bioseq: &mut CBioseq, post_message: &mut FReportError) -> Result<TModList, CException> {
        let mut skipped_mods = TModList::new();
        let mut state = SDescrModState::default();

        for mod_entry in mod_handler.get_mods() {
            if CDescrModApply::new(bioseq, post_message, &mut skipped_mods, &mut state).apply(mod_entry)? {
                match &mod_entry.0[..] {
                    b"secondary-accession" => Self::x_set_hist(mod_entry, &mut bioseq.inst)?,
                    // mol-type appears before molecule in the default-ordered
                    // map keys. Therefore, if both mol-type and molecule are
                    // specified, molecule will take precedence over (or, more precisly, overwrite)
                    // the information extracted from mol-type when setting Seq-inst::mol
                    b"mol-type" => Self::x_set_molecule_from_mol_type(mod_entry, &mut bioseq.inst),
                    _ => {}
                }
                continue;
            }
            if Self::x_try_seq_inst_mod(mod_entry, &mut bioseq.inst, &mut skipped_mods, post_message)?
                || CFeatModApply::apply(mod_entry, bioseq, post_message, &mut skipped_mods)?
            {
                continue;
            }

            // Report unrecognised modifier
            skipped_mods.extend_from_slice(mod_entry.1);
            for mod_data in mod_entry.1 {
                let msg = [&b"Unrecognized modifier: "[..], mod_data.get_name(), b"."].concat();
                post_message(mod_data, &msg, eDiag_Warning)?;
            }
        }
        Ok(skipped_mods)
    }

    fn x_report_invalid_value(mod_data: &CModData, skipped_mods: &mut TModList, post_message: &mut FReportError) -> Result<(), CException> {
        let msg = [&b"Invalid value: "[..], mod_data.get_name(), b"=", mod_data.get_value(), b"."].concat();
        post_message(mod_data, &msg, eDiag_Error)?;
        skipped_mods.push(mod_data.clone());
        Ok(())
    }

    /// With `x_SetStrand()`, `x_SetMolecule()` and `x_SetTopology()`
    fn x_try_seq_inst_mod(mod_entry: TModEntry, seq_inst: &mut CSeq_inst, skipped_mods: &mut TModList, post_message: &mut FReportError) -> Result<bool, CException> {
        let value = || g_get_normalized_mod_val(CModHandler::assert_return_single_value(mod_entry));
        match &mod_entry.0[..] {
            b"strand" => {
                seq_inst.strand = Some(match &value()[..] {
                    b"single" => CSeq_inst::eStrand_ss,
                    b"double" => CSeq_inst::eStrand_ds,
                    b"mixed" => CSeq_inst::eStrand_mixed,
                    b"other" => CSeq_inst::eStrand_other,
                    _ => {
                        Self::x_report_invalid_value(&mod_entry.1[0], skipped_mods, post_message)?;
                        return Ok(true);
                    }
                });
            }
            b"molecule" => {
                seq_inst.mol = match &value()[..] {
                    b"dna" => CSeq_inst::eMol_dna,
                    b"rna" => CSeq_inst::eMol_rna,
                    b"aa" => CSeq_inst::eMol_aa,
                    b"na" => CSeq_inst::eMol_na,
                    b"other" => CSeq_inst::eMol_other,
                    _ => {
                        Self::x_report_invalid_value(&mod_entry.1[0], skipped_mods, post_message)?;
                        return Ok(true);
                    }
                };
            }
            b"topology" => {
                seq_inst.topology = Some(match &value()[..] {
                    b"linear" => CSeq_inst::eTopology_linear,
                    b"circular" => CSeq_inst::eTopology_circular,
                    b"tandem" => CSeq_inst::eTopology_tandem,
                    b"other" => CSeq_inst::eTopology_other,
                    _ => {
                        Self::x_report_invalid_value(&mod_entry.1[0], skipped_mods, post_message)?;
                        return Ok(true);
                    }
                });
            }
            // Note that we do not check for the 'secondary-accession' modifier here.
            // secondary-accession also modifies the GB_block descriptor
            // The check for secondary-accession and any resulting call
            // to x_SetHist is performed before x_TrySeqInstMod
            // is invoked.
            _ => return Ok(false),
        }
        Ok(true)
    }

    fn x_set_molecule_from_mol_type(mod_entry: TModEntry, seq_inst: &mut CSeq_inst) {
        let value = CModHandler::assert_return_single_value(mod_entry);
        // No need to report an error here.
        // The error is reported in x_SetMolInfoType
        if let Some(biomol) = g_biomol_string_to_enum(&g_get_normalized_mod_val(value)) {
            seq_inst.mol = g_biomol_enum_to_mol_enum(biomol);
        }
    }

    fn x_set_hist(mod_entry: TModEntry, seq_inst: &mut CSeq_inst) -> Result<(), CException> {
        let id_list = CDescrModApply::x_id_list(mod_entry);
        if id_list.is_empty() {
            return Ok(());
        }
        let secondary_ids = id_list.iter().map(|id_string| CSeq_id::from_string(id_string, CSeq_id::fParse_AnyRaw)).collect::<Result<_, _>>()?;
        seq_inst.hist.get_or_insert_default().replaces.get_or_insert_default().ids = secondary_ids;
        Ok(())
    }
}

/// `CDefaultModErrorReporter`, without a listener for the messages, which BLAST has none of
pub fn default_mod_error_reporter(_mod: &CModData, msg: &[u8], sev: EDiagSev) -> Result<(), CException> {
    if sev == eDiag_Info {
        return Ok(());
    }
    if sev == eDiag_Warning {
        err_post(eDiag_Warning, msg);
        return Ok(());
    }
    crate::NCBI_THROW2!(CObjReaderParseException, eFormat, msg, 0);
}

pub struct CTitleParser;

impl CTitleParser {
    /// Returns the modifiers of the title and the rest of it.
    pub fn apply(title: &[u8]) -> (TModList, string) {
        let mut mods = TModList::new();
        let mut remainder = string::new();
        let mut append = |text: &[u8]| {
            let text = NStr::truncate_spaces(text);
            if !text.is_empty() {
                if !remainder.is_empty() {
                    remainder.push(b' ');
                }
                remainder.extend_from_slice(text);
            }
        };

        let mut start_pos = 0;
        while start_pos < title.len() {
            let (mut lb_pos, mut end_pos, mut eq_pos) = (start_pos, 0, 0);
            if !Self::x_find_brackets(title, &mut lb_pos, &mut end_pos, &mut eq_pos) {
                append(&title[start_pos..]);
                break;
            }
            if eq_pos < end_pos {
                if lb_pos > start_pos {
                    append(&title[start_pos..lb_pos]);
                }
                let name = NStr::truncate_spaces(&title[lb_pos + 1..eq_pos]);
                let value = NStr::truncate_spaces(&title[eq_pos + 1..end_pos]);
                mods.push(CModData::new(name, value));
            }
            start_pos = end_pos + 1;
        }
        (mods, remainder)
    }

    pub fn has_mods(title: &[u8]) -> bool {
        let mut start_pos = 0;
        while start_pos < title.len() {
            let (mut lb_pos, mut end_pos, mut eq_pos) = (start_pos, 0, 0);
            if !Self::x_find_brackets(title, &mut lb_pos, &mut end_pos, &mut eq_pos) {
                return false;
            }
            if eq_pos < end_pos {
                return true;
            }
            start_pos = end_pos + 1;
        }
        false
    }

    fn x_find_brackets(line: &[u8], start: &mut usize, stop: &mut usize, eq_pos: &mut usize) -> bool {
        // Copied from CSourceModParser
        let mut i = *start;
        *eq_pos = NPOS;
        let mut num_unmatched_left_brackets = 0;
        while i < line.len() {
            match line[i] {
                b'[' => {
                    num_unmatched_left_brackets += 1;
                    if num_unmatched_left_brackets == 1 {
                        *start = i;
                    }
                }
                b'=' => {
                    if num_unmatched_left_brackets > 0 && *eq_pos == NPOS {
                        *eq_pos = i;
                    }
                }
                b']' => {
                    if num_unmatched_left_brackets == 1 {
                        *stop = i;
                        return *eq_pos < *stop;
                    } else if num_unmatched_left_brackets == 0 {
                        return false;
                    }
                    num_unmatched_left_brackets -= 1;
                }
                _ => {}
            }
            i += 1;
        }
        false
    }
}
