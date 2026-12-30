//! objtools/readers/descr_mod_apply: modifiers that make descriptors.
//!
//! `CDescrCache` puts descriptors into the nuc-prot set that a bioseq is part of; the ones of alignments never are. It is here
//! `CDescrModApply` itself, and looks for a descriptor each time where the original keeps a pointer to it.
use super::mod_reader::*;
use super::mod_to_enum::*;
use crate::corelib::ncbidiag::eDiag_Error;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seqloc::seq_id::SSeqIdRange;
use crate::objects::*;

fn s_tech_string_to_enum(value: &[u8]) -> Option<CMolInfo_ETech> {
    Some(match value {
        b"?" => CMolInfo::eTech_unknown,
        b"barcode" => CMolInfo::eTech_barcode,
        b"both" => CMolInfo::eTech_both,
        b"compositewgshtgs" => CMolInfo::eTech_composite_wgs_htgs,
        b"concepttrans" => CMolInfo::eTech_concept_trans,
        b"concepttransa" => CMolInfo::eTech_concept_trans_a,
        b"derived" => CMolInfo::eTech_derived,
        b"est" => CMolInfo::eTech_est,
        b"flicdna" => CMolInfo::eTech_fli_cdna,
        b"geneticmap" => CMolInfo::eTech_genemap,
        b"htc" => CMolInfo::eTech_htc,
        b"htgs0" => CMolInfo::eTech_htgs_0,
        b"htgs1" => CMolInfo::eTech_htgs_1,
        b"htgs2" => CMolInfo::eTech_htgs_2,
        b"htgs3" => CMolInfo::eTech_htgs_3,
        b"physicalmap" => CMolInfo::eTech_physmap,
        b"seqpept" => CMolInfo::eTech_seq_pept,
        b"seqpepthomol" => CMolInfo::eTech_seq_pept_homol,
        b"seqpeptoverlap" => CMolInfo::eTech_seq_pept_overlap,
        b"standard" => CMolInfo::eTech_standard,
        b"sts" => CMolInfo::eTech_sts,
        b"survey" => CMolInfo::eTech_survey,
        b"targeted" => CMolInfo::eTech_targeted,
        b"tsa" => CMolInfo::eTech_tsa,
        b"wgs" => CMolInfo::eTech_wgs,
        _ => return None,
    })
}

fn s_completeness_string_to_enum(value: &[u8]) -> Option<CMolInfo_ECompleteness> {
    Some(match value {
        b"complete" => CMolInfo::eCompleteness_complete,
        b"hasleft" => CMolInfo::eCompleteness_has_left,
        b"hasright" => CMolInfo::eCompleteness_has_right,
        b"noends" => CMolInfo::eCompleteness_no_ends,
        b"noleft" => CMolInfo::eCompleteness_no_left,
        b"noright" => CMolInfo::eCompleteness_no_right,
        b"partial" => CMolInfo::eCompleteness_partial,
        _ => return None,
    })
}

/// `CSubSource::NeedsNoText()`
fn needs_no_text(subtype: CSubSource_ESubtype) -> bool {
    [
        CSubSource::eSubtype_germline,
        CSubSource::eSubtype_rearranged,
        CSubSource::eSubtype_transgenic,
        CSubSource::eSubtype_environmental_sample,
        CSubSource::eSubtype_metagenomic,
    ]
    .contains(&subtype)
}

fn s_split_tokenize(s: &[u8], delim: &[u8]) -> Vec<string> {
    NStr::split_views(s, delim, NStr::fSplit_Tokenize).into_iter().map(<[u8]>::to_vec).collect()
}

/// `s_SetPrimerNames()` and `s_SetPrimerSeqs()`, which only differ in the member
fn s_set_primers(values: &[u8], primer_set: &mut CPCRPrimerSet, set: impl Fn(&mut CPCRPrimer, string)) {
    let set_size = primer_set.len();
    let mut it = 0;
    for (i, value) in s_split_tokenize(values, b":").into_iter().enumerate() {
        if NStr::is_blank(&value) {
            continue;
        }
        if i < set_size {
            set(&mut primer_set[it], value);
            it += 1;
        } else {
            let mut primer = CPCRPrimer::default();
            set(&mut primer, value);
            primer_set.push(primer);
        }
    }
}

fn s_set_primer_names(primer_names: &[u8], primer_set: &mut CPCRPrimerSet) {
    s_set_primers(primer_names, primer_set, |p, v| p.name = Some(CPCRPrimerName(v)));
}

fn s_set_primer_seqs(primer_seqs: &[u8], primer_set: &mut CPCRPrimerSet) {
    s_set_primers(primer_seqs, primer_set, |p, v| p.seq = Some(CPCRPrimerSeq(v)));
}

fn s_append_primer_names(r#mod: &[u8], reaction_names: &mut Vec<string>) {
    reaction_names.extend(s_split_tokenize(r#mod, b","));
}

fn s_append_primer_seqs(r#mod: &[u8], reaction_seqs: &mut Vec<string>) {
    let mut seqs = s_split_tokenize(r#mod, b",");
    if seqs.len() > 1 {
        let front = &mut seqs[0];
        if front.first() == Some(&b'(') {
            front.remove(0);
        }
        let back = seqs.last_mut().unwrap();
        if back.last() == Some(&b')') {
            back.pop();
        }
    }
    reaction_seqs.extend(seqs.into_iter().map(|s| s.to_ascii_lowercase()));
}

fn s_is_user_type(user_object: &CUser_object, r#type: &str) -> bool {
    matches!(&user_object.type_, CObject_id::e_Str(s) if s == r#type.as_bytes())
}

fn s_user_field(label: CObject_id, data: CUser_field_C_Data) -> CUser_field {
    CUser_field { label, num: None, data }
}

fn s_str(s: &str) -> CObject_id {
    CObject_id::e_Str(s.as_bytes().to_vec())
}

macro_rules! SET_DESCRIPTOR {
    ($self:ident, $variant:ident) => {
        match $self.x_set_descriptor(|d| matches!(d, CSeqdesc::$variant(_)), || CSeqdesc::$variant(Default::default())) {
            CSeqdesc::$variant(x) => x,
            _ => unreachable!(),
        }
    };
}

pub struct CDescrModApply<'a, 'r> {
    m_Bioseq: &'a mut CBioseq,
    m_fReportError: &'a mut FReportError<'r>,
    m_SkippedMods: &'a mut TModList,
    m_State: &'a mut SDescrModState,
}

/// What `CDescrModApply` and its `CDescrCache` remember between the modifiers of a bioseq
pub struct SDescrModState {
    m_PreserveTaxId: bool,
    m_FirstSubtype: bool,
    m_FirstOrgMod: bool,
    m_FirstPCRReactionSet: bool,
    m_FirstComment: bool,
    m_FirstPubdesc: bool,
}

impl Default for SDescrModState {
    fn default() -> Self {
        SDescrModState { m_PreserveTaxId: false, m_FirstSubtype: true, m_FirstOrgMod: true, m_FirstPCRReactionSet: true, m_FirstComment: true, m_FirstPubdesc: true }
    }
}

impl<'a, 'r> CDescrModApply<'a, 'r> {
    pub fn new(m_Bioseq: &'a mut CBioseq, m_fReportError: &'a mut FReportError<'r>, m_SkippedMods: &'a mut TModList, m_State: &'a mut SDescrModState) -> Self {
        CDescrModApply { m_Bioseq, m_fReportError, m_SkippedMods, m_State }
    }

    pub fn apply(&mut self, mod_entry: TModEntry) -> Result<bool, CException> {
        if self.x_try_bio_source_mod(mod_entry)? {
            return Ok(true);
        }
        match &mod_entry.0[..] {
            b"sra" | b"bioproject" | b"biosample" => self.x_set_db_link(mod_entry),
            b"mol-type" => self.x_set_mol_info_type(mod_entry)?,
            b"completeness" => self.x_set_mol_info_completeness(mod_entry)?,
            b"tech" => self.x_set_mol_info_tech(mod_entry)?,
            b"primary-accession" => self.x_set_tpa_assembly(mod_entry),
            b"secondary-accession" => self.x_set_gb_block_ids(mod_entry),
            b"keyword" => self.x_set_gb_block_keywords(mod_entry),
            b"project" => self.x_set_genome_projects(mod_entry)?,
            b"comment" => self.x_set_comment(mod_entry),
            b"pmid" => self.x_set_pmid(mod_entry)?,
            b"ft-map" | b"ft-mod" => self.x_set_file_track(mod_entry),
            _ => return Ok(false),
        }
        Ok(true)
    }

    fn x_try_bio_source_mod(&mut self, mod_entry: TModEntry) -> Result<bool, CException> {
        let name = &mod_entry.0[..];
        if name == b"location" {
            let value = CModHandler::assert_return_single_value(mod_entry);
            match g_mod_name_genome(&g_get_normalized_mod_val(value)) {
                None => self.x_report_invalid_value(&mod_entry.1[0], "")?,
                genome => self.set_bio_source().genome = genome,
            }
            return Ok(true);
        }

        if name == b"origin" {
            let value = CModHandler::assert_return_single_value(mod_entry);
            match g_mod_name_origin(&g_get_normalized_mod_val(value)) {
                None => self.x_report_invalid_value(&mod_entry.1[0], "")?,
                origin => self.set_bio_source().origin = origin,
            }
            return Ok(true);
        }

        if name == b"focus" {
            let value = CModHandler::assert_return_single_value(mod_entry);
            if NStr::equal_nocase(value, b"true") {
                self.set_bio_source().is_focus = Some(());
            } else if NStr::equal_nocase(value, b"false") {
                self.x_report_invalid_value(&mod_entry.1[0], "")?;
            }
            return Ok(true);
        }

        // check to see if this is a subsource mod
        if let Some(subtype) = g_mod_name_sub_src_subtype(name) {
            self.x_set_subtype(mod_entry, subtype)?;
            return Ok(true);
        }

        if self.x_try_pcr_primer_mod(mod_entry) {
            return Ok(true);
        }

        self.x_try_org_ref_mod(mod_entry)
    }

    fn x_set_subtype(&mut self, mod_entry: TModEntry, subtype: CSubSource_ESubtype) -> Result<(), CException> {
        if subtype == CSubSource::eSubtype_plasmid_name {
            self.set_bio_source().genome = Some(CBioSource::eGenome_plasmid);
        }
        let needs_no_text = needs_no_text(subtype);
        for m in mod_entry.1 {
            let value = m.get_value();
            if needs_no_text && !NStr::equal_nocase(value, b"true") {
                return self.x_report_invalid_value(m, "");
            }
            self.set_subtype().push(CSubSource { subtype, name: value.clone(), attrib: None });
        }
        Ok(())
    }

    fn x_try_pcr_primer_mod(&mut self, mod_entry: TModEntry) -> bool {
        type FAppend = fn(&[u8], &mut Vec<string>);
        type FSet = fn(&[u8], &mut CPCRPrimerSet);
        let (forward, append, set): (bool, FAppend, FSet) = match &mod_entry.0[..] {
            b"fwd-primer-name" => (true, s_append_primer_names, s_set_primer_names),
            b"fwd-primer-seq" => (true, s_append_primer_seqs, s_set_primer_seqs),
            b"rev-primer-name" => (false, s_append_primer_names, s_set_primer_names),
            b"rev-primer-seq" => (false, s_append_primer_seqs, s_set_primer_seqs),
            _ => return false,
        };
        let mut values = Vec::new();
        for m in mod_entry.1 {
            append(m.get_value(), &mut values);
        }

        if forward {
            let pcr_reaction_set = self.set_pcr_primers();
            let num_reactions = pcr_reaction_set.len();
            for (i, reaction_values) in values.iter().enumerate() {
                if i >= num_reactions {
                    pcr_reaction_set.push(Default::default());
                }
                set(reaction_values, pcr_reaction_set[i].forward.get_or_insert_default());
            }
        } else if !values.is_empty() {
            let pcr_reaction_set = self.set_pcr_primers();
            let num_reactions = pcr_reaction_set.len();
            if values.len() <= num_reactions {
                for (reaction_values, reaction) in values.iter().rev().zip(pcr_reaction_set.iter_mut().rev()) {
                    set(reaction_values, reaction.reverse.get_or_insert_default());
                }
            } else {
                pcr_reaction_set.resize_with(values.len(), Default::default);
                for (reaction_values, reaction) in values.iter().zip(pcr_reaction_set.iter_mut()) {
                    set(reaction_values, reaction.reverse.get_or_insert_default());
                }
            }
        }
        true
    }

    fn x_try_org_ref_mod(&mut self, mod_entry: TModEntry) -> Result<bool, CException> {
        match &mod_entry.0[..] {
            b"taxname" => {
                let value = CModHandler::assert_return_single_value(mod_entry);
                let preserve_taxid = self.m_State.m_PreserveTaxId;
                let org = &mut self.set_bio_source().org;
                org.taxname = Some(value.clone());
                if !preserve_taxid && org.get_tax_id() != 0 {
                    // clear taxid if it does not occur in this modifier set
                    org.set_tax_id(0);
                }
            }
            b"taxid" => {
                let value = CModHandler::assert_return_single_value(mod_entry);
                let Ok(taxid) = NStr::string_to_int(value, 0, 10) else {
                    self.x_report_invalid_value(&mod_entry.1[0], "Integer value expected.")?;
                    return Ok(true);
                };
                self.set_bio_source().org.set_tax_id(taxid);
                self.m_State.m_PreserveTaxId = true;
            }
            b"common" => {
                let value = CModHandler::assert_return_single_value(mod_entry);
                self.set_bio_source().org.common = Some(value.clone());
            }
            b"dbxref" => self.x_set_dbxref(mod_entry),
            _ => return self.x_try_org_name_mod(mod_entry),
        }
        Ok(true)
    }

    fn x_set_dbxref(&mut self, mod_entry: TModEntry) {
        let dbtags = mod_entry.1.iter().map(|m| {
            let value = m.get_value();
            let (database, tag) = match value.iter().position(|&c| c == b':') {
                Some(colon_pos) if colon_pos < value.len() - 1 => (value[..colon_pos].to_vec(), value[colon_pos + 1..].to_vec()),
                _ => (b"?".to_vec(), value.clone()),
            };
            CDbtag { db: database, tag: CObject_id::e_Str(tag) }
        });
        self.set_bio_source().org.db = Some(dbtags.collect());
    }

    fn x_try_org_name_mod(&mut self, mod_entry: TModEntry) -> Result<bool, CException> {
        let name = &mod_entry.0[..];
        match name {
            b"lineage" => {
                let value = CModHandler::assert_return_single_value(mod_entry);
                self.set_orgname().lineage = Some(value.clone());
            }
            b"division" => {
                let value = CModHandler::assert_return_single_value(mod_entry);
                self.set_orgname().div = Some(value.clone());
            }
            // check for gcode, mgcode, pgcode
            b"gcode" | b"mgcode" | b"pgcode" => {
                let value = CModHandler::assert_return_single_value(mod_entry);
                let Ok(code) = NStr::string_to_int(value, 0, 10) else {
                    self.x_report_invalid_value(&mod_entry.1[0], "Integer value expected.")?;
                    return Ok(true);
                };
                let orgname = self.set_orgname();
                match name {
                    b"gcode" => orgname.gcode = Some(code),
                    b"mgcode" => orgname.mgcode = Some(code),
                    _ => orgname.pgcode = Some(code),
                }
            }
            _ => {
                // check for orgmod
                let Some(subtype) = g_mod_name_org_subtype(name) else { return Ok(false) };
                self.x_set_org_mod(mod_entry, subtype);
            }
        }
        Ok(true)
    }

    fn x_set_org_mod(&mut self, mod_entry: TModEntry, subtype: COrgMod_ESubtype) {
        for m in mod_entry.1 {
            self.set_org_mods().push(COrgMod { subtype, subname: m.get_value().clone(), attrib: None });
        }
    }

    fn x_set_db_link(&mut self, mod_entry: TModEntry) {
        let label = match &mod_entry.0[..] {
            b"sra" => "Sequence Read Archive",
            b"biosample" => "BioSample",
            _ => "BioProject",
        };
        self.x_set_db_link_field(label, mod_entry);
    }

    /// The values of all modifiers of the name, which are lists themselves
    fn x_split_values(mod_entry: TModEntry) -> Vec<string> {
        mod_entry.1.iter().flat_map(|m| s_split_tokenize(m.get_value(), b",; \t")).collect()
    }

    fn x_set_db_link_field(&mut self, label: &str, mod_entry: TModEntry) {
        let value_list = Self::x_split_values(mod_entry);
        if value_list.is_empty() {
            return;
        }
        Self::x_set_db_link_field_vals(label, value_list, self.set_db_link());
    }

    fn x_set_db_link_field_vals(label: &str, vals: Vec<string>, dblink: &mut CUser_object) {
        let data = CUser_field_C_Data::e_Strs(vals);
        let field = dblink.data.iter_mut().find(|f| matches!(&f.label, CObject_id::e_Str(s) if NStr::equal_nocase(s, label.as_bytes())));
        match field {
            Some(field) => field.data = data,
            None => dblink.data.push(s_user_field(s_str(label), data)),
        }
    }

    fn x_set_mol_info_type(&mut self, mod_entry: TModEntry) -> Result<(), CException> {
        let value = CModHandler::assert_return_single_value(mod_entry);
        match g_biomol_string_to_enum(&g_get_normalized_mod_val(value)) {
            None => return self.x_report_invalid_value(&mod_entry.1[0], ""),
            biomol => self.set_mol_info().biomol = biomol,
        }
        Ok(())
    }

    fn x_set_mol_info_tech(&mut self, mod_entry: TModEntry) -> Result<(), CException> {
        let value = CModHandler::assert_return_single_value(mod_entry);
        match s_tech_string_to_enum(&g_get_normalized_mod_val(value)) {
            None => return self.x_report_invalid_value(&mod_entry.1[0], ""),
            tech => self.set_mol_info().tech = tech,
        }
        Ok(())
    }

    fn x_set_mol_info_completeness(&mut self, mod_entry: TModEntry) -> Result<(), CException> {
        let value = CModHandler::assert_return_single_value(mod_entry);
        match s_completeness_string_to_enum(&g_get_normalized_mod_val(value)) {
            None => return self.x_report_invalid_value(&mod_entry.1[0], ""),
            completeness => self.set_mol_info().completeness = completeness,
        }
        Ok(())
    }

    fn x_set_file_track(&mut self, mod_entry: TModEntry) {
        let label = if mod_entry.0 == b"ft-map" { "Map-FileTrackURL" } else { "BaseModification-FileTrackURL" };
        for m in mod_entry.1 {
            let field = CUser_field { label: s_str(label), num: Some(1), data: CUser_field_C_Data::e_Str(m.get_value().clone()) };
            self.set_user("FileTrack").data.push(field);
        }
    }

    fn x_set_tpa_assembly(&mut self, mod_entry: TModEntry) {
        let accession_list = Self::x_split_values(mod_entry);
        if accession_list.is_empty() {
            return;
        }
        let make_user_field = |accession| {
            let subfield = s_user_field(s_str("accession"), CUser_field_C_Data::e_Str(accession));
            s_user_field(CObject_id::e_Id(0), CUser_field_C_Data::e_Fields(vec![subfield]))
        };
        self.set_user("TpaAssembly").data = accession_list.into_iter().map(make_user_field).collect();
    }

    /// Accessions, with the ranges written out; also for `CModAdder::x_SetHist()`
    pub(super) fn x_id_list(mod_entry: TModEntry) -> Vec<string> {
        let mut id_list = Vec::new();
        for value in Self::x_split_values(mod_entry) {
            match SSeqIdRange::new(&value) {
                Ok(idrange) => id_list.extend(idrange.iter()),
                Err(_) => id_list.push(value),
            }
        }
        id_list
    }

    fn x_set_gb_block_ids(&mut self, mod_entry: TModEntry) {
        self.set_gb_block().extra_accessions = Some(Self::x_id_list(mod_entry));
    }

    fn x_set_gb_block_keywords(&mut self, mod_entry: TModEntry) {
        let value_list = Self::x_split_values(mod_entry);
        if value_list.is_empty() {
            return;
        }
        self.set_gb_block().keywords = Some(value_list);
    }

    fn x_set_genome_projects(&mut self, mod_entry: TModEntry) -> Result<(), CException> {
        let mut id_list = Vec::new();
        for m in mod_entry.1 {
            let value_sublist = s_split_tokenize(m.get_value(), b",; \t");
            match value_sublist.iter().map(|val| NStr::string_to_uint(val, 0, 10).map(|id| id as i32)).collect::<Result<Vec<_>, _>>() {
                Ok(id_sublist) => id_list.extend(id_sublist),
                Err(_) => self.x_report_invalid_value(m, "")?,
            }
        }
        if id_list.is_empty() {
            return Ok(());
        }
        let make_user_field = |id| {
            let subfields = vec![s_user_field(s_str("ProjectID"), CUser_field_C_Data::e_Int(id)), s_user_field(s_str("ParentID"), CUser_field_C_Data::e_Int(0))];
            s_user_field(CObject_id::e_Id(0), CUser_field_C_Data::e_Fields(subfields))
        };
        self.set_user("GenomeProjectsDB").data = id_list.into_iter().map(make_user_field).collect();
        Ok(())
    }

    fn x_set_comment(&mut self, mod_entry: TModEntry) {
        for m in mod_entry.1 {
            self.add_comment(m.get_value().clone());
        }
    }

    fn x_set_pmid(&mut self, mod_entry: TModEntry) -> Result<(), CException> {
        for m in mod_entry.1 {
            match NStr::string_to_int(m.get_value(), 0, 10) {
                Ok(pmid) => self.add_pubdesc(CPubdesc { pub_: CPub_equiv(vec![CPub::e_Pmid(CPubMedId(pmid as _))]), ..Default::default() }),
                Err(_) => self.x_report_invalid_value(&mod_entry.1[0], "Expected integer value.")?,
            }
        }
        Ok(())
    }

    fn x_report_invalid_value(&mut self, mod_data: &CModData, add_msg: &str) -> Result<(), CException> {
        let mut msg = [&b"Invalid value: "[..], mod_data.get_name(), b"=", mod_data.get_value(), b"."].concat();
        if !add_msg.is_empty() {
            msg.push(b' ');
            msg.extend_from_slice(add_msg.as_bytes());
        }
        (self.m_fReportError)(mod_data, &msg, eDiag_Error)?;
        self.m_SkippedMods.push(mod_data.clone());
        Ok(())
    }

    // CDescrCache

    fn set_descr(&mut self) -> &mut Vec<CSeqdesc> {
        &mut self.m_Bioseq.descr.get_or_insert_default().0
    }

    /// `SetPubdesc()`, with what the caller puts into it
    fn add_pubdesc(&mut self, pubdesc: CPubdesc) {
        if std::mem::take(&mut self.m_State.m_FirstPubdesc)
            && let Some(descr) = &mut self.m_Bioseq.descr
        {
            // s_EmptyAfterRemovingPMID
            descr.0.retain_mut(|d| {
                let CSeqdesc::e_Pub(pub_desc) = d else { return true };
                pub_desc.pub_.0.retain(|p| !matches!(p, CPub::e_Pmid(_)));
                !pub_desc.pub_.0.is_empty()
            });
        }
        self.set_descr().push(CSeqdesc::e_Pub(pubdesc));
    }

    /// `SetComment()`, with its text
    fn add_comment(&mut self, comment: string) {
        if std::mem::take(&mut self.m_State.m_FirstComment)
            && let Some(descr) = &mut self.m_Bioseq.descr
        {
            descr.0.retain(|d| !matches!(d, CSeqdesc::e_Comment(_)));
        }
        self.set_descr().push(CSeqdesc::e_Comment(comment));
    }

    fn set_db_link(&mut self) -> &mut CUser_object {
        self.set_user("DBLink")
    }

    /// `SetFileTrack()`, `SetTpaAssembly()`, `SetGenomeProjects()`
    fn set_user(&mut self, r#type: &str) -> &mut CUser_object {
        let desc = self.x_set_descriptor(
            |d| matches!(d, CSeqdesc::e_User(u) if s_is_user_type(u, r#type)),
            || CSeqdesc::e_User(CUser_object { type_: s_str(r#type), ..Default::default() }),
        );
        match desc {
            CSeqdesc::e_User(u) => u,
            _ => unreachable!(),
        }
    }

    fn set_gb_block(&mut self) -> &mut CGB_block {
        SET_DESCRIPTOR!(self, e_Genbank)
    }

    fn set_mol_info(&mut self) -> &mut CMolInfo {
        SET_DESCRIPTOR!(self, e_Molinfo)
    }

    fn set_bio_source(&mut self) -> &mut CBioSource {
        SET_DESCRIPTOR!(self, e_Source)
    }

    fn set_orgname(&mut self) -> &mut COrgName {
        self.set_bio_source().org.orgname.get_or_insert_default()
    }

    fn set_subtype(&mut self) -> &mut Vec<CSubSource> {
        let first = std::mem::take(&mut self.m_State.m_FirstSubtype);
        let subtype = self.set_bio_source().subtype.get_or_insert_default();
        if first {
            subtype.clear();
        }
        subtype
    }

    fn set_org_mods(&mut self) -> &mut Vec<COrgMod> {
        let first = std::mem::take(&mut self.m_State.m_FirstOrgMod);
        let org_mods = self.set_orgname().mod_.get_or_insert_default();
        if first {
            org_mods.clear();
        }
        org_mods
    }

    fn set_pcr_primers(&mut self) -> &mut CPCRReactionSet {
        let first = std::mem::take(&mut self.m_State.m_FirstPCRReactionSet);
        let pcr_reaction_set = self.set_bio_source().pcr_primers.get_or_insert_default();
        if first {
            pcr_reaction_set.clear();
        }
        pcr_reaction_set
    }

    fn x_set_descriptor(&mut self, verify: impl Fn(&CSeqdesc) -> bool, create: impl Fn() -> CSeqdesc) -> &mut CSeqdesc {
        let descr = self.set_descr();
        let at = descr.iter().position(verify).unwrap_or_else(|| {
            descr.push(create());
            descr.len() - 1
        });
        &mut descr[at]
    }
}
