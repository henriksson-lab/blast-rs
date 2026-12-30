//! objmgr/util/autodef_mod_combo: a combination of modifiers, and the description of a source with them.
//!
//! Left out, as BLAST never calls them: the groups of sources, and everything that needs them (`AddSource`, `ExpandByAnyPresent`,
//! comparison of combinations, lists of available modifiers). The list of groups is always empty here, so that `AddQual` only
//! adds the modifier.
use super::autodef_available_modifier::CAutoDefAvailableModifier;
use super::autodef_options::*;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::{NStr, find, find_str};
use crate::corelib::{NPOS, string};
use crate::objects::seqfeat::*;
use crate::serial::CUnassignedMember;
use std::collections::BTreeSet;

#[derive(Clone, Copy, PartialEq, Eq)]
enum EInfluenzaType {
    eNotInfluenza,
    eInfluenzaA,
    eInfluenzaB,
    eInfluenzaC,
    eInfluenzaD,
}
use EInfluenzaType::*;

/// The original has maps to a flag that is always true
type TExtraOrgMods = BTreeSet<COrgMod_ESubtype>;
type TExtraSubSrcs = BTreeSet<CSubSource_ESubtype>;

pub struct CAutoDefModifierCombo {
    m_SubSources: Vec<CSubSource_ESubtype>,
    m_OrgMods: Vec<COrgMod_ESubtype>,
    /// (IsOrgMod, subtype)
    m_Modifiers: Vec<(bool, i32)>,
    m_UseModifierLabels: bool,
    m_MaxModifiers: i32,
    m_AllowModAtEndOfTaxname: bool,
    m_KeepCountryText: bool,
    m_ExcludeSpOrgs: bool,
    m_ExcludeCfOrgs: bool,
    m_ExcludeNrOrgs: bool,
    m_ExcludeAffOrgs: bool,
    m_KeepParen: bool,
    m_KeepAfterSemicolon: bool,
    m_HIVCloneIsolateRule: THIVRule,
}

struct SPreferredQual {
    subtype: i32,
    is_orgmod: bool,
}

static s_PreferredList: [SPreferredQual; 34] = [
    SPreferredQual { subtype: CSubSource::eSubtype_transgenic, is_orgmod: false },
    SPreferredQual { subtype: COrgMod::eSubtype_culture_collection, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_strain, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_isolate, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_cultivar, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_specimen_voucher, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_ecotype, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_serotype, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_breed, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_bio_material, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_biotype, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_biovar, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_chemovar, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_pathovar, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_serogroup, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_serovar, is_orgmod: true },
    SPreferredQual { subtype: COrgMod::eSubtype_substrain, is_orgmod: true },
    SPreferredQual { subtype: CSubSource::eSubtype_plasmid_name, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_endogenous_virus_name, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_clone, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_haplotype, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_cell_line, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_chromosome, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_country, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_dev_stage, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_genotype, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_haplogroup, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_linkage_group, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_map, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_pop_variant, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_segment, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_subclone, is_orgmod: false },
    SPreferredQual { subtype: CSubSource::eSubtype_other, is_orgmod: false },
    SPreferredQual { subtype: COrgMod::eSubtype_other, is_orgmod: true },
];

fn s_starts_with_nocase(str: &[u8], start: &[u8]) -> bool {
    str.len() >= start.len() && str[..start.len()].eq_ignore_ascii_case(start)
}

fn s_get_taxname(bsrc: &CBioSource) -> Result<&string, CException> {
    CUnassignedMember::get(&bsrc.org.taxname, "COrg_ref::GetTaxname()", "NCBI-Organism::Org-ref.taxname")
}

fn s_get_mods(bsrc: &CBioSource) -> impl Iterator<Item = &COrgMod> {
    bsrc.org.orgname.iter().flat_map(|x| &x.mod_).flatten()
}

fn s_get_subtypes(bsrc: &CBioSource) -> impl Iterator<Item = &CSubSource> {
    bsrc.subtype.iter().flatten()
}

impl Default for CAutoDefModifierCombo {
    fn default() -> Self {
        CAutoDefModifierCombo {
            m_SubSources: vec![],
            m_OrgMods: vec![],
            m_Modifiers: vec![],
            m_UseModifierLabels: false,
            m_MaxModifiers: -99,
            m_AllowModAtEndOfTaxname: false,
            m_KeepCountryText: false,
            m_ExcludeSpOrgs: true,
            m_ExcludeCfOrgs: false,
            m_ExcludeNrOrgs: false,
            m_ExcludeAffOrgs: false,
            m_KeepParen: true,
            m_KeepAfterSemicolon: false,
            m_HIVCloneIsolateRule: CAutoDefOptions::eWantBoth,
        }
    }
}

impl CAutoDefModifierCombo {
    /// `SetOptions`, `InitFromOptions`
    pub fn set_options(&mut self, options: &CAutoDefOptions) {
        self.m_UseModifierLabels = options.get_use_labels();
        self.m_MaxModifiers = options.get_max_mods();
        self.m_AllowModAtEndOfTaxname = options.get_allow_mod_at_end_of_taxname();
        self.m_KeepCountryText = options.get_include_country_text();
        self.m_ExcludeSpOrgs = options.get_do_not_apply_to_sp();
        self.m_ExcludeCfOrgs = options.get_do_not_apply_to_cf();
        self.m_ExcludeNrOrgs = options.get_do_not_apply_to_nr();
        self.m_ExcludeAffOrgs = options.get_do_not_apply_to_aff();
        self.m_KeepParen = options.get_leave_parenthetical();
        self.m_KeepAfterSemicolon = options.get_keep_after_semicolon();
        self.m_HIVCloneIsolateRule = options.get_hiv_rule();

        for it in options.get_sub_sources() {
            self.add_qual(false, *it);
        }
        for it in options.get_org_mods() {
            self.add_qual(true, *it);
        }
    }

    pub fn init_options(&self, options: &mut CAutoDefOptions) {
        type O = CAutoDefOptions;
        options.set_boolean_flag(O::eOptionFieldType_UseLabels, self.m_UseModifierLabels);
        options.set_max_mods(self.m_MaxModifiers);
        options.set_boolean_flag(O::eOptionFieldType_AllowModAtEndOfTaxname, self.m_AllowModAtEndOfTaxname);
        options.set_boolean_flag(O::eOptionFieldType_IncludeCountryText, self.m_KeepCountryText);
        options.set_boolean_flag(O::eOptionFieldType_DoNotApplyToSp, self.m_ExcludeSpOrgs);
        options.set_boolean_flag(O::eOptionFieldType_DoNotApplyToCf, self.m_ExcludeCfOrgs);
        options.set_boolean_flag(O::eOptionFieldType_DoNotApplyToNr, self.m_ExcludeNrOrgs);
        options.set_boolean_flag(O::eOptionFieldType_DoNotApplyToAff, self.m_ExcludeAffOrgs);
        options.set_boolean_flag(O::eOptionFieldType_LeaveParenthetical, self.m_KeepParen);
        options.set_boolean_flag(O::eOptionFieldType_KeepAfterSemicolon, self.m_KeepAfterSemicolon);
        options.set_hiv_rule(self.m_HIVCloneIsolateRule);

        // add subsources and orgmods
        for (is_org_mod, subtype) in &self.m_Modifiers {
            if *is_org_mod {
                options.add_org_mod(*subtype);
            } else {
                options.add_sub_source(*subtype);
            }
        }
    }

    /// `AddQual(IsOrgMod, subtype, true)`
    fn add_qual(&mut self, IsOrgMod: bool, subtype: i32) {
        if IsOrgMod { self.m_OrgMods.push(subtype) } else { self.m_SubSources.push(subtype) }
        self.m_Modifiers.push((IsOrgMod, subtype));
    }

    fn has_sub_source(&self, st: CSubSource_ESubtype) -> bool {
        self.m_SubSources.contains(&st)
    }

    fn has_org_mod(&self, st: COrgMod_ESubtype) -> bool {
        self.m_OrgMods.contains(&st)
    }

    fn x_get_sub_source_label(&self, st: CSubSource_ESubtype) -> string {
        let label = match st {
            CSubSource::eSubtype_endogenous_virus_name => "endogenous virus",
            CSubSource::eSubtype_transgenic => "transgenic",
            CSubSource::eSubtype_plasmid_name => "plasmid",
            CSubSource::eSubtype_country => "from",
            CSubSource::eSubtype_segment => "segment",
            _ if self.m_UseModifierLabels => CAutoDefAvailableModifier::get_sub_source_label(st),
            _ => "",
        };
        if label.is_empty() { string::new() } else { STR!(" ", label) }
    }

    fn x_get_org_mod_label(&self, st: COrgMod_ESubtype) -> string {
        let label = match st {
            COrgMod::eSubtype_nat_host => "from",
            _ if self.m_UseModifierLabels => CAutoDefAvailableModifier::get_org_mod_label(st),
            _ => "",
        };
        if label.is_empty() { string::new() } else { STR!(" ", label) }
    }

    /// This function fixes HIV abbreviations, removes items in parentheses, and trims spaces around the taxonomy name.
    fn x_clean_up_tax_name(&self, tax_name: &mut string) {
        let is = |name: &[u8]| NStr::equal_nocase(tax_name, name);
        if is(b"Human immunodeficiency virus type 1") || is(b"Human immunodeficiency virus 1") {
            *tax_name = b"HIV-1".to_vec();
        } else if is(b"Human immunodeficiency virus type 2") || is(b"Human immunodeficiency virus 2") {
            *tax_name = b"HIV-2".to_vec();
        } else if !self.m_KeepParen {
            let pos = find(tax_name, b'(', 0);
            if pos != NPOS {
                *tax_name = NStr::truncate_spaces(&tax_name[..pos]).to_vec();
            }
        }
    }

    fn x_bio_source_has_sub_src(src: &CBioSource, subtype: CSubSource_ESubtype) -> bool {
        s_get_subtypes(src).any(|it| it.subtype == subtype)
    }

    fn x_bio_source_has_org_mod(src: &CBioSource, subtype: COrgMod_ESubtype) -> bool {
        s_get_mods(src).any(|it| it.subtype == subtype)
    }

    fn x_add_subsource_string(&self, source_description: &mut string, bsrc: &CBioSource, st: CSubSource_ESubtype) -> bool {
        let mut used = false;
        for subSrcI in s_get_subtypes(bsrc).filter(|x| x.subtype == st) {
            source_description.extend(self.x_get_sub_source_label(st));

            let mut val = subSrcI.name.clone();
            // truncate value at first semicolon
            if !self.m_KeepAfterSemicolon {
                val.truncate(find(&val, b';', 0));
            }

            // if country and not keeping text after colon, truncate after colon
            if st == CSubSource::eSubtype_country && !self.m_KeepCountryText {
                val.truncate(find(&val, b':', 0));
            } else if st == CSubSource::eSubtype_plasmid_name && NStr::equal_nocase(&val, b"unnamed") {
                val.clear();
            }
            if !NStr::is_blank(&val) {
                source_description.extend(STR!(" ", val));
            }
            used = true;
        }
        used
    }

    pub fn is_modifier_in_string(find_this: &[u8], find_in: &[u8], ignore_at_end: bool) -> bool {
        let pos = find_str(find_in, find_this, 0);
        if pos == NPOS {
            return false;
        }

        // need to make sure it's a whole word and not a partial match
        let after = find_in.get(pos + find_this.len()).copied().unwrap_or(0);
        let keep_looking = (pos != 0 && !matches!(find_in[pos - 1], b'(' | b' ')) || !matches!(after, b')' | b' ' | 0);

        let at_end = pos == find_in.len() - find_this.len();

        if keep_looking {
            if at_end { false } else { Self::is_modifier_in_string(find_this, &find_in[pos + 1..], ignore_at_end) }
        } else {
            !(at_end && ignore_at_end)
        }
    }

    fn x_add_org_mod_string(&self, source_description: &mut string, bsrc: &CBioSource, st: COrgMod_ESubtype) -> Result<bool, CException> {
        for modI in s_get_mods(bsrc).filter(|x| x.subtype == st) {
            let mut val = modI.subname.clone();
            // truncate value at first semicolon
            if !self.m_KeepAfterSemicolon {
                val.truncate(find(&val, b';', 0));
            }

            if st == COrgMod::eSubtype_specimen_voucher && val.starts_with(b"personal:") {
                val.drain(..9);
            }
            // If modifier is one of the following types and the value already appears in the tax Name, don't use in the
            // organism description
            let may_be_in_name = matches!(
                st,
                COrgMod::eSubtype_strain
                    | COrgMod::eSubtype_variety
                    | COrgMod::eSubtype_sub_species
                    | COrgMod::eSubtype_forma
                    | COrgMod::eSubtype_forma_specialis
                    | COrgMod::eSubtype_pathovar
                    | COrgMod::eSubtype_specimen_voucher
                    | COrgMod::eSubtype_isolate
            );
            if may_be_in_name && Self::is_modifier_in_string(&val, s_get_taxname(bsrc)?, self.m_AllowModAtEndOfTaxname) {
                // can't use this
            } else {
                source_description.extend(self.x_get_org_mod_label(st));
                source_description.extend(STR!(" ", val));
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn x_add_hiv_modifiers(&self, extra_orgmods: &mut TExtraOrgMods, extra_subsrcs: &mut TExtraSubSrcs, bsrc: &CBioSource) {
        let Some(taxname) = &bsrc.org.taxname else { return };
        let mut source_description = taxname.clone();
        self.x_clean_up_tax_name(&mut source_description);
        if !matches!(&source_description[..], b"HIV-1" | b"HIV-2") {
            return;
        }

        extra_subsrcs.insert(CSubSource::eSubtype_country);

        let src_has_clone = Self::x_bio_source_has_sub_src(bsrc, CSubSource::eSubtype_clone);
        let src_has_isolate = Self::x_bio_source_has_org_mod(bsrc, COrgMod::eSubtype_isolate);
        let src_has_strain = Self::x_bio_source_has_org_mod(bsrc, COrgMod::eSubtype_strain);

        if (self.has_sub_source(CSubSource::eSubtype_clone) && src_has_clone)
            || (self.has_org_mod(COrgMod::eSubtype_isolate) && src_has_isolate)
            || (self.has_org_mod(COrgMod::eSubtype_strain) && src_has_strain)
        {
            // no additional changes - isolate and clone rule taken care of
        } else {
            let mut use_isolate = false;
            let rule = self.m_HIVCloneIsolateRule;
            if !self.has_org_mod(COrgMod::eSubtype_isolate)
                && src_has_isolate
                && (rule == CAutoDefOptions::ePreferIsolate || rule == CAutoDefOptions::eWantBoth || !src_has_clone)
            {
                use_isolate = extra_orgmods.insert(COrgMod::eSubtype_isolate);
            }
            if !self.has_org_mod(COrgMod::eSubtype_strain) && src_has_strain && !use_isolate {
                extra_orgmods.insert(COrgMod::eSubtype_strain);
            }
            if !self.has_sub_source(CSubSource::eSubtype_clone)
                && src_has_clone
                && (rule == CAutoDefOptions::ePreferClone || rule == CAutoDefOptions::eWantBoth || (!src_has_isolate && !src_has_strain))
            {
                extra_subsrcs.insert(CSubSource::eSubtype_clone);
            }
        }
    }

    fn get_influenza_type(taxname: &[u8]) -> EInfluenzaType {
        if s_starts_with_nocase(taxname, b"Influenza A virus") {
            eInfluenzaA
        } else if s_starts_with_nocase(taxname, b"Influenza B virus") {
            eInfluenzaB
        } else if s_starts_with_nocase(taxname, b"Influenza C virus") {
            eInfluenzaC
        } else if s_starts_with_nocase(taxname, b"Influenza D virus") {
            eInfluenzaD
        } else {
            eNotInfluenza
        }
    }

    /// `x_SpecialHandlingForInfluenza(influenza_type, CSubSource::ESubtype)`
    fn x_special_handling_for_influenza_sub_source(influenza_type: EInfluenzaType, subtype: CSubSource_ESubtype) -> bool {
        influenza_type != eNotInfluenza && (subtype == CSubSource::eSubtype_clone || subtype == CSubSource::eSubtype_segment)
    }

    /// `x_SpecialHandlingForInfluenza(influenza_type, COrgMod::ESubtype)`
    fn x_special_handling_for_influenza_org_mod(influenza_type: EInfluenzaType, subtype: COrgMod_ESubtype) -> bool {
        influenza_type != eNotInfluenza && (subtype == COrgMod::eSubtype_strain || (subtype == COrgMod::eSubtype_serotype && influenza_type == eInfluenzaA))
    }

    fn x_add_influenza_modifiers(extra_orgmods: &mut TExtraOrgMods, extra_subsrcs: &mut TExtraSubSrcs, influenza_type: EInfluenzaType) {
        if influenza_type == eNotInfluenza {
            return;
        }
        extra_orgmods.insert(COrgMod::eSubtype_strain);
        if influenza_type == eInfluenzaA {
            extra_orgmods.insert(COrgMod::eSubtype_serotype);
        }
        extra_subsrcs.insert(CSubSource::eSubtype_clone);
        extra_subsrcs.insert(CSubSource::eSubtype_segment);
    }

    fn x_add_required_sub_source_modifiers(extra_subsrcs: &mut TExtraSubSrcs, bsrc: &CBioSource) {
        extra_subsrcs.insert(CSubSource::eSubtype_transgenic);
        extra_subsrcs.insert(CSubSource::eSubtype_plasmid_name);
        extra_subsrcs.insert(CSubSource::eSubtype_endogenous_virus_name);
        if bsrc.org.taxname.as_ref().is_some_and(|x| x.starts_with(b"Influenza ")) {
            extra_subsrcs.insert(CSubSource::eSubtype_segment);
        }
    }

    fn x_has_type_strain_comment(bsrc: &CBioSource) -> bool {
        s_get_mods(bsrc).any(|it| it.subtype == COrgMod::eSubtype_other && find_str(&it.subname.to_ascii_lowercase(), b"type strain of", 0) != NPOS)
    }

    fn x_add_type_strain_modifiers(extra_orgmods: &mut TExtraOrgMods, bsrc: &CBioSource) {
        if Self::x_has_type_strain_comment(bsrc) {
            extra_orgmods.insert(COrgMod::eSubtype_strain);
        }
    }

    pub fn get_source_description_string(&self, bsrc: &CBioSource) -> Result<string, CException> {
        let mut orgmods = TExtraOrgMods::new();
        let mut subsrcs = TExtraSubSrcs::new();
        let mut no_extras = false;

        /* start with tax name */
        let mut source_description = s_get_taxname(bsrc)?.clone();
        self.x_clean_up_tax_name(&mut source_description);

        let influenza_type = Self::get_influenza_type(&source_description);

        Self::x_add_required_sub_source_modifiers(&mut subsrcs, bsrc);

        self.x_add_hiv_modifiers(&mut orgmods, &mut subsrcs, bsrc);
        Self::x_add_influenza_modifiers(&mut orgmods, &mut subsrcs, influenza_type);
        Self::x_add_type_strain_modifiers(&mut orgmods, bsrc);

        /* should this organism be excluded? */
        if self.m_ExcludeSpOrgs {
            let pos = find_str(&source_description, b" sp. ", 0);
            if pos != NPOS && (pos < 2 || !source_description[pos - 2..].starts_with(b"f.")) {
                no_extras = true;
                // but add plasmid name anyway
                subsrcs.insert(CSubSource::eSubtype_plasmid_name);
            }
        }
        for (exclude, what) in [(self.m_ExcludeCfOrgs, b" cf. " as &[u8]), (self.m_ExcludeNrOrgs, b" nr. "), (self.m_ExcludeAffOrgs, b" aff. ")] {
            if exclude && find_str(&source_description, what, 0) != NPOS {
                no_extras = true;
            }
        }

        if !no_extras {
            if bsrc.get_origin() == CBioSource::eOrigin_mut {
                source_description = STR!("Mutant ", source_description);
            }

            // add requested orgmods
            orgmods.extend(&self.m_OrgMods);

            // add requested subsources
            subsrcs.extend(&self.m_SubSources);
        }

        // special handling for influenza
        if influenza_type != eNotInfluenza {
            if Self::x_bio_source_has_org_mod(bsrc, COrgMod::eSubtype_strain)
                || (influenza_type == eInfluenzaA && Self::x_bio_source_has_org_mod(bsrc, COrgMod::eSubtype_serotype))
            {
                let find = |st| s_get_mods(bsrc).find(|it| it.subtype == st && !NStr::is_blank(&it.subname)).map(|it| &it.subname);
                let mut paren = b" (".to_vec();
                if let Some(strain) = find(COrgMod::eSubtype_strain) {
                    paren.extend(strain);
                }
                if influenza_type == eInfluenzaA
                    && let Some(serotype) = find(COrgMod::eSubtype_serotype)
                {
                    paren.extend(STR!("(", serotype, ")"));
                }
                paren.extend(b")");
                if !source_description.ends_with(&paren) {
                    source_description.extend(paren);
                }
            }
            if Self::x_bio_source_has_sub_src(bsrc, CSubSource::eSubtype_clone) && !self.m_UseModifierLabels {
                source_description.extend(b" clone");
            }
            self.x_add_subsource_string(&mut source_description, bsrc, CSubSource::eSubtype_clone);
            self.x_add_subsource_string(&mut source_description, bsrc, CSubSource::eSubtype_segment);
        }

        for it in &s_PreferredList {
            let st = it.subtype;
            if it.is_orgmod {
                if orgmods.contains(&st) && !Self::x_special_handling_for_influenza_org_mod(influenza_type, st) {
                    self.x_add_org_mod_string(&mut source_description, bsrc, st)?;
                }
            } else if subsrcs.contains(&st) && !Self::x_special_handling_for_influenza_sub_source(influenza_type, st) {
                self.x_add_subsource_string(&mut source_description, bsrc, st);
            }
        }

        // add maxicircle/minicircle
        Self::x_add_minicircle_of_source(&mut source_description, bsrc)?;

        Ok(source_description)
    }

    /// `x_AddMinicircle(source_description, note_text)`
    fn x_add_minicircle(source_description: &mut string, note_text: &[u8]) -> Result<bool, CException> {
        let mut any_change = false;
        let mut tokens: Vec<string> = vec![];
        NStr::split(note_text, b";", &mut tokens, NStr::fSplit_Tokenize)?;
        for t in &tokens {
            if find_str(t, b"maxicircle", 0) != NPOS || find_str(t, b"minicircle", 0) != NPOS {
                source_description.extend(STR!(" ", NStr::truncate_spaces(t)));
                any_change = true;
            }
        }
        Ok(any_change)
    }

    /// `x_AddMinicircle(source_description, bsrc)`
    fn x_add_minicircle_of_source(source_description: &mut string, bsrc: &CBioSource) -> Result<bool, CException> {
        let mut any_change = false;
        for it in s_get_subtypes(bsrc).filter(|it| it.subtype == CSubSource::eSubtype_other) {
            any_change |= Self::x_add_minicircle(source_description, &it.name)?;
        }
        for it in s_get_mods(bsrc).filter(|it| it.subtype == COrgMod::eSubtype_other) {
            any_change |= Self::x_add_minicircle(source_description, &it.subname)?;
        }
        Ok(any_change)
    }
}
