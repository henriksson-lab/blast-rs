//! objmgr/util/autodef: makes a definition line from the source and the features of a sequence, by the options in a user object.
//!
//! Left out, as BLAST never calls it: finding the best combination of modifiers (`AddSources`, `FindBestModifierCombo` and what they
//! need), setting single options, `RegenerateDefLine` and `RegenerateSequenceDefLines`, `CreateIDOptions`, `GetOneDefLine` without a
//! combination, and the title of a protein in `GetOneDefLine`. `m_Feat_Tree` is always null.
use super::autodef_feature_clause::{feature_clause_factory, s_whole_sequence};
use super::autodef_feature_clause_base::CAutoDefFeatureClause_Base;
use super::autodef_mod_combo::CAutoDefModifierCombo;
use super::autodef_options::CAutoDefOptions;
use super::feature;
use super::seq_loc_util::EOverlapType::eOverlap_Simple;
use super::sequence::get_best_overlapping_feat;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::{NStr, find_str, isspace};
use crate::corelib::{NPOS, string};
use crate::objects::seqfeat::*;
use crate::objects::*;
use crate::objmgr::annot_selector::SAnnotSelector;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::feat_ci::{CFeat_CI, CMappedFeat};
use crate::objmgr::seqdesc_ci::{seqdesc_ci, seqdesc_ci_first};
use crate::util::range::TSeqRange;
use std::rc::Rc;

type S = CSeqFeatData;

#[derive(Default)]
pub struct CAutoDef {
    m_Options: CAutoDefOptions,
}

fn s_contains(str: &[u8], what: &str) -> bool {
    find_str(str, what.as_bytes(), 0) != NPOS
}

/// The first source
fn s_get_source(bh: &CBioseq_Handle) -> Result<Option<CBioSource>, CException> {
    Ok(if let Some(CSeqdesc::e_Source(x)) = seqdesc_ci_first(bh, CSeqdesc_E_Choice::e_Source, 0)? { Some(x) } else { None })
}

fn s_get_molinfos(bh: &CBioseq_Handle) -> Result<Vec<CMolInfo>, CException> {
    Ok(seqdesc_ci(bh, CSeqdesc_E_Choice::e_Molinfo, 0)?.into_iter().filter_map(|x| if let CSeqdesc::e_Molinfo(x) = x { Some(x) } else { None }).collect())
}

fn s_has_promoter(bh: &CBioseq_Handle) -> Result<bool, CException> {
    let f_ci = CFeat_CI::from_bioseq(bh, &SAnnotSelector::from_feat_subtype(S::eSubtype_regulatory))?;
    for feat in &f_ci {
        if CAutoDefFeatureClause_Base::is_promoter_feat(feat.get_original_feature()?) {
            return Ok(true);
        }
    }
    Ok(false)
}

fn organelle_by_genome(genome_val: CBioSource_EGenome) -> &'static str {
    match genome_val {
        CBioSource::eGenome_macronuclear => "macronuclear",
        CBioSource::eGenome_nucleomorph => "nucleomorph",
        CBioSource::eGenome_mitochondrion => "mitochondrion",
        CBioSource::eGenome_apicoplast => "apicoplast",
        CBioSource::eGenome_chloroplast => "chloroplast",
        CBioSource::eGenome_chromoplast => "chromoplast",
        CBioSource::eGenome_kinetoplast => "kinetoplast",
        CBioSource::eGenome_plastid => "plastid",
        CBioSource::eGenome_cyanelle => "cyanelle",
        CBioSource::eGenome_leucoplast => "leucoplast",
        CBioSource::eGenome_proplastid => "proplastid",
        CBioSource::eGenome_hydrogenosome => "hydrogenosome",
        _ => "",
    }
}

fn s_get_product_flag_from_cds_product_names(bh: &CBioseq_Handle) -> Result<CBioSource_EGenome, CException> {
    let mut product_flag = CBioSource::eGenome_unknown;

    for feat in CFeat_CI::from_bioseq(bh, &SAnnotSelector::from_feat_subtype(S::eSubtype_cdregion))? {
        if product_flag != CBioSource::eGenome_unknown {
            break;
        }
        if feat.is_set_product()?
            && let Some(prot) = get_best_overlapping_feat(feat.get_product()?, CSeqFeatData_E_Choice::e_Prot, eOverlap_Simple, bh.get_scope())?
        {
            let mut label = string::new();
            feature::get_label(prot.get_original_feature()?, &mut label, None)?;
            let has = |what| s_contains(&label, what);
            if has("mitochondrion") || has("mitochondrial") {
                product_flag = CBioSource::eGenome_mitochondrion;
            } else if has("apicoplast") {
                product_flag = CBioSource::eGenome_apicoplast;
            } else if has("chloroplast") {
                product_flag = CBioSource::eGenome_chloroplast;
            } else if has("chromoplast") {
                product_flag = CBioSource::eGenome_chromoplast;
            } else if has("kinetoplast") {
                product_flag = CBioSource::eGenome_kinetoplast;
            } else if has("proplastid") {
                product_flag = CBioSource::eGenome_proplastid;
            } else {
                let pos = find_str(&label, b"plastid", 0);
                // This looks at the first letter of the word, so that it has to be the first word
                if pos != NPOS && (pos == 0 || isspace(label[pos])) {
                    product_flag = CBioSource::eGenome_plastid;
                } else if has("cyanelle") {
                    product_flag = CBioSource::eGenome_cyanelle;
                } else if has("leucoplast") {
                    product_flag = CBioSource::eGenome_leucoplast;
                }
            }
        }
    }
    Ok(product_flag)
}

fn is_bioseq_mrna(bsh: &CBioseq_Handle) -> Result<bool, CException> {
    Ok(s_get_molinfos(bsh)?.iter().any(|x| x.get_biomol() == CMolInfo::eBiomol_mRNA))
}

fn is_in_gen_prod_set(bh: &CBioseq_Handle) -> bool {
    bh.x_get_info().parents().any(|x| x.class == Some(CBioseq_set::eClass_gen_prod_set))
}

fn x_trim(s: &[u8]) -> &[u8] {
    let start = s.iter().position(|x| !isspace(*x)).unwrap_or(s.len());
    let end = s.iter().rposition(|x| !isspace(*x)).map_or(start, |x| x + 1);
    &s[start..end]
}

fn s_is_bioseq_genomic(bsh: &CBioseq_Handle) -> Result<bool, CException> {
    Ok(s_get_molinfos(bsh)?.iter().any(|x| x.get_biomol() == CMolInfo::eBiomol_genomic))
}

fn s_is_ref_seq(bsh: &CBioseq_Handle) -> bool {
    bsh.get_ids().iter().any(|x| matches!(x, CSeq_id::e_Other(_)))
}

/// `CBioseq_CI`: all sequences in a set
fn s_get_bioseqs<'a>(set: &'a CBioseq_set, seqs: &mut Vec<&'a CBioseq>) {
    for entry in &set.seq_set {
        match entry {
            CSeq_entry::e_Seq(seq) => seqs.push(seq),
            CSeq_entry::e_Set(set) => s_get_bioseqs(set, seqs),
            CSeq_entry::e_not_set => {}
        }
    }
}

/// The value of a field of a structured comment, whose label is compared without case. The last one counts.
fn s_get_comment_field(comment: &CUser_object, name: &[u8]) -> string {
    let mut value = string::new();
    for it in &comment.data {
        if let (CUser_field_C_Data::e_Str(str), CObject_id::e_Str(label)) = (&it.data, &it.label)
            && NStr::equal_nocase(label, name)
        {
            value = str.clone();
        }
    }
    value
}

impl CAutoDef {
    fn x_remove_optional_features(&self, main_clause: &CAutoDefFeatureClause_Base, bh: &CBioseq_Handle) -> Result<(), CException> {
        let options = &self.m_Options;
        // remove optional features that have not been requested

        // keep 5' UTRs only if lonely or requested
        if !options.get_keep5_ut_rs() && !main_clause.is_feature_type_lonely(S::eSubtype_5UTR) {
            main_clause.remove_features_by_type(S::eSubtype_5UTR, false);
        }

        // keep 3' UTRs only if lonely or requested
        if !options.get_keep3_ut_rs() && !main_clause.is_feature_type_lonely(S::eSubtype_3UTR) {
            main_clause.remove_features_by_type(S::eSubtype_3UTR, false);
        }

        // keep LTRs only if requested or lonely and not in parent
        if !options.get_keep_lt_rs() && !options.get_keep_repeat_region() && !main_clause.is_feature_type_lonely(S::eSubtype_LTR) {
            main_clause.remove_features_by_type(S::eSubtype_LTR, false);
        }

        // keep promoters only if requested or lonely and not in mRNA
        if !options.get_keep_regulatory_features() {
            if options.get_use_fake_promoters() {
                // promoters are requested, remove all regulatory features except promoters
                main_clause.remove_features_by_type(S::eSubtype_regulatory, true);
            } else if main_clause.is_feature_type_lonely(S::eSubtype_regulatory) {
                // remove regulatory features, including promoters, only in mRNA sequences
                main_clause.remove_features_in_mrnas_by_type(S::eSubtype_regulatory, false);
                // remove regulatory features other than promoters everywhere else
                main_clause.remove_features_by_type(S::eSubtype_regulatory, true);
            } else {
                // remove all regulatory features
                main_clause.remove_features_by_type(S::eSubtype_regulatory, false);
            }
        }

        // keep introns only if requested or lonely and not in mRNA
        if !options.get_keep_introns() {
            if !main_clause.is_feature_type_lonely(S::eSubtype_intron) {
                main_clause.remove_features_by_type(S::eSubtype_intron, false);
            } else {
                main_clause.remove_features_in_mrnas_by_type(S::eSubtype_intron, false);
            }
        }

        // keep exons only if requested or lonely or in mRNA or in partial CDS or on segment
        if !options.get_keep_exons() && !Self::is_segment(bh) && main_clause.get_main_feature_subtype() != S::eSubtype_exon {
            main_clause.remove_unwanted_exons()?;
        }

        // only keep bioseq precursor RNAs if lonely or requested
        if !main_clause.is_bioseq_precursor_rna() && !options.get_keep_precursor_rna() {
            main_clause.remove_bioseq_precursor_rnas();
        }

        // keep uORFs if lonely or requested
        if !options.get_keepu_or_fs() && main_clause.get_num_subclauses() > 1 {
            main_clause.remove_uorfs();
        }

        // remove "optional" mobile element features unless lonely or requested
        if !options.get_keep_mobile_elements() && main_clause.get_num_subclauses() > 1 {
            main_clause.remove_optional_mobile_elements();
        }

        // keep misc_recombs only if requested
        if !options.get_keep_misc_recomb() {
            main_clause.remove_features_by_type(S::eSubtype_misc_recomb, false);
        }

        // delete subclauses at end, so that loneliness calculations will be correct
        main_clause.remove_deleted_subclauses();
        Ok(())
    }

    fn is_segment(bh: &CBioseq_Handle) -> bool {
        bh.x_get_info().parents().next().is_some_and(|x| x.class == Some(CBioseq_set::eClass_parts))
    }

    /// The sequence of which this is a segment, and where on it. The original crashes for a set of parts that is in nothing else.
    fn get_master_location(bh: &CBioseq_Handle) -> Result<(CBioseq_Handle, TSeqRange), CException> {
        let mut master = bh.clone();
        let length = bh.get_bioseq_length()?;
        let mut start = 0;
        let mut stop = length.wrapping_sub(1);
        let mut offset: u32 = 0;

        let mut parents = bh.x_get_info().parents();
        if parents.next().is_some_and(|x| x.class == Some(CBioseq_set::eClass_parts))
            && let Some(segset) = parents.next().filter(|x| x.class == Some(CBioseq_set::eClass_segset))
        {
            let mut seqs = vec![];
            s_get_bioseqs(segset, &mut seqs);
            for seq in seqs {
                if seq.inst.repr == CSeq_inst::eRepr_seg {
                    if let Some(seq) = bh.get_scope().x_get_handle_of(seq) {
                        master = seq;
                    }
                } else if seq.inst.repr == CSeq_inst::eRepr_raw {
                    if std::ptr::eq(seq, bh.x_get_info().bioseq()) {
                        start = offset;
                        stop = offset.wrapping_add(length).wrapping_sub(1);
                    } else if let Some(seq) = bh.get_scope().x_get_handle_of(seq) {
                        offset = offset.wrapping_add(seq.get_bioseq_length()?);
                    }
                }
            }
        }
        Ok((master, TSeqRange::new(start, stop)))
    }

    fn x_is_5s_list(feats: &[CMappedFeat]) -> Result<bool, CException> {
        let mut found_single = false;

        if feats.is_empty() {
            return Ok(false);
        }
        for feat in feats {
            let feat = feat.get_original_feature()?;
            match feat.data.get_subtype() {
                S::eSubtype_rRNA => {
                    if !matches!(&feat.data, CSeqFeatData::e_Rna(CRNA_ref { ext: Some(CRNA_ref_C_Ext::e_Name(name)), .. }) if name == b"5S ribosomal RNA") {
                        return Ok(false);
                    }
                }
                S::eSubtype_misc_feature => match feat.comment.as_deref() {
                    Some(b"contains 5S ribosomal RNA and nontranscribed spacer") => found_single = true,
                    Some(b"nontranscribed spacer") => {}
                    _ => return Ok(false),
                },
                _ => return Ok(false),
            }
        }
        Ok(feats.len() > 1 || found_single)
    }

    fn x_is_single_misc_feat(feats: &[CMappedFeat]) -> Result<bool, CException> {
        match feats {
            [feat] if feat.get_feat_subtype() == S::eSubtype_misc_feature => Ok(feat.get_original_feature()?.comment.is_some()),
            _ => Ok(false),
        }
    }

    fn x_get_feature_clauses(&self, bh: &CBioseq_Handle) -> Result<string, CException> {
        let options = &self.m_Options;
        let custom = options.get_custom_feature_clause();
        if !NStr::is_blank(custom) {
            return Ok(custom.clone());
        }

        for d in seqdesc_ci(bh, CSeqdesc_E_Choice::e_User, 0)? {
            if let CSeqdesc::e_User(uo) = &d
                && Self::x_is_human_str(uo)
            {
                return if uo.has_field(b"Bracketed record seq.", b"")? { Ok(Self::x_get_human_str_v2_feature_clauses(uo)) } else { Self::x_get_human_str_feature_clauses(bh, uo) };
            }
        }

        // The range is not used
        let (master_bh, _range) = Self::get_master_location(bh)?;

        // if no promoter, and fake promoters are requested, create one
        let fake_promoter = if options.get_use_fake_promoters() && !s_has_promoter(bh)? {
            Some(CSeq_feat { location: s_whole_sequence(bh)?, ..Default::default() })
        } else {
            None
        };
        let feats = CFeat_CI::from_bioseq(&master_bh, &SAnnotSelector::default())?;

        let suppress_alleles = options.get_suppress_alleles();
        let main_clause = Rc::new(CAutoDefFeatureClause_Base::new(options));
        if let Some(fake_promoter) = &fake_promoter {
            main_clause.add_subclause(Rc::new(CAutoDefFeatureClause_Base::new_fake_promoter(&master_bh, fake_promoter, &fake_promoter.location, options)?))?;
        }

        // now create clauses for real features
        if Self::x_is_5s_list(&feats)? {
            return Ok(b"5S ribosomal RNA gene region".to_vec());
        }

        let is_single_misc_feat = Self::x_is_single_misc_feat(&feats)?;

        for feat in &feats {
            for it in feature_clause_factory(bh, feat.get_original_feature()?, feat.get_location()?, options, is_single_misc_feat)?.into_iter().flatten() {
                let subtype = it.get_main_feature_subtype();
                if it.is_recognized_feature() || (options.get_keep_repeat_region() && matches!(subtype, S::eSubtype_repeat_region | S::eSubtype_LTR)) {
                    if matches!(subtype, S::eSubtype_exon | S::eSubtype_intron) {
                        it.label(suppress_alleles)?;
                    }
                    main_clause.add_subclause(it)?;
                }
            }
        }

        // optionally remove misc_feature subfeatures
        if options.get_suppress_misc_feature_subfeatures() {
            main_clause.remove_features_under_type(S::eSubtype_misc_feature)?;
        }

        // Group alt-spliced exons first, so that they will be associated with the correct genes and mRNAs
        main_clause.group_alt_spliced_exons(bh)?;
        main_clause.remove_deleted_subclauses();

        // Add mRNAs to other clauses
        main_clause.group_mrnas(suppress_alleles)?;
        main_clause.remove_deleted_subclauses();

        // Add genes to clauses that need them for descriptions/products
        main_clause.group_genes(suppress_alleles)?;

        main_clause.group_segmented_cdss(suppress_alleles)?;
        main_clause.remove_deleted_subclauses();

        // Group all features
        main_clause.group_clauses(options.get_gene_cluster_opp_strand())?;
        main_clause.remove_deleted_subclauses();

        // now that features have been grouped, can expand lists of spliced exons
        main_clause.expand_exon_lists();

        // assign product names for features associated with genes that have products
        main_clause.assign_gene_product_names(&main_clause, suppress_alleles)?;

        // reverse the order of clauses for minus-strand CDSfeatures
        main_clause.reverse_cds_clause_lists()?;

        main_clause.label(suppress_alleles)?;
        main_clause.count_unknown_genes()?;
        main_clause.remove_deleted_subclauses();

        self.x_remove_optional_features(&main_clause, bh)?;

        // if a gene is listed as part of another clause, they do not need to be listed as there own clause
        main_clause.remove_genes_mentioned_elsewhere();
        main_clause.remove_deleted_subclauses();

        if options.get_suppress_mobile_element_subfeatures() {
            main_clause.suppress_mobile_element_and_insertion_sequence_subfeatures();
        }

        main_clause.label(suppress_alleles)?;

        if !options.get_suppress_feature_alt_splice() {
            // GB-8927
            // no alternate splice calculations for viruses
            let is_virus = s_get_source(bh)?.and_then(|x| x.org.orgname).and_then(|x| x.div).is_some_and(|x| NStr::equal_nocase(&x, b"VRL"));

            if !is_virus {
                main_clause.find_alt_splices(suppress_alleles)?;
                main_clause.remove_deleted_subclauses();
            }
        }

        main_clause.consolidate_repeated_clauses(suppress_alleles)?;
        main_clause.remove_deleted_subclauses();

        main_clause.group_consecutive_exons(bh)?;
        main_clause.remove_deleted_subclauses();

        main_clause.label(suppress_alleles)?;

        main_clause.list_clauses(true, false, suppress_alleles)
    }

    fn x_get_feature_clause_product_ending(&self, feature_clauses: &[u8], bh: &CBioseq_Handle) -> Result<string, CException> {
        let mut nuclear_copy_flag = CBioSource::eGenome_unknown;

        let product_flag_to_use = if self.m_Options.get_specify_nuclear_product() {
            s_get_product_flag_from_cds_product_names(bh)?
        } else {
            nuclear_copy_flag = self.m_Options.get_nuclear_copy_flag();
            self.m_Options.get_product_flag()
        };
        let pos = find_str(feature_clauses, b"gene", 0);
        let pluralize = s_contains(feature_clauses, "genes") || (pos != NPOS && find_str(feature_clauses, b"gene", pos + 4) != NPOS);

        let mut genome_val = CBioSource::eGenome_unknown;
        let mut genome_from_mods = string::new();

        if let Some(bsrc) = s_get_source(bh)? {
            genome_val = bsrc.get_genome();
            for subSrcI in bsrc.subtype.iter().flatten() {
                if subSrcI.subtype == CSubSource::eSubtype_other && matches!(&subSrcI.name[..], b"macronuclear" | b"micronuclear") {
                    genome_from_mods = subSrcI.name.clone();
                }
            }
        }

        let adjective = |genome_val| match organelle_by_genome(genome_val) {
            "mitochondrion" => "mitochondrial",
            x => x,
        };
        let ending = adjective(genome_val);
        if !ending.is_empty() {
            return Ok(STR!("; ", ending));
        }
        if product_flag_to_use != CBioSource::eGenome_unknown {
            let ending = adjective(product_flag_to_use);
            return Ok(if ending.is_empty() {
                if !NStr::is_blank(&genome_from_mods) { STR!("; ", genome_from_mods) } else { string::new() }
            } else if pluralize {
                STR!("; nuclear genes for ", ending, " products")
            } else {
                STR!("; nuclear gene for ", ending, " product")
            });
        } else if nuclear_copy_flag != CBioSource::eGenome_unknown {
            let ending = adjective(nuclear_copy_flag);
            if !ending.is_empty() {
                return Ok(STR!("; nuclear copy of ", ending, " gene"));
            }
        }
        Ok(string::new())
    }

    fn x_get_non_feature_list_ending(&self) -> &'static str {
        match self.m_Options.get_feature_list_type() {
            CAutoDefOptions::eCompleteSequence => ", complete sequence.",
            CAutoDefOptions::eCompleteGenome => ", complete genome.",
            CAutoDefOptions::ePartialSequence => ", partial sequence.",
            CAutoDefOptions::ePartialGenome => ", partial genome.",
            CAutoDefOptions::eSequence | CAutoDefOptions::eListAllFeatures => " sequence.",
            CAutoDefOptions::eWholeGenomeShotgunSequence => ", whole genome shotgun sequence.",
            _ => "",
        }
    }

    fn x_get_one_non_feature_clause(&self, bh: &CBioseq_Handle, genome_val: CBioSource_EGenome) -> Result<string, CException> {
        let mut feature_clauses = string::new();
        let is_sequence = self.m_Options.get_feature_list_type() == CAutoDefOptions::eSequence;

        let organelle = if !is_sequence
            || matches!(
                genome_val,
                CBioSource::eGenome_apicoplast
                    | CBioSource::eGenome_chloroplast
                    | CBioSource::eGenome_kinetoplast
                    | CBioSource::eGenome_leucoplast
                    | CBioSource::eGenome_mitochondrion
                    | CBioSource::eGenome_plastid
            ) {
            organelle_by_genome(genome_val)
        } else {
            ""
        };
        if !organelle.is_empty() {
            feature_clauses = STR!(" ", organelle);
        } else if is_sequence && let Some(biomol) = s_get_molinfos(bh)?.first().and_then(|mi| mi.biomol) {
            let biomol = if biomol == CMolInfo::eBiomol_mRNA { "mRNA" } else { CMolInfo::get_biomol_name(biomol) };
            if !NStr::is_blank(biomol.as_bytes()) {
                feature_clauses = STR!(" ", biomol);
            }
        }

        feature_clauses.extend(self.x_get_non_feature_list_ending().as_bytes());
        Ok(feature_clauses)
    }

    pub fn get_one_feature_clause_list(&self, bh: &CBioseq_Handle, genome_val: CBioSource_EGenome) -> Result<string, CException> {
        let list_all_features = self.m_Options.get_feature_list_type() == CAutoDefOptions::eListAllFeatures;
        if list_all_features {
            // CSeq_annot_CI: annotations of the sequence and of the sets around it
            let mut annots = vec![];
            for level in (0..).map_while(|i| bh.x_get_info().get_base_info(i)) {
                annots.extend(level.get_annot()?);
            }
            let mut num_genes_and_cdss = 0;
            for antx in annots {
                if let CSeq_annot_C_Data::e_Ftable(ftable) = &antx.data {
                    num_genes_and_cdss += ftable.iter().filter(|x| matches!(x.data.get_subtype(), S::eSubtype_gene | S::eSubtype_cdregion)).count();
                }
            }
            if num_genes_and_cdss > 100 {
                // too many features will drastically slow down performance, bypass (RW-1578)
                let custom = self.m_Options.get_custom_feature_clause();
                if !NStr::is_blank(custom) {
                    return Ok(custom.clone());
                }
                return self.x_get_one_non_feature_clause(bh, genome_val);
            }
        }

        if list_all_features || (is_bioseq_mrna(bh)? && is_in_gen_prod_set(bh)) {
            let mut feature_clauses = self.x_get_feature_clauses(bh)?;
            if NStr::is_blank(&feature_clauses) {
                return self.x_get_one_non_feature_clause(bh, genome_val);
            }
            feature_clauses = STR!(" ", feature_clauses);
            let mut ending = self.x_get_feature_clause_product_ending(&feature_clauses, bh)?;
            if self.m_Options.get_alt_splice_flag() {
                ending.extend(if NStr::is_blank(&ending) { b"; alternatively spliced" } else { b", alternatively spliced" });
            }
            feature_clauses.extend(ending);
            feature_clauses.push(b'.');
            Ok(feature_clauses)
        } else {
            self.x_get_one_non_feature_clause(bh, genome_val)
        }
    }

    fn get_keyword_prefix(bh: &CBioseq_Handle) -> Result<&'static str, CException> {
        if let Some(CSeqdesc::e_Genbank(gb)) = seqdesc_ci_first(bh, CSeqdesc_E_Choice::e_Genbank, 0)? {
            for it in gb.keywords.iter().flatten() {
                if NStr::equal_nocase(it, b"TPA:inferential") {
                    return Ok("TPA_inf: ");
                } else if NStr::equal_nocase(it, b"TPA:experimental") {
                    return Ok("TPA_exp: ");
                }
            }
        } else if s_get_molinfos(bh)?.first().is_some_and(|mi| mi.get_tech() == CMolInfo::eTech_tsa) {
            return Ok("TSA: ");
        }
        Ok("")
    }

    /// `GetOneDefLine(mod_combo, bh)` for a nucleotide sequence
    pub fn get_one_def_line(&mut self, mod_combo: &CAutoDefModifierCombo, bh: &CBioseq_Handle) -> Result<string, CException> {
        let mut org_desc = b"Unknown organism".to_vec();
        let mut genome_val = CBioSource::eGenome_unknown;
        mod_combo.init_options(&mut self.m_Options);

        if let Some(bsrc) = s_get_source(bh)? {
            org_desc = mod_combo.get_source_description_string(&bsrc)?;
            genome_val = bsrc.get_genome();
        }
        let feature_clauses = self.get_one_feature_clause_list(bh, genome_val)?;

        if let Some(first_letter) = org_desc.first_mut() {
            first_letter.make_ascii_uppercase();
        }

        let keyword = Self::get_keyword_prefix(bh)?;

        if NStr::is_blank(&feature_clauses) {
            return Ok(STR!(keyword, org_desc));
        }
        let feature_clauses = x_trim(&feature_clauses);
        let separator = if feature_clauses.starts_with(b",") {
            ""
        } else if genome_val == CBioSource::eGenome_chromosome
            && s_is_bioseq_genomic(bh)?
            && s_is_ref_seq(bh)
            && !NStr::is_blank(self.m_Options.get_custom_feature_clause())
        {
            ", "
        } else {
            " "
        };
        Ok(STR!(keyword, org_desc, separator, feature_clauses))
    }

    pub fn set_options_object(&mut self, user: &CUser_object) -> Result<(), CException> {
        self.m_Options.init_from_user_object(user)
    }

    fn x_is_human_str(obj: &CUser_object) -> bool {
        // GetObjectType() == eObjectType_StructuredComment
        if !matches!(&obj.type_, CObject_id::e_Str(label) if NStr::equal_nocase(label, b"StructuredComment")) {
            return false;
        }
        for f in &obj.data {
            if let (CObject_id::e_Str(label), CUser_field_C_Data::e_Str(str)) = (&f.label, &f.data)
                && NStr::equal_nocase(label, b"StructuredCommentPrefix")
            {
                return NStr::equal_nocase(str, b"##HumanSTR-START##");
            }
        }
        false
    }

    fn x_get_human_str_feature_clauses(bh: &CBioseq_Handle, comment: &CUser_object) -> Result<string, CException> {
        let get = |name| s_get_comment_field(comment, name);
        let mut clause = STR!("microsatellite ", get(b"STR locus name" as &[u8]), " ", get(b"Length-based allele"), " ", get(b"Bracketed repeat"));
        for f in CFeat_CI::from_bioseq(bh, &SAnnotSelector::from_feat_subtype(S::eSubtype_variation))? {
            for db in f.get_original_feature()?.dbxref.iter().flatten().filter(|x| x.db == b"dbSNP") {
                match &db.tag {
                    CObject_id::e_Str(str) => clause.extend(STR!(" ", str)),
                    CObject_id::e_Id(id) => clause.extend(format!(" {id}").bytes()),
                    CObject_id::e_not_set => {}
                }
            }
        }
        for name in [b"Flanking region" as &[u8], b"Sequencing assay code"] {
            let value = get(name);
            if !value.is_empty() {
                clause.extend(STR!(" ", value));
            }
        }
        clause.extend(b" sequence");
        Ok(clause)
    }

    fn x_get_human_str_v2_feature_clauses(comment: &CUser_object) -> string {
        let get = |name| s_get_comment_field(comment, name);
        let mut clause = STR!("microsatellite ", get(b"STR locus name" as &[u8]), " ", get(b"Length-based allele"), " ", get(b"Bracketed record seq."));
        let assay_code = get(b"Sequencing assay code");
        if !assay_code.is_empty() {
            clause.extend(STR!(" ", assay_code));
        }
        clause.extend(b" sequence");
        clause
    }
}
