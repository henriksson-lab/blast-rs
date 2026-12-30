//! objmgr/util/autodef_available_modifier: labels of the modifiers of a source.
//!
//! Left out: the class itself, which says which modifiers the sources of a set have, as only the search for the best combination of
//! modifiers needs that, and BLAST never calls it.
use crate::objects::seqfeat::*;

pub struct CAutoDefAvailableModifier;

impl CAutoDefAvailableModifier {
    pub fn get_sub_source_label(st: CSubSource_ESubtype) -> &'static str {
        match st {
            CSubSource::eSubtype_endogenous_virus_name => "endogenous virus",
            CSubSource::eSubtype_transgenic => "transgenic",
            CSubSource::eSubtype_plasmid_name => "plasmid",
            CSubSource::eSubtype_country => "country",
            CSubSource::eSubtype_chromosome => "chromosome",
            CSubSource::eSubtype_clone => "clone",
            CSubSource::eSubtype_subclone => "subclone",
            CSubSource::eSubtype_haplotype => "haplotype",
            CSubSource::eSubtype_haplogroup => "haplogroup",
            CSubSource::eSubtype_genotype => "genotype",
            CSubSource::eSubtype_sex => "sex",
            CSubSource::eSubtype_cell_line => "cell line",
            CSubSource::eSubtype_cell_type => "cell type",
            CSubSource::eSubtype_tissue_type => "tissue type",
            CSubSource::eSubtype_clone_lib => "clone lib",
            CSubSource::eSubtype_dev_stage => "dev stage",
            CSubSource::eSubtype_frequency => "frequency",
            CSubSource::eSubtype_germline => "germline",
            CSubSource::eSubtype_lab_host => "lab host",
            CSubSource::eSubtype_pop_variant => "pop variant",
            CSubSource::eSubtype_tissue_lib => "tissue lib",
            CSubSource::eSubtype_transposon_name => "transposon",
            CSubSource::eSubtype_insertion_seq_name => "insertion sequence",
            CSubSource::eSubtype_plastid_name => "plastid",
            CSubSource::eSubtype_segment => "segment",
            CSubSource::eSubtype_isolation_source => "isolation source",
            CSubSource::eSubtype_lat_lon => "lat lon",
            CSubSource::eSubtype_altitude => "altitude",
            CSubSource::eSubtype_collection_date => "collection date",
            CSubSource::eSubtype_collected_by => "collected by",
            CSubSource::eSubtype_identified_by => "identified by",
            CSubSource::eSubtype_linkage_group => "linkage group",
            _ => "",
        }
    }

    pub fn get_org_mod_label(st: COrgMod_ESubtype) -> &'static str {
        match st {
            COrgMod::eSubtype_nat_host => "specific host",
            COrgMod::eSubtype_culture_collection => "culture",
            COrgMod::eSubtype_common => "common name",
            COrgMod::eSubtype_sub_species => "subspecies",
            COrgMod::eSubtype_specimen_voucher => "voucher",
            COrgMod::eSubtype_forma_specialis => "forma specialis",
            COrgMod::eSubtype_gb_acronym => "acronym",
            COrgMod::eSubtype_gb_anamorph => "anamorph",
            COrgMod::eSubtype_gb_synonym => "synonym",
            _ => COrgMod::get_subtype_name(st),
        }
    }
}
