//! objtools/blast/blastdb_format/blastdb_dataextract: extracts data of sequences in BLAST databases.
//!
//! `CBlastDBExtractor` is left out: of the programs, only `blast_vdb_cmd` uses it.
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::string;
use crate::objects::*;
use crate::objtools::align_format::align_format_util::CAlignFormatUtil;
use crate::objtools::blast::seqdb_reader::seqdb::{CSeqDB, TSequenceRanges};
use crate::objtools::blast::seqdb_reader::seqdbcommon::SSeqDBTaxInfo;
use crate::serial::objistrasnb::eFNP_Default;
use crate::serial::objostrasn::CObjectOStreamAsn;
use crate::util::range::TSeqRange;
use crate::util::sequtil::sequtil::CSeqUtil;
use crate::util::sequtil::sequtil_manip::CSeqManip;
use crate::{NCBI_THROW, STR};

const NOT_AVAILABLE: &[u8] = b"N/A";
const SEPARATOR: &[u8] = b";";
const CTRL_A: &[u8] = b"\x01";
const kNoMasksFound: &[u8] = b"none";
const kStandardSeparator: &[u8] = b" >";

/// The title in the descriptions of a sequence, or nothing
fn s_get_title(bioseq: &CBioseq) -> string {
    debug_assert!(bioseq.descr.is_some());
    for desc in bioseq.descr.iter().flat_map(|d| d.iter()) {
        if let CSeqdesc::e_Title(title) = desc {
            return title.clone();
        }
    }
    string::new()
}

fn s_configure_defline_title(title: &string, use_ctrl_a: bool) -> Result<string, CException> {
    let kSeparator = if use_ctrl_a { CTRL_A } else { kStandardSeparator };
    let mut retval = string::new();
    let mut tokens = Vec::new();
    NStr::split(title, kStandardSeparator, &mut tokens, NStr::fSplit_ByPattern)?;
    for (idx, token) in tokens.iter().enumerate() {
        if idx == 0 {
            retval.extend_from_slice(token);
            continue;
        }
        let pos = token.iter().position(|&c| c == b' ');
        let kPossibleId = &token[..pos.unwrap_or(token.len())];
        let mut seqids = Vec::new();
        let _ = CSeq_id::parse_ids(&mut seqids, kPossibleId, CSeq_id::fParse_PartialOK);
        if !seqids.is_empty() {
            retval.extend_from_slice(kSeparator);
            let id = deref(find_best_choice(&seqids, CSeq_id::text_score))?;
            retval.extend(CAlignFormatUtil::get_bare_id(id));
            if let Some(pos) = pos {
                retval.extend_from_slice(&token[pos..]);
            }
        } else {
            retval.extend_from_slice(kStandardSeparator);
            retval.extend_from_slice(token);
        }
    }
    Ok(retval)
}

fn s_check_name(name: &string) -> string {
    if name == b"-" || name == b"unclassified" {
        return NOT_AVAILABLE.into();
    }
    name.clone()
}

/// Which fields of a defline are wanted
#[derive(Clone, Copy, Default)]
pub struct BlastDeflineFields {
    pub accession: bool,
    pub seq_id: bool,
    pub gi: bool,
    pub title: bool,
    pub membership: bool,
    pub tax_id: bool,
    pub leaf_node_tax_ids: bool,
    pub tax_names: bool,
    pub leaf_node_tax_names: bool,
    pub pig: bool,
    pub links: bool,
    pub asn_defline: bool,
}

pub struct CBlastDeflineUtil;

/// `FieldIndex`
impl CBlastDeflineUtil {
    pub const accession: usize = 0;
    pub const seq_id: usize = 1;
    pub const gi: usize = 2;
    pub const title: usize = 3;
    pub const membership: usize = 4;
    pub const pig: usize = 5;
    pub const tax_id: usize = 6;
    pub const leaf_node_tax_ids: usize = 7;
    pub const scientific_name: usize = 8;
    pub const leaf_node_scientific_names: usize = 9;
    pub const common_name: usize = 10;
    pub const leaf_node_common_names: usize = 11;
    pub const blast_name: usize = 12;
    pub const super_kingdom: usize = 13;
    pub const links: usize = 14;
    pub const asn_defline: usize = 15;
    pub const max_index: usize = 16;
}

impl CBlastDeflineUtil {
    /// The data of the defline that has the id `target_id`
    pub fn extract_data_from_blast_defline_set(dl_set: &CBlast_def_line_set, results: &mut Vec<string>, fields: BlastDeflineFields, target_id: &string, use_long_id: bool) -> Result<(), CException> {
        let target_seq_id = CSeq_id::from_string(target_id, CSeq_id::fParse_PartialOK | CSeq_id::fParse_Default)?;
        let num_id = NStr::string_to_int8(target_id, 0, 10).ok();

        for itr in dl_set.iter() {
            for id in &itr.seqid {
                if id.r#match(&target_seq_id) || matches!(id, CSeq_id::e_Gi(gi) if Some(*gi) == num_id) {
                    return Self::extract_data_from_blast_defline(itr, results, fields, use_long_id);
                }
            }
        }

        NCBI_THROW!(CException, eInvalid = "eInvalid", STR!("Failed to find target id ", target_id))
    }

    pub fn extract_data_from_blast_defline(dl: &CBlast_def_line, results: &mut Vec<string>, fields: BlastDeflineFields, _use_long_id: bool) -> Result<(), CException> {
        results.clear();
        results.resize(Self::max_index, string::new());
        if fields.gi {
            results[Self::gi] = NOT_AVAILABLE.into();
            for id in &dl.seqid {
                if let CSeq_id::e_Gi(gi) = id {
                    results[Self::gi] = gi.to_string().into();
                    break;
                }
            }
        }
        if fields.accession || fields.seq_id {
            let the_id = deref(find_best_choice(&dl.seqid, CSeq_id::worst_rank_score))?;
            if fields.seq_id {
                results[Self::seq_id] = the_id.as_fasta_string();
            }
            if fields.accession {
                results[Self::accession] = CAlignFormatUtil::get_bare_id(the_id);
            }
        }
        if fields.title {
            results[Self::title] = dl.title.clone().unwrap_or_else(|| NOT_AVAILABLE.into());
        }
        if fields.tax_id || fields.tax_names {
            let tax_id = dl.taxid.unwrap_or(0);
            if fields.tax_id {
                results[Self::tax_id] = tax_id.to_string().into();
            }
            if fields.tax_names {
                let mut taxinfo = SSeqDBTaxInfo::default();
                match CSeqDB::get_tax_info(tax_id, &mut taxinfo) {
                    Ok(()) => {
                        results[Self::blast_name] = s_check_name(&taxinfo.blast_name);
                        results[Self::super_kingdom] = s_check_name(&taxinfo.s_kingdom);
                        results[Self::scientific_name] = taxinfo.scientific_name;
                        results[Self::common_name] = taxinfo.common_name;
                    }
                    Err(_) => {
                        for i in [Self::scientific_name, Self::common_name, Self::blast_name, Self::super_kingdom] {
                            results[i] = NOT_AVAILABLE.into();
                        }
                    }
                }
            }
        }
        if fields.leaf_node_tax_ids || fields.leaf_node_tax_names {
            let mut tax_id_set = dl.get_leaf_tax_ids();
            if tax_id_set.is_empty() {
                tax_id_set.insert(dl.taxid.unwrap_or(0));
            }

            let mut separator: &[u8] = b"";
            for itr in &tax_id_set {
                if fields.leaf_node_tax_names {
                    let mut taxinfo = SSeqDBTaxInfo::default();
                    if CSeqDB::get_tax_info(*itr, &mut taxinfo).is_err() {
                        taxinfo.scientific_name = NOT_AVAILABLE.into();
                        taxinfo.common_name = NOT_AVAILABLE.into();
                    }
                    results[Self::leaf_node_scientific_names].extend(STR!(separator, taxinfo.scientific_name));
                    results[Self::leaf_node_common_names].extend(STR!(separator, taxinfo.common_name));
                }
                results[Self::leaf_node_tax_ids].extend(STR!(separator, itr.to_string()));
                separator = SEPARATOR;
            }
        }

        if fields.membership {
            let mut membership = 0i32;
            for memb_int in dl.memberships.iter().flatten() {
                membership = membership.wrapping_add(*memb_int);
            }
            results[Self::membership] = membership.to_string().into();
        }

        if fields.pig {
            let pig = dl.other_info.iter().flatten().copied().find(|&itr| itr != -1).unwrap_or(-1);
            results[Self::pig] = pig.to_string().into();
        }
        if fields.links {
            match &dl.links {
                Some(links) => {
                    for links_int in links {
                        results[Self::links].extend(STR!(links_int.to_string(), SEPARATOR));
                    }
                }
                None => results[Self::links] = NOT_AVAILABLE.into(),
            }
        }

        if fields.asn_defline {
            let mut tmp = CObjectOStreamAsn::new(eFNP_Default);
            tmp.write(dl)?;
            results[Self::asn_defline] = tmp.into_bytes();
        }
        Ok(())
    }

    /// The FASTA defline of a sequence, with the ids of a sequence
    pub fn process_fasta_deflines(bioseq: &CBioseq, out: &mut string, use_ctrla: bool) -> Result<(), CException> {
        out.clear();

        let Some(id) = bioseq.id.first() else {
            return Ok(());
        };

        if matches!(id, CSeq_id::e_General(dbtag) if dbtag.db == b"BL_ORD_ID") {
            *out = STR!(">", s_get_title(bioseq), "\n");
        } else if matches!(id, CSeq_id::e_Local(_)) {
            let lcl_tmp = id.as_fasta_string();
            *out = STR!(">", lcl_tmp[4..], " ", s_get_title(bioseq), "\n");
        } else {
            let id = deref(find_best_choice(&bioseq.id, CSeq_id::text_score))?;
            *out = STR!(">", CAlignFormatUtil::get_bare_id(id), " ");
            let title = s_get_title(bioseq);
            out.extend(s_configure_defline_title(&title, use_ctrla)?);
            out.push(b'\n');
        }
        Ok(())
    }

    /// The same for a part of the sequence
    pub fn process_fasta_deflines_location(bioseq: &CBioseq, out: &mut string, use_ctrla: bool, location: Option<&CSeq_loc>, strand: ENa_strand) -> Result<(), CException> {
        out.clear();

        let Some(id) = bioseq.id.first() else {
            return Ok(());
        };

        let mut range = string::new();
        if let Some(location) = location {
            let start = location.get_start(eExtreme_Biological)?.wrapping_add(1) as i32;
            let stop = location.get_stop(eExtreme_Biological)?.wrapping_add(1) as i32;
            range = if strand == eNa_strand_minus { format!(":c{stop}-{start} ") } else { format!(":{start}-{stop} ") }.into();
        }
        let range_or_space: &[u8] = if range.is_empty() { b" " } else { &range };

        if matches!(id, CSeq_id::e_General(dbtag) if dbtag.db == b"BL_ORD_ID") {
            *out = STR!(">", range, s_get_title(bioseq), "\n");
        } else if matches!(id, CSeq_id::e_Local(_)) {
            let lcl_tmp = id.as_fasta_string();
            *out = STR!(">", lcl_tmp[4..], range_or_space, s_get_title(bioseq), "\n");
        } else {
            let id = deref(find_best_choice(&bioseq.id, CSeq_id::text_score))?;
            *out = STR!(">", CAlignFormatUtil::get_bare_id(id), range_or_space);
            let title = s_get_title(bioseq);
            out.extend(s_configure_defline_title(&title, use_ctrla)?);
            out.push(b'\n');
        }
        Ok(())
    }
}

pub struct CBlastSeqUtil;

impl CBlastSeqUtil {
    /// Get hash value for a given sequence: `CChecksum(eCRC32ZIP)`, with its final inversion undone
    pub fn get_seq_hash(buffer: &[u8]) -> u32 {
        const TABLE: [u32; 256] = {
            let mut table = [0; 256];
            let mut i = 0;
            while i < 256 {
                let mut v = i as u32;
                let mut j = 0;
                while j < 8 {
                    v = if v & 1 != 0 { (v >> 1) ^ 0xEDB88320 } else { v >> 1 };
                    j += 1;
                }
                table[i] = v;
                i += 1;
            }
            table
        };
        let mut crc = !0u32;
        for &c in buffer {
            if c != b'\n' {
                crc = (crc >> 8) ^ TABLE[((crc ^ c as u32) & 0xff) as usize];
            }
        }
        crc
    }

    /// Lower case for the masked parts of a sequence, or of its range `r` if that isn't empty
    pub fn apply_seq_mask(seq: &mut string, masks: &TSequenceRanges, r: TSeqRange) {
        if r.empty() {
            for itr in masks.iter() {
                seq[itr.first as usize..itr.second as usize].make_ascii_lowercase();
            }
        } else {
            let r_from = r.get_from();
            for itr in masks.iter() {
                let mask = TSeqRange::new(itr.first, itr.second.wrapping_sub(1));
                if mask.get_from() > r.get_to() {
                    break;
                }

                let tmp = r.intersection_with(&mask);
                if !tmp.empty() {
                    seq[(tmp.get_from() - r_from) as usize..(tmp.get_to_open() - r_from) as usize].make_ascii_lowercase();
                }
            }
        }
    }

    pub fn get_reverse_strand_seq(seq: &mut string) -> Result<(), CException> {
        let length = seq.len() as TSeqPos;
        CSeqManip::reverse_complement_in_place(seq, CSeqUtil::e_Iupacna, 0, length)?;
        Ok(())
    }

    pub fn get_masks_string(masks: &TSequenceRanges) -> string {
        let mut out = string::new();
        for range in masks.iter() {
            out.extend(STR!(range.first.to_string(), "-", range.second.to_string(), SEPARATOR));
        }
        if out.is_empty() { kNoMasksFound.into() } else { out }
    }
}
