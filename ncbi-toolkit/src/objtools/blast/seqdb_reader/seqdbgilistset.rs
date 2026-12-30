//! objtools/blast/seqdb_reader/seqdbgilistset: the id lists that apply to a database: the user's
//! and those that alias files name.
use super::r#impl::seqdbatlas::{CSeqDBAtlas, CSeqDBFileMemMap, TIndx};
use super::r#impl::seqdbgeneral::CSeqDB_Path;
use super::r#impl::seqdbvol::CSeqDBVol;
use super::seqdbcommon::*;
use super::seqdblmdbset::CSeqDBLMDBSet;
use super::seqdbvolset::CSeqDBVolSet;
use crate::corelib::ncbidiag::{eDiag_Error, eDiag_Warning, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::seqloc::CSeq_id;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeMap;
use std::sync::Arc;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum EGiListType {
    eGiList,
    eTiList,
    eSiList,
    ePigList,
}

/// Defines a pair of integers and a sort order: large counts first.
#[derive(Clone, Copy)]
struct SSeqDB_IndexCountPair {
    m_index: i32,
    m_count: i32,
}

/// The id list of an alias file. As with `CSeqDBFileGiList` only the constructor differs.
struct CSeqDBNodeFileIdList;

impl CSeqDBNodeFileIdList {
    fn new(atlas: &'static CSeqDBAtlas, fname: &CSeqDB_Path, list_type: EGiListType) -> Result<CSeqDBGiList, CException> {
        let mut file_size: TIndx = 0;

        // Take exclusive access to the lease; it is released when this returns.
        let memlease = CSeqDBFileMemMap::from_filename(atlas, fname.get_path_s())?;
        atlas.get_file_size_l(fname.get_path_s(), &mut file_size);

        let fbeginp = memlease.get_file_data_ptr(0);
        let file = if fbeginp.is_null() { &[][..] } else { unsafe { std::slice::from_raw_parts(fbeginp, file_size as usize) } };

        let list = CSeqDBGiList::new();
        let m = list.m();
        let mut in_order = false;

        match list_type {
            EGiListType::eGiList => seq_db_read_memory_gi_list(file, &mut m.m_gis_oids, Some(&mut in_order))?,
            EGiListType::eTiList => seq_db_read_memory_ti_list(file, &mut m.m_tis_oids, Some(&mut in_order))?,
            EGiListType::eSiList => seq_db_read_memory_si_list(file, &mut m.m_sis_oids, Some(&mut in_order))?,
            EGiListType::ePigList => seq_db_read_memory_pig_list(file, &mut m.m_pigs_oids, Some(&mut in_order))?,
        }
        if in_order {
            m.m_current_order = ESortOrder::eGi;
        }
        Ok(list)
    }
}

/// Bring the Seq-ids of a version 4 list to the form that version 5 databases have.
fn s_process_seq_ids_for_v5(idlist: &mut Vec<string>) -> Result<(), CException> {
    let mut tmplist: Vec<string> = Vec::with_capacity(idlist.len());

    for id in idlist.iter() {
        match CSeq_id::from_string(id, CSeq_id::fParse_RawText | CSeq_id::fParse_AnyLocal | CSeq_id::fParse_PartialOK) {
            Ok(seqid) => {
                if seqid.is_gi() {
                    continue;
                }
                if matches!(seqid, CSeq_id::e_Pir(_) | CSeq_id::e_Prf(_)) {
                    tmplist.push(seqid.as_fasta_string());
                    continue;
                }
                tmplist.push(seqid.get_seq_id_string(true));
            }
            Err(e) => {
                err_post(eDiag_Error, e.get_msg());
                NCBI_THROW!(CSeqDBException, eArgErr, STR!("Invalid seq id: ", id));
            }
        }
    }

    if tmplist.is_empty() {
        err_post(eDiag_Warning, b"Empty seqid list");
    } else {
        tmplist.sort_unstable();
        tmplist.dedup();
    }

    *idlist = tmplist;
    Ok(())
}

fn s_process_positive_seq_ids_for_v5(user_list: &CSeqDBGiList) -> Result<(), CException> {
    let mut new_info = user_list.get_list_info().clone();
    new_info.is_v4 = false;
    user_list.set_list_info(&new_info);

    let mut idlist = Vec::new();
    user_list.get_si_list(&mut idlist);
    s_process_seq_ids_for_v5(&mut idlist)?;
    user_list.set_si_list(&idlist);
    Ok(())
}

fn s_process_negative_seq_ids_for_v5(user_list: &CSeqDBNegativeList) -> Result<(), CException> {
    let mut new_info = user_list.get_list_info().clone();
    new_info.is_v4 = false;
    user_list.set_list_info(&new_info);

    let mut idlist = user_list.get_si_list().clone();
    s_process_seq_ids_for_v5(&mut idlist)?;
    user_list.set_si_list(&idlist);
    Ok(())
}

/// True if the list must be converted.
fn s_verify_seqidlist(list_info: &SBlastSeqIdListInfo, volset: &CSeqDBVolSet, lmdb_set: &CSeqDBLMDBSet) -> Result<bool, CException> {
    if list_info.is_v4 && lmdb_set.is_blast_db_version5() {
        err_post(
            eDiag_Warning,
            b"To obtain better run time performance, please run blastdb_aliastool -seqid_file_in <INPUT_FILE_NAME> \
              -seqid_file_out <OUT_FILE_NAME> and use <OUT_FILE_NAME> as the argument to -seqidlist",
        );
        return Ok(true);
    }

    if !list_info.is_v4 && !lmdb_set.is_blast_db_version5() {
        NCBI_THROW!(CSeqDBException, eArgErr, "Seqidlist is not in BLAST db v4 format");
    }

    if list_info.db_vol_length > 0 && list_info.db_vol_length != volset.get_volume_set_length() {
        err_post(eDiag_Warning, b"Seqidlist file db info does not match input db");
    }
    Ok(false)
}

type TNodeListMap = BTreeMap<string, Arc<CSeqDBGiList>>;

pub struct CSeqDBGiListSet {
    m_atlas: &'static CSeqDBAtlas,
    m_user_list: Option<Arc<CSeqDBGiList>>,
    /// The lists of alias files, by path
    m_gi_node_list_map: TNodeListMap,
    m_ti_node_list_map: TNodeListMap,
    m_si_node_list_map: TNodeListMap,
}

/// The original has this method for GIs and for TIs. Both lists are sorted; the search skips ahead
/// in either one with growing steps.
macro_rules! DEFINE_TRANSLATE_FROM_USER_LIST {
    ($name:ident, $num:ident, $get:ident, $field:ident, $set:ident) => {
        fn $name(source: &CSeqDBGiList, target: &CSeqDBGiList) -> Result<(), CException> {
            source.insure_order(ESortOrder::eGi)?;
            target.insure_order(ESortOrder::eGi)?;

            let source_num = source.$num();
            let target_num = target.$num();

            let mut source_index = 0;
            let mut target_index = 0;

            while source_index < source_num && target_index < target_num {
                let source_id = source.$get(source_index).$field;
                let target_id = target.$get(target_index).$field;

                // Match; translate if needed

                if source_id == target_id {
                    if target.$get(target_index).oid == -1 {
                        target.$set(target_index, source.$get(source_index).oid);
                    }

                    target_index += 1;
                    source_index += 1;
                } else if source_id > target_id {
                    target_index += 1;

                    // If target is lower, try to jump ahead.

                    let mut jump = 2;
                    let mut test = target_index + jump;

                    while test < target_num && target.$get(test).$field < source_id {
                        target_index = test;
                        jump *= 2;
                        test = target_index + jump;
                    }
                } else {
                    source_index += 1;

                    // If source is lower, try to jump ahead.

                    let mut jump = 2;
                    let mut test = source_index + jump;

                    while test < source_num && source.$get(test).$field < target_id {
                        source_index = test;
                        jump *= 2;
                        test = source_index + jump;
                    }
                }
            }
            Ok(())
        }
    };
}

impl CSeqDBGiListSet {
    /// Resolves the ids of the user's lists to OIDs.
    pub fn new(
        atlas: &'static CSeqDBAtlas,
        volset: &CSeqDBVolSet,
        user_list: Option<&Arc<CSeqDBGiList>>,
        neg_list: Option<&Arc<CSeqDBNegativeList>>,
        lmdb_set: &CSeqDBLMDBSet,
    ) -> Result<Self, CException> {
        if let Some(user_list) = user_list {
            Self::x_resolve_positive_list(volset, user_list, lmdb_set)?;
        }
        if let Some(neg_list) = neg_list {
            Self::x_resolve_negative_list(volset, neg_list, lmdb_set)?;
        }
        Ok(CSeqDBGiListSet {
            m_atlas: atlas,
            m_user_list: user_list.cloned(),
            m_gi_node_list_map: TNodeListMap::new(),
            m_ti_node_list_map: TNodeListMap::new(),
            m_si_node_list_map: TNodeListMap::new(),
        })
    }

    pub fn get_user_mask_opts(&self) -> u64 {
        self.m_user_list.as_ref().map_or(0, |l| l.get_mask_opts())
    }

    fn x_resolve_positive_list(volset: &CSeqDBVolSet, user_list: &CSeqDBGiList, lmdb_set: &CSeqDBLMDBSet) -> Result<(), CException> {
        if !user_list.not_empty() {
            return Ok(());
        }
        let is_v5 = lmdb_set.is_blast_db_version5();
        if user_list.get_num_sis() > 0 && s_verify_seqidlist(user_list.get_list_info(), volset, lmdb_set)? {
            s_process_positive_seq_ids_for_v5(user_list)?;
        }
        if user_list.get_num_tax_ids() > 0 && !is_v5 {
            NCBI_THROW!(CSeqDBException, eArgErr, "Taxonomy filtering is not supported in v4 BLAST dbs");
        }

        if is_v5 {
            if user_list.get_num_sis() > 0 {
                let mut accs = Vec::new();
                let mut oids = Vec::new();
                user_list.get_si_list(&mut accs);
                lmdb_set.accessions_to_oids(&accs, &mut oids)?;
                for (i, oid) in oids.iter().enumerate() {
                    user_list.set_si_translation(i as i32, *oid);
                }
            }
            if user_list.get_num_tax_ids() > 0 {
                let oids = user_list.set_oids_for_tax_ids_list();
                let tax_ids = user_list.set_tax_ids_list();
                lmdb_set.tax_ids_to_oids(tax_ids, oids)?;
            }
            if user_list.get_num_gis() == 0 && user_list.get_num_tis() == 0 && user_list.get_num_pigs() == 0 {
                return Ok(());
            }
        }

        if user_list.get_num_sis() > 0 && !is_v5 {
            user_list.preprocess_ids_for_isam_si_lookup()?;
        }

        // We assume that all id lookups for a volume are done at once, and that searching the
        // largest volumes first resolves the most ids. The original's `std::sort` keeps volumes
        // of one size in order for up to 24 volumes (libc++); here they always are.

        let mut oids_per_volume: Vec<_> = (0..volset.get_num_vols())
            .map(|i| {
                let vol = volset.get_vol_entry(i).unwrap();
                SSeqDB_IndexCountPair { m_index: i, m_count: vol.oid_end() - vol.oid_start() }
            })
            .collect();
        oids_per_volume.sort_by(|a, b| b.m_count.cmp(&a.m_count));

        for v in &oids_per_volume {
            // Note: The implied ISAM lookups here will sort by GI.
            volset.get_vol(v.m_index).unwrap().ids_to_oids(user_list)?;
        }
        Ok(())
    }

    fn x_resolve_negative_list(volset: &CSeqDBVolSet, neg_list: &CSeqDBNegativeList, lmdb_set: &CSeqDBLMDBSet) -> Result<(), CException> {
        if !neg_list.not_empty() {
            return Ok(());
        }
        let is_v5 = lmdb_set.is_blast_db_version5();
        if neg_list.get_num_sis() > 0 && s_verify_seqidlist(neg_list.get_list_info(), volset, lmdb_set)? {
            s_process_negative_seq_ids_for_v5(neg_list)?;
        }
        if neg_list.get_num_tax_ids() > 0 && !is_v5 {
            NCBI_THROW!(CSeqDBException, eArgErr, "Taxonomy filtering is not supported in v4 BLAST dbs");
        }

        if is_v5 {
            // As in the original, either of these replaces what is in the list of OIDs.
            if neg_list.get_num_sis() > 0 {
                let oids = neg_list.set_excluded_oids();
                lmdb_set.negative_seq_ids_to_oids(neg_list.get_si_list(), oids)?;
            }
            if neg_list.get_num_tax_ids() > 0 {
                let oids = neg_list.set_excluded_oids();
                let tax_ids = neg_list.set_tax_ids_list();
                lmdb_set.negative_tax_ids_to_oids(tax_ids, oids)?;
            }
            if neg_list.get_num_gis() == 0 && neg_list.get_num_tis() == 0 && neg_list.get_num_pigs() == 0 {
                return Ok(());
            }
        }

        if neg_list.get_num_sis() > 0 && !is_v5 {
            neg_list.preprocess_ids_for_isam_si_lookup()?;
        }

        if neg_list.get_num_pigs() > 0 {
            let pigs = CSeqDBGiList::new();
            pigs.reserve_pigs(neg_list.get_num_pigs() as usize);
            for p in neg_list.get_pig_list() {
                pigs.add_pig(*p);
            }
            for v in volset.vols() {
                v.ids_to_oids(&pigs)?;
            }
            let exclude_oid_list = neg_list.set_excluded_oids();
            for o in 0..pigs.get_num_pigs() {
                let pig = pigs.get_pig_oid(o);
                if pig.oid != -1 {
                    exclude_oid_list.push(pig.oid);
                }
            }
        }

        // We don't bother to sort these since every volume must be examined for all ids.
        for v in volset.vols() {
            v.ids_to_oids_negative(neg_list)?;
        }
        Ok(())
    }

    /// Get the id list of an alias file, with the OIDs that the volume has for its ids.
    pub fn get_node_id_list(&mut self, filename: &CSeqDB_Path, volp: &CSeqDBVol, list_type: EGiListType) -> Result<Arc<CSeqDBGiList>, CException> {
        // Note: possibly the atlas should have a method to add and subtract pseudo allocations
        // from the memory bound; this would allow GI list vectors to share the memory bound.

        let map_ref = match list_type {
            EGiListType::eGiList => &mut self.m_gi_node_list_map,
            EGiListType::eTiList => &mut self.m_ti_node_list_map,
            _ => &mut self.m_si_node_list_map,
        };

        let gilist = match map_ref.get(filename.get_path_s()) {
            Some(l) => l.clone(),
            None => {
                let gilist = Arc::new(CSeqDBNodeFileIdList::new(self.m_atlas, filename, list_type)?);
                if let Some(user_list) = &self.m_user_list {
                    Self::x_translate_from_user_list(user_list, &gilist)?;
                }
                map_ref.insert(filename.get_path_s().clone(), gilist.clone());
                gilist
            }
        };

        // Note: translation from the user list only works if the types of ids are the same. If
        // they aren't, or if there is no user list, the ids are looked up in the volume.

        let mixed_ids = match &self.m_user_list {
            None => true,
            Some(u) => {
                u.get_num_sis() != 0
                    || u.get_num_tax_ids() != 0
                    || (u.get_num_tis() != 0 && gilist.get_num_gis() != 0)
                    || (u.get_num_gis() != 0 && gilist.get_num_tis() != 0)
            }
        };

        if mixed_ids {
            if gilist.get_num_sis() > 0 {
                gilist.preprocess_ids_for_isam_si_lookup()?;
            }
            volp.ids_to_oids(&gilist)?;
        }

        // If there is a volume GI list, it will also be attached to the volume, and replaces the
        // user GI list attachment (if there was one).

        volp.attach_volume_gi_list(&gilist);

        Ok(gilist)
    }

    DEFINE_TRANSLATE_FROM_USER_LIST!(x_translate_gis_from_user_list, get_num_gis, get_gi_oid, gi, set_gi_translation);
    DEFINE_TRANSLATE_FROM_USER_LIST!(x_translate_tis_from_user_list, get_num_tis, get_ti_oid, ti, set_ti_translation);

    fn x_translate_from_user_list(user_list: &CSeqDBGiList, gilist: &CSeqDBGiList) -> Result<(), CException> {
        Self::x_translate_gis_from_user_list(user_list, gilist)?;
        Self::x_translate_tis_from_user_list(user_list, gilist)
    }
}
