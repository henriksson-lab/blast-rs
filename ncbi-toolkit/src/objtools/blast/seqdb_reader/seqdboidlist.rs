//! objtools/blast/seqdb_reader/seqdboidlist: which OIDs of the volumes are in the database, after
//! what alias files and the user's lists include and exclude.
//!
//! The original's `m_Lease` is never used and is left out, with `UnLease`.
use super::r#impl::seqdbatlas::{CSeqDBAtlas, CSeqDBFileMemMap, TIndx};
use super::r#impl::seqdbfile::{CSeqDBRawFile, ReadSwapped};
use super::r#impl::seqdbgeneral::CSeqDB_Path;
use super::seqdbbitset::{CSeqDB_BitSet, ESpecialCase};
use super::seqdbcommon::*;
use super::seqdbfilter::{CSeqDB_FilterTree, EMaskType};
use super::seqdbgilistset::{CSeqDBGiListSet, EGiListType};
use super::seqdblmdbset::CSeqDBLMDBSet;
use super::seqdbvolset::{CSeqDBVolEntry, CSeqDBVolSet};
use crate::corelib::ncbidiag::{eDiag_Info, log_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::CFile;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbiutil::{std_list_sort, std_set_difference, std_set_intersection};
use crate::corelib::string;
use crate::objects::TTaxId;
use crate::objects::seqloc::CSeq_id;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::sync::Arc;

pub struct CSeqDBOIDList {
    m_atlas: &'static CSeqDBAtlas,
    /// The total number of OIDs represented in the bit set.
    m_num_oids: i32,
    /// An OID bit set covering all volumes.
    m_all_bits: CSeqDB_BitSet,
}

impl CSeqDBOIDList {
    pub fn new(
        atlas: &'static CSeqDBAtlas,
        volset: &CSeqDBVolSet,
        filters: &CSeqDB_FilterTree,
        gi_list: Option<&Arc<CSeqDBGiList>>,
        neg_list: Option<&Arc<CSeqDBNegativeList>>,
        lmdb_set: &CSeqDBLMDBSet,
    ) -> Result<Self, CException> {
        debug_assert!(gi_list.is_some() || neg_list.is_some() || filters.has_filter());
        let mut list = CSeqDBOIDList { m_atlas: atlas, m_num_oids: 0, m_all_bits: CSeqDB_BitSet::new() };
        list.x_setup(volset, filters, gi_list, neg_list, lmdb_set)?;
        Ok(list)
    }

    /// Find an included OID from the given one on.
    pub fn check_or_find_oid(&self, next_oid: &mut i32) -> bool {
        let mut bit = *next_oid as usize;
        let found = self.m_all_bits.check_or_find_bit(&mut bit);
        *next_oid = bit as i32;
        debug_assert!(*next_oid as usize == bit);
        found
    }

    fn x_is_set(&self, oid: i32) -> bool {
        oid < self.m_num_oids && self.m_all_bits.get_bit(oid as usize)
    }

    // The general rule I am following in these methods is to use byte computations except during
    // actual looping.

    fn x_setup(
        &mut self,
        volset: &CSeqDBVolSet,
        filters: &CSeqDB_FilterTree,
        gi_list: Option<&Arc<CSeqDBGiList>>,
        neg_list: Option<&Arc<CSeqDBNegativeList>>,
        lmdb_set: &CSeqDBLMDBSet,
    ) -> Result<(), CException> {
        // First, get the memory space for the OID bitmap and clear it.

        self.m_num_oids = volset.get_num_oids();
        self.m_all_bits = CSeqDB_BitSet::from_range(0, self.m_num_oids as usize, ESpecialCase::eNone);

        // If a volume is specified more than once, its filters are combined.

        let mut gi_list_set = CSeqDBGiListSet::new(self.m_atlas, volset, gi_list, neg_list, lmdb_set)?;
        let is_v5 = lmdb_set.is_blast_db_version5();

        // Then get the list of filenames and offsets to overlay onto it.

        for i in 0..volset.get_num_vols() {
            let v1 = volset.get_vol_entry(i).unwrap();
            let mut vol_bits = self.x_compute_filters(filters, v1, &mut gi_list_set, is_v5)?;
            self.m_all_bits.union_with(&mut vol_bits, true);
        }

        if is_v5 && filters.has_filter() {
            let mut f_bits = CSeqDB_BitSet::from_range(0, self.m_num_oids as usize, ESpecialCase::eNone);
            f_bits.assign_bit_range(0, self.m_num_oids as usize, true);
            if x_compute_filters_v5(volset, filters, lmdb_set, &mut f_bits, gi_list, neg_list)? {
                self.m_all_bits.intersect_with(&mut f_bits, true);
            }
        }

        // If a GI list was specified, use it to filter the oid list (it may also contain
        // Seq-ids, TIs and so on).

        if let Some(gi_list) = gi_list {
            self.x_apply_user_gi_list(gi_list);
        }
        if let Some(neg_list) = neg_list {
            self.x_apply_negative_list(neg_list, is_v5);
        }

        while self.m_num_oids != 0 && !self.x_is_set(self.m_num_oids - 1) {
            self.m_num_oids -= 1;
        }

        log_post(eDiag_Info, &STR!("Num Of Oids: ", self.m_num_oids.to_string()));
        Ok(())
    }

    /// The OIDs of a volume that a (part of a) filter tree includes.
    fn x_compute_filters(&self, filters: &CSeqDB_FilterTree, vol: &CSeqDBVolEntry, gis: &mut CSeqDBGiListSet, is_blast_dbv5: bool) -> Result<CSeqDB_BitSet, CException> {
        let vn = vol.vol().get_vol_name();
        let ft = filters.specialize(vn);
        let ft = deref(ft.as_ref())?;

        let vol_start = vol.oid_start() as usize;
        let vol_end = vol.oid_end() as usize;

        // Step 1: Compute the bitmap of all sub-nodes, or'ed together.

        let vols = ft.get_volumes().len();
        debug_assert!(vols != 0 || !ft.get_nodes().is_empty());

        let mut volume_map;
        if vols > 0 {
            debug_assert!(ft.get_volumes().iter().all(|v| v.get_base_path_s() == ft.get_volumes()[0].get_base_path_s()));

            volume_map = CSeqDB_BitSet::from_range(vol_start, vol_end, ESpecialCase::eAllSet);
        } else {
            volume_map = CSeqDB_BitSet::from_range(vol_start, vol_end, ESpecialCase::eAllClear);

            for sub in ft.get_nodes() {
                let mut sub_bits = self.x_compute_filters(sub, vol, gis, is_blast_dbv5)?;
                volume_map.union_with(&mut sub_bits, true);
            }
        }

        // Now, apply any filters found here.

        let mut filter = CSeqDB_BitSet::from_range(vol_start, vol_end, ESpecialCase::eAllSet);

        // First, apply any 'range' filters, because they can be combined very efficiently.

        for mask in ft.get_filters() {
            if mask.get_type() == EMaskType::eOidRange {
                let mut r2 = CSeqDB_BitSet::from_range(mask.get_begin() as usize, mask.get_end() as usize, ESpecialCase::eAllSet);
                filter.intersect_with(&mut r2, true);
            } else if mask.get_type() == EMaskType::eMemBit {
                // TODO, adding vol-specific OIDMASK
                vol.vol().set_mem_bit(mask.get_mem_bit())?;
            }
        }

        for mask in ft.get_filters() {
            let list_type = match mask.get_type() {
                EMaskType::eOidRange | EMaskType::eMemBit | EMaskType::eTaxIdList => continue,
                EMaskType::eSiList if is_blast_dbv5 => continue,
                EMaskType::eOidList => {
                    let mut f = self.x_get_oid_mask(mask.get_path(), vol_start, vol_end)?;
                    vol.vol().set_oid_mask_type(mask.get_oid_mask_type());
                    filter.intersect_with(&mut f, true);
                    continue;
                }
                EMaskType::eSiList => EGiListType::eSiList,
                EMaskType::eTiList => EGiListType::eTiList,
                EMaskType::eGiList => EGiListType::eGiList,
            };
            let idlist = gis.get_node_id_list(mask.get_path(), vol.vol(), list_type)?;
            let mut f = self.x_ids_to_bit_set(&idlist, vol.oid_start(), vol.oid_end());
            filter.intersect_with(&mut f, true);
        }

        if gis.get_user_mask_opts() != 0 {
            let v = vol.vol();
            let is_protein = v.get_seq_type() == b'p';
            if gis.get_user_mask_opts() & fExcludeModel as u64 != 0 {
                let path_str = STR!(v.get_vol_name(), ".", seq_db_get_oid_mask_file_ext(is_protein, fExcludeModel)?);
                let mask_path = CSeqDB_Path::new(&path_str);
                if !CFile::new(&path_str).exists() {
                    NCBI_THROW!(CSeqDBException, eArgErr, "Oid Mask file not found");
                }
                let mut m = self.x_get_oid_mask(&mask_path, vol_start, vol_end)?;
                filter.intersect_with(&mut m, true);
            }
        }

        // Now combine the filters with the bitmap of the sub-nodes.

        volume_map.intersect_with(&mut filter, true);
        Ok(volume_map)
    }

    fn x_apply_user_gi_list(&mut self, gis: &CSeqDBGiList) {
        if gis.empty() {
            self.x_clear_bit_range(0, self.m_num_oids);
            self.m_num_oids = 0;
            return;
        }

        // This is the trivial way to 'sort' OIDs; build a bit vector spanning the OID range,
        // turn on the bit indexed by each included OID, and then scan the vector sequentially.
        // This technique also uniqifies the set, which is desirable here.

        let num_oids = self.m_num_oids;
        if gis.get_num_gis() != 0 || gis.get_num_sis() != 0 || gis.get_num_tis() != 0 || gis.get_num_pigs() != 0 {
            let mut gilist_oids = CSeqDB_BitSet::from_range(0, num_oids as usize, ESpecialCase::eNone);

            let mut set = |oid: i32| {
                if oid != -1 && oid < num_oids {
                    gilist_oids.set_bit(oid as usize);
                }
            };

            for j in 0..gis.get_num_gis() {
                set(gis.get_gi_oid(j).oid);
            }
            for j in 0..gis.get_num_sis() {
                set(gis.get_si_oid(j).oid);
            }
            for j in 0..gis.get_num_tis() {
                set(gis.get_ti_oid(j).oid);
            }
            for j in 0..gis.get_num_pigs() {
                set(gis.get_pig_oid(j).oid);
            }
            self.m_all_bits.intersect_with(&mut gilist_oids, true);
        }

        let oids_tax = gis.get_oids_for_tax_ids_list();
        if !oids_tax.is_empty() {
            let mut taxlist_oids = CSeqDB_BitSet::from_range(0, num_oids as usize, ESpecialCase::eNone);
            for oid in oids_tax {
                if *oid < num_oids {
                    taxlist_oids.set_bit(*oid as usize);
                }
            }
            self.m_all_bits.intersect_with(&mut taxlist_oids, true);
        }
    }

    fn x_apply_negative_list(&mut self, nlist: &CSeqDBNegativeList, is_v5: bool) {
        // We require a normalized list in order to turn bits off.
        self.m_all_bits.normalize();

        // Of a version 5 database of which only some volumes are used, the list has -1 for the
        // sequences of the others. The original passes these on to `ClearBit` as well, which is
        // then outside the bits.
        for oid in nlist.get_excluded_oids() {
            if *oid != -1 {
                self.m_all_bits.clear_bit(*oid as usize);
            }
        }

        if (!is_v5 && nlist.get_num_sis() > 0) || nlist.get_num_gis() > 0 || nlist.get_num_tis() > 0 {
            // Intersect the user GI list with the OID bit map.

            // Iterate over the bitmap, clearing bits we find there but not in the bool vector.
            // For very dense OID bit maps, it might be faster to use two similarly implemented
            // bitmaps and AND them together word-by-word.

            let max = nlist.get_num_oids();

            // Clear any OIDs after the included range.

            if max < self.m_num_oids {
                let mut new_range = CSeqDB_BitSet::from_range(0, max as usize, ESpecialCase::eAllSet);
                self.m_all_bits.intersect_with(&mut new_range, true);
            }

            // If a 'get next included oid' method was added to the negative list, the following
            // loop could be made a bit faster.

            for oid in 0..max {
                if !nlist.get_oid_status(oid) {
                    self.m_all_bits.clear_bit(oid as usize);
                }
            }
        }
    }

    fn x_ids_to_bit_set(&self, gilist: &CSeqDBGiList, oid_start: i32, oid_end: i32) -> CSeqDB_BitSet {
        let mut bitset = CSeqDB_BitSet::from_range(oid_start as usize, oid_end as usize, ESpecialCase::eNone);
        let mut prev_oid = -1;

        let mut set = |oid: i32| {
            if oid != prev_oid {
                if oid >= oid_start && oid < oid_end {
                    bitset.set_bit(oid as usize);
                }
                prev_oid = oid;
            }
        };

        for i in 0..gilist.get_num_gis() {
            set(gilist.get_gi_oid(i).oid);
        }
        for i in 0..gilist.get_num_tis() {
            set(gilist.get_ti_oid(i).oid);
        }
        for i in 0..gilist.get_num_sis() {
            set(gilist.get_si_oid(i).oid);
        }
        bitset
    }

    fn x_clear_bit_range(&mut self, oid_start: i32, oid_end: i32) {
        self.m_all_bits.assign_bit_range(oid_start as usize, oid_end as usize, false);
    }

    /// Read an OID mask file.
    fn x_get_oid_mask(&self, r#fn: &CSeqDB_Path, vol_start: usize, vol_end: usize) -> Result<CSeqDB_BitSet, CException> {
        // Open file and get pointers

        let mut volmask = CSeqDBRawFile::new(self.m_atlas);
        let lease = CSeqDBFileMemMap::new(self.m_atlas);
        let mut num_oids = 0u32;

        volmask.open(r#fn);
        lease.init(r#fn.get_path_s())?;

        let mut bitset;
        unsafe {
            u32::read_swapped(&volmask, &lease, 0, &mut num_oids)?;

            // This is the index of the last oid, not the count of oids...
            num_oids = num_oids.wrapping_add(1);

            let file_length = volmask.get_file_length();

            // Cast forces signed/unsigned conversion.
            volmask.get_file_data_ptr(&lease, 4, file_length)?;

            // A file that is too short for its number of OIDs is not read beyond its end.
            let bytes = (num_oids as usize).wrapping_add(31) as u32 as usize / 32 * 4;
            let bitmap = std::slice::from_raw_parts(lease.get_file_data_ptr(4), bytes.min((file_length - 4 as TIndx) as usize));

            bitset = CSeqDB_BitSet::from_bytes(vol_start, vol_end, bitmap);
        }

        // Disable any enabled bits occuring after the volume end point [this should not normally
        // occur.]

        let mut oid = vol_end;
        while bitset.check_or_find_bit(&mut oid) {
            bitset.clear_bit(oid);
            oid += 1;
        }

        Ok(bitset)
    }
}

/// Attach the list to the volumes with these names, and get the others.
fn s_get_filtered_oid_range<'a>(volset: &'a CSeqDBVolSet, vol_basenames: &[string], excluded_vols: &mut Vec<&'a CSeqDBVolEntry>, si_list: &Arc<CSeqDBGiList>) {
    excluded_vols.clear();
    for i in 0..volset.get_num_vols() {
        let vol = volset.get_vol(i).unwrap();
        if vol_basenames.contains(vol.get_vol_name()) {
            vol.attach_volume_gi_list(si_list);
            continue;
        }
        excluded_vols.push(volset.get_vol_entry(i).unwrap());
    }
}

fn s_is_oid_in_filtered_vol(oid: TOid, excluded_vols: &[&CSeqDBVolEntry]) -> bool {
    excluded_vols.iter().any(|entry| entry.oid_start() <= oid && entry.oid_end() > oid)
}

/// Note that a volume is filtered by a file.
fn s_add_filter_file(name: &string, vn: &string, fnames: &mut Vec<string>, fnames_vols: &mut Vec<Vec<string>>) {
    match fnames.iter().position(|f| f == name) {
        Some(j) => fnames_vols[j].push(vn.clone()),
        None => {
            fnames.push(name.clone());
            fnames_vols.push(vec![vn.clone()]);
        }
    }
}

fn s_compare_seq_id(id1: &string, id2: &string) -> Result<bool, CException> {
    if id1 == id2 {
        return Ok(false);
    }

    let seq_id1 = CSeq_id::from_string(id1, CSeq_id::fParse_AnyRaw | CSeq_id::fParse_ValidLocal)?;
    let seq_id2 = CSeq_id::from_string(id2, CSeq_id::fParse_AnyRaw | CSeq_id::fParse_ValidLocal)?;
    if seq_id1.r#match(&seq_id2) {
        return Ok(false);
    }

    Ok(id1 < id2)
}

/// Runs an algorithm with `s_CompareSeqId`, which can throw.
fn s_with_compare_seq_id<R>(f: impl FnOnce(&mut dyn FnMut(&string, &string) -> bool) -> R) -> Result<R, CException> {
    let mut error = None;
    let r = f(&mut |a, b| {
        error.is_none()
            && s_compare_seq_id(a, b).unwrap_or_else(|e| {
                error = Some(e);
                false
            })
    });
    match error {
        Some(e) => Err(e),
        None => Ok(r),
    }
}

/// Turn on the bits of the Seq-ids in alias files' lists, combined with the user's lists.
fn s_process_seq_id_filters(
    fnames: &[string],
    fnames_vols: &[Vec<string>],
    user_list: Option<&Arc<CSeqDBGiList>>,
    neg_user_list: Option<&Arc<CSeqDBNegativeList>>,
    lmdb_set: &CSeqDBLMDBSet,
    volset: &CSeqDBVolSet,
    filter_bit: &mut CSeqDB_BitSet,
) -> Result<(), CException> {
    if fnames.is_empty() {
        return Ok(());
    }

    let mut user_accs: Vec<string> = Vec::new();
    if let Some(user_list) = user_list {
        if user_list.get_num_sis() > 0 {
            user_list.get_si_list(&mut user_accs);
            s_with_compare_seq_id(|mut less| std_list_sort(&mut user_accs, &mut less))?;
        }
    }

    let mut neg_user_accs: Vec<string> = Vec::new();
    if let Some(neg_user_list) = neg_user_list {
        if neg_user_list.get_num_sis() > 0 {
            neg_user_accs = neg_user_list.get_si_list().clone();
            neg_user_accs.sort_unstable();
        }
    }

    for k in 0..fnames.len() {
        let mut excluded_vols = Vec::new();
        let mut oids = Vec::new();
        let list = Arc::new(CSeqDBFileGiList::new(&fnames[k], EIdType::eSiList)?);
        s_get_filtered_oid_range(volset, &fnames_vols[k], &mut excluded_vols, &list);
        let mut accs = Vec::new();
        list.get_si_list(&mut accs);
        if accs.is_empty() {
            continue;
        }

        if !user_accs.is_empty() || !neg_user_accs.is_empty() {
            s_with_compare_seq_id(|mut less| std_list_sort(&mut accs, &mut less))?;

            if !user_accs.is_empty() {
                let common = s_with_compare_seq_id(|mut less| std_set_intersection(&accs, &user_accs, &mut less))?;
                if common.is_empty() {
                    continue;
                }
                accs = common;
            }

            if !neg_user_accs.is_empty() {
                let difference = s_with_compare_seq_id(|mut less| std_set_difference(&accs, &neg_user_accs, &mut less))?;
                if difference.is_empty() {
                    continue;
                }
                accs = difference;
            }
        }

        lmdb_set.accessions_to_oids(&accs, &mut oids)?;
        for oid in &oids {
            if *oid == kSeqDBEntryNotFound {
                continue;
            }
            if s_is_oid_in_filtered_vol(*oid, &excluded_vols) {
                continue;
            }
            filter_bit.set_bit(*oid as usize);
        }
    }
    Ok(())
}

/// The same for lists of taxonomy ids.
fn s_process_tax_id_filters(
    fnames: &[string],
    fnames_vols: &[Vec<string>],
    user_list: Option<&Arc<CSeqDBGiList>>,
    neg_user_list: Option<&Arc<CSeqDBNegativeList>>,
    lmdb_set: &CSeqDBLMDBSet,
    volset: &CSeqDBVolSet,
    filter_bit: &mut CSeqDB_BitSet,
) -> Result<(), CException> {
    if fnames.is_empty() {
        return Ok(());
    }

    let none = BTreeSet::new();
    let user_taxids = user_list.map_or(&none, |l| l.get_tax_ids_list());
    let neg_user_taxids = neg_user_list.map_or(&none, |l| l.get_tax_ids_list());

    for k in 0..fnames.len() {
        let mut excluded_vols = Vec::new();
        let mut oids = Vec::new();
        let list = Arc::new(CSeqDBFileGiList::new(&fnames[k], EIdType::eTaxIdList)?);
        s_get_filtered_oid_range(volset, &fnames_vols[k], &mut excluded_vols, &list);

        let mut taxids: BTreeSet<TTaxId> = list.get_tax_ids_list().clone();
        if taxids.is_empty() {
            continue;
        }
        if !user_taxids.is_empty() {
            taxids = taxids.intersection(user_taxids).copied().collect();
            if taxids.is_empty() {
                continue;
            }
        }
        if !neg_user_taxids.is_empty() {
            taxids = taxids.difference(neg_user_taxids).copied().collect();
            if taxids.is_empty() {
                continue;
            }
        }

        lmdb_set.tax_ids_to_oids(&mut taxids, &mut oids)?;
        for oid in &oids {
            if s_is_oid_in_filtered_vol(*oid, &excluded_vols) {
                continue;
            }
            filter_bit.set_bit(*oid as usize);
        }
    }
    Ok(())
}

/// The overload of `CSeqDBOIDList::x_ComputeFilters` for the Seq-id and taxonomy id lists that
/// alias files of version 5 databases name. False if there are none.
fn x_compute_filters_v5(
    volset: &CSeqDBVolSet,
    filters: &CSeqDB_FilterTree,
    lmdb_set: &CSeqDBLMDBSet,
    filter_bit: &mut CSeqDB_BitSet,
    user_list: Option<&Arc<CSeqDBGiList>>,
    neg_user_list: Option<&Arc<CSeqDBNegativeList>>,
) -> Result<bool, CException> {
    let mut seqid_fnames = Vec::new();
    let mut taxid_fnames = Vec::new();
    let mut seqid_fnames_vols = Vec::new();
    let mut taxid_fnames_vols = Vec::new();
    for i in 0..volset.get_num_vols() {
        let vol = volset.get_vol_entry(i).unwrap();
        let vn = vol.vol().get_vol_name();
        let ft = filters.specialize(vn);
        for itr in deref(ft.as_ref())?.get_filters() {
            let name = itr.get_path().get_path_s();
            match itr.get_type() {
                EMaskType::eSiList => s_add_filter_file(name, vn, &mut seqid_fnames, &mut seqid_fnames_vols),
                EMaskType::eTaxIdList => s_add_filter_file(name, vn, &mut taxid_fnames, &mut taxid_fnames_vols),
                _ => continue,
            }
            filter_bit.assign_bit_range(vol.oid_start() as usize, vol.oid_end() as usize, false);
        }
    }

    s_process_seq_id_filters(&seqid_fnames, &seqid_fnames_vols, user_list, neg_user_list, lmdb_set, volset, filter_bit)?;
    s_process_tax_id_filters(&taxid_fnames, &taxid_fnames_vols, user_list, neg_user_list, lmdb_set, volset, filter_bit)?;

    Ok(!seqid_fnames.is_empty() || !taxid_fnames.is_empty())
}
