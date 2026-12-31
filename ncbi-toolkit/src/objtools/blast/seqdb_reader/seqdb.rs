//! objtools/blast/seqdb_reader/seqdb: the interface to BLAST databases.
//!
//! `CSeqDBIter` and `CSeqDBSequence`, which nothing uses, are left out.
//! `ExtractBlastDefline` is `extract_blast_defline` in `seqdbvol`.
use super::r#impl::seqdbatlas::CSeqDBAtlas;
use super::r#impl::seqdbgeneral::{SSeqDBSlice, seq_db_map_find};
use super::r#impl::seqdbvol::TRangeList;
use super::seqdbblob::CBlastDbBlob;
use super::seqdbcommon::*;
use super::seqdbimpl::CSeqDBImpl;
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::*;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbitime::CTime;
use crate::corelib::string;
use crate::objects::blastdb::EBlast_filter_program;
use crate::objects::*;
use crate::util::range::TSeqRange;
use crate::util::sequtil::sequtil::CSeqUtil::{self, ECoding};
use crate::util::sequtil::sequtil_convert::CSeqConvert;
use crate::{NCBI_THROW, STR};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// Sequence range: first position, and the one after the last.
#[repr(C)]
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct TOffsetPair {
    pub first: TSeqPos,
    pub second: TSeqPos,
}

/// List of sequence offset ranges.
///
/// The numbers lie one place off in the array: `get_data()` seen as pairs has 0 and the start of
/// the first range in its first element, the end of the first range and the start of the second one
/// in the next, and so on. The search engine uses it like that, for the ranges between the masks.
pub struct TSequenceRanges {
    _size: usize,
    _capacity: usize,
    _data: Vec<TSeqPos>,
}

impl Default for TSequenceRanges {
    fn default() -> Self {
        Self::new()
    }
}

impl TSequenceRanges {
    pub fn new() -> Self {
        let mut r = TSequenceRanges { _size: 0, _capacity: 0, _data: Vec::new() };
        r.reserve(7); // must reserve at least 1 element
        r
    }

    pub fn clear(&mut self) {
        self._size = 0;
    }

    pub fn empty(&self) -> bool {
        self._size == 0
    }

    pub fn size(&self) -> usize {
        self._size
    }

    /// Element `i`.
    pub fn at(&self, i: usize) -> TOffsetPair {
        TOffsetPair { first: self._data[1 + 2 * i], second: self._data[2 + 2 * i] }
    }

    pub fn set(&mut self, i: usize, v: TOffsetPair) {
        self._data[1 + 2 * i] = v.first;
        self._data[2 + 2 * i] = v.second;
    }

    pub fn iter(&self) -> impl Iterator<Item = TOffsetPair> {
        (0..self._size).map(|i| self.at(i))
    }

    pub fn get_data(&mut self) -> *mut TOffsetPair {
        self._data.as_mut_ptr() as *mut TOffsetPair
    }

    pub fn reserve(&mut self, num_elements: usize) {
        if num_elements > self._capacity {
            self._data.resize((num_elements + 1) * 2, 0);
            self._capacity = num_elements;
        }
    }

    /// Append elements that lie in memory as pairs of numbers.
    pub fn append_raw(&mut self, src: &[u8]) {
        let num_elements = src.len() / 8;
        self.reserve(self._size + num_elements);
        for (to, from) in self._data[1 + 2 * self._size..].iter_mut().zip(src[..num_elements * 8].chunks_exact(4)) {
            *to = TSeqPos::from_ne_bytes(*from.first_chunk().unwrap());
        }
        self._size += num_elements;
    }

    pub fn push_back(&mut self, element: TOffsetPair) {
        if self._size + 1 > self._capacity {
            self.reserve((self._capacity + 1) * 2 - 1);
        }
        self._size += 1;
        self.set(self._size - 1, element);
    }
}

/// The original's `CSeqDB::kOidNotFound`.
pub const kOidNotFound: &str = "OID not found";

/// Indicates how block of OIDs was returned.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum EOidListType {
    eOidList,
    eOidRange,
}

/// Sequence types (`eUnknown` tries protein, then nucleotide).
#[derive(Clone, Copy, PartialEq, PartialOrd, Debug, Eq, Ord)]
pub enum ESeqType {
    eProtein,
    eNucleotide,
    eUnknown,
}

/// Types of summary information available.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum ESummaryType {
    /// Sum of all sequences, ignoring GI and OID lists and alias files.
    eUnfilteredAll,
    /// Values from alias files, or summation over all included sequences.
    eFilteredAll,
    /// Sum of included sequences with OIDs within the iteration range.
    eFilteredRange,
}

/// Helper function to translate enumerated type to character.
fn s_get_seq_type_char(seqtype: ESeqType) -> u8 {
    match seqtype {
        ESeqType::eProtein => b'p',
        ESeqType::eNucleotide => b'n',
        ESeqType::eUnknown => b'-',
    }
}

/// Helper function to build the private implementation object; tries both types if need be.
fn s_seq_db_init(
    dbname: &string,
    mut prot_nucl: u8,
    oid_begin: i32,
    oid_end: i32,
    use_atlas_lock: bool,
    gi_list: Option<Arc<CSeqDBGiList>>,
    neg_list: Option<Arc<CSeqDBNegativeList>>,
    idset: CSeqDBIdSet,
) -> Result<CSeqDBImpl, CException> {
    if dbname.is_empty() {
        NCBI_THROW!(CSeqDBException, eArgErr, "Database name is required.");
    }

    if prot_nucl == b'-' {
        prot_nucl = b'p';
        match CSeqDBImpl::new(dbname, prot_nucl, oid_begin, oid_end, gi_list.clone(), neg_list.clone(), idset.clone(), use_atlas_lock) {
            Err(e) if e.is_a("CSeqDBException") => prot_nucl = b'n',
            r => return r,
        }
    }

    CSeqDBImpl::new(dbname, prot_nucl, oid_begin, oid_end, gi_list, neg_list, idset, use_atlas_lock)
}

/// A BLAST database, or several that are used as one.
///
/// Sequences can be got by several threads. OIDs count from 0 through all volumes.
pub struct CSeqDB {
    pub(super) m_impl: CSeqDBImpl,
}

impl CSeqDB {
    /// Format string for the date returned by `get_date`.
    pub const kBlastDbDateFormat: &'static [u8] = b"b d, Y  H:m P";

    /// Opens a database, or a list of them separated by spaces (with quotes around names that
    /// have spaces). Neither list of ids, or one, or both can restrict it.
    pub fn new(dbname: &string, seqtype: ESeqType, gi_list: Option<Arc<CSeqDBGiList>>, nlist: Option<Arc<CSeqDBNegativeList>>) -> Result<Self, CException> {
        Self::new_range(dbname, seqtype, 0, 0, gi_list, nlist)
    }

    /// The same, with a range of OIDs; an `oid_end` of 0 means all to the end.
    pub fn new_range(
        dbname: &string,
        seqtype: ESeqType,
        oid_begin: i32,
        oid_end: i32,
        gi_list: Option<Arc<CSeqDBGiList>>,
        nlist: Option<Arc<CSeqDBNegativeList>>,
    ) -> Result<Self, CException> {
        Ok(CSeqDB { m_impl: s_seq_db_init(dbname, s_get_seq_type_char(seqtype), oid_begin, oid_end, true, gi_list, nlist, CSeqDBIdSet::new())? })
    }

    /// Without the atlas lock, for use by one thread. (The first database that is open decides.)
    pub fn new_atlas_lock(dbname: &string, seqtype: ESeqType, gi_list: Option<Arc<CSeqDBGiList>>, use_atlas_lock: bool) -> Result<Self, CException> {
        Ok(CSeqDB { m_impl: s_seq_db_init(dbname, s_get_seq_type_char(seqtype), 0, 0, use_atlas_lock, gi_list, None, CSeqDBIdSet::new())? })
    }

    /// Restricted by a set of ids, which can be the result of set operations.
    pub fn from_id_set(dbname: &string, seqtype: ESeqType, ids: CSeqDBIdSet) -> Result<Self, CException> {
        if dbname.is_empty() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Database name is required.");
        }

        let mut neg = None;
        let mut pos = None;

        if !ids.blank() {
            if ids.is_positive() {
                pos = Some(Arc::new(ids.get_positive_list()?));
            } else {
                neg = Some(Arc::new(ids.get_negative_list()?));
            }
        }

        Ok(CSeqDB { m_impl: s_seq_db_init(dbname, s_get_seq_type_char(seqtype), 0, 0, true, pos, neg, ids)? })
    }

    /// Opens several databases as one.
    pub fn from_dbs(dbs: &[string], seqtype: ESeqType, oid_begin: i32, oid_end: i32, gi_list: Option<Arc<CSeqDBGiList>>) -> Result<Self, CException> {
        let mut dbname = string::new();
        seq_db_combine_and_quote(dbs, &mut dbname);
        Self::new_range(&dbname, seqtype, oid_begin, oid_end, gi_list, None)
    }

    pub fn accessions_to_oids(&self, accs: &[string], oids: &mut Vec<TOid>) -> Result<(), CException> {
        self.m_impl.accessions_to_oids(accs, oids)
    }

    pub fn tax_ids_to_oids(&self, tax_ids: &mut BTreeSet<TTaxId>, rv: &mut Vec<TOid>) -> Result<(), CException> {
        self.m_impl.tax_ids_to_oids(tax_ids, rv)
    }

    pub fn get_db_tax_ids(&self, tax_ids: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        self.m_impl.get_db_tax_ids(tax_ids)
    }

    pub fn get_tax_ids_for_oids(&self, oids: &[TOid], tax_ids: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        self.m_impl.get_tax_ids_for_oids(oids, tax_ids)
    }

    pub fn get_seq_length(&self, oid: i32) -> Result<i32, CException> {
        self.m_impl.get_seq_length(oid)
    }

    pub fn get_seq_length_approx(&self, oid: i32) -> Result<i32, CException> {
        self.m_impl.get_seq_length_approx(oid)
    }

    pub fn get_hdr(&self, oid: i32) -> Result<Option<Arc<CBlast_def_line_set>>, CException> {
        self.m_impl.get_hdr(oid)
    }

    /// For a caller that changes the header of `get_hdr` in place, see `CSeqDBVol::set_cached_header`.
    pub fn set_cached_hdr(&self, oid: i32, bdls: Arc<CBlast_def_line_set>) -> Result<(), CException> {
        self.m_impl.set_cached_hdr(oid, bdls)
    }

    pub fn get_sequence_type(&self) -> Result<ESeqType, CException> {
        match self.m_impl.get_seq_type() {
            b'p' => Ok(ESeqType::eProtein),
            b'n' => Ok(ESeqType::eNucleotide),
            _ => NCBI_THROW!(CSeqDBException, eArgErr, "Internal sequence type is not valid."),
        }
    }

    pub fn get_tax_ids_map(&self, oid: i32, gi_to_taxid: &mut BTreeMap<TGi, TTaxId>, persist: bool) -> Result<(), CException> {
        self.m_impl.get_tax_ids_map(oid, gi_to_taxid, persist)
    }

    pub fn get_tax_ids(&self, oid: i32, taxids: &mut Vec<TTaxId>, persist: bool) -> Result<(), CException> {
        self.m_impl.get_tax_ids(oid, taxids, persist)
    }

    pub fn get_all_tax_ids(&self, oid: i32, taxids: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        self.m_impl.get_all_tax_ids(oid, taxids)
    }

    /// If `persist`, the sets of GIs that are found replace those that the map has.
    pub fn get_leaf_tax_ids_map(&self, oid: i32, gi_to_taxid_set: &mut BTreeMap<TGi, BTreeSet<TTaxId>>, persist: bool) -> Result<(), CException> {
        let mut gi_to_taxid_set_tmp = BTreeMap::new();
        self.m_impl.get_leaf_tax_ids_map(oid, &mut gi_to_taxid_set_tmp, persist)?;
        if !persist {
            gi_to_taxid_set.clear();
        }
        gi_to_taxid_set.extend(gi_to_taxid_set_tmp);
        Ok(())
    }

    pub fn get_leaf_tax_ids(&self, oid: i32, taxids: &mut Vec<TTaxId>, persist: bool) -> Result<(), CException> {
        self.m_impl.get_leaf_tax_ids(oid, taxids, persist)
    }

    /// Get a sequence's `CBioseq`; the target's defline is put first.
    pub fn get_bioseq(&self, oid: i32, target_gi: TGi, target_id: Option<&CSeq_id>) -> Result<Option<CBioseq>, CException> {
        self.m_impl.get_bioseq(oid, target_gi, target_id, true)
    }

    /// The same without sequence data.
    pub fn get_bioseq_no_data(&self, oid: i32, target_gi: TGi, target_id: Option<&CSeq_id>) -> Result<Option<CBioseq>, CException> {
        self.m_impl.get_bioseq(oid, target_gi, target_id, false)
    }

    /// Return a sequence that `get_sequence` gave.
    pub fn ret_sequence(&self, buffer: &mut *const u8) {
        self.m_impl.ret_sequence(buffer);
    }

    /// Get a pointer to raw sequence data: residues with a 0 on either side for proteins, else
    /// packed bases. The length is returned.
    ///
    /// The data must not be used after the database is dropped.
    pub fn get_sequence(&self, oid: i32, buffer: &mut *const u8) -> Result<i32, CException> {
        self.m_impl.get_sequence(oid, buffer)
    }

    pub fn get_seq_data(&self, oid: i32, begin: TSeqPos, end: TSeqPos) -> Result<CSeq_data, CException> {
        self.m_impl.get_seq_data(oid, begin, end)
    }

    /// Get a sequence with ambiguities, one residue to a byte; give it back to `ret_ambig_seq`.
    pub fn get_ambig_seq(&self, oid: i32, buffer: &mut *const u8, nucl_code: i32) -> Result<i32, CException> {
        self.x_get_ambig_seq(oid, buffer, nucl_code, None)
    }

    /// The same for a range.
    pub fn get_ambig_seq_range(&self, oid: i32, buffer: &mut *const u8, nucl_code: i32, begin_offset: i32, end_offset: i32) -> Result<i32, CException> {
        let region = SSeqDBSlice { begin: begin_offset, end: end_offset };
        self.x_get_ambig_seq(oid, buffer, nucl_code, Some(&region))
    }

    fn x_get_ambig_seq(&self, oid: i32, buffer: &mut *const u8, nucl_code: i32, region: Option<&SSeqDBSlice>) -> Result<i32, CException> {
        let mut b = *buffer as *mut u8;
        let rv = self.m_impl.get_ambig_seq(oid, &mut b, nucl_code, region, eAtlas, None);
        *buffer = b;
        rv
    }

    pub unsafe fn ret_ambig_seq(&self, buffer: &mut *const u8) {
        self.m_impl.ret_ambig_seq(buffer);
    }

    /// The same in memory that the caller frees; what `masks` cover is masked.
    pub fn get_ambig_seq_alloc(&self, oid: i32, buffer: &mut *mut u8, nucl_code: i32, strategy: ESeqDBAllocType, masks: Option<&mut TSequenceRanges>) -> Result<i32, CException> {
        if strategy != eMalloc && strategy != eNew {
            NCBI_THROW!(CSeqDBException, eArgErr, "Invalid allocation strategy specified.");
        }

        self.m_impl.get_ambig_seq(oid, buffer, nucl_code, None, strategy, masks)
    }

    /// Get parts of a sequence only.
    pub fn get_ambig_partial_seq(
        &self,
        oid: i32,
        buffer: &mut *mut u8,
        nucl_code: i32,
        strategy: ESeqDBAllocType,
        partial_ranges: &mut TSequenceRanges,
        masks: Option<&mut TSequenceRanges>,
    ) -> Result<i32, CException> {
        if strategy != eMalloc && strategy != eNew {
            NCBI_THROW!(CSeqDBException, eArgErr, "Invalid allocation strategy specified.");
        }

        self.m_impl.get_ambig_partial_seq(oid, buffer, nucl_code, strategy, partial_ranges, masks)
    }

    pub fn get_title(&self) -> Result<string, CException> {
        self.m_impl.get_title()
    }

    pub fn get_date(&self) -> Result<string, CException> {
        self.m_impl.get_date()
    }

    /// The static `GetDate`: the latest date of the volumes, without opening the database.
    pub fn get_date_of(dbname: &string, seqtype: ESeqType) -> Result<CTime, CException> {
        let mut vols = Vec::new();
        Self::find_volume_paths_of(dbname, seqtype, &mut vols, None, true, true)?;
        let mut retv = CTime::default();
        for vol in &vols {
            let r#fn = STR!(vol, if seqtype == ESeqType::eProtein { ".pin" } else { ".nin" });
            let Ok(f) = std::fs::read(<std::ffi::OsStr as std::os::unix::ffi::OsStrExt>::from_bytes(&r#fn)) else {
                continue;
            };
            // The length of the title follows two numbers, then the title, and the same for the date.
            let next = |pos: usize| -> Option<(&[u8], usize)> {
                let len = u32::from_be_bytes(f.get(pos..pos + 4)?.try_into().unwrap()) as usize;
                Some((f.get(pos + 4..(pos + 4).checked_add(len)?)?, pos + 4 + len))
            };
            let date = next(8).and_then(|(_, pos)| next(pos)).map_or(&[][..], |(date, _)| date);
            let date = &date[..date.iter().position(|c| *c == 0).unwrap_or(date.len())];

            let d = CTime::from_string(date, Self::kBlastDbDateFormat)?;
            if retv.is_empty() || d > retv {
                retv = d;
            }
        }
        Ok(retv)
    }

    pub fn get_num_seqs(&self) -> i32 {
        self.m_impl.get_num_seqs()
    }
    pub fn get_num_seqs_stats(&self) -> i32 {
        self.m_impl.get_num_seqs_stats()
    }
    pub fn get_num_oids(&self) -> i32 {
        self.m_impl.get_num_oids()
    }
    pub fn get_total_length(&self) -> u64 {
        self.m_impl.get_total_length()
    }
    pub fn get_exact_total_length(&self) -> Result<u64, CException> {
        self.m_impl.get_exact_total_length()
    }
    pub fn get_total_length_stats(&self) -> u64 {
        self.m_impl.get_total_length_stats()
    }
    pub fn get_volume_length(&self) -> u64 {
        self.m_impl.get_volume_length()
    }
    pub fn get_max_length(&self) -> i32 {
        self.m_impl.get_max_length()
    }
    pub fn get_min_length(&self) -> i32 {
        self.m_impl.get_min_length()
    }

    /// Find an included OID, incrementing `oid` if necessary. False if there are no more.
    pub fn check_or_find_oid(&self, oid: &mut i32) -> Result<bool, CException> {
        self.m_impl.check_or_find_oid(oid)
    }

    /// Return a chunk of included OIDs, as a range or as a list.
    pub fn get_next_oid_chunk(&self, begin: &mut i32, end: &mut i32, size: i32, lst: &mut Vec<i32>, state: Option<&mut i32>) -> Result<EOidListType, CException> {
        self.m_impl.get_next_oid_chunk(begin, end, size, lst, state)
    }

    pub fn reset_internal_chunk_bookmark(&self) {
        self.m_impl.reset_internal_chunk_bookmark();
    }

    pub fn get_db_name_list(&self) -> &string {
        self.m_impl.get_db_name_list()
    }

    pub fn get_seq_ids(&self, oid: i32) -> Result<Vec<CSeq_id>, CException> {
        self.m_impl.get_seq_ids(oid)
    }

    pub fn get_seq_gi(&self, oid: i32) -> Result<TGi, CException> {
        self.m_impl.get_seq_gi(oid)
    }

    pub fn pig_to_oid(&self, pig: i32, oid: &mut i32) -> Result<bool, CException> {
        self.m_impl.pig_to_oid(pig, oid)
    }
    pub fn oid_to_pig(&self, oid: i32, pig: &mut i32) -> Result<bool, CException> {
        self.m_impl.oid_to_pig(oid, pig)
    }
    pub fn ti_to_oid(&self, ti: i64, oid: &mut i32) -> Result<bool, CException> {
        self.m_impl.ti_to_oid(ti, oid)
    }
    pub fn gi_to_oid(&self, gi: TGi, oid: &mut i32) -> Result<bool, CException> {
        self.m_impl.gi_to_oid(gi, oid)
    }
    pub fn gi_to_oidw_filter_check(&self, gi: TGi, oid: &mut i32) -> Result<bool, CException> {
        self.m_impl.gi_to_oidw_filter_check(gi, oid)
    }
    pub fn oid_to_gi(&self, oid: i32, gi: &mut TGi) -> Result<bool, CException> {
        self.m_impl.oid_to_gi(oid, gi)
    }

    pub fn pig_to_gi(&self, pig: i32, gi: &mut TGi) -> Result<bool, CException> {
        let mut oid = 0;
        if self.m_impl.pig_to_oid(pig, &mut oid)? {
            return self.m_impl.oid_to_gi(oid, gi);
        }
        Ok(false)
    }

    pub fn gi_to_pig(&self, gi: TGi, pig: &mut i32) -> Result<bool, CException> {
        *pig = -1;
        let mut oid = 0;
        if self.m_impl.gi_to_oid(gi, &mut oid)? {
            return self.m_impl.oid_to_pig(oid, pig);
        }
        Ok(false)
    }

    /// Get the OIDs of an accession, or of a GI if it isn't one.
    pub fn accession_to_oids(&self, acc: &string, oids: &mut Vec<i32>) -> Result<(), CException> {
        self.m_impl.accession_to_oids(acc, oids)?;

        // If we have a numeric ID and the search failed, try to look it up as a GI (but not as
        // a PIG or TI). Due to the presence of PDB ids like "1914", we need to try accession
        // first. Whatever fails here is ignored.

        if oids.is_empty() {
            let gi = NStr::string_to_int8(acc, 0, 10).unwrap_or(0);
            let mut oid = -1;

            if gi > ZERO_GI && self.m_impl.gi_to_oidw_filter_check(gi, &mut oid).unwrap_or(false) {
                // Validate the range of the oid
                oids.push(oid);
            }
        }
        Ok(())
    }

    pub fn seqid_to_oids(&self, seqid: &CSeq_id, oids: &mut Vec<i32>) -> Result<(), CException> {
        self.m_impl.seqid_to_oids(seqid, oids, true)
    }

    pub fn seqid_to_oid(&self, seqid: &CSeq_id, oid: &mut i32) -> Result<bool, CException> {
        *oid = -1;

        let mut oids = Vec::new();
        self.m_impl.seqid_to_oids(seqid, &mut oids, false)?;

        if let Some(o) = oids.first() {
            *oid = *o;
        }
        Ok(!oids.is_empty())
    }

    pub fn get_oid_at_offset(&self, first_seq: i32, residue: u64) -> Result<i32, CException> {
        self.m_impl.get_oid_at_offset(first_seq, residue)
    }

    pub fn gi_to_bioseq(&self, gi: TGi) -> Result<Option<CBioseq>, CException> {
        let mut oid = 0;
        if self.m_impl.gi_to_oid(gi, &mut oid)? {
            return self.m_impl.get_bioseq(oid, gi, None, true);
        }
        Ok(None)
    }

    pub fn pig_to_bioseq(&self, pig: i32) -> Result<Option<CBioseq>, CException> {
        let mut oid = 0;
        if self.m_impl.pig_to_oid(pig, &mut oid)? {
            return self.m_impl.get_bioseq(oid, ZERO_GI, None, true);
        }
        Ok(None)
    }

    pub fn seqid_to_bioseq(&self, seqid: &CSeq_id) -> Result<Option<CBioseq>, CException> {
        let mut oids = Vec::new();
        self.m_impl.seqid_to_oids(seqid, &mut oids, false)?;

        match oids.first() {
            Some(oid) => self.m_impl.get_bioseq(*oid, ZERO_GI, Some(seqid), true),
            None => Ok(None),
        }
    }

    /// The static `FindVolumePaths`: the volumes and alias files of a database, without
    /// opening it.
    pub fn find_volume_paths_of(
        dbname: &string,
        seqtype: ESeqType,
        paths: &mut Vec<string>,
        mut alias_paths: Option<&mut Vec<string>>,
        recursive: bool,
        expand_links: bool,
    ) -> Result<(), CException> {
        match seqtype {
            ESeqType::eProtein => CSeqDBImpl::find_volume_paths_of(dbname, b'p', paths, alias_paths, recursive, expand_links),
            ESeqType::eNucleotide => CSeqDBImpl::find_volume_paths_of(dbname, b'n', paths, alias_paths, recursive, expand_links),
            ESeqType::eUnknown => {
                if CSeqDBImpl::find_volume_paths_of(dbname, b'p', paths, alias_paths.as_deref_mut(), recursive, expand_links).is_ok() {
                    return Ok(());
                }
                CSeqDBImpl::find_volume_paths_of(dbname, b'n', paths, alias_paths, recursive, expand_links)
            }
        }
    }

    pub fn find_volume_paths(&self, paths: &mut Vec<string>, recursive: bool) {
        self.m_impl.find_volume_paths(paths, None, recursive);
    }

    pub fn get_gis(&self, oid: i32, gis: &mut Vec<TGi>, append: bool) -> Result<(), CException> {
        // This could be done a little faster at a lower level, but not necessarily by too much.
        // If this operation is important to performance, that decision can be revisited.

        let seqids = self.get_seq_ids(oid)?;

        if !append {
            gis.clear();
        }

        gis.extend(seqids.iter().filter_map(|seqid| if let CSeq_id::e_Gi(gi) = seqid { Some(*gi) } else { None }));
        Ok(())
    }

    /// Set upper and lower limit for iteration; 0 and 0 mean all.
    pub fn set_iteration_range(&self, oid_begin: i32, oid_end: i32) {
        self.m_impl.set_iteration_range(oid_begin, oid_end);
    }

    pub fn get_alias_file_values(&self, afv: &mut TSeqDBAliasFileValues) -> Result<(), CException> {
        self.m_impl.get_alias_file_values(afv)
    }

    /// The names of a taxonomy id, from the taxonomy database.
    pub fn get_tax_info(taxid: TTaxId, info: &mut SSeqDBTaxInfo) -> Result<(), CException> {
        CSeqDBImpl::get_tax_info(taxid, info)
    }

    pub fn get_totals(&self, sumtype: ESummaryType, oid_count: Option<&mut i32>, total_length: Option<&mut u64>, use_approx: bool) -> Result<(), CException> {
        self.m_impl.get_totals(sumtype, oid_count, total_length, use_approx)
    }

    /// Get the list that the database was opened with.
    pub fn get_gi_list(&self) -> Option<&Arc<CSeqDBGiList>> {
        self.m_impl.get_gi_list()
    }

    pub fn get_id_set(&self) -> &CSeqDBIdSet {
        self.m_impl.get_id_set()
    }

    /// List columns titles found in this database.
    pub fn list_columns(&self, titles: &mut Vec<string>) -> Result<(), CException> {
        self.m_impl.list_columns(titles)
    }

    pub fn get_column_id(&self, title: &string) -> Result<i32, CException> {
        self.m_impl.get_column_id(title)
    }

    pub fn get_column_meta_data(&self, column_id: i32) -> Result<&BTreeMap<string, string>, CException> {
        self.m_impl.get_column_meta_data(column_id)
    }

    /// Look up the value for a specific column metadata key; empty if there is none.
    pub fn get_column_value(&self, column_id: i32, key: &string) -> Result<&string, CException> {
        static mt: string = string::new();
        Ok(seq_db_map_find(self.get_column_meta_data(column_id)?, key, &mt))
    }

    pub fn get_column_meta_data_volume(&self, column_id: i32, volname: &string) -> Result<&BTreeMap<string, string>, CException> {
        self.m_impl.get_column_meta_data_volume(column_id, volname)
    }

    pub fn get_column_blob<'a>(&'a self, col_id: i32, oid: i32, blob: &mut CBlastDbBlob<'a>) -> Result<(), CException> {
        self.m_impl.get_column_blob(col_id, oid, blob)
    }

    /// Get the ids of the masking algorithms with which the database was made.
    pub fn get_available_mask_algorithms(&self, algorithms: &mut Vec<i32>) -> Result<(), CException> {
        self.m_impl.get_available_mask_algorithms(algorithms)
    }

    pub fn get_mask_algorithm_id(&self, algo_name: &string) -> Result<i32, CException> {
        self.m_impl.get_mask_algorithm_id(algo_name)
    }

    pub fn get_available_mask_algorithm_descriptions(&self) -> Result<string, CException> {
        self.m_impl.get_available_mask_algorithm_descriptions()
    }

    /// Returns those of the ids that the database doesn't have.
    pub fn validate_mask_algorithms(&self, algorithm_ids: &[i32]) -> Result<Vec<i32>, CException> {
        let mut available_algo_ids = Vec::new();
        self.get_available_mask_algorithms(&mut available_algo_ids)?;
        Ok(algorithm_ids.iter().copied().filter(|id| !available_algo_ids.contains(id)).collect())
    }

    /// The same with the program as a number.
    pub fn get_mask_algorithm_details_program(
        &self,
        algorithm_id: i32,
        program: &mut EBlast_filter_program,
        program_name: &mut string,
        algo_opts: &mut string,
    ) -> Result<(), CException> {
        let mut sid = string::new();
        self.m_impl.get_mask_algorithm_details(algorithm_id, &mut sid, program_name, algo_opts)?;
        *program = NStr::string_to_int(&sid, 0, 10).unwrap_or(0);
        Ok(())
    }

    /// Get information about one mask algorithm.
    pub fn get_mask_algorithm_details(&self, algorithm_id: i32, program: &mut string, program_name: &mut string, algo_opts: &mut string) -> Result<(), CException> {
        self.m_impl.get_mask_algorithm_details(algorithm_id, program, program_name, algo_opts)
    }

    pub fn get_mask_data(&self, oid: i32, algo_id: i32, ranges: &mut TSequenceRanges) -> Result<(), CException> {
        self.m_impl.get_mask_data(oid, algo_id, ranges)
    }

    /// Say which parts of a sequence will be used, so that only they need be decoded.
    pub fn set_offset_ranges(&self, oid: i32, offset_ranges: &TRangeList, append_ranges: bool, cache_data: bool) -> Result<(), CException> {
        self.m_impl.set_offset_ranges(oid, offset_ranges, append_ranges, cache_data)
    }

    pub fn remove_offset_ranges(&self, oid: i32) -> Result<(), CException> {
        self.set_offset_ranges(oid, &TRangeList::new(), false, false)
    }

    pub fn flush_offset_range_cache(&self) {
        self.m_impl.flush_offset_range_cache();
    }

    pub fn set_number_of_threads(&self, num_threads: i32, force_mt: bool) -> Result<(), CException> {
        self.m_impl.set_number_of_threads(num_threads, force_mt)
    }

    /// Converts a CSeqDB sequence type into a human readable string.
    pub fn e_seq_type2_string(r#type: ESeqType) -> &'static str {
        match r#type {
            ESeqType::eProtein => "Protein",
            ESeqType::eNucleotide => "Nucleotide",
            ESeqType::eUnknown => "Unknown",
        }
    }

    /// Returns the default BLAST database search path.
    pub fn generate_search_path() -> Result<string, CException> {
        CSeqDBAtlas::generate_search_path()
    }

    pub fn set_vols_mem_bit(&self, mbit: i32) -> Result<(), CException> {
        self.m_impl.set_vols_mem_bit(mbit)
    }

    pub fn get_blast_db_version(&self) -> EBlastDbVersion {
        self.m_impl.get_blast_db_version()
    }

    pub fn get_tax_ids_for_accession(&self, accs: &string, taxids: &mut Vec<TTaxId>) -> Result<(), CException> {
        let seqid = CSeq_id::from_string(accs, CSeq_id::fParse_RawText | CSeq_id::fParse_ValidLocal)?;
        self.m_impl.get_tax_ids_for_seq_id(&seqid, taxids)
    }

    pub fn get_tax_ids_for_seq_id(&self, seq_id: &CSeq_id, taxids: &mut Vec<TTaxId>) -> Result<(), CException> {
        self.m_impl.get_tax_ids_for_seq_id(seq_id, taxids)
    }
}

impl CSeqDB {
    /// Get a sequence in readable text form: Iupacaa or Iupacna. With a range that isn't empty, only that part of it.
    pub fn get_sequence_as_string(&self, oid: i32, output: &mut string, range: TSeqRange) -> Result<(), CException> {
        // Protein dbs ignore encodings, always returning ncbistdaa.
        let code_to = if self.get_sequence_type()? == ESeqType::eProtein { CSeqUtil::e_Iupacaa } else { CSeqUtil::e_Iupacna };
        self.get_sequence_as_string_coding(oid, code_to, output, range)
    }

    /// Get a sequence in a given encoding.
    pub fn get_sequence_as_string_coding(&self, oid: i32, coding: ECoding, output: &mut string, range: TSeqRange) -> Result<(), CException> {
        output.clear();

        let mut buffer: *const u8 = std::ptr::null();

        let (raw, length) = unsafe {
            let length = if !range.empty() {
                self.get_ambig_seq_range(oid, &mut buffer, kSeqDBNuclNcbiNA8, range.get_from() as i32, range.get_to_open() as i32)?
            } else {
                self.get_ambig_seq(oid, &mut buffer, kSeqDBNuclNcbiNA8)?
            };
            let raw = if length > 0 { std::slice::from_raw_parts(buffer, length as usize).to_vec() } else { string::new() };
            self.ret_ambig_seq(&mut buffer);
            (raw, length)
        };

        let code_from = if self.get_sequence_type()? == ESeqType::eProtein { CSeqUtil::e_Ncbistdaa } else { CSeqUtil::e_Ncbi8na };

        if code_from == coding {
            *output = raw;
        } else {
            CSeqConvert::convert(&raw, code_from, 0, length as TSeqPos, output, coding)?;
        }
        Ok(())
    }

    /// Retrieve the disk usage in bytes for this BLAST database
    pub fn get_disk_usage(&self) -> Result<i64, CException> {
        let mut paths = Vec::new();
        self.find_volume_paths(&mut paths, true);
        debug_assert!(!paths.is_empty());

        let mut retval = 0;

        let mut extn = Vec::new();
        let is_protein = self.get_sequence_type()? == ESeqType::eProtein;
        seq_db_get_file_extensions(is_protein, &mut extn, self.get_blast_db_version());

        let mut blastdb_dirname = string::new();
        for path in &paths {
            for ext in &extn {
                let file = CFile::new(&STR!(path, ".", ext));
                if file.exists() {
                    let length = file.get_length();
                    if length != -1 {
                        retval += length;
                        blastdb_dirname = s_get_dir(file.get_path());
                    } else {
                        s_no_file_size(&file);
                    }
                }
            }
        }
        // For multi-volume databases, account for the files that are common to all volumes
        if paths.len() > 1 {
            debug_assert!(!blastdb_dirname.is_empty());
            let dbname = self.get_db_name_list();
            let dblist = NStr::split_views(dbname, b" ", NStr::fSplit_Tokenize);
            if dblist.len() > 1 {
                NCBI_THROW!(
                    CSeqDBException,
                    eArgErr,
                    STR!("Cannot compute disk usage for multiple BLASTDBs (i.e.: '", dbname, "') at once. Please try again using one BLASTDB at a time.")
                );
            }
            for ext in &extn {
                let file = CFile::new(&CDirEntry::make_path(&blastdb_dirname, dbname, ext));
                if file.exists() {
                    let length = file.get_length();
                    if length != -1 {
                        retval += length;
                    } else {
                        s_no_file_size(&file);
                    }
                }
            }
        }
        Ok(retval)
    }

    fn x_get_db_files_meta_data(&self, disk_bytes: &mut i64, cached_bytes: &mut i64, db_files: &mut Vec<string>, user_path: &string) -> Result<(), CException> {
        let mut paths = Vec::new();
        let mut alias = Vec::new();
        self.m_impl.find_volume_paths(&mut paths, Some(&mut alias), true);
        debug_assert!(!paths.is_empty());
        db_files.clear();
        *cached_bytes = 0;
        *disk_bytes = 0;

        for a in &alias {
            let af = CFile::new(a);
            if af.exists() {
                db_files.push(STR!(user_path, af.get_name()));
                let afl = af.get_length();
                if afl != -1 {
                    *disk_bytes += afl;
                } else {
                    s_no_file_size(&af);
                }
            }
        }

        let mut extn = Vec::new();
        let is_protein = self.get_sequence_type()? == ESeqType::eProtein;
        seq_db_get_file_extensions(is_protein, &mut extn, eBDB_Version4);
        let kExtnMol = if is_protein { "p" } else { "n" };
        let index_ext = STR!(kExtnMol, "in");
        let seq_ext = STR!(kExtnMol, "sq");
        for path in &paths {
            for ext in &extn {
                let file = CFile::new(&STR!(path, ".", ext));
                if file.exists() {
                    db_files.push(STR!(user_path, file.get_name()));
                    let length = file.get_length();
                    if length != -1 {
                        *disk_bytes += length;
                        if *ext == index_ext || *ext == seq_ext {
                            *cached_bytes += length;
                        }
                    } else {
                        s_no_file_size(&file);
                    }
                }
            }
        }

        if self.get_blast_db_version() == eBDB_Version5 {
            let mut lmdb_list = Vec::new();
            self.m_impl.get_lmdb_file_names(&mut lmdb_list);
            for l in &lmdb_list {
                let file = CFile::new(l);
                if file.exists() {
                    db_files.push(STR!(user_path, file.get_name()));
                    let length = file.get_length();
                    if length != -1 {
                        *disk_bytes += length;
                    } else {
                        s_no_file_size(&file);
                    }
                    for p in ["os", "ot", "tf", "to"] {
                        let (_, base, _) = CDirEntry::split_path(l);
                        let v = CFile::new(&STR!(s_get_dir(l), base, ".", kExtnMol, p));
                        if v.exists() {
                            db_files.push(STR!(user_path, v.get_name()));
                            let vl = v.get_length();
                            if vl != -1 {
                                *disk_bytes += vl;
                            } else {
                                s_no_file_size(&v);
                            }
                        }
                    }
                }
            }
        }
        db_files.sort();
        Ok(())
    }

    /// Get metadata of the BLAST database; `user_path` is put before the names of its files.
    pub fn get_db_meta_data(&self, user_path: &string) -> Result<CBlast_db_metadata, CException> {
        let mut m = CBlast_db_metadata::default();
        let mut num_seqs = 0;
        let mut total_length = 0;
        self.get_totals(ESummaryType::eFilteredAll, Some(&mut num_seqs), Some(&mut total_length), true)?;

        let mut dblist: Vec<string> = NStr::split_views(self.get_db_name_list(), b" ", NStr::fSplit_Tokenize).into_iter().map(|s| s.to_vec()).collect();
        for itr in &mut dblist {
            if let Some(off) = itr.iter().rposition(|&c| c == CDirEntry::get_path_separator()) {
                itr.drain(..=off);
            }
        }
        m.dbname = NStr::join(&dblist, b" ");
        m.dbtype = if self.get_sequence_type()? == ESeqType::eProtein { b"Protein".to_vec() } else { b"Nucleotide".to_vec() };
        m.db_version = Some(if self.get_blast_db_version() == eBDB_Version5 { 5 } else { 4 });
        m.description = Some(self.get_title()?);
        m.number_of_letters = total_length;
        m.number_of_sequences = num_seqs as _;
        let date = CTime::from_string(&self.get_date()?, Self::kBlastDbDateFormat)?;
        // CTimeFormat::eISO8601_DateTimeSec
        m.last_updated = date.as_string(b"Y-M-DTh:m:s")?;
        let (mut disk_bytes, mut cached_bytes) = (0, 0);
        let mut files = Vec::new();
        self.x_get_db_files_meta_data(&mut disk_bytes, &mut cached_bytes, &mut files, user_path)?;
        m.files = Some(files);
        m.bytes_total = disk_bytes as u64;
        m.bytes_to_cache = cached_bytes as u64;
        m.number_of_volumes = self.m_impl.get_num_of_vols();
        if self.get_blast_db_version() == eBDB_Version5 {
            let mut tax_ids = BTreeSet::new();
            self.get_db_tax_ids(&mut tax_ids)?;
            if tax_ids.len() > 1 || (tax_ids.len() == 1 && tax_ids.first() != Some(&0)) {
                m.number_of_taxids = Some(tax_ids.len() as i32);
            }
        }
        Ok(m)
    }
}

/// `CDirEntry(path).GetDir()`
fn s_get_dir(path: &string) -> string {
    let (dir, _, _) = CDirEntry::split_path(path);
    if dir.is_empty() { b"./".to_vec() } else { dir }
}

fn s_no_file_size(file: &CFile) {
    err_post(eDiag_Error, &STR!("Error retrieving file size for ", file.get_path()));
}

/// Structure to define basic information to initialize a BLAST DB
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub struct SSeqDBInitInfo {
    /// The BLAST DB name
    pub m_BlastDbName: string,
    /// The molecule type
    pub m_MoleculeType: ESeqType,
}

impl SSeqDBInitInfo {
    /// Create a new CSeqDB instance from this object
    pub fn init_seq_db(&self) -> Result<CSeqDB, CException> {
        CSeqDB::new(&self.m_BlastDbName, self.m_MoleculeType, None, None)
    }
}

/// Finds BLAST DBs: collects the files that `find_files_in_dir` reports
#[derive(Default)]
struct CBlastDbFinder {
    m_DBs: Vec<SSeqDBInitInfo>,
}

impl CBlastDbFinder {
    fn add(&mut self, path: &string) {
        let extn = path[path.len() - 3];
        self.m_DBs.push(SSeqDBInitInfo {
            m_BlastDbName: STR!("\"", &path[..path.len() - 4], "\""),
            m_MoleculeType: if extn == b'n' { ESeqType::eNucleotide } else { ESeqType::eProtein },
        });
    }

    /// Get the file name of the alias or index file of a database that was found
    fn get_file_name(&self, idx: usize) -> string {
        let info = &self.m_DBs[idx];
        let retval: string = info.m_BlastDbName.iter().copied().filter(|&c| c != b'"').collect();
        let (alias, index) = if info.m_MoleculeType == ESeqType::eNucleotide { (STR!(retval, ".nal"), STR!(retval, ".nin")) } else { (STR!(retval, ".pal"), STR!(retval, ".pin")) };
        if CFile::new(&alias).exists() { alias } else { index }
    }
}

/// Auxiliary function to remove the databases that aliases are made of from what was found
fn s_remove_alias_components(finder: &mut CBlastDbFinder) {
    let mut dbs2remove = BTreeSet::new();
    for i in 0..finder.m_DBs.len() {
        let path = finder.get_file_name(i);
        if path.last() != Some(&b'l') {
            continue;
        }
        let Ok(r#in) = std::fs::read(<std::ffi::OsStr as std::os::unix::ffi::OsStrExt>::from_bytes(&path)) else {
            continue;
        };
        for line in r#in.split(|&c| c == b'\n') {
            if line.starts_with(b"DBLIST") {
                let tokens = NStr::split_views(line, b" ", NStr::fSplit_MergeDelimiters | NStr::fSplit_Truncate);
                dbs2remove.extend(tokens.into_iter().skip(1).map(|t| t.to_vec()));
            }
        }
    }

    for i in &dbs2remove {
        finder.m_DBs.retain(|value| !(i.is_empty() || value.m_BlastDbName.windows(i.len()).any(|w| w == &i[..])));
    }
}

/// Find BLAST DBs in the directory specified. `dbtype` is "prot", "nucl" or "guess".
pub fn find_blast_dbs(path: &string, dbtype: &[u8], recurse: bool, include_alias_files: bool, remove_redundant_dbs: bool) -> Vec<SSeqDBInitInfo> {
    // 1. Find every database volume (but not alias files etc).
    let mut fmasks = Vec::new();

    // If the type is 'guess' we do both types of databases.
    if dbtype != b"nucl" {
        fmasks.push(b"*.pin".to_vec());
        if include_alias_files {
            fmasks.push(b"*.pal".to_vec());
        }
    }
    if dbtype != b"prot" {
        fmasks.push(b"*.nin".to_vec());
        if include_alias_files {
            fmasks.push(b"*.nal".to_vec());
        }
    }
    let dmasks = [b"*".to_vec()];

    let flags = fFF_File | if recurse { fFF_Recursive } else { 0 };

    let mut dbfinder = CBlastDbFinder::default();
    find_files_in_dir(path, &fmasks, &dmasks, &mut |de| dbfinder.add(de), flags);
    if remove_redundant_dbs {
        s_remove_alias_components(&mut dbfinder);
    }
    dbfinder.m_DBs.sort();
    dbfinder.m_DBs
}

/// Convert a string to a CSeqDB ESeqType object
pub fn parse_molecule_type_string(s: &[u8]) -> ESeqType {
    let starts_with = |p: &[u8]| s.len() >= p.len() && s[..p.len()].eq_ignore_ascii_case(p);
    if starts_with(b"prot") {
        ESeqType::eProtein
    } else if starts_with(b"nucl") {
        ESeqType::eNucleotide
    } else {
        // "guess" too
        ESeqType::eUnknown
    }
}

/// Deletes a BLAST database. Whether it had any files.
pub fn delete_blast_db(dbpath: &string, seq_type: ESeqType) -> bool {
    let mut num_files_removed = 0;
    let (mut db_files, mut alias_files) = (Vec::new(), Vec::new());
    let deleted = |fname: &string| log_post(eDiag_Info, &STR!("Deleted ", fname));

    let is_protein = seq_type == ESeqType::eProtein;
    let mut extn = Vec::new();
    seq_db_get_file_extensions(is_protein, &mut extn, eBDB_Version4);

    let mut lmdb_extn = Vec::new();
    seq_db_get_lmdb_file_extensions(is_protein, &mut lmdb_extn);
    for lmdb in &lmdb_extn {
        let fname = STR!(dbpath, ".", lmdb);
        if CFile::new(&fname).remove() {
            deleted(&fname);
            num_files_removed += 1;
        } else {
            let mut index = 0;
            while CFile::new(&STR!(dbpath, format!(".{}{}.", index / 10, index % 10), lmdb)).remove() {
                index += 1;
            }
        }
    }

    // ignore any errors from the invocation below
    let _ = CSeqDB::find_volume_paths_of(dbpath, seq_type, &mut db_files, Some(&mut alias_files), true, true);
    for f in &db_files {
        for e in &extn {
            let fname = STR!(f, ".", e);
            if CFile::new(&fname).remove() {
                deleted(&fname);
                num_files_removed += 1;
            }
        }
    }
    for f in &alias_files {
        if CFile::new(f).remove() {
            deleted(f);
            num_files_removed += 1;
        }
    }
    num_files_removed != 0
}
