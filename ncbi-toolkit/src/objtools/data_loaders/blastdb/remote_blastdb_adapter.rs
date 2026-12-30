//! objtools/data_loaders/blastdb/remote_blastdb_adapter: BLAST databases at NCBI, from the service for remote searches.
use super::blastdb_adapter::*;
use crate::corelib::ncbidiag::{eDiag_Warning, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::*;
use crate::objtools::blast::seqdb_reader::seqdb::ESeqType;
use crate::objtools::blast::seqdb_reader::seqdbcommon::CSeqDBException;
use crate::objtools::blast::services::blast_services::CBlastServices;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeMap;
use std::sync::{Mutex, MutexGuard};

/// This class is the implementation of the cache for the remote BLAST database data loader
#[derive(Default)]
struct CCachedSeqDataForRemote {
    /// length of the sequence data
    m_Length: TSeqPos,
    /// each element in this vector represents a "chunk" of the sequence data
    m_SeqDataVector: Vec<Option<CSeq_data>>,
    /// List of Seq-id's associated with this sequence
    m_IdList: Vec<CSeq_id>,
    /// the bioseq object for this object
    m_Bioseq: Option<CBioseq>,
    /// Determines whether sequences should be fetched in fixed size slices or in incrementally larger sizes.
    m_UseFixedSizeSlices: bool,
}

impl CCachedSeqDataForRemote {
    /// Sets the length of the sequence
    fn set_length(&mut self, length: TSeqPos, use_fixed_size_slices: bool) {
        self.m_Length = length;
        self.m_UseFixedSizeSlices = use_fixed_size_slices;
        let slices = self.x_calculate_number_of_slices() as usize;
        self.m_SeqDataVector.resize(slices, None);
    }

    /// Returns true if this object has been properly initialized and it's ready to be used
    fn is_valid(&self) -> bool {
        self.m_Bioseq.is_some() && self.m_Length != 0 && !self.m_IdList.is_empty()
    }

    /// Returns true if the requested range has sequence data already
    fn has_sequence_data(&mut self, begin: i32, end: i32) -> Result<bool, CException> {
        Ok(self.get_seq_data_chunk(begin, end)?.is_some())
    }

    /// Access the sequence data chunk for a given starting and ending offset
    fn get_seq_data_chunk(&mut self, begin: i32, end: i32) -> Result<&mut Option<CSeq_data>, CException> {
        const kSize: i32 = kRmtSequenceSliceSize as i32;
        debug_assert!(begin % kSize == 0);
        let idx = if self.m_UseFixedSizeSlices {
            begin / kSize
        } else if (end - begin) % kSize == 0 {
            // determine index using slice size
            Self::ilog2((end - begin) / kSize)
        } else {
            // it must be the last slice
            self.m_SeqDataVector.len() as i32 - 1
        };
        match self.m_SeqDataVector.get_mut(idx as usize) {
            Some(x) => Ok(x),
            None => NCBI_THROW!(CSeqDBException, eArgErr, "No sequence data for this range"),
        }
    }

    /// Calculates the number of slices in the same manner as the CCachedSequence class in its SplitSeqData method.
    fn x_calculate_number_of_slices(&self) -> TSeqPos {
        if self.m_UseFixedSizeSlices {
            return self.m_Length.div_ceil(kRmtSequenceSliceSize);
        }
        let mut retval = 0;
        let mut slice_size = kRmtSequenceSliceSize;
        let mut pos: TSeqPos = 0;
        while pos < self.m_Length {
            pos = pos.saturating_add(slice_size);
            slice_size = slice_size.wrapping_mul(kSliceGrowthFactor);
            retval += 1;
        }
        retval
    }

    /// Efficiently calculate log base 2 of a number
    fn ilog2(mut x: i32) -> i32 {
        let mut lg = 0;
        while x > 1 {
            x >>= 1;
            lg += 1;
        }
        lg
    }
}

/// This class allows retrieval of sequence data from BLAST databases at NCBI
pub struct CRemoteBlastDbAdapter {
    /// BLAST database name
    m_DbName: string,
    /// Sequence type of the BLAST database
    m_DbType: ESeqType,
    /// Determines whether sequences should be fetched in fixed size slices or in incrementally larger sizes.
    m_UseFixedSizeSlices: bool,
    m_Cache: Mutex<SCache>,
}

struct SCache {
    /// Internal cache, maps OIDs to CCachedSeqDataForRemote
    m_Cache: BTreeMap<i32, CCachedSeqDataForRemote>,
    /// Our local "OID generator"
    m_NextLocalId: i32,
}

impl SCache {
    /// `m_Cache[oid]`
    fn at(&mut self, oid: i32) -> &mut CCachedSeqDataForRemote {
        self.m_Cache.entry(oid).or_default()
    }

    fn next_local_id(&mut self) -> i32 {
        self.m_NextLocalId += 1;
        self.m_NextLocalId - 1
    }
}

/// This function writes a warning, unless the sequence just isn't there. Always false.
fn remote_blast_db_loader_error_handler(errors: &string, warnings: &string) -> bool {
    const kNotFound: &[u8] = b"Failed to fetch sequence: [";
    if errors.windows(kNotFound.len()).any(|w| w == kNotFound) {
        return false;
    }

    let mut msg = errors.clone();
    if !warnings.is_empty() {
        if !msg.is_empty() {
            msg.push(b' ');
        }
        msg.extend_from_slice(warnings);
    }
    if msg.is_empty() {
        msg = b"Failed to retrieve sequence data via remote BLAST database data loader".to_vec();
    }
    err_post(eDiag_Warning, &msg);
    false
}

impl CRemoteBlastDbAdapter {
    pub fn new(db_name: &string, db_type: ESeqType, use_fixed_size_slices: bool) -> Result<Self, CException> {
        let kIsProtein = db_type == ESeqType::eProtein;
        if !CBlastServices::new().is_valid_blast_db(db_name, kIsProtein)? {
            let out = STR!(if kIsProtein { "Protein" } else { "Nucleotide" }, " BLAST database '", db_name, "' does not exist in the NCBI servers");
            NCBI_THROW!(CSeqDBException, eArgErr, out);
        }
        Ok(CRemoteBlastDbAdapter {
            m_DbName: db_name.clone(),
            m_DbType: db_type,
            m_UseFixedSizeSlices: use_fixed_size_slices,
            m_Cache: Mutex::new(SCache { m_Cache: BTreeMap::new(), m_NextLocalId: 1 }),
        })
    }

    fn x_cache(&self) -> MutexGuard<'_, SCache> {
        self.m_Cache.lock().unwrap_or_else(|e| e.into_inner())
    }

    fn x_seqtype(&self) -> u8 {
        if self.m_DbType == ESeqType::eProtein { b'p' } else { b'n' }
    }

    /// `x_FetchData` and `x_FetchDataByBatch`: this method actually retrieves the sequence data. As in the
    /// original, the interval that is asked for ends with the position after the last one.
    fn x_fetch_data_by_batch(&self, cache: &mut SCache, ranges: &[(i32, i32, i32)]) -> Result<(), CException> {
        if ranges.is_empty() {
            return Ok(());
        }
        let mut seqids = Vec::with_capacity(ranges.len());
        for &(oid, begin, end) in ranges {
            let Some(id) = cache.at(oid).m_IdList.first() else { NCBI_THROW!(CSeqDBException, eArgErr, "Sequence without ids") };
            seqids.push(CSeq_interval { from: begin as TSeqPos, to: end as TSeqPos, id: id.clone(), ..Default::default() });
        }

        let mut errors = string::new();
        let mut warnings = string::new();
        let (ids, seq_data) = CBlastServices::get_sequence_parts(seqids, &self.m_DbName, self.x_seqtype(), &mut errors, &mut warnings)?;
        if seq_data.is_empty() || !errors.is_empty() || !warnings.is_empty() || ids.is_empty() {
            remote_blast_db_loader_error_handler(&errors, &warnings);
        }
        if seq_data.len() < ranges.len() {
            // The original goes on with data that isn't there.
            NCBI_THROW!(CSeqDBException, eArgErr, "Failed to retrieve sequence data via remote BLAST database data loader");
        }
        for (&(oid, begin, end), data) in ranges.iter().zip(seq_data) {
            *cache.at(oid).get_seq_data_chunk(begin, end)? = Some(data);
        }
        Ok(())
    }

    fn x_set_sequence(&self, cache: &mut SCache, oid: i32, bioseq: CBioseq) -> bool {
        let cached_seqdata = cache.at(oid);
        cached_seqdata.set_length(bioseq.inst.length.unwrap_or(0), self.m_UseFixedSizeSlices);
        cached_seqdata.m_IdList = bioseq.id.clone();
        cached_seqdata.m_Bioseq = Some(bioseq);
        cached_seqdata.is_valid()
    }

    /// Batch-version of SeqidToOid. None if it failed.
    pub fn seqid_to_oid_batch(&self, ids: &[CSeq_id]) -> Result<Option<Vec<i32>>, CException> {
        if ids.is_empty() {
            return Ok(Some(vec![]));
        }
        let mut cache = self.x_cache();
        let oids: Vec<i32> = ids.iter().map(|_| cache.next_local_id()).collect();

        let mut errors = string::new();
        let mut warnings = string::new();
        let bioseqs = CBlastServices::get_sequences_info(ids, &self.m_DbName, self.x_seqtype(), &mut errors, &mut warnings, true)?;
        if !errors.is_empty() || !warnings.is_empty() || bioseqs.is_empty() {
            remote_blast_db_loader_error_handler(&errors, &warnings);
            return Ok(None);
        }
        if bioseqs.len() < ids.len() {
            // The original goes on with sequences that aren't there.
            NCBI_THROW!(CSeqDBException, eArgErr, "The server sent less sequences than it was asked for");
        }
        for (oid, bioseq) in oids.iter().zip(bioseqs) {
            self.x_set_sequence(&mut cache, *oid, bioseq);
        }
        Ok(Some(oids))
    }
}

impl IBlastDbAdapter for CRemoteBlastDbAdapter {
    fn get_sequence_type(&self) -> Result<ESeqType, CException> {
        Ok(self.m_DbType)
    }

    fn get_seq_length(&self, oid: i32) -> Result<i32, CException> {
        Ok(self.x_cache().at(oid).m_Length as i32)
    }

    fn get_seq_ids(&self, oid: i32) -> Result<Vec<CSeq_id>, CException> {
        Ok(self.x_cache().at(oid).m_IdList.clone())
    }

    fn get_bioseq_no_data(&self, oid: i32, _target_gi: TGi, _target_id: Option<&CSeq_id>) -> Result<Option<CBioseq>, CException> {
        Ok(self.x_cache().at(oid).m_Bioseq.clone())
    }

    fn get_sequence(&self, oid: i32, begin: i32, end: i32) -> Result<CSeq_data, CException> {
        Ok(self.get_sequence_batch(&[(oid, begin, end)])?.remove(0))
    }

    /// Batch-version of GetSequence. The ranges are parts of the sequence as CCachedSequence makes them.
    fn get_sequence_batch(&self, ranges: &[(i32, i32, i32)]) -> Result<Vec<CSeq_data>, CException> {
        let mut cache = self.x_cache();
        let mut ranges2fetch = vec![];
        for &(oid, begin, end) in ranges {
            if !cache.at(oid).has_sequence_data(begin, end)? {
                ranges2fetch.push((oid, begin, end));
            }
        }
        self.x_fetch_data_by_batch(&mut cache, &ranges2fetch)?;
        let mut sequence_data = Vec::with_capacity(ranges.len());
        for &(oid, begin, end) in ranges {
            match cache.at(oid).get_seq_data_chunk(begin, end)? {
                Some(data) => sequence_data.push(data.clone()),
                None => NCBI_THROW!(CSeqDBException, eArgErr, "No sequence data for this range"),
            }
        }
        Ok(sequence_data)
    }

    fn loads_in_batches(&self) -> bool {
        true
    }

    fn seqid_to_oid(&self, id: &CSeq_id, oid: &mut i32) -> Result<bool, CException> {
        let mut cache = self.x_cache();
        *oid = cache.next_local_id();

        let mut errors = string::new();
        let mut warnings = string::new();
        let bioseqs = CBlastServices::get_sequences_info(std::slice::from_ref(id), &self.m_DbName, self.x_seqtype(), &mut errors, &mut warnings, true)?;
        match bioseqs.into_iter().next() {
            Some(bioseq) if errors.is_empty() && warnings.is_empty() => Ok(self.x_set_sequence(&mut cache, *oid, bioseq)),
            _ => Ok(remote_blast_db_loader_error_handler(&errors, &warnings)),
        }
    }
}
