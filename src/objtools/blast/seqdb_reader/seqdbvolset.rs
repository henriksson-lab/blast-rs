//! objtools/blast/seqdb_reader/seqdbvolset: the volumes of a database, with the OIDs each has.
use super::r#impl::seqdbatlas::CSeqDBAtlas;
use super::r#impl::seqdbvol::CSeqDBVol;
use super::seqdbcommon::{CSeqDBException, CSeqDBGiList, CSeqDBNegativeList};
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use std::sync::Arc;
use std::sync::atomic::{AtomicI32, Ordering::Relaxed};

/// A volume and its range of OIDs.
pub struct CSeqDBVolEntry {
    m_vol: Box<CSeqDBVol>,
    /// The first OID of the range.
    m_oid_start: i32,
    /// The OID after the last of the range.
    m_oid_end: i32,
}

impl CSeqDBVolEntry {
    pub fn new(new_vol: Box<CSeqDBVol>) -> Self {
        CSeqDBVolEntry { m_vol: new_vol, m_oid_start: 0, m_oid_end: 0 }
    }

    pub fn set_start_and_end(&mut self, start: i32) {
        self.m_oid_start = start;
        self.m_oid_end = start + self.m_vol.get_num_oids();
    }

    pub fn oid_start(&self) -> i32 {
        self.m_oid_start
    }
    pub fn oid_end(&self) -> i32 {
        self.m_oid_end
    }
    pub fn vol(&self) -> &CSeqDBVol {
        &self.m_vol
    }
}

#[derive(Default)]
pub struct CSeqDBVolSet {
    m_vol_list: Vec<CSeqDBVolEntry>,
    /// Index of the most recently used volume. Threads may change it under each other's feet; it
    /// is only where a search starts.
    m_recent_vol: AtomicI32,
}

impl CSeqDBVolSet {
    pub fn new(
        atlas: &'static CSeqDBAtlas,
        vol_names: &[string],
        mut prot_nucl: u8,
        user_gilist: Option<&Arc<CSeqDBGiList>>,
        neg_gilist: Option<&Arc<CSeqDBNegativeList>>,
    ) -> Result<Self, CException> {
        let mut set = CSeqDBVolSet::default();
        for vol_name in vol_names {
            match set.x_add_volume(atlas, vol_name, prot_nucl, user_gilist, neg_gilist) {
                Ok(()) => {}
                Err(e) if e.class == "CSeqDBException" => return Err(e),
                Err(_) => NCBI_THROW!(CSeqDBException, eFileErr, "Error: Could not construct all volumes."),
            }

            if prot_nucl == b'-' {
                // Once one volume's type is known, the others must have the same.
                prot_nucl = set.m_vol_list.last().unwrap().vol().get_seq_type();
            }
        }
        Ok(set)
    }

    fn x_add_volume(
        &mut self,
        atlas: &'static CSeqDBAtlas,
        nm: &string,
        pn: u8,
        user_list: Option<&Arc<CSeqDBGiList>>,
        neg_list: Option<&Arc<CSeqDBNegativeList>>,
    ) -> Result<(), CException> {
        let num_oids = self.x_get_num_oids();

        let new_volp = Box::new(unsafe { CSeqDBVol::new(atlas, nm, pn, user_list, neg_list, num_oids)? });

        let mut new_vol = CSeqDBVolEntry::new(new_volp);
        new_vol.set_start_and_end(num_oids);

        self.m_vol_list.push(new_vol);
        Ok(())
    }

    /// Find a volume by OID; `vol_oid` is set to the OID in the volume.
    pub fn find_vol(&self, oid: i32, vol_oid: &mut i32) -> Option<&CSeqDBVol> {
        let mut vol_idx = 0;
        self.find_vol_idx(oid, vol_oid, &mut vol_idx)
    }

    /// The same, and `vol_idx` is set to the volume's index.
    pub fn find_vol_idx(&self, oid: i32, vol_oid: &mut i32, vol_idx: &mut i32) -> Option<&CSeqDBVol> {
        // The 'const' usage of this method, the most common one, tries the recent volume first.
        let rec_indx = self.m_recent_vol.load(Relaxed);

        if let Some(rvol) = self.m_vol_list.get(rec_indx as usize) {
            if rvol.oid_start() <= oid && rvol.oid_end() > oid {
                *vol_oid = oid - rvol.oid_start();
                *vol_idx = rec_indx;
                return Some(rvol.vol());
            }
        }

        for (index, v) in self.m_vol_list.iter().enumerate() {
            if v.oid_start() <= oid && v.oid_end() > oid {
                self.m_recent_vol.store(index as i32, Relaxed);

                *vol_oid = oid - v.oid_start();
                *vol_idx = index as i32;
                return Some(v.vol());
            }
        }

        None
    }

    /// Get a volume by index.
    pub fn get_vol(&self, i: i32) -> Option<&CSeqDBVol> {
        self.get_vol_entry(i).map(|v| v.vol())
    }

    /// Get a volume entry by index.
    pub fn get_vol_entry(&self, i: i32) -> Option<&CSeqDBVolEntry> {
        let v = self.m_vol_list.get(i as usize)?;
        self.m_recent_vol.store(i, Relaxed);
        Some(v)
    }

    /// Find a volume by name.
    pub fn get_vol_by_name(&self, volname: &string) -> Option<&CSeqDBVol> {
        self.m_vol_list.iter().map(|v| v.vol()).find(|v| volname == v.get_vol_name())
    }

    /// All volumes, in order.
    pub fn vols(&self) -> impl Iterator<Item = &CSeqDBVol> {
        self.m_vol_list.iter().map(|v| v.vol())
    }

    pub fn get_num_vols(&self) -> i32 {
        self.m_vol_list.len() as i32
    }

    pub fn get_num_oids(&self) -> i32 {
        self.x_get_num_oids()
    }

    fn x_get_num_oids(&self) -> i32 {
        self.m_vol_list.last().map_or(0, |v| v.oid_end())
    }

    /// Return storage held by the volumes.
    pub fn un_lease(&self) {
        for v in self.vols() {
            v.un_lease();
        }
    }

    /// Get the first OID in a volume.
    pub fn get_vol_oid_start(&self, i: i32) -> i32 {
        self.get_vol_entry(i).map_or(0, |v| v.oid_start())
    }

    /// Find total volume length for all volumes.
    pub fn get_volume_set_length(&self) -> u64 {
        self.vols().map(|v| v.get_volume_length()).sum()
    }

    pub fn get_max_length(&self) -> i32 {
        self.vols().fold(0, |max_len, v| max_len.max(v.get_max_length()))
    }

    pub fn get_min_length(&self) -> i32 {
        self.vols().fold(i32::MAX, |min_len, v| min_len.min(v.get_min_length()))
    }

    /// Optimize the GI list configuration of the volumes.
    pub fn optimize_gi_lists(&self) {
        for v in self.vols() {
            v.optimize_gi_lists();
        }
    }
}
