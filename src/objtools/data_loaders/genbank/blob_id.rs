//! objtools/data_loaders/genbank/blob_id: the number of an entry in GenBank: that of a satellite database, and the key in it.
//!
//! Left out: making one from text, and the form for the PSG loader, which isn't used.
use crate::STR;
use crate::corelib::string;
use std::cmp::Ordering;

pub type TSat = i32;
pub type TSubSat = i32;
pub type TSatKey = i32;

#[derive(Clone, Debug)]
pub struct CBlob_id {
    pub m_Sat: TSat,
    pub m_SubSat: TSubSat,
    pub m_SatKey: TSatKey,
    pub m_TSEName: string,
}

impl Default for CBlob_id {
    fn default() -> Self {
        CBlob_id { m_Sat: -1, m_SubSat: 0, m_SatKey: 0, m_TSEName: string::new() }
    }
}

impl CBlob_id {
    pub fn new(sat: TSat, sub_sat: TSubSat, sat_key: TSatKey) -> Self {
        CBlob_id { m_Sat: sat, m_SubSat: sub_sat, m_SatKey: sat_key, m_TSEName: string::new() }
    }

    pub fn get_sat(&self) -> TSat {
        self.m_Sat
    }

    pub fn get_sub_sat(&self) -> TSubSat {
        self.m_SubSat
    }

    pub fn get_sat_key(&self) -> TSatKey {
        self.m_SatKey
    }

    pub fn is_empty(&self) -> bool {
        self.m_Sat < 0
    }

    pub fn is_main_blob(&self) -> bool {
        self.m_SubSat == 0
    }

    pub fn to_string(&self) -> string {
        let sub = if self.is_main_blob() { String::new() } else { format!(",sub={}", self.m_SubSat) };
        STR!(format!("Blob({},{}{sub})", self.m_Sat, self.m_SatKey))
    }

    fn x_key(&self) -> (TSat, TSubSat, TSatKey) {
        (self.m_Sat, self.m_SubSat, self.m_SatKey)
    }
}

impl PartialEq for CBlob_id {
    fn eq(&self, blob_id: &Self) -> bool {
        self.x_key() == blob_id.x_key()
    }
}
impl Eq for CBlob_id {}
impl PartialOrd for CBlob_id {
    fn partial_cmp(&self, blob_id: &Self) -> Option<Ordering> {
        Some(self.cmp(blob_id))
    }
}
impl Ord for CBlob_id {
    fn cmp(&self, blob_id: &Self) -> Ordering {
        self.x_key().cmp(&blob_id.x_key())
    }
}

pub type TChunkId = i32;
/// main blob with core and descriptors
pub const kMain_ChunkId: TChunkId = -1;
/// chunk with master WGS descr
pub const kMasterWGS_ChunkId: TChunkId = i32::MAX - 1;
/// main Seq-entry with delayed ext annot
pub const kDelayedMain_ChunkId: TChunkId = i32::MAX;

/// `EBlobContentsMask`
pub type TBlobContentsMask = i32;
pub const fBlobHasCore: TBlobContentsMask = 1 << 0;
pub const fBlobHasDescr: TBlobContentsMask = 1 << 1;
pub const fBlobHasSeqMap: TBlobContentsMask = 1 << 2;
pub const fBlobHasSeqData: TBlobContentsMask = 1 << 3;
pub const fBlobHasIntFeat: TBlobContentsMask = 1 << 4;
pub const fBlobHasExtFeat: TBlobContentsMask = 1 << 5;
pub const fBlobHasOrphanFeat: TBlobContentsMask = 1 << 6;
pub const fBlobHasIntAlign: TBlobContentsMask = 1 << 7;
pub const fBlobHasExtAlign: TBlobContentsMask = 1 << 8;
pub const fBlobHasOrphanAlign: TBlobContentsMask = 1 << 9;
pub const fBlobHasIntGraph: TBlobContentsMask = 1 << 10;
pub const fBlobHasExtGraph: TBlobContentsMask = 1 << 11;
pub const fBlobHasOrphanGraph: TBlobContentsMask = 1 << 12;
pub const fBlobHasNamedFeat: TBlobContentsMask = 1 << 13;
pub const fBlobHasNamedAlign: TBlobContentsMask = 1 << 14;
pub const fBlobHasNamedGraph: TBlobContentsMask = 1 << 15;
pub const fBlobHasIntAnnot: TBlobContentsMask = fBlobHasIntFeat | fBlobHasIntAlign | fBlobHasIntGraph;
pub const fBlobHasExtAnnot: TBlobContentsMask = fBlobHasExtFeat | fBlobHasExtAlign | fBlobHasExtGraph;
pub const fBlobHasNamedAnnot: TBlobContentsMask = fBlobHasNamedFeat | fBlobHasNamedAlign | fBlobHasNamedGraph;
pub const fBlobHasOrphanAnnot: TBlobContentsMask = fBlobHasOrphanFeat | fBlobHasOrphanAlign | fBlobHasOrphanGraph;
pub const fBlobHasAnyFeat: TBlobContentsMask = fBlobHasIntFeat | fBlobHasExtFeat | fBlobHasOrphanFeat | fBlobHasNamedFeat;
pub const fBlobHasAnyAlign: TBlobContentsMask = fBlobHasIntAlign | fBlobHasExtAlign | fBlobHasOrphanAlign | fBlobHasNamedAlign;
pub const fBlobHasAnyGraph: TBlobContentsMask = fBlobHasIntGraph | fBlobHasExtGraph | fBlobHasOrphanGraph | fBlobHasNamedGraph;
pub const fBlobHasAllLocal: TBlobContentsMask = fBlobHasCore | fBlobHasDescr | fBlobHasSeqMap | fBlobHasSeqData | fBlobHasIntAnnot;
pub const fBlobHasAll: TBlobContentsMask = (1 << 16) - 1;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EGBErrorAction {
    eGBErrorAction_ignore,
    eGBErrorAction_report,
    eGBErrorAction_throw,
}
pub use EGBErrorAction::*;
