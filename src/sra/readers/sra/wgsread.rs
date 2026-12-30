//! sra/readers/sra/wgsread: the contigs, scaffolds, proteins and features of a WGS project.
//!
//! Left out, because the data loader and BLAST don't use them: output as `CAsnBinData`, single `CBioseq`s, ranges of GIs and of
//! accessions, product names, bytes and texts that are only passed on, parsing of row numbers, the messages for debugging, and the
//! parts that are switched off in the original (`kVerify4na`, `TEST_ACC_VERSION`, patent projects). Strings of features aren't
//! packed, which only saves memory.
//!
//! Not as in the original, which seems to have no defined result here:
//! - gap columns of different lengths are an error;
//! - a data segment without length, which comes from a clipped sequence whose data is split, is an error;
//! - a project whose type of ids has no accessions is an error.
#![allow(non_snake_case)]
use super::kdbread::{CKMDataNode, CKMetadata};
use super::limited_resource_map::limited_resource_map;
use super::sraread::CSraException;
use super::vdbread::*;
use crate::VDB_TABLE_CURSOR;
use crate::corelib::ncbi_param::{g_get_config_string, get_param_bool};
use crate::corelib::ncbidiag::{eDiag_Error, err_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::CDirEntry;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seqsplit::*;
use crate::objects::*;
use crate::objmgr::seq_map::kInvalidSeqPos;
use crate::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use crate::sra::error_codes::WGSReader;
use crate::util::range::COpenRange;
use crate::{NCBI_THROW, STR};
use std::cell::{OnceCell, RefCell};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicI32, Ordering::Relaxed};
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};

type R<T> = Result<T, CException>;

macro_rules! STATIC_PARAM_BOOL {
    ($($fn_:ident $variable:literal $env:literal $default:literal)*) => { $(
        fn $fn_() -> R<bool> {
            static s_Value: OnceLock<bool> = OnceLock::new();
            match s_Value.get() {
                Some(value) => Ok(*value),
                None => {
                    let value = get_param_bool("WGS", $variable, $env, $default)?;
                    Ok(*s_Value.get_or_init(|| value))
                }
            }
        }
    )* };
}

STATIC_PARAM_BOOL! {
    s_get_master_descr "MASTER_DESCR" "" true
    s_get_clip_by_quality "CLIP_BY_QUALITY" "CSRA_CLIP_BY_QUALITY" true
    s_use_ambiguity_mask "USE_AMBIGUITY_MASK" "WGS_USE_AMBIGUITY_MASK" true
    s_use_gap_info "USE_GAP_INFO" "WGS_USE_GAP_INFO" true
    s_use_ambiguity_4na "USE_AMBIGUITY_4NA" "WGS_USE_AMBIGUITY_4NA" true
    s_use_full_4na_blocks "USE_FULL_4NA_BLOCKS" "WGS_USE_FULL_4NA_BLOCKS" false
}

fn s_get_ambiguity_cache_size() -> R<usize> {
    Ok(NStr::string_to_uint8_data_size(&g_get_config_string("WGS", "AMBIGUITY_CACHE", "WGS_AMBIGUITY_CACHE", "128MB"), 0)? as usize)
}

/// impl/wgs-contig.h
pub type NCBI_WGS_component_props = i16;
pub type NCBI_WGS_gap_linkage = i32;
pub type NCBI_WGS_seqtype = u8;
pub type NCBI_WGS_feattype = u8;
pub type NCBI_gb_state = u32;

pub const NCBI_WGS_seqtype_contig: NCBI_WGS_seqtype = 0;
pub const NCBI_WGS_seqtype_scaffold: NCBI_WGS_seqtype = 1;

pub const NCBI_gb_state_eWGSGenBankLive: NCBI_gb_state = 0;
pub const NCBI_gb_state_eWGSGenBankSuppressed: NCBI_gb_state = 1;
pub const NCBI_gb_state_eWGSGenBankReplaced: NCBI_gb_state = 2;
pub const NCBI_gb_state_eWGSGenBankWithdrawn: NCBI_gb_state = 3;
pub const NCBI_gb_state_eWGSGenBankUnverified: NCBI_gb_state = 4;
pub const NCBI_gb_state_eWGSGenBankMissing: NCBI_gb_state = 5;
pub const NCBI_gb_state_eWGSGenBankMigrated: NCBI_gb_state = 6;

const NCBI_WGS_strand_plus: i16 = 16;
const NCBI_WGS_strand_minus: i16 = 32;
const NCBI_WGS_gap_known: i32 = -1;
const NCBI_WGS_gap_unknown: i32 = -2;
const NCBI_WGS_gap_scaffold: i32 = -4;
const NCBI_WGS_gap_contig: i32 = -8;
const NCBI_WGS_gap_centromere: i32 = -12;
const NCBI_WGS_gap_short_arm: i32 = -16;
const NCBI_WGS_gap_heterochromatin: i32 = -20;
const NCBI_WGS_gap_telomere: i32 = -24;
const NCBI_WGS_gap_repeat: i32 = -28;
const NCBI_WGS_gap_unknown_type: i32 = -32;
const NCBI_WGS_gap_linkage_linked: NCBI_WGS_gap_linkage = 1;
const NCBI_WGS_gap_linkage_evidence_paired_ends: NCBI_WGS_gap_linkage = 2;

/// first byte of Seq-descr ASN.1
const kSeq_descrFirstByte: u8 = 49;
/// defined by WGS VDB schema
const kAmbiguityBlockSize: TSeqPos = 1024;

pub type TSplitVersion = i32;
pub type TChunkId = i32;
const kAssignedDefaultSplitVersion: TSplitVersion = 1;
/// `SWGSDb_Defs::kDefaultSplitVersion`
const kDefaultSplitVersion: TSplitVersion = 0;
const kMainEntryId: i32 = 1;

const eChunk_prod: i32 = 0;
const eChunk_data: i32 = 1;
const eChunk_feat: i32 = 2;
const eChunk_qual: i32 = 3;
const kChunkIdStep: i32 = 4;

const kProdPerChunk: usize = 64;
const kMinFeatCountToSplit: u64 = 64;
const kFeatPerChunk: usize = 256;
/// 64KiB
const kQualChunkSize: TSeqPos = 64 << 10;
/// 64KiB in 2na encoding
const kDataChunkSize: TSeqPos = 256 << 10;
const kMinDataSplitSize: TSeqPos = 128 << 10;

/// `SWGSDb_Defs::EFlags`
pub type TFlags = i32;
pub const fIds_gi: TFlags = 1 << 0;
pub const fIds_acc: TFlags = 1 << 1;
pub const fIds_gnl: TFlags = 1 << 2;
const fMaskInst: TFlags = 1 << 3;
const fInst_ncbi4na: TFlags = 0 << 3;
const fInst_delta: TFlags = 1 << 3;
const fSeqDescr: TFlags = 1 << 4;
const fMasterDescr: TFlags = 1 << 5;
const fSeqAnnot: TFlags = 1 << 6;
const fQualityGraph: TFlags = 1 << 7;
pub const fSplitQualityGraph: TFlags = 1 << 8;
pub const fSplitSeqData: TFlags = 1 << 9;
const fSplitProducts: TFlags = 1 << 10;
pub const fSplitFeatures: TFlags = 1 << 11;
const fNucProtDescr: TFlags = 1 << 12;
const fMasterDescrMark: TFlags = 1 << 13;
const fSeqDescrObj: TFlags = 1 << 14;
const fMaskDescr: TFlags = fSeqDescr | fNucProtDescr | fMasterDescr;
const fMaskAnnot: TFlags = fSeqAnnot | fQualityGraph;
pub const fDefaultFlags: TFlags =
    fIds_gi | fIds_acc | fIds_gnl | fMaskDescr | fMaskAnnot | fInst_delta | fSplitQualityGraph | fSplitSeqData | fSplitProducts | fSplitFeatures;

/// `CWGSDb_Impl::ERowType`
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub enum ERowType {
    eRowType_contig,
    eRowType_scaffold,
    eRowType_protein,
}
pub use ERowType::*;

/// `SWGSDb_Defs::EFeatLocIdType`
type EFeatLocIdType = i32;
const eFeatLocIdUninitialized: EFeatLocIdType = -1;
const eFeatLocIdGi: EFeatLocIdType = 0;
const eFeatLocIdAccVer: EFeatLocIdType = 1;
const eFeatLocIdAccNoVer: EFeatLocIdType = 2;

/// `CWGSDb_Impl::EGnlIdFlags`
type TGnlIdFlags = i32;
const fGnlId_Default: TGnlIdFlags = 0;
const fGnlId_NoWGSVersion: TGnlIdFlags = 1 << 0;

/// `SWGSDb_Defs::EGBStateType`
pub type EGBStateType = i32;
pub const eGBStateRaw: EGBStateType = 1 << 0;
pub const eGBStateProject: EGBStateType = 1 << 1;
pub const eGBStateAll: EGBStateType = eGBStateRaw | eGBStateProject;

VDB_TABLE_CURSOR! {
    /// `SSeq0TableCursor`: SEQUENCE table, minimal columns
    SSeq0TableCursor() {
        ACC_PREFIX: u8,
        ACC_CONTIG_LEN: u32,
        ? SEQID_GNL_PREFIX: u8,
        ? MOL: u8,
        ? TAXID: u32,
    }
}

type row_range_t = (TVDBRowId, TVDBRowId);

VDB_TABLE_CURSOR! {
    /// `SSeqTableCursor`: SEQUENCE table, remaining columns
    SSeqTableCursor() {
        ? GI: u64,
        ACCESSION: u8,
        ACC_VERSION: u32,
        CONTIG_NAME: u8,
        NAME: u8,
        TITLE: u8,
        LABEL: u8,
        READ_START: i32,
        READ_LEN: u32,
        TRIM_START: i32,
        TRIM_LEN: u32,
        ? DESCR: u8,
        ? NUC_PROT_DESCR: u8,
        ? ANNOT: u8,
        ? GB_STATE: NCBI_gb_state,
        ? PUBLIC_COMMENT: u8,
        ? GAP_START: i32,
        ? GAP_LEN: u32,
        ? GAP_PROPS: NCBI_WGS_component_props,
        ? GAP_LINKAGE: NCBI_WGS_gap_linkage,
        ? QUALITY: u8,
        ? CIRCULAR: u8,
        ? HASH: i32,
        ? FEAT_ROW_START: TVDBRowId,
        ? FEAT_ROW_END: TVDBRowId,
        ? FEAT_PRODUCT_ROW_ID: TVDBRowId,
        ? CONTIG_NAME_ROW_RANGE: row_range_t,
        // packed 2na, `m_READ_2na`
        ? READ ("INSDC:2na:packed"): S2Bits,
        ? AMBIGUITY_MASK: u8,
        ? AMBIGUITY_POS: i32,
        ? AMBIGUITY_4NA: u8,
    }
}

/// `SSeqTableCursor::SSeqTableCursor`
fn s_new_seq_table_cursor(table: &CVDBTable) -> R<SSeqTableCursor> {
    let mut curs = SSeqTableCursor::new(table)?;
    if !s_use_ambiguity_mask()? {
        curs.AMBIGUITY_MASK.reset();
    }
    if !s_use_gap_info()? {
        curs.GAP_START.reset();
    }
    if !(s_use_ambiguity_4na()? && curs.GAP_START.exists() && curs.GAP_LEN.exists() && curs.AMBIGUITY_POS.exists() && curs.AMBIGUITY_4NA.exists()) {
        curs.AMBIGUITY_POS.reset();
        curs.AMBIGUITY_4NA.reset();
    }
    curs.QUALITY.reset_if_always_empty(&curs.m_Cursor);
    Ok(curs)
}

VDB_TABLE_CURSOR! {
    /// `SSeq4naTableCursor`: SEQUENCE table, 4na columns
    SSeq4naTableCursor() {
        READ ("INSDC:4na:bin"): u8,
    }
}

VDB_TABLE_CURSOR! {
    /// `SScfTableCursor`: SCAFFOLD table
    SScfTableCursor() {
        SCAFFOLD_NAME: u8,
        ? ACCESSION: u8,
        ? SEQID_GNL_PREFIX: u8,
        COMPONENT_ID: TVDBRowId,
        COMPONENT_START: i32,
        COMPONENT_LEN: u32,
        COMPONENT_PROPS: NCBI_WGS_component_props,
        ? COMPONENT_LINKAGE: NCBI_WGS_gap_linkage,
        ? CIRCULAR: u8,
        ? FEAT_ROW_START: TVDBRowId,
        ? FEAT_ROW_END: TVDBRowId,
        ? FEAT_PRODUCT_ROW_ID: TVDBRowId,
        ? GB_STATE: NCBI_gb_state,
    }
}

VDB_TABLE_CURSOR! {
    /// `SProt0TableCursor`: optional PROTEIN table, minimal columns
    SProt0TableCursor() {
        ? GI: u64,
        ? GB_ACCESSION: u8,
        ACC_VERSION: u32,
        ? SEQID_GNL_PREFIX: u8,
        PROTEIN_NAME: u8,
    }
}

VDB_TABLE_CURSOR! {
    /// `SProtTableCursor`: optional PROTEIN table, remaining columns
    SProtTableCursor() {
        ? TITLE: u8,
        ? DESCR: u8,
        ? ANNOT: u8,
        GB_STATE: NCBI_gb_state,
        ? PUBLIC_COMMENT: u8,
        PROTEIN_LEN: u32,
        ? PRODUCT_NAME: u8,
        ? TAXID: u32,
        ? REF_ACC: u8,
        ? HASH: i32,
        ? FEAT_ROW_START: TVDBRowId,
        ? FEAT_ROW_END: TVDBRowId,
        ? FEAT_PRODUCT_ROW_ID: TVDBRowId,
        ? PROTEIN: u8,
        ? REPLACED_BY: TVDBRowId,
        ? REPLACES: TVDBRowId,
    }
}

VDB_TABLE_CURSOR! {
    /// `SFeatTableCursor`: optional FEATURE table
    SFeatTableCursor() {
        FEAT_TYPE: NCBI_WGS_feattype,
        LOC_SEQ_TYPE: NCBI_WGS_seqtype,
        LOC_ACCESSION: u8,
        LOC_ROW_ID: TVDBRowId,
        LOC_START: i32,
        LOC_LEN: u32,
        LOC_STRAND: u8,
        ? PRODUCT_SEQ_TYPE: NCBI_WGS_seqtype,
        ? PRODUCT_ACCESSION: u8,
        ? PRODUCT_ROW_ID: TVDBRowId,
        ? PRODUCT_START: i32,
        ? PRODUCT_LEN: u32,
        SEQ_FEAT: u8,
    }
}

VDB_TABLE_CURSOR! {
    /// `SGiIdxTableCursor`: GI_IDX table
    SGiIdxTableCursor() {
        ? NUC_ROW_ID: TVDBRowId,
        ? PROT_ROW_ID: TVDBRowId,
    }
}

VDB_TABLE_CURSOR! {
    /// `SProtIdxTableCursor`: PROT_ACC_IDX table
    SProtIdxTableCursor() {
        NAME_ROW_RANGE | ACCESSION_ROW_RANGE: row_range_t,
        ROW_ID | PROTEIN_ROW_ID: TVDBRowId,
    }
}

/// `CWGSDb_Impl`
pub struct CWGSDb_Impl {
    m_WGSPath: string,
    m_Db: CVDB,
    m_SeqTable: CVDBTable,
    m_IdPrefixWithVersion: string,
    m_IdPrefix: string,
    m_IdPrefixDbWithVersion: string,
    m_IdPrefixDb: string,
    m_IdVersion: i32,
    m_IdRowDigits: u32,

    m_TableMutex: Mutex<()>,
    m_ScfTable: OnceLock<Option<CVDBTable>>,
    m_ProtTable: OnceLock<Option<CVDBTable>>,
    m_FeatTable: OnceLock<Option<CVDBTable>>,
    m_GiIdxTable: OnceLock<Option<CVDBTable>>,
    m_ProtIdxTable: OnceLock<Option<CVDBTable>>,

    m_Seq0: CVDBObjectCache<SSeq0TableCursor>,
    m_Seq: CVDBObjectCache<SSeqTableCursor>,
    m_Scf: CVDBObjectCache<SScfTableCursor>,
    m_Prot0: CVDBObjectCache<SProt0TableCursor>,
    m_Prot: CVDBObjectCache<SProtTableCursor>,
    m_Feat: CVDBObjectCache<SFeatTableCursor>,
    m_GiIdx: CVDBObjectCache<SGiIdxTableCursor>,
    m_ProtIdx: CVDBObjectCache<SProtIdxTableCursor>,
    /// An index, and whether it is one of names in upper case
    m_ContigNameIndex: OnceLock<TNameIndex>,
    m_ScaffoldNameIndex: OnceLock<TNameIndex>,
    m_ProteinNameIndex: OnceLock<TNameIndex>,

    m_ContigMolType: CSeq_inst_EMol,
    m_HasNoDefaultGnlId: bool,
    m_CommonTaxId: Option<TTaxId>,
    m_FeatLocIdType: AtomicI32,
    m_MasterEntry: OnceLock<CSeq_entry>,
    /// None if it isn't set
    m_MasterDescr: Mutex<Option<Arc<TMasterDescr>>>,
    m_PatentId: OnceLock<CPatent_seq_id>,
    m_ProjectGBState: NCBI_gb_state,
    /// `CSeq_id::e_not_set` is 0
    m_SeqIdType: u64,
    m_ReplacedBy: string,
}

pub type CWGSDb = Arc<CWGSDb_Impl>;
pub type TMasterDescr = Vec<CSeqdesc>;
type TNameIndex = Option<(CVDBTableIndex, bool)>;

/// `CWGSDb::EDescrType`
#[derive(PartialEq)]
enum EDescrType {
    eDescr_skip,
    eDescr_default,
    eDescr_force,
}
use EDescrType::*;

fn s_lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(|e| e.into_inner())
}

/// Table accessors: the object from the cache, or a new one
macro_rules! CURSORS {
    ($($get:ident $put:ident $cache:ident $type:ident $table:ident;)*) => { $(
        fn $get(&self, row: TVDBRowId) -> R<Option<$type>> {
            if let Some(curs) = self.$cache.get_near(row) {
                return Ok(Some(curs));
            }
            self.$table()?.map($type::new).transpose()
        }
        fn $put(&self, curs: $type, row: TVDBRowId) {
            self.$cache.put_at(curs, row);
        }
    )* };
}

impl CWGSDb_Impl {
    pub fn new(mgr: &CVDBMgr, path_or_acc: &[u8], vol_path: &[u8]) -> R<CWGSDb> {
        let m_WGSPath = Self::normalize_path_or_accession(path_or_acc, vol_path)?;
        let m_Db = CVDB::new(mgr, &m_WGSPath)?;
        // SEQUENCE table must exist
        let m_SeqTable = CVDBTable::from_db(&m_Db, "SEQUENCE")?;
        let mut db = CWGSDb_Impl {
            m_WGSPath,
            m_Db,
            m_SeqTable,
            m_IdPrefixWithVersion: string::new(),
            m_IdPrefix: string::new(),
            m_IdPrefixDbWithVersion: string::new(),
            m_IdPrefixDb: string::new(),
            m_IdVersion: 0,
            m_IdRowDigits: 0,
            m_TableMutex: Mutex::new(()),
            m_ScfTable: OnceLock::new(),
            m_ProtTable: OnceLock::new(),
            m_FeatTable: OnceLock::new(),
            m_GiIdxTable: OnceLock::new(),
            m_ProtIdxTable: OnceLock::new(),
            m_Seq0: CVDBObjectCache::default(),
            m_Seq: CVDBObjectCache::default(),
            m_Scf: CVDBObjectCache::default(),
            m_Prot0: CVDBObjectCache::default(),
            m_Prot: CVDBObjectCache::default(),
            m_Feat: CVDBObjectCache::default(),
            m_GiIdx: CVDBObjectCache::default(),
            m_ProtIdx: CVDBObjectCache::default(),
            m_ContigNameIndex: OnceLock::new(),
            m_ScaffoldNameIndex: OnceLock::new(),
            m_ProteinNameIndex: OnceLock::new(),
            m_ContigMolType: CSeq_inst::eMol_not_set,
            m_HasNoDefaultGnlId: false,
            m_CommonTaxId: None,
            m_FeatLocIdType: AtomicI32::new(eFeatLocIdUninitialized),
            m_MasterEntry: OnceLock::new(),
            m_MasterDescr: Mutex::new(None),
            m_PatentId: OnceLock::new(),
            m_ProjectGBState: NCBI_gb_state_eWGSGenBankLive,
            m_SeqIdType: 0,
            m_ReplacedBy: string::new(),
        };
        db.x_init_id_params()?;
        Ok(Arc::new(db))
    }

    pub fn get_id_prefix_with_version(&self) -> &string {
        &self.m_IdPrefixWithVersion
    }
    pub fn get_wgs_path(&self) -> &string {
        &self.m_WGSPath
    }
    pub fn get_id_row_digits(&self) -> u32 {
        self.m_IdRowDigits
    }
    pub fn get_project_gb_state(&self) -> NCBI_gb_state {
        self.m_ProjectGBState
    }
    pub fn is_replaced(&self) -> bool {
        !self.m_ReplacedBy.is_empty()
    }
    pub fn has_common_tax_id(&self) -> bool {
        self.m_CommonTaxId.is_some()
    }
    pub fn get_common_tax_id(&self) -> TTaxId {
        self.m_CommonTaxId.unwrap_or(0)
    }

    /// `OpenTable`: None if there is no such table
    fn open_table<'a>(&'a self, table: &'a OnceLock<Option<CVDBTable>>, table_name: &str) -> R<Option<&'a CVDBTable>> {
        if table.get().is_none() {
            let _guard = s_lock(&self.m_TableMutex);
            if table.get().is_none() {
                let _ = table.set(CVDBTable::from_db_if_exists(&self.m_Db, table_name)?);
            }
        }
        Ok(table.get().and_then(|x| x.as_ref()))
    }

    fn scf_table(&self) -> R<Option<&CVDBTable>> {
        self.open_table(&self.m_ScfTable, "SCAFFOLD")
    }
    fn prot_table(&self) -> R<Option<&CVDBTable>> {
        self.open_table(&self.m_ProtTable, "PROTEIN")
    }
    fn feat_table(&self) -> R<Option<&CVDBTable>> {
        self.open_table(&self.m_FeatTable, "FEATURE")
    }
    fn gi_idx_table(&self) -> R<Option<&CVDBTable>> {
        self.open_table(&self.m_GiIdxTable, "GI_IDX")
    }
    fn prot_idx_table(&self) -> R<Option<&CVDBTable>> {
        self.open_table(&self.m_ProtIdxTable, "PROT_ACC_IDX")
    }

    /// `OpenIndex`: names in the backup index are in upper case
    fn open_index<'a>(&self, table: Option<&CVDBTable>, index: &'a OnceLock<TNameIndex>, index_name: &str, backup_index_name: &str) -> R<&'a TNameIndex> {
        if index.get().is_none() {
            let value = match table {
                Some(table) => {
                    let _guard = s_lock(&self.m_TableMutex);
                    match CVDBTableIndex::if_exists(table, index_name)? {
                        Some(index) => Some((index, false)),
                        None => CVDBTableIndex::if_exists(table, backup_index_name)?.map(|index| (index, true)),
                    }
                }
                None => None,
            };
            let _ = index.set(value);
        }
        Ok(index.get().expect("an index"))
    }

    CURSORS! {
        scf put_scf m_Scf SScfTableCursor scf_table;
        prot0 put_prot0 m_Prot0 SProt0TableCursor prot_table;
        prot put_prot m_Prot SProtTableCursor prot_table;
        feat put_feat m_Feat SFeatTableCursor feat_table;
        gi_idx put_gi_idx m_GiIdx SGiIdxTableCursor gi_idx_table;
        prot_idx put_prot_idx m_ProtIdx SProtIdxTableCursor prot_idx_table;
    }

    fn seq0(&self, row: TVDBRowId) -> R<SSeq0TableCursor> {
        self.m_Seq0.get_near(row).map_or_else(|| SSeq0TableCursor::new(&self.m_SeqTable), Ok)
    }
    fn seq(&self, row: TVDBRowId) -> R<SSeqTableCursor> {
        self.m_Seq.get_near(row).map_or_else(|| s_new_seq_table_cursor(&self.m_SeqTable), Ok)
    }
    /// `Seq4na`: these aren't kept
    fn seq4na(&self) -> R<SSeq4naTableCursor> {
        SSeq4naTableCursor::new(&self.m_SeqTable)
    }

    fn x_init_id_params(&mut self) -> R<()> {
        let seq = self.seq0(0)?;
        if !seq.m_Cursor.try_open_row(1)? {
            self.m_IdVersion = 1;
            return Ok(());
        }

        let acc = seq.ACC_PREFIX(1)?.data().to_vec();
        let prefix_len = acc.iter().position(|c| c.is_ascii_digit());
        self.m_IdRowDigits = seq.ACC_CONTIG_LEN(1)?.value()?;
        if self.m_IdRowDigits < 6 || self.m_IdRowDigits > 8 {
            NCBI_THROW!(CSraException, eInitFailed, STR!("CWGSDb: bad WGS accession format: ", acc));
        }
        let version_pos = prefix_len.unwrap_or(acc.len());
        let version_end = (version_pos + 2).min(acc.len());
        self.m_IdPrefixWithVersion = acc[..version_end].to_vec();
        self.m_IdPrefix = acc[..version_pos].to_vec();
        self.m_IdVersion = NStr::string_to_int(&acc[version_pos..version_end], 0, 10)?;

        // figure out mol type
        self.m_ContigMolType = if seq.MOL.exists() {
            seq.MOL(1)?.value()? as CSeq_inst_EMol
        } else {
            // workaround for older VDB files
            match acc[0] {
                b'G' | b'H' | b'I' => CSeq_inst::eMol_rna,
                _ => CSeq_inst::eMol_dna,
            }
        };

        let db = if self.is_tsa() { "TSA:" } else { "WGS:" };
        self.m_IdPrefixDbWithVersion = STR!(db, self.m_IdPrefixWithVersion);
        self.m_IdPrefixDb = STR!(db, self.m_IdPrefix);
        self.m_HasNoDefaultGnlId = seq.SEQID_GNL_PREFIX.exists() && seq.SEQID_GNL_PREFIX(1)?.empty();

        let mut static_taxid = None;
        if seq.TAXID.exists() && seq.TAXID.is_static(&seq.m_Cursor)? {
            let value = seq.TAXID(1)?;
            if value.size() == 1 {
                static_taxid = Some(value.get(0)? as TTaxId);
            }
        }
        self.put_seq0(seq, 0);

        let meta = CKMetadata::new(&self.m_SeqTable)?;
        if let Some(node) = CKMDataNode::new(&meta, c"GB_STATE", eMissing_Allow)? {
            self.m_ProjectGBState = node.get_uint8()? as NCBI_gb_state;
        }
        if let Some(node) = CKMDataNode::new(&meta, c"REPLACED_BY", eMissing_Allow)? {
            self.m_ReplacedBy.resize(node.get_size()?, 0);
            node.get_data(&mut self.m_ReplacedBy, 0)?;
        }
        if let Some(node) = CKMDataNode::new(&meta, c"SEQ_ID_TYPE", eMissing_Allow)? {
            self.m_SeqIdType = node.get_uint8()?;
        }
        if CKMDataNode::new(&meta, c"EXTRA_TAXIDS", eMissing_Allow)?.is_some() {
            // there are other taxids
        } else if let Some(node) = CKMDataNode::new(&meta, c"TAXID", eMissing_Allow)?
            && node.get_size()? != 0
        {
            let common = node.get_uint4()? as TTaxId;
            // conflicting values: neither is the common one
            self.m_CommonTaxId = static_taxid.is_none_or(|taxid| taxid == common).then_some(common);
        }
        Ok(())
    }

    fn put_seq0(&self, curs: SSeq0TableCursor, row: TVDBRowId) {
        self.m_Seq0.put_at(curs, row);
    }
    fn put_seq(&self, curs: SSeqTableCursor, row: TVDBRowId) {
        self.m_Seq.put_at(curs, row);
    }

    /// `NormalizePathOrAccession`
    pub fn normalize_path_or_accession(path_or_acc: &[u8], vol_path: &[u8]) -> R<string> {
        if !vol_path.is_empty() {
            let mut dirs = vec![];
            NStr::split(vol_path, b":", &mut dirs, 0)?;
            for it in &dirs {
                let path = CDirEntry::make_path(it, path_or_acc, b"");
                if CDirEntry::exists(&path) {
                    return Ok(path);
                }
            }
            let path = CDirEntry::make_path(vol_path, path_or_acc, b"");
            if CDirEntry::exists(&path) {
                return Ok(path);
            }
        }

        // no WGS accession sub-version
        if CVPath::is_plain_accession(path_or_acc) && !path_or_acc.contains(&b'.') {
            let acclen = path_or_acc.len();
            match path_or_acc.iter().position(|c| c.is_ascii_digit()) {
                // add default version digits
                None if acclen == 4 || acclen == 6 => return Ok(STR!(path_or_acc, "00")),
                // remove contig/scaffold/protein id
                Some(digit_pos @ (4 | 6)) if acclen > digit_pos + 2 => return Ok(path_or_acc[..digit_pos + 2].to_vec()),
                _ => {}
            }
        }
        Ok(path_or_acc.to_vec())
    }

    pub fn is_tsa(&self) -> bool {
        self.get_contig_mol_type() == CSeq_inst::eMol_rna
    }

    /// `GetGeneralSeq_id(prefix, tag)`
    fn get_general_seq_id_with_prefix(&self, prefix: &[u8], tag: &[u8]) -> Option<CSeq_id> {
        (!prefix.is_empty()).then(|| CSeq_id::e_General(CDbtag { db: prefix.to_vec(), tag: sx_make_tag(tag) }))
    }

    /// `GetGeneralSeq_id(tag, gnl_id_flags)`
    fn get_general_seq_id(&self, mut tag: &[u8], gnl_id_flags: TGnlIdFlags) -> Option<CSeq_id> {
        if self.m_HasNoDefaultGnlId {
            return None;
        }
        let db;
        if let Some(colon) = tag.iter().rposition(|&c| c == b':') {
            db = &tag[..colon];
            tag = &tag[colon + 1..];
        } else {
            db = if gnl_id_flags & fGnlId_NoWGSVersion != 0 { &self.m_IdPrefixDb } else { &self.m_IdPrefixDbWithVersion };
            // the name has no colon here, so that the prefix is never repeated in it
        }
        Some(CSeq_id::e_General(CDbtag { db: db.to_vec(), tag: sx_make_tag(tag) }))
    }

    fn get_patent_seq_id(patent: &CPatent_seq_id, id: i32) -> CSeq_id {
        CSeq_id::e_Patent(CPatent_seq_id { cit: patent.cit.clone(), seqid: id })
    }

    /// `GetGeneralOrPatentSeq_id`, with the prefix from the first row of the table if there is such a column
    fn get_general_or_patent_seq_id(&self, str: &[u8], prefix: &CVDBColumn<u8>, cursor: &CVDBCursor, gnl_id_flags: TGnlIdFlags) -> R<Option<CSeq_id>> {
        if str.is_empty() {
            return Ok(None);
        }
        let id = sx_get_string_id(str);
        if id >= 0
            && let Some(patent) = self.m_PatentId.get()
        {
            return Ok(Some(Self::get_patent_seq_id(patent, id)));
        }
        if prefix.exists() {
            let prefix = prefix.read(cursor, 1)?.data();
            Ok(self.get_general_seq_id_with_prefix(prefix, str))
        } else {
            Ok(self.get_general_seq_id(str, gnl_id_flags))
        }
    }

    /// `GetAccSeq_id(acc, version)`
    fn get_acc_seq_id(&self, acc: &[u8], version: i32) -> R<Option<CSeq_id>> {
        if acc.is_empty() {
            return Ok(None);
        }
        let mut id = if self.m_SeqIdType != 0 {
            let id = CTextseq_id { accession: Some(acc.to_vec()), ..Default::default() };
            // the order of CSeq_id::E_Choice
            match self.m_SeqIdType {
                5 => CSeq_id::e_Genbank(id),
                6 => CSeq_id::e_Embl(id),
                7 => CSeq_id::e_Pir(id),
                8 => CSeq_id::e_Swissprot(id),
                10 => CSeq_id::e_Other(id),
                13 => CSeq_id::e_Ddbj(id),
                14 => CSeq_id::e_Prf(id),
                16 => CSeq_id::e_Tpg(id),
                17 => CSeq_id::e_Tpe(id),
                18 => CSeq_id::e_Tpd(id),
                19 => CSeq_id::e_Gpipe(id),
                20 => CSeq_id::e_Named_annot_track(id),
                type_ => NCBI_THROW!(CSraException, eDataError, STR!("CWGSDb: type of Seq-id without accession: ", type_.to_string())),
            }
        } else {
            CSeq_id::from_string(acc, CSeq_id::fParse_AnyRaw)?
        };
        sx_set_version(&mut id, version);
        Ok(Some(id))
    }

    /// `GetAccSeq_id(type, row_id, version)`
    fn get_row_seq_id(&self, type_: ERowType, row_id: TVDBRowId, version: i32) -> R<Option<CSeq_id>> {
        if self.m_IdPrefixWithVersion.is_empty() {
            return Ok(None);
        }
        let type_ = match type_ {
            eRowType_contig => "",
            eRowType_scaffold => "S",
            eRowType_protein => "P",
        };
        let row = format!("{:0>1$}", row_id, self.m_IdRowDigits as usize);
        let mut id = CSeq_id::from_string(&STR!(self.m_IdPrefixWithVersion, type_, row), CSeq_id::fParse_AnyRaw)?;
        sx_set_version(&mut id, version);
        Ok(Some(id))
    }

    pub fn get_master_seq_id(&self) -> R<Option<CSeq_id>> {
        if self.m_IdPrefix.is_empty() {
            return Ok(None);
        }
        let mut master_acc = self.m_IdPrefix.clone();
        master_acc.resize(master_acc.len() + 2 + self.m_IdRowDigits as usize, b'0');
        let mut id = CSeq_id::from_string(&master_acc, CSeq_id::fParse_AnyRaw)?;
        Ok(sx_set_version(&mut id, self.m_IdVersion).then_some(id))
    }

    pub fn get_contig_mol_type(&self) -> CSeq_inst_EMol {
        self.m_ContigMolType
    }
    pub fn get_scaffold_mol_type(&self) -> CSeq_inst_EMol {
        CSeq_inst::eMol_dna
    }
    pub fn get_protein_mol_type(&self) -> CSeq_inst_EMol {
        CSeq_inst::eMol_aa
    }

    /// `LoadMasterDescr`, with the default filter: whether there are descriptors
    pub fn load_master_descr(&self) -> R<bool> {
        if self.x_get_master_descr().is_none() && s_get_master_descr()? {
            self.x_load_master_descr()?;
        }
        Ok(self.x_get_master_descr().is_some())
    }

    fn x_get_master_descr(&self) -> Option<Arc<TMasterDescr>> {
        s_lock(&self.m_MasterDescr).clone()
    }

    /// `GetMasterDescr`: None if there are none
    fn get_master_descr(&self) -> Option<Arc<TMasterDescr>> {
        self.x_get_master_descr().filter(|descr| !descr.is_empty())
    }

    /// `GetMasterDescrBytes`: the master Seq-entry data (ASN.1 binary)
    fn get_master_descr_bytes(&self) -> R<Vec<u8>> {
        let meta = CKMetadata::new(&self.m_SeqTable)?;
        let mut buffer = vec![];
        if let Some(node) = CKMDataNode::new(&meta, c"MASTER", eMissing_Allow)? {
            buffer.resize(node.get_size()?, 0);
            if !buffer.is_empty() {
                node.get_data(&mut buffer, 0)?;
            }
        }
        Ok(buffer)
    }

    fn get_master_descr_entry(&self) -> R<Option<&CSeq_entry>> {
        if self.m_MasterEntry.get().is_none() {
            let _guard = s_lock(&self.m_TableMutex);
            if self.m_MasterEntry.get().is_none() {
                let buffer = self.get_master_descr_bytes()?;
                if buffer.is_empty() {
                    return Ok(None);
                }
                let entry: CSeq_entry = CObjectIStreamAsnBinary::new(&buffer, eFNP_Default).read()?;
                if let CSeq_entry::e_Seq(seq) = &entry
                    && let Some(patent) = seq.id.iter().find_map(|id| if let CSeq_id::e_Patent(patent) = id { Some(patent) } else { None })
                {
                    let _ = self.m_PatentId.set(patent.clone());
                }
                let _ = self.m_MasterEntry.set(entry);
            }
        }
        Ok(self.m_MasterEntry.get())
    }

    fn x_load_master_descr(&self) -> R<()> {
        let descr = match self.get_master_descr_entry()? {
            Some(CSeq_entry::e_Seq(seq)) => &seq.descr,
            Some(CSeq_entry::e_Set(set)) => &set.descr,
            _ => &None,
        };
        if let Some(descr) = descr {
            self.set_master_descr(&descr.0);
        }
        Ok(())
    }

    /// `CWGSDb::GetMasterDescrType`: type of master descriptor propagation
    fn get_master_descr_type(desc: &CSeqdesc) -> EDescrType {
        match desc {
            // master descriptors are added always
            CSeqdesc::e_Pub(_) | CSeqdesc::e_Comment(_) => eDescr_force,
            // master descriptors are added only if they are not in the contig
            CSeqdesc::e_Source(_) | CSeqdesc::e_Molinfo(_) | CSeqdesc::e_Create_date(_) | CSeqdesc::e_Update_date(_) | CSeqdesc::e_Genbank(_) | CSeqdesc::e_Embl(_) => {
                eDescr_default
            }
            CSeqdesc::e_User(user) => match &user.type_ {
                CObject_id::e_Str(name) if matches!(&name[..], b"DBLink" | b"GenomeProjectsDB" | b"StructuredComment" | b"FeatureFetchPolicy" | b"Unverified") => eDescr_default,
                _ => eDescr_skip,
            },
            _ => eDescr_skip,
        }
    }

    /// `SetMasterDescr`, with the default filter
    pub fn set_master_descr(&self, descr: &[CSeqdesc]) {
        let descr = descr.iter().filter(|desc| Self::get_master_descr_type(desc) != eDescr_skip).cloned().collect();
        *s_lock(&self.m_MasterDescr) = Some(Arc::new(descr));
    }

    /// `AddMasterDescr`: what is to be added to `descr`
    fn add_master_descr(&self, descr: &[CSeqdesc], main_seq: Option<&[CSeqdesc]>, flags: TFlags) -> R<Vec<CSeqdesc>> {
        let mut added = vec![];
        let Some(master_descr) = self.get_master_descr() else { return Ok(added) };
        let mut type_mask = 0u32;
        let mut existing_uo_types = BTreeSet::new();
        for desc in descr.iter().chain(main_seq.unwrap_or_default()) {
            type_mask |= 1 << desc.which() as u32;
            let uo_type = s_get_user_object_type(desc)?;
            if !uo_type.is_empty() {
                existing_uo_types.insert(uo_type);
            }
        }
        const kMasterDescrMark: &[u8] = b"WithMasterDescr";
        if !existing_uo_types.contains(kMasterDescrMark) {
            for desc in master_descr.iter() {
                if Self::get_master_descr_type(desc) == eDescr_default && type_mask & (1 << desc.which() as u32) != 0 {
                    // omit master descr if contig already has one of that type;
                    // for user objects, check if the type is already there
                    let uo_type = s_get_user_object_type(desc)?;
                    if uo_type.is_empty() || existing_uo_types.contains(&uo_type) {
                        continue;
                    }
                }
                added.push(desc.clone());
            }
            if flags & fMasterDescrMark != 0 {
                added.push(CSeqdesc::e_User(CUser_object { type_: CObject_id::e_Str(kMasterDescrMark.to_vec()), ..Default::default() }));
            }
        }
        Ok(added)
    }

    fn lookup(name: &string, index: &TNameIndex) -> R<TVDBRowId> {
        let Some((index, upcase)) = index else { return Ok(0) };
        let range = if *upcase { index.find(&name.to_ascii_uppercase())? } else { index.find(name)? };
        Ok(if range.1 != 0 { range.0 } else { 0 })
    }

    /// contig row_id (SEQUENCE) for contig name or 0 if there is none
    pub fn get_contig_name_row_id(&self, name: &string) -> R<TVDBRowId> {
        let seq = self.seq(0)?;
        if seq.CONTIG_NAME_ROW_RANGE.exists() {
            seq.m_Cursor.set_param(c"CONTIG_NAME_QUERY", name)?;
            let value = seq.CONTIG_NAME_ROW_RANGE.read_if_exists(&seq.m_Cursor, 0)?;
            let row = if value.empty() { 0 } else { value.value()?.0 };
            self.put_seq(seq, 0);
            return Ok(row);
        }
        self.put_seq(seq, 0);
        Self::lookup(name, self.open_index(Some(&self.m_SeqTable), &self.m_ContigNameIndex, "contig_name_uc", "contig_name")?)
    }

    /// scaffold row_id (SCAFFOLD) for scaffold name or 0 if there is none
    pub fn get_scaffold_name_row_id(&self, name: &string) -> R<TVDBRowId> {
        Self::lookup(name, self.open_index(self.scf_table()?, &self.m_ScaffoldNameIndex, "scaffold_name_uc", "scaffold_name")?)
    }

    /// protein row_id (PROTEIN) for protein name or 0 if there is none
    pub fn get_protein_name_row_id(&self, name: &string) -> R<TVDBRowId> {
        Self::lookup(name, self.open_index(self.prot_table()?, &self.m_ProteinNameIndex, "protein_name_uc", "protein_name")?)
    }

    /// protein row_id (PROTEIN) for GB accession or 0 if there is no acc.version; -1 is the latest version
    pub fn get_prot_acc_row_id(&self, acc: &[u8], ask_version: i32) -> R<TVDBRowId> {
        let mut prot_row_id = 0;
        let Some(idx) = self.prot_idx(0)? else { return Ok(0) };
        // the older tables have other names
        let query_param_name = if idx.ROW_ID.get_name() == "ROW_ID" { c"NAME_QUERY" } else { c"ACCESSION_QUERY" };
        idx.m_Cursor.set_param(query_param_name, &acc.to_ascii_uppercase())?;
        let value = idx.NAME_ROW_RANGE.read_if_exists(&idx.m_Cursor, 0)?;
        let range = if value.empty() { (0, 0) } else { value.value()? };
        if range.0 != 0 && range.0 <= range.1 {
            let prot_rows = idx.ROW_ID(range.0)?;
            if !prot_rows.empty() {
                if ask_version > 0 {
                    let version_index = if prot_rows.size() == 1 { 0 } else { ask_version as usize - 1 };
                    if version_index < prot_rows.size() {
                        prot_row_id = prot_rows.get(version_index)?;
                        if prot_row_id != 0 {
                            // check the version
                            let Some(prot) = self.prot0(prot_row_id)? else {
                                NCBI_THROW!(CSraException, eInvalidState, "CWGSDb: no PROTEIN table for its index")
                            };
                            let actual_version = prot.ACC_VERSION(prot_row_id)?.value()? as i32;
                            self.put_prot0(prot, prot_row_id);
                            if actual_version != ask_version {
                                prot_row_id = 0;
                            }
                        }
                    }
                } else if ask_version == -1 {
                    // latest version
                    prot_row_id = prot_rows.get(prot_rows.size() - 1)?;
                }
            }
        }
        self.put_prot_idx(idx, 0);
        Ok(prot_row_id)
    }

    fn can_have_gis(&self) -> R<bool> {
        let mut can_have_gis = false;
        let cur = self.seq(0)?;
        if cur.GI.exists() {
            let gi_range = cur.GI.get_row_id_range(&cur.m_Cursor)?;
            if gi_range.1 != 0 {
                let value = cur.GI.read_if_exists(&cur.m_Cursor, gi_range.0)?;
                can_have_gis = value.size() == 1 && value.get(0)? != 0;
            }
        }
        self.put_seq(cur, 0);
        Ok(can_have_gis)
    }

    fn has_standard_feat_loc_id_type(&self) -> bool {
        // local files, replaced projects and those that aren't in GenBank may have other ids
        !self.get_wgs_path().iter().any(|c| b"\\/.:".contains(c)) && !self.is_replaced() && self.get_project_gb_state() != NCBI_gb_state_eWGSGenBankMissing
    }

    fn determine_feat_loc_id_type(&self) -> R<EFeatLocIdType> {
        if self.has_standard_feat_loc_id_type() {
            return Ok(if self.can_have_gis()? { eFeatLocIdGi } else { eFeatLocIdAccVer });
        }
        // errors are ignored
        Ok(self.x_feat_loc_id_type_of_feature().unwrap_or(eFeatLocIdGi))
    }

    /// The first feature of a contig that has some shows the type.
    fn x_feat_loc_id_type_of_feature(&self) -> R<EFeatLocIdType> {
        let Some(cur) = self.feat(0)? else { return Ok(eFeatLocIdGi) };
        let first_feat_row = || -> R<TVDBRowId> {
            let seq = self.seq(0)?;
            let row_range = seq.FEAT_ROW_START.get_row_id_range(&seq.m_Cursor)?;
            let mut feat_row_id = 1;
            for i in 0..row_range.1 {
                let row_start = seq.FEAT_ROW_START(row_range.0 + i as TVDBRowId)?;
                if !row_start.empty() {
                    feat_row_id = row_start.value()?;
                    break;
                }
            }
            self.put_seq(seq, 0);
            Ok(feat_row_id)
        };
        let feat_row_id = first_feat_row().unwrap_or(1);
        let feat: CSeq_feat = CObjectIStreamAsnBinary::new(cur.SEQ_FEAT(feat_row_id)?.data(), eFNP_Default).read()?;
        self.put_feat(cur, 0);
        Ok(match s_first_seq_id(&feat.location).and_then(|id| id.get_textseq_id()) {
            Some(id) if id.version.is_some() => eFeatLocIdAccVer,
            Some(_) => eFeatLocIdAccNoVer,
            None => eFeatLocIdGi,
        })
    }

    fn get_feat_loc_id_type(&self) -> R<EFeatLocIdType> {
        let mut loc_id_type = self.m_FeatLocIdType.load(Relaxed);
        if loc_id_type == eFeatLocIdUninitialized {
            loc_id_type = self.determine_feat_loc_id_type()?;
            self.m_FeatLocIdType.store(loc_id_type, Relaxed);
        }
        Ok(loc_id_type)
    }
}

/// The first one that `CTypeConstIterator<CSeq_id>` finds
fn s_first_seq_id(loc: &CSeq_loc) -> Option<&CSeq_id> {
    match loc {
        CSeq_loc::e_Empty(id) | CSeq_loc::e_Whole(id) => Some(id),
        CSeq_loc::e_Int(x) => Some(&x.id),
        CSeq_loc::e_Packed_int(x) => x.0.first().map(|x| &x.id),
        CSeq_loc::e_Pnt(x) => Some(&x.id),
        CSeq_loc::e_Packed_pnt(x) => Some(&x.id),
        CSeq_loc::e_Mix(x) => x.0.iter().find_map(s_first_seq_id),
        CSeq_loc::e_Equiv(x) => x.0.iter().find_map(s_first_seq_id),
        CSeq_loc::e_Bond(x) => Some(&x.a.id),
        _ => None,
    }
}

fn s_get_user_object_type(desc: &CSeqdesc) -> R<string> {
    let CSeqdesc::e_User(user) = desc else { return Ok(string::new()) };
    let CObject_id::e_Str(uo_type) = &user.type_ else { return Ok(string::new()) };
    if uo_type == b"StructuredComment"
        && let Some(field) = user.data.iter().find(|field| matches!(&field.label, CObject_id::e_Str(label) if label == b"StructuredCommentPrefix"))
    {
        let data = match &field.data {
            CUser_field_C_Data::e_Str(data) => data.clone(),
            CUser_field_C_Data::e_Int(data) => data.to_string().into(),
            _ => NCBI_THROW!(CSraException, eDataError, "CWGSDb: StructuredCommentPrefix is neither a string nor a number"),
        };
        return Ok(STR!(uo_type, "|", data));
    }
    Ok(uo_type.clone())
}

fn sx_set_version(id: &mut CSeq_id, version: i32) -> bool {
    match id.set_textseq_id() {
        Some(text_id) => {
            text_id.version = Some(version);
            true
        }
        None => false,
    }
}

/// `sx_StringToNonNegativeInt`: -1 if it isn't one
fn sx_string_to_non_negative_int(str: &[u8]) -> i32 {
    if str.is_empty() || !str.iter().all(|c| c.is_ascii_digit()) {
        return -1;
    }
    std::str::from_utf8(str).ok().and_then(|s| s.parse().ok()).unwrap_or(-1)
}

fn sx_get_string_id(str: &[u8]) -> i32 {
    let id = sx_string_to_non_negative_int(str);
    // no leading zeroes
    if id >= 0 && (str.len() == 1 || str[0] != b'0') { id } else { -1 }
}

/// `sx_SetTag`
fn sx_make_tag(str: &[u8]) -> CObject_id {
    match sx_get_string_id(str) {
        -1 => CObject_id::e_Str(str.to_vec()),
        id => CObject_id::e_Id(id),
    }
}

/// A Seq-descr, or its elements one after the other
fn sx_add_descr_bytes(descr: &mut Vec<CSeqdesc>, bytes: &[u8]) -> R<()> {
    if bytes.is_empty() {
        return Ok(());
    }
    let mut in_ = CObjectIStreamAsnBinary::new(bytes, eFNP_Default);
    if bytes[0] == kSeq_descrFirstByte {
        descr.extend(in_.read::<CSeq_descr>()?.0);
    } else {
        while !in_.end_of_data() {
            descr.push(in_.read()?);
        }
    }
    Ok(())
}

fn sx_add_annot_bytes(annot_set: &mut Vec<CSeq_annot>, bytes: &[u8]) -> R<()> {
    let mut in_ = CObjectIStreamAsnBinary::new(bytes, eFNP_Default);
    while !in_.end_of_data() {
        annot_set.push(in_.read()?);
    }
    Ok(())
}

fn sx_split_id(id: &CSeq_id) -> CID2S_Bioseq_Ids_C_E {
    match id {
        CSeq_id::e_Gi(gi) => CID2S_Bioseq_Ids_C_E::e_Gi(*gi),
        id => CID2S_Bioseq_Ids_C_E::e_Seq_id(id.clone()),
    }
}

fn sx_split_data_id(id: &CSeq_id) -> CID2S_Chunk_Data_C_Id {
    match id {
        CSeq_id::e_Gi(gi) => CID2S_Chunk_Data_C_Id::e_Gi(*gi),
        id => CID2S_Chunk_Data_C_Id::e_Seq_id(id.clone()),
    }
}

fn sx_split_interval(id: &CSeq_id, pos: TSeqPos, end: TSeqPos) -> CID2S_Seq_loc {
    match id {
        CSeq_id::e_Gi(gi) => CID2S_Seq_loc::e_Gi_interval(CID2S_Gi_Interval { gi: *gi, start: pos, length: Some(end - pos) }),
        id => CID2S_Seq_loc::e_Seq_id_interval(CID2S_Seq_id_Interval { seq_id: id.clone(), start: pos as i32, length: Some((end - pos) as i32) }),
    }
}

fn s_to_gi(gi: u64, method: &str) -> R<TGi> {
    match TGi::try_from(gi) {
        Ok(gi) => Ok(gi),
        // it is signed there
        Err(_) => NCBI_THROW!(CSraException, eDataError, STR!(method, ": GI is too big: ", (gi as i64).to_string())),
    }
}

/// `TWGSContigGapInfo`: the gaps of a contig from the current one on
#[derive(Clone, Copy, Default)]
struct TWGSContigGapInfo<'a> {
    gaps_start: &'a [i32],
    gaps_len: &'a [u32],
    gaps_props: &'a [NCBI_WGS_component_props],
    /// Empty if there is no such column
    gaps_linkage: &'a [NCBI_WGS_gap_linkage],
}

impl TWGSContigGapInfo<'_> {
    fn is_valid(&self) -> bool {
        !self.gaps_start.is_empty()
    }
    /// `operator++`
    fn next(&mut self) {
        self.gaps_start = &self.gaps_start[1..];
        self.gaps_len = &self.gaps_len[1..];
        self.gaps_props = &self.gaps_props[1..];
        self.gaps_linkage = self.gaps_linkage.get(1..).unwrap_or_default();
    }
    fn get_length(&self) -> TSeqPos {
        self.gaps_len[0]
    }
    fn get_from(&self) -> TSeqPos {
        self.gaps_start[0] as TSeqPos
    }
    fn get_to_open(&self) -> TSeqPos {
        self.get_from().wrapping_add(self.get_length())
    }
    /// prepare iteration starting with pos
    fn set_pos(&mut self, pos: TSeqPos) {
        while self.is_valid() && self.get_to_open() <= pos {
            self.next();
        }
    }
    /// check if pos is in current gap, `next` after use
    fn is_in_gap(&self, pos: TSeqPos) -> bool {
        self.is_valid() && pos >= self.get_from()
    }
    /// return intersecting length of current gap
    fn get_gap_length(&self, pos: TSeqPos, len: TSeqPos) -> TSeqPos {
        len.min(self.get_to_open().wrapping_sub(pos))
    }
    /// return intersecting length of data before current gap
    fn get_data_length(&self, pos: TSeqPos, len: TSeqPos) -> TSeqPos {
        if self.is_valid() { len.min(self.get_from().wrapping_sub(pos)) } else { len }
    }
}

/// packed 4na - two 4na bases per byte
type S4naBlock = [u8; kAmbiguityBlockSize as usize / 2];

/// The ambiguous bases: `m_AmbiguityPos` with `m_Ambiguity4na`, or `m_4naBlocks`
enum E4na {
    ePos(Vec<i32>, Vec<u8>),
    eBlocks(BTreeMap<TSeqPos, Box<S4naBlock>>),
}
use E4na::*;

/// `SAmbiguityInfo`: structure to hold and cache 4na data for ambiguous blocks of sequence
struct SAmbiguityInfo {
    m_RowId: TVDBRowId,
    m_GapStart: Vec<i32>,
    m_GapLen: Vec<u32>,
    m_GapProps: Vec<NCBI_WGS_component_props>,
    m_GapLinkage: Vec<NCBI_WGS_gap_linkage>,
    m_AmbiguityMask: Vec<u8>,
    m_Mutex: Mutex<()>,
    m_4na: OnceLock<E4na>,
}

/// `S4naReader`
struct S4naReader<'a> {
    m_4na: &'a E4na,
    m_Pos: TSeqPos,
    m_AmbiguityIndex: usize,
}

#[derive(Clone, Copy, PartialEq)]
enum EBaseType {
    eBase_2na,
    eBase_4na,
    eBase_Gap,
}
use EBaseType::*;

const kRecoverGaps: bool = true;

fn sx_is_2na(b: u8) -> bool {
    b != 0 && b & (b - 1) == 0
}

fn sx_get_4na(ptr: &[u8], offset: usize) -> u8 {
    let b = ptr[offset / 2];
    (if offset % 2 == 0 { b >> 4 } else { b }) & 0xf
}

/// `sx_Find_4na_Ambiguity`; it doesn't look beyond the block
fn sx_find_4na_ambiguity(ptr: &[u8], offset: usize, base_count: usize) -> usize {
    let end = offset + base_count;
    (offset..end.min(ptr.len() * 2)).find(|&i| !sx_is_2na(sx_get_4na(ptr, i))).unwrap_or(end)
}

/// The parts of a block that aren't in a gap
fn s_for_each_data(mut ptr: &[u8], mut pos: TSeqPos, gap_info: &mut TWGSContigGapInfo, mut func: impl FnMut(&[u8], TSeqPos) -> bool) {
    while !ptr.is_empty() {
        let count = ptr.len() as TSeqPos;
        gap_info.set_pos(pos);
        let len;
        if gap_info.is_in_gap(pos) {
            len = gap_info.get_gap_length(pos, count);
        } else {
            len = gap_info.get_data_length(pos, count);
            if !func(&ptr[..len as usize], pos) {
                return;
            }
        }
        ptr = &ptr[len as usize..];
        pos += len;
    }
}

const s_ConvertBits_2na_to_4na: [u8; 16] = [0x11, 0x12, 0x14, 0x18, 0x21, 0x22, 0x24, 0x28, 0x41, 0x42, 0x44, 0x48, 0x81, 0x82, 0x84, 0x88];

fn s_convert_2na_to_4na(src_2na: &[u8], mut base_count: usize) -> Vec<u8> {
    let first = |bits_2na: u8| s_ConvertBits_2na_to_4na[(bits_2na >> 4) as usize];
    let second = |bits_2na: u8| s_ConvertBits_2na_to_4na[(bits_2na & 0xf) as usize];
    let mut dst_4na = Vec::with_capacity(base_count.div_ceil(2));
    for &bits_2na in src_2na {
        if base_count >= 4 {
            dst_4na.extend([first(bits_2na), second(bits_2na)]);
            base_count -= 4;
        } else {
            if base_count > 0 {
                // trailing odd bases
                let bits_2na = bits_2na & (0xff00u32 >> (base_count * 2)) as u8;
                dst_4na.push(first(bits_2na) & if base_count < 2 { 0xf0 } else { 0xff });
                if base_count > 2 {
                    dst_4na.push(second(bits_2na) & 0xf0);
                }
            }
            break;
        }
    }
    dst_4na
}

fn s_set_4na(dst_4na: &mut [u8], offset: usize, amb: u8) {
    let dst = &mut dst_4na[offset / 2];
    *dst = if offset % 2 == 0 { (*dst & 0xf) | (amb << 4) } else { (*dst & 0xf0) | amb };
}

fn s_set_4na_gap(dst_4na: &mut [u8], offset: usize, mut len: usize) {
    let mut dst = offset / 2;
    if len != 0 && offset % 2 == 1 {
        dst_4na[dst] |= 0xf;
        len -= 1;
        dst += 1;
    }
    dst_4na[dst..dst + len / 2].fill(0xff);
    if len % 2 != 0 {
        dst_4na[dst + len / 2] |= 0xf0;
    }
}

fn s_copy_4na(dst_4na: &mut [u8], mut dst_offset: usize, src_4na: &[u8], mut src_offset: usize, mut base_count: usize) {
    if base_count == 0 {
        return;
    }
    // align to destination byte boundary
    if dst_offset % 2 != 0 {
        s_set_4na(dst_4na, dst_offset, sx_get_4na(src_4na, src_offset));
        dst_offset += 1;
        src_offset += 1;
        base_count -= 1;
    }
    let (dst, src) = (dst_offset / 2, src_offset / 2);
    let copy_bytes = base_count / 2;
    if src_offset % 2 == 0 {
        // aligned copy
        dst_4na[dst..dst + copy_bytes].copy_from_slice(&src_4na[src..src + copy_bytes]);
    } else {
        for i in 0..copy_bytes {
            dst_4na[dst + i] = (src_4na[src + i] << 4) | (src_4na[src + i + 1] >> 4);
        }
    }
    if base_count % 2 != 0 {
        s_set_4na(dst_4na, dst_offset + base_count - 1, sx_get_4na(src_4na, src_offset + base_count - 1));
    }
}

fn s_pack_4na(dst_packed_4na: &mut [u8], src_4na: &[u8]) {
    for (dst, src) in dst_packed_4na.iter_mut().zip(src_4na.chunks(2)) {
        *dst = (src[0] << 4).wrapping_add(src.get(1).copied().unwrap_or(0));
    }
}

fn s_set_ambiguities_pos(dst_4na: &mut [u8], pos: TSeqPos, len: TSeqPos, amb_pos: &[i32], amb_4na: &[u8]) {
    let first = amb_pos.partition_point(|&p| p < pos as i32);
    let end = (pos + len) as i32;
    for (&p, &base) in amb_pos[first..].iter().zip(&amb_4na[first..]).take_while(|(p, _)| **p < end) {
        s_set_4na(dst_4na, (p as TSeqPos - pos) as usize, base);
    }
}

fn s_set_ambiguities_blocks(dst_4na: &mut [u8], pos: TSeqPos, len: TSeqPos, blocks: &BTreeMap<TSeqPos, Box<S4naBlock>>) {
    let end = pos + len;
    for (&block_pos, block) in blocks.range(pos - pos % kAmbiguityBlockSize..end) {
        let (dst_offset, src_offset, copy_len);
        if block_pos < pos {
            dst_offset = 0;
            src_offset = pos - block_pos;
            copy_len = len.min(kAmbiguityBlockSize - src_offset);
        } else {
            dst_offset = block_pos - pos;
            src_offset = 0;
            copy_len = (end - block_pos).min(kAmbiguityBlockSize);
        }
        s_copy_4na(dst_4na, dst_offset as usize, &block[..], src_offset as usize, copy_len as usize);
    }
}

fn s_set_gaps(dst_4na: &mut [u8], mut pos: TSeqPos, mut len: TSeqPos, mut gap_info: TWGSContigGapInfo) {
    let pos0 = pos;
    gap_info.set_pos(pos);
    while len > 0 {
        let part;
        if gap_info.is_in_gap(pos) {
            part = gap_info.get_gap_length(pos, len);
            s_set_4na_gap(dst_4na, (pos - pos0) as usize, part as usize);
            gap_info.next();
        } else {
            part = gap_info.get_data_length(pos, len);
        }
        len -= part;
        pos += part;
    }
}

impl E4na {
    fn new() -> R<Self> {
        Ok(if s_use_full_4na_blocks()? { eBlocks(BTreeMap::new()) } else { ePos(vec![], vec![]) })
    }

    /// `x_AddAmbiguities`, `x_AddAmbiguousBlock`: whether there are any
    fn add(&mut self, block: &[u8], pos: TSeqPos, gap_info: &mut TWGSContigGapInfo) -> bool {
        let mut ambiguous = false;
        match self {
            ePos(amb_pos, amb_4na) => s_for_each_data(block, pos, gap_info, |data, pos| {
                for (i, &b) in data.iter().enumerate() {
                    if !sx_is_2na(b) {
                        ambiguous = true;
                        amb_pos.push((pos + i as TSeqPos) as i32);
                        amb_4na.push(b);
                    }
                }
                true
            }),
            eBlocks(blocks) => {
                s_for_each_data(block, pos, gap_info, |data, _| {
                    ambiguous = data.iter().any(|&b| !sx_is_2na(b));
                    !ambiguous
                });
                if ambiguous {
                    let dst = blocks.entry(pos).or_insert_with(|| Box::new([0; kAmbiguityBlockSize as usize / 2]));
                    s_pack_4na(&mut dst[..], block);
                }
            }
        }
        ambiguous
    }
}

impl S4naReader<'_> {
    fn get_base_type(&self) -> EBaseType {
        let base = match self.m_4na {
            ePos(amb_pos, amb_4na) => match amb_pos.get(self.m_AmbiguityIndex) {
                Some(&pos) if pos as TSeqPos == self.m_Pos => amb_4na[self.m_AmbiguityIndex],
                _ => return eBase_2na,
            },
            eBlocks(blocks) => {
                let offset = self.m_Pos % kAmbiguityBlockSize;
                match blocks.get(&(self.m_Pos - offset)) {
                    Some(block) => sx_get_4na(&block[..], offset as usize),
                    None => return eBase_2na,
                }
            }
        };
        if base == 0xf {
            eBase_Gap
        } else if sx_is_2na(base) {
            eBase_2na
        } else {
            eBase_4na
        }
    }

    fn advance(&mut self) {
        self.m_Pos += 1;
        if let ePos(amb_pos, _) = self.m_4na
            && amb_pos.get(self.m_AmbiguityIndex).is_some_and(|&pos| self.m_Pos > pos as TSeqPos)
        {
            self.m_AmbiguityIndex += 1;
        }
    }
}

impl SAmbiguityInfo {
    fn new(row_id: TVDBRowId, db: &CWGSDb_Impl, cur: &SSeqTableCursor) -> R<Self> {
        let mut info = SAmbiguityInfo {
            m_RowId: row_id,
            m_GapStart: vec![],
            m_GapLen: vec![],
            m_GapProps: vec![],
            m_GapLinkage: vec![],
            m_AmbiguityMask: vec![],
            m_Mutex: Mutex::new(()),
            m_4na: OnceLock::new(),
        };
        if cur.GAP_START.exists() {
            info.m_GapStart = cur.GAP_START(row_id)?.data().to_vec();
            if !info.m_GapStart.is_empty() {
                info.m_GapLen = cur.GAP_LEN(row_id)?.data().to_vec();
                info.m_GapProps = cur.GAP_PROPS(row_id)?.data().to_vec();
                if cur.GAP_LINKAGE.exists() {
                    info.m_GapLinkage = cur.GAP_LINKAGE(row_id)?.data().to_vec();
                }
                let count = info.m_GapStart.len();
                if info.m_GapLen.len() != count || info.m_GapProps.len() != count || !(info.m_GapLinkage.is_empty() || info.m_GapLinkage.len() == count) {
                    NCBI_THROW!(CSraException, eDataError, STR!("CWGSSeqIterator: inconsistent gap info: ", db.m_IdPrefixWithVersion, "/", row_id.to_string()));
                }
            }
        }
        let has_mask = cur.AMBIGUITY_MASK.exists();
        if has_mask {
            info.m_AmbiguityMask = cur.AMBIGUITY_MASK(row_id)?.data().to_vec();
        }
        if cur.AMBIGUITY_POS.exists() && cur.AMBIGUITY_4NA.exists() {
            let _ = info.m_4na.set(ePos(cur.AMBIGUITY_POS(row_id)?.data().to_vec(), cur.AMBIGUITY_4NA(row_id)?.data().to_vec()));
        }
        if !has_mask {
            info.x_calculate_ambiguity_mask(db)?;
        }
        Ok(info)
    }

    /// `GetUsedMemory`, for the cache
    fn get_used_memory(&self) -> usize {
        const kAllocateGap: usize = size_of::<usize>() * 2;
        let mut ret = kAllocateGap + size_of::<Self>();
        ret += 5 * kAllocateGap + self.m_GapStart.len() * 4 + self.m_GapLen.len() * 4 + self.m_GapProps.len() * 2 + self.m_GapLinkage.len() * 4 + self.m_AmbiguityMask.len();
        match self.m_4na.get() {
            Some(ePos(amb_pos, amb_4na)) => ret += 2 * kAllocateGap + amb_pos.len() * 4 + amb_4na.len(),
            Some(eBlocks(blocks)) => ret += 2 * kAllocateGap + blocks.len() * (kAllocateGap + 4 * size_of::<usize>() + size_of::<S4naBlock>()),
            None => {}
        }
        ret
    }

    fn get_gap_info(&self) -> TWGSContigGapInfo<'_> {
        TWGSContigGapInfo { gaps_start: &self.m_GapStart, gaps_len: &self.m_GapLen, gaps_props: &self.m_GapProps, gaps_linkage: &self.m_GapLinkage }
    }

    fn x_ambiguous_block(&self, block_index: TSeqPos) -> bool {
        self.m_AmbiguityMask.get(block_index as usize / 8).is_some_and(|byte| byte & (1 << (block_index % 8)) != 0)
    }

    fn x_set_ambiguous_block(&mut self, block_index: usize) {
        self.m_AmbiguityMask[block_index / 8] |= 1 << (block_index % 8);
    }

    fn x_calculate_ambiguity_mask(&mut self, db: &CWGSDb_Impl) -> R<()> {
        if let Some(ePos(amb_pos, _)) = self.m_4na.get() {
            // calculate mask from ambiguities
            let blocks: Vec<usize> = amb_pos.iter().map(|&pos| pos as usize / kAmbiguityBlockSize as usize).collect();
            if let Some(last_block_index) = blocks.last() {
                self.m_AmbiguityMask.resize(last_block_index / 8 + 1, 0);
                blocks.iter().for_each(|&block_index| self.x_set_ambiguous_block(block_index));
            }
            return Ok(());
        }
        // calculate mask from 4na data
        let cur4na = db.seq4na()?;
        let read4na = cur4na.READ(self.m_RowId)?.data();
        let block_count = read4na.len().div_ceil(kAmbiguityBlockSize as usize);
        let mut na4 = E4na::new()?;
        let mut ambiguous_blocks = vec![];
        let mut gap_info = self.get_gap_info();
        for (block_index, block) in read4na.chunks(kAmbiguityBlockSize as usize).enumerate() {
            if na4.add(block, block_index as TSeqPos * kAmbiguityBlockSize, &mut gap_info) {
                ambiguous_blocks.push(block_index);
            }
        }
        self.m_AmbiguityMask.resize(block_count.div_ceil(8), 0);
        ambiguous_blocks.iter().for_each(|&block_index| self.x_set_ambiguous_block(block_index));
        let _ = self.m_4na.set(na4);
        Ok(())
    }

    /// `x_Need4na`, `x_Calculate4na`
    fn x_need_4na(&self, db: &CWGSDb_Impl) -> R<&E4na> {
        if self.m_4na.get().is_none() {
            let _guard = s_lock(&self.m_Mutex);
            if self.m_4na.get().is_none() {
                let mut na4 = E4na::new()?;
                if self.m_AmbiguityMask.iter().any(|&bits| bits != 0) {
                    let cur4na = db.seq4na()?;
                    let read4na = cur4na.READ(self.m_RowId)?.data();
                    let mut gap_info = self.get_gap_info();
                    for block_index in (0..self.m_AmbiguityMask.len() as TSeqPos * 8).filter(|&i| self.x_ambiguous_block(i)) {
                        let block_pos = block_index as usize * kAmbiguityBlockSize as usize;
                        let block = &read4na[block_pos.min(read4na.len())..(block_pos + kAmbiguityBlockSize as usize).min(read4na.len())];
                        na4.add(block, block_pos as TSeqPos, &mut gap_info);
                    }
                }
                let _ = self.m_4na.set(na4);
            }
        }
        Ok(self.m_4na.get().expect("4na data"))
    }

    fn get_4na_reader(&self, pos: TSeqPos, db: &CWGSDb_Impl) -> R<S4naReader<'_>> {
        let m_4na = self.x_need_4na(db)?;
        let m_AmbiguityIndex = if let ePos(amb_pos, _) = m_4na { amb_pos.partition_point(|&p| p < pos as i32) } else { 0 };
        Ok(S4naReader { m_4na, m_Pos: pos, m_AmbiguityIndex })
    }

    fn get_2na_length_exact(&self, pos: TSeqPos, len: TSeqPos, db: &CWGSDb_Impl) -> R<TSeqPos> {
        let end = pos + len;
        Ok(match self.x_need_4na(db)? {
            ePos(amb_pos, _) => match amb_pos.get(amb_pos.partition_point(|&p| p < pos as i32)) {
                Some(&p) if (p as TSeqPos) < end => p as TSeqPos - pos,
                _ => len,
            },
            eBlocks(blocks) => {
                for (&block_pos, block) in blocks.range(pos - pos % kAmbiguityBlockSize..end) {
                    let in_block_pos = pos.saturating_sub(block_pos) as usize;
                    let in_block_len = kAmbiguityBlockSize.min(end - block_pos) as usize;
                    let amb_pos = sx_find_4na_ambiguity(&block[..], in_block_pos, in_block_len);
                    if amb_pos < in_block_pos + in_block_len {
                        return Ok(block_pos + amb_pos as TSeqPos - pos);
                    }
                }
                len
            }
        })
    }

    /// The length up to where 2na data or a gap begins that is long enough
    fn get_4na_length_exact(&self, pos: TSeqPos, len: TSeqPos, stop_2na_len: TSeqPos, stop_gap_len: TSeqPos, db: &CWGSDb_Impl) -> R<TSeqPos> {
        if len < stop_2na_len {
            return Ok(len);
        }
        let mut reader = self.get_4na_reader(pos, db)?;
        let (mut rem_len, mut len2na, mut gap_len) = (len, 0, 0);
        while rem_len != 0 {
            let base_type = reader.get_base_type();
            if base_type == eBase_2na {
                // 1 more 2na is enough
                if len2na == stop_2na_len - 1 {
                    return Ok(len - (rem_len + len2na));
                }
                len2na += 1;
                if kRecoverGaps {
                    gap_len = 0;
                }
            } else {
                if kRecoverGaps && base_type == eBase_Gap {
                    // 1 more gap is enough
                    if gap_len == stop_gap_len - 1 {
                        return Ok(len - (rem_len + gap_len));
                    }
                    gap_len += 1;
                }
                len2na = 0;
            }
            rem_len -= 1;
            reader.advance();
        }
        Ok(len)
    }

    fn get_gap_length_exact(&self, pos: TSeqPos, len: TSeqPos, db: &CWGSDb_Impl) -> R<TSeqPos> {
        let mut reader = self.get_4na_reader(pos, db)?;
        for i in 0..len {
            if reader.get_base_type() != eBase_Gap {
                return Ok(i);
            }
            reader.advance();
        }
        Ok(len)
    }

    fn x_get_2na(&self, pos: TSeqPos, len: TSeqPos, cur: &SSeqTableCursor) -> R<Vec<u8>> {
        let mut data = vec![0; len.div_ceil(4) as usize];
        cur.m_Cursor.read_elements(self.m_RowId, &cur.READ, 2, pos, len, &mut data)?;
        Ok(data)
    }

    fn get_2na(&self, pos: TSeqPos, len: TSeqPos, cur: &SSeqTableCursor) -> R<CSeq_data> {
        Ok(CSeq_data::e_Ncbi2na(CNCBI2na(self.x_get_2na(pos, len, cur)?)))
    }

    fn get_4na(&self, pos: TSeqPos, len: TSeqPos, db: &CWGSDb_Impl, cur: &SSeqTableCursor) -> R<CSeq_data> {
        let na4 = self.x_need_4na(db)?;
        let mut data = s_convert_2na_to_4na(&self.x_get_2na(pos, len, cur)?, len as usize);
        match na4 {
            ePos(amb_pos, amb_4na) => s_set_ambiguities_pos(&mut data, pos, len, amb_pos, amb_4na),
            eBlocks(blocks) => s_set_ambiguities_blocks(&mut data, pos, len, blocks),
        }
        s_set_gaps(&mut data, pos, len, self.get_gap_info());
        Ok(CSeq_data::e_Ncbi4na(CNCBI4na(data)))
    }

    /// The length of the blocks that are ambiguous, or not
    fn x_get_length_block(&self, mut pos: TSeqPos, len: TSeqPos, ambiguous: bool) -> TSeqPos {
        let pos0 = pos;
        let end = pos + len;
        while pos != end {
            let block_index = pos / kAmbiguityBlockSize;
            if self.x_ambiguous_block(block_index) != ambiguous {
                break;
            }
            pos = end.min((block_index + 1) * kAmbiguityBlockSize);
        }
        pos - pos0
    }

    fn get_2na_length_block(&self, pos: TSeqPos, len: TSeqPos) -> TSeqPos {
        self.x_get_length_block(pos, len, false)
    }

    fn get_4na_length_block(&self, pos: TSeqPos, len: TSeqPos) -> TSeqPos {
        self.x_get_length_block(pos, len, true)
    }
}

type TGlobalAmbiguityCache = limited_resource_map<(string, TVDBRowId), Arc<SAmbiguityInfo>>;

fn s_global_ambiguity_cache() -> R<&'static Mutex<TGlobalAmbiguityCache>> {
    static s_GlobalAmbiguityCache: OnceLock<Mutex<TGlobalAmbiguityCache>> = OnceLock::new();
    match s_GlobalAmbiguityCache.get() {
        Some(cache) => Ok(cache),
        None => {
            let size = s_get_ambiguity_cache_size()?;
            Ok(s_GlobalAmbiguityCache.get_or_init(|| Mutex::new(limited_resource_map::new(size))))
        }
    }
}

impl CWGSDb_Impl {
    fn get_ambiguity_info(&self, row: TVDBRowId) -> R<Option<Arc<SAmbiguityInfo>>> {
        Ok(s_lock(s_global_ambiguity_cache()?).get(&(self.m_WGSPath.clone(), row)))
    }

    fn put_ambiguity_info(&self, info: &Arc<SAmbiguityInfo>) {
        if let Ok(cache) = s_global_ambiguity_cache() {
            s_lock(cache).put(&(self.m_WGSPath.clone(), info.m_RowId), info.clone(), info.get_used_memory());
        }
    }
}

/// What the contigs, scaffolds and proteins have for `SWGSCreateInfo`
trait TWGSIterator {
    fn get_id(&self, flags: TFlags) -> R<CSeq_id>;
}

/// `SWGSCreateInfo`: an entry or a chunk that is made.
///
/// In the original the entry, its main sequence and the skeleton are shared. Here the main sequence is always in the entry, and
/// the entry is put into the split info at the end.
struct SWGSCreateInfo {
    db: CWGSDb,
    flags: TFlags,
    split_prod: bool,
    split_data: bool,
    split_feat: bool,
    split_qual: bool,
    main_id: CSeq_id,
    feat_id: CSeq_id,
    entry: CSeq_entry,
    split_chunks: Vec<CID2S_Chunk_Info>,
    split_version: TSplitVersion,
    chunk: CID2S_Chunk,
}

impl SWGSCreateInfo {
    fn new(db: &CWGSDb, flags: TFlags) -> Self {
        SWGSCreateInfo {
            db: db.clone(),
            flags,
            split_prod: false,
            split_data: false,
            split_feat: false,
            split_qual: false,
            main_id: CSeq_id::e_not_set,
            feat_id: CSeq_id::e_not_set,
            entry: CSeq_entry::e_not_set,
            split_chunks: vec![],
            split_version: kAssignedDefaultSplitVersion,
            chunk: CID2S_Chunk::default(),
        }
    }

    fn from_split_version(db: &CWGSDb, split_version: TSplitVersion) -> R<Self> {
        if split_version != kDefaultSplitVersion && split_version != kAssignedDefaultSplitVersion {
            NCBI_THROW!(CSraException, eInvalidArg, STR!("SWGSCreateInfo::SetSplitVersion(", split_version.to_string(), "): unknown split version"));
        }
        Ok(Self::new(db, fDefaultFlags))
    }

    fn x_set_id(&mut self, it: &impl TWGSIterator) -> R<()> {
        self.main_id = it.get_id(self.flags)?;
        self.feat_id = self.main_id.clone();
        if self.feat_id.is_gi() && self.db.get_feat_loc_id_type()? != eFeatLocIdGi {
            self.feat_id = it.get_id(self.flags & !fIds_gi)?;
        }
        Ok(())
    }

    fn main_seq(&mut self) -> &mut CBioseq {
        let seq = match &mut self.entry {
            CSeq_entry::e_Set(set) => &mut set.seq_set[0],
            entry => entry,
        };
        match seq {
            CSeq_entry::e_Seq(seq) => seq,
            _ => unreachable!("the main sequence was made"),
        }
    }

    /// `x_GetProtSet`: the entry becomes a set
    fn x_get_prot_set(&mut self) -> &mut CBioseq_set {
        if !matches!(self.entry, CSeq_entry::e_Set(_)) {
            let main_entry = std::mem::take(&mut self.entry);
            self.entry = CSeq_entry::e_Set(CBioseq_set {
                class: Some(CBioseq_set::eClass_nuc_prot),
                id: (self.split_feat || self.split_prod).then_some(CObject_id::e_Id(kMainEntryId)),
                seq_set: vec![main_entry],
                ..Default::default()
            });
        }
        match &mut self.entry {
            CSeq_entry::e_Set(set) => set,
            _ => unreachable!("it was made a set"),
        }
    }

    /// `entry->SetDescr()`
    fn x_set_descr(&mut self) -> &mut Vec<CSeqdesc> {
        let descr = match &mut self.entry {
            CSeq_entry::e_Set(set) => &mut set.descr,
            CSeq_entry::e_Seq(seq) => &mut seq.descr,
            _ => unreachable!("the main sequence was made"),
        };
        &mut descr.get_or_insert_default().0
    }

    fn x_add_features_direct(&mut self, range: TVDBRowIdRange, product_row_ids: &mut Vec<TVDBRowId>) -> R<()> {
        let (mut main_features, mut product_features) = (vec![], vec![]);
        let mut feat_it = CWGSFeatureIterator::new_range(&self.db, range)?;
        while feat_it.is_valid() {
            let product_row_id = feat_it.get_product_row_id()?;
            if product_row_id != 0 {
                product_row_ids.push(product_row_id);
                product_features.push(feat_it.get_seq_feat()?);
            } else {
                main_features.push(feat_it.get_seq_feat()?);
            }
            feat_it.next();
        }
        if !product_features.is_empty() {
            self.x_get_prot_set().annot.get_or_insert_default().push(s_ftable(product_features));
        }
        if !main_features.is_empty() {
            self.main_seq().annot.get_or_insert_default().push(s_ftable(main_features));
        }
        Ok(())
    }

    fn x_add_features_split(&mut self, range: TVDBRowIdRange, product_row_ids: &mut Vec<TVDBRowId>) -> R<()> {
        let mut chunk_index = 0;
        let mut c = SWGSFeatChunkInfo { main_id: self.main_id.clone(), feat_id: self.feat_id.clone(), feat_count: 0, features: Default::default() };
        let mut product_index = 0;
        let mut prot_it = CWGSProteinIterator::new(&self.db)?;
        let mut feat_it = CWGSFeatureIterator::new_range(&self.db, range)?;
        while feat_it.is_valid() {
            let product_row_id = feat_it.get_product_row_id()?;
            if product_row_id != 0 {
                product_row_ids.push(product_row_id);
            }
            c.add_feature(product_row_id != 0, feat_it.get_feat_type()?, feat_it.get_loc_range()?);
            if c.feat_count == kFeatPerChunk {
                self.split_chunks.push(c.create_chunk_info(chunk_index, &mut prot_it, &product_row_ids[product_index..])?);
                chunk_index += 1;
                product_index = product_row_ids.len();
            }
            feat_it.next();
        }
        if c.feat_count != 0 {
            self.split_chunks.push(c.create_chunk_info(chunk_index, &mut prot_it, &product_row_ids[product_index..])?);
        }
        if !product_row_ids.is_empty() {
            self.x_get_prot_set();
        }
        Ok(())
    }

    /// `x_AddFeatures(range, product_row_ids)`
    fn x_add_features_and_products(&mut self, range: TVDBRowIdRange, product_row_ids: &mut Vec<TVDBRowId>) -> R<()> {
        if self.split_feat { self.x_add_features_split(range, product_row_ids) } else { self.x_add_features_direct(range, product_row_ids) }
    }

    /// `x_AddProducts`: the sequences of the products
    fn x_make_products(&self, product_row_ids: &[TVDBRowId]) -> R<Vec<CBioseq>> {
        let mut products = vec![];
        let mut prot_it = CWGSProteinIterator::new(&self.db)?;
        for &it in product_row_ids {
            if !prot_it.select_row(it).is_valid() {
                err_post_x(WGSReader, 11, eDiag_Error, &STR!("CWGSDb::x_AddProducts: invalid protein row id: ", it.to_string()));
                continue;
            }
            // master descriptors are on the top level
            let mut info = SWGSCreateInfo::new(&self.db, fDefaultFlags & !fMasterDescr);
            products.push(prot_it.x_create_bioseq(&mut info)?);
        }
        Ok(products)
    }

    fn x_create_prot_set(&mut self, range: TVDBRowIdRange) -> R<()> {
        let mut product_row_ids = vec![];
        self.x_add_features_and_products(range, &mut product_row_ids)?;
        if product_row_ids.is_empty() {
            return Ok(());
        }
        if !self.split_prod {
            let products = self.x_make_products(&product_row_ids)?;
            self.x_get_prot_set().seq_set.extend(products.into_iter().map(CSeq_entry::e_Seq));
            return Ok(());
        }
        self.x_get_prot_set().id = Some(CObject_id::e_Id(kMainEntryId));
        let mut prot_it = CWGSProteinIterator::new(&self.db)?;
        for (chunk_index, rows) in product_row_ids.chunks(kProdPerChunk).enumerate() {
            let mut ids = vec![];
            for &it in rows {
                if !prot_it.select_row(it).is_valid() {
                    err_post_x(WGSReader, 12, eDiag_Error, &STR!("CWGSDb::x_CreateProtSet: invalid protein row id: ", it.to_string()));
                    continue;
                }
                ids.extend(prot_it.get_ids(self.flags)?.iter().map(sx_split_id));
            }
            self.split_chunks.push(CID2S_Chunk_Info {
                id: CID2S_Chunk_Id(chunk_index as i32 * kChunkIdStep + eChunk_prod),
                content: vec![
                    CID2S_Chunk_Content::e_Feat_ids(vec![]),
                    CID2S_Chunk_Content::e_Bioseq_place(vec![CID2S_Bioseq_place_Info { bioseq_set: kMainEntryId, seq_ids: CID2S_Bioseq_Ids(ids) }]),
                ],
            });
        }
        Ok(())
    }

    /// `sx_AddMasterDescr`
    fn x_add_master_descr(&mut self, flags: TFlags) -> R<()> {
        if self.db.get_master_descr().is_none() {
            return Ok(());
        }
        let main_descr = self.main_seq().descr.clone();
        let db = self.db.clone();
        let descr = self.x_set_descr();
        let added = db.add_master_descr(descr, main_descr.as_ref().map(|x| &x.0[..]), flags)?;
        descr.extend(added);
        Ok(())
    }
}

fn s_ftable(features: Vec<CSeq_feat>) -> CSeq_annot {
    CSeq_annot { data: CSeq_annot_C_Data::e_Ftable(features), ..Default::default() }
}

/// `CSeqFeatData::e_MaxChoice`
const kMaxFeatType: usize = CSeqFeatData_E_Choice::e_Variation as usize + 1;

/// `SFeatureSet`
#[derive(Default)]
struct SFeatureSet {
    loc_ranges: Vec<COpenRange<TSeqPos>>,
    feat_types: [bool; kMaxFeatType],
}

impl SFeatureSet {
    fn expand_range(dst: &mut COpenRange<TSeqPos>, src: COpenRange<TSeqPos>) -> bool {
        const kMaxGap: TSeqPos = 100000;
        if src.get_from() >= dst.get_from() {
            if src.get_from() > dst.get_to_open().wrapping_add(kMaxGap) {
                return false;
            }
        } else {
            if src.get_to_open().wrapping_add(kMaxGap) < dst.get_from() {
                return false;
            }
            dst.set_from(src.get_from());
        }
        if src.get_to_open() > dst.get_to_open() {
            dst.set_to_open(src.get_to_open());
        }
        true
    }

    fn add_feature(&mut self, type_: NCBI_WGS_feattype, range: COpenRange<TSeqPos>) {
        let type_ = type_ as usize;
        self.feat_types[if type_ >= kMaxFeatType { 0 } else { type_ }] = true;
        if !self.loc_ranges.last_mut().is_some_and(|last| Self::expand_range(last, range)) {
            self.loc_ranges.push(range);
        }
    }

    fn has_features(&self) -> bool {
        self.feat_types.contains(&true)
    }

    /// `AddContent`: the types and the location
    fn get_content(&self, feat_id: &CSeq_id) -> (Vec<CID2S_Feat_type_Info>, CID2S_Seq_loc) {
        let feat = self.feat_types.iter().enumerate().filter(|(_, set)| **set).map(|(type_, _)| CID2S_Feat_type_Info { type_: type_ as i32, subtypes: None });
        let ints = self.loc_ranges.iter().map(|r| CID2S_Interval { start: r.get_from(), length: Some(r.get_length()) });
        (feat.collect(), CID2S_Seq_loc::e_Seq_id_ints(CID2S_Seq_id_Ints { seq_id: feat_id.clone(), ints: ints.collect() }))
    }
}

/// `SWGSFeatChunkInfo`
struct SWGSFeatChunkInfo {
    main_id: CSeq_id,
    feat_id: CSeq_id,
    feat_count: usize,
    /// w/o and w/ product
    features: [SFeatureSet; 2],
}

fn s_add_gi_range(loc_set: &mut Vec<CID2S_Seq_loc>, gi_range_start: TGi, gi_range_stop: TGi) {
    if gi_range_stop == gi_range_start {
        return;
    }
    loc_set.push(if gi_range_stop == gi_range_start + 1 {
        CID2S_Seq_loc::e_Whole_gi(gi_range_start)
    } else {
        CID2S_Seq_loc::e_Whole_gi_range(CID2S_Gi_Range { start: gi_range_start, count: Some((gi_range_stop - gi_range_start) as i32) })
    });
}

impl SWGSFeatChunkInfo {
    fn add_feature(&mut self, with_product: bool, type_: NCBI_WGS_feattype, range: COpenRange<TSeqPos>) {
        self.features[with_product as usize].add_feature(type_, range);
        self.feat_count += 1;
    }

    fn create_chunk_info(&mut self, index: i32, prot_it: &mut CWGSProteinIterator, product_row_ids: &[TVDBRowId]) -> R<CID2S_Chunk_Info> {
        let mut content = vec![];
        if self.features[0].has_features() {
            content.push(CID2S_Chunk_Content::e_Seq_annot_place(CID2S_Seq_annot_place_Info {
                bioseqs: Some(CID2S_Bioseq_Ids(vec![sx_split_id(&self.main_id)])),
                ..Default::default()
            }));
            let (feat, loc) = self.features[0].get_content(&self.feat_id);
            content.push(CID2S_Chunk_Content::e_Seq_annot(CID2S_Seq_annot_Info { feat: Some(feat), seq_loc: Some(loc), ..Default::default() }));
        }
        if self.features[1].has_features() {
            content.push(CID2S_Chunk_Content::e_Seq_annot_place(CID2S_Seq_annot_place_Info {
                bioseq_sets: Some(CID2S_Bioseq_set_Ids(vec![kMainEntryId])),
                ..Default::default()
            }));
            let (feat, loc) = self.features[1].get_content(&self.feat_id);
            // add product locations
            let mut loc_set = vec![loc];
            let mut feat_loc_id_type = eFeatLocIdUninitialized;
            let (mut gi_range_start, mut gi_range_stop) = (ZERO_GI, ZERO_GI);
            for &it in product_row_ids {
                if !prot_it.select_row(it).is_valid() {
                    err_post_x(WGSReader, 11, eDiag_Error, &STR!("CWGSDb::x_AddProducts: invalid protein row id: ", it.to_string()));
                    continue;
                }
                let gi = prot_it.get_gi()?;
                if gi != ZERO_GI {
                    if feat_loc_id_type == eFeatLocIdUninitialized {
                        feat_loc_id_type = prot_it.get_db().get_feat_loc_id_type()?;
                    }
                    if feat_loc_id_type == eFeatLocIdGi {
                        // continue GI range
                        if gi != gi_range_stop {
                            s_add_gi_range(&mut loc_set, gi_range_start, gi_range_stop);
                            gi_range_start = gi;
                        }
                        gi_range_stop = gi + 1;
                        continue;
                    }
                }
                // the range stays, and is added again for the next one
                s_add_gi_range(&mut loc_set, gi_range_start, gi_range_stop);
                loc_set.push(CID2S_Seq_loc::e_Whole_seq_id(prot_it.get_id(fIds_acc | fIds_gnl)?));
            }
            s_add_gi_range(&mut loc_set, gi_range_start, gi_range_stop);
            content.push(CID2S_Chunk_Content::e_Seq_annot(CID2S_Seq_annot_Info { feat: Some(feat), seq_loc: Some(CID2S_Seq_loc::e_Loc_set(loc_set)), ..Default::default() }));
        }
        content.push(CID2S_Chunk_Content::e_Feat_ids(vec![]));
        self.feat_count = 0;
        self.features = Default::default();
        Ok(CID2S_Chunk_Info { id: CID2S_Chunk_Id(index * kChunkIdStep + eChunk_feat), content })
    }
}

/// `CWGSSeqIterator::EIncludeFlags`
pub type TIncludeFlags = i32;
pub const fIncludeAll: TIncludeFlags = 0xff;
/// do not take into account project GB state
const fExcludeProjectGBState: TIncludeFlags = 1 << 8;

/// `SAmbiguityAccess`: goes back into the cache in the end
struct SAmbiguityAccess<'a> {
    m_Db: &'a CWGSDb_Impl,
    m_Seq: &'a SSeqTableCursor,
    m_AmbiguityInfo: Arc<SAmbiguityInfo>,
}

impl std::ops::Deref for SAmbiguityAccess<'_> {
    type Target = SAmbiguityInfo;
    fn deref(&self) -> &SAmbiguityInfo {
        &self.m_AmbiguityInfo
    }
}

impl Drop for SAmbiguityAccess<'_> {
    fn drop(&mut self) {
        self.m_Db.put_ambiguity_info(&self.m_AmbiguityInfo);
    }
}

/// `CWGSSeqIterator`: the contigs. This one selects one row.
pub struct CWGSSeqIterator {
    m_Db: CWGSDb,
    m_Cur0: Option<SSeq0TableCursor>,
    m_Cur: Option<SSeqTableCursor>,
    m_CurrId: TVDBRowId,
    m_FirstGoodId: TVDBRowId,
    m_FirstBadId: TVDBRowId,
    /// `SVersionSelector::m_Offset`: 0 is the latest version
    m_AccVersion: i32,
    m_IncludeFlags: TIncludeFlags,
    m_ClipByQuality: bool,
    m_AmbiguityInfo: RefCell<Option<Arc<SAmbiguityInfo>>>,
}

/// `SSegment`
struct SSegment {
    range: COpenRange<TSeqPos>,
    is_gap: bool,
    literal: Option<CSeq_literal>,
}
type TSegments = Vec<SSegment>;

/// `EInstSegmentFlags`; `fInst_Minimal` isn't used
type TInstSegmentFlags = i32;
/// generate Seq-data in data segments
const fInst_MakeData: TInstSegmentFlags = 1 << 0;
/// generate gap segments
const fInst_MakeGaps: TInstSegmentFlags = 1 << 1;
/// split data by chunk boundaries
const fInst_Split: TInstSegmentFlags = 1 << 2;

const kMin2naSize: TSeqPos = kAmbiguityBlockSize;
/// 64Ki bases or 32KiB
const kChunk4naSize: TSeqPos = 1 << 16;
/// 128Ki bases or 32KiB
const kChunk2naSize: TSeqPos = 1 << 17;
const kSplit4naSize: TSeqPos = kChunk4naSize + kChunk4naSize / 4;
const kSplit2naSize: TSeqPos = kChunk2naSize;

fn s_get_tax_id(value: &CVDBValueFor<u32>) -> R<TTaxId> {
    Ok(if value.empty() { 0 } else { value.get(0)? as TTaxId })
}

/// The rows of the features from the columns with the first and the last one
fn s_get_loc_feat_row_id_range(start: &CVDBColumn<TVDBRowId>, end: &CVDBColumn<TVDBRowId>, cursor: &CVDBCursor, row: TVDBRowId, class: &str) -> R<TVDBRowIdRange> {
    if !start.exists() {
        return Ok((0, 0));
    }
    let start_val = start.read(cursor, row)?;
    if start_val.empty() {
        return Ok((0, 0));
    }
    let start = start_val.value()?;
    let end = end.read(cursor, row)?.value()?;
    if end < start {
        let msg = STR!(class, "::GetLocFeatRowIdRange: feature row range is invalid: ", start.to_string(), ",", end.to_string());
        NCBI_THROW!(CSraException, eDataError, msg);
    }
    Ok((start, (end - start + 1) as TVDBRowCount))
}

/// `GetGBState(type)`, with `raw` for the state of the row
fn s_get_gb_state(db: &CWGSDb_Impl, type_: EGBStateType, raw: impl FnOnce() -> R<NCBI_gb_state>) -> R<NCBI_gb_state> {
    let state = if type_ & eGBStateRaw != 0 { raw()? } else { 0 };
    Ok(if state == 0 && type_ & eGBStateProject != 0 { db.get_project_gb_state() } else { state })
}

fn sx_make_gap_literal(len: TSeqPos, props: NCBI_WGS_component_props, gap_linkage: NCBI_WGS_gap_linkage) -> CSeq_literal {
    const kLenTypeMask: i32 = -NCBI_WGS_gap_known | -NCBI_WGS_gap_unknown;
    const kGapTypeMask: i32 = -NCBI_WGS_gap_scaffold
        | -NCBI_WGS_gap_contig
        | -NCBI_WGS_gap_centromere
        | -NCBI_WGS_gap_short_arm
        | -NCBI_WGS_gap_heterochromatin
        | -NCBI_WGS_gap_telomere
        | -NCBI_WGS_gap_repeat
        | -NCBI_WGS_gap_unknown_type;
    let props = props as i32;
    let len_type = -(-props & kLenTypeMask);
    let gap_type = -(-props & kGapTypeMask);
    let mut literal = CSeq_literal { length: len, ..Default::default() };
    if len_type == NCBI_WGS_gap_unknown {
        literal.fuzz = Some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_unk));
    }
    if gap_type != 0 || gap_linkage != 0 {
        let mut gap = CSeq_gap {
            type_: match gap_type {
                NCBI_WGS_gap_scaffold => CSeq_gap::eType_scaffold,
                NCBI_WGS_gap_contig => CSeq_gap::eType_contig,
                NCBI_WGS_gap_centromere => CSeq_gap::eType_centromere,
                NCBI_WGS_gap_short_arm => CSeq_gap::eType_short_arm,
                NCBI_WGS_gap_heterochromatin => CSeq_gap::eType_heterochromatin,
                NCBI_WGS_gap_telomere => CSeq_gap::eType_telomere,
                NCBI_WGS_gap_repeat => CSeq_gap::eType_repeat,
                // 0, NCBI_WGS_gap_unknown_type; there are no others
                _ => CSeq_gap::eType_unknown,
            },
            ..Default::default()
        };
        // linkage-evidence bits should be in order of ASN.1 specification
        if gap_linkage & NCBI_WGS_gap_linkage_linked != 0 {
            gap.linkage = Some(CSeq_gap::eLinkage_linked);
        }
        let mut type_ = CLinkage_evidence::eType_paired_ends;
        let mut bit = NCBI_WGS_gap_linkage_evidence_paired_ends;
        while bit > 0 && bit <= gap_linkage {
            if gap_linkage & bit != 0 {
                gap.linkage_evidence.get_or_insert_default().push(CLinkage_evidence { type_ });
            }
            bit <<= 1;
            type_ += 1;
        }
        literal.seq_data = Some(CSeq_data::e_Gap(gap));
    }
    literal
}

macro_rules! CHECK_VALID {
    ($self:ident, $class:literal, $method:literal) => {
        if !$self.is_valid() {
            NCBI_THROW!(CSraException, eInvalidState, concat!($class, "::", $method, "(): Invalid iterator state"));
        }
    };
}

impl TWGSIterator for CWGSSeqIterator {
    fn get_id(&self, flags: TFlags) -> R<CSeq_id> {
        if flags & fIds_gi != 0
            && let Some(id) = self.get_gi_seq_id()?
        {
            return Ok(id);
        }
        if flags & fIds_acc != 0
            && let Some(id) = self.get_acc_seq_id()?
        {
            return Ok(id);
        }
        if flags & fIds_gnl != 0
            && let Some(id) = self.get_general_or_patent_seq_id()?
        {
            return Ok(id);
        }
        let place = STR!(self.m_Db.m_IdPrefixWithVersion, "/", self.m_CurrId.to_string());
        NCBI_THROW!(CSraException, eDataError, STR!("CWGSSeqIterator::GetId(", flags.to_string(), "): no valid id found: ", place))
    }
}

impl Drop for CWGSSeqIterator {
    fn drop(&mut self) {
        if let Some(cur) = self.m_Cur0.take() {
            self.m_Db.put_seq0(cur, self.m_CurrId);
        }
        if let Some(cur) = self.m_Cur.take() {
            self.m_Db.put_seq(cur, self.m_CurrId);
        }
    }
}

impl CWGSSeqIterator {
    pub fn new_row(wgs_db: &CWGSDb, row: TVDBRowId, include_flags: TIncludeFlags) -> R<Self> {
        let cur0 = wgs_db.seq0(row)?;
        let cur = wgs_db.seq(row)?;
        let range = cur.CONTIG_NAME.get_row_id_range(&cur.m_Cursor)?;
        let mut it = CWGSSeqIterator {
            m_Db: wgs_db.clone(),
            m_Cur0: Some(cur0),
            m_Cur: Some(cur),
            m_CurrId: range.0,
            m_FirstGoodId: range.0,
            m_FirstBadId: range.0 + range.1 as TVDBRowId,
            m_AccVersion: 0,
            m_IncludeFlags: include_flags,
            m_ClipByQuality: s_get_clip_by_quality()?,
            m_AmbiguityInfo: RefCell::new(None),
        };
        it.x_select_row(row)?;
        Ok(it)
    }

    fn x_select_row(&mut self, row: TVDBRowId) -> R<()> {
        self.m_AccVersion = 0;
        self.m_CurrId = if row < self.m_FirstGoodId { self.m_FirstBadId } else { row };
        if self.is_valid() && self.x_excluded()? {
            self.m_CurrId = self.m_FirstBadId;
        }
        Ok(())
    }

    /// `operator bool`
    pub fn is_valid(&self) -> bool {
        self.m_CurrId < self.m_FirstBadId
    }

    fn cur0(&self) -> &SSeq0TableCursor {
        self.m_Cur0.as_ref().expect("a cursor")
    }
    fn cur(&self) -> &SSeqTableCursor {
        self.m_Cur.as_ref().expect("a cursor")
    }

    fn x_excluded(&self) -> R<bool> {
        let state = self.get_gb_state()?;
        // VDB record may be missing in GenBank
        Ok(state == NCBI_gb_state_eWGSGenBankMissing || self.m_IncludeFlags & 1i32.checked_shl(state).unwrap_or(0) == 0)
    }

    pub fn has_gi(&self) -> R<bool> {
        Ok(self.cur().GI.exists() && self.get_gi()? != ZERO_GI)
    }

    pub fn get_gi(&self) -> R<TGi> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetGi");
        if !self.cur().GI.exists() || self.m_AccVersion != 0 {
            // GI is of the latest version only
            return Ok(ZERO_GI);
        }
        let gi = self.cur().GI(self.m_CurrId)?;
        if gi.empty() { Ok(ZERO_GI) } else { s_to_gi(gi.value()?, "CWGSSeqIterator::GetGi()") }
    }

    fn get_accession(&self) -> R<&[u8]> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetAccession");
        Ok(self.cur().ACCESSION(self.m_CurrId)?.data())
    }

    pub fn get_latest_acc_version(&self) -> R<i32> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetLatestAccVersion");
        Ok(self.cur().ACC_VERSION(self.m_CurrId)?.value()? as i32)
    }

    fn get_acc_version_count(&self) -> R<i32> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetAccVersionCount");
        Ok(self.cur().TRIM_START(self.m_CurrId)?.size() as i32)
    }

    fn get_acc_version(&self) -> R<i32> {
        Ok(self.get_latest_acc_version()?.wrapping_add(self.m_AccVersion))
    }

    pub fn has_acc_version(&self, version: i32) -> R<bool> {
        if version == -1 {
            // latest version is always present
            return Ok(true);
        }
        let latest_version = self.get_latest_acc_version()?;
        Ok(version <= latest_version && version > latest_version.wrapping_sub(self.get_acc_version_count()?))
    }

    pub fn select_acc_version(&mut self, version: i32) -> R<()> {
        // `x_GetAccVersionSelector`
        self.m_AccVersion = 0;
        if version != -1 {
            let latest_version = self.get_latest_acc_version()?;
            let oldest_version = latest_version.wrapping_sub(self.get_acc_version_count()?).wrapping_add(1);
            if version > latest_version || version < oldest_version {
                let place = STR!(self.m_Db.m_IdPrefixWithVersion, "/", self.m_CurrId.to_string());
                let versions = STR!(" version ", version.to_string(), " is out of VDB version range: ", oldest_version.to_string(), "-", latest_version.to_string());
                NCBI_THROW!(CSraException, eDataError, STR!("CWGSSeqIterator: ", place, versions));
            }
            self.m_AccVersion = version - latest_version;
        }
        Ok(())
    }

    pub fn get_acc_seq_id(&self) -> R<Option<CSeq_id>> {
        self.m_Db.get_acc_seq_id(self.get_accession()?, self.get_acc_version()?)
    }

    fn get_gi_seq_id(&self) -> R<Option<CSeq_id>> {
        let gi = self.get_gi()?;
        Ok((gi != ZERO_GI).then_some(CSeq_id::e_Gi(gi)))
    }

    fn get_general_or_patent_seq_id(&self) -> R<Option<CSeq_id>> {
        let cur0 = self.cur0();
        self.m_Db.get_general_or_patent_seq_id(self.get_contig_name()?, &cur0.SEQID_GNL_PREFIX, &cur0.m_Cursor, fGnlId_Default)
    }

    fn get_contig_name(&self) -> R<&[u8]> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetContigName");
        Ok(self.cur().CONTIG_NAME(self.m_CurrId)?.data())
    }

    pub fn has_tax_id(&self) -> bool {
        self.m_Db.has_common_tax_id() || self.cur0().TAXID.exists()
    }

    pub fn get_tax_id(&self) -> R<TTaxId> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetTaxId");
        if self.m_Db.has_common_tax_id() {
            return Ok(self.m_Db.get_common_tax_id());
        }
        s_get_tax_id(&self.cur0().TAXID(self.m_CurrId)?)
    }

    /// The value for the version that was selected; the last one is that of the latest version
    fn x_get_of_version<T: Copy>(&self, arr: &CVDBValueFor<T>) -> R<T> {
        arr.get((arr.size() as isize - 1 + self.m_AccVersion as isize) as usize)
    }

    /// `GetSeqOffset`
    fn get_seq_offset(&self) -> R<TSeqPos> {
        if self.m_ClipByQuality { Ok(self.x_get_of_version(&self.cur().TRIM_START(self.m_CurrId)?)? as TSeqPos) } else { Ok(0) }
    }

    pub fn get_seq_length(&self) -> R<TSeqPos> {
        if self.m_ClipByQuality { self.x_get_of_version(&self.cur().TRIM_LEN(self.m_CurrId)?) } else { self.cur().READ_LEN(self.m_CurrId)?.value() }
    }

    pub fn get_ids(&self, flags: TFlags) -> R<Vec<CSeq_id>> {
        let mut ids = vec![];
        if flags & fIds_acc != 0 {
            ids.extend(self.get_acc_seq_id()?);
        }
        if flags & fIds_gnl != 0 {
            ids.extend(self.get_general_or_patent_seq_id()?);
        }
        if flags & fIds_gi != 0 {
            ids.extend(self.get_gi_seq_id()?);
        }
        Ok(ids)
    }

    /// `GetSeq_descr`
    fn get_seq_descr(&self, flags: TFlags) -> R<Option<CSeq_descr>> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetSeq_descr");
        let cur = self.cur();
        let mut ret = vec![];
        if flags & fSeqDescr != 0 && cur.DESCR.exists() {
            sx_add_descr_bytes(&mut ret, cur.DESCR(self.m_CurrId)?.data())?;
        }
        if flags & fNucProtDescr != 0 && cur.NUC_PROT_DESCR.exists() {
            sx_add_descr_bytes(&mut ret, cur.NUC_PROT_DESCR(self.m_CurrId)?.data())?;
        }
        if flags & fMasterDescr != 0 {
            let added = self.m_Db.add_master_descr(&ret, None, flags)?;
            ret.extend(added);
        }
        Ok((!ret.is_empty()).then_some(CSeq_descr(ret)))
    }

    fn get_loc_feat_row_id_range(&self) -> R<TVDBRowIdRange> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetLocFeatRowIdRange");
        let cur = self.cur();
        s_get_loc_feat_row_id_range(&cur.FEAT_ROW_START, &cur.FEAT_ROW_END, &cur.m_Cursor, self.m_CurrId, "CWGSSeqIterator")
    }

    /// check if the VDB structure allows quality graph in data
    fn can_have_quality_graph(&self) -> bool {
        self.cur().QUALITY.exists()
    }

    /// `x_GetQualityAnnot`; without a range it is the whole sequence
    fn x_get_quality_annot(&self, annot_set: &mut Vec<CSeq_annot>, info: &SWGSCreateInfo, range: Option<(TSeqPos, TSeqPos)>) -> R<()> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetQualityAnnot");
        let cur = self.cur();
        if info.flags & fQualityGraph == 0 || !cur.QUALITY.exists() {
            return Ok(());
        }
        let (pos, end) = range.map_or((0, kInvalidSeqPos), |(pos, len)| (pos, pos + len));
        let pos = pos.max(self.get_seq_offset()?);
        let end = end.min(cur.m_Cursor.get_element_count(self.m_CurrId, &cur.QUALITY, 8)?);
        if end <= pos {
            return Ok(());
        }
        let size = end - pos;
        let mut values = vec![0; size as usize];
        cur.m_Cursor.read_elements(self.m_CurrId, &cur.QUALITY, 8, pos, size, &mut values)?;
        let min_q = values.iter().copied().min().unwrap_or(0);
        let max_q = values.iter().copied().max().unwrap_or(0);
        if max_q == 0 {
            return Ok(());
        }
        let graph = CSeq_graph {
            title: Some("Phrap Quality".into()),
            loc: CSeq_loc::e_Int(CSeq_interval { from: pos, to: end - 1, id: info.main_id.clone(), ..Default::default() }),
            numval: size,
            graph: CSeq_graph_C_Graph::e_Byte(CByte_graph { max: max_q as i32, min: min_q as i32, axis: 0, values }),
            ..Default::default()
        };
        annot_set.push(CSeq_annot {
            desc: Some(CAnnot_descr(vec![CAnnotdesc::e_Name(kQualityAnnotName.into())])),
            data: CSeq_annot_C_Data::e_Graph(vec![graph]),
            ..Default::default()
        });
        Ok(())
    }

    fn get_gb_state(&self) -> R<NCBI_gb_state> {
        self.get_gb_state_of_type(if self.m_IncludeFlags & fExcludeProjectGBState != 0 { eGBStateRaw } else { eGBStateAll })
    }

    pub fn get_gb_state_of_type(&self, type_: EGBStateType) -> R<NCBI_gb_state> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetGBState");
        s_get_gb_state(&self.m_Db, type_, || {
            if self.m_AccVersion != 0 {
                return Ok(NCBI_gb_state_eWGSGenBankReplaced);
            }
            if self.cur().GB_STATE.exists() { self.cur().GB_STATE(self.m_CurrId)?.value() } else { Ok(0) }
        })
    }

    fn is_circular(&self) -> R<bool> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::IsCircular");
        Ok(self.cur().CIRCULAR.exists() && self.cur().CIRCULAR(self.m_CurrId)?.value()? != 0)
    }

    fn has_gap_info(&self) -> bool {
        self.cur().GAP_START.exists()
    }

    fn get_ambiguity(&self) -> R<SAmbiguityAccess<'_>> {
        let mut slot = self.m_AmbiguityInfo.borrow_mut();
        let info = match &*slot {
            Some(info) => info.clone(),
            None => match self.m_Db.get_ambiguity_info(self.m_CurrId)? {
                Some(info) => info,
                None => Arc::new(SAmbiguityInfo::new(self.m_CurrId, &self.m_Db, self.cur())?),
            },
        };
        *slot = Some(info.clone());
        Ok(SAmbiguityAccess { m_Db: &self.m_Db, m_Seq: self.cur(), m_AmbiguityInfo: info })
    }

    /// `x_NormalizeSeqRange`
    fn x_normalize_seq_range(&self, mut range: COpenRange<TSeqPos>) -> R<COpenRange<TSeqPos>> {
        range.set_to_open(range.get_to_open().min(self.get_seq_length()?));
        Ok(range)
    }

    /// The columns of gaps are used.
    fn x_get_segments_with_explicit_gaps(&self, range: COpenRange<TSeqPos>, flags: TInstSegmentFlags) -> R<TSegments> {
        let mut segments = vec![];
        let range = self.x_normalize_seq_range(range)?;
        let raw_offset = self.get_seq_offset()?;
        let mut pos = range.get_from() + raw_offset;
        let mut len = range.get_length();
        let ambiguity = self.get_ambiguity()?;
        let mut gap_info = if self.has_gap_info() { ambiguity.get_gap_info() } else { Default::default() };
        gap_info.set_pos(pos);
        while len > 0 {
            if gap_info.is_in_gap(pos) {
                let gap_len = gap_info.get_gap_length(pos, len);
                if flags & fInst_MakeGaps != 0 {
                    let from = pos - raw_offset;
                    let linkage = gap_info.gaps_linkage.first().copied().unwrap_or(0);
                    segments.push(SSegment {
                        range: COpenRange::open(from, from + gap_len),
                        is_gap: true,
                        literal: Some(sx_make_gap_literal(gap_len, gap_info.gaps_props[0], linkage)),
                    });
                }
                gap_info.next();
                len -= gap_len;
                pos += gap_len;
                continue;
            }
            let mut rem_len = gap_info.get_data_length(pos, len);
            if flags & fInst_Split != 0 {
                // split on chunk boundary
                let chunk_start = (pos - raw_offset) / kDataChunkSize * kDataChunkSize;
                let chunk_end = chunk_start + kDataChunkSize;
                // `pos` is that in the raw sequence
                rem_len = rem_len.min(chunk_end.wrapping_sub(pos));
            }
            if rem_len == 0 {
                let place = STR!(self.m_Db.m_IdPrefixWithVersion, "/", self.m_CurrId.to_string(), " at ", pos.to_string());
                NCBI_THROW!(CSraException, eDataError, STR!("CWGSSeqIterator: cannot split the data of a clipped sequence: ", place));
            }
            // skip whole 2na blocks
            let mut is_2na = true;
            let mut seg_len = ambiguity.get_2na_length_block(pos, rem_len.min(kSplit2naSize));
            if seg_len < kMin2naSize && seg_len != rem_len {
                let seg_len_2na = seg_len;
                seg_len += ambiguity.get_4na_length_block(pos + seg_len, rem_len.min(kSplit4naSize) - seg_len);
                if seg_len != seg_len_2na {
                    if seg_len >= kSplit4naSize {
                        // too big 4na segment, split
                        seg_len = kChunk4naSize;
                    }
                    is_2na = false;
                }
            }
            let mut literal = None;
            if flags & fInst_MakeData != 0 {
                let data = if is_2na { ambiguity.get_2na(pos, seg_len, ambiguity.m_Seq)? } else { ambiguity.get_4na(pos, seg_len, ambiguity.m_Db, ambiguity.m_Seq)? };
                literal = Some(CSeq_literal { length: seg_len, seq_data: Some(data), ..Default::default() });
            }
            let from = pos - raw_offset;
            segments.push(SSegment { range: COpenRange::open(from, from + seg_len), is_gap: false, literal });
            pos += seg_len;
            len -= seg_len;
        }
        Ok(segments)
    }

    /// Without columns of gaps, long enough runs of N are gaps.
    fn x_get_segments_with_recovered_gaps(&self, range: COpenRange<TSeqPos>) -> R<TSegments> {
        let mut segments = vec![];
        let range = self.x_normalize_seq_range(range)?;
        let raw_offset = self.get_seq_offset()?;
        let mut pos = range.get_from() + raw_offset;
        let mut len = range.get_length();
        const kMinGapSize: TSeqPos = 20;
        const kUnknownGapSize: TSeqPos = 100;
        let ambiguity = self.get_ambiguity()?;
        let (db, cur) = (ambiguity.m_Db, ambiguity.m_Seq);
        while len > 0 {
            let mut is_gap = false;
            let mut literal = CSeq_literal::default();
            let mut seg_len = ambiguity.get_2na_length_exact(pos, len.min(kSplit2naSize), db)?;
            if seg_len >= kMin2naSize || seg_len == len {
                literal.seq_data = Some(ambiguity.get_2na(pos, seg_len, cur)?);
            } else {
                let seg_len_2na = seg_len;
                seg_len += ambiguity.get_4na_length_exact(pos + seg_len, len.min(kSplit4naSize) - seg_len, kMin2naSize, kMinGapSize, db)?;
                if kRecoverGaps && seg_len == 0 {
                    seg_len = ambiguity.get_gap_length_exact(pos, len, db)?;
                    is_gap = true;
                    if seg_len == kUnknownGapSize {
                        literal.fuzz = Some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_unk));
                    }
                } else if seg_len == seg_len_2na {
                    literal.seq_data = Some(ambiguity.get_2na(pos, seg_len, cur)?);
                } else {
                    if seg_len >= kSplit4naSize {
                        // too big 4na segment, split
                        seg_len = kChunk4naSize;
                    }
                    literal.seq_data = Some(ambiguity.get_4na(pos, seg_len, db, cur)?);
                }
            }
            literal.length = seg_len;
            let from = pos - raw_offset;
            segments.push(SSegment { range: COpenRange::open(from, from + seg_len), is_gap, literal: Some(literal) });
            pos += seg_len;
            len -= seg_len;
        }
        Ok(segments)
    }

    fn x_set_delta(inst: &mut CSeq_inst, segments: TSegments) {
        inst.repr = CSeq_inst::eRepr_delta;
        let delta = segments.into_iter().map(|it| {
            let length = it.range.get_length();
            CDelta_seq::e_Literal(it.literal.unwrap_or(CSeq_literal { length, ..Default::default() }))
        });
        inst.ext = Some(CSeq_ext::e_Delta(CDelta_ext(delta.collect())));
    }

    fn x_set_delta_or_data(inst: &mut CSeq_inst, mut segments: TSegments) {
        if segments.len() == 1 && !segments[0].is_gap {
            inst.repr = CSeq_inst::eRepr_raw;
            inst.seq_data = segments.remove(0).literal.and_then(|literal| literal.seq_data);
            inst.strand = None;
            inst.ext = None;
        } else {
            Self::x_set_delta(inst, segments);
        }
    }

    fn x_get_seq_inst(&self, info: &mut SWGSCreateInfo) -> R<CSeq_inst> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetSeq_inst");
        let ambiguity = self.get_ambiguity()?;
        let length = self.get_seq_length()?;
        let mut inst = CSeq_inst { mol: self.m_Db.get_contig_mol_type(), length: Some(length), ..Default::default() };
        if self.is_circular()? {
            inst.topology = Some(CSeq_inst::eTopology_circular);
        }
        if length == 0 {
            inst.repr = CSeq_inst::eRepr_not_set;
            return Ok(inst);
        }
        let whole = COpenRange::open(0, length);
        if info.flags & fMaskInst == fInst_ncbi4na {
            inst.repr = CSeq_inst::eRepr_raw;
            inst.seq_data = Some(ambiguity.get_4na(self.get_seq_offset()?, length, ambiguity.m_Db, ambiguity.m_Seq)?);
        } else if self.has_gap_info() {
            if !info.split_data {
                Self::x_set_delta_or_data(&mut inst, self.x_get_segments_with_explicit_gaps(whole, fInst_MakeGaps | fInst_MakeData)?);
            } else {
                let segments = self.x_get_segments_with_explicit_gaps(whole, fInst_MakeGaps | fInst_Split)?;
                let mut chunk: Option<CID2S_Chunk_Info> = None;
                for it in segments.iter().filter(|it| !it.is_gap) {
                    let (pos, end) = (it.range.get_from(), it.range.get_to_open());
                    let chunk_id = (pos / kDataChunkSize) as i32 * kChunkIdStep + eChunk_data;
                    if chunk.as_ref().is_none_or(|chunk| chunk.id.0 != chunk_id) {
                        info.split_chunks.extend(chunk.replace(CID2S_Chunk_Info { id: CID2S_Chunk_Id(chunk_id), content: vec![] }));
                    }
                    let content = CID2S_Chunk_Content::e_Seq_data(CID2S_Seq_data_Info(sx_split_interval(&info.main_id, pos, end)));
                    chunk.as_mut().expect("a chunk").content.push(content);
                }
                info.split_chunks.extend(chunk);
                Self::x_set_delta(&mut inst, segments);
            }
        } else {
            Self::x_set_delta_or_data(&mut inst, self.x_get_segments_with_recovered_gaps(whole)?);
        }
        Ok(inst)
    }

    fn x_add_quality_chunk_info(&self, info: &mut SWGSCreateInfo) -> R<()> {
        let size = self.get_seq_length()?;
        for (k, pos) in (0..size).step_by(kQualChunkSize as usize).enumerate() {
            let end = size.min(pos.saturating_add(kQualChunkSize));
            let annot_info = CID2S_Seq_annot_Info {
                name: Some(kQualityAnnotName.into()),
                graph: Some(()),
                seq_loc: Some(sx_split_interval(&info.main_id, pos, end)),
                ..Default::default()
            };
            let place = CID2S_Seq_annot_place_Info { bioseqs: Some(CID2S_Bioseq_Ids(vec![sx_split_id(&info.main_id)])), ..Default::default() };
            info.split_chunks.push(CID2S_Chunk_Info {
                id: CID2S_Chunk_Id(k as i32 * kChunkIdStep + eChunk_qual),
                content: vec![
                    CID2S_Chunk_Content::e_Feat_ids(vec![]),
                    CID2S_Chunk_Content::e_Seq_annot(annot_info),
                    CID2S_Chunk_Content::e_Seq_annot_place(place),
                ],
            });
        }
        Ok(())
    }

    fn x_create_bioseq(&self, info: &mut SWGSCreateInfo) -> R<()> {
        info.x_set_id(self)?;
        let cur = self.cur();
        let mut main_seq = CBioseq { id: self.get_ids(info.flags)?, ..Default::default() };
        if info.flags & fMaskDescr != 0 {
            if info.flags & fMaskDescr == fSeqDescr && info.flags & fSeqDescrObj == 0 {
                if cur.DESCR.exists() {
                    let descr = cur.DESCR(self.m_CurrId)?;
                    if !descr.empty() {
                        sx_add_descr_bytes(&mut main_seq.descr.get_or_insert_default().0, descr.data())?;
                    }
                }
            } else {
                main_seq.descr = self.get_seq_descr(info.flags)?;
            }
        }
        if info.flags & fMaskAnnot != 0 {
            let mut annot = vec![];
            if info.flags & fSeqAnnot != 0 && cur.ANNOT.exists() {
                sx_add_annot_bytes(&mut annot, cur.ANNOT(self.m_CurrId)?.data())?;
            }
            let mut has_split_annot = false;
            if info.flags & fQualityGraph != 0 && self.can_have_quality_graph() {
                if info.split_qual {
                    self.x_add_quality_chunk_info(info)?;
                    has_split_annot = true;
                } else {
                    self.x_get_quality_annot(&mut annot, info, None)?;
                }
            }
            main_seq.annot = (has_split_annot || !annot.is_empty()).then_some(annot);
        }
        main_seq.inst = self.x_get_seq_inst(info)?;
        info.entry = CSeq_entry::e_Seq(main_seq);
        Ok(())
    }

    fn x_create_entry(&self, info: &mut SWGSCreateInfo) -> R<()> {
        if info.flags & fSeqAnnot == 0 || info.db.feat_table()?.is_none() {
            // plain sequence only without FEATURE table or if no annotations are requested
            return self.x_create_bioseq(info);
        }
        // otherwise split descriptors between the sequence and the nuc-prot set
        let flags = info.flags;
        info.flags = flags & !(fMasterDescr | fNucProtDescr);
        if flags & fMasterDescr != 0 {
            // the types of the sequence's descriptors are needed later
            info.flags |= fSeqDescrObj;
        }
        self.x_create_bioseq(info)?;
        info.flags = flags;
        info.x_create_prot_set(self.get_loc_feat_row_id_range()?)?;
        let cur = self.cur();
        if flags & fNucProtDescr != 0 && cur.NUC_PROT_DESCR.exists() {
            let descr = cur.NUC_PROT_DESCR(self.m_CurrId)?;
            if !descr.empty() {
                sx_add_descr_bytes(info.x_set_descr(), descr.data())?;
            }
        }
        if flags & fMasterDescr != 0 {
            info.x_add_master_descr(flags)?;
        }
        Ok(())
    }

    /// `sx_HasMoreProducts`
    fn x_has_more_products(&self, mut count: usize) -> R<bool> {
        let mut feat_it = CWGSFeatureIterator::new_range(&self.m_Db, self.get_loc_feat_row_id_range()?)?;
        while feat_it.is_valid() {
            if feat_it.get_product_row_id()? != 0 {
                if count == 0 {
                    return Ok(true);
                }
                count -= 1;
            }
            feat_it.next();
        }
        Ok(false)
    }

    /// `x_InitSplit`: whether anything is split
    fn x_init_split(&self, info: &mut SWGSCreateInfo) -> R<bool> {
        info.split_data = info.flags & fSplitSeqData != 0
            // delta is requested
            && info.flags & fMaskInst == fInst_delta
            // we have explicit gap info
            && self.has_gap_info()
            // data is big enough
            && self.get_seq_length()? >= kMinDataSplitSize;
        info.split_prod = info.flags & fSplitProducts != 0 && self.x_has_more_products(kProdPerChunk)?;
        info.split_feat = info.flags & fSplitFeatures != 0
            // if there are enough features
            && self.get_loc_feat_row_id_range()?.1 >= kMinFeatCountToSplit
            // if feat Seq-ids are unambiguous
            && self.m_Db.get_feat_loc_id_type()? != eFeatLocIdAccNoVer;
        info.split_qual = info.flags & fSplitQualityGraph != 0 && self.can_have_quality_graph();
        Ok(info.split_data || info.split_prod || info.split_feat || info.split_qual)
    }

    fn x_create_data_chunk(&self, info: &mut SWGSCreateInfo, index: u32) -> R<()> {
        let from = index.wrapping_mul(kDataChunkSize);
        let segments = self.x_get_segments_with_explicit_gaps(COpenRange::open(from, from.wrapping_add(kDataChunkSize)), fInst_MakeData)?;
        let pieces = segments.into_iter().map(|it| CID2S_Sequence_Piece { start: it.range.get_from(), data: it.literal.into_iter().collect() });
        info.chunk.data.push(CID2S_Chunk_Data { id: sx_split_data_id(&info.main_id), seq_data: Some(pieces.collect()), ..Default::default() });
        Ok(())
    }

    fn x_create_quality_chunk(&self, info: &mut SWGSCreateInfo, index: u32) -> R<()> {
        let mut annots = vec![];
        self.x_get_quality_annot(&mut annots, info, Some((index.wrapping_mul(kQualChunkSize), kQualChunkSize)))?;
        info.chunk.data.push(CID2S_Chunk_Data { id: sx_split_data_id(&info.main_id), annots: Some(annots), ..Default::default() });
        Ok(())
    }

    fn x_create_products_chunk(&self, info: &mut SWGSCreateInfo, index: u32) -> R<()> {
        let mut product_row_ids = vec![];
        let mut skip = index as usize * kProdPerChunk;
        let mut feat_it = CWGSFeatureIterator::new_range(&self.m_Db, self.get_loc_feat_row_id_range()?)?;
        while feat_it.is_valid() && product_row_ids.len() < kProdPerChunk {
            let row_id = feat_it.get_product_row_id()?;
            if row_id != 0 {
                if skip != 0 {
                    skip -= 1;
                } else {
                    product_row_ids.push(row_id);
                }
            }
            feat_it.next();
        }
        let bioseqs = info.x_make_products(&product_row_ids)?;
        info.chunk.data.push(CID2S_Chunk_Data { id: CID2S_Chunk_Data_C_Id::e_Bioseq_set(kMainEntryId), bioseqs: Some(bioseqs), ..Default::default() });
        Ok(())
    }

    fn x_create_features_chunk(&self, info: &mut SWGSCreateInfo, index: u32) -> R<()> {
        let range = self.get_loc_feat_row_id_range()?;
        let feat_start = range.0 + (kFeatPerChunk * index as usize) as TVDBRowId;
        let feat_stop = (range.0 + range.1 as TVDBRowId).min(feat_start + kFeatPerChunk as TVDBRowId);
        let count = feat_start.max(feat_stop) - feat_start;
        // in the order in which they begin
        let mut features: Vec<(bool, Vec<CSeq_feat>)> = vec![];
        let mut feat_it = CWGSFeatureIterator::new_range(&self.m_Db, (feat_start, count as TVDBRowCount))?;
        while feat_it.is_valid() {
            let with_product = feat_it.get_product_row_id()? != 0;
            let feat = feat_it.get_seq_feat()?;
            match features.iter_mut().find(|x| x.0 == with_product) {
                Some(x) => x.1.push(feat),
                None => features.push((with_product, vec![feat])),
            }
            feat_it.next();
        }
        for (with_product, features) in features {
            let id = if with_product { CID2S_Chunk_Data_C_Id::e_Bioseq_set(kMainEntryId) } else { CID2S_Chunk_Data_C_Id::e_Seq_id(info.main_id.clone()) };
            info.chunk.data.push(CID2S_Chunk_Data { id, annots: Some(vec![s_ftable(features)]), ..Default::default() });
        }
        Ok(())
    }

    /// `GetSeq_entry`: a nuc-prot set if the sequence has products
    pub fn get_seq_entry(&self, flags: TFlags) -> R<CSeq_entry> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetSeq_entry");
        let mut info = SWGSCreateInfo::new(&self.m_Db, flags);
        self.x_create_entry(&mut info)?;
        Ok(info.entry)
    }

    /// `GetSplitInfoAndVersion`: None if nothing is split
    pub fn get_split_info_and_version(&self, flags: TFlags) -> R<(Option<CID2S_Split_Info>, TSplitVersion)> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetSplitInfo");
        let mut info = SWGSCreateInfo::new(&self.m_Db, flags);
        if !self.x_init_split(&mut info)? {
            return Ok((None, info.split_version));
        }
        self.x_create_entry(&mut info)?;
        Ok((Some(CID2S_Split_Info { chunks: info.split_chunks, skeleton: Some(info.entry), ..Default::default() }), info.split_version))
    }

    pub fn get_chunk_for_version(&self, chunk_id: TChunkId, split_version: TSplitVersion) -> R<CID2S_Chunk> {
        CHECK_VALID!(self, "CWGSSeqIterator", "CWGSSeqIterator::GetChunk");
        let mut info = SWGSCreateInfo::from_split_version(&self.m_Db, split_version)?;
        // `x_CreateChunk`
        info.x_set_id(self)?;
        let index = (chunk_id / kChunkIdStep) as u32;
        match chunk_id % kChunkIdStep {
            eChunk_qual => self.x_create_quality_chunk(&mut info, index)?,
            eChunk_prod => self.x_create_products_chunk(&mut info, index)?,
            eChunk_feat => self.x_create_features_chunk(&mut info, index)?,
            eChunk_data => self.x_create_data_chunk(&mut info, index)?,
            type_ => {
                NCBI_THROW!(CSraException, eInvalidArg, STR!("CWGSSeqIterator::CreateChunk(", chunk_id.to_string(), "): unsupported chunk type: ", type_.to_string()))
            }
        }
        Ok(info.chunk)
    }
}

/// `GetQualityAnnotName`
const kQualityAnnotName: &str = "Phrap Graph";

/// `CWGSScaffoldIterator`: the scaffolds. This one selects one row.
pub struct CWGSScaffoldIterator {
    m_Db: CWGSDb,
    m_Cur: Option<SScfTableCursor>,
    m_CurrId: TVDBRowId,
    m_FirstBadId: TVDBRowId,
}

impl Drop for CWGSScaffoldIterator {
    fn drop(&mut self) {
        if let Some(cur) = self.m_Cur.take() {
            self.m_Db.put_scf(cur, 0);
        }
    }
}

impl TWGSIterator for CWGSScaffoldIterator {
    fn get_id(&self, flags: TFlags) -> R<CSeq_id> {
        // scaffolds have no GIs
        if flags & fIds_acc != 0
            && let Some(id) = self.get_acc_seq_id()?
        {
            return Ok(id);
        }
        if flags & fIds_gnl != 0
            && let Some(id) = self.get_general_or_patent_seq_id()?
        {
            return Ok(id);
        }
        let place = STR!(self.m_Db.m_IdPrefixWithVersion, "/", self.m_CurrId.to_string());
        NCBI_THROW!(CSraException, eDataError, STR!("CWGSScaffoldIterator::GetId(", flags.to_string(), "): no valid id found: ", place))
    }
}

impl CWGSScaffoldIterator {
    pub fn new_row(wgs_db: &CWGSDb, row: TVDBRowId) -> R<Self> {
        let mut it = CWGSScaffoldIterator { m_Db: wgs_db.clone(), m_Cur: wgs_db.scf(0)?, m_CurrId: 0, m_FirstBadId: 0 };
        let first_good_id;
        match &it.m_Cur {
            Some(cur) => {
                let range = cur.SCAFFOLD_NAME.get_row_id_range(&cur.m_Cursor)?;
                first_good_id = range.0;
                it.m_FirstBadId = range.0 + range.1 as TVDBRowId;
            }
            // nothing is valid; the original would take any negative row
            None => first_good_id = 0,
        }
        it.m_CurrId = if row < first_good_id { it.m_FirstBadId } else { row };
        Ok(it)
    }

    pub fn is_valid(&self) -> bool {
        self.m_CurrId < self.m_FirstBadId
    }

    fn cur(&self) -> &SScfTableCursor {
        self.m_Cur.as_ref().expect("a cursor")
    }

    fn get_accession(&self) -> R<&[u8]> {
        CHECK_VALID!(self, "CWGSScaffoldIterator", "CWGSScaffoldIterator::GetAccession");
        if self.cur().ACCESSION.exists() { Ok(self.cur().ACCESSION(self.m_CurrId)?.data()) } else { Ok(&[]) }
    }

    /// `GetAccVersion`: scaffolds always have version 1
    fn get_acc_version(&self) -> i32 {
        1
    }

    pub fn get_gb_state_of_type(&self, type_: EGBStateType) -> R<NCBI_gb_state> {
        CHECK_VALID!(self, "CWGSScaffoldIterator", "CWGSScaffoldIterator::GetGBState");
        s_get_gb_state(&self.m_Db, type_, || if self.cur().GB_STATE.exists() { self.cur().GB_STATE(self.m_CurrId)?.value() } else { Ok(0) })
    }

    pub fn get_acc_seq_id(&self) -> R<Option<CSeq_id>> {
        let acc = self.get_accession()?;
        if !acc.is_empty() { self.m_Db.get_acc_seq_id(acc, self.get_acc_version()) } else { self.m_Db.get_row_seq_id(eRowType_scaffold, self.m_CurrId, 1) }
    }

    fn get_general_or_patent_seq_id(&self) -> R<Option<CSeq_id>> {
        let name = self.get_scaffold_name()?;
        // the name may be the number of the row
        if name.is_empty() || sx_get_string_id(name) as TVDBRowId == self.m_CurrId {
            return Ok(None);
        }
        Ok(self.m_Db.get_general_seq_id(name, fGnlId_Default))
    }

    pub fn get_ids(&self, flags: TFlags) -> R<Vec<CSeq_id>> {
        let mut ids = vec![];
        if flags & fIds_acc != 0 {
            ids.extend(self.get_acc_seq_id()?);
        }
        if flags & fIds_gnl != 0 {
            ids.extend(self.get_general_or_patent_seq_id()?);
        }
        Ok(ids)
    }

    fn get_scaffold_name(&self) -> R<&[u8]> {
        CHECK_VALID!(self, "CWGSScaffoldIterator", "CWGSScaffoldIterator::GetScaffoldName");
        Ok(self.cur().SCAFFOLD_NAME(self.m_CurrId)?.data())
    }

    pub fn get_seq_length(&self) -> R<TSeqPos> {
        CHECK_VALID!(self, "CWGSScaffoldIterator", "CWGSScaffoldIterator::GetSeqLength");
        Ok(self.cur().COMPONENT_LEN(self.m_CurrId)?.data().iter().fold(0, |length: TSeqPos, len| length.wrapping_add(*len)))
    }

    fn is_circular(&self) -> R<bool> {
        CHECK_VALID!(self, "CWGSScaffoldIterator", "CWGSScaffoldIterator::IsCircular");
        Ok(self.cur().CIRCULAR.exists() && self.cur().CIRCULAR(self.m_CurrId)?.value()? != 0)
    }

    fn get_loc_feat_row_id_range(&self) -> R<TVDBRowIdRange> {
        CHECK_VALID!(self, "CWGSScaffoldIterator", "CWGSScaffoldIterator::GetLocFeatRowIdRange");
        let cur = self.cur();
        s_get_loc_feat_row_id_range(&cur.FEAT_ROW_START, &cur.FEAT_ROW_END, &cur.m_Cursor, self.m_CurrId, "CWGSScaffoldIterator")
    }

    /// `GetSeq_inst`
    fn get_seq_inst(&self) -> R<CSeq_inst> {
        CHECK_VALID!(self, "CWGSScaffoldIterator", "CWGSScaffoldIterator::GetSeq_inst");
        let cur = self.cur();
        let mut inst = CSeq_inst {
            repr: CSeq_inst::eRepr_delta,
            mol: self.m_Db.get_scaffold_mol_type(),
            strand: Some(CSeq_inst::eStrand_ds),
            ..Default::default()
        };
        if self.is_circular()? {
            inst.topology = Some(CSeq_inst::eTopology_circular);
        }
        let mut length: TSeqPos = 0;
        let mut id_ind = 0;
        let ids = cur.COMPONENT_ID(self.m_CurrId)?;
        let lens = cur.COMPONENT_LEN(self.m_CurrId)?;
        let starts = cur.COMPONENT_START(self.m_CurrId)?;
        let propss = cur.COMPONENT_PROPS(self.m_CurrId)?;
        let mut linkages = [].iter();
        if cur.COMPONENT_LINKAGE.exists() {
            let linkages_val = cur.COMPONENT_LINKAGE(self.m_CurrId)?;
            if !linkages_val.empty() {
                // linkage is only for gaps
                let mut gaps_count = 0;
                for i in 0..lens.size() {
                    if propss.get(i)? < 0 {
                        gaps_count += 1;
                    }
                }
                if linkages_val.size() != gaps_count {
                    NCBI_THROW!(CSraException, eDataError, "CWGSScaffoldIterator: inconsistent gap info");
                }
                linkages = linkages_val.data().iter();
            }
        }
        let mut delta = vec![];
        for i in 0..lens.size() {
            let len = lens.get(i)?;
            let props = propss.get(i)?;
            if props < 0 {
                // gap
                delta.push(CDelta_seq::e_Literal(sx_make_gap_literal(len, props, linkages.next().copied().unwrap_or(0))));
            } else {
                // contig
                let start = starts.get(i)? as TSeqPos;
                if start == 0 || len == 0 {
                    let id = self.get_acc_seq_id()?.map(|id| id.as_fasta_string()).unwrap_or_default();
                    NCBI_THROW!(CSraException, eDataError, STR!("CWGSScaffoldIterator: component is bad for ", id));
                }
                // make start zero-based
                let start = start - 1;
                let row_id = ids.get(id_ind)?;
                id_ind += 1;
                let Some(id) = self.m_Db.get_row_seq_id(eRowType_contig, row_id, 1)? else {
                    NCBI_THROW!(CSraException, eDataError, "CWGSScaffoldIterator: no id for a component")
                };
                let strand = if props & NCBI_WGS_strand_minus != 0 {
                    Some(eNa_strand_minus)
                } else if props & NCBI_WGS_strand_plus != 0 {
                    // default strand is plus
                    None
                } else {
                    Some(eNa_strand_unknown)
                };
                let interval = CSeq_interval { from: start, to: start.wrapping_add(len - 1), strand, id, ..Default::default() };
                delta.push(CDelta_seq::e_Loc(CSeq_loc::e_Int(interval)));
            }
            length = length.wrapping_add(len);
        }
        inst.ext = Some(CSeq_ext::e_Delta(CDelta_ext(delta)));
        inst.length = Some(length);
        Ok(inst)
    }

    fn x_create_bioseq(&self, info: &mut SWGSCreateInfo) -> R<()> {
        info.x_set_id(self)?;
        let mut main_seq = CBioseq { id: self.get_ids(info.flags)?, ..Default::default() };
        // `GetSeq_descr`: a scaffold has only master descriptors
        if info.flags & fMasterDescr != 0 {
            let descr = self.m_Db.add_master_descr(&[], None, info.flags)?;
            main_seq.descr = (!descr.is_empty()).then_some(CSeq_descr(descr));
        }
        main_seq.inst = self.get_seq_inst()?;
        info.entry = CSeq_entry::e_Seq(main_seq);
        Ok(())
    }

    /// `GetSeq_entry`
    pub fn get_seq_entry(&self, flags: TFlags) -> R<CSeq_entry> {
        CHECK_VALID!(self, "CWGSScaffoldIterator", "CWGSScaffoldIterator::GetSeq_entry");
        let mut info = SWGSCreateInfo::new(&self.m_Db, flags);
        // `x_CreateEntry`
        if flags & fSeqAnnot == 0 || info.db.feat_table()?.is_none() {
            self.x_create_bioseq(&mut info)?;
        } else {
            info.flags = flags & !fSeqAnnot & !fMasterDescr;
            self.x_create_bioseq(&mut info)?;
            info.flags = flags;
            info.x_create_prot_set(self.get_loc_feat_row_id_range()?)?;
            if flags & fMasterDescr != 0 {
                info.x_add_master_descr(flags)?;
            }
        }
        Ok(info.entry)
    }
}

/// `CWGSGiIterator::ESeqType`
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum ESeqType {
    eNuc,
    eProt,
}
pub use ESeqType::*;

/// `CWGSGiIterator` for one GI: its type and row, None if it isn't there
pub fn get_gi_row(db: &CWGSDb, gi: TGi) -> R<Option<(ESeqType, TVDBRowId)>> {
    let Some(cur) = db.gi_idx(0)? else { return Ok(None) };
    let mut found = None;
    if cur.NUC_ROW_ID.exists() || cur.PROT_ROW_ID.exists() {
        let range = cur.m_Cursor.get_row_id_range(0)?;
        if gi >= range.0 && gi < range.0 + range.1 as TVDBRowId {
            // `x_Excluded`
            for (column, type_) in [(&cur.NUC_ROW_ID, eNuc), (&cur.PROT_ROW_ID, eProt)] {
                if found.is_none() && column.exists() {
                    let value = column.read_if_exists(&cur.m_Cursor, gi)?;
                    if !value.empty() {
                        found = Some((type_, value.value()?)).filter(|x| x.1 != 0);
                    }
                }
            }
        }
    }
    db.put_gi_idx(cur, gi);
    Ok(found)
}

/// `CWGSProteinIterator`: the proteins
pub struct CWGSProteinIterator {
    m_Db: CWGSDb,
    m_Cur0: Option<SProt0TableCursor>,
    /// `x_Cur()`: opened when it is needed
    m_Cur: OnceCell<SProtTableCursor>,
    m_CurrId: TVDBRowId,
    m_FirstGoodId: TVDBRowId,
    m_FirstBadId: TVDBRowId,
}

impl Drop for CWGSProteinIterator {
    fn drop(&mut self) {
        if let Some(cur) = self.m_Cur0.take() {
            self.m_Db.put_prot0(cur, 0);
        }
        if let Some(cur) = self.m_Cur.take() {
            self.m_Db.put_prot(cur, 0);
        }
    }
}

impl TWGSIterator for CWGSProteinIterator {
    fn get_id(&self, flags: TFlags) -> R<CSeq_id> {
        if flags & fIds_gi != 0
            && let Some(id) = self.get_gi_seq_id()?
        {
            return Ok(id);
        }
        if flags & fIds_acc != 0
            && let Some(id) = self.get_acc_seq_id()?
        {
            return Ok(id);
        }
        if flags & fIds_gnl != 0
            && let Some(id) = self.get_general_or_patent_seq_id()?
        {
            return Ok(id);
        }
        let place = STR!(self.m_Db.m_IdPrefixWithVersion, "/", self.m_CurrId.to_string());
        NCBI_THROW!(CSraException, eDataError, STR!("CWGSProteinIterator::GetId(", flags.to_string(), "): no valid id found: ", place))
    }
}

impl CWGSProteinIterator {
    fn new(wgs_db: &CWGSDb) -> R<Self> {
        let m_Cur0 = wgs_db.prot0(0)?;
        let range = match &m_Cur0 {
            Some(cur) => cur.m_Cursor.get_row_id_range(0)?,
            None => (0, 0),
        };
        Ok(CWGSProteinIterator { m_Db: wgs_db.clone(), m_Cur0, m_Cur: OnceCell::new(), m_CurrId: range.0, m_FirstGoodId: range.0, m_FirstBadId: range.0 + range.1 as TVDBRowId })
    }

    pub fn new_row(wgs_db: &CWGSDb, row: TVDBRowId) -> R<Self> {
        let mut it = Self::new(wgs_db)?;
        it.select_row(row);
        Ok(it)
    }

    fn select_row(&mut self, row: TVDBRowId) -> &Self {
        self.m_CurrId = if row < self.m_FirstGoodId { self.m_FirstBadId } else { row };
        self
    }

    pub fn is_valid(&self) -> bool {
        self.m_CurrId < self.m_FirstBadId
    }

    fn get_db(&self) -> &CWGSDb {
        &self.m_Db
    }
    fn cur0(&self) -> &SProt0TableCursor {
        self.m_Cur0.as_ref().expect("a cursor")
    }
    fn cur(&self) -> R<&SProtTableCursor> {
        if self.m_Cur.get().is_none() {
            let Some(cur) = self.m_Db.prot(0)? else { NCBI_THROW!(CSraException, eInvalidState, "CWGSProteinIterator: no PROTEIN table") };
            let _ = self.m_Cur.set(cur);
        }
        Ok(self.m_Cur.get().expect("a cursor"))
    }

    pub fn get_gi(&self) -> R<TGi> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetGi");
        if self.cur0().GI.exists() {
            let gi = self.cur0().GI(self.m_CurrId)?;
            if !gi.empty() {
                return s_to_gi(gi.value()?, "CWGSProteinIterator::GetGi()");
            }
        }
        Ok(ZERO_GI)
    }

    pub fn has_gi(&self) -> R<bool> {
        Ok(self.cur0().GI.exists() && self.get_gi()? != ZERO_GI)
    }

    fn get_accession(&self) -> R<&[u8]> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetAccession");
        if self.cur0().GB_ACCESSION.exists() { Ok(self.cur0().GB_ACCESSION(self.m_CurrId)?.data()) } else { Ok(&[]) }
    }

    pub fn get_acc_version(&self) -> R<i32> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetAccVersion");
        Ok(self.cur0().ACC_VERSION(self.m_CurrId)?.value()? as i32)
    }

    pub fn get_acc_seq_id(&self) -> R<Option<CSeq_id>> {
        let acc = self.get_accession()?;
        if !acc.is_empty() { self.m_Db.get_acc_seq_id(acc, self.get_acc_version()?) } else { self.m_Db.get_row_seq_id(eRowType_protein, self.m_CurrId, 1) }
    }

    fn get_general_or_patent_seq_id(&self) -> R<Option<CSeq_id>> {
        let cur0 = self.cur0();
        self.m_Db.get_general_or_patent_seq_id(self.get_protein_name()?, &cur0.SEQID_GNL_PREFIX, &cur0.m_Cursor, fGnlId_NoWGSVersion)
    }

    fn get_gi_seq_id(&self) -> R<Option<CSeq_id>> {
        let gi = self.get_gi()?;
        Ok((gi != ZERO_GI).then_some(CSeq_id::e_Gi(gi)))
    }

    pub fn get_ids(&self, flags: TFlags) -> R<Vec<CSeq_id>> {
        let mut ids = vec![];
        if flags & fIds_acc != 0 {
            ids.extend(self.get_acc_seq_id()?);
        }
        if flags & fIds_gnl != 0 {
            ids.extend(self.get_general_or_patent_seq_id()?);
        }
        if flags & fIds_gi != 0 {
            ids.extend(self.get_gi_seq_id()?);
        }
        Ok(ids)
    }

    fn get_protein_name(&self) -> R<&[u8]> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetProteinName");
        Ok(self.cur0().PROTEIN_NAME(self.m_CurrId)?.data())
    }

    pub fn has_tax_id(&self) -> R<bool> {
        Ok(self.m_Db.has_common_tax_id() || self.cur()?.TAXID.exists())
    }

    pub fn get_tax_id(&self) -> R<TTaxId> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetTaxId");
        if self.m_Db.has_common_tax_id() {
            return Ok(self.m_Db.get_common_tax_id());
        }
        s_get_tax_id(&self.cur()?.TAXID(self.m_CurrId)?)
    }

    pub fn get_seq_length(&self) -> R<TSeqPos> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetSeqLength");
        self.cur()?.PROTEIN_LEN(self.m_CurrId)?.value()
    }

    pub fn get_gb_state_of_type(&self, type_: EGBStateType) -> R<NCBI_gb_state> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetGBState");
        s_get_gb_state(&self.m_Db, type_, || self.cur()?.GB_STATE(self.m_CurrId)?.value())
    }

    fn get_title(&self) -> R<&[u8]> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetTitle");
        let cur = self.cur()?;
        if cur.TITLE.exists() { Ok(cur.TITLE(self.m_CurrId)?.data()) } else { Ok(&[]) }
    }

    fn get_loc_feat_row_id_range(&self) -> R<TVDBRowIdRange> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetLocFeatRowIdRange");
        let cur = self.cur()?;
        s_get_loc_feat_row_id_range(&cur.FEAT_ROW_START, &cur.FEAT_ROW_END, &cur.m_Cursor, self.m_CurrId, "CWGSProteinIterator")
    }

    /// `GetBestProductFeatRowId`: the last one, 0 if there is none
    pub fn get_best_product_feat_row_id(&self) -> R<TVDBRowId> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetBestProductFeatRowId");
        let cur = self.cur()?;
        if !cur.FEAT_PRODUCT_ROW_ID.exists() {
            return Ok(0);
        }
        Ok(cur.FEAT_PRODUCT_ROW_ID(self.m_CurrId)?.data().last().copied().unwrap_or(0))
    }

    /// `GetReplacedByRowId`, `GetReplacesRowId`: the id of the other protein if there is one
    fn x_get_hist(&self, column: &CVDBColumn<TVDBRowId>) -> R<Option<CSeq_hist_rec>> {
        if !column.exists() {
            return Ok(None);
        }
        let value = column.read(&self.cur()?.m_Cursor, self.m_CurrId)?;
        let row = if value.empty() { 0 } else { value.value()? };
        if row == 0 {
            return Ok(None);
        }
        let id = CWGSProteinIterator::new_row(&self.m_Db, row)?.get_id(fDefaultFlags)?;
        Ok(Some(CSeq_hist_rec { date: None, ids: vec![id] }))
    }

    /// `GetSeq_descr`
    fn get_seq_descr(&self, flags: TFlags) -> R<Option<CSeq_descr>> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetSeq_descr");
        let cur = self.cur()?;
        let mut ret = vec![];
        if flags & fSeqDescr != 0 {
            if cur.DESCR.exists() {
                sx_add_descr_bytes(&mut ret, cur.DESCR(self.m_CurrId)?.data())?;
            } else {
                let title = self.get_title()?;
                if !title.is_empty() {
                    ret.push(CSeqdesc::e_Title(title.to_vec()));
                }
            }
        }
        if flags & fMasterDescr != 0 {
            let added = self.m_Db.add_master_descr(&ret, None, flags)?;
            ret.extend(added);
        }
        Ok((!ret.is_empty()).then_some(CSeq_descr(ret)))
    }

    /// `GetSeq_inst`
    fn get_seq_inst(&self) -> R<CSeq_inst> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetSeq_inst");
        let cur = self.cur()?;
        let mut inst = CSeq_inst {
            repr: CSeq_inst::eRepr_raw,
            mol: self.m_Db.get_protein_mol_type(),
            length: Some(self.get_seq_length()?),
            seq_data: Some(CSeq_data::e_Ncbieaa(CNCBIeaa(cur.PROTEIN(self.m_CurrId)?.data().to_vec()))),
            ..Default::default()
        };
        let replaced_by = self.x_get_hist(&cur.REPLACED_BY)?;
        let replaces = self.x_get_hist(&cur.REPLACES)?;
        if replaced_by.is_some() || replaces.is_some() {
            inst.hist = Some(CSeq_hist { replaced_by, replaces, ..Default::default() });
        }
        Ok(inst)
    }

    fn x_create_bioseq(&self, info: &mut SWGSCreateInfo) -> R<CBioseq> {
        let cur = self.cur()?;
        info.x_set_id(self)?;
        let mut main_seq = CBioseq { id: self.get_ids(info.flags)?, ..Default::default() };
        if info.flags & fMaskDescr != 0 {
            if info.flags & fMaskDescr == fSeqDescr {
                // only the bytes
                if cur.DESCR.exists() {
                    let descr = cur.DESCR(self.m_CurrId)?;
                    if !descr.empty() {
                        sx_add_descr_bytes(&mut main_seq.descr.get_or_insert_default().0, descr.data())?;
                    }
                }
            } else {
                main_seq.descr = self.get_seq_descr(info.flags)?;
            }
        }
        if info.flags & fMaskAnnot != 0 {
            let mut annot = vec![];
            if info.db.feat_table()?.is_none() {
                // no FEATURE table: old style features
                if cur.ANNOT.exists() {
                    sx_add_annot_bytes(&mut annot, cur.ANNOT(self.m_CurrId)?.data())?;
                }
            } else {
                // `x_AddFeatures(range)`
                let mut features = vec![];
                let mut feat_it = CWGSFeatureIterator::new_range(&self.m_Db, self.get_loc_feat_row_id_range()?)?;
                while feat_it.is_valid() {
                    features.push(feat_it.get_seq_feat()?);
                    feat_it.next();
                }
                if !features.is_empty() {
                    annot.push(s_ftable(features));
                }
            }
            main_seq.annot = (!annot.is_empty()).then_some(annot);
        }
        main_seq.inst = self.get_seq_inst()?;
        Ok(main_seq)
    }

    /// `GetSeq_entry`
    pub fn get_seq_entry(&self, flags: TFlags) -> R<CSeq_entry> {
        CHECK_VALID!(self, "CWGSProteinIterator", "CWGSProteinIterator::GetSeq_entry");
        Ok(CSeq_entry::e_Seq(self.x_create_bioseq(&mut SWGSCreateInfo::new(&self.m_Db, flags))?))
    }
}

/// `CWGSFeatureIterator`: the features
pub struct CWGSFeatureIterator {
    m_Db: CWGSDb,
    m_Cur: Option<SFeatTableCursor>,
    m_CurrId: TVDBRowId,
    m_FirstGoodId: TVDBRowId,
    m_FirstBadId: TVDBRowId,
}

impl Drop for CWGSFeatureIterator {
    fn drop(&mut self) {
        if let Some(cur) = self.m_Cur.take() {
            self.m_Db.put_feat(cur, 0);
        }
    }
}

impl CWGSFeatureIterator {
    fn new(wgs: &CWGSDb) -> R<Self> {
        let m_Cur = wgs.feat(0)?;
        let range = match &m_Cur {
            Some(cur) => cur.m_Cursor.get_row_id_range(0)?,
            None => (0, 0),
        };
        Ok(CWGSFeatureIterator { m_Db: wgs.clone(), m_Cur, m_CurrId: range.0, m_FirstGoodId: range.0, m_FirstBadId: range.0 + range.1 as TVDBRowId })
    }

    pub fn new_row(wgs: &CWGSDb, row: TVDBRowId) -> R<Self> {
        let mut it = Self::new(wgs)?;
        it.m_CurrId = if row < it.m_FirstGoodId { it.m_FirstBadId } else { row };
        Ok(it)
    }

    fn new_range(wgs: &CWGSDb, row_range: TVDBRowIdRange) -> R<Self> {
        let mut it = Self::new(wgs)?;
        if it.m_Cur.is_some() {
            it.m_FirstGoodId = it.m_FirstGoodId.max(row_range.0);
            it.m_CurrId = it.m_FirstGoodId;
            it.m_FirstBadId = it.m_FirstBadId.min(row_range.0 + row_range.1 as TVDBRowId);
        }
        Ok(it)
    }

    pub fn is_valid(&self) -> bool {
        self.m_CurrId < self.m_FirstBadId
    }

    /// `operator++`
    fn next(&mut self) {
        self.m_CurrId += 1;
    }

    fn cur(&self) -> &SFeatTableCursor {
        self.m_Cur.as_ref().expect("a cursor")
    }

    pub fn get_loc_seq_type(&self) -> R<NCBI_WGS_seqtype> {
        CHECK_VALID!(self, "CWGSFeatureIterator", "CWGSFeatureIterator::GetLocSeqType");
        self.cur().LOC_SEQ_TYPE(self.m_CurrId)?.value()
    }

    pub fn get_loc_row_id(&self) -> R<TVDBRowId> {
        CHECK_VALID!(self, "CWGSFeatureIterator", "CWGSFeatureIterator::GetLocRowId");
        self.cur().LOC_ROW_ID(self.m_CurrId)?.value()
    }

    /// 0 if there is none
    fn get_product_row_id(&self) -> R<TVDBRowId> {
        CHECK_VALID!(self, "CWGSFeatureIterator", "CWGSFeatureIterator::GetProductRowId");
        if !self.cur().PRODUCT_ROW_ID.exists() {
            return Ok(0);
        }
        let row = self.cur().PRODUCT_ROW_ID(self.m_CurrId)?;
        if row.empty() { Ok(0) } else { row.value() }
    }

    fn get_feat_type(&self) -> R<NCBI_WGS_feattype> {
        CHECK_VALID!(self, "CWGSFeatureIterator", "CWGSFeatureIterator::GetFeatType");
        self.cur().FEAT_TYPE(self.m_CurrId)?.value()
    }

    fn get_loc_range(&self) -> R<COpenRange<TSeqPos>> {
        CHECK_VALID!(self, "CWGSFeatureIterator", "CWGSFeatureIterator::GetLocRange");
        let from = self.cur().LOC_START(self.m_CurrId)?.value()? as TSeqPos;
        Ok(COpenRange::open(from, from.wrapping_add(self.cur().LOC_LEN(self.m_CurrId)?.value()?)))
    }

    /// `GetSeq_feat`
    fn get_seq_feat(&self) -> R<CSeq_feat> {
        CObjectIStreamAsnBinary::new(self.cur().SEQ_FEAT(self.m_CurrId)?.data(), eFNP_Default).read()
    }
}
