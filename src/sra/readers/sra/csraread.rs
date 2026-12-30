//! sra/readers/sra/csraread: the reads and the reference sequences of an SRA run.
//!
//! Left out: alignments of the reads (`CCSraAlignIterator`), graphs of coverage, groups of spots, and names for the
//! reference sequences from a mapper (`IIdMapper`). BLAST uses only the sequences.
#![allow(non_snake_case)]
use super::sdk::*;
use super::sraread::CSraException;
use super::vdbread::*;
use crate::VDB_TABLE_CURSOR;
use crate::corelib::ncbi_param::get_param_bool;
use crate::corelib::ncbidiag::{eDiag_Info, log_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::CDirEntry;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::objmgr::seq_map::kInvalidSeqPos;
use crate::sra::error_codes::cSRAReader;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeMap;
use std::ops::Range;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};
use std::sync::{Arc, OnceLock};

type R<T> = Result<T, CException>;

/// The value of a parameter, which is read once
macro_rules! STATIC_PARAM_BOOL {
    ($($fn_:ident $variable:literal $env:literal $default:literal)*) => { $(
        fn $fn_() -> R<bool> {
            static s_Value: OnceLock<bool> = OnceLock::new();
            match s_Value.get() {
                Some(value) => Ok(*value),
                None => {
                    let value = get_param_bool("CSRA", $variable, $env, $default)?;
                    Ok(*s_Value.get_or_init(|| value))
                }
            }
        }
    )* };
}

STATIC_PARAM_BOOL! {
    s_get_include_technical_reads "INCLUDE_TECHNICAL_READS" "CSRA_INCLUDE_TECHNICAL_READS" false
    s_get_clip_by_quality "CLIP_BY_QUALITY" "CSRA_CLIP_BY_QUALITY" true
    s_get_path_in_id "PATH_IN_ID" "CSRA_PATH_IN_ID" true
}

/// insdc/sra.h
const SRA_READ_TYPE_TECHNICAL: u8 = 0;
const SRA_READ_TYPE_BIOLOGICAL: u8 = 1;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub enum ERefIdType {
    eRefId_SEQ_ID,
    eRefId_gnl_NAME,
}
pub use ERefIdType::*;

#[derive(Clone, Copy, PartialEq)]
pub enum EPathInIdType {
    ePathInId_config,
    ePathInId_yes,
    ePathInId_no,
}
pub use EPathInIdType::*;

VDB_TABLE_CURSOR! {
    /// `CCSraDb_Impl::SRefTableCursor`: refseq table accessor object, exclusively accessed
    SRefTableCursor() {
        CGRAPH_HIGH: u8,
        PRIMARY_ALIGNMENT_IDS: TVDBRowId,
        ? SECONDARY_ALIGNMENT_IDS: TVDBRowId,
        NAME: u8,
        NAME_RANGE: (TVDBRowId, TVDBRowId),
        SEQ_ID: u8,
        SEQ_LEN: u32,
        MAX_SEQ_LEN: u32,
        READ: u8,
        CIRCULAR: bool,
        ? OVERLAP_REF_POS: i32,
    }
}

VDB_TABLE_CURSOR! {
    /// `CCSraDb_Impl::SSeqTableCursor`: sequence table accessor object, exclusively accessed
    SSeqTableCursor(is_CSRA: bool) {
        SPOT_GROUP: u8,
        READ_TYPE: u8,
        READ_LEN: u32,
        READ_START: i32,
        READ: u8,
        QUALITY: u8,
        ? PRIMARY_ALIGNMENT_ID: TVDBRowId,
        ? TRIM_LEN: u32 = if !is_CSRA,
        ? TRIM_START: i32 = if !is_CSRA,
        ? NAME: u8,
        ? READ_FILTER | RD_FILTER: u8,
    }
}

/// `CCSraDb_Impl::SRefInfo`: information about a reference sequence, for a quick lookup by name or id
pub struct SRefInfo {
    m_Name: string,
    m_SeqId: string,
    /// actual len will be updated
    m_SeqLength: AtomicU32,
    m_Seq_ids: Vec<CSeq_id>,
    m_Seq_id_Handle: CSeq_id_Handle,
    m_RowFirst: TVDBRowId,
    m_RowLast: TVDBRowId,
    m_Circular: bool,
}

/// `CCSraDb_Impl`
pub struct CCSraDb {
    m_Mgr: CVDBMgr,
    m_Db: Option<CVDB>,
    m_CSraPath: string,
    m_SraIdPart: string,
    m_RefTable: OnceLock<CVDBTable>,
    m_SeqTable: OnceLock<CVDBTable>,
    m_Ref: CVDBObjectCache<SRefTableCursor>,
    m_Seq: CVDBObjectCache<SSeqTableCursor>,
    m_IsCSRA: bool,
    /// cached size of refseq row in bases
    m_RowSize: TSeqPos,
    /// list of cached refseqs' information
    m_RefList: Vec<SRefInfo>,
    /// index for refseq info lookup
    m_RefMapBySeq_id: BTreeMap<CSeq_id_Handle, usize>,
}

impl CCSraDb {
    pub fn new(mgr: &CVDBMgr, csra_path: &[u8], sra_id_part: &[u8], ref_id_type: ERefIdType) -> R<Self> {
        let mut db = CCSraDb {
            m_Mgr: mgr.clone(),
            m_Db: None,
            m_CSraPath: csra_path.to_vec(),
            // to avoid conflict with ref seq ids like gnl|SRA|SRR000010/1
            // we replace directory separators in path with backslash
            m_SraIdPart: sra_id_part.iter().map(|&c| if c == b'/' { b'\\' } else { c }).collect(),
            m_RefTable: OnceLock::new(),
            m_SeqTable: OnceLock::new(),
            m_Ref: CVDBObjectCache::default(),
            m_Seq: CVDBObjectCache::default(),
            m_IsCSRA: false,
            m_RowSize: 0,
            m_RefList: vec![],
            m_RefMapBySeq_id: BTreeMap::new(),
        };
        match CVDB::new(mgr, csra_path) {
            Ok(vdb) => {
                db.m_IsCSRA = vdb.is_csra();
                db.m_Db = Some(vdb);
                if !db.m_IsCSRA {
                    log_post_x(cSRAReader, 2, eDiag_Info, &STR!("CCSraDb: full non-cSRA VDB ", csra_path));
                }
            }
            // We want to open old SRA schema files too.
            // In this case the DB object is not found, and the error is eDataError
            Err(exc) if exc.is("CSraException", CSraException::eDataError) => {
                log_post_x(cSRAReader, 2, eDiag_Info, &STR!("CCSraDb: eDataError opening VDB ", csra_path, ", trying VTable..."));
            }
            Err(exc) => return Err(exc),
        }

        let mut ref_ = None;
        if db.m_Db.is_some() {
            // only one ref seq table cursor
            match db.get_ref() {
                Ok(curs) => ref_ = Some(curs),
                Err(exc) if exc.is("CSraException", CSraException::eNotFoundTable) => {}
                Err(exc) => return Err(exc),
            }
        }

        if let Some(ref_) = ref_ {
            db.m_RowSize = ref_.MAX_SEQ_LEN(1)?.value()?;
            let name_row_range = ref_.NAME.get_row_id_range(&ref_.m_Cursor)?;
            let end_row = name_row_range.0.wrapping_add(name_row_range.1 as i64);
            let mut row = 1;
            while row < end_row {
                // read range and names
                let name = ref_.NAME(row)?.data().to_vec();
                ref_.m_Cursor.set_param(c"QUERY_SEQ_NAME", &name)?;
                let seq_id = ref_.SEQ_ID(row)?.data().to_vec();
                let ids = db.x_make_ref_seq_ids(&name, &seq_id, ref_id_type)?;
                let (first, last) = ref_.NAME_RANGE(row)?.value()?;
                db.m_RefList.push(SRefInfo {
                    m_Name: name,
                    m_SeqId: seq_id,
                    m_SeqLength: AtomicU32::new(kInvalidSeqPos),
                    m_Seq_id_Handle: CSeq_id_Handle::get_handle(&ids[0]),
                    m_Seq_ids: ids,
                    m_RowFirst: first,
                    m_RowLast: last,
                    m_Circular: ref_.CIRCULAR(row)?.value()?,
                });
                row = last + 1;
            }
            db.m_Ref.put(ref_);

            for (i, it) in db.m_RefList.iter().enumerate() {
                for id in &it.m_Seq_ids {
                    db.m_RefMapBySeq_id.entry(CSeq_id_Handle::get_handle(id)).or_insert(i);
                }
            }
        } else if let Err(mut exc) = db.seq_table() {
            // check if there are reads: an error if there is no table for them
            if exc.is("CSraException", CSraException::eNotFoundTable) {
                let extra = std::mem::take(&mut exc.m_extra);
                return Err(CException::new(file!(), line!(), "CSraException", CSraException::eNotFoundDb, exc.get_msg().clone()).code_string("eNotFoundDb").extra(extra));
            }
            return Err(exc);
        }
        Ok(db)
    }

    /// `MakeSraIdPart`
    pub fn make_sra_id_part(mut path_in_id_type: EPathInIdType, dir_path: &[u8], csra_file: &[u8]) -> R<string> {
        if path_in_id_type == ePathInId_config {
            path_in_id_type = if s_get_path_in_id()? { ePathInId_yes } else { ePathInId_no };
        }
        if path_in_id_type == ePathInId_yes {
            return Ok(CDirEntry::make_path(dir_path, csra_file, b""));
        }
        let (dir, name, _) = CDirEntry::split_path(csra_file);
        Ok(CDirEntry::make_path(&dir, &name, b""))
    }

    /// `x_MakeRefSeq_ids`
    fn x_make_ref_seq_ids(&self, name: &string, seq_id: &string, ref_id_type: ERefIdType) -> R<Vec<CSeq_id>> {
        if ref_id_type == eRefId_gnl_NAME {
            let tag = CObject_id::e_Str(STR!(&self.m_SraIdPart, "/", name));
            return Ok(vec![CSeq_id::e_General(CDbtag { db: "SRA".into(), tag })]);
        }
        let mut ids = vec![];
        if seq_id.contains(&b'|') {
            match CSeq_id::parse_ids(&mut ids, seq_id, CSeq_id::fParse_Default) {
                Ok(_) => {}
                Err(e) if e.is_a("CSeqIdException") => ids.clear(),
                Err(e) => return Err(e),
            }
        }
        if ids.is_empty() {
            ids.push(match CSeq_id::from_string(seq_id, CSeq_id::fParse_AnyRaw) {
                Ok(id) => id,
                Err(e) if e.is_a("CSeqIdException") => CSeq_id::from_type_and_content(CSeq_id_E_Choice::e_Local, seq_id)?,
                Err(e) => return Err(e),
            });
        }
        Ok(ids)
    }

    pub fn get_csra_path(&self) -> &string {
        &self.m_CSraPath
    }
    pub fn get_sra_id_part(&self) -> &string {
        &self.m_SraIdPart
    }
    pub fn get_row_size(&self) -> TSeqPos {
        self.m_RowSize
    }
    pub fn is_csra(&self) -> bool {
        self.m_IsCSRA
    }

    fn x_open(table: &OnceLock<CVDBTable>, open: impl FnOnce() -> R<CVDBTable>) -> R<&CVDBTable> {
        if table.get().is_none() {
            let _ = table.set(open()?);
        }
        Ok(table.get().expect("a table"))
    }

    /// `RefTable`; if there is no database there is no such table, which the caller has checked
    fn ref_table(&self) -> R<&CVDBTable> {
        Self::x_open(&self.m_RefTable, || match &self.m_Db {
            Some(db) => CVDBTable::from_db(db, "REFERENCE"),
            None => NCBI_THROW!(CSraException, eInvalidState, "no REFERENCE table without a database"),
        })
    }

    /// `SeqTable`
    fn seq_table(&self) -> R<&CVDBTable> {
        Self::x_open(&self.m_SeqTable, || match &self.m_Db {
            Some(db) => CVDBTable::from_db(db, "SEQUENCE"),
            None => CVDBTable::from_path(&self.m_Mgr, &self.m_CSraPath),
        })
    }

    /// `Ref`
    fn get_ref(&self) -> R<SRefTableCursor> {
        self.m_Ref.get().map_or_else(|| SRefTableCursor::new(self.ref_table()?), Ok)
    }

    /// `Seq`
    fn get_seq(&self) -> R<SSeqTableCursor> {
        self.m_Seq.get().map_or_else(|| SSeqTableCursor::new(self.seq_table()?, self.m_IsCSRA), Ok)
    }

    /// `x_CalcSeqLength`
    fn x_calc_seq_length(&self, info: &SRefInfo) -> R<()> {
        let ref_ = self.get_ref()?;
        let last_len = ref_.SEQ_LEN(info.m_RowLast)?.value()?;
        info.m_SeqLength.store(self.m_RowSize.wrapping_mul((info.m_RowLast - info.m_RowFirst) as TSeqPos).wrapping_add(last_len), Relaxed);
        self.m_Ref.put(ref_);
        Ok(())
    }

    /// `MakeShortReadId`
    fn make_short_read_id(&self, id1: TVDBRowId, id2: u32) -> CSeq_id {
        let tag = CObject_id::e_Str(STR!(&self.m_SraIdPart, ".", id1.to_string(), ".", (id2 as i32).to_string()));
        CSeq_id::e_General(CDbtag { db: "SRA".into(), tag })
    }
}

/// `CCSraRefSeqIterator`: a reference sequence
#[derive(Clone)]
pub struct CCSraRefSeqIterator {
    m_Db: Arc<CCSraDb>,
    m_Iter: usize,
}

impl CCSraRefSeqIterator {
    /// All of them
    pub fn all(csra_db: &Arc<CCSraDb>) -> impl Iterator<Item = Self> + use<> {
        let m_Db = csra_db.clone();
        (0..m_Db.m_RefList.len()).map(move |m_Iter| CCSraRefSeqIterator { m_Db: m_Db.clone(), m_Iter })
    }

    /// The one with this id
    pub fn new(csra_db: &Arc<CCSraDb>, seq_id: &CSeq_id_Handle) -> Option<Self> {
        Some(CCSraRefSeqIterator { m_Iter: *csra_db.m_RefMapBySeq_id.get(seq_id)?, m_Db: csra_db.clone() })
    }

    fn get_info(&self) -> &SRefInfo {
        &self.m_Db.m_RefList[self.m_Iter]
    }

    pub fn get_ref_seq_id_handle(&self) -> &CSeq_id_Handle {
        &self.get_info().m_Seq_id_Handle
    }

    pub fn get_ref_seq_ids(&self) -> &[CSeq_id] {
        &self.get_info().m_Seq_ids
    }

    /// `m_SeqId`: the id as it is in the run
    pub fn get_ref_seq_id(&self) -> &string {
        &self.get_info().m_SeqId
    }

    pub fn get_seq_length(&self) -> R<TSeqPos> {
        let info = self.get_info();
        if info.m_SeqLength.load(Relaxed) == kInvalidSeqPos {
            self.m_Db.x_calc_seq_length(info)?;
        }
        Ok(info.m_SeqLength.load(Relaxed))
    }

    /// `GetRefBioseq(eOmitData)`: the sequence without its bases
    pub fn get_ref_bioseq(&self) -> R<CBioseq> {
        let info = self.get_info();
        let mut seq = CBioseq { id: info.m_Seq_ids.clone(), ..Default::default() };
        let csra_path = &self.m_Db.m_CSraPath;
        if CVPath::is_plain_accession(csra_path) {
            let title = STR!(&info.m_Name, " - reference sequence from ShortRead RUN ", csra_path);
            seq.descr = Some(CSeq_descr(vec![CSeqdesc::e_Title(title)]));
        }
        let inst = &mut seq.inst;
        inst.repr = CSeq_inst::eRepr_delta;
        inst.mol = CSeq_inst::eMol_na;
        inst.length = Some(self.get_seq_length()?);
        inst.topology = Some(if info.m_Circular { CSeq_inst::eTopology_circular } else { CSeq_inst::eTopology_linear });
        let literals = self.get_ref_literals(0..TSeqPos::MAX, false)?;
        if !literals.is_empty() {
            inst.ext = Some(CSeq_ext::e_Delta(CDelta_ext(literals.into_iter().map(CDelta_seq::e_Literal).collect())));
        }
        Ok(seq)
    }

    /// `GetRefLiterals`: the segments from the one at the start of the range
    pub fn get_ref_literals(&self, range: Range<TSeqPos>, load: bool) -> R<Vec<CSeq_literal>> {
        let info = self.get_info();
        let mut literals = vec![];
        let mut segment_len = self.m_Db.m_RowSize;
        let ref_ = self.m_Db.get_ref()?;
        for row in info.m_RowFirst + (range.start / segment_len) as TVDBRowId..=info.m_RowLast {
            let pos = ((row - info.m_RowFirst) as TSeqPos).wrapping_mul(segment_len);
            if pos >= range.end {
                break;
            }
            if row == info.m_RowLast {
                segment_len = ref_.SEQ_LEN(row)?.value()?;
            }
            let mut literal = CSeq_literal { length: segment_len, ..Default::default() };
            if load {
                literal.seq_data = Some(CSeq_data::e_Iupacna(CIUPACna(ref_.READ(row)?.data().to_vec())));
            }
            literals.push(literal);
        }
        self.m_Db.m_Ref.put(ref_);
        Ok(literals)
    }
}

/// `CCSraShortReadIterator`: a read, or the reads of some spots
pub struct CCSraShortReadIterator {
    m_Db: Arc<CCSraDb>,
    /// VDB sequence table accessor; there until this is dropped
    m_Seq: Option<SSeqTableCursor>,
    m_SpotId: TVDBRowId,
    m_MaxSpotId: TVDBRowId,
    m_ReadId: u32,
    m_MaxReadId: u32,
    m_IncludeTechnicalReads: bool,
    m_ClipByQuality: bool,
    /// whether it points to a read
    m_Valid: bool,
}

impl Drop for CCSraShortReadIterator {
    fn drop(&mut self) {
        if let Some(seq) = self.m_Seq.take() {
            self.m_Db.m_Seq.put(seq);
        }
    }
}

impl CCSraShortReadIterator {
    /// `x_Init`
    fn x_init(csra_db: &Arc<CCSraDb>) -> R<Self> {
        let seq = csra_db.get_seq()?;
        let range = seq.READ_LEN.get_row_id_range(&seq.m_Cursor)?;
        let m_MaxSpotId = range.0.wrapping_add(range.1 as i64).wrapping_sub(1);
        Ok(CCSraShortReadIterator {
            m_Db: csra_db.clone(),
            m_Seq: Some(seq),
            m_SpotId: range.0,
            m_MaxSpotId,
            m_ReadId: 1,
            m_MaxReadId: 0,
            m_IncludeTechnicalReads: s_get_include_technical_reads()?,
            m_ClipByQuality: s_get_clip_by_quality()?,
            m_Valid: range.0 <= m_MaxSpotId,
        })
    }

    /// All reads
    pub fn all(csra_db: &Arc<CCSraDb>) -> R<Self> {
        let mut it = Self::x_init(csra_db)?;
        if it.m_Valid {
            it.x_get_max_read_id()?;
            it.x_settle(false)?;
        }
        Ok(it)
    }

    /// The reads from that spot on. If it has none there are none.
    pub fn from_spot(csra_db: &Arc<CCSraDb>, spot_id: TVDBRowId) -> R<Self> {
        let mut it = Self::x_init(csra_db)?;
        it.m_SpotId = spot_id;
        it.m_ReadId = 1;
        if spot_id < 1 || spot_id > it.m_MaxSpotId {
            it.m_Valid = false;
            return Ok(it);
        }
        it.x_get_max_read_id()?;
        // settle within single spot id
        it.x_settle(true)?;
        Ok(it)
    }

    /// The read
    pub fn from_read(csra_db: &Arc<CCSraDb>, spot_id: TVDBRowId, read_id: u32) -> R<Self> {
        let mut it = Self::x_init(csra_db)?;
        it.m_SpotId = spot_id;
        it.m_ReadId = read_id;
        it.m_Valid = false;
        if spot_id < 1 || spot_id > it.m_MaxSpotId {
            return Ok(it);
        }
        it.x_get_max_read_id()?;
        it.m_Valid = it.m_ReadId <= it.m_MaxReadId && it.x_valid_read()?;
        Ok(it)
    }

    pub fn set_last_spot_id(&mut self, spot_id: TVDBRowId) {
        self.m_MaxSpotId = self.m_MaxSpotId.min(spot_id);
    }

    pub fn is_valid(&self) -> bool {
        self.m_Valid
    }

    /// `x_Next`
    pub fn next(&mut self) -> R<()> {
        self.m_ReadId += 1;
        self.x_settle(false)
    }

    fn seq(&self) -> &SSeqTableCursor {
        self.m_Seq.as_ref().expect("the cursor is there until the end")
    }

    fn x_get_max_read_id(&mut self) -> R<()> {
        self.m_MaxReadId = self.seq().READ_TYPE(self.m_SpotId)?.size() as u32;
        Ok(())
    }

    fn x_valid_read(&self) -> R<bool> {
        if !self.m_IncludeTechnicalReads && self.is_technical_read()? {
            // skip non-biological reads
            return Ok(false);
        }
        // skip empty reads
        Ok(!self.get_read_range()?.is_empty())
    }

    fn x_settle(&mut self, single_spot: bool) -> R<()> {
        loop {
            if self.m_ReadId > self.m_MaxReadId {
                if single_spot {
                    self.m_Valid = false;
                    return Ok(());
                }
                // next spot
                self.m_ReadId = 1;
                self.m_SpotId += 1;
                if self.m_SpotId > self.m_MaxSpotId {
                    // no more reads
                    self.m_MaxReadId = 0;
                    self.m_Valid = false;
                    return Ok(());
                }
                self.x_get_max_read_id()?;
            } else {
                if self.x_valid_read()? {
                    // found
                    self.m_Valid = true;
                    return Ok(());
                }
                // next read
                self.m_ReadId += 1;
            }
        }
    }

    fn x_index(&self) -> usize {
        self.m_ReadId.wrapping_sub(1) as usize
    }

    pub fn get_spot_id(&self) -> TVDBRowId {
        self.m_SpotId
    }

    pub fn is_technical_read(&self) -> R<bool> {
        let type_ = self.seq().READ_TYPE(self.m_SpotId)?.get(self.x_index())?;
        Ok(type_ & (SRA_READ_TYPE_TECHNICAL | SRA_READ_TYPE_BIOLOGICAL) == SRA_READ_TYPE_TECHNICAL)
    }

    /// `GetClipQualityLeft`
    fn get_clip_quality_left(&self) -> R<TSeqPos> {
        let seq = self.seq();
        Ok(if !self.m_Db.m_IsCSRA { seq.TRIM_START(self.m_SpotId)?.value()? } else { seq.READ_START(self.m_SpotId)?.get(self.x_index())? } as TSeqPos)
    }

    /// `GetClipQualityLength`
    fn get_clip_quality_length(&self) -> R<TSeqPos> {
        let seq = self.seq();
        if !self.m_Db.m_IsCSRA { seq.TRIM_LEN(self.m_SpotId)?.value() } else { seq.READ_LEN(self.m_SpotId)?.get(self.x_index()) }
    }

    /// `GetReadRange(eDefaultClip)`
    fn get_read_range(&self) -> R<Range<TSeqPos>> {
        let len = self.seq().READ_LEN(self.m_SpotId)?.get(self.x_index())?;
        if len == 0 {
            return Ok(0..0);
        }
        let mut pos = self.seq().READ_START(self.m_SpotId)?.get(self.x_index())? as TSeqPos;
        let mut end = pos.wrapping_add(len);
        if !self.m_Db.m_IsCSRA && self.m_ClipByQuality {
            let trim_pos = self.get_clip_quality_left()?;
            pos = pos.max(trim_pos);
            let trim_len = self.get_clip_quality_length()?;
            end = end.min(trim_pos.wrapping_add(trim_len));
        }
        Ok(pos..end)
    }

    /// `GetShortLen`
    pub fn get_short_len(&self) -> R<TSeqPos> {
        let range = self.get_read_range()?;
        Ok(range.end.saturating_sub(range.start))
    }

    /// `GetReadData(eDefaultClip)`
    pub fn get_read_data(&self) -> R<string> {
        let range = self.get_read_range()?;
        let read = self.seq().READ(self.m_SpotId)?;
        // `CTempString::substr`
        let start = (range.start as usize).min(read.size());
        let end = (range.end as usize).clamp(start, read.size());
        Ok(read.data()[start..end].to_vec())
    }

    /// `x_GetQualityGraph`
    fn x_get_quality_graph(&self, range: Range<TSeqPos>) -> R<CSeq_graph> {
        let size = range.end.saturating_sub(range.start);
        let qual = self.seq().QUALITY(self.m_SpotId)?;
        let values = (range.start..range.end).map(|i| qual.get(i as usize)).collect::<R<Vec<u8>>>()?;
        // the values are signed characters in the original
        let min = values.iter().fold(i8::MAX, |min, q| min.min(*q as i8));
        let max = values.iter().fold(0, |max, q| max.max(*q as i8));
        Ok(CSeq_graph {
            title: Some("Phred Quality".into()),
            loc: CSeq_loc::from_interval(&self.get_short_seq_id(), 0, size.wrapping_sub(1), eNa_strand_unknown),
            numval: size,
            graph: CSeq_graph_C_Graph::e_Byte(CByte_graph { max: max as i32, min: min as i32, axis: 0, values }),
            ..Default::default()
        })
    }

    /// `GetQualityGraphAnnot()`
    pub fn get_quality_graph_annot(&self) -> R<CSeq_annot> {
        Ok(CSeq_annot { data: CSeq_annot_C_Data::e_Graph(vec![self.x_get_quality_graph(self.get_read_range()?)?]), ..Default::default() })
    }

    pub fn get_short_seq_id(&self) -> CSeq_id {
        self.m_Db.make_short_read_id(self.m_SpotId, self.m_ReadId)
    }

    /// `GetShortBioseq(fDefaultBioseqFlags)`
    pub fn get_short_bioseq(&self) -> R<CBioseq> {
        let mut seq = CBioseq { id: vec![self.get_short_seq_id()], ..Default::default() };
        if self.seq().NAME.exists() {
            let name = self.seq().NAME(self.m_SpotId)?;
            if name.size() != 0 {
                seq.descr = Some(CSeq_descr(vec![CSeqdesc::e_Title(name.data().to_vec())]));
            }
        }
        let inst = &mut seq.inst;
        inst.repr = CSeq_inst::eRepr_raw;
        inst.mol = CSeq_inst::eMol_na;
        let data = self.get_read_data()?;
        inst.length = Some(data.len() as TSeqPos);
        inst.seq_data = Some(CSeq_data::e_Iupacna(CIUPACna(data)));
        Ok(seq)
    }
}
