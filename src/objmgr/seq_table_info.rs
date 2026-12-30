//! objmgr/seq_table_info: features in the rows of a Seq-table.
//!
//! Left out: finding of columns by id or name, which only callers of the toolkit do, and the filter on quality bits, which
//! nothing here sets.
use super::objmgr_exception::CAnnotException;
use super::seq_table_setters::*;
use super::tse_info::SAnnotObject_Index;
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::*;
use crate::objects::seqtable::seq_table_column::{CColumnCache, ERowValue};
use crate::objects::seqtable::seq_table_multi_data::CMultiValue;
use crate::objects::seqtable::seq_table_single_data::CSingleValue;
use crate::objects::*;
use crate::serial::CUnassignedMember;
use crate::serial::objectinfo::EPrimitiveValue;
use crate::util::range::TSeqRange;
use crate::{NCBI_THROW, STR};
use std::sync::Arc;

const NCBI_ERRCODE_ObjMgr_SeqTable: i32 = 1213;

/// information about Seq-table column
#[derive(Clone)]
pub struct CSeqTableColumnInfo {
    m_Column: *const CSeqTable_column,
    m_Cache: Arc<CColumnCache>,
}

impl CSeqTableColumnInfo {
    /// The column must live as long as this.
    fn new(column: &CSeqTable_column) -> Self {
        CSeqTableColumnInfo { m_Column: column, m_Cache: Arc::default() }
    }

    pub fn get(&self) -> &CSeqTable_column {
        unsafe { &*self.m_Column }
    }

    fn is_singular(&self) -> bool {
        let col = self.get();
        col.default.is_some() && col.data.is_none() && col.sparse.is_none()
    }

    fn is_set(&self, row: usize) -> Result<bool, CException> {
        self.get().is_set(row, &self.m_Cache)
    }

    fn get_value<V: CMultiValue + CSingleValue>(&self, row: usize) -> Result<Option<V>, CException> {
        self.get().try_get_value(row, &self.m_Cache)
    }

    fn get_bool(&self, row: usize) -> Result<bool, CException> {
        Ok(self.get_value(row)? == Some(true))
    }

    fn get_string_ptr(&self, row: usize) -> Result<Option<&string>, CException> {
        self.get().get_string_ptr(row, &self.m_Cache)
    }

    fn get_seq_id(&self, row: usize) -> Result<Option<&CSeq_id>, CException> {
        self.get().get_seq_id(row, &self.m_Cache)
    }

    fn get_seq_loc(&self, row: usize) -> Result<Option<&CSeq_loc>, CException> {
        self.get().get_seq_loc(row, &self.m_Cache)
    }

    /// `UpdateSeq_loc(loc, data, setter)`, `UpdateSeq_feat(feat, data, setter)` of a single value. A location takes neither
    /// bits nor bytes.
    fn x_update_single(data: &CSeqTable_single_data, is_feat: bool, set: &mut dyn FnMut(EPrimitiveValue) -> Result<(), CException>) -> Result<(), CException> {
        match data {
            CSeqTable_single_data::e_Bit(x) if is_feat => set(EPrimitiveValue::Int4(*x as i32)),
            CSeqTable_single_data::e_Int(x) => set(EPrimitiveValue::Int4(*x)),
            CSeqTable_single_data::e_Int8(x) => set(EPrimitiveValue::Int8(*x)),
            CSeqTable_single_data::e_Real(x) => set(EPrimitiveValue::Double(*x)),
            CSeqTable_single_data::e_String(x) => set(EPrimitiveValue::String(x)),
            CSeqTable_single_data::e_Bytes(x) if is_feat => set(EPrimitiveValue::OctetString(x)),
            _ => {
                let msg = STR!("Bad field data type: ", (data.which() as i32).to_string());
                err_post_x(NCBI_ERRCODE_ObjMgr_SeqTable, if is_feat { 2 } else { 1 }, eDiag_Error, &msg);
                Ok(())
            }
        }
    }

    /// The same of one of many values; false if there is none in this place.
    fn x_update_multi(&self, data: &CSeqTable_multi_data, index: usize, is_feat: bool, set: &mut dyn FnMut(EPrimitiveValue) -> Result<(), CException>) -> Result<bool, CException> {
        use CSeqTable_multi_data_E_Choice::*;
        let cache = &self.m_Cache.m_Data;
        let value = match data.get_value_type() {
            e_Int => i32::try_get_value(data, index, cache)?.map(EPrimitiveValue::Int4),
            e_Int8 => i64::try_get_value(data, index, cache)?.map(EPrimitiveValue::Int8),
            e_Real => data.try_get_real(index, cache)?.map(EPrimitiveValue::Double),
            e_String => data.get_string_ptr(index)?.map(EPrimitiveValue::String),
            e_Bytes if is_feat => data.get_bytes_ptr(index)?.map(EPrimitiveValue::OctetString),
            _ => {
                let msg = STR!("Bad field data type: ", (data.which() as i32).to_string());
                err_post_x(NCBI_ERRCODE_ObjMgr_SeqTable, if is_feat { 7 } else { 4 }, eDiag_Error, &msg);
                return Ok(true);
            }
        };
        match value {
            Some(value) => set(value).map(|_| true),
            None => Ok(false),
        }
    }

    /// `UpdateSeq_loc(loc, row, setter)`, `UpdateSeq_feat(feat, row, setter)`
    fn x_update(&self, row: usize, is_feat: bool, set: &mut dyn FnMut(EPrimitiveValue) -> Result<(), CException>) -> Result<(), CException> {
        let column = self.get();
        let index = match column.get_index(row, &self.m_Cache)? {
            ERowValue::Skipped(Some(sparse_other)) => return Self::x_update_single(sparse_other, is_feat, set),
            ERowValue::Skipped(None) => return Ok(()),
            ERowValue::Index(index) => index,
        };
        if let Some(data) = &column.data
            && self.x_update_multi(data, index, is_feat, set)?
        {
            return Ok(());
        }
        if let Some(default) = &column.default {
            Self::x_update_single(default, is_feat, set)
        } else if column.data.is_none() {
            // no multi or single data -> no value, but we need to touch the field
            set(EPrimitiveValue::Int4(0))
        } else {
            Ok(())
        }
    }
}

/// The columns of a location
pub struct CSeqTableLocColumns {
    m_FieldName: &'static str,
    m_BaseValue: i32,
    m_Is_set: bool,
    m_Is_real_loc: bool,
    m_Is_simple: bool,
    m_Is_probably_simple: bool,
    m_Is_simple_point: bool,
    m_Is_simple_interval: bool,
    m_Is_simple_whole: bool,
    m_Loc: Option<CSeqTableColumnInfo>,
    m_Id: Option<CSeqTableColumnInfo>,
    m_Gi: Option<CSeqTableColumnInfo>,
    m_From: Option<CSeqTableColumnInfo>,
    m_To: Option<CSeqTableColumnInfo>,
    m_Strand: Option<CSeqTableColumnInfo>,
    m_ExtraColumns: Vec<(CSeqTableColumnInfo, CSeqTableSetLocField)>,
    m_DefaultIdHandle: Option<CSeq_id_Handle>,
}

impl CSeqTableLocColumns {
    fn new(m_FieldName: &'static str, m_BaseValue: i32) -> Self {
        CSeqTableLocColumns {
            m_FieldName,
            m_BaseValue,
            m_Is_set: false,
            m_Is_real_loc: false,
            m_Is_simple: false,
            m_Is_probably_simple: false,
            m_Is_simple_point: false,
            m_Is_simple_interval: false,
            m_Is_simple_whole: false,
            m_Loc: None,
            m_Id: None,
            m_Gi: None,
            m_From: None,
            m_To: None,
            m_Strand: None,
            m_ExtraColumns: vec![],
            m_DefaultIdHandle: None,
        }
    }

    pub fn is_set(&self) -> bool {
        self.m_Is_set
    }

    pub fn is_real_loc(&self) -> bool {
        self.m_Is_real_loc
    }

    fn x_throw<T>(msg: string) -> Result<T, CException> {
        NCBI_THROW!(CAnnotException, eBadLocation, msg)
    }

    fn set_column(&mut self, field: fn(&mut Self) -> &mut Option<CSeqTableColumnInfo>, column: &CSeqTable_column) -> Result<bool, CException> {
        if field(self).is_some() {
            return Self::x_throw(STR!("Duplicate ", self.m_FieldName, " column"));
        }
        *field(self) = Some(CSeqTableColumnInfo::new(column));
        self.m_Is_set = true;
        Ok(true)
    }

    fn add_extra_column(&mut self, column: &CSeqTable_column, setter: CSeqTableSetLocField) -> Result<bool, CException> {
        self.m_ExtraColumns.push((CSeqTableColumnInfo::new(column), setter));
        self.m_Is_set = true;
        Ok(true)
    }

    /// Whether the column is one of this location
    fn add_column(&mut self, column: &CSeqTable_column) -> Result<bool, CException> {
        type T = CSeqTable_column_info;
        let header = &column.header;
        if let Some(field_id) = header.field_id {
            let field = field_id.wrapping_sub(self.m_BaseValue).wrapping_add(T::eField_id_location);
            if !(T::eField_id_location..T::eField_id_product).contains(&field) {
                return Ok(false);
            }
            match field {
                T::eField_id_location => return self.set_column(|x| &mut x.m_Loc, column),
                T::eField_id_location_id => return self.set_column(|x| &mut x.m_Id, column),
                T::eField_id_location_gi => return self.set_column(|x| &mut x.m_Gi, column),
                T::eField_id_location_from => return self.set_column(|x| &mut x.m_From, column),
                T::eField_id_location_to => return self.set_column(|x| &mut x.m_To, column),
                T::eField_id_location_strand => return self.set_column(|x| &mut x.m_Strand, column),
                T::eField_id_location_fuzz_from_lim => return self.add_extra_column(column, CSeqTableSetLocField::FuzzFromLim),
                T::eField_id_location_fuzz_to_lim => return self.add_extra_column(column, CSeqTableSetLocField::FuzzToLim),
                _ => {}
            }
        }
        let Some(field) = &header.field_name else { return Ok(false) };
        if field == self.m_FieldName.as_bytes() {
            return self.set_column(|x| &mut x.m_Loc, column);
        }
        let Some(extra) = field.strip_prefix(self.m_FieldName.as_bytes()).and_then(|x| x.strip_prefix(b".")) else { return Ok(false) };
        if extra == b"id" || extra.ends_with(b".id") {
            self.set_column(|x| &mut x.m_Id, column)
        } else if extra == b"gi" || extra.ends_with(b".gi") {
            self.set_column(|x| &mut x.m_Gi, column)
        } else if extra == b"pnt.point" || extra == b"int.from" {
            self.set_column(|x| &mut x.m_From, column)
        } else if extra == b"int.to" {
            self.set_column(|x| &mut x.m_To, column)
        } else if extra == b"strand" || extra.ends_with(b".strand") {
            self.set_column(|x| &mut x.m_Strand, column)
        } else if extra == b"int.fuzz-from.lim" || extra == b"pnt.fuzz.lim" {
            self.add_extra_column(column, CSeqTableSetLocField::FuzzFromLim)
        } else if extra == b"int.fuzz-to.lim" {
            self.add_extra_column(column, CSeqTableSetLocField::FuzzToLim)
        } else {
            Ok(false)
        }
    }

    fn parse_defaults(&mut self) -> Result<(), CException> {
        if !self.m_Is_set {
            return Ok(());
        }
        let name = self.m_FieldName;
        if self.m_Loc.is_some() {
            self.m_Is_real_loc = true;
            if [&self.m_Id, &self.m_Gi, &self.m_From, &self.m_To, &self.m_Strand].iter().any(|x| x.is_some()) || !self.m_ExtraColumns.is_empty() {
                return Self::x_throw(STR!("Conflicting ", name, " columns"));
            }
            return Ok(());
        }
        match (&self.m_Id, &self.m_Gi) {
            (None, None) => return Self::x_throw(STR!("No ", name, ".id column")),
            (Some(_), Some(_)) => return Self::x_throw(STR!("Conflicting ", name, " columns")),
            (Some(id), None) => {
                if let Some(default) = &id.get().default {
                    self.m_DefaultIdHandle = Some(CSeq_id_Handle::get_handle(default.get_id()?));
                }
            }
            (None, Some(gi)) => {
                if let Some(default) = &gi.get().default {
                    self.m_DefaultIdHandle = Some(CSeq_id_Handle::get_handle(&CSeq_id::e_Gi(CSingleValue::get_value(default)?)));
                }
            }
        }

        if self.m_To.is_some() {
            // interval
            if self.m_From.is_none() {
                return Self::x_throw(STR!("column ", name, ".to without ", name, ".from"));
            }
            self.m_Is_simple_interval = true;
        } else if self.m_From.is_some() {
            // point
            self.m_Is_simple_point = true;
        } else {
            // whole
            if self.m_Strand.is_some() || !self.m_ExtraColumns.is_empty() {
                return Self::x_throw(STR!("extra columns in whole ", name));
            }
            self.m_Is_simple_whole = true;
        }
        if self.m_ExtraColumns.is_empty() {
            self.m_Is_simple = true;
        } else {
            self.m_Is_probably_simple = true;
        }
        Ok(())
    }

    pub fn get_loc(&self, row: usize) -> Result<&CSeq_loc, CException> {
        deref(deref(self.m_Loc.as_ref())?.get_seq_loc(row)?)
    }

    pub fn get_id(&self, row: usize) -> Result<Option<&CSeq_id>, CException> {
        self.m_Id.as_ref().map_or(Ok(None), |x| x.get_seq_id(row))
    }

    fn get_id_handle(&self, row: usize) -> Result<Option<CSeq_id_Handle>, CException> {
        if let Some(id) = &self.m_Id {
            if id.get().data.is_some()
                && let Some(id) = id.get_seq_id(row)?
            {
                return Ok(Some(CSeq_id_Handle::get_handle(id)));
            }
        } else if let Some(gi) = &self.m_Gi
            && gi.get().data.is_some()
            && let Some(gi) = gi.get_value(row)?
        {
            return Ok(Some(CSeq_id_Handle::get_handle(&CSeq_id::e_Gi(gi))));
        }
        Ok(self.m_DefaultIdHandle.clone())
    }

    fn x_get_int(column: &Option<CSeqTableColumnInfo>, row: usize) -> Result<Option<i32>, CException> {
        column.as_ref().map_or(Ok(None), |x| x.get_value(row))
    }

    pub fn get_from(&self, row: usize) -> Result<TSeqPos, CException> {
        Ok(Self::x_get_int(&self.m_From, row)?.unwrap_or(0) as TSeqPos)
    }

    pub fn get_range(&self, row: usize) -> Result<TSeqRange, CException> {
        let Some(from) = Self::x_get_int(&self.m_From, row)? else { return Ok(TSeqRange::get_whole()) };
        let to = Self::x_get_int(&self.m_To, row)?.unwrap_or(from);
        Ok(TSeqRange::new(from as TSeqPos, to as TSeqPos))
    }

    pub fn get_strand(&self, row: usize) -> Result<ENa_strand, CException> {
        Ok(Self::x_get_int(&self.m_Strand, row)?.unwrap_or(eNa_strand_unknown))
    }

    /// `UpdateSeq_loc`: the location in this row
    pub fn make_seq_loc(&self, row: usize) -> Result<CSeq_loc, CException> {
        if self.m_Loc.is_some() {
            return self.get_loc(row).cloned();
        }
        let id = match self.get_id(row)? {
            Some(id) => id.clone(),
            None => CSeq_id::e_Gi(self.m_Gi.as_ref().map_or(Ok(None), |x| x.get_value(row))?.unwrap_or(0)),
        };
        let mut loc = if let Some(from) = Self::x_get_int(&self.m_From, row)? {
            let strand = Self::x_get_int(&self.m_Strand, row)?.filter(|x| *x >= 0);
            match Self::x_get_int(&self.m_To, row)? {
                None => CSeq_loc::e_Pnt(CSeq_point { id, point: from as TSeqPos, strand, ..Default::default() }.into()),
                Some(to) => CSeq_loc::e_Int(CSeq_interval { id, from: from as TSeqPos, to: to as TSeqPos, strand, ..Default::default() }),
            }
        } else {
            CSeq_loc::e_Whole(id)
        };
        for (column, setter) in &self.m_ExtraColumns {
            column.x_update(row, false, &mut |value| setter.set(&mut loc, value))?;
        }
        Ok(loc)
    }

    /// The sequence, if there is one, and the range
    pub fn set_table_key_and_index(&self, row: usize, index: &mut SAnnotObject_Index) -> Result<(Option<CSeq_id_Handle>, TSeqRange), CException> {
        let handle = self.get_id_handle(row)?;
        let range = self.get_range(row)?;
        let strand = self.get_strand(row)?;
        index.m_Flags = 0;
        if strand == eNa_strand_unknown {
            index.m_Flags |= SAnnotObject_Index::fStrand_both;
        } else {
            if is_forward(strand) {
                index.m_Flags |= SAnnotObject_Index::fStrand_plus;
            }
            if is_reverse(strand) {
                index.m_Flags |= SAnnotObject_Index::fStrand_minus;
            }
        }
        let mut simple = self.m_Is_simple;
        if !simple && self.m_Is_probably_simple {
            simple = true;
            for (column, _) in &self.m_ExtraColumns {
                if column.is_set(row)? {
                    simple = false;
                    break;
                }
            }
        }
        if simple {
            index.m_Flags |= if self.m_Is_simple_interval {
                SAnnotObject_Index::fLocation_Interval
            } else if self.m_Is_simple_point {
                SAnnotObject_Index::fLocation_Point
            } else {
                SAnnotObject_Index::fLocation_Whole
            };
        }
        Ok((handle, range))
    }
}

pub struct CSeqTableInfo {
    m_Seq_table: *const CSeq_table,
    m_IsFeatTable: bool,
    m_IsSorted: bool,
    m_Disabled: Option<CSeqTableColumnInfo>,
    m_Location: CSeqTableLocColumns,
    m_Product: CSeqTableLocColumns,
    m_Partial: Option<CSeqTableColumnInfo>,
    m_ExtraColumns: Vec<(CSeqTableColumnInfo, CSeqTableSetFeatField)>,
    m_TableLocation: Option<CSeq_loc>,
    m_SortedMaxLength: TSeqPos,
}

// The pointers are into the table, which nobody changes.
unsafe impl Send for CSeqTableInfo {}
unsafe impl Sync for CSeqTableInfo {}

impl CSeqTableInfo {
    fn is_good_feat_table(table: &CSeq_table) -> bool {
        if table.feat_type <= CSeqFeatData_E_Choice::e_not_set as i32 || table.feat_type >= CSeqFeatData_E_Choice::e_Variation as i32 + 1 {
            return false; // not a feature table
        }
        if let Some(subtype) = table.feat_subtype
            && (subtype <= CSeqFeatData::eSubtype_bad as i32 || subtype >= CSeqFeatData::eSubtype_max as i32)
        {
            return false; // bad subtype
        }
        true
    }

    /// The table must live as long as this.
    pub fn new(feat_table: &CSeq_table) -> Result<Self, CException> {
        let mut ret = CSeqTableInfo {
            m_Seq_table: feat_table,
            m_IsFeatTable: Self::is_good_feat_table(feat_table),
            m_IsSorted: false,
            m_Disabled: None,
            m_Location: CSeqTableLocColumns::new("loc", CSeqTable_column_info::eField_id_location),
            m_Product: CSeqTableLocColumns::new("product", CSeqTable_column_info::eField_id_product),
            m_Partial: None,
            m_ExtraColumns: vec![],
            m_TableLocation: None,
            m_SortedMaxLength: 0,
        };
        ret.x_initialize(feat_table)?;
        Ok(ret)
    }

    fn x_set_once(field: &mut Option<CSeqTableColumnInfo>, col: &CSeqTable_column, msg: &str) -> Result<(), CException> {
        if field.is_some() {
            NCBI_THROW!(CAnnotException, eOtherError, msg);
        }
        *field = Some(CSeqTableColumnInfo::new(col));
        Ok(())
    }

    fn x_initialize(&mut self, feat_table: &CSeq_table) -> Result<(), CException> {
        type T = CSeqTable_column_info;
        const kDuplicatePartial: &str = "Duplicate partial column";
        for col in &feat_table.columns {
            let header = &col.header;
            if header.field_name.as_deref() == Some(b"Seq-table location") {
                if self.m_TableLocation.is_some() {
                    err_post(eDiag_Error, b"Duplicate 'Seq-table location' column");
                }
                match CSeqTableColumnInfo::new(col).get_seq_loc(0) {
                    Ok(loc) => self.m_TableLocation = loc.cloned(),
                    Err(e) => ncbi_report_exception_x(0, 0, "Bad 'Seq-table location' column", &e),
                }
            }
            if !self.is_feat_table() {
                continue;
            }
            if self.m_Location.add_column(col)? || self.m_Product.add_column(col)? {
                continue;
            }
            let get_field_name = || CUnassignedMember::get(&header.field_name, "CSeqTable_column_info::GetField_name()", "NCBI-SeqTable::SeqTable-column-info.field-name");
            let mut setter = None;
            if let Some(id) = header.field_id {
                match id {
                    T::eField_id_partial => {
                        Self::x_set_once(&mut self.m_Partial, col, kDuplicatePartial)?;
                        continue;
                    }
                    T::eField_id_comment => setter = Some(CSeqTableSetFeatField::Comment),
                    T::eField_id_data_imp_key => setter = Some(CSeqTableSetFeatField::DataImpKey),
                    T::eField_id_data_region => setter = Some(CSeqTableSetFeatField::DataRegion),
                    T::eField_id_ext_type => setter = Some(CSeqTableSetFeatField::ExtType),
                    T::eField_id_ext => setter = Some(CSeqTableSetFeatField::new_ext(get_field_name()?)?),
                    T::eField_id_dbxref => setter = Some(CSeqTableSetFeatField::new_dbxref(get_field_name()?)),
                    T::eField_id_qual => setter = Some(CSeqTableSetFeatField::new_qual(get_field_name()?)),
                    _ if header.field_name.is_none() => {
                        err_post_x(NCBI_ERRCODE_ObjMgr_SeqTable, 8, eDiag_Error, &STR!("SeqTable-column-info.field-id = ", id.to_string()));
                        continue;
                    }
                    _ => {}
                }
            } else if header.field_name.is_none() {
                err_post_x(NCBI_ERRCODE_ObjMgr_SeqTable, 9, eDiag_Error, b"SeqTable-column-info: neither field-id nor field-name is set");
                continue;
            }
            if setter.is_none()
                && let Some(name) = &header.field_name
            {
                setter = match &name[..] {
                    b"" => {
                        err_post_x(NCBI_ERRCODE_ObjMgr_SeqTable, 10, eDiag_Error, b"SeqTable-column-info.field-name is empty");
                        continue;
                    }
                    [b'E', ..] => Some(CSeqTableSetFeatField::new_ext(name)?),
                    [b'D', ..] => Some(CSeqTableSetFeatField::new_dbxref(name)),
                    [b'Q', ..] => Some(CSeqTableSetFeatField::new_qual(name)),
                    b"partial" => {
                        Self::x_set_once(&mut self.m_Partial, col, kDuplicatePartial)?;
                        continue;
                    }
                    b"disabled" => {
                        Self::x_set_once(&mut self.m_Disabled, col, "Duplicate disabled column ")?;
                        continue;
                    }
                    // already processed above
                    b"Seq-table location" => continue,
                    b"Sorted, max length" => {
                        if self.m_SortedMaxLength != 0 {
                            err_post(eDiag_Error, b"Duplicate 'Sorted, max length' column");
                        }
                        match CSeqTableColumnInfo::new(col).get_value::<i32>(0) {
                            Ok(Some(value)) => self.m_SortedMaxLength = value as TSeqPos,
                            Ok(None) => {}
                            Err(e) => ncbi_report_exception_x(0, 0, "Bad 'Sorted, max length' column", &e),
                        }
                        continue;
                    }
                    name => CSeqTableSetFeatField::new_any(name),
                };
            }
            if let Some(setter) = setter {
                self.m_ExtraColumns.push((CSeqTableColumnInfo::new(col), setter));
            }
        }
        if self.is_feat_table() {
            self.m_Location.parse_defaults()?;
            self.m_Product.parse_defaults()?;
        }
        self.m_IsSorted = self.x_is_sorted();
        if !self.m_IsSorted {
            self.m_SortedMaxLength = 0;
        }
        Ok(())
    }

    fn x_is_sorted(&self) -> bool {
        // 1. no product
        // 2. location has singular Seq-id
        // 3. location is either simple interval or simple point
        // 4. has whole table location that is Seq-interval
        // 5. sorted max length information is present, and has suitable value
        let loc = &self.m_Location;
        if self.m_Product.is_set() || !loc.is_set() || loc.is_real_loc() || !loc.m_Id.as_ref().is_some_and(|x| x.is_singular()) {
            return false;
        }
        if !loc.m_Is_simple || !(loc.m_Is_simple_point || loc.m_Is_simple_interval) {
            return false;
        }
        let Some(CSeq_loc::e_Int(int)) = &self.m_TableLocation else { return false };
        self.m_SortedMaxLength != 0 && self.m_SortedMaxLength <= int.get_length() / 16
    }

    /// `UpdateSeq_feat`: the feature in this row; if there is an exception, the feature has what was set before
    pub fn update_seq_feat(&self, row: usize, feat: &mut CSeq_feat) -> Result<(), CException> {
        if self.m_Location.is_set() {
            feat.location = self.m_Location.make_seq_loc(row)?;
        }
        if self.m_Product.is_set() {
            feat.product = Some(self.m_Product.make_seq_loc(row)?);
        }
        if let Some(partial) = &self.m_Partial
            && let Some(val) = partial.get_value(row)?
        {
            feat.partial = Some(val);
        }
        for (column, setter) in &self.m_ExtraColumns {
            column.x_update(row, true, &mut |value| setter.set(feat, value))?;
        }
        Ok(())
    }

    /// The columns named "Q.." with their values
    fn x_get_labels(&self) -> impl Iterator<Item = (&CSeqTableColumnInfo, &string)> {
        self.m_ExtraColumns.iter().filter_map(|(col, _)| Some((col, col.get().header.field_name.as_ref()?))).filter(|x| x.1.first() == Some(&b'Q'))
    }

    pub fn has_label(&self) -> bool {
        self.x_get_labels().next().is_some()
    }

    pub fn get_label(&self, index: usize) -> Result<string, CException> {
        let mut str = string::new();
        for (col, name) in self.x_get_labels() {
            str.push(if str.is_empty() { b'/' } else { b' ' });
            str.extend(name.get(2..).unwrap_or_default());
            if let Some(value) = col.get_string_ptr(index)?
                && !value.is_empty()
            {
                str.push(b'=');
                str.extend(value);
            }
        }
        Ok(str)
    }

    pub fn is_feat_table(&self) -> bool {
        self.m_IsFeatTable
    }

    pub fn get_num_rows(&self) -> usize {
        unsafe { &*self.m_Seq_table }.num_rows.max(0) as usize
    }

    pub fn get_table_location(&self) -> Option<&CSeq_loc> {
        self.m_TableLocation.as_ref()
    }

    pub fn get_sorted_max_length(&self) -> TSeqPos {
        self.m_SortedMaxLength
    }

    pub fn is_sorted(&self) -> bool {
        self.m_IsSorted
    }

    /// `GetType`: a subtype has a type of its own
    pub fn get_type(&self) -> (CSeqFeatData_E_Choice, CSeqFeatData_ESubtype) {
        let table = unsafe { &*self.m_Seq_table };
        match table.feat_subtype {
            Some(subtype) => (CSeqFeatData::get_type_from_subtype(subtype as CSeqFeatData_ESubtype), subtype as CSeqFeatData_ESubtype),
            None => (super::tse_chunk_info::s_get_feat_type(table.feat_type), CSeqFeatData::eSubtype_any),
        }
    }

    pub fn get_location(&self) -> &CSeqTableLocColumns {
        &self.m_Location
    }

    pub fn get_product(&self) -> &CSeqTableLocColumns {
        &self.m_Product
    }

    pub fn row_is_disabled(&self, row: usize) -> Result<bool, CException> {
        self.m_Disabled.as_ref().map_or(Ok(false), |x| x.get_bool(row))
    }

    pub fn is_partial(&self, row: usize) -> Result<bool, CException> {
        self.m_Partial.as_ref().map_or(Ok(false), |x| x.get_bool(row))
    }
}
