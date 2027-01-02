//! objmgr/impl/snp_info, objmgr/snp_annot_info: variations in a compact table, instead of features.
//!
//! Left out: `Reset`, statistics, and what the table is written to and read from the cache with.
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::*;
use crate::util::range::TSeqRange;
use std::collections::BTreeMap;
use std::sync::{Arc, OnceLock};

const kId_variation: &[u8] = b"variation";
const kId_allele: &[u8] = b"allele";
const kId_replace: &[u8] = b"replace";
const kId_dbSnpSynonymyData: &[u8] = b"dbSnpSynonymyData";
const kId_dbSnpQAdata: &[u8] = b"dbSnpQAdata";
const kId_weight: &[u8] = b"weight";
const kId_QualityCodes: &[u8] = b"QualityCodes";
const kId_Extra: &[u8] = b"Extra";
const kVal_1: &[u8] = b"1";
const kId_dbSNP: &[u8] = b"dbSNP";

const kMax_CommentLength: usize = 65530;
const kMax_AlleleLength: usize = 32;

/// type of SNP feature parsing result: stored in the table, or why not
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ESNP_Type {
    eSNP_Simple,
    eSNP_Bad_WrongMemberSet,
    eSNP_Bad_WrongTextId,
    eSNP_Complex_CommentTooBig,
    eSNP_Complex_CommentIndexOverflow,
    eSNP_Complex_LocationIsNotPoint,
    eSNP_Complex_LocationIsNotGi,
    eSNP_Complex_LocationGiIsBad,
    eSNP_Complex_LocationStrandIsBad,
    eSNP_Complex_IdCountTooLarge,
    eSNP_Complex_IdCountIsNotOne,
    eSNP_Complex_AlleleTooBig,
    eSNP_Complex_AlleleIndexOverflow,
    eSNP_Complex_AlleleCountTooLarge,
    eSNP_Complex_WeightBadValue,
    eSNP_Complex_WeightCountIsNotOne,
    eSNP_Complex_BadQAdata,
    eSNP_Complex_NoPlaceForQAdata,
    eSNP_Complex_QAdataIndexOverflow,
}
use ESNP_Type::*;

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;
const kMax_PositionDelta: TSeqPos = u8::MAX as TSeqPos;
const kNo_CommentIndex: u8 = u8::MAX;
const kMax_CommentIndex: usize = kNo_CommentIndex as usize - 1;
const fwWeightQual: u8 = 1 << 0;
const fwWeightExt: u8 = 1 << 1;
const fWeightFlagBits: u32 = 2;
const kMax_Weight: i32 = (u8::MAX >> fWeightFlagBits) as i32;
const kNo_ExtraIndex: u16 = u16::MAX;
const kMax_ExtraIndex: usize = kNo_ExtraIndex as usize - 1;
const kNo_QualityCodesIndex: u16 = u16::MAX;
const kMax_QualityCodesIndex: usize = kNo_QualityCodesIndex as usize - 1;
const kMax_AllelesCount: usize = 4;
const kNo_AlleleIndex: u16 = u16::MAX;
const kMax_AlleleIndex: usize = kNo_AlleleIndex as usize - 1;

// TFlags
const fPlusStrand: u8 = 1 << 1;
const fMinusStrand: u8 = 1 << 2;
const fFuzzLimTr: u8 = 1 << 3;
const fAlleleReplace: u8 = 1 << 4;
const fQualityCodesStr: u8 = 1 << 5;
const fQualityCodesOs: u8 = 1 << 6;
const fQualityCodesMask: u8 = fQualityCodesStr | fQualityCodesOs;

/// structure with SNP info
#[derive(Clone)]
pub struct SSNP_Info {
    m_ToPosition: TSeqPos,
    m_SNP_Id: i32,
    m_Flags: u8,
    m_PositionDelta: u8,
    m_CommentIndex: u8,
    m_Weight: u8,
    m_ExtraIndex: u16,
    m_QualityCodesIndex: u16,
    m_AllelesIndices: [u16; kMax_AllelesCount],
}

impl SSNP_Info {
    pub fn get_from(&self) -> TSeqPos {
        self.m_ToPosition.wrapping_sub(self.m_PositionDelta as TSeqPos)
    }

    pub fn get_to(&self) -> TSeqPos {
        self.m_ToPosition
    }

    pub fn plus_strand(&self) -> bool {
        self.m_Flags & fPlusStrand != 0
    }

    pub fn minus_strand(&self) -> bool {
        self.m_Flags & fMinusStrand != 0
    }

    pub fn no_more(&self, range: &TSeqRange) -> bool {
        self.get_to() >= (kInvalidSeqPos - kMax_PositionDelta).min(range.get_to_open()) + kMax_PositionDelta
    }

    pub fn not_this(&self, range: &TSeqRange) -> bool {
        self.get_from() >= range.get_to_open()
    }

    /// `HasAlleles`
    pub fn has_label(&self) -> bool {
        self.m_AllelesIndices[0] != kNo_AlleleIndex
    }

    /// parse the feature
    ///
    /// returns `eSNP_Simple` if the feature can be stored in the table, otherwise what makes it impossible
    fn parse_seq_feat(feat: &CSeq_feat, annot: &mut CSeq_annot_SNP_Info) -> Result<Self, ESNP_Type> {
        let mut ret = SSNP_Info {
            m_ToPosition: 0,
            m_SNP_Id: 0,
            m_Flags: 0,
            m_PositionDelta: 0,
            m_CommentIndex: kNo_CommentIndex,
            m_Weight: 0,
            m_ExtraIndex: kNo_ExtraIndex,
            m_QualityCodesIndex: 0,
            m_AllelesIndices: [kNo_AlleleIndex; kMax_AllelesCount],
        };

        let (CSeqFeatData::e_Imp(imp_feat), Some(qual), Some(dbxref)) = (&feat.data, &feat.qual, &feat.dbxref) else {
            return Err(eSNP_Bad_WrongMemberSet);
        };

        let mut alleles_count = 0;
        let mut qual_allele = false;
        let mut qual_replace = false;
        let mut weight_qual = false;
        let mut weight_ext = false;
        for gb_qual in qual {
            if alleles_count >= kMax_AllelesCount {
                return Err(eSNP_Complex_AlleleCountTooLarge);
            }
            let qual_id = &gb_qual.qual[..];
            let qual_val = &gb_qual.val[..];
            if qual_id == kId_replace {
                qual_replace = true;
            } else if qual_id == kId_weight {
                if weight_qual {
                    return Err(eSNP_Complex_WeightCountIsNotOne);
                }
                weight_qual = true;
                ret.m_Weight |= fwWeightQual;
                if qual_val == kVal_1 {
                    ret.m_Weight |= 1 << fWeightFlagBits;
                } else {
                    match NStr::string_to_int(qual_val, 0, 10) {
                        Ok(value @ 0..=kMax_Weight) => ret.m_Weight |= (value as u8) << fWeightFlagBits,
                        _ => return Err(eSNP_Complex_WeightBadValue),
                    }
                }
                continue;
            } else if qual_id == kId_allele {
                qual_allele = true;
            } else {
                return Err(eSNP_Bad_WrongTextId);
            }
            if qual_val.len() > kMax_AlleleLength {
                return Err(eSNP_Complex_AlleleTooBig);
            }
            let allele_index = annot.x_get_allele_index(qual_val);
            if allele_index == kNo_AlleleIndex {
                return Err(eSNP_Complex_AlleleIndexOverflow);
            }
            ret.m_AllelesIndices[alleles_count] = allele_index;
            alleles_count += 1;
        }
        if qual_replace && qual_allele {
            return Err(eSNP_Bad_WrongTextId);
        }
        if qual_replace {
            ret.m_Flags |= fAlleleReplace;
        }

        let mut have_snp_id = false;
        for dbtag in dbxref {
            if have_snp_id {
                return Err(eSNP_Complex_IdCountTooLarge);
            }
            if dbtag.db != kId_dbSNP {
                return Err(eSNP_Bad_WrongTextId);
            }
            ret.m_SNP_Id = match &dbtag.tag {
                CObject_id::e_Id(id) => *id,
                CObject_id::e_Str(str) => NStr::string_to_int(str, 0, 10).map_err(|_| eSNP_Bad_WrongMemberSet)?,
                CObject_id::e_not_set => return Err(eSNP_Bad_WrongMemberSet),
            };
            have_snp_id = true;
        }
        if !have_snp_id {
            return Err(eSNP_Complex_IdCountIsNotOne);
        }

        if feat.id.is_some()
            || feat.partial.is_some()
            || feat.except.is_some()
            || feat.product.is_some()
            || feat.title.is_some()
            || feat.cit.is_some()
            || feat.exp_ev.is_some()
            || feat.xref.is_some()
            || feat.pseudo.is_some()
            || feat.except_text.is_some()
            || imp_feat.loc.is_some()
            || imp_feat.descr.is_some()
        {
            return Err(eSNP_Bad_WrongMemberSet);
        }

        if imp_feat.key != kId_variation {
            return Err(eSNP_Bad_WrongTextId);
        }

        if let Some(ext) = &feat.ext {
            let CObject_id::e_Str(ext_id_str) = &ext.type_ else { return Err(eSNP_Bad_WrongTextId) };
            if ext_id_str == kId_dbSnpSynonymyData {
                if weight_qual {
                    return Err(eSNP_Complex_WeightCountIsNotOne);
                }
                for field in &ext.data {
                    if !matches!(&field.label, CObject_id::e_Str(str) if str == kId_weight) {
                        return Err(eSNP_Bad_WrongTextId);
                    }
                    if weight_ext {
                        return Err(eSNP_Complex_WeightCountIsNotOne);
                    }
                    weight_ext = true;
                    ret.m_Weight |= fwWeightExt;
                    match field.data {
                        CUser_field_C_Data::e_Int(value @ 0..=kMax_Weight) if field.num.is_none() => ret.m_Weight |= (value as u8) << fWeightFlagBits,
                        _ => return Err(eSNP_Complex_WeightBadValue),
                    }
                }
            } else if ext_id_str == kId_dbSnpQAdata {
                if ext.data.is_empty() {
                    return Err(eSNP_Complex_BadQAdata);
                }
                for field in &ext.data {
                    let CObject_id::e_Str(id) = &field.label else { return Err(eSNP_Bad_WrongTextId) };
                    if id == kId_Extra {
                        if ret.m_ExtraIndex != kNo_ExtraIndex {
                            return Err(eSNP_Complex_NoPlaceForQAdata);
                        }
                        let CUser_field_C_Data::e_Str(str) = &field.data else { return Err(eSNP_Complex_BadQAdata) };
                        let index = annot.m_Extra.get_index(str, kMax_ExtraIndex) as u16;
                        if index == kNo_ExtraIndex {
                            return Err(eSNP_Complex_QAdataIndexOverflow);
                        }
                        ret.m_ExtraIndex = index;
                    } else if id == kId_QualityCodes {
                        if ret.m_Flags & fQualityCodesMask != 0 {
                            return Err(eSNP_Complex_NoPlaceForQAdata);
                        }
                        let (qaflag, index) = match &field.data {
                            CUser_field_C_Data::e_Str(str) => (fQualityCodesStr, annot.m_QualityCodesStr.get_index(str, kMax_QualityCodesIndex) as u16),
                            CUser_field_C_Data::e_Os(os) => (fQualityCodesOs, annot.m_QualityCodesOs.get_index(os, kMax_QualityCodesIndex) as u16),
                            _ => return Err(eSNP_Complex_BadQAdata),
                        };
                        if index == kNo_QualityCodesIndex {
                            return Err(eSNP_Complex_QAdataIndexOverflow);
                        }
                        ret.m_Flags |= qaflag;
                        ret.m_QualityCodesIndex = index;
                    } else {
                        return Err(eSNP_Bad_WrongTextId);
                    }
                }
            } else {
                return Err(eSNP_Bad_WrongTextId);
            }
        }

        let strand_flag = |strand: Option<ENa_strand>| match strand {
            None => Ok(0),
            Some(eNa_strand_plus) => Ok(fPlusStrand),
            Some(eNa_strand_minus) => Ok(fMinusStrand),
            Some(_) => Err(eSNP_Complex_LocationStrandIsBad),
        };
        let id = match &feat.location {
            CSeq_loc::e_Pnt(point) => {
                ret.m_Flags |= strand_flag(point.strand)?;
                if let Some(fuzz) = &point.fuzz {
                    if !matches!(fuzz, CInt_fuzz::e_Lim(CInt_fuzz::eLim_tr)) {
                        return Err(eSNP_Bad_WrongMemberSet);
                    }
                    ret.m_Flags |= fFuzzLimTr;
                }
                ret.m_ToPosition = point.point;
                ret.m_PositionDelta = 0;
                &point.id
            }
            CSeq_loc::e_Int(interval) => {
                ret.m_Flags |= strand_flag(interval.strand)?;
                if interval.fuzz_from.is_some() || interval.fuzz_to.is_some() {
                    return Err(eSNP_Bad_WrongMemberSet);
                }
                ret.m_ToPosition = interval.to;
                let delta = interval.to.wrapping_sub(interval.from) as i32;
                if delta <= 0 || delta > kMax_PositionDelta as i32 {
                    return Err(eSNP_Complex_LocationIsNotPoint);
                }
                ret.m_PositionDelta = delta as u8;
                &interval.id
            }
            _ => return Err(eSNP_Complex_LocationIsNotPoint),
        };

        if let Some(comment) = &feat.comment {
            if comment.len() > kMax_CommentLength {
                return Err(eSNP_Complex_CommentTooBig);
            }
            ret.m_CommentIndex = annot.m_Comments.get_index(comment, kMax_CommentIndex) as u8;
            if ret.m_CommentIndex == kNo_CommentIndex {
                return Err(eSNP_Complex_CommentIndexOverflow);
            }
        }

        if !annot.x_check_id(id) {
            return Err(eSNP_Complex_LocationGiIsBad);
        }

        Ok(ret)
    }

    /// `CreateSeq_feat`, `x_UpdateSeq_featData`, `x_UpdateSeq_feat`
    fn create_seq_feat(&self, annot: &CSeq_annot_SNP_Info) -> Result<CSeq_feat, CException> {
        let mut feat = CSeq_feat { data: CSeqFeatData::e_Imp(CImp_feat { key: kId_variation.to_vec(), ..Default::default() }), ..Default::default() };
        if self.m_CommentIndex != kNo_CommentIndex {
            feat.comment = Some(annot.m_Comments.get_string(self.m_CommentIndex as usize).clone());
        }

        // allele
        let qual_str = if self.m_Flags & fAlleleReplace != 0 { kId_replace } else { kId_allele };
        let mut qual: Vec<CGb_qual> = self.x_alleles(annot).map(|val| CGb_qual { qual: qual_str.to_vec(), val: val.clone() }).collect();
        let weight = (self.m_Weight >> fWeightFlagBits) as i32;
        if self.m_Weight & fwWeightQual != 0 {
            // weight in qual
            qual.push(CGb_qual { qual: kId_weight.to_vec(), val: weight.to_string().into_bytes() });
        }
        feat.qual = Some(qual);

        let user_field = |label: &[u8], data| CUser_field { label: CObject_id::e_Str(label.to_vec()), num: None, data };
        let user_object = |type_: &[u8], data| Some(CUser_object { class: None, type_: CObject_id::e_Str(type_.to_vec()), data });
        if self.m_Weight & fwWeightExt != 0 {
            feat.ext = user_object(kId_dbSnpSynonymyData, vec![user_field(kId_weight, CUser_field_C_Data::e_Int(weight))]);
        } else if self.m_Flags & fQualityCodesMask != 0 || self.m_ExtraIndex != kNo_ExtraIndex {
            let mut data = vec![];
            if self.m_ExtraIndex != kNo_ExtraIndex {
                data.push(user_field(kId_Extra, CUser_field_C_Data::e_Str(annot.m_Extra.get_string(self.m_ExtraIndex as usize).clone())));
            }
            let index = self.m_QualityCodesIndex as usize;
            if self.m_Flags & fQualityCodesStr != 0 {
                data.push(user_field(kId_QualityCodes, CUser_field_C_Data::e_Str(annot.m_QualityCodesStr.get_string(index).clone())));
            } else if self.m_Flags & fQualityCodesOs != 0 {
                data.push(user_field(kId_QualityCodes, CUser_field_C_Data::e_Os(annot.m_QualityCodesOs.get_string(index))));
            }
            feat.ext = user_object(kId_dbSnpQAdata, data);
        }

        // snpid
        feat.dbxref = Some(vec![CDbtag { db: kId_dbSNP.to_vec(), tag: CObject_id::e_Id(self.m_SNP_Id) }]);

        // location
        let id = annot.get_seq_id()?.clone();
        let strand = if self.plus_strand() {
            Some(eNa_strand_plus)
        } else if self.minus_strand() {
            Some(eNa_strand_minus)
        } else {
            None
        };
        feat.location = if self.m_PositionDelta == 0 {
            let fuzz = (self.m_Flags & fFuzzLimTr != 0).then_some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_tr));
            CSeq_loc::e_Pnt(CSeq_point { point: self.m_ToPosition, strand, id, fuzz }.into())
        } else {
            CSeq_loc::e_Int(CSeq_interval { from: self.get_from(), to: self.m_ToPosition, strand, id, ..Default::default() })
        };
        Ok(feat)
    }

    fn x_alleles<'a>(&'a self, annot: &'a CSeq_annot_SNP_Info) -> impl Iterator<Item = &'a string> {
        self.m_AllelesIndices.iter().take_while(|x| **x != kNo_AlleleIndex).map(|x| annot.m_Alleles.get_string(*x as usize))
    }

    /// With '/' before the first name, and ' ' before the others.
    pub fn get_label(&self, annot: &CSeq_annot_SNP_Info) -> string {
        let mut str = vec![];
        for (count, allele) in self.x_alleles(annot).enumerate() {
            str.push(if count == 0 { b'/' } else { b' ' });
            str.extend(b"replace");
            if !allele.is_empty() {
                str.push(b'=');
                str.extend(allele);
            }
        }
        str
    }
}

#[derive(Default)]
struct CIndexedStrings {
    m_Strings: Vec<string>,
    m_Indices: BTreeMap<string, usize>,
}

impl CIndexedStrings {
    /// More than `max_index` if there are too many
    fn get_index(&mut self, s: &[u8], max_index: usize) -> usize {
        if let Some(index) = self.m_Indices.get(s) {
            return *index;
        }
        let index = self.m_Strings.len();
        if index <= max_index {
            self.m_Strings.push(s.to_vec());
            self.m_Indices.insert(s.to_vec(), index);
        }
        index
    }

    fn get_string(&self, index: usize) -> &string {
        &self.m_Strings[index]
    }
}

/// All have the same size
#[derive(Default)]
struct CIndexedOctetStrings {
    m_ElementSize: usize,
    m_Strings: Vec<u8>,
    m_Indices: BTreeMap<Vec<u8>, usize>,
}

impl CIndexedOctetStrings {
    fn get_index(&mut self, os: &[u8], max_index: usize) -> usize {
        let size = os.len();
        if size == 0 {
            return max_index + 1;
        }
        if size != self.m_ElementSize {
            if self.m_ElementSize != 0 {
                return max_index + 1;
            }
            self.m_ElementSize = size;
        }
        if let Some(index) = self.m_Indices.get(os) {
            return *index;
        }
        let pos = self.m_Strings.len();
        if pos > max_index * size {
            return max_index + 1;
        }
        let index = pos / size;
        self.m_Strings.extend(os);
        self.m_Indices.insert(os.to_vec(), index);
        index
    }

    fn get_string(&self, index: usize) -> Vec<u8> {
        self.m_Strings[index * self.m_ElementSize..][..self.m_ElementSize].to_vec()
    }
}

#[derive(Default)]
pub struct CSeq_annot_SNP_Info {
    m_Seq_id: Option<CSeq_id>,
    m_SNP_Set: Vec<SSNP_Info>,
    m_Comments: CIndexedStrings,
    m_Alleles: CIndexedStrings,
    m_QualityCodesStr: CIndexedStrings,
    m_QualityCodesOs: CIndexedOctetStrings,
    m_Extra: CIndexedStrings,
}

impl CSeq_annot_SNP_Info {
    /// Takes the feature if it fits
    pub fn add_seq_feat(&mut self, feat: &CSeq_feat) -> ESNP_Type {
        match SSNP_Info::parse_seq_feat(feat, self) {
            Ok(snp) => {
                self.m_SNP_Set.push(snp);
                eSNP_Simple
            }
            Err(type_) => type_,
        }
    }

    /// `std::sort` leaves the order of variations with the same end open. Here it is the one they had.
    pub fn x_finish_parsing(&mut self) {
        // we don't need index maps anymore
        self.m_Comments.m_Indices.clear();
        self.m_Alleles.m_Indices.clear();
        self.m_QualityCodesStr.m_Indices.clear();
        self.m_QualityCodesOs.m_Indices.clear();
        self.m_Extra.m_Indices.clear();
        self.m_SNP_Set.sort_by_key(|x| x.m_ToPosition);
    }

    pub fn empty(&self) -> bool {
        self.m_SNP_Set.is_empty()
    }

    /// `FirstIn`: from this one on they may be in the range
    pub fn first_in(&self, range: &TSeqRange) -> usize {
        self.m_SNP_Set.partition_point(|x| x.m_ToPosition < range.get_from())
    }

    pub fn get_snps(&self) -> &[SSNP_Info] {
        &self.m_SNP_Set
    }

    pub fn get_seq_id(&self) -> Result<&CSeq_id, CException> {
        deref(self.m_Seq_id.as_ref())
    }

    pub fn offset_gi(&mut self, gi_offset: i64) {
        if let Some(CSeq_id::e_Gi(gi)) = &mut self.m_Seq_id {
            *gi = gi.wrapping_add(gi_offset);
        }
    }

    fn x_check_id(&mut self, id: &CSeq_id) -> bool {
        self.m_Seq_id.get_or_insert_with(|| id.clone()) == id
    }

    fn x_get_allele_index(&mut self, allele: &[u8]) -> u16 {
        if self.m_Alleles.m_Strings.is_empty() {
            // prefill by small alleles
            for c in b"-NACGT" {
                self.m_Alleles.get_index(&[*c], kMax_AlleleIndex);
            }
            for c1 in b"ACGT" {
                for c2 in b"ACGT" {
                    self.m_Alleles.get_index(&[*c1, *c2], kMax_AlleleIndex);
                }
            }
        }
        self.m_Alleles.get_index(allele, kMax_AlleleIndex) as u16
    }
}

/// A variation of a table in the index of an entry; the original makes the feature each time
pub struct SSNPRow {
    pub m_Table: Arc<CSeq_annot_SNP_Info>,
    pub m_Row: usize,
    m_Feat: OnceLock<Result<Box<CSeq_feat>, CException>>,
}

impl SSNPRow {
    pub fn new(m_Table: Arc<CSeq_annot_SNP_Info>, m_Row: usize) -> Self {
        SSNPRow { m_Table, m_Row, m_Feat: OnceLock::new() }
    }

    pub fn get_info(&self) -> &SSNP_Info {
        &self.m_Table.m_SNP_Set[self.m_Row]
    }

    pub fn get_feat(&self) -> Result<&CSeq_feat, CException> {
        self.m_Feat.get_or_init(|| self.get_info().create_seq_feat(&self.m_Table).map(Box::new)).as_ref().map(|x| &**x).map_err(|e| e.clone())
    }
}

/// `CTSE_SetObjectInfo`: tables of variations of the annotations of an entry
pub type CTSE_SetObjectInfo = BTreeMap<SAnnotPtr, Arc<CSeq_annot_SNP_Info>>;

/// The address of an annotation, to tell which one it is. It must not move: it is in a vector of the entry.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct SAnnotPtr(usize);

impl SAnnotPtr {
    pub fn new(annot: &CSeq_annot) -> Self {
        SAnnotPtr(std::ptr::from_ref(annot) as usize)
    }
}
