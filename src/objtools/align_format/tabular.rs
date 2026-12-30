//! objtools/align_format/tabular: the tabular and comma-separated formats, and IgBLAST's reports.
//!
//! In the AIRR format no aligned subject sequence is set, and the original looks for gaps beyond the end of the empty
//! string (`x_compute_ig_domain`); here there is no gap there.
use super::align_format_util::*;
use super::format_flags::*;
use super::showdefline::CShowBlastDefline;
use crate::algo::blast::igblast::igblast::{CIgAnnotation, CIgBlastOptions};
use crate::STR;
use crate::corelib::ncbidiag::{eDiag_Warning, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::string;
use crate::objects::seqloc::seq_id::*;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::scope::CScope;
use crate::objmgr::seqdesc_ci::seqdesc_ci;
use crate::objmgr::util::seq_loc_util::get_length_id;
use crate::objmgr::bioseq_handle::EVectorCoding::eCoding_Iupac;
use crate::objmgr::util::sequence::{CSeqTranslator, fIs5PrimePartial, get_tax_id};
use crate::objtools::alnmgr::alnmap::ESearchDirection::eRight;
use crate::objtools::alnmgr::alnmix::*;
use crate::objtools::alnmgr::alnvec::CAlnVec;
use crate::objtools::blast::seqdb_reader::seqdb::CSeqDB;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use crate::util::math::matrix::CNcbiMatrix;
use crate::util::range::CRange;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::{Deref, DerefMut};
use std::sync::Arc;

const NA: &str = "N/A";

/// What type of seq-id to show
#[derive(Clone, Copy, PartialEq)]
pub enum ESeqIdType {
    /// Show full seq-id, with multiple ids concatenated.
    eFullId,
    /// Show only best accession
    eAccession,
    /// Show only best accession.version
    eAccVersion,
    /// Show only gi
    eGi,
}
use ESeqIdType::*;

/// In what form should the fields be separated?
#[derive(Clone, Copy, PartialEq)]
pub enum EFieldDelimiter {
    eTab,
    eSpace,
    eComma,
    eCustom,
}
use EFieldDelimiter::*;

/// Class containing information needed for tabular formatting of BLAST results.
pub struct CBlastTabularInfo {
    /// Stream to write output to
    m_Ostream: CNcbiOstream,
    /// Delimiter character for fields to print.
    m_FieldDelimiter: string,
    /// Aligned part of the query sequence
    pub(crate) m_QuerySeq: string,
    /// Aligned part of the subject sequence
    pub(crate) m_SubjectSeq: string,
    pub(crate) m_QueryStart: i32,
    pub(crate) m_QueryEnd: i32,
    pub(crate) m_QueryFrame: i32,
    pub(crate) m_SubjectStart: i32,
    pub(crate) m_SubjectEnd: i32,
    pub(crate) m_SubjectFrame: i32,
    m_NoFetch: bool,
    /// List of query ids for this HSP
    m_QueryId: Vec<CSeq_id>,
    pub(crate) m_SubjectId: Vec<CSeq_id>,
    /// All subject sequence ids for this HSP
    m_SubjectIds: Vec<Vec<CSeq_id>>,
    m_QueryLength: TSeqPos,
    pub(crate) m_SubjectLength: TSeqPos,
    /// Raw score of this HSP
    m_Score: i32,
    /// Bit score of this HSP, in appropriate format
    m_BitScore: string,
    /// E-value of this HSP, in appropriate format
    m_Evalue: string,
    pub(crate) m_AlignLength: i32,
    /// Total number of gaps in this HSP
    pub(crate) m_NumGaps: i32,
    /// Number of gap openings in this HSP
    pub(crate) m_NumGapOpens: i32,
    pub(crate) m_NumIdent: i32,
    pub(crate) m_NumPositives: i32,
    /// Which fields to show?
    m_FieldsToShow: Vec<ETabularField>,
    /// Should the query deflines be parsed for local IDs?
    m_ParseLocalIds: bool,
    /// Should subject deflines be parsed for local id
    m_ParseSubjectDefline: bool,
    /// Blast-traceback-operations.
    m_BTOP: string,
    pub(crate) m_SubjectTaxIds: BTreeSet<TTaxId>,
    m_SubjectSciNames: Vec<string>,
    m_SubjectCommonNames: Vec<string>,
    m_SubjectBlastNames: BTreeSet<string>,
    m_SubjectSuperKingdoms: BTreeSet<string>,
    m_SubjectTaxId: TTaxId,
    m_SubjectSciName: string,
    m_SubjectCommonName: string,
    m_SubjectBlastName: string,
    m_SubjectSuperKingdom: string,
    pub(crate) m_SubjectDefline: Vec<CBlast_def_line>,
    m_SubjectStrand: string,
    m_QueryCovSubject: (string, i32),
    m_QueryCovUniqSubject: (string, i32),
    m_QueryCovSeqalign: i32,
    m_QueryGeneticCode: i32,
    m_DbGeneticCode: i32,
    m_QueryRange: CRange<TSeqPos>,
}

/// Retrieve a string with the specified type of a seq-id
pub(crate) fn s_get_seq_id_list_string(id: &[CSeq_id], id_type: ESeqIdType) -> Result<string, CException> {
    let mut id_str = string::new();
    match id_type {
        eFullId => id_str = CShowBlastDefline::get_seq_id_list_string(id, true),
        eAccession | eAccVersion => {
            let accid = deref(find_best_choice(id, |id| id.text_score()))?;
            accid.get_label(&mut id_str, eContent, if id_type == eAccVersion { CSeq_id::fLabel_Version } else { 0 });
        }
        eGi => id_str = find_gi(id).to_string().into_bytes(),
    }
    Ok(if id_str.is_empty() { b"Unknown".to_vec() } else { id_str })
}

fn s_replace_local_id(bh: &CBioseq_Handle, sid_in: &CSeq_id, parse_local: bool) -> Result<CSeq_id, CException> {
    let CSeq_id::e_Local(obj_id) = sid_in else { return Ok(sid_in.clone()) };
    let mut title_tokens = Vec::new();
    NStr::split(&CAlignFormatUtil::get_title(bh)?, b" ", &mut title_tokens, 0)?;
    let mut id_token: string = title_tokens.into_iter().next().unwrap_or_default();
    if id_token.is_empty() || parse_local {
        id_token = match obj_id {
            CObject_id::e_Str(str) => str.clone(),
            CObject_id::e_Id(id) => id.to_string().into_bytes(),
            _ => string::new(),
        };
    }
    Ok(CSeq_id::e_Local(CObject_id::e_Str(id_token)))
}

fn s_is_valid_name(name: &[u8]) -> bool {
    name != b"-" && name != b"unclassified"
}

fn s_join<'a>(names: impl IntoIterator<Item = &'a string>) -> string {
    names.into_iter().map(|n| &n[..]).collect::<Vec<_>>().join(&b";"[..])
}

fn s_field(name: &[u8]) -> Option<ETabularField> {
    sc_FormatSpecifiers.iter().find(|spec| spec.name.as_bytes() == name).map(|spec| spec.field)
}

impl CBlastTabularInfo {
    /// Add a default set of fields to show.
    fn x_add_default_fields_to_show(&mut self) {
        for iter in k_dflt_arg_tabular_output_fmt().split(' ') {
            debug_assert!(s_field(iter.as_bytes()).is_some());
            if let Some(field) = s_field(iter.as_bytes()) {
                self.x_add_field_to_show(field);
            }
        }
    }

    /// Set fields to show, given an output format string.
    fn x_set_fields_to_show(&mut self, format: &[u8]) -> Result<(), CException> {
        let mut format_tokens: Vec<string> = Vec::new();
        NStr::split(format, b" ", &mut format_tokens, 0)?;
        if format_tokens.is_empty() {
            self.x_add_default_fields_to_show();
        }
        for iter in &format_tokens {
            if iter == kDfltArgTabularOutputFmtTag.as_bytes() {
                self.x_add_default_fields_to_show();
            } else if let Some(field) = iter.strip_prefix(b"-") {
                if let Some(field) = s_field(field) {
                    self.m_FieldsToShow.retain(|&f| f != field);
                }
            } else if let Some(field) = s_field(iter) {
                self.x_add_field_to_show(field);
            }
        }
        if self.m_FieldsToShow.is_empty() {
            self.x_add_default_fields_to_show();
        }
        Ok(())
    }

    /// Reset values of all fields.
    fn x_reset_fields(&mut self) {
        self.m_QueryLength = 0;
        self.m_SubjectLength = 0;
        self.m_Score = 0;
        self.set_counts(0, 0, 0, 0, 0, 0, 0);
        self.set_endpoints(0, 0, 0, 0);
        self.m_BitScore.clear();
        self.m_Evalue.clear();
        self.m_QuerySeq.clear();
        self.m_SubjectSeq.clear();
        self.m_BTOP.clear();
        self.m_SubjectStrand.clear();
        self.m_QueryCovSeqalign = -1;
    }

    /// Set the tabular fields delimiter.
    fn x_set_field_delimiter(&mut self, delim: EFieldDelimiter, custom_delim: &[u8]) {
        self.m_FieldDelimiter = match delim {
            eSpace => b" ".to_vec(),
            eComma => b",".to_vec(),
            eCustom => custom_delim.to_vec(),
            eTab => b"\t".to_vec(),
        };
    }

    fn x_check_tax_db(&self) -> Result<(), CException> {
        if self.x_is_any_field_requested(&[eSubjectSciNames, eSubjectCommonNames, eSubjectBlastNames, eSubjectSuperKingdoms]) {
            let resolved = unsafe { seq_db_resolve_db_path(&b"taxdb.bti".to_vec()) }?;
            if resolved.is_empty() {
                err_post(eDiag_Warning, b"Taxonomy name lookup from taxid requires installation of taxdb database with ftp://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz");
            }
        }
        Ok(())
    }

    /// `parse_local_ids`: Should the query deflines be parsed for local IDs?
    pub fn new(ostr: &CNcbiOstream, format: &[u8], delim: EFieldDelimiter, parse_local_ids: bool) -> Result<CBlastTabularInfo, CException> {
        let mut info = CBlastTabularInfo {
            m_Ostream: ostr.clone(),
            m_FieldDelimiter: string::new(),
            m_QuerySeq: string::new(),
            m_SubjectSeq: string::new(),
            m_QueryStart: 0,
            m_QueryEnd: 0,
            m_QueryFrame: 0,
            m_SubjectStart: 0,
            m_SubjectEnd: 0,
            m_SubjectFrame: 0,
            m_NoFetch: false,
            m_QueryId: Vec::new(),
            m_SubjectId: Vec::new(),
            m_SubjectIds: Vec::new(),
            m_QueryLength: 0,
            m_SubjectLength: 0,
            m_Score: 0,
            m_BitScore: string::new(),
            m_Evalue: string::new(),
            m_AlignLength: 0,
            m_NumGaps: 0,
            m_NumGapOpens: 0,
            m_NumIdent: 0,
            m_NumPositives: 0,
            m_FieldsToShow: Vec::new(),
            m_ParseLocalIds: parse_local_ids,
            m_ParseSubjectDefline: false,
            m_BTOP: string::new(),
            m_SubjectTaxIds: BTreeSet::new(),
            m_SubjectSciNames: Vec::new(),
            m_SubjectCommonNames: Vec::new(),
            m_SubjectBlastNames: BTreeSet::new(),
            m_SubjectSuperKingdoms: BTreeSet::new(),
            m_SubjectTaxId: 0,
            m_SubjectSciName: string::new(),
            m_SubjectCommonName: string::new(),
            m_SubjectBlastName: string::new(),
            m_SubjectSuperKingdom: string::new(),
            m_SubjectDefline: Vec::new(),
            m_SubjectStrand: string::new(),
            m_QueryCovSubject: (NA.into(), -1),
            m_QueryCovUniqSubject: (NA.into(), -1),
            m_QueryCovSeqalign: -1,
            m_QueryGeneticCode: 1,
            m_DbGeneticCode: 1,
            m_QueryRange: CRange::get_empty(),
        };
        info.x_set_fields_to_show(format)?;
        info.x_set_field_delimiter(delim, b"");
        info.x_check_tax_db()?;
        Ok(info)
    }

    fn x_all_subject_ids(&self, id_type: ESeqIdType) -> Result<string, CException> {
        let ids = self.m_SubjectIds.iter().map(|ids| s_get_seq_id_list_string(ids, id_type)).collect::<Result<Vec<_>, _>>()?;
        Ok(NStr::join(&ids, b";"))
    }

    fn x_is_csv(&self) -> bool {
        self.m_FieldDelimiter == b","
    }

    /// A taxonomic name, in quotes between commas
    fn x_name(&self, name: &[u8]) -> string {
        if name.is_empty() {
            NA.into()
        } else if self.x_is_csv() {
            NStr::quote(name)
        } else {
            name.to_vec()
        }
    }

    /// Several names. Here a missing one is in quotes too.
    fn x_names<'a>(&self, names: impl IntoIterator<Item = &'a string, IntoIter: ExactSizeIterator>) -> string {
        let names = names.into_iter();
        let output = if names.len() == 0 { NA.into() } else { s_join(names) };
        if self.x_is_csv() { NStr::quote(&output) } else { output }
    }

    /// Set query id from a Bioseq handle
    pub fn set_query_id(&mut self, bh: Option<&CBioseq_Handle>) -> Result<(), CException> {
        self.m_QueryId.clear();
        let bh = deref(bh)?;
        for itr in bh.get_ids() {
            self.m_QueryId.push(s_replace_local_id(bh, itr, self.m_ParseLocalIds)?);
        }
        Ok(())
    }

    pub fn get_query_id(&self) -> &[CSeq_id] {
        &self.m_QueryId
    }

    /// Set subject id from a Bioseq handle
    /// Without a sequence no id is left, and printing it stops with an error.
    pub fn set_subject_id(&mut self, bh: Option<&CBioseq_Handle>) -> Result<(), CException> {
        self.m_SubjectId.clear();
        let bh = deref(bh)?;
        let mut subject_id_list = Vec::new();
        for itr in bh.get_ids() {
            subject_id_list.push(s_replace_local_id(bh, itr, !self.m_ParseSubjectDefline)?);
        }
        self.m_SubjectId = CShowBlastDefline::get_seq_id_list_of(bh, &subject_id_list)?;
        Ok(())
    }

    fn x_set_subject_ids(&mut self, bh: &CBioseq_Handle, bdl: &[CBlast_def_line]) -> Result<(), CException> {
        self.m_SubjectIds.clear();
        for itr in bdl {
            self.m_SubjectIds.push(CShowBlastDefline::get_seq_id_list_of(bh, &itr.seqid)?);
        }
        if bdl.is_empty() {
            let mut subject_id_list = Vec::new();
            for itr in bh.get_ids() {
                subject_id_list.push(s_replace_local_id(bh, itr, self.m_ParseLocalIds)?);
            }
            self.m_SubjectIds.push(subject_id_list);
        }
        Ok(())
    }

    fn x_set_tax_info(&mut self, handle: &CBioseq_Handle, bdl: &[CBlast_def_line]) -> Result<(), CException> {
        self.m_SubjectSciName.clear();
        self.m_SubjectCommonName.clear();
        self.m_SubjectBlastName.clear();
        self.m_SubjectSuperKingdom.clear();
        self.m_SubjectTaxId = bdl.iter().filter_map(|itr| itr.taxid).find(|&taxid| taxid != 0).unwrap_or(0);
        if self.m_SubjectTaxId == 0 {
            self.m_SubjectTaxId = get_tax_id(handle)?;
        }
        if self.m_SubjectTaxId == 0 {
            return Ok(());
        }
        if self.x_is_any_field_requested(&[eSubjectSciName, eSubjectCommonName, eSubjectBlastName, eSubjectSuperKingdom]) {
            let mut taxinfo = SSeqDBTaxInfo::default();
            if CSeqDB::get_tax_info(self.m_SubjectTaxId, &mut taxinfo).is_ok() {
                self.m_SubjectSciName = taxinfo.scientific_name;
                self.m_SubjectCommonName = taxinfo.common_name;
                if s_is_valid_name(&taxinfo.blast_name) {
                    self.m_SubjectBlastName = taxinfo.blast_name;
                }
                if s_is_valid_name(&taxinfo.s_kingdom) {
                    self.m_SubjectSuperKingdom = taxinfo.s_kingdom;
                }
            } else if self.x_is_field_requested(eSubjectTaxIds) {
                // only put fillers in if we are going to show tax id; the fillers makes sense only if the number in the
                // list matches with the tax id list
                self.m_SubjectSciName = NA.into();
                self.m_SubjectCommonName = NA.into();
            }
        }
        Ok(())
    }

    fn x_set_tax_info_all(&mut self, handle: &CBioseq_Handle, bdl: &[CBlast_def_line]) -> Result<(), CException> {
        self.m_SubjectTaxIds.clear();
        self.m_SubjectSciNames.clear();
        self.m_SubjectCommonNames.clear();
        self.m_SubjectBlastNames.clear();
        self.m_SubjectSuperKingdoms.clear();
        for itr in bdl {
            self.m_SubjectTaxIds.extend(itr.get_tax_ids());
        }
        if self.m_SubjectTaxIds.is_empty() {
            for choice in [CSeqdesc_E_Choice::e_Source, CSeqdesc_E_Choice::e_Org] {
                for desc in seqdesc_ci(handle, choice, 0)? {
                    let t = match &desc {
                        CSeqdesc::e_Source(source) => source.org.get_tax_id(),
                        CSeqdesc::e_Org(org) => org.get_tax_id(),
                        _ => 0,
                    };
                    if t != 0 {
                        self.m_SubjectTaxIds.insert(t);
                    }
                }
            }
        }
        if self.m_SubjectTaxIds.is_empty() {
            return Ok(());
        }
        if self.x_is_any_field_requested(&[eSubjectSciNames, eSubjectCommonNames, eSubjectBlastNames, eSubjectSuperKingdoms]) {
            for &itr in &self.m_SubjectTaxIds {
                let mut taxinfo = SSeqDBTaxInfo::default();
                if CSeqDB::get_tax_info(itr, &mut taxinfo).is_ok() {
                    self.m_SubjectSciNames.push(taxinfo.scientific_name);
                    self.m_SubjectCommonNames.push(taxinfo.common_name);
                    if s_is_valid_name(&taxinfo.blast_name) {
                        self.m_SubjectBlastNames.insert(taxinfo.blast_name);
                    }
                    if s_is_valid_name(&taxinfo.s_kingdom) {
                        self.m_SubjectSuperKingdoms.insert(taxinfo.s_kingdom);
                    }
                } else if self.x_is_field_requested(eSubjectTaxIds) {
                    self.m_SubjectSciNames.push(NA.into());
                    self.m_SubjectCommonNames.push(NA.into());
                }
            }
        }
        Ok(())
    }

    fn x_set_query_cov(align: &CSeq_align, score: &[u8], cov: &mut (string, i32)) -> Result<(), CException> {
        if let Some(pct) = align.get_named_score_int(score) {
            *cov = (align.get_seq_id(1)?.as_fasta_string(), pct);
        } else if align.get_seq_id(1)?.as_fasta_string() != cov.0 {
            *cov = (NA.into(), -1);
        }
        Ok(())
    }

    fn x_set_query_cov_seqalign(&mut self, align: &CSeq_align, query_len: i32) -> Result<(), CException> {
        let tmp = match align.get_named_score_real(b"hsp_percent_coverage") {
            Some(tmp) => tmp,
            None => {
                let len = (align.get_seq_stop(0)?.wrapping_sub(align.get_seq_start(0)?) as i32).abs() + 1;
                let tmp = 100.0 * len as f64 / query_len as f64;
                if tmp < 99. { tmp + 0.5 } else { tmp }
            }
        };
        self.m_QueryCovSeqalign = tmp as i32;
        Ok(())
    }

    /// Set all member fields, given a Seq-align; `matrix`: Matrix to calculate positives; None if not applicable.
    /// False if any query or subject was not found.
    pub fn set_fields(&mut self, align: &CSeq_align, scope: &CScope, matrix: Option<&CNcbiMatrix<i32>>) -> Result<bool, CException> {
        const kQueryRow: i32 = 0;
        const kSubjectRow: i32 = 1;
        let mut num_ident = -1;
        let kNoFetchSequence = self.m_NoFetch;

        // First reset all fields.
        self.x_reset_fields();

        if self.x_is_any_field_requested(&[eEvalue, eBitScore, eScore, eNumIdentical, eMismatches, ePercentIdentical]) {
            let s = CAlignFormatUtil::get_aln_scores(align, &mut Vec::new())?;
            num_ident = s.num_ident;
            self.set_scores(s.score, s.bits, s.evalue);
        }

        let mut bioseqs_found = true;
        // Extract the full list of query ids from query bioseq
        if self.x_is_any_field_requested(&[eQuerySeqId, eQueryGi, eQueryAccession, eQueryAccessionVersion, eQueryCovSeqalign]) {
            let mut fill = || -> Result<(), CException> {
                let query_bh = scope.get_bioseq_handle(align.get_seq_id(0)?)?;
                self.set_query_id(query_bh.as_ref())?;
                let query_bh = deref(query_bh)?;
                self.m_QueryLength = if self.m_QueryRange.not_empty() { self.m_QueryRange.get_length() } else { query_bh.get_bioseq_length()? };
                self.x_set_query_cov_seqalign(align, self.m_QueryLength as i32)
            };
            if fill().is_err() {
                self.m_QueryId = vec![align.get_seq_id(0)?.clone()];
                bioseqs_found = false;
            }
        }

        if self.x_is_field_requested(eQueryCovSubject) {
            Self::x_set_query_cov(align, b"seq_percent_coverage", &mut self.m_QueryCovSubject)?;
        }
        if self.x_is_field_requested(eQueryCovUniqSubject) {
            Self::x_set_query_cov(align, b"uniq_seq_percent_coverage", &mut self.m_QueryCovUniqSubject)?;
        }

        let set_subject_ids = self.x_is_any_field_requested(&[eSubjectAllSeqIds, eSubjectAllGis, eSubjectAllAccessions]);
        let set_subject_tax_info = self.x_is_any_field_requested(&[eSubjectTaxId, eSubjectSciName, eSubjectCommonName, eSubjectBlastName, eSubjectSuperKingdom]);
        let set_subject_tax_info_all = self.x_is_any_field_requested(&[eSubjectTaxIds, eSubjectSciNames, eSubjectCommonNames, eSubjectBlastNames, eSubjectSuperKingdoms]);
        let set_subject_title = self.x_is_any_field_requested(&[eSubjectTitle, eSubjectAllTitles]);
        let set_subject_id = self.x_is_any_field_requested(&[eSubjectSeqId, eSubjectGi, eSubjectAccession, eSubjAccessionVersion]);

        if set_subject_ids || set_subject_tax_info || set_subject_tax_info_all || set_subject_title || self.x_is_field_requested(eSubjectStrand) || set_subject_id {
            let mut fill = || -> Result<(), CException> {
                let subject_bh = scope.get_bioseq_handle(align.get_seq_id(1)?)?;
                if set_subject_id {
                    self.set_subject_id(subject_bh.as_ref())?;
                }
                let subject_bh = deref(subject_bh)?;
                self.m_SubjectLength = subject_bh.get_bioseq_length()?;
                if set_subject_ids || set_subject_tax_info || set_subject_title || set_subject_tax_info_all {
                    let bdl = extract_blast_deflines(&subject_bh)?;
                    if set_subject_ids {
                        self.x_set_subject_ids(&subject_bh, &bdl)?;
                    }
                    if set_subject_tax_info_all {
                        self.x_set_tax_info_all(&subject_bh, &bdl)?;
                    }
                    if set_subject_tax_info {
                        self.x_set_tax_info(&subject_bh, &bdl)?;
                    }
                    if set_subject_title {
                        self.m_SubjectDefline = bdl;
                    }
                }
                Ok(())
            };
            if fill().is_err() {
                self.m_SubjectIds.push(vec![align.get_seq_id(1)?.clone()]);
                bioseqs_found = false;
            }
        }

        // If Bioseq has not been found for one or both of the sequences, all subsequent computations cannot proceed.
        // Hence don't set any of the other fields.
        if !bioseqs_found {
            return Ok(false);
        }

        if self.x_is_field_requested(eQueryLength) && self.m_QueryLength == 0 {
            self.m_QueryLength = if self.m_QueryRange.not_empty() { self.m_QueryRange.get_length() } else { get_length_id(align.get_seq_id(0)?, Some(scope))? };
        }
        if self.x_is_field_requested(eSubjectLength) && self.m_SubjectLength == 0 {
            self.m_SubjectLength = get_length_id(align.get_seq_id(1)?, Some(scope))?;
        }

        if !(self.x_is_any_field_requested(&[
            eQueryStart,
            eQueryEnd,
            eSubjectStart,
            eSubjectEnd,
            eAlignmentLength,
            eGaps,
            eGapOpenings,
            eQuerySeq,
            eSubjectSeq,
            ePositives,
            eMismatches,
            ePercentPositives,
            ePercentIdentical,
            eQueryFrame,
            eBTOP,
            eSubjectStrand,
        ]) || (self.x_is_field_requested(eNumIdentical) && num_ident > 0))
        {
            return Ok(true);
        }

        let is_na = |row| -> Result<bool, CException> { Ok(scope.get_bioseq_handle(align.get_seq_id(row)?)?.is_some_and(|bh| bh.is_na())) };
        let kTranslated = matches!(align.segs, CSeq_align_C_Segs::e_Std(_));
        let query_is_na = is_na(0)?;
        let subject_is_na = is_na(1)?;
        // Convert Std-seg and Dense-diag alignments to Dense-seg. Std-segs are produced only for translated searches;
        // Dense-diags only for ungapped, not translated searches.
        let mut final_aln = None;
        if kTranslated {
            let denseg_aln = align.create_denseg_from_stdseg()?;
            // When both query and subject are translated, i.e. tblastx, convert to a special type of Dense-seg.
            final_aln = Some(if query_is_na && subject_is_na { denseg_aln.create_translated_denseg_from_na_denseg()? } else { denseg_aln });
        } else if matches!(align.segs, CSeq_align_C_Segs::e_Dendiag(_)) {
            final_aln = Some(CAlignFormatUtil::create_denseg_from_dendiag(align)?);
        }
        let ds = get_denseg(final_aln.as_ref().unwrap_or(align))?;

        // For non-transalted reverse strand alignments, show plus strand on query and minus strand on subject. To
        // accomplish this, Dense-seg must be reversed.
        let mut aln_vec = if !kTranslated && ds.strands.as_ref().is_some_and(|s| s.first() == Some(&eNa_strand_minus)) {
            let mut reversed_ds = ds.clone();
            reversed_ds.reverse();
            CAlnVec::new(Cow::Owned(reversed_ds), scope)
        } else {
            CAlnVec::new(Cow::Borrowed(ds), scope)
        };
        aln_vec.set_aa_coding(CSeq_data_E_Choice::e_Ncbieaa);

        let (mut align_length, mut num_gaps, mut num_gap_opens) = (0, 0, 0);
        if self.x_is_any_field_requested(&[eAlignmentLength, eGaps, eMismatches, ePercentPositives, ePercentIdentical, eGapOpenings]) {
            (align_length, num_gaps, num_gap_opens) = CAlignFormatUtil::get_align_lengths(&aln_vec)?;
        }

        // Do not trust the identities count in the Seq-align, because if masking was used, then masked residues were not
        // counted as identities. Hence retrieve the sequences present in the alignment and count the identities again.
        let mut num_positives = 0;
        if self.x_is_any_field_requested(&[eQuerySeq, eSubjectSeq, ePositives, ePercentPositives, eBTOP]) || (self.x_is_any_field_requested(&[eNumIdentical, eMismatches, ePercentIdentical]) && !kNoFetchSequence) {
            aln_vec.set_gap_char(b'-');
            aln_vec.set_gen_code(self.m_QueryGeneticCode, 0);
            aln_vec.set_gen_code(self.m_DbGeneticCode, 1);
            aln_vec.get_whole_aln_seq_string(0, &mut self.m_QuerySeq)?;
            aln_vec.get_whole_aln_seq_string(1, &mut self.m_SubjectSeq)?;

            if self.x_is_any_field_requested(&[ePositives, ePercentPositives, eBTOP, eNumIdentical, eMismatches, ePercentIdentical]) {
                let mut btop_string = string::new();
                let mut num_matches = 0;
                num_ident = 0;
                let matrix = matrix.filter(|m| !m.get_data().is_empty());
                // The query and subject sequence strings must be the same size in a correct alignment, but if
                // alignment extends beyond the end of sequence because of a bug, one of the sequence strings may be
                // truncated, hence it is necessary to take a minimum here.
                for (&q, &s) in self.m_QuerySeq.iter().zip(&self.m_SubjectSeq) {
                    if q == s {
                        num_ident += 1;
                        num_positives += 1;
                        num_matches += 1;
                    } else {
                        if num_matches > 0 {
                            btop_string.extend(num_matches.to_string().into_bytes());
                            num_matches = 0;
                        }
                        btop_string.push(q);
                        btop_string.push(s);
                        if matrix.is_some_and(|matrix| matrix[(q as usize, s as usize)] > 0) {
                            num_positives += 1;
                        }
                    }
                }
                if num_matches > 0 {
                    btop_string.extend(num_matches.to_string().into_bytes());
                }
                self.m_BTOP = btop_string;
            }
        }

        let (mut q_start, mut q_end, mut s_start, mut s_end) = (0i32, 0i32, 0i32, 0i32);
        if self.x_is_any_field_requested(&[eQueryStart, eQueryEnd, eQueryFrame, eFrames]) {
            // For translated search, for a negative query frame, reverse its start and end offsets.
            let first = aln_vec.get_seq_start(kQueryRow)? as i32 + 1;
            let last = aln_vec.get_seq_stop(kQueryRow)? as i32 + 1;
            (q_start, q_end) = if kTranslated && ds.get_seq_strand(kQueryRow)? == eNa_strand_minus { (last, first) } else { (first, last) };
        }
        if self.x_is_any_field_requested(&[eSubjectStart, eSubjectEnd, eSubjFrame, eFrames, eSubjectStrand]) {
            // If subject is on a reverse strand, reverse its start and end offsets. Also do that for a nucleotide-
            // nucleotide search, if query is on the reverse strand, because BLAST output always reverses subject, not
            // query.
            let first = aln_vec.get_seq_start(kSubjectRow)? as i32 + 1;
            let last = aln_vec.get_seq_stop(kSubjectRow)? as i32 + 1;
            let reverse = ds.get_seq_strand(kSubjectRow)? == eNa_strand_minus || (!kTranslated && ds.get_seq_strand(kQueryRow)? == eNa_strand_minus);
            (s_start, s_end) = if reverse { (last, first) } else { (first, last) };

            if self.x_is_field_requested(eSubjectStrand) {
                self.m_SubjectStrand = if !subject_is_na {
                    NA
                } else if s_start - s_end > 0 {
                    "minus"
                } else {
                    "plus"
                }
                .into();
            }
        }
        self.set_endpoints(q_start, q_end, s_start, s_end);

        let (mut query_frame, mut subject_frame) = (1, 1);
        if kTranslated {
            let get_frame = |start: i32, row: i32| -> Result<i32, CException> {
                let handle = deref(scope.get_bioseq_handle(align.get_seq_id(row)?)?)?;
                CAlignFormatUtil::get_frame(start - 1, ds.get_seq_strand(row)?, &handle)
            };
            if self.x_is_any_field_requested(&[eQueryFrame, eFrames]) {
                query_frame = get_frame(q_start, kQueryRow)?;
            }
            if self.x_is_any_field_requested(&[eSubjFrame, eFrames]) {
                subject_frame = get_frame(s_start, kSubjectRow)?;
            }
        } else if self.x_is_any_field_requested(&[eSubjFrame, eFrames]) && s_start - s_end > 0 {
            subject_frame = -1;
        }
        self.set_counts(num_ident, align_length, num_gaps, num_gap_opens, num_positives, query_frame, subject_frame);
        Ok(true)
    }

    /// Print one line of tabular output
    pub fn print(&self) -> Result<(), CException> {
        for (i, &iter) in self.m_FieldsToShow.iter().enumerate() {
            if i != 0 {
                self.m_Ostream.write(&self.m_FieldDelimiter);
            }
            self.x_print_field(iter)?;
        }
        self.m_Ostream.write("\n");
        Ok(())
    }

    /// Print the names of all supported fields
    pub fn print_field_names(&self, is_csv: bool) {
        let names: Vec<string> = self.m_FieldsToShow.iter().map(|&f| Self::x_field_name(f).into()).collect();
        self.m_Ostream.write(if is_csv { NStr::join(&names, &self.m_FieldDelimiter) } else { STR!("# Fields: ", NStr::join(&names, b", ")) });
        self.m_Ostream.write("\n");
    }

    fn x_field_name(field: ETabularField) -> &'static str {
        match field {
            eQuerySeqId => "query id",
            eQueryGi => "query gi",
            eQueryAccession => "query acc.",
            eQueryAccessionVersion => "query acc.ver",
            eQueryLength => "query length",
            eSubjectSeqId => "subject id",
            eSubjectAllSeqIds => "subject ids",
            eSubjectGi => "subject gi",
            eSubjectAllGis => "subject gis",
            eSubjectAccession => "subject acc.",
            eSubjAccessionVersion => "subject acc.ver",
            eSubjectAllAccessions => "subject accs.",
            eSubjectLength => "subject length",
            eQueryStart => "q. start",
            eQueryEnd => "q. end",
            eSubjectStart => "s. start",
            eSubjectEnd => "s. end",
            eQuerySeq => "query seq",
            eSubjectSeq => "subject seq",
            eEvalue => "evalue",
            eBitScore => "bit score",
            eScore => "score",
            eAlignmentLength => "alignment length",
            ePercentIdentical => "% identity",
            eNumIdentical => "identical",
            eMismatches => "mismatches",
            ePositives => "positives",
            eGapOpenings => "gap opens",
            eGaps => "gaps",
            ePercentPositives => "% positives",
            eFrames => "query/sbjct frames",
            eQueryFrame => "query frame",
            eSubjFrame => "sbjct frame",
            eBTOP => "BTOP",
            eSubjectTaxIds => "subject tax ids",
            eSubjectSciNames => "subject sci names",
            eSubjectCommonNames => "subject com names",
            eSubjectBlastNames => "subject blast names",
            eSubjectSuperKingdoms => "subject super kingdoms",
            eSubjectTaxId => "subject tax id",
            eSubjectSciName => "subject sci name",
            eSubjectCommonName => "subject com names",
            eSubjectBlastName => "subject blast name",
            eSubjectSuperKingdom => "subject super kingdom",
            eSubjectTitle => "subject title",
            eSubjectAllTitles => "subject titles",
            eSubjectStrand => "subject strand",
            eQueryCovSubject => "% query coverage per subject",
            eQueryCovUniqSubject => "% query coverage per uniq subject",
            eQueryCovSeqalign => "% query coverage per hsp",
            eMaxTabularField => "",
        }
    }

    /// Print the format specifiers of the fields
    pub fn print_field_specs(&self) {
        let names: Vec<string> = self.m_FieldsToShow.iter().map(|&f| sc_FormatSpecifiers.iter().find(|s| s.field == f).map_or("", |s| s.name).into()).collect();
        self.m_Ostream.write(STR!(NStr::join(&names, &self.m_FieldDelimiter), "\n"));
    }

    /// Print the tabular output header. `iteration`: Iteration number (for PSI-BLAST); `subj_bioseq`: subject of a
    /// search without a database
    pub fn print_header(&self, program_version: &[u8], bioseq: &CBioseq, dbname: &[u8], rid: &[u8], iteration: Option<u32>, align_set: Option<&CSeq_align_set>, subj_bioseq: Option<&CBioseq>, is_csv: bool) -> Result<(), CException> {
        self.x_print_query_and_db_names(program_version, bioseq, dbname, rid, iteration, subj_bioseq)?;
        // Print number of alignments found, but only if it has been set.
        if let Some(align_set) = align_set {
            if !align_set.is_empty() {
                self.print_field_names(is_csv);
            }
            self.m_Ostream.write(format!("# {} hits found\n", align_set.len()));
        }
        Ok(())
    }

    fn x_print_query_and_db_names(&self, program_version: &[u8], bioseq: &CBioseq, dbname: &[u8], rid: &[u8], iteration: Option<u32>, subj_bioseq: Option<&CBioseq>) -> Result<(), CException> {
        let out = &self.m_Ostream;
        out.write(STR!("# ", program_version, "\n"));
        if let Some(iteration) = iteration {
            out.write(format!("# Iteration: {iteration}\n"));
        }
        // Print the query defline with no html; there is no need to set the line length restriction, since it's ignored
        // for the tabular case.
        const kLineLength: usize = 0;
        CAlignFormatUtil::acknowledge_blast_query(bioseq, kLineLength, out, self.m_ParseLocalIds, false, true, rid)?;
        if !dbname.is_empty() {
            out.write(STR!("\n# Database: ", dbname, "\n"));
        } else {
            out.write("\n");
            CAlignFormatUtil::acknowledge_blast_subject(deref(subj_bioseq)?, kLineLength, out, self.m_ParseLocalIds, false, true)?;
            out.write("\n");
        }
        Ok(())
    }

    /// Prints number of queries processed.
    pub fn print_num_processed(&self, num_queries: i32) {
        self.m_Ostream.write(format!("# BLAST processed {num_queries} queries\n"));
    }

    /// Set the HSP scores
    pub fn set_scores(&mut self, score: i32, bit_score: f64, evalue: f64) {
        self.m_Score = score;
        (self.m_Evalue, self.m_BitScore, _, _) = CAlignFormatUtil::get_score_string(evalue, bit_score, 0., score);
        if (1.0e-180..0.0009).contains(&evalue) {
            self.m_Evalue = snprintf_double(c"%.2e", evalue);
        }
    }

    /// Set the HSP endpoints
    pub fn set_endpoints(&mut self, q_start: i32, q_end: i32, s_start: i32, s_end: i32) {
        self.m_QueryStart = q_start;
        self.m_QueryEnd = q_end;
        self.m_SubjectStart = s_start;
        self.m_SubjectEnd = s_end;
    }

    /// Set various counts/lengths
    pub fn set_counts(&mut self, num_ident: i32, length: i32, gaps: i32, gap_opens: i32, positives: i32, query_frame: i32, subject_frame: i32) {
        self.m_AlignLength = length;
        self.m_NumIdent = num_ident;
        self.m_NumGaps = gaps;
        self.m_NumGapOpens = gap_opens;
        self.m_NumPositives = positives;
        self.m_QueryFrame = query_frame;
        self.m_SubjectFrame = subject_frame;
    }

    /// Set field delimiter to a string of the user
    pub fn set_custom_delim(&mut self, custom_delim: &[u8]) {
        self.x_set_field_delimiter(eCustom, custom_delim);
    }

    /// Should local IDs be parsed or not?
    pub fn set_parse_local_ids(&mut self, val: bool) {
        self.m_ParseLocalIds = val;
    }

    /// Should subject deflines be parsed for id or not?
    pub fn set_parse_subject_defline(&mut self, val: bool) {
        self.m_ParseSubjectDefline = val;
    }

    /// Avoid fetching sequence (if possible) If the sequence is needed (e.g., will be formatted, identities or
    /// positives need to be counted), it is still fetched
    pub fn set_no_fetch(&mut self, nofetch: bool) {
        self.m_NoFetch = nofetch;
    }

    pub fn set_query_genetic_code(&mut self, q_gc: i32) {
        self.m_QueryGeneticCode = q_gc;
    }

    pub fn set_db_genetic_code(&mut self, db_gc: i32) {
        self.m_DbGeneticCode = db_gc;
    }

    /// Set query range for query coverage
    pub fn set_query_range(&mut self, q_range: CRange<TSeqPos>) {
        self.m_QueryRange = q_range;
    }

    fn x_is_field_requested(&self, field: ETabularField) -> bool {
        self.m_FieldsToShow.contains(&field)
    }

    fn x_is_any_field_requested(&self, fields: &[ETabularField]) -> bool {
        fields.iter().any(|&f| self.x_is_field_requested(f))
    }

    fn x_add_field_to_show(&mut self, field: ETabularField) {
        if !self.x_is_field_requested(field) {
            self.m_FieldsToShow.push(field);
        }
    }

    fn x_delete_field_to_show(&mut self, field: ETabularField) {
        self.m_FieldsToShow.retain(|&f| f != field);
    }

    /// Print the value of a given field; the `x_Print...` functions of the original are here.
    fn x_print_field(&self, field: ETabularField) -> Result<(), CException> {
        let number = |n: i64| n.to_string().into_bytes();
        let or_na = |s: string| if s.is_empty() { NA.into() } else { s };
        let percent = |n: i32| if self.m_AlignLength > 0 { n as f64 / self.m_AlignLength as f64 * 100. } else { 0. };
        let coverage = |n: i32| if n < 0 { NA.into() } else { number(n as i64) };
        let title = |bdl: &CBlast_def_line| or_na(bdl.title.clone().unwrap_or_default());
        self.m_Ostream.write(match field {
            eQuerySeqId => s_get_seq_id_list_string(&self.m_QueryId, eFullId)?,
            eQueryGi => s_get_seq_id_list_string(&self.m_QueryId, eGi)?,
            eQueryAccession => s_get_seq_id_list_string(&self.m_QueryId, eAccession)?,
            eQueryAccessionVersion => s_get_seq_id_list_string(&self.m_QueryId, eAccVersion)?,
            eQueryLength => number(self.m_QueryLength as i64),
            eSubjectSeqId => s_get_seq_id_list_string(&self.m_SubjectId, eFullId)?,
            eSubjectAllSeqIds => self.x_all_subject_ids(eFullId)?,
            eSubjectGi => s_get_seq_id_list_string(&self.m_SubjectId, eGi)?,
            eSubjectAllGis => self.x_all_subject_ids(eGi)?,
            eSubjectAccession => s_get_seq_id_list_string(&self.m_SubjectId, eAccession)?,
            eSubjAccessionVersion => s_get_seq_id_list_string(&self.m_SubjectId, eAccVersion)?,
            eSubjectAllAccessions => self.x_all_subject_ids(eAccession)?,
            eSubjectLength => number(self.m_SubjectLength as i64),
            eQueryStart => number(self.m_QueryStart as i64),
            eQueryEnd => number(self.m_QueryEnd as i64),
            eSubjectStart => number(self.m_SubjectStart as i64),
            eSubjectEnd => number(self.m_SubjectEnd as i64),
            eQuerySeq => self.m_QuerySeq.clone(),
            eSubjectSeq => self.m_SubjectSeq.clone(),
            eEvalue => self.m_Evalue.clone(),
            eBitScore => self.m_BitScore.clone(),
            eScore => number(self.m_Score as i64),
            eAlignmentLength => number(self.m_AlignLength as i64),
            ePercentIdentical => snprintf_double(c"%.3f", percent(self.m_NumIdent)),
            eNumIdentical => number(self.m_NumIdent as i64),
            eMismatches => number((self.m_AlignLength - self.m_NumIdent - self.m_NumGaps) as i64),
            ePositives => number(self.m_NumPositives as i64),
            eGapOpenings => number(self.m_NumGapOpens as i64),
            eGaps => number(self.m_NumGaps as i64),
            ePercentPositives => snprintf_double(c"%.2f", percent(self.m_NumPositives)),
            eFrames => STR!(number(self.m_QueryFrame as i64), "/", number(self.m_SubjectFrame as i64)),
            eQueryFrame => number(self.m_QueryFrame as i64),
            eSubjFrame => number(self.m_SubjectFrame as i64),
            eBTOP => self.m_BTOP.clone(),
            eSubjectTaxIds => or_na(NStr::join(&self.m_SubjectTaxIds.iter().map(|t| number(*t as i64)).collect::<Vec<_>>(), b";")),
            eSubjectTaxId => if self.m_SubjectTaxId == 0 { NA.into() } else { number(self.m_SubjectTaxId as i64) },
            eSubjectSciNames => self.x_names(&self.m_SubjectSciNames),
            eSubjectSciName => self.x_name(&self.m_SubjectSciName),
            eSubjectCommonNames => self.x_names(&self.m_SubjectCommonNames),
            eSubjectCommonName => self.x_name(&self.m_SubjectCommonName),
            eSubjectBlastNames => self.x_names(&self.m_SubjectBlastNames),
            eSubjectBlastName => self.x_name(&self.m_SubjectBlastName),
            eSubjectSuperKingdoms => if self.m_SubjectSuperKingdoms.is_empty() { NA.into() } else { s_join(&self.m_SubjectSuperKingdoms) },
            eSubjectSuperKingdom => or_na(self.m_SubjectSuperKingdom.clone()),
            eSubjectTitle => self.m_SubjectDefline.first().map_or(NA.into(), title),
            eSubjectAllTitles => if self.m_SubjectDefline.is_empty() { NA.into() } else { NStr::join(&self.m_SubjectDefline.iter().map(title).collect::<Vec<_>>(), b"<>") },
            eSubjectStrand => or_na(self.m_SubjectStrand.clone()),
            eQueryCovSubject => coverage(self.m_QueryCovSubject.1),
            eQueryCovUniqSubject => coverage(self.m_QueryCovUniqSubject.1),
            eQueryCovSeqalign => coverage(self.m_QueryCovSeqalign),
            eMaxTabularField => string::new(),
        });
        Ok(())
    }
}

impl Drop for CBlastTabularInfo {
    fn drop(&mut self) {
        self.m_Ostream.flush();
    }
}

/// struct containing annotated domain information
pub struct SIgDomain {
    pub name: &'static str,
    pub start: i32,
    /// actual end + 1
    pub end: i32,
    pub s_start: i32,
    /// actual end + 1
    pub s_end: i32,
    pub length: i32,
    pub num_match: i32,
    pub num_mismatch: i32,
    pub num_gap: i32,
}

/// struct containing annotated gene information
#[derive(Default)]
pub struct SIgGene {
    sid: string,
    start: i32,
    end: i32,
}

impl SIgGene {
    fn set(&mut self, id: &string, s: i32, e: i32) {
        self.sid = id.strip_prefix(b"lcl|").unwrap_or(id).to_vec();
        self.start = s;
        self.end = e;
    }

    fn reset(&mut self) {
        *self = SIgGene { sid: string::new(), start: -1, end: -1 };
    }
}

const num_otherinfo: usize = 5;

/// Class containing information needed for tabular formatting of BLAST results: the version for IgBLAST
pub struct CIgBlastTabularInfo {
    m_Base: CBlastTabularInfo,
    m_Query: string,
    m_IsNucl: bool,
    m_IsMinusStrand: bool,
    m_FrameInfo: string,
    m_VFrameShift: string,
    m_ChainType: string,
    m_MasterChainTypeToShow: string,
    m_VGene: SIgGene,
    m_DGene: SIgGene,
    m_JGene: SIgGene,
    m_CGene: SIgGene,
    m_IgDomains: Vec<SIgDomain>,

    // index 0-2, not currently being used
    // index 4, productive/non-productive
    // index 3, stop codon or not
    m_OtherInfo: [string; num_otherinfo],
    m_Cdr3Start: i32,
    m_Cdr3End: i32,
    m_Fwr4Start: i32,
    m_Fwr4End: i32,

    m_Fwr1Seq: string,
    m_Fwr1SeqTrans: string,
    m_Cdr1Seq: string,
    m_Cdr1SeqTrans: string,
    m_Fwr2Seq: string,
    m_Fwr2SeqTrans: string,
    m_Cdr2Seq: string,
    m_Cdr2SeqTrans: string,
    m_Fwr3Seq: string,
    m_Fwr3SeqTrans: string,
    m_Fwr4Seq: string,
    m_Fwr4SeqTrans: string,
    m_Cdr3Seq: string,
    m_Cdr3SeqTrans: string,

    m_AirrCdr3Seq: string,
    m_AirrCdr3SeqTrans: string,
    m_TopAlign_V: Option<Arc<CSeq_align>>,
    m_TopAlign_D: Option<Arc<CSeq_align>>,

    m_QueryVAlign: string,
    m_VAlign: string,
    m_QueryVAlignStart: i32,
    m_VAlignStart: i32,
    m_QueryVAlignEnd: i32,
    m_TopAlign_J: Option<Arc<CSeq_align>>,
    m_TopAlign_C: Option<Arc<CSeq_align>>,
    m_AirrData: BTreeMap<string, string>,
    m_QueryAlignSeqEnd: i32,
}

impl Deref for CIgBlastTabularInfo {
    type Target = CBlastTabularInfo;
    fn deref(&self) -> &CBlastTabularInfo {
        &self.m_Base
    }
}

impl DerefMut for CIgBlastTabularInfo {
    fn deref_mut(&mut self) -> &mut CBlastTabularInfo {
        &mut self.m_Base
    }
}

/// `s.substr(pos, n)`; negative numbers are huge ones, as in the conversion to `size_t`.
fn s_substr(s: &[u8], pos: i32, n: i32) -> Result<string, CException> {
    match s.get(pos as usize..) {
        Some(s) => Ok(s[..s.len().min(n as usize)].to_vec()),
        None => Err(CException::new(file!(), line!(), "out_of_range", 0, b"basic_string".to_vec())),
    }
}

/// `NStr::IntToString`
fn s_int(n: i32) -> string {
    n.to_string().into_bytes()
}

/// `airr_data[key] = value`
fn s_put(airr_data: &mut BTreeMap<string, string>, key: &str, value: string) {
    airr_data.insert(key.into(), value);
}

/// `out << std::setprecision(3) << value`
fn s_percent(num: i32, length: i32) -> string {
    snprintf_double(c"%.3g", num as f64 * 100.0 / length as f64)
}

fn s_fill_junctional_info(left_stop: i32, right_start: i32, junction_len: &mut i32, junction_seq: &mut string, query_seq: &string) -> Result<(), CException> {
    if right_start <= left_stop {
        // overlap junction
        let np_len = left_stop - right_start + 1;
        let np_start = right_start;
        *junction_len = 0;
        *junction_seq = STR!("(", s_substr(query_seq, np_start, np_len)?, ")");
    } else {
        let np_len = right_start - left_stop - 1;
        *junction_len = np_len;
        if np_len >= 1 {
            let np_start = left_stop + 1;
            *junction_seq = s_substr(query_seq, np_start, np_len)?;
        }
    }
    Ok(())
}

fn s_get_cigar_string(align: &CSeq_align, cigar: &mut string, query_len: i32, scope: &CScope) -> Result<(), CException> {
    cigar.clear();
    let mut add = |n: i64, op: u8| {
        cigar.extend(n.to_string().bytes());
        cigar.push(op);
    };

    if let CSeq_align_C_Segs::e_Denseg(denseg) = &align.segs {
        let starts = &denseg.starts;
        let lens = &denseg.lens;
        let qrange = align.get_seq_range(0)?;
        let srange = align.get_seq_range(1)?;
        let (qrange_from, qrange_to_open) = (qrange.get_from() as i32, qrange.get_to_open() as i32);
        let (srange_from, srange_to_open) = (srange.get_from() as i32, srange.get_to_open() as i32);
        let subject_handle = scope.get_bioseq_handle(align.get_seq_id(1)?)?;
        let subject_len = deref(subject_handle.as_ref())?.get_bioseq_length()? as i32;
        // query
        if align.get_seq_strand(0)? == eNa_strand_plus {
            if qrange_from > 0 {
                add(qrange_from as i64, b'S');
            }
        } else if qrange_to_open < query_len {
            add((query_len - qrange_to_open) as i64, b'S');
        }
        // subject
        if align.get_seq_strand(1)? == eNa_strand_plus {
            if srange_from > 0 {
                add(srange_from as i64, b'N');
            }
        } else if srange_to_open < subject_len {
            add((subject_len - srange_to_open) as i64, b'N');
        }
        for i in (0..starts.len()).step_by(2) {
            let len = lens[i / 2];
            let op = if starts[i] >= 0 && starts[i + 1] >= 0 {
                b'M'
            } else if starts[i] < 0 {
                if len < 10 { b'D' } else { b'N' }
            } else {
                b'I'
            };
            add(len as i64, op);
        }
        if align.get_seq_strand(0)? == eNa_strand_plus {
            if qrange_to_open < query_len {
                add((query_len - qrange_to_open) as i64, b'S');
            }
        } else if qrange_from > 0 {
            add(qrange_from as i64, b'S');
        }
        // subject
        if align.get_seq_strand(1)? == eNa_strand_plus {
            if srange_to_open < subject_len {
                add((subject_len - srange_to_open) as i64, b'N');
            }
        } else if srange_from > 0 {
            add(srange_from as i64, b'N');
        }
    }
    Ok(())
}

fn s_insert_gap(nuc_without_gap: &[u8], nuc: &[u8], prot: &[u8], gap_char: u8) -> string {
    let new_prot_size = nuc.len() / 3 + if nuc.len() % 3 == 2 { 1 } else { 0 };
    let mut new_prot = vec![b' '; new_prot_size];
    let mut num_gaps = 0;
    let mut num_bases = 0;
    let mut total_inserted_gap = 0;
    let mut gap_hold = 0;
    for (i, &c) in nuc.iter().enumerate() {
        if c == gap_char {
            num_gaps += 1;
        } else {
            num_bases += 1;
        }
        let mut index_new_prot = (i as i32 + 1) / 3 - 1;
        let index_original_prot = index_new_prot - total_inserted_gap;

        if num_gaps == 3 {
            if index_new_prot < new_prot.len() as i32 {
                total_inserted_gap += 1;
                num_gaps = 0;
                if num_bases == 0 {
                    new_prot[index_new_prot as usize] = gap_char;
                } else {
                    // not add gap yet since it needs to be printed after amino acid is printed
                    gap_hold += 1;
                }
            }
        } else if num_bases == 3 {
            index_new_prot -= gap_hold;
            if index_new_prot < new_prot.len() as i32 && index_original_prot < prot.len() as i32 {
                new_prot[index_new_prot as usize] = prot[index_original_prot as usize];
                num_bases = 0;
                if gap_hold > 0 {
                    for j in 0..gap_hold {
                        let position = index_new_prot + 1 + j;
                        if position < new_prot.len() as i32 {
                            new_prot[position as usize] = gap_char;
                        }
                    }
                    gap_hold = 0;
                }
            }
        }
    }
    if nuc_without_gap.len() % 3 > 0 {
        if prot.len() > nuc_without_gap.len() / 3 {
            // last two partial bases as toolkit Translate may translate partial codon
            if let Some(last) = new_prot.last_mut() {
                *last = prot[prot.len() - 1];
            }
        } else if new_prot.last() == Some(&b' ') {
            new_prot.pop();
        }
    }
    new_prot
}

fn s_get_germline_translation(
    annot: &CIgAnnotation,
    alnvec: &CAlnVec,
    aligned_query_string: &string,
    aligned_germline_string: &string,
    query_translation_string: &mut string,
    germline_translation_string: &mut string,
) -> Result<(), CException> {
    if annot.m_FrameInfo[0] >= 0 {
        let mut aligned_vdj_query = string::new();
        let seq_start = alnvec.get_seq_start(0)?;
        alnvec.get_seq_string(&mut aligned_vdj_query, 0, seq_start, alnvec.get_seq_stop(0)?)?;
        // the numbers of the original are unsigned here
        let query_trans_offset = ((seq_start + 3).wrapping_sub(annot.m_FrameInfo[0] as TSeqPos) % 3) as i32;
        let query_trans_start = if query_trans_offset > 0 { 3 - query_trans_offset } else { 0 };

        let gap_char = alnvec.get_gap_char(0)?;
        let gap_str = [gap_char];
        // make sure both query and germline are non-gaps.
        for i in (query_trans_start..aligned_vdj_query.len() as i32).step_by(3) {
            let query_aln_pos = alnvec.get_aln_pos_from_seq_pos(0, seq_start + i as TSeqPos, eRight, true)?;

            if query_aln_pos < aligned_germline_string.len() as i32
                && query_aln_pos < aligned_query_string.len() as i32
                && aligned_germline_string[query_aln_pos as usize] != gap_char
                && aligned_query_string[query_aln_pos as usize] != gap_char
            {
                let translate = |aligned: &string, translation: &mut string| -> Result<(), CException> {
                    let template = &aligned[query_aln_pos as usize..];
                    // remove internal gap
                    let final_template = NStr::replace(template, &gap_str, b"");
                    CSeqTranslator::translate_string(&final_template, translation, fIs5PrimePartial, None, None)?;
                    *translation = s_insert_gap(&final_template, template, translation, gap_char);
                    Ok(())
                };
                translate(aligned_query_string, query_translation_string)?;
                translate(aligned_germline_string, germline_translation_string)?;
                break;
            }
        }
    }
    Ok(())
}

/// The part of `s_SetAirrAlignmentInfo` that it has for each of the genes: the identity, the aligned sequences and
/// their translations
fn s_set_airr_gene_alignment(align: &CSeq_align, gene: &str, annot: &CIgAnnotation, scope: &CScope, airr_data: &mut BTreeMap<string, string>) -> Result<[string; 3], CException> {
    let mut identity = 0.;
    let mut query = string::new();
    let mut subject = string::new();
    let mut alnvec = CAlnVec::new(Cow::Borrowed(get_denseg(align)?), scope);
    alnvec.set_gap_char(b'-');
    alnvec.get_whole_aln_seq_string(0, &mut query)?;
    alnvec.get_whole_aln_seq_string(1, &mut subject)?;

    let length = query.len().min(subject.len());
    let num_ident = query.iter().zip(&subject).filter(|(q, s)| q == s).count();
    if length > 0 {
        identity = num_ident as f64 / length as f64;
    }
    let identity_str = snprintf_double(c"%.3f", identity * 100.);
    let mut sequence_aa = airr_data.remove(&STR!(gene, "_sequence_alignment_aa")).unwrap_or_default();
    let mut germline_aa = airr_data.remove(&STR!(gene, "_germline_alignment_aa")).unwrap_or_default();
    s_get_germline_translation(annot, &alnvec, &query, &subject, &mut sequence_aa, &mut germline_aa)?;
    airr_data.insert(STR!(gene, "_sequence_alignment_aa"), sequence_aa);
    airr_data.insert(STR!(gene, "_germline_alignment_aa"), germline_aa);
    Ok([identity_str, query, subject])
}

fn s_set_airr_alignment_info(
    align_v: Option<&CSeq_align>,
    align_d: Option<&CSeq_align>,
    align_j: Option<&CSeq_align>,
    align_c: Option<&CSeq_align>,
    annot: &CIgAnnotation,
    scope: &CScope,
    airr_data: &mut BTreeMap<string, string>,
) -> Result<(), CException> {
    const kMergeFlags: TMergeFlags = fMinGap | fQuerySeqMergeOnly | fRemoveLeadTrailGaps | fFillUnalignedRegions;

    let mut mix = CAlnMix::new(scope);

    let mut data: [[string; 3]; 3] = Default::default();
    for (i, (align, gene)) in [(align_v, "v"), (align_d, "d"), (align_j, "j")].into_iter().enumerate() {
        if let Some(align) = align {
            mix.add(get_denseg(align)?, fPreserveRows)?;
            data[i] = s_set_airr_gene_alignment(align, gene, annot, scope, airr_data)?;
        }
    }

    for (gene, [identity_str, query_alignment, germline_alignment]) in ["v", "d", "j"].into_iter().zip(data) {
        airr_data.insert(STR!(gene, "_identity"), identity_str);
        airr_data.insert(STR!(gene, "_sequence_alignment"), query_alignment);
        airr_data.insert(STR!(gene, "_germline_alignment"), germline_alignment);
    }

    // get whole alignment string
    // account for overlapping junction
    let mut whole_query_alignment = string::new();
    let mut whole_v_germline_alignment = string::new();

    mix.merge(kMergeFlags)?;
    let mut alnvec = CAlnVec::new(Cow::Borrowed(mix.get_denseg()?), scope);
    alnvec.set_gap_char(b'-');
    alnvec.get_whole_aln_seq_string(0, &mut whole_query_alignment)?;
    s_put(airr_data, "sequence_alignment", whole_query_alignment);

    alnvec.get_whole_aln_seq_string(1, &mut whole_v_germline_alignment)?;
    let mut germline_alignment = airr_data.remove(&b"germline_alignment"[..]).unwrap_or_default();
    germline_alignment.extend(NStr::truncate_spaces(&whole_v_germline_alignment));

    s_put(airr_data, "v_alignment_start", s_int(alnvec.get_seq_aln_start(1)? + 1));
    s_put(airr_data, "v_alignment_end", s_int(alnvec.get_seq_aln_stop(1)? + 1));

    // adds the gene in `row` to the germline sequence, which has the one in the row before
    let mut add_gene = |row: i32, gene: &str, airr_data: &mut BTreeMap<string, string>| -> Result<(), CException> {
        let mut whole_germline_alignment = string::new();
        alnvec.get_whole_aln_seq_string(row, &mut whole_germline_alignment)?;
        let (start, last_stop) = (alnvec.get_seq_aln_start(row)?, alnvec.get_seq_aln_stop(row - 1)?);
        if start > last_stop {
            for _ in last_stop + 1..start {
                germline_alignment.push(b'N');
            }
            germline_alignment.extend(NStr::truncate_spaces(&whole_germline_alignment));
        } else {
            // v-d, d-j or v-j overlap
            let start_pos = (whole_germline_alignment.len() as i32 - 1).min(last_stop - start + 1);
            let seq = NStr::truncate_spaces(&whole_germline_alignment);
            germline_alignment.extend(s_substr(seq, start_pos, -1)?);
        }
        airr_data.insert(STR!(gene, "_alignment_start"), s_int(start + 1));
        airr_data.insert(STR!(gene, "_alignment_end"), s_int(alnvec.get_seq_aln_stop(row)? + 1));
        Ok(())
    };
    if align_d.is_some() {
        add_gene(2, "d", airr_data)?;
        if align_j.is_some() {
            add_gene(3, "j", airr_data)?;
        }
    } else if align_j.is_some() {
        // light chain
        add_gene(2, "j", airr_data)?;
    }
    s_put(airr_data, "germline_alignment", germline_alignment);

    if let Some(align_c) = align_c {
        let [c_identity_str, c_query_alignment, c_germline_alignment] = s_set_airr_gene_alignment(align_c, "c", annot, scope, airr_data)?;
        s_put(airr_data, "c_identity", c_identity_str);
        s_put(airr_data, "c_sequence_alignment", c_query_alignment);
        s_put(airr_data, "c_germline_alignment", c_germline_alignment);

        let mut mix2 = CAlnMix::new(scope);
        mix2.add(get_denseg(deref(align_v)?)?, fPreserveRows)?;
        if let Some(align_j) = align_j {
            if let Some(align_d) = align_d {
                mix2.add(get_denseg(align_d)?, fPreserveRows)?;
            }
            mix2.add(get_denseg(align_j)?, fPreserveRows)?;
            mix2.add(get_denseg(align_c)?, fPreserveRows)?;
        }
        mix2.merge(kMergeFlags)?;
        let mut alnvec2 = CAlnVec::new(Cow::Borrowed(mix2.get_denseg()?), scope);
        alnvec2.set_gap_char(b'-');
        if align_j.is_some() {
            let row = if align_d.is_some() { 4 } else { 3 };
            s_put(airr_data, "c_alignment_start", s_int(alnvec2.get_seq_aln_start(row)? + 1));
            s_put(airr_data, "c_alignment_end", s_int(alnvec2.get_seq_aln_stop(row)? + 1));
        }
    }

    // query vdj part translation
    let get = |airr_data: &BTreeMap<string, string>, key: &str| airr_data.get(key.as_bytes()).cloned().unwrap_or_default();
    let mut sequence_alignment_aa = get(airr_data, "sequence_alignment_aa");
    let mut germline_alignment_aa = get(airr_data, "germline_alignment_aa");
    s_get_germline_translation(annot, &alnvec, &get(airr_data, "sequence_alignment"), &get(airr_data, "germline_alignment"), &mut sequence_alignment_aa, &mut germline_alignment_aa)?;
    s_put(airr_data, "sequence_alignment_aa", sequence_alignment_aa);
    s_put(airr_data, "germline_alignment_aa", germline_alignment_aa);
    Ok(())
}

/// What goes from one domain to the next in the translation of the domains
#[derive(Default)]
struct SNextTrans {
    addition: string,
    substract: bool,
}

fn set_cdr_fwr_seq(nuc_seq: &string, translated_seq: &mut string, is_first_domain: bool, region_start: i32, frame_start: i32, next_trans: &mut SNextTrans, extra_from_next_region: string) -> Result<(), CException> {
    let mut seq_for_translatioin = string::new();
    if is_first_domain {
        // +3 to avoid negative value but does not affect frame
        let coding_frame_offset = ((region_start % 3 + 3) - frame_start % 3) % 3;
        let start_pos = if coding_frame_offset > 0 { 3 - coding_frame_offset } else { 0 };

        if start_pos < nuc_seq.len() as i32 {
            seq_for_translatioin = nuc_seq[start_pos as usize..].to_vec();
        }
    } else {
        seq_for_translatioin = STR!(&next_trans.addition, nuc_seq);
        next_trans.addition.clear();
    }
    if next_trans.substract {
        seq_for_translatioin.drain(..seq_for_translatioin.len().min(1));
        next_trans.substract = false;
    }
    let next_trans_offset = seq_for_translatioin.len() % 3;
    if next_trans_offset == 2 {
        // take the first base of the next region
        seq_for_translatioin.extend(extra_from_next_region);
        next_trans.substract = true;
    } else if next_trans_offset == 1 {
        // move the last base to next region
        next_trans.addition = seq_for_translatioin.split_off(seq_for_translatioin.len() - next_trans_offset);
    }

    CSeqTranslator::translate_string(&seq_for_translatioin, translated_seq, fIs5PrimePartial, None, None)
}

impl CIgBlastTabularInfo {
    /// `format`: Output format - what fields to include in the output
    pub fn new(ostr: &CNcbiOstream, format: &[u8], delim: EFieldDelimiter) -> Result<Self, CException> {
        Ok(CIgBlastTabularInfo {
            m_Base: CBlastTabularInfo::new(ostr, format, delim, false)?,
            m_Query: string::new(),
            m_IsNucl: false,
            m_IsMinusStrand: false,
            m_FrameInfo: string::new(),
            m_VFrameShift: string::new(),
            m_ChainType: string::new(),
            m_MasterChainTypeToShow: string::new(),
            m_VGene: SIgGene::default(),
            m_DGene: SIgGene::default(),
            m_JGene: SIgGene::default(),
            m_CGene: SIgGene::default(),
            m_IgDomains: Vec::new(),
            m_OtherInfo: Default::default(),
            m_Cdr3Start: 0,
            m_Cdr3End: 0,
            m_Fwr4Start: 0,
            m_Fwr4End: 0,
            m_Fwr1Seq: string::new(),
            m_Fwr1SeqTrans: string::new(),
            m_Cdr1Seq: string::new(),
            m_Cdr1SeqTrans: string::new(),
            m_Fwr2Seq: string::new(),
            m_Fwr2SeqTrans: string::new(),
            m_Cdr2Seq: string::new(),
            m_Cdr2SeqTrans: string::new(),
            m_Fwr3Seq: string::new(),
            m_Fwr3SeqTrans: string::new(),
            m_Fwr4Seq: string::new(),
            m_Fwr4SeqTrans: string::new(),
            m_Cdr3Seq: string::new(),
            m_Cdr3SeqTrans: string::new(),
            m_AirrCdr3Seq: string::new(),
            m_AirrCdr3SeqTrans: string::new(),
            m_TopAlign_V: None,
            m_TopAlign_D: None,
            m_QueryVAlign: string::new(),
            m_VAlign: string::new(),
            m_QueryVAlignStart: 0,
            m_VAlignStart: 0,
            m_QueryVAlignEnd: 0,
            m_TopAlign_J: None,
            m_TopAlign_C: None,
            m_AirrData: BTreeMap::new(),
            m_QueryAlignSeqEnd: 0,
        })
    }

    /// Print the tabular output header, with the summary of the query
    pub fn print_ig_header(
        &self,
        ig_opts: &CIgBlastOptions,
        program_version: &[u8],
        bioseq: &CBioseq,
        dbname: &[u8],
        domain_sys: &[u8],
        rid: &[u8],
        iteration: Option<u32>,
        align_set: Option<&CSeq_align_set>,
        subj_bioseq: Option<&CBioseq>,
    ) -> Result<(), CException> {
        self.x_print_query_and_db_names(program_version, bioseq, dbname, rid, iteration, subj_bioseq)?;
        self.m_Ostream.write(STR!("# Domain classification requested: ", domain_sys, "\n"));
        // Print number of alignments found, but only if it has been set.
        if let Some(align_set) = align_set {
            self.print_master_align(ig_opts, "# ");
            self.m_Ostream.write("# Hit table (the first field indicates the chain type of the hit)\n");
            let num_hits = align_set.len();
            if num_hits != 0 {
                self.print_field_names(false);
            }
            self.m_Ostream.write(format!("# {num_hits} hits found\n"));
        } else {
            self.m_Ostream.write("# 0 hits found\n");
        }
        Ok(())
    }

    /// `annot` is only used if there are alignments.
    pub fn set_airr_format_data(&mut self, scope: &CScope, annot: Option<&CIgAnnotation>, query_handle: &CBioseq_Handle, align_result: Option<&CSeq_align_set>, ig_opts: &CIgBlastOptions) -> Result<(), CException> {
        const locus_name: [(&str, &str); 7] = [("VH", "IGH"), ("VK", "IGK"), ("VL", "IGL"), ("VB", "TRB"), ("VD", "TRD"), ("VA", "TRA"), ("VG", "TRG")];
        let mut index = 1;
        let mut found_v = false;
        let mut found_d = false;
        let mut found_j = false;
        let mut found_c = false;
        self.m_TopAlign_V = None;
        self.m_TopAlign_D = None;
        self.m_TopAlign_J = None;
        self.m_TopAlign_C = None;

        for iter in align_result.into_iter().flat_map(|r| r.iter()) {
            let chain_type = &deref(annot)?.m_ChainType[index][..];
            if chain_type == b"V" && !found_v {
                self.m_TopAlign_V = Some(iter.clone());
                found_v = true;
            }
            if chain_type == b"D" && !found_d {
                if iter.get_seq_strand(0)? == eNa_strand_minus {
                    let mut temp_align = CSeq_align::clone(iter);
                    temp_align.reverse()?;
                    self.m_TopAlign_D = Some(Arc::new(temp_align));
                } else {
                    self.m_TopAlign_D = Some(iter.clone());
                }
                found_d = true;
            }
            if chain_type == b"J" && !found_j {
                self.m_TopAlign_J = Some(iter.clone());
                found_j = true;
            }
            if chain_type == b"C" && !found_c {
                self.m_TopAlign_C = Some(iter.clone());
                found_c = true;
            }
            index += 1;
        }

        // `m_AirrData`, until the end of the function
        let mut data: BTreeMap<string, string> = ig_opts.m_AirrField.iter().map(|f| (f.clone(), string::new())).collect();

        if align_result.is_some_and(|r| !r.is_empty()) {
            let annot = deref(annot)?;
            let mut query_id = string::new();
            let wid = deref(find_best_choice(self.get_query_id(), |id| id.worst_rank_score()))?;
            wid.get_label(&mut query_id, eContent, 0);
            s_put(&mut data, "sequence_id", query_id);
            s_put(&mut data, "sequence", self.m_Query.clone());
            if annot.m_FrameInfo[0] >= 0 {
                let seq_data = s_substr(&self.m_Query, annot.m_FrameInfo[0], (self.m_Query.len() as i32).wrapping_sub(annot.m_FrameInfo[0]))?;
                let mut sequence_aa = string::new();
                CSeqTranslator::translate_string(&seq_data, &mut sequence_aa, fIs5PrimePartial, None, None)?;
                s_put(&mut data, "sequence_aa", sequence_aa);
            }
            if self.m_OtherInfo[4] == b"Yes" {
                s_put(&mut data, "productive", b"T".to_vec());
            } else if self.m_OtherInfo[4] == b"No" {
                s_put(&mut data, "productive", b"F".to_vec());
            }
            let locus = locus_name.iter().find(|l| l.0.as_bytes() == annot.m_ChainTypeToShow);
            s_put(&mut data, "locus", locus.map_or("", |l| l.1).into());

            if self.m_FrameInfo == b"IF" {
                s_put(&mut data, "vj_in_frame", b"T".to_vec());
            } else if self.m_FrameInfo == b"OF" {
                s_put(&mut data, "vj_in_frame", b"F".to_vec());
            } else if self.m_FrameInfo == b"IP" {
                s_put(&mut data, "vj_in_frame", b"T".to_vec());
            }

            if self.m_VFrameShift == b"Yes" {
                s_put(&mut data, "v_frameshift", b"T".to_vec());
            } else if self.m_VFrameShift == b"No" {
                s_put(&mut data, "v_frameshift", b"F".to_vec());
            }

            if self.m_OtherInfo[3] == b"Yes" {
                s_put(&mut data, "stop_codon", b"T".to_vec());
            } else if self.m_OtherInfo[3] == b"No" {
                s_put(&mut data, "stop_codon", b"F".to_vec());
            }

            s_put(&mut data, "rev_comp", if self.m_IsMinusStrand { "T" } else { "F" }.into());
            s_put(&mut data, "v_call", self.m_VGene.sid.clone());
            for (key, gene) in [("d_call", &self.m_DGene), ("j_call", &self.m_JGene), ("c_call", &self.m_CGene)] {
                if gene.sid != NA.as_bytes() {
                    s_put(&mut data, key, gene.sid.clone());
                }
            }

            if !self.m_AirrCdr3Seq.is_empty() {
                s_put(&mut data, "junction", self.m_AirrCdr3Seq.clone());
                s_put(&mut data, "junction_length", s_int(self.m_AirrCdr3Seq.len() as i32));
                s_put(&mut data, "junction_aa", self.m_AirrCdr3SeqTrans.clone());
                s_put(&mut data, "junction_aa_length", s_int(self.m_AirrCdr3SeqTrans.len() as i32));
            }
            for (key, seq) in [
                ("fwr1", &self.m_Fwr1Seq),
                ("fwr1_aa", &self.m_Fwr1SeqTrans),
                ("cdr1", &self.m_Cdr1Seq),
                ("cdr1_aa", &self.m_Cdr1SeqTrans),
                ("fwr2", &self.m_Fwr2Seq),
                ("fwr2_aa", &self.m_Fwr2SeqTrans),
                ("cdr2", &self.m_Cdr2Seq),
                ("cdr2_aa", &self.m_Cdr2SeqTrans),
                ("fwr3", &self.m_Fwr3Seq),
                ("fwr3_aa", &self.m_Fwr3SeqTrans),
                ("cdr3", &self.m_Cdr3Seq),
                ("cdr3_aa", &self.m_Cdr3SeqTrans),
                ("fwr4", &self.m_Fwr4Seq),
                ("fwr4_aa", &self.m_Fwr4SeqTrans),
            ] {
                s_put(&mut data, key, seq.clone());
            }

            s_put(&mut data, "complete_vdj", b"F".to_vec());
            // the scores of V, D and J are set to empty strings if there is no alignment
            for (gene, align) in [("v", &self.m_TopAlign_V), ("d", &self.m_TopAlign_D), ("j", &self.m_TopAlign_J), ("c", &self.m_TopAlign_C)] {
                if let Some(align) = align {
                    let score = align.get_named_score_real(b"bit_score").unwrap_or(0.);
                    let evalue = align.get_named_score_real(b"e_value").unwrap_or(0.);
                    data.insert(STR!(gene, "_score"), snprintf_double(c"%.3f", score));
                    data.insert(STR!(gene, "_support"), snprintf_double(c"%.3e", evalue));
                } else if gene != "c" {
                    data.insert(STR!(gene, "_score"), string::new());
                    data.insert(STR!(gene, "_support"), string::new());
                }
            }

            // the positions of an alignment, 1-based
            let set_range = |data: &mut BTreeMap<string, string>, align: &CSeq_align, row: i32, name: &str| -> Result<(), CException> {
                data.insert(STR!(name, "_start"), s_int(align.get_seq_start(row)? as i32 + 1));
                data.insert(STR!(name, "_end"), s_int(align.get_seq_stop(row)? as i32 + 1));
                Ok(())
            };
            // what is between two genes
            let set_junction = |data: &mut BTreeMap<string, string>, left: &CSeq_align, right: &CSeq_align, name: &str| -> Result<(), CException> {
                let mut np_len = 0;
                let mut np_seq = string::new();
                s_fill_junctional_info(left.get_seq_stop(0)? as i32, right.get_seq_start(0)? as i32, &mut np_len, &mut np_seq, &self.m_Query)?;
                data.insert(STR!(name, "_length"), s_int(np_len));
                data.insert(name.into(), np_seq);
                Ok(())
            };
            let query_length = query_handle.get_bioseq_length()? as i32;
            let mut cigar = string::new();
            if let Some(align_v) = &self.m_TopAlign_V {
                s_get_cigar_string(align_v, &mut cigar, query_length, scope)?;
                s_put(&mut data, "v_cigar", cigar.clone());
                set_range(&mut data, align_v, 0, "v_sequence")?;
                set_range(&mut data, align_v, 1, "v_germline")?;
                if let Some(align_d) = &self.m_TopAlign_D {
                    set_junction(&mut data, align_v, align_d, "np1")?;
                }
            }

            if let Some(align_d) = &self.m_TopAlign_D {
                s_get_cigar_string(align_d, &mut cigar, query_length, scope)?;
                set_range(&mut data, align_d, 0, "d_sequence")?;

                if align_d.get_seq_strand(1)? == eNa_strand_plus {
                    set_range(&mut data, align_d, 1, "d_germline")?;

                    // Compute d Frame info, only for plus strand case as in the condition in this block
                    // at this point V alignment is already flipped to have a positive query strand
                    deref(self.m_TopAlign_V.as_deref())?;

                    if annot.m_DframeStart > 0 && annot.m_FrameInfo[2] > 0 {
                        // frame is 0-based
                        let query_d_start = align_d.get_seq_start(0)? as i32;
                        // query and slave frame is the same; unsigned numbers
                        let query_d_frame_start = ((align_d.get_seq_start(1)? + 3).wrapping_sub(annot.m_DframeStart as TSeqPos) % 3) as i32;

                        if annot.m_FrameInfo[2] >= query_d_start {
                            let d_frame_used = ((annot.m_FrameInfo[2] - query_d_start) % 3 + query_d_frame_start) % 3;
                            s_put(&mut data, "d_frame", s_int(d_frame_used + 1));
                        }
                    }
                } else {
                    s_put(&mut data, "d_germline_start", s_int(align_d.get_seq_stop(1)? as i32 + 1));
                    s_put(&mut data, "d_germline_end", s_int(align_d.get_seq_start(1)? as i32 + 1));
                }

                s_put(&mut data, "d_cigar", cigar.clone());
            }

            if let Some(align_j) = &self.m_TopAlign_J {
                s_get_cigar_string(align_j, &mut cigar, query_length, scope)?;
                let query_J_stop = align_j.get_seq_stop(0)? as i32;
                s_put(&mut data, "j_cigar", cigar.clone());
                set_range(&mut data, align_j, 0, "j_sequence")?;
                set_range(&mut data, align_j, 1, "j_germline")?;
                let germline_j_bh = scope.get_bioseq_handle(align_j.get_seq_id(1)?)?;
                let j_length = deref(germline_j_bh.as_ref())?.get_bioseq_length()? as i32;
                let j_germline_end = align_j.get_seq_stop(1)? as i32 + 1;
                let last_J_codon_end = j_length - annot.m_JDomain[4].max(0);
                if data.get(&b"v_germline_start"[..]).is_some_and(|s| s == b"1")
                    && (j_germline_end >= last_J_codon_end || (j_germline_end >= last_J_codon_end - 1 && query_length > query_J_stop + 1))
                {
                    // -1 to allow J gene missing the last bp but the query must have at least one base past the query j end
                    s_put(&mut data, "complete_vdj", b"T".to_vec());
                }
                if let Some(align_d) = &self.m_TopAlign_D {
                    set_junction(&mut data, align_d, align_j, "np2")?;
                } else if let Some(align_v) = &self.m_TopAlign_V {
                    set_junction(&mut data, align_v, align_j, "np1")?;
                }

                if let Some(align_c) = &self.m_TopAlign_C {
                    s_get_cigar_string(align_c, &mut cigar, query_length, scope)?;
                    s_put(&mut data, "c_cigar", cigar.clone());
                    set_range(&mut data, align_c, 0, "c_sequence")?;
                    set_range(&mut data, align_c, 1, "c_germline")?;
                }
            }

            s_set_airr_alignment_info(self.m_TopAlign_V.as_deref(), self.m_TopAlign_D.as_deref(), self.m_TopAlign_J.as_deref(), self.m_TopAlign_C.as_deref(), annot, scope, &mut data)?;

            for domain in &self.m_IgDomains {
                for (name, key) in [("FR1", "fwr1"), ("CDR1", "cdr1"), ("FR2", "fwr2"), ("CDR2", "cdr2")] {
                    if domain.name.contains(name) {
                        data.insert(STR!(key, "_start"), s_int(domain.start + 1));
                        data.insert(STR!(key, "_end"), s_int(domain.end));
                    }
                }
                if domain.name.contains("FR3") && annot.m_DomainInfo[9] >= 0 {
                    s_put(&mut data, "fwr3_start", s_int(domain.start + 1));
                    s_put(&mut data, "fwr3_end", s_int(self.m_QueryAlignSeqEnd.min(annot.m_DomainInfo[9]) + 1));
                }
            }

            if self.m_Cdr3Start > 0 {
                s_put(&mut data, "cdr3_start", s_int(self.m_Cdr3Start + 1));
                if self.m_Cdr3End > 0 {
                    s_put(&mut data, "cdr3_end", s_int(self.m_Cdr3End + 1));
                }
            }
            if self.m_Fwr4Start > 0 {
                s_put(&mut data, "fwr4_start", s_int(self.m_Fwr4Start + 1));
                if self.m_Cdr3End > 0 {
                    s_put(&mut data, "fwr4_end", s_int(self.m_Fwr4End + 1));
                }
            }
        } else {
            self.set_query_id(Some(query_handle))?;
            let mut query_id = string::new();
            let wid = deref(find_best_choice(self.get_query_id(), |id| id.worst_rank_score()))?;
            wid.get_label(&mut query_id, eContent, 0);
            s_put(&mut data, "sequence_id", query_id);
            let mut query_seq = string::new();
            query_handle.get_seq_vector(eCoding_Iupac, eNa_strand_unknown)?.get_seq_data(0, query_handle.get_bioseq_length()?, &mut query_seq)?;
            let mut sequence_aa = string::new();
            CSeqTranslator::translate_string(&query_seq, &mut sequence_aa, fIs5PrimePartial, None, None)?;
            s_put(&mut data, "sequence", query_seq);
            s_put(&mut data, "sequence_aa", sequence_aa);
            s_put(&mut data, "rev_comp", b"F".to_vec());
        }
        self.m_AirrData = data;
        Ok(())
    }

    /// The original has more parameters, which it does not use.
    pub fn print_airr_rearrangement(&self, print_airr_format_header: bool, ig_opts: &CIgBlastOptions) {
        if print_airr_format_header {
            self.m_Ostream.write(STR!(NStr::join(&ig_opts.m_AirrField, &self.m_FieldDelimiter), "\n"));
        }
        let values: Vec<string> = ig_opts.m_AirrField.iter().map(|f| self.m_AirrData.get(f).cloned().unwrap_or_default()).collect();
        self.m_Ostream.write(STR!(NStr::join(&values, &self.m_FieldDelimiter), "\n"));
    }

    /// Set fields for master alignment
    pub fn set_master_fields(&mut self, align: &CSeq_align, scope: &CScope, chain_type: &string, master_chain_type_to_show: &string, matrix: Option<&CNcbiMatrix<i32>>) -> Result<bool, CException> {
        let hasSeq = self.x_is_field_requested(eQuerySeq);
        let hasQuerySeqId = self.x_is_field_requested(eQuerySeqId);
        let hasQueryStart = self.x_is_field_requested(eQueryStart);

        self.x_reset_ig_fields();

        if !hasSeq {
            self.x_add_field_to_show(eQuerySeq);
        }
        if !hasQuerySeqId {
            self.x_add_field_to_show(eQuerySeqId);
        }
        if !hasQueryStart {
            self.x_add_field_to_show(eQueryStart);
        }
        let retval = self.set_ig_fields(align, scope, chain_type, master_chain_type_to_show, matrix)?;
        if !hasSeq {
            self.x_delete_field_to_show(eQuerySeq);
        }
        if !hasQuerySeqId {
            self.x_delete_field_to_show(eQuerySeqId);
        }
        if !hasQueryStart {
            self.x_delete_field_to_show(eQueryStart);
        }
        Ok(retval)
    }

    /// Set fields for all other alignments
    pub fn set_ig_fields(&mut self, align: &CSeq_align, scope: &CScope, chain_type: &string, master_chain_type_to_show: &string, matrix: Option<&CNcbiMatrix<i32>>) -> Result<bool, CException> {
        self.m_ChainType = chain_type.clone();
        self.m_MasterChainTypeToShow = master_chain_type_to_show.clone();
        if self.m_ChainType == b"NA" {
            self.m_ChainType = NA.into();
        }
        self.m_Base.set_fields(align, scope, matrix)
    }

    /// method to set cdr3 and fwr4 annotation information
    pub fn set_ig_cdr3_fwr4_annotation(&mut self, annot: &CIgAnnotation) -> Result<(), CException> {
        self.m_Fwr4Start = annot.m_JDomain[2];
        self.m_Fwr4End = annot.m_JDomain[3];
        self.m_Cdr3Start = annot.m_JDomain[0];
        self.m_Cdr3End = annot.m_JDomain[1];

        self.m_Fwr4Seq.clear();
        self.m_Fwr4SeqTrans.clear();
        self.m_Cdr3Seq.clear();
        self.m_Cdr3SeqTrans.clear();
        self.m_AirrCdr3Seq.clear();
        self.m_AirrCdr3SeqTrans.clear();

        // translates in the frame of the V gene
        let translate = |seq: &string, coding_frame_offset: i32, trans: &mut string| -> Result<(), CException> {
            if seq.len() >= 3 {
                let seq_for_translatioin = &seq[if coding_frame_offset > 0 { 3 - coding_frame_offset as usize } else { 0 }..];
                CSeqTranslator::translate_string(seq_for_translatioin, trans, fIs5PrimePartial, None, None)?;
            }
            Ok(())
        };
        if self.m_Fwr4Start > 0 && self.m_Fwr4End > self.m_Fwr4Start {
            self.m_Fwr4Seq = s_substr(&self.m_Query, self.m_Fwr4Start, self.m_Fwr4End - self.m_Fwr4Start + 1)?;
            let coding_frame_offset = (self.m_Fwr4Start - annot.m_FrameInfo[0]) % 3;
            translate(&self.m_Fwr4Seq, coding_frame_offset, &mut self.m_Fwr4SeqTrans)?;
        }

        if self.m_Cdr3Start > 0 && self.m_Cdr3End > self.m_Cdr3Start {
            self.m_Cdr3Seq = s_substr(&self.m_Query, self.m_Cdr3Start, self.m_Cdr3End - self.m_Cdr3Start + 1)?;
            let coding_frame_offset = (self.m_Cdr3Start - annot.m_FrameInfo[0]) % 3;
            translate(&self.m_Cdr3Seq, coding_frame_offset, &mut self.m_Cdr3SeqTrans)?;
            let query_length = self.m_Query.len() as i32;
            let airrcdr3start = (self.m_Cdr3Start - 3).max(0);
            self.m_AirrCdr3Seq = s_substr(&self.m_Query, airrcdr3start, (self.m_Cdr3End - self.m_Cdr3Start + 7).min(query_length - airrcdr3start))?;
            translate(&self.m_AirrCdr3Seq, coding_frame_offset, &mut self.m_AirrCdr3SeqTrans)?;
        }
        Ok(())
    }

    /// One method to set all annotation information
    pub fn set_ig_annotation(&mut self, annot: &CIgAnnotation, ig_opts: &CIgBlastOptions, align_result: Option<&CSeq_align_set>, scope: &CScope) -> Result<(), CException> {
        self.m_QueryAlignSeqEnd = 0;
        self.m_QueryVAlign.clear();
        self.m_VAlign.clear();
        let index = 1; // it stays 1 in the original
        for (i, iter) in align_result.into_iter().flat_map(|r| r.iter()).enumerate() {
            if i == 0 {
                let align = iter;
                let query_bh = scope.get_bioseq_handle(align.get_seq_id(0)?)?;
                let query_bh = deref(query_bh.as_ref())?;
                let length = query_bh.get_bioseq_length()?;
                query_bh.get_seq_vector(eCoding_Iupac, eNa_strand_unknown)?.get_seq_data(0, length, &mut self.m_Query)?;
                self.set_query_id(Some(query_bh))?;
                let ds = get_denseg(align)?;
                let mut alnVec = CAlnVec::new(Cow::Borrowed(ds), scope);
                alnVec.set_gap_char(b'-');
                alnVec.get_whole_aln_seq_string(0, &mut self.m_QueryVAlign)?;
                alnVec.get_whole_aln_seq_string(1, &mut self.m_VAlign)?;
                self.m_QueryVAlignStart = alnVec.get_seq_start(0)? as i32 + 1;
                self.m_VAlignStart = alnVec.get_seq_start(1)? as i32 + 1;
                self.m_QueryVAlignEnd = alnVec.get_seq_stop(0)? as i32 + 1;
            }
            if matches!(&annot.m_ChainType[index][..], b"V" | b"D" | b"J") {
                self.m_QueryAlignSeqEnd = self.m_QueryAlignSeqEnd.max(iter.get_seq_stop(0)? as i32);
            }
        }

        let is_protein = ig_opts.m_IsProtein;
        self.set_seq_type(!is_protein);
        self.set_minus_strand(annot.m_MinusStrand);

        // Gene info coordinates are half inclusive
        self.m_VGene.set(&annot.m_TopGeneIds[0], annot.m_GeneInfo[0], annot.m_GeneInfo[1]);
        self.m_DGene.set(&annot.m_TopGeneIds[1], annot.m_GeneInfo[2], annot.m_GeneInfo[3]);
        self.m_JGene.set(&annot.m_TopGeneIds[2], annot.m_GeneInfo[4], annot.m_GeneInfo[5]);
        self.m_CGene.set(&annot.m_TopGeneIds[3], annot.m_GeneInfo[6], annot.m_GeneInfo[7]);

        // Compute v j Frame info
        if annot.m_FrameInfo[1] >= 0 && annot.m_FrameInfo[2] >= 0 {
            let off = annot.m_FrameInfo[1];
            let len = annot.m_FrameInfo[2] - off;

            if annot.m_FrameInfo[0] >= 0 {
                self.m_VFrameShift = if (annot.m_FrameInfo[1] - annot.m_FrameInfo[0]) % 3 == 0 { "No" } else { "Yes" }.into();
            }

            if len % 3 == 0 {
                let mut seq_trans = string::new();
                let seq_data = s_substr(&self.m_Query, off, len)?;
                CSeqTranslator::translate_string(&seq_data, &mut seq_trans, fIs5PrimePartial, None, None)?;
                self.set_frame(if seq_trans.contains(&b'*') { "IP" } else { "IF" });
            } else {
                self.set_frame("OF");
            }
        } else {
            self.set_frame(NA);
        }

        // stop codon anywhere between start of V and end of J
        // This checks for stop codon between start of top matched V and and end of top matched J only
        if annot.m_FrameInfo[0] >= 0 {
            let v_start = annot.m_FrameInfo[0];
            let v_j_length = annot.m_GeneInfo[5].max(annot.m_GeneInfo[3]).max(annot.m_GeneInfo[1]) - annot.m_FrameInfo[0];

            let seq_data = s_substr(&self.m_Query, v_start, v_j_length)?;
            let mut seq_trans = string::new();
            CSeqTranslator::translate_string(&seq_data, &mut seq_trans, fIs5PrimePartial, None, None)?;

            // index 3: stop codon, index 4: productive or not
            if !seq_trans.contains(&b'*') {
                self.m_OtherInfo[3] = b"No".to_vec();
                self.m_OtherInfo[4] = if self.m_FrameInfo == b"IF" || self.m_FrameInfo == b"IP" {
                    if self.m_VFrameShift == b"No" { "Yes" } else { "No" }
                } else if self.m_FrameInfo == b"OF" {
                    "No"
                } else {
                    NA
                }
                .into();
            } else {
                self.m_OtherInfo[3] = b"Yes".to_vec();
                self.m_OtherInfo[4] = b"No".to_vec();
            }
        } else {
            self.m_OtherInfo[3] = NA.into();
            self.m_OtherInfo[4] = NA.into();
        }

        // Domain info coordinates are inclusive (and always on positive strand)
        let kabat = ig_opts.m_DomainSystem == b"kabat";
        let (d, d_s) = (&annot.m_DomainInfo, &annot.m_DomainInfo_S);
        self.add_ig_domain(if kabat { "FR1" } else { "FR1-IMGT" }, d[0], d[1] + 1, d_s[0], d_s[1] + 1);
        self.add_ig_domain(if kabat { "CDR1" } else { "CDR1-IMGT" }, d[2], d[3] + 1, d_s[2], d_s[3] + 1);
        self.add_ig_domain(if kabat { "FR2" } else { "FR2-IMGT" }, d[4], d[5] + 1, d_s[4], d_s[5] + 1);
        self.add_ig_domain(if kabat { "CDR2" } else { "CDR2-IMGT" }, d[6], d[7] + 1, d_s[6], d_s[7] + 1);
        self.add_ig_domain(if kabat { "FR3" } else { "FR3-IMGT" }, d[8], d[9] + 1, d_s[8], d_s[9] + 1);
        self.add_ig_domain(if kabat { "CDR3 (V gene only)" } else { "CDR3-IMGT (germline)" }, d[10], d[11] + 1, -1, -1);

        self.m_Fwr1Seq.clear();
        self.m_Fwr1SeqTrans.clear();
        self.m_Cdr1Seq.clear();
        self.m_Cdr1SeqTrans.clear();
        self.m_Fwr2Seq.clear();
        self.m_Fwr2SeqTrans.clear();
        self.m_Cdr2Seq.clear();
        self.m_Cdr2SeqTrans.clear();
        self.m_Fwr3Seq.clear();
        self.m_Fwr3SeqTrans.clear();

        let mut next_trans = SNextTrans::default();
        let mut is_first_domain = true;

        for i in 0..self.m_IgDomains.len() {
            let domain = &self.m_IgDomains[i];
            for name in ["FR1", "CDR1", "FR2", "CDR2"] {
                if !domain.name.contains(name) {
                    continue;
                }
                let (seq, trans) = match name {
                    "FR1" => (&mut self.m_Fwr1Seq, &mut self.m_Fwr1SeqTrans),
                    "CDR1" => (&mut self.m_Cdr1Seq, &mut self.m_Cdr1SeqTrans),
                    "FR2" => (&mut self.m_Fwr2Seq, &mut self.m_Fwr2SeqTrans),
                    _ => (&mut self.m_Cdr2Seq, &mut self.m_Cdr2SeqTrans),
                };
                *seq = s_substr(&self.m_Query, domain.start, domain.end - domain.start)?;
                let extra_from_next_region = match self.m_IgDomains.get(i + 1) {
                    Some(next) => s_substr(&self.m_Query, next.start, 1)?,
                    None => string::new(),
                };
                set_cdr_fwr_seq(seq, trans, is_first_domain, domain.start, annot.m_FrameInfo[0], &mut next_trans, extra_from_next_region)?;
                is_first_domain = false;
            }
            if domain.name.contains("FR3") && annot.m_DomainInfo[9] >= 0 {
                // fwr3 is special since it may extends past end of v
                self.m_Fwr3Seq = s_substr(&self.m_Query, domain.start, self.m_QueryAlignSeqEnd.min(annot.m_DomainInfo[9]) - domain.start + 1)?;
                set_cdr_fwr_seq(&self.m_Fwr3Seq, &mut self.m_Fwr3SeqTrans, is_first_domain, domain.start, annot.m_FrameInfo[0], &mut next_trans, string::new())?;
            }
        }

        self.set_ig_cdr3_fwr4_annotation(annot)
    }

    /// Override the print method
    pub fn print_ig(&self) -> Result<(), CException> {
        self.m_Ostream.write(STR!(&self.m_ChainType, &self.m_FieldDelimiter));
        self.m_Base.print()
    }

    /// Set out-of-frame information
    pub fn set_frame(&mut self, frame: &str) {
        self.m_FrameInfo = frame.into();
    }

    /// Set strand information
    pub fn set_minus_strand(&mut self, minus: bool) {
        self.m_IsMinusStrand = minus;
    }

    /// Set sequence type
    pub fn set_seq_type(&mut self, isNucl: bool) {
        self.m_IsNucl = isNucl;
    }

    /// Set domain info
    pub fn add_ig_domain(&mut self, name: &'static str, start: i32, end: i32, s_start: i32, s_end: i32) {
        if start < 0 || end <= start {
            return;
        }
        let mut domain = SIgDomain { name, start, end, s_start, s_end, length: 0, num_match: 0, num_mismatch: 0, num_gap: 0 };
        self.x_compute_ig_domain(&mut domain);
        self.m_IgDomains.push(domain);
    }

    /// `GetIgInfo`: v, d, j, c, master_chain_to_show, cdr3_nuc, cdr3_aa, productive
    pub fn get_ig_info(&self) -> [&string; 8] {
        [
            &self.m_VGene.sid,
            &self.m_DGene.sid,
            &self.m_JGene.sid,
            &self.m_CGene.sid,
            &self.m_MasterChainTypeToShow,
            &self.m_Cdr3Seq,
            &self.m_Cdr3SeqTrans,
            &self.m_OtherInfo[4],
        ]
    }

    pub fn get_ig_domains(&self) -> &[SIgDomain] {
        &self.m_IgDomains
    }

    /// The chain types that can have a D gene
    fn x_has_d_gene(&self) -> bool {
        matches!(&self.m_ChainType[..], b"VH" | b"VD" | b"VB")
    }

    /// Print domain information
    pub fn print_master_align(&self, ig_opts: &CIgBlastOptions, header: &str) {
        let out = &self.m_Ostream;
        let delim = &self.m_FieldDelimiter;
        out.write("\n");
        if self.m_IsNucl {
            if self.m_IsMinusStrand {
                out.write(STR!(
                    header,
                    "Note that your query represents the minus strand ",
                    "of a V gene and has been converted to the plus strand. ",
                    "The sequence positions refer to the converted sequence. \n\n"
                ));
            }
            out.write(STR!(header, "V-(D)-J rearrangement summary for query sequence "));
            out.write("(Top V gene match, ");
            if self.x_has_d_gene() {
                out.write("Top D gene match, ");
            }
            out.write("Top J gene match, ");
            if ig_opts.m_Db[4].is_some() {
                out.write("Top C gene match, ");
            }
            out.write("Chain type, stop codon, ");
            out.write("V-J frame, Productive, Strand, V Frame shift).  ");
            out.write("Multiple equivalent top matches, if present, are separated by a comma.\n");
            out.write(STR!(&self.m_VGene.sid, delim));
            if self.x_has_d_gene() {
                out.write(STR!(&self.m_DGene.sid, delim));
            }
            out.write(STR!(&self.m_JGene.sid, delim));
            if ig_opts.m_Db[4].is_some() {
                out.write(STR!(&self.m_CGene.sid, delim));
            }
            out.write(STR!(&self.m_MasterChainTypeToShow, delim));
            out.write(STR!(&self.m_OtherInfo[3], delim));
            out.write(match &self.m_FrameInfo[..] {
                b"IF" | b"IP" => "In-frame",
                b"OF" => "Out-of-frame",
                _ => NA,
            });
            out.write(STR!(delim, &self.m_OtherInfo[4]));
            out.write(STR!(delim, if self.m_IsMinusStrand { "-" } else { "+" }));
            out.write(STR!(delim, &self.m_VFrameShift, "\n\n"));
            self.x_print_ig_genes(false, header);
        }

        let length: i32 = self.m_IgDomains.iter().map(|d| d.length).filter(|l| *l > 0).sum();
        if length == 0 {
            return;
        }

        out.write(STR!(header, "Alignment summary between query and top germline V gene hit "));
        out.write("(from, to, length, matches, mismatches, gaps, percent identity)\n");

        let mut num_match = 0;
        let mut num_mismatch = 0;
        let mut num_gap = 0;
        for domain in &self.m_IgDomains {
            self.x_print_ig_domain(domain);
            out.write("\n");
            if domain.length > 0 {
                num_match += domain.num_match;
                num_mismatch += domain.num_mismatch;
                num_gap += domain.num_gap;
            }
        }
        let fields = [b"Total".to_vec(), NA.into(), NA.into(), s_int(length), s_int(num_match), s_int(num_mismatch), s_int(num_gap), s_percent(num_match, length)];
        out.write(STR!(NStr::join(&fields, delim), "\n\n"));
    }

    /// Print Html style summary
    pub fn print_html_summary(&self, ig_opts: &CIgBlastOptions) {
        let out = &self.m_Ostream;
        if self.m_IsNucl {
            if self.m_IsMinusStrand {
                out.write("<br>Note that your query represents the minus strand ");
                out.write("of a V gene and has been converted to the plus strand. ");
                out.write("The sequence positions refer to the converted sequence.\n\n");
            }
            out.write("<br>V-(D)-J rearrangement summary for query sequence (multiple equivalent top matches, if present, are separated by a comma):\n");
            out.write("<table border=1>\n");
            out.write("<tr><td>Top V gene match</td>");
            if self.x_has_d_gene() {
                out.write("<td>Top D gene match</td>");
            }
            out.write("<td>Top J gene match</td>");
            if ig_opts.m_Db[4].is_some() {
                out.write("<td>Top C gene match</td>");
            }
            out.write("<td>Chain type</td><td>stop codon</td><td>V-J frame</td><td>Productive</td><td>Strand</td><td>V frame shift</td></tr>\n");

            out.write(STR!("<tr><td>", &self.m_VGene.sid));
            if self.x_has_d_gene() {
                out.write(STR!("</td><td>", &self.m_DGene.sid));
            }
            out.write(STR!("</td><td>", &self.m_JGene.sid));
            if ig_opts.m_Db[4].is_some() {
                out.write(STR!("</td><td>", &self.m_CGene.sid));
            }
            out.write(STR!("</td><td>", &self.m_MasterChainTypeToShow, "</td><td>"));
            let or_empty = |s: &string| if s != NA.as_bytes() { s.clone() } else { string::new() };
            out.write(STR!(or_empty(&self.m_OtherInfo[3]), "</td><td>"));
            out.write(match &self.m_FrameInfo[..] {
                b"IF" | b"IP" => "In-frame",
                b"OF" => "Out-of-frame",
                _ => "",
            });
            out.write(STR!("</td><td>", or_empty(&self.m_OtherInfo[4])));
            out.write(STR!("</td><td>", if self.m_IsMinusStrand { "-" } else { "+" }));
            out.write(STR!("</td><td>", &self.m_VFrameShift, "</td></tr></table>\n"));
            self.x_print_ig_genes(true, "");
        }

        let length: i32 = self.m_IgDomains.iter().map(|d| d.length).filter(|l| *l > 0).sum();
        if length == 0 {
            return;
        }

        out.write("<br>Alignment summary between query and top germline V gene hit:\n");
        out.write("<table border=1>");
        out.write("<tr><td> </td><td> from </td><td> to </td><td> length </td><td> matches </td><td> mismatches </td><td> gaps </td><td> identity(%) </td></tr>\n");

        let mut num_match = 0;
        let mut num_mismatch = 0;
        let mut num_gap = 0;
        for domain in &self.m_IgDomains {
            self.x_print_ig_domain_html(domain);
            if domain.length > 0 {
                num_match += domain.num_match;
                num_mismatch += domain.num_mismatch;
                num_gap += domain.num_gap;
            }
        }
        out.write(format!("<tr><td> Total </td><td> </td><td> </td><td> {length} </td><td> {num_match} </td><td> {num_mismatch} </td><td> {num_gap} </td><td> "));
        out.write(STR!(s_percent(num_match, length), " </td></tr>"));
        out.write("</table>\n");
    }

    fn x_reset_ig_fields(&mut self) {
        self.m_IgDomains.clear();
        self.m_FrameInfo = NA.into();
        self.m_VFrameShift = NA.into();
        self.m_ChainType = NA.into();
        self.m_IsMinusStrand = false;
        self.m_VGene.reset();
        self.m_DGene.reset();
        self.m_JGene.reset();
        self.m_CGene.reset();
        self.m_OtherInfo.fill(NA.into());
        self.m_Cdr3Start = -1;
        self.m_Cdr3End = -1;
        self.m_Fwr4Start = -1;
        self.m_Fwr4End = -1;
        self.m_Fwr1Seq.clear();
        self.m_Fwr1SeqTrans.clear();
        self.m_Cdr1Seq.clear();
        self.m_Cdr1SeqTrans.clear();
        self.m_Fwr2Seq.clear();
        self.m_Fwr2SeqTrans.clear();
        self.m_Cdr2Seq.clear();
        self.m_Cdr2SeqTrans.clear();
        self.m_Fwr3Seq.clear();
        self.m_Fwr3SeqTrans.clear();
        self.m_QueryAlignSeqEnd = 0;
        self.m_Cdr3Seq.clear();
        self.m_Cdr3SeqTrans.clear();
        self.m_Fwr4Seq.clear();
        self.m_Fwr4SeqTrans.clear();
    }

    fn x_print_partial_query(&self, mut start: i32, mut end: i32, isHtml: bool) {
        let out = &self.m_Ostream;
        let isOverlap = start > end;

        if start < 0 || end < 0 || start == end {
            out.write(if isHtml { "<td></td>" } else { NA });
            return;
        }

        if isHtml {
            out.write("<td>");
        }
        if isOverlap {
            std::mem::swap(&mut start, &mut end);
            out.write("(");
        }
        out.write(&self.m_Query[start as usize..end as usize]);
        if isOverlap {
            out.write(")");
        }
        if isHtml {
            out.write("</td>");
        }
    }

    fn x_print_ig_genes(&self, isHtml: bool, header: &str) {
        if self.m_VGene.start < 0 {
            return;
        }
        let out = &self.m_Ostream;
        let has_d_gene = self.x_has_d_gene();

        let a1;
        let mut a2 = 0;
        let mut a3 = 0;
        let a4;
        let b0 = self.m_VGene.start;
        let b1 = self.m_VGene.end;
        let mut b2 = self.m_DGene.start;
        let mut b3 = self.m_DGene.end;
        let mut b4 = self.m_JGene.start;
        let mut b5 = self.m_JGene.end;

        if b2 < 0 {
            b2 = b1;
            b3 = b1;
            if b3 > b4 && b4 > 0 && has_d_gene {
                b4 = b3;
            }
        }

        if b4 < 0 {
            b4 = b3;
            b5 = b3;
        }

        if has_d_gene {
            a1 = b1.min(b2);
            a2 = b1.max(b2);
            a3 = b3.min(b4);
            a4 = b3.max(b4);
        } else {
            a1 = b1.min(b4);
            a4 = b1.max(b4);
        }

        if isHtml {
            out.write("<br>V-(D)-J junction details based on top germline gene matches:\n");
            out.write("<table border=1>\n");
            out.write("<tr><td>V region end</td>");
            if has_d_gene {
                out.write("<td>V-D junction*</td><td>D region</td><td>D-J junction*</td>");
            } else {
                out.write("<td>V-J junction*</td>");
            }
            out.write("<td>J region start</td></tr>\n<tr>");
        } else {
            out.write(STR!(header, "V-(D)-J junction details based on top germline gene matches (V end, "));
            out.write(if has_d_gene { "V-D junction, D region, D-J junction, " } else { "V-J junction, " });
            out.write("J start).  Note that possible overlapping nucleotides at VDJ junction (i.e, nucleotides that could be assigned to either rearranging gene) are indicated in parentheses (i.e., (TACT)) but");
            out.write(" are not included under the V, D, or J gene itself\n");
        }

        let print = |start, end| {
            self.x_print_partial_query(start, end, isHtml);
            out.write(&self.m_FieldDelimiter);
        };
        print(b0.max(a1 - 5), a1);
        if has_d_gene {
            print(b1, b2);
            print(a2, a3);
            print(b3, b4);
        } else {
            print(b1, b4);
        }
        print(a4, b5.min(a4 + 5));

        if isHtml {
            out.write("</tr>\n</table>");

            out.write("*: Overlapping nucleotides may exist at V-D-J junction (i.e, nucleotides that could be assigned \nto either rearranging gene). ");
            out.write(" Such nucleotides are indicated inside a parenthesis (i.e., (TACAT))\n but are not included under the V, D or J gene itself.\n");
        }
        out.write("\n\n");

        // cdr3 sequence output
        if !self.m_Cdr3Seq.is_empty() {
            if isHtml {
                out.write("Sub-region sequence details:\n");
                out.write("<table border=1>\n");
                out.write("<tr><td> </td><td>Nucleotide sequence</td>");
                out.write("<td>Translation</td>");
                out.write("<td>Start</td>");
                out.write("<td>End</td>");
            } else {
                out.write(STR!(header, "Sub-region sequence details (nucleotide sequence, translation, start, end)\n"));
            }
            if isHtml {
                out.write("<tr><td>CDR3</td><td>");
            } else {
                out.write(STR!("CDR3", &self.m_FieldDelimiter));
            }
            let fields = [self.m_Cdr3Seq.clone(), self.m_Cdr3SeqTrans.clone(), s_int(self.m_Cdr3Start + 1), s_int(self.m_Cdr3End + 1)];
            for (i, field) in fields.iter().enumerate() {
                if isHtml && i != 0 {
                    out.write("</td><td>");
                }
                out.write(STR!(field, &self.m_FieldDelimiter));
            }
            if isHtml {
                out.write("</td></tr>\n</table>");
            }

            out.write("\n\n");
        }
    }

    fn x_compute_ig_domain(&self, domain: &mut SIgDomain) {
        let (query, subject) = (&self.m_QueryVAlign, &self.m_VAlign);
        // query and subject co-ordinate (translated)
        let mut q_pos = 0;
        let mut s_pos = 0;
        let mut i = 0; // i is the alignment co-ordinate
        // m_QueryStart and m_SubjectStart are 1-based
        if domain.start < self.m_QueryVAlignStart - 1 {
            domain.start = self.m_QueryVAlignStart - 1;
        }
        while (q_pos < domain.start - self.m_QueryVAlignStart + 1 || s_pos < domain.s_start - self.m_VAlignStart + 1) && i < query.len() {
            if query[i] != b'-' {
                q_pos += 1;
            }
            if subject[i] != b'-' {
                s_pos += 1;
            }
            i += 1;
        }
        while (q_pos < domain.end - self.m_QueryVAlignStart + 1 || s_pos < domain.s_end - self.m_VAlignStart + 1) && i < query.len() {
            if query[i] != b'-' {
                q_pos += 1;
                if query[i] == subject[i] {
                    s_pos += 1;
                    domain.num_match += 1;
                } else if self.m_SubjectSeq.get(i) != Some(&b'-') {
                    s_pos += 1;
                    domain.num_mismatch += 1;
                } else {
                    domain.num_gap += 1;
                }
            } else {
                s_pos += 1;
                domain.num_gap += 1;
            }
            domain.length += 1;
            i += 1;
        }
        if domain.end > self.m_QueryVAlignEnd {
            domain.end = self.m_QueryVAlignEnd;
        }
    }

    fn x_print_ig_domain(&self, domain: &SIgDomain) {
        let mut fields = vec![domain.name.into(), s_int(domain.start + 1), s_int(domain.end)];
        if domain.length > 0 {
            fields.extend([domain.length, domain.num_match, domain.num_mismatch, domain.num_gap].map(s_int));
            fields.push(s_percent(domain.num_match, domain.length));
        } else {
            fields.extend(vec![string::from(NA); 7]);
        }
        self.m_Ostream.write(NStr::join(&fields, &self.m_FieldDelimiter));
    }

    fn x_print_ig_domain_html(&self, domain: &SIgDomain) {
        let out = &self.m_Ostream;
        out.write(format!("<tr><td> {} </td><td> {} </td><td> {} </td>", domain.name, domain.start + 1, domain.end));
        if domain.length > 0 {
            out.write(format!("<td> {} </td><td> {} </td><td> {} </td><td> {} </td><td> ", domain.length, domain.num_match, domain.num_mismatch, domain.num_gap));
            out.write(STR!(s_percent(domain.num_match, domain.length), " </td></tr>\n"));
        } else {
            out.write("<td> </td><td> </td><td> </td><td> </td></tr>\n");
        }
    }
}
