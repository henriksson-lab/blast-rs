//! objtools/align_format/taxFormat: the hits sorted by organism (`-outfmt 18`).
//!
//! The programs show the organism report without asking a taxonomy server. Left out is all that needs this server
//! (the lineage and the taxonomy report, the common tree, the link to the group of an organism), and the
//! constructor from a list of accessions.
use super::align_format_util::*;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbireg::CNcbiRegistry;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::string;
use crate::objects::seqloc::seq_id::*;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::scope::CScope;
use crate::objmgr::util::create_defline::generate_defline;
use crate::objtools::blast::seqdb_reader::seqdb::CSeqDB;
use crate::objtools::blast::seqdb_reader::seqdbcommon::SSeqDBTaxInfo;
use std::collections::BTreeMap;

/// used for text output
pub const kMinLineLength: u32 = 100;

const TAX_BROWSER_URL: &str = "<@protocol@>//www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi";
const BLAST_NAME_LINK: &str = "<a href=\"<@taxBrowserURL@>?id=<@bl_taxid@>\" target=\"lnktx<@rid@>\" title=\"Show taxonomy info for <@blast_name@> (taxid <@bl_taxid@>)\"><@blast_name@></a>";
const ORG_REPORT_TABLE: &str = "<table><caption><h2>Organism Report</h2></caption><tr><th>Accession</th><th>Descr</th><th>Score</th><th>E-value</th></tr><@table_rows@></table><@taxidToSeqsMap@>";
const ORG_REPORT_ORG_HEADER_NO_TAX_CON: &str = "<tr><th colspan=\"4\"><a href=\"<@taxBrowserURL@>?id=<@taxid@>\" name=\"<@taxid@>\" title=\"Show taxonomy info for <@scientific_name@> (taxid <@taxid@>)\" target=\"lnktx<@rid@>\"><@scientific_name@> <@common_name@> [<@blast_name@>]</th></tr>";
const ORG_REPORT_TABLE_ROW: &str = "<tr><td><a title=\"Show report for <@acc@>\" target=\"lnktx<@rid@>\" href=\"<@protocol@>//www.ncbi.nlm.nih.gov/protein/<@acc@>?report=fwwwtax&amp;log$=taxrep&amp;RID=<@rid@>\"><@acc@></a></td><td><@descr_abbr@></td><td><@score@></td><td><@evalue@></td></tr>";
const TAXID_TO_SEQ_MAP: &str = "<input type=\"hidden\" id=\"txForSeq_<@taxid@>\" value=\"<@giList@>\" />";
const ORG_REPORT_TXT_TABLE: &str = "<@org_report_caption@>\n<@acc_hd@><@descr_hd@><@score_hd@><@evalue_hd@>\n<@table_rows@>";
const ORG_REPORT_TXT_ORG_HEADER_NO_TAX_CON: &str = "<@scientific_name@> <@common_name@> [<@blast_name@>]";
const ORG_REPORT_TXT_TABLE_ROW: &str = " <@acc@><@descr_text@><@score@><@evalue@>\n";
const ORG_REPORT_TXT_TABLE_CAPTION: &str = "Organism Report";
const ORG_ACC_TXT_TABLE_HEADER: &str = "Accession";
const ORG_DESCR_TXT_TABLE_HEADER: &str = "Description";
const ORG_SCORE_TXT_TABLE_HEADER: &str = "Score";
const ORG_EVALUE_TXT_TABLE_HEADER: &str = "E-value";

/// `eDisplayOption`
#[derive(Clone, Copy, PartialEq)]
pub enum EDisplayOption {
    eHtml,
    eText,
}
use EDisplayOption::*;

/// structure for seqalign information
struct SSeqInfo {
    /// taxid
    taxid: TTaxId,
    /// gi
    gi: TGi,
    /// seqID used in defline
    seqID: CSeq_id,
    /// sequence label
    label: string,
    /// sequnce title
    title: string,
    /// score
    bit_score: string,
    /// evalue
    evalue: string,
    /// gi for seq that is displayed in alignment section
    displGi: TGi,
    dispSeqID: string,
}

/// structure for storing taxonomy information, for taxids in alignment
#[derive(Default)]
struct STaxInfo {
    /// taxid
    taxid: TTaxId,
    /// commonName
    commonName: string,
    /// scientificName
    scientificName: string,
    /// blastName
    blastName: string,
    /// vector of SSeqInfo corresponding to taxid
    seqInfoList: Vec<SSeqInfo>,
    /// string of accessions separated by comma corresponding to taxid
    accList: string,
}

/// This class formats the taxonomy report for blast results
pub struct CTaxFormat<'a> {
    m_SeqalignSetRef: &'a CSeq_align_set,
    m_Scope: CScope,
    /// taxids ordered by highest score
    m_OrderedTaxids: Vec<TTaxId>,
    /// Map containing info for the ordered taxids
    m_SeqTaxInfoMap: BTreeMap<TTaxId, STaxInfo>,
    m_Rid: string,
    /// Taxonomy Browser URL
    m_TaxBrowserURL: string,
    /// String containig map of taxids to corresponding accessions
    m_TaxIdToSeqsMap: string,
    m_DisplayOption: EDisplayOption,
    m_MaxAccLength: u32,
    m_MaxDescrLength: u32,
    m_MaxScoreLength: u32,
    m_MaxEvalLength: u32,
    m_LineLength: u32,
    /// protocol, default https otherwise get from .ncbirc
    m_Protocol: string,
}

fn map(templ: impl AsRef<[u8]>, name: &str, val: impl AsRef<[u8]>) -> string {
    CAlignFormatUtil::map_template(templ.as_ref(), name, val)
}

impl<'a> CTaxFormat<'a> {
    pub fn new(seqalign: &'a CSeq_align_set, scope: &CScope, display_option: EDisplayOption, line_length: u32) -> Result<Self, CException> {
        // x_InitTaxFormat
        let protocol = CAlignFormatUtil::get_protocol()?;
        // set config file
        let mut reg = CNcbiRegistry::default();
        reg.read(&b".ncbirc".to_vec())?;
        let mut tax_browser_url = reg.get(b"TAX_BROWSER", b"BLASTFMTUTIL");
        if tax_browser_url.is_empty() {
            tax_browser_url = TAX_BROWSER_URL.into();
        }
        let mut r = CTaxFormat {
            m_SeqalignSetRef: seqalign,
            m_Scope: scope.clone(),
            m_OrderedTaxids: Vec::new(),
            m_SeqTaxInfoMap: BTreeMap::new(),
            m_Rid: b"0".to_vec(),
            m_TaxBrowserURL: map(tax_browser_url, "protocol", &protocol),
            m_TaxIdToSeqsMap: string::new(),
            m_DisplayOption: display_option,
            m_MaxAccLength: 0,
            m_MaxDescrLength: 0,
            m_MaxScoreLength: 0,
            m_MaxEvalLength: 0,
            m_LineLength: line_length.max(kMinLineLength),
            m_Protocol: protocol,
        };
        r.x_init_tax_info_map()?;
        Ok(r)
    }

    /// Display Organism Report
    pub fn display_org_report(&mut self, out: &CNcbiOstream) {
        let mut org_report_data = string::new();
        if self.m_TaxIdToSeqsMap.is_empty() {
            self.x_init_tax_id_to_seqs_map();
        }
        let (header_tmpl, row_tmpl, table_tmpl) = match self.m_DisplayOption {
            eHtml => (ORG_REPORT_ORG_HEADER_NO_TAX_CON, ORG_REPORT_TABLE_ROW, ORG_REPORT_TABLE),
            eText => (ORG_REPORT_TXT_ORG_HEADER_NO_TAX_CON, ORG_REPORT_TXT_TABLE_ROW, ORG_REPORT_TXT_TABLE),
        };
        for taxid in &self.m_OrderedTaxids {
            let seqs_for_tax_id = &self.m_SeqTaxInfoMap[taxid];
            // The links to the next and previous organism are only in templates of the web page.
            org_report_data.extend(self.x_map_tax_info_template(header_tmpl, seqs_for_tax_id));
            for seq_info in &seqs_for_tax_id.seqInfoList {
                org_report_data.extend(self.x_map_seq_template(row_tmpl, seq_info));
            }
        }
        org_report_data = map(table_tmpl, "table_rows", org_report_data);
        if self.m_DisplayOption == eText {
            let report_caption = CAlignFormatUtil::add_spaces(ORG_REPORT_TXT_TABLE_CAPTION.as_bytes(), self.m_LineLength as usize, eSpacePosToCenter | eAddEOLAtLineStart);
            org_report_data = map(org_report_data, "org_report_caption", report_caption);
            for (name, header, length, flag) in [
                ("acc_hd", ORG_ACC_TXT_TABLE_HEADER, self.m_MaxAccLength, eSpacePosAtLineEnd),
                ("descr_hd", ORG_DESCR_TXT_TABLE_HEADER, self.m_MaxDescrLength, eSpacePosToCenter),
                ("score_hd", ORG_SCORE_TXT_TABLE_HEADER, self.m_MaxScoreLength, eSpacePosAtLineEnd),
                ("evalue_hd", ORG_EVALUE_TXT_TABLE_HEADER, self.m_MaxEvalLength, eSpacePosAtLineEnd),
            ] {
                org_report_data = CAlignFormatUtil::map_space_template(&org_report_data, name, header.as_bytes(), length, flag);
            }
        } else {
            org_report_data = map(org_report_data, "taxidToSeqsMap", &self.m_TaxIdToSeqsMap);
        }
        out.write(org_report_data);
    }

    fn x_init_tax_id_to_seqs_map(&mut self) {
        for taxid in &self.m_OrderedTaxids {
            let tax_id_to_seqs_row = map(TAXID_TO_SEQ_MAP, "giList", &self.m_SeqTaxInfoMap[taxid].accList);
            self.m_TaxIdToSeqsMap.extend(map(tax_id_to_seqs_row, "taxid", taxid.to_string()));
        }
    }

    fn x_init_text_format_info(&mut self, seq_info: &SSeqInfo) {
        let longest = |max: u32, value: &string, header: &str| max.max(value.len() as u32).max(header.len() as u32);
        self.m_MaxAccLength = longest(self.m_MaxAccLength, &seq_info.label, ORG_ACC_TXT_TABLE_HEADER);
        self.m_MaxScoreLength = longest(self.m_MaxScoreLength, &seq_info.bit_score, ORG_SCORE_TXT_TABLE_HEADER);
        self.m_MaxEvalLength = longest(self.m_MaxEvalLength, &seq_info.evalue, ORG_EVALUE_TXT_TABLE_HEADER);
        // 4 for spaces in between
        self.m_MaxDescrLength = self.m_LineLength.wrapping_sub(self.m_MaxAccLength).wrapping_sub(self.m_MaxScoreLength).wrapping_sub(self.m_MaxEvalLength).wrapping_sub(4);
    }

    fn x_fill_tax_disp_params(&mut self, bsp_handle: &CBioseq_Handle, bits: f64, evalue: f64) -> Result<SSeqInfo, CException> {
        let gi = find_gi(bsp_handle.get_ids());
        let seq_id = deref(worst_rank_id(bsp_handle.get_ids()))?.clone();
        let label = CAlignFormatUtil::get_label(&seq_id, false); // Just accession without db part like ref| or pdbd|
        let (evalue, bit_score, _, _) = CAlignFormatUtil::get_score_string(evalue, bits, 0.0, 0);
        let seq_info = SSeqInfo { taxid: 0, gi, seqID: seq_id, dispSeqID: label.clone(), label, title: generate_defline(bsp_handle, 0)?, bit_score, evalue, displGi: gi };
        if self.m_DisplayOption == eText {
            self.x_init_text_format_info(&seq_info);
        }
        Ok(seq_info)
    }

    /// `x_FillTaxDispParams` for one of the deflines. None if this sequence shall not be shown
    fn x_fill_tax_disp_params_bdl(&mut self, bdl: &CBlast_def_line, bsp_handle: &CBioseq_Handle, bits: f64, evalue: f64, use_this_seqid: &[string]) -> Result<Option<SSeqInfo>, CException> {
        let ids = &bdl.seqid;
        let gi = find_gi(ids);
        let wid = deref(worst_rank_id(ids))?;
        let (r#match, _) = CAlignFormatUtil::match_seq_in_seq_list(gi, wid, use_this_seqid)?;
        if !(use_this_seqid.is_empty() || r#match) {
            return Ok(None);
        }
        let label = CAlignFormatUtil::get_label(wid, false); // Just accession without db part like ref| or pdbd|
        let (evalue, bit_score, _, _) = CAlignFormatUtil::get_score_string(evalue, bits, 0.0, 0);
        let mut title = bdl.title.clone().unwrap_or_default();
        if title.is_empty() {
            title = generate_defline(bsp_handle, 0)?;
        }
        let seq_info = SSeqInfo { taxid: bdl.taxid.unwrap_or(0), gi, seqID: wid.clone(), label, title, bit_score, evalue, displGi: ZERO_GI, dispSeqID: string::new() };
        if self.m_DisplayOption == eText {
            self.x_init_text_format_info(&seq_info);
        }
        Ok(Some(seq_info))
    }

    fn x_init_tax_info_map(&mut self) -> Result<(), CException> {
        let alignments = self.m_SeqalignSetRef;
        let mut previous_id: Option<&CSeq_id> = None;
        for iter in alignments.iter() {
            let subid = iter.get_seq_id(1)?;
            if previous_id.is_some_and(|p| subid.r#match(p)) {
                continue;
            }
            let mut use_this_seqid = Vec::new();
            let scores = CAlignFormatUtil::get_aln_scores_seq(iter, &mut use_this_seqid)?;
            // Sequences with an error are passed over.
            if let Ok(true) = self.x_init_one_hit(subid, scores.bits, scores.evalue, &use_this_seqid) {
                previous_id = Some(subid);
            }
        }
        Ok(())
    }

    /// The part of `x_InitTaxInfoMap` whose exceptions are caught for each hit. Returns false if there is no sequence.
    fn x_init_one_hit(&mut self, subid: &CSeq_id, bits: f64, evalue: f64, use_this_seqid: &[string]) -> Result<bool, CException> {
        let Some(handle) = self.m_Scope.get_bioseq_handle(subid)? else { return Ok(false) };
        let bdl = extract_blast_deflines(&handle)?;
        if bdl.is_empty() {
            let seq_info = self.x_fill_tax_disp_params(&handle, bits, evalue)?;
            self.x_init_blast_db_tax_info(seq_info)?;
            return Ok(true);
        }
        let mut disp_gi = ZERO_GI;
        let mut disp_seq_id = string::new();
        for iter in &bdl {
            let Some(mut seq_info) = self.x_fill_tax_disp_params_bdl(iter, &handle, bits, evalue, use_this_seqid)? else { continue };
            if disp_gi == ZERO_GI && disp_seq_id.is_empty() {
                let ids = CAlignFormatUtil::get_display_ids(&handle, &seq_info.seqID, use_this_seqid)?;
                disp_gi = ids.gi;
                disp_seq_id = ids.text_seq_id;
                if disp_gi == ZERO_GI && !disp_seq_id.is_empty() {
                    disp_seq_id = seq_info.label.clone(); // accession without version
                }
            }
            seq_info.displGi = disp_gi;
            seq_info.dispSeqID = disp_seq_id.clone();
            self.x_init_blast_db_tax_info(seq_info)?;
        }
        Ok(true)
    }

    fn x_init_blast_db_tax_info(&mut self, seq_info: SSeqInfo) -> Result<(), CException> {
        let taxid = seq_info.taxid;
        if let Some(info) = self.m_SeqTaxInfoMap.get_mut(&taxid) {
            info.accList.extend(STR!(", ", seq_info.label));
            info.seqInfoList.push(seq_info);
            return Ok(());
        }
        let mut tax_info = SSeqDBTaxInfo::default();
        CSeqDB::get_tax_info(taxid, &mut tax_info)?;
        let seqs_for_tax_id = STaxInfo {
            taxid,
            commonName: tax_info.common_name,
            scientificName: tax_info.scientific_name,
            blastName: tax_info.blast_name,
            accList: seq_info.label.clone(),
            seqInfoList: vec![seq_info],
        };
        self.m_SeqTaxInfoMap.insert(taxid, seqs_for_tax_id);
        self.m_OrderedTaxids.push(taxid);
        Ok(())
    }

    fn x_map_seq_template(&self, seq_template: &str, seq_info: &SSeqInfo) -> string {
        let mut row = map(seq_template, "gi", seq_info.gi.to_string());
        row = if seq_info.displGi == ZERO_GI {
            map(row, "disp_gi", &seq_info.dispSeqID)
        } else {
            map(row, "disp_gi", seq_info.displGi.to_string())
        };
        row = map(row, "descr_abbr", &seq_info.title[..seq_info.title.len().min(60)]); // for standalone output
        row = map(row, "rid", &self.m_Rid);
        if self.m_DisplayOption == eText {
            row = CAlignFormatUtil::map_space_template(&row, "acc", &seq_info.label, self.m_MaxAccLength, eSpacePosAtLineEnd);
            row = CAlignFormatUtil::map_space_template(&row, "descr_text", &seq_info.title, self.m_MaxDescrLength, eSpacePosAtLineEnd);
            row = CAlignFormatUtil::map_space_template(&row, "score", &seq_info.bit_score, self.m_MaxScoreLength, eSpacePosAtLineEnd);
            CAlignFormatUtil::map_space_template(&row, "evalue", &seq_info.evalue, self.m_MaxEvalLength, eSpacePosAtLineEnd)
        } else {
            row = map(row, "acc", &seq_info.label);
            row = map(row, "descr", &seq_info.title);
            row = map(row, "score", &seq_info.bit_score);
            row = map(row, "evalue", &seq_info.evalue);
            map(row, "protocol", &self.m_Protocol)
        }
    }

    /// The number of hits and the depth are only in templates of the other reports.
    fn x_map_tax_info_template(&self, table_row_template: &str, tax_info: &STaxInfo) -> string {
        let mut row = map(table_row_template, "blast_name_link", BLAST_NAME_LINK);
        row = map(row, "scientific_name", &tax_info.scientificName);
        let common_name = if tax_info.commonName != tax_info.scientificName { STR!("(", tax_info.commonName, ")") } else { string::new() };
        row = map(row, "common_name", common_name);
        row = map(row, "blast_name", &tax_info.blastName);
        if self.m_DisplayOption == eText {
            // Contains <@scientific_name@>[<@blast_name@>] mapped
            row = CAlignFormatUtil::add_spaces(&row, self.m_LineLength as usize, eSpacePosToCenter | eAddEOLAtLineStart | eAddEOLAtLineEnd);
        }
        row = map(row, "taxid", tax_info.taxid.to_string());
        row = map(row, "taxBrowserURL", &self.m_TaxBrowserURL);
        map(row, "rid", &self.m_Rid)
    }
}
