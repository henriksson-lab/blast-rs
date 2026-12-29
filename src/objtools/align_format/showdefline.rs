//! objtools/align_format/showdefline: the list of one-line descriptions of the hits.
//!
//! Left out: templates and tables of web pages, the lists with columns to click (`DisplayBlastDeflineTable`), links to
//! other databases, check boxes and pictures of the PSI-BLAST page, and what only these read (`fullDefline`, the state
//! of each sequence). The programs show the list with `DisplayBlastDefline`, so `Init` and `Display` are out as well.
use super::align_format_util::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbireg::CNcbiRegistry;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::string;
use crate::html::htmlhelper::html_encode;
use crate::objects::seqloc::seq_id::*;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::scope::CScope;
use crate::objmgr::util::create_defline::*;
use crate::util::range::CRange;
use crate::STR;
use std::sync::LazyLock;

const kOneSpaceMargin: &str = " ";
const kTwoSpaceMargin: &str = "  ";
const kHeader: &str = "Sequences producing significant alignments:";
const kScore: &str = "Score";
const kE: &str = "E";
static kBits: LazyLock<&str> = LazyLock::new(|| if std::env::var_os("CTOOLKIT_COMPATIBLE").is_some() { "(bits)" } else { "(Bits)" });
const kValue: &str = "Value";
const kN: &str = "N";
const kRepeatHeader: &str = "Sequences used in model and found again:";
const kNewSeqHeader: &str = "Sequences not found previously or not previously below threshold:";
const kTotal: &str = "Total";
const kIdentity: &str = "Max ident";
const kEllipsis: &str = "...";
const kMax: &str = "Max";
const kIdentLine2: &str = "Ident";
const kScoreLine2: &str = "Score";
const kQueryCov: &str = "Query";
const kQueryCovLine2: &str = "cover";

/// `DisplayOption`: Html output. Default text.
pub const eHtml: i32 = 1 << 0;
/// show gi
pub const eShowGi: i32 = 1 << 2;
/// Sum_n in blast score structure
pub const eShowSumN: i32 = 1 << 4;
/// defline annotation at the top
pub const eNoShowHeader: i32 = 1 << 6;
/// open url link in a new window
pub const eNewTargetWindow: i32 = 1 << 7;
/// show percent identity column
pub const eShowPercentIdent: i32 = 1 << 9;
/// print long sequences id (with bars)
pub const eLongSeqId: i32 = 1 << 10;
/// show total score column
pub const eShowTotalScore: i32 = 1 << 12;
/// show query coverage column
pub const eShowQueryCoverage: i32 = 1 << 13;

#[derive(Clone, Copy, PartialEq)]
pub enum PsiblastStatus {
    /// First pass. Default
    eFirstPass,
    /// Sequences were found in previous pass
    eRepeatPass,
    /// Sequences are newly found in current pass
    eNewPass,
}
use PsiblastStatus::*;

/// Data Representing each defline
struct SDeflineInfo {
    /// best accession type id
    id: Option<CSeq_id>,
    gi: TGi,
    defline: string,
    /// seqid url
    id_url: string,
    /// score url (quick jump to alignment)
    score_url: string,
}

/// Data representing score info for each hit
struct SScoreInfo {
    /// Limit formatting by these seqids.
    use_this_seqid: Vec<string>,
    bit_string: string,
    evalue_string: string,
    /// sum_n in score block
    sum_n: i32,
    /// total bit score for this hit
    total_bit_string: string,
    /// number of matches for the top hsp with the hit
    r#match: i32,
    /// length of alignment
    align_length: i32,
    percent_coverage: i32,
    percent_identity: f64,
    id: CSeq_id,
    /// "Rank" of defline.
    blast_rank: i32,
    /// subject sequence range
    subj_range: CRange<TSeqPos>,
    /// indicates opposite strands in the first seq align
    flip: bool,
}

/// This class formats and displays a defline list: use the constructor, set the options and other parameters, and call
/// `display_blast_defline`.
pub struct CShowBlastDefline<'a> {
    m_AlnSetRef: &'a CSeq_align_set,
    m_ScopeRef: &'a CScope,
    m_LineLen: usize,
    m_NumToShow: usize,
    m_TranslatedNucAlignment: bool,
    m_SkipFrom: i32,
    m_SkipTo: i32,
    m_MasterRange: Option<CRange<TSeqPos>>,
    m_Option: i32,
    m_QueryNumber: i32,
    m_Rid: string,
    m_IsDbNa: bool,
    m_Database: string,
    m_BlastType: string,
    m_PsiblastStatus: PsiblastStatus,
    m_PositionIndex: i32,
    m_Reg: Option<CNcbiRegistry>,
    m_ScoreList: Vec<SScoreInfo>,
    m_MaxScoreLen: usize,
    m_MaxEvalueLen: usize,
    m_MaxSumNLen: usize,
    m_MaxTotalScoreLen: usize,
    m_MaxPercentIdentityLen: usize,
    m_QueryLength: i32,
}

fn s_is_generated_id(fasta: &[u8]) -> bool {
    NStr::contains(fasta, b"gnl|BL_ORD_ID") || NStr::contains(fasta, b"lcl|Subject_")
}

/// Spaces up to a width
fn s_pad(out: &CNcbiOstream, width: usize, used: usize) {
    CAlignFormatUtil::add_space(out, width.wrapping_sub(used));
}

impl CShowBlastDefline<'_> {
    /// Returns concatenated fasta string of the best id, with the gi before it if `show_gi`
    pub fn get_seq_id_list_string(id: &[CSeq_id], show_gi: bool) -> string {
        let mut id_string = string::new();
        let mut found_gi = false;
        let best_id = find_best_choice(id, |id| id.text_score());
        if show_gi && let Some(itr) = id.iter().find(|id| id.is_gi()) {
            id_string.extend(itr.as_fasta_string());
            found_gi = true;
        }
        if let Some(best_id) = best_id.filter(|id| !id.is_gi()) {
            if found_gi {
                id_string.push(b'|');
            }
            if best_id.is_local() {
                best_id.get_label(&mut id_string, eContent, 0);
            } else {
                id_string.extend(best_id.as_fasta_string());
            }
        }
        id_string
    }

    /// Returns the ids of a sequence; the first word of the title instead of an id that BLAST made up
    pub fn get_seq_id_list(bh: &CBioseq_Handle) -> Result<Vec<CSeq_id>, CException> {
        Self::get_seq_id_list_of(bh, bh.get_ids())
    }

    /// `GetSeqIdList` with some of the ids
    pub fn get_seq_id_list_of(bh: &CBioseq_Handle, original_seqids: &[CSeq_id]) -> Result<Vec<CSeq_id>, CException> {
        let mut ids = Vec::with_capacity(original_seqids.len());
        for itr in original_seqids {
            let mut id_token = string::new();
            let fasta = itr.as_fasta_string();
            if (matches!(itr, CSeq_id::e_General(_)) && NStr::contains(&fasta, b"gnl|BL_ORD_ID")) || NStr::contains(&fasta, b"lcl|Subject_") {
                let defline = generate_defline(bh, 0)?;
                id_token = defline.split(|&c| c == b' ').next().unwrap_or_default().to_vec();
            }
            ids.push(if id_token.is_empty() { itr.clone() } else { CSeq_id::e_Local(CObject_id::e_Str(id_token)) });
        }
        Ok(ids)
    }

    /// Returns sequence id and a BLAST defline as strings
    pub fn get_bioseq_handle_defline_and_id(handle: &CBioseq_Handle, use_this_gi: &[TGi], show_gi: bool, this_gi_first: TGi) -> Result<(string, string), CException> {
        let mut bdl = extract_blast_deflines(handle)?;
        if bdl.is_empty() {
            let ids = Self::get_seq_id_list(handle)?;
            return Ok((Self::get_seq_id_list_string(&ids, show_gi), generate_defline(handle, 0)?));
        }
        let (mut seqid, mut defline) = (string::new(), string::new());
        put_target_gi_first(&mut bdl, this_gi_first);
        let mut is_first = true;
        for iter in &bdl {
            let cur_id = &iter.seqid;
            let cur_gi = find_gi(cur_id);
            if use_this_gi.is_empty() || (cur_gi > ZERO_GI && use_this_gi.contains(&cur_gi)) {
                if is_first {
                    seqid = Self::get_seq_id_list_string(cur_id, show_gi);
                }
                if let Some(title) = &iter.title {
                    if is_first {
                        defline = title.clone();
                    } else {
                        let mut concat_acc = string::new();
                        deref(worst_rank_id(cur_id))?.get_label(&mut concat_acc, eFasta, 0);
                        let gi = if show_gi && cur_gi > ZERO_GI { STR!("gi|", cur_gi.to_string(), "|") } else { string::new() };
                        defline.extend(STR!(" >", gi, concat_acc, " ", title));
                    }
                    is_first = false;
                }
            }
        }
        Ok((seqid, defline))
    }

    fn x_reg_get(&self, name: &str) -> string {
        self.m_Reg.as_ref().map_or(string::new(), |reg| reg.get(&self.m_BlastType, name.as_bytes()))
    }

    fn x_seq_url_info(&self, gi: TGi, accession: string, blast_rank: i32, seq_range: CRange<TSeqPos>, flip: bool, taxid: TTaxId) -> SSeqURLInfo {
        SSeqURLInfo {
            user_url: self.x_reg_get("TOOL_URL"),
            blast_type: self.m_BlastType.clone(),
            is_db_na: self.m_IsDbNa,
            database: self.m_Database.clone(),
            rid: self.m_Rid.clone(),
            query_number: self.m_QueryNumber,
            gi,
            accession,
            blast_rank,
            new_win: self.m_Option & eNewTargetWindow != 0,
            seq_range,
            flip,
            taxid,
            ..Default::default()
        }
    }

    /// Internal function to return the defline info
    fn x_fill_defline_and_id(&self, handle: Option<&CBioseq_Handle>, aln_id: &CSeq_id, use_this_seqid: &[string], sdl: &mut SDeflineInfo, blast_rank: i32) -> Result<(), CException> {
        let Some(handle) = handle else { return Ok(()) }; // invalid handle.
        sdl.defline.clear();
        // get id (sdl->id, sdl-gi)
        let ids = CAlignFormatUtil::get_display_ids(handle, aln_id, use_this_seqid)?;
        sdl.id = ids.wid;
        sdl.gi = ids.gi;
        let id = deref(sdl.id.as_ref())?;

        // get id_url
        if self.m_Option & eHtml != 0 {
            let mut accession = string::new();
            id.get_label(&mut accession, eContent, CSeq_id::fLabel_Default);
            sdl.score_url = b"<a href=#".to_vec();
            if self.m_PositionIndex >= 0 {
                sdl.score_url.extend(STR!("_", self.m_PositionIndex.to_string(), "_"));
            }
            sdl.score_url.extend(if sdl.gi == ZERO_GI { accession.clone() } else { sdl.gi.to_string().into_bytes() });
            sdl.score_url.push(b'>');

            let info = self.m_ScoreList.get((blast_rank - 1) as usize);
            let seq_range = info.map_or(CRange::new(0, 0), |i| i.subj_range);
            let flip = info.is_some_and(|i| i.flip);
            let mut seq_url_info = self.x_seq_url_info(sdl.gi, accession, blast_rank, seq_range, flip, INVALID_TAX_ID);
            seq_url_info.resources_url = self.x_reg_get("RESOURCE_URL");
            if id.is_local() {
                // get taxid info
                if let Some(taxid) = extract_blast_deflines(handle)?.iter().find_map(|bdl| bdl.taxid) {
                    seq_url_info.taxid = taxid;
                }
            }
            sdl.id_url = CAlignFormatUtil::get_id_url_of(&mut seq_url_info, aln_id, self.m_ScopeRef)?;
        }
        sdl.defline = generate_defline(deref(self.m_ScopeRef.get_bioseq_handle(id)?.as_ref())?, fLeavePrefixSuffix)?;
        Ok(())
    }

    /// `master_range`: the part of the query that was searched, for its coverage
    pub fn new<'a>(seqalign: &'a CSeq_align_set, scope: &'a CScope, line_length: usize, num_defline_to_show: usize, translated_nuc_alignment: bool, master_range: Option<CRange<TSeqPos>>) -> CShowBlastDefline<'a> {
        CShowBlastDefline {
            m_AlnSetRef: seqalign,
            m_ScopeRef: scope,
            m_LineLen: line_length,
            m_NumToShow: num_defline_to_show,
            m_TranslatedNucAlignment: translated_nuc_alignment,
            m_SkipFrom: -1,
            m_SkipTo: -1,
            m_MasterRange: master_range.filter(|r| r.get_from() < r.get_to()),
            m_Option: 0,
            m_QueryNumber: 0,
            m_Rid: string::new(),
            m_IsDbNa: true,
            m_Database: string::new(),
            m_BlastType: string::new(),
            m_PsiblastStatus: eFirstPass,
            m_PositionIndex: -1,
            m_Reg: None,
            m_ScoreList: Vec::new(),
            m_MaxScoreLen: 0,
            m_MaxEvalueLen: 0,
            m_MaxSumNLen: 0,
            m_MaxTotalScoreLen: 0,
            m_MaxPercentIdentityLen: 0,
            m_QueryLength: 1,
        }
    }

    /// Display options
    pub fn set_option(&mut self, option: i32) {
        self.m_Option = option;
    }

    /// Set psiblast specific options.
    pub fn setup_psiblast(&mut self, status: PsiblastStatus) {
        self.m_PsiblastStatus = status;
    }

    /// Set query number
    pub fn set_query_number(&mut self, number: i32) {
        self.m_QueryNumber = number;
    }

    /// Set the alignments that are not shown
    pub fn set_skip_range(&mut self, from: i32, to: i32) {
        self.m_SkipFrom = from;
        self.m_SkipTo = to;
    }

    /// Set blast request id
    pub fn set_rid(&mut self, rid: string) {
        self.m_Rid = rid;
    }

    /// Set database type: nucleotide or not
    pub fn set_db_type(&mut self, is_na: bool) {
        self.m_IsDbNa = is_na;
    }

    /// Set database name
    pub fn set_db_name(&mut self, database: string) {
        self.m_Database = database;
    }

    /// Set index of the results, for links within a page
    pub fn set_result_pos_index(&mut self, index: i32) {
        self.m_PositionIndex = index;
    }

    /// Display defline
    fn x_display_defline(&self, out: &CNcbiOstream) -> Result<(), CException> {
        let has = |option| self.m_Option & option != 0;
        let add_space = |n| CAlignFormatUtil::add_space(out, n);
        let use_long_seqids = has(eLongSeqId);
        if !has(eNoShowHeader) {
            if self.m_PsiblastStatus == eFirstPass || self.m_PsiblastStatus == eRepeatPass {
                add_space(self.m_LineLen + kTwoSpaceMargin.len());
                out.write(kScore);
                s_pad(out, self.m_MaxScoreLen, kScore.len());
                add_space(kTwoSpaceMargin.len());
                if has(eShowTotalScore) {
                    out.write(kTotal);
                    s_pad(out, self.m_MaxTotalScoreLen, kTotal.len());
                    add_space(kTwoSpaceMargin.len());
                }
                if has(eShowQueryCoverage) {
                    out.write(kQueryCov);
                    add_space(kTwoSpaceMargin.len());
                }
                add_space(2); // E align to l of value
                out.write(kE);
                if has(eShowPercentIdent) {
                    s_pad(out, self.m_MaxEvalueLen, kValue.len());
                    add_space(2 * kTwoSpaceMargin.len() + kOneSpaceMargin.len());
                    out.write(kMax); // "Max" - "ident" -second line
                }
                out.write("\n");
                out.write(kHeader);
                s_pad(out, self.m_LineLen, kHeader.len());
                add_space(kOneSpaceMargin.len());
                out.write(*kBits);
                s_pad(out, self.m_MaxScoreLen, kBits.len());
                add_space(kTwoSpaceMargin.len());
                if has(eShowTotalScore) {
                    add_space(kOneSpaceMargin.len());
                    out.write(kScoreLine2);
                    s_pad(out, self.m_MaxTotalScoreLen, kTotal.len());
                    add_space(kTwoSpaceMargin.len());
                }
                if has(eShowQueryCoverage) {
                    out.write(kQueryCovLine2);
                    add_space(kTwoSpaceMargin.len());
                    add_space(kOneSpaceMargin.len());
                }
                out.write(kValue);
                if has(eShowSumN) || has(eShowPercentIdent) {
                    s_pad(out, self.m_MaxEvalueLen, kValue.len());
                    add_space(kTwoSpaceMargin.len());
                }
                if has(eShowSumN) {
                    out.write(kN);
                }
                if has(eShowPercentIdent) {
                    out.write(kIdentLine2);
                }
                out.write("\n");
            }
            if self.m_PsiblastStatus == eRepeatPass {
                out.write(STR!(kRepeatHeader, "\n"));
            }
            if self.m_PsiblastStatus == eNewPass {
                out.write(STR!(kNewSeqHeader, "\n"));
            }
            out.write("\n");
        }

        for iter in &self.m_ScoreList {
            let sdl = self.x_get_defline_info(&iter.id, &iter.use_this_seqid, iter.blast_rank)?;
            let mut line_length = 0usize;
            let mut line_component = string::new();
            let id_link = has(eHtml) && !sdl.id_url.is_empty();
            if id_link {
                out.write(&sdl.id_url);
            }
            if has(eShowGi) && sdl.gi > ZERO_GI {
                line_component = STR!("gi|", sdl.gi.to_string(), "|");
                out.write(&line_component);
                line_length += line_component.len();
            }
            if let Some(id) = &sdl.id {
                let fasta = id.as_fasta_string();
                if !s_is_generated_id(&fasta) {
                    let mut id_str = if use_long_seqids || (has(eShowGi) && !id.is_gi()) { fasta.clone() } else { STR!(CAlignFormatUtil::get_bare_id(id), " ") };
                    if id_str.starts_with(b"lcl|") {
                        id_str = fasta.get(4..).unwrap_or_default().to_vec();
                    }
                    out.write(&id_str);
                    line_length += id_str.len();
                }
            }
            if id_link {
                out.write("</a>");
            }
            let line_component = STR!(if line_component.is_empty() { "" } else { "  " }, sdl.defline);
            // `substr(0, n)`: with an n below zero it is all of the text
            let left = |n: usize| &line_component[..n.min(line_component.len())];
            let actual_line_component = if line_component.len() + line_length > self.m_LineLen {
                STR!(left(self.m_LineLen.wrapping_sub(line_length).wrapping_sub(3)), kEllipsis)
            } else {
                line_component.clone()
            };
            if has(eHtml) {
                out.write(html_encode(&actual_line_component));
            } else {
                out.write(&actual_line_component);
            }
            line_length += actual_line_component.len();
            s_pad(out, self.m_LineLen, line_length);
            out.write(kTwoSpaceMargin);

            let score_link = has(eHtml) && !sdl.score_url.is_empty();
            if score_link {
                out.write(&sdl.score_url);
            }
            out.write(&iter.bit_string);
            if score_link {
                out.write("</a>");
            }
            s_pad(out, self.m_MaxScoreLen, iter.bit_string.len());

            if has(eShowTotalScore) {
                out.write(STR!(kTwoSpaceMargin, kOneSpaceMargin, iter.total_bit_string));
                s_pad(out, self.m_MaxTotalScoreLen, iter.total_bit_string.len());
            }
            if has(eShowQueryCoverage) {
                let percent_coverage = iter.percent_coverage.to_string();
                out.write(STR!(kTwoSpaceMargin, percent_coverage, "%"));
                s_pad(out, kQueryCov.len(), percent_coverage.len() + 1);
            }

            out.write(STR!(kTwoSpaceMargin, iter.evalue_string));
            s_pad(out, self.m_MaxEvalueLen, iter.evalue_string.len());
            if has(eShowSumN) {
                let sum_n = iter.sum_n.to_string();
                out.write(STR!(kTwoSpaceMargin, sum_n));
                s_pad(out, self.m_MaxSumNLen, sum_n.len());
            }
            if has(eShowPercentIdent) {
                let mut percent_identity = (0.5 + iter.percent_identity) as i32;
                if percent_identity > 100 {
                    percent_identity = 99;
                }
                let percent_identity = percent_identity.to_string();
                out.write(STR!(kTwoSpaceMargin, percent_identity, "%"));
                s_pad(out, self.m_MaxPercentIdentityLen, percent_identity.len());
            }
            out.write("\n");
        }
        Ok(())
    }

    /// Display defline
    pub fn display_blast_defline(&mut self, out: &CNcbiOstream) -> Result<(), CException> {
        self.x_init_defline_table()?;
        self.x_display_defline(out)
    }

    /// Initialize the list of scores and the widths of the columns
    fn x_init_defline_table(&mut self) -> Result<(), CException> {
        let mut is_first_aln = true;
        let mut num_align = 0usize;
        let mut previous_id: Option<&CSeq_id> = None;
        self.m_MaxScoreLen = kBits.len();
        self.m_MaxEvalueLen = kValue.len();
        self.m_MaxSumNLen = 1;
        self.m_MaxTotalScoreLen = kTotal.len();
        self.m_MaxPercentIdentityLen = kIdentity.len();
        if self.m_Option & eHtml != 0 {
            let mut reg = CNcbiRegistry::default();
            reg.read(&b".ncbirc".to_vec())?;
            self.m_Reg = Some(reg);
        }

        let mut hit = CSeq_align_set::default();
        self.m_QueryLength = 1;
        for (ialn, iter) in self.m_AlnSetRef.iter().enumerate() {
            if num_align >= self.m_NumToShow {
                break;
            }
            let ialn = ialn as i32;
            if ialn < self.m_SkipTo && ialn >= self.m_SkipFrom {
                continue;
            }
            if is_first_aln {
                let master = self.m_ScopeRef.get_bioseq_handle(iter.get_seq_id(0)?)?;
                self.m_QueryLength = match self.m_MasterRange {
                    Some(range) => range.get_length() as i32,
                    None => deref(master)?.get_bioseq_length()? as i32,
                };
            }
            let subid = iter.get_seq_id(1)?;
            if !is_first_aln && !subid.r#match(deref(previous_id)?) {
                self.x_add_hit(&mut hit, num_align as i32, false)?;
                num_align += 1; // Only increment if new subject ID found.
            }
            if num_align < self.m_NumToShow {
                // no adding if number to show already reached
                hit.push(iter.clone());
            }
            is_first_aln = false;
            previous_id = Some(subid);
        }

        // the last hit
        self.x_add_hit(&mut hit, num_align as i32, true)
    }

    fn x_add_hit(&mut self, hit: &mut CSeq_align_set, num_align: i32, last: bool) -> Result<(), CException> {
        let Some(sci) = self.x_get_score_info_for_table(hit, num_align)? else { return Ok(()) };
        self.m_MaxScoreLen = self.m_MaxScoreLen.max(sci.bit_string.len());
        if self.m_MaxTotalScoreLen < sci.total_bit_string.len() {
            // the original sets the width of the other column for the last hit
            *(if last { &mut self.m_MaxScoreLen } else { &mut self.m_MaxTotalScoreLen }) = sci.total_bit_string.len();
        }
        let percent_identity = CAlignFormatUtil::get_percent_match(sci.r#match, sci.align_length);
        self.m_MaxPercentIdentityLen = self.m_MaxPercentIdentityLen.max(percent_identity.to_string().len());
        self.m_MaxEvalueLen = self.m_MaxEvalueLen.max(sci.evalue_string.len());
        self.m_MaxSumNLen = self.m_MaxSumNLen.max(sci.sum_n.to_string().len());
        self.m_ScoreList.push(sci);
        hit.clear();
        Ok(())
    }

    /// Internal function to return score info
    fn x_get_score_info_for_table(&self, aln: &CSeq_align_set, blast_rank: i32) -> Result<Option<SScoreInfo>, CException> {
        if aln.is_empty() {
            return Ok(None);
        }
        // Get params from ASN
        let mut seq_set_info = CAlignFormatUtil::get_seq_align_set_calc_params_from_asn(aln)?;
        if seq_set_info.hsp_num == 0 {
            // calulated params are not in ASN - calculate now
            seq_set_info = deref(CAlignFormatUtil::get_seq_align_set_calc_params(aln, self.m_QueryLength, self.m_TranslatedNucAlignment)?)?;
        }
        let i = seq_set_info;
        let (evalue_string, bit_string, total_bit_string, _) = CAlignFormatUtil::get_score_string(i.evalue, i.bit_score, i.total_bit_score, i.raw_score);
        Ok(Some(SScoreInfo {
            id: i.id,
            total_bit_string,
            bit_string,
            evalue_string,
            percent_coverage: i.percent_coverage,
            percent_identity: i.percent_identity,
            use_this_seqid: i.use_this_seq,
            sum_n: if i.sum_n == -1 { 1 } else { i.sum_n },
            r#match: i.r#match,
            align_length: i.align_length,
            subj_range: i.subj_range,
            flip: i.flip,
            blast_rank: blast_rank + 1,
        }))
    }

    /// Internal function to return defline info
    fn x_get_defline_info(&self, id: &CSeq_id, use_this_seqid: &[string], blast_rank: i32) -> Result<SDeflineInfo, CException> {
        let unknown = || SDeflineInfo { id: Some(id.clone()), gi: ZERO_GI, defline: b"Unknown".to_vec(), id_url: string::new(), score_url: string::new() };
        let mut sdl = unknown();
        let filled = self.m_ScopeRef.get_bioseq_handle(id).and_then(|handle| self.x_fill_defline_and_id(handle.as_ref(), id, use_this_seqid, &mut sdl, blast_rank));
        if filled.is_err() {
            sdl = unknown();
            if let CSeq_id::e_Gi(gi) = id {
                sdl.gi = *gi;
            }
            if self.m_Option & eHtml != 0 {
                let mut accession = string::new();
                id.get_label(&mut accession, eContent, CSeq_id::fLabel_Default);
                let mut seq_url_info = self.x_seq_url_info(sdl.gi, accession, blast_rank, CRange::new(0, 0), false, 0);
                sdl.id_url = CAlignFormatUtil::get_id_url_of(&mut seq_url_info, id, self.m_ScopeRef)?;
            }
        }
        Ok(sdl)
    }
}

/// `CBlast_def_line_set::PutTargetGiFirst`
fn put_target_gi_first(bdl: &mut Vec<CBlast_def_line>, gi: TGi) {
    if gi > ZERO_GI && let Some(pos) = bdl.iter().position(|iter| iter.seqid.iter().any(|id| matches!(id, CSeq_id::e_Gi(g) if *g == gi))) {
        let first = bdl.remove(pos);
        bdl.insert(0, first);
    }
}
