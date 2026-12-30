//! objtools/blast/blastdb_format/seq_formatter: prints sequences of BLAST databases in the formats of `blastdbcmd`.
use super::blastdb_dataextract::{BlastDeflineFields, CBlastDeflineUtil, CBlastSeqUtil};
use super::invalid_data_exception::CInvalidDataException;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::string;
use crate::objects::*;
use crate::objmgr::object_manager::CObjectManager;
use crate::objmgr::scope::CScope;
use crate::objmgr::util::fasta_ostream::{CFastaOstream, EMaskType::eSoftMask};
use crate::objtools::blast::seqdb_reader::seqdb::{CSeqDB, TSequenceRanges};
use crate::objtools::blast::seqdb_reader::seqdbcommon::{ESeqDBIdType, seq_db_simplify_seqid};
use crate::serial::objistrasnb::eFNP_Default;
use crate::serial::objostrasn::CObjectOStreamAsn;
use crate::util::range::TSeqRange;
use crate::{NCBI_THROW, STR};
use std::sync::Arc;

pub struct CBlastDB_FormatterConfig {
    pub m_SeqRange: TSeqRange,
    pub m_Strand: ENa_strand,
    pub m_UseCtrlA: bool,
    pub m_FiltAlgoId: i32,
    pub m_FmtAlgoId: i32,
}

impl Default for CBlastDB_FormatterConfig {
    fn default() -> Self {
        CBlastDB_FormatterConfig { m_SeqRange: TSeqRange::default(), m_Strand: eNa_strand_other, m_UseCtrlA: false, m_FiltAlgoId: -1, m_FmtAlgoId: -1 }
    }
}

/// Customizable sequence formatter interface
pub trait CBlastDB_Formatter {
    /// Prints one sequence; without `target_id` (empty), all of its deflines. 0 on success.
    fn write(&mut self, oid: i32, config: &CBlastDB_FormatterConfig, target_id: &string) -> Result<i32, CException>;
    fn dump_all(&mut self, config: &CBlastDB_FormatterConfig) -> Result<(), CException>;
}

/// Customizable sequence formatter: a format with a `%` and a letter for each field
pub struct CBlastDB_SeqFormatter<'a> {
    /// Stream to write output
    m_Out: CNcbiOstream,
    /// The output format specification
    m_FmtSpec: string,
    /// The BLAST database from which to extract data
    m_BlastDb: &'a CSeqDB,
    /// Vector of separators
    m_Seperators: Vec<string>,
    /// Vector of replacement types
    m_ReplTypes: Vec<u8>,
    m_GetDefline: bool,
    m_DeflineFields: BlastDeflineFields,
    m_OtherFields: u32,
}

// EOtherFields
const e_seq: usize = 0;
const e_mask: usize = 1;
const e_hash: usize = 2;
const e_max_other_fields: usize = 3;

impl<'a> CBlastDB_SeqFormatter<'a> {
    pub fn new(format_spec: &[u8], blastdb: &'a CSeqDB, out: &CNcbiOstream) -> Result<Self, CException> {
        let mut r = CBlastDB_SeqFormatter {
            m_Out: out.clone(),
            m_FmtSpec: format_spec.to_vec(),
            m_BlastDb: blastdb,
            m_Seperators: vec![],
            m_ReplTypes: vec![],
            m_GetDefline: false,
            m_DeflineFields: BlastDeflineFields::default(),
            m_OtherFields: 0,
        };
        // Record where the offsets where the replacements must occur
        let mut sp = string::new();
        let mut i = 0;
        while i < r.m_FmtSpec.len() {
            if r.m_FmtSpec[i] == b'%' {
                let next = r.m_FmtSpec.get(i + 1).copied().unwrap_or(0);
                i += 2;
                if next == b'%' {
                    // remove the escape character for '%'
                    sp.push(next);
                    continue;
                }
                r.m_ReplTypes.push(next);
                r.m_Seperators.push(std::mem::take(&mut sp));
            } else {
                sp.push(r.m_FmtSpec[i]);
                i += 1;
            }
        }
        r.m_Seperators.push(sp);

        if r.m_ReplTypes.is_empty() || r.m_ReplTypes.len() + 1 != r.m_Seperators.len() {
            NCBI_THROW!(CInvalidDataException, eInvalidInput, "Invalid format specification");
        }

        r.x_data_required();
        Ok(r)
    }

    fn x_data_required(&mut self) {
        for fmt in &self.m_ReplTypes {
            let fields = &mut self.m_DeflineFields;
            let field = match fmt {
                b's' => {
                    self.m_OtherFields |= 1 << e_seq;
                    continue;
                }
                b'h' => {
                    self.m_OtherFields |= 1 << e_hash;
                    continue;
                }
                b'm' => {
                    self.m_OtherFields |= 1 << e_mask;
                    continue;
                }
                b'a' => &mut fields.accession,
                b'i' => &mut fields.seq_id,
                b'g' => &mut fields.gi,
                b't' => &mut fields.title,
                b'T' => &mut fields.tax_id,
                b'X' => &mut fields.leaf_node_tax_ids,
                b'P' => &mut fields.pig,
                b'L' | b'B' | b'K' | b'S' => &mut fields.tax_names,
                b'C' | b'N' => &mut fields.leaf_node_tax_names,
                b'e' => &mut fields.membership,
                b'n' => &mut fields.links,
                b'd' => &mut fields.asn_defline,
                _ => continue,
            };
            *field = true;
            self.m_GetDefline = true;
        }
    }

    /// Transform the sequence into a string for its output
    fn x_print(&mut self, oid: i32, defline_data: &[string], other_fields: &[string]) -> Result<(), CException> {
        use CBlastDeflineUtil as D;
        for (sep, fmt) in self.m_Seperators.iter().zip(&self.m_ReplTypes) {
            self.m_Out.write(sep);
            let field = match fmt {
                b's' => &other_fields[e_seq],
                b'a' => &defline_data[D::accession],
                b'i' => &defline_data[D::seq_id],
                b'g' => &defline_data[D::gi],
                b'o' => &oid.to_string().into(),
                b't' => &defline_data[D::title],
                b'h' => &other_fields[e_hash],
                b'l' => &self.m_BlastDb.get_seq_length(oid)?.to_string().into(),
                b'T' => &defline_data[D::tax_id],
                b'X' => &defline_data[D::leaf_node_tax_ids],
                b'P' => &defline_data[D::pig],
                b'L' => &defline_data[D::common_name],
                b'C' => &defline_data[D::leaf_node_common_names],
                b'B' => &defline_data[D::blast_name],
                b'K' => &defline_data[D::super_kingdom],
                b'S' => &defline_data[D::scientific_name],
                b'N' => &defline_data[D::leaf_node_scientific_names],
                b'm' => &other_fields[e_mask],
                b'e' => &defline_data[D::membership],
                b'n' => &defline_data[D::links],
                b'd' => &defline_data[D::asn_defline],
                _ => NCBI_THROW!(CInvalidDataException, eInvalidInput, STR!("Unrecognized format specification: '%", [*fmt], "'")),
            };
            self.m_Out.write(field);
        }
        self.m_Out.write(self.m_Seperators.last().unwrap());
        self.m_Out.write(b"\n");
        self.m_Out.flush();
        Ok(())
    }

    fn x_get_seq_hash(&self, oid: i32) -> Result<string, CException> {
        let mut seq = string::new();
        self.m_BlastDb.get_sequence_as_string(oid, &mut seq, TSeqRange::default())?;
        let hash = CBlastSeqUtil::get_seq_hash(&seq);
        // showbase, hex, uppercase; 0 has no base
        Ok(if hash == 0 { b"0".to_vec() } else { format!("0X{hash:X}").into() })
    }

    fn x_get_seq_mask(&self, oid: i32, algo_id: i32) -> Result<string, CException> {
        let mut masks = TSequenceRanges::new();
        self.m_BlastDb.get_mask_data(oid, algo_id, &mut masks)?;
        Ok(CBlastSeqUtil::get_masks_string(&masks))
    }

    fn x_get_seq(&self, oid: i32, config: &CBlastDB_FormatterConfig, seq: &mut string) -> Result<(), CException> {
        let mut r = TSeqRange::default();
        if config.m_SeqRange.not_empty() {
            let length = self.m_BlastDb.get_seq_length(oid)? as TSeqPos;
            r = config.m_SeqRange;
            if length <= config.m_SeqRange.get_to() {
                r.set_to(length.wrapping_sub(1));
            }
        }

        self.m_BlastDb.get_sequence_as_string(oid, seq, if r.empty() { TSeqRange::default() } else { r })?;

        if config.m_FiltAlgoId >= 0 {
            let mut masks = TSequenceRanges::new();
            self.m_BlastDb.get_mask_data(oid, config.m_FiltAlgoId, &mut masks)?;
            if !masks.empty() {
                CBlastSeqUtil::apply_seq_mask(seq, &masks, if r.empty() { TSeqRange::get_empty() } else { r });
            }
        }

        if config.m_Strand == eNa_strand_minus {
            CBlastSeqUtil::get_reverse_strand_seq(seq)?;
        }
        Ok(())
    }
}

impl CBlastDB_Formatter for CBlastDB_SeqFormatter<'_> {
    fn write(&mut self, oid: i32, config: &CBlastDB_FormatterConfig, target_id: &string) -> Result<i32, CException> {
        let status = -1;
        let mut other_fields = vec![string::new(); e_max_other_fields];
        if self.m_OtherFields & (1 << e_seq) != 0 {
            self.x_get_seq(oid, config, &mut other_fields[e_seq])?;
        }
        if self.m_OtherFields & (1 << e_hash) != 0 {
            other_fields[e_hash] = self.x_get_seq_hash(oid)?;
        }
        if self.m_OtherFields & (1 << e_mask) != 0 {
            other_fields[e_mask] = self.x_get_seq_mask(oid, config.m_FmtAlgoId)?;
        }

        let mut defline_data = vec![string::new(); CBlastDeflineUtil::max_index];
        if self.m_GetDefline {
            let Some(df_set) = self.m_BlastDb.get_hdr(oid)? else {
                return Ok(status);
            };
            if target_id.is_empty() {
                if self.m_DeflineFields.asn_defline {
                    let mut os = CObjectOStreamAsn::new(eFNP_Default);
                    os.write(&*df_set)?;
                    self.m_Out.write(&os.into_bytes());
                    return Ok(0);
                }

                for itr in df_set.iter() {
                    CBlastDeflineUtil::extract_data_from_blast_defline(itr, &mut defline_data, self.m_DeflineFields, false)?;
                    self.x_print(oid, &defline_data, &other_fields)?;
                }
            } else {
                CBlastDeflineUtil::extract_data_from_blast_defline_set(&df_set, &mut defline_data, self.m_DeflineFields, target_id, false)?;
                self.x_print(oid, &defline_data, &other_fields)?;
            }
        } else {
            self.x_print(oid, &defline_data, &other_fields)?;
        }
        Ok(0)
    }

    fn dump_all(&mut self, config: &CBlastDB_FormatterConfig) -> Result<(), CException> {
        let mut i = 0;
        while self.m_BlastDb.check_or_find_oid(&mut i)? {
            self.write(i, config, &string::new())?;
            i += 1;
        }
        Ok(())
    }
}

/// The titles that a title is joined from get Ctrl-A between them, if they begin with an id.
fn s_rejoin_defline_title(title: &string, use_ctrl_a: bool) -> Result<string, CException> {
    const kStandardSeparator: &[u8] = b" >";
    let kSeparator = if use_ctrl_a { b"\x01" } else { kStandardSeparator };
    let mut retval = string::new();
    let mut tokens = Vec::new();
    NStr::split(title, kStandardSeparator, &mut tokens, NStr::fSplit_ByPattern)?;
    for (idx, token) in tokens.iter().enumerate() {
        if idx == 0 {
            retval.extend_from_slice(token);
            continue;
        }
        let pos = token.iter().position(|&c| c == b' ');
        let kPossibleId = &token[..pos.unwrap_or(token.len())];
        let mut seqids = Vec::new();
        let _ = CSeq_id::parse_ids(&mut seqids, kPossibleId, CSeq_id::fParse_PartialOK);
        retval.extend_from_slice(if !seqids.is_empty() { kSeparator } else { kStandardSeparator });
        retval.extend_from_slice(token);
    }
    Ok(retval)
}

fn s_replace_ctrl_as_in_title(bioseq: &mut CBioseq) -> Result<(), CException> {
    for desc in bioseq.descr.get_or_insert_default().iter_mut() {
        if let CSeqdesc::e_Title(title) = desc {
            *title = s_rejoin_defline_title(title, true)?;
            break;
        }
    }
    Ok(())
}

/// FASTA
pub struct CBlastDB_FastaFormatter<'a> {
    m_BlastDb: &'a CSeqDB,
    m_Out: CNcbiOstream,
    m_fasta: CFastaOstream,
    m_UseLongSeqIds: bool,
}

impl<'a> CBlastDB_FastaFormatter<'a> {
    pub fn new(blastdb: &'a CSeqDB, out: &CNcbiOstream, width: TSeqPos, use_long_seq_id: bool) -> Self {
        let mut m_fasta = CFastaOstream::new(out.clone());
        m_fasta.set_all_flags(CFastaOstream::fKeepGTSigns | CFastaOstream::fNoExpensiveOps | CFastaOstream::fEnableGI);
        m_fasta.set_width(width);
        CBlastDB_FastaFormatter { m_BlastDb: blastdb, m_Out: out.clone(), m_fasta, m_UseLongSeqIds: use_long_seq_id }
    }
}

fn s_get_mask_seq_loc(mask_ranges: &TSequenceRanges, id: &CSeq_id) -> CSeq_loc {
    let mask = |itr: crate::objtools::blast::seqdb_reader::seqdb::TOffsetPair| CSeq_loc::e_Int(CSeq_interval { from: itr.first, to: itr.second.wrapping_sub(1), id: id.clone(), ..Default::default() });
    CSeq_loc::e_Mix(CSeq_loc_mix(mask_ranges.iter().map(mask).collect()))
}

impl CBlastDB_Formatter for CBlastDB_FastaFormatter<'_> {
    fn write(&mut self, oid: i32, config: &CBlastDB_FormatterConfig, target_id: &string) -> Result<i32, CException> {
        let status = -1;
        let bioseq = if !target_id.is_empty() {
            match NStr::string_to_int8(target_id, 0, 10) {
                Err(_) => {
                    let seq_id = CSeq_id::from_string(target_id, CSeq_id::fParse_PartialOK | CSeq_id::fParse_Default)?;
                    self.m_BlastDb.get_bioseq(oid, 0, Some(&seq_id))?
                }
                Ok(num_id) => self.m_BlastDb.get_bioseq(oid, num_id, None)?,
            }
        } else {
            self.m_BlastDb.get_bioseq(oid, 0, None)?
        };
        let Some(mut bioseq) = bioseq else {
            return Ok(status);
        };

        if config.m_Strand == eNa_strand_minus {
            self.m_fasta.set_flag(CFastaOstream::fReverseStrand);
        } else {
            self.m_fasta.reset_flag(CFastaOstream::fReverseStrand);
        }

        if config.m_FiltAlgoId != -1 {
            // Handle masking: a sequence without masks keeps those of the one before it.
            let mut masks = TSequenceRanges::new();
            self.m_BlastDb.get_mask_data(oid, config.m_FiltAlgoId, &mut masks)?;
            if !masks.empty() {
                let mask_loc = s_get_mask_seq_loc(&masks, deref(find_best_choice(&bioseq.id, CSeq_id::best_rank_score))?);
                self.m_fasta.set_mask(eSoftMask, Some(mask_loc));
            }
        } else {
            self.m_fasta.set_mask(eSoftMask, None);
        }

        // Handle range
        let mut range = None;
        if config.m_SeqRange.not_empty() {
            let length = self.m_BlastDb.get_seq_length(oid)? as TSeqPos;
            let mut r = config.m_SeqRange;
            if length <= config.m_SeqRange.get_to() {
                r.set_to(length.wrapping_sub(1));
            }
            if !r.empty() {
                let id = deref(find_best_choice(&bioseq.id, CSeq_id::best_rank_score))?.clone();
                range = Some(CSeq_loc::e_Int(CSeq_interval { id, from: r.get_from(), to: r.get_to(), ..Default::default() }));
            }
        }

        if self.m_UseLongSeqIds {
            if config.m_UseCtrlA {
                s_replace_ctrl_as_in_title(&mut bioseq)?;
            }
            let scope = CScope::new();
            if let Some(range) = &mut range
                && config.m_Strand == eNa_strand_minus
            {
                range.set_strand(eNa_strand_minus);
            }
            let handle = scope.add_bioseq(&Arc::new(bioseq), CObjectManager::kPriority_Default)?;
            self.m_fasta.write(&handle, range.as_ref())?;
        } else {
            let mut fasta_deflines = string::new();
            if range.is_none() {
                CBlastDeflineUtil::process_fasta_deflines(&bioseq, &mut fasta_deflines, config.m_UseCtrlA)?;
            } else {
                CBlastDeflineUtil::process_fasta_deflines_location(&bioseq, &mut fasta_deflines, config.m_UseCtrlA, range.as_ref(), config.m_Strand)?;
            }
            self.m_Out.write(&fasta_deflines);
            let scope = CScope::new();
            let handle = scope.add_bioseq(&Arc::new(bioseq), CObjectManager::kPriority_Default)?;
            self.m_fasta.write_sequence(&handle, range.as_ref())?;
        }
        Ok(0)
    }

    fn dump_all(&mut self, config: &CBlastDB_FormatterConfig) -> Result<(), CException> {
        let mut flags = CFastaOstream::fKeepGTSigns | CFastaOstream::fNoExpensiveOps | CFastaOstream::fEnableGI;
        if config.m_Strand == eNa_strand_minus {
            flags |= CFastaOstream::fReverseStrand;
        }
        self.m_fasta.set_all_flags(flags);

        let mut i = 0;
        while self.m_BlastDb.check_or_find_oid(&mut i)? {
            self.write(i, config, &string::new())?;
            i += 1;
        }
        Ok(())
    }
}

/// Bioseq in text ASN.1
pub struct CBlastDB_BioseqFormatter<'a> {
    m_BlastDb: &'a CSeqDB,
    m_Out: CNcbiOstream,
}

impl<'a> CBlastDB_BioseqFormatter<'a> {
    pub fn new(blastdb: &'a CSeqDB, out: &CNcbiOstream) -> Self {
        CBlastDB_BioseqFormatter { m_BlastDb: blastdb, m_Out: out.clone() }
    }
}

impl CBlastDB_Formatter for CBlastDB_BioseqFormatter<'_> {
    fn write(&mut self, oid: i32, _config: &CBlastDB_FormatterConfig, target_id: &string) -> Result<i32, CException> {
        let status = -1;
        let mut bioseq = self.m_BlastDb.get_bioseq(oid, 0, None)?;
        if !target_id.is_empty() {
            let seq_id = CSeq_id::from_string(target_id, CSeq_id::fParse_AnyRaw)?;

            let mut num_id = 0;
            let mut string_id = string::new();
            let mut simpler = false;
            let id_type = seq_db_simplify_seqid(&seq_id, Some(target_id), &mut num_id, &mut string_id, &mut simpler)?;
            bioseq = if id_type == ESeqDBIdType::eGiId { self.m_BlastDb.get_bioseq(oid, num_id, None)? } else { self.m_BlastDb.get_bioseq(oid, 0, Some(&seq_id))? };
        }
        let Some(bioseq) = bioseq else {
            return Ok(status);
        };

        let mut os = CObjectOStreamAsn::new(eFNP_Default);
        os.write(&bioseq)?;
        self.m_Out.write(&os.into_bytes());
        Ok(0)
    }

    fn dump_all(&mut self, config: &CBlastDB_FormatterConfig) -> Result<(), CException> {
        let mut i = 0;
        while self.m_BlastDb.check_or_find_oid(&mut i)? {
            self.write(i, config, &string::new())?;
            i += 1;
        }
        Ok(())
    }
}
