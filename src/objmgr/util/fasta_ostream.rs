//! objmgr/util: `CFastaOstream` of `sequence.cpp`: writes sequences in FASTA format.
//!
//! Left out: custom titles, the ways to show gaps that no program asks for (one dash, counts, modifiers), the check of
//! sequences that are made of others when fAssembleParts isn't set (those of BLAST databases aren't), and the flags that
//! nothing sets: fMapMasksUp and -Down, fHTMLEncode, fShowGnlAndAcc, fHideGenBankPrefix and the like.
use super::create_defline::{fFastaFormat, fLocalAnnotsOnly, generate_defline};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::string;
use crate::objects::seq::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::seq_loc::*;
use crate::objects::*;
use crate::objmgr::bioseq_handle::{CBioseq_Handle, EVectorCoding::eCoding_Iupac};
use crate::objmgr::object_manager::CObjectManager;
use super::seq_loc_util::{CObjmgrUtilException, ESeqLocCheck::*, get_length, seq_loc_check};
use crate::objmgr::seq_vector::CSeqVector;
use crate::objmgr::seq_vector_ci::{CSeqVector_CI, ECaseConversion};
use crate::objmgr::scope::CScope;
use crate::{NCBI_THROW, STR};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

#[derive(Clone, Copy, PartialEq, Eq)]
enum EGapMode {
    /// Multiple inline dashes.
    eGM_dashes,
    /// Multiple inline Ns or Xs as appropriate (default).
    eGM_letters,
}
use EGapMode::*;

/// Which residues to mask out in sequence output. (The eSoftMask and eHardMask of the original are also bits of a state.)
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EMaskType {
    /// write as lowercase rather than uppercase
    eSoftMask = 1,
    /// write as N for nucleotides, X for peptides
    eHardMask = 2,
}
use EMaskType::*;

pub type TFlags = i32;

/// Masking state by position
type TMSMap = BTreeMap<TSeqPos, i32>;

pub struct CFastaOstream {
    m_Out: CNcbiOstream,
    m_Flags: TFlags,
    m_SoftMask: Option<CSeq_loc>,
    m_HardMask: Option<CSeq_loc>,
    m_LC_Ns: string,
    m_LC_Xs: string,
    m_Dashes: string,
    m_UC_Ns: string,
    m_UC_Xs: string,
    m_GapMode: EGapMode,
    m_Width: usize,
    m_PreviousWholeIds: BTreeSet<CSeq_id_Handle>,
}

fn s_fasta_get_original_id(seq: &CBioseq) -> string {
    for desc in seq.descr.iter().flat_map(|d| d.iter()) {
        let CSeqdesc::e_User(usr) = desc else { continue };
        let CObject_id::e_Str(type_) = &usr.type_ else { continue };
        if !NStr::equal_nocase(type_, b"OrginalID") && !NStr::equal_nocase(type_, b"OriginalID") {
            continue;
        }
        for fld in &usr.data {
            if let (CObject_id::e_Str(label), CUser_field_C_Data::e_Str(data)) = (&fld.label, &fld.data)
                && NStr::equal_nocase(label, b"LocalId")
            {
                return data.clone();
            }
        }
    }
    string::new()
}

fn s_should_use_original_id(seq: &CBioseq) -> bool {
    seq.id.iter().all(|sid| match sid {
        CSeq_id::e_Local(_) => true,
        CSeq_id::e_General(dbtag) => [&b"TMSMART"[..], b"BankIt", b"NCBIFILE"].iter().any(|db| NStr::equal_nocase(&dbtag.db, db)),
        _ => false,
    })
}

/// `EFlags`
impl CFastaOstream {
    pub const fAssembleParts: TFlags = 1 <<  0;
    pub const fInstantiateGaps: TFlags = 1 <<  1;
    pub const fSuppressRange: TFlags = 1 <<  2;
    pub const fReverseStrand: TFlags = 1 <<  3;
    pub const fKeepGTSigns: TFlags = 1 <<  4;
    pub const fNoExpensiveOps: TFlags = 1 <<  7;
    pub const fNoDupCheck: TFlags = 1 <<  9;
    pub const fEnableGI: TFlags = 1 << 13;
    pub const fIgnoreOriginalID: TFlags = 1 << 16;
}

impl CFastaOstream {
    pub fn new(out: CNcbiOstream) -> Self {
        let mut r = CFastaOstream {
            m_Out: out,
            m_Flags: Self::fInstantiateGaps | Self::fAssembleParts | Self::fEnableGI,
            m_SoftMask: None,
            m_HardMask: None,
            m_LC_Ns: string::new(),
            m_LC_Xs: string::new(),
            m_Dashes: string::new(),
            m_UC_Ns: string::new(),
            m_UC_Xs: string::new(),
            m_GapMode: eGM_letters,
            m_Width: 0,
            m_PreviousWholeIds: BTreeSet::new(),
        };
        r.set_width(70);
        r
    }

    pub fn set_all_flags(&mut self, flags: TFlags) {
        self.m_Flags = flags;
    }
    pub fn set_flag(&mut self, flag: TFlags) {
        self.m_Flags |= flag;
    }
    pub fn reset_flag(&mut self, flag: TFlags) {
        self.m_Flags &= !flag;
    }

    pub fn set_mask(&mut self, r#type: EMaskType, location: Option<CSeq_loc>) {
        *if r#type == eSoftMask { &mut self.m_SoftMask } else { &mut self.m_HardMask } = location;
    }

    pub fn set_width(&mut self, width: TSeqPos) {
        let width = width as usize;
        self.m_Width = width;
        self.m_Dashes = vec![b'-'; width];
        self.m_LC_Ns = vec![b'n'; width];
        self.m_LC_Xs = vec![b'x'; width];
        self.m_UC_Ns = vec![b'N'; width];
        self.m_UC_Xs = vec![b'X'; width];
    }

    /// `Write(const CSeq_entry&)`: all sequences of the entry
    pub fn write_entry(&mut self, entry: &Arc<CSeq_entry>) -> Result<(), CException> {
        let scope = CScope::new();
        for bh in scope.add_top_level_seq_entry(entry, CObjectManager::kPriority_Default)? {
            self.write(&bh, None)?;
        }
        Ok(())
    }

    /// `Write(const CBioseq_Handle&, location)`
    pub fn write(&mut self, handle: &CBioseq_Handle, location: Option<&CSeq_loc>) -> Result<(), CException> {
        self.write_title(handle, location)?;
        self.write_sequence(handle, location)
    }

    fn x_write_as_fasta(&mut self, bioseq: &CBioseq) {
        let is_na = !bioseq.inst.is_aa();
        let best_id = find_best_choice(&bioseq.id, if is_na { CSeq_id::fasta_na_score } else { CSeq_id::fasta_aa_score });
        let gi_id = bioseq.id.iter().find(|id| matches!(id, CSeq_id::e_Gi(_)));
        if let Some(best_id) = best_id {
            if let Some(gi_id) = gi_id
                && self.m_Flags & Self::fEnableGI != 0
                && !matches!(best_id, CSeq_id::e_Gi(_))
            {
                self.m_Out.write(&STR!(gi_id.as_fasta_string(), "|"));
            }
            self.m_Out.write(&best_id.as_fasta_string());
        }
    }

    fn x_write_seq_ids(&mut self, bioseq: &CBioseq, location: Option<&CSeq_loc>) -> Result<(), CException> {
        let have_range = location.filter(|location| !matches!(location, CSeq_loc::e_Whole(_)) && self.m_Flags & Self::fSuppressRange == 0);

        if have_range.is_none() && self.m_Flags & Self::fNoDupCheck == 0 {
            for id in &bioseq.id {
                if !self.m_PreviousWholeIds.insert(CSeq_id_Handle::get_handle(id)) {
                    NCBI_THROW!(CObjmgrUtilException, eBadLocation, STR!("Duplicate Seq-id ", id.as_fasta_string(), " in FASTA output"));
                }
            }
        }

        self.m_Out.write(b">");
        self.x_write_id(bioseq);

        if let Some(location) = have_range {
            let mut delim = ':';
            for it in &CSeq_loc_CI::new(location, eEmpty_Skip, eOrder_Biological)?.m_Ranges {
                let (from, to) = (it.m_Range.get_from().wrapping_add(1), it.m_Range.get_to().wrapping_add(1));
                debug_assert!(from <= to);
                let range = if it.m_Strand.is_some_and(is_reverse) { format!("{delim}c{to}-{from}") } else { format!("{delim}{from}-{to}") };
                self.m_Out.write(range.as_bytes());
                delim = ',';
            }
        }
        Ok(())
    }

    fn x_write_id(&mut self, bioseq: &CBioseq) {
        if self.m_Flags & Self::fIgnoreOriginalID == 0 && s_should_use_original_id(bioseq) {
            let orig_id = s_fasta_get_original_id(bioseq);
            if !NStr::is_blank(&orig_id) {
                self.m_Out.write(b"lcl|");
                self.m_Out.write(&orig_id);
                return;
            }
        }
        self.x_write_as_fasta(bioseq);
    }

    fn x_write_seq_title(&mut self, bioseq_handle: &CBioseq_Handle) -> Result<(), CException> {
        let mut safe_title = generate_defline(bioseq_handle, fFastaFormat | if self.m_Flags & Self::fNoExpensiveOps != 0 { fLocalAnnotsOnly } else { 0 })?;
        if !safe_title.is_empty() {
            if self.m_Flags & Self::fKeepGTSigns == 0 {
                for c in safe_title.iter_mut().filter(|c| **c == b'>') {
                    *c = b'_';
                }
            }
            if safe_title[0] != b' ' {
                self.m_Out.write(b" ");
            }
            self.m_Out.write(&safe_title);
        }
        self.m_Out.write(b"\n");
        Ok(())
    }

    fn write_title(&mut self, bioseq_handle: &CBioseq_Handle, location: Option<&CSeq_loc>) -> Result<(), CException> {
        self.x_write_seq_ids(&bioseq_handle.get_bioseq_core(), location)?;
        self.x_write_seq_title(bioseq_handle)
    }

    /// `x_MapMask` with the mapper that `x_GetMaskingStates` makes: `CSeq_loc_Mapper(location, 0 to its length)`, or of the
    /// whole sequence to itself; `SetMergeAll`, `TruncateNonmappingRanges`. Returns the parts of the mask in the order of the
    /// output. The location is one interval.
    fn x_map_mask(mask: &CSeq_loc, base_seq_id: &CSeq_id, location: Option<&CSeq_loc>, scope: &CScope) -> Result<Vec<(TSeqPos, TSeqPos)>, CException> {
        let (src_id, src_from, src_to, reverse) = match location {
            None => (base_seq_id, 0, get_length(&CSeq_loc::e_Whole(base_seq_id.clone()), Some(scope))?.wrapping_sub(1), false),
            Some(CSeq_loc::e_Int(int)) => (&int.id, int.from, int.to, int.strand.is_some_and(is_reverse)),
            Some(_) => NCBI_THROW!(CObjmgrUtilException, eNotImplemented, "CFastaOstream: masks with a location that isn't one interval are not translated"),
        };

        let mut mapped = Vec::new();
        for it in &CSeq_loc_CI::new(mask, eEmpty_Skip, eOrder_Biological)?.m_Ranges {
            let (left, right) = (it.m_Range.get_from().max(src_from), it.m_Range.get_to().min(src_to));
            if it.m_Range.empty() || left > right || !scope.is_same_bioseq(it.m_Id, src_id)? {
                continue;
            }
            mapped.push(if reverse { (src_to - right, src_to - left) } else { (left - src_from, right - src_from) });
        }

        // x_GetMappedSeq_loc
        mapped.sort();
        let mut merged: Vec<(TSeqPos, TSeqPos)> = Vec::new();
        for (from, to) in mapped {
            match merged.last_mut() {
                Some(last) if from <= last.1 + 1 => last.1 = last.1.max(to),
                _ => merged.push((from, to)),
            }
        }
        Ok(merged)
    }

    fn x_get_masking_states(&self, masking_state: &mut TMSMap, base_seq_id: &CSeq_id, location: Option<&CSeq_loc>, scope: &CScope) -> Result<(), CException> {
        let (mask, r#type) = match (&self.m_SoftMask, &self.m_HardMask) {
            (Some(mask), _) => (mask, eSoftMask as i32),
            (_, Some(mask)) => (mask, eHardMask as i32),
            _ => return Ok(()),
        };
        masking_state.insert(0, 0);
        for (from, to) in Self::x_map_mask(mask, base_seq_id, location, scope)? {
            masking_state.insert(from, r#type);
            masking_state.insert(to + 1, 0);
        }

        if let (Some(_), Some(hard_mask)) = (&self.m_SoftMask, &self.m_HardMask) {
            let hard = eHardMask as i32;
            for (from, last) in Self::x_map_mask(hard_mask, base_seq_id, location, scope)? {
                let to = last + 1;
                let Some((&first, &first_state)) = masking_state.range(from..).next() else {
                    masking_state.insert(from, hard);
                    masking_state.insert(to, 0);
                    continue;
                };
                let mut prev_state;
                if first == from {
                    prev_state = first_state;
                } else {
                    // there is always one at 0
                    prev_state = *masking_state.range(..from).next_back().unwrap().1;
                }
                masking_state.insert(from, prev_state | hard);
                for (_, state) in masking_state.range_mut(from + 1..to.max(from + 1)) {
                    prev_state = *state;
                    *state |= hard;
                }
                masking_state.entry(to).or_insert(prev_state);
            }
        }
        Ok(())
    }

    fn x_write_sequence(&mut self, vec: &CSeqVector, masking_state: &TMSMap) -> Result<(), CException> {
        let mut rem_line = self.m_Width;
        let mut it = CSeqVector_CI::new(vec, 0)?;
        let mut ms_it = masking_state.iter().peekable();
        let mut rem_state = ms_it.peek().map_or(TSeqPos::MAX, |ms| *ms.0);
        let mut current_state = 0;
        let (uc_hard_mask_str, lc_hard_mask_str) = if vec.is_protein() { (&self.m_UC_Xs, &self.m_LC_Xs) } else { (&self.m_UC_Ns, &self.m_LC_Ns) };
        let native_gap_mode = if vec.get_gap_char(ECaseConversion::eCaseConversion_none)? == b'-' { eGM_dashes } else { eGM_letters };
        let alt_gap_str = if native_gap_mode == eGM_dashes { uc_hard_mask_str } else { &self.m_Dashes };
        let hard = eHardMask as i32;
        let soft = eSoftMask as i32;

        if self.m_Flags & Self::fReverseStrand != 0 {
            it.set_strand(reverse(it.get_strand()))?;
        }

        while it.is_valid() {
            if rem_state == 0 {
                let ms = ms_it.next().unwrap();
                debug_assert!(*ms.0 == it.get_pos());
                current_state = *ms.1;
                rem_state = ms_it.peek().map_or(TSeqPos::MAX, |ms| *ms.0 - it.get_pos());
            }

            if (self.m_GapMode != native_gap_mode || self.m_Flags & Self::fInstantiateGaps == 0) && it.get_gap_size_forward() != 0 {
                let gap_size = it.get_gap_size_forward();
                if self.m_Flags & Self::fInstantiateGaps == 0 {
                    self.m_Out.write(b"-\n");
                    rem_line = self.m_Width;
                } else {
                    let mut rem_gap = gap_size as usize;
                    while rem_gap >= rem_line {
                        self.m_Out.write(&alt_gap_str[..rem_line]);
                        self.m_Out.write(b"\n");
                        rem_gap -= rem_line;
                        rem_line = self.m_Width;
                    }
                    if rem_gap > 0 {
                        self.m_Out.write(&alt_gap_str[..rem_gap]);
                        rem_line -= rem_gap;
                    }
                }
                it.skip_gap()?;
                if rem_state >= gap_size {
                    rem_state -= gap_size;
                } else {
                    ms_it.next();
                    while let Some(ms) = ms_it.next_if(|ms| *ms.0 < it.get_pos()) {
                        current_state = *ms.1;
                    }
                    rem_state = ms_it.peek().map_or(TSeqPos::MAX, |ms| *ms.0 - it.get_pos());
                }
            } else {
                let mut count = it.get_buffer_size().min(rem_state) as usize;
                let new_pos = it.get_pos() + count as TSeqPos;
                let lc_buffer;
                let is_hard = current_state & hard != 0;
                rem_state -= count as TSeqPos;
                let mut ptr: &[u8] = if is_hard {
                    if current_state & soft != 0 { lc_hard_mask_str } else { uc_hard_mask_str }
                } else if current_state & soft != 0 {
                    // ToLower() always operates in place. :-/
                    lc_buffer = it.get_buffer_ptr()[..count].to_ascii_lowercase();
                    &lc_buffer
                } else {
                    it.get_buffer_ptr()
                };
                while count >= rem_line {
                    self.m_Out.write(&ptr[..rem_line]);
                    if !is_hard {
                        ptr = &ptr[rem_line..];
                    }
                    count -= rem_line;
                    self.m_Out.write(b"\n");
                    rem_line = self.m_Width;
                }
                if count > 0 {
                    self.m_Out.write(&ptr[..count]);
                    rem_line -= count;
                }
                it.set_pos(new_pos)?;
            }
        }
        if rem_line < self.m_Width {
            self.m_Out.write(b"\n");
        }
        Ok(())
    }

    pub fn write_sequence(&mut self, handle: &CBioseq_Handle, location: Option<&CSeq_loc>) -> Result<(), CException> {
        let scope = handle.get_scope();
        let mut v = match location {
            Some(location) => {
                if seq_loc_check(location, Some(scope))? == eSeqLocCheck_error {
                    // The original has the label of the location at the end, but only wrong callers get here.
                    NCBI_THROW!(CObjmgrUtilException, eBadLocation, "CFastaOstream: location out of range: ");
                }
                let merged = location.merge(fMerge_AbuttingOnly)?;
                CSeqVector::from_loc(&merged, scope, eCoding_Iupac, eNa_strand_unknown)?
            }
            None => handle.get_seq_vector(eCoding_Iupac, eNa_strand_unknown)?,
        };
        if v.is_protein() {
            // allow extended characters
            v.set_coding(CSeq_data_E_Choice::e_Ncbieaa);
        }

        let mut masking_state = TMSMap::new();
        if self.m_SoftMask.is_some() || self.m_HardMask.is_some() {
            self.x_get_masking_states(&mut masking_state, &handle.get_access_seq_id_handle()?, location, scope)?;
        }
        self.x_write_sequence(&v, &masking_state)
    }
}
