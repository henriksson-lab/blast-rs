//! objmgr/util: `CFastaOstream` of `sequence.cpp`: writes sequences in FASTA format.
//!
//! Left out: locations, masks, custom titles, the other ways to show gaps, and all flags but those that are set by default
//! (fInstantiateGaps, fAssembleParts, fEnableGI).
use super::create_defline::{fFastaFormat, generate_defline};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiOstream;
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::string;
use crate::objects::seq::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::objmgr::bioseq_handle::{CBioseq_Handle, EVectorCoding::eCoding_Iupac};
use crate::objmgr::object_manager::CObjectManager;
use super::seq_loc_util::CObjmgrUtilException;
use crate::objmgr::seq_vector::CSeqVector;
use crate::objmgr::seq_vector_ci::{CSeqVector_CI, ECaseConversion};
use crate::objmgr::scope::CScope;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::sync::Arc;

#[derive(Clone, Copy, PartialEq, Eq)]
enum EGapMode {
    /// Multiple inline dashes.
    eGM_dashes,
    /// Multiple inline Ns or Xs as appropriate (default).
    eGM_letters,
}
use EGapMode::*;

pub struct CFastaOstream {
    m_Out: CNcbiOstream,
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

impl CFastaOstream {
    pub fn new(out: CNcbiOstream) -> Self {
        let width = 70;
        CFastaOstream {
            m_Out: out,
            m_Dashes: vec![b'-'; width],
            m_UC_Ns: vec![b'N'; width],
            m_UC_Xs: vec![b'X'; width],
            m_GapMode: eGM_letters,
            m_Width: width,
            m_PreviousWholeIds: BTreeSet::new(),
        }
    }

    /// `Write(const CSeq_entry&)`: all sequences of the entry
    pub fn write_entry(&mut self, entry: &Arc<CSeq_entry>) -> Result<(), CException> {
        let scope = CScope::new();
        for bh in scope.add_top_level_seq_entry(entry, CObjectManager::kPriority_Default) {
            self.write(&bh)?;
        }
        Ok(())
    }

    /// `Write(const CBioseq_Handle&)`
    pub fn write(&mut self, handle: &CBioseq_Handle) -> Result<(), CException> {
        self.write_title(handle)?;
        self.write_sequence(handle)
    }

    fn x_write_as_fasta(&mut self, bioseq: &CBioseq) {
        let is_na = !bioseq.inst.is_aa();
        let best_id = find_best_choice(&bioseq.id, if is_na { CSeq_id::fasta_na_score } else { CSeq_id::fasta_aa_score });
        let gi_id = bioseq.id.iter().find(|id| matches!(id, CSeq_id::e_Gi(_)));
        if let Some(best_id) = best_id {
            if let Some(gi_id) = gi_id
                && !matches!(best_id, CSeq_id::e_Gi(_))
            {
                self.m_Out.write(&STR!(gi_id.as_fasta_string(), "|"));
            }
            self.m_Out.write(&best_id.as_fasta_string());
        }
    }

    fn x_write_seq_ids(&mut self, bioseq: &CBioseq) -> Result<(), CException> {
        for id in &bioseq.id {
            if !self.m_PreviousWholeIds.insert(CSeq_id_Handle(id.clone())) {
                NCBI_THROW!(CObjmgrUtilException, eBadLocation, STR!("Duplicate Seq-id ", id.as_fasta_string(), " in FASTA output"));
            }
        }
        self.m_Out.write(b">");
        if s_should_use_original_id(bioseq) {
            let orig_id = s_fasta_get_original_id(bioseq);
            if !NStr::is_blank(&orig_id) {
                self.m_Out.write(b"lcl|");
                self.m_Out.write(&orig_id);
                return Ok(());
            }
        }
        self.x_write_as_fasta(bioseq);
        Ok(())
    }

    fn x_write_seq_title(&mut self, bioseq_handle: &CBioseq_Handle) -> Result<(), CException> {
        let mut safe_title = generate_defline(bioseq_handle, fFastaFormat)?;
        if !safe_title.is_empty() {
            for c in safe_title.iter_mut().filter(|c| **c == b'>') {
                *c = b'_';
            }
            if safe_title[0] != b' ' {
                self.m_Out.write(b" ");
            }
            self.m_Out.write(&safe_title);
        }
        self.m_Out.write(b"\n");
        Ok(())
    }

    fn write_title(&mut self, bioseq_handle: &CBioseq_Handle) -> Result<(), CException> {
        self.x_write_seq_ids(bioseq_handle.get_bioseq_core())?;
        self.x_write_seq_title(bioseq_handle)
    }

    /// Without masks: the masking state never changes.
    fn x_write_sequence(&mut self, vec: &CSeqVector) -> Result<(), CException> {
        let mut rem_line = self.m_Width;
        let mut it = CSeqVector_CI::new(vec, 0)?;
        let uc_hard_mask_str = if vec.is_protein() { &self.m_UC_Xs } else { &self.m_UC_Ns };
        let native_gap_mode = if vec.get_gap_char(ECaseConversion::eCaseConversion_none)? == b'-' { eGM_dashes } else { eGM_letters };
        let alt_gap_str = if native_gap_mode == eGM_dashes { uc_hard_mask_str } else { &self.m_Dashes };

        while it.is_valid() {
            if self.m_GapMode != native_gap_mode && it.get_gap_size_forward() != 0 {
                let gap_size = it.get_gap_size_forward() as usize;
                let mut rem_gap = gap_size;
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
                it.skip_gap()?;
            } else {
                let mut count = it.get_buffer_size() as usize;
                let new_pos = it.get_pos() + count as TSeqPos;
                let mut ptr = it.get_buffer_ptr();
                while count >= rem_line {
                    self.m_Out.write(&ptr[..rem_line]);
                    ptr = &ptr[rem_line..];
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

    fn write_sequence(&mut self, handle: &CBioseq_Handle) -> Result<(), CException> {
        let mut v = handle.get_seq_vector(eCoding_Iupac, eNa_strand_unknown)?;
        if v.is_protein() {
            // allow extended characters
            v.set_coding(CSeq_data_E_Choice::e_Ncbieaa);
        }
        self.x_write_sequence(&v)
    }
}
