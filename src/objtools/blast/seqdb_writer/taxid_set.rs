//! objtools/blast/seqdb_writer/taxid_set: taxonomy ids that the user gives for sequences.
use super::multisource_util::{accession_to_key, get_defline_keys};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::{CNcbiIstream, ncbi_getline_eol};
use crate::corelib::string;
use crate::objects::*;
use std::collections::BTreeMap;

pub const kTaxIdNotSet: TTaxId = 0;

/// One for all sequences, or a map from ids
pub struct CTaxIdSet {
    m_GlobalTaxId: TTaxId,
    m_TaxIdMap: BTreeMap<string, TTaxId>,
    m_Matched: bool,
}

impl CTaxIdSet {
    /// `kTaxIdNotSet` by default in the original
    pub fn new(global_taxid: TTaxId) -> Self {
        CTaxIdSet { m_GlobalTaxId: global_taxid, m_TaxIdMap: BTreeMap::new(), m_Matched: true }
    }

    /// Read lines with an id and a taxonomy id. In the original a line that has only spaces is undefined behaviour;
    /// here it is skipped.
    pub fn set_mapping_from_file(&mut self, f: &mut CNcbiIstream) -> Result<(), CException> {
        while !f.fail() && !f.eof() {
            let mut s = string::new();
            ncbi_getline_eol(f, &mut s);
            if s.is_empty() {
                continue;
            }

            // Remove leading/trailing spaces.
            let s = NStr::truncate_spaces(&s);

            let mut tokens = Vec::new();
            NStr::split(s, b" \t", &mut tokens, 0)?;

            let Some(gi_str) = tokens.first() else { continue };
            if tokens.len() != 2 {
                continue;
            }
            let tx_str = &tokens[1];

            if !gi_str.is_empty() && !tx_str.is_empty() {
                let taxid = NStr::string_to_int(tx_str, NStr::fAllowLeadingSpaces, 10)?;
                let key = accession_to_key(gi_str)?;
                self.m_TaxIdMap.insert(key, taxid);
            }
        }

        self.m_Matched = self.m_GlobalTaxId != kTaxIdNotSet || self.m_TaxIdMap.is_empty();
        Ok(())
    }

    pub fn add_tax_id(&mut self, seqid: &CSeq_id, taxid: TTaxId) -> Result<(), CException> {
        let key = accession_to_key(&seqid.as_fasta_string())?;
        self.m_TaxIdMap.insert(key, taxid);
        Ok(())
    }

    /// Selects the most suitable taxonomy id for a defline.
    fn x_select_best_taxid(&mut self, defline: &CBlast_def_line) -> TTaxId {
        let mut retval = self.m_GlobalTaxId;

        if retval != kTaxIdNotSet {
            return retval;
        }

        if !self.m_TaxIdMap.is_empty() {
            let mut keys = Vec::new();
            get_defline_keys(defline, &mut keys);

            for key in &keys {
                if key.is_empty() {
                    continue;
                }
                if let Some(item) = self.m_TaxIdMap.get(key) {
                    retval = *item;
                    self.m_Matched = true;
                    break;
                }

                // A second pass checks the ID without its version.
                let (key_no_version, _version, found) = NStr::split_in_two(key, b".");
                if found && let Some(item) = self.m_TaxIdMap.get(key_no_version) {
                    retval = *item;
                    self.m_Matched = true;
                    break;
                }
            }
        } else if let Some(taxid) = defline.taxid {
            retval = taxid;
        }
        retval
    }

    /// Check if there is a taxonomy id for each defline and set it.
    pub fn fix_tax_id(&mut self, deflines: &mut CBlast_def_line_set) {
        for itr in &mut deflines.0 {
            let taxid = self.x_select_best_taxid(itr);
            itr.taxid = Some(taxid);
        }
    }

    /// Whether any sequence matched the map, or there is none.
    pub fn has_ever_fixed_id(&self) -> bool {
        self.m_Matched
    }
}
