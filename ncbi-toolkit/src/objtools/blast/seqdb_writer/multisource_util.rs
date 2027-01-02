//! objtools/blast/seqdb_writer/multisource_util: helpers to build databases from several sources.
//!
//! `CSequenceReturn`, which gives a sequence back to SeqDB, isn't needed here.
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::{CNcbiIstream, ncbi_getline_eol};
use crate::corelib::string;
use crate::objects::blastdb::blast_def_line::TTaxIds;
use crate::objects::seqloc::seq_id::*;
use crate::objects::*;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use std::collections::BTreeMap;
use std::sync::Arc;

/// CMultisourceException: its code strings are "eArgErr" for eArg, and "eInvalid" for the other one.
pub struct CMultisourceException;
impl CMultisourceException {
    /// Argument validation failed.
    pub const eArg: i32 = 0;
    /// Failed to create the output file/directory
    pub const eOutputFileError: i32 = 1;
}

/// GI and Seq-id list for the ids that the user gave.
pub struct CInputGiList {
    pub m_List: Arc<CSeqDBGiList>,
    /// The last GI added.
    m_Last: TGi,
}

impl CInputGiList {
    /// Construct with a capacity (1024 by default in the original).
    pub fn new(capacity: i32) -> Self {
        let m_List = Arc::new(CSeqDBGiList::new());
        if capacity > 0 {
            m_List.m_mut().m_gis_oids.reserve(capacity as usize);
        }
        m_List.m_mut().m_current_order = ESortOrder::eGi;
        CInputGiList { m_List, m_Last: ZERO_GI }
    }

    /// Append a GI, with its OID or -1. Keeps track of whether the list is sorted.
    pub fn append_gi(&mut self, gi: TGi, oid: i32) {
        let mut m = self.m_List.m_mut();
        if m.m_current_order == ESortOrder::eGi {
            if self.m_Last > gi {
                m.m_current_order = ESortOrder::eNone;
            } else if self.m_Last == gi {
                return;
            }
        }
        m.m_gis_oids.push(SGiOid { gi, oid });
        self.m_Last = gi;
    }

    /// Append a Seq-id, with its OID or -1.
    pub fn append_si(&mut self, si: &string, oid: i32) -> Result<(), CException> {
        let mut m = self.m_List.m_mut();
        m.m_current_order = ESortOrder::eNone;
        let str_id = seq_db_simplify_accession_string(si)?;
        if !str_id.is_empty() {
            m.m_sis_oids.push(SSiOid { si: str_id, oid });
        }
        Ok(())
    }
}

/// Map from id to bits
pub type TIdToBits = BTreeMap<string, i32>;
/// Map from id to leaf taxids
pub type TIdToLeafs = BTreeMap<string, TTaxIds>;
/// Map from linkout bit number to list of ids
pub type TLinkoutMap = BTreeMap<i32, Vec<string>>;

/// Read a set of non-empty lines from an input file.
pub fn read_text_file(f: &mut CNcbiIstream, lines: &mut Vec<string>) {
    // Ideally, this would have an upper limit
    lines.reserve(128);
    while !f.fail() && !f.eof() {
        let mut s = string::new();
        ncbi_getline_eol(f, &mut s);
        if !s.is_empty() {
            lines.push(s);
        }
    }
}

/// Converts between a linkout map and a map from ids to bits.
pub fn map_to_lmbits(gilist: &TLinkoutMap, id2links: &mut TIdToBits) -> Result<(), CException> {
    for (bitnum, v) in gilist {
        for iter2 in v {
            let key = accession_to_key(iter2)?;
            if !key.is_empty() {
                *id2links.entry(key).or_insert(0) |= bitnum;
            }
        }
    }
    Ok(())
}

/// Get a uniform text of an id.
pub fn accession_to_key(acc: &string) -> Result<string, CException> {
    let mut gi = ZERO_GI;
    let mut seqid = None;
    let mut specific = false;
    let mut str = string::new();

    if check_accession(acc, &mut gi, &mut seqid, &mut specific)? {
        match &seqid {
            None => {
                if gi != ZERO_GI {
                    str = gi.to_string().into_bytes();
                }
            }
            Some(seqid) => get_seq_id_key(seqid, &mut str),
        }
    } else {
        // If a sequence ID cannot be made from the text, try to treat it as a local ID.
        let temp_id = [b"lcl|", &acc[..]].concat();
        if check_accession(&temp_id, &mut gi, &mut seqid, &mut specific)? {
            get_seq_id_key(crate::corelib::ncbiobj::deref(seqid.as_ref())?, &mut str);
        }
    }
    Ok(str)
}

/// Decide what kind of id a text is: a GI, or a Seq-id. `specific` is false for an accession without its version.
pub fn check_accession(acc: &string, gi: &mut TGi, seqid: &mut Option<CSeq_id>, specific: &mut bool) -> Result<bool, CException> {
    *specific = true;
    *gi = ZERO_GI;
    *seqid = None;

    // Case 1: Numeric GI
    if !acc.is_empty() && acc.iter().all(|c| c.is_ascii_digit()) {
        *gi = NStr::string_to_int8(acc, 0, 10)?;
        return Ok(true);
    }

    match CSeq_id::from_string(acc, CSeq_id::fParse_AnyRaw) {
        Ok(id) => *seqid = Some(id),
        Err(_) => return Ok(false),
    }

    if let Some(CSeq_id::e_Gi(id)) = seqid {
        *gi = *id;
        *seqid = None;
        return Ok(true);
    }

    if let Some(tsi) = seqid.as_ref().unwrap().get_textseq_id() {
        *specific = tsi.version.is_some();
    }
    Ok(true)
}

/// Get a string version of a Seq-id.
pub fn get_seq_id_key(id: &CSeq_id, key: &mut string) {
    id.get_label(key, eContent, CSeq_id::fLabel_GeneralDbIsContent);
}

/// Get the strings of all Seq-ids of a defline.
pub fn get_defline_keys(defline: &CBlast_def_line, keys: &mut Vec<string>) {
    keys.clear();
    for iter in &defline.seqid {
        let mut key = string::new();
        get_seq_id_key(iter, &mut key);
        keys.push(key);
    }
}
