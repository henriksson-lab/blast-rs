//! algo/winmask/win_mask_util: sets of ids to choose sequences by, and the reader of input files for the counts
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::{find, find_first_of};
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiIstreamRef, ncbi_getline_eol};
use ncbi_toolkit::corelib::{NPOS, string};
use ncbi_toolkit::objects::seq::seq_id_handle::CSeq_id_Handle;
use ncbi_toolkit::objects::{CSeq_entry, CSeq_id};
use ncbi_toolkit::objmgr::bioseq_handle::CBioseq_Handle;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::seqtitle::get_title;
use ncbi_toolkit::objtools::seqmasks_io::mask_bdb_reader::CMaskBDBReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_fasta_reader::CMaskFastaReader;
use ncbi_toolkit::objtools::seqmasks_io::mask_reader::CMaskReader;
use ncbi_toolkit::serial::CUnassignedMember;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::sync::Arc;

/// Base class for sets of seq_id representations used with -ids and -exclude_ids options.
pub trait CIdSet {
    /// Add a string id to the id set.
    fn insert(&mut self, id_str: &[u8]) -> Result<(), CException>;

    /// Check if the id set is empty.
    fn empty(&self) -> bool;

    /// Check if the id set contains the id of the given bioseq.
    fn find(&self, bsh: &CBioseq_Handle) -> Result<bool, CException>;
}

/// Implementation of CIdSet that compares CSeq_id handles.
#[derive(Default)]
pub struct CIdSet_SeqId {
    idset: BTreeSet<CSeq_id_Handle>,
}

impl CIdSet for CIdSet_SeqId {
    fn insert(&mut self, id_str: &[u8]) -> Result<(), CException> {
        match CSeq_id::from_string(id_str, CSeq_id::fParse_AnyRaw) {
            Ok(id) => {
                self.idset.insert(CSeq_id_Handle::get_handle(&id));
            }
            Err(e) if e.is_a("CSeqIdException") => {
                err_post(eDiag_Error, &STR!("CWinMaskConfig::FillIdList(): can't understand id: ", id_str, ": ", e.what(), ": ignoring"));
            }
            Err(e) => return Err(e),
        }
        Ok(())
    }

    fn empty(&self) -> bool {
        self.idset.is_empty()
    }

    fn find(&self, bsh: &CBioseq_Handle) -> Result<bool, CException> {
        for iter in bsh.get_ids() {
            if self.idset.contains(&CSeq_id_Handle::get_handle(iter)) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// Implementation of CIdSet that does substring matching: the ids are sequences of words that `|` separates.
#[derive(Default)]
pub struct CIdSet_TextMatch {
    /// `nword_sets_[i]` has the ids with i + 1 words.
    nword_sets_: Vec<BTreeSet<string>>,
}

impl CIdSet_TextMatch {
    /// Split a string into words, and give the start of each, and of what would be the next one.
    fn split(id_str: &[u8]) -> Vec<u32> {
        let mut result = Vec::new();
        let tmp = id_str.strip_suffix(b"|").unwrap_or(id_str);

        if !tmp.is_empty() {
            let mut pos = if tmp[0] == b'>' { 1 } else { 0 };
            let len = tmp.len();

            while pos != NPOS && pos < len {
                result.push(pos as u32);

                pos = find(tmp, b'|', pos);
                if pos != NPOS {
                    pos += 1;
                }
            }
        }

        result.push(tmp.len() as u32 + 1);
        result
    }

    /// Match an id string: whether any of its runs of words is in the set.
    fn find_str(&self, id_str: &[u8]) -> bool {
        let word_starts = Self::split(id_str);

        let mut i = 0;
        while i < self.nword_sets_.len() && i < word_starts.len() - 1 {
            if !self.nword_sets_[i].is_empty() {
                for j in 0..word_starts.len() - i - 1 {
                    let pattern = &id_str[word_starts[j] as usize..(word_starts[j + i + 1] - 1) as usize];

                    if self.find_nwords(pattern, i) {
                        return true;
                    }
                }
            }
            i += 1;
        }
        false
    }

    /// Match an n-word id string, by n - 1.
    #[inline]
    fn find_nwords(&self, id_str: &[u8], nwords: usize) -> bool {
        self.nword_sets_[nwords].contains(id_str)
    }
}

impl CIdSet for CIdSet_TextMatch {
    fn insert(&mut self, id_str: &[u8]) -> Result<(), CException> {
        let nwords = Self::split(id_str).len() - 1;

        if nwords == 0 {
            err_post(eDiag_Error, &STR!("CWinMaskConfig::CIdSet_TextMatch::insert(): bad id: ", id_str, ": ignoring"));
            // the original goes on and writes before the start of `nword_sets_`
            return Ok(());
        }

        if self.nword_sets_.len() < nwords {
            self.nword_sets_.resize(nwords, BTreeSet::new());
        }

        if id_str[id_str.len() - 1] != b'|' {
            self.nword_sets_[nwords - 1].insert(id_str.to_vec());
        } else {
            self.nword_sets_[nwords - 1].insert(id_str[..id_str.len() - 1].to_vec());
        }
        Ok(())
    }

    fn empty(&self) -> bool {
        self.nword_sets_.is_empty()
    }

    fn find(&self, bsh: &CBioseq_Handle) -> Result<bool, CException> {
        // the original does nothing else with it, but this loads all parts of the sequence
        bsh.get_complete_bioseq()?;
        let mut id_str = get_title(bsh)?;

        if !id_str.is_empty() {
            let pos = find_first_of(&id_str, b" \t", 0);
            if pos != NPOS {
                id_str.truncate(pos);
            }
        }

        if self.find_str(&id_str) {
            Ok(true)
        } else if id_str.starts_with(b"lcl|") {
            Ok(self.find_str(&id_str[4..]))
        } else {
            Ok(false)
        }
    }
}

/// Iterate over Bioseqs in an input file. `*iter` of the original is `current()`.
pub struct CInputBioseq_CI {
    m_InputFile: CNcbiIstreamRef,
    m_Reader: Option<Box<dyn CMaskReader>>,
    m_Scope: Option<CScope>,
    m_CurrentBioseq: Option<CBioseq_Handle>,
}

impl CInputBioseq_CI {
    pub fn new(input_file: &string, input_format: &string) -> Result<Self, CException> {
        let mut r = CInputBioseq_CI { m_InputFile: CNcbiIstream::ifstream(input_file).into(), m_Reader: None, m_Scope: None, m_CurrentBioseq: None };
        if input_format == b"fasta" {
            r.m_Reader = Some(Box::new(CMaskFastaReader::new(r.m_InputFile.clone(), true, false)?));
        } else if input_format == b"blastdb" {
            r.m_Reader = Some(Box::new(CMaskBDBReader::new(input_file, true)?));
        } else if input_format != b"seqids" {
            NCBI_THROW!(CException, eUnknown, STR!("Invalid CInputBioseq_CI input format: ", input_format));
        }
        r.next()?;
        Ok(r)
    }

    /// `operator++`
    pub fn next(&mut self) -> Result<(), CException> {
        let scope = CScope::new();
        self.m_Scope = Some(scope.clone());
        scope.add_defaults(CObjectManager::kPriority_Default);
        self.m_CurrentBioseq = None;

        if let Some(reader) = &mut self.m_Reader {
            if let Some(next_entry) = reader.get_next_sequence()? {
                // `GetSeq()` of the handle fails for the empty entry that the reader makes for a sequence that is not in the database
                if !matches!(next_entry, CSeq_entry::e_Seq(_)) {
                    NCBI_THROW!(CUnassignedMember, eGet = "eGet", "Seq_entry.seq");
                }
                let seh = scope.add_top_level_seq_entry(&Arc::new(next_entry), CObjectManager::kPriority_Default)?;
                self.m_CurrentBioseq = seh.into_iter().next();
            }
        } else {
            let mut id = string::new();
            loop {
                ncbi_getline_eol(&mut self.m_InputFile.lock(), &mut id);
                if self.m_InputFile.fail() {
                    break;
                }
                if id.is_empty() || id[0] == b'#' {
                    continue;
                }
                self.m_CurrentBioseq = scope.get_bioseq_handle(CSeq_id_Handle::get_handle(&CSeq_id::from_string(&id, CSeq_id::fParse_AnyRaw)?).get_seq_id())?;
                break;
            }
        }
        Ok(())
    }

    /// `operator bool` and `operator*`
    pub fn current(&self) -> Option<&CBioseq_Handle> {
        self.m_CurrentBioseq.as_ref()
    }
}

/// Check if the given bioseq should be considered for processing.
pub fn consider(bsh: &CBioseq_Handle, ids: Option<&dyn CIdSet>, exclude_ids: Option<&dyn CIdSet>) -> Result<bool, CException> {
    if ids.is_none_or(|ids| ids.empty()) && exclude_ids.is_none_or(|ids| ids.empty()) {
        return Ok(true);
    }

    let mut result = true;

    if let Some(ids) = ids
        && !ids.empty()
    {
        result = false;

        if ids.find(bsh)? {
            result = true;
        }
    }

    if let Some(exclude_ids) = exclude_ids
        && !exclude_ids.empty()
        && exclude_ids.find(bsh)?
    {
        result = false;
    }
    Ok(result)
}
