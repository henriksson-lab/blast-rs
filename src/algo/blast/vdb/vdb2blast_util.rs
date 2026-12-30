//! algo/blast/vdb/vdb2blast_util: SRA runs and WGS projects as sequence source, and their sequences.
//!
//! Left out, since no program calls them: `AddSubjectsToScope`, `FillVDBInfo`, `GetOidsFromSeqIds_WGS`, `IsWGS`, `IsCSRAUtil`.
use super::common_priv::*;
use super::error_priv::*;
use super::seqsrc_vdb::sra_blast_seq_src_init;
use super::vdb_blast::*;
use super::vdb_priv::*;
use super::vdbsequtil::*;
use crate::algo::blast::api::blast_seqinfosrc::IBlastSeqInfoSrc;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_seqsrc::_blast_seq_src_impl_get_data_structure;
use crate::algo::blast::core::ncbi_std::*;
use ncbi_toolkit::corelib::ncbi_system::CSystemInfo;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CDirEntry;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbiutil::find_best_choice;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use core::ffi::{CStr, c_char};
use core::ptr::null_mut;
use std::collections::BTreeSet;
use std::ffi::CString;
use std::rc::Rc;
use std::sync::Arc;

/// Implementation of IBlastSeqInfoSrc for the sequences of the library
struct CVDBSeqInfoSrc {
    m_sraBlastUtil: Rc<CVDBBlastUtil>,
}

impl IBlastSeqInfoSrc for CVDBSeqInfoSrc {
    fn get_id(&self, oid: u32) -> Result<Vec<CSeq_id>, CException> {
        Ok(vec![deref(self.m_sraBlastUtil.get_vdb_seq_id_from_oid(oid)?)?])
    }

    fn get_seq_loc(&self, oid: u32) -> Result<Arc<CSeq_loc>, CException> {
        Ok(Arc::new(CSeq_loc::e_Whole(self.get_id(oid)?.swap_remove(0))))
    }

    fn get_length(&self, oid: u32) -> Result<u32, CException> {
        let mut oid = oid as i32;
        Ok(unsafe { blast_seq_src_get_seq_len(self.m_sraBlastUtil.get_sra_seq_src()?, (&raw mut oid).cast()) } as u32)
    }

    fn size(&self) -> Result<usize, CException> {
        Ok(unsafe { blast_seq_src_get_num_seqs(self.m_sraBlastUtil.get_sra_seq_src()?) } as usize)
    }

    /// Always false: there are no GI lists for these
    fn has_gi_list(&self) -> bool {
        false
    }

    /// Always false: there are no masks
    fn get_masks(&self, _oid: u32, _target_range: &TSeqRange, _retval: &mut TMaskedSubjRegions) -> Result<bool, CException> {
        Ok(false)
    }

    fn get_masks_ranges(&self, _oid: u32, _target_ranges: &[TSeqRange], _retval: &mut TMaskedSubjRegions) -> Result<bool, CException> {
        Ok(false)
    }

    fn can_return_partial_sequence(&self) -> bool {
        true
    }
}

/// Kinds of sequence ids: `CVDBBlastUtil::IDType`
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum IDType {
    eSRAId,
    eWGSId,
    eCSRALocalRefId,
    eCSRARefId,
    eUnknownId,
}
pub use IDType::*;

/// CVDBBlastUtil: this class allows to construct the VDB BlastSeqSrc and IBlastSeqInfoSrc objects, and CBioseq objects for sequences of
/// the runs.
pub struct CVDBBlastUtil {
    /// Is this object the owner of the BlastSeqSrc?
    m_bOwnSeqSrc: bool,
    /// List of all runs, separated by spaces
    m_strAllRuns: string,
    /// The sequence source
    m_seqSrc: *mut BlastSeqSrc,
    /// Of reference sequences instead of reads
    m_isCSRAUtil: bool,
    m_IncludeFilteredReads: bool,
}

fn s_is_digit(c: &u8) -> bool {
    c.is_ascii_digit()
}

/// The index of the first digit from `pos` on, or of the first character that isn't one
fn s_find(s: &[u8], pos: usize, digit: bool) -> Option<usize> {
    s.iter().skip(pos).position(|c| s_is_digit(c) == digit).map(|i| i + pos)
}

fn s_is_wgs_id(id: &[u8]) -> bool {
    matches!(s_find(id, 0, true), Some(first_digit_pos @ 4..=6) if s_find(id, first_digit_pos, false).is_none())
}

/// The message of an error, and frees what it has
unsafe fn s_error_string(err_msg: &mut TVDBErrMsg) -> string {
    let mut err_string = null_mut();
    vdbsrc_format_error_msg(&mut err_string, err_msg);
    vdbsrc_release_error_msg(err_msg);
    s_take_string(err_string)
}

unsafe fn s_take_string(s: *mut c_char) -> string {
    let r = CStr::from_ptr(s).to_bytes().to_vec();
    libc::free(s.cast());
    r
}

/// Opens the runs. Also returns the names of those that can't be opened, and their number (or -1).
unsafe fn s_seq_src_init(runs: &[string], is_csra: bool, include_filtered_reads: bool) -> (*mut BlastSeqSrc, Vec<string>, u32) {
    let accessions: Vec<CString> = runs.iter().map(|r| CString::new(r.as_slice()).unwrap_or_default()).collect();
    let pointers: Vec<*const c_char> = accessions.iter().map(|a| a.as_ptr()).collect();
    let mut is_run_excluded = vec![FALSE; runs.len()];
    let mut rc = 0;
    let seq_src =
        sra_blast_seq_src_init(pointers.as_ptr(), runs.len() as u32, FALSE, is_run_excluded.as_mut_ptr(), &mut rc, is_csra as Boolean, include_filtered_reads as Boolean);
    let excluded = runs.iter().zip(is_run_excluded).filter(|(_, x)| *x != FALSE).map(|(r, _)| r.clone()).collect();
    (seq_src, excluded, rc)
}

/// Names, each followed by a space
fn s_list(names: &[string]) -> string {
    names.iter().flat_map(|n| n.iter().copied().chain([b' '])).collect()
}

/// The sequence that a string of the library, which is freed, stands for
unsafe fn s_make_bioseq(cstr_seq: *mut c_char, id: CSeq_id, oid: u64) -> Result<CBioseq, CException> {
    let seq = if cstr_seq.is_null() { string::new() } else { s_take_string(cstr_seq) };
    if seq.is_empty() {
        NCBI_THROW!(CException, eUnknown, STR!("Got an empty VDB sequence string for OID=", oid.to_string()));
    }
    let length = seq.len() as TSeqPos;
    Ok(CBioseq {
        id: vec![id],
        descr: Some(CSeq_descr(vec![CSeqdesc::e_Title(STR!("Length: ", length.to_string()))])),
        inst: CSeq_inst {
            repr: CSeq_inst::eRepr_raw,
            mol: CSeq_inst::eMol_dna,
            length: Some(length),
            seq_data: Some(CSeq_data::e_Iupacna(CIUPACna(seq))),
            ..Default::default()
        },
        ..Default::default()
    })
}

impl CVDBBlastUtil {
    /// Construct from the list of runs, separated by spaces. Throws if the runs can't be opened or have too many sequences.
    pub fn new(strAllRuns: &string, bOwnSeqSrc: bool, bCSRA: bool, bIncludeFilteredReads: bool) -> Result<Rc<Self>, CException> {
        let r = Self::x_new(strAllRuns, bOwnSeqSrc, bCSRA, bIncludeFilteredReads)?;
        if unsafe { blast_seq_src_get_num_seqs(r.m_seqSrc) } == VDBSRC_OVERFLOW_RV {
            NCBI_THROW!(CException, eUnknown, "VDB Num of seqs overflow");
        }
        Ok(r)
    }

    fn x_new(strAllRuns: &string, bOwnSeqSrc: bool, bCSRA: bool, bIncludeFilteredReads: bool) -> Result<Rc<Self>, CException> {
        let mut r =
            CVDBBlastUtil { m_bOwnSeqSrc: bOwnSeqSrc, m_strAllRuns: strAllRuns.clone(), m_seqSrc: null_mut(), m_isCSRAUtil: bCSRA, m_IncludeFilteredReads: bIncludeFilteredReads };
        r.m_seqSrc = r.x_make_vdb_seq_src()?;
        Ok(Rc::new(r))
    }

    /// For statistics: `CVDBBlastUtil(bool, const string&)`, which has no limit of the number of sequences
    fn x_new_for_stats(bCSRA: bool, strAllRuns: &string) -> Result<Rc<Self>, CException> {
        Self::x_new(strAllRuns, true, bCSRA, false)
    }

    /// Get all the runs, sorted and each only once
    fn x_get_sra_run_accessions(&self) -> Result<Vec<string>, CException> {
        let mut vecSRARunAccessions = vec![];
        NStr::split(&self.m_strAllRuns, b" ", &mut vecSRARunAccessions, NStr::fSplit_Tokenize)?;
        let string_set: BTreeSet<string> = vecSRARunAccessions.into_iter().filter(|s| !s.is_empty()).collect();
        if string_set.is_empty() {
            NCBI_THROW!(CException, eUnknown, STR!("Invalid SRA accession list: ", &self.m_strAllRuns));
        }
        Ok(string_set.into_iter().collect())
    }

    /// Construct the sequence source
    fn x_make_vdb_seq_src(&self) -> Result<*mut BlastSeqSrc, CException> {
        let vecSRARunAccessions = self.x_get_sra_run_accessions()?;
        unsafe {
            let (seqSrc, excluded_runs, rc) = s_seq_src_init(&vecSRARunAccessions, self.m_isCSRAUtil, self.m_IncludeFilteredReads);
            if rc > 0 && !excluded_runs.is_empty() {
                if !seqSrc.is_null() {
                    blast_seq_src_free(seqSrc);
                }
                NCBI_THROW!(CException, eUnknown, STR!("Error opening the following db(s): ", s_list(&excluded_runs)));
            }
            if seqSrc.is_null() {
                NCBI_THROW!(CException, eUnknown, "Failed to construct the VDB BlastSeqSrc object");
            }
            let errMsg = blast_seq_src_get_init_error(seqSrc);
            if !errMsg.is_null() {
                let strErrMsg = s_take_string(errMsg);
                blast_seq_src_free(seqSrc);
                NCBI_THROW!(CException, eUnknown, STR!("VDB BlastSeqSrc construction failed: ", strErrMsg));
            }
            Ok(seqSrc)
        }
    }

    /// Initialize the library's manager, whose messages go to stderr
    pub fn setup_vdb_manager() -> Result<u32, CException> {
        unsafe {
            let mut status = 0;
            let mgr = vdbsrc_get_vdb_manager(&mut status);
            if status != 0 || mgr.is_null() {
                NCBI_THROW!(CException, eInvalid, "Fail to setup VDB manager");
            }
            status = VdbBlastMgrKLogHandlerSetStdErr(mgr);
            if status == 0 {
                status = VdbBlastMgrKLogLibHandlerSetStdErr(mgr);
            }
            if status == 0 {
                status = VdbBlastMgrKLogLevelSetWarn(mgr);
            }
            Ok(status)
        }
    }

    pub fn release_vdb_manager() {
        unsafe { vdbsrc_release_vdb_manager() }
    }

    /// Access the VDB BlastSeqSrc
    pub fn get_sra_seq_src(&self) -> Result<*mut BlastSeqSrc, CException> {
        if self.m_seqSrc.is_null() {
            NCBI_THROW!(CException, eUnknown, "VDB BlastSeqSrc is not available");
        }
        Ok(self.m_seqSrc)
    }

    /// Construct and return the information about the sequences, which keeps this object
    pub fn get_sra_seq_info_src(self: &Rc<Self>) -> Rc<dyn IBlastSeqInfoSrc> {
        Rc::new(CVDBSeqInfoSrc { m_sraBlastUtil: self.clone() })
    }

    fn x_vdb_data(&self) -> Result<*mut TVDBData, CException> {
        let vdbData = unsafe { _blast_seq_src_impl_get_data_structure(self.get_sra_seq_src()?) }.cast::<TVDBData>();
        if vdbData.is_null() {
            NCBI_THROW!(CException, eUnknown, "Invalid VDB BlastSeqSrc");
        }
        Ok(vdbData)
    }

    /// Get the ordinal number for the VDB sequence ID.
    pub fn get_oid_from_vdb_seq_id(&self, seqId: &CSeq_id) -> Result<u32, CException> {
        self.get_sra_seq_src()?;
        let nameStr = match seqId {
            CSeq_id::e_General(CDbtag { tag: CObject_id::e_Str(tag), .. }) => tag.clone(),
            CSeq_id::e_General(_) => NCBI_THROW!(CException, eUnknown, "Incomplete SeqID for SRA sequence"),
            _ => seqId.get_seq_id_string(true),
        };
        if nameStr.is_empty() {
            NCBI_THROW!(CException, eUnknown, "Empty VDB tag in SeqID");
        }
        let vdbData = self.x_vdb_data()?;
        let readName = CString::new(nameStr.as_slice()).unwrap_or_default();
        let mut oid = 0;
        if unsafe { vdbsrc_get_oid_from_read_name(vdbData, readName.as_ptr(), &mut oid) } == FALSE {
            NCBI_THROW!(CException, eUnknown, STR!("Failed to get the OID for the VDB tag: ", nameStr));
        }
        Ok(oid as u32)
    }

    /// Get the VDB sequence ID for the given ordinal number, `None` if its name is too long.
    pub fn get_vdb_seq_id_from_oid(&self, oid: u32) -> Result<Option<CSeq_id>, CException> {
        let vdbData = self.x_vdb_data()?;
        let mut nameRun = [0 as c_char; 100];
        if unsafe { vdbsrc_get_read_name_for_oid(vdbData, oid as i32, nameRun.as_mut_ptr(), 100) } == FALSE {
            return Ok(None);
        }
        let gnl_tag = b"gnl|SRA|";
        let mut strId = unsafe { CStr::from_ptr(nameRun.as_ptr()) }.to_bytes().to_vec();
        if self.m_isCSRAUtil {
            let last = deref(NStr::split_views(&strId, b"/", NStr::fSplit_Tokenize).last().map(|s| s.to_vec()))?;
            if last.contains(&b'|') {
                let mut ids = vec![];
                CSeq_id::parse_fasta_ids(&mut ids, &last, true)?;
                let bs_id = deref(find_best_choice(&ids, CSeq_id::text_score))?;
                if bs_id.identify(CSeq_id::fParse_RawText) != CSeq_id::eAcc_unknown {
                    return Ok(Some(bs_id.clone()));
                }
                strId = STR!(gnl_tag, strId);
            } else if CSeq_id::identify_accession(&last, CSeq_id::fParse_RawText) == CSeq_id::eAcc_unknown {
                strId = STR!(gnl_tag, strId);
            } else {
                strId = last;
            }
        } else if !s_is_wgs_id(&strId) {
            strId = STR!(gnl_tag, strId);
        }
        CSeq_id::from_string(&strId, CSeq_id::fParse_AnyRaw).map(Some)
    }

    /// Get the CBioseq object for the given VDB sequence ID.
    pub fn create_bioseq_from_vdb_seq_id(&self, seqId: &CSeq_id) -> Result<CBioseq, CException> {
        let vdbData = self.x_vdb_data()?;
        let oid = self.get_oid_from_vdb_seq_id(seqId)? as u64;
        unsafe {
            let mut cstrSeq = null_mut();
            let mut errMsg = kEmptyErrorMsg;
            let rc = vdbsrc_get4na_sequence_as_string(vdbData, oid, &mut cstrSeq, &mut errMsg);
            vdbsrc_release_error_msg(&mut errMsg);
            if rc == FALSE {
                NCBI_THROW!(CException, eUnknown, STR!("Failed to read the VDB sequence string for OID=", oid.to_string()));
            }
            s_make_bioseq(cstrSeq, seqId.clone(), oid)
        }
    }

    /// Get the CBioseq object for the given OID. This uses the 2na reader, so the OIDs have to be those of an iteration.
    pub fn create_bioseq_from_oid(&self, oid: u64) -> Result<Option<CBioseq>, CException> {
        let vdbData = self.x_vdb_data()?;
        unsafe {
            // The original has a test for a missing reader that depends on an error message that is always empty there, so does nothing
            let mut errMsg = kEmptyErrorMsg;
            let mut cstrSeq = null_mut();
            let rc = vdbsrc_get2na_sequence_as_string(vdbData, oid, &mut cstrSeq, &mut errMsg);
            if rc == FALSE && errMsg.isError != FALSE {
                err_post(eDiag_Error, &s_error_string(&mut errMsg));
                NCBI_THROW!(CException, eUnknown, STR!("Failed to read the VDB sequence string for OID=", oid.to_string()));
            } else if rc == FALSE {
                err_post(eDiag_Warning, b"All sequences in the set has been read");
                vdbsrc_release_error_msg(&mut errMsg);
                return Ok(None);
            }
            vdbsrc_release_error_msg(&mut errMsg);
            if *cstrSeq == 0 {
                return s_make_bioseq(cstrSeq, CSeq_id::default(), oid).map(Some);
            }
            let Some(id) = self.get_vdb_seq_id_from_oid(oid as u32)? else {
                NCBI_THROW!(CException, eUnknown, STR!("Failed to seq id for OID=", oid.to_string()));
            };
            s_make_bioseq(cstrSeq, id, oid).map(Some)
        }
    }

    /// Is this the name of an SRA run (with or without a path)?
    pub fn is_sra(db_name: &[u8]) -> bool {
        let tmp = db_name.rsplit(|c| *c == CDirEntry::get_path_separator()).next().unwrap_or_default();
        s_find(tmp, 0, true) == Some(3) && s_find(tmp, 4, false).is_none()
    }

    /// Is this an SRA run with aligned reads?
    pub fn is_csra(db_name: &string) -> Result<bool, CException> {
        if Self::is_sra(db_name) {
            let name = CString::new(db_name.as_slice()).unwrap_or_default();
            match unsafe { vdbsrc_is_csra(name.as_ptr()) } {
                1 => return Ok(true),
                -1 => NCBI_THROW!(CException, eInvalid, "Check for csra retruns error"),
                _ => {}
            }
        }
        Ok(false)
    }

    /// The kind of a sequence id
    pub fn vdb_id_type(seq_id: &CSeq_id) -> IDType {
        if let CSeq_id::e_General(CDbtag { db, tag: CObject_id::e_Str(str) }) = seq_id
            && db.eq_ignore_ascii_case(b"SRA")
        {
            return if str.contains(&b'/') { eCSRALocalRefId } else { eSRAId };
        }
        if s_is_wgs_id(&seq_id.get_seq_id_string(false)) {
            return eWGSId;
        }
        if seq_id.identify(CSeq_id::fParse_AnyRaw) != CSeq_id::eAcc_unknown {
            return eCSRARefId;
        }
        eUnknownId
    }

    /// Number of sequences and total length
    pub fn get_vdb_stats(strAllRuns: &string, getRefStats: bool) -> Result<(u64, u64), CException> {
        let util = Self::x_new_for_stats(getRefStats, strAllRuns)?;
        let vdbData = util.x_vdb_data()?;
        unsafe { Ok(((*vdbData).numSeqs, vdbsrc_get_tot_seq_len(vdbData))) }
    }

    /// Number of sequences, and total, maximum and average length
    pub fn get_vdb_stats_lengths(strAllRuns: &string, getRefStats: bool) -> Result<(u64, u64, u64, u64), CException> {
        let util = Self::x_new_for_stats(getRefStats, strAllRuns)?;
        let vdbData = util.x_vdb_data()?;
        unsafe { Ok(((*vdbData).numSeqs, vdbsrc_get_tot_seq_len(vdbData), vdbsrc_get_max_seq_len(vdbData), vdbsrc_get_avg_seq_len(vdbData))) }
    }

    /// Number of sequences and total length, of the reads and then of the reference sequences
    pub fn get_all_stats(strAllRuns: &string) -> Result<(u64, u64, u64, u64), CException> {
        let util = Self::x_new_for_stats(false, strAllRuns)?;
        let vdbData = util.x_vdb_data()?;
        unsafe {
            let (num_seqs, length) = ((*vdbData).numSeqs, vdbsrc_get_tot_seq_len(vdbData));
            let mut vdbErrMsg = kEmptyErrorMsg;
            vdbsrc_make_csra_seq_src_from_sra_seq_src(vdbData, &mut vdbErrMsg, TRUE);
            if vdbErrMsg.isError != FALSE {
                return Ok((num_seqs, length, 0, 0));
            }
            Ok((num_seqs, length, (*vdbData).numSeqs, vdbsrc_get_tot_seq_len(vdbData)))
        }
    }

    /// Check if the runs can be opened; throws if not
    pub fn check_vdbs(vdbs: &[string]) -> Result<(), CException> {
        // The original doesn't free the sequence source
        let (seqSrc, cannot_open, _) = unsafe { s_seq_src_init(vdbs, false, false) };
        unsafe { blast_seq_src_free(seqSrc) };
        if !cannot_open.is_empty() {
            NCBI_THROW!(CException, eInvalid, STR!("Invalid vdbs: ", s_list(&cannot_open)));
        }
        Ok(())
    }

    /// The number of threads for which there is memory to have reference sequences; 0 if not known
    pub fn get_max_num_csra_thread() -> u32 {
        let mem_size = CSystemInfo::get_total_physical_memory_size();
        if mem_size == 0 {
            return 0;
        }
        ((mem_size as f64 * 0.5 / VDB_2NA_CHUNK_BUF_SIZE as f64) as u32).max(1)
    }
}

impl Drop for CVDBBlastUtil {
    fn drop(&mut self) {
        if self.m_bOwnSeqSrc && !self.m_seqSrc.is_null() {
            unsafe { blast_seq_src_free(self.m_seqSrc) };
        }
    }
}
