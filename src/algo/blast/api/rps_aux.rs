//! algo/blast/api/rps_aux: the files of an RPS-BLAST database beside those of the sequences.
use ncbi_toolkit::c_compat::path_of_bytes;
use super::blast_exception::CBlastException;
use crate::algo::blast::core::c_array::Shared;
use crate::algo::blast::core::blast_rps::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CMemoryFile;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::{NCBI_THROW, STR};
use core::cell::Cell;
use core::ffi::CStr;
use std::ffi::CString;
use std::sync::Arc;

/// `NCBI_RETHROW(e, CBlastException, code, msg)`
fn s_rethrow(e: CException, code: i32, code_string: &'static str, msg: string) -> CException {
    let mut r = CException::new(file!(), line!(), "CBlastException", code, msg).code_string(code_string);
    r.m_predecessor = Some(Box::new(e));
    r
}

/// Manages the RPS-BLAST auxiliary file: a single textual file with extension .aux
struct CRpsAuxFile {
    m_Data: BlastRPSAuxInfo,
}

impl CRpsAuxFile {
    const kExtension: &'static str = ".aux";

    fn new(filename_no_extn: &string) -> Result<Self, CException> {
        let file2open = STR!(filename_no_extn, Self::kExtension);
        match std::fs::read(path_of_bytes(&file2open)) {
            Ok(auxfile) => {
                let m_Data = Self::x_read_from_file(&auxfile);
                // The scores are divided by it as an integer.
                if m_Data.scale_factor as i32 == 0 {
                    NCBI_THROW!(CBlastException, eRpsInit, STR!("RPS-BLAST auxiliary file is corrupt: ", file2open));
                }
                Ok(CRpsAuxFile { m_Data })
            }
            Err(_) => NCBI_THROW!(CBlastException, eRpsInit, STR!("Cannot open RPS-BLAST auxiliary file: ", file2open)),
        }
    }

    /// Reads as `istream >>` does, zero after a failure.
    fn x_read_from_file(input: &[u8]) -> BlastRPSAuxInfo {
        let mut words = input.split(u8::is_ascii_whitespace).filter(|w| !w.is_empty());
        let matrix = words.next().unwrap_or_default();
        let failed = Cell::new(false);
        let mut number = || {
            let x = if failed.get() { None } else { words.next().and_then(|w| std::str::from_utf8(w).ok()?.parse::<f64>().ok()) };
            failed.set(x.is_none());
            x.unwrap_or(0.0)
        };
        let gap_open = number() as i32;
        let gap_extend = number() as i32;
        number(); // corresponds to BlastRPSAuxInfo::ungapped_k
        number(); // corresponds to BlastRPSAuxInfo::ungapped_h
        number(); // corresponds to BlastRPSAuxInfo::max_db_seq_length
        number(); // corresponds to BlastRPSAuxInfo::db_length
        let scale_factor = number();

        // One value more than the file has, as in the original.
        let mut karlinK = vec![];
        while !failed.get() {
            number(); // unused sequence size
            karlinK.push(number());
        }
        BlastRPSAuxInfo {
            orig_score_matrix: CString::new(matrix).unwrap_or_default(),
            gap_open_penalty: gap_open,
            gap_extend_penalty: gap_extend,
            scale_factor,
            karlin_k: karlinK,
            ..Default::default()
        }
    }
}

/// Class which manages RPS-BLAST files that are memory mapped
struct CRpsMmappedFile {
    m_MmappedFile: CMemoryFile,
}

impl AsRef<[u8]> for CRpsMmappedFile {
    fn as_ref(&self) -> &[u8] {
        self.m_MmappedFile.get_data()
    }
}

impl CRpsMmappedFile {
    /// The numbers in the file, which stays mapped as long as they are used
    fn open(filename_no_extn: &string, kExtension: &str, kind: &str) -> Result<Shared<i32>, CException> {
        let filename = STR!(filename_no_extn, kExtension);
        let m_MmappedFile = CMemoryFile::new(&filename).map_err(|e| {
            if !e.is_a("CFileException") {
                return e;
            }
            s_rethrow(e, CBlastException::eRpsInit, "eRpsInit", STR!("Cannot memory map RPS-BLAST database file: ", filename))
        })?;
        // All of these files start with the magic number.
        let file = Arc::new(CRpsMmappedFile { m_MmappedFile });
        match Shared::<i32>::of_bytes(file) {
            Some(words) if matches!(words[..], [RPS_MAGIC_NUM | RPS_MAGIC_NUM_28, ..]) => Ok(words),
            _ => Err(Self::x_corrupt(&filename, kind)),
        }
    }

    fn x_corrupt(filename: &string, kind: &str) -> CException {
        let msg = STR!("RPS BLAST ", kind, " file (", filename, ") is either corrupt or constructed for an incompatible architecture");
        CException::new(file!(), line!(), "CBlastException", CBlastException::eRpsInit, msg).code_string("eRpsInit")
    }

    /// A file that has something for each profile
    fn with_profiles(filename_no_extn: &string, kExtension: &str, kind: &str) -> Result<BlastRPSProfileHeader, CException> {
        let words = Self::open(filename_no_extn, kExtension, kind)?;
        BlastRPSProfileHeader::new(words).ok_or_else(|| Self::x_corrupt(&STR!(filename_no_extn, kExtension), kind))
    }
}

/// A file with something for each position of the profiles
pub struct CRpsProfiles<'a> {
    /// Where each profile starts, and where the last one ends
    m_Offsets: &'a [i32],
    m_Data: &'a [i32],
}

impl<'a> CRpsProfiles<'a> {
    /// The data of a profile, with `width` numbers for each unit of the offsets
    pub fn get(&self, oid: usize, width: usize) -> Result<&'a [i32], CException> {
        let range = || Some(*self.m_Offsets.get(oid)? as usize * width..*self.m_Offsets.get(oid + 1)? as usize * width);
        match range().and_then(|r| self.m_Data.get(r)) {
            Some(data) => Ok(data),
            None => NCBI_THROW!(CBlastException, eRpsInit, "RPS BLAST profile file is corrupt"),
        }
    }
}

/// `CBlastRPSInfo::EOpenFlags`: which files to open
pub const fLookupTableFile: i32 = 1;
pub const fPssmFile: i32 = 2;
pub const fAuxInfoFile: i32 = 4;
pub const fFrequenciesFile: i32 = 8;
pub const fObservationsFile: i32 = 16;
pub const fFreqRatiosFile: i32 = 32;
/// Flags used by RPS-BLAST
pub const fRpsBlast: i32 = fLookupTableFile | fPssmFile | fAuxInfoFile;
/// Flags used by DELTA-BLAST
pub const fDeltaBlast: i32 = fFrequenciesFile | fObservationsFile;
/// Flags used by RPS-BLAST with composition-based statistics
pub const fRpsBlastWithCBS: i32 = fRpsBlast | fFreqRatiosFile;

/// Wrapper class to manage the BlastRPSInfo structure, which has shares in its files.
pub struct CBlastRPSInfo {
    m_RpsInfo: Box<BlastRPSInfo>,
}

impl CBlastRPSInfo {
    /// The flags are `fRpsBlast` by default in the original.
    pub fn new(rps_dbname: &string, flags: i32) -> Result<Self, CException> {
        let mut dbpath = vec![];
        CSeqDB::find_volume_paths_of(rps_dbname, ESeqType::eProtein, &mut dbpath, None, true, true).map_err(|e| {
            if !e.is_a("CSeqDBException") {
                return e;
            }
            s_rethrow(e, CBlastException::eRpsInit, "eRpsInit", b"Cannot retrieve path to RPS database".to_vec())
        })?;
        let path = dbpath.swap_remove(0);
        debug_assert!(!path.is_empty());

        let mut m_RpsInfo = Box::new(BlastRPSInfo::default());

        if flags & fAuxInfoFile != 0 {
            m_RpsInfo.aux_info = CRpsAuxFile::new(&path)?.m_Data;
        }
        if flags & fLookupTableFile != 0 {
            m_RpsInfo.lookup_header = CRpsMmappedFile::open(&path, ".loo", "profile")?;
        }
        if flags & fPssmFile != 0 {
            m_RpsInfo.profile_header = Some(CRpsMmappedFile::with_profiles(&path, ".rps", "profile")?);
        }
        if flags & fFrequenciesFile != 0 {
            m_RpsInfo.freq_header = Some(CRpsMmappedFile::with_profiles(&path, ".wcounts", "profile")?);
        }
        if flags & fObservationsFile != 0 {
            m_RpsInfo.obsr_header = Some(CRpsMmappedFile::with_profiles(&path, ".obsr", "profile")?);
        }
        if flags & fFreqRatiosFile != 0 {
            let f = CRpsMmappedFile::with_profiles(&path, ".freq", "freq ratios").map_err(|e| {
                if !e.is_a("CBlastException") {
                    return e;
                }
                let msg = STR!(
                    rps_dbname,
                    " contains no frequency ratios needed for composition-based statistics.\n",
                    "Please disable composition-based statistics when searching against ",
                    rps_dbname,
                    "."
                );
                s_rethrow(e, CBlastException::eRpsInit, "eRpsInit", msg)
            })?;
            m_RpsInfo.freq_ratios_header = Some(f);
        }
        Ok(CBlastRPSInfo { m_RpsInfo })
    }

    /// `operator()`: accessor for the underlying C structure (managed by this object)
    pub fn get(&self) -> &BlastRPSInfo {
        &self.m_RpsInfo
    }

    fn x_profiles(header: &Option<BlastRPSProfileHeader>) -> Result<CRpsProfiles<'_>, CException> {
        match header {
            Some(header) => Ok(CRpsProfiles { m_Offsets: header.start_offsets(), m_Data: header.data() }),
            None => NCBI_THROW!(CBlastException, eRpsInit, "RPS BLAST profile file is missing or corrupt"),
        }
    }

    /// The weighted residue counts, with `fFrequenciesFile`
    pub fn frequencies(&self) -> Result<CRpsProfiles<'_>, CException> {
        Self::x_profiles(&self.m_RpsInfo.freq_header)
    }

    /// The effective numbers of independent observations, with `fObservationsFile`
    pub fn observations(&self) -> Result<CRpsProfiles<'_>, CException> {
        Self::x_profiles(&self.m_RpsInfo.obsr_header)
    }

    /// Returns the scaling factor used to build RPS-BLAST database
    pub fn get_scaling_factor(&self) -> f64 {
        self.m_RpsInfo.aux_info.scale_factor
    }

    /// Returns the scoring matrix name used to build RPS-BLAST database
    pub fn get_matrix_name(&self) -> Option<&CStr> {
        Some(&self.m_RpsInfo.aux_info.orig_score_matrix)
    }

    /// Returns the gap opening cost associated with the scoring matrix above
    pub fn get_gap_opening_cost(&self) -> i32 {
        self.m_RpsInfo.aux_info.gap_open_penalty
    }

    /// Returns the gap extension cost associated with the scoring matrix above
    pub fn get_gap_extension_cost(&self) -> i32 {
        self.m_RpsInfo.aux_info.gap_extend_penalty
    }
}
