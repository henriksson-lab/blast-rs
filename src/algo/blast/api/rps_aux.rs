//! algo/blast/api/rps_aux: the files of an RPS-BLAST database beside those of the sequences.
use ncbi_toolkit::c_compat::path_of_bytes;
use super::blast_exception::CBlastException;
use crate::algo::blast::core::blast_rps::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CMemoryFile;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::{NCBI_THROW, STR};
use core::cell::Cell;
use core::ffi::CStr;
use core::ptr::null_mut;
use std::ffi::{CString};

/// `NCBI_RETHROW(e, CBlastException, code, msg)`
fn s_rethrow(e: CException, code: i32, code_string: &'static str, msg: string) -> CException {
    let mut r = CException::new(file!(), line!(), "CBlastException", code, msg).code_string(code_string);
    r.m_predecessor = Some(Box::new(e));
    r
}

/// Wrapper class to manage the BlastRPSAuxInfo structure, as currently there aren't any allocation or
/// deallocation functions for this structure in the CORE of BLAST.
struct CBlastRPSAuxInfo {
    m_Data: BlastRPSAuxInfo,
    _orig_score_matrix: CString,
    _karlin_k: Vec<f64>,
}

impl CBlastRPSAuxInfo {
    fn new(matrix: &[u8], gap_open: i32, gap_extend: i32, scale_factor: f64, mut karlin_k: Vec<f64>) -> Self {
        debug_assert!(!matrix.is_empty());
        debug_assert!(!karlin_k.is_empty());
        let orig_score_matrix = CString::new(matrix).unwrap_or_default();
        CBlastRPSAuxInfo {
            m_Data: BlastRPSAuxInfo {
                orig_score_matrix: orig_score_matrix.as_ptr().cast_mut(),
                gap_open_penalty: gap_open,
                gap_extend_penalty: gap_extend,
                ungapped_k: 0.0,
                ungapped_h: 0.0,
                max_db_seq_length: 0,
                db_length: 0,
                scale_factor,
                karlin_k: karlin_k.as_mut_ptr(),
            },
            _orig_score_matrix: orig_score_matrix,
            _karlin_k: karlin_k,
        }
    }
}

/// Manages the RPS-BLAST auxiliary file: a single textual file with extension .aux
struct CRpsAuxFile {
    m_Data: CBlastRPSAuxInfo,
}

impl CRpsAuxFile {
    const kExtension: &'static str = ".aux";

    fn new(filename_no_extn: &string) -> Result<Self, CException> {
        let file2open = STR!(filename_no_extn, Self::kExtension);
        match std::fs::read(path_of_bytes(&file2open)) {
            Ok(auxfile) => Ok(CRpsAuxFile { m_Data: Self::x_read_from_file(&auxfile) }),
            Err(_) => NCBI_THROW!(CBlastException, eRpsInit, STR!("Cannot open RPS-BLAST auxiliary file: ", file2open)),
        }
    }

    /// Reads as `istream >>` does, zero after a failure.
    fn x_read_from_file(input: &[u8]) -> CBlastRPSAuxInfo {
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
        CBlastRPSAuxInfo::new(matrix, gap_open, gap_extend, scale_factor, karlinK)
    }
}

/// Class which manages RPS-BLAST files that are memory mapped
struct CRpsMmappedFile {
    m_MmappedFile: CMemoryFile,
}

impl CRpsMmappedFile {
    fn new(filename_no_extn: &string, kExtension: &str, kind: &str) -> Result<Self, CException> {
        let filename = STR!(filename_no_extn, kExtension);
        let m_MmappedFile = CMemoryFile::new(&filename).map_err(|e| {
            if !e.is_a("CFileException") {
                return e;
            }
            s_rethrow(e, CBlastException::eRpsInit, "eRpsInit", STR!("Cannot memory map RPS-BLAST database file: ", filename))
        })?;
        // All of these files start with the magic number.
        let magic_number = unsafe { *m_MmappedFile.get_ptr().cast::<i32>() };
        if magic_number != RPS_MAGIC_NUM && magic_number != RPS_MAGIC_NUM_28 {
            let msg = STR!("RPS BLAST ", kind, " file (", filename, ") is either corrupt or constructed for an incompatible architecture");
            NCBI_THROW!(CBlastException, eRpsInit, msg);
        }
        Ok(CRpsMmappedFile { m_MmappedFile })
    }

    fn get<T>(&self) -> *mut T {
        self.m_MmappedFile.get_ptr().cast_mut().cast()
    }

    /// The numbers in the file
    fn words(&self) -> Option<&[u32]> {
        // Safety: the file is mapped from the start of a page as long as this object exists
        Some(unsafe { core::slice::from_raw_parts(self.get(), self.m_MmappedFile.get_size().ok()? / size_of::<u32>()) })
    }
}

/// A file with something for each position of the profiles
pub struct CRpsProfiles<'a> {
    /// Where each profile starts, and where the last one ends
    m_Offsets: &'a [u32],
    m_Data: &'a [u32],
}

impl<'a> CRpsProfiles<'a> {
    fn new(file: &'a CRpsMmappedFile) -> Option<Self> {
        // `BlastRPSProfileHeader`: the magic number, the number of profiles, and the offsets
        let words = file.words()?;
        let (m_Offsets, m_Data) = words.get(2..)?.split_at_checked(*words.get(1)? as usize + 1)?;
        Some(CRpsProfiles { m_Offsets, m_Data })
    }

    /// The data of a profile, with `width` numbers for each unit of the offsets
    pub fn get(&self, oid: usize, width: usize) -> Result<&'a [u32], CException> {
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

/// Wrapper class to manage the BlastRPSInfo structure. Its files are its other members.
pub struct CBlastRPSInfo {
    _m_AuxFile: Option<CRpsAuxFile>,
    m_Files: Vec<CRpsMmappedFile>,
    m_RpsInfo: Box<BlastRPSInfo>,
}

unsafe impl Send for CBlastRPSInfo {}
unsafe impl Sync for CBlastRPSInfo {}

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

        let no_aux = BlastRPSAuxInfo { orig_score_matrix: null_mut(), gap_open_penalty: 0, gap_extend_penalty: 0, ungapped_k: 0.0, ungapped_h: 0.0, max_db_seq_length: 0, db_length: 0, scale_factor: 0.0, karlin_k: null_mut() };
        let mut m_RpsInfo = Box::new(BlastRPSInfo { lookup_header: null_mut(), profile_header: null_mut(), aux_info: no_aux, freq_header: null_mut(), obsr_header: null_mut(), freq_ratios_header: null_mut() });
        let mut files = vec![];

        let mut aux_file = None;
        if flags & fAuxInfoFile != 0 {
            let f = CRpsAuxFile::new(&path)?;
            // Note that these pointers belong to the file object
            m_RpsInfo.aux_info = f.m_Data.m_Data;
            aux_file = Some(f);
        }
        if flags & fLookupTableFile != 0 {
            let f = CRpsMmappedFile::new(&path, ".loo", "profile")?;
            m_RpsInfo.lookup_header = f.get();
            files.push(f);
        }
        if flags & fPssmFile != 0 {
            let f = CRpsMmappedFile::new(&path, ".rps", "profile")?;
            m_RpsInfo.profile_header = f.get();
            files.push(f);
        }
        if flags & fFrequenciesFile != 0 {
            let f = CRpsMmappedFile::new(&path, ".wcounts", "profile")?;
            m_RpsInfo.freq_header = f.get();
            files.push(f);
        }
        if flags & fObservationsFile != 0 {
            let f = CRpsMmappedFile::new(&path, ".obsr", "profile")?;
            m_RpsInfo.obsr_header = f.get();
            files.push(f);
        }
        if flags & fFreqRatiosFile != 0 {
            let f = CRpsMmappedFile::new(&path, ".freq", "freq ratios").map_err(|e| {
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
            m_RpsInfo.freq_ratios_header = f.get();
            files.push(f);
        }
        Ok(CBlastRPSInfo { _m_AuxFile: aux_file, m_Files: files, m_RpsInfo })
    }

    /// `operator()`: accessor for the underlying C structure (managed by this object)
    pub fn get(&self) -> *const BlastRPSInfo {
        &*self.m_RpsInfo
    }

    fn x_profiles<T>(&self, header: *const T) -> Result<CRpsProfiles<'_>, CException> {
        let file = self.m_Files.iter().find(|f| core::ptr::eq(f.get(), header));
        match file.and_then(CRpsProfiles::new) {
            Some(profiles) => Ok(profiles),
            None => NCBI_THROW!(CBlastException, eRpsInit, "RPS BLAST profile file is missing or corrupt"),
        }
    }

    /// The weighted residue counts, with `fFrequenciesFile`
    pub fn frequencies(&self) -> Result<CRpsProfiles<'_>, CException> {
        self.x_profiles(self.m_RpsInfo.freq_header)
    }

    /// The effective numbers of independent observations, with `fObservationsFile`
    pub fn observations(&self) -> Result<CRpsProfiles<'_>, CException> {
        self.x_profiles(self.m_RpsInfo.obsr_header)
    }

    /// Returns the scaling factor used to build RPS-BLAST database
    pub fn get_scaling_factor(&self) -> f64 {
        self.m_RpsInfo.aux_info.scale_factor
    }

    /// Returns the scoring matrix name used to build RPS-BLAST database
    pub fn get_matrix_name(&self) -> Option<&CStr> {
        let p = self.m_RpsInfo.aux_info.orig_score_matrix;
        if p.is_null() { None } else { Some(unsafe { CStr::from_ptr(p) }) }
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
