//! algo/blast/proteinkmer/mhfile: reads the files of a KMER index, `.pki` and `.pkd`.
//!
//! As in the original, the positions given and those in the files aren't checked.
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CMemoryFile;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::{NCBI_THROW, STR};

pub struct CMinHashException;
impl CMinHashException {
    /// Argument validation failed.
    pub const eArgErr: i32 = 0;
    /// Zero length files.
    pub const eFileEmpty: i32 = 1;
    /// Memory allocation failed.
    pub const eMemErr: i32 = 2;
}

pub const KMER_LSH_ARRAY_SIZE: i32 = 0x1000001;
/// 48 bytes after start of file.
pub const KMER_RANDOM_NUM_OFFSET: usize = 48;

/// Structure of file on disk
#[repr(C)]
pub struct MinHashIndexHeader {
    /// Version of the index
    version: i32,
    /// Number of sequences represented in the index.
    num_seqs: i32,
    /// Number of hash functions
    num_hashes: i32,
    /// Should seg be run?
    do_seg: i32,
    /// Size of KMER used.
    kmer_num: i32,
    /// How many hash functions per band
    rows_per_band: i32,
    /// Width of the data (1 is one byte, 2 is a short, 0 or 4 is an integer)
    data_width: i32,
    /// zero is 15 letter, 1 is 10 letter alphabet.
    alphabet: i32,
    /// Starts of the LSH matches.
    lsh_start: i32,
    /// How many are there (is this number of integers or 4*number)?
    lsh_size: i32,
    /// End of the LSH matches.
    lsh_match_end: u64,
    /// Residues in one Chunk (version 3 or greater)
    chunk_size: i32,
    /// For use in future.
    #[allow(dead_code)]
    future_use: i32,
}

/// Access data in Minhash files
pub struct CMinHashFile {
    /// memory mapped index file.
    m_MmappedIndex: CMemoryFile,
    /// memory mapped data file.
    m_MmappedData: CMemoryFile,
    m_Data: *const MinHashIndexHeader,
    /// Pointer to start of min-hits arrays.
    m_MinHitsData: *const u8,
    /// m_MmappedData File size
    m_DataFileSize: i64,
    /// Name of the index file.
    m_IndexName: string,
}

impl CMinHashFile {
    /// parameterized constructor
    pub fn new(indexname: &string) -> Result<Self, CException> {
        if indexname.is_empty() {
            NCBI_THROW!(CMinHashException, eArgErr, "Indexname empty");
        }

        let mut r = CMinHashFile {
            m_MmappedIndex: CMemoryFile::new(&STR!(indexname, ".pki"))?,
            m_MmappedData: CMemoryFile::new(&STR!(indexname, ".pkd"))?,
            m_Data: std::ptr::null(),
            m_MinHitsData: std::ptr::null(),
            m_DataFileSize: 0,
            m_IndexName: indexname.clone(),
        };
        r.x_init()?;
        Ok(r)
    }

    fn x_init(&mut self) -> Result<(), CException> {
        self.m_Data = self.m_MmappedIndex.get_ptr() as *const MinHashIndexHeader;
        if self.m_Data.is_null() {
            let errmsg = STR!(self.m_IndexName, ".pki has zero length");
            NCBI_THROW!(CMinHashException, eFileEmpty = "eFileErr", errmsg);
        }

        self.m_MinHitsData = self.m_MmappedData.get_ptr();
        self.m_DataFileSize = self.m_MmappedData.get_file_size();
        if self.m_MinHitsData.is_null() || self.m_DataFileSize == 0 {
            let errmsg = STR!(self.m_IndexName, ".pkd has zero length");
            NCBI_THROW!(CMinHashException, eFileEmpty = "eFileErr", errmsg);
        }
        Ok(())
    }

    fn data(&self) -> &MinHashIndexHeader {
        unsafe { &*self.m_Data }
    }

    pub fn get_version(&self) -> i32 {
        self.data().version
    }

    pub fn get_num_seqs(&self) -> i32 {
        self.data().num_seqs
    }

    /// Returns the number of values in an array of hashes (probably 32)
    pub fn get_num_hashes(&self) -> i32 {
        self.data().num_hashes
    }

    pub fn get_seg_status(&self) -> i32 {
        self.data().do_seg
    }

    /// Returns the length of the KMER
    pub fn get_kmer_size(&self) -> i32 {
        self.data().kmer_num
    }

    pub fn get_rows(&self) -> i32 {
        self.data().rows_per_band
    }

    pub fn get_data_width(&self) -> i32 {
        if self.data().data_width == 0 { 4 } else { self.data().data_width }
    }

    /// One of two alphabets from Shiryev et al.(2007),  Bioinformatics, 23:2949-2951
    /// 0 means 15 letters (based on SE_B(14)), 1 means 10 letters (based on SE-V(10))
    pub fn get_alphabet(&self) -> i32 {
        self.data().alphabet
    }

    pub fn get_lsh_size(&self) -> i32 {
        self.data().lsh_size
    }

    pub fn get_lsh_start(&self) -> i32 {
        self.data().lsh_start
    }

    pub fn get_lsh_match_end(&self) -> u64 {
        self.data().lsh_match_end
    }

    /// Get number of letters in a chunk (version 3 or higher)
    pub fn get_chunk_size(&self) -> i32 {
        self.data().chunk_size
    }

    /// Gets the database OID and vector of hash values for entry given by oid.
    ///
    /// `oid` is the entry to fetch, `subject_oid` the OID of the BLAST database (for current volume), and `hits` the hash values read
    /// from disk.
    pub fn get_min_hits(&self, oid: i32, subject_oid: &mut i32, hits: &mut Vec<u32>) {
        let width = self.get_data_width();
        let num_hashes = self.get_num_hashes() as usize;

        if hits.len() < num_hashes {
            hits.resize(num_hashes, 0);
        }

        unsafe {
            if width == 4 {
                let array = self.x_get_min_hits32(oid, subject_oid);
                for index in 0..num_hashes {
                    hits[index] = *array.add(index);
                }
            } else if width == 2 {
                let array = self.x_get_min_hits16(oid, subject_oid);
                for index in 0..num_hashes {
                    hits[index] = *array.add(index) as u32;
                }
            } else if width == 1 {
                let array = self.x_get_min_hits8(oid, subject_oid);
                for index in 0..num_hashes {
                    hits[index] = *array.add(index) as u32;
                }
            }
        }
    }

    /// Random numbers come after the LSH matches.
    pub fn get_random_numbers(&self) -> *const u32 {
        let mut extra_offset = 0;
        if self.get_version() > 1 {
            extra_offset = 2;
        }
        unsafe { (self.m_MmappedIndex.get_ptr() as *const u32).add(KMER_RANDOM_NUM_OFFSET / 4 + extra_offset) }
    }

    /// Overrepresented KMERs
    pub fn get_bad_mers(&self, bad_mers: &mut Vec<i32>) {
        // Only supported for version 3 or higher.
        if self.get_version() < 3 {
            return;
        }

        let extra_offset = 2;
        unsafe {
            let array = (self.m_MmappedIndex.get_ptr() as *const u32).add(KMER_RANDOM_NUM_OFFSET / 4 + extra_offset);
            let num = *array as i32;
            for i in 1..=num {
                bad_mers.push(*array.add(i as usize) as i32);
            }
        }
    }

    /// LSH points for Buhler approach.
    pub fn get_k_values(&self) -> *const u8 {
        let mut extra_offset = 0;
        if self.get_version() > 1 {
            extra_offset = 8;
        }
        unsafe { self.m_MmappedIndex.get_ptr().add(KMER_RANDOM_NUM_OFFSET + 2 * 4 * self.get_num_hashes() as usize + extra_offset) }
    }

    pub fn get_lsh_array(&self) -> *const u64 {
        unsafe { (self.m_MmappedIndex.get_ptr() as *const u64).add(self.get_lsh_start() as usize / 8) }
    }

    pub fn get_hits(&self, offset: u64) -> *const i32 {
        unsafe { (self.m_MmappedIndex.get_ptr() as *const i32).add(offset as usize / 4) }
    }

    /// `GetMinHits(oid)`, for a width of 4
    pub fn get_min_hits_ptr(&self, oid: i32) -> *const u32 {
        unsafe { self.m_MinHitsData.add(4 * (self.get_num_hashes() as usize + 1) * oid as usize) as *const u32 }
    }

    /// Returns the number of hash arrays.
    pub fn get_num_signatures(&self) -> i32 {
        (self.m_DataFileSize / (self.get_data_width() * self.get_num_hashes() + 4) as i64) as i32
    }

    #[inline]
    unsafe fn x_get_min_hits32(&self, oid: i32, subject_oid: &mut i32) -> *const u32 {
        unsafe {
            let num_hashes = self.get_num_hashes();
            let array = self.m_MinHitsData.add((self.get_data_width() * num_hashes + 4) as usize * oid as usize) as *const u32;
            *subject_oid = *array.add(num_hashes as usize) as i32;
            array
        }
    }

    #[inline]
    unsafe fn x_get_min_hits16(&self, oid: i32, subject_oid: &mut i32) -> *const u16 {
        unsafe {
            let num_hashes = self.get_num_hashes();
            let array = self.m_MinHitsData.add((self.get_data_width() * num_hashes + 4) as usize * oid as usize) as *const u16;
            *subject_oid = (array.add(num_hashes as usize) as *const u32).read_unaligned() as i32;
            array
        }
    }

    #[inline]
    unsafe fn x_get_min_hits8(&self, oid: i32, subject_oid: &mut i32) -> *const u8 {
        unsafe {
            let num_hashes = self.get_num_hashes();
            let array = self.m_MinHitsData.add((self.get_data_width() * num_hashes + 4) as usize * oid as usize);
            *subject_oid = (array.add(num_hashes as usize) as *const u32).read_unaligned() as i32;
            array
        }
    }
}
