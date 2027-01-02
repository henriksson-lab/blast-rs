//! algo/blast/proteinkmer/mhfile: reads the files of a KMER index, `.pki` and `.pkd`.
//!
//! The positions given and those in the files are checked, which the original doesn't do: BLAST-B081.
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
#[derive(Clone)]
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
    // and one more integer, for use in future
}

impl MinHashIndexHeader {
    /// That at the start of a file; None if the file is shorter
    fn read(file: &[u8]) -> Option<Self> {
        let int = |n: usize| s_u32_at(file, 4 * n).map(|x| x as i32);
        let header = MinHashIndexHeader {
            version: int(0)?,
            num_seqs: int(1)?,
            num_hashes: int(2)?,
            do_seg: int(3)?,
            kmer_num: int(4)?,
            rows_per_band: int(5)?,
            data_width: int(6)?,
            alphabet: int(7)?,
            lsh_start: int(8)?,
            lsh_size: int(9)?,
            lsh_match_end: s_u64_at(file, 40)?,
            chunk_size: int(12)?,
        };
        int(13)?;
        Some(header)
    }
}

/// The number at a position in bytes, in the order of bytes of this computer, as the files are written
#[inline]
fn s_u32_at(file: &[u8], pos: usize) -> Option<u32> {
    Some(u32::from_ne_bytes(*file.get(pos..)?.first_chunk()?))
}

#[inline]
fn s_u64_at(file: &[u8], pos: usize) -> Option<u64> {
    Some(u64::from_ne_bytes(*file.get(pos..)?.first_chunk()?))
}

/// Access data in Minhash files
pub struct CMinHashFile {
    /// memory mapped index file.
    m_MmappedIndex: CMemoryFile,
    /// memory mapped data file.
    m_MmappedData: CMemoryFile,
    /// What is at the start of the index file
    m_Data: MinHashIndexHeader,
    /// Name of the index file.
    m_IndexName: string,
}

impl CMinHashFile {
    /// parameterized constructor
    pub fn new(indexname: &string) -> Result<Self, CException> {
        if indexname.is_empty() {
            NCBI_THROW!(CMinHashException, eArgErr, "Indexname empty");
        }

        let m_MmappedIndex = CMemoryFile::new(&STR!(indexname, ".pki"))?;
        let m_MmappedData = CMemoryFile::new(&STR!(indexname, ".pkd"))?;
        for (file, name) in [(&m_MmappedIndex, ".pki"), (&m_MmappedData, ".pkd")] {
            if file.get_data().is_empty() {
                let errmsg = STR!(indexname, name, " has zero length");
                NCBI_THROW!(CMinHashException, eFileEmpty = "eFileErr", errmsg);
            }
        }
        let Some(m_Data) = MinHashIndexHeader::read(m_MmappedIndex.get_data()) else {
            return Err(s_incomplete(indexname));
        };
        Ok(CMinHashFile { m_MmappedIndex, m_MmappedData, m_Data, m_IndexName: indexname.clone() })
    }

    fn data(&self) -> &MinHashIndexHeader {
        &self.m_Data
    }

    /// The error for a position that the files don't have, or a number in them that can't be
    pub fn incomplete(&self) -> CException {
        s_incomplete(&self.m_IndexName)
    }

    /// `get_num_hashes()` as a length
    fn num_hashes(&self) -> Option<usize> {
        usize::try_from(self.get_num_hashes()).ok()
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
    /// from disk. None if the file doesn't have it.
    pub fn get_min_hits(&self, oid: i32, subject_oid: &mut i32, hits: &mut Vec<u32>) -> Option<()> {
        let width = self.get_data_width();
        let num_hashes = self.num_hashes()?;

        if !matches!(width, 1 | 2 | 4) {
            return None;
        }
        let size = width as usize * num_hashes;
        let pos = (size + 4).checked_mul(usize::try_from(oid).ok()?)?;
        let array = self.m_MmappedData.get_data().get(pos..)?.get(..size + 4)?;
        *subject_oid = s_u32_at(array, size)? as i32;
        let array = &array[..size];

        if hits.len() < num_hashes {
            hits.resize(num_hashes, 0);
        }
        let hits = &mut hits[..num_hashes];
        if width == 4 {
            for (hit, value) in hits.iter_mut().zip(array.as_chunks().0) {
                *hit = u32::from_ne_bytes(*value);
            }
        } else if width == 2 {
            for (hit, value) in hits.iter_mut().zip(array.as_chunks().0) {
                *hit = u16::from_ne_bytes(*value) as u32;
            }
        } else {
            for (hit, value) in hits.iter_mut().zip(array) {
                *hit = *value as u32;
            }
        }
        Some(())
    }

    /// The first `num` random numbers, which come after the header. None if the file doesn't have them.
    pub fn get_random_numbers(&self, num: usize) -> Option<Vec<u32>> {
        let mut extra_offset = 0;
        if self.get_version() > 1 {
            extra_offset = 8;
        }
        let bytes = self.m_MmappedIndex.get_data().get(KMER_RANDOM_NUM_OFFSET + extra_offset..)?.get(..num.checked_mul(4)?)?;
        Some(bytes.as_chunks().0.iter().map(|x| u32::from_ne_bytes(*x)).collect())
    }

    /// Overrepresented KMERs. None if the file doesn't have them.
    pub fn get_bad_mers(&self, bad_mers: &mut Vec<i32>) -> Option<()> {
        // Only supported for version 3 or higher.
        if self.get_version() < 3 {
            return Some(());
        }

        let num = self.get_random_numbers(1)?[0] as i32;
        let array = self.get_random_numbers(num.max(0) as usize + 1)?;
        bad_mers.extend(array[1..].iter().map(|x| *x as i32));
        Some(())
    }

    /// LSH points for Buhler approach, `num` of them. None if the file doesn't have them.
    pub fn get_k_values(&self, num: usize) -> Option<&[u8]> {
        let mut extra_offset = 0;
        if self.get_version() > 1 {
            extra_offset = 8;
        }
        self.m_MmappedIndex.get_data().get(KMER_RANDOM_NUM_OFFSET + 2 * 4 * self.num_hashes()? + extra_offset..)?.get(..num)
    }

    /// An element of the LSH array. None if the file doesn't have it.
    #[inline]
    pub fn get_lsh(&self, index: usize) -> Option<u64> {
        s_u64_at(self.m_MmappedIndex.get_data(), (usize::try_from(self.get_lsh_start()).ok()? / 8).checked_add(index)?.checked_mul(8)?)
    }

    /// The numbers of sequences between two positions of the index file. None if the file doesn't have them.
    pub fn get_hits(&self, start: u64, end: u64) -> Option<impl Iterator<Item = u32>> {
        let start = usize::try_from(start).ok()?;
        let num = usize::try_from(end).ok()?.checked_sub(start)? / 4;
        let bytes = self.m_MmappedIndex.get_data().get(start / 4 * 4..)?.get(..4 * num)?;
        Some(bytes.as_chunks().0.iter().map(|x| u32::from_ne_bytes(*x)))
    }

    /// Returns the number of hash arrays.
    pub fn get_num_signatures(&self) -> i32 {
        let size = self.get_data_width() as i64 * self.get_num_hashes() as i64 + 4;
        if size <= 0 { 0 } else { (self.m_MmappedData.get_data().len() as i64 / size) as i32 }
    }
}

fn s_incomplete(indexname: &string) -> CException {
    CException::new(file!(), line!(), "CMinHashException", CMinHashException::eFileEmpty, STR!("KMER index ", indexname, " is incomplete or damaged")).code_string("eFileErr")
}
