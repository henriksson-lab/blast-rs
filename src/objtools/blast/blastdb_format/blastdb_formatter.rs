//! objtools/blast/blastdb_format/blastdb_formatter: prints information about BLAST databases, as `blastdbcmd -list_outfmt`.
use super::invalid_data_exception::CInvalidDataException;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objtools::blast::seqdb_reader::seqdb::{CSeqDB, SSeqDBInitInfo};
use crate::objtools::blast::seqdb_reader::seqdbcommon::eBDB_Version5;
use crate::{NCBI_THROW, STR};

/// Customizable BLAST database formatter interface
pub struct CBlastDbFormatter {
    /// The output format specification
    m_FmtSpec: string,
    /// Vector of offsets where the replacements will take place
    m_ReplOffsets: Vec<usize>,
    /// Vector of replacement types
    m_ReplacementTypes: Vec<u8>,
}

/// Proxy class for retrieving meta data from a BLAST DB
struct CBlastDbMetadata<'a> {
    /// Information needed to initialize the BLAST DB handle
    m_DbInitInfo: &'a SSeqDBInitInfo,
    /// The actual BLAST DB handle, lazily initialized
    m_BlastDb: Option<CSeqDB>,
}

impl<'a> CBlastDbMetadata<'a> {
    fn new(db_init_info: &'a SSeqDBInitInfo) -> Self {
        CBlastDbMetadata { m_DbInitInfo: db_init_info, m_BlastDb: None }
    }
    fn get_file_name(&self) -> string {
        NStr::replace(&self.m_DbInitInfo.m_BlastDbName, b"\"", b"")
    }
    fn get_molecule_type(&self) -> string {
        CSeqDB::e_seq_type2_string(self.m_DbInitInfo.m_MoleculeType).into()
    }
    fn get_title(&mut self) -> Result<string, CException> {
        self.x_init_blast_db()?.get_title()
    }
    fn get_date(&mut self) -> Result<string, CException> {
        self.x_init_blast_db()?.get_date()
    }
    fn get_number_of_sequences(&mut self) -> Result<string, CException> {
        Ok(self.x_init_blast_db()?.get_num_seqs().to_string().into())
    }
    fn get_db_length(&mut self) -> Result<string, CException> {
        Ok(self.x_init_blast_db()?.get_total_length().to_string().into())
    }
    fn get_disk_usage(&mut self) -> Result<string, CException> {
        Ok((self.x_init_blast_db()?.get_disk_usage()? as u64).to_string().into())
    }
    fn get_version(&mut self) -> Result<string, CException> {
        let db_version = if self.x_init_blast_db()?.get_blast_db_version() == eBDB_Version5 { 5 } else { 4 };
        Ok(db_version.to_string().into())
    }

    /// Initialize the BLAST DB handle
    fn x_init_blast_db(&mut self) -> Result<&CSeqDB, CException> {
        if self.m_BlastDb.is_none() {
            self.m_BlastDb = Some(self.m_DbInitInfo.init_seq_db()?);
        }
        Ok(self.m_BlastDb.as_ref().unwrap())
    }
}

impl CBlastDbFormatter {
    pub fn new(fmt_spec: &[u8]) -> Result<Self, CException> {
        let mut r = CBlastDbFormatter { m_FmtSpec: fmt_spec.to_vec(), m_ReplOffsets: vec![], m_ReplacementTypes: vec![] };
        // Record where the offsets where the replacements must occur
        let mut i = 0;
        while i < r.m_FmtSpec.len() {
            let next = r.m_FmtSpec.get(i + 1).copied().unwrap_or(0);
            if r.m_FmtSpec[i] == b'%' && next == b'%' {
                // remove the escape character for '%'
                r.m_FmtSpec.remove(i);
                i += 2;
                continue;
            }

            if r.m_FmtSpec[i] == b'%' {
                r.m_ReplOffsets.push(i);
                r.m_ReplacementTypes.push(next);
            }
            i += 1;
        }

        if r.m_ReplOffsets.is_empty() || r.m_ReplacementTypes.len() != r.m_ReplOffsets.len() {
            NCBI_THROW!(CInvalidDataException, eInvalidInput, "Invalid format specification");
        }
        Ok(r)
    }

    /// Write out the requested data
    pub fn write(&self, db_init_info: &SSeqDBInitInfo) -> Result<string, CException> {
        let mut dbmeta = CBlastDbMetadata::new(db_init_info);
        let mut data2write = Vec::with_capacity(self.m_ReplacementTypes.len());
        for fmt in &self.m_ReplacementTypes {
            data2write.push(match fmt {
                // file name
                b'f' => dbmeta.get_file_name(),
                b't' => dbmeta.get_title()?,
                b'n' => dbmeta.get_number_of_sequences()?,
                b'l' => dbmeta.get_db_length()?,
                b'p' => dbmeta.get_molecule_type(),
                b'd' => dbmeta.get_date()?,
                b'U' => dbmeta.get_disk_usage()?,
                b'v' => dbmeta.get_version()?,
                _ => NCBI_THROW!(CInvalidDataException, eInvalidInput, STR!("Unrecognized format specification: '%", [*fmt], "'")),
            });
        }
        Ok(self.x_replacer(&data2write))
    }

    /// Replace format specifiers for the data contained in data2write
    fn x_replacer(&self, data2write: &[string]) -> string {
        let mut retval = string::new();
        let mut fmt_idx = 0;
        for (offset, data) in self.m_ReplOffsets.iter().zip(data2write) {
            retval.extend_from_slice(&self.m_FmtSpec[fmt_idx..*offset]);
            retval.extend_from_slice(data);
            fmt_idx = offset + 2;
        }
        if fmt_idx <= self.m_FmtSpec.len() {
            retval.extend_from_slice(&self.m_FmtSpec[fmt_idx..]);
        }
        retval
    }
}
