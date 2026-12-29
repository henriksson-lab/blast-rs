//! objtools/blast/seqdb_writer/writedb: writes BLAST databases, their alias files and lists of ids.
//!
//! What can't be written to an alias file isn't noticed, as in the original.
use super::writedb_convert::*;
use super::writedb_error::CWriteDBException;
use super::writedb_impl::CWriteDB_Impl;
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::*;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiOfstream;
use crate::corelib::ncbitime::{CTime, kDefaultFormatTime};
use crate::corelib::string;
use crate::objects::*;
use crate::objmgr::scope::CBioseq_Handle;
use crate::objmgr::seq_vector::CSeqVector;
use crate::objtools::blast::seqdb_reader::r#impl::seqdbgeneral::CSeqDB_Path;
use crate::objtools::blast::seqdb_reader::seqdb::{self, CSeqDB};
use crate::objtools::blast::seqdb_reader::seqdbblob::CBlastDbBlob;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use crate::util::range::TSeqRange;
use crate::{NCBI_THROW, STR};
use std::sync::Arc;

/// Masked ranges of one sequence, for each algorithm
#[derive(Clone, Default)]
pub struct CMaskedRangesVector(pub Vec<SBlastDbMaskData>);

impl CMaskedRangesVector {
    /// Returns true if none of the elements has offsets.
    pub fn empty(&self) -> bool {
        self.0.iter().all(|itr| itr.empty())
    }
}

/// Sequence types.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ESeqType {
    eProtein = 0,
    eNucleotide = 1,
}

/// Whether and what kind of indices to build.
pub type TIndexType = i32;

/// User interface class for blast databases.
pub struct CWriteDB {
    m_Impl: CWriteDB_Impl,
}

impl CWriteDB {
    /// Build a database without any indices.
    pub const eNoIndex: TIndexType = 0;
    /// Use only simple accessions in the string index.
    pub const eSparseIndex: TIndexType = 0x1;
    /// Use several forms of each Seq-id in the string index.
    pub const eFullIndex: TIndexType = 0x2;
    /// OR this in to add an index for trace IDs.
    pub const eAddTrace: TIndexType = 0x4;
    pub const eFullWithTrace: TIndexType = Self::eFullIndex | Self::eAddTrace;
    /// Like eFullIndex but also build a numeric Trace ID index.
    pub const eDefault: TIndexType = Self::eFullIndex | Self::eAddTrace;
    /// Add an index from sequence hash to OID.
    pub const eAddHash: TIndexType = 0x100;

    /// Starts construction of a blast database. As in the original the last argument isn't used.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        dbname: &string,
        seqtype: ESeqType,
        title: &string,
        itype: TIndexType,
        parse_ids: bool,
        long_ids: bool,
        use_gi_mask: bool,
        dbver: EBlastDbVersion,
        limit_defline: bool,
        oid_masks: u64,
        _scan_bioseq_4_cfastareader_usrobj: bool,
    ) -> Result<Self, CException> {
        Ok(CWriteDB { m_Impl: CWriteDB_Impl::new(dbname, seqtype == ESeqType::eProtein, title, itype, parse_ids, long_ids, use_gi_mask, dbver, limit_defline, oid_masks, false)? })
    }

    /// Add a sequence as a CBioseq.
    pub fn add_sequence(&mut self, bs: &Arc<CBioseq>) -> Result<(), CException> {
        self.m_Impl.add_sequence(bs)
    }

    /// Add a sequence as a CBioseq_Handle.
    pub fn add_sequence_handle(&mut self, bsh: &CBioseq_Handle) -> Result<(), CException> {
        self.m_Impl.add_sequence_handle(bsh)
    }

    /// Add a sequence as a CBioseq, with a CSeqVector for its data.
    pub fn add_sequence_vector(&mut self, bs: &Arc<CBioseq>, sv: CSeqVector) -> Result<(), CException> {
        self.m_Impl.add_sequence_vector(bs, sv)
    }

    /// Add a sequence as raw sequence and ambiguity data.
    pub fn add_sequence_raw(&mut self, sequence: &[u8], ambig: &[u8]) -> Result<(), CException> {
        self.m_Impl.add_sequence_raw(sequence, ambig)
    }

    /// Set the deflines to be used for the current sequence.
    pub fn set_deflines(&mut self, deflines: CBlast_def_line_set) {
        self.m_Impl.set_deflines(deflines);
    }

    /// Set the PIG to be used for the current sequence.
    pub fn set_pig(&mut self, pig: i32) {
        self.m_Impl.set_pig(pig);
    }

    /// Close the Database.
    pub fn close(&mut self) -> Result<(), CException> {
        self.m_Impl.close()
    }

    /// Set maximum size for output files.
    pub fn set_max_file_size(&mut self, sz: u64) {
        self.m_Impl.set_max_file_size(sz);
    }

    /// Set maximum letters for output volumes.
    pub fn set_max_volume_letters(&mut self, sz: u64) {
        self.m_Impl.set_max_volume_letters(sz);
    }

    /// Extract Deflines From Bioseq.
    pub fn extract_bioseq_deflines(bs: &CBioseq, parse_ids: bool, long_ids: bool, scan_bioseq_4_cfastareader_usrobj: bool) -> Result<CBlast_def_line_set, CException> {
        CWriteDB_Impl::extract_bioseq_deflines(bs, parse_ids, long_ids, scan_bioseq_4_cfastareader_usrobj)
    }

    /// Set letters that should not be used in sequences.
    pub fn set_masked_letters(&mut self, masked: &string) -> Result<(), CException> {
        self.m_Impl.set_masked_letters(masked)
    }

    /// List Volumes
    pub fn list_volumes(&self, vols: &mut Vec<string>) {
        self.m_Impl.list_volumes(vols);
    }

    /// List Filenames
    pub fn list_files(&self, files: &mut Vec<string>) -> Result<(), CException> {
        self.m_Impl.list_files(files)
    }

    /// Register a type of filtering data found in this database.
    pub fn register_mask_algorithm(&mut self, program: EBlast_filter_program, options: &string, name: &string) -> Result<i32, CException> {
        self.m_Impl.register_mask_algorithm(program, options, name)
    }

    /// Register a type of filtering data by name.
    pub fn register_mask_algorithm_id(&mut self, id: &string, description: &string, options: &string) -> Result<i32, CException> {
        self.m_Impl.register_mask_algorithm_id(id, description, options)
    }

    /// Set filtering data for a sequence.
    pub fn set_mask_data(&mut self, ranges: &CMaskedRangesVector, gis: &[TGi]) -> Result<(), CException> {
        self.m_Impl.set_mask_data(ranges, gis)
    }

    /// Find an existing column.
    pub fn find_column(&self, title: &string) -> i32 {
        self.m_Impl.find_column(title)
    }

    /// Set up a user-defined CWriteDB column.
    pub fn create_user_column(&mut self, title: &string) -> Result<i32, CException> {
        self.m_Impl.create_column(title, false)
    }

    /// Add meta data to a column.
    pub fn add_column_meta_data(&mut self, col_id: i32, key: &string, value: &string) -> Result<(), CException> {
        self.m_Impl.add_column_meta_data(col_id, key, value)
    }

    /// Add blob data to a column.
    pub fn set_blob_data(&mut self, col_id: i32) -> Result<&mut CBlastDbBlob, CException> {
        self.m_Impl.set_blob_data(col_id)
    }
}

/// `CBinaryListBuilder::EIdType`
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EIdType {
    eGi,
    eTi,
}

/// Binary list builder: writes binary lists of GIs or trace ids.
pub struct CBinaryListBuilder {
    m_Ids: Vec<i64>,
    m_IdType: EIdType,
}

impl CBinaryListBuilder {
    pub fn new(id_type: EIdType) -> Self {
        CBinaryListBuilder { m_Ids: Vec::new(), m_IdType: id_type }
    }

    /// Write the list to a file.
    pub fn write_file(&mut self, fname: &string) {
        let mut outp = CNcbiOfstream::new(fname);
        self.write(&mut outp);
        outp.close();
    }

    /// Write the list to a stream. The original also has an error for other types of ids.
    pub fn write(&mut self, outp: &mut impl IOutput) {
        // Header, 4 or 8 byte values
        let eight = self.m_Ids.iter().any(|id| (id >> 32) != 0);

        let magic = match self.m_IdType {
            EIdType::eGi => {
                if eight {
                    -2
                } else {
                    -1
                }
            }
            EIdType::eTi => {
                if eight {
                    -4
                } else {
                    -3
                }
            }
        };

        s_write_int4(outp, magic);
        s_write_int4(outp, self.m_Ids.len() as i32);

        self.m_Ids.sort_unstable();

        for iter in &self.m_Ids {
            if eight {
                s_write_int8_be(outp, *iter as u64);
            } else {
                s_write_int4(outp, *iter as i32);
            }
        }
    }

    /// Add an identifier to the list.
    pub fn append_id(&mut self, id: i64) {
        self.m_Ids.push(id);
    }

    /// Add several.
    pub fn append_id_list(&mut self, ids: impl IntoIterator<Item = i64>) {
        self.m_Ids.extend(ids);
    }

    /// Returns the number of IDs added.
    pub fn size(&self) -> usize {
        self.m_Ids.len()
    }
}

/// Type of the filter file of an alias file
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EAliasFileFilterType {
    eNoAliasFilterType,
    eGiList,
    eTiList,
    eSeqIdList,
    eTaxIdList,
}
use EAliasFileFilterType::*;

fn s_reader_type(is_protein: bool) -> seqdb::ESeqType {
    if is_protein { seqdb::ESeqType::eProtein } else { seqdb::ESeqType::eNucleotide }
}

fn s_does_blast_db_exist(dbname: &string, is_protein: bool) -> Result<bool, CException> {
    let path = unsafe { seq_db_resolve_db_path_no_extension(dbname, if is_protein { b'p' } else { b'n' })? };
    if path.is_empty() {
        NCBI_THROW!(CSeqDBException, eFileErr, STR!("Failed to find ", if is_protein { "protein " } else { "nucleotide " }, dbname, " BLAST database"));
    }
    Ok(true)
}

/// Computes the number of sequences and the database length; false if the database can't be opened.
fn s_compute_num_sequences_and_db_length(dbname: &string, is_prot: bool, dbsize: &mut u64, num_seqs_found: &mut i32) -> bool {
    *dbsize = 0;
    *num_seqs_found = 0;

    let mut compute = || {
        let dbhandle = CSeqDB::new(dbname, s_reader_type(is_prot), None, None)?;
        dbhandle.get_totals(seqdb::ESummaryType::eFilteredAll, Some(num_seqs_found), Some(dbsize), false)
    };
    let r: Result<(), CException> = compute();
    r.is_ok()
}

fn s_type_name(is_protein: bool) -> &'static str {
    if is_protein { "protein " } else { "nucleotide " }
}

/// Auxiliary function to print the log file when an alias file is created. The original has a form with the name and size
/// of a GI file that isn't used.
fn s_print_alias_file_creation_log(dbname: &string, is_protein: bool, num_seqs_found: i32) {
    log_post(eDiag_Error, &STR!("Created ", s_type_name(is_protein), "BLAST (alias) database ", dbname, " with ", num_seqs_found.to_string(), " sequences"));
}

/// `CWriteDB_CreateAliasFile` with one string of database names
pub fn write_db_create_alias_file_names(file_name: &string, db_name: &string, seq_type: ESeqType, gi_file_name: &string, title: &string, alias_type: EAliasFileFilterType) -> Result<(), CException> {
    let mut db = Vec::new();
    NStr::split(db_name, b" ", &mut db, 0)?;
    write_db_create_alias_file(file_name, &db, seq_type, gi_file_name, title, alias_type)
}

fn s_alias_file_filter_type_to_string(e: EAliasFileFilterType) -> &'static str {
    match e {
        eGiList => "GILIST",
        eTiList => "TILIST",
        eSeqIdList => "SEQIDLIST",
        eTaxIdList => "TAXIDLIST",
        eNoAliasFilterType => "",
    }
}

fn s_alias_file_name(file_name: &string, is_prot: bool) -> string {
    STR!(file_name, if is_prot { ".pal" } else { ".nal" })
}

fn s_alias_file_header() -> Result<string, CException> {
    Ok(STR!("#\n# Alias file created ", CTime::current().as_string(kDefaultFormatTime)?, "\n#\n"))
}

/// `ofstream out(fname, ios::out|ios::app)`
fn s_append_to_file(fname: &string, text: &[u8]) {
    use std::io::Write;
    use std::os::unix::ffi::OsStrExt;
    if let Ok(mut out) = std::fs::OpenOptions::new().append(true).create(true).open(std::ffi::OsStr::from_bytes(fname)) {
        let _ = out.write_all(text);
    }
}

fn s_create_alias_file_priv(file_name: &string, databases: &[string], seq_type: ESeqType, gi_file_name: &string, title: &string, alias_type: EAliasFileFilterType, oid_range: Option<&TSeqRange>) -> Result<(), CException> {
    let is_prot = seq_type == ESeqType::eProtein;
    let mut dbsize = 0;
    let mut num_seqs = 0;

    let fname = s_alias_file_name(file_name, is_prot);
    let mut out = CNcbiOfstream::new(&fname);
    out.write(&s_alias_file_header()?);

    if !title.is_empty() {
        out.write(&STR!("TITLE ", title, "\n"));
    }
    out.write(b"DBLIST ");
    for iter in databases {
        out.write(&STR!("\"", iter, "\" "));
    }
    out.write(b"\n");
    if !gi_file_name.is_empty() {
        debug_assert!(alias_type != eNoAliasFilterType);
        out.write(&STR!(s_alias_file_filter_type_to_string(alias_type), " ", gi_file_name, "\n"));
    } else if let Some(oid_range) = oid_range {
        out.write(format!("FIRST_OID {}\nLAST_OID {}\n", oid_range.get_from(), oid_range.get_to_open()).as_bytes());
    }
    out.close();

    if !s_compute_num_sequences_and_db_length(file_name, is_prot, &mut dbsize, &mut num_seqs) {
        CFile::new(&fname).remove();
        NCBI_THROW!(CSeqDBException, eArgErr, "BLASTDB alias file creation failed.  Some referenced files may be missing");
    }

    if num_seqs == 0 {
        CFile::new(&fname).remove();
        NCBI_THROW!(CSeqDBException, eArgErr, format!("No seqs in {} were found in BLAST database", s_alias_file_filter_type_to_string(alias_type)));
    }

    s_append_to_file(&fname, format!("NSEQ {num_seqs}\nLENGTH {dbsize}\n").as_bytes());
    s_print_alias_file_creation_log(file_name, is_prot, num_seqs);
    Ok(())
}

pub fn s_get_num_of_digits(mut n: i32) -> i32 {
    let mut num_digits = 0;
    while n != 0 {
        n /= 10;
        num_digits += 1;
    }
    if num_digits > 2 { num_digits } else { 2 }
}

/// `CWriteDB_CreateAliasFile` for a number of volumes. As in the original, the list of volumes begins with
/// as many empty names as there are volumes.
pub fn write_db_create_alias_file_volumes(file_name: &string, num_volumes: u32, seq_type: ESeqType, title: &string) -> Result<(), CException> {
    let is_prot = seq_type == ESeqType::eProtein;
    let mut concatenated_blastdb_name = string::new();
    let mut volume_names = vec![string::new(); num_volumes as usize];
    let num_digits = s_get_num_of_digits(num_volumes as i32) as usize;

    for i in 0..num_volumes {
        let vol_name = STR!(file_name, format!(".{i:0num_digits$}"));
        s_does_blast_db_exist(&vol_name, is_prot)?;
        concatenated_blastdb_name.extend_from_slice(&vol_name);
        concatenated_blastdb_name.push(b' ');
        volume_names.push(vol_name);
    }

    let mut dbsize = 0;
    let mut num_seqs = 0;
    s_compute_num_sequences_and_db_length(&concatenated_blastdb_name, is_prot, &mut dbsize, &mut num_seqs);

    let mut out = CNcbiOfstream::new(&s_alias_file_name(file_name, is_prot));
    out.write(&s_alias_file_header()?);

    if !title.is_empty() {
        out.write(&STR!("TITLE ", title, "\n"));
    }
    out.write(b"DBLIST ");
    for itr in &volume_names {
        out.write(&STR!(CDirEntry::get_name(itr), " "));
    }
    out.write(format!("\nNSEQ {num_seqs}\nLENGTH {dbsize}\n").as_bytes());
    out.close();
    s_print_alias_file_creation_log(&concatenated_blastdb_name, is_prot, num_seqs);
    Ok(())
}

/// `CWriteDB_CreateAliasFile` for databases with a file of ids
pub fn write_db_create_alias_file(file_name: &string, databases: &[string], seq_type: ESeqType, gi_file_name: &string, title: &string, alias_type: EAliasFileFilterType) -> Result<(), CException> {
    s_create_alias_file_priv(file_name, databases, seq_type, gi_file_name, title, alias_type, None)
}

/// `CWriteDB_CreateAliasFile` for databases with a range of OIDs
pub fn write_db_create_alias_file_oid_range(file_name: &string, db_names: &[string], seq_type: ESeqType, oid_range: &TSeqRange, title: &string) -> Result<(), CException> {
    s_create_alias_file_priv(file_name, db_names, seq_type, &string::new(), title, eNoAliasFilterType, Some(oid_range))
}

/// `CWriteDB_ConsolidateAliasFiles` for the given files: writes a group alias file to the working directory.
pub fn write_db_consolidate_alias_files_list(alias_files: &[string], delete_source_alias_files: bool) -> Result<(), CException> {
    use std::os::unix::ffi::OsStrExt;

    if alias_files.is_empty() {
        NCBI_THROW!(CWriteDBException, eArgErr, "No alias files available to create group alias file.");
    }

    let mut out = CNcbiOfstream::new(&kSeqDBGroupAliasFileName.to_vec());
    out.write(&STR!("# Alias file index for ", CDir::get_cwd(), "\n"));
    out.write(&STR!(
        "# Generated on ",
        CTime::current().as_string(kDefaultFormatTime)?,
        " by void ncbi::CWriteDB_ConsolidateAliasFiles(const list<string> &, bool)\n#\n"
    ));

    for itr in alias_files {
        let Ok(r#in) = std::fs::read(std::ffi::OsStr::from_bytes(itr)) else {
            log_post(eDiag_Warning, &STR!(itr, " does not exist, omitting from group alias file"));
            continue;
        };
        out.write(&STR!("ALIAS_FILE ", CDirEntry::get_name(itr), "\n"));
        for line in r#in.split(|c| *c == b'\n') {
            let line = NStr::truncate_spaces(line);
            if line.is_empty() || line[0] == b'#' {
                continue;
            }
            out.write(&STR!(line, "\n"));
        }
        out.write(b"\n");
    }
    out.close();

    if delete_source_alias_files {
        for itr in alias_files {
            CFile::new(itr).remove();
        }
    }
    Ok(())
}

/// `CWriteDB_ConsolidateAliasFiles` for all alias files in the working directory
pub fn write_db_consolidate_alias_files(delete_source_alias_files: bool) -> Result<(), CException> {
    let mut alias_files = Vec::new();
    find_files(&b"*.nal".to_vec(), &mut alias_files, fFF_File)?;
    find_files(&b"*.pal".to_vec(), &mut alias_files, fFF_File)?;
    write_db_consolidate_alias_files_list(&alias_files, delete_source_alias_files)
}

/// `CWriteDB_CreateOidMaskDB`: write alias files for a database without the sequences that its OID mask files exclude.
pub fn write_db_create_oid_mask_db(input_db: &string, output_db: &string, seq_type: ESeqType, oid_mask_type: i32, title: &string) -> Result<(), CException> {
    let is_protein = seq_type == ESeqType::eProtein;
    let t = s_reader_type(is_protein);

    let Ok(seqdb) = CSeqDB::new(input_db, t, None, None) else {
        NCBI_THROW!(CSeqDBException, eArgErr, "Invalid input db");
    };
    let mut vols = Vec::new();
    seqdb.find_volume_paths(&mut vols, true);
    if vols.is_empty() {
        NCBI_THROW!(CSeqDBException, eArgErr, STR!("no vol found for ", input_db));
    }
    drop(seqdb);

    let out_ext = if is_protein { ".pal" } else { ".nal" };
    let num_digits = s_get_num_of_digits(vols.len() as i32) as usize;

    let mut ofs = CNcbiOfstream::new(&STR!(output_db, out_ext));
    ofs.write(&STR!("TITLE ", title, "\n"));
    ofs.flush();
    for (i, vol) in vols.iter().enumerate() {
        let v_path = CSeqDB_Path::new(vol);
        let mut v_basename = string::new();
        unsafe { v_path.find_base_name().get_string(&mut v_basename) };

        let mut oid_list = string::new();
        if oid_mask_type & fExcludeModel != 0 {
            let ex_model_ext = STR!(".", seq_db_get_oid_mask_file_ext(is_protein, fExcludeModel)?);
            let f = CFile::new(&STR!(vol, ex_model_ext));
            if !f.exists() {
                NCBI_THROW!(CSeqDBException, eArgErr, STR!("Exclude oid mask file not found for ", vol));
            }
            oid_list = f.get_name();
        }
        let text = STR!("DBLIST ", v_basename, "\nOIDLIST ", oid_list, "\nOID_MASK_TYPE ", oid_mask_type.to_string(), "\n");
        if vols.len() > 1 {
            let mut ovs = CNcbiOfstream::new(&STR!(output_db, format!(".{i:0num_digits$}{out_ext}")));
            ovs.write(&text);
            ovs.close();
        } else {
            ofs.write(&text);
        }
    }

    if vols.len() > 1 {
        ofs.write(b"DBLIST");
        for i in 0..vols.len() {
            ofs.write(&STR!(" ", output_db, format!(".{i:0num_digits$}")));
        }
        ofs.write(b"\n");
    }
    ofs.flush();

    let new_db = CSeqDB::new(output_db, t, None, None)?;
    let num_seqs = new_db.get_num_seqs();
    let total_length = new_db.get_total_length();
    ofs.write(format!("NSEQ {num_seqs}\nLENGTH {total_length}\n").as_bytes());
    ofs.close();
    Ok(())
}
