use super::sequence::named_fasta;
use super::{Error, ErrorKind, Molecule, Result, Sequence, collect_messages, text};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistr_utf8::EEncoding;
use ncbi_toolkit::corelib::ncbistre::{CIOException, CNcbiIstream, CNcbiOfstream, CNcbiOstream};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::CSeq_id;
use ncbi_toolkit::objects::blastdb::CBlast_def_line;
use ncbi_toolkit::objtools::blast::seqdb_reader::r#impl::seqdbatlas::CSeqDBAtlasHolder;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::objtools::align_format::tabular::{ESeqIdType, s_get_seq_id_list_string};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::{eBDB_Version5, seq_db_get_metadata_file_extension};
use ncbi_toolkit::objtools::blast::seqdb_writer::build_db::CBuildDatabase;
use ncbi_toolkit::objtools::blast::seqdb_writer::multisource_util::TLinkoutMap;
use ncbi_toolkit::objtools::blast::seqdb_writer::taxid_set::CTaxIdSet;
use ncbi_toolkit::objtools::blast::seqdb_writer::writedb::CWriteDB;
use ncbi_toolkit::serial::objostrjson::CObjectOStreamJson;
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::util::sequtil::sequtil::CSeqUtil;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::os::unix::ffi::OsStrExt;
use std::path::Path;
use std::sync::Arc;

/// A BLAST database, as made by `makeblastdb` or [`Database::builder`]. Clones share the open files.
#[derive(Clone)]
pub struct Database {
    pub(super) name: string,
    molecule: Molecule,
    db: Arc<CSeqDB>,
}

fn seq_type(molecule: Molecule) -> ESeqType {
    if molecule == Molecule::Protein { ESeqType::eProtein } else { ESeqType::eNucleotide }
}

/// Names with spaces stand for several databases unless they are quoted.
fn database_name(path: &Path) -> Result<string> {
    let name = path.as_os_str().as_bytes();
    if name.is_empty() || name.iter().any(|c| b"\"\n\r\0".contains(c)) {
        return Err(Error::new(ErrorKind::Database, format!("{path:?} can't be the name of a database")));
    }
    Ok(if name.contains(&b' ') { [b"\"", name, b"\""].concat() } else { name.to_vec() })
}

/// As the names of open files are written
fn absolute(path: &Path) -> string {
    let parent = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
    match (parent.canonicalize(), path.file_name()) {
        (Ok(parent), Some(name)) => parent.join(name).as_os_str().as_bytes().to_vec(),
        _ => path.as_os_str().as_bytes().to_vec(),
    }
}

/// Whether `file` is `name.ext`, or `name.00.ext` of a volume
fn is_file_of(file: &[u8], name: &[u8]) -> bool {
    let Some(end) = file.strip_prefix(name).and_then(|end| end.strip_prefix(b".")) else { return false };
    let mut parts = end.rsplitn(2, |&c| c == b'.').skip(1);
    parts.all(|volume| volume.iter().all(u8::is_ascii_digit))
}

/// Id, accession and description
pub(super) fn id_and_description(ids: &[CSeq_id], title: &[u8]) -> Result<(String, String, String), CException> {
    // Without an index of ids the database has numbers as ids, and what the user calls the id is part of the title.
    if ids.iter().all(|id| id.as_fasta_string().starts_with(b"gnl|BL_ORD_ID|")) {
        let title = text(title);
        let (id, description) = title.split_once(' ').unwrap_or((&title, ""));
        return Ok((id.to_string(), id.to_string(), description.to_string()));
    }
    let id = |id_type| s_get_seq_id_list_string(ids, id_type).map(|id| text(&id));
    Ok((id(ESeqIdType::eFullId)?, id(ESeqIdType::eAccVersion)?, text(title)))
}

impl Database {
    /// Opens a database by its path without the extension, like `-db` of the programs. A name without a directory is also looked for in the
    /// directories of the environment variable `BLASTDB`.
    pub fn open(path: impl AsRef<Path>, molecule: Molecule) -> Result<Self> {
        let name = database_name(path.as_ref())?;
        let open = || -> Result<_, CException> {
            let old = CSeqDBAtlasHolder::new(true)?.get().forget_changed_files();
            let db = CSeqDB::new(&name, seq_type(molecule), None, None)?;
            let mut volumes = Vec::new();
            db.find_volume_paths(&mut volumes, true);
            Ok((db, old.iter().any(|file| volumes.iter().any(|v| is_file_of(file, v)))))
        };
        let (db, is_old) = collect_messages(open).0.map_err(Error::database)?;
        if is_old {
            return Err(Error::new(ErrorKind::Database, format!("{:?} was replaced, but the one before is still open", path.as_ref())));
        }
        Ok(Database { db: Arc::new(db), name, molecule })
    }

    /// Makes a new database.
    ///
    /// ```no_run
    /// # use blast_rs::*;
    /// # let sequences = [Sequence::new("a", "MKV")];
    /// let db = Database::builder("proteins", Molecule::Protein).title("My proteins").build(&sequences)?;
    /// # Ok::<(), Error>(())
    /// ```
    pub fn builder(path: impl AsRef<Path>, molecule: Molecule) -> DatabaseBuilder {
        DatabaseBuilder { path: path.as_ref().to_path_buf(), molecule, title: None, taxid: None, index_ids: false }
    }

    pub fn molecule(&self) -> Molecule {
        self.molecule
    }

    pub fn title(&self) -> Result<String> {
        collect_messages(|| self.db.get_title()).0.map(|title| text(&title)).map_err(Error::database)
    }

    /// The number of sequences
    pub fn len(&self) -> usize {
        self.db.get_num_seqs().max(0) as usize
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The number of residues in all sequences
    pub fn total_length(&self) -> u64 {
        self.db.get_total_length()
    }

    /// All sequences, read one at a time
    pub fn sequences(&self) -> Sequences<'_> {
        Sequences { db: self, oid: 0 }
    }

    /// The sequence with an id, for example an accession with or without version. Only for databases with an index of the ids, made
    /// with [`index_ids`](DatabaseBuilder::index_ids) or `makeblastdb -parse_seqids`; else there is an error or `None`.
    pub fn get(&self, id: &str) -> Result<Option<Sequence>> {
        let (r, _) = collect_messages(|| -> Result<_, CException> {
            let mut oids = Vec::new();
            self.db.accession_to_oids(&id.as_bytes().to_vec(), &mut oids)?;
            oids.first().map(|&oid| self.sequence(oid, Some(id))).transpose()
        });
        r.map_err(Error::database)
    }

    /// `id`: which one to use of several that share the sequence
    fn sequence(&self, oid: i32, id: Option<&str>) -> Result<Sequence, CException> {
        let mut residues = string::new();
        // Iupacaa has no letter for a stop.
        let coding = if self.molecule == Molecule::Protein { CSeqUtil::e_Ncbieaa } else { CSeqUtil::e_Iupacna };
        self.db.get_sequence_as_string_coding(oid, coding, &mut residues, TSeqRange::default())?;
        let header = self.db.get_hdr(oid)?;
        let lines = header.as_ref().map_or(&[][..], |h| &h.0);
        let names = |line: &CBlast_def_line| id_and_description(&line.seqid, line.title.as_deref().unwrap_or_default());
        let mut all = lines.iter().map(names).collect::<Result<Vec<_>, _>>()?;
        let wanted = |(name, accession, _): &(String, String, String)| {
            id.is_some_and(|id| name == id || accession == id || accession.rsplit_once('.').is_some_and(|(a, _)| a == id))
        };
        let index = all.iter().position(wanted).unwrap_or(0);
        let (id, _, description) = if all.is_empty() { Default::default() } else { all.swap_remove(index) };
        Ok(Sequence { id, description, residues })
    }
}

impl std::fmt::Debug for Database {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Database").field("name", &text(&self.name)).field("molecule", &self.molecule).field("len", &self.len()).finish()
    }
}

/// Iterator of [`Database::sequences`]
pub struct Sequences<'a> {
    db: &'a Database,
    oid: i32,
}

impl Iterator for Sequences<'_> {
    type Item = Result<Sequence>;

    fn next(&mut self) -> Option<Self::Item> {
        let next = || -> Result<Option<Sequence>, CException> {
            if !self.db.db.check_or_find_oid(&mut self.oid)? {
                return Ok(None);
            }
            self.oid += 1;
            self.db.sequence(self.oid - 1, None).map(Some)
        };
        let r = collect_messages(next).0.map_err(Error::database);
        if r.is_err() {
            self.oid = i32::MAX;
        }
        r.transpose()
    }
}

/// Settings for a new database, see [`Database::builder`]
#[derive(Clone, Debug)]
pub struct DatabaseBuilder {
    path: std::path::PathBuf,
    molecule: Molecule,
    title: Option<String>,
    taxid: Option<u32>,
    index_ids: bool,
}

impl DatabaseBuilder {
    /// The default is the path.
    pub fn title(mut self, title: impl Into<String>) -> Self {
        self.title = Some(title.into());
        self
    }

    /// The taxonomic id of all sequences
    pub fn taxid(mut self, taxid: u32) -> Self {
        self.taxid = Some(taxid);
        self
    }

    /// Makes an index for [`Database::get`], like `makeblastdb -parse_seqids`. The ids must be unique then, and those that look like
    /// NCBI's (`ref|NP_000509.1|`) must be valid.
    pub fn index_ids(mut self, index: bool) -> Self {
        self.index_ids = index;
        self
    }

    /// Writes the files, and opens the database. A database that is already there is replaced, unless this process has it open.
    pub fn build<'a>(self, sequences: impl IntoIterator<Item = &'a Sequence>) -> Result<Database> {
        let name = database_name(&self.path)?;
        let in_use = collect_messages(|| CSeqDBAtlasHolder::new(true).map(|atlas| atlas.get().files_in_use())).0.map_err(Error::database)?;
        // .psq and .nsq can be side by side
        let kind = if self.molecule == Molecule::Protein { b'p' } else { b'n' };
        let is_kind = |file: &string| file.rsplit(|&c| c == b'.').next().and_then(|ext| ext.first()) == Some(&kind);
        let path = absolute(&self.path);
        if in_use.iter().any(|file| is_kind(file) && is_file_of(file, &path)) {
            return Err(Error::new(ErrorKind::Database, format!("{:?} is open, and can't be replaced", self.path)));
        }
        let mut fasta = Vec::new();
        for s in sequences {
            fasta.extend(named_fasta(s, self.molecule)?);
        }
        if fasta.is_empty() {
            return Err(Error::new(ErrorKind::Database, "a database needs at least one sequence"));
        }
        let (r, messages) = collect_messages(|| self.write(&name, fasta));
        match r {
            Ok(true) => Database::open(&self.path, self.molecule),
            Ok(false) => Err(Error::new(ErrorKind::Database, [&["the database was not made".to_string()], &messages[..]].concat().join("; "))),
            Err(e) => Err(Error::database(e)),
        }
    }

    fn write(&self, quoted_name: &string, fasta: string) -> Result<bool, CException> {
        let name = self.path.as_os_str().as_bytes().to_vec();
        let title = self.title.as_ref().map_or(name.clone(), |t| t.clone().into_bytes());
        let is_protein = self.molecule == Molecule::Protein;
        let indexing = if self.index_ids { CWriteDB::eFullIndex } else { CWriteDB::eNoIndex };
        let log = CNcbiOstream::new(Box::new(std::io::sink()));
        // as makeblastdb without other arguments
        let mut db = CBuildDatabase::new_indexing(&name, &title, is_protein, indexing, false, &log, false, eBDB_Version5, false, 0, true)?;
        db.set_use_remote(false);
        db.set_memb_bits(&TLinkoutMap::new(), true)?;
        db.set_max_file_size(NStr::string_to_uint8_data_size(b"3GB", 0)?);
        if let Some(taxid) = self.taxid {
            db.set_taxids(CTaxIdSet::new(taxid as _));
        }
        let added = db.add_fasta(CNcbiIstream::from_string(fasta))?;
        let made = db.end_build(false)?;
        if made {
            write_metadata(db.get_output_db_name(), quoted_name, is_protein)?;
        }
        Ok(added && made)
    }
}

/// The end of `x_build_database` of makeblastdb: a file about the database
/// `quoted`: for reading
fn write_metadata(name: &string, quoted: &string, is_protein: bool) -> Result<(), CException> {
    let db = CSeqDB::new(quoted, if is_protein { ESeqType::eProtein } else { ESeqType::eNucleotide }, None, None)?;
    let metadata = db.get_db_meta_data(&string::new())?;
    let mut extension = string::new();
    seq_db_get_metadata_file_extension(is_protein, &mut extension);
    let mut out = CNcbiOfstream::new(&STR!(name, ".", extension));
    let mut json = CObjectOStreamJson::new();
    json.set_default_string_encoding(EEncoding::eEncoding_Ascii);
    json.preserve_key_names();
    json.write_object(&metadata)?;
    out.write(&json.into_bytes());
    out.write(b"\n");
    out.close();
    if !out.good() {
        NCBI_THROW!(CIOException, eWrite, STR!("Cannot write ", name, ".", extension));
    }
    Ok(())
}
