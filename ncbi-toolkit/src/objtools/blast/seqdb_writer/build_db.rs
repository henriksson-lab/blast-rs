//! objtools/blast/seqdb_writer/build_db: builds BLAST databases from various sequence sources.
//!
//! The messages that the original prints with its constant `debug_mode` above 5 (it is 0) are left out, and
//! `SetLinkouts`' map, which only that function uses, is kept as there.
use super::multisource_util::*;
use super::taxid_set::CTaxIdSet;
use super::writedb::*;
use super::writedb_error::CWriteDBException;
use crate::corelib::ncbiapp::CNcbiApplicationAPI;
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::*;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::{CNcbiIstreamRef, CNcbiOstream};
use crate::corelib::ncbitime::{CStopWatch, CTime, EStart, kDefaultFormatTime};
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::string;
use crate::objects::blastdb::EBlast_filter_program;
use crate::objects::*;
use crate::objmgr::bioseq_handle::EVectorCoding;
use crate::objmgr::object_manager::CObjectManager;
use crate::objmgr::scope::CScope;
use crate::objmgr::seq_vector::CSeqVector;
use crate::objtools::align_format::align_format_util::ostream_double;
use crate::objtools::blast::seqdb_reader::seqdb::{self, CSeqDB, delete_blast_db, parse_molecule_type_string};
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use crate::objtools::readers::fasta::{CFastaReader, IFastaReader};
use crate::objtools::readers::line_error::ILineError;
use crate::serial::{CInvalidChoiceSelection, CUnassignedMember};
use crate::util::line_reader::CBufferedLineReader;
use crate::util::sequtil::sequtil::CSeqUtil;
use crate::util::sequtil::sequtil_convert::CSeqConvert;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeMap;
use std::sync::Arc;

/// `CSeqDBExpert` is `CSeqDB` with more functions.
type CSeqDBExpert = CSeqDB;

/// Interface to a source of Bioseqs.
pub trait IBioseqSource {
    /// Get a Bioseq object if there are any more to get.
    fn get_next(&mut self) -> Result<Option<Arc<CBioseq>>, CException>;
}

/// Interface to a source of raw sequence data.
pub trait IRawSequenceSource {
    /// Get the next sequence if there are any more. Everything is given in the format of the database files.
    fn get_next<'a>(
        &'a mut self,
        sequence: &mut &'a [u8],
        ambiguities: &mut &'a [u8],
        deflines: &mut Option<CBlast_def_line_set>,
        mask_ranges: &mut CMaskedRangesVector,
        column_ids: &mut Vec<i32>,
        column_blobs: &mut Vec<&'a [u8]>,
    ) -> Result<bool, CException>;

    /// Get the names of all columns defined by this sequence source.
    fn get_column_names(&mut self, names: &mut Vec<string>) -> Result<(), CException>;

    /// Get the column ID for a column mentioned by name.
    fn get_column_id(&mut self, name: &string) -> Result<i32, CException>;

    /// Get metadata for the column with the specified id.
    fn get_column_meta_data(&mut self, id: i32) -> Result<BTreeMap<string, string>, CException>;
}

/// Interface to a source of masking data.
pub trait IMaskDataSource {
    /// Get the masks for the sequence that has these ids.
    fn get_ranges(&mut self, id: &[CSeq_id]) -> Result<CMaskedRangesVector, CException>;
}

/// The program adds ranges to an object that the database has already.
impl<T: IMaskDataSource> IMaskDataSource for std::rc::Rc<std::cell::RefCell<T>> {
    fn get_ranges(&mut self, id: &[CSeq_id]) -> Result<CMaskedRangesVector, CException> {
        self.borrow_mut().get_ranges(id)
    }
}

/// Build BLAST databases: a front end to `CWriteDB`.
pub struct CBuildDatabase {
    /// True for a protein database, false for nucleotide.
    m_IsProtein: bool,
    /// True to keep linkout bits from source dbs, false to discard.
    m_KeepLinks: bool,
    /// Table of linkout bits to apply to sequences.
    m_Id2Links: TIdToBits,
    /// True to keep membership bits from source dbs, false to discard.
    m_KeepMbits: bool,
    /// Table of membership bits to apply to sequences.
    m_Id2Mbits: TIdToBits,
    /// True to keep leaf taxids from source dbs, false to discard.
    m_KeepLeafs: bool,
    /// Table of leaf taxids to apply to sequences.
    m_Id2Leafs: TIdToLeafs,
    /// Sequence scope, for fetching sequences.
    m_Scope: Option<CScope>,
    /// Set of TaxIDs configured to apply to sequences.
    m_Taxids: CTaxIdSet,
    /// Database being produced here.
    m_OutputDb: CWriteDB,
    /// Database for duplicating sequences locally (-sourcedb option.)
    m_SourceDb: Option<Arc<CSeqDBExpert>>,
    /// Subject masking data.
    m_MaskData: Option<Box<dyn IMaskDataSource>>,
    /// Logfile.
    m_LogFile: CNcbiOstream,
    /// Whether to use remote fetching for locally absent IDs.
    m_UseRemote: bool,
    /// Define count.
    m_DeflineCount: i32,
    /// Number of OIDs stored in this database.
    m_OIDCount: i32,
    /// If true, more detailed log messages will be produced.
    m_Verbose: bool,
    /// If true, string IDs found in FASTA input will be parsed as Seq-ids.
    m_ParseIDs: bool,
    /// If true, use long sequence ids (database|accession)
    m_LongIDs: bool,
    /// If true, there were sequences whose Seq-ids matched the ones in the masking locations.
    m_FoundMatchingMasks: bool,
    /// If true, do not copy the GIs of a sequence.
    m_SkipCopyingGis: bool,
    /// If true, don't add sequences whose gi doesn't fit in 32 bits.
    m_SkipLargeGis: bool,
    /// Stores the name of the BLAST database being produced.
    m_OutputDbName: string,
    m_ScanBioseq4CFastaReaderUsrObjct: bool,
}

/// `out << s << endl`
macro_rules! LOG {
    ($self:ident, $($x:expr),* $(,)?) => {
        $self.m_LogFile.write(STR!($($x,)* "\n"));
        $self.m_LogFile.flush();
    };
}

/// `CSeq_id::AsFastaString` of an id given as text, or a null pointer's error
fn s_invalid_choice(method: &str) -> CException {
    CException::new(file!(), line!(), "CInvalidChoiceSelection", CInvalidChoiceSelection::eFail, STR!(method, ": Invalid choice selection"))
}

/// Translates a delta sequence with only literals to one with Ncbi4na data; others are returned as they are.
fn s_fix_bioseq_deltas(bs: Arc<CBioseq>) -> Result<Arc<CBioseq>, CException> {
    if bs.inst.seq_data.is_some() {
        return Ok(bs);
    }
    let Some(CSeq_ext::e_Delta(dext)) = &bs.inst.ext else {
        return Ok(bs);
    };

    if !CSeq_inst::mol_is_na(bs.inst.mol) {
        let id = deref(find_best_choice(&bs.id, CSeq_id::best_rank_score))?;
        NCBI_THROW!(CMultisourceException, eArg = "eArgErr", STR!(id.as_fasta_string(), ": Protein delta sequences are not supported."));
    }

    match s_fix_delta_ext(&bs, dext) {
        Err(e) if e.is_a("CInvalidChoiceSelection") => {
            NCBI_THROW!(CMultisourceException, eArg = "eArgErr", "Bioseq must have Seq-data or Delta containing only literals.")
        }
        Ok(None) => Ok(bs),
        Ok(Some(bs2)) => Ok(Arc::new(bs2)),
        Err(e) => Err(e),
    }
}

/// The try block of `s_FixBioseqDeltas`
fn s_fix_delta_ext(bs: &CBioseq, dext: &CDelta_ext) -> Result<Option<CBioseq>, CException> {
    use CSeqUtil::*;
    if !matches!(deref(dext.first())?, CDelta_seq::e_Literal(_)) {
        return Ok(None);
    }
    let mut seq8na = string::new();
    if let Some(length) = bs.inst.length {
        seq8na.reserve(length as usize);
    }

    let mut na8 = string::new();
    for item in dext.iter() {
        if matches!(item, CDelta_seq::e_Loc(CSeq_loc::e_Null(_))) {
            seq8na.push(0x0f);
            continue;
        }
        let CDelta_seq::e_Literal(L) = item else {
            return Err(s_invalid_choice("CDelta_seq::GetLiteral()"));
        };

        let n = L.length;
        let Some(seq_data) = &L.seq_data else {
            seq8na.resize(seq8na.len() + n as usize, 0x0f);
            continue;
        };

        match seq_data {
            CSeq_data::e_Ncbi2na(data) => {
                CSeqConvert::convert(data, e_Ncbi2na, 0, n, &mut na8, e_Ncbi8na)?;
            }
            CSeq_data::e_Ncbi4na(data) => {
                CSeqConvert::convert(data, e_Ncbi4na, 0, n, &mut na8, e_Ncbi8na)?;
            }
            CSeq_data::e_Gap(_) => seq8na.resize(seq8na.len() + n as usize, 0x0f),
            _ => NCBI_THROW!(CMultisourceException, eArg = "eArgErr", "Unhandled type of sequence data encountered."),
        }
        seq8na.extend_from_slice(&na8);
        na8.clear();
    }

    let length = seq8na.len() as i32;

    let mut seq4na = Vec::new();
    CSeqConvert::convert(&seq8na, e_Ncbi8na, 0, length as TSeqPos, &mut seq4na, e_Ncbi4na)?;

    let mut bs2 = CBioseq { id: bs.id.clone(), descr: bs.descr.clone(), annot: bs.annot.clone(), ..Default::default() };
    bs2.inst.seq_data = Some(CSeq_data::e_Ncbi4na(CNCBI4na(seq4na)));
    bs2.inst.mol = CSeq_inst::eMol_na;
    bs2.inst.length = Some(length as TSeqPos);
    bs2.inst.repr = CSeq_inst::eRepr_raw;
    Ok(Some(bs2))
}

/// `CFastaReader` itself
struct CReader(CFastaReader);

impl IFastaReader for CReader {
    fn fasta(&mut self) -> &mut CFastaReader {
        &mut self.0
    }
}

/// A source of Bioseqs from FASTA input.
struct CFastaBioseqSource {
    /// An object that parses FASTA; None after the end of its input.
    m_FastaReader: Option<CReader>,
}

impl CFastaBioseqSource {
    fn new(fasta_file: CNcbiIstreamRef, is_protein: bool, parse_ids: bool, long_ids: bool) -> Result<Self, CException> {
        let line_reader = CBufferedLineReader::new(fasta_file)?;
        let mut iflags = CFastaReader::fForceType;

        if is_protein {
            iflags |= CFastaReader::fAssumeProt;
        } else {
            iflags |= CFastaReader::fAssumeNuc;
            iflags |= CFastaReader::fParseGaps;
        }

        if parse_ids {
            iflags |= CFastaReader::fRequireID;
            // need this to allow PDB ids
            if !long_ids {
                iflags |= CFastaReader::fParseRawID;
            }
        } else {
            iflags |= CFastaReader::fNoParseID;
        }

        iflags |= CFastaReader::fQuickIDCheck;
        iflags |= CFastaReader::fDisableNoResidues;

        let mut fasta_reader = CFastaReader::new(Box::new(line_reader), iflags);
        fasta_reader.ignore_problem(ILineError::eProblem_ModifierFoundButNoneExpected);
        fasta_reader.ignore_problem(ILineError::eProblem_TooManyAmbiguousResidues);
        fasta_reader.ignore_problem(ILineError::eProblem_TooLong);

        if let Some(app) = CNcbiApplicationAPI::instance() {
            let value = app.get_config().get(b"BLAST", b"MAX_SEQID_LENGTH");
            if !value.is_empty() {
                if let Ok(n) = NStr::string_to_uint(&value, 0, 10) {
                    fasta_reader.set_max_id_length(n);
                }
            }
        }

        Ok(CFastaBioseqSource { m_FastaReader: Some(CReader(fasta_reader)) })
    }
}

impl IBioseqSource for CFastaBioseqSource {
    fn get_next(&mut self) -> Result<Option<Arc<CBioseq>>, CException> {
        if let Some(reader) = &mut self.m_FastaReader
            && !reader.0.at_eof()
        {
            let entry = match reader.read_one_seq() {
                Err(e) if e.is_a("CObjReaderParseException") => {
                    let mut msg = e.get_msg().clone();
                    let extra_string = b"CFastaReader: ";
                    if msg.starts_with(extra_string) {
                        msg.drain(..extra_string.len());
                    }
                    NCBI_THROW!(CWriteDBException, eFileErr, msg);
                }
                r => r?,
            };
            return match entry {
                CSeq_entry::e_Seq(rv) => Ok(Some(Arc::new(rv))),
                _ => Err(s_invalid_choice("CSeq_entry::GetSeq()")),
            };
        }

        self.m_FastaReader = None;
        Ok(None)
    }
}

impl CBuildDatabase {
    /// Constructor: starts a new database, after deleting one of that name. (The first of the original's two; whether
    /// to parse ids follows from the kind of index, and `CWriteDB` doesn't get `scan_bioseq_4_cfastareader_usrobj`.)
    pub fn new_indexing(
        dbname: &string,
        title: &string,
        is_protein: bool,
        indexing: TIndexType,
        use_gi_mask: bool,
        logfile: &CNcbiOstream,
        long_seqids: bool,
        dbver: EBlastDbVersion,
        limit_defline: bool,
        oid_masks: u64,
        scan_bioseq_4_cfastareader_usrobj: bool,
    ) -> Result<Self, CException> {
        let parse_ids = indexing & CWriteDB::eFullIndex != 0;
        let output_dbname = Self::x_start(dbname, title, is_protein, logfile)?;
        let seqtype = if is_protein { ESeqType::eProtein } else { ESeqType::eNucleotide };
        let output_db = CWriteDB::new(&output_dbname, seqtype, title, indexing, parse_ids, long_seqids, use_gi_mask, dbver, limit_defline, oid_masks, true)?;
        Ok(Self::x_new(output_dbname, output_db, is_protein, parse_ids, logfile, long_seqids, scan_bioseq_4_cfastareader_usrobj))
    }

    /// Constructor: starts a new database, after deleting one of that name.
    pub fn new(
        dbname: &string,
        title: &string,
        is_protein: bool,
        sparse: bool,
        parse_seqids: bool,
        use_gi_mask: bool,
        logfile: &CNcbiOstream,
        long_seqids: bool,
        dbver: EBlastDbVersion,
        limit_defline: bool,
        oid_masks: u64,
        scan_bioseq_4_cfastareader_usrobj: bool,
    ) -> Result<Self, CException> {
        let output_dbname = Self::x_start(dbname, title, is_protein, logfile)?;
        let seqtype = if is_protein { ESeqType::eProtein } else { ESeqType::eNucleotide };
        let ix = if sparse { CWriteDB::eSparseIndex } else { CWriteDB::eDefault };
        let output_db = CWriteDB::new(
            &output_dbname,
            seqtype,
            title,
            ix,
            parse_seqids,
            long_seqids,
            use_gi_mask,
            dbver,
            limit_defline,
            oid_masks,
            scan_bioseq_4_cfastareader_usrobj,
        )?;
        Ok(Self::x_new(output_dbname, output_db, is_protein, parse_seqids, logfile, long_seqids, scan_bioseq_4_cfastareader_usrobj))
    }

    /// The part of both constructors before `CWriteDB`'s. Returns the absolute name.
    fn x_start(dbname: &string, title: &string, is_protein: bool, logfile: &CNcbiOstream) -> Result<string, CException> {
        Self::create_directories(dbname)?;
        let output_dbname = CDirEntry::create_absolute_path(dbname)?;
        let log = |s: string| {
            logfile.write(STR!(s, "\n"));
            logfile.flush();
        };

        log(STR!("\n\nBuilding a new DB, current time: ", CTime::current().as_string(kDefaultFormatTime)?));
        log(STR!("New DB name:   ", output_dbname));
        log(STR!("New DB title:  ", title));
        let mol_type = if is_protein { "Protein" } else { "Nucleotide" };
        log(STR!("Sequence type: ", mol_type));

        if delete_blast_db(&output_dbname, parse_molecule_type_string(mol_type.as_bytes())) {
            log(STR!("Deleted existing ", mol_type, " BLAST database named ", output_dbname));
        }
        Ok(output_dbname)
    }

    fn x_new(output_dbname: string, mut output_db: CWriteDB, is_protein: bool, parse_ids: bool, logfile: &CNcbiOstream, long_seqids: bool, scan: bool) -> Self {
        // Standard 1 GB limit
        output_db.set_max_file_size(1000 * 1000 * 1000);
        CBuildDatabase {
            m_IsProtein: is_protein,
            m_KeepLinks: false,
            m_Id2Links: TIdToBits::new(),
            m_KeepMbits: false,
            m_Id2Mbits: TIdToBits::new(),
            m_KeepLeafs: false,
            m_Id2Leafs: TIdToLeafs::new(),
            m_Scope: None,
            m_Taxids: CTaxIdSet::new(super::taxid_set::kTaxIdNotSet),
            m_OutputDb: output_db,
            m_SourceDb: None,
            m_MaskData: None,
            m_LogFile: logfile.clone(),
            m_UseRemote: true,
            m_DeflineCount: 0,
            m_OIDCount: 0,
            m_Verbose: false,
            m_ParseIDs: parse_ids,
            m_LongIDs: long_seqids,
            m_FoundMatchingMasks: false,
            m_SkipCopyingGis: false,
            m_SkipLargeGis: true,
            m_OutputDbName: output_dbname,
            m_ScanBioseq4CFastaReaderUsrObjct: scan,
        }
    }

    /// Whether to use remote fetching for ids that aren't found locally
    pub fn set_use_remote(&mut self, use_remote: bool) {
        self.m_UseRemote = use_remote;
    }

    /// Specify level of output verbosity.
    pub fn set_verbosity(&mut self, v: bool) {
        self.m_Verbose = v;
    }

    /// Specify whether the GIs of sequences are left out.
    pub fn set_skip_copying_gis(&mut self, v: bool) {
        self.m_SkipCopyingGis = v;
    }

    /// Get the output database name.
    pub fn get_output_db_name(&self) -> &string {
        &self.m_OutputDbName
    }

    /// Resolve an ID remotely.
    fn x_resolve_remote_id(&mut self, seqid: &mut CSeq_id, gi: &mut TGi) -> Result<(), CException> {
        let ids = self.x_get_scope().get_ids(seqid)?;

        let mut have_seqid = false;
        let mut have_gi = false;
        *gi = ZERO_GI;

        for id in &ids {
            if let CSeq_id::e_Gi(id_gi) = id {
                if *gi <= ZERO_GI {
                    *gi = *id_gi;
                    have_gi = true;
                }
            } else if !have_seqid && id.which() == seqid.which() {
                LOG!(self, "Remote: Resolving <", seqid.as_fasta_string(), "> to <", id.as_fasta_string(), ">");

                if id.get_textseq_id().is_none_or(|t| t.version.is_none()) {
                    LOG!(self, "Warning: Resolution still does not provide version.");
                } else {
                    *seqid = id.clone();
                    have_seqid = true;
                }
            }

            // In theory, there could be multiple GIs here. I ignore this possibility for now, except for the above
            // warning. In that case, the first GI is used.
            if have_gi {
                break;
            }
        }
        Ok(())
    }

    /// Resolve various input IDs (as strings) to GIs.
    fn x_resolve_gis(&mut self, ids: &[string]) -> Result<CInputGiList, CException> {
        let mut gi_list = CInputGiList::new(1024);

        for id in ids {
            // Unknown or malformed ids are reported and skipped.
            let mut gi = ZERO_GI;
            let mut specific = false;
            let mut seqid = None;

            let mut worked = check_accession(id, &mut gi, &mut seqid, &mut specific)?;

            if !worked && self.m_SourceDb.is_some() {
                worked = self.x_resolve_from_source(id, &mut seqid)?;
            }

            if !worked {
                LOG!(self, "Did not recognize id: \"", id, "\"");
                continue;
            }

            if gi != ZERO_GI {
                gi_list.append_gi(gi, -1);
                continue;
            }

            // If the ID is not specific, e.g. an accession without a version, and we have remote access, resolve it.
            if self.m_UseRemote && !specific {
                let mut seqid = seqid.ok_or_else(|| s_invalid_choice("CRef<CSeq_id>"))?;
                self.x_resolve_remote_id(&mut seqid, &mut gi)?;

                if gi != ZERO_GI {
                    gi_list.append_gi(gi, -1);
                    continue;
                }
            }

            gi_list.append_si(id, -1)?;
        }

        Ok(gi_list)
    }

    /// Resolve an ID with the source database.
    fn x_resolve_from_source(&self, acc: &string, id: &mut Option<CSeq_id>) -> Result<bool, CException> {
        let Some(source_db) = &self.m_SourceDb else {
            return Ok(false);
        };

        let mut oids = Vec::new();
        source_db.accession_to_oids(acc, &mut oids)?;

        let (mut found, mut done) = (false, false);

        for &oid in &oids {
            for s in source_db.get_seq_ids(oid)? {
                // Only match on full token, not part of a token.
                let S = s.as_fasta_string();
                let pos = if acc.is_empty() { Some(0) } else { S.windows(acc.len()).position(|w| w == &acc[..]) };

                if let Some(pos) = pos {
                    let endpos = pos + acc.len();

                    let start_okay = pos == 0 || S[pos - 1] == b'|';
                    let end_okay = endpos == S.len() || S[endpos] == b'.' || S[endpos] == b'|';

                    if start_okay && end_okay {
                        done = true;
                    }

                    if done || !found {
                        found = true;
                        *id = Some(s);
                    }
                }

                if done {
                    break;
                }
            }

            if done {
                break;
            }
        }

        Ok(found)
    }

    /// Duplicate IDs from local databases.
    fn x_dup_local(&mut self) -> Result<(), CException> {
        let sw = CStopWatch::new(EStart::eStart);
        let mut count = 0;

        let mut oid = 0;
        while deref(self.m_SourceDb.as_ref())?.check_or_find_oid(&mut oid)? {
            let source_db = self.m_SourceDb.as_ref().unwrap();
            // Get sequence
            let mut buffer: *const u8 = std::ptr::null();
            let (mut slength, mut alength) = (0, 0);
            source_db.get_raw_seq_and_ambig(oid, Some(&mut buffer), Some(&mut slength), Some(&mut alength))?;

            // Get header
            let headers = source_db.get_hdr(oid);
            let mut headers = match headers.and_then(|h| Ok(CBlast_def_line_set::clone(deref(h.as_ref())?))) {
                Ok(headers) => headers,
                Err(e) => {
                    source_db.ret_sequence(&mut buffer);
                    return Err(e);
                }
            };
            self.m_DeflineCount += headers.len() as i32;
            self.m_OIDCount += 1;

            // Edit headers.
            self.x_set_link_and_mbit(&mut headers);
            self.m_Taxids.fix_tax_id(&mut headers);

            // Add to new database
            let (sequence, ambig) = unsafe { (std::slice::from_raw_parts(buffer, slength as usize), std::slice::from_raw_parts(buffer.add(slength as usize), alength as usize)) };
            let r = self.m_OutputDb.add_sequence_raw(sequence, ambig);
            if r.is_ok() {
                self.m_OutputDb.set_deflines(headers);
            }
            self.m_SourceDb.as_ref().unwrap().ret_sequence(&mut buffer);
            r?;

            count += 1;
            oid += 1;
        }

        if count != 0 {
            let t = sw.elapsed();
            LOG!(self, "Duplication from source DB; duplicated ", format!("{count}"), " sequences in ", ostream_double(t), " seconds.");
        }
        Ok(())
    }

    /// Add pig if id is present in the deflines.
    fn x_add_pig(&mut self, headers: &CBlast_def_line_set) -> Result<(), CException> {
        let mut pig = 0;
        let defline = deref(headers.first())?;
        if let Some(other_info) = &defline.other_info {
            pig = *deref(other_info.first())?;
        }
        self.m_OutputDb.set_pig(pig);
        Ok(())
    }

    /// Modify a Blast-def-line-set object to apply changes from this object.
    fn x_edit_headers(&mut self, headers: &mut CBlast_def_line_set) {
        self.m_Taxids.fix_tax_id(headers);
        if self.m_SkipCopyingGis {
            headers.remove_gis();
        }
        self.x_set_link_and_mbit(headers);
    }

    /// Add the masks for the Seq-id(s) (usually from a mask file) to the database being created.
    fn x_add_masks_for_seq_id(&mut self, ids: &[CSeq_id]) -> Result<(), CException> {
        let Some(mask_data) = &mut self.m_MaskData else {
            return Ok(());
        };

        let rng = mask_data.get_ranges(ids)?;

        if rng.empty() {
            return Ok(());
        }

        let mut gis = Vec::new();
        for id in ids {
            if let CSeq_id::e_Gi(gi) = id {
                gis.push(*gi);
            }
        }

        self.m_OutputDb.set_mask_data(&rng, &gis)?;
        self.m_FoundMatchingMasks = true;
        Ok(())
    }

    /// Modify deflines with linkout and membership bits and taxids, and store the sequence in the new database.
    fn x_edit_and_add_bioseq(&mut self, mut bs: Arc<CBioseq>, sv: Option<CSeqVector>, add_pig: bool) -> Result<bool, CException> {
        // No linkouts or membership here -- these are fasta sequences.
        let mut headers = CWriteDB::extract_bioseq_deflines(&bs, self.m_ParseIDs, self.m_LongIDs, self.m_ScanBioseq4CFastaReaderUsrObjct)?;

        self.x_edit_headers(&mut headers);

        // Add sequence
        if let Some(sv) = sv {
            self.m_OutputDb.add_sequence_vector(&bs, sv)?;
        } else {
            bs = s_fix_bioseq_deltas(bs)?;
            if bs.inst.seq_data.is_some() {
                self.m_OutputDb.add_sequence(&bs)?;
            } else {
                return Ok(false);
            }
        }

        // Then set the edited headers
        self.m_DeflineCount += headers.len() as i32;
        self.m_OIDCount += 1;

        if add_pig {
            self.x_add_pig(&headers)?;
        }

        self.m_OutputDb.set_deflines(headers);

        self.x_add_masks_for_seq_id(&bs.id)?;

        Ok(true)
    }

    /// Fetch a sequence from the remote service and add it to the db.
    fn x_add_one_remote_sequence(&mut self, seqid: &CSeq_id, found_all: &mut bool, error: &mut bool) -> Result<(), CException> {
        let mut bs = None;
        let mut bsh = None;
        match self.x_get_scope().get_bioseq_handle(seqid).and_then(|h| {
            bsh = h;
            Ok(Arc::new(deref(bsh.as_ref())?.get_complete_bioseq()?.clone()))
        }) {
            Ok(b) => bs = Some(b),
            Err(e) => {
                LOG!(self, "Caught exception for query: ", seqid.as_fasta_string(), "\n", e.what());
                *found_all = false;
                *error = true;
            }
        }
        if bsh.is_none() {
            *error = true;
        }

        let sv = CSeqVector::from_handle(deref(bsh.as_ref())?, EVectorCoding::eCoding_Ncbi, eNa_strand_unknown)?;
        if !self.x_edit_and_add_bioseq(deref(bs.as_ref())?.clone(), Some(sv), false)? {
            *error = true;
        }

        if *error {
            *found_all = false;
        }
        Ok(())
    }

    /// Add sequences from remote sources.
    fn x_add_remote_sequences(&mut self, gi_list: &CInputGiList) -> Result<bool, CException> {
        let sw = CStopWatch::new(EStart::eStart);
        let mut count = 0;

        let mut found_all = true;

        let num_gis = gi_list.m_List.m().m_gis_oids.len();
        for i in 0..num_gis {
            let (gi, oid) = {
                let e = &gi_list.m_List.m().m_gis_oids[i];
                (e.gi, e.oid)
            };
            if self.m_Verbose {
                self.m_LogFile.write(format!("GI {gi}"));
            }

            if oid == -1 {
                if self.m_Verbose {
                    LOG!(self, " not found locally; adding remotely.");
                }

                let mut error = false;
                self.x_add_one_remote_sequence(&CSeq_id::e_Gi(gi), &mut found_all, &mut error)?;
                count += 1;
            } else if self.m_Verbose {
                LOG!(self, " found locally; not adding remotely.");
            }
        }

        let num_seqids = gi_list.m_List.m().m_sis_oids.len();
        for i in 0..num_seqids {
            let (acc, oid) = {
                let e = &gi_list.m_List.m().m_sis_oids[i];
                (e.si.clone(), e.oid)
            };
            if self.m_Verbose {
                self.m_LogFile.write(STR!("Seq-id ", acc));
            }

            if oid == -1 {
                if self.m_Verbose {
                    LOG!(self, " not found locally; adding remotely.");
                }

                let mut error = false;
                let id = CSeq_id::from_string(&acc, CSeq_id::fParse_AnyRaw)?;
                self.x_add_one_remote_sequence(&id, &mut found_all, &mut error)?;
                count += 1;
            } else if self.m_Verbose {
                LOG!(self, " found locally; not adding remotely.");
            }
        }

        if count != 0 {
            let t = sw.elapsed();
            LOG!(self, "Adding sequences from remote source; added ", format!("{count}"), " sequences in ", ostream_double(t), " seconds.");
        }

        Ok(found_all)
    }

    /// Determine if this string ID can be found in the source database. (The original always returns false.)
    fn x_report_unresolved_ids(&self, gi_list: &CInputGiList) -> bool {
        let mut unresolved = 0;

        for e in &gi_list.m_List.m().m_gis_oids {
            if e.oid == -1 {
                if self.m_Verbose {
                    LOG!(self, format!("GI {} was not resolvable.", e.gi));
                }
                unresolved += 1;
            } else if self.m_Verbose {
                LOG!(self, format!("GI {} found locally.", e.gi));
            }
        }

        for e in &gi_list.m_List.m().m_sis_oids {
            if e.oid == -1 {
                if self.m_Verbose {
                    LOG!(self, "Seq-id ", e.si, " was not resolvable.");
                }
                unresolved += 1;
            } else if self.m_Verbose {
                LOG!(self, "Seq-id ", e.si, " found locally.");
            }
        }

        if unresolved != 0 {
            LOG!(self, format!("Could not resolve {unresolved} IDs."));
        }

        false
    }

    /// Add sequences from an `IBioseqSource` object. Whether there were any.
    pub fn add_sequences(&mut self, src: &mut dyn IBioseqSource, add_pig: bool) -> Result<bool, CException> {
        let mut found = false;

        let sw = CStopWatch::new(EStart::eStart);
        let mut count = 0;
        let max_gi32_val: TGi = 0xFFFF_FFFF;

        let mut next = src.get_next()?;

        while let Some(mut bs) = next {
            let mut bioseq_id = b"Unknown".to_vec();

            if !bs.id.is_empty() {
                if self.m_SkipLargeGis {
                    let mut skip_this = false;
                    let mut check_gi = ZERO_GI;
                    for it in &bs.id {
                        if let CSeq_id::e_Gi(gi) = it
                            && it.identify(CSeq_id::fParse_AnyRaw | CSeq_id::fParse_AnyLocal) == CSeq_id::eAcc_gi
                        {
                            check_gi = *gi;
                            if check_gi > max_gi32_val {
                                skip_this = true;
                            }
                        }
                    }
                    if skip_this {
                        LOG!(self, format!("Ignoring gi '{check_gi}' as it has value larger then {}", 0xFFFF_FFFFu32));
                        next = src.get_next()?;
                        continue;
                    }
                }

                bioseq_id = bs.id[0].as_fasta_string();

                // If accession's molecule type is different from expected, change sequence ID to local.
                if !self.m_LongIDs {
                    let bss = Arc::make_mut(&mut bs);
                    for it in &mut bss.id {
                        let info = it.identify(CSeq_id::fParse_AnyRaw | CSeq_id::fParse_AnyLocal);
                        if !it.is_local() && !it.is_gi() && info & (CSeq_id::fAcc_prot | CSeq_id::fAcc_nuc) != 0 && self.m_IsProtein == (info & CSeq_id::fAcc_nuc != 0) {
                            let label = it.get_seq_id_string(true);
                            *it = CSeq_id::from_parts(CSeq_id_E_Choice::e_Local, &label, b"", 0, b"")?;
                        }
                    }
                }
            }

            if bs.is_aa() != self.m_IsProtein {
                next = src.get_next()?;
                continue;
            }

            let length = *CUnassignedMember::get(&bs.inst.length, "CSeq_inst::GetLength()", "NCBI-Sequence::Seq-inst.length")?;
            if length > 0x7fffffff {
                NCBI_THROW!(CWriteDBException, eArgErr, STR!("Sequences longer than 2,147,483,647 bases are not supported.  Offending sequence is ", bioseq_id));
            }

            if length == 0 || !self.x_edit_and_add_bioseq(bs, None, add_pig)? {
                LOG!(self, "Ignoring sequence '", bioseq_id, "' as it has no sequence data");
                next = src.get_next()?;
                continue;
            }

            if self.m_Verbose {
                LOG!(self, "Adding bioseq from fasta; first id is: '", bioseq_id, "'");
            }

            found = true;
            count += 1;

            next = src.get_next()?;
        }

        if count != 0 {
            let t = sw.elapsed();
            LOG!(self, "Adding sequences from FASTA; added ", format!("{count}"), " sequences in ", ostream_double(t), " seconds.");
        }

        Ok(found)
    }

    /// Add sequences from an `IRawSequenceSource` object. Whether there were any.
    pub fn add_sequences_raw(&mut self, src: &mut dyn IRawSequenceSource) -> Result<bool, CException> {
        let sw = CStopWatch::new(EStart::eStart);

        let mut done = false;
        let mut rv = false;

        // Process columns
        let mut all_names = Vec::new();
        let mut in2out = BTreeMap::new();
        let mut mask_id = -1;

        src.get_column_names(&mut all_names)?;

        for name in &all_names {
            let in_id = src.get_column_id(name)?;

            // mask data is dealt with separately
            if name == b"BlastDb/MaskData" {
                mask_id = in_id;
                continue;
            }

            let mut out_id = self.m_OutputDb.find_column(name);

            if out_id < 0 {
                out_id = self.m_OutputDb.create_user_column(name)?;
            }

            // Columns may be specified by several sources; the meta data of all is combined.
            for (key, value) in &src.get_column_meta_data(in_id)? {
                self.m_OutputDb.add_column_meta_data(out_id, key, value)?;
            }

            in2out.insert(in_id, out_id);
        }

        let mut count = 0;

        while !done {
            let (mut sequence, mut ambiguities): (&[u8], &[u8]) = (b"", b"");
            let mut deflines = None;
            let mut mask_data = CMaskedRangesVector::default();
            let mut column_blobs = Vec::new();
            let mut column_ids = Vec::new();

            if src.get_next(&mut sequence, &mut ambiguities, &mut deflines, &mut mask_data, &mut column_ids, &mut column_blobs)? {
                debug_assert!(column_blobs.len() == column_ids.len());

                if sequence.is_empty() {
                    NCBI_THROW!(CMultisourceException, eArg = "eArgErr", "Error in raw data: no sequence");
                }

                if !ambiguities.is_empty() && self.m_IsProtein {
                    NCBI_THROW!(CMultisourceException, eArg = "eArgErr", "Error in raw data: protein db cannot with ambiguities");
                }

                let Some(mut deflines) = deflines else {
                    NCBI_THROW!(CMultisourceException, eArg = "eArgErr", "Error in raw data: no headers provided");
                };

                self.x_edit_headers(&mut deflines);
                self.m_OutputDb.add_sequence_raw(sequence, ambiguities)?;
                self.x_add_pig(&deflines)?;
                self.m_OutputDb.set_deflines(deflines.clone());

                for (in_id, blob_in) in column_ids.iter().zip(&column_blobs) {
                    if *in_id == mask_id {
                        continue;
                    }

                    if blob_in.is_empty() {
                        continue;
                    }

                    debug_assert!(in2out.contains_key(in_id));
                    let out_id = in2out.get(in_id).copied().unwrap_or(0);

                    let blob_out = self.m_OutputDb.set_blob_data(out_id)?;
                    blob_out.clear();
                    blob_out.write_raw(blob_in);
                }

                // Process mask data and possible gi-mask
                let mut gis = Vec::new();
                if !mask_data.empty() || self.m_MaskData.is_some() {
                    for defline in deflines.iter() {
                        let ids = &defline.seqid;
                        for id in ids {
                            if let CSeq_id::e_Gi(gi) = id {
                                gis.push(*gi);
                            }
                        }

                        if let Some(source) = &mut self.m_MaskData {
                            let rng = source.get_ranges(ids)?;

                            if !rng.empty() {
                                mask_data.0.extend(rng.0);
                                self.m_FoundMatchingMasks = true;
                            }
                        }
                    }
                }
                if !mask_data.empty() {
                    self.m_OutputDb.set_mask_data(&mask_data, &gis)?;
                }

                rv = true;
                count += 1;
            } else {
                done = true;
            }
        }

        if count != 0 {
            let t = sw.elapsed();
            LOG!(self, "Adding sequences from raw db source; added ", format!("{count}"), " sequences in ", ostream_double(t), " seconds.");
        }

        Ok(rv)
    }

    /// Create directories for output dbname, if they aren't there yet.
    pub fn create_directories(dbname: &string) -> Result<(), CException> {
        // the constructors of `CDirEntry` and `CDir` drop separators at the end
        let (mut dir_name, _, _) = CDirEntry::split_path(&CDirEntry::entry_path(dbname));
        if dir_name.is_empty() {
            return Ok(());
        }
        while dir_name.len() > 1 && dir_name.ends_with(b"/") {
            dir_name.pop();
        }
        if !CDir::exists(&dir_name) && !CDir::create_path(&dir_name)? {
            NCBI_THROW!(CMultisourceException, eOutputFileError = "eInvalid", STR!("Failed to create directory '", CDirEntry::get_name(&dir_name), "'"));
        }
        if !CDirEntry::check_write_access(&dir_name) {
            NCBI_THROW!(CMultisourceException, eOutputFileError = "eInvalid", STR!("You do not have write permissions on '", CDirEntry::get_name(&dir_name), "'"));
        }
        Ok(())
    }

    /// Specify a mapping of sequence ids to taxonomic ids.
    pub fn set_taxids(&mut self, taxids: CTaxIdSet) {
        self.m_Taxids = taxids;
    }

    /// Specify letters to mask out of protein sequence data.
    pub fn set_mask_letters(&mut self, letters: &string) -> Result<(), CException> {
        self.m_OutputDb.set_masked_letters(letters)
    }

    /// Get a scope for remote loading of objects.
    fn x_get_scope(&mut self) -> &CScope {
        self.m_Scope.get_or_insert_with(|| {
            let scope = CScope::new();
            scope.add_defaults(CObjectManager::kPriority_Default);
            scope
        })
    }

    /// Specify a source database.
    pub fn set_source_db(&mut self, seqdb: Arc<CSeqDBExpert>) -> Result<(), CException> {
        LOG!(self, "Configured source DB: ", seqdb.get_db_name_list());
        LOG!(self, "Source DB has title:  ", seqdb.get_title()?);
        LOG!(self, "Source DB time stamp: ", seqdb.get_date()?);

        self.m_SourceDb = Some(seqdb);
        Ok(())
    }

    /// Specify a source database by name.
    pub fn set_source_db_name(&mut self, src_db_name: &string) -> Result<(), CException> {
        debug_assert!(!src_db_name.is_empty());
        let src_db = CSeqDBExpert::new(src_db_name, if self.m_IsProtein { seqdb::ESeqType::eProtein } else { seqdb::ESeqType::eNucleotide }, None, None)?;
        self.set_source_db(Arc::new(src_db))
    }

    /// Specify a linkout bit lookup object. (Deprecated.)
    pub fn set_linkouts(&mut self, linkouts: &TLinkoutMap, keep_links: bool) -> Result<(), CException> {
        LOG!(self, "Keep Linkouts: ", if keep_links { "T" } else { "F" });
        map_to_lmbits(linkouts, &mut self.m_Id2Links)?;
        self.m_KeepLinks = keep_links;
        Ok(())
    }

    /// Specify a membership bit lookup object.
    pub fn set_memb_bits(&mut self, membbits: &TLinkoutMap, keep_mbits: bool) -> Result<(), CException> {
        LOG!(self, "Keep MBits: ", if keep_mbits { "T" } else { "F" });
        map_to_lmbits(membbits, &mut self.m_Id2Mbits)?;
        self.m_KeepMbits = keep_mbits;
        Ok(())
    }

    /// Specify a leaf-taxids object.
    pub fn set_leaf_tax_ids(&mut self, taxids: &TIdToLeafs, keep_taxids: bool) {
        LOG!(self, "Keep Leaf Taxids: ", if keep_taxids { "T" } else { "F" });
        self.m_Id2Leafs = taxids.clone();
        self.m_KeepLeafs = keep_taxids;
    }

    /// Build the database from the ids in the source database and a FASTA file.
    pub fn build(&mut self, ids: &[string], fasta_file: impl Into<CNcbiIstreamRef>) -> Result<bool, CException> {
        let sw = CStopWatch::new(EStart::eStart);

        self.start_build();

        // IDs from a source database first
        let mut success = self.add_ids(ids)?;
        if success {
            success = self.add_fasta(fasta_file)?;
        }

        let success2 = self.end_build(false)?;
        success = success && success2;

        let t = sw.elapsed();

        LOG!(self, format!("Total sequences stored: {}", self.m_OIDCount));
        LOG!(self, format!("Total deflines stored: {}", self.m_DeflineCount));
        LOG!(self, "Total time to build database: ", ostream_double(t), " seconds.\n");

        Ok(success)
    }

    /// Start building a new database.
    pub fn start_build(&mut self) {}

    /// Add the specified sequences from the source database, or remotely.
    pub fn add_ids(&mut self, ids: &[string]) -> Result<bool, CException> {
        let mut success = true;

        // Process the input IDs, finding GIs for some
        let Some(source_db) = &self.m_SourceDb else {
            return Ok(success);
        };
        if ids.is_empty() {
            return Ok(success);
        }
        let (names, seqtype) = (source_db.get_db_name_list().clone(), source_db.get_sequence_type()?);
        let gi_list = self.x_resolve_gis(ids)?;

        if !gi_list.m_List.m().m_gis_oids.is_empty() || !gi_list.m_List.m().m_sis_oids.is_empty() {
            // Build a new SeqDB that is filtered by the list
            let filtered = CSeqDBExpert::new(&names, seqtype, Some(gi_list.m_List.clone()), None)?;
            self.m_SourceDb = Some(Arc::new(filtered));

            self.x_dup_local()?;

            if self.m_Verbose {
                let mut seen_it: BTreeMap<i32, TGi> = BTreeMap::new();

                for e in &gi_list.m_List.m().m_gis_oids {
                    if e.oid != -1 {
                        match seen_it.get(&e.oid) {
                            None => {
                                seen_it.insert(e.oid, e.gi);
                            }
                            Some(seen) => {
                                LOG!(self, format!("GI {} is duplicate of GI {seen}", e.gi));
                            }
                        }
                    }
                }
            }
        }

        if self.m_UseRemote {
            // Resolve all un-resolved IDs through remote lookup
            success = self.x_add_remote_sequences(&gi_list)?;
        } else {
            success = self.x_report_unresolved_ids(&gi_list);
        }
        Ok(success)
    }

    /// Add sequences from a file containing FASTA data.
    pub fn add_fasta(&mut self, fasta_file: impl Into<CNcbiIstreamRef>) -> Result<bool, CException> {
        let fasta_file = fasta_file.into();
        let mut success = true;

        if !fasta_file.fail() {
            let mut fbs = CFastaBioseqSource::new(fasta_file, self.m_IsProtein, self.m_ParseIDs, self.m_LongIDs)?;

            let r = self.add_sequences(&mut fbs, false).and_then(|success| {
                if !success {
                    NCBI_THROW!(CWriteDBException, eFileErr, "No sequences added");
                }
                Ok(success)
            });
            match r {
                Ok(s) => success = s,
                Err(e) => {
                    self.end_build(true)?;
                    return Err(e);
                }
            }
        }

        Ok(success)
    }

    /// Finish building a new database. With `erase` its files are removed. Whether any volumes were made.
    pub fn end_build(&mut self, erase: bool) -> Result<bool, CException> {
        match self.m_OutputDb.close().and_then(|_| self.x_end_build(erase, None)) {
            Ok(success) => Ok(success),
            Err(e) if !e.is_std() => self.x_end_build(true, if erase { None } else { Some(e) }),
            Err(e) => {
                let ex = CException::new(file!(), line!(), "CException", CException::eUnknown, e.what()).code_string("eUnknown");
                self.x_end_build(true, if erase { None } else { Some(ex) })
            }
        }
    }

    fn x_end_build(&mut self, erase: bool, close_exception: Option<CException>) -> Result<bool, CException> {
        let mut success = true;

        let mut vols = Vec::new();
        let mut files = Vec::new();

        self.m_OutputDb.list_volumes(&mut vols);
        self.m_OutputDb.list_files(&mut files)?;

        LOG!(self, "");

        debug_assert!(vols.is_empty() == files.is_empty());

        if vols.is_empty() {
            LOG!(self, "No volumes were created.");
            success = false;
        } else {
            for iterf in &files {
                if erase {
                    CFile::new(iterf).remove();
                }
            }
        }

        LOG!(self, "");

        if let Some(e) = close_exception {
            let msg = e.get_msg().clone();
            return Err(e.rethrow(file!(), line!(), "CWriteDBException", CWriteDBException::eArgErr, "eArgErr", msg));
        }

        Ok(success)
    }

    /// Store linkouts, membership bits and leaf taxids in the deflines. (The original no longer sets linkouts.)
    fn x_set_link_and_mbit(&mut self, headers: &mut CBlast_def_line_set) {
        let mut keys = Vec::new();

        for defline in headers.iter_mut() {
            get_defline_keys(defline, &mut keys);

            s_set_defline_bits(defline, &self.m_Id2Mbits, self.m_KeepMbits, true, &keys);
            s_set_defline_leafs(defline, &self.m_Id2Leafs, self.m_KeepLeafs, &keys);
        }
    }

    /// Set the maximum size of database component files.
    pub fn set_max_file_size(&mut self, max_file_size: u64) {
        self.m_OutputDb.set_max_file_size(max_file_size);
    }

    /// Define a masking algorithm. Returns its id.
    pub fn register_masking_algorithm(&mut self, program: EBlast_filter_program, options: &string, name: &string) -> Result<i32, CException> {
        self.m_OutputDb.register_mask_algorithm(program, options, name)
    }

    /// Define a masking algorithm that has a string id.
    pub fn register_masking_algorithm_id(&mut self, program: &string, description: &string, options: &string) -> Result<i32, CException> {
        self.m_OutputDb.register_mask_algorithm_id(program, description, options)
    }

    /// Specify an object mapping Seq-id to subject masking data.
    pub fn set_mask_data_source(&mut self, ranges: Box<dyn IMaskDataSource>) {
        self.m_MaskData = Some(ranges);
    }
}

impl Drop for CBuildDatabase {
    fn drop(&mut self) {
        if self.m_MaskData.is_some() && !self.m_FoundMatchingMasks {
            err_post(
                eDiag_Error,
                b"No sequences matched any of the masks provided.\nPlease ensure that the -parse_seqids option is used in the\nfiltering program as well as makeblastdb.",
            );
        }
        if !self.m_Taxids.has_ever_fixed_id() {
            err_post(eDiag_Error, b"No sequences matched any of the taxids provided.");
        }
    }
}

fn s_set_defline_leafs(defline: &mut CBlast_def_line, leafs: &TIdToLeafs, keep_old: bool, keys: &[string]) {
    let mut found = false;
    let mut taxids = TTaxIds::new();

    for key in keys {
        if !key.is_empty()
            && let Some(item) = leafs.get(key)
        {
            found = true;
            taxids.extend(item.iter().copied());
        }
    }

    let mut tv = TTaxIds::new();
    if found {
        if keep_old {
            tv.extend(defline.get_leaf_tax_ids());
        }
        tv.extend(taxids);
        defline.set_leaf_tax_ids(&tv);
    } else if !keep_old {
        defline.set_leaf_tax_ids(&tv);
    }
}

fn s_set_defline_bits(defline: &mut CBlast_def_line, bitmap: &TIdToBits, keep_old: bool, is_memb: bool, keys: &[string]) {
    let mut found = false;
    let mut value = 0;

    for key in keys {
        if key.is_empty() {
            continue;
        }

        if let Some(item) = bitmap.get(key) {
            found = true;
            value |= item;
        }
    }

    let field = if is_memb { &mut defline.memberships } else { &mut defline.links };
    if found {
        let linkv = field.get_or_insert_default();

        if !keep_old {
            linkv.clear();
        }

        if linkv.is_empty() {
            linkv.push(value);
        } else {
            linkv[0] |= value;
        }
    } else if !keep_old {
        *field = None;
    }
}
