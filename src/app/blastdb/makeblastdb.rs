//! app/blastdb/makeblastdb: command line tool to create BLAST databases.
//!
//! The options `-verbose` and `-limit_defline` of the original's debug version are left out. Titles of ASN.1 sequences
//! that would be made from features are an error, see `objmgr/util/create_defline`. As in the original, only sequences of the
//! first object of an ASN.1 file that has any are written.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use blast_rs::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use blast_rs::algo::blast::api::version::blast_version_print;
use blast_rs::algo::blast::blastinput::blast_input_aux::CArgAllowValuesGreaterThanOrEqual;
use blast_rs::algo::blast::blastinput::cmdline_flags::{kArgDbTitle, kArgDbType};
use blast_rs::app::blast::blast_app_util::catch_all;
use blast_rs::app::blastdb::masked_range_set::CMaskedRangeSet;
use blast_rs::corelib::ncbiapp::{CAppSetup, CNcbiApplication, CNcbiApplicationAPI, app_main};
use blast_rs::corelib::ncbiargs::*;
use blast_rs::corelib::ncbiargs::{EDependency::*, EType::*};
use blast_rs::corelib::ncbidiag::*;
use blast_rs::corelib::ncbiexpt::CException;
use blast_rs::corelib::ncbifile::{CDirEntry, CFile};
use blast_rs::corelib::ncbiobj::deref;
use blast_rs::corelib::ncbistr::NStr;
use blast_rs::corelib::ncbistr_utf8::EEncoding;
use blast_rs::corelib::ncbistre::{CIOException, CNcbiIstream, CNcbiIstreamRef, CNcbiOfstream, CNcbiOstream};
use blast_rs::corelib::ncbitime::{CStopWatch, EStart};
use blast_rs::corelib::string;
use blast_rs::objects::blastdb::eBlast_filter_program_other;
use blast_rs::objects::*;
use blast_rs::objmgr::bioseq_handle::CBioseq_Handle;
use blast_rs::objmgr::object_manager::CObjectManager;
use blast_rs::objmgr::scope::CScope;
use blast_rs::objmgr::util::create_defline::generate_defline;
use blast_rs::objtools::blast::seqdb_reader::r#impl::seqdbgeneral::CSeqDB_Substring;
use blast_rs::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType, TSequenceRanges};
use blast_rs::objtools::blast::seqdb_reader::seqdbblob::CBlastDbBlob;
use blast_rs::objtools::blast::seqdb_reader::seqdbcommon::*;
use blast_rs::objtools::blast::seqdb_writer::build_db::*;
use blast_rs::objtools::blast::seqdb_writer::multisource_util::{TIdToLeafs, TLinkoutMap};
use blast_rs::objtools::blast::seqdb_writer::taxid_set::{CTaxIdSet, kTaxIdNotSet};
use blast_rs::objtools::blast::seqdb_writer::writedb::{CMaskedRangesVector, CWriteDB};
use blast_rs::serial::{CSerialException, CSerialObject};
use blast_rs::serial::objistrasn::CObjectIStreamAsn;
use blast_rs::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use blast_rs::serial::objostrjson::CObjectOStreamJson;
use blast_rs::util::compress::stream_util::{EMethod, decompress_istream};
use blast_rs::util::format_guess::{CFormatGuess, EFormat};
use blast_rs::{NCBI_THROW, STR};
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::ffi::OsStr;
use std::fs::File;
use std::os::unix::ffi::OsStrExt;
use std::rc::Rc;
use std::sync::Arc;

/// `blast::CInvalidDataException`
struct CInvalidDataException;
impl CInvalidDataException {
    const eInvalidInput: i32 = 0;
}

/// Supported input formats
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum ESupportedInputFormats {
    eFasta,
    eBinaryASN,
    eTextASN,
    eBlastDb,
    eUnsupported,
}
use ESupportedInputFormats::*;

/// The main application class
struct CMakeBlastDBApp {
    /// The database being created.
    m_DB: Option<CBuildDatabase>,
    /// Log file
    m_LogFile: CNcbiOstream,
    /// Set of all masked ranges.
    m_Ranges: Option<Rc<RefCell<CMaskedRangeSet>>>,
    /// Are we modifying an existing database?
    m_IsModifyMode: bool,
    /// Whether unverified sequences of ASN.1 input are left out
    m_SkipUnver: bool,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

/// What a stream has left, for reading several objects from it
struct SObjects {
    m_Data: Vec<u8>,
    m_Pos: usize,
    /// the stream failed after these data
    m_Bad: bool,
}

impl SObjects {
    fn new(file: &mut CNcbiIstream) -> Self {
        SObjects { m_Data: file.read_rest(), m_Pos: 0, m_Bad: file.bad() }
    }
}

/// Reads an object defined in a NCBI ASN.1 spec from a stream in multiple formats: binary and text ASN.1
fn s_read_object<TObj: CSerialObject>(file: &mut SObjects, fmt: EFormat, msg: &[u8]) -> Result<TObj, CException> {
    let bad = file.m_Bad;
    match x_read_object(file, fmt, msg) {
        // `CIStreamBuffer::FillBuffer`
        Err(e) if bad && (e.is_a("CEofException") || e.is("CSerialException", CSerialException::eEOF)) => NCBI_THROW!(CIOException, eRead, "read fault"),
        r => r,
    }
}

fn x_read_object<TObj: CSerialObject>(file: &mut SObjects, fmt: EFormat, msg: &[u8]) -> Result<TObj, CException> {
    let data = &file.m_Data[file.m_Pos..];
    match fmt {
        EFormat::eBinaryASN => {
            if data.is_empty() {
                return Err(CException::new(file!(), line!(), "CEofException", 0, b"end of file".to_vec()));
            }
            let mut is = CObjectIStreamAsnBinary::new(data, eFNP_Default);
            let obj = is.read()?;
            file.m_Pos += is.get_stream_pos();
            Ok(obj)
        }
        EFormat::eTextASN => {
            let mut is = CObjectIStreamAsn::new(data, eFNP_Default);
            let obj = is.read()?;
            file.m_Pos += is.get_stream_pos();
            Ok(obj)
        }
        _ => NCBI_THROW!(CInvalidDataException, eInvalidInput, STR!("Unknown encoding for ", msg)),
    }
}

/// Command line flag to represent the input
const kInput: &str = "in";
/// Defines token separators when multiple inputs are present
const kInputSeparators: &[u8] = b" ";
/// Command line flag to represent the output
const kOutput: &str = "out";

/// Converts a `u64` into a human readable string, as the original does: its loop doesn't stop at the right modifier.
fn uint8_to_string_data_size(mut v: u64, minprec: u32) -> string {
    const kMods: &[u8] = b"KMGTPEZY";

    for _ in kMods {
        if v < minprec as u64 * 1024 {
            v /= 1024;
        }
    }
    // the modifier after the last one is nothing
    format!("{v}B").into_bytes()
}

/// The taxid of the closest entry with a source or an organism; `parents` are the descriptions of the entries around the
/// sequence, its own first.
fn s_get_tax_id(parents: &[Option<&CSeq_descr>]) -> TTaxId {
    for descr in parents.iter().flatten() {
        for desc in descr.iter() {
            match desc {
                CSeqdesc::e_Source(source) => return source.org.get_tax_id(),
                CSeqdesc::e_Org(org) => return org.get_tax_id(),
                _ => {}
            }
        }
    }
    0
}

/// One sequence of an entry
struct SBioseq {
    m_Handle: CBioseq_Handle,
    m_Skipped: bool,
    m_TaxId: TTaxId,
}

/// Interface to a source of Bioseqs: a Seq-entry or Bioseq-set in ASN.1
struct CSeqEntrySource {
    m_bio: std::vec::IntoIter<SBioseq>,
    m_SkipUnver: bool,
}

impl CSeqEntrySource {
    fn is_unverified(descr: &Option<CSeq_descr>) -> bool {
        // Return true if any instance of a User-object of type "Unverified" is found.
        descr.iter().flat_map(|d| d.iter()).any(|dai| matches!(dai, CSeqdesc::e_User(du) if matches!(&du.type_, CObject_id::e_Str(str) if NStr::equal_nocase(str, b"Unverified"))))
    }

    fn new(is: &mut SObjects, fmt: EFormat, skip_unver: bool) -> Result<Self, CException> {
        let mut r = CSeqEntrySource { m_bio: vec![].into_iter(), m_SkipUnver: skip_unver };
        // Skip any leading whitespace. The first non-whitespace character tells what the object is.
        while matches!(is.m_Data.get(is.m_Pos), Some(b' ' | b'\t' | b'\n' | b'\r')) {
            is.m_Pos += 1;
        }
        let Some(&ch) = is.m_Data.get(is.m_Pos) else {
            return Ok(r);
        };

        // If first char is 'B' (text) or '0' (binary), it's a Bioseq-set, else it's a Seq-entry.
        let entry = Arc::new(if ch == b'B' || ch == b'0' { CSeq_entry::e_Set(s_read_object(is, fmt, b"bioseq")?) } else { s_read_object::<CSeq_entry>(is, fmt, b"bioseq")? });

        let scope = CScope::new();
        let handles = scope.add_top_level_seq_entry(&entry, CObjectManager::kPriority_Default)?;

        // The sequences are in the same order as the handles.
        let mut info = Vec::new();
        Self::x_collect(&entry, false, &mut Vec::new(), &mut info);
        let bio: Vec<_> = handles.into_iter().zip(info).map(|(m_Handle, (m_Skipped, m_TaxId))| SBioseq { m_Handle, m_Skipped, m_TaxId }).collect();
        r.m_bio = bio.into_iter();
        Ok(r)
    }

    /// Whether to skip each sequence, and its taxid from the entries around it. In a nuc-prot set that is unverified, all are.
    fn x_collect<'a>(entry: &'a CSeq_entry, skipped: bool, parents: &mut Vec<Option<&'a CSeq_descr>>, info: &mut Vec<(bool, TTaxId)>) {
        match entry {
            CSeq_entry::e_Seq(bio) => {
                parents.insert(0, bio.descr.as_ref());
                info.push((skipped || Self::is_unverified(&bio.descr), s_get_tax_id(parents)));
                parents.remove(0);
            }
            CSeq_entry::e_Set(set) => {
                let skipped = skipped || (set.class == Some(CBioseq_set::eClass_nuc_prot) && Self::is_unverified(&set.descr));
                parents.insert(0, set.descr.as_ref());
                for sub in &set.seq_set {
                    Self::x_collect(sub, skipped, parents, info);
                }
                parents.remove(0);
            }
            _ => {}
        }
    }
}

impl IBioseqSource for CSeqEntrySource {
    fn get_next(&mut self) -> Result<Option<Arc<CBioseq>>, CException> {
        let next = loop {
            match self.m_bio.next() {
                None => return Ok(None),
                Some(bio) if self.m_SkipUnver && bio.m_Skipped => {}
                Some(bio) => break bio,
            }
        };
        let mut bio = next.m_Handle.get_complete_bioseq().clone();

        // The flag fUseAutoDef of the original isn't used by its generator.
        let title = generate_defline(&next.m_Handle, 0)?;
        let descr = bio.descr.get_or_insert_default();
        let mut has_title = false;
        for i in descr.iter_mut() {
            if let CSeqdesc::e_Title(old_title) = i {
                has_title = true;
                *old_title = title.clone();
            }
        }
        if !has_title {
            descr.push(CSeqdesc::e_Title(title));
        }

        // If the sequence has no taxid, look for one in the entries around it.
        if bio.get_tax_id() == 0 && next.m_TaxId != 0 {
            let mut org = COrg_ref::default();
            org.set_tax_id(next.m_TaxId);
            bio.descr.get_or_insert_default().push(CSeqdesc::e_Org(org));
        }

        Ok(Some(Arc::new(bio)))
    }
}

/// `std::mt19937`
struct mt19937 {
    m_x: [u32; 624],
    m_i: usize,
}

impl mt19937 {
    fn new(sd: u32) -> Self {
        let mut x = [sd; 624];
        for i in 1..624 {
            x[i] = 1812433253u32.wrapping_mul(x[i - 1] ^ (x[i - 1] >> 30)).wrapping_add(i as u32);
        }
        mt19937 { m_x: x, m_i: 0 }
    }

    fn get(&mut self) -> u32 {
        let (x, i) = (&mut self.m_x, self.m_i);
        let j = (i + 1) % 624;
        let y = (x[i] & 0x8000_0000) | (x[j] & 0x7fff_ffff);
        x[i] = x[(i + 397) % 624] ^ (y >> 1) ^ if y & 1 != 0 { 0x9908_b0df } else { 0 };
        let mut z = x[i] ^ (x[i] >> 11);
        self.m_i = j;
        z ^= (z << 7) & 0x9d2c_5680;
        z ^= (z << 15) & 0xefc6_0000;
        z ^ (z >> 18)
    }

    /// `std::shuffle` as libc++ does it
    fn shuffle<T>(&mut self, v: &mut [T]) {
        for first in 0..v.len().saturating_sub(1) {
            // a random number from 0 to the distance to the last one
            let range = (v.len() - first) as u32;
            let bits = (range - 1).checked_ilog2().map_or(0, |b| b + 1);
            let i = loop {
                let u = if bits == 0 { 0 } else { self.get() & (u32::MAX >> (32 - bits)) };
                if u < range {
                    break u as usize;
                }
            };
            v.swap(first, first + i);
        }
    }
}

/// Raw sequence source: a BLAST database
struct CRawSeqDBSource {
    m_Source: CSeqDB,
    m_Sequence: *const u8,
    m_Oid: i32,
    m_RandomOids: Vec<i32>,
    m_Blobs: Vec<CBlastDbBlob>,
    m_ColumnIds: Vec<i32>,
    m_ColumnNames: Vec<string>,
    m_MaskIds: Vec<i32>,
    m_MaskIdMap: BTreeMap<i32, i32>,
}

impl Drop for CRawSeqDBSource {
    fn drop(&mut self) {
        if !self.m_Sequence.is_null() {
            self.m_Source.ret_sequence(&mut self.m_Sequence);
        }
    }
}

impl CRawSeqDBSource {
    fn new(name: &string, protein: bool, outdb: &mut CBuildDatabase, randomize: bool) -> Result<Self, CException> {
        let seqtype = if protein { ESeqType::eProtein } else { ESeqType::eNucleotide };
        let source = CSeqDB::new(name, seqtype, None, None)?;

        // Process mask meta data
        let mut mask_ids = Vec::new();
        let mut mask_id_map = BTreeMap::new();
        source.get_available_mask_algorithms(&mut mask_ids)?;
        for &algo_id in &mask_ids {
            let mut algo = Default::default();
            let (mut algo_opts, mut algo_name) = (string::new(), string::new());
            source.get_mask_algorithm_details_program(algo_id, &mut algo, &mut algo_name, &mut algo_opts)?;
            if algo != eBlast_filter_program_other {
                algo_name.extend_from_slice(algo_id.to_string().as_bytes());
            }
            mask_id_map.insert(algo_id, outdb.register_masking_algorithm(algo, &algo_opts, &algo_name)?);
        }

        // Process columns
        let mut column_names = Vec::new();
        let mut column_ids = Vec::new();
        source.list_columns(&mut column_names)?;
        for name in &column_names {
            column_ids.push(source.get_column_id(name)?);
        }

        let mut random_oids = Vec::new();
        if randomize {
            let num_oids = source.get_num_oids();
            let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs());
            let mut rng = mt19937::new(now as u32);
            let mut i = 0;
            while source.check_or_find_oid(&mut i)? {
                random_oids.push(i);
                i += 1;
            }
            rng.shuffle(&mut random_oids);
            random_oids.push(num_oids);
        }

        Ok(CRawSeqDBSource {
            m_Source: source,
            m_Sequence: std::ptr::null(),
            m_Oid: 0,
            m_RandomOids: random_oids,
            m_Blobs: Vec::new(),
            m_ColumnIds: column_ids,
            m_ColumnNames: column_names,
            m_MaskIds: mask_ids,
            m_MaskIdMap: mask_id_map,
        })
    }
}

impl IRawSequenceSource for CRawSeqDBSource {
    fn get_next<'a>(
        &'a mut self,
        sequence: &mut &'a [u8],
        ambiguities: &mut &'a [u8],
        deflines: &mut Option<CBlast_def_line_set>,
        mask_range: &mut CMaskedRangesVector,
        column_ids: &mut Vec<i32>,
        column_blobs: &mut Vec<&'a [u8]>,
    ) -> Result<bool, CException> {
        let mut oid = if self.m_RandomOids.is_empty() { self.m_Oid } else { self.m_RandomOids[self.m_Oid as usize] };
        if !self.m_Source.check_or_find_oid(&mut oid)? {
            return Ok(false);
        }

        if !self.m_Sequence.is_null() {
            self.m_Source.ret_sequence(&mut self.m_Sequence);
            self.m_Sequence = std::ptr::null();
        }

        let (mut slength, mut alength) = (0, 0);
        self.m_Source.get_raw_seq_and_ambig(oid, Some(&mut self.m_Sequence), Some(&mut slength), Some(&mut alength))?;

        // The sequence is kept until the next call, or the end.
        unsafe {
            *sequence = std::slice::from_raw_parts(self.m_Sequence, slength as usize);
            *ambiguities = std::slice::from_raw_parts(self.m_Sequence.add(slength as usize), alength as usize);
        }

        *deflines = self.m_Source.get_hdr(oid)?.map(|h| CBlast_def_line_set::clone(&h));

        // Process masks
        for algo_id in &self.m_MaskIds {
            let mut ranges = TSequenceRanges::new();
            self.m_Source.get_mask_data(oid, *algo_id, &mut ranges)?;

            let mut mask_data = SBlastDbMaskData { algorithm_id: self.m_MaskIdMap[algo_id], ..Default::default() };
            for range in ranges.iter() {
                mask_data.offsets.push((range.first, range.second));
            }
            mask_range.0.push(mask_data);
        }

        // The column IDs will be the same each time; another approach is to only send back the IDs for those columns that are non-empty.
        *column_ids = self.m_ColumnIds.clone();
        self.m_Blobs.resize_with(column_ids.len(), || CBlastDbBlob::new(0));
        for (id, blob) in column_ids.iter().zip(&mut self.m_Blobs) {
            self.m_Source.get_column_blob(*id, oid, blob)?;
        }
        column_blobs.extend(self.m_Blobs.iter().map(|b| b.str()));

        if self.m_RandomOids.is_empty() {
            self.m_Oid = oid;
        }
        self.m_Oid += 1;

        Ok(true)
    }

    fn get_column_names(&mut self, names: &mut Vec<string>) -> Result<(), CException> {
        *names = self.m_ColumnNames.clone();
        Ok(())
    }

    fn get_column_id(&mut self, name: &string) -> Result<i32, CException> {
        self.m_Source.get_column_id(name)
    }

    fn get_column_meta_data(&mut self, id: i32) -> Result<BTreeMap<string, string>, CException> {
        self.m_Source.get_column_meta_data(id).cloned()
    }
}

/// `SeqDB_SplitQuoted` with a list of `CTempString`
fn s_split_quoted(dbname: &string) -> Vec<string> {
    let mut subs = Vec::new();
    seq_db_split_quoted(dbname, &mut subs, false);
    let get_string = |s: &CSeqDB_Substring| {
        let mut r = string::new();
        unsafe { s.get_string(&mut r) };
        r
    };
    subs.iter().map(get_string).collect()
}

/// Opens an input file; one that ends with .gz, .bz2 or .zst is decompressed.
fn s_open_input(seq_file: &string) -> Result<CNcbiIstreamRef, CException> {
    let ends_with = |end: &[u8]| seq_file.len() >= end.len() && seq_file[seq_file.len() - end.len()..].eq_ignore_ascii_case(end);
    let method = if ends_with(b".gz") {
        Some(EMethod::eGZipFile)
    } else if ends_with(b".bz2") {
        Some(EMethod::eBZip2)
    } else if ends_with(b".zst") {
        Some(EMethod::eZstd)
    } else {
        None
    };
    let file = File::open(OsStr::from_bytes(seq_file));
    Ok(match (file, method) {
        (Ok(f), None) => CNcbiIstream::from_file(f),
        (Ok(f), Some(method)) => decompress_istream(f, method)?,
        (Err(_), _) => {
            let mut f = CNcbiIstream::from_string(string::new());
            // not good, as a file that can't be opened
            f.get();
            f
        }
    }
    .into())
}

impl CMakeBlastDBApp {
    fn new() -> Result<Self, CException> {
        let mut app = CMakeBlastDBApp {
            m_DB: None,
            m_LogFile: CNcbiOstream::cout().clone(),
            m_Ranges: None,
            m_IsModifyMode: false,
            m_SkipUnver: false,
            m_UsageReport: CBlastUsageReport::new()?,
            m_StopWatch: CStopWatch::new(EStart::eStart),
        };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &blast_version_print());
            app.m_UsageReport.add_param(EUsageParams::eProgram, "makeblastdb");
        }
        Ok(app)
    }

    fn db(&mut self) -> &mut CBuildDatabase {
        self.m_DB.as_mut().expect("the database is being made")
    }

    fn x_add_fasta(&mut self, data: CNcbiIstreamRef) -> Result<(), CException> {
        self.db().add_fasta(data)?;
        Ok(())
    }

    fn x_add_seq_entries(&mut self, mut data: CNcbiIstreamRef, fmt: EFormat) -> Result<(), CException> {
        let mut found = false;
        let mut objects = SObjects::new(&mut data);
        let skip_unver = self.m_SkipUnver;
        let mut add = || -> Result<(), CException> {
            while objects.m_Pos < objects.m_Data.len() {
                let mut src = CSeqEntrySource::new(&mut objects, fmt, skip_unver)?;
                found = found || self.db().add_sequences(&mut src, false)?;
            }
            Ok(())
        };
        match add() {
            Err(e) if !e.is_a("CEofException") => return Err(e),
            // end of file is harmless
            _ => {}
        }

        if !found {
            err_post(eDiag_Warning, b"No sequences written");
        }
        Ok(())
    }

    fn x_convert_to_cformat_guess_type(fmt: ESupportedInputFormats) -> EFormat {
        match fmt {
            eFasta => EFormat::eFasta,
            eBinaryASN => EFormat::eBinaryASN,
            eTextASN => EFormat::eTextASN,
            _ => EFormat::eUnknown,
        }
    }

    fn x_convert_to_supported_type(fmt: EFormat) -> ESupportedInputFormats {
        match fmt {
            EFormat::eFasta => eFasta,
            EFormat::eBinaryASN => eBinaryASN,
            EFormat::eTextASN => eTextASN,
            _ => eUnsupported,
        }
    }

    fn x_get_user_input_type_hint(args: &CArgs) -> Result<ESupportedInputFormats, CException> {
        let mut retval = eUnsupported;
        if args.get("input_type")?.has_value() {
            retval = match &args.get("input_type")?.as_string()?[..] {
                b"fasta" => eFasta,
                b"asn1_bin" => eBinaryASN,
                b"asn1_txt" => eTextASN,
                b"blastdb" => eBlastDb,
                // need to add supported type to list of constraints!
                _ => eUnsupported,
            };
        }
        Ok(retval)
    }

    /// Whether the input files are there and aren't empty; warns if they don't look like FASTA files and should
    fn x_verify_input_files_type(filenames: &[string], input_type: ESupportedInputFormats) -> Result<(), CException> {
        if eBlastDb == input_type {
            return Ok(());
        }

        // Guess the input data type
        for seq_file in filenames {
            let input_file = CFile::new(seq_file);
            if !input_file.exists() {
                NCBI_THROW!(CInvalidDataException, eInvalidInput, STR!("File ", seq_file, " does not exist"));
            }
            if input_file.get_length() == 0 {
                NCBI_THROW!(CInvalidDataException, eInvalidInput, STR!("File ", seq_file, " is empty"));
            }

            let mut data_in = s_open_input(seq_file)?;

            if input_type == eFasta && Self::x_convert_to_supported_type(Self::x_guess_file_type(&mut data_in)) != eFasta {
                let msg = STR!(
                    "\nInput file ",
                    seq_file,
                    " does NOT appear to be FASTA (processing anyway).\nAdvise validating database with 'blastdbcheck -dbtype [prot|nucl] -db ${DBNAME}'\n"
                );
                err_post(eDiag_Warning, &msg);
            }
        }
        Ok(())
    }

    fn x_guess_file_type(input: &mut CNcbiIstream) -> EFormat {
        CFormatGuess::guess_format(input, &[EFormat::eBinaryASN, EFormat::eTextASN, EFormat::eFasta])
    }

    fn x_add_sequence_data(&mut self, input: CNcbiIstreamRef, fmt: EFormat) -> Result<(), CException> {
        match fmt {
            EFormat::eFasta => self.x_add_fasta(input),
            EFormat::eTextASN | EFormat::eBinaryASN => self.x_add_seq_entries(input, fmt),
            _ => {
                let msg = STR!("Input format not supported (", CFormatGuess::get_format_name(fmt), " format). Use -input_type to specify the input type being used.");
                NCBI_THROW!(CInvalidDataException, eInvalidInput, msg)
            }
        }
    }

    fn x_process_mask_data(&mut self, args: &CArgs) -> Result<(), CException> {
        let files = args.get("mask_data")?;
        let ids = args.get("mask_id")?;
        let descs = args.get("mask_desc")?;
        let gi_names = args.get("gi_mask_name")?;

        let split = |arg: &CArgValue| -> Result<Vec<string>, CException> {
            let mut list = Vec::new();
            NStr::split(NStr::truncate_spaces(arg.as_string()?), b",", &mut list, 0)?;
            Ok(list)
        };

        if !files.has_value() {
            return Ok(());
        }

        let file_list = split(files)?;
        if file_list.is_empty() {
            NCBI_THROW!(CInvalidDataException, eInvalidInput, "mask_data option found, but no files were specified.");
        }

        let mut id_list = Vec::new();
        if ids.has_value() {
            id_list = split(ids)?;
            if file_list.len() != id_list.len() {
                NCBI_THROW!(CInvalidDataException, eInvalidInput, "the size of mask_id does not match that of mask_data.");
            }

            // make sure that mask_id is not numeric
            for id in &id_list {
                if NStr::string_to_int(id, 0, 10).is_ok() {
                    NCBI_THROW!(CInvalidDataException, eInvalidInput, "mask_id can not be numeric.");
                }
            }
        }

        let desc_list;
        if descs.has_value() {
            desc_list = split(descs)?;
            if file_list.len() != desc_list.len() {
                NCBI_THROW!(CInvalidDataException, eInvalidInput, "the size of mask_desc does not match that of mask_data.");
            }
        } else {
            desc_list = vec![string::new(); id_list.len()];
        }

        let mut gi_mask_names = Vec::new();
        if gi_names.has_value() {
            gi_mask_names = split(gi_names)?;
            if file_list.len() != gi_mask_names.len() {
                NCBI_THROW!(CInvalidDataException, eInvalidInput, "the size of gi_mask_name does not match that of mask_data.");
            }
        }

        for (i, file) in file_list.iter().enumerate() {
            if !CFile::new(file).exists() {
                err_post(eDiag_Error, &STR!("Ignoring mask file '", file, "' as it does not exist."));
                continue;
            }

            let mut mask_file = match File::open(OsStr::from_bytes(file)) {
                Ok(f) => CNcbiIstream::from_file(f),
                Err(_) => CNcbiIstream::from_string(string::new()),
            };
            let mask_file_format = CFormatGuess::guess_format(&mut mask_file, &[EFormat::eBinaryASN, EFormat::eTextASN]);
            let mut mask_file = SObjects::new(&mut mask_file);

            let mut algo_id = -1;
            loop {
                let first_obj: CBlast_db_mask_info = match s_read_object(&mut mask_file, mask_file_format, &STR!("mask data in '", file, "'")) {
                    // must be end of file
                    Err(e) if e.is_a("CEofException") => break,
                    r => r?,
                };

                if algo_id < 0 {
                    self.m_LogFile.write(STR!("Mask file: ", file, "\n"));
                    self.m_LogFile.flush();
                    let opts = &first_obj.algo_options;
                    if !id_list.is_empty() {
                        algo_id = self.db().register_masking_algorithm_id(&id_list[i], &desc_list[i], opts)?;
                    } else {
                        let prog_id = first_obj.algo_program;
                        let name = if !gi_mask_names.is_empty() { &gi_mask_names[i] } else { file };
                        algo_id = self.db().register_masking_algorithm(prog_id, opts, name)?;
                    }
                }

                let mut masks = first_obj.masks;

                loop {
                    if self.m_Ranges.is_none() && !masks.masks.is_empty() {
                        let ranges = Rc::new(RefCell::new(CMaskedRangeSet::default()));
                        self.m_Ranges = Some(ranges.clone());
                        self.db().set_mask_data_source(Box::new(ranges));
                    }

                    for iter in masks.masks {
                        let iter = Arc::new(iter);
                        let Some(seqid) = iter.get_id() else {
                            NCBI_THROW!(CInvalidDataException, eInvalidInput, "Cannot get masked range Seq-id");
                        };

                        self.m_Ranges.as_ref().unwrap().borrow_mut().insert(algo_id, seqid, &iter)?;
                    }

                    if !masks.more {
                        break;
                    }

                    masks = s_read_object::<CBlast_mask_list>(&mut mask_file, mask_file_format, b"mask data (continuation)")?;
                }
            }
        }
        Ok(())
    }

    /// Whether seqids are parsed
    fn x_should_parse_seq_ids(args: &CArgs) -> Result<bool, CException> {
        Ok(args.get("input_type")?.as_string()? != b"fasta" || args.is_set("parse_seqids"))
    }

    fn x_process_input_data(&mut self, args: &CArgs, paths: &string, is_protein: bool) -> Result<(), CException> {
        let names = s_split_quoted(paths);

        let mut leafTaxIds = TIdToLeafs::new();

        let input_fmt = Self::x_get_user_input_type_hint(args)?;
        let build_fmt = Self::x_convert_to_cformat_guess_type(input_fmt);

        if eBlastDb != input_fmt {
            if deref(names.first())? == b"-" {
                self.x_add_sequence_data(CNcbiIstream::cin().into(), build_fmt)?;
            } else {
                Self::x_verify_input_files_type(&names, input_fmt)?;
                for seq_file in &names {
                    let data_in = s_open_input(seq_file)?;
                    self.x_add_sequence_data(data_in, build_fmt)?;
                }
            }
        } else {
            let blastdb = names;
            let seqtype = if is_protein { ESeqType::eProtein } else { ESeqType::eNucleotide };

            let randomize = args.get("randomize")?.as_boolean()?;
            let mut final_blastdb = Vec::new();

            if self.m_IsModifyMode {
                let db = CSeqDB::new(&blastdb[0], seqtype, None, None)?;
                let mut paths = Vec::new();
                db.find_volume_paths(&mut paths, true);
                // if paths.size() == 1, we will happily take it to be the same case as a single volume database even though it could be an alias
                if paths.len() > 1 {
                    NCBI_THROW!(CInvalidDataException, eInvalidInput, "Modifying an alias BLAST db is currently not supported.");
                }
                final_blastdb.push(blastdb[0].clone());
            } else {
                for s in blastdb {
                    match CSeqDB::new(&s, seqtype, None, None) {
                        Err(e) if e.is_a("CSeqDBException") => err_post(eDiag_Error, &STR!("Unable to open input ", s, " as BLAST db")),
                        r => drop(r?),
                    }
                    final_blastdb.push(s);
                }
            }

            if !final_blastdb.is_empty() {
                let mut quoted = string::new();
                seq_db_combine_and_quote(&final_blastdb, &mut quoted);

                let indb = CSeqDB::new(&quoted, seqtype, None, None)?;
                let mut oid = 0;
                while indb.check_or_find_oid(&mut oid)? {
                    let hdr = indb.get_hdr(oid)?;
                    for bdl in deref(hdr.as_ref())?.iter() {
                        let leafs = bdl.get_leaf_tax_ids();
                        if !leafs.is_empty() {
                            let id = deref(bdl.seqid.first())?.as_fasta_string();
                            leafTaxIds.entry(id).or_default().extend(leafs);
                        }
                    }
                    oid += 1;
                }
                let db = self.db();
                db.set_leaf_tax_ids(&leafTaxIds, true);

                let mut raw = CRawSeqDBSource::new(&quoted, is_protein, db, randomize)?;
                db.add_sequences_raw(&mut raw)?;
            } else {
                NCBI_THROW!(CInvalidDataException, eInvalidInput, "No valid input FASTA file or BLAST db is found.");
            }
        }
        Ok(())
    }

    fn x_build_database(&mut self, args: &CArgs) -> Result<(), CException> {
        let is_env = |name: &str| std::env::var_os(name).is_some_and(|v| !v.is_empty());
        // Skip unverified sequences only if the environment variable has a value.
        self.m_SkipUnver = is_env("NCBI_MAKEBLASTDB_SKIP_UNVERIFIED_BIOSEQS");
        // Unless this has a value, look for the user objects that CFastaReader makes, for the original ids.
        let scan_bioseq_4_cfastareader_usrobj = !is_env("NCBI_MAKEBLASTDB_DONT_SCAN_BIOSEQ_FOR_CFASTAREADER_USER_OBJECTS");

        // Get arguments to the CBuildDatabase constructor.
        let is_protein = args.get(kArgDbType)?.as_string()? == b"prot";

        // 1. database name option if present
        // 2. else, kInput
        let input = args.get(kInput)?.as_string()?.clone();
        let dbname = if args.get(kOutput)?.has_value() { args.get(kOutput)?.as_string()?.clone() } else { input.clone() };

        let input_fmt = Self::x_get_user_input_type_hint(args)?;
        if input_fmt == eBlastDb && dbname == input {
            NCBI_THROW!(
                CInvalidDataException,
                eInvalidInput,
                STR!("Cannot create a BLAST database from an existing one without changing the output name, please provide a (different) database name using -", kOutput)
            );
        }
        if input_fmt != eBlastDb && args.get("randomize")?.as_boolean()? {
            NCBI_THROW!(CInvalidDataException, eInvalidInput, "Option randomize is only applicable to blastdb input type");
        }

        let mut input_files = Vec::new();
        NStr::split(&dbname, kInputSeparators, &mut input_files, 0)?;
        if dbname == b"-" || input_files.len() > 1 {
            NCBI_THROW!(CInvalidDataException, eInvalidInput, STR!("Please provide a database name using -", kOutput));
        }

        if input == dbname {
            self.m_IsModifyMode = true;
        }

        // 1. title option if present
        // 2. otherwise, kInput
        let has_title = args.get(kArgDbTitle)?.has_value();
        let mut title = if has_title { args.get(kArgDbTitle)?.as_string()?.clone() } else { input.clone() };
        if !has_title && input_fmt == eBlastDb {
            let names = s_split_quoted(&input);
            if names.len() > 1 {
                NCBI_THROW!(CInvalidDataException, eInvalidInput, "Please provide a title using -title");
            }
            let dbhandle = CSeqDB::new(deref(names.first())?, if is_protein { ESeqType::eProtein } else { ESeqType::eNucleotide }, None, None)?;
            title = dbhandle.get_title()?;
        }

        // Title can't be "-"
        if title == b"-" {
            NCBI_THROW!(CInvalidDataException, eInvalidInput, "Please provide a title using -title");
        }

        // N.B.: Source database(s) in the current working directory will be used even if BLASTDB is defined.
        if args.get("logfile")?.has_value() {
            self.m_LogFile = args.get("logfile")?.as_output_file(0)?;
        }

        let parse_seqids = Self::x_should_parse_seq_ids(args)?;
        let hash_index = args.is_set("hash_index");
        let use_gi_mask = args.is_set("gi_mask");

        let mut indexing = CWriteDB::eNoIndex;
        indexing |= if hash_index { CWriteDB::eAddHash } else { 0 };
        indexing |= if parse_seqids { CWriteDB::eFullIndex } else { 0 };

        let long_seqids = CNcbiApplicationAPI::instance().is_some_and(|app| app.get_config().get(b"BLAST", b"LONG_SEQID") == b"1");

        let dbver = args.get("blastdb_version")?.as_integer()? as EBlastDbVersion;
        let limit_defline = false;

        let mut oid_masks = 0;
        if args.is_set("oid_masks") {
            oid_masks = args.get("oid_masks")?.as_integer()? as u64;
        }
        self.m_DB = Some(CBuildDatabase::new_indexing(
            &dbname,
            &title,
            is_protein,
            indexing,
            use_gi_mask,
            &self.m_LogFile,
            long_seqids,
            dbver,
            limit_defline,
            oid_masks,
            scan_bioseq_4_cfastareader_usrobj,
        )?);

        // Should we keep the linkout and membership bits?  Yes.
        // Create empty linkout bit table in order to call these methods; however, in the future it would probably be good to populate this from a user provided option as multisource does.
        let no_bits = TLinkoutMap::new();
        self.db().set_memb_bits(&no_bits, true)?;

        // Max file size
        let bytes = NStr::string_to_uint8_data_size(args.get("max_file_sz")?.as_string()?, 0)?;
        const MAX_VOL_FILE_SIZE: u64 = 0x100000000;
        if bytes >= MAX_VOL_FILE_SIZE {
            NCBI_THROW!(CInvalidDataException, eInvalidInput, "max_file_sz must be < 4 GiB");
        }
        self.m_LogFile.write(STR!("Maximum file size: ", uint8_to_string_data_size(bytes, 10), "\n"));
        self.m_LogFile.flush();

        self.db().set_max_file_size(bytes);

        if args.get("taxid")?.has_value() {
            let taxids = CTaxIdSet::new(args.get("taxid")?.as_integer()? as TTaxId);
            self.db().set_taxids(taxids);
        } else if args.get("taxid_map")?.has_value() {
            let mut taxids = CTaxIdSet::new(kTaxIdNotSet);
            taxids.set_mapping_from_file(&mut *args.get("taxid_map")?.as_input_file()?)?;
            self.db().set_taxids(taxids);
        }

        self.x_process_mask_data(args)?;
        self.x_process_input_data(args, &input, is_protein)?;
        let success = self.db().end_build(false)?;
        if success {
            let new_db = self.db().get_output_db_name().clone();
            let t = if is_protein { ESeqType::eProtein } else { ESeqType::eNucleotide };
            let sdb = CSeqDB::new(&new_db, t, None, None)?;
            let mut output_prefix = if args.is_set("metadata_output_prefix") { args.get("metadata_output_prefix")?.as_string()?.clone() } else { string::new() };
            if output_prefix.last().is_some_and(|&c| c != CDirEntry::get_path_separator()) {
                output_prefix.push(CDirEntry::get_path_separator());
            }
            let m = sdb.get_db_meta_data(&output_prefix)?;
            let mut extn = string::new();
            seq_db_get_metadata_file_extension(is_protein, &mut extn);
            let metadata_filename = STR!(new_db, ".", extn);
            let mut out = CNcbiOfstream::new(&metadata_filename);
            let mut json_out = CObjectOStreamJson::new();
            json_out.set_default_string_encoding(EEncoding::eEncoding_Ascii);
            json_out.preserve_key_names();
            json_out.write_object(&m)?;
            out.write(&json_out.into_bytes());
            out.write(b"\n");
            out.close();
        }
        Ok(())
    }

    fn x_add_cmd_options(&mut self, args: &CArgs) -> Result<(), CException> {
        let report = &mut self.m_UsageReport;
        if args.get("input_type")?.has_value() {
            report.add_param(EUsageParams::eInputType, args.get("input_type")?.as_string()?);
        }
        if args.get(kArgDbType)?.has_value() {
            report.add_param(EUsageParams::eSeqType, args.get(kArgDbType)?.as_string()?);
        }
        if args.get("taxid")?.has_value() || args.get("taxid_map")?.has_value() {
            report.add_param(EUsageParams::eTaxIdList, &true);
        }
        if args.get("parse_seqids")?.has_value() {
            report.add_param(EUsageParams::eParseSeqIDs, &args.get("parse_seqids")?.as_boolean()?);
        }
        if args.get("gi_mask")?.has_value() {
            report.add_param(EUsageParams::eGIList, &true);
        } else if args.get("mask_data")?.has_value() {
            report.add_param(EUsageParams::eMaskAlgo, &true);
        }
        Ok(())
    }
}

impl Drop for CMakeBlastDBApp {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed());
    }
}

impl CNcbiApplication for CMakeBlastDBApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), STR!("Application to create BLAST databases, version ", blast_version_print()), 78);

        let dflt = STR!("Default = input file name provided to -", kInput, " argument");

        arg_desc.set_current_group("Input options");
        arg_desc.add_default_key(kInput, "input_file", "Input file/database name", eInputFile, "-")?;
        arg_desc.add_default_key("input_type", "type", "Type of the data specified in input_file", eString, "fasta")?;
        arg_desc.set_constraint("input_type", CArgAllow_Strings::new(&["fasta", "blastdb", "asn1_bin", "asn1_txt"]))?;

        arg_desc.add_key(kArgDbType, "molecule_type", "Molecule type of target db", eString, 0)?;
        arg_desc.set_constraint(kArgDbType, CArgAllow_Strings::new(&["nucl", "prot"]))?;

        arg_desc.set_current_group("Configuration options");
        arg_desc.add_optional_key(kArgDbTitle, "database_title", STR!("Title for BLAST database\n", dflt), eString)?;

        arg_desc.add_flag("parse_seqids", "Option to parse seqid for FASTA input if set, for all other input types seqids are parsed automatically", true)?;

        arg_desc.add_flag("hash_index", "Create index of sequence hash values.", true)?;

        arg_desc.add_flag_flags("randomize", "Randomize input db seqs", true, CArgDescriptions::fHidden)?;

        arg_desc.set_current_group("Sequence masking options");
        arg_desc.add_optional_key(
            "mask_data",
            "mask_data_files",
            "Comma-separated list of input files containing masking data as produced by NCBI masking applications (e.g. dustmasker, segmasker, windowmasker)",
            eString,
        )?;

        arg_desc.add_optional_key("mask_id", "mask_algo_ids", "Comma-separated list of strings to uniquely identify the masking algorithm", eString)?;

        arg_desc.add_optional_key("mask_desc", "mask_algo_descriptions", "Comma-separated list of free form strings to describe the masking algorithm details", eString)?;

        arg_desc.set_dependency("mask_id", eRequires, "mask_data");
        arg_desc.set_dependency("mask_desc", eRequires, "mask_id");

        arg_desc.add_flag("gi_mask", "Create GI indexed masking data.", true)?;
        arg_desc.set_dependency("gi_mask", eExcludes, "mask_id");
        arg_desc.set_dependency("gi_mask", eRequires, "parse_seqids");

        arg_desc.add_optional_key("gi_mask_name", "gi_based_mask_names", "Comma-separated list of masking data output files.", eString)?;
        arg_desc.set_dependency("gi_mask_name", eRequires, "mask_data");
        arg_desc.set_dependency("gi_mask_name", eRequires, "gi_mask");

        arg_desc.set_current_group("Output options");
        arg_desc.add_optional_key(
            kOutput,
            "database_name",
            STR!("Name of BLAST database to be created\n", dflt, "Required if multiple file(s)/database(s) are provided as input"),
            eString,
        )?;
        arg_desc.add_default_key("blastdb_version", "version", "Version of BLAST database to be created", eInteger, eBDB_Version5.to_string())?;
        arg_desc.set_constraint("blastdb_version", CArgAllow_Integers::new(eBDB_Version4 as i32, eBDB_Version5 as i32))?;
        arg_desc.add_default_key("max_file_sz", "number_of_bytes", "Maximum file size for BLAST database files", eString, "3GB")?;
        arg_desc.add_optional_key("metadata_output_prefix", "", "Path prefix for location of database files in metadata", eString)?;
        arg_desc.add_optional_key_flags("logfile", "File_Name", "File to which the program log should be redirected", eOutputFile, CArgDescriptions::fAppend)?;

        arg_desc.set_current_group("Taxonomy options");
        arg_desc.add_optional_key("taxid", "TaxID", "Taxonomy ID to assign to all sequences", eInteger)?;
        arg_desc.set_constraint("taxid", CArgAllowValuesGreaterThanOrEqual::new(0))?;
        arg_desc.set_dependency("taxid", eExcludes, "taxid_map");

        arg_desc.add_optional_key("taxid_map", "TaxIDMapFile", "Text file mapping sequence IDs to taxonomy IDs.\nFormat:<SequenceId> <TaxonomyId><newline>", eInputFile)?;
        arg_desc.set_dependency("taxid_map", eRequires, "parse_seqids");

        arg_desc.add_optional_key("oid_masks", "oid_masks", "0x01 Exclude Model", eInteger)?;

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        // Allow the fasta reader to complain on invalid sequence input
        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"makeblastdb");
        let mut status = 0;
        if let Err(e) = self.x_build_database(args) {
            catch_all(&e, &mut status);
        }
        self.x_add_cmd_options(args)?;
        self.m_UsageReport.add_param(EUsageParams::eExitStatus, &status);
        Ok(status)
    }
}

fn main() {
    // the application is dropped before the exit, and the database with it
    let status = {
        let mut app = CMakeBlastDBApp::new().expect("the application");
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
