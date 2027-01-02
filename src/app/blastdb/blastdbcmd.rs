//! app/blastdb/blastdbcmd: command line tool to examine the contents of BLAST databases.
//!
//! The help doesn't have the formats %n, %d and %b, which only the original's debug version names; they work, as there.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::blast_input::CInputException;
use crate::algo::blast::blastinput::blast_input_aux::{CArgAllowValuesGreaterThanOrEqual, parse_sequence_range_open_end};
use crate::algo::blast::blastinput::cmdline_flags::{kArgDb, kArgDbType, kArgNoTaxIdExpansion, kArgOutput, kArgTaxIdList, kArgTaxIdListFile};
use crate::app::blast::blast_app_util::catch_all;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, CNcbiApplicationAPI, app_main};
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiargs::{EDependency::*, EType::*};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CDirEntry;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistr_utf8::EEncoding;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiOstream, ncbi_getline_eol};
use ncbi_toolkit::corelib::ncbitime::{CStopWatch, EStart};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::blast::blastdb_format::blastdb_formatter::CBlastDbFormatter;
use ncbi_toolkit::objtools::blast::blastdb_format::invalid_data_exception::CInvalidDataException;
use ncbi_toolkit::objtools::blast::blastdb_format::seq_formatter::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::r#impl::seqdbtax::CSeqDBTaxInfo;
use ncbi_toolkit::objtools::blast::seqdb_reader::itax4blast::ITaxonomy4Blast;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType, find_blast_dbs, parse_molecule_type_string};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::tax4blastsqlite::CTaxonomy4BlastSQLite;
use ncbi_toolkit::serial::objostrjson::CObjectOStreamJson;
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::sync::Arc;

const NA: &[u8] = b"N/A";

/// The application class
struct CBlastDBCmdApp {
    /// Handle to BLAST database
    m_BlastDb: Option<CSeqDB>,
    /// Is the database protein
    m_DbIsProtein: bool,
    /// output is FASTA
    m_FASTA: bool,
    /// output is ASN.1 bioseq
    m_Asn1Bioseq: bool,
    /// should we find duplicate entries?
    m_GetDuplicates: bool,
    /// should we output target sequence only?
    m_TargetOnly: bool,

    /// FASTA, sequence formatter config
    m_Config: CBlastDB_FormatterConfig,

    m_TaxIdList: BTreeSet<TTaxId>,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

fn find(s: &[u8], what: &[u8]) -> Option<usize> {
    s.windows(what.len()).position(|w| w == what)
}

/// `NcbiGetlineEOL` in a loop `while (input)`: the next line that isn't empty
fn s_next_line(input: &mut CNcbiIstream) -> Result<Option<string>, CException> {
    let mut line = string::new();
    while !input.fail() {
        ncbi_getline_eol(input, &mut line);
        input.check_failure()?;
        if !line.is_empty() {
            return Ok(Some(line));
        }
    }
    Ok(None)
}

fn s_pre_process_accessions_for_dbv5(id: &string) -> string {
    if (id.contains(&b'|') || id.contains(&b'_'))
        && let Ok(seqid) = CSeq_id::from_string(id, CSeq_id::fParse_RawText | CSeq_id::fParse_AnyLocal | CSeq_id::fParse_PartialOK) {
            return match seqid {
                CSeq_id::e_Pir(_) | CSeq_id::e_Prf(_) => seqid.as_fasta_string(),
                CSeq_id::e_Pdb(_) => seqid.get_seq_id_string(false),
                _ => seqid.get_seq_id_string(true),
            };
        }
    id.to_ascii_uppercase()
}

fn s_is_mask_algo_id_valid(blastdb: &CSeqDB, id: i32) -> Result<bool, CException> {
    if id >= 0 {
        let invalid_algo_ids = blastdb.validate_mask_algorithms(&[id])?;
        if !invalid_algo_ids.is_empty() {
            err_post(eDiag_Error, format!("Invalid filtering algorithm ID: {id}").as_bytes());
            return Ok(false);
        }
    }
    Ok(true)
}

/// The fields that `CPrintTaxFields` prints
#[derive(Clone, Copy, PartialEq, Eq)]
enum ETaxField {
    eTaxID,
    eSciName,
    eCommonName,
    eSuperKingdom,
    eBlastName,
    eNumSeqs,
}
use ETaxField::*;

struct CPrintTaxFields {
    m_Out: CNcbiOstream,
    /// Vector of replacement types
    m_Fields: Vec<ETaxField>,
    /// Vector of separators
    m_Seperators: Vec<string>,
    m_NeedTaxInfoLookup: bool,
    m_NeedNumSeqs: bool,
}

impl CPrintTaxFields {
    fn new(out: CNcbiOstream, fmt: &string) -> Result<Self, CException> {
        let mut r = CPrintTaxFields { m_Out: out, m_Fields: vec![], m_Seperators: vec![], m_NeedTaxInfoLookup: false, m_NeedNumSeqs: false };
        let mut sp = string::new();
        let at = |i: usize| fmt.get(i).copied().unwrap_or(0);
        let mut i = 0;
        while i < fmt.len() {
            if fmt[i] == b'%' {
                if at(i + 1) == b'%' {
                    // remove the escape character for '%'
                    sp.push(fmt[i]);
                    i += 1;
                    continue;
                }

                i += 1;
                match at(i) {
                    b'f' => {
                        r.m_NeedTaxInfoLookup = true;
                        r.m_Seperators.push(sp.clone());
                        for field in [eTaxID, eSciName, eCommonName, eSuperKingdom, eBlastName] {
                            r.m_Fields.push(field);
                            r.m_Seperators.push(b"\t".to_vec());
                        }
                    }
                    b'T' => r.m_Fields.push(eTaxID),
                    b'S' => {
                        r.m_Fields.push(eSciName);
                        r.m_NeedTaxInfoLookup = true;
                    }
                    b'L' => {
                        r.m_Fields.push(eCommonName);
                        r.m_NeedTaxInfoLookup = true;
                    }
                    b'K' => {
                        r.m_Fields.push(eSuperKingdom);
                        r.m_NeedTaxInfoLookup = true;
                    }
                    b'B' => {
                        r.m_Fields.push(eBlastName);
                        r.m_NeedTaxInfoLookup = true;
                    }
                    b'n' => {
                        r.m_Fields.push(eNumSeqs);
                        r.m_NeedNumSeqs = true;
                    }
                    _ => {
                        sp.push(fmt[i - 1]);
                        sp.push(at(i));
                        i += 1;
                        continue;
                    }
                }
                r.m_Seperators.push(std::mem::take(&mut sp));
            } else {
                sp.push(fmt[i]);
            }
            i += 1;
        }
        r.m_Seperators.push(sp);

        if r.m_Fields.is_empty() {
            NCBI_THROW!(CInputException, eInvalidInput, "Invalid format options for tax_info.");
        }
        Ok(r)
    }

    fn print_entry(&mut self, t: &SSeqDBTaxInfo, num_seqs: i32) {
        for (sep, field) in self.m_Seperators.iter().zip(&self.m_Fields) {
            self.m_Out.write(sep);
            match field {
                eTaxID => self.m_Out.write(t.taxid.to_string().as_bytes()),
                eSciName => self.m_Out.write(&t.scientific_name),
                eCommonName => self.m_Out.write(&t.common_name),
                eSuperKingdom => self.m_Out.write(&t.s_kingdom),
                eBlastName => self.m_Out.write(&t.blast_name),
                eNumSeqs => self.m_Out.write(num_seqs.to_string().as_bytes()),
            };
        }
        self.m_Out.write(self.m_Seperators.last().unwrap());
        self.m_Out.write(b"\n");
    }
}

impl CBlastDBCmdApp {
    fn new() -> Result<Self, CException> {
        let mut app = CBlastDBCmdApp {
            m_BlastDb: None,
            m_DbIsProtein: false,
            m_FASTA: false,
            m_Asn1Bioseq: false,
            m_GetDuplicates: false,
            m_TargetOnly: false,
            m_Config: CBlastDB_FormatterConfig::default(),
            m_TaxIdList: BTreeSet::new(),
            m_UsageReport: CBlastUsageReport::new()?,
            m_StopWatch: CStopWatch::new(EStart::eStart),
        };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
            app.m_UsageReport.add_param(EUsageParams::eProgram, "blastdbcmd");
        }
        Ok(app)
    }

    fn x_get_oids(blastdb: &CSeqDB, id: &string, oids: &mut Vec<i32>) -> Result<bool, CException> {
        let mut acc = id.clone();
        if blastdb.get_blast_db_version() == eBDB_Version5 {
            acc = s_pre_process_accessions_for_dbv5(id);
        }
        if let Ok(num_id) = NStr::string_to_int8(&acc, 0, 10) {
            let mut gi_oid = -1;
            blastdb.gi_to_oidw_filter_check(num_id, &mut gi_oid)?;
            if gi_oid < 0 {
                blastdb.accession_to_oids(&acc, oids)?;
            } else {
                oids.push(gi_oid);
            }
        } else {
            blastdb.accession_to_oids(&acc, oids)?;
        }
        if oids.is_empty() {
            err_post(eDiag_Error, &STR!("Entry not found: ", acc));
            return Ok(false);
        }
        Ok(true)
    }

    /// Process an entry with range, strand and filter id
    fn x_process_entry(&mut self, blastdb: &CSeqDB, args: &CArgs, fmt: &mut dyn CBlastDB_Formatter) -> Result<i32, CException> {
        let mut err_found = 0;
        if args.is_set("ipg") {
            let mut oid = -1;
            blastdb.pig_to_oid(args.get("ipg")?.as_integer()?, &mut oid)?;
            fmt.write(oid, &self.m_Config, &string::new())?;
        } else if args.is_set("entry") {
            let entry = args.get("entry")?.as_string()?;

            let mut queries = Vec::new();
            if entry.contains(&b',') {
                NStr::split(entry, b",", &mut queries, 0)?;
            } else {
                queries.push(entry.clone());
            }

            for query in &queries {
                let mut oids = Vec::new();
                if Self::x_get_oids(blastdb, query, &mut oids)? {
                    for oid in oids {
                        fmt.write(oid, &self.m_Config, if self.m_TargetOnly { query } else { const { &string::new() } })?;
                    }
                } else {
                    err_found += 1;
                }
            }
            if err_found == queries.len() {
                NCBI_THROW!(CInputException, eInvalidInput, "Entry or entries not found in BLAST database");
            }
        }
        Ok((err_found != 0) as i32)
    }

    fn x_modify_config_for_batch_entry(&mut self, blastdb: &CSeqDB, format: &[u8]) -> Result<i32, CException> {
        let mut status = 0;
        if !self.m_DbIsProtein {
            self.m_Config.m_Strand = eNa_strand_plus;
        }
        self.m_Config.m_SeqRange = TSeqRange::get_empty();
        self.m_Config.m_FiltAlgoId = -1;

        if !format.is_empty() {
            let mut tmp = Vec::new();
            NStr::split(format, b" \t", &mut tmp, NStr::fSplit_MergeDelimiters | NStr::fSplit_Truncate)?;
            for tmp in &tmp {
                if tmp.contains(&b'-') {
                    if let Ok(range) = parse_sequence_range_open_end(tmp, None) {
                        self.m_Config.m_SeqRange = range;
                    }
                } else if !self.m_DbIsProtein && NStr::equal_nocase(tmp, b"minus") {
                    self.m_Config.m_Strand = eNa_strand_minus;
                } else {
                    self.m_Config.m_FiltAlgoId = NStr::string_to_non_negative_int(tmp);
                    if !s_is_mask_algo_id_valid(blastdb, self.m_Config.m_FiltAlgoId)? {
                        status = 1;
                    }
                }
            }
        }
        Ok(status)
    }

    fn x_process_tax_id_list(&mut self, blastdb: &CSeqDB, fmt: &mut dyn CBlastDB_Formatter) -> Result<i32, CException> {
        let mut oids = Vec::new();
        blastdb.tax_ids_to_oids(&mut self.m_TaxIdList, &mut oids)?;
        if oids.is_empty() {
            err_post(eDiag_Error, b"No seq found in db for taxonomy list");
            return Ok(1);
        }

        for oid in oids {
            fmt.write(oid, &self.m_Config, &string::new())?;
        }
        Ok(0)
    }

    fn x_init_blast_db_tax_id_list(&mut self, args: &CArgs) -> Result<(), CException> {
        let mut ids = Vec::new();
        if args.is_set(kArgTaxIdList) {
            NStr::split(args.get(kArgTaxIdList)?.as_string()?, b",", &mut ids, 0)?;
        } else {
            let input = args.get(kArgTaxIdListFile)?.as_input_file()?;
            while let Some(line) = s_next_line(&mut input.lock())? {
                ids.push(line);
            }
        }

        let mut tb = None;
        if !args.get(kArgNoTaxIdExpansion)?.as_boolean()? {
            match CTaxonomy4BlastSQLite::new(&string::new()) {
                Ok(t) => tb = Some(t),
                Err(e) if e.is_std() => return Err(e),
                Err(_) => log_post(
                    eDiag_Warning,
                    b"The -taxids command line option requires additional data files. Please see the section 'Taxonomic filtering for BLAST databases' in https://www.ncbi.nlm.nih.gov/books/NBK569839/ for details.",
                ),
            }
        }

        for id in &ids {
            let taxid = NStr::string_to_int(id, NStr::fAllowLeadingSpaces | NStr::fAllowTrailingSpaces, 10)?;
            self.m_TaxIdList.insert(taxid);
            if let Some(tb) = &mut tb {
                let mut descendants = Vec::new();
                tb.get_leaf_node_taxids(taxid, &mut descendants)?;
                self.m_TaxIdList.extend(descendants);
            }
        }

        let seqtype = parse_molecule_type_string(args.get(kArgDbType)?.as_string()?);
        self.m_DbIsProtein = seqtype == ESeqType::eProtein;
        self.m_TargetOnly = args.is_set("target_only");
        let taxid_list = if self.m_TargetOnly {
            let taxid_list = CSeqDBGiList::new();
            taxid_list.add_tax_ids(&self.m_TaxIdList);
            Some(Arc::new(taxid_list))
        } else {
            None
        };
        self.m_BlastDb = Some(CSeqDB::new(args.get(kArgDb)?.as_string()?, seqtype, taxid_list, None)?);
        Ok(())
    }

    /// Process batch entry with range, strand and filter id; no duplicates
    fn x_process_batch_entry_no_dup(&mut self, blastdb: &CSeqDB, args: &CArgs, fmt: &mut dyn CBlastDB_Formatter) -> Result<i32, CException> {
        let mut err_found = false;
        let input = args.get("entry_batch")?.as_input_file()?;

        let (mut ids, mut formats) = (Vec::new(), Vec::new());
        let mut oids = Vec::new();
        while let Some(line) = s_next_line(&mut input.lock())? {
            let (id, format, _) = NStr::split_in_two_flags(&line, b" \t", NStr::fSplit_MergeDelimiters | NStr::fSplit_Truncate);
            if id.is_empty() {
                continue;
            }
            ids.push(id.to_vec());
            formats.push(format.to_vec());
        }

        if blastdb.get_blast_db_version() == eBDB_Version5 {
            for id in &mut ids {
                *id = s_pre_process_accessions_for_dbv5(id);
            }
        }

        match blastdb.accessions_to_oids(&ids, &mut oids) {
            // The list has all the entries by then, as not found.
            Err(e) if e.is_a("CSeqDBException") && find(e.get_msg(), b"DB contains no accession info").is_some() => {}
            Err(e) if e.is_a("CSeqDBException") => {
                let msg = e.get_msg().clone();
                return Err(e.rethrow_same(file!(), line!(), msg));
            }
            r => r?,
        }

        for (i, id) in ids.iter().enumerate() {
            if oids[i] == kSeqDBEntryNotFound {
                if let Ok(num_id) = NStr::string_to_int8(id, 0, 10) {
                    let mut gi_oid = -1;
                    blastdb.gi_to_oidw_filter_check(num_id, &mut gi_oid)?;
                    if gi_oid >= 0 {
                        oids[i] = gi_oid;
                    }
                }
                if oids[i] == kSeqDBEntryNotFound {
                    err_found = true;
                    err_post(eDiag_Error, &STR!("Skipped ", id));
                    continue;
                }
            }

            if self.x_modify_config_for_batch_entry(blastdb, &formats[i])? != 0 {
                err_found = true;
                err_post(eDiag_Error, &STR!("Skipped ", id));
                continue;
            }

            fmt.write(oids[i], &self.m_Config, if self.m_TargetOnly { id } else { const { &string::new() } })?;
        }
        Ok(err_found as i32)
    }

    /// Process batch entry with range, strand and filter id
    fn x_process_batch_entry(&mut self, blastdb: &CSeqDB, args: &CArgs, fmt: &mut dyn CBlastDB_Formatter) -> Result<i32, CException> {
        let mut err_found = false;
        let input = args.get("entry_batch")?.as_input_file()?;

        while let Some(line) = s_next_line(&mut input.lock())? {
            let (id, format, _) = NStr::split_in_two_flags(&line, b" \t", NStr::fSplit_MergeDelimiters | NStr::fSplit_Truncate);
            if id.is_empty() {
                continue;
            }
            let id = id.to_vec();

            if self.x_modify_config_for_batch_entry(blastdb, format)? != 0 {
                err_found = true;
                err_post(eDiag_Error, &STR!("Skipped ", id));
                continue;
            }

            let mut oids = Vec::new();
            if !Self::x_get_oids(blastdb, &id, &mut oids)? {
                err_found = true;
                err_post(eDiag_Error, &STR!("Skipped ", id));
                continue;
            }

            if self.m_GetDuplicates {
                for oid in oids {
                    fmt.write(oid, &self.m_Config, &string::new())?;
                }
            } else {
                fmt.write(oids[0], &self.m_Config, if self.m_TargetOnly { &id } else { const { &string::new() } })?;
            }
        }
        Ok(err_found as i32)
    }

    /// Process batch of PIGs with range, strand and filter id
    fn x_process_batch_pig(&mut self, blastdb: &CSeqDB, args: &CArgs, fmt: &mut dyn CBlastDB_Formatter) -> Result<i32, CException> {
        let mut err_found = false;
        let input = args.get("ipg_batch")?.as_input_file()?;

        while let Some(line) = s_next_line(&mut input.lock())? {
            let (id, format, _) = NStr::split_in_two_flags(&line, b" \t", NStr::fSplit_MergeDelimiters | NStr::fSplit_Truncate);
            if id.is_empty() {
                continue;
            }

            if self.x_modify_config_for_batch_entry(blastdb, format)? != 0 {
                err_found = true;
                err_post(eDiag_Error, &STR!("Skipped IPG : ", id));
                continue;
            }

            let mut oid = -1;
            let pig = NStr::string_to_int(id, 0, 10).unwrap_or(0);
            blastdb.pig_to_oid(pig, &mut oid)?;
            if oid == -1 {
                err_found = true;
                err_post(eDiag_Error, &STR!("Skipped IPG: ", id));
                continue;
            }

            fmt.write(oid, &self.m_Config, &string::new())?;
        }
        Ok(err_found as i32)
    }

    /// Initializes the application's data members
    fn x_init_blast_db(&mut self, args: &CArgs) -> Result<(), CException> {
        let seqtype = parse_molecule_type_string(args.get(kArgDbType)?.as_string()?);
        let blastdb = CSeqDB::new(args.get(kArgDb)?.as_string()?, seqtype, None, None)?;
        self.m_DbIsProtein = blastdb.get_sequence_type()? == ESeqType::eProtein;
        self.m_BlastDb = Some(blastdb);
        Ok(())
    }

    /// Prints the BLAST database information (e.g.: handles -info command line option)
    fn x_print_blast_database_information(&self, blastdb: &CSeqDB, args: &CArgs) -> Result<(), CException> {
        let with_commas = |v: i64| NStr::int_to_string_with_commas(v);
        let kLetters = if self.m_DbIsProtein { "residues" } else { "bases" };
        let kVersion = if blastdb.get_blast_db_version() == eBDB_Version5 { "5" } else { "4" };
        let out = args.get(kArgOutput)?.as_output_file(0)?;

        // Print basic database information
        out.write(STR!("Database: ", blastdb.get_title()?, "\n\t", with_commas(blastdb.get_num_seqs() as i64), " sequences; "));
        let total = if args.is_set("exact_length") { blastdb.get_exact_total_length()? } else { blastdb.get_total_length() };
        out.write(with_commas(total as i64));
        out.write(STR!(" total ", kLetters, "\n\nDate: ", blastdb.get_date()?, "\tLongest sequence: ", with_commas(blastdb.get_max_length() as i64), " ", kLetters, "\n\n"));
        out.write(STR!("BLASTDB Version: ", kVersion, "\n"));

        // Print filtering algorithms supported
        out.write(blastdb.get_available_mask_algorithm_descriptions()?);

        // Print volume names
        let mut volumes = Vec::new();
        blastdb.find_volume_paths(&mut volumes, false);
        out.write(b"\nVolumes:\n");
        for file_name in &volumes {
            out.write(STR!("\t", file_name, "\n"));
        }
        out.flush();
        Ok(())
    }

    /// Prints the taxonomy information of the BLAST database (e.g.: handles -tax_info command line option)
    fn x_print_blast_database_tax_information(&self, blastdb: &CSeqDB, args: &CArgs) -> Result<(), CException> {
        let out = args.get(kArgOutput)?.as_output_file(0)?;
        let kFmt = args.get("outfmt")?.as_string()?;
        let mut tf = CPrintTaxFields::new(out.clone(), kFmt)?;
        let mut tax_ids = BTreeSet::new();
        blastdb.get_db_tax_ids(&mut tax_ids)?;
        out.write(format!("# of Tax IDs in Database: {}\n", tax_ids.len()).as_bytes());
        out.flush();
        for itr in &tax_ids {
            let mut info = SSeqDBTaxInfo::default();
            if tf.m_NeedTaxInfoLookup {
                CSeqDBTaxInfo::get_tax_names(*itr, &mut info)?;
                if info.taxid == 0 {
                    info.taxid = *itr;
                    info.scientific_name = NA.into();
                    info.common_name = NA.into();
                    info.blast_name = NA.into();
                    info.s_kingdom = NA.into();
                }
            } else {
                info.taxid = *itr;
            }
            let mut num_seqs = 0;
            if tf.m_NeedNumSeqs {
                let mut rv = Vec::new();
                blastdb.tax_ids_to_oids(&mut BTreeSet::from([*itr]), &mut rv)?;
                num_seqs = rv.len() as i32;
            }
            tf.print_entry(&info, num_seqs);
        }
        Ok(())
    }

    /// Initializes the search request: the output format and the configuration
    fn x_init_search_request(&mut self, blastdb: &CSeqDB, args: &CArgs) -> Result<string, CException> {
        self.m_GetDuplicates = args.is_set("get_dups");
        self.m_TargetOnly = args.is_set("target_only");

        let mut outfmt = string::new();
        if args.is_set("outfmt") {
            outfmt = args.get("outfmt")?.as_string()?.clone();
            self.m_FASTA = false;
            self.m_Asn1Bioseq = false;

            let has = |outfmt: &string, what: &[u8]| find(outfmt, what).is_some();
            // If "%f" is found within outfmt, discard everything else
            if (has(&outfmt, b"%f") && (has(&outfmt, b"%b") || has(&outfmt, b"%d"))) || (has(&outfmt, b"%b") && has(&outfmt, b"%d")) {
                NCBI_THROW!(CInputException, eInvalidInput, "The %f, %b, %d output format options cannot be specified together.");
            }

            // If "%b" is found within outfmt, discard everything else
            if has(&outfmt, b"%b") {
                outfmt = b"%b".to_vec();
                self.m_Asn1Bioseq = true;
            }

            if has(&outfmt, b"%f") {
                outfmt = b"%f".to_vec();
                self.m_FASTA = true;
            }

            // If "%d" is found within outfmt, discard everything else
            if has(&outfmt, b"%d") {
                outfmt = b"%d".to_vec();
            }

            if let Some(i) = find(&outfmt, b"%m") {
                let mut algo_id = 0i32;
                let i = i + 2;
                let mut found = false;
                while i < outfmt.len() && outfmt[i].is_ascii_digit() {
                    algo_id = algo_id.wrapping_mul(10).wrapping_add((outfmt[i] - b'0') as i32);
                    outfmt.remove(i);
                    found = true;
                }
                if !found {
                    NCBI_THROW!(CInputException, eInvalidInput, "The option '-outfmt %m' is not followed by a masking algo ID.");
                }
                self.m_Config.m_FmtAlgoId = algo_id;
                if !s_is_mask_algo_id_valid(blastdb, self.m_Config.m_FmtAlgoId)? {
                    NCBI_THROW!(CInvalidDataException, eInvalidInput, "Invalid filtering algorithm ID for outfmt %m.");
                }
            }
        }

        if args.is_set("strand") && !self.m_DbIsProtein {
            self.m_Config.m_Strand = match &args.get("strand")?.as_string()?[..] {
                b"plus" => eNa_strand_plus,
                b"minus" => eNa_strand_minus,
                _ => NCBI_THROW!(CInputException, eInvalidInput, "Both strands is not supported"),
            };
        }

        self.m_Config.m_UseCtrlA = args.is_set("ctrl_a");

        if args.is_set("mask_sequence_with") {
            let mask = args.get("mask_sequence_with")?.as_string()?;
            self.m_Config.m_FiltAlgoId = match NStr::string_to_int(mask, 0, 10) {
                Ok(id) => id,
                Err(_) => blastdb.get_mask_algorithm_id(mask)?,
            };
            if !s_is_mask_algo_id_valid(blastdb, self.m_Config.m_FiltAlgoId)? {
                NCBI_THROW!(CInvalidDataException, eInvalidInput, "Invalid filtering algorithm ID for mask_sequence_with.");
            }
        }

        if args.is_set("range") {
            self.m_Config.m_SeqRange = parse_sequence_range_open_end(args.get("range")?.as_string()?, None)?;
        }
        Ok(outfmt)
    }

    fn x_process_search_type(&mut self, blastdb: &CSeqDB, args: &CArgs, fmt: &mut dyn CBlastDB_Formatter) -> Result<i32, CException> {
        if args.is_set("entry") && args.get("entry")?.as_string()? == b"all" {
            fmt.dump_all(&self.m_Config)?;
        } else if args.is_set("entry_batch") {
            return if self.m_GetDuplicates { self.x_process_batch_entry(blastdb, args, fmt) } else { self.x_process_batch_entry_no_dup(blastdb, args, fmt) };
        } else if args.is_set("entry") || args.is_set("ipg") {
            return self.x_process_entry(blastdb, args, fmt);
        } else if args.is_set("ipg_batch") {
            return self.x_process_batch_pig(blastdb, args, fmt);
        } else if args.is_set(kArgTaxIdList) || args.is_set(kArgTaxIdListFile) {
            return self.x_process_tax_id_list(blastdb, fmt);
        } else {
            NCBI_THROW!(CInputException, eInvalidInput, "Must specify query type: one of 'entry', 'entry_batch', or 'pig'");
        }
        Ok(0)
    }

    fn x_use_long_seq_ids(args: &CArgs) -> Result<bool, CException> {
        if args.get("long_seqids")?.as_boolean()? {
            return Ok(true);
        }
        Ok(CNcbiApplicationAPI::instance().is_some_and(|app| app.get_config().get(b"BLAST", b"LONG_SEQID") == b"1"))
    }

    /// Processes all requests except printing the BLAST database information. Returns 0 on success; 1 if some sequences
    /// were not retrieved.
    fn x_process_search_request(&mut self, blastdb: &CSeqDB, args: &CArgs) -> i32 {
        let mut process = || -> Result<i32, CException> {
            let out = args.get(kArgOutput)?.as_output_file(0)?;
            let outfmt = self.x_init_search_request(blastdb, args)?;
            if self.m_FASTA {
                let mut fasta_fmt = CBlastDB_FastaFormatter::new(blastdb, &out, args.get("line_length")?.as_integer()? as TSeqPos, Self::x_use_long_seq_ids(args)?);
                self.x_process_search_type(blastdb, args, &mut fasta_fmt)
            } else if self.m_Asn1Bioseq {
                let mut bioseq_fmt = CBlastDB_BioseqFormatter::new(blastdb, &out);
                self.x_process_search_type(blastdb, args, &mut bioseq_fmt)
            } else {
                let mut seq_fmt = CBlastDB_SeqFormatter::new(&outfmt, blastdb, &out)?;
                self.x_process_search_type(blastdb, args, &mut seq_fmt)
            }
        };
        match process() {
            Ok(err_found) => err_found,
            Err(e) => {
                err_post(eDiag_Error, if e.is_std() { b"Failed to retrieve requested item" } else { e.get_msg() });
                1
            }
        }
    }

    fn x_run(&mut self, args: &CArgs, status: &mut i32) -> Result<bool, CException> {
        let mut out = args.get("out")?.as_output_file(0)?;
        if args.is_set("show_blastdb_search_path") {
            out.write(STR!(CSeqDB::generate_search_path()?, "\n"));
            out.flush();
            return Ok(false);
        } else if args.is_set("list") {
            let blastdb_dir = args.get("list")?.as_string()?;
            let recurse = args.is_set("recursive");
            let remove_redundant_dbs = args.is_set("remove_redundant_dbs");
            let dbtype = args.get(kArgDbType)?.as_string()?;
            let kOutFmt = args.get("list_outfmt")?.as_string()?;
            let dbs = find_blast_dbs(blastdb_dir, dbtype, recurse, true, remove_redundant_dbs);
            let blastdb_fmt = CBlastDbFormatter::new(kOutFmt)?;
            for db in &dbs {
                out.write(STR!(blastdb_fmt.write(db)?, "\n"));
                out.flush();
            }
            return Ok(false);
        }

        if !args.is_set("info") && !args.is_set("metadata") && !args.is_set("tax_info") && (args.is_set(kArgTaxIdList) || args.is_set(kArgTaxIdListFile)) {
            self.x_init_blast_db_tax_id_list(args)?;
        } else {
            self.x_init_blast_db(args)?;
        }
        // kept outside of the application, whose other members change while it is used
        let blastdb = self.m_BlastDb.take().expect("the database is open");
        let result = self.x_use_blast_db(&blastdb, args, status, &mut out);
        self.m_BlastDb = Some(blastdb);
        result?;
        self.x_add_cmd_options(args)?;
        Ok(true)
    }

    fn x_use_blast_db(&mut self, blastdb: &CSeqDB, args: &CArgs, status: &mut i32, out: &mut CNcbiOstream) -> Result<(), CException> {
        if args.is_set("info") {
            self.x_print_blast_database_information(blastdb, args)?;
        } else if args.is_set("metadata") {
            let mut output_prefix = if args.is_set("metadata_output_prefix") { args.get("metadata_output_prefix")?.as_string()?.clone() } else { string::new() };
            if output_prefix.last().is_some_and(|&c| c != CDirEntry::get_path_separator()) {
                output_prefix.push(CDirEntry::get_path_separator());
            }
            let m = blastdb.get_db_meta_data(&output_prefix)?;
            let mut json_out = CObjectOStreamJson::new();
            json_out.set_default_string_encoding(EEncoding::eEncoding_Ascii);
            json_out.preserve_key_names();
            json_out.write_object(&m)?;
            out.write(json_out.into_bytes());
            out.write(b"\n");
            out.flush();
        } else if args.is_set("tax_info") {
            self.x_print_blast_database_tax_information(blastdb, args)?;
        } else {
            *status = self.x_process_search_request(blastdb, args);
        }
        Ok(())
    }

    fn x_add_cmd_options(&mut self, args: &CArgs) -> Result<(), CException> {
        let report = &mut self.m_UsageReport;
        if args.is_set("info") {
            report.add_param(EUsageParams::eDBInfo, &true);
        } else if args.is_set("tax_info") {
            report.add_param(EUsageParams::eDBTaxInfo, &true);
        } else if args.is_set(kArgTaxIdList) || args.is_set(kArgTaxIdListFile) {
            report.add_param(EUsageParams::eTaxIdList, &true);
        } else if args.is_set("ipg") || args.is_set("ipg_batch") {
            report.add_param(EUsageParams::eIPGList, &true);
        } else if args.is_set("entry") || args.is_set("entry_batch") {
            report.add_param(EUsageParams::eDBEntry, &true);
            if args.is_set("entry") && args.get("entry")?.as_string()? == b"all" {
                report.add_param(EUsageParams::eDBDumpAll, &true);
            } else {
                report.add_param(EUsageParams::eDBEntry, &true);
            }
        }
        if args.is_set("outfmt") {
            report.add_param(EUsageParams::eOutputFmt, args.get("outfmt")?.as_string()?);
        }

        let blastdb = deref(self.m_BlastDb.as_ref())?;
        // only for file based blast db: the names without their directories
        let mut db_list = Vec::new();
        NStr::split(blastdb.get_db_name_list(), b" ", &mut db_list, NStr::fSplit_Tokenize)?;
        let last_part = |s: &string| -> string { s.rsplit(|&c| c == CDirEntry::get_path_separator()).next().unwrap_or_default().to_vec() };
        let db_list: Vec<string> = db_list.iter().map(last_part).collect();
        let db_name = last_part(&NStr::join(&db_list, b" "));
        report.add_param(EUsageParams::eDBName, &db_name);
        report.add_param(EUsageParams::eDBLength, &(blastdb.get_total_length() as i64));
        report.add_param(EUsageParams::eDBNumSeqs, &blastdb.get_num_seqs());
        report.add_param(EUsageParams::eDBDate, &blastdb.get_date()?);
        Ok(())
    }
}

impl Drop for CBlastDBCmdApp {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed());
    }
}

impl CNcbiApplication for CBlastDBCmdApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), STR!("BLAST database client, version ", blast_version_print()), 78);

        arg_desc.set_current_group("BLAST database options");
        arg_desc.add_default_key(kArgDb, "dbname", "BLAST database name", eString, "nr")?;
        arg_desc.add_default_key(kArgDbType, "molecule_type", "Molecule type stored in BLAST database", eString, "guess")?;
        arg_desc.set_constraint(kArgDbType, CArgAllow_Strings::new(&["nucl", "prot", "guess"]))?;
        arg_desc.set_current_group("Retrieval options");
        arg_desc.add_optional_key("entry", "sequence_identifier", "Comma-delimited search string(s) of sequence identifiers:\n\te.g.: 555, AC147927, 'gnl|dbname|tag', or 'all' to select all\n\tsequences in the database", eString)?;
        arg_desc.add_optional_key("entry_batch", "input_file", "Input file for batch processing (Format: one entry per line, seq id \nfollowed by optional space-delimited specifier(s) [range|strand|mask_algo_id]", eInputFile)?;
        arg_desc.set_dependency("entry_batch", eExcludes, "entry");
        arg_desc.set_dependency("entry_batch", eExcludes, "range");
        arg_desc.set_dependency("entry_batch", eExcludes, "strand");
        arg_desc.set_dependency("entry_batch", eExcludes, "mask_sequence_with");
        arg_desc.add_optional_key("ipg", "IPG", "IPG to retrieve", eInteger)?;
        arg_desc.set_constraint("ipg", CArgAllowValuesGreaterThanOrEqual::new(0))?;
        arg_desc.set_dependency("ipg", eExcludes, "entry");
        arg_desc.set_dependency("ipg", eExcludes, "entry_batch");
        arg_desc.set_dependency("ipg", eExcludes, "target_only");
        arg_desc.set_dependency("ipg", eExcludes, "ipg_batch");
        arg_desc.add_optional_key("ipg_batch", "input_file", "Input file for batch processing (Format: one entry per line, IPG \nfollowed by optional space-delimited specifier(s) [range|strand|mask_algo_id]", eInputFile)?;
        arg_desc.set_dependency("ipg_batch", eExcludes, "entry");
        arg_desc.set_dependency("ipg_batch", eExcludes, "entry_batch");
        arg_desc.set_dependency("ipg_batch", eExcludes, "range");
        arg_desc.set_dependency("ipg_batch", eExcludes, "strand");
        arg_desc.set_dependency("ipg_batch", eExcludes, "mask_sequence_with");
        arg_desc.add_flag("info", "Print BLAST database information", true)?;
        const exclusions: &[&str] = &["entry", "entry_batch", "outfmt", "strand", "target_only", "ctrl_a", "get_dups", "pig", "range", "mask_sequence", "list", "remove_redundant_dbs", "recursive", "list_outfmt", "metadata", "metadata_output_prefix", kArgTaxIdListFile, kArgTaxIdList, kArgNoTaxIdExpansion];
        for exclusion in exclusions {
            arg_desc.set_dependency("info", eExcludes, exclusion);
        }
        arg_desc.add_flag("metadata", "Generate BLAST database metadata", true)?;
        const exclusions_m: &[&str] = &["entry", "entry_batch", "outfmt", "strand", "target_only", "ctrl_a", "get_dups", "pig", "range", "mask_sequence", "list", "remove_redundant_dbs", "recursive", "list_outfmt", "info", kArgTaxIdListFile, kArgTaxIdList, kArgNoTaxIdExpansion];
        for exclusion in exclusions_m {
            arg_desc.set_dependency("metadata", eExcludes, exclusion);
        }
        arg_desc.add_optional_key("metadata_output_prefix", "", "Path prefix for location of database files in metadata", eString)?;
        arg_desc.set_dependency("metadata_output_prefix", eRequires, "metadata");
        arg_desc.add_flag("tax_info", "Print taxonomic information contained in this BLAST database.\nUse -outfmt to customize output. Format specifiers supported are:\n\t\t%T means taxid\n\t\t%L means common taxonomic name\n\t\t%S means scientific name\n\t\t%K means taxonomic super kingdom\n\t\t%B means BLAST name\n\t\t%n means num of seqs\nBy default it prints: '%T %S %L %K %B'\n", true)?;
        const tax_info_exclusions: &[&str] = &["info", "entry", "entry_batch", "strand", "target_only", "ctrl_a", "get_dups", "pig", "range", "mask_sequence", "list", "remove_redundant_dbs", "recursive", "list_outfmt", kArgTaxIdListFile, kArgTaxIdList, kArgNoTaxIdExpansion];
        for exclusion in tax_info_exclusions {
            arg_desc.set_dependency("tax_info", eExcludes, exclusion);
        }
        arg_desc.set_current_group("Sequence retrieval configuration options");
        arg_desc.add_optional_key("range", "numbers", "Range of sequence to extract in 1-based offsets (Format: start-stop, for start to end of sequence use start - )", eString)?;
        arg_desc.add_default_key("strand", "strand", "Strand of nucleotide sequence to extract", eString, "plus")?;
        arg_desc.set_constraint("strand", CArgAllow_Strings::new(&["minus", "plus"]))?;
        arg_desc.add_optional_key("mask_sequence_with", "mask_algo_id", "Produce lower-case masked FASTA using the algorithm ID specified", eString)?;
        arg_desc.set_current_group("Taxonomic filtering options");
        arg_desc.add_optional_key(kArgTaxIdList, "taxonomy_ids", "Comma-delimited taxonomy identifiers", eString)?;
        arg_desc.set_dependency(kArgTaxIdList, eExcludes, "entry");
        arg_desc.set_dependency(kArgTaxIdList, eExcludes, "entry_batch");
        arg_desc.set_dependency(kArgTaxIdList, eExcludes, "pig");
        arg_desc.add_optional_key(kArgTaxIdListFile, "input_file", "Input file for taxonomy identifiers", eInputFile)?;
        arg_desc.set_dependency(kArgTaxIdListFile, eExcludes, "entry");
        arg_desc.set_dependency(kArgTaxIdListFile, eExcludes, "entry_batch");
        arg_desc.set_dependency(kArgTaxIdListFile, eExcludes, "pig");
        arg_desc.set_dependency(kArgTaxIdListFile, eExcludes, kArgTaxIdList);
        arg_desc.add_flag(kArgNoTaxIdExpansion, "Do not expand the taxonomy IDs provided to their descendant taxonomy IDs ", true)?;
        arg_desc.set_dependency(kArgNoTaxIdExpansion, eExcludes, "entry");
        arg_desc.set_dependency(kArgNoTaxIdExpansion, eExcludes, "entry_batch");
        arg_desc.set_dependency(kArgNoTaxIdExpansion, eExcludes, "pig");
        arg_desc.set_current_group("Output configuration options");
        arg_desc.add_default_key(kArgOutput, "output_file", "Output file name", eOutputFile, "-")?;
        arg_desc.add_default_key("outfmt", "format", "Output format, where the available format specifiers are:\n\t\t%f means sequence in FASTA format\n\t\t%s means sequence data (without defline)\n\t\t%a means accession\n\t\t%g means gi\n\t\t%o means ordinal id (OID)\n\t\t%i means sequence id\n\t\t%t means sequence title\n\t\t%l means sequence length\n\t\t%h means sequence hash value\n\t\t%T means taxid\n\t\t%X means leaf-node taxids\n\t\t%e means membership integer\n\t\t%L means common taxonomic name\n\t\t%C means common taxonomic names for leaf-node taxids\n\t\t%S means scientific name\n\t\t%N means scientific names for leaf-node taxids\n\t\t%B means BLAST name\n\t\t%K means taxonomic super kingdom\n\t\t%P means PIG\n\t\t%m means sequence masking data.\n\t\t   Masking data will be displayed as a series of 'N-M' values\n\t\t   separated by ';' or the word 'none' if none are available.\n\tIf '%f' is specified, all other format specifiers are ignored.\n\tFor every format except '%f', each line of output will correspond\n\tto a sequence.\n", eString, "%f")?;
        arg_desc.add_flag("target_only", "Definition line should contain target entry only", true)?;
        arg_desc.add_flag("get_dups", "Retrieve duplicate accessions", true)?;
        arg_desc.set_dependency("get_dups", eExcludes, "target_only");
        arg_desc.set_current_group("Output configuration options for FASTA format");
        arg_desc.add_default_key("line_length", "number", "Line length for output", eInteger, 80.to_string())?;
        arg_desc.set_constraint("line_length", CArgAllowValuesGreaterThanOrEqual::new(1))?;
        arg_desc.add_flag("ctrl_a", "Use Ctrl-A as the non-redundant defline separator", true)?;
        const exclusions_discovery: &[&str] = &["entry", "entry_batch", "outfmt", "strand", "target_only", "ctrl_a", "get_dups", "pig", "range", kArgDb, "info", "mask_sequence", "line_length"];
        arg_desc.set_current_group("BLAST database configuration and discovery options");
        arg_desc.add_flag("show_blastdb_search_path", "Displays the default BLAST database search paths", true)?;
        arg_desc.add_optional_key("list", "directory", "List BLAST databases in the specified directory", eString)?;
        arg_desc.add_flag("remove_redundant_dbs", "Remove the databases that are referenced by another alias file in the directory in question", true)?;
        arg_desc.add_flag("recursive", "Recursively traverse the directory structure to list available BLAST databases", true)?;
        arg_desc.add_default_key("list_outfmt", "format", "Output format for the list option, where the available format specifiers are:\n\t\t%f means the BLAST database absolute file name path\n\t\t%p means the BLAST database molecule type\n\t\t%t means the BLAST database title\n\t\t%d means the date of last update of the BLAST database\n\t\t%l means the number of bases/residues in the BLAST database\n\t\t%n means the number of sequences in the BLAST database\n\t\t%U means the number of bytes used by the BLAST database\n\t\t%v means the BLAST database format version\n\tFor every format each line of output will correspond to a BLAST database.\n", eString, "%f %p")?;
        for exclusion in exclusions_discovery {
            arg_desc.set_dependency("list", eExcludes, exclusion);
            arg_desc.set_dependency("recursive", eExcludes, exclusion);
            arg_desc.set_dependency("remove_redundant_dbs", eExcludes, exclusion);
            arg_desc.set_dependency("list_outfmt", eExcludes, exclusion);
            arg_desc.set_dependency("show_blastdb_search_path", eExcludes, exclusion);
        }
        arg_desc.set_dependency("show_blastdb_search_path", eExcludes, "list");
        arg_desc.set_dependency("show_blastdb_search_path", eExcludes, "recursive");
        arg_desc.set_dependency("show_blastdb_search_path", eExcludes, "list_outfmt");
        arg_desc.set_dependency("show_blastdb_search_path", eExcludes, "remove_redundant_dbs");
        arg_desc.add_flag("exact_length", "Get exact length for db info", true)?;
        arg_desc.set_dependency("exact_length", eRequires, "info");
        arg_desc.add_flag("long_seqids", "Use long seq id for fasta deflines", true)?;
        arg_desc.set_dependency("long_seqids", eExcludes, "info");

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = 0;

        // Silences "Ignoring extra parts (synonyms?) in FASTA-style ID".
        set_diag_filter_out((1306, 10));
        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"blastdbcmd");

        match self.x_run(args, &mut status) {
            // -show_blastdb_search_path and -list
            Ok(false) => return Ok(status),
            Ok(true) => {}
            Err(e) => catch_all(&e, &mut status),
        }
        self.m_UsageReport.add_param(EUsageParams::eExitStatus, &status);
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit, and the database with it
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CBlastDBCmdApp::new());
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
