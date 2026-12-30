//! objtools/blast/services/blast_services: information and data from the remote BLAST service that is not associated
//! with a specific search.
//!
//! Left out: what no program calls (`GetOrganismSpecificRepeatsDatabases`, `GetTaxIdWithWindowMaskerSupport`), and the
//! copies of requests and replies that the variable VERBOSE writes to the standard output, for debugging.
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::blast::blastclient::CBlast4Client;
use crate::objects::blast::*;
use crate::objects::*;
use crate::serial::CInvalidChoiceSelection;
use crate::NCBI_THROW;

/// RemoteServicesException
pub struct CBlastServicesException;
impl CBlastServicesException {
    /// Argument validation failed.
    pub const eArgErr: i32 = 0;
    /// Files were missing or contents were incorrect.
    pub const eFileErr: i32 = 1;
    /// Request failed
    pub const eRequestErr: i32 = 2;
    /// Memory allocation failed.
    pub const eMemErr: i32 = 3;
}

/// API for Remote Blast Services
#[derive(Default)]
pub struct CBlastServices {
    m_AvailableDatabases: Vec<CBlast4_database_info>,
}

/// Process error messages from a reply object: adds them to `errors` and `warnings`
fn s_process_errors_from_reply(reply: &CBlast4_reply, errors: &mut string, warnings: &mut string) {
    const no_msg: &[u8] = b"<no message>";
    for iter in reply.errors.iter().flatten() {
        let message = iter.message.as_deref().unwrap_or(no_msg);
        let dest = if iter.code & eBlast4_error_flags_warning != 0 { &mut *warnings } else { &mut *errors };
        if !dest.is_empty() {
            dest.push(b'\n');
        }
        dest.extend_from_slice(message);
    }
}

fn s_get_seqs_from_reply(reply: CBlast4_reply, errors: &mut string, warnings: &mut string) -> Vec<CBioseq> {
    // Read the data from the reply into the output arguments.
    s_process_errors_from_reply(&reply, errors, warnings);
    match reply.body {
        CBlast4_reply_body::e_Get_sequences(bslist) => bslist.0,
        _ => vec![],
    }
}

fn s_seq_type_to_residue(p: u8, errors: &mut string) -> EBlast4_residue_type {
    match p {
        b'p' => eBlast4_residue_type_protein,
        b'n' => eBlast4_residue_type_nucleotide,
        _ => {
            *errors = b"Error: invalid residue type specified.".to_vec();
            eBlast4_residue_type_unknown
        }
    }
}

/// Request object to retrieve sequence data. None if there is an error.
fn s_build_get_seq_request(seqids: &[CSeq_id], database: &[u8], seqtype: u8, skip_seq_data: bool, target_only: bool, errors: &mut string) -> Option<CBlast4_request> {
    // This will only be used when requesting sequences
    let rtype = s_seq_type_to_residue(seqtype, errors);
    if database.is_empty() {
        *errors = b"Error: database name may not be blank.".to_vec();
        return None;
    }
    if seqids.is_empty() {
        *errors = b"Error: no sequences requested.".to_vec();
        return None;
    }
    let request = CBlast4_get_sequences_request {
        database: CBlast4_database { name: database.to_vec(), type_: rtype },
        seq_ids: seqids.to_vec(),
        skip_seq_data: Some(skip_seq_data),
        target_only: Some(target_only),
    };
    Some(CBlast4_request { body: CBlast4_request_body::e_Get_sequences(request), ..Default::default() })
}

fn s_ask(request: &CBlast4_request) -> Result<CBlast4_reply, CException> {
    match CBlast4Client::default().ask(request) {
        Err(e) if e.is_a("CEofException") => NCBI_THROW!(CBlastServicesException, eRequestErr, "No response from server, cannot complete request."),
        r => r,
    }
}

fn s_get_sequences(seqids: &[CSeq_id], database: &[u8], seqtype: u8, skip_seq_data: bool, target_only: bool, errors: &mut string, warnings: &mut string) -> Result<Vec<CBioseq>, CException> {
    // Build the request
    let Some(request) = s_build_get_seq_request(seqids, database, seqtype, skip_seq_data, target_only, errors) else { return Ok(vec![]) };
    Ok(s_get_seqs_from_reply(s_ask(&request)?, errors, warnings))
}

/// Build Sequence Parts Request. None if there is an error.
fn s_build_get_seq_parts_request(seqids: Vec<CSeq_interval>, database: &[u8], seqtype: u8, errors: &mut string) -> Option<CBlast4_request> {
    errors.clear();
    // This will only be used when requesting sequences
    let rtype = s_seq_type_to_residue(seqtype, errors);
    if !errors.is_empty() {
        return None;
    }
    if database.is_empty() {
        *errors = b"Error: database name may not be blank.".to_vec();
        return None;
    }
    if seqids.is_empty() {
        *errors = b"Error: no sequences requested.".to_vec();
        return None;
    }
    let req = CBlast4_get_seq_parts_request { database: CBlast4_database { name: database.to_vec(), type_: rtype }, seq_locations: seqids };
    Some(CBlast4_request { body: CBlast4_request_body::e_Get_sequence_parts(req), ..Default::default() })
}

/// Extract information from the get-seq-parts reply object: ids and data
fn s_get_parts_from_reply(reply: CBlast4_reply, errors: &mut string, warnings: &mut string) -> (Vec<CSeq_id>, Vec<CSeq_data>) {
    s_process_errors_from_reply(&reply, errors, warnings);
    match reply.body {
        CBlast4_reply_body::e_Get_sequence_parts(parts_rep) => parts_rep.0.into_iter().map(|itr| (itr.id, itr.data)).unzip(),
        _ => Default::default(),
    }
}

impl CBlastServices {
    pub const fn new() -> Self {
        CBlastServices { m_AvailableDatabases: vec![] }
    }

    /// Returns true if the BLAST database specified exists in the NCBI servers. Several names are separated by spaces.
    pub fn is_valid_blast_db(&mut self, dbname: &string, is_protein: bool) -> Result<bool, CException> {
        if dbname.is_empty() {
            return Ok(false);
        }
        let mut found_all = false;
        let result = self.get_database_info(dbname, is_protein, &mut found_all, None)?;
        Ok(found_all && !result.is_empty())
    }

    /// Look for a database matching this method's argument and return information about it.
    fn x_find_db_info_from_available_databases(&self, blastdb: &CBlast4_database) -> Option<CBlast4_database_info> {
        // CBlast4_database::operator==
        self.m_AvailableDatabases.iter().find(|dbinfo| dbinfo.database.name == blastdb.name && dbinfo.database.type_ == blastdb.type_).cloned()
    }

    /// Retrieve the BLAST databases available for searching
    fn x_get_available_databases(&mut self) -> Result<(), CException> {
        let request = CBlast4_request { body: CBlast4_request_body::e_Get_databases(()), ..Default::default() };
        // AskGet_databases(): the reply must be of this kind
        match s_ask(&request)?.body {
            CBlast4_reply_body::e_Get_databases(databases) => {
                self.m_AvailableDatabases = databases.0;
                Ok(())
            }
            body => Err(s_wrong_reply(&body, "get-databases")),
        }
    }

    /// `GetDatabaseInfo(blastdb)`
    fn get_database_info_of(&mut self, blastdb: &CBlast4_database) -> Result<Option<CBlast4_database_info>, CException> {
        if self.m_AvailableDatabases.is_empty() {
            self.x_get_available_databases()?;
        }
        Ok(self.x_find_db_info_from_available_databases(blastdb))
    }

    /// Checks the databases with the list of all databases of the server
    pub fn get_database_info_legacy(&mut self, dbname: &string, is_protein: bool, found_all: &mut bool, mut missing_names: Option<&mut Vec<string>>) -> Result<Vec<CBlast4_database_info>, CException> {
        let mut retval = vec![];
        let mut dbs = vec![];
        NStr::split(dbname, b" \n\t", &mut dbs, 0)?;
        *found_all = !dbs.is_empty(); // Set to false if one missing
        for i in &dbs {
            let kDbName = NStr::truncate_spaces(i).to_vec();
            if kDbName.is_empty() {
                continue;
            }
            let blastdb = CBlast4_database { name: kDbName, type_: if is_protein { eBlast4_residue_type_protein } else { eBlast4_residue_type_nucleotide } };
            match self.get_database_info_of(&blastdb)? {
                Some(result) => retval.push(result),
                None => {
                    *found_all = false;
                    if let Some(missing_names) = &mut missing_names {
                        missing_names.push(blastdb.name);
                    }
                }
            }
        }
        Ok(retval)
    }

    /// Retrieve the detailed information of one or more databases. `found_all`: whether all databases were found;
    /// `missing_names`: the ones that were not
    pub fn get_database_info(&mut self, dbname: &string, is_protein: bool, found_all: &mut bool, missing_names: Option<&mut Vec<string>>) -> Result<Vec<CBlast4_database_info>, CException> {
        let mut retval = vec![];
        let mut all_db_names = vec![];
        let local_db_name = NStr::truncate_spaces(dbname).to_vec();
        *found_all = false;
        NStr::split(&local_db_name, b" \n\t", &mut all_db_names, 0)?;
        let l_multiple_db = all_db_names.len() > 1;

        let param = |name: &[u8], value: &[u8]| CBlast4_parameter { name: name.to_vec(), value: CBlast4_value::e_String(value.to_vec()) };
        let params = vec![param(b"FILTER_TYPE", b"EXACT"), param(b"DBNAME", dbname), param(b"DBTYPE", if is_protein { b"prot" } else { b"nucl" })];
        let db_ex_req = CBlast4_get_databases_ex_request { params: Some(CBlast4_parameters(params)) };
        let request = CBlast4_request { body: CBlast4_request_body::e_Get_databases_ex(db_ex_req), ..Default::default() };

        let reply = match s_ask(&request)?.body {
            CBlast4_reply_body::e_Get_databases_ex(reply) => reply.0,
            // The original has a message of its own, but looks into the reply before the check.
            body => return Err(s_wrong_reply(&body, "get-databases-ex")),
        };
        if reply.is_empty() {
            return self.get_database_info_legacy(dbname, is_protein, found_all, missing_names);
        }
        for it in reply {
            if l_multiple_db {
                if let Some(it_db) = all_db_names.iter().position(|name| *name == it.database.name) {
                    all_db_names.remove(it_db);
                }
            } else {
                *found_all = true;
                all_db_names.clear(); // don't care about name mismatch for single db
            }
            retval.push(it);
        }
        if all_db_names.is_empty() {
            *found_all = true; // all resolved
        } else if let Some(missing_names) = missing_names {
            *missing_names = all_db_names;
        }
        Ok(retval)
    }

    /// Defines a std::vector of CRef<CSeq_id>: get a set of Bioseqs without their sequence data, given an input set of
    /// Seq-ids.
    pub fn get_sequences_info(seqids: &[CSeq_id], database: &[u8], seqtype: u8, errors: &mut string, warnings: &mut string, target_only: bool) -> Result<Vec<CBioseq>, CException> {
        s_get_sequences(seqids, database, seqtype, true, target_only, errors, warnings)
    }

    /// This retrieves (partial) sequence data from the remote BLAST service: ids and data
    pub fn get_sequence_parts(seqids: Vec<CSeq_interval>, database: &[u8], seqtype: u8, errors: &mut string, warnings: &mut string) -> Result<(Vec<CSeq_id>, Vec<CSeq_data>), CException> {
        let Some(request) = s_build_get_seq_parts_request(seqids, database, seqtype, errors) else { return Ok(Default::default()) };
        Ok(s_get_parts_from_reply(s_ask(&request)?, errors, warnings))
    }
}

/// `ThrowInvalidSelection` of a reply that isn't what was asked for
fn s_wrong_reply(body: &CBlast4_reply_body, wanted: &str) -> CException {
    let throw = || -> Result<(), CException> { NCBI_THROW!(CInvalidChoiceSelection, eFail, format!("Invalid choice selection: Blast4-reply-body: {}. Expected: {wanted}", body.which().selection_name())) };
    throw().unwrap_err()
}
