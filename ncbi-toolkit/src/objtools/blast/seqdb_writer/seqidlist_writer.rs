//! objtools/blast/seqdb_writer/seqidlist_writer: writes binary lists of sequence ids.
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistre::CNcbiOfstream;
use crate::corelib::ncbitime::CTime;
use crate::corelib::string;
use crate::objects::*;
use crate::objtools::blast::seqdb_reader::r#impl::seqdbgeneral::CSeqDB_Path;
use crate::objtools::blast::seqdb_reader::seqdb::CSeqDB;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use crate::{NCBI_THROW, STR};

/// Write a list of ids in the binary format:
/// a zero byte; the file size and the number of ids (8 bytes each); the size of the title (4) and the title;
/// the size of the date (1) and the date; the length of the database (8), 0 without one. For a database also
/// the size of its date (1) and the date; the size of the names of the volumes (4) and the names.
/// Then the size (1, or 255 and 4) and text of each id. Returns -1 if there are no ids.
pub fn write_blast_seqidlist_file(idlist: &[string], os: &mut CNcbiOfstream, title: &string, seqdb: Option<&CSeqDB>) -> Result<i32, CException> {
    let mut total_length = 0u64;
    let mut vol_names = string::new();
    let mut db_date = string::new();
    const byte_max: u32 = 0xFF;

    let mut tmplist = Vec::with_capacity(idlist.len());
    if let Some(seqdb) = seqdb {
        if seqdb.get_blast_db_version() < eBDB_Version5 {
            NCBI_THROW!(CSeqDBException, eArgErr, "Seqidlist requires v5 database ");
        }
        total_length = seqdb.get_volume_length();
        let mut vols = Vec::new();
        seqdb.find_volume_paths(&mut vols, true);
        for (i, itr) in vols.iter().enumerate() {
            if i != 0 {
                vol_names.push(b' ');
            }
            let mut v = string::new();
            unsafe { CSeqDB_Path::new(itr).find_base_name().get_string(&mut v) };
            vol_names.extend_from_slice(&v);
        }
        db_date = seqdb.get_date()?;
    }

    for id in idlist {
        let seqid = match CSeq_id::from_string(id, CSeq_id::fParse_RawText | CSeq_id::fParse_AnyLocal | CSeq_id::fParse_PartialOK) {
            Ok(seqid) => seqid,
            Err(e) => {
                err_post(eDiag_Error, e.get_msg());
                NCBI_THROW!(CSeqDBException, eArgErr, STR!("Invalid seq id: ", id));
            }
        };
        if seqid.is_gi() {
            continue;
        }
        if matches!(seqid, CSeq_id::e_Pir(_) | CSeq_id::e_Prf(_)) {
            tmplist.push(seqid.as_fasta_string());
            continue;
        }
        tmplist.push(seqid.get_seq_id_string(true));
    }

    if tmplist.is_empty() {
        err_post(eDiag_Error, b"Empty seqid list");
        return Ok(-1);
    }

    tmplist.sort_unstable();
    tmplist.dedup();
    if let Some(seqdb) = seqdb {
        let mut oids = Vec::new();
        let check_ids = std::mem::take(&mut tmplist);
        seqdb.accessions_to_oids(&check_ids, &mut oids)?;
        for (id, oid) in check_ids.into_iter().zip(oids) {
            if oid != kSeqDBEntryNotFound {
                tmplist.push(id);
            }
        }
    }

    let total_num_ids = tmplist.len() as u64;
    let create_date = CTime::current().as_string(CSeqDB::kBlastDbDateFormat)?;

    os.write(&[0]);
    os.write(&0u64.to_ne_bytes());
    os.write(&total_num_ids.to_ne_bytes());
    os.write(&(title.len() as u32).to_ne_bytes());
    os.write(title);
    os.write(&[create_date.len() as u8]);
    os.write(&create_date);
    os.write(&total_length.to_ne_bytes());
    if !vol_names.is_empty() {
        os.write(&[db_date.len() as u8]);
        // The size is a (signed) char in the original.
        os.write(&db_date[..db_date.len().min(127)]);
        os.write(&(vol_names.len() as u32).to_ne_bytes());
        os.write(&vol_names);
    }

    for id in &tmplist {
        let id_len = id.len() as u32;
        if id_len >= byte_max {
            os.write(&[byte_max as u8]);
            os.write(&id_len.to_ne_bytes());
        } else {
            os.write(&[id_len as u8]);
        }
        os.write(id);
    }

    os.flush();
    let file_size = os.tellp() as u64;
    os.seekp(1);
    os.write(&file_size.to_ne_bytes());
    os.flush();
    Ok(0)
}
