//! algo/blast/dbindex/sequence_istream_bdb: sequences of an index from a BLAST database.
use super::sequence_istream::*;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::STR;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::*;
use ncbi_toolkit::util::range::TSeqRange;
use std::sync::Arc;

fn check_blast_db_mask_algorithm_id(db: &CSeqDB, id: i32) -> Result<(), CException> {
    let mut ids = vec![];
    db.get_available_mask_algorithms(&mut ids)?;
    if !ids.contains(&id) {
        NCBI_THROW!(
            CSequenceIStream_Exception,
            eParam = "database parameter error",
            STR!("unrecognized filter algorithm id", db.get_available_mask_algorithm_descriptions()?)
        );
    }
    Ok(())
}

/// Class to read sequences from a BLAST database.
pub struct CSequenceIStreamBlastDB {
    /// the BLAST database object
    seqdb_: CSeqDB,
    /// next ordinal id
    oid_: i32,
    /// filtering algorithm to use
    filter_algo_id_: i32,
    /// whether to use a filtering algorithm
    use_filter_: bool,
}

impl CSequenceIStreamBlastDB {
    /// Returns the available filtering algorithms of a database.
    pub fn show_supported_filters(dbname: &string) -> Result<string, CException> {
        let db = CSeqDB::new(dbname, ESeqType::eNucleotide, None, None)?;
        db.get_available_mask_algorithm_descriptions()
    }

    /// Object constructor, with the number of the filtering algorithm
    pub fn from_algo_id(dbname: &string, use_filter: bool, filter_algo_id: i32) -> Result<Self, CException> {
        let r = CSequenceIStreamBlastDB { seqdb_: CSeqDB::new(dbname, ESeqType::eNucleotide, None, None)?, oid_: 0, filter_algo_id_: filter_algo_id, use_filter_: use_filter };
        if r.use_filter_ {
            check_blast_db_mask_algorithm_id(&r.seqdb_, r.filter_algo_id_)?;
        }
        Ok(r)
    }

    /// Object constructor, with the number or the name of the filtering algorithm
    pub fn from_algo_name(dbname: &string, use_filter: bool, filter_algo_name: &string) -> Result<Self, CException> {
        let mut r = CSequenceIStreamBlastDB { seqdb_: CSeqDB::new(dbname, ESeqType::eNucleotide, None, None)?, oid_: 0, filter_algo_id_: 0, use_filter_: use_filter };
        if r.use_filter_ {
            let mut set_algo_id = || -> Result<(), CException> {
                if let Ok(id) = NStr::string_to_int(filter_algo_name, 0, 10) {
                    r.filter_algo_id_ = id;
                    check_blast_db_mask_algorithm_id(&r.seqdb_, r.filter_algo_id_)?;
                } else {
                    r.filter_algo_id_ = r.seqdb_.get_mask_algorithm_id(filter_algo_name)?;
                }
                Ok(())
            };
            match set_algo_id() {
                Err(e) if e.is_a("CSeqDBException") => {
                    let msg = STR!("unrecognised filter algorithm name", r.seqdb_.get_available_mask_algorithm_descriptions()?);
                    return Err(e.rethrow(file!(), line!(), "CSequenceIStream_Exception", CSequenceIStream_Exception::eParam, "database parameter error", msg));
                }
                result => result?,
            }
        }
        Ok(r)
    }
}

impl CSequenceIStream for CSequenceIStreamBlastDB {
    fn next(&mut self) -> Result<TSeqData, CException> {
        let mut entry = None;
        let mut m = TMask::new();

        if self.oid_ < self.seqdb_.get_num_oids() {
            let seq = deref(self.seqdb_.get_bioseq(self.oid_, Default::default(), None)?)?;
            entry = Some(Arc::new(CSeq_entry::e_Seq(seq.into())));

            if self.use_filter_ {
                let ids = self.seqdb_.get_seq_ids(self.oid_)?;
                let mut r = TSequenceRanges::new();
                self.seqdb_.get_mask_data(self.oid_, self.filter_algo_id_, &mut r)?;
                let seqint_ranges: Vec<_> = r.iter().map(|i| TSeqRange::new(i.first, i.second.wrapping_sub(1))).collect();
                let seqint = CPacked_seqint::new(&ids[0], &seqint_ranges, eNa_strand_unknown);
                m.push(Arc::new(CSeq_loc::e_Packed_int(seqint)));
            }

            self.oid_ += 1;
        }

        Ok(TSeqData { seq_entry_: entry, mask_locs_: m })
    }

    fn putback(&mut self) {
        if self.oid_ > 0 {
            self.oid_ -= 1;
        }
    }
}
