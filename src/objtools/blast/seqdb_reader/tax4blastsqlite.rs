//! objtools/blast/seqdb_reader/tax4blastsqlite: taxonomy tree in an SQLite database.
use crate::{NCBI_THROW, STR};
use super::itax4blast::ITaxonomy4Blast;
use super::seqdbcommon::{CSeqDBException, seq_db_resolve_db_path};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::db::sqlite::sqlitewrapp::{CSQLITE_Connection, CSQLITE_Statement};

const kSQLQuery: &str = r"
WITH RECURSIVE descendants_from(taxid, parent) AS
    (SELECT ?1, NULL
     UNION ALL
     SELECT T.taxid, T.parent
       FROM descendants_from D, TaxidInfo T
       WHERE D.taxid = T.parent)
SELECT taxid from descendants_from;
";

pub struct CTaxonomy4BlastSQLite {
    m_db_name: string,
    // Before the connection, so that it is dropped first.
    m_statement: Option<CSQLITE_Statement>,
    m_db_conn: CSQLITE_Connection,
}

impl CTaxonomy4BlastSQLite {
    pub const kDefaultName: &'static str = "taxonomy4blast.sqlite3";

    /// An empty name means the default one. The file is searched for like a BLAST database.
    pub fn new(dbname: &string) -> Result<Self, CException> {
        let k_file_name = if dbname.is_empty() { Self::kDefaultName.into() } else { dbname.clone() };
        let db_name = unsafe { seq_db_resolve_db_path(&k_file_name)? };
        if db_name.is_empty() {
            NCBI_THROW!(CSeqDBException, eFileErr, STR!("Database '", k_file_name, "' not found"));
        }
        let conn = CSQLITE_Connection::new(&db_name)?;
        let s = CTaxonomy4BlastSQLite { m_db_name: db_name, m_statement: None, m_db_conn: conn };
        s.x_sanity_check()?;
        Ok(s)
    }

    /// Check that the database has the table and the index that the query needs.
    fn x_sanity_check(&self) -> Result<(), CException> {
        // In the order of the keys of the original's map.
        let k_required_elements = [("index", "TaxidInfoCompositeIdx_parent"), ("table", "TaxidInfo")];
        let k_sql_stmt = b"SELECT COUNT(*) FROM sqlite_master WHERE type=? and name=?;";

        for (r#type, name) in k_required_elements {
            let mut s = CSQLITE_Statement::new(&self.m_db_conn, k_sql_stmt)?;
            s.bind_string(1, r#type.as_bytes())?;
            s.bind_string(2, name.as_bytes())?;
            s.execute()?;
            if s.step()? {
                if s.get_int(0) != 1 {
                    let oss = STR!(
                        "Database '", self.m_db_name, "' does not have ", r#type,
                        " ", name, ". Please run the following command or ",
                        "contact your system administrator to install it:", "\n",
                        "update_blastdb.pl --decompress taxdb"
                    );
                    NCBI_THROW!(CSeqDBException, eArgErr, oss);
                }
            } else {
                let oss = STR!("Failed to check for ", r#type, " ", name, " in '", self.m_db_name, "'");
                NCBI_THROW!(CSeqDBException, eArgErr, oss);
            }
        }
        Ok(())
    }
}

impl ITaxonomy4Blast for CTaxonomy4BlastSQLite {
    fn get_leaf_node_taxids(&mut self, taxid: i32, descendants: &mut Vec<i32>) -> Result<(), CException> {
        descendants.clear();

        if taxid <= 0 {
            return Ok(());
        }

        if self.m_statement.is_none() {
            self.m_statement = Some(CSQLITE_Statement::new(&self.m_db_conn, kSQLQuery.as_bytes())?);
        }
        let statement = self.m_statement.as_mut().unwrap();
        statement.reset()?;
        statement.clear_bindings()?;
        statement.bind_int(1, taxid)?;
        statement.execute()?;
        while statement.step()? {
            let desc_taxid = statement.get_int(0);
            if desc_taxid != taxid {
                descendants.push(desc_taxid);
            }
        }
        Ok(())
    }
}
