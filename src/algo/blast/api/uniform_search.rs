//! algo/blast/api/uniform_search: a BLAST database as the subject of a search.
//!
//! Left out: the interfaces ISearch, ISeqSearch, IPssmSearch and ISearchFactory, which only the remote
//! and local `CLocalSearchFactory`-style classes use, and `CSearchException`; see their files.
use super::blast_exception::CBlastException;
use crate::algo::blast::core::blast_def::{ESubjectMaskingType, eNoSubjMasking, eSoftSubjMasking};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TGi;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::sync::{Arc, RwLock, RwLockWriteGuard};

/// Molecule of the BLAST database
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum EMoleculeType {
    /// protein
    eBlastDbIsProtein,
    /// nucleotide
    eBlastDbIsNucleotide,
}

/// The `mutable` members
#[derive(Clone)]
struct SMutable {
    /// how to apply the masks
    m_MaskType: ESubjectMaskingType,
    /// filtering algorithm ID
    m_FilteringAlgorithmId: i32,
    /// does the string ID need translation to a numeric one?
    m_NeedsFilteringTranslation: bool,
    /// handle to the BLAST database, once it is open
    m_DbInitialized: bool,
    m_SeqDb: Option<Arc<CSeqDB>>,
}

/// Blast Search Subject
pub struct CSearchDatabase {
    /// database name
    m_DbName: string,
    /// molecule type
    m_MolType: EMoleculeType,
    /// entrez query
    m_EntrezQueryLimitation: string,
    /// gi list
    m_GiList: Option<Arc<CSeqDBGiList>>,
    /// negative gi list
    m_NegativeGiList: Option<Arc<CSeqDBGiList>>,
    /// true if a list was already set
    m_GiListSet: bool,
    /// filtering algorithm string ID
    m_FilteringAlgorithmString: string,
    m: RwLock<SMutable>,
}

impl Clone for CSearchDatabase {
    fn clone(&self) -> Self {
        CSearchDatabase {
            m_DbName: self.m_DbName.clone(),
            m_MolType: self.m_MolType,
            m_EntrezQueryLimitation: self.m_EntrezQueryLimitation.clone(),
            m_GiList: self.m_GiList.clone(),
            m_NegativeGiList: self.m_NegativeGiList.clone(),
            m_GiListSet: self.m_GiListSet,
            m_FilteringAlgorithmString: self.m_FilteringAlgorithmString.clone(),
            m: RwLock::new(self.x_m().clone()),
        }
    }
}

/// Returns true if the string is a number.
fn s_is_numeric_id(id: &string) -> bool {
    NStr::string_to_int(id, 0, 10).is_ok()
}

impl CSearchDatabase {
    pub fn new(dbname: &string, mol_type: EMoleculeType) -> Self {
        Self::with_entrez_query(dbname, mol_type, &string::new())
    }

    pub fn with_entrez_query(dbname: &string, mol_type: EMoleculeType, entrez_query: &string) -> Self {
        CSearchDatabase {
            m_DbName: dbname.clone(),
            m_MolType: mol_type,
            m_EntrezQueryLimitation: entrez_query.clone(),
            m_GiList: None,
            m_NegativeGiList: None,
            m_GiListSet: false,
            m_FilteringAlgorithmString: string::new(),
            m: RwLock::new(SMutable { m_MaskType: eNoSubjMasking, m_FilteringAlgorithmId: -1, m_NeedsFilteringTranslation: false, m_DbInitialized: false, m_SeqDb: None }),
        }
    }

    fn x_m(&self) -> RwLockWriteGuard<'_, SMutable> {
        self.m.write().unwrap_or_else(|e| e.into_inner())
    }

    pub fn set_database_name(&mut self, dbname: &string) {
        self.m_DbName = dbname.clone();
    }
    pub fn get_database_name(&self) -> &string {
        &self.m_DbName
    }

    pub fn set_molecule_type(&mut self, mol_type: EMoleculeType) {
        self.m_MolType = mol_type;
    }
    pub fn get_molecule_type(&self) -> EMoleculeType {
        self.m_MolType
    }
    /// Determine whether the database contains protein sequences
    pub fn is_protein(&self) -> bool {
        self.get_molecule_type() == EMoleculeType::eBlastDbIsProtein
    }

    pub fn set_entrez_query_limitation(&mut self, entrez_query: &string) {
        self.m_EntrezQueryLimitation = entrez_query.clone();
    }
    pub fn get_entrez_query_limitation(&self) -> &string {
        &self.m_EntrezQueryLimitation
    }

    fn x_check_gi_list_set(&mut self) -> Result<(), CException> {
        if self.m_GiListSet {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Cannot have more than one type of id list filtering.");
        }
        self.m_GiListSet = true;
        Ok(())
    }

    /// Restrict the search to these ids.
    pub fn set_gi_list(&mut self, gilist: Option<Arc<CSeqDBGiList>>) -> Result<(), CException> {
        self.x_check_gi_list_set()?;
        self.m_GiList = gilist;
        Ok(())
    }
    pub fn get_gi_list(&self) -> Option<&Arc<CSeqDBGiList>> {
        self.m_GiList.as_ref()
    }
    pub fn get_gi_list_limitation(&self) -> Vec<TGi> {
        s_get_gis(&self.m_GiList)
    }

    /// Restrict the search to all but these ids.
    pub fn set_negative_gi_list(&mut self, gilist: Option<Arc<CSeqDBGiList>>) -> Result<(), CException> {
        self.x_check_gi_list_set()?;
        self.m_NegativeGiList = gilist;
        Ok(())
    }
    pub fn get_negative_gi_list(&self) -> Option<&Arc<CSeqDBGiList>> {
        self.m_NegativeGiList.as_ref()
    }
    pub fn get_negative_gi_list_limitation(&self) -> Vec<TGi> {
        s_get_gis(&self.m_NegativeGiList)
    }

    /// Mask an algorithm given by its name or number.
    pub fn set_filtering_algorithm_string(&mut self, filt_algorithm: &string, mask_type: ESubjectMaskingType) -> Result<(), CException> {
        self.x_m().m_MaskType = mask_type;
        self.m_FilteringAlgorithmString.clear();
        if mask_type == eNoSubjMasking {
            self.x_m().m_FilteringAlgorithmId = -1;
            return Ok(());
        }
        if s_is_numeric_id(filt_algorithm) {
            let id = NStr::string_to_int(filt_algorithm, 0, 10)?;
            let mut m = self.x_m();
            m.m_FilteringAlgorithmId = id;
            self.x_validate_masking_algorithm(&m)?;
        } else {
            self.m_FilteringAlgorithmString = filt_algorithm.clone();
            self.x_m().m_NeedsFilteringTranslation = true;
        }
        Ok(())
    }

    /// The same, with soft masking
    pub fn set_filtering_algorithm_soft(&mut self, filt_algorithm_id: i32) -> Result<(), CException> {
        self.set_filtering_algorithm(filt_algorithm_id, eSoftSubjMasking)
    }

    pub fn set_filtering_algorithm(&mut self, filt_algorithm_id: i32, mask_type: ESubjectMaskingType) -> Result<(), CException> {
        self.x_m().m_MaskType = mask_type;
        self.m_FilteringAlgorithmString.clear();
        let mut m = self.x_m();
        if mask_type == eNoSubjMasking {
            m.m_FilteringAlgorithmId = -1;
            return Ok(());
        }
        m.m_FilteringAlgorithmId = filt_algorithm_id;
        m.m_NeedsFilteringTranslation = false;
        self.x_validate_masking_algorithm(&m)
    }

    pub fn get_filtering_algorithm(&self) -> Result<i32, CException> {
        if self.get_mask_type() == eNoSubjMasking {
            return Ok(-1);
        }
        let mut m = self.x_m();
        if m.m_NeedsFilteringTranslation {
            match self.x_translate_filtering_algorithm(&mut m) {
                Err(e) if e.is_a("CSeqDBException") => return Ok(-1),
                r => r?,
            }
        }
        Ok(m.m_FilteringAlgorithmId)
    }

    pub fn get_filtering_algorithm_key(&self) -> string {
        if self.get_mask_type() == eNoSubjMasking { string::new() } else { self.m_FilteringAlgorithmString.clone() }
    }

    pub fn get_mask_type(&self) -> ESubjectMaskingType {
        self.x_m().m_MaskType
    }

    /// `SetFilteringAlgorithm(-1, eNoSubjMasking)`, in a database that others share
    pub fn unset_filtering_algorithm(&self) {
        let mut m = self.x_m();
        m.m_MaskType = eNoSubjMasking;
        m.m_FilteringAlgorithmId = -1;
    }

    fn x_translate_filtering_algorithm(&self, m: &mut SMutable) -> Result<(), CException> {
        if !m.m_DbInitialized {
            self.x_initialize_db(m)?;
        }
        m.m_FilteringAlgorithmId = deref(m.m_SeqDb.as_ref())?.get_mask_algorithm_id(&self.m_FilteringAlgorithmString)?;
        m.m_NeedsFilteringTranslation = false;
        Ok(())
    }

    /// Set the initialized CSeqDB object
    pub fn set_seq_db(&self, seqdb: Arc<CSeqDB>) {
        let mut m = self.x_m();
        m.m_SeqDb = Some(seqdb);
        m.m_DbInitialized = true;
    }

    /// Obtain a reference to the database, which is opened at the first call
    pub fn get_seq_db(&self) -> Result<Arc<CSeqDB>, CException> {
        let mut m = self.x_m();
        if !m.m_DbInitialized {
            self.x_initialize_db(&mut m)?;
        }
        Ok(deref(m.m_SeqDb.as_ref())?.clone())
    }

    fn x_initialize_db(&self, m: &mut SMutable) -> Result<(), CException> {
        let seq_type = if self.is_protein() { ESeqType::eProtein } else { ESeqType::eNucleotide };
        let open = |nlist: Option<CSeqDBNegativeList>| CSeqDB::new(&self.m_DbName, seq_type, None, nlist.map(Arc::new));
        if let Some(list) = self.m_GiList.as_ref().filter(|l| !l.empty()) {
            m.m_SeqDb = Some(Arc::new(CSeqDB::new(&self.m_DbName, seq_type, Some(list.clone()), None)?));
        } else if let Some(list) = self.m_NegativeGiList.as_ref().filter(|l| !l.empty()) {
            if list.get_num_gis() > 0 {
                let mut gis = vec![];
                list.get_gi_list(&mut gis);
                let idset = CSeqDBIdSet::from_ids(&gis, EIdSetType::eGi, false);
                m.m_SeqDb = Some(Arc::new(CSeqDB::from_id_set(&self.m_DbName, seq_type, idset)?));
            } else if list.get_num_sis() > 0 {
                let mut sis = vec![];
                list.get_si_list(&mut sis);
                let seq_ids = CSeqDBNegativeList::new();
                seq_ids.set_list_info(&list.get_list_info());
                seq_ids.reserve_sis(sis.len());
                for iter in &sis {
                    seq_ids.add_si(iter);
                }
                m.m_SeqDb = Some(Arc::new(open(Some(seq_ids))?));
            } else if list.get_num_tax_ids() > 0 {
                let tax_ids = CSeqDBNegativeList::new();
                tax_ids.add_tax_ids(&list.get_tax_ids_list());
                m.m_SeqDb = Some(Arc::new(open(Some(tax_ids))?));
            } else if list.get_num_pigs() > 0 {
                let pigs = CSeqDBNegativeList::new();
                let mut pig_list = vec![];
                list.get_pig_list(&mut pig_list);
                pigs.set_pig_list(&pig_list);
                m.m_SeqDb = Some(Arc::new(open(Some(pigs))?));
            }
        } else {
            m.m_SeqDb = Some(Arc::new(open(None)?));
        }
        self.x_validate_masking_algorithm(m)?;

        debug_assert!(m.m_SeqDb.is_some());
        m.m_DbInitialized = true;
        Ok(())
    }

    fn x_validate_masking_algorithm(&self, m: &SMutable) -> Result<(), CException> {
        let Some(seqdb) = &m.m_SeqDb else {
            return Ok(());
        };
        if m.m_FilteringAlgorithmId <= 0 {
            return Ok(());
        }

        let mut supported_algorithms = vec![];
        seqdb.get_available_mask_algorithms(&mut supported_algorithms)?;
        if !supported_algorithms.contains(&m.m_FilteringAlgorithmId) {
            NCBI_THROW!(CBlastException, eInvalidOptions, s_unsupported_masking(m.m_FilteringAlgorithmId, self.is_protein(), &self.m_DbName));
        }
        Ok(())
    }
}

fn s_get_gis(list: &Option<Arc<CSeqDBGiList>>) -> Vec<TGi> {
    let mut retval = vec![];
    if let Some(list) = list.as_ref().filter(|l| !l.empty()) {
        list.get_gi_list(&mut retval);
    }
    retval
}

/// The message that the original builds here and in seqsrc_seqdb.cpp
pub(super) fn s_unsupported_masking(id: i32, is_protein: bool, dbname: &string) -> string {
    STR!("Masking algorithm ID ", id.to_string(), " is not supported in ", if is_protein { "protein" } else { "nucleotide" }, " '", dbname, "' BLAST database")
}
