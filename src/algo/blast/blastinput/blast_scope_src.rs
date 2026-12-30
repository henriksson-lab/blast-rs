//! algo/blast/blastinput/blast_scope_src: scopes with the data loaders that find sequences by id.
use ncbi_toolkit::STR;
use ncbi_toolkit::corelib::ncbiapp::{CNcbiApplicationAPI, CNcbiRegistry};
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbithr::CThread;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objmgr::object_manager::{CObjectManager, EIsDefault::eNonDefault};
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::objtools::data_loaders::blastdb::bdbloader::{CBlastDbDataLoader, EDbType};
use ncbi_toolkit::objtools::data_loaders::blastdb::bdbloader_rmt::CRemoteBlastDbDataLoader;
use ncbi_toolkit::objtools::data_loaders::genbank::gbloader::CGBDataLoader;
use ncbi_toolkit::objtools::data_loaders::genbank::id2::reader_id2::CId2Reader;
use std::sync::Arc;

/// Configuration structure for the CBlastScopeSource
#[derive(Clone)]
pub struct SDataLoaderConfig {
    /// Use the BLAST database data loaders
    pub m_UseBlastDbs: bool,
    /// Name of the BLAST database to use (only valid if m_UseBlastDbs is true)
    pub m_BlastDbName: string,
    /// Load protein data?
    pub m_IsLoadingProteins: bool,
    /// Use the Genbank data loader
    pub m_UseGenbank: bool,
    /// Use fixed size slices when fetching sequence data in the BLAST DB data loaders
    pub m_UseFixedSizeSlices: bool,
}

/// Configuration options for the SDataLoaderConfig
pub type EConfigOpts = i32;

impl SDataLoaderConfig {
    /// Default protein BLAST database to use for the BLAST database data loaders
    pub const kDefaultProteinBlastDb: &'static str = "nr";
    /// Default nucleotide BLAST database to use for the BLAST database data loaders
    pub const kDefaultNucleotideBlastDb: &'static str = "nt";

    /// Use the local BLAST database loader first, if this fails, use the remote BLAST database data loader
    pub const eUseBlastDbDataLoader: EConfigOpts = 0x1 << 0;
    /// Use the Genbank data loader
    pub const eUseGenbankDataLoader: EConfigOpts = 0x1 << 1;
    /// Do not add any data loaders
    pub const eUseNoDataLoaders: EConfigOpts = 0x1 << 2;
    pub const eDefault: EConfigOpts = Self::eUseBlastDbDataLoader | Self::eUseGenbankDataLoader;

    /// Constructor which uses the default BLAST databases
    pub fn new(load_proteins: bool, options: EConfigOpts) -> Self {
        Self::from_db_name(b"", load_proteins, options)
    }

    /// Constructor which allows the specification of a custom BLAST database
    pub fn from_db_name(dbname: &[u8], protein_data: bool, options: EConfigOpts) -> Self {
        let mut r = SDataLoaderConfig {
            m_UseFixedSizeSlices: true,
            m_UseBlastDbs: options & Self::eUseBlastDbDataLoader != 0,
            m_UseGenbank: options & Self::eUseGenbankDataLoader != 0,
            m_BlastDbName: dbname.to_vec(),
            m_IsLoadingProteins: protein_data,
        };
        // Load any overriding settings from the configuration file, if any
        if let Some(app) = CNcbiApplicationAPI::instance() {
            let registry = app.get_config();
            r.x_load_data_loaders_config(registry);
            r.x_load_blast_db_data_loader_config(registry);
        }
        r
    }

    /// Configures the BLAST database data loader to optimize the retrieval of *entire* large sequences. For
    /// retrieval of partial sequences, it is better not to call it.
    pub fn optimize_for_whole_large_sequence_retrieval(&mut self, value: bool) {
        self.m_UseFixedSizeSlices = !value;
    }

    /// Determine whether to use any data loaders
    pub fn use_data_loaders(&self) -> bool {
        self.m_UseBlastDbs || self.m_UseGenbank
    }

    /// Load the data loader configuration from the application's registry
    fn x_load_data_loaders_config(&mut self, registry: &CNcbiRegistry) {
        const kDataLoadersConfig: &[u8] = b"DATA_LOADERS";
        if registry.has_entry(b"BLAST", kDataLoadersConfig) {
            let loaders = registry.get(b"BLAST", kDataLoadersConfig).to_ascii_lowercase();
            let has = |name: &[u8]| loaders.windows(name.len()).any(|w| w == name);
            if !has(b"blastdb") {
                self.m_UseBlastDbs = false;
            }
            if !has(b"genbank") {
                self.m_UseGenbank = false;
            }
            if has(b"none") {
                self.m_UseBlastDbs = false;
                self.m_UseGenbank = false;
            }
        }
    }

    /// Load the BLAST database configured to search for the blastdb DATA_LOADERS option from the application's
    /// registry
    fn x_load_blast_db_data_loader_config(&mut self, registry: &CNcbiRegistry) {
        if !self.m_UseBlastDbs {
            self.m_BlastDbName.clear();
            return;
        }

        // if the database name has been set by the user, there's no need to read the configuration file
        if !self.m_BlastDbName.is_empty() {
            return;
        }

        let config_param: &[u8] = if self.m_IsLoadingProteins { b"BLASTDB_PROT_DATA_LOADER" } else { b"BLASTDB_NUCL_DATA_LOADER" };
        if registry.has_entry(b"BLAST", config_param) {
            self.m_BlastDbName = registry.get(b"BLAST", config_param);
        } else {
            self.m_BlastDbName = if self.m_IsLoadingProteins { Self::kDefaultProteinBlastDb } else { Self::kDefaultNucleotideBlastDb }.into();
        }
        debug_assert!(!self.m_BlastDbName.is_empty());
    }
}

/// `SDataLoaderConfig::operator==`
impl PartialEq for SDataLoaderConfig {
    fn eq(&self, rhs: &Self) -> bool {
        self.m_UseGenbank == rhs.m_UseGenbank
            && self.m_UseBlastDbs == rhs.m_UseBlastDbs
            && self.m_IsLoadingProteins == rhs.m_IsLoadingProteins
            && self.m_BlastDbName == rhs.m_BlastDbName
    }
}

/// Class whose purpose is to create CScope objects which have data loaders added with different priorities.
pub struct CBlastScopeSource {
    /// The configuration for this object
    m_Config: SDataLoaderConfig,
    /// Name of the BLAST database data loader
    m_BlastDbLoaderName: string,
    /// Name of the Genbank data loader
    m_GbLoaderName: string,
}

impl CBlastScopeSource {
    /// Priority for the BLAST Database data loader (should be greater than that of the object manager's own)
    const kBlastDbLoaderPriority: i32 = 80;
    /// Priority for the Genbank data loader
    const kGenbankLoaderPriority: i32 = 99;

    pub fn new(config: &SDataLoaderConfig) -> Result<Self, CException> {
        let mut r = CBlastScopeSource { m_Config: config.clone(), m_BlastDbLoaderName: string::new(), m_GbLoaderName: string::new() };
        let dbtype = if config.m_IsLoadingProteins { EDbType::eProtein } else { EDbType::eNucleotide };
        r.x_init_blast_database_data_loader(&config.m_BlastDbName, dbtype)?;
        r.x_init_genbank_data_loader();
        Ok(r)
    }

    /// Constructor which only registers the BLAST database data loader with the given handle, and uses the default
    /// configuration
    pub fn from_db_handle(db_handle: Arc<CSeqDB>) -> Result<Self, CException> {
        let config = SDataLoaderConfig::new(db_handle.get_sequence_type()? == ESeqType::eProtein, SDataLoaderConfig::eDefault);
        let mut r = CBlastScopeSource { m_Config: config, m_BlastDbLoaderName: string::new(), m_GbLoaderName: string::new() };
        if r.m_Config.m_UseBlastDbs {
            match CBlastDbDataLoader::register_in_object_manager_db(
                CObjectManager::get_instance(),
                db_handle.clone(),
                r.m_Config.m_UseFixedSizeSlices,
                eNonDefault,
                CObjectManager::kPriority_NotSet,
            ) {
                Ok((loader, _)) => r.m_BlastDbLoaderName = loader.get_name().to_vec(),
                Err(e) => {
                    // in case of error when initializing the BLAST database, just ignore the exception as the remote BLAST
                    // database data loader will be the fallback (just issue a warning)
                    err_post(eDiag_Warning, &STR!("Error initializing local BLAST database data loader: '", e.what(), "'"));
                    let dbtype = if db_handle.get_sequence_type()? == ESeqType::eProtein { EDbType::eProtein } else { EDbType::eNucleotide };
                    r.x_init_remote_blast_database_data_loader(db_handle.get_db_name_list(), dbtype)?;
                }
            }
        }
        r.x_init_genbank_data_loader();
        Ok(r)
    }

    fn x_init_blast_database_data_loader(&mut self, dbname: &string, dbtype: EDbType) -> Result<(), CException> {
        if !self.m_Config.m_UseBlastDbs {
            return Ok(());
        }
        let om = CObjectManager::get_instance();
        match CBlastDbDataLoader::register_in_object_manager(om, dbname, dbtype, self.m_Config.m_UseFixedSizeSlices, eNonDefault, CObjectManager::kPriority_NotSet) {
            Ok((loader, _)) => self.m_BlastDbLoaderName = loader.get_name().to_vec(),
            // if the database isn't found, ignore the exception as the remote BLAST database data loader will be tried next
            Err(e) if e.is_a("CSeqDBException") => self.x_init_remote_blast_database_data_loader(dbname, dbtype)?,
            Err(e) => return Err(e),
        }
        Ok(())
    }

    fn x_init_remote_blast_database_data_loader(&mut self, dbname: &string, dbtype: EDbType) -> Result<(), CException> {
        let om = CObjectManager::get_instance();
        match CRemoteBlastDbDataLoader::register_in_object_manager(om, dbname, dbtype, self.m_Config.m_UseFixedSizeSlices, eNonDefault, CObjectManager::kPriority_NotSet) {
            Ok((loader, _)) => self.m_BlastDbLoaderName = loader.get_name(),
            Err(e) if e.is_a("CSeqDBException") => err_post(eDiag_Warning, &STR!("Error initializing remote BLAST database data loader: ", e.get_msg())),
            Err(e) => return Err(e),
        }
        Ok(())
    }

    /// Registers the loader. It doesn't connect before it is asked for a sequence.
    fn x_init_genbank_data_loader(&mut self) {
        if !self.m_Config.m_UseGenbank {
            return;
        }
        let mut reader = CId2Reader::new(0);
        reader.set_preopen_connection(false);
        match CGBDataLoader::register_reader(CObjectManager::get_instance(), Arc::new(reader), eNonDefault, CObjectManager::kPriority_NotSet) {
            Ok((loader, _)) => self.m_GbLoaderName = loader.get_name(),
            Err(e) => {
                self.m_GbLoaderName.clear();
                err_post(eDiag_Warning, &STR!("Error initializing Genbank data loader: ", e.get_msg()));
            }
        }
    }

    /// Add the data loader configured in the object to the provided scope. Use when the scope already has some data
    /// loaders or top level entries.
    pub fn add_data_loaders(&self, scope: &CScope) -> Result<(), CException> {
        let blastdb_loader_priority = Self::kBlastDbLoaderPriority + (s_count_blast_db_data_loaders() - 1);

        // Note that these priorities are needed so that the CScope::AddXXX methods don't add data to the scope with
        // a higher priority
        if !self.m_BlastDbLoaderName.is_empty() {
            scope.add_data_loader(&self.m_BlastDbLoaderName, blastdb_loader_priority)?;
        }
        if !self.m_GbLoaderName.is_empty() {
            scope.add_data_loader(&self.m_GbLoaderName, Self::kGenbankLoaderPriority)?;
        }
        Ok(())
    }

    /// Create a new, properly configured CScope
    pub fn new_scope(&self) -> Result<CScope, CException> {
        let retval = CScope::new();
        self.add_data_loaders(&retval)?;
        Ok(retval)
    }

    /// Removes the BLAST database data loader from the object manager.
    pub fn revoke_blast_db_data_loader(&mut self) -> Result<(), CException> {
        if !self.m_BlastDbLoaderName.is_empty() {
            CObjectManager::get_instance().revoke_data_loader(&self.m_BlastDbLoaderName)?;
            self.m_BlastDbLoaderName.clear();
        }
        Ok(())
    }

    /// Retrieves the BLAST database data loader name
    pub fn get_blast_db_loader_name(&self) -> &string {
        &self.m_BlastDbLoaderName
    }
}

/// Counts the number of BLAST database data loaders registered in the object manager. This is needed so that the
/// priorities of the BLAST databases can be adjusted accordingly when multiple BLAST database data loaders are added
/// to CScope objects
fn s_count_blast_db_data_loaders() -> i32 {
    let mut loader_names = Vec::new();
    CObjectManager::get_instance().get_registered_names(&mut loader_names);
    let t_id = CThread::get_self();
    let prefix = if t_id != 0 { format!("BLASTDB_THREAD{t_id}_") } else { "BLASTDB_".to_string() };
    loader_names.iter().filter(|name| name.windows(prefix.len()).any(|w| w == prefix.as_bytes())).count() as i32
}
