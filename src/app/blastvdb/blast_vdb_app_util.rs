//! app/blastvdb/blast_vdb_app_util: what the programs for SRA runs and WGS projects have in common.
#![allow(non_upper_case_globals, non_snake_case)]
use crate::algo::blast::api::blast_results::CSearchResultSet;
use crate::algo::blast::api::version::blast_version_print;
use crate::algo::blast::vdb::vdb_blast::GetPackageVersion;
use crate::algo::blast::vdb::vdb2blast_util::CVDBBlastUtil;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CDirEntry;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::CSeq_id;
use ncbi_toolkit::objects::seq_id_handle::CSeq_id_Handle;
use ncbi_toolkit::objmgr::bioseq_handle::CBioseq_Handle;
use ncbi_toolkit::objmgr::object_manager::{CObjectManager, EIsDefault::*};
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::data_loaders::genbank::gbloader::{CGBDataLoader, CGBLoaderParams};
use ncbi_toolkit::sra::data_loaders::csra::csraloader::CCSRADataLoader;
use ncbi_toolkit::sra::data_loaders::wgs::wgsloader::CWGSDataLoader;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::collections::BTreeSet;

pub const BLAST_SRA_EXIT_SUCCESS: i32 = 0;
pub const BLAST_SRA_INPUT_ERROR: i32 = 1;
pub const BLAST_SRA_ENGINE_ERROR: i32 = 2;
pub const BLAST_SRA_UNKNOWN_ERROR: i32 = 255;

/// `CBlastVdbVersion::Print`
pub fn blast_vdb_version_print() -> string {
    let version = unsafe { std::ffi::CStr::from_ptr(GetPackageVersion()) };
    STR!(blast_version_print(), "\nncbi-vdb: ", version.to_bytes())
}

/// The sequences of the subjects, sorted by id
pub fn sort_and_fetch_seq_data(results: &CSearchResultSet, scope: &CScope) -> Result<Vec<Option<CBioseq_Handle>>, CException> {
    const kSubjRow: i32 = 1;
    let mut seqids = BTreeSet::new();
    for result in results.iter().filter(|x| x.has_alignments()) {
        for aln in result.get_seq_align().iter().flat_map(|x| x.0.iter()) {
            seqids.insert(CSeq_id_Handle::get_handle(aln.get_seq_id(kSubjRow)?));
        }
    }
    let sorted_ids: Vec<CSeq_id> = seqids.iter().map(|x| x.get_seq_id().clone()).collect();
    scope.get_bioseq_handles(&sorted_ids)
}

fn s_register_local_data_loader(search_list: &mut Vec<string>, local_paths: &BTreeSet<string>, om: &CObjectManager, dl_local: &mut Vec<string>) -> Result<(), CException> {
    for path in local_paths {
        let mut sra_files = vec![];
        let mut wgs_files = vec![];
        search_list.retain(|x| {
            if CDirEntry::get_dir(x) != *path {
                return true;
            }
            let fname = CDirEntry::get_name(x);
            if CVDBBlastUtil::is_sra(&fname) { &mut sra_files } else { &mut wgs_files }.push(fname);
            false
        });
        if !sra_files.is_empty() {
            dl_local.push(CCSRADataLoader::register_files(om, path, &sra_files, eDefault, CObjectManager::kPriority_Default)?.0.get_name());
        }
        if !wgs_files.is_empty() {
            dl_local.push(CWGSDataLoader::register_files(om, path, &wgs_files, eDefault, CObjectManager::kPriority_Default)?.0.get_name());
        }
    }
    Ok(())
}

/// `GetVDBScope`: a scope with the loaders for these runs and projects, and for GenBank
pub fn get_vdb_scope(dbAllNames: &string) -> Result<CScope, CException> {
    if dbAllNames.is_empty() {
        NCBI_THROW!(CException, eInvalid, "Empty DBs\n");
    }

    let mut search_list = vec![];
    NStr::split(dbAllNames, b" ", &mut search_list, NStr::fSplit_Tokenize)?;
    let mut db_names = vec![];
    let mut local_paths = BTreeSet::new();
    search_list.retain(|sp| {
        let exists = CDirEntry::exists(sp);
        if exists {
            local_paths.insert(CDirEntry::get_dir(sp));
        } else {
            db_names.push(sp.clone());
        }
        exists
    });

    let om = CObjectManager::get_instance();
    let mut names = vec![];
    om.get_registered_names(&mut names);
    for it in &names {
        om.revoke_data_loader(it)?;
    }

    let mut dl_local = vec![];
    if !search_list.is_empty() {
        s_register_local_data_loader(&mut search_list, &local_paths, om, &mut dl_local)?;
    }

    let num_sra = db_names.iter().filter(|x| CVDBBlastUtil::is_sra(x)).count();
    let mut wgs = string::new();
    let mut sra = string::new();
    if num_sra < db_names.len() {
        wgs = CWGSDataLoader::register_in_object_manager(om, eDefault, CObjectManager::kPriority_Default)?.0.get_name();
    }
    if num_sra > 0 {
        sra = CCSRADataLoader::register_in_object_manager(om, eDefault, CObjectManager::kPriority_Default)?.0.get_name();
    }

    let scope = CScope::new();
    for name in &dl_local {
        scope.add_data_loader(name, CObjectManager::kPriority_Local)?;
    }
    if !sra.is_empty() {
        scope.add_data_loader(&sra, CObjectManager::kPriority_Replace)?;
    }
    if !wgs.is_empty() {
        scope.add_data_loader(&wgs, CObjectManager::kPriority_Replace)?;
    }
    scope.add_data_loader(&CGBDataLoader::register_in_object_manager(om, &CGBLoaderParams::default(), eNonDefault, CObjectManager::kPriority_Default)?.0.get_name(), CObjectManager::kPriority_Loader)?;
    Ok(scope)
}
