//! util/util_misc: search for data files. The list of files to ignore is left out: nothing fills it.
use crate::corelib::ncbi_param::g_get_config_string;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::{CDirEntry, CFile};
use crate::corelib::ncbistr::{CTempString, NStr};
use crate::corelib::string;

/// Look for an NCBI application data file: in the directories of `NCBI_DATA_PATH`, then in the one
/// of `Data` in section `NCBI` of the configuration. Empty if not found.
pub fn g_find_data_file(name: CTempString) -> Result<string, CException> {
    let mut dirs: Vec<string> = Vec::new();
    if CDirEntry::is_absolute_path(name) {
        dirs.push(string::new());
    } else {
        let path = g_get_config_string("NCBI", "DataPath", "NCBI_DATA_PATH", "");
        let dir = g_get_config_string("NCBI", "Data", "", "");
        if !path.is_empty() {
            NStr::split(&path, b":", &mut dirs, NStr::fSplit_MergeDelimiters | NStr::fSplit_Truncate)?;
        }
        if !dir.is_empty() {
            dirs.push(dir);
        }
    }
    for dir in &dirs {
        let candidate = CDirEntry::make_path(dir, name, b"");
        if CFile::new(&candidate).exists() {
            return Ok(candidate);
        }
    }
    Ok(string::new()) // not found
}
