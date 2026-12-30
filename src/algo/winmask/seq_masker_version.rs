//! algo/winmask/seq_masker_version: the version of a component or of a file format.
use ncbi_toolkit::STR;
use ncbi_toolkit::corelib::string;

/// `CSeqMaskerVersion`, with the members of its base classes `CComponentVersionInfo` and `CVersionInfo`
#[derive(Clone, Debug)]
pub struct CSeqMaskerVersion {
    m_ComponentName: string,
    m_Major: i32,
    m_Minor: i32,
    m_PatchLevel: i32,
    ver_pfx_: string,
}

impl CSeqMaskerVersion {
    /// `ver_pfx` is empty by default in the original.
    pub fn new(component_name: &str, ver_major: i32, ver_minor: i32, patch_level: i32, ver_pfx: &str) -> Self {
        CSeqMaskerVersion { m_ComponentName: component_name.into(), m_Major: ver_major, m_Minor: ver_minor, m_PatchLevel: patch_level, ver_pfx_: ver_pfx.into() }
    }

    pub fn print(&self) -> string {
        STR!(self.m_ComponentName, ":", self.ver_pfx_, self.version_info_print())
    }

    /// `CVersionInfo::Print()`, for a version without a name
    fn version_info_print(&self) -> string {
        if self.m_Major < 0 {
            return string::new();
        }
        let mut os = STR!(self.m_Major.to_string(), ".", self.m_Minor.max(0).to_string());
        if self.m_PatchLevel >= 0 {
            os.extend(STR!(".", self.m_PatchLevel.to_string()));
        }
        os
    }
}
