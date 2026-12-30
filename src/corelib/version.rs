//! corelib/version: what `-version` and its longer forms print (`CVersionAPI`).
//!
//! What the original knows from its build is empty here, and then left out as there: dates, revisions, configuration.
use super::ncbistr::NStr;
use super::string;
use crate::STR;

/// `CVersionInfo`: major and minor version, and the patch level, from their text
struct CVersionInfo(Vec<string>);

impl CVersionInfo {
    fn new(version: &[u8]) -> Self {
        // `CBlastVersion` adds a "+" in `Print()` only
        CVersionInfo(version.strip_suffix(b"+").unwrap_or(version).split(|c| *c == b'.').map(|x| x.to_vec()).collect())
    }

    fn part(&self, i: usize) -> &[u8] {
        self.0.get(i).map_or(b"0", |x| x)
    }

    fn print_xml(&self) -> string {
        STR!("<version_info major=\"", self.part(0), "\" minor=\"", self.part(1), "\" patch_level=\"", self.part(2), "\"/>\n")
    }

    fn print_json(&self) -> string {
        STR!("{\"major\": ", self.part(0), ", \"minor\": ", self.part(1), ", \"patch_level\": ", self.part(2), "}")
    }
}

/// `SBuildInfo::m_extra`: names for text, for XML and JSON, and values. The version of NCBI's stable components is that of the
/// sources this was translated from.
type TExtra<'a> = Vec<(&'static str, &'static str, &'a [u8])>;

pub struct CVersionAPI<'a> {
    /// with the "+" of BLAST
    pub m_VersionInfo: &'a [u8],
    /// name and version
    pub m_Package: (&'a [u8], &'a [u8]),
}

impl CVersionAPI<'_> {
    fn x_signature() -> string {
        STR!(if cfg!(debug_assertions) { "rustc-Debug" } else { "rustc-Release" }, "--", std::env::consts::ARCH, "-", std::env::consts::OS)
    }

    fn x_package_info() -> TExtra<'static> {
        vec![("Stable-Components-Version", "stable_components_version", b"29"), ("Production-Version", "production_version", b"20250122")]
    }

    fn x_build_info(appname: &[u8]) -> TExtra<'_> {
        vec![("Stable-Components-Version", "stable_components_version", b"29"), ("Built-As", "built_as", appname)]
    }

    /// `Print(appname, fVersionInfo | fPackageShort)`
    pub fn print_short(&self, appname: &[u8]) -> string {
        STR!(appname, ": ", self.m_VersionInfo, "\n Package: ", self.m_Package.0, " ", self.m_Package.1, "\n")
    }

    /// `Print(appname)`
    pub fn print(&self, appname: &[u8]) -> string {
        let mut os = self.print_short(appname);
        os.extend(STR!(" Package-Config:  \n Build-Signature:  ", Self::x_signature(), "\n GI-64bit:  TRUE\n"));
        for (name, _, value) in Self::x_build_info(appname) {
            os.extend(STR!(" ", name, ":  ", value, "\n"));
        }
        os
    }

    pub fn print_xml(&self, appname: &[u8]) -> string {
        let build_info = |extra: TExtra| {
            let mut os = b"<build_info>\n".to_vec();
            for (_, name, value) in extra {
                os.extend(STR!("<", name, ">", NStr::xml_encode(value), "</", name, ">\n"));
            }
            STR!(os, "</build_info>\n")
        };
        STR!(
            "<?xml version=\"1.0\"?>\n<ncbi_version xmlns=\"ncbi:version\"\n  xmlns:xs=\"http://www.w3.org/2001/XMLSchema-instance\"\n  ",
            "xs:schemaLocation=\"ncbi:version ncbi_version.xsd\">\n",
            "<appname>", NStr::xml_encode(appname), "</appname>\n",
            CVersionInfo::new(self.m_VersionInfo).print_xml(),
            "<package name=\"", NStr::xml_encode(self.m_Package.0), "\">\n",
            CVersionInfo::new(self.m_Package.1).print_xml(),
            build_info(Self::x_package_info()),
            "<config></config>\n</package>\n<build_signature>", Self::x_signature(), "</build_signature>\n",
            build_info(Self::x_build_info(appname)),
            "</ncbi_version>\n"
        )
    }

    pub fn print_json(&self, appname: &[u8]) -> string {
        let quoted = |x: &[u8]| STR!("\"", x, "\"");
        let build_info = |extra: TExtra| {
            let extra: Vec<string> = extra.iter().map(|(_, name, value)| STR!("\"", name, "\": ", quoted(value))).collect();
            STR!("{", extra.join(&b", "[..]), "}")
        };
        STR!(
            "{\n  \"ncbi_version\": {\n    \"appname\": ", quoted(appname), ",\n",
            "    \"version_info\": ", CVersionInfo::new(self.m_VersionInfo).print_json(), ",\n",
            "    \"component\": [],\n",
            "    \"package\": {\n      \"name\": ", quoted(self.m_Package.0), ",\n",
            "      \"version_info\": ", CVersionInfo::new(self.m_Package.1).print_json(), ",\n",
            "      \"build_info\": ", build_info(Self::x_package_info()), ",\n      \"config\": \"\"},\n",
            "    \"build_signature\": ", quoted(&Self::x_signature()), ",\n",
            "    \"build_info\": ", build_info(Self::x_build_info(appname)),
            "\n  }\n}\n"
        )
    }
}
