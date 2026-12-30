//! algo/blast/api/version: the version of BLAST and its publications.
use ncbi_toolkit::STR;
use crate::algo::blast::core::blast_engine::*;
use ncbi_toolkit::corelib::string;

/// `CBlastVersion().Print()`: the version of the BLAST engine
pub fn blast_version_print() -> string {
    STR!(kBlastMajorVersion.to_string(), ".", kBlastMinorVersion.to_string(), ".", kBlastPatchVersion.to_string(), "+")
}

/// `CVersionInfo::Print()` of the version, without the '+' that `CBlastVersion::Print()` adds
pub fn version_info_print() -> string {
    STR!(kBlastMajorVersion.to_string(), ".", kBlastMinorVersion.to_string(), ".", kBlastPatchVersion.to_string())
}

/// Class to keep track of the various BLAST references
pub struct CReference;

/// `CReference::EPublication`: Reference publications
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EPublication {
    /// 1997 NAR paper
    eGappedBlast = 0,
    /// 1998 NAR paper
    ePhiBlast,
    /// 2000 J Compt Biol paper
    eMegaBlast,
    /// 2001 NAR paper
    eCompBasedStats,
    /// submitted for publication
    eCompAdjustedMatrices,
    /// 2008 Bioinformatics on indexed megablast
    eIndexedMegablast,
    /// 2012 Biology Direct on DeltaBLAST
    eDeltaBlast,
    /// Used as sentinel value
    eMaxPublications,
}

/// References for the various BLAST publications
const kReferences: [&str; EPublication::eMaxPublications as usize + 1] = [
    "Stephen F. Altschul, Thomas L. Madden, Alejandro A. Sch&auml;ffer, Jinghui Zhang, Zheng Zhang, Webb Miller, and David J. Lipman (1997), \"Gapped BLAST and PSI-BLAST: a new generation of protein database search programs\", Nucleic Acids Res. 25:3389-3402.",
    "Zheng Zhang, Alejandro A. Sch&auml;ffer, Webb Miller, Thomas L. Madden, David J. Lipman, Eugene V. Koonin, and Stephen F. Altschul (1998), \"Protein sequence similarity searches using patterns as seeds\", Nucleic Acids Res. 26:3986-3990.",
    "Zheng Zhang, Scott Schwartz, Lukas Wagner, and Webb Miller (2000), \"A greedy algorithm for aligning DNA sequences\", J Comput Biol 2000; 7(1-2):203-14.",
    "Alejandro A. Sch&auml;ffer, L. Aravind, Thomas L. Madden, Sergei Shavirin, John L. Spouge, Yuri I. Wolf, Eugene V. Koonin, and Stephen F. Altschul (2001), \"Improving the accuracy of PSI-BLAST protein database searches with composition-based statistics and other refinements\", Nucleic Acids Res. 29:2994-3005.",
    "Stephen F. Altschul, John C. Wootton, E. Michael Gertz, Richa Agarwala, Aleksandr Morgulis, Alejandro A. Sch&auml;ffer, and Yi-Kuo Yu (2005) \"Protein database searches using compositionally adjusted substitution matrices\", FEBS J. 272:5101-5109.",
    "Aleksandr Morgulis, George Coulouris, Yan Raytselis, Thomas L. Madden, Richa Agarwala, Alejandro A. Sch&auml;ffer (2008), \"Database Indexing for Production MegaBLAST Searches\", Bioinformatics 24:1757-1764.",
    "Grzegorz M. Boratyn, Alejandro A. Schaffer, Richa Agarwala, Stephen F. Altschul, David J. Lipman and Thomas L. Madden (2012) \"Domain enhanced lookup time accelerated BLAST\", Biology Direct 7:12.",
    "", /* eMaxPublications */
];

const kPubMedUrls: [&str; EPublication::eMaxPublications as usize + 1] = [
    "//www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=Retrieve&list_uids=9254694&dopt=Citation",
    "//www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=Retrieve&list_uids=9705509&dopt=Citation",
    "//www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=Retrieve&list_uids=10890397&dopt=Citation",
    "//www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=Retrieve&list_uids=11452024&dopt=Citation",
    "//www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=Retrieve&list_uids=16218944&dopt=Citation",
    "//www.ncbi.nlm.nih.gov/pubmed/18567917",
    "//www.ncbi.nlm.nih.gov/pubmed/22510480",
    "", /* eMaxPublications */
];

impl CReference {
    /// Reference for requested publication
    pub fn get_string(pub_: EPublication) -> &'static str {
        kReferences[pub_ as usize]
    }

    /// Reference for requested publication (but free of HTML references)
    pub fn get_html_free_string(pub_: EPublication) -> string {
        Self::get_string(pub_).replacen("&auml;", "a", 1).into_bytes()
    }

    /// Pubmed URL to retrieve a specific publication
    pub fn get_pubmed_url(pub_: EPublication) -> &'static str {
        kPubMedUrls[pub_ as usize]
    }
}
