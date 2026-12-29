//! objtools/align_format/format_flags: names of the formatting options and the fields of the tabular formats.
use crate::STR;
use crate::corelib::string;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};

pub const kArgOutputFormat: &str = "outfmt";
pub const kDfltArgOutputFormat: i32 = 0;
pub const kDfltArgTabularOutputFmtTag: &str = "std";
pub const kNumTabularOutputFormatSpecifiers: usize = 50;
pub const kArgShowGIs: &str = "show_gis";
pub const kDfltArgShowGIs: bool = false;
pub const kArgNumDescriptions: &str = "num_descriptions";
pub const kDfltArgNumDescriptions: usize = 500;
pub const kArgNumAlignments: &str = "num_alignments";
pub const kDfltArgNumAlignments: usize = 250;
pub const kArgProduceHtml: &str = "html";
pub const kDfltArgProduceHtml: bool = false;
pub const kDfltLineLength: usize = 60;
pub const kArgAlignSeqList: &str = "alignseqlist";
pub const kArgMetadata: &str = "searchmetadata";
pub const kArgQueryIndex: &str = "queryindex";
pub const kArgSortHits: &str = "sorthits";
pub const kArgSortHSPs: &str = "sorthsps";
pub const kNumSAMOutputFormatSpecifiers: usize = 2;

static s_IsIgBlast: AtomicBool = AtomicBool::new(false);

/// `kDfltArgTabularOutputFmt`: a variable in the original, changed for IgBLAST
pub fn k_dflt_arg_tabular_output_fmt() -> &'static str {
    if s_IsIgBlast.load(Relaxed) {
        "qseqid sseqid pident length mismatch gapopen gaps qstart qend sstart send evalue bitscore"
    } else {
        "qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore"
    }
}

/// Enumeration for all fields that are supported in the tabular output
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub enum ETabularField {
    /// Query Seq-id(s)
    eQuerySeqId,
    /// Query gi
    eQueryGi,
    /// Query accession
    eQueryAccession,
    /// Query accession.version
    eQueryAccessionVersion,
    /// Query sequence length
    eQueryLength,
    /// Subject Seq-id(s)
    eSubjectSeqId,
    /// If multiple redundant sequences, all sets
    eSubjectAllSeqIds,
    /// Subject gi
    eSubjectGi,
    /// All subject gis
    eSubjectAllGis,
    /// Subject accession
    eSubjectAccession,
    /// Subject accession.version
    eSubjAccessionVersion,
    /// All subject accessions, separated by ';'
    eSubjectAllAccessions,
    /// Subject sequence length
    eSubjectLength,
    /// Start of alignment in query
    eQueryStart,
    /// End of alignment in query
    eQueryEnd,
    /// Start of alignment in subject
    eSubjectStart,
    /// End of alignment in subject
    eSubjectEnd,
    /// Aligned part of query sequence
    eQuerySeq,
    /// Aligned part of subject sequence
    eSubjectSeq,
    /// Expect value
    eEvalue,
    /// Bit score
    eBitScore,
    /// Raw score
    eScore,
    /// Alignment length
    eAlignmentLength,
    /// Percentage of identical matches
    ePercentIdentical,
    /// Number of identical matches
    eNumIdentical,
    /// Number of mismatches
    eMismatches,
    /// Number of positive-scoring matches
    ePositives,
    /// Number of gap openings
    eGapOpenings,
    /// Total number of gaps
    eGaps,
    /// Percentage of positive-scoring matches
    ePercentPositives,
    /// Query and subject frames separated by a '/'
    eFrames,
    /// Query frame
    eQueryFrame,
    /// Subject frame
    eSubjFrame,
    /// BLAST traceback operations.
    eBTOP,
    /// Subject Tax IDs
    eSubjectTaxIds,
    /// Subject Scientific Names
    eSubjectSciNames,
    /// Subject Common Names
    eSubjectCommonNames,
    /// Subject Blast Names
    eSubjectBlastNames,
    /// Subject Super Kingdoms
    eSubjectSuperKingdoms,
    /// Only the first subject defline
    eSubjectTitle,
    /// All subject deflines
    eSubjectAllTitles,
    /// Subject Strand
    eSubjectStrand,
    /// Query Coverage per Subject
    eQueryCovSubject,
    /// Query Coverage per Seqalign
    eQueryCovSeqalign,
    /// Query Coverage per Subject
    eQueryCovUniqSubject,
    /// Subject Tax ID
    eSubjectTaxId,
    /// Subject Scientific Name
    eSubjectSciName,
    /// Subject Common Name
    eSubjectCommonName,
    /// Subject Blast Name
    eSubjectBlastName,
    /// Subject Super Kingdom
    eSubjectSuperKingdom,
    /// Sentinel value
    eMaxTabularField,
}
pub use ETabularField::*;

/// Structure to store the format specification strings, their description and their corresponding enumeration
pub struct SFormatSpec {
    /// Format specification name
    pub name: &'static str,
    /// A description of what the above name represents
    pub description: &'static str,
    /// Enumeration that corresponds to this field
    pub field: ETabularField,
}

/// Array containing the supported output formats for tabular output.
pub static sc_FormatSpecifiers: [SFormatSpec; kNumTabularOutputFormatSpecifiers] = [
    SFormatSpec { name: "qseqid", description: "Query Seq-id", field: eQuerySeqId },
    SFormatSpec { name: "qgi", description: "Query GI", field: eQueryGi },
    SFormatSpec { name: "qacc", description: "Query accession", field: eQueryAccession },
    SFormatSpec { name: "qaccver", description: "Query accession.version", field: eQueryAccessionVersion },
    SFormatSpec { name: "qlen", description: "Query sequence length", field: eQueryLength },
    SFormatSpec { name: "sseqid", description: "Subject Seq-id", field: eSubjectSeqId },
    SFormatSpec { name: "sallseqid", description: "All subject Seq-id(s), separated by a ';'", field: eSubjectAllSeqIds },
    SFormatSpec { name: "sgi", description: "Subject GI", field: eSubjectGi },
    SFormatSpec { name: "sallgi", description: "All subject GIs", field: eSubjectAllGis },
    SFormatSpec { name: "sacc", description: "Subject accession", field: eSubjectAccession },
    SFormatSpec { name: "saccver", description: "Subject accession.version", field: eSubjAccessionVersion },
    SFormatSpec { name: "sallacc", description: "All subject accessions", field: eSubjectAllAccessions },
    SFormatSpec { name: "slen", description: "Subject sequence length", field: eSubjectLength },
    SFormatSpec { name: "qstart", description: "Start of alignment in query", field: eQueryStart },
    SFormatSpec { name: "qend", description: "End of alignment in query", field: eQueryEnd },
    SFormatSpec { name: "sstart", description: "Start of alignment in subject", field: eSubjectStart },
    SFormatSpec { name: "send", description: "End of alignment in subject", field: eSubjectEnd },
    SFormatSpec { name: "qseq", description: "Aligned part of query sequence", field: eQuerySeq },
    SFormatSpec { name: "sseq", description: "Aligned part of subject sequence", field: eSubjectSeq },
    SFormatSpec { name: "evalue", description: "Expect value", field: eEvalue },
    SFormatSpec { name: "bitscore", description: "Bit score", field: eBitScore },
    SFormatSpec { name: "score", description: "Raw score", field: eScore },
    SFormatSpec { name: "length", description: "Alignment length", field: eAlignmentLength },
    SFormatSpec { name: "pident", description: "Percentage of identical matches", field: ePercentIdentical },
    SFormatSpec { name: "nident", description: "Number of identical matches", field: eNumIdentical },
    SFormatSpec { name: "mismatch", description: "Number of mismatches", field: eMismatches },
    SFormatSpec { name: "positive", description: "Number of positive-scoring matches", field: ePositives },
    SFormatSpec { name: "gapopen", description: "Number of gap openings", field: eGapOpenings },
    SFormatSpec { name: "gaps", description: "Total number of gaps", field: eGaps },
    SFormatSpec { name: "ppos", description: "Percentage of positive-scoring matches", field: ePercentPositives },
    SFormatSpec { name: "frames", description: "Query and subject frames separated by a '/'", field: eFrames },
    SFormatSpec { name: "qframe", description: "Query frame", field: eQueryFrame },
    SFormatSpec { name: "sframe", description: "Subject frame", field: eSubjFrame },
    SFormatSpec { name: "btop", description: "Blast traceback operations (BTOP)", field: eBTOP },
    SFormatSpec { name: "staxid", description: "Subject Taxonomy ID", field: eSubjectTaxId },
    SFormatSpec { name: "ssciname", description: "Subject Scientific Name", field: eSubjectSciName },
    SFormatSpec { name: "scomname", description: "Subject Common Name", field: eSubjectCommonName },
    SFormatSpec { name: "sblastname", description: "Subject Blast Name", field: eSubjectBlastName },
    SFormatSpec { name: "sskingdom", description: "Subject Super Kingdom", field: eSubjectSuperKingdom },
    SFormatSpec { name: "staxids", description: "unique Subject Taxonomy ID(s), separated by a ';'\n\t\t\t (in numerical order)", field: eSubjectTaxIds },
    SFormatSpec { name: "sscinames", description: "unique Subject Scientific Name(s), separated by a ';'", field: eSubjectSciNames },
    SFormatSpec { name: "scomnames", description: "unique Subject Common Name(s), separated by a ';'", field: eSubjectCommonNames },
    SFormatSpec { name: "sblastnames", description: "unique Subject Blast Name(s), separated by a ';'\n\t\t\t (in alphabetical order)", field: eSubjectBlastNames },
    SFormatSpec { name: "sskingdoms", description: "unique Subject Super Kingdom(s), separated by a ';'\n\t\t\t (in alphabetical order) ", field: eSubjectSuperKingdoms },
    SFormatSpec { name: "stitle", description: "Subject Title", field: eSubjectTitle },
    SFormatSpec { name: "salltitles", description: "All Subject Title(s), separated by a '<>'", field: eSubjectAllTitles },
    SFormatSpec { name: "sstrand", description: "Subject Strand", field: eSubjectStrand },
    SFormatSpec { name: "qcovs", description: "Query Coverage Per Subject", field: eQueryCovSubject },
    SFormatSpec { name: "qcovhsp", description: "Query Coverage Per HSP", field: eQueryCovSeqalign },
    SFormatSpec { name: "qcovus", description: "Query Coverage Per Unique Subject (blastn only)", field: eQueryCovUniqSubject },
];

/// Returns a string documenting the available format specifiers
pub fn describe_tabular_output_format_specifiers(is_igblast: bool) -> string {
    if is_igblast {
        s_IsIgBlast.store(true, Relaxed);
    }
    let mut os = String::new();
    for spec in &sc_FormatSpecifiers {
        os += &format!("\t{:>10} means {}\n", spec.name, spec.description);
    }
    STR!(
        os,
        "When not provided, the default value is:\n'",
        k_dflt_arg_tabular_output_fmt(),
        "', which is equivalent to the keyword '",
        kDfltArgTabularOutputFmtTag,
        "'"
    )
}

/// Enumeration for the options of the SAM format
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ESAMField {
    /// Include seq data
    eSAM_SeqData,
    /// Subject as reference seqs
    eSAM_SubjAsRefSeq,
}
pub use ESAMField::*;

pub struct SSAMFormatSpec {
    pub name: &'static str,
    pub description: &'static str,
    pub field: ESAMField,
}

pub static sc_SAMFormatSpecifiers: [SSAMFormatSpec; kNumSAMOutputFormatSpecifiers] = [
    SSAMFormatSpec { name: "SQ", description: "Include Sequence Data", field: eSAM_SeqData },
    SSAMFormatSpec { name: "SR", description: "Subject as Reference Seq", field: eSAM_SubjAsRefSeq },
];

pub fn describe_sam_output_format_specifiers() -> string {
    let mut os = String::new();
    for spec in &sc_SAMFormatSpecifiers {
        os += &format!("\t{:>10} means {}\n", spec.name, spec.description);
    }
    os.into()
}
