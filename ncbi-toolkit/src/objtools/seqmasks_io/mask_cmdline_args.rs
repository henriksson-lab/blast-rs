//! objtools/seqmasks_io/mask_cmdline_args: the arguments that the programs for masking have in common.

/// Command line flag to specify the input
pub const kInput: &str = "in";
/// Command line flag to specify the input format
pub const kInputFormat: &str = "infmt";
/// Command line flag to specify the output
pub const kOutput: &str = "out";
/// Command line flag to specify the output format
pub const kOutputFormat: &str = "outfmt";

/// The first element in this array is the default input format
pub const kInputFormats: [&str; 2] = ["fasta", "blastdb"];
/// The first element in this array is the default output format
pub const kOutputFormats: [&str; 8] =
    ["interval", "fasta", "seqloc_asn1_bin", "seqloc_asn1_text", "seqloc_xml", "maskinfo_asn1_bin", "maskinfo_asn1_text", "maskinfo_xml"];
