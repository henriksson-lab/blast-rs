//! app/magicblast/magicblast_util: the reports of Magic-BLAST in tabular, SAM and ASN.1 format.
//!
//! The reports of reads are written to a string, for which the original has an `ostringstream`.
use crate::algo::blast::api::blast_seqinfosrc::get_sequence_length_and_id_ranked;
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::magicblast::*;
use crate::algo::blast::blastinput::blast_args::{EOutputFormat, eFasta, eTabular};
use crate::algo::blast::core::blast_options::{MAGICBLAST_MAX_INSERT_SIZE_NONSPLICED, MAGICBLAST_MAX_INSERT_SIZE_SPLICED};
use crate::algo::blast::core::blast_query_info::*;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::sequence::consensus_splice::{is_consensus_splice, is_known_non_consensus_splice};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objects::general::{CObject_id, CUser_field_C_Data};
use ncbi_toolkit::objects::seq::*;
use ncbi_toolkit::objects::seqalign::seq_align::CSeqalignException;
use ncbi_toolkit::objects::seqalign::*;
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::objects::seqres::*;
use ncbi_toolkit::objects::seqset::{CBioseq_set, CSeq_entry};
use ncbi_toolkit::objtools::align_format::align_format_util::ostream_double;
use ncbi_toolkit::serial::objistrasnb::eFNP_Default;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use ncbi_toolkit::util::range::CRange;
use ncbi_toolkit::util::sequtil::CSeqUtil;
use ncbi_toolkit::util::sequtil::sequtil_convert::CSeqConvert;
use ncbi_toolkit::util::sequtil::sequtil_manip::CSeqManip;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::collections::HashMap;
use std::sync::Arc;

/// Specifiers for strand specific output
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum E_StrandSpecificity {
    eNonSpecific = 0,
    eFwdRev,
    eRevFwd,
}
use E_StrandSpecificity::*;

type TQueryMap<'a> = HashMap<string, &'a CBioseq>;

const sep: &[u8] = b"\t";

/// `ostr << value`
macro_rules! PUT {
    ($ostr:expr $(, $value:expr)* $(,)?) => {{ $($ostr.extend_from_slice(($value).as_ref());)* }};
}

fn s(i: impl std::fmt::Display) -> string {
    i.to_string().into_bytes()
}

fn s_complement(c: u8) -> u8 {
    match c {
        b'A' => b'T',
        b'a' => b't',
        b'C' => b'G',
        b'c' => b'g',
        b'G' => b'C',
        b'g' => b'c',
        b'T' => b'A',
        b't' => b'a',
        b'N' => b'N',
        b'n' => b'n',
        b'-' => b'-',
        _ => b'x',
    }
}

fn s_get_bare_id(id: &CSeq_id) -> string {
    match id {
        // Gis are printed with the bar
        CSeq_id::e_Gi(_) => id.as_fasta_string(),
        CSeq_id::e_General(dbt) => match &dbt.tag {
            CObject_id::e_Str(str) => str.clone(),
            CObject_id::e_Id(id) => s(id),
            CObject_id::e_not_set => string::new(),
        },
        _ => id.get_seq_id_string(true),
    }
}

/// The last title of the descriptions
fn s_get_title(bioseq: &CBioseq) -> Option<&string> {
    bioseq.descr.iter().flat_map(|d| d.0.iter()).filter_map(|it| if let CSeqdesc::e_Title(title) = it { Some(title) } else { None }).next_back()
}

/// `tokens[0]` of the title. An empty title has none, for which the original has undefined behaviour.
fn s_first_token(title: &string) -> Result<string, CException> {
    let mut tokens = Vec::new();
    NStr::split(title, b" ", &mut tokens, 0)?;
    Ok(tokens.into_iter().next().unwrap_or_default())
}

fn s_get_sequence_id(bioseq: &CBioseq) -> Result<string, CException> {
    let retval = s_get_title(bioseq).map(s_first_token).transpose()?.unwrap_or_default();
    Ok(if retval.is_empty() { s_get_bare_id(deref(bioseq.get_first_id())?) } else { retval })
}

fn s_get_fasta_defline(bioseq: &CBioseq) -> Result<string, CException> {
    match s_get_title(bioseq) {
        Some(title) if !title.is_empty() => Ok(title.clone()),
        _ => Ok(s_get_bare_id(deref(bioseq.get_first_id())?)),
    }
}

fn s_create_query_map(query_batch: &CBioseq_set) -> Result<TQueryMap<'_>, CException> {
    let mut query_map = TQueryMap::new();
    for it in &query_batch.seq_set {
        let CSeq_entry::e_Seq(bioseq) = it else { unreachable!("the sources of reads only give sequences") };
        let Some(seq_id) = bioseq.get_first_id() else {
            NCBI_THROW!(CException, eInvalid, "Missing Sequence Id");
        };
        query_map.insert(seq_id.get_seq_id_string(false), bioseq);
    }
    Ok(query_map)
}

fn s_get_query_bioseq<'a>(queries: &TQueryMap<'a>, seqid: &CSeq_id) -> Result<&'a CBioseq, CException> {
    match queries.get(&seqid.get_seq_id_string(false)) {
        Some(it) => Ok(it),
        None => NCBI_THROW!(CException, eInvalid, STR!("Query Bioseq not found for id: ", s_get_bare_id(seqid))),
    }
}

fn s_get_query_sequence(bioseq: &CBioseq, range: &CRange<TSeqPos>, reverse_complement: bool) -> Result<string, CException> {
    let mut sequence = string::new();
    let convert = |src: &[u8], coding, dst: &mut string| CSeqConvert::convert(src, coding, range.get_from(), range.get_length(), dst, CSeqUtil::e_Iupacna);
    match deref(bioseq.inst.seq_data.as_ref())? {
        CSeq_data::e_Iupacna(data) => {
            sequence = data.0.clone();
            if range.not_empty() && !range.is_whole() {
                let from = range.get_from() as usize;
                if from > sequence.len() {
                    let msg = format!("basic_string::substr: __pos (which is {from}) > this->size() (which is {})", sequence.len());
                    return Err(CException::new(file!(), line!(), "out_of_range", 0, msg.into_bytes()));
                }
                let to = (from + range.get_length() as usize).min(sequence.len());
                sequence = sequence[from..to].to_vec();
            }
        }
        CSeq_data::e_Ncbi2na(data) => {
            convert(&data.0, CSeqUtil::e_Ncbi2na, &mut sequence)?;
        }
        CSeq_data::e_Ncbi4na(data) => {
            convert(&data.0, CSeqUtil::e_Ncbi4na, &mut sequence)?;
        }
        CSeq_data::e_Ncbi8na(data) => {
            convert(&data.0, CSeqUtil::e_Ncbi8na, &mut sequence)?;
        }
        _ => NCBI_THROW!(CException, eInvalid, "Unexpected query sequence encoding"),
    }

    if reverse_complement {
        let tmp = std::mem::take(&mut sequence);
        CSeqManip::reverse_complement(&tmp, CSeqUtil::e_Iupacna, 0, tmp.len() as TSeqPos, &mut sequence)?;
    }
    Ok(sequence)
}

/// Get FASTQ quality string, if the bioseq has qualities
fn s_get_quality_string(bioseq: &CBioseq) -> Result<Option<string>, CException> {
    // First check UserObject in SeqDescr. These are ASCII encoded quality scores copied from a FASTQ file.
    for it in bioseq.descr.iter().flat_map(|d| d.0.iter()) {
        if let CSeqdesc::e_User(user) = it
            && matches!(&user.type_, CObject_id::e_Str(s) if s == b"Mapping")
            && let Some(field) = user.get_field_ref(b"quality", b".")?
            && let CUser_field_C_Data::e_Str(quality) = &field.data
        {
            return Ok(Some(quality.clone()));
        }
    }

    // If not present, check Seq-annot. These are Phred quality values as integers (usually from SRA).
    for ann_it in bioseq.annot.iter().flatten() {
        let CSeq_annot_C_Data::e_Graph(graphs) = &ann_it.data else { continue };
        for it in graphs {
            if it.title.as_ref().is_some_and(|title| NStr::contains(title, b"Phred Quality"))
                && let CSeq_graph_C_Graph::e_Byte(graph) = &it.graph
            {
                // produce 33-base ASCII encoding
                return Ok(Some(graph.values.iter().map(|ch| (*ch).wrapping_add(33)).collect()));
            }
        }
    }
    Ok(None)
}

/// The id of the read that is reported as unaligned
fn s_get_unaligned_id(results: &CMagicBlastResults, first_seg: bool) -> Result<CSeq_id, CException> {
    let id = if !results.is_paired() || first_seg { results.get_query_id() } else { results.get_last_id()? };
    CSeq_id::from_string(&id.as_fasta_string(), CSeq_id::fParse_AnyRaw)
}

fn print_fasta_unaligned(ostr: &mut string, results: &CMagicBlastResults, queries: &TQueryMap, first_seg: bool) -> Result<(), CException> {
    let id = s_get_unaligned_id(results, first_seg)?;
    let bioseq = s_get_query_bioseq(queries, &id)?;

    // defline
    PUT!(ostr, b">", s_get_fasta_defline(bioseq)?, b"\n");

    // sequence
    PUT!(ostr, s_get_query_sequence(bioseq, &CRange::default(), false)?);
    Ok(())
}

fn print_unaligned(ostr: &mut string, fmt: EOutputFormat, results: &CMagicBlastResults, queries: &TQueryMap, first_seg: bool, trim_read_ids: bool, user_tag: &string) -> Result<(), CException> {
    match fmt {
        eTabular => print_tabular_unaligned(ostr, results, queries, first_seg, user_tag),
        eFasta => print_fasta_unaligned(ostr, results, queries, first_seg),
        _ => print_sam_unaligned(ostr, results, queries, first_seg, trim_read_ids, user_tag),
    }
}

/// Print tabular header
pub fn print_tabular_header(ostr: &CNcbiOstream, version: &string, cmd_line_args: &string, user_tag: bool) {
    let mut line = STR!("# MAGICBLAST ", version, "\n# ", cmd_line_args, "\n# Fields: ");
    let fields = [
        "query acc.",
        "reference acc.",
        "% identity",
        "not used",
        "not used",
        "not used",
        "query start",
        "query end",
        "reference start",
        "reference end",
        "not used",
        "not used",
        "score",
        "query strand",
        "reference strand",
        "query length",
        "BTOP",
        "num placements",
        "not used",
        "compartment",
        "left overhang",
        "right overhang",
        "mate reference",
        "mate ref. start",
        "composite score",
    ];
    PUT!(line, fields.join("\t"));
    if user_tag {
        PUT!(line, sep, "user tag");
    }
    PUT!(line, "\n");
    ostr.write(line);
    ostr.flush();
}

/// What the "Mapper Info" of an alignment has
#[derive(Default)]
struct SMapperInfo {
    btop: string,
    num_hits: i32,
    context: Option<i32>,
    md_tag: string,
}

fn s_get_mapper_info(align: &CSeq_align) -> SMapperInfo {
    let mut info = SMapperInfo::default();
    for it in align.find_ext(b"Mapper Info").iter().flat_map(|ext| &ext.data) {
        let CObject_id::e_Str(label) = &it.label else { continue };
        match (&label[..], &it.data) {
            (b"btop", CUser_field_C_Data::e_Str(str)) => info.btop = str.clone(),
            (b"num_hits", CUser_field_C_Data::e_Int(i)) => info.num_hits = *i,
            (b"context", CUser_field_C_Data::e_Int(i)) => info.context = Some(*i),
            (b"md_tag", CUser_field_C_Data::e_Str(str)) => info.md_tag = str.clone(),
            _ => {}
        }
    }
    info
}

/// The BTOP string of an alignment on the minus strand
fn s_reverse_btop(btop_string: &[u8]) -> string {
    let mut new_btop = string::new();
    let mut i = btop_string.len() as isize - 1;
    let at = |i: isize| btop_string[i as usize];
    let mut intron = false;
    while i >= 0 {
        let to = i;
        while i >= 0 && (at(i).is_ascii_digit() || at(i) == b')') {
            i -= 1;
        }

        new_btop.extend_from_slice(&btop_string[(i + 1) as usize..(to + 1) as usize]);

        if i >= 0 && at(i) == b'^' {
            intron = !intron;
        }

        if i > 0 {
            if at(i).is_ascii_alphabetic() || at(i) == b'-' {
                if intron {
                    // if intron, reverse complement splice signals
                    new_btop.push(s_complement(at(i)));
                    new_btop.push(s_complement(at(i - 1)));
                } else {
                    // otherwise, complement bases in place
                    new_btop.push(s_complement(at(i - 1)));
                    new_btop.push(s_complement(at(i)));
                }
                i -= 1;
            } else {
                new_btop.push(at(i));
            }
        }
        i -= 1;
    }
    new_btop
}

/// Prints an alignment. `mate` is the other one of a pair.
fn print_tabular_align(ostr: &mut string, align: &CSeq_align, queries: &TQueryMap, is_paired: bool, batch_number: i32, compartment: i32, user_tag: &string, mate: Option<&CSeq_align>) -> Result<(), CException> {
    // if paired alignment
    if let CSeq_align_C_Segs::e_Disc(disc) = &align.segs {
        debug_assert!(disc.len() == 2);
        let (first, second) = (deref(disc.first())?, deref(disc.get(1))?);

        print_tabular_align(ostr, first, queries, is_paired, batch_number, compartment, user_tag, Some(second))?;
        PUT!(ostr, "\n");
        return print_tabular_align(ostr, second, queries, is_paired, batch_number, compartment, user_tag, Some(first));
    }

    let bioseq = s_get_query_bioseq(queries, align.get_seq_id(0)?)?;
    PUT!(ostr, s_get_sequence_id(bioseq)?, sep);

    PUT!(ostr, s_get_bare_id(align.get_seq_id(1)?), sep);

    let score = align.get_named_score_int(b"score").unwrap_or_default();
    let perc_identity = align.get_named_score_real(b"pct_identity_gap").unwrap_or_default();

    PUT!(ostr, ostream_double(perc_identity), sep);

    PUT!(ostr, "0", sep); // length
    PUT!(ostr, "0", sep); // mismatch
    PUT!(ostr, "0", sep); // gapopen

    let is_minus = align.get_seq_strand(0)? == eNa_strand_minus;
    let mut query_len = 0i32;
    match &align.segs {
        CSeq_align_C_Segs::e_Denseg(_) => {
            let range = align.get_seq_range(0)?;
            PUT!(ostr, s(range.get_from() + 1), sep, s(range.get_to() + 1), sep);
            let range = align.get_seq_range(1)?;
            if is_minus {
                PUT!(ostr, s(range.get_to() + 1), sep, s(range.get_from() + 1), sep);
            } else {
                PUT!(ostr, s(range.get_from() + 1), sep, s(range.get_to() + 1), sep);
            }
        }
        CSeq_align_C_Segs::e_Spliced(spliced) => {
            let range = align.get_seq_range(0)?;
            debug_assert!(spliced.product_length.is_some());
            if let Some(length) = spliced.product_length {
                query_len = length as i32;
            }
            if is_minus {
                PUT!(ostr, s((query_len as u32).wrapping_sub(range.get_to())), sep, s((query_len as u32).wrapping_sub(range.get_from())), sep);

                let range = align.get_seq_range(1)?;
                PUT!(ostr, s(range.get_to() + 1), sep, s(range.get_from() + 1), sep);
            } else {
                PUT!(ostr, s(range.get_from() + 1), sep, s(range.get_to() + 1), sep);
                let range = align.get_seq_range(1)?;
                PUT!(ostr, s(range.get_from() + 1), sep, s(range.get_to() + 1), sep);
            }
        }
        _ => {}
    }

    PUT!(ostr, "0", sep); // e-value
    PUT!(ostr, "99", sep); // bit score

    PUT!(ostr, s(score), sep);

    // query is always a plus strand
    PUT!(ostr, "plus", sep, if align.get_seq_strand(0)? == eNa_strand_plus { "plus" } else { "minus" });

    let info = s_get_mapper_info(align);
    let mut btop_string = info.btop;

    // for alignments on the minus strand
    if is_minus {
        // reverse btop string
        btop_string = s_reverse_btop(&btop_string);
    }

    let mut fragment_score = score;
    if let Some(mate) = mate {
        fragment_score += mate.get_named_score_int(b"score").unwrap_or(0);
    }

    // report unaligned part of the query: 3' end and reverese complemented 5' end
    let mut left_overhang = b"-".to_vec();
    let mut right_overhang = b"-".to_vec();
    if query_len <= 0 {
        query_len = bioseq.inst.length.unwrap_or_default() as i32;
    }

    let range = align.get_seq_range(0)?;
    let mut from = range.get_from() as i32;
    let mut to = range.get_to_open() as i32;
    if is_minus {
        from = query_len.wrapping_sub(range.get_to_open() as i32);
        to = query_len.wrapping_sub(range.get_from() as i32);
    }

    // reverse complemented 5' end
    if from > 0 {
        let r = CRange::new((from - 30).max(0) as TSeqPos, (from - 1) as TSeqPos);
        left_overhang = s_get_query_sequence(bioseq, &r, true)?;
    }

    // 3' end
    if to < query_len {
        let r = CRange::new(to as TSeqPos, (to + 30 - 1).min(query_len - 1) as TSeqPos);
        right_overhang = s_get_query_sequence(bioseq, &r, false)?;
    }

    PUT!(ostr, sep, s(query_len), sep, btop_string, sep, s(info.num_hits), sep, /*splice*/ "-", sep, s(batch_number), ":", s(compartment), sep, left_overhang, sep, right_overhang);

    match mate {
        Some(mate) if is_paired => {
            if align.get_seq_id(1)?.r#match(mate.get_seq_id(1)?) {
                PUT!(ostr, sep, "-");
            } else {
                PUT!(ostr, sep, mate.get_seq_id(1)?.as_fasta_string());
            }

            let mate_is_minus = mate.get_seq_strand(0)? == eNa_strand_minus;
            let mut pair_start = mate.get_seq_start(1)? as i32 + 1;
            //FIXME: for tests
            if mate_is_minus {
                pair_start = mate.get_seq_stop(1)? as i32 + 1;
            }
            let (align_start, mate_start) = (align.get_seq_start(1)?, mate.get_seq_start(1)?);
            if (align_start < mate_start && is_minus) || (mate_start < align_start && mate_is_minus) {
                pair_start = -pair_start;
            }
            PUT!(ostr, sep, s(pair_start));
        }
        _ => PUT!(ostr, sep, "-", sep, "-"),
    }

    PUT!(ostr, sep, s(fragment_score));

    if !user_tag.is_empty() {
        PUT!(ostr, sep, user_tag);
    }
    Ok(())
}

fn print_tabular_unaligned(ostr: &mut string, results: &CMagicBlastResults, queries: &TQueryMap, first_seg: bool, user_tag: &string) -> Result<(), CException> {
    let id = s_get_unaligned_id(results, first_seg)?;
    let bioseq = s_get_query_bioseq(queries, &id)?;

    // query
    PUT!(ostr, s_get_sequence_id(bioseq)?, sep);

    // subject
    PUT!(ostr, "-", sep);

    // percent identity
    PUT!(ostr, "0", sep);

    PUT!(ostr, "0", sep); // length
    PUT!(ostr, "0", sep); // mismatch
    PUT!(ostr, "0", sep); // gapopen

    // query start and stop
    PUT!(ostr, "0", sep, "0", sep);

    // subject start and stop
    PUT!(ostr, "0", sep, "0", sep);

    PUT!(ostr, "0", sep); // e-value
    PUT!(ostr, "99", sep); // bit score

    PUT!(ostr, "0", sep);

    // query and subject strand
    PUT!(ostr, "-", sep, "-", sep);

    // query length
    let query_len = bioseq.inst.length.unwrap_or_default() as i32;
    PUT!(ostr, s(query_len), sep);

    // btop string
    PUT!(ostr, "-", sep);

    // number of placements
    PUT!(ostr, "0", sep);

    // splice
    PUT!(ostr, "-", sep);

    // compartment
    // if a read did not pass filtering
    let info = if first_seg { results.get_first_info() } else { results.get_last_info() };
    PUT!(ostr, if info & fFiltered != 0 { "F" } else { "-" }, sep);

    // left overhang
    PUT!(ostr, "-", sep);

    // right overhang
    PUT!(ostr, "-", sep);

    // mate reference
    PUT!(ostr, "-", sep);

    // mate start position
    PUT!(ostr, "-", sep);

    // composite score
    PUT!(ostr, "0");

    if !user_tag.is_empty() {
        PUT!(ostr, sep, user_tag);
    }
    Ok(())
}

/// Reports the reads of a result that are unaligned. `None` for the stream: it is the one of the alignments.
fn s_print_unaligned_reads(unaligned_ostr: &mut string, unaligned_fmt: EOutputFormat, results: &CMagicBlastResults, queries: &TQueryMap, trim_read_id: bool, no_discordant: bool, user_tag: &string) -> Result<(), CException> {
    let is_concordant = results.is_concordant();
    if results.get_first_info() & fUnaligned != 0 || (no_discordant && !is_concordant) {
        print_unaligned(unaligned_ostr, unaligned_fmt, results, queries, true, trim_read_id, user_tag)?;
        PUT!(unaligned_ostr, "\n");
    }

    if results.is_paired() && (results.get_last_info() & fUnaligned != 0 || (no_discordant && !is_concordant)) {
        print_unaligned(unaligned_ostr, unaligned_fmt, results, queries, false, trim_read_id, user_tag)?;
        PUT!(unaligned_ostr, "\n");
    }
    Ok(())
}

/// The stream of the alignments, and the one for the reads that are unaligned if it is another
pub struct SReportStreams {
    pub ostr: string,
    pub unaligned_ostr: Option<string>,
}

impl SReportStreams {
    fn unaligned(&mut self) -> &mut string {
        self.unaligned_ostr.as_mut().unwrap_or(&mut self.ostr)
    }
}

/// Print results in tabular format
pub fn print_tabular(
    streams: &mut SReportStreams,
    unaligned_fmt: EOutputFormat,
    results: &CMagicBlastResultSet,
    query_batch: &CBioseq_set,
    is_paired: bool,
    batch_number: i32,
    trim_read_id: bool,
    do_print_unaligned: bool,
    no_discordant: bool,
    user_tag: &string,
) -> Result<(), CException> {
    let queries = s_create_query_map(query_batch)?;

    let mut compartment = 0;
    for it in &results.m_Results {
        if !no_discordant || it.is_concordant() {
            for align in it.get_seq_align().iter() {
                print_tabular_align(&mut streams.ostr, align, &queries, is_paired, batch_number, compartment, user_tag, None)?;
                compartment += 1;
                PUT!(streams.ostr, "\n");
            }
        }
        if do_print_unaligned {
            s_print_unaligned_reads(streams.unaligned(), unaligned_fmt, it, &queries, trim_read_id, no_discordant, user_tag)?;
        }
    }
    Ok(())
}

/// Print SAM header
pub fn print_sam_header(ostr: &CNcbiOstream, db_adapter: &CLocalDbAdapter, cmd_line_args: &string) -> Result<(), CException> {
    let seq_src = db_adapter.make_seq_src()?;
    let seqinfo_src = db_adapter.make_seq_info_src()?;
    debug_assert!(!seq_src.is_null());

    let seqdb = if db_adapter.is_blast_db() { Some(deref(db_adapter.get_search_database())?.get_seq_db()?) } else { None };

    ostr.write("@HD\tVN:1.0\tGO:query\n");

    unsafe { blast_seq_src_reset_chunk_iterator(seq_src) };
    let it = unsafe { blast_seq_src_iterator_new() };
    loop {
        let oid = unsafe { blast_seq_src_iterator_next(seq_src, it) };
        if oid == BLAST_SEQSRC_EOF {
            break;
        }
        let (seqid, length) = get_sequence_length_and_id_ranked(&*seqinfo_src, oid, CSeq_id::blast_score)?;

        let mut line = STR!("@SQ\tSN:", s_get_bare_id(deref(seqid.as_ref())?), "\tLN:", length.to_string());

        let mut taxids = Vec::new();
        if let Some(seqdb) = &seqdb {
            seqdb.get_tax_ids(oid, &mut taxids, false)?;
        }

        if !taxids.is_empty() && taxids[0] != 0 {
            let taxids: Vec<String> = taxids.iter().map(|t| t.to_string()).collect();
            PUT!(line, "\tSP:", taxids.join(","));
        }
        PUT!(line, "\n");
        ostr.write(line);
    }
    unsafe { blast_seq_src_iterator_free(it) };

    ostr.write(STR!("@PG\tID:magicblast\tPN:magicblast\tCL:", cmd_line_args, "\n"));
    ostr.flush();
    Ok(())
}

fn s_get_splice_site_orientation(exon: &CSpliced_exon, next_exon: &CSpliced_exon) -> Result<ENa_strand, CException> {
    let genomic_strand = |exon: &CSpliced_exon| exon.genomic_strand.unwrap_or(eNa_strand_unknown);

    // orientation is unknown if exons align on different strands or a exon's genomic strand is unknown
    if genomic_strand(exon) != genomic_strand(next_exon) || genomic_strand(exon) == eNa_strand_unknown {
        return Ok(eNa_strand_unknown);
    }

    // orientation is unknown if splice signal is not set
    let (Some(donor), Some(acceptor)) = (&exon.donor_after_exon, &next_exon.acceptor_before_exon) else {
        return Ok(eNa_strand_unknown);
    };

    // get splice signal
    let (donor, acceptor) = (&donor.bases, &acceptor.bases);

    // if the signal is recognised then the splice orientation is the same as genomic strand
    if is_consensus_splice(donor, acceptor) || is_known_non_consensus_splice(donor, acceptor) {
        return Ok(genomic_strand(exon));
    }

    // otherwise try to recognise reverse complemented splice signals
    let (mut rc_donor, mut rc_acceptor) = (string::new(), string::new());
    CSeqManip::reverse_complement(donor, CSeqUtil::e_Iupacna, 0, donor.len() as TSeqPos, &mut rc_donor)?;
    CSeqManip::reverse_complement(acceptor, CSeqUtil::e_Iupacna, 0, acceptor.len() as TSeqPos, &mut rc_acceptor)?;

    // if reverse complemented signals are recognised then splice orientation is opposite to genomic strand
    if is_consensus_splice(&rc_acceptor, &rc_donor) || is_known_non_consensus_splice(&rc_acceptor, &rc_donor) {
        return Ok(match genomic_strand(exon) {
            eNa_strand_plus => eNa_strand_minus,
            eNa_strand_minus => eNa_strand_plus,
            _ => eNa_strand_unknown,
        });
    }
    // if neither signals are recognised then splice orientation is unknown
    Ok(eNa_strand_unknown)
}

const SAM_FLAG_MULTI_SEGMENTS: i32 = 0x1;
const SAM_FLAG_SEGS_ALIGNED: i32 = 0x2;
const SAM_FLAG_SEG_UNMAPPED: i32 = 0x4;
const SAM_FLAG_NEXT_SEG_UNMAPPED: i32 = 0x8;
const SAM_FLAG_SEQ_REVCOMP: i32 = 0x10;
const SAM_FLAG_NEXT_REVCOMP: i32 = 0x20;
const SAM_FLAG_FIRST_SEGMENT: i32 = 0x40;
const SAM_FLAG_LAST_SEGMENT: i32 = 0x80;
const SAM_FLAG_SECONDARY: i32 = 0x100;

/// Id of the read, for paired reads without the end that tells which of the two it is
fn s_get_read_id(bioseq: &CBioseq, trim_read_ids: bool) -> Result<string, CException> {
    let mut read_id = s_get_sequence_id(bioseq)?;
    if trim_read_ids && [b".1", b".2", b"/1", b"/2"].iter().any(|e| read_id.ends_with(*e)) {
        read_id.truncate(read_id.len() - 2);
    }
    Ok(read_id)
}

/// The arguments of `PrintSAM` that are the same for all alignments
struct SSamArgs<'a> {
    queries: &'a TQueryMap<'a>,
    query_info: *const BlastQueryInfo,
    is_spliced: bool,
    trim_read_ids: bool,
    strand_specific: E_StrandSpecificity,
    print_md_tag: bool,
    user_tag: &'a string,
}

/// Adds to a CIGAR string, in which one operation is not finished
#[derive(Default)]
struct SCigar {
    cigar: string,
    num: i32,
    op: u8,
}

impl SCigar {
    fn put(&mut self, num: i32, op: u8) {
        PUT!(self.cigar, s(num), [op]);
    }

    fn add(&mut self, num: TSeqPos, op: u8) {
        if self.op != 0 && self.op != op {
            self.put(self.num, self.op);
            self.num = 0;
        }
        self.num += num as i32;
        self.op = op;
    }

    fn finish(&mut self) {
        if self.num > 0 {
            self.put(self.num, self.op);
        }
        (self.num, self.op) = (0, 0);
    }
}

fn print_sam_align(ostr: &mut string, align: &CSeq_align, a: &SSamArgs, first_secondary: &mut bool, last_secondary: &mut bool, other: bool, mate: Option<&CSeq_align>) -> Result<(), CException> {
    let mut query_len = 0i32;
    let mut sam_flags = 0;
    let kMaxInsertSize = if a.is_spliced { MAGICBLAST_MAX_INSERT_SIZE_SPLICED } else { MAGICBLAST_MAX_INSERT_SIZE_NONSPLICED };

    // if paired alignment
    if let CSeq_align_C_Segs::e_Disc(disc) = &align.segs {
        debug_assert!(disc.len() == 2);
        let (first, second) = (deref(disc.first())?, deref(disc.get(1))?);

        print_sam_align(ostr, first, a, first_secondary, last_secondary, false, Some(second))?;
        PUT!(ostr, "\n");
        return print_sam_align(ostr, second, a, first_secondary, last_secondary, true, Some(first));
    }

    // get align data saved in the user object
    let info = s_get_mapper_info(align);
    let num_hits = info.num_hits;

    let mut orientation: Vec<ENa_strand> = Vec::new();
    if let CSeq_align_C_Segs::e_Spliced(spliced) = &align.segs {
        query_len = deref(spliced.product_length.as_ref()).copied()? as i32;
    }

    // observed template length
    let mut template_length = 0i32;
    let range = align.get_seq_range(1)?;
    let same_subject = |mate: &CSeq_align| -> Result<bool, CException> { Ok(align.get_seq_id(1)?.r#match(mate.get_seq_id(1)?)) };
    if let Some(mate) = mate
        && same_subject(mate)?
    {
        let mate_range = mate.get_seq_range(1)?;
        template_length = if align.get_seq_strand(0)? == eNa_strand_plus && align.get_seq_strand(1)? == eNa_strand_plus {
            (mate_range.get_to() as i32).wrapping_sub(range.get_from() as i32).wrapping_add(1)
        } else {
            (range.get_to() as i32).wrapping_sub(mate_range.get_from() as i32).wrapping_add(1).wrapping_neg()
        };
    }

    // FIXME: if subject is on a minus strand we need to reverse complement both
    if align.get_seq_strand(0)? == eNa_strand_minus {
        sam_flags |= SAM_FLAG_SEQ_REVCOMP;
    }

    let segment_flags = match info.context {
        Some(context) if context >= 0 => unsafe { (*(*a.query_info).contexts.add(context as usize)).segment_flags },
        _ => 0,
    };
    if segment_flags != 0 {
        sam_flags |= SAM_FLAG_MULTI_SEGMENTS;

        if segment_flags & fFirstSegmentFlag as i32 != 0 {
            sam_flags |= SAM_FLAG_FIRST_SEGMENT;
        }

        if segment_flags & fLastSegmentFlag as i32 != 0 {
            sam_flags |= SAM_FLAG_LAST_SEGMENT;
        }

        if segment_flags & fPartialFlag as i32 != 0 || mate.is_none() {
            sam_flags |= SAM_FLAG_NEXT_SEG_UNMAPPED;
        }

        if let Some(mate) = mate {
            // FIXME: it is assumed that subject is always in plus strand (BLAST way)
            let a_strand = align.get_seq_strand(0)?;
            let m_strand = mate.get_seq_strand(0)?;
            let plus_minus = a_strand == eNa_strand_plus && m_strand == eNa_strand_minus;
            let minus_plus = a_strand == eNa_strand_minus && m_strand == eNa_strand_plus;
            let a_start = align.get_seq_start(1)?;
            let m_start = mate.get_seq_start(1)?;

            // For strand specific output we reset SAM_FLAG_SEGS_ALIGNED for paired alignments with the wrong
            // configuration
            if a.strand_specific != eNonSpecific {
                // In this statement <bool1> != <bool2> is equivalent to EXCLUSIVE-OR.
                // If <bool2> is false, conditional returns <bool1>.
                // If <bool2> is true, conditional returns <bool1> inverted.
                // So if "other" is true, actions based on "plus_minus" and "minus_plus" are reversed.
                if ((a.strand_specific == eFwdRev && plus_minus != other) || (a.strand_specific == eRevFwd && minus_plus != other)) && template_length < kMaxInsertSize {
                    sam_flags |= SAM_FLAG_SEGS_ALIGNED;
                }
            } else if ((a_start <= m_start && plus_minus) || (m_start <= a_start && minus_plus)) && template_length.wrapping_abs() < kMaxInsertSize {
                sam_flags |= SAM_FLAG_SEGS_ALIGNED;
            }

            if m_strand == eNa_strand_minus {
                sam_flags |= SAM_FLAG_NEXT_REVCOMP;
            }
        }
    }

    // set secondary alignment bit
    let secondary = if sam_flags & SAM_FLAG_FIRST_SEGMENT != 0 { first_secondary } else { last_secondary };
    if *secondary {
        sam_flags |= SAM_FLAG_SECONDARY;
    } else {
        *secondary = true;
    }

    // read id
    let bioseq = s_get_query_bioseq(a.queries, align.get_seq_id(0)?)?;
    PUT!(ostr, s_get_read_id(bioseq, a.trim_read_ids)?, sep);

    // flag
    PUT!(ostr, s(sam_flags), sep);

    // reference sequence id
    PUT!(ostr, s_get_bare_id(align.get_seq_id(1)?), sep);

    // mapping position
    PUT!(ostr, s(range.get_from().wrapping_add(1)), sep);

    // mapping quality
    // 255 means MAPQ value unavailable
    let mut mapq = 255;
    // for single alignements, report 60 (like HISAT2)
    if num_hits == 1 {
        mapq = 60;
    } else if num_hits > 1 {
        // MAPQ value for more than one alignment (like TopHat2 and STAR)
        mapq = ((-10.0 * (1.0 - 1.0 / num_hits as f64).log10()) + 0.5) as i32;
    }
    PUT!(ostr, s(mapq), sep);

    // CIGAR string
    let mut c = SCigar::default();
    let mut edit_distance = 0i32;
    match &align.segs {
        CSeq_align_C_Segs::e_Denseg(denseg) => {
            let qrange = align.get_seq_range(0)?;
            let is_plus = align.get_seq_strand(0)? == eNa_strand_plus;
            let clip_from = |c: &mut SCigar| {
                if qrange.get_from() > 0 {
                    c.put(qrange.get_from() as i32, b'S');
                }
            };
            let clip_to = |c: &mut SCigar| {
                if (qrange.get_to_open() as i32) < query_len {
                    c.put(query_len - qrange.get_to_open() as i32, b'S');
                }
            };
            if is_plus { clip_from(&mut c) } else { clip_to(&mut c) }
            for (starts, &len) in denseg.starts.chunks(2).zip(&denseg.lens) {
                let op = if starts[0] >= 0 && starts[1] >= 0 {
                    b'M'
                } else if starts[0] < 0 {
                    if len < 10 { b'D' } else { b'N' }
                } else {
                    b'I'
                };
                c.put(len as i32, op);
            }
            if is_plus { clip_to(&mut c) } else { clip_from(&mut c) }
        }
        CSeq_align_C_Segs::e_Spliced(spliced) => {
            let qrange = align.get_seq_range(0)?;

            if qrange.get_from() > 0 {
                c.put(qrange.get_from() as i32, b'S');
            }

            for (i, exon) in spliced.exons.iter().enumerate() {
                for it in exon.parts.iter().flatten() {
                    match *it {
                        CSpliced_exon_chunk::e_Match(num) => c.add(num, b'M'),
                        CSpliced_exon_chunk::e_Mismatch(num) => {
                            edit_distance += num as i32;
                            c.add(num, b'M');
                        }
                        CSpliced_exon_chunk::e_Product_ins(num) => {
                            edit_distance += num as i32;
                            c.add(num, b'I');
                        }
                        CSpliced_exon_chunk::e_Genomic_ins(num) => {
                            edit_distance += num as i32;
                            c.add(num, b'D');
                        }
                        _ => NCBI_THROW!(CException, eInvalid, "Unsupported CSpliced_exon_chunk::TPart value"),
                    }
                }
                c.finish();

                if let Some(next_exon) = spliced.exons.get(i + 1) {
                    let (next, this) = (next_exon.get_row_seq_range(0)?, exon.get_row_seq_range(0)?);
                    let query_gap = (next.get_from() as i32).wrapping_sub(this.get_to() as i32).wrapping_sub(1);
                    if query_gap > 0 {
                        c.put(query_gap, b'I');
                    }
                    edit_distance = edit_distance.wrapping_add(query_gap);

                    let intron = (next_exon.genomic_start as i32).wrapping_sub(exon.genomic_end as i32).wrapping_sub(1);
                    if intron > 0 {
                        c.put(intron, b'N');
                    }

                    // get intron orientation
                    orientation.push(s_get_splice_site_orientation(exon, next_exon)?);
                }
            }

            if (qrange.get_to_open() as i32) < query_len {
                c.put(query_len - qrange.get_to_open() as i32, b'S');
            }
        }
        _ => NCBI_THROW!(CSeqalignException, eUnsupported, "The SAM formatter does does not support this alignment structure"),
    }

    PUT!(ostr, c.cigar, sep);

    // reference name of the mate
    match mate {
        Some(mate) if same_subject(mate)? => PUT!(ostr, "="),
        Some(mate) => PUT!(ostr, s_get_bare_id(mate.get_seq_id(1)?)),
        None => PUT!(ostr, "*"),
    }
    PUT!(ostr, sep);

    // position of the mate
    match mate {
        Some(mate) => PUT!(ostr, s(mate.get_seq_start(1)?.min(mate.get_seq_stop(1)?).wrapping_add(1))),
        None => PUT!(ostr, "0"),
    }
    PUT!(ostr, sep);

    // observed template length
    PUT!(ostr, s(template_length));
    PUT!(ostr, sep);

    // read sequence
    let sequence = s_get_query_sequence(bioseq, &CRange::default(), sam_flags & SAM_FLAG_SEQ_REVCOMP != 0)?;
    PUT!(ostr, if !sequence.is_empty() { &sequence[..] } else { b"*" }, sep);

    // quality string
    PUT!(ostr, s_get_quality_string(bioseq)?.unwrap_or_else(|| b"*".to_vec()));

    // optional fields
    // number of hits reported for the query
    PUT!(ostr, sep, "NH:i:", s(num_hits));

    // score
    PUT!(ostr, sep, "AS:i:", s(align.get_named_score_int(b"score").unwrap_or(0)));

    // edit distance
    PUT!(ostr, sep, "NM:i:", s(edit_distance));

    // splice site orientation
    // The final splice orientation is positive or negative, if all introns in the alignment have the same orientation, or
    // unknown if orientation changes.
    if !orientation.is_empty() {
        let ori = if orientation.iter().any(|o| *o != orientation[0]) {
            "?"
        } else {
            match orientation[0] {
                eNa_strand_plus => "+",
                eNa_strand_minus => "-",
                _ => "?",
            }
        };
        PUT!(ostr, sep, "XS:A:", ori);
    }

    // MD tag in Seq-align has long subject gaps (deletions) encoded as !<gap length>!. 'x' is printed as each deletec base,
    // because we do not have access to subject sequence.
    if a.print_md_tag && !info.md_tag.is_empty() {
        let mut tokens = Vec::new();
        NStr::split(&info.md_tag, b"!", &mut tokens, 0)?;

        PUT!(ostr, sep, "MD:Z:");
        for i in (0..tokens.len()).step_by(2) {
            PUT!(ostr, tokens[i]);
            if i < tokens.len() - 1 {
                let num = NStr::string_to_int(&tokens[i + 1], 0, 10)?;
                debug_assert!(num > 0);
                PUT!(ostr, "^", vec![b'x'; num.max(0) as usize]);
            }
        }
    }

    if !a.user_tag.is_empty() {
        PUT!(ostr, sep, "XU:Z:", a.user_tag);
    }
    Ok(())
}

fn print_sam_unaligned(ostr: &mut string, results: &CMagicBlastResults, queries: &TQueryMap, first_seg: bool, trim_read_ids: bool, user_tag: &string) -> Result<(), CException> {
    let id = s_get_unaligned_id(results, first_seg)?;

    // read id
    let bioseq = s_get_query_bioseq(queries, &id)?;
    PUT!(ostr, s_get_read_id(bioseq, trim_read_ids)?, sep);

    // SAM flags
    let mut flags = SAM_FLAG_SEG_UNMAPPED;
    if results.is_paired() {
        flags |= SAM_FLAG_MULTI_SEGMENTS;
        if (first_seg && !results.last_aligned()) || (!first_seg && !results.first_aligned()) {
            flags |= SAM_FLAG_NEXT_SEG_UNMAPPED;
        }

        if first_seg {
            flags |= SAM_FLAG_FIRST_SEGMENT;
        } else {
            flags |= SAM_FLAG_LAST_SEGMENT;
        }
    }
    PUT!(ostr, s(flags), sep);

    // reference sequence id
    PUT!(ostr, "*", sep);

    // mapping position
    PUT!(ostr, "0", sep);

    // mapping quality
    PUT!(ostr, "0", sep);

    // CIGAR
    PUT!(ostr, "*", sep);

    // mate reference sequence id
    PUT!(ostr, "*", sep);

    // mate postition
    PUT!(ostr, "0", sep);

    // template length
    PUT!(ostr, "0", sep);

    // sequence
    let sequence = s_get_query_sequence(bioseq, &CRange::default(), false)?;
    PUT!(ostr, if sequence.is_empty() { b"*" } else { &sequence[..] }, sep);

    // quality string
    PUT!(ostr, s_get_quality_string(bioseq)?.unwrap_or_else(|| b"*".to_vec()));

    // read did not pass filtering
    let info = if first_seg { results.get_first_info() } else { results.get_last_info() };
    if info & fFiltered != 0 {
        PUT!(ostr, sep, "YF:Z:F");
    }

    if !user_tag.is_empty() {
        PUT!(ostr, sep, "XU:Z:", user_tag);
    }
    Ok(())
}

/// Print results in SAM format
pub fn print_sam(
    streams: &mut SReportStreams,
    unaligned_fmt: EOutputFormat,
    results: &mut CMagicBlastResultSet,
    query_batch: &CBioseq_set,
    query_info: *const BlastQueryInfo,
    is_spliced: bool,
    trim_read_id: bool,
    do_print_unaligned: bool,
    no_discordant: bool,
    strand_specific: E_StrandSpecificity,
    print_md_tag: bool,
    user_tag: &string,
) -> Result<(), CException> {
    let bioseqs = s_create_query_map(query_batch)?;
    let args = SSamArgs { queries: &bioseqs, query_info, is_spliced, trim_read_ids: trim_read_id, strand_specific, print_md_tag, user_tag };

    for it in &mut results.m_Results {
        let mut first_secondary = false;
        let mut last_secondary = false;

        if strand_specific == eFwdRev {
            it.sort_alignments(EOrdering::eFwRevFirst)?;
        } else if strand_specific == eRevFwd {
            it.sort_alignments(EOrdering::eRevFwFirst)?;
        }

        // Is the pair aligned concordantly? (Unpaired are treated as concordant.)
        if !no_discordant || it.is_concordant() {
            for align in it.get_seq_align().iter() {
                print_sam_align(&mut streams.ostr, align, &args, &mut first_secondary, &mut last_secondary, false, None)?;
                PUT!(streams.ostr, "\n");
            }
        }

        if do_print_unaligned {
            s_print_unaligned_reads(streams.unaligned(), unaligned_fmt, it, &bioseqs, trim_read_id, no_discordant, user_tag)?;
        }
    }
    Ok(())
}

/// Print results in ASN.1 format
pub fn print_asn1(ostr: &mut string, query_batch: &CBioseq_set, aligns: &mut CSeq_align_set) -> Result<(), CException> {
    let queries = s_create_query_map(query_batch)?;

    for it in aligns.iter_mut() {
        let CSeq_align_C_Segs::e_Spliced(_) = &it.segs else { continue };

        let bioseq = s_get_query_bioseq(&queries, it.get_seq_id(0)?)?;
        if let Some(title) = s_get_title(bioseq) {
            let seqid = CSeq_id::from_type_and_content(CSeq_id_E_Choice::e_Local, &s_first_token(title)?)?;
            let CSeq_align_C_Segs::e_Spliced(spliced) = &mut Arc::make_mut(it).segs else { unreachable!() };
            spliced.product_id = Some(seqid);
        }
    }

    let mut os = CObjectOStreamAsn::new(eFNP_Default);
    os.write(aligns)?;
    ostr.extend_from_slice(&os.into_bytes());
    Ok(())
}
