//! Sequences read from FASTA, and PSSMs from multiple alignments.
use blast_oracle_cxx::*;
use blast_rs::algo::blast::api::blast_aux::{CPSIBlastOptions, CPSIDiagnosticsRequest};
use blast_rs::algo::blast::api::msa_pssm_input::CPsiBlastInputClustalW;
use blast_rs::algo::blast::api::pssm_engine::CPssmEngine;
use blast_rs::algo::blast::api::pssm_input::IPssmInputData;
use blast_rs::algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource;
use blast_rs::algo::blast::blastinput::blast_input::{CBlastInput, CBlastInputSourceConfig};
use blast_rs::algo::blast::blastinput::blast_scope_src::SDataLoaderConfig;
use blast_rs::algo::blast::core::blast_options::psi_blast_options_new;
use blast_rs::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use blast_rs::algo::blast::core::blast_psi_priv::*;
use blast_rs::algo::blast::core::blast_psi::{PSIMsa, psi_diagnostics_request_new_ex};
use ncbi_toolkit::corelib::ncbidiag::{CDiagHandler, SDiagMessage, eDiag_Warning, set_diag_handler, set_diag_post_level};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::readers::aln_reader::CAlnReader;
use ncbi_toolkit::serial::CSerialObject;
use ncbi_toolkit::serial::objistrasnb::eFNP_Allow;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use ncbi_toolkit::util::range::TSeqRange;
use std::cell::RefCell;
use std::ffi::CString;
use std::ptr::null_mut;
use std::sync::{Arc, Once};

thread_local!(static MESSAGES: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) });

struct CCollect;
impl CDiagHandler for CCollect {
    fn post(&self, m: &SDiagMessage) {
        MESSAGES.with_borrow_mut(|s| {
            s.extend_from_slice(format!("message {} ", m.m_Severity as i32).as_bytes());
            s.extend_from_slice(&m.m_Text);
            s.push(b'\n');
        });
    }
}

fn collect() {
    static ONCE: Once = Once::new();
    ONCE.call_once(|| {
        set_diag_handler(Arc::new(CCollect));
        set_diag_post_level(eDiag_Warning);
    });
    MESSAGES.take();
}

fn asn<T: CSerialObject>(out: &mut Vec<u8>, x: &T) {
    let mut os = CObjectOStreamAsn::new(eFNP_Allow);
    match os.write(x) {
        Ok(()) => out.extend_from_slice(&os.into_bytes()),
        Err(e) => error(out, &e),
    }
}

fn error(out: &mut Vec<u8>, e: &CException) {
    if e.is_std() {
        out.extend_from_slice(b"throw std ");
        out.extend_from_slice(e.get_msg());
    } else {
        out.extend_from_slice(format!("throw {} {} ", e.class, e.get_err_code_string()).as_bytes());
        out.extend_from_slice(e.get_msg());
    }
    out.push(b'\n');
}

fn fasta(out: &mut Vec<u8>, spec: &str, data: &[u8]) -> Result<(), CException> {
    let v: Vec<i64> = spec.split_whitespace().map(|x| x.parse().unwrap()).collect();
    let mut config = CBlastInputSourceConfig::new(&SDataLoaderConfig::new(v[0] != 0, SDataLoaderConfig::eUseNoDataLoaders));
    config.set_strand(v[1] as ENa_strand);
    config.set_lowercase_mask(v[2] != 0);
    config.set_believe_deflines(v[3] != 0);
    let mut range = TSeqRange::default();
    if v[4] >= 0 {
        range.set_from(v[4] as u32);
    }
    if v[5] >= 0 {
        range.set_to(v[5] as u32);
    }
    config.set_range(range);
    config.set_retrieve_seq_data(v[6] != 0);
    config.set_local_id_counter_init_value(v[7] as i32);
    config.set_seq_len_threshold2_guess(v[8] as u32);
    config.set_skip_seq_check(v[9] != 0);
    config.set_convert_gaps_to_ns(v[10] != 0);
    if v[11] != 0 { config.set_subject_local_id_mode() } else { config.set_query_local_id_mode() }
    let scope = CScope::new();
    let source = if v[12] != 0 { CBlastFastaInputSource::from_string(data, &config)? } else { CBlastFastaInputSource::new(CNcbiIstream::from_string(data.to_vec()), &config) };
    let how = v[13];
    let mut input = CBlastInput::new(Box::new(source), if v[14] != 0 { v[14] as i32 } else { i32::MAX });
    let print = |out: &mut Vec<u8>, loc: &CSeq_loc, s: &CScope| -> Result<(), CException> {
        asn(out, loc);
        match s.get_bioseq_handle(loc.get_id().unwrap())? {
            Some(bh) => asn(out, bh.get_complete_bioseq()?),
            None => out.extend_from_slice(b"no bioseq\n"),
        }
        Ok(())
    };
    loop {
        out.extend_from_slice(b"batch\n");
        if how & 1 != 0 {
            let v = if how & 2 != 0 { input.get_next_seq_loc_batch(&scope)? } else { input.get_all_seq_locs(&scope)? };
            for i in &v {
                print(out, &i.seqloc, &i.scope)?;
                out.extend_from_slice(format!("{}\n", i.genetic_code_id()).as_bytes());
                match i.mask() {
                    Some(m) => asn(out, &*m),
                    None => out.extend_from_slice(b"no mask\n"),
                }
            }
        } else {
            let v = if how & 2 != 0 { input.get_next_seq_batch(&scope)? } else { input.get_all_seqs(&scope)? };
            for q in v.iter() {
                print(out, q.get_query_seq_loc(), q.get_scope())?;
                out.extend_from_slice(format!("{}\n", q.get_genetic_code_id()).as_bytes());
                for m in q.get_masked_regions().iter() {
                    asn(out, m.get_interval());
                    out.extend_from_slice(format!("{}\n", m.get_frame()).as_bytes());
                }
            }
        }
        out.extend_from_slice(format!("{} {}\n", input.get_num_seqs_processed(), input.get_total_length_processed()).as_bytes());
        if how & 2 == 0 || input.end() {
            return Ok(());
        }
    }
}

/// True if the core reads before the start of `posDistinctDistrib` in `s_effectiveObservations`; so does NCBI's
/// psiblast. This is for a position whose letter in the first sequence is in lower case (or `*`), if of the others only
/// one is left there after near-identical ones are purged. There is no result to compare then.
unsafe fn reads_outside(msa: *const PSIMsa, nsg: bool) -> bool {
    if (*(*msa).dimensions).query_length == 0 {
        return false; // CPssmEngine refuses it
    }
    let packed = _psi_packed_msa_new(msa);
    let mut found = false;
    if _psi_purge_biased_segments(packed) == 0 {
        let msa = _psi_msa_new(packed, BLASTAA_SIZE as u32);
        let len = (*(*msa).dimensions).query_length;
        if nsg {
            _psi_structure_group_customization(msa);
        }
        let valid = if nsg { _psi_validate_msa_structure_group(msa) } else { _psi_validate_msa(msa, 1) } == 0;
        if valid {
            let blocks = _psi_aligned_block_new(len);
            _psi_compute_alignment_blocks(msa, blocks);
            found = (0..len as usize).any(|p| {
                let extent = &*(*blocks).pos_extnt.add(p);
                let skipped = *(*blocks).size.add(p) == 0 || *(*msa).num_matching_seqs.add(p) <= 1;
                skipped && extent.left >= 0 && extent.right < len as i32
            });
            _psi_aligned_block_free(blocks);
        }
        _psi_msa_free(msa);
    }
    _psi_packed_msa_free(packed);
    found
}

/// True if NCBI's code reads or writes memory that isn't its own for these rows of an alignment:
/// - rows of unequal length are read after their end
/// - `x_ValidateQueryInMsa` takes another sequence for the query, that only starts like it, and `x_CopyQueryToMsa`
///   then writes after the end of the query's row
/// - for a query without any of the 20 amino acids there are no Karlin-Altschul parameters, and `_PSIUpdateLambdaK`
///   follows a null pointer. This is the same here.
fn rows_undefined(seqs: &[Vec<u8>], master: usize) -> bool {
    let residues = |s: &Vec<u8>| s.iter().filter(|&&c| c != b'-').map(|c| c.to_ascii_uppercase()).collect::<Vec<u8>>();
    let Some(query) = seqs.get(master).map(residues) else {
        return false;
    };
    seqs.iter().any(|s| s.len() != seqs[0].len())
        || seqs.iter().map(residues).find(|s| s.starts_with(&query)).is_some_and(|s| s.len() > query.len())
        || !query.is_empty() && !query.iter().any(|c| AA.contains(c))
}

/// False if there is no matrix to compare, only what the reader gave.
fn msa(out: &mut Vec<u8>, spec: &str, data: &[u8]) -> bool {
    let v: Vec<&str> = spec.split_whitespace().collect();
    let int = |i: usize| v[i].parse::<i32>().unwrap();
    let mut undefined = false;
    let mut read = || -> Result<(), CException> {
        let mut is = CNcbiIstream::from_string(data.to_vec());
        let mut reader = CAlnReader::new(&mut is);
        reader.set_clustal();
        reader.read()?;
        for s in reader.get_seqs() {
            out.extend_from_slice(s);
            out.push(b'\n');
        }
        undefined = rows_undefined(reader.get_seqs(), int(0) as usize);
        let entry = reader.get_seq_entry()?;
        asn(out, entry);
        Ok(())
    };
    if let Err(e) = read() {
        error(out, &e);
    }
    if undefined {
        return false;
    }
    let messages = MESSAGES.with_borrow(|m| m.clone());
    let run = || {
        let mut is = CNcbiIstream::from_string(data.to_vec());
        let (opts, diags) = unsafe {
            let mut p = null_mut();
            psi_blast_options_new(&mut p);
            (*p).nsg_compatibility_mode = int(1) as u8;
            (CPSIBlastOptions::new(p), CPSIDiagnosticsRequest::new(psi_diagnostics_request_new_ex(int(2) as u8)))
        };
        let matrix = CString::new(v[5]).unwrap();
        let mut input = unsafe { CPsiBlastInputClustalW::new(&mut is, &*opts.get(), Some(&matrix), Some(&*diags.get()), None, int(3), int(4), int(0) as u32)? };
        CPssmEngine::from_data(&mut input)?; // may be an error already
        input.process()?;
        if unsafe { reads_outside(input.get_data().unwrap(), int(1) != 0) } {
            return Ok(None);
        }
        CPssmEngine::from_data(&mut input)?.run().map(Some)
    };
    match run() {
        Ok(Some(pssm)) => asn(out, &pssm),
        Ok(None) => {
            MESSAGES.set(messages); // of the first reading only
            return false;
        }
        Err(e) => error(out, &e),
    }
    true
}

/// Compares the results; counts the kinds of difference if DIFFS is set, else stops at the first.
fn check(spec: &str, data: &[u8], what: &str, want: Vec<u8>, mut got: Vec<u8>) {
    got.extend_from_slice(&MESSAGES.take());
    if want == got {
        return;
    }
    let (w, g): (Vec<_>, Vec<_>) = (want.split(|c| *c == b'\n').collect(), got.split(|c| *c == b'\n').collect());
    let at = w.iter().zip(&g).take_while(|(a, b)| a == b).count();
    let show = |v: &[&[u8]], back: usize, n: usize| v[at.saturating_sub(back).min(v.len())..(at + n).min(v.len())].iter().map(|l| String::from_utf8_lossy(&l[..l.len().min(400)]).into_owned()).collect::<Vec<_>>().join("\n");
    let text = format!("{what} {spec}\n{:?}\n--- same: {}\n--- rust: {}\n--- ncbi: {}\n", String::from_utf8_lossy(data), show(&w, 4, 0), show(&g, 0, 4), show(&w, 0, 4));
    if std::env::var("DIFFS").is_ok() {
        eprintln!("DIFF {text}");
    } else {
        panic!("{text}");
    }
}

fn cases(default: usize) -> usize {
    std::env::var("CASES").map_or(default, |x| x.parse().unwrap())
}

const AA: &[u8] = b"ARNDCQEGHILKMFPSTWYV";
const NT: &[u8] = b"ACGT";
const IDS: &[&str] = &[
    "a", "b", "seq1", "seq2", "P01013", "P01013.1", "gi|129295", "sp|P01013|OVAX_CHICK", "gi|129295|sp|P01013|OVAX_CHICK", "lcl|x", "lcl|", "gnl|db|7", "gnl|db|x y", "ref|NP_000001.1|", "NM_000001", "1ABC_A", "pdb|1ABC|A",
    "123", "A", "id=5", "x,y", "x;y", "ACGTACGTACGTACGTACGTACGTACGTACGT", "MKVLAAGIVGLPLALAWWWWWWMKVLAAGIVGLPLALAWWWWWWMKVLAAGIVGLPLALAWWWWWW", "gi|x", "bogus|y|z", "|", "tr|", "a|b", "emb|CAA12345.1|", "AB_1:3-9", "seq:2-5", "seq:c5-2", "?100", "?unk100", "_", "-",
];

fn fasta_text(r: &mut Rng, prot: bool) -> Vec<u8> {
    let mut s = Vec::new();
    let eol: &[u8] = *r.pick(&[b"\n" as &[u8], b"\n", b"\n", b"\n", b"\r\n", b"\r"]);
    let mixed = r.below(12) == 0;
    let wild = r.below(3) == 0;
    let end = |r: &mut Rng, s: &mut Vec<u8>| s.extend_from_slice(if mixed { *r.pick(&[b"\n" as &[u8], b"\r\n", b"\r", b"\n\n", b"\n\r"]) } else { eol });
    if wild && r.below(4) == 0 {
        s.extend_from_slice(r.pick(&["; comment", "", "!x", " ", "junk here", "#c", "123"]).as_bytes());
        end(r, &mut s);
    }
    for i in 0..[1, 1, 2, 3, 5][r.below(5)] {
        if i > 0 || r.below(8) > 0 {
            s.push(b'>');
            if wild && r.below(10) == 0 {
                s.push(b' ');
            }
            match r.below(12) {
                0 => {}
                1 => s.extend_from_slice(format!("s{i}").as_bytes()),
                2 => s.extend_from_slice(format!("{} {}", r.pick(IDS), r.pick(IDS)).as_bytes()),
                3 => s.extend_from_slice(format!("{}\x01{}", r.pick(IDS), r.pick(IDS)).as_bytes()),
                4 => s.extend_from_slice(format!("{} >{} more", r.pick(IDS), r.pick(IDS)).as_bytes()),
                5 => s.extend_from_slice(format!("s{i} title [organism=Homo sapiens] [x] rest").as_bytes()),
                6 => s.extend_from_slice(format!("s{i}\ttab  title ").as_bytes()),
                _ => s.extend_from_slice(r.pick(IDS).as_bytes()),
            }
            end(r, &mut s);
        }
        for _ in 0..[0, 1, 1, 2, 4, 9][r.below(6)] {
            let n = [0, 1, 5, 24, 25, 26, 60, 80, 300][r.below(9)];
            let seq_like_prot = if r.below(12) == 0 { !prot } else { prot };
            let mut line = r.string(if seq_like_prot { AA } else { NT }, n);
            if r.below(3) == 0 {
                let set: &[u8] = if prot { b"XBZUOJ*-" } else { b"NRYKMSWBDHVU-" };
                for c in line.iter_mut() {
                    if r.below(8) == 0 {
                        *c = *r.pick(set);
                    }
                }
            }
            if r.below(3) == 0 && n > 0 {
                let (a, b) = (r.below(n), r.below(n + 1));
                line[a.min(b)..a.max(b)].make_ascii_lowercase();
            }
            if wild && r.below(3) == 0 && n > 0 {
                // no bytes over 127: with skip_check NCBI reads those from before its conversion table
                for _ in 0..1 + r.below(3) {
                    line[r.below(n)] = *r.pick(b" \t0123456789.!@#;,/\\~>\x01\x0b\x00=[]");
                }
            }
            if wild && r.below(12) == 0 {
                line = r.pick(&[">?100", ">?unk100", ">?0", ">?-5", ">? 10", ">?10 [gap-type=short arm]", "; a comment", "  ", "//", "1 acgt 4", ">?unk", "-", "---", "NNNNNNNNNN"]).as_bytes().to_vec();
            }
            s.extend_from_slice(&line);
            end(r, &mut s);
        }
    }
    if r.below(5) == 0 {
        s.pop();
    }
    s
}

#[test]
fn fasta_input() {
    in_parallel(|mut r| {
        for _ in 0..cases(20000) {
            let prot = r.below(2) == 0;
            let data = fasta_text(&mut r, prot);
            let (from, to) = if r.below(4) > 0 { (-1, -1) } else { (*r.pick(&[-1, 0, 1, 4, 30, 1000]), *r.pick(&[-1, 0, 3, 4, 40, 2000])) };
            let spec = format!(
                "{} {} {} {} {from} {to} {} {} {} {} {} {} {} {} {}",
                prot as i32,
                if prot { *r.pick(&[0, 0, 255]) } else { *r.pick(&[1, 2, 3, 255]) },
                r.below(2),
                r.below(2),
                r.below(2),
                r.pick(&[1, 1, 7]),
                r.pick(&[u32::MAX, 25, 25]),
                (r.below(6) == 0) as i32,
                (r.below(8) == 0) as i32,
                r.below(2),
                (r.below(4) == 0) as i32,
                r.below(4),
                r.pick(&[0, 1, 30, 100])
            );
            if std::env::var("PRINT").is_ok() {
                eprintln!("{spec}\n{}", String::from_utf8_lossy(&data));
            }
            collect();
            let mut got = Vec::new();
            if let Err(e) = fasta(&mut got, &spec, &data) {
                if e.class == "CObjReaderParseException" {
                    got.extend_from_slice(format!("throw {} {} ", e.class, e.get_err_code_string()).as_bytes());
                    got.extend_from_slice(e.get_msg());
                    got.extend_from_slice(format!(" {}\n", e.m_pos.unwrap_or(0)).as_bytes());
                } else {
                    error(&mut got, &e);
                }
            }
            let c_spec = CString::new(spec.clone()).unwrap();
            let want = text(|n| unsafe { cxx_fasta(c_spec.as_ptr(), data.as_ptr(), data.len(), n) });
            check(&spec, &data, "fasta", want, got);
        }
    });
}

/// Related sequences with gaps, all of the same length
fn alignment(r: &mut Rng) -> Vec<Vec<u8>> {
    let n = [1, 5, 12, 40, 70, 130][r.below(6)];
    let nt = r.below(15) == 0;
    let master = r.string(if nt { NT } else { AA }, n);
    (0..[1, 2, 2, 3, 5, 9][r.below(6)])
        .map(|_| {
            let mut s = master.clone();
            for c in s.iter_mut() {
                match r.below(12) {
                    0 | 1 => *c = *r.pick(if nt { NT } else { AA }),
                    2 if r.below(4) == 0 => *c = *r.pick(b"XBZUOJ*"),
                    _ => {}
                }
            }
            for _ in 0..r.below(4) {
                let (a, l) = (r.below(n), r.below(15));
                s[a..(a + l).min(n)].fill(b'-');
            }
            if r.below(6) == 0 {
                s.make_ascii_lowercase();
            }
            s
        })
        .collect()
}

/// A title with modifiers, `[name=value]`
fn modifiers(r: &mut Rng) -> String {
    use ncbi_toolkit::objects::*;
    use ncbi_toolkit::serial::CEnumeratedTypeValues;
    let mut s = String::new();
    for _ in 0..[1, 1, 2, 3, 6, 12][r.below(6)] {
        let names = [
            "top", "topology", "mol", "molecule", "moltype", "mol-type", "strand", "tech", "completeness", "completedness", "location", "origin", "focus", "taxname", "org", "organism", "common", "lineage", "div", "division", "gcode",
            "mgcode", "pgcode", "taxid", "dbxref", "db-xref", "sra", "bioproject", "biosample", "primary-accession", "primary", "secondary-accession", "secondary", "keyword", "keywords", "project", "projects", "comment", "pmid", "pubmed",
            "ft-map", "ft-url", "ft-mod", "ft-url-mod", "fwd-primer-name", "fwd-pcr-primer-names", "fwd-primer-seq", "rev-primer-name", "rev-primer-seq", "rev-pcr-primer-seqs", "protein", "prot", "prot-desc", "protein-desc", "ec-number",
            "activity", "function", "note", "notes", "host", "specific-host", "subspecies", "sub-clone", "lat-long", "geo-loc-name", "gene", "allele", "locus-tag", "gene-syn", "bogus", "", "x y",
        ];
        let mut name = match r.below(4) {
            0 => r.pick(COrgMod_Subtype_values::VALUES).0.to_string(),
            1 => r.pick(CSubSource_Subtype_values::VALUES).0.to_string(),
            _ => r.pick(&names).to_string(),
        };
        let value = match name.as_str() {
            "location" => r.pick(CBioSource_Genome_values::VALUES).0.to_string(),
            "origin" => r.pick(&["natural", "natural mutant", "mutant", "mut", "artificial", "synthetic", "other", "unknown"]).to_string(),
            "top" | "topology" => r.pick(&["linear", "Circular", "tandem", "other"]).to_string(),
            "strand" => r.pick(&["single", "DOUBLE", "mixed", "other"]).to_string(),
            "mol" | "molecule" => r.pick(&["dna", "RNA", "aa", "na", "other"]).to_string(),
            "moltype" | "mol-type" => r.pick(&["cRNA", "dna", "genomic DNA", "mRNA", "ncRNA", "non-coding RNA", "other-genetic", "precursor RNA", "rRNA", "transcribed RNA", "tmRNA", "tRNA", "transfer_RNA"]).to_string(),
            "tech" => r.pick(&["?", "barcode", "both", "composite-wgs-htgs", "concept-trans", "concept-trans-a", "derived", "est", "fli-cdna", "genetic map", "htc", "htgs 0", "htgs-1", "htgs 2", "htgs 3", "physical map", "seq-pept", "seq-pept-homol", "seq-pept-overlap", "standard", "sts", "survey", "targeted", "tsa", "wgs"]).to_string(),
            "completeness" | "completedness" => r.pick(&["complete", "has-left", "has right", "no ends", "no-left", "no-right", "partial"]).to_string(),
            "focus" | "germline" | "rearranged" | "transgenic" | "environmental-sample" | "metagenomic" => r.pick(&["true", "TRUE", "true", "x"]).to_string(),
            "gcode" | "mgcode" | "pgcode" | "taxid" | "pmid" | "pubmed" | "project" | "projects" => r.pick(&["1", "11", "9606", "0", "+5", "123;45, 6"]).to_string(),
            "dbxref" | "db-xref" => r.pick(&["a:b", "GI:12", "taxon:9606", "x", ":", "a:", ":b", "a:b:c"]).to_string(),
            _ if r.below(2) == 0 => r.pick(&["AB000001-AB000012", "AB000001-000003,XY12", "A1-A3 B7", "AB1-CD3", "A01-A3", "12", "ab", "NM_12345", "a;b , c", "A:B,(c:d:e)", "(ACGT,GGtt:acc),AA", "::a,b", "PRJNA1", "SRR1;SRR2"]).to_string(),
            _ => r.pick(&["x", "Homo sapiens", "a b", "", " ", "\"q\"", "[y]", "a=b", "true", "-1", "99999999999", "é"]).to_string(),
        };
        let value = if r.below(40) == 0 { r.pick(&["x", "", "--", "true", "1x"]).to_string() } else { value };
        match r.below(8) {
            0 => name = name.to_uppercase(),
            1 => name = name.replace('-', "_"),
            2 => name = name.replace('-', *r.pick(&[" ", "--", "-_ "])),
            _ => {}
        }
        s += *r.pick(&["", " ", " ", " title ", " [x] "]);
        s += &format!("[{name}{}{value}]", r.pick(&["=", "=", "=", " = "]));
        if r.below(8) == 0 {
            // again
            s += &format!(" [{name}={}]", if r.below(2) == 0 { value } else { "other".into() });
        }
    }
    s += *r.pick(&["", "", " end", " [", "]"]);
    format!(" {s}")
}

/// The definition lines of alignments: the `Seq-entry` that the reader makes
#[test]
fn msa_modifiers() {
    in_parallel(|mut r| {
        for _ in 0..cases(100000) {
            let row: &[u8] = *r.pick(&[b"MKVLAAGIVG", b"ACGTACGTAC", b"ACGUACGUAC", b"mkvl--givg"]);
            let mut data = Vec::new();
            for i in 0..1 + r.below(2) {
                data.extend_from_slice(format!(">{}{i}{}\n", r.pick(&["s", "P0101", "lcl|x"]), modifiers(&mut r)).as_bytes());
                data.extend_from_slice(row);
                data.push(b'\n');
            }
            collect();
            let mut got = Vec::new();
            let mut is = CNcbiIstream::from_string(data.clone());
            let mut read = || {
                let mut reader = CAlnReader::new(&mut is);
                reader.set_clustal();
                reader.read()?;
                for s in reader.get_seqs() {
                    got.extend_from_slice(s);
                    got.push(b'\n');
                }
                asn(&mut got, reader.get_seq_entry()?);
                Ok(())
            };
            if let Err(e) = read() {
                error(&mut got, &e);
            }
            let spec = c"0 0 0 11 1 BLOSUM62 reader_only";
            let want = text(|n| unsafe { cxx_msa(spec.as_ptr(), data.as_ptr(), data.len(), n) });
            check("", &data, "modifiers", want, got);
        }
    });
}

fn msa_text(r: &mut Rng) -> Vec<u8> {
    let rows = alignment(r);
    let width = [10, 50, 60, 1000][r.below(4)];
    let ids: Vec<String> = (0..rows.len())
        .map(|i| match r.below(25) {
            0 => r.pick(IDS).to_string(),
            1 => "S0".into(),
            _ => format!("{}{i}", r.pick(&["s", "seq", "gi|12", "P0101", "lcl|x"])),
        })
        .collect();
    let n = rows[0].len();
    let blocks: Vec<(usize, usize)> = (0..n).step_by(width).map(|a| (a, (a + width).min(n))).collect();
    let mut s = String::new();
    let t = |row: &[u8]| String::from_utf8(row.to_vec()).unwrap();
    match r.below(6) {
        0 | 1 => {
            // Clustal
            s += *r.pick(&["CLUSTAL W (1.83) multiple sequence alignment\n\n", "CLUSTAL W (1.83)\n\n\n", "clustalw\n", "", "CLUSTAL O(1.2.4) multiple sequence alignment\n\n\n"]);
            let counts = r.below(4) == 0;
            for (a, b) in blocks {
                for (id, row) in ids.iter().zip(&rows) {
                    s += &format!("{id}      {}{}\n", t(&row[a..b]), if counts { format!(" {b}") } else { String::new() });
                }
                s += *r.pick(&["            *  : .\n\n", "            *\n\n", "\n\n", "            *  : .\n\n", " **\n"]);
            }
        }
        2 => {
            // FASTA
            for (id, row) in ids.iter().zip(&rows) {
                s += &format!(">{id}{}\n", if r.below(8) == 0 { modifiers(r) } else { r.pick(&["", " some title", " title [Homo sapiens]", "\ttitle", " a [x] b"]).to_string() });
                for (a, b) in &blocks {
                    s += &format!("{}\n", t(&row[*a..*b]));
                }
                if r.below(3) == 0 {
                    s += "\n";
                }
            }
        }
        3 => {
            // PHYLIP
            s += &format!(" {} {}\n", rows.len(), n);
            for (k, (a, b)) in blocks.iter().enumerate() {
                for (id, row) in ids.iter().zip(&rows) {
                    s += &format!("{}{}\n", if k == 0 { format!("{id}  ") } else { String::new() }, t(&row[*a..*b]).as_bytes().chunks(10).map(|c| t(c)).collect::<Vec<_>>().join(" "));
                }
                s += "\n";
            }
        }
        4 => {
            // NEXUS
            let taxa = r.below(3) == 0;
            s += "#NEXUS\n";
            if r.below(3) == 0 {
                s += "[a comment; with [another]\n one]\n";
            }
            if taxa {
                s += &format!("BEGIN TAXA;\nDIMENSIONS NTAX={};\nTAXLABELS {};\nEND;\n", rows.len(), ids.join(" "));
                s += &format!("BEGIN CHARACTERS;\nDIMENSIONS NCHAR={n};\n");
            } else {
                s += &format!("begin data;\n dimensions ntax={} nchar={n};\n", rows.len());
            }
            s += r.pick(&["format datatype=protein gap=- missing=?;\n", "format datatype=protein interleave=yes gap=-;\n", "FORMAT\n DATATYPE = PROTEIN\n GAP = -\n MATCHCHAR = .\n;\n", ""]);
            s += "matrix\n";
            for (a, b) in blocks {
                for (id, row) in ids.iter().zip(&rows) {
                    s += &format!("{id} {}{}\n", t(&row[a..b]), r.pick(&["", "", "", "", " [c]"]));
                }
                s += "\n";
            }
            s += *r.pick(&[";\nend;\n", ";\nEND;", ";\nendblock;\n", "; end;\n", "\nend;\n"]);
        }
        _ => {
            // Sequin and Multalin
            if r.below(2) == 0 {
                s += "\n";
                for (a, b) in blocks {
                    s += &format!("{}\n", (1..=(b - a).div_ceil(10).min(5)).map(|i| format!("{:>10}", a + 10 * i)).collect::<String>());
                    for (k, (id, row)) in ids.iter().zip(&rows).enumerate() {
                        let mut l = row[a..b].to_vec();
                        if k > 0 && r.below(3) == 0 {
                            l.iter_mut().zip(&rows[0][a..b]).filter(|(x, y)| x == y).for_each(|(x, _)| *x = b'.');
                        }
                        s += &format!("{id}  {}\n", l.chunks(10).map(t).collect::<Vec<_>>().join(" "));
                    }
                    s += "\n";
                }
            } else {
                s += *r.pick(&["//\n\n", "\n"]);
                for (a, b) in blocks {
                    s += &format!("            {}      {}\n", a + 1, b);
                    for (id, row) in ids.iter().zip(&rows) {
                        s += &format!("{id}  {}\n", t(&row[a..b]).replace('-', "."));
                    }
                    s += *r.pick(&["Consensus  xx\n\n", "\n"]);
                }
            }
        }
    }
    let mut s = s.into_bytes();
    for _ in 0..if r.below(4) == 0 { 1 + r.below(3) } else { 0 } {
        // damage it
        let at = r.below(s.len());
        match r.below(4) {
            0 => {
                s.remove(at);
            }
            1 => s[at] = *r.pick(b" \n\t;[]>0.-*:aX?="),
            2 => s.insert(at, *r.pick(b" \n\t;[]>0.-*:aX?=")),
            _ => {
                let end = s[at..].iter().position(|c| *c == b'\n').map_or(s.len(), |i| at + i + 1);
                s.drain(at..end);
            }
        }
        if s.is_empty() {
            break;
        }
    }
    s
}

static SKIPPED: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

#[test]
fn msa_input() {
    in_parallel(|mut r| {
        let from: usize = std::env::var("FROM").map_or(0, |x| x.parse().unwrap()); // makes the cases before, but doesn't run them
        for case in 0..cases(20000) {
            let data = msa_text(&mut r);
            let (open, extend, matrix) = *r.pick(&[(11, 1, "BLOSUM62"), (0, 0, "BLOSUM62"), (9, 2, "BLOSUM62"), (9, 1, "PAM30"), (14, 2, "BLOSUM45"), (11, 1, "NOSUCH"), (3, 3, "BLOSUM62")]);
            let spec = format!("{} {} {} {open} {extend} {matrix}", r.pick(&[0, 0, 0, 1, 2, 9]), r.below(2), r.below(2));
            if case < from {
                continue;
            }
            if std::env::var("PRINT").is_ok() {
                eprintln!("{spec}\n{}", String::from_utf8_lossy(&data));
            }
            collect();
            let mut got = Vec::new();
            // ONLY=rust or ONLY=ncbi: to see with a guarded allocator which of them has a memory error
            let only = std::env::var("ONLY").unwrap_or_default();
            let defined = msa(&mut got, &spec, &data);
            if !defined {
                SKIPPED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            // Here NCBI's reader itself does so: a ';' alone, for which it takes the first of no tokens, a "begin" without
            // a name, and a Phylip file of no sequences.
            let bad_file = [&b"Empty command."[..], b"\"begin\" command without a block name.", b"Phylip sequence count from first line is 0."].iter().any(|m| got.windows(m.len()).any(|w| w == *m));
            if only == "rust" || bad_file {
                continue;
            }
            let c_spec = CString::new(format!("{spec}{}", if defined { "" } else { " reader_only" })).unwrap();
            let want = text(|n| unsafe { cxx_msa(c_spec.as_ptr(), data.as_ptr(), data.len(), n) });
            if only.is_empty() {
                check(&spec, &data, "msa", want, got);
            }
        }
    });
    eprintln!("without a matrix: {} of {}", SKIPPED.load(std::sync::atomic::Ordering::Relaxed), 8 * cases(20000));
}
