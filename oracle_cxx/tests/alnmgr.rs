//! Pairwise alignments merged as for `-outfmt 1` to `4`, and rows of alignments.
use blast_oracle_cxx::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::alnmgr::alnmix::*;
use ncbi_toolkit::objtools::alnmgr::alnvec::*;
use ncbi_toolkit::objtools::alnmgr::*;
use ncbi_toolkit::serial::CSerialObject;
use ncbi_toolkit::serial::objistrasnb::eFNP_Allow;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use std::borrow::Cow;
use std::ffi::CString;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

static MERGED: AtomicUsize = AtomicUsize::new(0);
static UNDEFINED: AtomicUsize = AtomicUsize::new(0);
static THROWN: AtomicUsize = AtomicUsize::new(0);

fn asn<T: CSerialObject>(x: &T) -> Vec<u8> {
    let mut os = CObjectOStreamAsn::new(eFNP_Allow);
    os.write(x).unwrap();
    os.into_bytes()
}

fn error(out: &mut String, e: CException) {
    *out += &format!("throw {} {}\n", e.class, String::from_utf8_lossy(e.get_msg()));
}

macro_rules! put {
    ($out:ident, $($x:expr),*) => {{ $(*$out += &format!("{} ", $x as i64);)* }};
}

const DIRS: [ESearchDirection; 5] = [eNone, eBackwards, eForward, eLeft, eRight];

fn run(out: &mut String, spec: &str, bss: &CBioseq_set, alns: &[CDense_seg]) -> Result<(), CException> {
    let mut lines = spec.lines().map(|l| l.split(' ').map(|x| x.parse().unwrap()).collect::<Vec<i64>>());
    let head = lines.next().unwrap();
    let scope = CScope::new();
    scope.add_top_level_seq_entry(&Arc::new(CSeq_entry::e_Set(bss.clone())), CObjectManager::kPriority_Default).unwrap();
    let mut mix = CAlnMix::new(&scope);
    let ds = if head[0] != 0 {
        for ds in alns {
            if let Err(e) = mix.add(ds, head[2] as i32) {
                error(out, e);
            }
        }
        mix.merge(head[1] as i32)?;
        mix.get_denseg()?
    } else {
        &alns[0]
    };
    *out += std::str::from_utf8(&asn(ds)).unwrap();
    ds.get_widths().iter().for_each(|w| put!(out, *w));
    *out += "\n";
    let mut v = CAlnVec::new(Cow::Borrowed(ds), &scope);
    if head[4] != 0 {
        v.set_gap_char(head[4] as u8);
    }
    if head[5] != 0 {
        v.set_end_char(head[5] as u8);
    }
    if head[6] != 0 {
        v.set_gen_code(head[6] as i32, -1);
    }
    v.set_aa_coding(CSeq_data_E_Choice::e_Ncbieaa);
    if head[3] >= -1 {
        v.set_anchor(head[3] as i32)?;
    }
    put!(out, v.get_num_rows(), v.get_num_segs(), v.get_aln_stop());
    *out += "\n";
    for x in lines.skip(alns.len()) {
        if let Err(e) = op(out, &v, &x) {
            error(out, e);
        }
        *out += "\n";
    }
    Ok(())
}

fn op(out: &mut String, v: &CAlnVec, x: &[i64]) -> Result<(), CException> {
    let rows = v.get_num_rows();
    let (row, b, c, d) = ((x[1] % rows as i64) as i32, x[2] as u32, x[3], x[4]);
    let (dir, rev) = (DIRS[(c % 5) as usize], d % 2 != 0);
    let aln_pos = b % (v.get_aln_stop() + 3);
    match x[0] {
        0 => {
            put!(out, v.get_seq_range(row)?.get_from(), v.get_seq_range(row)?.get_to(), v.get_seq_aln_range(row)?.get_from(), v.get_seq_aln_range(row)?.get_to());
            put!(out, v.strand_sign(row), v.get_width(row), v.get_seq_aln_start(row)?, v.get_seq_aln_stop(row)?);
        }
        1 => put!(out, v.get_seq_pos_from_aln_pos(row, aln_pos, dir, rev)?),
        2 => {
            let (start, stop) = (v.get_seq_start(row)?, v.get_seq_stop(row)?);
            put!(out, v.get_aln_pos_from_seq_pos(row, start + b % (stop - start + 5).max(1) - if start > 1 { 2 } else { 0 }, dir, rev)?);
        }
        3 => {
            let (start, stop) = (v.get_seq_start(row)?, v.get_seq_stop(row)?);
            put!(out, v.get_seq_pos_from_seq_pos((d % rows as i64) as i32, row, start + b % (stop - start + 1).max(1), dir, rev)?);
        }
        4 => {
            let from = aln_pos as i32 - 2;
            for k in v.get_aln_chunks(row, &TSignedRange::new(from, from + c as i32), d as i32)?.iter() {
                put!(out, k.get_type(), k.get_range().get_from(), k.get_range().get_to(), k.get_aln_range().get_from(), k.get_aln_range().get_to(), k.is_gap());
                *out += "/ ";
            }
        }
        5 => {
            let mut s = vec![];
            v.get_aln_seq_string(&mut s, row, &TSignedRange::new(aln_pos as i32, aln_pos as i32 + c as i32))?;
            *out += std::str::from_utf8(&s).unwrap();
        }
        6 => {
            let mut s = vec![];
            let mut l: [TSeqPosList; 5] = Default::default();
            if rev {
                let [a, b_, c, d, e] = &mut l;
                let inserts = SInserts { insert_aln_starts: a, insert_starts: b_, insert_lens: c };
                v.get_whole_aln_seq_string_ex(row, &mut s, Some(inserts), Some(SScreenCoords { scrn_width: b % 90, scrn_lefts: d, scrn_rights: e }))?;
            } else {
                v.get_whole_aln_seq_string(row, &mut s)?;
            }
            *out += &(String::from_utf8(s).unwrap() + "\n");
            for x in &l {
                x.iter().for_each(|x| put!(out, *x));
                *out += "\n";
            }
        }
        7 => {
            let mut s = vec![];
            v.get_seq_string(&mut s, row, v.get_seq_start(row)?, v.get_seq_stop(row)?)?;
            *out += std::str::from_utf8(&s).unwrap();
        }
        8 => put!(out, v.get_seg(aln_pos)),
        _ => {
            let seg = (b as i32) % v.get_num_segs();
            put!(out, v.get_seg_type(row, seg, 0), v.get_start(row, seg, 0), v.get_stop(row, seg, 0), v.get_len(seg, 0));
            put!(out, v.get_seq_len(row, seg, 0), v.get_aln_start(seg), v.get_aln_stop_of_seg(seg));
            put!(out, v.get_range(row, seg, 0).get_from(), v.get_range(row, seg, 0).get_to());
        }
    }
    Ok(())
}

const SEQ_LEN: usize = 420;
const NAMES: [&[u8]; 5] = [b"lcl|query", b"gb|AAC12345.1|", b"lcl|s2", b"ref|NM_000001.2|", b"gnl|DB|x1"];

fn id(name: usize) -> CSeq_id {
    CSeq_id::from_string(NAMES[name], CSeq_id::fParse_AnyRaw).unwrap()
}

/// Two rows; `widths` are the bases of each for a position of the alignment, `unit` divides all lengths.
fn dense_seg(r: &mut Rng, names: [usize; 2], widths: [usize; 2], unit: usize, strands: [ENa_strand; 2], frame: usize) -> CDense_seg {
    // positions in alignment order, from 0 on
    let mut at = [0usize; 2];
    let mut segs: Vec<([Option<usize>; 2], usize)> = vec![];
    let n = 1 + r.below(7);
    for i in 0..n {
        let len = (1 + if r.below(3) == 0 { r.below(3) } else { r.below(16) }) * unit;
        // Never two inserts in a row on the same sequence: BLAST makes one of them, and NCBI's merger then
        // uses segments that it has freed (x_MinimizeGaps).
        let after_match = segs.last().is_none_or(|s| s.0.iter().all(|x| x.is_some()));
        let present = if i == 0 || i == n - 1 || !after_match || r.below(2) == 0 { [true, true] } else { *r.pick(&[[true, false], [false, true]]) };
        let mut starts = [None; 2];
        for row in 0..2 {
            if r.below(12) == 0 {
                at[row] += r.below(5) * widths[row] * unit; // unaligned
            }
            if present[row] {
                starts[row] = Some(at[row]);
                at[row] += len * widths[row];
            }
        }
        segs.push((starts, len));
    }
    let offset = [0, 1].map(|row| {
        let free = SEQ_LEN.saturating_sub(at[row]);
        let most = if r.below(2) == 0 { free.min(12) } else { free };
        let o = r.below(most + 1);
        // a translated query is in the same frame in all alignments
        if row == 0 && widths[0] * unit == 3 { (o - o % 3 + frame).min(SEQ_LEN - at[0] - 3 + frame) } else { o }
    });
    let mut ds = CDense_seg { dim: Some(2), numseg: n as i32, ids: names.map(id).to_vec(), ..Default::default() };
    let mut all_strands = vec![];
    for (starts, len) in segs {
        for row in 0..2 {
            ds.starts.push(starts[row].map_or(-1, |s| {
                (offset[row] + if strands[row] == eNa_strand_minus { at[row] - s - len * widths[row] } else { s }) as i32
            }));
            all_strands.push(strands[row]);
        }
        ds.lens.push(len as u32);
    }
    ds.strands = Some(all_strands);
    ds
}

#[test]
fn alignments() {
    in_parallel(|mut r| {
        let mut trace = std::env::var("TRACE").ok().map(|d| std::fs::File::create(format!("{d}/case.txt")).unwrap());
        for _ in 0..std::env::var("CASES").map_or(4000, |x| x.parse().unwrap()) {
            // query and subject proteins? bases per position; whether the widths are told
            let (prot, widths, told) = *r.pick(&[([true, true], [1, 1], false), ([false, false], [1, 1], false), ([false, false], [3, 3], true), ([true, false], [1, 3], true), ([false, true], [3, 1], true), ([false, false], [1, 1], true)]);
            // told without widths: they are to be added
            let extend = told && widths == [1, 1];
            let bss = CBioseq_set {
                seq_set: (0..5)
                    .map(|i| {
                        let prot = prot[(i > 0) as usize];
                        let mut b = CBioseq::default();
                        b.id.push(id(i));
                        b.inst.mol = if prot { CSeq_inst::eMol_aa } else { CSeq_inst::eMol_dna };
                        b.inst.repr = CSeq_inst::eRepr_raw;
                        b.inst.length = Some(SEQ_LEN as u32);
                        b.inst.seq_data = Some(if prot {
                            CSeq_data::e_Iupacaa(CIUPACaa(r.string(b"ACDEFGHIKLMNPQRSTVWXY", SEQ_LEN)))
                        } else {
                            CSeq_data::e_Iupacna(CIUPACna(r.string(b"ACGTACGTACGTACGTN", SEQ_LEN)))
                        });
                        CSeq_entry::e_Seq(b)
                    })
                    .collect(),
                ..Default::default()
            };
            let merge = r.below(3) > 0;
            let any_strand = |r: &mut Rng, row: usize| if !prot[row] && r.below(2) == 0 { eNa_strand_minus } else { eNa_strand_plus };
            let query_strand = any_strand(&mut r, 0);
            let frame = r.below(3);
            let k = if merge { 1 + r.below(7) } else { 1 };
            let alns: Vec<CDense_seg> = (0..k)
                .map(|_| {
                    // the query as its own subject, if it can be
                    // Not when translated: both NCBI's merger and ours can then go on for ever, after an alignment
                    // was refused for its strands.
                    let subject = if prot[0] == prot[1] && !told && r.below(8) == 0 { 0 } else { 1 + r.below(4) };
                    let strands = [query_strand, any_strand(&mut r, 1)];
                    let mut ds = dense_seg(&mut r, [0, subject], widths, if extend { 3 } else { 1 }, strands, frame);
                    if widths != [1, 1] {
                        ds.widths = Some(widths.map(|w| w as i32).to_vec());
                    }
                    ds
                })
                .collect();
            let merge_flags = fMinGap | fQuerySeqMergeOnly | fFillUnalignedRegions;
            let merge_flags = if r.below(4) == 0 { fQuerySeqMergeOnly | *r.pick(&[0, fMinGap, fFillUnalignedRegions, fMinGap | fRemoveLeadTrailGaps, fNegativeStrand]) } else { merge_flags };
            let add_flags = if told && (prot == [false, false] || widths[0] == 3 && query_strand == eNa_strand_minus) { fForceTranslation } else { fPreserveRows };
            // Another anchor than the query, which BLAST never has, can make NCBI read before its table of starts.
            let anchor = *r.pick(if merge { &[-2, 0, 0, 0, 0] } else { &[-2, 0, 0, 1, 1] });
            let mut spec = format!("{} {merge_flags} {add_flags} {anchor} {} {} {}", merge as i32, r.pick(&[0, 45]), r.pick(&[0, 45, 46]), r.pick(&[0, 1, 2, 11]));
            for ds in &alns {
                spec += &match ds.get_widths() {
                    [a, b] => format!("\n{a} {b}"),
                    _ => "\n0 0".to_string(),
                };
            }
            let ops = r.below(14);
            for _ in 0..ops {
                let op = r.below(10);
                let d = if op == 4 { r.below(0x800) & r.next() as usize } else { r.below(20) };
                spec += &format!("\n{op} {} {} {} {d}", r.below(8), r.below(1000), r.below(if op == 4 || op == 5 { 90 } else { 5 }));
            }
            let set = CSeq_align_set(
                alns.iter()
                    .map(|ds| CSeq_align { type_: CSeq_align::eType_partial, dim: Some(2), segs: CSeq_align_C_Segs::e_Denseg(ds.clone()), ..Default::default() })
                    .map(Arc::new)
                    .collect(),
            );
            let (set_asn, aln_asn) = (asn(&bss), asn(&set));
            let c_spec = CString::new(spec.clone()).unwrap();
            if let Some(f) = &mut trace {
                // one file kept open: opening it for each case is what takes the time
                use std::io::{Seek, Write};
                f.set_len(0).unwrap();
                f.rewind().unwrap();
                f.write_all(format!("{spec}\n{}", String::from_utf8_lossy(&aln_asn)).as_bytes()).unwrap();
            }
            // only NCBI's side, to see what it does with a case
            if std::env::var("ONLY_NCBI").is_ok() {
                text(|n| unsafe { cxx_alnmgr(c_spec.as_ptr(), set_asn.as_ptr(), set_asn.len(), aln_asn.as_ptr(), aln_asn.len(), n) });
                continue;
            }
            let mut got = String::new();
            if let Err(e) = run(&mut got, &spec, &bss, &alns) {
                error(&mut got, e);
                THROWN.fetch_add(1, Relaxed);
            } else if merge {
                MERGED.fetch_add(1, Relaxed);
            }
            // Here NCBI writes before its tables.
            if got.contains("Row without a number") {
                UNDEFINED.fetch_add(1, Relaxed);
                continue;
            }
            let want = text(|n| unsafe { cxx_alnmgr(c_spec.as_ptr(), set_asn.as_ptr(), set_asn.len(), aln_asn.as_ptr(), aln_asn.len(), n) });
            if got.as_bytes() != want {
                let want = String::from_utf8_lossy(&want).into_owned();
                let (g, w) = got.split('\n').zip(want.split('\n')).find(|(a, b)| a != b).unwrap_or(("(shorter)", "(or longer)"));
                panic!("FIRST rust: {g}\nFIRST ncbi: {w}\n{spec}\nRUST {got}\nNCBI {want}\n{}", String::from_utf8_lossy(&aln_asn));
            }
        }
    });
    println!("merged {}, undefined {}, thrown {}", MERGED.load(Relaxed), UNDEFINED.load(Relaxed), THROWN.load(Relaxed));
}
