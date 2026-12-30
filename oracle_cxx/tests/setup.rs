//! Query and subject sequences of Bioseqs in the structures of the C core; locations.
use blast_oracle_cxx::*;
use blast_rs::algo::blast::api::bioseq_extract_data_priv::CBlastQuerySourceBioseqSet;
use blast_rs::algo::blast::api::blast_aux::find_genetic_code;
use blast_rs::algo::blast::api::blast_aux_priv::packed_seq_loc_to_masked_query_regions;
use blast_rs::algo::blast::api::blast_objmgr_tools::*;
use blast_rs::algo::blast::api::blast_setup::*;
use blast_rs::algo::blast::api::sseqloc::*;
use blast_rs::algo::blast::api::blast_types::TSearchMessages;
use blast_rs::algo::blast::core::blast_def::*;
use blast_rs::algo::blast::core::blast_encoding::EBlastEncoding;
use blast_rs::algo::blast::core::blast_program::*;
use blast_rs::algo::blast::core::blast_query_info::*;
use blast_rs::algo::blast::core::blast_util::*;
use blast_rs::algo::blast::core::gencode_singleton::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::serial::CSerialObject;
use ncbi_toolkit::serial::objistrasnb::eFNP_Allow;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use std::ffi::CString;
use std::ptr::null_mut;
use std::sync::{Arc, Once};

struct Part {
    strand: ENa_strand,
    loc: Arc<CSeq_loc>,
    mask: Option<Arc<CSeq_loc>>,
    regions: TMaskedQueryRegions,
}

/// Bioseqs with a part of each sequence, a strand and masks, as in the shim.
struct CSource(CBlastQuerySourceBioseqSet, Vec<Part>);

impl IBlastQuerySource for CSource {
    fn get_strand(&self, i: i32) -> Result<ENa_strand, CException> {
        Ok(self.1[i as usize].strand)
    }
    fn size(&self) -> TSeqPos {
        self.0.size()
    }
    fn get_mask(&self, i: i32) -> Result<Option<Arc<CSeq_loc>>, CException> {
        Ok(self.1[i as usize].mask.clone())
    }
    fn get_masked_regions(&self, i: i32) -> Result<TMaskedQueryRegions, CException> {
        Ok(self.1[i as usize].regions.clone())
    }
    fn get_seq_loc(&self, i: i32) -> Result<Arc<CSeq_loc>, CException> {
        Ok(self.1[i as usize].loc.clone())
    }
    fn get_seq_id(&self, i: i32) -> Result<Option<&CSeq_id>, CException> {
        self.0.get_seq_id(i)
    }
    fn get_genetic_code_id(&self, i: i32) -> Result<u32, CException> {
        self.0.get_genetic_code_id(i)
    }
    fn get_blast_sequence(&self, i: i32, e: EBlastEncoding, s: ENa_strand, t: ESentinelType, w: Option<&mut Vec<u8>>) -> Result<SBlastSequence, CException> {
        self.0.get_blast_sequence(i, e, s, t, w)
    }
    fn get_length(&self, i: i32) -> Result<TSeqPos, CException> {
        self.0.get_length(i)
    }
    fn get_title(&self, i: i32) -> Result<Vec<u8>, CException> {
        self.0.get_title(i)
    }
    fn get_segment_info(&self, i: i32) -> Result<i32, CException> {
        self.0.get_segment_info(i)
    }
}

fn hex(out: &mut String, name: &str, p: *const u8, n: usize) {
    *out += name;
    *out += " ";
    for b in unsafe { std::slice::from_raw_parts(p, n) } {
        *out += &format!("{b:02x}");
    }
    *out += "\n";
}

fn ints(out: &mut String, v: &[i64]) {
    v.iter().for_each(|x| *out += &format!("{x} "));
}

fn error(out: &mut String, e: CException) {
    *out += &format!("throw {} {}\n", e.class, String::from_utf8_lossy(e.get_msg()));
}

fn init() {
    static INIT: Once = Once::new();
    INIT.call_once(|| unsafe {
        gen_code_singleton_init();
        for i in 1..40 {
            if let Some(c) = find_genetic_code(i).unwrap() {
                gen_code_singleton_add(i as u32, c.as_ptr());
            }
        }
    });
}

fn setup(spec: &str, bss: &CBioseq_set) -> String {
    let mut out = String::new();
    init();
    if let Err(e) = unsafe { x_setup(&mut out, spec, bss) } {
        error(&mut out, e);
    }
    out
}

unsafe fn x_setup(out: &mut String, spec: &str, bss: &CBioseq_set) -> Result<(), CException> {
    let mut lines = spec.lines();
    let head: Vec<i64> = lines.next().unwrap().split(' ').map(|x| x.parse().unwrap()).collect();
    let (prog, strand) = (head[0] as EBlastProgramType, head[1] as ENa_strand);
    let id = CSeq_id::from_string(b"lcl|x", 0).unwrap_or_else(|_| CSeq_id::e_Local(CObject_id::e_Str(b"x".to_vec())));
    let mut parts = vec![];
    for l in lines {
        let v: Vec<i64> = l.split(' ').map(|x| x.parse().unwrap()).collect();
        let mut mask = CSeq_loc::e_not_set;
        let mut regions = TMaskedQueryRegions::default();
        for m in v[4..].chunks(3) {
            let (from, to) = (m[1] as u32, m[2] as u32);
            let iv = CSeq_interval::new(&id, from, to, eNa_strand_unknown);
            regions.push(CSeqLocInfo::new(iv.clone(), m[0] as i32)?);
            match v[3] {
                1 => mask = CSeq_loc::e_Int(iv),
                2 => match &mut mask {
                    CSeq_loc::e_Packed_int(p) => p.0.push(iv),
                    _ => mask = CSeq_loc::e_Packed_int(CPacked_seqint(vec![iv])),
                },
                3 => {
                    if !matches!(mask, CSeq_loc::e_Mix(_)) {
                        mask = CSeq_loc::e_Mix(CSeq_loc_mix::default());
                    }
                    let CSeq_loc::e_Mix(x) = &mut mask else { unreachable!() };
                    x.add_interval(&id, from, to, eNa_strand_unknown);
                }
                _ => {}
            }
        }
        parts.push(Part {
            strand: v[0] as ENa_strand,
            loc: Arc::new(CSeq_loc::from_interval(&id, v[1] as u32, v[2] as u32, eNa_strand_unknown)),
            mask: (v[3] != 0).then(|| Arc::new(mask)),
            regions,
        });
    }
    let base = CBlastQuerySourceBioseqSet::from_set(bss, head[2] != 0)?;
    let source: Box<dyn IBlastQuerySource> = if parts.is_empty() { Box::new(base) } else { Box::new(CSource(base, parts)) };
    for i in 0..source.size() as i32 {
        *out += &(String::from_utf8(source.get_title(i)?).unwrap() + "|");
        ints(out, &[source.get_segment_info(i)? as i64]);
        match source.get_genetic_code_id(i) {
            Ok(x) => ints(out, &[x as i64]),
            Err(e) => error(out, e),
        }
    }
    unsafe { x_core(out, &*source, prog, strand, head[3] != 0) }
}

/// The structures of the core for these queries or subjects.
unsafe fn x_core(out: &mut String, source: &dyn IBlastQuerySource, prog: EBlastProgramType, strand: ENa_strand, subjects: bool) -> Result<(), CException> {
    unsafe {
        if !subjects {
            let mut qinfo = null_mut();
            let mut blk: *mut BLAST_SequenceBlk = null_mut();
            let mut messages = TSearchMessages::default();
            setup_query_info_omf(source, prog, strand, &mut qinfo)?;
            let buflen = query_info_get_seq_buf_len(qinfo) as usize;
            if let Err(e) = setup_queries_omf(source, qinfo, &mut blk, prog, strand, &mut messages) {
                error(out, e);
            }
            let q = &*qinfo;
            ints(out, &[q.first_context as i64, q.last_context as i64, q.num_queries as i64, q.max_length as i64, q.min_length as i64]);
            *out += "\n";
            for i in 0..=q.last_context as usize {
                let c = &*q.contexts.add(i);
                ints(out, &[c.query_offset as i64, c.query_length as i64, c.query_index as i64, c.frame as i64, c.is_valid as i64, c.segment_flags as i64]);
                if !blk.is_null() && !(*blk).lcase_mask.is_null() {
                    let mut s = *(*(*blk).lcase_mask).seqloc_array.add(i);
                    while !s.is_null() {
                        ints(out, &[(*(*s).ssr).left as i64, (*(*s).ssr).right as i64]);
                        s = (*s).next;
                    }
                }
                *out += "\n";
            }
            if !blk.is_null() && !(*blk).sequence_start.is_null() {
                ints(out, &[(*blk).length as i64]);
                hex(out, "query", (*blk).sequence_start, buflen);
            }
            for it in messages.iter() {
                *out += &(String::from_utf8(it.get_query_id()).unwrap() + ": ");
                it.iter().for_each(|m| *out += &(String::from_utf8(m.get_message(true)).unwrap() + "\n"));
            }
            blast_query_info_free(qinfo);
            blast_sequence_blk_free(blk);
        } else {
            let (mut subj, mut longest) = (vec![], 0);
            let r = setup_subjects_omf(source, prog, &mut subj, &mut longest);
            if r.is_ok() {
                ints(out, &[longest as i64]);
                for b in subj.iter().map(|b| &**b) {
                    ints(out, &[b.length as i64, b.num_seq_ranges as i64, b.mask_type as i64]);
                    for i in 0..b.num_seq_ranges as usize {
                        let s = &*b.seq_ranges.add(i);
                        ints(out, &[s.left as i64, s.right as i64]);
                    }
                    let sentinels = prog != eBlastTypeTblastn && prog != eBlastTypePsiTblastn && prog != eBlastTypeTblastx;
                    if !b.sequence_start.is_null() {
                        hex(out, "subject", b.sequence_start, b.length as usize + if sentinels { 2 } else { 0 });
                    }
                    if !b.sequence.is_null() && blast_subject_is_nucleotide(prog) != 0 {
                        hex(out, "compressed", b.sequence, b.length as usize / 4 + 1);
                    }
                }
            }
            subj.into_iter().for_each(|b| { blast_sequence_blk_free(b); });
            r?;
        }
    }
    Ok(())
}

fn asn<T: CSerialObject>(x: &T) -> Vec<u8> {
    let mut os = CObjectOStreamAsn::new(eFNP_Allow);
    os.write(x).unwrap();
    os.into_bytes()
}

/// Without eBlastTypePhiBlastn, which no program offers: the original allocates too little memory for it.
const QUERY_PROGRAMS: [EBlastProgramType; 11] = [
    eBlastTypeBlastp, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeTblastn, eBlastTypeTblastx, eBlastTypePsiBlast, eBlastTypePsiTblastn, eBlastTypeRpsBlast,
    eBlastTypeRpsTblastn, eBlastTypePhiBlastp, eBlastTypeMapping,
];
const SUBJECT_PROGRAMS: [EBlastProgramType; 9] = [
    eBlastTypeBlastp, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeTblastn, eBlastTypeTblastx, eBlastTypePsiBlast, eBlastTypePsiTblastn, eBlastTypePhiBlastp,
    eBlastTypeMapping,
];

fn seq_data(r: &mut Rng, prot: bool, n: usize) -> CSeq_data {
    let odd = r.below(12) == 0;
    if prot {
        let aa = |r: &mut Rng| r.string(if odd { b"ACDEFGHIKLMNPQRSTVWYOOXU*" } else { b"ACDEFGHIKLMNPQRSTVWY" }, n);
        match r.below(4) {
            0 => CSeq_data::e_Iupacaa(CIUPACaa(aa(r))),
            1 => CSeq_data::e_Ncbieaa(CNCBIeaa(aa(r))),
            2 if odd => CSeq_data::e_Ncbi8aa(CNCBI8aa((0..n).map(|_| r.below(26) as u8).collect())),
            _ => {
                let top = if odd { 1 + r.below(60) } else { 28 };
                CSeq_data::e_Ncbistdaa(CNCBIstdaa((0..n).map(|_| r.below(top) as u8).collect()))
            }
        }
    } else {
        match r.below(3) {
            0 => CSeq_data::e_Iupacna(CIUPACna(r.string(if odd { b"ACGTNRYSWKMBDHV" } else { b"ACGT" }, n))),
            1 => CSeq_data::e_Ncbi2na(CNCBI2na((0..n.div_ceil(4)).map(|_| r.next() as u8).collect())),
            _ => CSeq_data::e_Ncbi4na(CNCBI4na((0..n.div_ceil(2)).map(|_| if odd { r.next() as u8 } else { *r.pick(b"\x11\x24\x48\x81\x42\x18") }).collect())),
        }
    }
}

fn bioseq(r: &mut Rng, prot: bool, n: usize) -> CBioseq {
    let mut b = CBioseq::default();
    for _ in 0..r.below(8).div_ceil(4) + (r.below(20) > 0) as usize {
        let s: &[u8] = r.pick(&[&b"lcl|query_1"[..], b"gb|AAC12345.1|", b"ref|NM_000001.2|", b"gi|129295", b"lcl|a_long_name_of_a_sequence_which_has_no_end", b"pdb|1ABC|A"]);
        b.id.push(CSeq_id::from_string(s, CSeq_id::fParse_AnyRaw).unwrap());
    }
    b.inst.repr = if r.below(60) == 0 { *r.pick(&[0, 1, 8]) } else { CSeq_inst::eRepr_raw };
    b.inst.mol = if r.below(60) == 0 { 255 } else if prot != (r.below(100) == 0) { CSeq_inst::eMol_aa } else { *r.pick(&[1, 2, 4]) };
    if r.below(40) > 0 {
        b.inst.length = Some(n as u32);
    }
    if r.below(40) > 0 {
        b.inst.seq_data = Some(seq_data(r, prot, n));
    }
    let mut d = vec![];
    for _ in 0..r.below(4) {
        d.push(match r.below(5) {
            0 | 1 => CSeqdesc::e_Title(r.pick(&["a protein", "ends with dots. ..", "a really long title of a query sequence", "", "."]).as_bytes().to_vec()),
            2 => CSeqdesc::e_Molinfo(CMolInfo::default()),
            3 => {
                let mut s = CBioSource::default();
                s.genome = Some(r.below(25) as i32);
                if r.below(5) > 0 {
                    let code = |x: &mut Rng| (x.below(2) == 0).then(|| *x.pick(&[1, 2, 4, 5, 11, 0]));
                    s.org.orgname = Some(COrgName { gcode: code(r), mgcode: code(r), pgcode: code(r), ..Default::default() });
                }
                CSeqdesc::e_Source(s)
            }
            _ => {
                let mut u = CUser_object::default();
                u.type_ = if r.below(4) > 0 { CObject_id::e_Str(b"Mapping".to_vec()) } else { CObject_id::e_Id(3) };
                for _ in 0..r.below(3) {
                    let mut f = CUser_field::default();
                    f.label = if r.below(3) > 0 { CObject_id::e_Str(b"has_pair".to_vec()) } else { CObject_id::e_Str(b"other".to_vec()) };
                    f.data = if r.below(4) > 0 { CUser_field_C_Data::e_Int(r.below(70) as i32) } else { CUser_field_C_Data::e_Bool(true) };
                    u.data.push(f);
                }
                CSeqdesc::e_User(u)
            }
        });
    }
    if !d.is_empty() {
        b.descr = Some(CSeq_descr(d));
    }
    b
}

/// Without a genetic code the original follows a null pointer.
fn add_genetic_code(b: &mut CBioseq) {
    if let Some(d) = &mut b.descr {
        let code = d.0.iter().find_map(|x| if let CSeqdesc::e_Source(s) = x { Some(s.get_gen_code(1)) } else { None });
        if !matches!(code, Some(1..)) {
            d.0.insert(0, CSeqdesc::e_Source(CBioSource::default()));
        }
    }
}

#[test]
fn sequences() {
    in_parallel(|mut r| {
        for _ in 0..std::env::var("CASES").map_or(20000, |x| x.parse().unwrap()) {
            let subjects = r.below(3) == 0;
            let prog = if subjects { *r.pick(&SUBJECT_PROGRAMS) } else { *r.pick(&QUERY_PROGRAMS) };
            let prot = unsafe { if subjects { blast_subject_is_protein(prog) } else { blast_query_is_protein(prog) } } != 0;
            let mut bss = CBioseq_set::default();
            let mut lengths = vec![];
            for _ in 0..1 + r.below(4) {
                let n = [r.below(8), r.below(60), r.below(300)][r.below(3)];
                lengths.push(n as u32);
                let mut b = bioseq(&mut r, prot, n);
                add_genetic_code(&mut b);
                let mut e = CSeq_entry::e_Seq(b);
                if r.below(6) == 0 {
                    e = CSeq_entry::e_Set(CBioseq_set { seq_set: vec![e], ..Default::default() });
                }
                bss.seq_set.push(e);
            }
            let mut spec = format!("{} {} {} {}", prog as i32, r.pick(&[0, 1, 2, 3]), prot as i32, subjects as i32);
            if r.below(3) > 0 {
                for n in &lengths {
                    let n = (*n).max(1) as usize;
                    let (a, b) = (r.below(n), r.below(n));
                    let whole = r.below(2) == 0;
                    let (from, to) = if whole { (0, n - 1) } else { (a.min(b), a.max(b)) };
                    let strand = if prot { 0 } else { *r.pick(&[0, 1, 2, 3]) };
                    spec += &format!("\n{strand} {from} {to} {}", if subjects { r.below(4) } else { 0 });
                    let mut at = 0;
                    for _ in 0..r.below(5) {
                        let start = at + r.below(n / 3 + 1);
                        let stop = start + r.below(n / 4 + 1);
                        if stop >= n {
                            break;
                        }
                        let frame = if r.below(80) == 0 { 2 } else if prot || r.below(4) == 0 && prog == eBlastTypeBlastn { 0 } else { *r.pick(&[1, -1]) };
                        spec += &format!(" {frame} {start} {stop}");
                        at = stop + 1;
                    }
                }
            }
            let text_of = asn(&bss);
            let c_spec = CString::new(spec.clone()).unwrap();
            let want = text(|n| unsafe { cxx_setup(c_spec.as_ptr(), text_of.as_ptr(), text_of.len(), n) });
            let got = setup(&spec, &bss);
            assert!(got.as_bytes() == want, "{spec}\n{}\nrust: {got}\nncbi: {}", String::from_utf8_lossy(&text_of), String::from_utf8_lossy(&want));
        }
    });
}

fn seq_loc(r: &mut Rng, depth: usize) -> CSeq_loc {
    let id = |r: &mut Rng| CSeq_id::from_string(if r.below(12) == 0 { b"lcl|b" } else { b"lcl|a" }, CSeq_id::fParse_AnyRaw).unwrap();
    let strand = |r: &mut Rng| *r.pick(&[None, None, Some(1), Some(1), Some(2), Some(2), Some(0), Some(3), Some(4), Some(255)]);
    let one = strand(r);
    let point = |r: &mut Rng| CSeq_point { point: r.below(100) as u32, strand: strand(r), id: id(r), ..Default::default() };
    match r.below(if depth < 3 { 11 } else { 7 }) {
        0 => CSeq_loc::e_Null(()),
        1 => CSeq_loc::e_Empty(id(r)),
        2 => CSeq_loc::e_Whole(id(r)),
        3 => CSeq_loc::e_Int(CSeq_interval { from: r.below(50) as u32, to: r.below(100) as u32, strand: strand(r), id: id(r), ..Default::default() }),
        4 => CSeq_loc::e_Pnt(point(r).into()),
        5 => CSeq_loc::e_Packed_int(CPacked_seqint(
            (0..r.below(5))
                .map(|_| CSeq_interval { from: r.below(50) as u32, to: r.below(100) as u32, strand: if r.below(8) == 0 { strand(r) } else { one }, id: id(r), ..Default::default() })
                .collect(),
        )),
        6 => CSeq_loc::e_Packed_pnt(Box::new(CPacked_seqpnt { strand: strand(r), id: id(r), points: (0..r.below(4)).map(|_| r.below(99) as u32).collect(), ..Default::default() })),
        7 | 8 => CSeq_loc::e_Mix(CSeq_loc_mix((0..1 + r.below(4)).map(|_| seq_loc(r, depth + 1)).collect())),
        9 => CSeq_loc::e_Equiv(CSeq_loc_equiv((0..r.below(3)).map(|_| seq_loc(r, depth + 1)).collect())),
        _ => CSeq_loc::e_Bond(Box::new(CSeq_bond { a: point(r), b: (r.below(3) > 0).then(|| point(r)) })),
    }
}

/// A mix that has only nulls makes the original follow a null pointer.
fn only_null(l: &CSeq_loc) -> bool {
    match l {
        CSeq_loc::e_Mix(m) => !m.0.is_empty() && m.0.iter().all(|x| matches!(x, CSeq_loc::e_Null(_))) || m.0.iter().any(only_null),
        CSeq_loc::e_Equiv(m) => m.0.iter().any(only_null),
        _ => false,
    }
}

#[test]
fn locations() {
    in_parallel(|mut r| {
        for _ in 0..10000 {
            let mut loc = seq_loc(&mut r, 0);
            if only_null(&loc) {
                continue;
            }
            let a = asn(&loc);
            let mut out = loc.get_id().map_or("none".to_string(), |id| String::from_utf8(id.as_fasta_string()).unwrap()) + " ";
            let mut add = |x: Result<i64, CException>| match x {
                Ok(x) => ints(&mut out, &[x]),
                Err(e) => error(&mut out, e),
            };
            add(loc.get_strand().map(|x| x as i64));
            add(loc.is_reverse_strand().map(|x| x as i64));
            add(loc.is_set_strand(eIsSetStrand_Any).map(|x| x as i64));
            add(loc.is_set_strand(eIsSetStrand_All).map(|x| x as i64));
            for e in [eExtreme_Positional, eExtreme_Biological] {
                add(loc.get_start(e).map(|x| x as i64));
            }
            for e in [eExtreme_Positional, eExtreme_Biological] {
                add(loc.get_stop(e).map(|x| x as i64));
            }
            add(loc.get_total_range().map(|x| x.get_from() as i64));
            add(loc.get_total_range().map(|x| x.get_to_open() as i64));
            loc.flip_strand();
            add(loc.get_strand().map(|x| x as i64));
            let want = text(|n| unsafe { cxx_seq_loc(a.as_ptr(), a.len(), n) });
            assert!(out.as_bytes() == want, "{}\nrust: {out}\nncbi: {}", String::from_utf8_lossy(&a), String::from_utf8_lossy(&want));
        }
    });
}

fn setup_om(out: &mut String, spec: &str, bss: &CBioseq_set) -> Result<(), CException> {
    init();
    let scope = CScope::new();
    scope.add_top_level_seq_entry(&Arc::new(CSeq_entry::e_Set(bss.clone())), CObjectManager::kPriority_Default).unwrap();
    let mut lines = spec.lines().map(|l| l.split(' ').map(|x| x.parse().unwrap()).collect::<Vec<i64>>());
    let head = lines.next().unwrap();
    let prog = head[0] as EBlastProgramType;
    let (mut locs, mut queries) = (TSeqLocVector::new(), CBlastQueryVector::new());
    for v in lines {
        let id = om_id(v[0] as usize);
        let interval = |st: i64, from: i64, to: i64| CSeq_interval { from: from as u32, to: to as u32, strand: (st >= 0).then_some(st as ENa_strand), id: id.clone(), ..Default::default() };
        let loc = Arc::new(if v[1] != 0 { CSeq_loc::e_Whole(id.clone()) } else { CSeq_loc::e_Int(interval(v[2], v[3], v[4])) });
        let ignore = v[5] != 0;
        let ints: Vec<_> = v[7..].chunks(3).map(|m| interval(m[0], m[1], m[2])).collect();
        let mask = match v[6] {
            0 => None,
            2 if !ints.is_empty() => Some(Arc::new(CSeq_loc::e_Int(ints.last().unwrap().clone()))),
            _ => Some(Arc::new(CSeq_loc::e_Packed_int(CPacked_seqint(ints)))),
        };
        if head[3] != 0 {
            queries.add_query(Arc::new(CBlastSearchQuery::with_mask(loc, scope.clone(), packed_seq_loc_to_masked_query_regions(mask.as_deref(), prog, ignore)?)?));
        } else if mask.is_some() {
            locs.push(SSeqLoc::with_mask(loc, scope.clone(), mask, ignore));
        } else {
            locs.push(SSeqLoc::new(loc, scope.clone()));
        }
    }
    let locs = Arc::new(locs);
    let source = if head[3] != 0 { CBlastQuerySourceOM::from_query_vector(Arc::new(queries), prog)? } else { CBlastQuerySourceOM::from_seq_locs(locs.clone(), prog)? };
    for i in 0..source.size() as i32 {
        *out += &format!("{}|{} ", String::from_utf8(source.get_title(i)?).unwrap(), String::from_utf8(source.get_seq_id(i)?.unwrap().as_fasta_string()).unwrap());
        ints(out, &[source.get_genetic_code_id(i)? as i64, source.get_strand(i)? as i64]);
        match source.get_length(i) {
            Ok(x) => ints(out, &[x as i64]),
            Err(e) => error(out, e),
        }
        match source.get_mask(i)?.as_deref() {
            Some(CSeq_loc::e_Packed_int(m)) => ints(out, &[m.0.len() as i64]),
            Some(m) => ints(out, &[100 + m.which() as i64]),
            None => {}
        }
    }
    if head[3] == 0 {
        t_seq_loc_vector2_packed_seqint(&locs)?.unwrap().0.iter().for_each(|x| ints(out, &[x.from as i64, x.to as i64]));
    }
    unsafe { x_core(out, &source, prog, head[1] as ENa_strand, head[2] != 0) }
}

fn om_id(i: usize) -> CSeq_id {
    CSeq_id::from_string(format!("lcl|s{i}").as_bytes(), CSeq_id::fParse_AnyRaw).unwrap()
}

/// Sequences in a scope, also with gaps, whole or in part, on both strands, with masks.
#[test]
fn object_manager() {
    in_parallel(|mut r| {
        for _ in 0..std::env::var("CASES").map_or(15000, |x| x.parse().unwrap()) {
            let subjects = r.below(3) == 0;
            let prog = if subjects { *r.pick(&SUBJECT_PROGRAMS) } else { *r.pick(&QUERY_PROGRAMS) };
            let prot = unsafe { if subjects { blast_subject_is_protein(prog) } else { blast_query_is_protein(prog) } } != 0;
            let mut bss = CBioseq_set::default();
            // Subjects only as a TSeqLocVector, as in the programs: from a query vector the original reads
            // their masks after it has freed them.
            let mut spec = format!("{} {} {} {}", prog as i32, r.pick(&[0, 1, 2, 3]), subjects as i32, if subjects { 0 } else { r.below(2) });
            for i in 0..1 + r.below(4) {
                let mut n = [r.below(8), r.below(60), r.below(300)][r.below(3)].max(1);
                let mut b = CBioseq { descr: bioseq(&mut r, prot, 1).descr, ..Default::default() };
                add_genetic_code(&mut b);
                b.id.push(om_id(i));
                b.inst.repr = CSeq_inst::eRepr_raw;
                b.inst.mol = if prot { CSeq_inst::eMol_aa } else { CSeq_inst::eMol_dna };
                if r.below(3) > 0 {
                    b.inst.seq_data = Some(seq_data(&mut r, prot, n));
                } else {
                    let lengths: Vec<usize> = (0..1 + r.below(4)).map(|_| 1 + r.below(90)).collect();
                    n = lengths.iter().sum();
                    b.inst.repr = CSeq_inst::eRepr_delta;
                    let mut part = |l: usize| CDelta_seq::e_Literal(CSeq_literal { length: l as u32, seq_data: (r.below(3) > 0).then(|| seq_data(&mut r, prot, l)), ..Default::default() });
                    b.inst.ext = Some(CSeq_ext::e_Delta(CDelta_ext(lengths.iter().map(|l| part(*l)).collect())));
                }
                b.inst.length = Some(n as u32);
                bss.seq_set.push(CSeq_entry::e_Seq(b));
                let (x, y) = (r.below(n), r.below(n));
                let strand = if prot { -1 } else { *r.pick(&[-1, 0, 1, 2, 3]) };
                let has_mask = *r.pick(&[0, 1, 1, 2]);
                let whole = r.below(3) == 0;
                spec += &format!("\n{i} {} {strand} {} {} {} {has_mask}", whole as i32, x.min(y), x.max(y), r.below(2));
                let mut at = if whole { 0 } else { x.min(y) };
                let end = if whole { n } else { x.max(y) + 1 };
                for k in 0..r.below(5) {
                    let start = at + r.below(n / 3 + 1);
                    let stop = start + r.below(n / 4 + 1);
                    if has_mask == 0 || stop >= end || has_mask == 2 && k > 0 {
                        break;
                    }
                    spec += &format!(" {} {start} {stop}", if prot { -1 } else { *r.pick(&[-1, 1, 2, 3]) });
                    at = stop + 1;
                }
            }
            let text_of = asn(&bss);
            let c_spec = CString::new(spec.clone()).unwrap();
            let want = text(|n| unsafe { cxx_setup_om(c_spec.as_ptr(), text_of.as_ptr(), text_of.len(), n) });
            let mut got = String::new();
            if let Err(e) = setup_om(&mut got, &spec, &bss) {
                error(&mut got, e);
            }
            assert!(got.as_bytes() == want, "{spec}\nrust: {got}\nncbi: {}\n{}", String::from_utf8_lossy(&want), String::from_utf8_lossy(&text_of));
        }
    });
}
