//! Sequences of BLAST databases through the data loader and a scope.
//!
//! Needs the databases that `make_databases.sh` makes.
use blast_oracle_cxx::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding::*;
use ncbi_toolkit::objmgr::object_manager::{CObjectManager, eNonDefault};
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::objtools::data_loaders::blastdb::bdbloader::*;
use std::cell::RefCell;
use std::collections::HashMap;
use std::ffi::CString;
use std::sync::Arc;

fn string(x: Vec<u8>) -> String {
    x.into_iter().map(char::from).collect()
}

fn load(out: &mut String, db: &str, prot: bool, by_handle: i32, id: &str, spec: &str) -> Result<(), CException> {
    thread_local!(static SCOPES: RefCell<HashMap<(String, bool, i32), CScope>> = RefCell::default());
    let key = (db.to_string(), prot, by_handle);
    let known = SCOPES.with_borrow(|s| s.get(&key).cloned());
    let scope = match known {
        Some(scope) => scope,
        None => {
            let om = CObjectManager::get_instance();
            let name = db.as_bytes().to_vec();
            let loader = if by_handle != 0 {
                let h = Arc::new(CSeqDB::new(&name, if prot { ESeqType::eProtein } else { ESeqType::eNucleotide }, None, None)?);
                CBlastDbDataLoader::register_in_object_manager_db(om, h, by_handle == 1, eNonDefault, CObjectManager::kPriority_NotSet)?
            } else {
                CBlastDbDataLoader::register_in_object_manager(om, &name, if prot { EDbType::eProtein } else { EDbType::eNucleotide }, true, eNonDefault, CObjectManager::kPriority_NotSet)?
            };
            let name = loader.0.get_name();
            let text = string(name.clone());
            *out += &(text[text.find(db).unwrap()..].to_string() + " ");
            let scope = CScope::new();
            scope.add_data_loader(&name, CObjectManager::kPriority_Default)?;
            SCOPES.with_borrow_mut(|s| s.insert(key, scope.clone()));
            scope
        }
    };
    let sid = CSeq_id::from_string(id.as_bytes(), CSeq_id::fParse_AnyRaw)?;
    *out += &format!("{} ", scope.get_sequence_length(&sid)?);
    let Some(bh) = scope.get_bioseq_handle(&sid)? else {
        *out += "unknown";
        return Ok(());
    };
    for x in &bh.get_bioseq_core().id {
        *out += &(string(x.as_fasta_string()) + " ");
    }
    let inst = bh.get_inst();
    *out += &format!("{} {} {} {}\n", inst.repr, inst.mol, bh.get_bioseq_length()?, bh.get_seq_map()?.get_segments_count());
    if bh.can_get_descr() {
        for d in &bh.get_descr()?.0 {
            *out += &(d.which() as i32).to_string();
            if let CSeqdesc::e_Title(t) = d {
                *out += &string(t.clone());
            }
            *out += "\n";
        }
    }
    let v = bh.get_seq_vector(eCoding_Iupac, eNa_strand_plus)?;
    let ends: Vec<u32> = spec.split(' ').map(|x| x.parse().unwrap()).collect();
    for r in ends.chunks(2) {
        let mut s = vec![];
        v.get_seq_data(r[0], r[1], &mut s)?;
        *out += &(string(s) + "\n");
        if r[0] < v.size() {
            out.push(v.at(r[0])? as char);
        }
    }
    let v = bh.get_seq_vector(eCoding_Ncbi, eNa_strand_minus)?;
    let mut s = vec![];
    v.get_seq_data(0, v.size().min(3000), &mut s)?;
    s.iter().for_each(|c| *out += &format!("{c} "));
    Ok(())
}

#[test]
fn sequences() {
    let d = format!("{}/../target/oracle_db", env!("CARGO_MANIFEST_DIR"));
    assert!(std::path::Path::new(&d).join("long_prot.psq").exists(), "run oracle_cxx/make_databases.sh");
    std::env::set_current_dir(&d).unwrap();
    // Every id of the databases, and some that are not there
    let ids: Vec<Vec<String>> = ["prot", "nucl", "long_prot", "long_nucl"]
        .iter()
        .map(|f| {
            let fasta = std::fs::read_to_string(format!("{f}.fa")).unwrap();
            let mut v: Vec<String> = fasta.lines().filter(|l| l.starts_with('>')).flat_map(|l| l[1..].split('\x01')).map(|x| x.split(' ').next().unwrap().to_string()).collect();
            // One id of a pair (gi and accession), and accessions without a version
            let more: Vec<String> = v.iter().filter(|x| x.starts_with("gi|")).map(|x| x.splitn(3, '|').nth(2).unwrap()).filter_map(|x| x.split_once('|').map(|y| y.1.to_string())).filter(|x| x.contains('|')).collect();
            let gis: Vec<String> = v.iter().filter(|x| x.starts_with("gi|")).map(|x| x.split('|').take(2).collect::<Vec<_>>().join("|")).collect();
            let plain: Vec<String> = v.iter().filter_map(|x| x.split('|').find_map(|y| y.rsplit_once('.')).map(|y| y.0.to_string())).filter(|x| x.len() > 5).collect();
            v.retain(|x| !x.starts_with("gi|"));
            v.extend(more);
            v.extend(gis);
            v.extend(plain);
            v.extend(["lcl|nothing", "gb|ZZ999999.1|", "gi|1"].map(String::from));
            v
        })
        .collect();
    in_parallel(|mut r| {
        for _ in 0..std::env::var("CASES").map_or(3000, |x| x.parse().unwrap()) {
            let k = r.below(6);
            let (db, prot, list) = match k {
                0 => (*r.pick(&["prot_v4", "prot_v5"]), true, 0),
                1 => (*r.pick(&["nucl_v4", "nucl_v5"]), false, 1),
                2 | 3 => ("long_prot", true, 2),
                _ => ("long_nucl", false, 3),
            };
            let id = r.pick(&ids[list]).clone();
            let mut spec = vec![];
            for _ in 0..1 + r.below(3) {
                let a = *r.pick(&[0, 1, 700, 1000, 65500, 65530, 65536, 131000, 131070, 199900]) + r.below(40);
                spec.push(format!("{a} {}", a + r.below(200)));
            }
            let (spec, by_handle) = (spec.join(" "), r.below(3) as i32);
            let c = [db, &id, &spec].map(|x| CString::new(x).unwrap());
            let want = text(|n| unsafe { cxx_loader(c[0].as_ptr(), prot as i32, by_handle, c[1].as_ptr(), c[2].as_ptr(), n) });
            let mut got = String::new();
            if let Err(e) = load(&mut got, db, prot, by_handle, &id, &spec) {
                got += &format!("throw {} {}\n", e.class, String::from_utf8_lossy(e.get_msg()));
            }
            let want = string(want);
            assert!(got == want, "{db} {id} {by_handle} {spec}\nrust: {got}\nncbi: {want}");
        }
    });
}
