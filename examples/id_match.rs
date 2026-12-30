//! Prints which sequence each id finds. Only for comparison with tools/objmgr/ids.cpp, by tools/objmgr/ids.py.
use ncbi_toolkit::STR;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::{CBioseq_Handle, CScope};
use ncbi_toolkit::serial::objistrasn::CObjectIStreamAsn;
use ncbi_toolkit::serial::objistrasnb::eFNP_Default;
use std::io::Write;
use std::sync::Arc;

fn attempt(out: &mut Vec<u8>, what: &str, value: Result<String, CException>) {
    out.extend(match value {
        Ok(value) => STR!(" ", what, " ", value),
        Err(e) => STR!(" ", what, " failed: ", e.get_msg()),
    });
}

fn main() -> Result<(), CException> {
    let scope = CScope::new();
    let mut entries = vec![];
    let mut args = std::env::args().skip(1).map(|path| std::fs::read(path).unwrap_or_default());
    let queries: CBioseq = CObjectIStreamAsn::new(&args.next().unwrap_or_default(), eFNP_Default).read()?;
    for data in args {
        let entry: CSeq_entry = CObjectIStreamAsn::new(&data, eFNP_Default).read()?;
        entries.push(scope.add_top_level_seq_entry(&Arc::new(entry), 9)?);
    }
    let length = |bh: Option<CBioseq_Handle>| bh.map_or(Ok("none".to_string()), |bh| Ok(bh.get_bioseq_length()?.to_string()));
    let mut out = vec![];
    for id in &queries.id {
        out.extend(id.as_fasta_string());
        attempt(&mut out, "scope", scope.get_bioseq_handle(id).and_then(length));
        for entry in entries.iter().map(|x| x[0].get_tse_info()) {
            attempt(&mut out, "entry", scope.get_bioseq_handle_from_tse(id, entry).and_then(length));
        }
        let same: Result<Vec<_>, _> = queries.id.iter().map(|id2| scope.is_same_bioseq(id, id2)).collect();
        attempt(&mut out, "same", same.map(|x| x.iter().map(|x| if *x { '1' } else { '0' }).collect()));
        out.push(b'\n');
    }
    let _ = std::io::stdout().write_all(&out);
    Ok(())
}
