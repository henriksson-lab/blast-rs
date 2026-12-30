//! `toxml WORK`: converts the archives, search strategies and PSSMs that tools/programs/setup.sh made to XML, for its set
//! `xml`. NCBI's programs write neither. `.s.xml` have the tags of the XML schema, which the programs want for strategies.
use ncbi_toolkit::objects::*;
use ncbi_toolkit::serial::{objistrasn::*, objistrasnb::*, objostrxml::*, *};
use std::path::Path;

fn convert<T: CSerialObject>(from: &Path, to: &Path) -> Option<T> {
    let x: T = CObjectIStreamAsn::new(&std::fs::read(from).unwrap(), eFNP_Default).read().ok()?;
    write(&x, to);
    Some(x)
}

fn write<T: CSerialObject>(x: &T, to: &Path) {
    let name = to.file_name().unwrap().to_str().unwrap();
    for (schema, ext) in [(false, "xml"), (true, "s.xml")] {
        let mut o = CObjectOStreamXml::new();
        if schema {
            o.set_reference_schema(true);
            o.set_enforced_std_xml(true);
        }
        o.write(x).unwrap();
        std::fs::write(to.with_file_name(format!("{name}.{ext}")), o.into_bytes()).unwrap();
    }
}

fn main() {
    let prog = Path::new(&std::env::args().nth(1).expect("the directory of setup.sh")).join("prog");
    let xml = prog.join("xml");
    std::fs::create_dir_all(&xml).unwrap();
    convert::<CPssmWithParameters>(&prog.join("p.asn"), &xml.join("pssm")).unwrap();
    for (dir, ext) in [("arch", "asn"), ("more", "st")] {
        for f in std::fs::read_dir(prog.join(dir)).unwrap() {
            let f = f.unwrap().path();
            if f.extension().is_none_or(|e| e != ext) {
                continue;
            }
            let to = xml.join(f.file_stem().unwrap());
            if dir == "arch" {
                convert::<CBlast4_archive>(&f, &to);
            } else if let Some(x) = convert::<CBlast4_request>(&f, &to) {
                // as NCBI's web pages give it
                let name = format!("{}_reply", to.file_name().unwrap().to_str().unwrap());
                write(&CBlast4_get_search_strategy_reply(x), &to.with_file_name(name));
            }
        }
    }
}
