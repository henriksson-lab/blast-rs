//! ASN.1 of every type that BLAST reads or writes: random objects through both implementations.
use blast_oracle_cxx::*;
use blast_rs::corelib::string;
use blast_rs::objects::*;
use blast_rs::corelib::ncbistr_utf8::EEncoding::eEncoding_Ascii;
use blast_rs::serial::{objistrasn::*, objistrasnb::*, objostrasn::*, objostrasnb::*, objostrjson::*, objostrxml::*, *};
use std::cell::RefCell;
use std::collections::HashSet;
use std::ffi::CString;

/// Members that a class can't do without, found out by leaving them out.
type Required = RefCell<HashSet<(usize, usize)>>;

/// An input stream of random data, in which each type makes a random object of itself.
struct CRandomIStream<'a> {
    r: Rng,
    required: &'a Required,
    depth: usize,
    max_depth: usize,
    /// How many more members to make that could be left out.
    budget: usize,
    /// Items left in the containers that are open.
    left: Vec<usize>,
    /// Members of the class that was closed last.
    last: Option<&'static [&'static str]>,
    open: Vec<Option<&'static [&'static str]>>,
    /// The next number is a count that the original allocates memory for.
    count: bool,
}

impl CObjectIStream for CRandomIStream<'_> {
    fn begin_class(&mut self, _: bool) -> Result<(), CException> {
        self.depth += 1;
        self.open.push(None);
        Ok(())
    }
    fn begin_class_member(&mut self, names: &[&'static str], pos: usize) -> Result<Option<usize>, CException> {
        let key = names.as_ptr() as usize;
        // The names are constants of the type.
        *self.open.last_mut().unwrap() = Some(unsafe { std::mem::transmute::<&[&'static str], &'static [&'static str]>(names) });
        // Variation_ref.cpp moves or drops obsolete members of variation features when it reads them. BLAST has no use
        // for these features, so the port leaves that out.
        let variation = names.contains(&"variant-prop");
        for i in pos..names.len() {
            if variation && ["population-data", "validated", "clinical-test", "allele-origin", "allele-state", "allele-frequency", "is-ancestral-allele", "pub"].contains(&names[i]) {
                continue;
            }
            self.count = names[i] == "dim" || names[i].starts_with("num") && !names[i].starts_with("num-align");
            if self.required.borrow().contains(&(key, i)) {
                return Ok(Some(i));
            }
            if self.budget > 0 && self.depth < self.max_depth && self.r.below(self.depth + 1) == 0 {
                self.budget -= 1;
                return Ok(Some(i));
            }
        }
        Ok(None)
    }
    fn end_class_member(&mut self) -> Result<(), CException> {
        Ok(())
    }
    fn end_class(&mut self) -> Result<(), CException> {
        self.depth -= 1;
        self.last = self.open.pop().unwrap();
        Ok(())
    }
    fn begin_choice_variant(&mut self, names: &[&'static str]) -> Result<usize, CException> {
        self.depth += 1;
        Ok(self.r.below(names.len()))
    }
    fn end_choice_variant(&mut self) -> Result<(), CException> {
        self.depth -= 1;
        Ok(())
    }
    fn begin_container(&mut self, _: bool) -> Result<(), CException> {
        self.depth += 1;
        let n = if self.budget > 0 && self.depth < self.max_depth { self.r.below(4) } else { 0 };
        self.budget = self.budget.saturating_sub(n);
        self.left.push(n);
        Ok(())
    }
    fn begin_container_element(&mut self) -> Result<bool, CException> {
        let n = self.left.last_mut().unwrap();
        *n = n.wrapping_sub(1);
        Ok(*n != usize::MAX)
    }
    fn end_container(&mut self) -> Result<(), CException> {
        self.depth -= 1;
        self.left.pop();
        Ok(())
    }
    fn read_number(&mut self, size: usize, signed: bool) -> Result<i128, CException> {
        if std::mem::take(&mut self.count) {
            return Ok(self.r.below(5) as i128);
        }
        // Unsigned numbers with the top bit are not read back by either implementation.
        let bits = 8 * size as u32 - 1;
        let v = (self.r.next() >> (64 - bits)) >> self.r.below(bits as usize);
        Ok(if signed && self.r.below(2) == 0 { -(v as i128) - 1 } else { v as i128 })
    }
    fn read_enum<V: CEnumeratedTypeValues>(&mut self) -> Result<i32, CException> {
        if V::IS_INTEGER && self.r.below(4) == 0 {
            return Ok(self.r.below(1000) as i32);
        }
        Ok(self.r.pick(V::VALUES).1)
    }
    fn read_bool(&mut self) -> Result<bool, CException> {
        Ok(self.r.below(2) == 0)
    }
    fn read_double(&mut self) -> Result<f64, CException> {
        Ok(match self.r.below(8) {
            0 => 0.,
            1 => self.r.below(100) as f64,
            2 => -(self.r.below(1000) as f64) / 8.,
            3 => f64::INFINITY,
            4 => (self.r.next() as f64 / 1e18 - 9.) * 1e-180,
            _ => (self.r.next() as f64 / 1e18 - 9.).exp(),
        })
    }
    fn read_null(&mut self) -> Result<(), CException> {
        Ok(())
    }
    fn read_string(&mut self, _: EStringType) -> Result<string, CException> {
        let n = if self.r.below(4) == 0 { self.r.below(700) } else { self.r.below(20) };
        let set: &[u8] = [&b"abcdefgh  "[..], b"\"\"\"a ", b"ACGT", b"a'b \"-", b" ", b"\"", b"x\ty~\x7f\xc3\xa9 z"][self.r.below(7)];
        Ok(self.r.string(set, n))
    }
    fn read_string_store(&mut self) -> Result<string, CException> {
        self.read_string(0)
    }
    fn read_byte_block(&mut self) -> Result<Vec<u8>, CException> {
        let n = if self.r.below(4) == 0 { self.r.below(300) } else { self.r.below(20) };
        Ok((0..n).map(|_| self.r.next() as u8).collect())
    }
    fn read_bit_string(&mut self) -> Result<Vec<bool>, CException> {
        let n = self.r.below(100);
        Ok((0..n).map(|_| self.r.below(2) == 0).collect())
    }
    fn throw_error(&self, code: i32, msg: String) -> CException {
        let name = msg.strip_prefix("member ").and_then(|m| m.split(" expected").next()).expect("only missing members can fail");
        let names = self.last.or(None).expect("a class was closed");
        let index = names.iter().position(|n| *n == name).unwrap();
        self.required.borrow_mut().insert((names.as_ptr() as usize, index));
        CException::new(file!(), line!(), "CSerialException", code, msg.into_bytes())
    }
}

fn random<T: CSerialObject>(mut seed: u64, required: &Required) -> T {
    loop {
        let known = required.borrow().len();
        let r = Rng(seed);
        let mut i = CRandomIStream { r, required, depth: 0, max_depth: 3 + (seed % 9) as usize, budget: 5 << (seed / 9 % 6), left: vec![], last: None, open: vec![], count: false };
        if let Ok(x) = T::read_object(&mut i) {
            return x;
        }
        if required.borrow().len() == known {
            seed = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1; // an object that may not exist
        }
    }
}

fn convert<T: CSerialObject>(data: &[u8], from_text: bool, to: i32) -> Vec<u8> {
    let t = CString::new(T::NAME).unwrap();
    text(|n| unsafe { cxx_asn_convert(t.as_ptr(), data.as_ptr().cast(), data.len(), from_text as i32, to, n) })
}

fn same(what: &str, got: &[u8], want: &[u8]) {
    if got != want {
        let at = got.iter().zip(want).take_while(|(a, b)| a == b).count();
        let show = |b: &[u8]| String::from_utf8_lossy(&b[at.saturating_sub(200).min(b.len())..b.len().min(at + 60)]).into_owned();
        panic!("{what}: differs at {at}:\n{}\n---- should be\n{}", show(got), show(want));
    }
}

fn binary<T: CSerialObject>(x: &T) -> Vec<u8> {
    let mut o = CObjectOStreamAsnBinary::new(eFNP_Replace);
    o.write(x).unwrap();
    o.into_bytes()
}

/// XML and JSON with the settings of the shim
fn check_format<T: CSerialObject>(what: &str, x: &T, bin: &[u8], to: i32) {
    let got = if to < 6 {
        let mut o = CObjectOStreamXml::new();
        if to != 2 {
            o.set_encoding(eEncoding_Ascii);
        }
        if to == 4 {
            o.set_reference_dtd(false);
        }
        if to == 5 {
            o.set_reference_schema(true);
            o.set_use_schema_location(true);
            o.set_enforced_std_xml(true);
            o.set_dtd_file_prefix("http://www.ncbi.nlm.nih.gov/data_specs/schema_alt/");
            o.set_default_schema_namespace("http://www.ncbi.nlm.nih.gov");
        }
        o.write(x).map(|_| o.into_bytes())
    } else {
        let mut o = CObjectOStreamJson::new();
        if to == 7 {
            o.set_default_string_encoding(eEncoding_Ascii);
        }
        o.write(x).map(|_| o.into_bytes())
    };
    let want = convert::<T>(bin, false, to);
    if want.starts_with(b"exception: ") {
        let e = got.expect_err(&format!("{what}: {}", String::from_utf8_lossy(&want)));
        let msg = e.get_msg();
        assert!(want.windows(msg.len()).any(|w| w == &msg[..]), "{what}: {}\n{}", String::from_utf8_lossy(&msg), String::from_utf8_lossy(&want));
    } else {
        same(what, &got.unwrap_or_else(|e| panic!("{what}: {}", String::from_utf8_lossy(&e.get_msg()))), &want);
    }
}

fn check<T: CSerialObject>(mut seeds: Rng, n: usize) {
    let required = Required::default();
    let mut bytes = 0;
    for _ in 0..n {
        let seed = seeds.next();
        let what = format!("{} {seed}", T::NAME);
        let x: T = random(seed, &required);
        let bin = binary(&x);
        let back = convert::<T>(&bin, false, 0);
        if back.starts_with(b"exception") {
            let mut o = CObjectOStreamAsn::new(eFNP_Replace);
            o.write(&x).unwrap();
            panic!("{what}: {}\n{}", String::from_utf8_lossy(&back), String::from_utf8_lossy(&o.into_bytes()));
        }
        if bin != back {
            let mut o = CObjectOStreamAsn::new(eFNP_Replace);
            o.write(&x).unwrap();
            same(&format!("{what} binary, shown as text"), &o.into_bytes(), &convert::<T>(&bin, false, 1));
            same(&format!("{what} binary"), &bin, &back);
        }
        let mut o = CObjectOStreamAsn::new(eFNP_Replace);
        o.write(&x).unwrap();
        let txt = o.into_bytes();
        bytes += txt.len();
        same(&format!("{what} text"), &txt, &convert::<T>(&bin, false, 1));
        let y: T = CObjectIStreamAsn::new(&txt, eFNP_Replace).read().unwrap_or_else(|e| panic!("{what}: {}", String::from_utf8_lossy(&e.get_msg())));
        same(&format!("{what} text read"), &binary(&y), &convert::<T>(&txt, true, 0));
        // The same object as the original reads
        let z: T = CObjectIStreamAsnBinary::new(&bin, eFNP_Replace).read().unwrap();
        for to in 2..8 {
            check_format(&format!("{what} format {to}"), &z, &bin, to);
        }
    }
    println!("{}: {n} objects, {bytes} bytes of text", T::NAME);
}

#[test]
fn random_objects() {
    // `DIVISOR=10` makes fewer objects
    let divisor: usize = std::env::var("DIVISOR").map_or(1, |d| d.parse().unwrap());
    std::thread::scope(|s| {
        macro_rules! CHECK {
            ($($t:ident $n:literal),*) => { $(s.spawn(move || check::<$t>(Rng(0x1234_5678_9abc_def1 ^ $n), $n / divisor));)* };
        }
        CHECK!(CUser_object 20000, CSeq_entry 20000, CSeq_annot 20000, CSeq_align_set 20000, CPssmWithParameters 20000, CBlast_def_line_set 20000);
        CHECK!(CBlast4_archive 10000, CBlast4_request 20000, CBlast4_reply 20000, CGenetic_code_table 5000, CSeq_code_set 5000);
        use blast_rs::objects::blastxml2::{CBlastOutput2, CBlastXML2};
        CHECK!(CBlastOutput 10000, CBlastOutput2 10000, CBlastXML2 10000);
    });
}
