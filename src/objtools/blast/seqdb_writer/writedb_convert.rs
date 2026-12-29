//! objtools/blast/seqdb_writer/writedb_convert: sequence data conversion code for WriteDB.
use super::writedb_general::s_divide_round_up;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistre::{CNcbiOfstream, CNcbiOstream};
use crate::corelib::string;
use crate::objects::*;
use crate::util::random_gen::CRandom;
use crate::util::sequtil::{CSeqConvert, CSeqUtil};

/// The streams that these functions can write to
pub trait IOutput {
    fn put(&mut self, data: &[u8]);
}
impl IOutput for CNcbiOfstream {
    fn put(&mut self, data: &[u8]) {
        self.write(data);
    }
}
impl IOutput for CNcbiOstream {
    fn put(&mut self, data: &[u8]) {
        self.write(data);
    }
}

/// Append a value to a string as a 4 byte big-endian integer.
pub fn s_append_int4(outp: &mut string, x: i32) {
    outp.extend_from_slice(&x.to_be_bytes());
}

/// Write a four byte integer to a stream in big endian format.
pub fn s_write_int4(str: &mut impl IOutput, x: i32) {
    str.put(&x.to_be_bytes());
}

/// Write an eight byte integer to a stream in little-endian format.
pub fn s_write_int8_le(str: &mut impl IOutput, x: u64) {
    str.put(&x.to_le_bytes());
}

/// Write an eight byte integer to a stream in big-endian format.
pub fn s_write_int8_be(str: &mut impl IOutput, x: u64) {
    str.put(&x.to_be_bytes());
}

/// Write a length-prefixed string to a stream.
pub fn s_write_string(str: &mut impl IOutput, s: &[u8]) {
    s_write_int4(str, s.len() as i32);
    str.put(s);
}

/// Encodes a range of ambiguous letters.
struct CAmbiguousRegion {
    m_Start: i32,
    m_End: i32,
    m_Value: i32,
}

const eMaxLength: i32 = 0xFFF;

impl CAmbiguousRegion {
    /// Start a region with one letter.
    fn new(value: i32, offset: i32) -> Self {
        CAmbiguousRegion { m_Start: offset, m_End: offset + 1, m_Value: value }
    }

    /// If possible, add a letter to this region.
    fn append(&mut self, value: i32, offset: i32) -> bool {
        debug_assert!(self.m_End != 0 && self.m_Value != 0);
        if value == self.m_Value && offset == self.m_End && self.length() < eMaxLength {
            self.m_End += 1;
            return true;
        }
        false
    }

    fn value(&self) -> i32 {
        self.m_Value
    }

    fn length(&self) -> i32 {
        self.m_End - self.m_Start
    }

    fn offset(&self) -> i32 {
        self.m_Start
    }
}

/// Encodes ambiguous letters in the format used by BlastDB, and picks the letters to be put in their place.
struct CAmbigDataBuilder {
    /// Table mapping 1248 to 0123.
    m_Log2: [i32; 16],
    m_Size: i32,
    m_Regions: Vec<CAmbiguousRegion>,
    m_Random: CRandom,
}

impl CAmbigDataBuilder {
    /// `sz`: Sequence length in letters.
    fn new(sz: i32) -> Self {
        let mut m_Log2 = [-1; 16];
        m_Log2[1] = 0;
        m_Log2[2] = 1;
        m_Log2[4] = 2;
        m_Log2[8] = 3;
        CAmbigDataBuilder { m_Log2, m_Size: sz, m_Regions: Vec::new(), m_Random: CRandom::from_seed(sz as u32) }
    }

    /// Check (and maybe store) a possibly ambiguous letter. Returns the two bit code to store.
    fn check(&mut self, data: i32, offset: i32) -> i32 {
        if offset >= self.m_Size {
            // It isn't technically an error to have extra data here.
            return 0;
        }
        debug_assert!(data != 0);
        let rv = self.m_Log2[(data & 0xF) as usize];
        if rv != -1 {
            return rv;
        }
        self.x_add_ambig(data, offset);
        self.x_random(data)
    }

    /// Get the encoded ambiguity data in the database format.
    fn get_ambig(&self, amb: &mut string) {
        // The decision as to whether to use the new format is based on the length of the sequence and of the regions.
        let new_format = self.m_Size > 0xFFFFFF || self.m_Regions.iter().any(|r| r.length() > 0xF);

        let num_amb = self.m_Regions.len() as i32;
        let amb_words = if new_format { 0x80000000 | (num_amb * 2) as u32 } else { num_amb as u32 };

        amb.reserve((1 + self.m_Regions.len()) * 8);
        s_append_int4(amb, amb_words as i32);

        for r in &self.m_Regions {
            if new_format {
                Self::x_pack_new_ambig(amb, r);
            } else {
                Self::x_pack_old_ambig(amb, r);
            }
        }
    }

    /// Append the encoding of `r` in the new format.
    fn x_pack_new_ambig(amb: &mut string, r: &CAmbiguousRegion) {
        let length_m1 = r.length() - 1;
        debug_assert!(r.value() <= 15);
        debug_assert!((length_m1 >> 12) == 0);
        // The first two bytes: value and length
        let ch0 = ((r.value() << 4) | (length_m1 >> 8)) as u8;
        let ch1 = (length_m1 & 0xFF) as u8;
        amb.extend_from_slice(&[ch0, ch1, 0, 0]);
        // The offset is written as a four byte integer
        s_append_int4(amb, r.offset());
    }

    /// Append the encoding of `r` in the old format.
    fn x_pack_old_ambig(amb: &mut string, r: &CAmbiguousRegion) {
        let length_m1 = r.length() - 1;
        let off = r.offset();
        debug_assert!(r.value() <= 15);
        debug_assert!((length_m1 >> 4) == 0);
        debug_assert!(off <= 0xFFFFFF);
        let ch0 = ((r.value() << 4) | length_m1) as u8;
        amb.extend_from_slice(&[ch0, (off >> 16) as u8, (off >> 8) as u8, off as u8]);
    }

    /// Append an ambiguous letter to the region list.
    fn x_add_ambig(&mut self, value: i32, offset: i32) {
        if let Some(back) = self.m_Regions.last_mut()
            && back.append(value, offset)
        {
            return;
        }
        self.m_Regions.push(CAmbiguousRegion::new(value, offset));
    }

    /// Select a random code from an ambiguity.
    fn x_random(&mut self, value: i32) -> i32 {
        // 15 represents 'any', and this is the only fast case.
        if value == 0xF {
            return (self.m_Random.get_rand() & 0x3) as i32;
        }
        if value == 0 {
            eprintln!("Error: '0' ambiguity code found, changing to 15.");
            return (self.m_Random.get_rand() & 0x3) as i32;
        }

        let bitcount = (value & 1) + ((value >> 1) & 1) + ((value >> 2) & 1) + ((value >> 3) & 1);
        // 1-bit ambiguities here are an error in this code
        debug_assert!(bitcount >= 2);
        debug_assert!(bitcount <= 3);

        let mut pick = self.m_Random.get_rand() % bitcount as u32;
        for i in 0..4 {
            // skip 0 bits in input.
            if value & (1 << i) == 0 {
                continue;
            }
            // If the bitcount is zero, this is the selected bit.
            if pick == 0 {
                return i;
            }
            pick -= 1;
        }
        // This should not be reachable.
        debug_assert!(false);
        0
    }
}

/// Build a table that maps the unambiguous codes of ncbi4na to ncbi2na; 0xFF for the others.
const fn s_build_na4_to_na2_table() -> [u8; 16] {
    let mut ctable = [0xFF; 16];
    ctable[1] = 0;
    ctable[2] = 1;
    ctable[4] = 2;
    ctable[8] = 3;
    ctable
}

/// `WriteDB_Ncbi4naToBinary(ncbi4na, byte_length, base_length, seq, amb)`: build blast db nucleotide format from NCBI4NA
/// data in memory.
pub fn write_db_ncbi4na_to_binary_mem(ncbi4na: &[u8], base_length: i32, seq: &mut string, amb: &mut string) {
    // Build the conversion table
    static ctable: [u8; 16] = s_build_na4_to_na2_table();

    // Build the ambiguity data and the sequence
    let inp_bytes = s_divide_round_up(base_length, 2);
    let blast_bytes = base_length / 4 + 1;
    let remainder = base_length & 3; // number of bases in last byte
    let last_byte = (blast_bytes - 1) as usize;

    let mut ambiguities = CAmbigDataBuilder::new(base_length);

    if inp_bytes != ncbi4na.len() as i32 {
        crate::corelib::ncbistre::CNcbiOstream::cout().write(format!("ib={},n4sz={}\n", inp_bytes, ncbi4na.len()));
        crate::corelib::ncbistre::CNcbiOstream::cout().flush();
    }
    debug_assert!(inp_bytes == ncbi4na.len() as i32);

    seq.resize(blast_bytes as usize, 0);

    // 4na data in low half of byte; the first letter is in the high half
    for i in 0..inp_bytes {
        let inp = ncbi4na[i as usize];
        let mut b1 = inp >> 4;
        let mut b2 = inp & 0xF;

        let c1 = ctable[b1 as usize];
        let c2 = ctable[b2 as usize];

        let mut half = 0u8;
        if ((c1 | c2) & 0x80) == 0 {
            half = (c1 << 2) | c2;
        } else {
            // Convert '0' to 'N'
            if b1 == 0 {
                b1 = 0xF;
            }
            if b2 == 0 && (i * 2 + 1) < base_length {
                b2 = 0xF;
            }
            half |= (ambiguities.check(b1 as i32, i * 2) << 2) as u8;
            half |= ambiguities.check(b2 as i32, i * 2 + 1) as u8;
        }

        // Write to first or second half of byte
        seq[(i / 2) as usize] |= if i & 1 != 0 { half } else { half << 4 };
    }

    seq[last_byte] &= 255 - 3;
    seq[last_byte] |= remainder as u8;

    ambiguities.get_ambig(amb);
}

/// Build blast db nucleotide format from Ncbi4na Seq-inst.
pub fn write_db_ncbi4na_to_binary(seqinst: &CSeq_inst, na4: &[u8], seq: &mut string, amb: &mut string) {
    write_db_ncbi4na_to_binary_mem(na4, seqinst.length.unwrap() as i32, seq, amb);
}

/// Build blast db protein format from Stdaa protein Seq-inst.
pub fn write_db_stdaa_to_binary(si: &CSeq_inst, v: &[u8], seq: &mut string) {
    debug_assert!(si.length.unwrap() as usize == v.len());
    seq.clear();
    seq.extend_from_slice(v);
}

/// Build blast db protein format from Eaa protein Seq-inst.
pub fn write_db_eaa_to_binary(si: &CSeq_inst, v: &string, seq: &mut string) -> Result<(), CException> {
    debug_assert!(si.length.unwrap() as usize == v.len());
    CSeqConvert::convert(v, CSeqUtil::e_Ncbieaa, 0, v.len() as TSeqPos, seq, CSeqUtil::e_Ncbistdaa)?;
    Ok(())
}

/// Build blast db protein format from Iupacaa protein Seq-inst.
pub fn write_db_iupacaa_to_binary(si: &CSeq_inst, v: &string, seq: &mut string) -> Result<(), CException> {
    debug_assert!(si.length.unwrap() as usize == v.len());
    CSeqConvert::convert(v, CSeqUtil::e_Iupacaa, 0, v.len() as TSeqPos, seq, CSeqUtil::e_Ncbistdaa)?;
    Ok(())
}

/// Build blast db nucleotide format from Ncbi2na Seq-inst.
pub fn write_db_ncbi2na_to_binary(si: &CSeq_inst, v: &[u8], seq: &mut string) {
    let base_length = si.length.unwrap() as i32;
    let data_bytes = s_divide_round_up(base_length, 4);
    let blast_bytes = base_length / 4 + 1;
    let remainder = base_length & 3;
    let last_byte = (blast_bytes - 1) as usize;

    debug_assert!(data_bytes == v.len() as i32);

    seq.clear();
    seq.reserve(blast_bytes as usize);
    seq.extend_from_slice(&v[..data_bytes as usize]);
    seq.resize(blast_bytes as usize, 0);

    seq[last_byte] &= 255 - 3;
    seq[last_byte] |= remainder as u8;
}

/// Build blast db nucleotide format from Iupacna Seq-inst.
pub fn write_db_iupacna_to_binary(si: &CSeq_inst, v: &string, seq: &mut string, amb: &mut string) -> Result<(), CException> {
    debug_assert!(si.length.unwrap() as usize == v.len());

    // Convert to intermediate 4na format
    let mut tmp = string::new();
    CSeqConvert::convert(v, CSeqUtil::e_Iupacna, 0, v.len() as TSeqPos, &mut tmp, CSeqUtil::e_Ncbi4na)?;
    write_db_ncbi4na_to_binary_mem(&tmp, si.length.unwrap() as i32, seq, amb);
    Ok(())
}
