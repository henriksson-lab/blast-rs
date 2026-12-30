//! objtools/blast/seqdb_reader/impl/seqdbvol: one volume of a database.
//!
//! The overloads that take a `CObjectIStreamAsnBinary` to use again are not here, since a stream
//! costs nothing to make in Rust. Headers are cached in the main thread only, as in the original.
use super::super::seqdb::TSequenceRanges;
use super::super::seqdbblob::CBlastDbBlob;
use super::super::seqdbcommon::*;
use super::seqdbatlas::{CSeqDBAtlas, CSeqDBFileMemMap, TIndx};
use super::seqdbcol::CSeqDBColumn;
use super::seqdbfile::{CSeqDBHdrFile, CSeqDBIdxFile, CSeqDBSeqFile, s_damaged};
use super::seqdbgeneral::*;
use super::seqdbisam::CSeqDBIsam;
use super::seqdbtax::CSeqDBTaxInfo;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::CFile;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::{NStr, find};
use crate::corelib::ncbithr::CThread;
use crate::corelib::{NPOS, string};
use crate::objects::seqloc::seq_id::E_SIC;
use crate::objects::*;
use crate::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use crate::serial::objostrasnb::CObjectOStreamAsnBinary;
use crate::{NCBI_THROW, STR};
use std::cell::{Cell, UnsafeCell};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicBool, Ordering::*};
use std::sync::{Arc, Mutex, OnceLock};

pub const INVALID_GI: TGi = -1;

/// Index of OIDs to GIs.
struct CSeqDBGiIndex {
    m_lease: CSeqDBFileMemMap,
    m_size: i32,
    m_num_oids: i32,
}

impl CSeqDBGiIndex {
    fn new(atlas: &'static CSeqDBAtlas, dbname: &string, prot_nucl: u8) -> Result<Self, CException> {
        let mut g = CSeqDBGiIndex { m_lease: CSeqDBFileMemMap::new(atlas), m_size: 0, m_num_oids: 0 };
        g.m_lease.init(&STR!(dbname, ".", [prot_nucl], "og"))?;
        // The original reads these at the first lookup.
        unsafe {
            let data = g.m_lease.get_file_data_ptr(0);
            g.m_size = seq_db_get_std_ord(data.add(8) as *const i32);
            g.m_num_oids = seq_db_get_std_ord(data.add(12) as *const i32);
        }
        Ok(g)
    }

    fn index_exists(name: &string, prot_nucl: u8) -> bool {
        CFile::new(&STR!(name, ".", [prot_nucl], "og")).exists()
    }

    /// Get the GI of an oid.
    unsafe fn get_seq_gi(&self, oid: TOid) -> TGi {
        if oid >= self.m_num_oids || oid < 0 {
            return INVALID_GI;
        }

        let offset = (oid * self.m_size + 32) as TIndx;

        let data = self.m_lease.get_file_data_ptr(offset);
        seq_db_get_std_ord(data as *const u32) as TGi
    }
}

/// Range type to simplify interfaces.
pub type TRangeList = BTreeSet<(i32, i32)>;

/// Cached ranges of one sequence.
#[derive(Default)]
struct CSeqDBRangeList {
    m_ranges: TRangeList,
    /// True if caching of sequence data is required for this sequence.
    m_cache_data: bool,
}

impl CSeqDBRangeList {
    fn set_ranges(&mut self, offset_ranges: &TRangeList, append_ranges: bool, cache_data: bool) {
        if append_ranges {
            self.m_ranges.extend(offset_ranges);
        } else {
            self.m_ranges = offset_ranges.clone();
        }
        // Note that actual caching is not implemented in the original.
        self.m_cache_data = cache_data;
    }

    /// Sequences shorter than this will not use ranges in any case.
    const fn immediate_length() -> i32 {
        10240
    }
}

/// An ISAM file that is closed when its last user returns it.
struct SIsamFile {
    isam: Option<Box<CSeqDBIsam>>,
    count: i32,
}

/// `x_OpenPigFile` and `x_UnleasePigFile`, and those of the other files.
macro_rules! DEFINE_ISAM_FILE {
    ($open:ident, $unlease:ident, $isam:ident, |$s:ident| $make:expr) => {
        /// Opens the file or adds a reference; the result is valid until it is given back.
        unsafe fn $open(&self) -> Result<Option<&CSeqDBIsam>, CException> {
            let mut m = self.$isam.lock().unwrap_or_else(|e| e.into_inner());
            if m.isam.is_some() {
                m.count += 1;
            } else {
                let $s = self;
                m.isam = $make;
                m.count = 1;
            }
            Ok(m.isam.as_ref().map(|i| &*(&**i as *const CSeqDBIsam)))
        }

        fn $unlease(&self) {
            let mut m = self.$isam.lock().unwrap_or_else(|e| e.into_inner());
            if m.isam.is_some() {
                m.count -= 1;
                if m.count == 0 {
                    m.isam = None;
                }
            }
        }
    };
}

type TDeflineCacheItem = (Option<Arc<CBlast_def_line_set>>, bool);

/// Members that change while the database is opened, in one thread, or that only the main
/// thread uses.
struct SVolData {
    /// The user's GI list; reset if the volumes' own lists do all that is needed.
    m_user_gi_list: Option<Arc<CSeqDBGiList>>,
    m_negative_list: Option<Arc<CSeqDBNegativeList>>,
    m_volume_gi_lists: Vec<Arc<CSeqDBGiList>>,
    m_mem_bit: i32,
    m_oid_mask_type: i32,
    m_tax_cache: CSeqDBIntCache<Option<CSeqdesc>>,
    m_defline_cache: CSeqDBIntCache<TDeflineCacheItem>,
}

/// One volume of a database. Several can be used together, by a `CSeqDBVolSet`.
pub struct CSeqDBVol {
    m_atlas: &'static CSeqDBAtlas,
    m_is_aa: bool,
    m_vol_name: string,
    m_has_gis: Cell<bool>,

    m_idx: CSeqDBIdxFile,
    m_seq: UnsafeCell<Option<CSeqDBSeqFile>>,
    m_hdr: UnsafeCell<Option<CSeqDBHdrFile>>,

    m_isam_pig: Mutex<SIsamFile>,
    m_isam_gi: Mutex<SIsamFile>,
    m_isam_str: Mutex<SIsamFile>,
    m_isam_ti: Mutex<SIsamFile>,
    m_isam_hash: UnsafeCell<Option<CSeqDBIsam>>,
    m_gi_index: UnsafeCell<Option<CSeqDBGiIndex>>,

    d: UnsafeCell<SVolData>,
    /// Cached/partial sequence range lists of OIDs.
    m_range_cache: Mutex<BTreeMap<i32, CSeqDBRangeList>>,

    /// Starting OID of this volume, and the one after the last.
    m_vol_start: i32,
    m_vol_end: i32,

    m_seq_file_opened: AtomicBool,
    m_hdr_file_opened: AtomicBool,
    m_hash_file_opened: AtomicBool,
    m_oid_file_opened: AtomicBool,
    m_mtx_seq: Mutex<()>,
    m_mtx_hdr: Mutex<()>,

    /// Set of columns defined for this volume.
    m_columns: OnceLock<Vec<CSeqDBColumn>>,
}
unsafe impl Send for CSeqDBVol {}
unsafe impl Sync for CSeqDBVol {}

// ---------------------------------------------------------------- nucleotide tables

/// Two bases of the first index to two bytes of ncbi4na.
static s_SeqDBMapNA2ToNA4Table: [u8; 512] = {
    // for bases    A     C     G     T, second one in the low half
    const convert: [u8; 16] = [
        0x11, 0x12, 0x14, 0x18, // AA AC AG AT
        0x21, 0x22, 0x24, 0x28, // CA CC CG CT
        0x41, 0x42, 0x44, 0x48, // GA GC GG GT
        0x81, 0x82, 0x84, 0x88, // TA TC TG TT
    ];
    let mut translated = [0; 512];
    let mut index = 0;
    while index < 256 {
        translated[index * 2] = convert[index / 16];
        translated[index * 2 + 1] = convert[index % 16];
        index += 1;
    }
    translated
};

/// Convert sequence data from ncbi2na to ncbi4na.
unsafe fn s_seq_db_map_na2_to_na4(buf2bit: *const u8, buf4bit: &mut Vec<u8>, base_length: i32) {
    let expanded = &s_SeqDBMapNA2ToNA4Table;

    let estimated_length = (base_length + 1) / 2;
    buf4bit.clear();
    buf4bit.reserve(estimated_length as usize);

    let inp_chars = base_length / 4;

    for i in 0..inp_chars {
        let inp_char = *buf2bit.offset(i as isize) as usize;

        buf4bit.push(expanded[inp_char * 2]);
        buf4bit.push(expanded[inp_char * 2 + 1]);
    }

    let bases_remain = base_length - (inp_chars * 4);

    if bases_remain != 0 {
        let remainder_bits = 2 * bases_remain;
        let remainder_mask = 0xFFu8 << (8 - remainder_bits);
        let last_masked = (*buf2bit.offset(inp_chars as isize) & remainder_mask) as usize;

        buf4bit.push(expanded[last_masked * 2]);

        if bases_remain > 2 {
            buf4bit.push(expanded[last_masked * 2 + 1]);
        }
    }

    debug_assert!(estimated_length == buf4bit.len() as i32);
}

/// Four bases to four bytes of ncbi8na.
static s_SeqDBMapNA2ToNA8Table: [u8; 1024] = {
    let mut translated = [0; 1024];
    let mut i = 0;
    while i < 256 {
        translated[i * 4] = 1 << ((i >> 6) & 0x3);
        translated[i * 4 + 1] = 1 << ((i >> 4) & 0x3);
        translated[i * 4 + 2] = 1 << ((i >> 2) & 0x3);
        translated[i * 4 + 3] = 1 << (i & 0x3);
        i += 1;
    }
    translated
};

/// Convert sequence data from ncbi2na to ncbi8na: the range's bases, to the same positions.
unsafe fn s_seq_db_map_na2_to_na8(buf2bit: *const u8, buf8bit: *mut u8, range: &SSeqDBSlice) {
    // The design of this function assumes that the whole bytes are most of the work.
    let expanded = &s_SeqDBMapNA2ToNA8Table;
    let input = |p: i32| *buf2bit.offset(p as isize) as usize * 4;

    let mut pos = range.begin as isize;

    let input_chars_begin = range.begin / 4;
    let input_chars_end = (range.end + 3) / 4;

    let whole_chars_begin = (range.begin + 3) / 4;
    let whole_chars_end = range.end / 4;

    let mut p = input_chars_begin;

    if p < whole_chars_begin {
        let table_offset = input(input_chars_begin);

        let mut endpt = (input_chars_begin + 1) * 4;

        if endpt > range.end {
            endpt = range.end;
        }

        for k in range.begin..endpt {
            debug_assert!(k & 0x3 != 0);
            *buf8bit.wrapping_offset(pos) = expanded[table_offset + (k & 0x3) as usize];
            pos += 1;
        }
    }

    p = whole_chars_begin;

    while p < whole_chars_end {
        let table_offset = input(p);
        std::ptr::copy_nonoverlapping(expanded.as_ptr().add(table_offset), buf8bit.wrapping_offset(pos), 4);
        pos += 4;
        p += 1;
    }

    if p < input_chars_end {
        let table_offset = input(p);

        let remains = range.end & 0x3;
        debug_assert!(remains != 0);

        for k in 0..remains as usize {
            *buf8bit.wrapping_offset(pos) = expanded[table_offset + k];
            pos += 1;
        }
    }
}

/// ncbina8 to blastna8.
pub static SeqDB_ncbina8_to_blastna8: [u8; 16] = [
    15, // Gap, 0
    0,  // A,   1
    1,  // C,   2
    6,  // M,   3
    2,  // G,   4
    4,  // R,   5
    9,  // S,   6
    13, // V,   7
    3,  // T,   8
    8,  // W,   9
    5,  // Y,  10
    12, // H,  11
    7,  // K,  12
    11, // D,  13
    10, // B,  14
    14, // N,  15
];

/// Convert sequence data from ncbi8na to blastna8, in place.
unsafe fn s_seq_db_map_ncbi_na8_to_blast_na8(buf: *mut u8, range: &SSeqDBSlice) {
    for i in range.begin..range.end {
        let p = buf.wrapping_offset(i as isize);
        *p = SeqDB_ncbina8_to_blastna8[(*p & 0xF) as usize];
    }
}

// Ambiguities. In the new format each takes two numbers, the second one being the position.

/// Get length of ambiguous region (new version).
fn s_res_len_new(ambchars: &[i32], i: u32) -> u32 {
    (ambchars[i as usize] >> 16) as u32 & 0xFFF
}

/// Get position of ambiguous region (new version).
fn s_res_pos_new(ambchars: &[i32], i: u32) -> u32 {
    ambchars[i as usize + 1] as u32
}

/// Get residue value (old or new version).
fn s_res_val(ambchars: &[i32], i: u32) -> u32 {
    (ambchars[i as usize] >> 28) as u32 & 0xF
}

/// Get length of ambiguous region (old version).
fn s_res_len_old(ambchars: &[i32], i: u32) -> u32 {
    (ambchars[i as usize] >> 24) as u32 & 0xF
}

/// Get position of ambiguous region (old version).
fn s_res_pos_old(ambchars: &[i32], i: u32) -> u32 {
    ambchars[i as usize] as u32 & 0xFFFFFF // RES_OFFSET
}

/// Put ambiguities into ncbi4na data.
fn s_seq_db_rebuild_dna_na4(buf4bit: &mut [u8], amb_chars: &[i32]) {
    if amb_chars.is_empty() {
        return;
    }

    // Number of ambiguities.
    let mut amb_num = amb_chars[0] as u32;

    // Check if highest order bit is set.
    let new_format = (amb_num & 0x80000000) != 0;

    if new_format {
        amb_num &= 0x7FFFFFFF;
    }

    let mut i = 1;
    while i < amb_num + 1 {
        let char_r = s_res_val(amb_chars, i) as u8;
        let row_len;
        let position;

        if new_format {
            row_len = s_res_len_new(amb_chars, i) as i32;
            position = s_res_pos_new(amb_chars, i) as i32;
        } else {
            row_len = s_res_len_old(amb_chars, i) as i32;
            position = s_res_pos_old(amb_chars, i) as i32;
        }

        let pos = position / 2;
        let mut rem = position & 1; // 0 or 1
        let char_l = char_r << 4;

        let mut index = pos as usize;

        // This could be made slightly faster for long runs.
        for _ in 0..=row_len {
            if index >= buf4bit.len() {
                // damaged data; the original writes there
                return;
            }
            if rem == 0 {
                buf4bit[index] = (buf4bit[index] & 0x0F) + char_l;
                rem = 1;
            } else {
                buf4bit[index] = (buf4bit[index] & 0xF0) + char_r;
                rem = 0;
                index += 1;
            }
        }

        if new_format {
            // for new format we have 8 bytes for each element.
            i += 1;
        }
        i += 1;
    }
}

/// Put ambiguities into ncbi8na data, as far as they are in the region.
unsafe fn s_seq_db_rebuild_dna_na8(seq: *mut u8, amb_chars: &[i32], region: &SSeqDBSlice) {
    if amb_chars.is_empty() || seq.is_null() {
        return;
    }

    let mut amb_num = amb_chars[0] as u32;
    let new_format = (amb_num & 0x80000000) != 0;

    if new_format {
        amb_num &= 0x7FFFFFFF;
    }

    let mut i = 1;
    while i < amb_num + 1 {
        let trans_ch = s_res_val(amb_chars, i) as u8;
        let row_len;
        let mut position;

        if new_format {
            row_len = s_res_len_new(amb_chars, i) as i32 + 1;
            position = s_res_pos_new(amb_chars, i) as i32;
        } else {
            row_len = s_res_len_old(amb_chars, i) as i32 + 1;
            position = s_res_pos_old(amb_chars, i) as i32;
        }

        i += 1;
        if new_format {
            i += 1;
        }

        if position + row_len <= region.begin {
            continue;
        }

        if position >= region.end {
            break;
        }

        for _ in 0..row_len {
            if position >= region.begin && position < region.end {
                *seq.wrapping_offset(position as isize) = trans_ch;
            }
            position += 1;
        }
    }
}

/// Add sequence data to a protein Seq-inst.
unsafe fn s_seq_db_write_seq_data_prot(seqinst: &mut CSeq_inst, seq_buffer: *const u8, length: i32) {
    // stuff - ncbistdaa
    // mol = aa
    let aa_data = std::slice::from_raw_parts(seq_buffer, length as usize).to_vec();

    seqinst.seq_data = Some(CSeq_data::e_Ncbistdaa(CNCBIstdaa(aa_data)));
    seqinst.mol = CSeq_inst::eMol_aa;
}

/// Add sequence data without ambiguities to a nucleotide Seq-inst.
unsafe fn s_seq_db_write_seq_data_nucl(seqinst: &mut CSeq_inst, seq_buffer: *const u8, length: i32) {
    let whole_bytes = (length / 4) as usize;
    let partial_byte = (length & 0x3) != 0;

    let mut na_data = std::slice::from_raw_parts(seq_buffer, whole_bytes).to_vec();

    if partial_byte {
        na_data.push(*seq_buffer.add(whole_bytes) & (0xFF - 0x03));
    }

    seqinst.seq_data = Some(CSeq_data::e_Ncbi2na(CNCBI2na(na_data)));
    seqinst.mol = CSeq_inst::eMol_na;
}

/// Add sequence data with ambiguities to a nucleotide Seq-inst.
unsafe fn s_seq_db_write_seq_data_nucl_amb(seqinst: &mut CSeq_inst, seq_buffer: *const u8, length: i32, amb_chars: &[i32]) {
    let mut buffer_4na = Vec::new();
    s_seq_db_map_na2_to_na4(seq_buffer, &mut buffer_4na, length); // length is not /4 here
    s_seq_db_rebuild_dna_na4(&mut buffer_4na, amb_chars);

    seqinst.seq_data = Some(CSeq_data::e_Ncbi4na(CNCBI4na(buffer_4na)));
    seqinst.mol = CSeq_inst::eMol_na;
}

/// Combine the titles of all deflines, with the Seq-ids of all but the first.
fn s_get_bioseq_title(deflines: &CBlast_def_line_set) -> string {
    let mut title = string::new();
    let mut first_defline = true;

    for defline in deflines.iter() {
        if !title.is_empty() {
            title.push(b' ');
        }

        let mut wrote_seqids = false;

        if !first_defline {
            let mut first_seqid = true;

            for seqit in &defline.seqid {
                title.push(if first_seqid { b'>' } else { b'|' });

                seqit.write_as_fasta(&mut title);

                first_seqid = false;
                wrote_seqids = true;
            }
        }

        // Omit seqids from first defline
        first_defline = false;

        if let Some(t) = &defline.title {
            if wrote_seqids {
                title.push(b' ');
            }
            title.extend_from_slice(t);
        }
    }
    title
}

/// Search for a Seq-id in a list.
fn s_seq_db_seq_id_in(seqids: &[CSeq_id], target: &CSeq_id) -> bool {
    for iter in seqids {
        match iter.compare(target) {
            E_SIC::e_YES => return true,
            E_SIC::e_NO => return false,
            _ => {}
        }
    }

    false
}

/// Convert an octet string sequence to a defline set.
fn s_oss_to_defline(oss: &[Vec<u8>]) -> Result<CBlast_def_line_set, CException> {
    let data;
    let data = if oss.len() == 1 {
        &oss[0]
    } else {
        // Combine all of the pieces.
        data = oss.concat();
        &data
    };

    CObjectIStreamAsnBinary::new(data, eFNP_Default).read()
}

/// `CSeqDB::ExtractBlastDefline(bioseq)`: get the deflines that `CSeqDBVol::get_bioseq` stored in
/// a Bioseq's descriptions.
pub fn extract_blast_defline(descr: Option<&CSeq_descr>) -> Result<Option<CBlast_def_line_set>, CException> {
    let Some(desc_list) = descr else {
        return Ok(None);
    };
    for iter in desc_list.iter() {
        let CSeqdesc::e_User(uobj) = iter else {
            continue;
        };
        if matches!(&uobj.type_, CObject_id::e_Str(s) if s == kAsnDeflineObjLabel) {
            debug_assert!(!uobj.data.is_empty());

            if let Some(CUser_field_C_Data::e_Oss(oss)) = uobj.data.first().map(|usf| &usf.data) {
                // only one user field
                return s_oss_to_defline(oss).map(Some);
            }
        }
    }
    Ok(None)
}

/// Overwrite the masked parts of a sequence, as far as they are in the range.
unsafe fn s_seq_db_mask_sequence(seq: *mut u8, masks: Option<&TSequenceRanges>, mask_letter: u8, range: &SSeqDBSlice) {
    let Some(masks) = masks else {
        return;
    };
    if masks.empty() {
        return;
    }

    let mut i = 0;
    let begin = range.begin as u32;
    let end = range.end as u32;

    while i < masks.size() && masks.at(i).second <= begin {
        i += 1;
    }

    while i < masks.size() && masks.at(i).first < end {
        for j in masks.at(i).first.max(begin)..masks.at(i).second.min(end) {
            *seq.wrapping_offset(j as isize) = mask_letter;
        }
        i += 1;
    }
}

/// Unpack nucleotide data as it is in the files of a database to ncbi8na.
pub fn seq_db_unpack_ambiguities(sequence: &[u8], ambiguities: &[u8], result: &mut string) -> Result<(), CException> {
    result.clear();

    // The code in this block is derived from x_GetSequence().
    if sequence.is_empty() {
        NCBI_THROW!(CSeqDBException, eFileErr, "Error: packed sequence data is not valid.");
    }

    // The last byte has the number of bases in itself.
    let whole_bytes = sequence.len() as i32 - 1;
    let remainder = (sequence[whole_bytes as usize] & 3) as i32;
    let base_length = (whole_bytes * 4) + remainder;

    if base_length == 0 {
        return Ok(());
    }

    // The code in this block is derived from x_GetAmbChar().
    let ambchars: Vec<i32> = ambiguities.chunks_exact(4).map(|c| i32::from_be_bytes(c.try_into().unwrap())).collect();

    // Combine and translate to 8 bits per base.
    let range = SSeqDBSlice { begin: 0, end: base_length };
    result.resize(base_length as usize, 0);

    unsafe {
        s_seq_db_map_na2_to_na8(sequence.as_ptr(), result.as_mut_ptr(), &range);
        s_seq_db_rebuild_dna_na8(result.as_mut_ptr(), &ambchars, &range);
    }
    Ok(())
}

/// Returns true if the defline has one of the user's taxonomy ids.
fn s_include_defline_taxid(def: &CBlast_def_line, user_tax_ids: &BTreeSet<TTaxId>) -> bool {
    let mut tax_ids = TTaxIds::new();
    if let Some(taxid) = def.taxid {
        tax_ids.insert(taxid);
    }
    if let Some(leaf_ids) = &def.links {
        tax_ids.extend(leaf_ids);
    }

    if user_tax_ids.len() > tax_ids.len() {
        tax_ids.iter().any(|t| user_tax_ids.contains(t))
    } else {
        user_tax_ids.iter().any(|t| tax_ids.contains(t))
    }
}

/// Returns false if a mask leaves out this kind of defline.
fn s_include_defline_mask_filter(def: &CBlast_def_line, mask: i32) -> bool {
    for seqid in &def.seqid {
        if mask & fExcludeModel != 0 {
            if seqid.identify(CSeq_id::fParse_AnyRaw | CSeq_id::fParse_AnyLocal) & CSeq_id::fAcc_predicted != 0 {
                return false;
            }
        }
    }
    true
}

/// Returns true if the defline has a taxonomy id that the user did not exclude.
fn s_include_defline_negative_taxid(def: &CBlast_def_line, user_tax_ids: &BTreeSet<TTaxId>) -> bool {
    let taxid_set = def.get_tax_ids();
    if taxid_set.len() > user_tax_ids.len() {
        return true;
    }

    taxid_set.iter().any(|t| !user_tax_ids.contains(t))
}

fn s_seq_db_fits_in_four(id: i64) -> Result<(), CException> {
    if id >= (1i64 << 32) {
        NCBI_THROW!(CSeqDBException, eArgErr, "ID overflows range of specified type.");
    }
    Ok(())
}

impl CSeqDBVol {
    /// Opens the volume's index file; the others are opened when needed. `prot_nucl` is 'p', 'n',
    /// or '-' to try both.
    pub unsafe fn new(
        atlas: &'static CSeqDBAtlas,
        name: &string,
        prot_nucl: u8,
        user_list: Option<&Arc<CSeqDBGiList>>,
        neg_list: Option<&Arc<CSeqDBNegativeList>>,
        vol_start: i32,
    ) -> Result<Self, CException> {
        let isam = || Mutex::new(SIsamFile { isam: None, count: 0 });
        let m_idx = CSeqDBIdxFile::new(atlas, name, prot_nucl)?;
        // ISAM files must be opened as needed.
        Ok(CSeqDBVol {
            m_atlas: atlas,
            m_is_aa: prot_nucl == b'p',
            m_vol_name: name.clone(),
            m_has_gis: Cell::new(true),
            m_vol_start: vol_start,
            m_vol_end: vol_start + m_idx.get_num_oids(),
            m_idx,
            m_seq: UnsafeCell::new(None),
            m_hdr: UnsafeCell::new(None),
            m_isam_pig: isam(),
            m_isam_gi: isam(),
            m_isam_str: isam(),
            m_isam_ti: isam(),
            m_isam_hash: UnsafeCell::new(None),
            m_gi_index: UnsafeCell::new(None),
            d: UnsafeCell::new(SVolData {
                m_oid_mask_type: user_list.map_or(0, |l| l.get_mask_opts() as i32),
                m_user_gi_list: user_list.cloned(),
                m_negative_list: neg_list.cloned(),
                m_volume_gi_lists: Vec::new(),
                m_mem_bit: 0,
                m_tax_cache: CSeqDBIntCache::new(256),
                m_defline_cache: CSeqDBIntCache::new(256),
            }),
            m_range_cache: Mutex::new(BTreeMap::new()),
            m_seq_file_opened: AtomicBool::new(false),
            m_hdr_file_opened: AtomicBool::new(false),
            m_hash_file_opened: AtomicBool::new(false),
            m_oid_file_opened: AtomicBool::new(false),
            m_mtx_seq: Mutex::new(()),
            m_mtx_hdr: Mutex::new(()),
            m_columns: OnceLock::new(),
        })
    }

    fn m(&self) -> &mut SVolData {
        unsafe { &mut *self.d.get() }
    }

    fn x_prot_nucl(&self) -> u8 {
        if self.m_is_aa { b'p' } else { b'n' }
    }

    /// Open sequence file.
    pub fn open_seq_file(&self) -> Result<(), CException> {
        if !self.m_seq_file_opened.load(Acquire) { self.x_open_seq_file() } else { Ok(()) }
    }

    fn x_open_seq_file(&self) -> Result<(), CException> {
        let _guard = self.m_mtx_seq.lock().unwrap_or_else(|e| e.into_inner());
        if !self.m_seq_file_opened.load(Relaxed) && self.m_idx.get_num_oids() != 0 {
            unsafe { *self.m_seq.get() = Some(CSeqDBSeqFile::new(self.m_atlas, &self.m_vol_name, self.x_prot_nucl())?) };
        }
        self.m_seq_file_opened.store(true, Release);
        Ok(())
    }

    /// `*m_Seq`
    fn x_seq(&self) -> Result<&CSeqDBSeqFile, CException> {
        deref(unsafe { (*self.m_seq.get()).as_ref() })
    }

    /// The offsets of a sequence have to be in the sequence file. In that of proteins, there is a null before each.
    #[inline]
    fn x_check_seq_range(&self, start: TIndx, end: TIndx) -> Result<(), CException> {
        let seq = self.x_seq()?;
        if start >= self.m_is_aa as TIndx && end <= seq.m_file.get_file_length() { Ok(()) } else { Err(s_damaged(&seq.m_file_name)) }
    }

    fn x_open_hdr_file(&self) -> Result<(), CException> {
        let _guard = self.m_mtx_hdr.lock().unwrap_or_else(|e| e.into_inner());
        if !self.m_hdr_file_opened.load(Relaxed) && self.m_idx.get_num_oids() != 0 {
            unsafe { *self.m_hdr.get() = Some(CSeqDBHdrFile::new(self.m_atlas, &self.m_vol_name, self.x_prot_nucl())?) };
        }
        self.m_hdr_file_opened.store(true, Release);
        Ok(())
    }

    /// Opens an ISAM file if there is one.
    unsafe fn x_new_isam(&self, file_ext_char: u8, ident_type: ESeqDBIdType) -> Result<Option<Box<CSeqDBIsam>>, CException> {
        if CSeqDBIsam::index_exists(&self.m_vol_name, self.x_prot_nucl(), file_ext_char)? && self.m_idx.get_num_oids() != 0 {
            return Ok(Some(Box::new(CSeqDBIsam::new(self.m_atlas, &self.m_vol_name, self.x_prot_nucl(), file_ext_char, ident_type)?)));
        }
        Ok(None)
    }

    DEFINE_ISAM_FILE!(x_open_pig_file, x_unlease_pig_file, m_isam_pig, |s| s.x_new_isam(b'p', ePigId)?);
    DEFINE_ISAM_FILE!(x_open_str_file, x_unlease_str_file, m_isam_str, |s| s.x_new_isam(b's', eStringId)?);
    DEFINE_ISAM_FILE!(x_open_ti_file, x_unlease_ti_file, m_isam_ti, |s| s.x_new_isam(b't', eTiId)?);
    DEFINE_ISAM_FILE!(x_open_gi_file, x_unlease_gi_file, m_isam_gi, |s| {
        if s.m_idx.get_num_oids() != 0 && s.m_has_gis.get() {
            match CSeqDBIsam::new(s.m_atlas, &s.m_vol_name, s.x_prot_nucl(), b'n', eGiId) {
                Ok(isam) => Some(Box::new(isam)),
                Err(_) => {
                    s.m_has_gis.set(false);
                    None
                }
            }
        } else {
            None
        }
    });

    unsafe fn x_open_hash_file(&self) -> Result<(), CException> {
        static MTX: Mutex<()> = Mutex::new(());
        let _guard = MTX.lock().unwrap_or_else(|e| e.into_inner());
        if !self.m_hash_file_opened.load(Relaxed) {
            *self.m_isam_hash.get() = self.x_new_isam(b'h', eHashId)?.map(|b| *b);
        }
        self.m_hash_file_opened.store(true, Release);
        Ok(())
    }

    fn x_open_oid_file(&self) -> Result<(), CException> {
        static MTX: Mutex<()> = Mutex::new(());
        let _guard = MTX.lock().unwrap_or_else(|e| e.into_inner());
        if !self.m_oid_file_opened.load(Relaxed)
            && CSeqDBGiIndex::index_exists(&self.m_vol_name, self.x_prot_nucl())
            && self.m_idx.get_num_oids() != 0
        {
            unsafe { *self.m_gi_index.get() = Some(CSeqDBGiIndex::new(self.m_atlas, &self.m_vol_name, self.x_prot_nucl())?) };
        }
        self.m_oid_file_opened.store(true, Release);
        Ok(())
    }

    /// Returns 'p' for protein databases, or 'n' for nucleotide.
    pub fn get_seq_type(&self) -> u8 {
        self.m_idx.get_seq_type()
    }

    /// Name of the LMDB file of a version 5 database, or empty.
    pub fn get_lmdb_file_name(&self) -> &string {
        self.m_idx.get_lmdb_file_name()
    }

    /// Get the volume name: path without extension.
    pub fn get_vol_name(&self) -> &string {
        &self.m_vol_name
    }

    pub fn get_seq_length_prot(&self, oid: i32) -> Result<i32, CException> {
        let (mut start_offset, mut end_offset) = (0, 0);

        unsafe { self.m_idx.get_seq_start_end(oid, &mut start_offset, &mut end_offset)? };

        debug_assert!(b'p' == self.m_idx.get_seq_type());

        // Subtract one, for the inter-sequence null.
        Ok((end_offset - start_offset - 1) as i32)
    }

    /// Get the exact length of a nucleotide sequence, which takes a look at the sequence file.
    pub fn get_seq_length_exact(&self, oid: i32) -> Result<i32, CException> {
        let (mut start_offset, mut end_offset) = (0, 0);

        self.open_seq_file()?;

        unsafe { self.m_idx.get_seq_start_end(oid, &mut start_offset, &mut end_offset)? };

        debug_assert!(self.m_idx.get_seq_type() == b'n');

        self.x_check_seq_range(start_offset, end_offset)?;

        let whole_bytes = (end_offset - start_offset - 1) as i32;

        // Get last byte of the sequence, which has its number of bases.
        let mut amb_char = 0u8;

        unsafe { self.x_seq()?.read_bytes(&mut amb_char, end_offset - 1, end_offset)? };

        let remainder = (amb_char & 3) as i32;
        Ok((whole_bytes * 4) + remainder)
    }

    /// Get a length of a nucleotide sequence that is off by at most 3, from the index only.
    pub fn get_seq_length_approx(&self, oid: i32) -> Result<i32, CException> {
        let (mut start_offset, mut end_offset) = (0, 0);

        unsafe { self.m_idx.get_seq_start_end(oid, &mut start_offset, &mut end_offset)? };

        debug_assert!(self.m_idx.get_seq_type() == b'n');

        let whole_bytes = (end_offset - start_offset - 1) as i32;

        // Same principle as below - but use lower bits of oid instead of
        // fetching the actual last byte. this should correct for bias,
        // unless sequence length modulo 4 has a significant bias, which
        // seems very unlikely to me.
        Ok((whole_bytes * 4) + (oid & 0x03))
    }

    /// Get filtered deflines, with the one of the preferred GI or Seq-id first.
    fn x_get_tax_defline(&self, oid: i32, preferred_gi: TGi, preferred_seqid: Option<&CSeq_id>) -> Result<Option<Arc<CBlast_def_line_set>>, CException> {
        // 1. read a defline set w/ gethdr, filtering by membership bit
        let bdls = self.x_get_filtered_header(oid, None)?;

        // 2. if there is a preferred gi, bump it to the top.
        if preferred_gi != 0 || preferred_seqid.is_some() {
            let mut new_bdls = CBlast_def_line_set::default();

            let gi_id;
            let seqid = if preferred_gi != 0 {
                gi_id = CSeq_id::e_Gi(preferred_gi);
                &gi_id
            } else {
                preferred_seqid.unwrap()
            };

            let mut found = false;

            for iter in deref(bdls)?.iter() {
                if !found && s_seq_db_seq_id_in(&iter.seqid, seqid) {
                    found = true;
                    new_bdls.insert(0, iter.clone());
                } else {
                    new_bdls.push(iter.clone());
                }
            }

            return Ok(Some(Arc::new(new_bdls)));
        }

        Ok(bdls)
    }

    /// Get taxonomic descriptions of a sequence.
    fn x_get_taxonomy(&self, oid: i32, preferred_gi: TGi, preferred_seqid: Option<&CSeq_id>) -> Result<Vec<CSeqdesc>, CException> {
        let use_taxinfo_cache = CThread::get_self() == 0;
        const TAX_ORGREF_DB_NAME: &[u8] = b"taxon";

        let mut taxonomy = Vec::new();

        let Some(bdls) = self.x_get_tax_defline(oid, preferred_gi, preferred_seqid)? else {
            return Ok(taxonomy);
        };

        for iter in bdls.iter() {
            let taxid = iter.taxid.unwrap_or(0);

            if taxid <= 0 {
                continue;
            }

            if use_taxinfo_cache {
                if let Some(desc) = self.m().m_tax_cache.lookup(taxid) {
                    taxonomy.push(desc.clone());
                    continue;
                }
            }

            let mut tnames = SSeqDBTaxInfo::new(taxid);
            let found_taxid_in_taxonomy_blastdb = match CSeqDBTaxInfo::get_tax_names(taxid, &mut tnames) {
                Err(e) if e.is_a("CSeqDBException") => false,
                r => r?,
            };

            let org_tag = CDbtag { db: TAX_ORGREF_DB_NAME.to_vec(), tag: CObject_id::e_Id(taxid) };
            let mut org = COrg_ref::default();
            if found_taxid_in_taxonomy_blastdb {
                org.taxname = Some(tnames.scientific_name);
                org.common = Some(tnames.common_name);
            }
            org.db = Some(vec![org_tag]);

            let desc = CSeqdesc::e_Source(CBioSource { org, ..Default::default() });

            if use_taxinfo_cache {
                *self.m().m_tax_cache.lookup(taxid) = Some(desc.clone());
            }
            taxonomy.push(desc);
        }

        Ok(taxonomy)
    }

    /// Get the deflines in binary ASN.1, in a user object.
    fn x_get_asn_defline(&self, oid: i32) -> Result<Option<CSeqdesc>, CException> {
        let hdr_data = self.x_get_filtered_binary_header(oid)?;

        if hdr_data.is_empty() {
            return Ok(None);
        }
        let label = CObject_id::e_Str(kAsnDeflineObjLabel.to_vec());
        let uf = CUser_field { label: label.clone(), num: Some(1), data: CUser_field_C_Data::e_Oss(vec![hdr_data]) };
        Ok(Some(CSeqdesc::e_User(CUser_object { class: None, type_: label, data: vec![uf] })))
    }

    /// Get a Bioseq for an oid. With a target GI or Seq-id, it has only that one's defline. None
    /// if the sequence is filtered out.
    pub fn get_bioseq(&self, oid: i32, target_gi: TGi, target_seq_id: Option<&CSeq_id>, seqdata: bool) -> Result<Option<CBioseq>, CException> {
        // 1. Declare variables.
        self.open_seq_file()?;

        // 2. if we can't find the seq_num (get_link), we are done.
        //    (the oid is checked by the callers)

        // 3. get the descriptor - i.e. sip, defline.  Probably this
        //    is like the function above that gets asn, but split it
        //    up more when returning it.
        let orig_deflines = self.x_get_filtered_header(oid, None)?;

        let defline_set;
        if target_gi != 0 || target_seq_id.is_some() {
            let seqid;
            let seqid_lcl;

            if target_gi != 0 {
                seqid = CSeq_id::e_Gi(target_gi);
                seqid_lcl = CSeq_id::from_type_and_content(CSeq_id_E_Choice::e_Local, target_gi.to_string().as_bytes())?;
            } else {
                seqid = target_seq_id.unwrap().clone();
                seqid_lcl = CSeq_id::from_type_and_content(CSeq_id_E_Choice::e_Local, &seqid.get_seq_id_string(true))?;
            }

            let orig = deref(orig_deflines)?;
            let filt_dl = orig.iter().find(|iter| s_seq_db_seq_id_in(&iter.seqid, &seqid) || s_seq_db_seq_id_in(&iter.seqid, &seqid_lcl));

            match filt_dl {
                None => NCBI_THROW!(CSeqDBException, eArgErr, "Error: oid headers do not contain target gi/seq_id."),
                Some(dl) => defline_set = Some(Arc::new(CBlast_def_line_set(vec![dl.clone()]))),
            }
        } else {
            defline_set = orig_deflines;
        }

        let Some(defline_set) = defline_set else {
            return Ok(None);
        };
        let Some(defline) = defline_set.first() else {
            return Ok(None);
        };

        // Do we have a list of Seq-ids?
        let seqids = defline.seqid.clone();

        // Get length & sequence.
        let mut bioseq = CBioseq::default();
        let is_prot = self.get_seq_type() == b'p';

        if seqdata {
            let mut seq_buffer = std::ptr::null();
            let length = unsafe { self.get_sequence(oid, &mut seq_buffer)? };

            // If protein, we set bsp->mol = Seq_mol_aa, seq_data_type
            // = Seq_code_ncbistdaa; then we write the buffer into the
            // byte store.

            if length < 1 {
                return Ok(None);
            }

            let seqinst = &mut bioseq.inst;
            unsafe {
                if is_prot {
                    s_seq_db_write_seq_data_prot(seqinst, seq_buffer, length);
                } else {
                    // nucl
                    let ambchars = self.x_get_amb_char(oid)?;

                    if ambchars.is_empty() {
                        // keep as 2 bit
                        s_seq_db_write_seq_data_nucl(seqinst, seq_buffer, length);
                    } else {
                        // translate to 4 bit
                        s_seq_db_write_seq_data_nucl_amb(seqinst, seq_buffer, length, &ambchars);
                    }
                }
            }
            seqinst.length = Some(length as TSeqPos);
            seqinst.repr = CSeq_inst::eRepr_raw;
        } else {
            bioseq.inst.repr = CSeq_inst::eRepr_not_set;
            bioseq.inst.mol = if is_prot { CSeq_inst::eMol_aa } else { CSeq_inst::eMol_na };
        }

        // Set the id (Seq_id)
        bioseq.id = seqids;

        // If the format is binary, we get the defline and chop it up; the
        // whole set is put into a user object.
        let desc = bioseq.descr.get_or_insert_default();
        desc.push(CSeqdesc::e_Title(s_get_bioseq_title(&defline_set)));
        desc.extend(self.x_get_asn_defline(oid)?);

        desc.extend(self.x_get_taxonomy(oid, target_gi, target_seq_id)?);

        Ok(Some(bioseq))
    }

    /// Allocate memory in one of several ways. Here they are all the same, `free` releases it.
    fn x_alloc_type(&self, mut length: usize, _alloc_type: ESeqDBAllocType) -> Result<*mut u8, CException> {
        // Allocate slightly larger than needed, for the reads past the end of the search engine.
        length += 16;
        CSeqDBAtlas::alloc(length + 16, false)
    }

    /// Fetch data as a sequence with ambiguities, in new memory. Returns the length.
    ///
    /// For nucleotides `nucl_code` is `kSeqDBNuclNcbiNA8`, or `kSeqDBNuclBlastNA8` which has
    /// sentinels around it. If the oid has offset ranges, only those are filled in. `masks` are
    /// applied, and cleared.
    pub unsafe fn get_ambig_seq(
        &self,
        oid: i32,
        buffer: &mut *mut u8,
        nucl_code: i32,
        alloc_type: ESeqDBAllocType,
        region: Option<&SSeqDBSlice>,
        mut masks: Option<&mut TSequenceRanges>,
    ) -> Result<i32, CException> {
        *buffer = std::ptr::null_mut();

        // Note the use of 'region' and 'range'
        // If 'region' is not None, we will operate only on that part of the
        // sequence. 'range' will be set to [0, seqlen) or the same as region.
        let mut tmp = std::ptr::null();
        let mut base_length = self.get_sequence(oid, &mut tmp)?;

        if region.is_some_and(|r| r.end > base_length) {
            NCBI_THROW!(CSeqDBException, eFileErr, "Error: region beyond sequence range.");
        }

        let range = region.copied().unwrap_or(SSeqDBSlice { begin: 0, end: base_length });

        base_length = range.end - range.begin;

        if base_length < 1 {
            NCBI_THROW!(CSeqDBException, eFileErr, "Error: could not get sequence or range.");
        }

        if self.m_idx.get_seq_type() == b'p' {
            tmp = tmp.offset(range.begin as isize);

            *buffer = self.x_alloc_type(base_length as usize, alloc_type)?;

            std::ptr::copy_nonoverlapping(tmp, *buffer, base_length as usize);

            s_seq_db_mask_sequence((*buffer).wrapping_offset(-range.begin as isize), masks.as_deref(), 21, &range);
        } else {
            let sentinel = nucl_code == kSeqDBNuclBlastNA8;

            // Get the ambiguities first, so that nothing is lost if that fails.
            let ambchars = self.x_get_amb_char(oid)?;

            *buffer = self.x_alloc_type(base_length as usize + if sentinel { 2 } else { 0 }, alloc_type)?;

            let seq = (*buffer).wrapping_offset(-range.begin as isize + sentinel as isize);

            // Get ranges for this sequence, unless they are of no use.
            let mut range_set = None;
            {
                let cache = self.m_range_cache.lock().unwrap_or_else(|e| e.into_inner());
                if let Some(r) = cache.get(&oid) {
                    if region.is_none() && !r.m_ranges.is_empty() && CSeqDBRangeList::immediate_length() < base_length {
                        range_set = Some(r.m_ranges.clone());
                    }
                }
            }

            match range_set {
                None => {
                    s_seq_db_map_na2_to_na8(tmp, seq, &range);
                    s_seq_db_rebuild_dna_na8(seq, &ambchars, &range);
                    s_seq_db_mask_sequence(seq, masks.as_deref(), 14, &range);
                    if sentinel {
                        s_seq_db_map_ncbi_na8_to_blast_na8(seq, &range);
                    }
                }
                Some(range_set) => {
                    debug_assert!(region.is_none());

                    // Place 'fence' sentinel bytes around each range; this is done
                    // before any of the range data is loaded so that they are
                    // overwritten if another range includes that byte.
                    for &(begin, end) in &range_set {
                        if begin != 0 {
                            *seq.offset(begin as isize - 1) = FENCE_SENTRY;
                        }
                        if end < base_length {
                            *seq.offset(end as isize) = FENCE_SENTRY;
                        }
                    }

                    for &(begin, end) in &range_set {
                        let slice = SSeqDBSlice { begin: begin.max(0), end: range.end.min(end) };

                        s_seq_db_map_na2_to_na8(tmp, seq, &slice);
                        s_seq_db_rebuild_dna_na8(seq, &ambchars, &slice);
                        s_seq_db_mask_sequence(seq, masks.as_deref(), 14, &slice);
                        if sentinel {
                            s_seq_db_map_ncbi_na8_to_blast_na8(seq, &slice);
                        }
                    }
                }
            }

            // Put back the sentinel at last
            if sentinel {
                **buffer = 15;
                *(*buffer).offset(base_length as isize + 1) = 15;
            }
        }

        // Clear the masks so that they are not applied twice.
        if let Some(masks) = masks.as_deref_mut() {
            masks.clear();
        }

        Ok(base_length)
    }

    /// Like `get_ambig_seq`, but fills in only the given ranges.
    pub unsafe fn get_ambig_partial_seq(
        &self,
        oid: i32,
        buffer: &mut *mut u8,
        nucl_code: i32,
        alloc_type: ESeqDBAllocType,
        partial_ranges: &TSequenceRanges,
        mut masks: Option<&mut TSequenceRanges>,
    ) -> Result<i32, CException> {
        if partial_ranges.size() == 0 {
            NCBI_THROW!(CSeqDBException, eFileErr, "Error: Empty partial fetching ranges.");
        }

        let mut tmp = std::ptr::null();
        let base_length = self.get_sequence(oid, &mut tmp)?;

        if base_length < 1 {
            NCBI_THROW!(CSeqDBException, eFileErr, "Error: could not get sequence or range.");
        }

        let num_ranges = partial_ranges.size();
        if partial_ranges.at(num_ranges - 1).second > base_length as TSeqPos {
            NCBI_THROW!(CSeqDBException, eFileErr, "Error: region beyond sequence range.");
        }

        let sentinel = nucl_code == kSeqDBNuclBlastNA8;
        let ambchars = self.x_get_amb_char(oid)?;
        *buffer = self.x_alloc_type(base_length as usize + if sentinel { 2 } else { 0 }, alloc_type)?;
        let seq = (*buffer).offset(sentinel as isize);

        for riter in partial_ranges.iter() {
            let begin = riter.first as i32;
            let end = riter.second as i32;
            if begin != 0 {
                *seq.offset(begin as isize - 1) = FENCE_SENTRY;
            }
            if end < base_length {
                *seq.offset(end as isize) = FENCE_SENTRY;
            }
        }

        for riter in partial_ranges.iter() {
            let slice = SSeqDBSlice { begin: (riter.first as i32).max(0), end: base_length.min(riter.second as i32) };
            s_seq_db_map_na2_to_na8(tmp, seq, &slice);
            s_seq_db_rebuild_dna_na8(seq, &ambchars, &slice);
            s_seq_db_mask_sequence(seq, masks.as_deref(), 14, &slice);
            if sentinel {
                s_seq_db_map_ncbi_na8_to_blast_na8(seq, &slice);
            }
        }

        // Put back the sentinel at last
        if sentinel {
            **buffer = 15;
            *(*buffer).offset(base_length as isize + 1) = 15;
        }

        if let Some(masks) = masks.as_deref_mut() {
            masks.clear();
        }
        Ok(base_length)
    }

    /// Get sequence data as it is in the file: ncbistdaa or ncbi2na. Returns the length in
    /// residues, or -1 if there is no such sequence.
    pub unsafe fn get_sequence(&self, oid: i32, buffer: &mut *const u8) -> Result<i32, CException> {
        let (mut start_offset, mut end_offset) = (0, 0);

        let mut length = -1;

        self.open_seq_file()?;
        if oid >= self.m_idx.get_num_oids() {
            return Ok(-1);
        }

        self.m_idx.get_seq_start_end(oid, &mut start_offset, &mut end_offset)?;
        self.x_check_seq_range(start_offset, end_offset)?;

        let seqtype = self.m_idx.get_seq_type();

        if b'p' == seqtype {
            // Subtract one, for the inter-sequence null.
            end_offset -= 1;

            length = (end_offset - start_offset) as i32;

            // Although we subtracted one above to get the correct length,
            // we expand the range here by one byte in both directions.
            // The normal consumer of this data relies on them, and can
            // walk off memory if a sequence ends on a slice boundary.
            *buffer = self.x_seq()?.get_file_data_ptr(start_offset - 1).wrapping_add(1);
        } else if b'n' == seqtype {
            // The last byte is partially full; the last two bits of the last
            // byte store the number of nucleotides in the last byte (0 to 3).
            *buffer = self.x_seq()?.get_file_data_ptr(start_offset);

            // If we are returning a hold on the sequence (keep), and the caller
            // does not need the lock after this (can_release) we can let go of
            // the lock (because the hold will prevent GC of the underlying data).
            let whole_bytes = (end_offset - start_offset - 1) as i32;

            let last_char = *(*buffer).offset(whole_bytes as isize);

            let remainder = (last_char & 3) as i32;
            length = (whole_bytes * 4) + remainder;
        }

        Ok(length)
    }

    /// Get the Seq-ids of all deflines.
    pub fn get_seq_ids(&self, oid: i32) -> Result<Vec<CSeq_id>, CException> {
        let mut seqids = Vec::new();

        if let Some(defline_set) = self.x_get_filtered_header(oid, None)? {
            for defline in defline_set.iter() {
                seqids.extend_from_slice(&defline.seqid);
            }
        }

        Ok(seqids)
    }

    /// Get the GI of an oid from the OID to GI index, if there is one.
    pub fn get_seq_gi(&self, oid: i32) -> Result<TGi, CException> {
        if !self.m_oid_file_opened.load(Acquire) {
            self.x_open_oid_file()?;
        }
        unsafe {
            if let Some(gi_index) = &*self.m_gi_index.get() {
                return Ok(gi_index.get_seq_gi(oid));
            }
        }
        Ok(INVALID_GI)
    }

    /// Number of residues in this volume.
    pub fn get_volume_length(&self) -> u64 {
        self.m_idx.get_volume_length()
    }

    /// Get filtered sequence header information; none if there is no header.
    pub fn get_filtered_header(&self, oid: i32) -> Result<Option<Arc<CBlast_def_line_set>>, CException> {
        self.x_get_filtered_header(oid, None)
    }

    /// For a caller that changes the header it got: `GetFilteredHeader` of the original gives the object in the cache itself, so
    /// that the change is seen when the header is asked for again.
    pub fn set_cached_header(&self, oid: i32, bdls: Arc<CBlast_def_line_set>) {
        if CThread::get_self() == 0 {
            self.m().m_defline_cache.lookup(oid).0 = Some(bdls);
        }
    }

    // Filtering

    fn x_have_gi_list(&self) -> bool {
        self.m().m_user_gi_list.is_some() || !self.m().m_volume_gi_lists.is_empty()
    }

    fn x_have_negative_list(&self) -> bool {
        self.m().m_negative_list.is_some()
    }

    fn x_have_id_filter(&self) -> bool {
        self.x_have_gi_list() || self.x_have_negative_list()
    }

    /// Determine if a user list and the volume's lists have the Seq-id.
    fn x_filter_has_id(&self, id: &CSeq_id, have_user: &mut bool, have_vol: &mut bool) -> Result<(), CException> {
        let m = self.m();
        if !*have_user {
            if let Some(l) = m.m_user_gi_list.as_ref().filter(|l| l.has_id_filters()) {
                *have_user |= l.find_id(id)?;
            } else if let Some(l) = m.m_negative_list.as_ref().filter(|l| l.has_id_filters()) {
                *have_user |= Self::x_negative_list_includes_id(l, id)?;
            } else {
                *have_user = true;
            }
        }

        if !*have_vol {
            if m.m_volume_gi_lists.is_empty() {
                *have_vol = true;
            } else {
                for gilist in &m.m_volume_gi_lists {
                    if gilist.find_id(id)? {
                        *have_vol = true;
                        break;
                    }
                }
            }
        }
        Ok(())
    }

    /// An id is included if the list has ids of its type but not this one.
    fn x_negative_list_includes_id(l: &CSeqDBNegativeList, id: &CSeq_id) -> Result<bool, CException> {
        let mut match_type = false;
        let found = l.find_id_match_type(id, &mut match_type)?;

        Ok(!found && match_type)
    }

    /// Whether a defline passes all filters.
    fn x_have_memb(&self, defline: &CBlast_def_line, id_filter: bool) -> Result<bool, CException> {
        let m = self.m();
        let mut have_memb = true;

        if m.m_mem_bit != 0 {
            have_memb = false;
            if let Some(bits) = defline.memberships.as_ref().and_then(|v| v.first()) {
                let memb_mask = 0x1i32.wrapping_shl((m.m_mem_bit - 1) as u32);

                have_memb = (bits & memb_mask) != 0;
            }
        }

        // Here we must pass both the user-gi and volume-gi test,
        // for each defline, but not necessarily for each Seq-id.
        if have_memb {
            if id_filter {
                let mut have_user = false;
                let mut have_volume = false;

                for seqid in &defline.seqid {
                    self.x_filter_has_id(seqid, &mut have_user, &mut have_volume)?;

                    if have_user && have_volume {
                        break;
                    }
                }

                have_memb = have_user && have_volume;
            }

            if have_memb {
                if let Some(l) = m.m_user_gi_list.as_ref().filter(|l| l.get_num_tax_ids() > 0) {
                    have_memb = s_include_defline_taxid(defline, l.get_tax_ids_list());
                }
            }
            if !have_memb && !m.m_volume_gi_lists.is_empty() {
                for vtaxid in &m.m_volume_gi_lists {
                    if vtaxid.get_num_tax_ids() > 0 {
                        have_memb = s_include_defline_taxid(defline, vtaxid.get_tax_ids_list());
                        if have_memb {
                            break;
                        }
                    }
                }
            }
            if have_memb {
                if let Some(l) = m.m_negative_list.as_ref().filter(|l| l.get_num_tax_ids() > 0) {
                    have_memb = s_include_defline_negative_taxid(defline, l.get_tax_ids_list());
                }
            }
            if have_memb && m.m_oid_mask_type != 0 {
                have_memb = s_include_defline_mask_filter(defline, m.m_oid_mask_type);
            }
        }
        Ok(have_memb)
    }

    /// Get sequence header information without the deflines that the filters leave out. `changed`
    /// is set if it differs from what is in the file.
    fn x_get_filtered_header(&self, oid: i32, changed: Option<&mut bool>) -> Result<Option<Arc<CBlast_def_line_set>>, CException> {
        let use_cache = CThread::get_self() == 0;

        if use_cache {
            let cached = self.m().m_defline_cache.lookup(oid);
            if let Some(bdls) = &cached.0 {
                if let Some(changed) = changed {
                    *changed = cached.1;
                }
                return Ok(Some(bdls.clone()));
            }
        }

        let mut asn_changed = false;

        let mut bdls = self.x_get_hdr_asn1(oid, true, Some(&mut asn_changed))?;

        let id_filter = self.x_have_id_filter();

        if id_filter || self.m().m_mem_bit != 0 || self.m().m_oid_mask_type != 0 {
            // Create the memberships mask (should this be fixed to allow
            // membership bits greater than 32?)
            let dl = &mut deref(bdls.as_mut())?.0;
            let before = dl.len();
            let mut err = None;
            dl.retain(|defline| match self.x_have_memb(defline, id_filter) {
                Ok(have_memb) => have_memb,
                Err(e) => {
                    err.get_or_insert(e);
                    true
                }
            });
            if let Some(e) = err {
                return Err(e);
            }
            asn_changed |= dl.len() != before;
        }

        let bdls = bdls.map(Arc::new);
        if use_cache {
            *self.m().m_defline_cache.lookup(oid) = (bdls.clone(), asn_changed);
        }

        // The original sets `changed` only when the header comes from the cache.
        Ok(bdls)
    }

    /// Get sequence header information as it is in the file; ordinal ids of the volume are
    /// adjusted to the database if `adjust_oids`.
    fn x_get_hdr_asn1(&self, oid: i32, adjust_oids: bool, mut changed: Option<&mut bool>) -> Result<Option<CBlast_def_line_set>, CException> {
        let raw_data = self.x_get_hdr_asn1_binary(oid)?;

        if raw_data.is_empty() {
            return Ok(None);
        }

        // Now create an ASN.1 object from the memory chunk provided here.
        let mut bdls: CBlast_def_line_set = CObjectIStreamAsnBinary::new(raw_data, eFNP_Default).read()?;

        if adjust_oids && self.m_vol_start != 0 {
            for dl in bdls.iter_mut() {
                for id in &mut dl.seqid {
                    if let CSeq_id::e_General(dbt) = id {
                        if dbt.db == b"BL_ORD_ID" {
                            let vol_oid = dbt.tag.get_id()?;
                            dbt.tag = CObject_id::e_Id(self.m_vol_start + vol_oid);

                            if let Some(changed) = changed.as_deref_mut() {
                                *changed = true;
                            }
                        }
                    }
                }
            }
        }

        Ok(Some(bdls))
    }

    /// Get binary sequence header information.
    fn x_get_hdr_asn1_binary(&self, oid: i32) -> Result<&[u8], CException> {
        let (mut hdr_start, mut hdr_end) = (0, 0);

        if !self.m_hdr_file_opened.load(Acquire) {
            self.x_open_hdr_file()?;
        }

        unsafe {
            self.m_idx.get_hdr_start_end(oid, &mut hdr_start, &mut hdr_end)?;

            let hdr = deref((*self.m_hdr.get()).as_ref())?;
            if hdr_end > hdr.m_file.get_file_length() {
                return Err(s_damaged(&hdr.m_file_name));
            }
            let asn_region = hdr.get_file_data_ptr(hdr_start);

            Ok(std::slice::from_raw_parts(asn_region, (hdr_end - hdr_start) as usize))
        }
    }

    /// Get binary sequence header information after filtering.
    fn x_get_filtered_binary_header(&self, oid: i32) -> Result<Vec<u8>, CException> {
        let mut changed = false;

        let dls = self.x_get_filtered_header(oid, Some(&mut changed))?;

        if changed {
            let mut outpstr = CObjectOStreamAsnBinary::new(eFNP_Default);
            outpstr.write(&*deref(dls)?)?;
            Ok(outpstr.into_bytes())
        } else {
            Ok(self.x_get_hdr_asn1_binary(oid)?.to_vec())
        }
    }

    /// Get ambiguity information.
    fn x_get_amb_char(&self, oid: i32) -> Result<Vec<i32>, CException> {
        let (mut start_offset, mut end_offset) = (0, 0);

        unsafe {
            let ok = self.m_idx.get_amb_start_end(oid, &mut start_offset, &mut end_offset)?;

            if !ok {
                NCBI_THROW!(CSeqDBException, eFileErr, "File error: could not get ambiguity data.");
            }
            self.x_check_seq_range(start_offset, end_offset)?;

            let length = (end_offset - start_offset) as i32;

            if length != 0 {
                let total = length / 4;

                // 'hold' means a hold is acquired, but it is not needed for a mapped file.
                let buffer = self.x_seq()?.get_file_data_ptr(start_offset) as *const i32;

                // This is probably unnecessary
                let total = total & 0x7FFFFFFF;

                let amb_chars: Vec<i32> = (0..total as usize).map(|i| seq_db_get_std_ord(buffer.add(i))).collect();
                // The first number is that of the others, or in the new format of pairs of others.
                if !amb_chars.first().is_some_and(|&n| (n & 0x7FFFFFFF) as usize <= amb_chars.len() - 1) {
                    return Err(s_damaged(&self.x_seq()?.m_file_name));
                }
                Ok(amb_chars)
            } else {
                Ok(Vec::new())
            }
        }
    }

    pub fn get_num_oids(&self) -> i32 {
        self.m_idx.get_num_oids()
    }
    pub fn get_title(&self) -> &string {
        self.m_idx.get_title()
    }
    pub fn get_date(&self) -> &string {
        self.m_idx.get_date()
    }
    pub fn get_max_length(&self) -> i32 {
        self.m_idx.get_max_length()
    }
    pub fn get_min_length(&self) -> i32 {
        self.m_idx.get_min_length()
    }

    /// Find the OID given a PIG.
    pub fn pig_to_oid(&self, pig: i32, oid: &mut i32) -> Result<bool, CException> {
        let mut rv = false;
        unsafe {
            if let Some(isam) = self.x_open_pig_file()? {
                rv = isam.pig_to_oid(pig as TPig, oid)?;
                self.x_unlease_pig_file();
            }
        }
        Ok(rv)
    }

    /// Find the PIG given an OID.
    pub fn get_pig(&self, oid: i32, pig: &mut i32) -> Result<bool, CException> {
        *pig = -1;

        let Some(bdls) = self.x_get_hdr_asn1(oid, false, None)? else {
            return Ok(false);
        };

        if let Some(it2) = bdls.iter().flat_map(|it1| it1.other_info.iter().flatten()).find(|it2| **it2 != -1) {
            *pig = *it2;
            return Ok(true);
        }

        Ok(false)
    }

    /// Find the OID given a TI.
    pub fn ti_to_oid(&self, ti: i64, oid: &mut i32) -> Result<bool, CException> {
        // Note: this is the (Int8 to OID) mapping layer; it handles 8 byte
        // TIs in general, but if there is no TI index the string index is used.
        unsafe {
            match self.x_open_ti_file()? {
                None => {
                    let seqid = CSeq_id::from_string(&STR!("gnl|ti|", ti.to_string()), CSeq_id::fParse_RawText | CSeq_id::fParse_ValidLocal)?;
                    let mut oids = Vec::new();

                    self.seqid_to_oids(&seqid, &mut oids)?;

                    if let Some(o) = oids.first() {
                        *oid = *o;
                    }

                    Ok(!oids.is_empty())
                }
                Some(isam) => {
                    let rv = isam.id_to_oid(ti, oid)?;
                    self.x_unlease_ti_file();
                    Ok(rv)
                }
            }
        }
    }

    /// Find the OID given a GI.
    pub fn gi_to_oid(&self, gi: TGi, oid: &mut i32) -> Result<bool, CException> {
        unsafe {
            let Some(isam) = self.x_open_gi_file()? else {
                return Ok(false);
            };
            let rv = isam.id_to_oid(gi, oid)?;
            self.x_unlease_gi_file();
            Ok(rv)
        }
    }

    /// Find OIDs for the ids of a list.
    pub fn ids_to_oids(&self, ids: &CSeqDBGiList) -> Result<(), CException> {
        // Numeric translation is done in batch mode
        unsafe {
            if ids.get_num_gis() != 0 {
                if let Some(isam) = self.x_open_gi_file()? {
                    isam.ids_to_oids(self.m_vol_start, self.m_vol_end, ids)?;
                    self.x_unlease_gi_file();
                } else {
                    NCBI_THROW!(CSeqDBException, eArgErr, STR!("GI list specified but no ISAM file found for GI in ", self.m_vol_name));
                }
            }

            if ids.get_num_tis() != 0 {
                if let Some(isam) = self.x_open_ti_file()? {
                    isam.ids_to_oids(self.m_vol_start, self.m_vol_end, ids)?;
                    self.x_unlease_ti_file();
                } else {
                    NCBI_THROW!(CSeqDBException, eArgErr, STR!("TI list specified but no ISAM file found for TI in ", self.m_vol_name));
                }
            }

            if ids.get_num_pigs() != 0 {
                if let Some(isam) = self.x_open_pig_file()? {
                    isam.ids_to_oids(self.m_vol_start, self.m_vol_end, ids)?;
                    self.x_unlease_pig_file();
                } else {
                    NCBI_THROW!(CSeqDBException, eArgErr, STR!("IPG list specified but no ISAM file found for IPG in ", self.m_vol_name));
                }
            }

            if ids.get_num_sis() != 0 && self.get_lmdb_file_name().is_empty() {
                if let Some(isam) = self.x_open_str_file()? {
                    isam.ids_to_oids(self.m_vol_start, self.m_vol_end, ids)?;
                    self.x_unlease_str_file();
                } else {
                    NCBI_THROW!(CSeqDBException, eArgErr, STR!("SI list specified but no ISAM file found for SI in ", self.m_vol_name));
                }
            }
        }
        Ok(())
    }

    /// Find OIDs for the ids of a negative list.
    pub fn ids_to_oids_negative(&self, ids: &CSeqDBNegativeList) -> Result<(), CException> {
        // Numeric translation is done in batch mode
        unsafe {
            if ids.get_num_gis() != 0 {
                if let Some(isam) = self.x_open_gi_file()? {
                    isam.ids_to_oids_negative(self.m_vol_start, self.m_vol_end, ids)?;
                    self.x_unlease_gi_file();
                } else {
                    NCBI_THROW!(CSeqDBException, eArgErr, STR!("GI list specified but no ISAM file found for GI in ", self.m_vol_name));
                }
            }

            if ids.get_num_tis() != 0 {
                if let Some(isam) = self.x_open_ti_file()? {
                    isam.ids_to_oids_negative(self.m_vol_start, self.m_vol_end, ids)?;
                    self.x_unlease_ti_file();
                } else {
                    NCBI_THROW!(CSeqDBException, eArgErr, STR!("TI list specified but no ISAM file found for TI in ", self.m_vol_name));
                }
            }

            if ids.get_num_sis() != 0 {
                if let Some(isam) = self.x_open_str_file()? {
                    isam.ids_to_oids_negative(self.m_vol_start, self.m_vol_end, ids)?;
                    self.x_unlease_str_file();
                } else {
                    NCBI_THROW!(CSeqDBException, eArgErr, STR!("SI list specified but no ISAM file found for SI in ", self.m_vol_name));
                }
            }
        }
        Ok(())
    }

    /// Find the GI given an OID.
    pub fn get_gi(&self, oid: i32, gi: &mut TGi) -> Result<bool, CException> {
        *gi = INVALID_GI;

        if !CSeqDBIsam::index_exists(&self.m_vol_name, self.x_prot_nucl(), b'n')? {
            return Ok(false);
        }

        let Some(bdls) = self.x_get_filtered_header(oid, None)? else {
            return Ok(false);
        };

        // Iterate over all blast def lines in the set, and over all
        // Seq-ids in each; the first GI is it.
        for it1 in bdls.iter() {
            for it2 in &it1.seqid {
                if let CSeq_id::e_Gi(g) = it2 {
                    *gi = *g;
                    return Ok(true);
                }
            }
        }

        Ok(false)
    }

    /// Find OIDs for an id that was simplified already.
    fn x_string_to_oids(&self, acc: &string, id_type: ESeqDBIdType, ident: i64, str_id: &string, simpler: bool, oids: &mut Vec<i32>) -> Result<(), CException> {
        let mut vcheck = false;
        let fits_in_four = (ident == -1) || (ident >> 32) == 0;
        let needs_four = true;

        unsafe {
            match id_type {
                eStringId => {
                    if let Some(isam) = self.x_open_str_file()? {
                        // Not simplified
                        vcheck = true;
                        isam.string_to_oids(str_id, oids, simpler, &mut vcheck)?;
                        self.x_unlease_str_file();
                    }
                }
                ePigId => {
                    // Converted to PIG type.
                    if let Some(isam) = self.x_open_pig_file()? {
                        let mut oid = -1;

                        if isam.pig_to_oid(ident as TPig, &mut oid)? {
                            oids.push(oid);
                        }
                        self.x_unlease_pig_file();
                    }
                }
                eGiId => {
                    // Converted to GI type.
                    if let Some(isam) = self.x_open_gi_file()? {
                        let mut oid = -1;

                        if isam.id_to_oid(ident, &mut oid)? {
                            oids.push(oid);
                        }
                        self.x_unlease_gi_file();
                    }
                }
                eTiId => {
                    // Converted to TI type.
                    if let Some(isam) = self.x_open_ti_file()? {
                        let mut oid = -1;

                        if isam.id_to_oid(ident, &mut oid)? {
                            oids.push(oid);
                        }
                        self.x_unlease_ti_file();
                    } else {
                        // TI indices are not present, so try as a string.
                        if let Some(isam) = self.x_open_str_file()? {
                            isam.string_to_oids(acc, oids, true, &mut vcheck)?;
                            self.x_unlease_str_file();
                        }
                    }
                }
                eOID => {
                    // Converted to OID directly.
                    oids.push(ident as i32);
                }
                eHashId => {
                    // This should not happen
                    NCBI_THROW!(CSeqDBException, eArgErr, "Internal error: hashes are not Seq-ids.");
                }
            }
        }

        if !fits_in_four && needs_four {
            NCBI_THROW!(CSeqDBException, eArgErr, "ID overflows range of specified type.");
        }

        if vcheck {
            self.x_check_versions(acc, oids)?;
        }
        Ok(())
    }

    /// Remove the OIDs whose accessions don't have the right version.
    fn x_check_versions(&self, acc: &string, oids: &mut Vec<i32>) -> Result<(), CException> {
        // If we resolved a string id by stripping the version off of the
        // string, we need to check (for each OID) that the version is right.
        let pos = find(acc, b'.', 0);
        debug_assert!(pos != NPOS);

        let ver_str = &acc[pos.wrapping_add(1).min(acc.len())..];
        let vernum = NStr::string_to_int(ver_str, NStr::fAllowTrailingSymbols, 10).unwrap_or(0);

        let mut nover = acc[..pos.min(acc.len())].to_vec();

        loop {
            let pos2 = find(&nover, b'|', 0);
            if pos2 == NPOS {
                break;
            }
            nover.drain(..pos2 + 1);
        }

        for iter in oids.iter_mut() {
            let ids = self.get_seq_ids(*iter)?;

            let found = ids
                .iter()
                .filter_map(|seqid| seqid.get_textseq_id())
                .any(|id| id.accession.as_ref() == Some(&nover) && id.version == Some(vernum));

            if !found {
                *iter = -1;
            }
        }

        // remove any OIDs that were invalidated
        oids.retain(|o| *o != -1);
        Ok(())
    }

    /// Find OIDs for the specified accession or formatted Seq-id; they are added to the list.
    pub fn accession_to_oids(&self, acc: &string, oids: &mut Vec<i32>) -> Result<(), CException> {
        let mut ident = -1;
        let mut str_id = string::new();
        let mut simpler = false;

        let id_type = seq_db_simplify_accession(acc, &mut ident, &mut str_id, &mut simpler)?;

        self.x_string_to_oids(acc, id_type, ident, &str_id, simpler, oids)
    }

    /// Find OIDs for the specified Seq-id; they are added to the list.
    pub fn seqid_to_oids(&self, seqid: &CSeq_id, oids: &mut Vec<i32>) -> Result<(), CException> {
        let mut ident = -1;
        let mut str_id = string::new();
        let mut simpler = false;

        let id_type = seq_db_simplify_seqid(seqid, None, &mut ident, &mut str_id, &mut simpler)?;

        self.x_string_to_oids(&seqid.as_fasta_string(), id_type, ident, &str_id, simpler, oids)
    }

    /// Return expendable resources held by this volume.
    pub fn un_lease(&self) {
        self.m_idx.un_lease();

        unsafe {
            if let Some(f) = &*self.m_seq.get() {
                f.un_lease();
            }
            if let Some(f) = &*self.m_hdr.get() {
                f.un_lease();
            }
        }
        for isam in [&self.m_isam_pig, &self.m_isam_gi, &self.m_isam_str] {
            if let Some(isam) = &isam.lock().unwrap_or_else(|e| e.into_inner()).isam {
                isam.un_lease();
            }
        }
    }

    /// Find the OID at a given index into the volume's residues.
    pub fn get_oid_at_offset(&self, first_seq: i32, mut residue: u64) -> Result<i32, CException> {
        // This method compensates for this approximation by adjusting for
        // sentinels and for the packing of nucleotides.

        let vol_cnt = self.get_num_oids();
        let vol_len = self.get_volume_length();

        if first_seq >= vol_cnt {
            NCBI_THROW!(CSeqDBException, eArgErr, "OID not in valid range.");
        }

        if residue >= vol_len {
            NCBI_THROW!(CSeqDBException, eArgErr, "Residue offset not in valid range.");
        }

        if b'n' == self.m_idx.get_seq_type() {
            // Input range is from 0 .. total_length
            // Require range from  0 .. byte_length

            let end_of_bytes = self.x_get_seq_residue_offset(vol_cnt)?;

            let dresidue = (residue as f64 * end_of_bytes as f64) / vol_len as f64;

            if dresidue < 0.0 {
                residue = 0;
            } else {
                residue = dresidue as u64;

                if residue > (end_of_bytes - 1) {
                    residue = end_of_bytes - 1;
                }
            }
        }

        // We require: first_seq <= return value

        let mut oid_beg = first_seq;
        let mut oid_end = vol_cnt - 1;

        // We are done when beg == end.

        let mut oid_mid = (oid_beg + oid_end) / 2;

        while oid_beg < oid_end {
            let mut offset = self.x_get_seq_residue_offset(oid_mid)?;

            if b'p' == self.m_idx.get_seq_type() {
                offset = offset.wrapping_sub(oid_mid as u64);
            }

            if offset >= residue {
                oid_end = oid_mid;
            } else {
                oid_beg = oid_mid + 1;
            }

            oid_mid = (oid_beg + oid_end) / 2;
        }

        Ok(oid_mid)
    }

    fn x_get_seq_residue_offset(&self, oid: i32) -> Result<u64, CException> {
        let mut start_offset = 0;
        unsafe { self.m_idx.get_seq_start(oid, &mut start_offset)? };
        Ok(start_offset as u64)
    }

    /// Fetch a range of a sequence as a CSeq_data object: ncbistdaa or ncbi4na.
    pub fn get_seq_data(&self, oid: i32, begin: TSeqPos, end: TSeqPos) -> Result<CSeq_data, CException> {
        self.open_seq_file()?;

        // This design could be part of the interface to the object manager's
        // blast database data loader. (jma)
        unsafe {
            if self.m_is_aa {
                let mut buffer = std::ptr::null();
                let length = self.get_sequence(oid, &mut buffer)? as TSeqPos;

                if (begin >= end) || (end > length) {
                    NCBI_THROW!(CSeqDBException, eArgErr, "Begin and end offsets are not valid.");
                }

                Ok(CSeq_data::e_Ncbistdaa(CNCBIstdaa(std::slice::from_raw_parts(buffer.add(begin as usize), (end - begin) as usize).to_vec())))
            } else {
                // This code builds an array and packs the output in 4 bit
                // format for NA.  No attempt is made to find an optimal
                // packing for the data.
                let nucl_code = kSeqDBNuclNcbiNA8;

                let slice = SSeqDBSlice { begin: begin as i32, end: end as i32 };

                let mut buffer = std::ptr::null_mut();
                let length = self.get_ambig_seq(oid, &mut buffer, nucl_code, eNew, Some(&slice), None)? as usize;
                let bases = std::slice::from_raw_parts(buffer, length);

                // The last byte has one base if their number is odd.
                let v4 = bases.chunks(2).map(|c| (c[0] << 4) | c.get(1).copied().unwrap_or(0)).collect();

                CSeqDBAtlas::ret_region(buffer);

                Ok(CSeq_data::e_Ncbi4na(CNCBI4na(v4)))
            }
        }
    }

    /// Raw sequence and ambiguity data: a pointer to both, and their lengths in bytes.
    pub fn get_raw_seq_and_ambig(&self, oid: i32, mut buffer: Option<&mut *const u8>, mut seq_length: Option<&mut i32>, mut amb_length: Option<&mut i32>) -> Result<(), CException> {
        if let Some(l) = seq_length.as_deref_mut() {
            *l = 0;
        }
        if let Some(l) = amb_length.as_deref_mut() {
            *l = 0;
        }
        if let Some(b) = buffer.as_deref_mut() {
            *b = std::ptr::null();
        }

        let (mut start_s, mut end_s) = (0, 0);
        let (mut start_a, mut end_a) = (0, 0);
        let map_begin;

        self.open_seq_file()?;
        unsafe { self.m_idx.get_seq_start_end(oid, &mut start_s, &mut end_s)? };
        self.x_check_seq_range(start_s, end_s)?;

        let mut amb_ok = true;

        if self.m_is_aa {
            // No ambiguities for proteins; the range excludes the null.
            end_s -= 1;
            start_a = end_s;
            end_a = start_a;

            debug_assert!(start_s > 0);

            map_begin = start_s - 1;
        } else {
            amb_ok = unsafe { self.m_idx.get_amb_start_end(oid, &mut start_a, &mut end_a)? };
            self.x_check_seq_range(start_a, end_a)?;

            map_begin = start_s;
        }

        let s_len = (end_s - start_s) as i32;
        let a_len = (end_a - start_a) as i32;

        if !(s_len != 0 && amb_ok) {
            NCBI_THROW!(CSeqDBException, eFileErr, "File error: could not get sequence data.");
        }

        if let Some(amb_length) = amb_length {
            *amb_length = a_len;
        }

        if let Some(seq_length) = seq_length {
            *seq_length = s_len;
        }

        if let Some(buffer) = buffer {
            *buffer = self.x_seq()?.get_file_data_ptr(map_begin).wrapping_offset((start_s - map_begin) as isize);
        }
        Ok(())
    }

    /// Get the GI bounds of this volume; all 0 if it has no index of GIs.
    pub fn get_gi_bounds(&self, low_id: &mut TGi, high_id: &mut TGi, count: &mut i32) -> Result<(), CException> {
        *low_id = 0;
        *high_id = 0;
        *count = 0;

        unsafe {
            if let Some(isam) = self.x_open_gi_file()? {
                isam.get_id_bounds(low_id, high_id, count);

                s_seq_db_fits_in_four(*low_id)?;
                s_seq_db_fits_in_four(*high_id)?;
                self.x_unlease_gi_file();
            }
        }
        Ok(())
    }

    /// Get the PIG bounds of this volume.
    pub fn get_pig_bounds(&self, low_id: &mut i32, high_id: &mut i32, count: &mut i32) -> Result<(), CException> {
        *low_id = 0;
        *high_id = 0;
        *count = 0;

        unsafe {
            if let Some(isam) = self.x_open_pig_file()? {
                let (mut l, mut h) = (0, 0);

                isam.get_id_bounds(&mut l, &mut h, count);

                *low_id = l as i32;
                *high_id = h as i32;

                s_seq_db_fits_in_four(l)?;
                s_seq_db_fits_in_four(h)?;
                self.x_unlease_pig_file();
            }
        }
        Ok(())
    }

    /// Get the string bounds of this volume.
    pub fn get_string_bounds(&self, low_id: &mut string, high_id: &mut string, count: &mut i32) -> Result<(), CException> {
        *count = 0;
        low_id.clear();
        high_id.clear();

        unsafe {
            if let Some(isam) = self.x_open_str_file()? {
                isam.get_id_bounds_string(low_id, high_id, count);
                self.x_unlease_str_file();
            }
        }
        Ok(())
    }

    /// Apply a range of offsets to a database sequence.
    pub fn set_offset_ranges(&self, oid: i32, offset_ranges: &TRangeList, append_ranges: bool, cache_data: bool) {
        let mut cache = self.m_range_cache.lock().unwrap_or_else(|e| e.into_inner());

        if offset_ranges.is_empty() && !cache_data && !append_ranges {
            // Specifying no-cache plus an empty non-append range list
            // means that we should just remove any existing range list.
            cache.remove(&oid);
            return;
        }

        let r = cache.entry(oid).or_default();

        if r.m_ranges.is_empty() {
            if offset_ranges.is_empty() && !cache_data {
                // Nothing to do; there is no need to keep an empty list.
                cache.remove(&oid);
                return;
            }
        }

        r.set_ranges(offset_ranges, append_ranges, cache_data);
    }

    /// Flush all offset ranges cached.
    pub fn flush_offset_range_cache(&self) {
        self.m_range_cache.lock().unwrap_or_else(|e| e.into_inner()).clear();
    }

    /// Simplify the GI list configuration: if there are both a user list and volume lists of GIs
    /// only, the volume lists have been intersected with the user's, which is not needed any more.
    pub fn optimize_gi_lists(&self) {
        let m = self.m();
        let Some(user) = &m.m_user_gi_list else {
            return;
        };
        if m.m_volume_gi_lists.is_empty() || user.get_num_sis() != 0 || user.get_num_tis() != 0 {
            return;
        }

        for gilist in &m.m_volume_gi_lists {
            if gilist.get_num_sis() != 0 {
                return;
            }
            if gilist.get_num_tis() != 0 {
                return;
            }
        }

        // If we have volume GI lists, and a user gi list, and neither of
        // these uses Seq-ids or TIs, then we can detach the user gi list.
        m.m_user_gi_list = None;
    }

    /// Get the OIDs for a given sequence hash; they are added to the list.
    pub fn hash_to_oids(&self, hash: u32, oids: &mut Vec<i32>) -> Result<(), CException> {
        unsafe {
            if !self.m_hash_file_opened.load(Acquire) {
                self.x_open_hash_file()?;
            }
            let Some(isam) = &*self.m_isam_hash.get() else {
                NCBI_THROW!(CSeqDBException, eArgErr, "Hash lookup requested but no hash ISAM file found.");
            };

            isam.hash_to_oids(hash, oids)
        }
    }

    /// Attach a volume-level GI list.
    pub fn attach_volume_gi_list(&self, gilist: &Arc<CSeqDBGiList>) {
        self.m().m_volume_gi_lists.push(gilist.clone());
    }

    /// Set the MEMB_BIT filter for this volume.
    pub fn set_mem_bit(&self, mbit: i32) -> Result<(), CException> {
        let m = self.m();
        if m.m_mem_bit != 0 && mbit != m.m_mem_bit {
            NCBI_THROW!(CSeqDBException, eFileErr, "MEMB_BIT error: conflicting bit found.");
        }

        m.m_mem_bit = mbit;
        Ok(())
    }

    /// Set the OID mask type, e.g. exclude models.
    pub fn set_oid_mask_type(&self, oid_masks: i32) {
        self.m().m_oid_mask_type = oid_masks;
    }

    pub fn get_oid_mask_type(&self) -> i32 {
        self.m().m_oid_mask_type
    }

    /// Fetch the data blob for the given column and oid; it stays empty if there is none.
    pub fn get_column_blob(&self, col_id: i32, oid: i32, blob: &mut CBlastDbBlob) -> Result<(), CException> {
        match self.x_open_all_columns()?.get(col_id as usize) {
            None => Ok(()),
            Some(col) => col.get_blob(oid, blob),
        }
    }

    /// Get all metadata for the specified column.
    pub fn get_column_meta_data(&self, col_id: i32) -> Result<&BTreeMap<string, string>, CException> {
        Ok(self.x_open_all_columns()?[col_id as usize].get_meta_data())
    }

    /// List the titles of all columns, added to the set.
    pub fn list_columns(&self, titles: &mut BTreeSet<string>) -> Result<(), CException> {
        titles.extend(self.x_open_all_columns()?.iter().map(|c| c.get_title().clone()));
        Ok(())
    }

    /// Find all columns for this volume. The caller has locked the atlas.
    fn x_open_all_columns(&self) -> Result<&Vec<CSeqDBColumn>, CException> {
        if let Some(c) = self.m_columns.get() {
            return Ok(c);
        }

        let mut m_columns: Vec<CSeqDBColumn> = Vec::new();
        let pn = self.x_prot_nucl();
        let mut unique_titles = BTreeSet::new();

        for alpha in b'a'..=b'z' {
            let ei = [pn, alpha, b'a'];
            let ed = [pn, alpha, b'b'];
            let ed2 = [pn, alpha, b'c'];

            if CSeqDBColumn::column_exists(&self.m_vol_name, &ei, self.m_atlas) {
                let big = CSeqDBColumn::column_exists(&self.m_vol_name, &ed, self.m_atlas);
                let small = CSeqDBColumn::column_exists(&self.m_vol_name, &ed2, self.m_atlas);

                if !(big || small) {
                    continue;
                }

                // Prefer the data file in the byte order of this machine.
                let col = if cfg!(target_endian = "little") && small {
                    CSeqDBColumn::new(&self.m_vol_name, &ei, &ed2)?
                } else {
                    CSeqDBColumn::new(&self.m_vol_name, &ei, &ed)?
                };

                let mut errmsg = string::new();
                let mut errarg = string::new();

                // Check for various configuration errors.
                let title = col.get_title().clone();
                if !unique_titles.insert(title.clone()) {
                    errmsg = b"duplicate column title".to_vec();
                    errarg = title;
                }

                let noidc = col.get_num_oids();
                let noidv = self.m_idx.get_num_oids();

                if noidc != noidv {
                    errmsg = b"column has wrong #oids".to_vec();
                    errarg = format!("{noidc} vs {noidv}").into();
                }

                if !errmsg.is_empty() {
                    if !errarg.is_empty() {
                        errmsg = STR!(errmsg, " [", errarg, "].");
                    }

                    NCBI_THROW!(CSeqDBException, eFileErr, STR!("Error: ", errmsg));
                }

                m_columns.push(col);
            }
        }

        Ok(self.m_columns.get_or_init(|| m_columns))
    }

    /// Get the id of the column with this title, or -1.
    pub fn get_column_id(&self, title: &string) -> Result<i32, CException> {
        Ok(self.x_open_all_columns()?.iter().position(|c| c.get_title() == title).map_or(-1, |i| i as i32))
    }
}
