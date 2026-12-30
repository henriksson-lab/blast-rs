//! objects/seq/seq_id_handle, and the packing of ids of objects/seq/seq_id_tree: Seq-ids as keys.
//!
//! The original's handles point into a global table of ids, so that comparing them is fast. Here a
//! handle has the id itself, and handles are the same if `CSeq_id::compare_ordered` says that ids are, except that the tag
//! of a general id as a number and as a string are different entries of the table: `gnl|x|0` from text has the string "0".
//!
//! Handles are sorted by the number in the id, if the original packs it into the handle, those without one last. Ids with
//! the same number are in the order of the addresses of their entries of the table in the original, which is arbitrary,
//! and in the order of `compare_ordered` here.
//!
//! What can be seen of the table is that GenBank, EMBL and DDBJ ids are in the same part of it (`CSeq_id_GB_Tree`): as long as
//! there are handles for `gb|AB000001.1`, the handle for `dbj|AB000002.1` is one for `gb|AB000002.1`, since the entry is for all
//! accessions with this prefix, number of digits and version. This is `s_PackedMap()` here.
use crate::objects::seqloc::CSeq_id;
use crate::objects::*;
use crate::STR;
use crate::corelib::string;
use std::cmp::Ordering;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock, Weak};

#[derive(Clone, Debug)]
pub struct CSeq_id_Handle {
    m_Id: CSeq_id,
    m_Packed: i64,
    /// Keeps the entry of `CSeq_id_GB_Tree`
    #[allow(dead_code)] // only kept alive
    m_Info: Option<Arc<CSeq_id_Textseq_Info>>,
}

/// `CSeq_id_Textseq_Info::TKey`: the prefix in upper case, the number of digits and the version
type TKey = (string, usize, Option<i32>);

/// An entry of `CSeq_id_GB_Tree`, there as long as handles use it
#[derive(Debug)]
struct CSeq_id_Textseq_Info {
    m_Key: TKey,
    /// Makes an id of the type of the first id of this entry
    m_Type: fn(CTextseq_id) -> CSeq_id,
}

/// `CSeq_id_GB_Tree::m_PackedMap`
fn s_PackedMap() -> MutexGuard<'static, HashMap<TKey, Weak<CSeq_id_Textseq_Info>>> {
    static MAP: OnceLock<Mutex<HashMap<TKey, Weak<CSeq_id_Textseq_Info>>>> = OnceLock::new();
    MAP.get_or_init(Mutex::default).lock().unwrap_or_else(|e| e.into_inner())
}

impl Drop for CSeq_id_Textseq_Info {
    /// `x_Unindex`
    fn drop(&mut self) {
        let mut map = s_PackedMap();
        if map.get(&self.m_Key).is_some_and(|info| info.strong_count() == 0) {
            map.remove(&self.m_Key);
        }
    }
}

/// `CSeq_id_GB_Tree::FindOrCreate`: the id as the handle has it, and the entry
fn s_find_or_create(id: &CSeq_id) -> Option<(CSeq_id, Arc<CSeq_id_Textseq_Info>)> {
    let (tid, m_Type): (_, fn(CTextseq_id) -> CSeq_id) = match id {
        CSeq_id::e_Genbank(tid) => (tid, |x| CSeq_id::e_Genbank(x)),
        CSeq_id::e_Embl(tid) => (tid, |x| CSeq_id::e_Embl(x)),
        CSeq_id::e_Ddbj(tid) => (tid, |x| CSeq_id::e_Ddbj(x)),
        _ => return None,
    };
    let (_, prefix_len, acc_digits) = s_parse_acc(tid)?;
    let m_Key = (tid.accession.as_ref()?[..prefix_len].to_ascii_uppercase(), acc_digits, tid.version);
    let mut map = s_PackedMap();
    let info = match map.get(&m_Key).and_then(Weak::upgrade) {
        Some(info) => info,
        None => {
            let info = Arc::new(CSeq_id_Textseq_Info { m_Key: m_Key.clone(), m_Type });
            map.insert(m_Key, Arc::downgrade(&info));
            info
        }
    };
    drop(map);
    Some(((info.m_Type)(tid.clone()), info))
}

fn s_parse_number(str: &[u8]) -> i64 {
    str.iter().fold(0, |number, c| number * 10 + (c - b'0') as i64)
}

/// `CSeq_id_Textseq_Info::Pack`; 0 if it can't be packed
fn s_pack_textseq(tid: &CTextseq_id) -> i64 {
    s_parse_acc(tid).map_or(0, |x| x.0)
}

/// `CSeq_id_Textseq_Info::ParseAcc`, `Pack`: the number, the length of the prefix and the number of digits
fn s_parse_acc(tid: &CTextseq_id) -> Option<(i64, usize, usize)> {
    let acc = tid.accession.as_ref().filter(|_| tid.name.is_none() && tid.release.is_none())?;
    let len = acc.len();
    let mut prefix_len = acc.iter().rposition(|c| !c.is_ascii_digit()).map_or(0, |i| i + 1);
    let most_significant = acc[prefix_len..].iter().position(|c| *c != b'0').map(|i| i + prefix_len)?;
    let mut acc_digits = len - prefix_len;
    let real_digits = len - most_significant;
    if !(2..=12).contains(&acc_digits) || real_digits > 9 || acc_digits * 2 < prefix_len || prefix_len > 4 {
        return None;
    }
    if acc_digits > 6 && real_digits < acc_digits {
        acc_digits = real_digits.max(6);
        prefix_len = len - acc_digits;
    }
    const kMaxPrefixLen: usize = 7;
    if prefix_len > kMaxPrefixLen {
        return None;
    }
    Some((s_parse_number(&acc[prefix_len..]), prefix_len, acc_digits))
}

/// `CSeq_id_General_Str_Info::Parse`, `Pack`, `CSeq_id_General_Id_Info::Pack`
fn s_pack_general(dbtag: &CDbtag) -> i64 {
    const kMinGeneralStrDigits: usize = 3;
    let str = match &dbtag.tag {
        CObject_id::e_Str(str) => str,
        CObject_id::e_Id(id) => {
            let id = *id as i64;
            return if id <= 0 { id - 1 } else { id };
        }
        _ => return 0,
    };
    // find longest digit substring
    let (mut prefix_len, mut str_digits) = (str.len(), 0);
    let (mut cur_digits, mut total_digits) = (0, 0);
    let mut i = str.len() as isize;
    while i >= 0 {
        i -= 1;
        if i >= 0 && str[i as usize].is_ascii_digit() {
            total_digits += 1;
            cur_digits += 1;
        } else {
            if str_digits == 0 || cur_digits > str_digits + 2 {
                str_digits = cur_digits;
                prefix_len = (i + 1) as usize;
            }
            cur_digits = 0;
        }
    }
    if str_digits > 9 {
        prefix_len += str_digits - 9;
        total_digits += str_digits - 9;
        str_digits = 9;
    }
    if str_digits * 3 < total_digits * 2 || str_digits < kMinGeneralStrDigits {
        // too many other digits
        return 0;
    }
    let id = s_parse_number(&str[prefix_len..prefix_len + str_digits]);
    if id <= 0 { id - 1 } else { id }
}

impl CSeq_id_Handle {
    pub(crate) fn is_packed(&self) -> bool {
        self.m_Packed != 0
    }

    /// Normal way of getting a handle, works for any seq-id.
    pub fn get_handle(id: &CSeq_id) -> Self {
        let m_Packed = match id {
            CSeq_id::e_Gi(gi) => *gi as i64,
            CSeq_id::e_General(dbtag) => s_pack_general(dbtag),
            _ => id.get_textseq_id().map_or(0, s_pack_textseq),
        };
        match s_find_or_create(id) {
            Some((m_Id, info)) => CSeq_id_Handle { m_Id, m_Packed, m_Info: Some(info) },
            None => CSeq_id_Handle { m_Id: id.clone(), m_Packed, m_Info: None },
        }
    }

    pub fn get_seq_id(&self) -> &CSeq_id {
        &self.m_Id
    }
}

/// `CSeq_id_PDB_Info::x_NormalizeDate`: whether the date is one that isn't part of the entry of `CSeq_id_PDB_Tree`
fn s_is_normal_date(rel: &CDate) -> bool {
    const kYearBits: i32 = 12;
    let CDate::e_Std(date) = rel else { return false };
    let in_range = |x: Option<i32>, max| x.is_none_or(|x| (0..=max).contains(&x));
    (1..1 << kYearBits).contains(&date.year)
        && date.month.is_none_or(|x| (1..=15).contains(&x))
        && date.day.is_none_or(|x| (1..=31).contains(&x))
        && date.season.is_none()
        && in_range(date.hour, 30)
        && in_range(date.minute, 62)
        && in_range(date.second, 62)
}

/// `CSeq_id_PDB_Tree::x_IdToStrKey`
fn s_pdb_str_key(mol: string, pid: &CPDB_seq_id) -> string {
    match (&pid.chain_id, pid.chain) {
        (Some(chain_id), _) => STR!(mol, "_", chain_id),
        (None, Some(chain)) => STR!(mol, "_", [chain as u8]),
        _ => mol,
    }
}

/// `CSeq_id_PDB_Info::Normalize`: the key in `CSeq_id_PDB_Tree`, and what is left of the release date
fn s_pdb_entry(pid: &CPDB_seq_id) -> (string, Option<&CDate>) {
    const kMolLowerCaseBits: usize = 3;
    let mut mol = pid.mol.0.clone();
    if pid.rel.as_ref().is_some_and(|rel| !s_is_normal_date(rel)) {
        // non-normalizable date, use PDB id as is
        return (s_pdb_str_key(mol, pid), pid.rel.as_ref());
    }
    mol.iter_mut().skip(1).take(kMolLowerCaseBits).for_each(|c| c.make_ascii_uppercase());
    (s_pdb_str_key(mol, pid), None)
}

/// What the original's handle refers to (`m_Info` and `m_Packed`), as text: the same for ids that have the same handle
pub(crate) fn s_identity(id: &CSeq_id) -> string {
    let tag = |tag: &CObject_id| match tag {
        CObject_id::e_Id(id) => STR!("i", id.to_string()),
        CObject_id::e_Str(str) => STR!("s", str.to_ascii_uppercase()),
        _ => vec![],
    };
    let which = [id.which() as u8, 0];
    match id {
        CSeq_id::e_Local(oid) => STR!(which, tag(oid)),
        CSeq_id::e_General(dbtag) => STR!(which, tag(&dbtag.tag), "\0", dbtag.db.to_ascii_uppercase()),
        CSeq_id::e_Pdb(pid) => {
            let (key, rel) = s_pdb_entry(pid);
            match rel {
                Some(rel) => STR!(which, key, "\0", format!("{rel:?} {} {}", pid.chain.is_some(), pid.chain_id.is_some())),
                None => STR!(which, key, [0, (pid.chain.is_some() || pid.chain_id.as_ref().is_some_and(|x| x.len() == 1)) as u8]),
            }
        }
        _ => match id.get_textseq_id() {
            Some(tid) => {
                // `CSeq_id_Textseq_Tree::x_Equals`; packed ids of nucleotide databases are of the type of the first one
                let which = if s_pack_textseq(tid) != 0 { [s_tree(id), 1] } else { which };
                let field = |x: &Option<string>| x.as_ref().map_or(vec![], |x| STR!("\x01", x));
                let nocase = |x: &Option<string>| field(x).to_ascii_uppercase();
                let version = tid.version.map(|x| x.to_string().into_bytes());
                STR!(which, nocase(&tid.accession), "\0", field(&version), "\0", nocase(&tid.name), "\0", field(&tid.release))
            }
            None => STR!(which, id.as_fasta_string().to_ascii_uppercase()),
        },
    }
}

/// Which `CSeq_id_Which_Tree` has the id: there is one for all nucleotide databases
fn s_tree(id: &CSeq_id) -> u8 {
    match id {
        CSeq_id::e_Embl(_) | CSeq_id::e_Ddbj(_) => CSeq_id_E_Choice::e_Genbank as u8,
        _ => id.which() as u8,
    }
}

/// `id1 == id2` as handles
pub(crate) fn s_is_same_id(id1: &CSeq_id, id2: &CSeq_id) -> bool {
    s_identity(id1) == s_identity(id2)
}

/// Those that `FindMatch` finds without being text ids have the same one of these: `id1` is the one that is looked for, `id2` one that is known.
fn s_is_non_text_match(id1: &CSeq_id, id2: &CSeq_id) -> bool {
    match (id1, id2) {
        // match id <-> str(number)
        (CSeq_id::e_Local(oid), CSeq_id::e_Local(oid2)) => oid.compare(oid2) == 0 && oid.get_id8().is_ok_and(|n| i32::try_from(n).is_ok()),
        (CSeq_id::e_General(dbtag), CSeq_id::e_General(dbtag2)) => {
            dbtag.db.eq_ignore_ascii_case(&dbtag2.db) && dbtag.tag.compare(&dbtag2.tag) == 0 && dbtag.tag.get_id8().is_ok_and(|n| (0..=i32::MAX as i64).contains(&n))
        }
        (CSeq_id::e_Pdb(pid), CSeq_id::e_Pdb(pid2)) => {
            // the id is as it was given, so one in lower case isn't found
            let (key2, rel2) = s_pdb_entry(pid2);
            // Ignore date if not set in id
            s_pdb_str_key(pid.mol.0.clone(), pid) == key2 && (pid.rel.is_none() || rel2.is_some_and(|rel2| pid.rel.as_ref() == Some(rel2)))
        }
        _ => false,
    }
}

/// `x_IsDefaultSwissprotRelease`
fn x_is_default_swissprot_release(release: &[u8]) -> bool {
    release == b"reviewed" || release == b"unreviewed"
}

/// `GetMatchingHandles(eAllowWeakMatch)` of `id` contains `tst_id`, if that is known: text ids match those of all types
pub(crate) fn s_is_match(id: &CSeq_id, tst_id: &CSeq_id) -> bool {
    if s_is_same_id(id, tst_id) {
        return true;
    }
    let (Some(tid), Some(tst)) = (id.get_textseq_id(), tst_id.get_textseq_id()) else { return s_is_non_text_match(id, tst_id) };
    let same = |a: &Option<string>, b: &Option<string>| a.as_ref().zip(b.as_ref()).is_some_and(|(a, b)| a.eq_ignore_ascii_case(b));
    // `x_FindMatchByAcc`
    if same(&tid.accession, &tst.accession) && (tid.version.is_none() || tid.version == tst.version) {
        return true;
    }
    // `x_FindMatchByName`
    let release_matches = match (&tid.release, &tst.release) {
        (None, _) => true,
        (Some(release), None) => matches!(tst_id, CSeq_id::e_Swissprot(_)) && x_is_default_swissprot_release(release),
        (a, b) => a == b,
    };
    if same(&tid.name, &tst.name) && !(tid.accession.is_some() && tst.accession.is_some()) && release_matches {
        return true;
    }
    // only name
    matches!(id, CSeq_id::e_Pir(_) | CSeq_id::e_Prf(_))
        && (&tid.version, &tid.name, &tid.release) == (&None, &None, &None)
        && same(&tid.accession, &tst.name)
        && (&tst.accession, &tst.version, &tst.release) == (&None, &None, &None)
}

/// `GetReverseMatchingHandles` of `id` contains `tst_id`, if that is known: it is the same or a weaker form of the id
pub(crate) fn s_is_reverse_match(id: &CSeq_id, tst_id: &CSeq_id) -> bool {
    if s_is_same_id(id, tst_id) {
        return true;
    }
    if let (CSeq_id::e_Pdb(pid), CSeq_id::e_Pdb(pid2)) = (id, tst_id) {
        // find id without release date
        let (key2, rel2) = s_pdb_entry(pid2);
        return pid.rel.is_some() && rel2.is_none() && s_pdb_str_key(pid.mol.0.clone(), pid) == key2;
    }
    let (Some(tid), Some(tst)) = (id.get_textseq_id(), tst_id.get_textseq_id()) else { return false };
    // `x_FindRevMatchByAcc`
    s_tree(id) == s_tree(tst_id)
        && tid.accession.as_ref().zip(tst.accession.as_ref()).is_some_and(|(a, b)| a.eq_ignore_ascii_case(b))
        && (tst.version.is_none() || tst.version == tid.version)
}

/// `CSeq_id_Handle::IsBetter`
pub(crate) fn s_is_better(id1: &CSeq_id, id2: &CSeq_id) -> bool {
    s_tree(id1) == s_tree(id2) && id1.get_textseq_id().and_then(|x| x.version) > id2.get_textseq_id().and_then(|x| x.version)
}

impl Ord for CSeq_id_Handle {
    fn cmp(&self, other: &Self) -> Ordering {
        // Packed (m_Packed != 0) first: zeroes are converted to a highest unsigned value by decrement.
        let packed = |id: &Self| id.m_Packed.wrapping_sub(1) as u64;
        packed(self).cmp(&packed(other)).then_with(|| self.m_Id.compare_ordered(&other.m_Id).cmp(&0)).then_with(|| {
            // packed text ids and GIs differ in what was compared
            if self.m_Packed != 0 && !matches!(self.m_Id, CSeq_id::e_General(_)) { Ordering::Equal } else { s_identity(&self.m_Id).cmp(&s_identity(&other.m_Id)) }
        })
    }
}

impl PartialOrd for CSeq_id_Handle {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for CSeq_id_Handle {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for CSeq_id_Handle {}
