//! objects/seq/seq_id_handle, and the packing of ids of objects/seq/seq_id_tree: Seq-ids as keys.
//!
//! The original's handles point into a global table of ids, so that comparing them is fast. Here a
//! handle has the id itself, and handles are the same if `CSeq_id::compare_ordered` says that ids are, except that the tag
//! of a general id as a number and as a string are different entries of the table: `gnl|x|0` from text has the string "0".
//!
//! Handles are sorted by the number in the id, if the original packs it into the handle, those without one last. Ids with
//! the same number are in the order of the addresses of their entries of the table in the original, which is arbitrary,
//! and in the order of `compare_ordered` here.
use crate::objects::seqloc::CSeq_id;
use crate::objects::{CDbtag, CObject_id, CTextseq_id};
use std::cmp::Ordering;

#[derive(Clone, Debug)]
pub struct CSeq_id_Handle {
    m_Id: CSeq_id,
    m_Packed: i64,
}

fn s_parse_number(str: &[u8]) -> i64 {
    str.iter().fold(0, |number, c| number * 10 + (c - b'0') as i64)
}

/// `CSeq_id_Textseq_Info::ParseAcc`, `Pack`; 0 if it can't be packed
fn s_pack_textseq(tid: &CTextseq_id) -> i64 {
    let Some(acc) = tid.accession.as_ref().filter(|_| tid.name.is_none() && tid.release.is_none()) else { return 0 };
    let len = acc.len();
    let mut prefix_len = acc.iter().rposition(|c| !c.is_ascii_digit()).map_or(0, |i| i + 1);
    let Some(most_significant) = acc[prefix_len..].iter().position(|c| *c != b'0').map(|i| i + prefix_len) else { return 0 };
    let mut acc_digits = len - prefix_len;
    let real_digits = len - most_significant;
    if !(2..=12).contains(&acc_digits) || real_digits > 9 || acc_digits * 2 < prefix_len || prefix_len > 4 {
        return 0;
    }
    if acc_digits > 6 && real_digits < acc_digits {
        acc_digits = real_digits.max(6);
        prefix_len = len - acc_digits;
    }
    const kMaxPrefixLen: usize = 7;
    if prefix_len > kMaxPrefixLen {
        return 0;
    }
    s_parse_number(&acc[prefix_len..])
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
    /// Normal way of getting a handle, works for any seq-id.
    pub fn get_handle(id: &CSeq_id) -> Self {
        let m_Packed = match id {
            CSeq_id::e_Gi(gi) => *gi as i64,
            CSeq_id::e_General(dbtag) => s_pack_general(dbtag),
            _ => id.get_textseq_id().map_or(0, s_pack_textseq),
        };
        CSeq_id_Handle { m_Id: id.clone(), m_Packed }
    }

    pub fn get_seq_id(&self) -> &CSeq_id {
        &self.m_Id
    }
}

impl Ord for CSeq_id_Handle {
    fn cmp(&self, other: &Self) -> Ordering {
        // Packed (m_Packed != 0) first: zeroes are converted to a highest unsigned value by decrement.
        let packed = |id: &Self| id.m_Packed.wrapping_sub(1) as u64;
        let tag_is_str = |id: &Self| matches!(&id.m_Id, CSeq_id::e_General(dbtag) if matches!(dbtag.tag, CObject_id::e_Str(_)));
        packed(self).cmp(&packed(other)).then_with(|| self.m_Id.compare_ordered(&other.m_Id).cmp(&0)).then_with(|| tag_is_str(self).cmp(&tag_is_str(other)))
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
