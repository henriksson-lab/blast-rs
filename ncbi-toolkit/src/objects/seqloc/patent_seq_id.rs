//! objects/seqloc/Patent_seq_id
use super::CPatent_seq_id;
use crate::STR;
use crate::corelib::string;
use crate::objects::biblio::CId_pat_C_Id;

impl CPatent_seq_id {
    /// comparison function
    pub fn r#match(&self, psip2: &CPatent_seq_id) -> bool {
        self.seqid == psip2.seqid && self.cit.r#match(&psip2.cit)
    }

    /// Different patents are ordered by address, as in the original.
    pub fn compare(&self, psip2: &CPatent_seq_id) -> i32 {
        match self.seqid.wrapping_sub(psip2.seqid) {
            0 if self.cit.r#match(&psip2.cit) => 0,
            0 if (self as *const Self) < psip2 as *const Self => -1,
            0 => 1,
            ret => ret,
        }
    }

    /// format a FASTA style string
    pub fn as_fasta_string(&self, s: &mut string) {
        let idp = &self.cit;
        s.extend_from_slice(&STR!(idp.country, "|")); // no Upcase per Ostell - Karl 7/2001
        s.extend_from_slice(idp.get_some_number());
        if !matches!(idp.id, CId_pat_C_Id::e_Number(_)) {
            s.extend_from_slice(idp.doc_type.as_deref().unwrap_or_default());
        }
        s.extend_from_slice(&STR!("|", self.seqid.to_string()));
    }
}
