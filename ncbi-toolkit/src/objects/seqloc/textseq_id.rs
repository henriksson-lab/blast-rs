//! objects/seqloc/Textseq_id
use super::CTextseq_id;
use super::seq_id::CSeqIdException;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::{CTempString, NStr};
use crate::corelib::string;
use crate::{NCBI_THROW, STR};

impl CTextseq_id {
    /// `Set()`, which leaves nothing of the old value.
    pub fn from_parts(acc_in: CTempString, name_in: CTempString, version: i32, release_in: CTempString, allow_dot_version: bool) -> Result<Self, CException> {
        let mut r = CTextseq_id::default();
        // Perform general sanity checks up front.
        if version < 0 {
            NCBI_THROW!(CSeqIdException, eFormat, STR!("Unexpected negative version ", version.to_string(), " for accession ", acc_in));
        }

        let acc = NStr::truncate_spaces(acc_in);
        let name = NStr::truncate_spaces(name_in);
        let release = NStr::truncate_spaces(release_in);

        if !acc.is_empty() {
            let idx = if allow_dot_version { acc.iter().rposition(|&c| c == b'.') } else { None };
            match idx {
                None => {
                    // no version within acc
                    r.accession = Some(acc.to_vec());
                    // any standalone version is ok
                    r.version = (version > 0).then_some(version);
                }
                Some(idx) => {
                    // accession.version
                    let ver = NStr::string_to_non_negative_int(&acc[idx + 1..]);
                    if ver <= 0 {
                        NCBI_THROW!(CSeqIdException, eFormat, STR!("Version embedded in accession ", acc, " is not a positive integer"));
                    } else if version > 0 && ver != version {
                        NCBI_THROW!(CSeqIdException, eFormat, STR!("Incompatible version ", version.to_string(), " supplied for accession ", acc));
                    }
                    r.accession = Some(acc[..idx].to_vec());
                    r.version = Some(ver);
                }
            }
        }

        r.name = (!name.is_empty()).then(|| name.to_vec());

        if acc.is_empty() && name.is_empty() {
            NCBI_THROW!(
                CSeqIdException,
                eFormat,
                STR!("Accession and name missing for Textseq-id (but got version ", version.to_string(), ", release ", release, ")")
            );
        }
        r.release = (!release.is_empty()).then(|| release.to_vec());
        Ok(r)
    }

    /// comparison function
    pub fn r#match(&self, tsip2: &CTextseq_id) -> bool {
        // Check Accessions first, then try name
        for (a, b) in [(&self.accession, &tsip2.accession), (&self.name, &tsip2.name)] {
            if let (Some(a), Some(b)) = (a, b) {
                return NStr::equal_nocase(a, b)
                    && match (self.version, tsip2.version) {
                        (Some(a), Some(b)) => a == b,
                        _ => true,
                    };
            }
        }
        //nothing to compare
        false
    }

    /// comparison function
    pub fn compare(&self, tsip2: &CTextseq_id) -> i32 {
        fn text(a: &Option<string>, b: &Option<string>) -> i32 {
            match (a, b) {
                (Some(a), Some(b)) => NStr::compare_nocase(a, b),
                _ => a.is_some() as i32 - b.is_some() as i32,
            }
        }
        // Check Accessions first
        // no-accession before accession
        let diff = text(&self.accession, &tsip2.accession);
        if diff != 0 {
            return diff;
        }
        // Check version
        // no-version before version, smaller version first
        let diff = match (self.version, tsip2.version) {
            (Some(a), Some(b)) => a.wrapping_sub(b),
            (a, b) => a.is_some() as i32 - b.is_some() as i32,
        };
        if diff != 0 {
            return diff;
        }
        if self.accession.is_some() && self.version.is_some() {
            // acc.ver are the same -> equal Seq-ids
            return 0;
        }
        // Check name
        // no-name before name
        text(&self.name, &tsip2.name)
    }

    /// format the contents FASTA string style
    pub fn as_fasta_string(&self, s: &mut string, allow_version: bool) {
        if let Some(acc) = &self.accession {
            s.extend_from_slice(acc); // no Upcase per Ostell - Karl 7/2001
            if let Some(version) = self.version
                && allow_version
                && version != 0
            {
                s.extend_from_slice(format!(".{version}").as_bytes());
            }
        }
        s.push(b'|');
        s.extend_from_slice(self.name.as_deref().unwrap_or_default()); // no Upcase per Ostell - Karl 7/2001
    }
}
