//! objmgr/util/seqtitle: `sequence::GetTitle`, the older way to get a title of a sequence. Only makembindex uses it.
//!
//! Left out: what needs descriptors of the source or the molecule, or features (the titles of HTGS, WGS and TSA
//! records, chromosomes, organisms, proteins and segmented sequences). Nucleotide sequences of FASTA files and BLAST databases
//! have none of these. A sequence that has them is an error.
use crate::NCBI_THROW;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::objmgr_exception::CObjMgrException;
use crate::objmgr::seqdesc_ci::seqdesc_ci;

fn s_starts_with_nocase(s: &[u8], what: &[u8]) -> bool {
    s.len() >= what.len() && s[..what.len()].eq_ignore_ascii_case(what)
}

/// `GetTitle(hnd)` with the default flags
pub fn get_title(hnd: &CBioseq_Handle) -> Result<string, CException> {
    let mut prefix = "";
    let mut pdb_id = None;
    let mut pat_id = None;
    let mut third_party = false;
    let mut tpa_exp = false;
    let mut tpa_inf = false;

    for id in hnd.get_ids() {
        match id {
            CSeq_id::e_Tpg(_) | CSeq_id::e_Tpe(_) | CSeq_id::e_Tpd(_) => third_party = true,
            CSeq_id::e_Pdb(pdb) => pdb_id = Some(pdb),
            CSeq_id::e_Patent(pat) => pat_id = Some(pat),
            _ => {}
        }
    }

    let has_source = !seqdesc_ci(hnd, CSeqdesc_E_Choice::e_Source, 0)?.is_empty();
    if has_source || !seqdesc_ci(hnd, CSeqdesc_E_Choice::e_Molinfo, 0)?.is_empty() || hnd.is_protein() || hnd.get_inst().repr == CSeq_inst::eRepr_seg {
        NCBI_THROW!(CObjMgrException, eNotImplemented, "GetTitle() of sequences with a source, molecule information or segments, and of proteins, is not supported in this version");
    }

    if third_party {
        let gb = seqdesc_ci(hnd, CSeqdesc_E_Choice::e_Genbank, 0)?;
        let embl = seqdesc_ci(hnd, CSeqdesc_E_Choice::e_Embl, 0)?;
        let mut keywords = match gb.first() {
            Some(CSeqdesc::e_Genbank(gb)) => gb.keywords.as_ref(),
            _ => None,
        };
        if keywords.is_none()
            && let Some(CSeqdesc::e_Embl(embl)) = embl.first()
        {
            keywords = embl.keywords.as_ref();
        }

        for it in keywords.into_iter().flatten() {
            if it.eq_ignore_ascii_case(b"TPA:experimental") {
                tpa_exp = true;
            } else if it.eq_ignore_ascii_case(b"TPA:inferential") {
                tpa_inf = true;
            }
        }
    }

    let mut title = match seqdesc_ci(hnd, CSeqdesc_E_Choice::e_Title, 0)?.into_iter().next() {
        Some(CSeqdesc::e_Title(title)) => title,
        _ => string::new(),
    };

    while title.last().is_some_and(|c| b". ".contains(c)) {
        title.pop();
    }

    if title.is_empty()
        && let Some(pdb_id) = pdb_id
    {
        for it in seqdesc_ci(hnd, CSeqdesc_E_Choice::e_Pdb, 0)? {
            let CSeqdesc::e_Pdb(pdb) = &it else { continue };
            if let Some(compound) = pdb.compound.first() {
                let chain = pdb_id.get_chain() as u8;
                if matches!(chain, b' '..=b'~') {
                    title = STR!("Chain ", [chain], ", ");
                }
                title.extend_from_slice(compound);
                break;
            }
        }
    }

    if title.is_empty()
        && let Some(pat_id) = pat_id
    {
        let number: &[u8] = match &pat_id.cit.id {
            CId_pat_C_Id::e_Number(n) | CId_pat_C_Id::e_App_number(n) => n,
            _ => b"",
        };
        title = STR!("Sequence ", pat_id.seqid.to_string(), " from Patent ", pat_id.cit.country, " ", number);
    }

    if third_party && !title.is_empty() {
        let tpa_start = s_starts_with_nocase(&title, b"TPA: ");
        if tpa_exp {
            if !s_starts_with_nocase(&title, b"TPA_exp:") {
                prefix = "TPA_exp: ";
                if tpa_start {
                    title.drain(..5);
                }
            }
        } else if tpa_inf {
            if !s_starts_with_nocase(&title, b"TPA_inf:") {
                prefix = "TPA_inf: ";
                if tpa_start {
                    title.drain(..5);
                }
            }
        } else if !tpa_start {
            prefix = "TPA: ";
        }
    }

    Ok(STR!(prefix, title))
}
