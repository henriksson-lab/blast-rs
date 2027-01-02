//! Titles, features found on each sequence, overlaps and best genes for Seq-entries in text ASN.1. Only for comparison with
//! tools/features/dump.cpp, by tools/features/cmp.py.
#![allow(non_upper_case_globals)]
use ncbi_toolkit::STR;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::annot_selector::*;
use ncbi_toolkit::objmgr::feat_ci::{CFeat_CI, CMappedFeat};
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::util::create_defline::CDeflineGenerator;
use ncbi_toolkit::objmgr::util::feature::{CFeatTree, get_label};
use ncbi_toolkit::objmgr::util::seq_loc_util::{self, EOverlapType::*};
use ncbi_toolkit::objmgr::util::seqtitle::get_title;
use ncbi_toolkit::objmgr::util::sequence::get_best_overlapping_feat;
use ncbi_toolkit::objtools::data_loaders::genbank::reader_snp::CSeq_annot_SNP_Info_Reader;
use ncbi_toolkit::serial::objistrasn::CObjectIStreamAsn;
use ncbi_toolkit::serial::objistrasnb::eFNP_Default;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use ncbi_toolkit::util::range::TSeqRange;
use std::io::Write;
use std::sync::Arc;

fn asn(feat: &CMappedFeat) -> Result<Vec<u8>, CException> {
    let mut feat = feat.get_mapped_feature()?.into_owned();
    let mut os = CObjectOStreamAsn::new(eFNP_Default);
    let mut prefix = "";
    if matches!(feat.data, CSeqFeatData::e_not_set) {
        // a feature from a table can be without data
        prefix = "no data ";
        feat.data = CSeqFeatData::e_Comment(());
    }
    Ok(match os.write(&feat) {
        Ok(()) => STR!(prefix, os.into_bytes()),
        Err(e) if std::env::var_os("MESSAGES").is_some() => STR!("cannot be written: ", e.get_msg(), "\n"),
        Err(_) => b"cannot be written\n".to_vec(),
    })
}

fn attempt(out: &mut Vec<u8>, what: &str, f: impl FnOnce(&mut Vec<u8>) -> Result<(), CException>) {
    if let Err(e) = f(out) {
        out.extend(STR!(what, " failed: ", e.get_msg(), "\n"));
    }
}

fn main() -> Result<(), CException> {
    let scope = CScope::new();
    let mut entries = vec![];
    let mut out = vec![];
    for path in std::env::args().skip(1) {
        let data = std::fs::read(path).unwrap_or_default();
        let mut entry: CSeq_entry = CObjectIStreamAsn::new(&data, eFNP_Default).read()?;
        let set_info = if std::env::var_os("SNP").is_some() { CSeq_annot_SNP_Info_Reader::parse(&mut entry)? } else { Default::default() };
        attempt(&mut out, "entry", |_| { entries.push(scope.add_top_level_seq_entry_with_info(&Arc::new(entry), 9, set_info)?); Ok(()) });
    }
    let mut shared = CDeflineGenerator::new();
    for bh in entries.iter().flatten() {
        let id = bh.get_access_seq_id_handle()?.as_fasta_string();
        out.extend(STR!("== ", id, "\n"));
        for flags in [0, 1, 3, 4, 8, 16, 256] {
            attempt(&mut out, "title", |out| {
                out.extend(STR!(flags.to_string(), " ", CDeflineGenerator::new().generate_defline(bh, flags)?, "\n"));
                Ok(())
            });
        }
        attempt(&mut out, "old title", |out| {
            out.extend(STR!("old ", get_title(bh)?, "\n"));
            Ok(())
        });
        let mut ok = false;
        attempt(&mut out, "title", |out| {
            out.extend(STR!("shared ", shared.generate_defline(bh, 1)?, "\n"));
            ok = true;
            Ok(())
        });
        // a new one after an exception
        if !ok {
            shared = CDeflineGenerator::new();
        }
        let mut feats: Vec<CMappedFeat> = vec![];
        for mode in 0..7 {
            let mut sel = SAnnotSelector::default();
            if mode != 0 {
                sel.set_resolve_method(if mode == 4 { eResolve_None } else { eResolve_All });
            }
            match mode {
                2 => sel.set_adaptive_depth(true),
                3 => sel.set_overlap_type(eOverlap_TotalRange),
                5 => sel.set_by_product(true),
                _ => &mut sel,
            };
            attempt(&mut out, "features", |out| {
                let len = bh.get_bioseq_length()?;
                let found = if mode == 6 { CFeat_CI::from_range(bh, TSeqRange::new(len / 3, len / 2), eNa_strand_minus, &sel)? } else { CFeat_CI::from_bioseq(bh, &sel)? };
                out.extend(STR!("mode ", mode.to_string(), ": ", found.len().to_string(), "\n"));
                for f in &found {
                    let range = f.get_range()?;
                    out.extend(STR!(range.get_from().to_string(), "..", range.get_to().to_string(), " ", asn(f)?));
                    if mode == 1 {
                        attempt(out, "label", |out| {
                            let mut label = vec![];
                            get_label(f.get_original_feature()?, &mut label, Some(&scope))?;
                            out.extend(STR!("label ", label, "\n"));
                            Ok(())
                        });
                        feats.push(f.clone());
                    }
                }
                Ok(())
            });
        }
        // everything on the parts, in the order of the search
        let all = match &bh.get_inst().ext {
            Some(CSeq_ext::e_Seg(seg)) => Some(seg.0.clone()),
            Some(CSeq_ext::e_Delta(delta)) => Some(delta.0.iter().filter_map(|d| if let CDelta_seq::e_Loc(loc) = d { Some(loc.clone()) } else { None }).collect()),
            _ => None,
        };
        if let Some(all) = all {
            let all = CSeq_loc::e_Mix(CSeq_loc_mix(all));
            for mode in 0..3 {
                attempt(&mut out, "parts", |out| {
                    let mut sel = SAnnotSelector::default();
                    if mode > 0 {
                        sel.set_resolve_method(eResolve_All);
                    }
                    if mode == 2 {
                        sel.set_overlap_type(eOverlap_TotalRange);
                    }
                    let found = CFeat_CI::from_loc(&scope, &all, &sel)?;
                    out.extend(STR!("parts ", mode.to_string(), ": ", found.len().to_string(), "\n"));
                    found.iter().try_for_each(|f| { out.extend(asn(f)?); Ok(()) })
                });
            }
        }
        let mut tree = CFeatTree::default();
        for f in feats.iter().filter(|f| f.get_feat_subtype() == CSeqFeatData::eSubtype_cdregion) {
            let mut made = false;
            attempt(&mut out, "gene", |out| {
                tree.add_genes_for_cds(&scope, f)?;
                let g = tree.get_best_gene(f)?;
                made = true;
                out.extend(STR!("gene: ", if let Some(g) = &g { asn(g)? } else { b"none\n".to_vec() }));
                Ok(())
            });
            // an exception leaves a tree half made
            if !made {
                tree = CFeatTree::default();
            }
        }
        let types = [eOverlap_Simple, eOverlap_Contained, eOverlap_Contains, eOverlap_Subset, eOverlap_SubsetRev, eOverlap_CheckIntervals, eOverlap_CheckIntRev, eOverlap_Interval];
        for (a, fa) in feats.iter().take(7).enumerate() {
            attempt(&mut out, "search", |out| {
                out.extend(b"found:");
                for f in CFeat_CI::from_loc(&scope, fa.get_location()?, SAnnotSelector::default().set_resolve_method(eResolve_All))? {
                    out.extend(format!(" {}:", f.get_feat_subtype()).bytes());
                    let range = f.get_range()?;
                    out.extend(format!("{}..{}", range.get_from(), range.get_to()).bytes());
                }
                out.push(b'\n');
                Ok(())
            });
            for (t, r#type) in types.into_iter().enumerate() {
                attempt(&mut out, "best", |out| {
                    let g = get_best_overlapping_feat(fa.get_location()?, CSeqFeatData_E_Choice::e_Gene, r#type, &scope)?;
                    out.extend(STR!("best ", t.to_string(), ": ", if let Some(g) = &g { asn(g)? } else { b"none\n".to_vec() }));
                    Ok(())
                });
            }
            for (b, fb) in feats.iter().take(7).enumerate() {
                out.extend(format!("{a}/{b}").bytes());
                for r#type in types {
                    match seq_loc_util::test_for_overlap64(fa.get_location()?, fb.get_location()?, r#type, TSeqPos::MAX, Some(&scope), false) {
                        Ok(x) => out.extend(format!(" {x}").bytes()),
                        Err(_) => out.extend(b" x"),
                    }
                }
                match seq_loc_util::compare(fa.get_location()?, fb.get_location()?, Some(&scope)) {
                    Ok(x) => out.extend(format!(" c{}", x as i32).bytes()),
                    Err(_) => out.extend(b" x"),
                }
                out.push(b'\n');
            }
        }
    }
    let _ = std::io::stdout().write_all(&out);
    Ok(())
}
