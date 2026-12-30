//! algo/blast/format/sam: alignments of BLAST in the SAM format.
use std::sync::Arc;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::ncbiutil::std_list_sort;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::align_format::align_format_util::CAlignFormatUtil;
use ncbi_toolkit::objtools::format::sam_formatter::{CSAM_Formatter, EGroupOrder, ESortOrder, SProgramInfo};

pub struct CBlast_SAM_Formatter {
    m_base: CSAM_Formatter,
    /// 0 = query as ref, 1 = subject as ref
    m_refRow: i32,
}

impl CBlast_SAM_Formatter {
    pub fn new(out: &CNcbiOstream, scope: &CScope, custom_spec: &[u8], info: &SProgramInfo) -> Result<Self, CException> {
        let mut r = CBlast_SAM_Formatter { m_base: CSAM_Formatter::new(out, scope, CSAM_Formatter::fSAM_Default), m_refRow: 1 };
        r.m_base.set_flag(CSAM_Formatter::fSAM_PlainSeqIds);
        r.x_process_custom_spec(custom_spec, info)?;
        Ok(r)
    }

    fn x_print(&mut self, mut aln: CSeq_align_set) -> Result<(), CException> {
        if self.m_refRow == 1 {
            let mut error = None;
            std_list_sort(&mut aln.0, &mut |a: &Arc<CSeq_align>, b: &Arc<CSeq_align>| {
                CAlignFormatUtil::sort_hsp_by_master_start_ascending(a, b).unwrap_or_else(|e| {
                    error.get_or_insert(e);
                    false
                })
            });
            if let Some(e) = error {
                return Err(e);
            }
        }
        self.m_base.print(&aln, self.m_refRow)
    }

    pub fn print(&mut self, aln: &CSeq_align_set) -> Result<(), CException> {
        if aln.first().is_some_and(|a| matches!(a.segs, CSeq_align_C_Segs::e_Dendiag(_))) {
            let mut d_aln = CSeq_align_set::default();
            for itr in aln.iter() {
                let mut dense_seg = CAlignFormatUtil::create_denseg_from_dendiag(itr)?;
                if let CSeq_align_C_Segs::e_Denseg(ds) = &mut dense_seg.segs {
                    std::mem::swap(dense_seg.score.get_or_insert_default(), ds.scores.get_or_insert_default());
                }
                d_aln.push(Arc::new(dense_seg));
            }
            self.x_print(d_aln)
        } else {
            self.x_print(aln.clone())
        }
    }

    fn x_process_custom_spec(&mut self, custom_spec: &[u8], info: &SProgramInfo) -> Result<(), CException> {
        let mut format_tokens: Vec<string> = Vec::new();
        NStr::split(custom_spec, b" ", &mut format_tokens, 0)?;
        self.m_base.set_program(info);
        self.m_refRow = 1;
        for token in &format_tokens {
            if token == b"SR" {
                self.m_refRow = 0;
            }
            if token == b"SQ" {
                self.m_base.set_flag(CSAM_Formatter::fSAM_SeqData);
            }
        }
        if self.m_refRow == 1 {
            self.m_base.set_group_order(EGroupOrder::eGO_Reference, string::new());
            self.m_base.set_sort_order(ESortOrder::eSO_Coordinate, string::new());
        }
        Ok(())
    }
}
