//! algo/blast/blast_sra_input: the reads of SRA runs as queries.
use super::api::sseqloc::{CBlastSearchQuery, SSeqLoc};
use super::blastinput::blast_input::{CBlastInputSource, CBlastInputSourceOMF};
use super::core::blast_query_info::{eFirstSegment, eLastSegment};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::sra::readers::sra::csraread::{CCSraDb, CCSraShortReadIterator, eRefId_SEQ_ID};
use ncbi_toolkit::sra::readers::sra::vdbread::CVDBMgr;
use std::sync::Arc;

pub struct CSraInputSource {
    m_It: CCSraShortReadIterator,
    /// SRA accessions
    m_Accessions: Vec<string>,
    /// Current SRA accession
    m_ItAcc: usize,
    /// Number of bases added in the last call to GetNextSequence()
    m_BasesAdded: TSeqPos,
    /// Are queries paired
    m_IsPaired: bool,
    /// What `End` would throw; `check_end` gives it
    m_Error: Option<CException>,
}

/// The reads of a run, from the first one on
fn s_open(mgr: &CVDBMgr, accession: &string) -> Result<CCSraShortReadIterator, CException> {
    let db = Arc::new(CCSraDb::new(mgr, accession, accession, eRefId_SEQ_ID)?);
    CCSraShortReadIterator::all(&db)
}

/// The description that tells magicblast which read of a pair this is
fn s_mapping(segment: i32) -> CSeqdesc {
    let field = CUser_field { label: CObject_id::e_Str("has_pair".into()), num: None, data: CUser_field_C_Data::e_Int(segment) };
    CSeqdesc::e_User(CUser_object { type_: CObject_id::e_Str("Mapping".into()), data: vec![field], ..Default::default() })
}

impl CSraInputSource {
    /// `check_for_pairs`: the reads of a spot are a pair. `cache_enabled`: the library keeps downloaded data in local files.
    pub fn new(accessions: &[string], check_for_pairs: bool, cache_enabled: bool) -> Result<Self, CException> {
        // initialize SRA access
        let mgr = CVDBMgr::new()?;
        // disable SRA cache
        if !cache_enabled {
            mgr.disable_cache()?;
        }
        let m_It = s_open(&mgr, deref(accessions.first())?)?;
        Ok(CSraInputSource { m_It, m_Accessions: accessions.to_vec(), m_ItAcc: 0, m_BasesAdded: 0, m_IsPaired: check_for_pairs, m_Error: None })
    }

    fn x_at_end(&self) -> bool {
        self.m_ItAcc == self.m_Accessions.len()
    }

    /// Advance to the next SRA accession
    fn x_next_accession(&mut self) -> Result<(), CException> {
        if self.x_at_end() {
            return Ok(());
        }
        self.m_ItAcc += 1;
        if !self.x_at_end() {
            self.m_It = s_open(&CVDBMgr::new()?, &self.m_Accessions[self.m_ItAcc])?;
        }
        Ok(())
    }

    fn x_end(&mut self) -> bool {
        if self.m_Error.is_none() && !self.m_It.is_valid() {
            self.m_Error = self.x_next_accession().err();
        }
        self.m_Error.is_none() && self.x_at_end()
    }

    fn x_check_end(&mut self) -> Result<bool, CException> {
        let end = self.x_end();
        self.m_Error.take().map_or(Ok(end), Err)
    }

    /// Read one sequence; none if it is a technical read
    fn x_read_one_seq(&mut self) -> Result<Option<CBioseq>, CException> {
        if self.m_It.is_technical_read()? {
            return Ok(None);
        }
        let sequence = self.m_It.get_read_data()?;
        let mut bioseq = CBioseq { id: vec![self.m_It.get_short_seq_id()], ..Default::default() };
        bioseq.inst.mol = CSeq_inst::eMol_na;
        bioseq.inst.repr = CSeq_inst::eRepr_raw;
        bioseq.inst.length = Some(sequence.len() as TSeqPos);
        self.m_BasesAdded += sequence.len() as TSeqPos;
        bioseq.inst.seq_data = Some(CSeq_data::e_Iupacna(CIUPACna(sequence)));
        // store quality scores
        bioseq.annot = Some(vec![self.m_It.get_quality_graph_annot()?]);
        Ok(Some(bioseq))
    }

    /// Read one or two sequences, if they are of the same spot
    fn x_read_pairs(&mut self, bioseq_set: &mut CBioseq_set) -> Result<(), CException> {
        if !self.m_It.is_valid() {
            self.x_next_accession()?;
        }
        if self.x_at_end() {
            return Ok(());
        }

        // read one sequence and remember spot id
        let spot = self.m_It.get_spot_id();
        let first = bioseq_set.seq_set.len();
        // a technical read is a null pointer in the original
        let bioseq = deref(self.x_read_one_seq()?)?;
        bioseq_set.seq_set.push(CSeq_entry::e_Seq(bioseq.into()));

        // move to the next sequence
        self.m_It.next()?;
        if !self.m_It.is_valid() {
            return Ok(());
        }

        // if the current sequence has the same spot id, read current sequence as a mate, otherwise continue the loop
        if self.m_It.get_spot_id() == spot {
            let bioseq = deref(self.x_read_one_seq()?)?;
            bioseq_set.seq_set.push(CSeq_entry::e_Seq(bioseq.into()));
            // set pair information for sequences
            for (entry, segment) in bioseq_set.seq_set[first..].iter_mut().zip([eFirstSegment, eLastSegment]) {
                if let CSeq_entry::e_Seq(bioseq) = entry {
                    bioseq.descr.get_or_insert_default().0.push(s_mapping(segment as i32));
                }
            }
            self.m_It.next()?;
        }
        Ok(())
    }

    /// Get the next sequence as a location
    fn x_get_next_seq_loc(&mut self, scope: &CScope) -> Result<CSeq_loc, CException> {
        self.m_BasesAdded = 0;
        let mut seq = None;
        // technical reads result in empty seq_entry
        while !self.x_at_end() && seq.is_none() {
            if !self.m_It.is_valid() {
                self.x_next_accession()?;
            }
            if !self.x_at_end() {
                seq = self.x_read_one_seq()?;
                self.m_It.next()?;
            }
        }
        let seq = deref(seq)?;
        let length = seq.inst.length.unwrap_or(0);
        let seqloc = CSeq_loc::from_interval(&seq.id[0], 0, length.wrapping_sub(1), eNa_strand_both);
        scope.add_top_level_seq_entry(&Arc::new(CSeq_entry::e_Seq(seq.into())), CObjectManager::kPriority_Default)?;
        Ok(seqloc)
    }
}

impl CBlastInputSourceOMF for CSraInputSource {
    /// Get the next sequence, or two if there are pairs
    fn get_next_sequence(&mut self, bioseq_set: &mut CBioseq_set) -> Result<i32, CException> {
        self.m_BasesAdded = 0;
        // read sequences
        if self.m_IsPaired {
            self.x_read_pairs(bioseq_set)?;
        } else {
            if !self.m_It.is_valid() {
                self.x_next_accession()?;
            }
            if !self.x_at_end() {
                let bioseq = deref(self.x_read_one_seq()?)?;
                bioseq_set.seq_set.push(CSeq_entry::e_Seq(bioseq.into()));
                self.m_It.next()?;
            }
        }
        Ok(self.m_BasesAdded as i32)
    }

    fn end(&mut self) -> bool {
        self.x_end()
    }

    fn check_end(&mut self) -> Result<bool, CException> {
        self.x_check_end()
    }
}

impl CBlastInputSource for CSraInputSource {
    fn get_next_s_seq_loc(&mut self, scope: &CScope) -> Result<SSeqLoc, CException> {
        Ok(SSeqLoc::new(Arc::new(self.x_get_next_seq_loc(scope)?), scope.clone()))
    }

    fn get_next_sequence(&mut self, scope: &CScope) -> Result<CBlastSearchQuery, CException> {
        CBlastSearchQuery::new(Arc::new(self.x_get_next_seq_loc(scope)?), scope.clone())
    }

    fn end(&mut self) -> bool {
        self.x_end()
    }

    fn check_end(&mut self) -> Result<bool, CException> {
        self.x_check_end()
    }
}
