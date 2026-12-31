//! objtools/blast/seqdb_writer/writedb_impl: implementation of the class that writes databases.
//!
//! `m_Volume` of the original is the last one of the list while `m_HaveVolume`. The classes that look for duplicate ids
//! in ISAM files (`CWriteDB_IsamKey`, `s_CheckDuplicateIds`) and `s_AbsMax` aren't called in the original and left out.
use super::mask_info_registry::CMaskInfoRegistry;
use super::writedb::{CMaskedRangesVector, CWriteDB};
use super::writedb_column::TColumnMeta;
use super::writedb_convert::*;
use super::writedb_error::CWriteDBException;
use super::writedb_general::write_db_find_sequence_length;
use super::writedb_gimask::CWriteDB_GiMask;
use super::writedb_lmdb::*;
use super::writedb_volume::CWriteDB_Volume;
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::{CException, terminate_in_destructor};
use crate::corelib::ncbifile::CDirEntry;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiOfstream;
use crate::corelib::ncbitime::CTime;
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::string;
use crate::objects::blastdb::blast_def_line::TTaxIds;
use crate::objects::*;
use crate::objmgr::bioseq_handle::EVectorCoding::eCoding_NotSet;
use crate::objmgr::scope::CBioseq_Handle;
use crate::objmgr::seq_vector::CSeqVector;
use crate::objtools::blast::seqdb_reader::r#impl::seqdb_lmdb::*;
use crate::objtools::blast::seqdb_reader::r#impl::seqdbvol::seq_db_unpack_ambiguities;
use crate::objtools::blast::seqdb_reader::seqdbblob::*;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use crate::objtools::blast::seqdb_reader::seqdbobj::*;
use crate::serial::CUnassignedMember;
use crate::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use crate::serial::objostrasnb::CObjectOStreamAsnBinary;
use crate::util::sequtil::{CSeqConvert, CSeqUtil};
use crate::{NCBI_THROW, STR};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// Default number of entries that the LMDB writers reserve
const DEFAULT_CAPACITY: u64 = 500000;

/// The members are in the order in which the original destroys them.
pub struct CWriteDB_Impl {
    m_Taxdb: Option<CWriteDB_TaxID>,
    m_Lmdbdb: Option<CWriteDB_LMDB>,
    m_MaskAlgoRegistry: CMaskInfoRegistry,
    /// Two blobs for each column; the second one is for the other byte order.
    m_Blobs: Vec<CBlastDbBlob<'static>>,
    m_HaveBlob: Vec<i32>,
    m_VolumeList: Vec<CWriteDB_Volume>,
    m_HaveVolume: bool,

    m_Dbname: string,
    m_Protein: bool,
    m_Title: string,
    m_Date: string,
    m_MaxFileSize: u64,
    m_MaxVolumeLetters: u64,
    m_Indices: i32,
    m_Closed: bool,
    m_MaskedLetters: string,
    m_MaskByte: string,
    m_MaskLookup: Vec<u8>,
    m_MaskDataColumn: i32,
    m_MaskAlgoMap: BTreeMap<i32, i32>,
    m_ParseIDs: bool,
    m_UseGiMask: bool,
    m_DbVersion: EBlastDbVersion,
    m_ColumnTitles: Vec<string>,
    m_ColumnMetas: Vec<TColumnMeta>,
    m_GiMasks: Vec<CWriteDB_GiMask>,

    // The current sequence
    m_Bioseq: Option<Arc<CBioseq>>,
    m_SeqVector: Option<CSeqVector>,
    m_Deflines: Option<CBlast_def_line_set>,
    m_Ids: Vec<CSeq_id>,
    m_Linkouts: Vec<Vec<i32>>,
    m_Memberships: Vec<Vec<i32>>,
    m_Pig: i32,
    m_Hash: i32,
    m_SeqLength: i32,
    m_HaveSequence: bool,

    // Cooked
    m_Sequence: string,
    m_Ambig: string,
    m_BinHdr: string,
    m_TaxIds: BTreeSet<TTaxId>,

    m_LongSeqId: bool,
    m_LmdbOid: i32,
    m_limitDefline: bool,
    m_OidMasks: u64,
    m_ScanBioseq4CFastaReaderUsrObjct: bool,
}

fn s_get_length(si: &CSeq_inst) -> Result<TSeqPos, CException> {
    CUnassignedMember::get(&si.length, "CSeq_inst::GetLength()", "NCBI-Sequence::Seq-inst.length").copied()
}

fn s_limit_deflines(deflines: &mut CBlast_def_line_set) {
    const kGenBankLimit: i32 = 5;
    const kGenBankScore: i32 = 500;

    if deflines.0.len() <= kGenBankLimit as usize {
        return;
    }
    deflines.sort_by_seq_id_rank(true, true);
    let best = |df: &CBlast_def_line| find_best_choice(&df.seqid, CSeq_id::blast_score).cloned();
    if best(&deflines.0[0]).is_none_or(|id| id.is_local()) {
        return;
    }

    let mut tax_ids = TTaxIds::new();
    let mut gb_count = 0;
    let mut df_set = Vec::new();
    let mut tmp_gb_list = Vec::new();
    for df in std::mem::take(&mut deflines.0) {
        // The rank of a missing id
        let score = best(&df).map_or(i32::MAX, |id| id.blast_score());
        let df_taxids = df.get_tax_ids();
        if score >= kGenBankScore {
            let orig_size = tax_ids.len();
            tax_ids.extend(df_taxids);
            if orig_size == tax_ids.len() {
                // No new tax ids: remove it
                if gb_count < 5 {
                    tmp_gb_list.push(df);
                }
                continue;
            } else {
                gb_count += 1;
            }
        } else {
            tax_ids.extend(df_taxids);
        }
        df_set.push(df);
    }

    let mut tmp_gb_list = tmp_gb_list.into_iter();
    while gb_count < kGenBankLimit {
        let Some(df) = tmp_gb_list.next() else { break };
        df_set.push(df);
        gb_count += 1;
    }
    deflines.0 = df_set;
}

/// Make sure that empty lists aren't in the deflines. The original has a parameter to change a copy
/// (`s_EditDeflineSet`); here the caller has the only one.
fn s_check_empty_lists(bdls: &mut CBlast_def_line_set) {
    for defline in &mut bdls.0 {
        if defline.memberships.as_ref().is_some_and(|l| l.is_empty()) {
            defline.memberships = None;
        }
        if defline.links.as_ref().is_some_and(|l| l.is_empty()) {
            defline.links = None;
        }
    }
}

fn s_edit_defline_set(deflines: &mut Option<CBlast_def_line_set>) -> Result<&mut CBlast_def_line_set, CException> {
    deref(deflines.as_ref())?;
    let bdls = deflines.as_mut().unwrap();
    s_check_empty_lists(bdls);
    Ok(bdls)
}

fn s_use_fasta_reader_deflines(bioseq: &CBioseq, deflines: &Option<CBlast_def_line_set>, long_seqid: bool) -> bool {
    let Some(deflines) = deflines else {
        return false;
    };

    // Bioseq has only a local id, or one that is only used for old databases
    match bioseq.get_non_local_id() {
        None => return true,
        Some(id) if !long_seqid && matches!(id, CSeq_id::e_Prf(_) | CSeq_id::e_Pir(_)) => return true,
        _ => {}
    }

    // Bioseq has a non-local id: only use the deflines if they have one, too.
    deflines.0.iter().any(|iter| find_best_choice(&iter.seqid, CSeq_id::best_rank_score).is_some_and(|id| !id.is_local()))
}

fn s_escape_colon(r#in: &string) -> string {
    // This escape is used so that columns can be split on ":"
    NStr::replace(r#in, b":", b"\x01")
}

/// `new CSeq_id(CSeq_id::e_Local, label)`
pub(super) fn s_local_id(label: &string) -> Result<CSeq_id, CException> {
    CSeq_id::from_parts(CSeq_id_E_Choice::e_Local, label, b"", 0, b"")
}

/// An id made from a number, for sequences whose ids aren't parsed
fn s_ordinal_id(oid: i32) -> CSeq_id {
    CSeq_id::e_General(CDbtag { db: b"BL_ORD_ID".to_vec(), tag: CObject_id::e_Id(oid) })
}

const TAB_REPLACEMENT: &[u8] = b"   ";

impl CWriteDB_Impl {
    pub fn new(
        dbname: &string,
        protein: bool,
        title: &string,
        indices: i32,
        parse_ids: bool,
        long_ids: bool,
        use_gi_mask: bool,
        dbver: EBlastDbVersion,
        limit_defline: bool,
        oid_masks: u64,
        scan_bioseq_4_cfastareader_usrobj: bool,
    ) -> Result<Self, CException> {
        let now = CTime::current();

        let mut date = now.as_string(b"b d, Y  ")?;
        let t = now.as_string(b"H:m P")?;
        date.extend_from_slice(if t[0] == b'0' { &t[1..] } else { &t });

        Ok(CWriteDB_Impl {
            m_Taxdb: None,
            m_Lmdbdb: None,
            m_MaskAlgoRegistry: CMaskInfoRegistry::default(),
            m_Blobs: Vec::new(),
            m_HaveBlob: Vec::new(),
            m_VolumeList: Vec::new(),
            m_HaveVolume: false,
            m_Dbname: dbname.clone(),
            m_Protein: protein,
            m_Title: title.clone(),
            m_Date: date,
            m_MaxFileSize: 0,
            m_MaxVolumeLetters: 0,
            m_Indices: indices,
            m_Closed: false,
            m_MaskedLetters: string::new(),
            m_MaskByte: string::new(),
            m_MaskLookup: Vec::new(),
            m_MaskDataColumn: -1,
            m_MaskAlgoMap: BTreeMap::new(),
            m_ParseIDs: parse_ids,
            m_UseGiMask: use_gi_mask,
            m_DbVersion: dbver,
            m_ColumnTitles: Vec::new(),
            m_ColumnMetas: Vec::new(),
            m_GiMasks: Vec::new(),
            m_Bioseq: None,
            m_SeqVector: None,
            m_Deflines: None,
            m_Ids: Vec::new(),
            m_Linkouts: Vec::new(),
            m_Memberships: Vec::new(),
            m_Pig: 0,
            m_Hash: 0,
            m_SeqLength: 0,
            m_HaveSequence: false,
            m_Sequence: string::new(),
            m_Ambig: string::new(),
            m_BinHdr: string::new(),
            m_TaxIds: BTreeSet::new(),
            m_LongSeqId: long_ids,
            m_LmdbOid: 0,
            m_limitDefline: if protein { limit_defline } else { false },
            m_OidMasks: oid_masks,
            m_ScanBioseq4CFastaReaderUsrObjct: scan_bioseq_4_cfastareader_usrobj,
        })
    }

    /// `m_Volume`
    fn x_volume(&mut self) -> Option<&mut CWriteDB_Volume> {
        if self.m_HaveVolume { self.m_VolumeList.last_mut() } else { None }
    }

    fn x_reset_sequence_data(&mut self) {
        self.m_Bioseq = None;
        self.m_SeqVector = None;
        self.m_Deflines = None;
        self.m_Ids.clear();
        self.m_Linkouts.clear();
        self.m_Memberships.clear();
        self.m_Pig = 0;
        self.m_Hash = 0;
        self.m_SeqLength = 0;

        self.m_Sequence.clear();
        self.m_Ambig.clear();
        self.m_BinHdr.clear();
        self.m_TaxIds.clear();

        self.m_HaveBlob.fill(0);
        for iter in &mut self.m_Blobs {
            iter.clear();
        }
    }

    /// Add a sequence as raw data in the format of the database.
    pub fn add_sequence_raw(&mut self, seq: &[u8], ambig: &[u8]) -> Result<(), CException> {
        // Publish previous sequence (if any)
        self.x_publish()?;

        // Blank slate for new sequence.
        self.x_reset_sequence_data();

        self.m_Sequence.extend_from_slice(seq);
        self.m_Ambig.extend_from_slice(ambig);

        if self.m_Indices & CWriteDB::eAddHash != 0 {
            self.x_compute_hash_raw(seq, ambig)?;
        }

        self.x_set_have_sequence();
        Ok(())
    }

    /// Add a sequence as a CBioseq.
    pub fn add_sequence(&mut self, bs: &Arc<CBioseq>) -> Result<(), CException> {
        // Publish previous sequence (if any)
        self.x_publish()?;

        // Blank slate for new sequence.
        self.x_reset_sequence_data();

        self.m_Bioseq = Some(bs.clone());

        if bs.inst.mol != CSeq_inst::eMol_not_set && bs.is_aa() != self.m_Protein {
            let name = |protein| if protein { "protein" } else { "nucleotide" };
            NCBI_THROW!(CWriteDBException, eArgErr, format!("Invalid molecule type of sequence added ({}); expected {}", name(bs.is_aa()), name(self.m_Protein)));
        }

        if self.m_Indices & CWriteDB::eAddHash != 0 {
            self.x_compute_hash(bs)?;
        }

        self.x_set_have_sequence();
        Ok(())
    }

    /// Add a sequence as a CBioseq, with a CSeqVector for its data.
    pub fn add_sequence_vector(&mut self, bs: &Arc<CBioseq>, sv: CSeqVector) -> Result<(), CException> {
        self.add_sequence(bs)?;
        self.m_SeqVector = Some(sv);
        Ok(())
    }

    /// Add a sequence as a CBioseq_Handle.
    pub fn add_sequence_handle(&mut self, bsh: &CBioseq_Handle) -> Result<(), CException> {
        let sv = CSeqVector::from_handle(bsh, eCoding_NotSet, eNa_strand_unknown)?;
        self.add_sequence_vector(&Arc::new(bsh.get_complete_bioseq()?.clone()), sv)
    }

    /// Close the database.
    pub fn close(&mut self) -> Result<(), CException> {
        if self.m_Closed {
            return Ok(());
        }
        self.m_Closed = true;

        self.x_publish()?;
        self.m_Sequence.clear();
        self.m_Ambig.clear();

        if self.m_HaveVolume {
            self.m_VolumeList.last_mut().unwrap().close()?;

            if self.m_UseGiMask {
                for mask in &mut self.m_GiMasks {
                    mask.close();
                }
            }

            if self.m_VolumeList.len() == 1 {
                self.m_VolumeList[0].rename_single();
            } else if self.m_VolumeList.len() > 100 {
                let num_digits = ((self.m_VolumeList.len() as f64).log10() + 1.0) as u32;
                for v in &mut self.m_VolumeList {
                    v.rename_file_index(num_digits);
                }
                log_post(eDiag_Info, format!("Rename files index to {num_digits} digits").as_bytes());
            }

            // disable the check for duplicate ids across volumes

            if self.m_VolumeList.len() > 1 || self.m_UseGiMask {
                self.x_make_alias();
            }

            if self.m_DbVersion == eBDB_Version5
                && let Some(lmdbdb) = &mut self.m_Lmdbdb
            {
                let mut vol_names = Vec::new();
                let mut vol_num_oids = Vec::new();
                for v in &self.m_VolumeList {
                    vol_names.push(CDirEntry::get_name(v.get_volume_name()));
                    vol_num_oids.push(v.get_oid());
                }
                lmdbdb.insert_volumes_info(&vol_names, &vol_num_oids)?;
                self.m_Lmdbdb = None;
                self.m_Taxdb = None;
            }

            self.m_HaveVolume = false;
        }
        Ok(())
    }

    fn x_make_alias_name(&self) -> string {
        STR!(self.m_Dbname, if self.m_Protein { ".pal" } else { ".nal" })
    }

    fn x_make_alias(&self) {
        let dblist = if self.m_VolumeList.len() > 1 {
            let names: Vec<string> = self.m_VolumeList.iter().map(|v| CDirEntry::get_name(v.get_volume_name())).collect();
            names.join(&b' ')
        } else {
            self.m_Dbname.clone()
        };

        let mut masklist = string::new();
        if self.m_UseGiMask {
            for mask in &self.m_GiMasks {
                let x = mask.get_name();
                if !x.is_empty() {
                    masklist.extend_from_slice(x);
                    masklist.push(b' ');
                }
            }
        }

        let mut alias = CNcbiOfstream::new(&self.x_make_alias_name());
        alias.write(&STR!("#\n# Alias file created: ", self.m_Date, "\n#\nTITLE ", self.m_Title, "\nDBLIST ", dblist, "\n"));
        if !masklist.is_empty() {
            alias.write(&STR!("MASKLIST ", masklist, "\n"));
        }
        alias.close();
    }

    /// Get binary version of deflines from 'user' data in Bioseq.
    fn x_get_bioseq_binary_header(bioseq: &CBioseq, bin_hdr: &mut string) {
        if !bin_hdr.is_empty() {
            return;
        }
        let Some(descr) = &bioseq.descr else {
            return;
        };

        // Getting the binary headers, when they exist, is probably faster than building new deflines from the 'visible' CBioseq parts.
        let is_label = |id: &CObject_id| matches!(id, CObject_id::e_Str(s) if s == kAsnDeflineObjLabel);
        for iter in &descr.0 {
            if let CSeqdesc::e_User(uo) = iter
                && is_label(&uo.type_)
                && let Some(d) = uo.data.first()
                && is_label(&d.label)
                && let CUser_field_C_Data::e_Oss(bindata) = &d.data
            {
                if let Some(b) = bindata.first()
                    && !b.is_empty()
                {
                    bin_hdr.clone_from(b);
                }
                break;
            }
        }
    }

    /// Construct deflines from a CBioseq and other meta-data.
    fn x_build_deflines_from_bioseq(bioseq: &CBioseq, deflines: &mut Option<CBlast_def_line_set>, membbits: &[Vec<i32>], linkouts: &[Vec<i32>], pig: i32) {
        let Some(descr) = &bioseq.descr else {
            return;
        };

        let mut taxids = Vec::new();
        let mut titles = string::new();

        // Scan the CBioseq for taxids and the title string.
        for desc in &descr.0 {
            let org_pt = match desc {
                CSeqdesc::e_Title(title) => {
                    titles.clone_from(title);
                    continue;
                }
                CSeqdesc::e_Source(source) => &source.org,
                CSeqdesc::e_Org(org) => org,
                _ => continue,
            };
            for dbiter in org_pt.db.iter().flatten() {
                if dbiter.db == b"taxon"
                    && let CObject_id::e_Id(id) = dbiter.tag
                {
                    taxids.push(id);
                }
            }
        }

        // The bioseq has a field contianing the ids for the first defline.
        let ids = &bioseq.id;

        let (mut mship_i, links_i) = (0, 0);

        // Build the deflines.
        let mut bdls = CBlast_def_line_set::default();
        if !ids.is_empty() {
            let mut defline = CBlast_def_line { seqid: ids.clone(), title: Some(titles), ..Default::default() };

            if let Some(taxid) = taxids.first() {
                defline.taxid = Some(*taxid);
            }
            if mship_i < membbits.len() {
                defline.memberships = Some(membbits[mship_i].clone());
                mship_i += 1;
            }
            if links_i < linkouts.len() {
                defline.links = Some(linkouts[mship_i].clone());
            }
            if pig != 0 {
                defline.other_info = Some(vec![pig]);
            }
            bdls.0.push(defline);
        }

        s_check_empty_lists(&mut bdls);
        *deflines = Some(bdls);
    }

    /// Get deflines from ASN.1 binary.
    fn x_set_deflines_from_binary(bin_hdr: &string, deflines: &mut Option<CBlast_def_line_set>) -> Result<(), CException> {
        let mut bdls: CBlast_def_line_set = CObjectIStreamAsnBinary::new(bin_hdr, eFNP_Default).read()?;
        s_check_empty_lists(&mut bdls);
        *deflines = Some(bdls);
        Ok(())
    }

    /// Extract a defline set from a CBioseq, and make the binary form. `oid` >= 0 replaces the first id.
    #[allow(clippy::too_many_arguments)]
    fn x_extract_deflines(
        bioseq: Option<&CBioseq>,
        deflines: &mut Option<CBlast_def_line_set>,
        bin_hdr: &mut string,
        membbits: &[Vec<i32>],
        linkouts: &[Vec<i32>],
        pig: i32,
        tax_ids: &mut BTreeSet<TTaxId>,
        oid: i32,
        parse_ids: bool,
        long_ids: bool,
        limit_defline: bool,
        scan_bioseq_4_cfastareader_usrobj: bool,
    ) -> Result<(), CException> {
        let use_bin = deflines.is_none() && pig == 0;

        if !bin_hdr.is_empty() && oid < 0 {
            return Ok(());
        }

        if deflines.is_none() {
            // Use bioseq if deflines are not available.
            let Some(bioseq) = bioseq else {
                NCBI_THROW!(CWriteDBException, eArgErr, "Error: Cannot find CBioseq or deflines.");
            };

            // CBioseq objects from SeqDB have binary headers embedded in them.  If these are found, we try to use them.
            if use_bin {
                Self::x_get_bioseq_binary_header(bioseq, bin_hdr);
            }

            if bin_hdr.is_empty() {
                match Self::x_get_fasta_reader_deflines(bioseq, deflines, membbits, linkouts, pig, false, parse_ids, long_ids, scan_bioseq_4_cfastareader_usrobj) {
                    Err(e) if e.is_a("CSeqIdException") => {}
                    r => r?,
                }
            }

            if !s_use_fasta_reader_deflines(bioseq, deflines, long_ids) {
                *deflines = None;
            }

            if bin_hdr.is_empty() && deflines.is_none() {
                Self::x_build_deflines_from_bioseq(bioseq, deflines, membbits, linkouts, pig);
            }
        }

        if bin_hdr.is_empty() && deflines.as_ref().is_none_or(|d| d.0.is_empty()) {
            NCBI_THROW!(CWriteDBException, eArgErr, "Error: No deflines provided.");
        }

        if pig != 0 {
            // Check if the PIG is already in the first defline.
            let l = deref(deflines.as_ref())?.0[0].other_info.as_ref().and_then(|l| l.first().copied());

            if l != Some(pig) {
                let bdls = s_edit_defline_set(deflines)?;
                let other_info = bdls.0[0].other_info.get_or_insert_default();
                match other_info.first_mut() {
                    None => other_info.push(pig),
                    Some(first) => *first = pig,
                }
                bin_hdr.clear();
            }
        }

        if oid >= 0 {
            let bdls = s_edit_defline_set(deflines)?;
            // re-assign seqid; the original doesn't check that there is one
            match bdls.0[0].seqid.first_mut() {
                Some(first) => *first = s_ordinal_id(oid),
                None => bdls.0[0].seqid.push(s_ordinal_id(oid)),
            }
        }

        if deflines.is_none() && !bin_hdr.is_empty() {
            Self::x_set_deflines_from_binary(bin_hdr, deflines)?;
        }

        if limit_defline {
            s_limit_deflines(deflines.as_mut().unwrap());
            bin_hdr.clear();
        }

        if bin_hdr.is_empty() || oid >= 0 {
            // Compress the deflines to binary.
            let mut oss = CObjectOStreamAsnBinary::new(eFNP_Default);
            oss.write(deflines.as_ref().unwrap())?;
            *bin_hdr = oss.into_bytes();
        }

        for defline in deflines.iter().flat_map(|d| &d.0) {
            tax_ids.extend(defline.get_tax_ids());
        }
        Ok(())
    }

    fn x_cook_header(&mut self) -> Result<(), CException> {
        let mut oid = -1;
        if !self.m_ParseIDs {
            oid = self.x_volume().map_or(0, |v| v.get_oid());
        }

        Self::x_extract_deflines(
            self.m_Bioseq.as_deref(),
            &mut self.m_Deflines,
            &mut self.m_BinHdr,
            &self.m_Memberships,
            &self.m_Linkouts,
            self.m_Pig,
            &mut self.m_TaxIds,
            oid,
            self.m_ParseIDs,
            self.m_LongSeqId,
            self.m_limitDefline,
            self.m_ScanBioseq4CFastaReaderUsrObjct,
        )?;
        self.x_cook_ids()
    }

    fn x_cook_ids(&mut self) -> Result<(), CException> {
        if !self.m_Ids.is_empty() {
            return Ok(());
        }

        if self.m_Deflines.is_none() {
            if self.m_BinHdr.is_empty() {
                NCBI_THROW!(CWriteDBException, eArgErr, "Error: Cannot find IDs or deflines.");
            }
            Self::x_set_deflines_from_binary(&self.m_BinHdr, &mut self.m_Deflines)?;
        }

        for iter in &self.m_Deflines.as_ref().unwrap().0 {
            self.m_Ids.extend_from_slice(&iter.seqid);
        }
        Ok(())
    }

    /// Replace masked input letters with m_MaskByte value.
    fn x_mask_sequence(&mut self) {
        for c in &mut self.m_Sequence {
            if self.m_MaskLookup[*c as usize] != 0 {
                *c = self.m_MaskByte[0];
            }
        }
    }

    /// Compute the length of the current sequence.
    fn x_compute_seq_length(&mut self) -> Result<i32, CException> {
        if self.m_SeqLength == 0 {
            let vector_size = self.m_SeqVector.as_ref().map_or(0, |v| v.size());
            if !self.m_Sequence.is_empty() {
                self.m_SeqLength = write_db_find_sequence_length(self.m_Protein, &self.m_Sequence);
            } else if vector_size != 0 {
                self.m_SeqLength = vector_size as i32;
            } else if !matches!(&self.m_Bioseq, Some(bs) if s_get_length(&bs.inst)? != 0) {
                NCBI_THROW!(CWriteDBException, eArgErr, "Need sequence data.");
            }

            if let Some(bs) = &self.m_Bioseq {
                self.m_SeqLength = s_get_length(&bs.inst)? as i32;
            }
        }
        Ok(self.m_SeqLength)
    }

    /// Collect the sequence data in the format of the database.
    fn x_cook_sequence(&mut self) -> Result<(), CException> {
        if !self.m_Sequence.is_empty() {
            return Ok(());
        }

        let Some(bioseq) = self.m_Bioseq.clone() else {
            NCBI_THROW!(CWriteDBException, eArgErr, "Need sequence data.");
        };

        let si = &bioseq.inst;

        if let Some(sd) = &si.seq_data {
            s_get_length(si)?;
            let (seq, amb) = (&mut self.m_Sequence, &mut self.m_Ambig);
            match sd {
                CSeq_data::e_Ncbistdaa(v) => write_db_stdaa_to_binary(si, v, seq),
                CSeq_data::e_Ncbieaa(v) => write_db_eaa_to_binary(si, v, seq)?,
                CSeq_data::e_Iupacaa(v) => write_db_iupacaa_to_binary(si, v, seq)?,
                CSeq_data::e_Ncbi2na(v) => write_db_ncbi2na_to_binary(si, v, seq),
                CSeq_data::e_Ncbi4na(v) => write_db_ncbi4na_to_binary(si, v, seq, amb),
                CSeq_data::e_Iupacna(v) => write_db_iupacna_to_binary(si, v, seq, amb)?,
                _ => {
                    let id = bioseq.id.first().map(|id| id.get_seq_id_string(false)).unwrap_or_default();
                    NCBI_THROW!(CWriteDBException, eArgErr, STR!("Unable to process sequence for entry [", id, "]."));
                }
            }
        } else {
            let sz = self.m_SeqVector.as_ref().map_or(0, |v| v.size()) as usize;
            let Some(sv) = self.m_SeqVector.as_ref().filter(|_| sz != 0) else {
                NCBI_THROW!(CWriteDBException, eArgErr, "No sequence data in Bioseq, and no Bioseq_Handle available.");
            };

            if self.m_Protein {
                // I add one to the string length to allow the "i+1" in the loop to be done safely.
                self.m_Sequence.reserve(sz);
                sv.get_seq_data(0, sz as TSeqPos, &mut self.m_Sequence)?;
            } else {
                let mut na8 = string::with_capacity(sz + 1);
                sv.get_seq_data(0, sz as TSeqPos, &mut na8)?;
                na8.resize(sz + 1, 0);

                let na4: string = (0..sz).step_by(2).map(|i| (na8[i] << 4).wrapping_add(na8[i + 1])).collect();

                write_db_ncbi4na_to_binary_mem(&na4, s_get_length(si)? as i32, &mut self.m_Sequence, &mut self.m_Ambig);
            }
        }
        Ok(())
    }

    // The CreateColumn/... functions fill the blobs, so there's no work to do here.
    fn x_cook_columns(&mut self) {}

    fn x_cook_data(&mut self) -> Result<(), CException> {
        // We need sequence, ambiguity, and binary deflines.  If any of these is missing, it is created from other data if possible.

        // For now I am disabling binary headers, because in the most likely case where they are provided, they do not contain PIGs.
        self.x_cook_header()?;
        self.x_cook_sequence()?;
        self.x_cook_columns();

        if self.m_Protein && !self.m_MaskedLetters.is_empty() {
            self.x_mask_sequence();
        }
        Ok(())
    }

    fn x_set_have_sequence(&mut self) {
        debug_assert!(!self.m_HaveSequence);
        self.m_HaveSequence = true;
    }

    fn x_clear_have_sequence(&mut self) {
        debug_assert!(self.m_HaveSequence);
        self.m_HaveSequence = false;
    }

    /// `m_Volume->WriteSequence(…)`, and the entries for version 5 if it worked
    fn x_write_sequence(&mut self) -> Result<bool, CException> {
        let volume = self.m_VolumeList.last_mut().unwrap();
        let done = volume.write_sequence(&self.m_Sequence, &self.m_Ambig, &self.m_BinHdr, &self.m_Ids, self.m_Pig, self.m_Hash, &self.m_Blobs, self.m_MaskDataColumn)?;

        if done
            && self.m_DbVersion == eBDB_Version5
            && let Some(lmdbdb) = &mut self.m_Lmdbdb
        {
            if self.m_ParseIDs {
                lmdbdb.insert_entries(&self.m_Ids, self.m_LmdbOid);
            }
            self.m_Taxdb.as_mut().unwrap().insert_entries(&self.m_TaxIds, self.m_LmdbOid);
            self.m_LmdbOid += 1;
        }
        Ok(done)
    }

    /// Flush accumulated sequence data to volume.
    fn x_publish(&mut self) -> Result<(), CException> {
        // This test should fail only on the first call, or if an exception was thrown.
        if self.m_HaveSequence {
            debug_assert!(self.m_Bioseq.is_some() || !self.m_Sequence.is_empty());
            self.x_clear_have_sequence();
        } else {
            return Ok(());
        }

        if self.m_DbVersion == eBDB_Version5 && self.m_Lmdbdb.is_none() {
            let lmdb_fname_w_path = build_lmdb_file_name(&self.m_Dbname, self.m_Protein, false, 0)?;
            let mut map_size = 0;
            if let Some(map_sz_str) = std::env::var_os("BLASTDB_LMDB_MAP_SIZE") {
                map_size = NStr::string_to_uint8(map_sz_str.as_encoded_bytes(), 0, 10)?;
            }
            let (lmdb_size, taxid_size) = if map_size > 0 { (map_size, map_size) } else { (DEFAULT_LMDB_MAP_SIZE, DEFAULT_TAXID_MAP_SIZE) };
            self.m_Lmdbdb = Some(CWriteDB_LMDB::new(&lmdb_fname_w_path, lmdb_size, DEFAULT_CAPACITY)?);
            let taxid_name = get_file_name_from_existing_lmdb_file(&lmdb_fname_w_path, ELMDBFileType::eTaxId2Offsets)?;
            self.m_Taxdb = Some(CWriteDB_TaxID::new(&taxid_name, taxid_size, DEFAULT_CAPACITY)?);
        }

        self.x_cook_data()?;

        let mut done = false;

        if self.m_HaveVolume {
            done = self.x_write_sequence()?;
        }

        if !done {
            let index = self.m_VolumeList.len() as i32;

            if let Some(volume) = self.x_volume() {
                volume.close()?;
            }

            let mut volume = CWriteDB_Volume::new(
                &self.m_Dbname,
                self.m_Protein,
                &self.m_Title,
                &self.m_Date,
                index,
                self.m_MaxFileSize,
                self.m_MaxVolumeLetters,
                self.m_Indices,
                self.m_DbVersion,
                self.m_OidMasks,
            )?;

            debug_assert!(self.m_Blobs.len() == self.m_ColumnTitles.len() * 2);
            debug_assert!(self.m_Blobs.len() == self.m_ColumnMetas.len() * 2);
            debug_assert!(self.m_Blobs.len() == self.m_HaveBlob.len() * 2);

            for (title, meta) in self.m_ColumnTitles.iter().zip(&self.m_ColumnMetas) {
                volume.create_column(title, meta, self.m_MaxFileSize, true)?;
            }
            self.m_VolumeList.push(volume);
            self.m_HaveVolume = true;

            // need to reset OID, hense recalculate the header and id
            self.x_cook_header()?;
            done = self.x_write_sequence()?;

            if !done {
                NCBI_THROW!(CWriteDBException, eArgErr, "Cannot write sequence to volume.");
            }
        }
        Ok(())
    }

    /// Set the deflines to be used for the current sequence.
    pub fn set_deflines(&mut self, mut deflines: CBlast_def_line_set) {
        s_check_empty_lists(&mut deflines);
        self.m_Deflines = Some(deflines);
    }

    /// Set filtering data for a sequence.
    pub fn set_mask_data(&mut self, ranges: &CMaskedRangesVector, gis: &[TGi]) -> Result<(), CException> {
        // No GI for this sequence
        if self.m_UseGiMask && gis.is_empty() {
            return Ok(());
        }

        let seq_length = self.x_compute_seq_length()? as TSeqPos;

        // Check validity of data and determine maximum integer value stored here before writing anything.  The best numeric width to use will be determined.
        let mut range_list_count = 0;

        for r1 in &ranges.0 {
            if r1.empty() {
                continue;
            }

            range_list_count += 1;

            if !self.m_MaskAlgoRegistry.is_registered(r1.algorithm_id) {
                NCBI_THROW!(CWriteDBException, eArgErr, format!("Error: Algorithm IDs must be registered before use. Unknown algorithm ID = {}", r1.algorithm_id));
            }

            for r2 in &r1.offsets {
                if r2.0 > r2.1 || r2.1 > seq_length {
                    NCBI_THROW!(CWriteDBException, eArgErr, "Error: Masked data offsets out of bounds.");
                }
            }
        }

        // GI based mask
        if self.m_UseGiMask {
            for r1 in &ranges.0 {
                if !r1.offsets.is_empty() {
                    let index = *self.m_MaskAlgoMap.entry(r1.algorithm_id).or_insert(0);
                    self.m_GiMasks[index as usize].add_gi_mask(gis, &r1.offsets);
                }
            }
            return Ok(());
        }

        // OID based mask: the first blob is big endian, the second one little endian
        let col_id = self.x_get_mask_data_column_id()?;
        let index = self.x_set_blob_data(col_id)?;
        self.m_Blobs[index].clear();
        self.m_Blobs[index].write_int4(range_list_count);

        let index2 = self.x_set_blob_data(col_id)?;
        self.m_Blobs[index2].clear();
        self.m_Blobs[index2].write_int4(range_list_count);

        for r1 in &ranges.0 {
            if !r1.offsets.is_empty() {
                for i in [index, index2] {
                    self.m_Blobs[i].write_int4(r1.algorithm_id);
                    self.m_Blobs[i].write_int4(r1.offsets.len() as i32);
                }
                for r2 in &r1.offsets {
                    self.m_Blobs[index].write_int4(r2.0 as i32);
                    self.m_Blobs[index].write_int4(r2.1 as i32);
                    self.m_Blobs[index2].write_int4_le(r2.0 as i32);
                    self.m_Blobs[index2].write_int4_le(r2.1 as i32);
                }
            }
        }

        self.m_Blobs[index].write_pad_bytes(4, EPadding::eSimple);
        self.m_Blobs[index2].write_pad_bytes(4, EPadding::eSimple);
        Ok(())
    }

    /// Register a type of filtering data found in this database.
    pub fn register_mask_algorithm(&mut self, program: EBlast_filter_program, options: &string, name: &string) -> Result<i32, CException> {
        let algorithm_id = self.m_MaskAlgoRegistry.add(program, options, name)?;

        let key = algorithm_id.to_string().into_bytes();
        let value = if program == eBlast_filter_program_other {
            STR!((program as i32).to_string(), ":", s_escape_colon(options), ":", s_escape_colon(name), ":")
        } else {
            STR!((program as i32).to_string(), ":", s_escape_colon(options))
        };

        if self.m_UseGiMask {
            self.m_MaskAlgoMap.insert(algorithm_id, self.m_GiMasks.len() as i32);
            self.m_GiMasks.push(CWriteDB_GiMask::new(name, &value, self.m_MaxFileSize)?);
        } else {
            let col_id = self.x_get_mask_data_column_id()?;
            self.m_ColumnMetas[col_id as usize].insert(key, value);
        }
        Ok(algorithm_id)
    }

    /// Register a type of filtering data by name.
    pub fn register_mask_algorithm_id(&mut self, id: &string, description: &string, options: &string) -> Result<i32, CException> {
        let algorithm_id = self.m_MaskAlgoRegistry.add_id(id)?;

        let key = algorithm_id.to_string().into_bytes();
        let value = STR!("100:", s_escape_colon(options), ":", s_escape_colon(id), ":", s_escape_colon(description));

        let col_id = self.x_get_mask_data_column_id()?;
        self.m_ColumnMetas[col_id as usize].insert(key, value);
        Ok(algorithm_id)
    }

    /// Find an existing column; -1 if there is none.
    pub fn find_column(&self, title: &[u8]) -> i32 {
        self.m_ColumnTitles.iter().position(|t| t == title).map_or(-1, |i| i as i32)
    }

    /// Set up a user-defined CWriteDB column.
    pub fn create_column(&mut self, title: &string, mbo: bool) -> Result<i32, CException> {
        debug_assert!(self.find_column(title) == -1);

        let col_id = self.m_Blobs.len() / 2;

        debug_assert!(self.m_HaveBlob.len() == col_id);
        debug_assert!(self.m_ColumnTitles.len() == col_id);
        debug_assert!(self.m_ColumnMetas.len() == col_id);

        self.m_Blobs.push(CBlastDbBlob::new(0));
        self.m_Blobs.push(CBlastDbBlob::new(0));
        self.m_HaveBlob.push(0);
        self.m_ColumnTitles.push(title.clone());
        self.m_ColumnMetas.push(TColumnMeta::new());

        if let Some(volume) = self.x_volume() {
            // As in the original, `mbo` is given for the maximum file size.
            let id2 = volume.create_column(title, &TColumnMeta::new(), mbo as u64, true)?;
            debug_assert!(id2 as usize == col_id);
        }
        Ok(col_id as i32)
    }

    /// Add meta data to a column.
    pub fn add_column_meta_data(&mut self, col_id: i32, key: &string, value: &string) -> Result<(), CException> {
        if col_id < 0 || col_id >= self.m_ColumnMetas.len() as i32 {
            NCBI_THROW!(CWriteDBException, eArgErr, "Error: provided column ID is not valid");
        }
        self.m_ColumnMetas[col_id as usize].insert(key.clone(), value.clone());

        if let Some(volume) = self.x_volume() {
            volume.add_column_meta_data(col_id, key, value)?;
        }
        Ok(())
    }

    /// Get a blob to use for a user-defined column: its index in `m_Blobs`.
    fn x_set_blob_data(&mut self, col_id: i32) -> Result<usize, CException> {
        if col_id < 0 || col_id * 2 >= self.m_Blobs.len() as i32 {
            NCBI_THROW!(CWriteDBException, eArgErr, "Error: provided column ID is not valid");
        }
        let col_id = col_id as usize;
        if self.m_HaveBlob[col_id] > 1 {
            NCBI_THROW!(CWriteDBException, eArgErr, "Error: Already have blob for this sequence and column");
        }
        self.m_HaveBlob[col_id] += 1;

        // Blobs are reused to reduce buffer reallocation; a missing blob means the corresponding column does not exist.
        Ok(col_id * 2 + self.m_HaveBlob[col_id] as usize - 1)
    }

    /// Get a blob to use for a user-defined column.
    pub fn set_blob_data(&mut self, col_id: i32) -> Result<&mut CBlastDbBlob<'static>, CException> {
        let index = self.x_set_blob_data(col_id)?;
        Ok(&mut self.m_Blobs[index])
    }

    pub fn set_pig(&mut self, pig: i32) {
        self.m_Pig = pig;
    }

    pub fn set_max_file_size(&mut self, sz: u64) {
        self.m_MaxFileSize = sz;
    }

    pub fn set_max_volume_letters(&mut self, sz: u64) {
        self.m_MaxVolumeLetters = sz;
    }

    /// Extract deflines from a CBioseq.
    pub fn extract_bioseq_deflines(bs: &CBioseq, parse_ids: bool, long_seqids: bool, scan_bioseq_4_cfastareader_usrobj: bool) -> Result<CBlast_def_line_set, CException> {
        // Get information
        let mut deflines = None;
        let mut binary_header = string::new();
        let mut t = BTreeSet::new();
        const kLimitDefline: bool = false;

        Self::x_extract_deflines(Some(bs), &mut deflines, &mut binary_header, &[], &[], 0, &mut t, -1, parse_ids, long_seqids, kLimitDefline, scan_bioseq_4_cfastareader_usrobj)?;

        // Convert to return type
        Ok(deflines.unwrap())
    }

    /// Set letters that should not be used in sequences.
    pub fn set_masked_letters(&mut self, masked: &string) -> Result<(), CException> {
        // Only supported for protein.
        if !self.m_Protein {
            NCBI_THROW!(CWriteDBException, eArgErr, "Error: Nucleotide masking not supported.");
        }

        self.m_MaskedLetters = masked.clone();

        if masked.is_empty() {
            self.m_MaskLookup = Vec::new();
            return Ok(());
        }

        // Convert set of masked letters to stdaa, use the result to build a lookup table.
        let mut mask_bytes = string::new();
        CSeqConvert::convert(masked, CSeqUtil::e_Iupacaa, 0, masked.len() as TSeqPos, &mut mask_bytes, CSeqUtil::e_Ncbistdaa)?;
        debug_assert!(mask_bytes.len() == self.m_MaskedLetters.len());

        self.m_MaskLookup.resize(256, 0);
        for ch in &mask_bytes {
            self.m_MaskLookup[*ch as usize] = 1;
        }

        // Find the stdaa value for "X"
        if self.m_MaskByte.is_empty() {
            CSeqConvert::convert(b"X", CSeqUtil::e_Iupacaa, 0, 1, &mut self.m_MaskByte, CSeqUtil::e_Ncbistdaa)?;
            debug_assert!(self.m_MaskByte.len() == 1);
        }
        Ok(())
    }

    /// List Volumes
    pub fn list_volumes(&self, vols: &mut Vec<string>) {
        vols.clear();
        vols.extend(self.m_VolumeList.iter().map(|v| v.get_volume_name().clone()));
    }

    /// List Filenames
    pub fn list_files(&self, files: &mut Vec<string>) -> Result<(), CException> {
        files.clear();
        for iter in &self.m_VolumeList {
            iter.list_files(files);
        }
        if self.m_VolumeList.len() > 1 {
            files.push(self.x_make_alias_name());
        }
        if self.m_DbVersion == eBDB_Version5 {
            files.push(build_lmdb_file_name(&self.m_Dbname, self.m_Protein, false, 0)?);
        }
        Ok(())
    }

    /// Compute the hash of a (raw) sequence.
    fn x_compute_hash_raw(&mut self, sequence: &[u8], ambig: &[u8]) -> Result<(), CException> {
        if self.m_Protein {
            self.m_Hash = seq_db_sequence_hash(sequence) as i32;
        } else {
            let mut na8 = string::new();
            seq_db_unpack_ambiguities(sequence, ambig, &mut na8)?;
            self.m_Hash = seq_db_sequence_hash(&na8) as i32;
        }
        Ok(())
    }

    /// Compute the hash of a (Bioseq) sequence.
    fn x_compute_hash(&mut self, sequence: &Arc<CBioseq>) -> Result<(), CException> {
        self.m_Hash = seq_db_sequence_hash_bioseq(sequence)? as i32;
        Ok(())
    }

    /// Get deflines from a CFastaReader-produced CBioseq.
    #[allow(clippy::too_many_arguments)]
    fn x_get_fasta_reader_deflines(
        bioseq: &CBioseq,
        deflines: &mut Option<CBlast_def_line_set>,
        membits: &[Vec<i32>],
        linkout: &[Vec<i32>],
        pig: i32,
        mut accept_gt: bool,
        parse_ids: bool,
        _long_seqids: bool,
        scan_bioseq_4_cfastareader_usrobj: bool,
    ) -> Result<(), CException> {
        let Some(descr) = &bioseq.descr else {
            return Ok(());
        };

        let mut fasta = string::new();

        // Scan the CBioseq for the CFastaReader user object.
        if scan_bioseq_4_cfastareader_usrobj {
            for desc in &descr.0 {
                let CSeqdesc::e_User(user) = desc else {
                    continue;
                };
                if !matches!(&user.type_, CObject_id::e_Str(s) if s == b"CFastaReader") {
                    continue;
                }
                for f in &user.data {
                    if matches!(&f.label, CObject_id::e_Str(s) if s == b"DefLine")
                        && let CUser_field_C_Data::e_Str(str) = &f.data
                    {
                        fasta = NStr::parse_escapes(&NStr::replace(str, b"\\t", TAB_REPLACEMENT))?;
                        break;
                    }
                }
            }
        }

        if fasta.is_empty() {
            return Ok(());
        }

        // The bioseq has a field contianing the ids for the first defline.  The title string contains the title for the first defline, plus all the other defline titles and ids.
        let (mut mship_i, links_i) = (0, 0);
        let mut used_pig = false;

        // Build the deflines.
        let mut bdls = CBlast_def_line_set::default();
        let mut set_bits = |defline: &mut CBlast_def_line| {
            if mship_i < membits.len() {
                defline.memberships = Some(membits[mship_i].clone());
                mship_i += 1;
            }
            // In the original it is also `mship_i` that counts the linkouts.
            if links_i < linkout.len() {
                defline.links = Some(linkout[mship_i].clone());
                mship_i += 1;
            }
            if !used_pig && pig != 0 {
                defline.other_info = Some(vec![pig]);
                used_pig = true;
            }
        };

        if !parse_ids {
            // Replace ^A with space
            let title = NStr::replace(&fasta[1..], b"\x01", b" ");
            // Replace tabs with three spaces
            let title = NStr::replace(&title, b"\t", TAB_REPLACEMENT);

            let mut defline = CBlast_def_line { seqid: vec![s_ordinal_id(0)], title: Some(title), ..Default::default() };
            set_bits(&mut defline);
            bdls.0.push(defline);
        } else {
            let find = |fasta: &string, what: &[u8], from: usize| fasta.get(from..).and_then(|s| s.windows(what.len()).position(|w| w == what)).map(|p| p + from);
            let mut skip = 1;
            while !fasta.is_empty() {
                let id_start = skip;
                let pos_title = find(&fasta, b" ", skip);
                let mut pos_next = find(&fasta, b"\x01", skip);

                skip = 1;

                if pos_next.is_none() {
                    // '\001' was not found
                    if accept_gt {
                        pos_next = find(&fasta, b" >", 0);
                        skip = 2;
                    }
                } else {
                    // If there is a ^A, turn off GT checking.
                    accept_gt = false;
                }

                let pos_next = pos_next.unwrap_or_else(|| {
                    skip = 0;
                    fasta.len()
                });
                let mut pos_title = pos_title.filter(|p| *p < pos_next).unwrap_or(pos_next);

                let ids = fasta[id_start..pos_title].to_vec();
                if pos_title == pos_next {
                    pos_title -= 1;
                }
                let title = fasta[pos_title + 1..pos_next].to_vec();
                fasta.drain(..pos_next);

                // Parse '|' seqid
                let mut seqids = Vec::new();
                if ids.contains(&b'|') {
                    CSeq_id::parse_fasta_ids(&mut seqids, &ids, false)?;
                } else {
                    let mut id = CSeq_id::from_string(&ids, CSeq_id::fParse_RawText | CSeq_id::fParse_ValidLocal)?;
                    if matches!(id, CSeq_id::e_Prf(_) | CSeq_id::e_Pir(_)) {
                        id = s_local_id(&id.get_seq_id_string(true))?;
                    }
                    let info = id.identify(CSeq_id::fParse_AnyRaw | CSeq_id::fParse_AnyLocal);
                    if info & (CSeq_id::fAcc_prot | CSeq_id::fAcc_nuc) != 0 && bioseq.is_aa() == (info & CSeq_id::fAcc_nuc != 0) {
                        id = s_local_id(&id.get_seq_id_string(true))?;
                    }
                    seqids.push(id);
                }

                // Build the local defline.
                let mut defline = CBlast_def_line { seqid: seqids, title: Some(title), ..Default::default() };
                set_bits(&mut defline);
                bdls.0.push(defline);
            }
        }

        s_check_empty_lists(&mut bdls);
        *deflines = Some(bdls);
        Ok(())
    }

    fn x_get_mask_data_column_id(&mut self) -> Result<i32, CException> {
        if self.m_MaskDataColumn == -1 {
            self.m_MaskDataColumn = self.create_column(&b"BlastDb/MaskData".to_vec(), true)?;
        }
        Ok(self.m_MaskDataColumn)
    }
}

impl Drop for CWriteDB_Impl {
    fn drop(&mut self) {
        match self.close() {
            Err(e) if e.is_a("CWriteDBException") => err_post(eDiag_Error, &STR!("BLAST Database creation error: ", e.get_msg())),
            r => terminate_in_destructor(r),
        }
    }
}
