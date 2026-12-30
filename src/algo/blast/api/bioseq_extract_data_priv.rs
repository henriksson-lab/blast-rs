//! algo/blast/api/bioseq_extract_data_priv: sequences taken from Bioseqs without the object manager.
use super::blast_exception::CBlastException;
use super::blast_setup::*;
use crate::algo::blast::core::blast_encoding::EBlastEncoding;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::{CCoreException, deref};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::*;
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::objects::seqset::{CBioseq_set, CSeq_entry};
use ncbi_toolkit::objects::{CObject_id, CUser_field_C_Data, TSeqPos};
use ncbi_toolkit::serial::{CEnumeratedTypeValues, CUnassignedMember};
use ncbi_toolkit::util::sequtil::{CSeqConvert, CSeqManip, CSeqUtil, CSeqUtil::ECoding};
use ncbi_toolkit::{NCBI_THROW, STR};
use CSeq_data_E_Choice as E;
use std::sync::Arc;

/// Implements the object manager free version of IBlastSeqVector
pub struct CBlastSeqVectorFromCSeq_data {
    m_Strand: ENa_strand,
    /// the sequence data
    m_SequenceData: Vec<u8>,
    /// the encoding of the sequence data in m_SequenceData
    m_Encoding: ECoding,
}

impl CBlastSeqVectorFromCSeq_data {
    pub fn new(seq_data: &CSeq_data, length: TSeqPos) -> Result<Self, CException> {
        let mut data = Vec::with_capacity(length as usize);
        let mut convert = |src: &[u8], from, to| CSeqConvert::convert(src, from, 0, length, &mut data, to).map(|_| to);

        let encoding = match seq_data {
            // Nucleotide encodings
            CSeq_data::e_Ncbi2na(x) => convert(&x.0, CSeqUtil::e_Ncbi2na, CSeqUtil::e_Ncbi2na_expand)?,
            CSeq_data::e_Ncbi4na(x) => convert(&x.0, CSeqUtil::e_Ncbi4na, CSeqUtil::e_Ncbi4na_expand)?,
            CSeq_data::e_Iupacna(x) => convert(&x.0, CSeqUtil::e_Iupacna, CSeqUtil::e_Ncbi4na_expand)?,
            // Protein encodings
            CSeq_data::e_Ncbistdaa(x) => {
                data = x.0.clone();
                CSeqUtil::e_Ncbistdaa
            }
            CSeq_data::e_Ncbieaa(x) => convert(&x.0, CSeqUtil::e_Ncbieaa, CSeqUtil::e_Ncbistdaa)?,
            CSeq_data::e_Iupacaa(x) => convert(&x.0, CSeqUtil::e_Iupacaa, CSeqUtil::e_Ncbistdaa)?,
            _ => NCBI_THROW!(
                CBlastException,
                eNotSupported,
                STR!(
                    "Encoding not handled in ncbi::blast::CBlastSeqVectorFromCSeq_data::CBlastSeqVectorFromCSeq_data(const objects::CSeq_data &, TSeqPos) ",
                    (seq_data.which() as i32).to_string()
                )
            ),
        };
        Ok(CBlastSeqVectorFromCSeq_data { m_Strand: eNa_strand_plus, m_SequenceData: data, m_Encoding: encoding })
    }

    fn x_complement_data(&mut self) -> Result<(), CException> {
        let size = self.size()?;
        let nconv = CSeqManip::reverse_complement_in_place(&mut self.m_SequenceData, self.m_Encoding, 0, size)?;
        debug_assert!(nconv == size as usize);
        Ok(())
    }

    fn x_encoding_c_seq_data2_c_seq_util(c: E) -> Result<ECoding, CException> {
        Ok(match c {
            E::e_Ncbi2na => CSeqUtil::e_Ncbi2na_expand,
            E::e_Ncbi4na => CSeqUtil::e_Ncbi4na_expand,
            E::e_Ncbistdaa => CSeqUtil::e_Ncbistdaa,
            _ => NCBI_THROW!(
                CBlastException,
                eNotSupported,
                "Encoding not handled in CSeqUtil::ECoding ncbi::blast::CBlastSeqVectorFromCSeq_data::x_Encoding_CSeq_data2CSeqUtil(objects::CSeq_data::E_Choice)"
            ),
        })
    }
}

impl IBlastSeqVector for CBlastSeqVectorFromCSeq_data {
    fn set_coding(&mut self, c: E) -> Result<(), CException> {
        if c != E::e_Ncbi2na && c != E::e_Ncbi4na && c != E::e_Ncbistdaa {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Requesting invalid encoding, only Ncbistdaa, Ncbi4na, and Ncbi2na are supported");
        }

        let coding = Self::x_encoding_c_seq_data2_c_seq_util(c)?;
        if self.m_Encoding != coding {
            // FIXME: are ambiguities randomized if the encoding requested is ncbi2na?
            let mut tmp = Vec::new();
            let nconv = CSeqConvert::convert(&self.m_SequenceData, self.m_Encoding, 0, self.size()?, &mut tmp, coding)?;
            debug_assert!(nconv == tmp.len());
            self.m_Encoding = coding;
            self.m_SequenceData = tmp;
        }
        Ok(())
    }

    fn x_size(&self) -> TSeqPos {
        self.m_SequenceData.len() as TSeqPos
    }

    #[inline]
    fn at(&self, pos: TSeqPos) -> Result<u8, CException> {
        match self.m_SequenceData.get(pos as usize) {
            Some(x) => Ok(*x),
            None => NCBI_THROW!(CCoreException, eInvalidArg, "CBlastSeqVectorFromCSeq_data: position out of range"),
        }
    }

    fn get_compressed_plus_strand(&mut self) -> Result<SBlastSequence, CException> {
        self.set_coding(E::e_Ncbi2na)?;
        let retval = SBlastSequence::new(self.size()?)?;
        unsafe { std::ptr::copy_nonoverlapping(self.m_SequenceData.as_ptr(), retval.data.get(), self.m_SequenceData.len()) };
        Ok(retval)
    }

    fn get_strand(&self) -> ENa_strand {
        self.m_Strand
    }

    fn m_strand(&mut self) -> &mut ENa_strand {
        &mut self.m_Strand
    }

    fn x_set_plus_strand(&mut self) -> Result<(), CException> {
        if self.get_strand() != eNa_strand_plus { self.x_complement_data() } else { Ok(()) }
    }

    fn x_set_minus_strand(&mut self) -> Result<(), CException> {
        if self.get_strand() != eNa_strand_minus { self.x_complement_data() } else { Ok(()) }
    }
}

/// Implements the object manager free version of IBlastQuerySource
pub struct CBlastQuerySourceBioseqSet {
    /// is the data in this object protein?
    m_IsProt: bool,
    /// container of the Bioseqs, without copying their sequences
    m_Bioseqs: Vec<Arc<CBioseq>>,
}

impl CBlastQuerySourceBioseqSet {
    /// Bioseqs in the set, also in sets inside of it, in their order.
    pub fn from_set(bss: &CBioseq_set, is_prot: bool) -> Result<Self, CException> {
        fn add(r: &mut CBlastQuerySourceBioseqSet, bss: &CBioseq_set) -> Result<(), CException> {
            for entry in &bss.seq_set {
                match entry {
                    CSeq_entry::e_Seq(bs) => {
                        r.x_bioseq_sanity_check(bs)?;
                        r.m_Bioseqs.push(Arc::new(bs.clone()));
                    }
                    CSeq_entry::e_Set(set) => add(r, set)?,
                    CSeq_entry::e_not_set => {}
                }
            }
            Ok(())
        }
        let mut r = CBlastQuerySourceBioseqSet { m_IsProt: is_prot, m_Bioseqs: vec![] };
        add(&mut r, bss)?;
        Ok(r)
    }

    pub fn from_bioseq(bioseq: Arc<CBioseq>, is_prot: bool) -> Result<Self, CException> {
        let mut r = CBlastQuerySourceBioseqSet { m_IsProt: is_prot, m_Bioseqs: vec![] };
        r.x_bioseq_sanity_check(&bioseq)?;
        r.m_Bioseqs.push(bioseq);
        Ok(r)
    }

    /// Performs sanity checks to make sure that the sequence requested is of the expected type.
    fn x_bioseq_sanity_check(&self, bs: &CBioseq) -> Result<(), CException> {
        // Verify that the sequence data is of the correct representation
        let repr = bs.inst.repr;
        if repr != CSeq_inst::eRepr_raw {
            NCBI_THROW!(
                CBlastException,
                eNotSupported,
                STR!(
                    CSeq_inst_Repr_values::find_name(repr).unwrap_or(""),
                    " is not supported for BLAST query sequence data - Use object manager interface or provide raw representation"
                )
            );
        }

        // Verify that the molecule of the data is the same that this object is trying to extract
        if bs.inst.is_aa() && !self.m_IsProt {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Protein Bioseq specified in program which expects nucleotide query");
        }
        if bs.inst.is_na() && self.m_IsProt {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Nucleotide Bioseq specified in program which expects protein query");
        }
        Ok(())
    }

    fn x_bioseq(&self, index: i32) -> &CBioseq {
        &self.m_Bioseqs[index as usize]
    }
}

impl IBlastQuerySource for CBlastQuerySourceBioseqSet {
    fn get_strand(&self, _index: i32) -> Result<ENa_strand, CException> {
        // Although the strand represented in the Bioseq is always the plus
        // strand, the default for searching BLAST is both strands in the
        // query, unless specified otherwise in the BLAST options
        Ok(if self.m_IsProt { eNa_strand_unknown } else { eNa_strand_both })
    }

    fn size(&self) -> TSeqPos {
        self.m_Bioseqs.len() as TSeqPos
    }

    fn get_mask(&self, _index: i32) -> Result<Option<Arc<CSeq_loc>>, CException> {
        Ok(None)
    }

    fn get_masked_regions(&self, _index: i32) -> Result<TMaskedQueryRegions, CException> {
        Ok(TMaskedQueryRegions::default())
    }

    fn get_seq_loc(&self, index: i32) -> Result<Arc<CSeq_loc>, CException> {
        Ok(Arc::new(CSeq_loc::e_Whole(deref(self.x_bioseq(index).get_first_id())?.clone())))
    }

    fn get_seq_id(&self, index: i32) -> Result<Option<&CSeq_id>, CException> {
        Ok(self.x_bioseq(index).get_first_id())
    }

    fn get_genetic_code_id(&self, index: i32) -> Result<u32, CException> {
        let retval = u32::MAX; // i.e.: not applicable
        if self.m_IsProt {
            return Ok(retval);
        }
        let descr = CUnassignedMember::get(&self.x_bioseq(index).descr, "CBioseq::GetDescr()", "NCBI-Sequence::Bioseq.descr")?;
        for itr in &descr.0 {
            if let CSeqdesc::e_Source(source) = itr {
                return Ok(source.get_gen_code(1) as u32);
            }
        }
        Ok(retval)
    }

    fn get_blast_sequence(
        &self,
        index: i32,
        encoding: EBlastEncoding,
        strand: ENa_strand,
        sentinel: ESentinelType,
        warnings: Option<&mut string>,
    ) -> Result<SBlastSequence, CException> {
        let inst = &self.x_bioseq(index).inst;
        let Some(length) = inst.length else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Cannot get sequence length");
        };
        let Some(seq_data) = &inst.seq_data else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Cannot get sequence data");
        };

        let mut seq_data = CBlastSeqVectorFromCSeq_data::new(seq_data, length)?;
        get_sequence_omf(&mut seq_data, encoding, strand, sentinel, warnings)
    }

    fn get_length(&self, index: i32) -> Result<TSeqPos, CException> {
        match self.x_bioseq(index).inst.length {
            Some(length) => Ok(length),
            None => NCBI_THROW!(CBlastException, eInvalidArgument, STR!("Bioseq ", index.to_string(), " does not have its length field set")),
        }
    }

    fn get_title(&self, index: i32) -> Result<string, CException> {
        let Some(descr) = &self.x_bioseq(index).descr else {
            return Ok(string::new());
        };

        let mut title = string::new();
        let mut has_molinfo = false;
        for desc in &descr.0 {
            match desc {
                CSeqdesc::e_Title(t) if title.is_empty() => title = t.clone(),
                CSeqdesc::e_Molinfo(_) => has_molinfo = true,
                _ => {}
            }
        }

        if title.is_empty() || has_molinfo {
            return Ok(string::new());
        }
        while title.ends_with(b".") || title.ends_with(b" ") {
            title.pop();
        }
        Ok(title)
    }

    fn get_segment_info(&self, index: i32) -> Result<i32, CException> {
        let mut retval = 0;
        let Some(descr) = &self.x_bioseq(index).descr else {
            return Ok(retval);
        };

        for desc in &descr.0 {
            let CSeqdesc::e_User(user) = desc else {
                continue;
            };
            if !matches!(&user.type_, CObject_id::e_Str(s) if s == b"Mapping") {
                continue;
            }
            let Some(field) = user.get_field_ref(b"has_pair", b".")? else {
                break;
            };
            let CUser_field_C_Data::e_Int(i) = field.data else {
                break;
            };
            retval = i;
        }
        Ok(retval)
    }
}
