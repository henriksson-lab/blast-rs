//! Port of `include/algo/blast/core/lookup_wrap.h` and `src/algo/blast/core/lookup_wrap.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::na_ungapped::blast_choose_na_extend;
use crate::algo::blast::core::blast_nascan::blast_choose_nucleotide_scan_subject;
use crate::algo::blast::core::blast_aascan::blast_choose_protein_scan_subject;
use crate::algo::blast::core::mb_indexed_lookup::{T_MB_IdbCheckOid, T_MB_IdbGetResults, T_MB_IdxEndSearchIndication};
use crate::algo::blast::core::blast_aalookup::{BlastAaLookupTable, BlastCompressedAaLookupTable, BlastRPSLookupTable, EBoneType, blast_aa_lookup_finalize, blast_aa_lookup_index_query, blast_aa_lookup_table_new, blast_compressed_aa_lookup_table_new, eBackbone, eSmallbone, rps_lookup_table_new};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastSeqLoc};
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::blast_filter::blast_mask_unsupported_aa;
use crate::algo::blast::core::blast_message::{Blast_Message, blast_message_write, eBlastSevError, kBlastMessageNoContext};
use crate::algo::blast::core::blast_nalookup::{BlastMBLookupTable, BlastNaHashLookupTable, BlastNaLookupTable, BlastSmallNaLookupTable, blast_choose_na_lookup_table, blast_mb_lookup_table_new, blast_na_hash_lookup_table_new, blast_na_lookup_table_new, blast_small_na_lookup_table_new};
use crate::algo::blast::core::blast_options::{ELookupTableType, LookupTableOptions, QuerySetUpOptions, eAaLookupTable, eCompressedAaLookupTable, eIndexedMBLookupTable, eMBLookupTable, eMixedMBLookupTable, eNaHashLookupTable, eNaLookupTable, ePhiLookupTable, ePhiNaLookupTable, eRPSLookupTable, eSmallNaLookupTable};
use crate::algo::blast::core::blast_rps::BlastRPSInfo;
use crate::algo::blast::core::blast_seqsrc::BlastSeqSrc;
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, ScoreRow, pssm_data, score_matrix};
use crate::algo::blast::core::lookup_util::estimate_num_table_entries;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT2_MAX, TRUE};
use crate::algo::blast::core::pattern::SPHIPatternSearchBlk;
use crate::algo::blast::core::phi_lookup::sphi_pattern_search_blk_new;

// ===== include/algo/blast/core/lookup_wrap.h =====

/// Wrapper structure for different types of BLAST lookup tables
#[repr(C)]
#[derive(Default)]
pub struct LookupTableWrap {
    /// What kind of a lookup table it is, and the actual lookup table structure
    lut: LookupTables,
    /// function used to retrieve hits
    /// from an indexed database
    pub read_indexed_db: T_MB_IdbGetResults,
    /// function used to check if seeds
    /// for a given oid are present
    pub check_index_oid: T_MB_IdbCheckOid,
    /// function used to report that
    /// a thread is done iterating over
    /// the database in preliminary
    /// search
    pub end_search_indication: T_MB_IdxEndSearchIndication,
    /// function used to look up an
    /// index->q_off pair
    pub lookup_callback: T_Lookup_Callback,
}

/// A structure that `LookupTableWrap` can have
pub trait LookupTable: Sized {
    /// The table, if there is one of this kind
    fn of(tables: &LookupTables) -> Option<&Self>;
    fn of_mut(tables: &mut LookupTables) -> Option<&mut Self>;
    /// For a value of `lut_type` that has tables of this kind
    fn tables(lut_type: ELookupTableType, lut: Option<Box<Self>>) -> LookupTables;
}

macro_rules! LOOKUP_TABLES {
    ($($table:ty: $($kind:ident = $lut_type:ident)|+;)*) => {
        /// A lookup table, None if it isn't made. In memory it is as in C: the type, and a pointer
        #[repr(C, u32)]
        pub enum LookupTables {
            $($($kind(Option<Box<$table>>) = $lut_type,)+)*
        }

        impl LookupTables {
            /// No table yet
            fn none(lut_type: ELookupTableType) -> Self {
                match lut_type {
                    $($($lut_type => LookupTables::$kind(None),)+)*
                    _ => panic!("no kind of lookup table: {lut_type}"),
                }
            }

            fn lut_type(&self) -> ELookupTableType {
                match self {
                    $($(LookupTables::$kind(_) => $lut_type,)+)*
                }
            }

            fn is_none(&self) -> bool {
                match self {
                    $($(LookupTables::$kind(lut) => lut.is_none(),)+)*
                }
            }
        }

        $(impl LookupTable for $table {
            #[inline(always)]
            fn of(tables: &LookupTables) -> Option<&Self> {
                match tables {
                    $(LookupTables::$kind(lut))|+ => lut.as_deref(),
                    _ => None,
                }
            }

            #[inline(always)]
            fn of_mut(tables: &mut LookupTables) -> Option<&mut Self> {
                match tables {
                    $(LookupTables::$kind(lut))|+ => lut.as_deref_mut(),
                    _ => None,
                }
            }

            fn tables(lut_type: ELookupTableType, lut: Option<Box<Self>>) -> LookupTables {
                match lut_type {
                    $($lut_type => LookupTables::$kind(lut),)+
                    _ => panic!("another kind of lookup table"),
                }
            }
        })*
    };
}

/// For the types that have no table here
pub struct NoLookupTable;

LOOKUP_TABLES! {
    BlastMBLookupTable: Mb = eMBLookupTable;
    SPHIPatternSearchBlk: Phi = ePhiLookupTable | PhiNa = ePhiNaLookupTable;
    BlastRPSLookupTable: Rps = eRPSLookupTable;
    BlastSmallNaLookupTable: SmallNa = eSmallNaLookupTable;
    BlastNaLookupTable: Na = eNaLookupTable;
    BlastNaHashLookupTable: NaHash = eNaHashLookupTable;
    BlastAaLookupTable: Aa = eAaLookupTable;
    BlastCompressedAaLookupTable: CompressedAa = eCompressedAaLookupTable;
    NoLookupTable: IndexedMb = eIndexedMBLookupTable | MixedMb = eMixedMBLookupTable;
}

impl Default for LookupTables {
    fn default() -> Self {
        LookupTables::Mb(None)
    }
}

const _: () = assert!(size_of::<LookupTables>() == 2 * size_of::<*const u8>());

impl LookupTableWrap {
    pub fn new<T: LookupTable>(lut_type: ELookupTableType, lut: Box<T>) -> Self {
        LookupTableWrap { lut: T::tables(lut_type, Some(lut)), ..Default::default() }
    }

    pub fn lut_type(&self) -> ELookupTableType {
        self.lut.lut_type()
    }

    /// The table, which has to be one of this kind
    #[inline]
    pub fn table<T: LookupTable>(&self) -> &T {
        T::of(&self.lut).expect("another kind of lookup table")
    }

    #[inline]
    pub fn table_mut<T: LookupTable>(&mut self) -> &mut T {
        T::of_mut(&mut self.lut).expect("another kind of lookup table")
    }

    /// The table for `lut_type`, None if there is none
    fn set_table<T: LookupTable>(&mut self, lut: Option<Box<T>>) {
        self.lut = T::tables(self.lut_type(), lut);
    }

    /// Lengths in bases of a full word match and of a word in the table, for the tables of nucleotides
    pub fn word_lengths(&self) -> (i32, i32) {
        match self.lut_type() {
            eMBLookupTable => (self.table::<BlastMBLookupTable>().word_length, self.table::<BlastMBLookupTable>().lut_word_length),
            eSmallNaLookupTable => (self.table::<BlastSmallNaLookupTable>().word_length, self.table::<BlastSmallNaLookupTable>().lut_word_length),
            eNaHashLookupTable => (self.table::<BlastNaHashLookupTable>().word_length, self.table::<BlastNaHashLookupTable>().lut_word_length),
            _ => (self.table::<BlastNaLookupTable>().word_length, self.table::<BlastNaLookupTable>().lut_word_length),
        }
    }
}

/// Function pointer type to check the presence of index->q_off pair
pub type T_Lookup_Callback = Option<fn(&LookupTableWrap, i32, i32) -> Boolean>;

/// Default size of offset arrays filled in a single ScanSubject call.
pub const OFFSET_ARRAY_SIZE: i32 = 4096;

/// Create the lookup table for all query words.
/// @param query The query sequence [in]
/// @param lookup_options What kind of lookup table to build? [in]
/// @param query_options options for query setup [in]
/// @param lookup_segments Locations on query to be used for lookup table
///                        construction [in]
/// @param sbp Scoring block containing matrix [in]
/// @param lookup_wrap_ptr The initialized lookup table [out]
/// @param rps_info Structure containing RPS blast setup information [in]
/// @param error_msg message with warning or errors [in|out]
/// @param seqsrc Database sequences [in]
pub fn lookup_table_wrap_init(
    query: Option<&mut BLAST_SequenceBlk>,
    lookup_options: &LookupTableOptions,
    query_options: Option<&QuerySetUpOptions>,
    lookup_segments: Option<&BlastSeqLoc>,
    sbp: &BlastScoreBlk,
    lookup_wrap_ptr: &mut Option<Box<LookupTableWrap>>,
    rps_info: Option<&BlastRPSInfo>,
    error_msg: Option<&mut Vec<Blast_Message>>,
    seqsrc: Option<&BlastSeqSrc>,
) -> i16 {
    lookup_table_wrap_init_mt(
        query,
        lookup_options,
        query_options,
        lookup_segments,
        sbp,
        lookup_wrap_ptr,
        rps_info,
        error_msg,
        seqsrc,
        1,
    )
}

/// Create the lookup table for all query words (possibly multithreaded,
/// depends on implementation).
/// @param query The query sequence [in]
/// @param lookup_options What kind of lookup table to build? [in]
/// @param query_options options for query setup [in]
/// @param lookup_segments Locations on query to be used for lookup table
///                        construction [in]
/// @param sbp Scoring block containing matrix [in]
/// @param lookup_wrap_ptr The initialized lookup table [out]
/// @param rps_info Structure containing RPS blast setup information [in]
/// @param error_msg message with warning or errors [in|out]
/// @param seqsrc Database sequences [in]
/// @param num_threads Number of threads to use [in]
pub fn lookup_table_wrap_init_mt(
    query: Option<&mut BLAST_SequenceBlk>,
    lookup_options: &LookupTableOptions,
    query_options: Option<&QuerySetUpOptions>,
    lookup_segments: Option<&BlastSeqLoc>,
    sbp: &BlastScoreBlk,
    lookup_wrap_ptr: &mut Option<Box<LookupTableWrap>>,
    rps_info: Option<&BlastRPSInfo>,
    mut error_msg: Option<&mut Vec<Blast_Message>>,
    seqsrc: Option<&BlastSeqSrc>,
    num_threads: u32,
) -> i16 {
    let mut status: i16 = 0;
    let bone_type: EBoneType;

    if let Some(error_msg) = error_msg.as_deref_mut() {
        error_msg.clear();
    }

    /* Construct the lookup table. */
    let lookup_wrap = lookup_wrap_ptr.insert(Box::new(LookupTableWrap::default()));
    lookup_wrap.lut = LookupTables::none((*lookup_options).lut_type);

    match (*lookup_options).lut_type {
        eAaLookupTable => {
            let query = query.unwrap();
            {
                let matrix: &[ScoreRow];
                let mut has_pssm: Boolean = FALSE;
                if (&sbp.psi_matrix).as_ref().is_some_and(|m| m.pssm.is_some()) {
                    matrix = pssm_data(sbp);
                    has_pssm = TRUE;
                } else {
                    matrix = &score_matrix(sbp).data;
                }
                let mut lut = None;
                blast_aa_lookup_table_new(lookup_options, &mut lut);
                let lookup = lut.as_deref_mut().unwrap();
                lookup.use_pssm = has_pssm;
                blast_aa_lookup_index_query(lookup, matrix, Some(query), lookup_segments, 0);
                /* if query length less than 64k, we can save cache by using small bone */
                bone_type =
                    (if (*query).length >= INT2_MAX * 2 { eBackbone as i32 } else { eSmallbone as i32 })
                        as EBoneType;
                blast_aa_lookup_finalize(lookup, bone_type);
                lookup_wrap.set_table(lut);
            }
        }
        eCompressedAaLookupTable => {
            let query = query.unwrap();
            /* C ignores the status, and crashes with the unfinished table */
            let mut lut = None;
            status = blast_compressed_aa_lookup_table_new(query, lookup_segments, &mut lut, lookup_options, sbp) as i16;
            lookup_wrap.set_table(lut);
            if status != 0 {
                blast_message_write(
                    error_msg,
                    eBlastSevError,
                    kBlastMessageNoContext,
                    c"This scoring matrix can't be used with words of 5 letters or more",
                );
            }
        }
        eIndexedMBLookupTable => {
            /* for indexed megablast, lookup table data is initialized
            in the API layer, not here */
        }
        eMixedMBLookupTable | eSmallNaLookupTable | eNaLookupTable | eMBLookupTable | eNaHashLookupTable => {
            let query = query.unwrap();
            {
                let mut lut_width: i32 = 0;
                let mut max_q_off: i32 = 0;
                let num_table_entries: i32;

                num_table_entries = estimate_num_table_entries(lookup_segments, &mut max_q_off);
                lookup_wrap.lut = LookupTables::none(blast_choose_na_lookup_table(
                    lookup_options,
                    num_table_entries,
                    max_q_off,
                    &mut lut_width,
                ));

                if lookup_wrap.lut_type() == eMBLookupTable {
                    let mut lut = None;
                    let made = blast_mb_lookup_table_new(
                        query,
                        lookup_segments,
                        &mut lut,
                        lookup_options,
                        query_options,
                        num_table_entries,
                        lut_width,
                        seqsrc,
                    );
                    lookup_wrap.set_table(lut);
                    /* C ignores this, and crashes without the table if there wasn't enough memory.
                    Nothing to look up is no error */
                    if lookup_segments.is_some() {
                        status = made;
                    }
                } else if lookup_wrap.lut_type() == eSmallNaLookupTable {
                    let mut lut = None;
                    status = blast_small_na_lookup_table_new(
                        query,
                        lookup_segments,
                        &mut lut,
                        lookup_options,
                        query_options.expect("the engine gives them"),
                        lut_width,
                    ) as i16;
                    if status == 0 {
                        lookup_wrap.set_table(lut);
                    } else {
                        lookup_wrap.lut = LookupTables::none(eNaLookupTable);
                        let mut lut = None;
                        status = blast_na_lookup_table_new(
                            query,
                            lookup_segments,
                            &mut lut,
                            lookup_options,
                            query_options,
                            lut_width,
                        ) as i16;
                        lookup_wrap.set_table(lut);
                    }
                } else if lookup_wrap.lut_type() == eNaHashLookupTable {
                    let mut lut = None;
                    status = blast_na_hash_lookup_table_new(
                        query,
                        lookup_segments,
                        &mut lut,
                        lookup_options,
                        query_options,
                        seqsrc,
                        num_threads,
                    ) as i16;
                    lookup_wrap.set_table(lut);
                } else {
                    let mut lut = None;
                    blast_na_lookup_table_new(
                        query,
                        lookup_segments,
                        &mut lut,
                        lookup_options,
                        query_options,
                        lut_width,
                    );
                    lookup_wrap.set_table(lut);
                }
            }
            debug_assert!(lookup_wrap.lut_type() != eMixedMBLookupTable);
        }
        ePhiLookupTable | ePhiNaLookupTable => {
            let k_is_dna: Boolean = ((*lookup_options).lut_type == ePhiNaLookupTable) as Boolean;
            let mut lut = None;
            status = sphi_pattern_search_blk_new(
                (*lookup_options).phi_pattern.as_ref().unwrap().as_text(),
                k_is_dna,
                sbp,
                &mut lut,
                error_msg,
            );
            lookup_wrap.set_table(lut);
        }
        eRPSLookupTable => {
            {
                let mut lut = None;
                /* The original goes on without the table if the file is damaged */
                let status = rps_lookup_table_new(rps_info.expect("a database of profiles has it"), &mut lut);
                if status != 0 {
                    return status;
                }

                /* if the alphabet size from the RPS database is too
                small, mask all unsupported query letters */
                let alphabet_size: i32 = lut.as_deref().map_or(0, |lookup| lookup.alphabet_size);
                lookup_wrap.set_table(lut);
                if alphabet_size < BLASTAA_SIZE {
                    blast_mask_unsupported_aa(query.unwrap(), alphabet_size as u8);
                }
            }
        }
        _ => {}
    } /* end switch */

    /* The original chooses them at the beginning of a search, which several threads do with the same table */
    if !lookup_wrap.lut.is_none() {
        match lookup_wrap.lut_type() {
            eAaLookupTable | eCompressedAaLookupTable => blast_choose_protein_scan_subject(lookup_wrap),
            eMBLookupTable | eSmallNaLookupTable | eNaLookupTable | eNaHashLookupTable => {
                blast_choose_nucleotide_scan_subject(lookup_wrap);
                blast_choose_na_extend(lookup_wrap);
            }
            _ => {}
        }
    }

    status
}

/// Determine the size of the offsets arrays to be filled by
/// the ScanSubject function.
pub extern "C-unwind" fn get_offset_array_size(lookup: &LookupTableWrap) -> i32 {
    let offset_array_size: i32;

    match lookup.lut_type() {
        eMBLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + lookup.table::<BlastMBLookupTable>().longest_chain;
        }
        eAaLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + lookup.table::<BlastAaLookupTable>().longest_chain;
        }
        eCompressedAaLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + lookup.table::<BlastCompressedAaLookupTable>().longest_chain;
        }
        eSmallNaLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + lookup.table::<BlastSmallNaLookupTable>().longest_chain;
        }
        eNaLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + lookup.table::<BlastNaLookupTable>().longest_chain;
        }
        eNaHashLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + lookup.table::<BlastNaHashLookupTable>().longest_chain;
        }
        _ => {
            offset_array_size = OFFSET_ARRAY_SIZE;
        }
    }
    offset_array_size
}
