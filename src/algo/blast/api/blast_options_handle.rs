//! algo/blast/api/blast_options_handle: options with the defaults of a program or task.
//!
//! The original has a class per program, derived from each other. Here each class is a wrapper of its base
//! class with the same layout, and `Deref` gives the base's methods. Virtual functions work as in C++: the
//! object has a pointer to the table of its class, which each constructor replaces after the base class's
//! constructor is done. A virtual function `f` is implemented in `f_impl`; calling `f` looks it up.
use super::blast_advprot_options::CBlastAdvancedProteinOptionsHandle;
use super::blast_aux::throw_if_invalid_task;
use super::blast_exception::CBlastException;
use super::blast_nucl_options::CBlastNucleotideOptionsHandle;
use super::blast_options::*;
use super::blast_rps_options::CBlastRPSOptionsHandle;
use super::blast_types::*;
use super::blastp_kmer_options::CBlastpKmerOptionsHandle;
use super::blastx_options::CBlastxOptionsHandle;
use super::deltablast_options::CDeltaBlastOptionsHandle;
use super::disc_nucl_options::CDiscNucleotideOptionsHandle;
use super::magicblast_options::CMagicBlastOptionsHandle;
use super::phiblast_nucl_options::CPHIBlastNuclOptionsHandle;
use super::phiblast_prot_options::CPHIBlastProtOptionsHandle;
use super::psiblast_options::CPSIBlastOptionsHandle;
use super::rpstblastn_options::CRPSTBlastnOptionsHandle;
use super::tblastn_options::CTBlastnOptionsHandle;
use super::tblastx_options::CTBlastxOptionsHandle;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::c_array::CText;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use std::sync::Mutex;
use core::ffi::CStr;
use std::collections::BTreeSet;
use std::sync::Arc;

/// A class and its base classes, for `dynamic_cast`.
pub struct ClassInfo {
    pub name: &'static str,
    pub base: Option<&'static ClassInfo>,
}

type VFn = fn(&CBlastOptionsHandle) -> Result<(), CException>;

/// The virtual functions of all options handles.
#[derive(Clone, Copy)]
pub struct VTable {
    pub class: &'static ClassInfo,
    pub set_defaults: VFn,
    pub set_remote_program_and_service_blast3: VFn,
    pub set_lookup_table_defaults: VFn,
    pub set_query_option_defaults: VFn,
    pub set_initial_word_options_defaults: VFn,
    pub set_gapped_extension_defaults: VFn,
    pub set_scoring_options_defaults: VFn,
    pub set_hit_saving_options_defaults: VFn,
    pub set_effective_lengths_options_defaults: VFn,
    pub set_subject_sequence_options_defaults: VFn,
    // New in CBlastNucleotideOptionsHandle
    pub set_mb_lookup_table_defaults: VFn,
    pub set_mb_initial_word_options_defaults: VFn,
    pub set_mb_gapped_extension_defaults: VFn,
    pub set_mb_scoring_options_defaults: VFn,
    pub set_mb_hit_saving_options_defaults: VFn,
}

fn s_pure_virtual(h: &CBlastOptionsHandle) -> Result<(), CException> {
    unreachable!("pure virtual function called for {}", h.m_vtbl.get().class.name)
}

/// Any class of options handles.
/// # Safety
/// The type must have the layout of `CBlastOptionsHandle`, and `VTBL.class` must be its own.
pub unsafe trait OptionsHandle: Sized {
    const VTBL: &'static VTable;
    /// The object as its first base class.
    fn into_handle(self) -> CBlastOptionsHandle;
}

/// A `Cell` for objects that threads share. They are changed before the threads start.
pub(super) struct Shareable<T>(Mutex<T>);

impl<T: Copy> Shareable<T> {
    fn new(value: T) -> Self {
        Shareable(Mutex::new(value))
    }

    pub(super) fn get(&self) -> T {
        *self.0.lock().unwrap_or_else(|e| e.into_inner())
    }

    pub(super) fn set(&self, value: T) {
        *self.0.lock().unwrap_or_else(|e| e.into_inner()) = value;
    }
}

/// Handle to the options to the BLAST algorithm.
///
/// This abstract base class only defines those options that are truly
/// "universal" BLAST options (they apply to all flavors of BLAST).
/// Derived classes define options that are applicable only to those programs
/// whose options they manipulate.
#[repr(C)]
pub struct CBlastOptionsHandle {
    /// Data type this class controls access to
    pub m_Opts: Arc<CBlastOptions>,
    m_vtbl: Shareable<&'static VTable>,
    /// Members of `CBlastpKmerOptionsHandle`: threshold, minimum hits, candidate sequences
    pub(super) m_Kmer: Shareable<(f64, i32, i32)>,
}

unsafe impl OptionsHandle for CBlastOptionsHandle {
    const VTBL: &'static VTable = &VTable {
        class: &ClassInfo { name: "CBlastOptionsHandle", base: None },
        set_defaults: CBlastOptionsHandle::set_defaults_impl,
        set_remote_program_and_service_blast3: s_pure_virtual,
        set_lookup_table_defaults: s_pure_virtual,
        set_query_option_defaults: s_pure_virtual,
        set_initial_word_options_defaults: s_pure_virtual,
        set_gapped_extension_defaults: s_pure_virtual,
        set_scoring_options_defaults: s_pure_virtual,
        set_hit_saving_options_defaults: s_pure_virtual,
        set_effective_lengths_options_defaults: s_pure_virtual,
        set_subject_sequence_options_defaults: s_pure_virtual,
        set_mb_lookup_table_defaults: s_pure_virtual,
        set_mb_initial_word_options_defaults: s_pure_virtual,
        set_mb_gapped_extension_defaults: s_pure_virtual,
        set_mb_scoring_options_defaults: s_pure_virtual,
        set_mb_hit_saving_options_defaults: s_pure_virtual,
    };

    fn into_handle(self) -> CBlastOptionsHandle {
        self
    }
}

/// A shared object as its first base class
pub fn options_base<T: OptionsHandle>(options: Arc<T>) -> Arc<CBlastOptionsHandle> {
    // T has the layout of the base class
    unsafe { Arc::from_raw(Arc::into_raw(options).cast()) }
}

/// `class Derived : public Base`, with the virtual functions it overrides: `f = f_impl`.
#[doc(hidden)]
#[macro_export]
macro_rules! OPTIONS_HANDLE {
    ($(#[$doc:meta])* $n:ident: $base:ident { $($v:ident = $f:ident,)* }) => {
        $(#[$doc])*
        #[repr(transparent)]
        pub struct $n($base);

        impl ::std::ops::Deref for $n {
            type Target = $base;
            fn deref(&self) -> &$base {
                &self.0
            }
        }

        unsafe impl $crate::algo::blast::api::blast_options_handle::OptionsHandle for $n {
            #[allow(clippy::needless_update)] // some classes have all of the functions
            const VTBL: &'static $crate::algo::blast::api::blast_options_handle::VTable = &$crate::algo::blast::api::blast_options_handle::VTable {
                class: &$crate::algo::blast::api::blast_options_handle::ClassInfo {
                    name: stringify!($n),
                    base: Some(<$base as $crate::algo::blast::api::blast_options_handle::OptionsHandle>::VTBL.class),
                },
                $($v: |h| h.x_static_cast::<$n>().$f(),)*
                ..*<$base as $crate::algo::blast::api::blast_options_handle::OptionsHandle>::VTBL
            };

            fn into_handle(self) -> $crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle {
                self.0.into_handle()
            }
        }

        impl $n {
            /// What a constructor does after the one of the base class: the object is now of this class.
            fn x_construct(base: $base) -> Self {
                let retval = $n(base);
                retval.x_set_class::<$n>();
                retval
            }

            /// Create options handle from an existing options object, without setting defaults.
            pub fn from_options(opt: ::std::sync::Arc<$crate::algo::blast::api::blast_options::CBlastOptions>) -> Self {
                Self::x_construct($base::from_options(opt))
            }
        }
    };
}

/// Access to options through the handle, for the classes that have them.
#[doc(hidden)]
#[macro_export]
macro_rules! OPTIONS_ACCESS {
    ($n:ident { $($get:ident $set:ident $t:ty;)* }) => { impl $n {
        $(pub fn $get(&self) -> $t {
            self.m_Opts.$get()
        }
        pub fn $set(&self, x: $t) -> Result<(), CException> {
            self.m_Opts.$set(x)
        })*
    } };
}

macro_rules! VIRTUAL {
    ($($f:ident)*) => { impl CBlastOptionsHandle {
        $(pub fn $f(&self) -> Result<(), CException> {
            (self.m_vtbl.get().$f)(self)
        })*
    } };
}

VIRTUAL! {
    set_defaults
    set_remote_program_and_service_blast3
    set_lookup_table_defaults
    set_query_option_defaults
    set_initial_word_options_defaults
    set_gapped_extension_defaults
    set_scoring_options_defaults
    set_hit_saving_options_defaults
    set_effective_lengths_options_defaults
    set_subject_sequence_options_defaults
    set_mb_lookup_table_defaults
    set_mb_initial_word_options_defaults
    set_mb_gapped_extension_defaults
    set_mb_scoring_options_defaults
    set_mb_hit_saving_options_defaults
}

OPTIONS_ACCESS! { CBlastOptionsHandle {
    // Initial word options
    get_window_size set_window_size i32;
    get_off_diagonal_range set_off_diagonal_range i32;
    // Query setup options
    get_mask_at_hash set_mask_at_hash bool;
    // Gapped extension options
    get_gap_x_dropoff set_gap_x_dropoff f64;
    get_gap_trigger set_gap_trigger f64;
    get_gap_x_dropoff_final set_gap_x_dropoff_final f64;
    // Hit saving options
    get_hitlist_size set_hitlist_size i32;
    get_max_num_hsp_per_sequence set_max_num_hsp_per_sequence i32;
    get_max_hsps_per_subject set_max_hsps_per_subject i32;
    get_evalue_threshold set_evalue_threshold f64;
    get_cutoff_score set_cutoff_score i32;
    get_percent_identity set_percent_identity f64;
    get_query_cov_hsp_perc set_query_cov_hsp_perc f64;
    get_min_diag_separation set_min_diag_separation i32;
    get_gapped_mode set_gapped_mode bool;
    get_culling_limit set_culling_limit i32;
    get_mask_level set_mask_level i32;
    get_complexity_adj_mode set_complexity_adj_mode bool;
    get_low_score_perc set_low_score_perc f64;
    // Effective lengths options
    get_db_length set_db_length i64;
    get_db_seq_num set_db_seq_num u32;
    get_effective_search_space set_effective_search_space i64;
} }

impl CBlastOptionsHandle {
    /// Default c-tor
    pub(super) fn new(locality: EAPILocality) -> Self {
        Self::from_options(Arc::new(CBlastOptions::new(locality)))
    }

    /// Create Options Handle from Existing CBlastOptions Object
    pub(super) fn from_options(opt: Arc<CBlastOptions>) -> Self {
        CBlastOptionsHandle { m_Opts: opt, m_vtbl: Shareable::new(Self::VTBL), m_Kmer: Shareable::new((0.0, 0, 0)) }
    }

    pub(super) fn x_set_class<T: OptionsHandle>(&self) {
        self.m_vtbl.set(T::VTBL);
    }

    /// `static_cast<T&>`, for the table of virtual functions: only objects of class T get there.
    pub(super) fn x_static_cast<T: OptionsHandle>(&self) -> &T {
        self.dynamic_cast().expect("virtual function of the object's class")
    }

    /// `dynamic_cast<T*>`
    pub fn dynamic_cast<T: OptionsHandle>(&self) -> Option<&T> {
        let mut class = Some(self.m_vtbl.get().class);
        while let Some(c) = class {
            if c.name == T::VTBL.class.name {
                return Some(unsafe { &*(&raw const *self).cast::<T>() });
            }
            class = c.base;
        }
        None
    }

    /// Validate the options contained in this object
    pub fn validate(&self) -> Result<bool, CException> {
        self.m_Opts.validate()
    }

    /// Return the object which this object is a handle for.
    pub fn get_options(&self) -> &CBlastOptions {
        &self.m_Opts
    }

    /// `SetOptions()`: the same object, to share it.
    pub fn set_options(&self) -> &Arc<CBlastOptions> {
        &self.m_Opts
    }

    /// Returns true if this object needs default values set.
    pub fn done_defaults(&self) {
        self.m_Opts.done_defaults();
    }

    pub fn clear_filter_options(&self) -> Result<(), CException> {
        self.m_Opts.clear_filter_options()
    }

    /// The caller has to free the string.
    pub fn get_filter_string(&self) -> Option<CText> {
        self.m_Opts.get_filter_string()
    }

    pub fn set_filter_string(&self, f: Option<&CStr>, clear: bool) -> Result<(), CException> {
        self.m_Opts.set_filter_string(f, clear)
    }

    /// Resets the state of the object to all default values.
    /// This is a template method (design pattern).
    fn set_defaults_impl(&self) -> Result<(), CException> {
        if self.m_Opts.get_locality() != EAPILocality::eRemote {
            self.m_Opts.set_defaults_mode(true);
            self.set_lookup_table_defaults()?;
            self.set_query_option_defaults()?;
            self.set_initial_word_options_defaults()?;
            self.set_gapped_extension_defaults()?;
            self.set_scoring_options_defaults()?;
            self.set_hit_saving_options_defaults()?;
            self.set_effective_lengths_options_defaults()?;
            self.set_subject_sequence_options_defaults()?;
            self.m_Opts.set_defaults_mode(false);
        }
        self.set_remote_program_and_service_blast3()
    }
}

/// Sets of tasks for the command line BLAST binaries
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ETaskSets {
    /// Nucleotide-nucleotide tasks
    eNuclNucl,
    /// Protein-protein tasks
    eProtProt,
    /// Mapping tasks
    eMapping,
    /// Retrieve all available tasks
    eAll,
}
pub use ETaskSets::*;

/// Creates BlastOptionsHandle objects with default values for the programs/tasks requested.
pub struct CBlastOptionsFactory;

impl CBlastOptionsFactory {
    /// Creates an options handle object configured with default options for the requested program,
    /// throws an exception if an unsupported program is requested
    pub fn create(program: EProgram, locality: EAPILocality) -> Result<CBlastOptionsHandle, CException> {
        Ok(match program {
            eBlastn => {
                let opts = CBlastNucleotideOptionsHandle::new(locality)?;
                opts.set_traditional_blastn_defaults()?;
                opts.into_handle()
            }
            eBlastp => CBlastAdvancedProteinOptionsHandle::new(locality)?.into_handle(),
            eBlastx => CBlastxOptionsHandle::new(locality)?.into_handle(),
            eTblastn => CTBlastnOptionsHandle::new(locality)?.into_handle(),
            eTblastx => CTBlastxOptionsHandle::new(locality)?.into_handle(),
            eMegablast => {
                let opts = CBlastNucleotideOptionsHandle::new(locality)?;
                opts.set_traditional_megablast_defaults()?;
                opts.into_handle()
            }
            eDiscMegablast => CDiscNucleotideOptionsHandle::new(locality)?.into_handle(),
            eRPSBlast => CBlastRPSOptionsHandle::new(locality)?.into_handle(),
            eRPSTblastn => CRPSTBlastnOptionsHandle::new(locality)?.into_handle(),
            ePSIBlast => CPSIBlastOptionsHandle::new(locality)?.into_handle(),
            ePSITblastn => {
                let retval = CPSIBlastOptionsHandle::new(locality)?;
                retval.set_psi_tblastn_defaults()?;
                retval.into_handle()
            }
            ePHIBlastp => CPHIBlastProtOptionsHandle::new(locality)?.into_handle(),
            ePHIBlastn => CPHIBlastNuclOptionsHandle::new(locality)?.into_handle(),
            eDeltaBlast => CDeltaBlastOptionsHandle::new(locality)?.into_handle(),
            eVecScreen => {
                let opts = CBlastNucleotideOptionsHandle::new(locality)?;
                opts.set_vec_screen_defaults()?;
                opts.into_handle()
            }
            eMapper => CMagicBlastOptionsHandle::new(locality)?.into_handle(),
            eKBlastp => CBlastpKmerOptionsHandle::new(locality)?.into_handle(),
            eBlastNotSet => NCBI_THROW!(CBlastException, eInvalidArgument, "eBlastNotSet may not be used as argument"),
            _ => ncbi_toolkit::corelib::ncbiexpt::abort(), // should never happen
        })
    }

    /// Retrieves a set of supported tasks
    pub fn get_tasks(choice: ETaskSets) -> BTreeSet<string> {
        let mut retval = BTreeSet::new();
        let mut insert = |tasks: &[&str]| retval.extend(tasks.iter().map(|x| string::from(*x)));
        if choice == eNuclNucl || choice == eAll {
            // -RMH-
            insert(&["blastn", "blastn-short", "megablast", "dc-megablast", "vecscreen", "rmblastn"]);
        }

        if choice == eProtProt || choice == eAll {
            insert(&["blastp", "blastp-short", "blastp-fast"]);
        }

        if choice == eAll {
            insert(&["psiblast", "phiblastp", "rpsblast", "rpstblastn", "blastx", "blastx-fast"]);
            insert(&["deltablast", "tblastn", "tblastn-fast", "psitblastn", "tblastx", "kblastp"]);
        }

        if choice == eMapping || choice == eAll {
            insert(&["mapper", "mapr2g", "mapr2r", "mapg2g"]);
        }
        retval
    }

    /// Return the documentation for the provided task. The original means to ignore case, but uses the
    /// lower-case copy, as this does.
    pub fn get_documentation(task_name: &[u8]) -> &'static str {
        let task = task_name.to_ascii_lowercase();
        match &task[..] {
            b"blastn" => "Traditional BLASTN requiring an exact match of 11",
            b"blastn-short" => "BLASTN program optimized for sequences shorter than 50 bases",
            b"vecscreen" => "BLASTN with several options re-set for running VecScreen",
            b"rmblastn" => "BLASTN with complexity adjusted scoring and masklevelfiltering",
            b"blastp" => "Traditional BLASTP to compare a protein query to a protein database",
            b"blastp-short" => "BLASTP optimized for queries shorter than 30 residues",
            b"blastp-fast" => "BLASTP optimized for faster runtime",
            b"blastx" => "Search of a (translated) nucleotide query against a protein database",
            b"blastx-fast" => "Search of a (translated) nucleotide query against a protein database with parameters optimized for faster runtime",
            b"dc-megablast" => "Discontiguous megablast used to find more distant (e.g., interspecies) sequences",
            b"megablast" => "Traditional megablast used to find very similar (e.g., intraspecies or closely related species) sequences",
            x if x.starts_with(b"phiblast") => "Limits BLASTP search to those subjects with a pattern matching one in the query",
            b"psiblast" => "PSIBLAST that searches a (protein) profile against a protein database",
            b"rpsblast" => "Search of a protein query against a database of motifs",
            b"rpstblastn" => "Search of a (translated) nucleotide query against a database of motifs",
            b"tblastn" => "Search of a protein query against a (translated) nucleotide database",
            b"tblastn-fast" => "Search of a protein query against a (translated) nucleotide database with parameters optimized for faster runtime",
            b"psitblastn" => "Search of a PSSM against a (translated) nucleotide database",
            b"tblastx" => "Search of a (translated) nucleotide query against a (translated) nucleotide database",
            b"deltablast" => "DELTA-BLAST builds profile using conserved domain and uses this profile to search protein database",
            b"mapper" => "Map short reads to a genome",
            b"mapr2g" => "Map RNA-seq sequence to a genome",
            b"mapr2r" => "Map RNA-seq sequences to an mRNA database",
            b"mapg2g" => "Map genomic reads to a genome",
            b"kblastp" => "Kmer screenign followed by BLASTP",
            _ => "Unknown task",
        }
    }

    /// Creates an options handle object configured with default options for the requested task,
    /// throws an exception if an unsupported task is requested.
    /// The original converts its copy of the name to lower case in place.
    pub fn create_task(task: &[u8], locality: EAPILocality) -> Result<CBlastOptionsHandle, CException> {
        let task = task.to_ascii_lowercase();
        throw_if_invalid_task(&task)?;
        let s_fast_defaults = |opts: &CBlastOptions| -> Result<(), CException> {
            opts.set_lookup_table_type(eCompressedAaLookupTable)?;
            opts.set_word_threshold(BLAST_WORD_THRESHOLD_BLASTP_FAST.into())
        };

        Ok(match &task[..] {
            b"blastn" | b"blastn-short" | b"rmblastn" | b"vecscreen" => {
                let retval = Self::create(eBlastn, locality)?;
                let opts = retval.x_static_cast::<CBlastNucleotideOptionsHandle>();
                if task == b"blastn-short" {
                    opts.set_match_reward(1)?;
                    opts.set_mismatch_penalty(-3)?;
                    opts.set_evalue_threshold(1000.0)?;
                    opts.set_word_size(7)?;
                    opts.clear_filter_options()?;
                } else if task == b"vecscreen" {
                    opts.set_vec_screen_defaults()?;
                } else if task == b"rmblastn" {
                    // This blastn task has these set to zero because rmblastn requires a matrix. -RMH-
                    opts.set_match_reward(0)?;
                    opts.set_mismatch_penalty(0)?;
                }
                retval
            }
            b"megablast" => Self::create(eMegablast, locality)?,
            b"dc-megablast" => Self::create(eDiscMegablast, locality)?,
            b"blastp" | b"blastp-short" | b"blastp-fast" => {
                let retval = Self::create(eBlastp, locality)?;
                let opts = retval.x_static_cast::<CBlastAdvancedProteinOptionsHandle>();
                if task == b"blastp-short" {
                    opts.set_matrix_name(Some(c"PAM30"))?;
                    opts.set_gap_opening_cost(9)?;
                    opts.set_gap_extension_cost(1)?;
                    opts.set_evalue_threshold(20000.0)?;
                    opts.set_word_size(2)?;
                    opts.clear_filter_options()?;
                } else if task == b"blastp-fast" {
                    opts.set_word_size(5)?;
                    s_fast_defaults(opts.set_options())?;
                    opts.set_chaining(true)?;
                }
                retval
            }
            b"psiblast" => Self::create(ePSIBlast, locality)?,
            b"psitblastn" => Self::create(ePSITblastn, locality)?,
            b"phiblastp" => Self::create(ePHIBlastp, locality)?,
            b"rpsblast" => Self::create(eRPSBlast, locality)?,
            b"rpstblastn" => Self::create(eRPSTblastn, locality)?,
            b"blastx" | b"blastx-fast" => {
                let retval = Self::create(eBlastx, locality)?;
                let opts = retval.x_static_cast::<CBlastxOptionsHandle>();
                if task == b"blastx-fast" {
                    opts.set_word_size(5)?;
                    s_fast_defaults(opts.set_options())?;
                }
                retval
            }
            b"tblastn" | b"tblastn-fast" => {
                let retval = Self::create(eTblastn, locality)?;
                let opts = retval.x_static_cast::<CTBlastnOptionsHandle>();
                if task == b"tblastn-fast" {
                    opts.set_word_size(5)?;
                    s_fast_defaults(opts.set_options())?;
                }
                retval
            }
            b"tblastx" => Self::create(eTblastx, locality)?,
            b"deltablast" => Self::create(eDeltaBlast, locality)?,
            b"mapper" | b"mapr2g" | b"mapr2r" | b"mapg2g" => {
                let retval = Self::create(eMapper, locality)?;
                let opts = retval.x_static_cast::<CMagicBlastOptionsHandle>();
                if task == b"mapr2g" {
                    opts.set_rna_to_genome_defaults()?;
                } else if task == b"mapr2r" {
                    opts.set_rna_to_rna_defaults()?;
                } else {
                    opts.set_genome_to_genome_defaults()?;
                }
                retval
            }
            b"kblastp" => Self::create(eKBlastp, locality)?,
            _ => ncbi_toolkit::corelib::ncbiexpt::abort(), // should never get here
        })
    }
}
