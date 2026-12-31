//! algo/blast/api/blast_memento_priv: snapshots of the options.
use super::blast_options::CBlastOptions;
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use core::ptr::null_mut;
use libc::{malloc, memcpy};
use std::sync::Arc;

/// Class to capture a snapshot of the CBlastOptions's state. It points to the structures
/// of the options object, which it keeps.
#[derive(Clone)]
pub struct CBlastOptionsMemento {
    _m_Options: Arc<CBlastOptions>,
    pub m_ProgramType: EBlastProgramType,
    pub m_QueryOpts: *mut QuerySetUpOptions,
    pub m_LutOpts: *mut LookupTableOptions,
    pub m_InitWordOpts: *mut BlastInitialWordOptions,
    pub m_ExtnOpts: *mut BlastExtensionOptions,
    pub m_HitSaveOpts: *mut BlastHitSavingOptions,
    pub m_PSIBlastOpts: *mut PSIBlastOptions,
    pub m_DbOpts: *mut BlastDatabaseOptions,
    pub m_ScoringOpts: *mut BlastScoringOptions,
    pub m_EffLenOpts: *mut BlastEffectiveLengthsOptions,
}

unsafe impl Send for CBlastOptionsMemento {}
unsafe impl Sync for CBlastOptionsMemento {}

impl CBlastOptionsMemento {
    pub(super) fn new(options: &Arc<CBlastOptions>) -> Self {
        let local_opts = &options.m_Local;
        CBlastOptionsMemento {
            _m_Options: options.clone(),
            m_ProgramType: local_opts.get_program_type(),
            m_QueryOpts: local_opts.m_QueryOpts.get(),
            m_LutOpts: local_opts.m_LutOpts.get(),
            m_InitWordOpts: local_opts.m_InitWordOpts.get(),
            m_ExtnOpts: local_opts.m_ExtnOpts.get(),
            m_HitSaveOpts: local_opts.m_HitSaveOpts.get(),
            m_PSIBlastOpts: local_opts.m_PSIBlastOpts.get(),
            m_DbOpts: local_opts.m_DbOpts.get(),
            m_ScoringOpts: local_opts.m_ScoringOpts.get(),
            m_EffLenOpts: local_opts.m_EffLenOpts.get(),
        }
    }
}

/// The structures, for reading
macro_rules! STRUCTURES {
    ($($f:ident: $member:ident, $t:ty;)*) => {
        impl CBlastOptionsMemento {
            $(pub fn $f(&self) -> &$t {
                // Safety: the options object has the structure from its start to its end
                unsafe { &*self.$member }
            })*
        }
    };
}
STRUCTURES! {
    lut_opts: m_LutOpts, LookupTableOptions;
    init_word_opts: m_InitWordOpts, BlastInitialWordOptions;
    extn_opts: m_ExtnOpts, BlastExtensionOptions;
    hit_save_opts: m_HitSaveOpts, BlastHitSavingOptions;
    scoring_opts: m_ScoringOpts, BlastScoringOptions;
}

/// Auxiliary class to save the effective search spaces while the options hold a copy,
/// and to put them back.
pub struct CEffectiveSearchSpacesMemento<'a> {
    m_Options: &'a CBlastOptions,
    m_EffLenOrig: *mut BlastEffectiveLengthsOptions,
}

impl<'a> CEffectiveSearchSpacesMemento<'a> {
    pub fn new(options: &'a CBlastOptions) -> Self {
        unsafe {
            let eff_len_orig = options.m_Local.m_EffLenOpts.release();
            let mut eff_len_replace: *mut BlastEffectiveLengthsOptions = null_mut();
            blast_effective_lengths_options_new(&mut eff_len_replace);
            memcpy(eff_len_replace.cast(), eff_len_orig.cast(), size_of::<BlastEffectiveLengthsOptions>());
            let bytes = size_of::<i64>().wrapping_mul((*eff_len_orig).num_searchspaces as usize);
            (*eff_len_replace).searchsp_eff = malloc(bytes).cast();
            memcpy((*eff_len_replace).searchsp_eff.cast(), (*eff_len_orig).searchsp_eff.cast(), bytes);
            options.m_Local.m_EffLenOpts.reset(eff_len_replace);
            CEffectiveSearchSpacesMemento { m_Options: options, m_EffLenOrig: eff_len_orig }
        }
    }
}

impl Drop for CEffectiveSearchSpacesMemento<'_> {
    fn drop(&mut self) {
        // Safety: the options owned this structure before
        unsafe { self.m_Options.m_Local.m_EffLenOpts.reset(self.m_EffLenOrig) };
    }
}
