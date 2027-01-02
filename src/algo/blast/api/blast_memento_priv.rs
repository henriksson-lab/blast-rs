//! algo/blast/api/blast_memento_priv: snapshots of the options.
use super::blast_options::CBlastOptions;
use super::blast_options_local_priv::SLocalOptions;
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use std::sync::{Arc, RwLockReadGuard, RwLockWriteGuard};

/// Class to capture a snapshot of the CBlastOptions's state. As the original's, which points to the structures
/// of the options object, it sees what is set later; only the program is that of its start.
#[derive(Clone)]
pub struct CBlastOptionsMemento {
    m_Options: Arc<CBlastOptions>,
    pub m_ProgramType: EBlastProgramType,
}

impl CBlastOptionsMemento {
    pub(super) fn new(options: &Arc<CBlastOptions>) -> Self {
        CBlastOptionsMemento { m_Options: options.clone(), m_ProgramType: options.get_program_type() }
    }

    /// The structures of the options object. Nobody can set an option while this exists.
    pub fn read(&self) -> RwLockReadGuard<'_, SLocalOptions> {
        self.m_Options.m_Local.read()
    }

    /// The same for changes
    pub fn write(&self) -> RwLockWriteGuard<'_, SLocalOptions> {
        self.m_Options.m_Local.write()
    }
}

/// Auxiliary class to save the effective search spaces while the options hold a copy,
/// and to put them back.
pub struct CEffectiveSearchSpacesMemento<'a> {
    m_Options: &'a CBlastOptions,
    m_EffLenOrig: BlastEffectiveLengthsOptions,
}

impl<'a> CEffectiveSearchSpacesMemento<'a> {
    pub fn new(options: &'a CBlastOptions) -> Self {
        CEffectiveSearchSpacesMemento { m_Options: options, m_EffLenOrig: options.m_Local.read().m_EffLenOpts.clone() }
    }
}

impl Drop for CEffectiveSearchSpacesMemento<'_> {
    fn drop(&mut self) {
        core::mem::swap(&mut self.m_Options.m_Local.write().m_EffLenOpts, &mut self.m_EffLenOrig);
    }
}
