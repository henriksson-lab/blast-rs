//! algo/blast/api/effsearchspace_calc: calculation of the effective search space.
use super::blast_aux::CBlastEffectiveLengthsParameters;
use super::blast_exception::CBlastException;
use super::blast_memento_priv::CBlastOptionsMemento;
use super::blast_options::CBlastOptions;
use super::blast_types::TSearchMessages;
use super::query_data::{ILocalQueryData, IQueryFactory};
use super::setup_factory::CSetupFactory;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_parameters::blast_effective_lengths_parameters_new;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::*;
use crate::algo::blast::core::blast_setup::blast_calc_eff_lengths;
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, blast_score_blk_free};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use core::ffi::c_char;
use core::ptr::null_mut;
use std::sync::Arc;

/// Auxiliary class to disable filtering for efficiency, as the effective search space calculation
/// doesn't care about filtering, and to put it back.
struct CFilteringMemento<'a> {
    m_OptsMemento: &'a CBlastOptionsMemento,
    m_FilterString: *mut c_char,
    m_FilterOpts: *mut SBlastFilterOptions,
}

impl<'a> CFilteringMemento<'a> {
    fn new(opts_memento: &'a CBlastOptionsMemento) -> Self {
        unsafe {
            let query_opts = opts_memento.m_QueryOpts;
            let retval = CFilteringMemento { m_OptsMemento: opts_memento, m_FilterString: (*query_opts).filter_string, m_FilterOpts: (*query_opts).filtering_options };
            (*query_opts).filter_string = null_mut();
            s_blast_filter_options_new(&mut (*query_opts).filtering_options, eEmpty);
            retval
        }
    }
}

impl Drop for CFilteringMemento<'_> {
    fn drop(&mut self) {
        unsafe {
            let query_opts = self.m_OptsMemento.m_QueryOpts;
            (*query_opts).filter_string = self.m_FilterString;
            s_blast_filter_options_free((*query_opts).filtering_options);
            (*query_opts).filtering_options = self.m_FilterOpts;
        }
    }
}

/// Auxiliary class to compute effective search space
pub struct CEffectiveSearchSpaceCalculator {
    /// source of query sequence(s), whose data `m_QueryInfo` is
    _m_QueryFactory: Arc<dyn IQueryFactory>,
    _local_data: Arc<dyn ILocalQueryData>,
    /// BLAST program
    m_Program: EBlastProgramType,
    /// struct to store eff. search spaces
    m_QueryInfo: *mut BlastQueryInfo,
}

impl CEffectiveSearchSpaceCalculator {
    /// Can be used for one or more queries. `sbp` may be null.
    pub fn new(query_factory: Arc<dyn IQueryFactory>, options: &Arc<CBlastOptions>, db_num_seqs: i32, db_num_bases: i64, mut sbp: *mut BlastScoreBlk) -> Result<Self, CException> {
        let m_Program = options.get_program_type();
        let mut delete_sbp = false;
        let local_data = query_factory.make_local_query_data(options)?;
        let m_QueryInfo = local_data.get_query_info()?;

        let opts_memento = options.create_snapshot();
        {
            let mut messages = TSearchMessages::default();
            let _fm = CFilteringMemento::new(&opts_memento);
            if sbp.is_null() {
                sbp = CSetupFactory::create_score_block(&opts_memento, &*local_data, null_mut(), &mut messages, None, None)?;
                delete_sbp = true;
            }
            debug_assert!(!messages.has_messages());
        }

        let eff_len_params = CBlastEffectiveLengthsParameters::default();
        // Initialize the effective length parameters with real values of database length and number of sequences
        let status = unsafe {
            blast_effective_lengths_parameters_new(opts_memento.m_EffLenOpts, db_num_bases, db_num_seqs, eff_len_params.as_ptr());
            let status = blast_calc_eff_lengths(m_Program, opts_memento.m_ScoringOpts, eff_len_params.get(), sbp, m_QueryInfo, null_mut());
            if delete_sbp {
                blast_score_blk_free(sbp);
            }
            status
        };
        if status != 0 {
            NCBI_THROW!(CBlastException, eCoreBlastError, "BLAST_CalcEffLengths failed");
        }
        Ok(CEffectiveSearchSpaceCalculator { _m_QueryFactory: query_factory, _local_data: local_data, m_Program, m_QueryInfo })
    }

    /// Retrieve the effective search space calculated for a given query
    pub fn get_eff_search_space(&self, query_index: usize) -> i64 {
        unsafe { blast_query_info_get_eff_search_space(self.m_QueryInfo, self.m_Program, query_index as i32) }
    }

    /// Retrieve the effective search space calculated for a given context
    pub fn get_eff_search_space_for_context(&self, ctx_index: usize) -> i64 {
        unsafe { (*(*self.m_QueryInfo).contexts.add(ctx_index)).eff_searchsp }
    }

    pub fn get_query_info(&self) -> *mut BlastQueryInfo {
        self.m_QueryInfo
    }
}
