//! algo/blast/api/effsearchspace_calc: calculation of the effective search space.
use super::query_data::CQueryPart;
use super::blast_exception::CBlastException;
use super::blast_memento_priv::CBlastOptionsMemento;
use super::blast_options::CBlastOptions;
use super::blast_types::TSearchMessages;
use super::core_ref::CCoreRef;
use super::query_data::{ILocalQueryData, IQueryFactory};
use super::setup_factory::{CSetupFactory, TBlastScoreBlk};
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::c_array::{CText, ptr};
use crate::algo::blast::core::blast_parameters::blast_effective_lengths_parameters_new;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::*;
use crate::algo::blast::core::blast_setup::blast_calc_eff_lengths;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use std::sync::Arc;

/// Auxiliary class to disable filtering for efficiency, as the effective search space calculation
/// doesn't care about filtering, and to put it back.
struct CFilteringMemento<'a> {
    m_OptsMemento: &'a CBlastOptionsMemento,
    m_FilterString: Option<CText>,
    m_FilterOpts: Option<Box<SBlastFilterOptions>>,
}

impl<'a> CFilteringMemento<'a> {
    fn new(opts_memento: &'a CBlastOptionsMemento) -> Self {
        let query_opts = &mut opts_memento.write().m_QueryOpts;
        let retval = CFilteringMemento { m_OptsMemento: opts_memento, m_FilterString: query_opts.filter_string.take(), m_FilterOpts: query_opts.filtering_options.take() };
        s_blast_filter_options_new(&mut query_opts.filtering_options, eEmpty);
        retval
    }
}

impl Drop for CFilteringMemento<'_> {
    fn drop(&mut self) {
        let query_opts = &mut self.m_OptsMemento.write().m_QueryOpts;
        query_opts.filter_string = self.m_FilterString.take();
        query_opts.filtering_options = self.m_FilterOpts.take();
    }
}

/// Auxiliary class to compute effective search space
pub struct CEffectiveSearchSpaceCalculator {
    /// source of query sequence(s)
    _m_QueryFactory: Arc<dyn IQueryFactory>,
    /// the data of the queries, in which the search spaces are stored
    m_LocalData: Arc<dyn ILocalQueryData>,
    /// BLAST program
    m_Program: EBlastProgramType,
}

impl CEffectiveSearchSpaceCalculator {
    /// Can be used for one or more queries.
    pub fn new(query_factory: Arc<dyn IQueryFactory>, options: &Arc<CBlastOptions>, db_num_seqs: i32, db_num_bases: i64, sbp: Option<&TBlastScoreBlk>) -> Result<Self, CException> {
        let m_Program = options.get_program_type();
        let new_sbp;
        let local_data = query_factory.make_local_query_data(options)?;

        let opts_memento = options.create_snapshot();
        let sbp = {
            let mut messages = TSearchMessages::default();
            let _fm = CFilteringMemento::new(&opts_memento);
            let sbp = match sbp {
                Some(sbp) => sbp,
                None => {
                    new_sbp = CSetupFactory::create_score_block(&opts_memento, &*local_data, None, &mut messages, None, None)?;
                    &new_sbp
                }
            };
            debug_assert!(!messages.has_messages());
            sbp
        };

        let mut query_info = local_data.set_query_info()?;
        let opts = opts_memento.read();
        let mut eff_len_params = None;
        // Initialize the effective length parameters with real values of database length and number of sequences
        blast_effective_lengths_parameters_new(&opts.m_EffLenOpts, db_num_bases, db_num_seqs, &mut eff_len_params);
        // Safety: the options, the statistics and the query data are complete
        let status = unsafe {
            blast_calc_eff_lengths(m_Program, &opts.m_ScoringOpts, &*ptr(&eff_len_params), sbp.get_pointer().as_ref(), Some(&mut *query_info), None)
        };
        drop(query_info);
        if status != 0 {
            NCBI_THROW!(CBlastException, eCoreBlastError, "BLAST_CalcEffLengths failed");
        }
        Ok(CEffectiveSearchSpaceCalculator { _m_QueryFactory: query_factory, m_LocalData: local_data, m_Program })
    }

    pub fn get_query_info(&self) -> CQueryPart<'_, BlastQueryInfo> {
        self.m_LocalData.get_query_info().ok().expect("the constructor used it")
    }

    /// Retrieve the effective search space calculated for a given query
    pub fn get_eff_search_space(&self, query_index: usize) -> i64 {
        CCoreRef::from(&*self.get_query_info()).eff_search_space(self.m_Program, query_index as i32)
    }

    /// Retrieve the effective search space calculated for a given context
    pub fn get_eff_search_space_for_context(&self, ctx_index: usize) -> i64 {
        self.get_query_info().contexts()[ctx_index].eff_searchsp
    }
}
