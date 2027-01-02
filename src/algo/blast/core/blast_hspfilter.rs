//! Port of `include/algo/blast/core/blast_hspfilter.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_hits::{BlastHSPList, BlastHSPResults};
use crate::algo::blast::core::hspfilter_besthit::{BlastHSPBestHitData, s_blast_hsp_best_hit_final, s_blast_hsp_best_hit_init, s_blast_hsp_best_hit_pipe_run, s_blast_hsp_best_hit_run, s_blast_hsp_best_hit_run_rps};
use crate::algo::blast::core::hspfilter_collector::{BlastHSPCollectorData, s_blast_hsp_collector_final, s_blast_hsp_collector_init, s_blast_hsp_collector_run, s_blast_hsp_collector_run_rps};
use crate::algo::blast::core::hspfilter_culling::{BlastHSPCullingData, s_blast_hsp_culling_final, s_blast_hsp_culling_init, s_blast_hsp_culling_pipe_run, s_blast_hsp_culling_run};
use crate::algo::blast::core::hspfilter_mapper::{BlastHSPMapperData, s_blast_hsp_mapper_final, s_blast_hsp_mapper_paired_init, s_blast_hsp_mapper_spliced_paired_run};
use crate::algo::blast::core::spliced_hits::BlastMappingResults;

// ===== include/algo/blast/core/blast_hspfilter.h =====

/// What a stream does with the hits that are written to it. The original has a table of functions and untyped data.
pub enum BlastHSPWriter {
    Collector(BlastHSPCollectorData),
    /// For profiles, where a list has the hits of several subjects
    CollectorRps(BlastHSPCollectorData),
    BestHit(BlastHSPBestHitData),
    /// For profiles, where a list has the hits of several subjects
    BestHitRps(BlastHSPBestHitData),
    Culling(BlastHSPCullingData),
    Mapper(BlastHSPMapperData),
}

impl BlastHSPWriter {
    pub fn init(&mut self, results: &BlastHSPResults) -> i32 {
        match self {
            Self::Collector(data) | Self::CollectorRps(data) => s_blast_hsp_collector_init(data, results),
            Self::BestHit(data) | Self::BestHitRps(data) => s_blast_hsp_best_hit_init(data, results),
            Self::Culling(data) => s_blast_hsp_culling_init(data, results),
            // SAFETY: what the search has given it is valid as long as the search runs
            Self::Mapper(data) => s_blast_hsp_mapper_paired_init(data, results),
        }
    }

    /// Saves the hits of a list, in `results` if it doesn't keep them itself until the end
    pub fn run(&mut self, results: &mut BlastHSPResults, hsp_list: Option<Box<BlastHSPList>>) -> i32 {
        // SAFETY: what the search has given them is valid as long as the search runs
        unsafe {
            match self {
                Self::Collector(data) => s_blast_hsp_collector_run(data, results, hsp_list),
                Self::CollectorRps(data) => s_blast_hsp_collector_run_rps(data, results, hsp_list),
                Self::BestHit(data) => s_blast_hsp_best_hit_run(data, hsp_list),
                Self::BestHitRps(data) => s_blast_hsp_best_hit_run_rps(data, hsp_list),
                Self::Culling(data) => s_blast_hsp_culling_run(data, hsp_list),
                Self::Mapper(data) => s_blast_hsp_mapper_spliced_paired_run(data, hsp_list),
            }
        }
    }

    pub fn finalize(&mut self, results: &mut BlastHSPResults) -> i32 {
        match self {
            Self::Collector(data) | Self::CollectorRps(data) => s_blast_hsp_collector_final(data, results),
            Self::BestHit(data) | Self::BestHitRps(data) => s_blast_hsp_best_hit_final(data, results),
            Self::Culling(data) => s_blast_hsp_culling_final(data, results),
            Self::Mapper(_) => panic!("the results of a mapping are BlastMappingResults"),
        }
    }

    /// The same for a mapping
    pub fn finalize_mapping(&mut self, results: &mut BlastMappingResults) -> i32 {
        let Self::Mapper(data) = self else { panic!("only a mapping has BlastMappingResults") };
        // SAFETY: what the search has given it is valid as long as the search runs
        unsafe { s_blast_hsp_mapper_final(data, results) }
    }
}

/// What a pipe does with the results of a stage
pub enum BlastHSPPipeFilter {
    BestHit(BlastHSPBestHitData),
    Culling(BlastHSPCullingData),
}

/// ADT definition of BlastHSPPipe
pub struct BlastHSPPipe {
    pub filter: BlastHSPPipeFilter,
    /// the next pipe in chain
    pub next: Option<Box<BlastHSPPipe>>,
}

impl BlastHSPPipe {
    pub fn run(&mut self, results: &mut BlastHSPResults) -> i32 {
        // SAFETY: the query information is valid as long as the search runs
        unsafe {
            match &mut self.filter {
                BlastHSPPipeFilter::BestHit(data) => s_blast_hsp_best_hit_pipe_run(data, results),
                BlastHSPPipeFilter::Culling(data) => s_blast_hsp_culling_pipe_run(data, results),
            }
        }
    }
}
