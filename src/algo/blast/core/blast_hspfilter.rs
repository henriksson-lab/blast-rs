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
    /// # Safety
    /// The results have to be valid as long as the writer is used
    pub fn init(&mut self, results: *mut BlastHSPResults) -> i32 {
        unsafe {
            match self {
                Self::Collector(data) | Self::CollectorRps(data) => s_blast_hsp_collector_init(data, results),
                Self::BestHit(data) | Self::BestHitRps(data) => s_blast_hsp_best_hit_init(data, results),
                Self::Culling(data) => s_blast_hsp_culling_init(data, &*results),
                Self::Mapper(data) => s_blast_hsp_mapper_paired_init(data, results),
            }
        }
    }

    /// # Safety
    /// The list has to be valid; the writer owns it from here on
    pub fn run(&mut self, hsp_list: *mut BlastHSPList) -> i32 {
        unsafe {
            match self {
                Self::Collector(data) => s_blast_hsp_collector_run(data, hsp_list.as_mut()),
                Self::CollectorRps(data) => s_blast_hsp_collector_run_rps(data, hsp_list.as_mut()),
                Self::BestHit(data) => s_blast_hsp_best_hit_run(data, hsp_list.as_mut()),
                Self::BestHitRps(data) => s_blast_hsp_best_hit_run_rps(data, hsp_list.as_mut()),
                Self::Culling(data) => s_blast_hsp_culling_run(data, hsp_list.as_mut()),
                Self::Mapper(data) => s_blast_hsp_mapper_spliced_paired_run(data, hsp_list),
            }
        }
    }

    /// # Safety
    /// The results have to be those of `init()`
    pub fn finalize(&mut self, results: *mut BlastHSPResults) -> i32 {
        unsafe {
            match self {
                Self::Collector(data) | Self::CollectorRps(data) => s_blast_hsp_collector_final(data, &*results),
                Self::BestHit(data) | Self::BestHitRps(data) => s_blast_hsp_best_hit_final(data, results),
                Self::Culling(data) => s_blast_hsp_culling_final(data, results),
                Self::Mapper(_) => panic!("the results of a mapping are BlastMappingResults"),
            }
        }
    }

    /// The same for a mapping
    ///
    /// # Safety
    /// The results have to be valid
    pub fn finalize_mapping(&mut self, results: *mut BlastMappingResults) -> i32 {
        let Self::Mapper(data) = self else { panic!("only a mapping has BlastMappingResults") };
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
    /// # Safety
    /// The results have to be valid
    pub fn run(&mut self, results: *mut BlastHSPResults) -> i32 {
        unsafe {
            match &mut self.filter {
                BlastHSPPipeFilter::BestHit(data) => s_blast_hsp_best_hit_pipe_run(data, &mut *results),
                BlastHSPPipeFilter::Culling(data) => s_blast_hsp_culling_pipe_run(data, &mut *results),
            }
        }
    }
}
