//! app/igblast/igblast_types: the clonotypes of the summary.
use ncbi_toolkit::corelib::string;
use std::collections::BTreeMap;

/// The order is that of `sort_order`.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct SCloneNuc {
    pub na: string,
    pub chain_type: string,
    pub v_gene: string,
    pub d_gene: string,
    pub j_gene: string,
}

pub struct SAaInfo {
    pub seqid: string,
    pub count: i32,
    pub all_seqid: string,
    pub min_identity: f64,
    pub max_identity: f64,
    pub total_identity: f64,
}

/// The order is that of `sort_order_aa_status`.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct SAaStatus {
    pub aa: string,
    pub productive: string,
}

pub type AaMap = BTreeMap<SAaStatus, SAaInfo>;
pub type CloneInfo = BTreeMap<SCloneNuc, AaMap>;

/// `x_SortByCount` compares these, the largest first
pub fn x_total_count(aa_map: &AaMap) -> i32 {
    aa_map.values().map(|info| info.count).sum()
}
