//! objtools/blast/seqdb_reader/seqdbfilter: tree of the OID filters that alias files specify.
//!
//! `Print` of the filter tree, a debugging aid, is not here.
use super::r#impl::seqdbgeneral::{CSeqDB_BasePath, CSeqDB_Path};
use crate::corelib::string;
use std::sync::Arc;

/// Type of file-specified filtering used.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum EMaskType {
    /// GI list.
    eGiList,
    /// TI list.
    eTiList,
    /// SI list.
    eSiList,
    /// OID list.
    eOidList,
    /// OID range [start, end).
    eOidRange,
    /// MEMBIT filter.
    eMemBit,
    /// Taxonomy id list.
    eTaxIdList,
}
use EMaskType::*;

/// Something that filters OIDs.
#[derive(Clone)]
pub struct CSeqDB_AliasMask {
    m_mask_type: EMaskType,
    m_path: CSeqDB_Path,
    m_begin: i32,
    m_end: i32,
    m_mem_bit: i32,
    m_oid_mask_type: i32,
}

impl CSeqDB_AliasMask {
    /// Mask that comes from a file.
    pub fn from_file(mask_type: EMaskType, fname: &CSeqDB_Path, oid_mask_type: i32) -> Self {
        CSeqDB_AliasMask { m_mask_type: mask_type, m_path: fname.clone(), m_begin: 0, m_end: 0, m_mem_bit: 0, m_oid_mask_type: oid_mask_type }
    }

    /// Mask that spans an OID range.
    pub fn from_range(begin: i32, end: i32) -> Self {
        CSeqDB_AliasMask { m_mask_type: eOidRange, m_path: CSeqDB_Path::default(), m_begin: begin, m_end: end, m_mem_bit: 0, m_oid_mask_type: 0 }
    }

    /// MEMB_BIT mask.
    pub fn from_mem_bit(mem_bit: i32) -> Self {
        CSeqDB_AliasMask { m_mask_type: eMemBit, m_path: CSeqDB_Path::default(), m_begin: 0, m_end: 0, m_mem_bit: mem_bit, m_oid_mask_type: 0 }
    }

    /// Build a string describing this.
    pub fn to_string(&self) -> string {
        let p = format!("{:?}", self.m_mask_type);
        if self.m_mask_type == eOidRange {
            format!("{{ {p}, {}:{} }}", self.m_begin, self.m_end).into()
        } else {
            [format!("{{ {p}, ").as_bytes(), self.m_path.get_path_s(), b" }"].concat()
        }
    }

    pub fn get_type(&self) -> EMaskType {
        self.m_mask_type
    }
    pub fn get_path(&self) -> &CSeqDB_Path {
        &self.m_path
    }
    pub fn get_begin(&self) -> i32 {
        self.m_begin
    }
    pub fn get_end(&self) -> i32 {
        self.m_end
    }
    pub fn get_mem_bit(&self) -> i32 {
        self.m_mem_bit
    }
    pub fn get_oid_mask_type(&self) -> i32 {
        self.m_oid_mask_type
    }
}

/// List of filters.
pub type TFilters = Vec<Arc<CSeqDB_AliasMask>>;

/// Tree of nodes, each with filters that apply to the volumes in it and below it.
#[derive(Clone, Default)]
pub struct CSeqDB_FilterTree {
    m_name: string,
    m_filters: TFilters,
    m_sub_nodes: Vec<Arc<CSeqDB_FilterTree>>,
    m_volumes: Vec<CSeqDB_BasePath>,
}

impl CSeqDB_FilterTree {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn set_name(&mut self, name: &string) {
        self.m_name = name.clone();
    }

    pub fn add_filters(&mut self, filters: &TFilters) {
        self.m_filters.extend_from_slice(filters);
    }

    pub fn get_filters(&self) -> &TFilters {
        &self.m_filters
    }

    pub fn add_node(&mut self, node: Arc<CSeqDB_FilterTree>) {
        self.m_sub_nodes.push(node);
    }

    pub fn add_nodes(&mut self, nodes: &[Arc<CSeqDB_FilterTree>]) {
        self.m_sub_nodes.extend_from_slice(nodes);
    }

    pub fn get_nodes(&self) -> &Vec<Arc<CSeqDB_FilterTree>> {
        &self.m_sub_nodes
    }

    pub fn add_volume(&mut self, vol: &CSeqDB_BasePath) {
        self.m_volumes.push(vol.clone());
    }

    pub fn add_volumes(&mut self, vols: &[CSeqDB_BasePath]) {
        self.m_volumes.extend_from_slice(vols);
    }

    pub fn get_volumes(&self) -> &Vec<CSeqDB_BasePath> {
        &self.m_volumes
    }

    /// Specialize this tree for the indicated volume: a copy without the parts that don't
    /// concern it. None if nothing does.
    pub fn specialize(&self, volname: &string) -> Option<Arc<CSeqDB_FilterTree>> {
        let mut clone = CSeqDB_FilterTree::new();

        clone.set_name(&self.m_name);

        // First, copy all filters.
        clone.add_filters(&self.m_filters);

        // Attach the specialized version of each subtree. If it has no filters of its own, its
        // contents are added directly.
        for iter in &self.m_sub_nodes {
            if let Some(sub) = iter.specialize(volname) {
                if !sub.get_filters().is_empty() {
                    clone.add_node(sub);
                } else {
                    clone.add_nodes(sub.get_nodes());
                    clone.add_volumes(sub.get_volumes());
                }
            }
        }

        // Add only the volume we are interested in.
        for iter in &self.m_volumes {
            if iter.get_base_path_s() == volname {
                clone.add_volume(iter);
            }
        }

        // A node that only has one subnode is replaced by it.
        let mut clone = Arc::new(clone);
        while clone.m_filters.is_empty() && clone.m_volumes.is_empty() && clone.m_sub_nodes.len() == 1 {
            let sub = clone.m_sub_nodes[0].clone();
            clone = sub;
        }

        // A tree without volumes is no use.
        if clone.m_sub_nodes.is_empty() && clone.m_volumes.is_empty() {
            return None;
        }

        Some(clone)
    }

    /// Check whether this tree represents any volume filtering.
    pub fn has_filter(&self) -> bool {
        if !self.m_filters.is_empty() {
            return true;
        }

        self.m_sub_nodes.iter().any(|iter| iter.has_filter())
    }
}
