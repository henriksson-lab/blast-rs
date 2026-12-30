//! corelib/ncbi_config: the configuration as a tree of parameters, for plugins such as the GenBank loader's readers.
//!
//! A section `[a/b]` is a node "b" in the node "a", and its entries are the leaves. Left out: trees with names whose case matters, synonyms,
//! and the functions for sizes and for errors as exceptions, which the plugins here don't use.
use super::ncbidiag::*;
use super::ncbiexpt::CException;
use super::ncbireg::CNcbiRegistry;
use super::ncbistr::NStr;
use super::string;
use crate::STR;
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::sync::Mutex;

const Corelib_Config: i32 = 102;

const kSubNode: &[u8] = b".SubNode";
const kSubSection: &[u8] = b".SubSection";
const kNodeName: &[u8] = b".NodeName";
const kIncludeSections: &[u8] = b".Include";

/// The number of a node in its tree
pub type TNode = usize;

#[derive(Clone, Default)]
struct SNode {
    id: string,
    value: string,
    parent: Option<TNode>,
    children: Vec<TNode>,
}

/// `CConfig::TParamTree`. Node 0 is the top.
#[derive(Clone)]
pub struct TParamTree {
    m_Nodes: Vec<SNode>,
}

type TSectionMap = BTreeMap<TNode, BTreeSet<string>>;

fn s_split<'a>(str: &'a [u8], delim: &'static [u8]) -> impl Iterator<Item = &'a [u8]> {
    str.split(|c| delim.contains(c)).filter(|s| !s.is_empty())
}

impl Default for TParamTree {
    fn default() -> Self {
        TParamTree { m_Nodes: vec![SNode::default()] }
    }
}

impl TParamTree {
    pub fn get_key(&self, node: TNode) -> &string {
        &self.m_Nodes[node].id
    }

    pub fn get_value(&self, node: TNode) -> &string {
        &self.m_Nodes[node].value
    }

    pub fn key_equal(&self, node: TNode, key: &[u8]) -> bool {
        NStr::equal_nocase(&self.m_Nodes[node].id, key)
    }

    /// Search for a node with the given name among those directly in `node`
    pub fn find_sub_node(&self, node: TNode, key: &[u8]) -> Option<TNode> {
        self.m_Nodes[node].children.iter().copied().find(|&n| self.key_equal(n, key))
    }

    pub fn add_node(&mut self, parent: TNode, id: &[u8], value: &[u8]) -> TNode {
        let node = self.m_Nodes.len();
        self.m_Nodes.push(SNode { id: id.to_vec(), value: value.to_vec(), parent: Some(parent), children: Vec::new() });
        self.m_Nodes[parent].children.push(node);
        node
    }

    fn remove_node(&mut self, node: TNode) {
        if let Some(parent) = self.m_Nodes[node].parent.take() {
            self.m_Nodes[parent].children.retain(|&n| n != node);
        }
    }

    fn find_or_create_node<'a>(&mut self, node_path: impl Iterator<Item = &'a [u8]>) -> TNode {
        node_path.fold(0, |node, name| self.find_sub_node(node, name).unwrap_or_else(|| self.add_node(node, name, b"")))
    }

    /// `s_FindSubNode()`: of a path from the top
    fn x_find_path(&self, path: &[u8]) -> Option<TNode> {
        s_split(path, b"/").try_fold(0, |node, name| self.find_sub_node(node, name))
    }

    fn s_parse_sub_nodes(&mut self, sub_nodes: &[u8], parent_node: TNode, inc_sections: &mut TSectionMap, rm_sections: &mut BTreeSet<string>) {
        let mut sub_set = BTreeMap::new();
        for sub in s_split(sub_nodes, b",; \t\n\r") {
            sub_set.entry(sub.to_ascii_lowercase()).or_insert(sub);
        }
        for sub_it in sub_set.into_values() {
            // extract the last element in the path
            let key = &sub_it[sub_it.iter().rposition(|&c| c == b'/').map_or(0, |pos| pos + 1)..];
            let sub_node = self.add_node(parent_node, key, b"");
            inc_sections.entry(sub_node).or_default().insert(sub_it.to_vec());
            rm_sections.insert(sub_it.to_vec());
        }
    }

    fn s_is_parent_node(&self, parent: TNode, child: TNode) -> bool {
        std::iter::successors(Some(child), |&n| self.m_Nodes[n].parent).any(|n| n == parent)
    }

    fn s_copy_tree(&mut self, parent: TNode, from: TNode) {
        let SNode { id, value, children, .. } = self.m_Nodes[from].clone();
        let node = self.add_node(parent, &id, &value);
        for child in children {
            self.s_copy_tree(node, child);
        }
    }

    fn s_include_node(&mut self, parent_node: TNode, inc_node: TNode) {
        for sub_it in self.m_Nodes[inc_node].children.clone() {
            match self.find_sub_node(parent_node, &self.m_Nodes[sub_it].id) {
                // Update the existing subtree to include all missing nodes
                Some(sub_node) => self.s_include_node(sub_node, sub_it),
                // Copy the whole subtree
                None => self.s_copy_tree(parent_node, sub_it),
            }
        }
    }

    fn s_expand_sub_nodes(&mut self, inc_sections: &mut TSectionMap, node: TNode) {
        // Node has included sections, expand them first.
        for inc_it in inc_sections.get(&node).cloned().unwrap_or_default() {
            let Some(inc_node) = self.x_find_path(&inc_it) else { continue };
            if self.s_is_parent_node(inc_node, node) {
                continue; // skip the offending subnode
            }
            self.s_expand_sub_nodes(inc_sections, inc_node);
            self.s_include_node(node, inc_node);
        }
        inc_sections.remove(&node);
        // In case there are includes on deeper levels expand them too
        for sub_it in self.m_Nodes[node].children.clone() {
            self.s_expand_sub_nodes(inc_sections, sub_it);
        }
    }

    /// `SNodeNameUpdater`, for a node and all in it
    fn x_update_names(&mut self, node: TNode, rm_node_name: &mut Vec<TNode>) {
        if self.key_equal(node, kNodeName)
            && let Some(parent) = self.m_Nodes[node].parent
            && !self.m_Nodes[node].value.is_empty()
        {
            self.m_Nodes[parent].id = self.m_Nodes[node].value.clone();
            rm_node_name.push(node);
        }
        for child in self.m_Nodes[node].children.clone() {
            self.x_update_names(child, rm_node_name);
        }
    }

    /// `CConfig::ConvertRegToTree()`
    pub fn convert_reg_to_tree(reg: &CNcbiRegistry) -> Self {
        let mut tree_root = TParamTree::default();
        // Collect included and sub-noded names for each section.
        let mut inc_sections = TSectionMap::new();
        // Nodes used in .SubNode must be removed from the tree root.
        let mut rm_sections = BTreeSet::new();

        for section_name in reg.enumerate_sections() {
            let node_ptr = if section_name.contains(&b'/') {
                tree_root.find_or_create_node(s_split(&section_name, b"/"))
            } else {
                tree_root.add_node(0, &section_name, b"")
            };
            let mut have_explicit_name = false;
            // Create section entries
            for element_name in reg.enumerate_entries(&section_name) {
                let element_value = reg.get(&section_name, &element_name);
                if NStr::equal_nocase(&element_name, kNodeName) {
                    have_explicit_name = true;
                }
                if NStr::equal_nocase(&element_name, kIncludeSections) {
                    inc_sections.entry(node_ptr).or_default().extend(s_split(&element_value, b",; \t\n\r").map(|s| s.to_vec()));
                    continue;
                }
                if NStr::equal_nocase(&element_name, kSubNode) || NStr::equal_nocase(&element_name, kSubSection) {
                    tree_root.s_parse_sub_nodes(&element_value, node_ptr, &mut inc_sections, &mut rm_sections);
                    continue;
                }
                // s_AddOrReplaceSubNode()
                match tree_root.find_sub_node(node_ptr, &element_name) {
                    Some(node) => tree_root.m_Nodes[node].value = element_value,
                    None => _ = tree_root.add_node(node_ptr, &element_name, &element_value),
                }
            }
            // Force node name to prevent overriding it by includes
            if !have_explicit_name {
                let key = tree_root.get_key(node_ptr).clone();
                tree_root.add_node(node_ptr, kNodeName, &key);
            }
        }

        tree_root.s_expand_sub_nodes(&mut inc_sections, 0);

        // Remove nodes used in .SubNode
        for rm_it in rm_sections {
            if let Some(rm_node) = tree_root.x_find_path(&rm_it) {
                tree_root.remove_node(rm_node);
            }
        }
        // Rename nodes as requested and remove .NodeName entries
        let mut rm_node_names = Vec::new();
        tree_root.x_update_names(0, &mut rm_node_names);
        for rm_it in rm_node_names {
            tree_root.remove_node(rm_it);
        }
        tree_root
    }
}

/// `ERR_POST_X_ONCE`, for each message
fn s_err_post_once(subcode: i32, msg: string) {
    static s_Posted: Mutex<Option<HashSet<string>>> = Mutex::new(None);
    if s_Posted.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_default().insert(STR!(subcode.to_string(), msg)) {
        err_post_x(Corelib_Config, subcode, eDiag_Error, &msg);
    }
}

/// Access to the parameters of a plugin: the leaves of a node. All functions return the default value if something is wrong
/// (`eErr_NoThrow`).
#[derive(Clone, Copy)]
pub struct CConfig<'a> {
    m_ParamTree: Option<(&'a TParamTree, TNode)>,
}

impl<'a> CConfig<'a> {
    pub fn new(param_tree: Option<(&'a TParamTree, TNode)>) -> Self {
        CConfig { m_ParamTree: param_tree }
    }

    pub fn get_string(&self, param_name: &str, default_value: &[u8]) -> string {
        let value = self.m_ParamTree.and_then(|(tree, node)| Some(tree.get_value(tree.find_sub_node(node, param_name.as_bytes())?)));
        value.filter(|v| !v.is_empty()).cloned().unwrap_or_else(|| default_value.to_vec())
    }

    fn x_get<T>(&self, driver_name: &str, param_name: &str, default_value: T, subcode: i32, parse: impl Fn(&[u8]) -> Result<T, CException>) -> T {
        let param = self.get_string(param_name, b"");
        if param.is_empty() {
            return default_value;
        }
        parse(&param).unwrap_or_else(|ex| {
            let msg = STR!(
                "Configuration error ", driver_name, ", incorrect parameter format:", param_name, " : ", param, " ", ex.what(),
                ". Default value is used"
            );
            s_err_post_once(subcode, msg);
            default_value
        })
    }

    pub fn get_int(&self, driver_name: &str, param_name: &str, default_value: i32) -> i32 {
        self.x_get(driver_name, param_name, default_value, 2, |s| NStr::string_to_int(s, 0, 10))
    }

    pub fn get_bool(&self, driver_name: &str, param_name: &str, default_value: bool) -> bool {
        self.x_get(driver_name, param_name, default_value, 4, NStr::string_to_bool)
    }
}
