//! Port of `include/algo/blast/core/gencode_singleton.h` and `src/algo/blast/core/gencode_singleton.c` (NCBI BLAST+ 2.17.0).

use std::sync::{Mutex, RwLock};
use crate::algo::blast::core::blast_def::GENCODE_STRLEN;
use crate::algo::blast::core::blast_dynarray::{GenCodeString, SDynamicSGenCodeNodeArray, SGenCodeNode, dynamic_s_gen_code_node_array_append, dynamic_s_gen_code_node_array_find};
use crate::algo::blast::core::blast_message::BLASTERR_INVALIDPARAM;

// ===== src/algo/blast/core/gencode_singleton.c =====

/// The singleton instance
pub static g_theInstance: RwLock<Option<SDynamicSGenCodeNodeArray>> = RwLock::new(None);

/// Every genetic code that was ever in the singleton, once: sequences refer to them after the singleton is gone.
static KEPT: Mutex<Vec<GenCodeString>> = Mutex::new(vec![]);

fn keep(gen_code_str: &[u8; GENCODE_STRLEN as usize]) -> GenCodeString {
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    if let Some(&s) = kept.iter().find(|s| **s == gen_code_str) {
        return s;
    }
    let s: GenCodeString = Box::leak(Box::new(*gen_code_str));
    kept.push(s);
    s
}

/// Initialize the genetic code singleton.
/// @sa CAutomaticGenCodeSingleton
pub fn gen_code_singleton_init() {
    g_theInstance.write().unwrap_or_else(|e| e.into_inner()).get_or_insert_default();
}

/// Uninitialize the genetic code singleton
pub fn gen_code_singleton_fini() {
    *g_theInstance.write().unwrap_or_else(|e| e.into_inner()) = None;
}

/// Add a genetic code entry to the singleton
/// @param gen_code_id genetic code id [in]
/// @param gen_code_str genetic code string [in]
/// @return 0 if SUCCESS or already there, otherwise BLASTERR_INVALIDPARAM
pub fn gen_code_singleton_add(gen_code_id: u32, gen_code_str: Option<&[u8; GENCODE_STRLEN as usize]>) -> i16 {
    let mut instance = g_theInstance.write().unwrap_or_else(|e| e.into_inner());
    let instance = instance.as_mut().expect("the genetic code singleton is initialized");
    let Some(gen_code_str) = gen_code_str else {
        return BLASTERR_INVALIDPARAM as i16;
    };
    dynamic_s_gen_code_node_array_append(instance, SGenCodeNode { gc_id: gen_code_id, gc_str: keep(gen_code_str) });
    0
}

/// Returns the genetic code string for the requested genetic code id
/// @param gen_code_id genetic code id [in]
/// @return the genetic code string or None if this genetic code was not added
/// to the singleton
/// @note it's the API layer's responsibility to add least add
/// BLAST_GENETIC_CODE to the singleton (for backwards compatibility and to meet
/// the engine's expectations)
pub fn gen_code_singleton_find(gen_code_id: u32) -> Option<GenCodeString> {
    let instance = g_theInstance.read().unwrap_or_else(|e| e.into_inner());
    dynamic_s_gen_code_node_array_find(instance.as_ref().expect("the genetic code singleton is initialized"), gen_code_id)
}
