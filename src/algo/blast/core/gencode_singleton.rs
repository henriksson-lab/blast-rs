//! Port of `include/algo/blast/core/gencode_singleton.h` and `src/algo/blast/core/gencode_singleton.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_dynarray::{SDynamicSGenCodeNodeArray, SGenCodeNode, dynamic_s_gen_code_node_array_append, dynamic_s_gen_code_node_array_find, dynamic_s_gen_code_node_array_free, dynamic_s_gen_code_node_array_new};

// ===== src/algo/blast/core/gencode_singleton.c =====

/// The singleton instance
pub static mut g_theInstance: *mut SDynamicSGenCodeNodeArray = core::ptr::null_mut();

/// Initialize the genetic code singleton.
/// @note this function is *NOT* thread safe, call it from the main thread
/// @sa CAutomaticGenCodeSingleton
pub unsafe extern "C-unwind" fn gen_code_singleton_init() {
    if g_theInstance.is_null() {
        g_theInstance = dynamic_s_gen_code_node_array_new();
    }
    debug_assert!(!g_theInstance.is_null());
}

/// Uninitialize the genetic code singleton
pub unsafe extern "C-unwind" fn gen_code_singleton_fini() {
    g_theInstance = dynamic_s_gen_code_node_array_free(g_theInstance);
}

/// Add a genetic code entry to the singleton
/// @param gen_code_id genetic code id [in]
/// @param gen_code_str genetic code string [in]
/// @return 0 if SUCCESS or already there, otherwise BLASTERR_MEMORY
pub unsafe extern "C-unwind" fn gen_code_singleton_add(gen_code_id: u32, gen_code_str: *const u8) -> i16 {
    let mut node: SGenCodeNode = core::mem::zeroed();
    node.gc_id = gen_code_id;
    node.gc_str = gen_code_str.cast_mut();
    debug_assert!(!g_theInstance.is_null());
    dynamic_s_gen_code_node_array_append(g_theInstance, node)
}

/// Returns the genetic code string for the requested genetic code id
/// @param gen_code_id genetic code id [in]
/// @return the genetic code string or NULL if this genetic code was not added
/// to the singleton
/// @note it's the API layer's responsibility to add least add
/// BLAST_GENETIC_CODE to the singleton (for backwards compatibility and to meet
/// the engine's expectations)
pub unsafe extern "C-unwind" fn gen_code_singleton_find(gen_code_id: u32) -> *mut u8 {
    debug_assert!(!g_theInstance.is_null());
    dynamic_s_gen_code_node_array_find(g_theInstance, gen_code_id)
}
