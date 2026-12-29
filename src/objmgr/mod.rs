//! objmgr: the object manager, as far as BLAST uses it: finding sequences by id and reading them.
pub mod bioseq_handle;
pub mod bioseq_info;
pub mod data_loader;
#[path = "impl/mod.rs"]
pub mod r#impl;
pub mod object_manager;
pub mod objmgr_exception;
pub mod scope;
pub mod seq_id_sort;
pub mod seq_map;
pub mod seq_map_ci;
pub mod seq_vector;
pub mod seq_vector_ci;
pub mod seqdesc_ci;
pub mod util;
