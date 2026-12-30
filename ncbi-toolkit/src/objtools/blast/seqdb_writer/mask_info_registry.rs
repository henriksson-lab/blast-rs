//! objtools/blast/seqdb_writer/mask_info_registry: assigns numbers to filtering algorithms.
use super::writedb_error::CWriteDBException;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::blastdb::EBlast_filter_program;
use crate::objects::blastdb::*;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeSet;

/// Registrar class for BLAST database masking algorithm identifiers
#[derive(Default)]
pub struct CMaskInfoRegistry {
    /// The set of used algorithm IDs
    m_UsedIds: BTreeSet<i32>,
    m_RegisteredAlgos: Vec<string>,
}

impl CMaskInfoRegistry {
    /// Verify whether the provided algorithm ID has been registered with this object
    pub fn is_registered(&self, algo_id: i32) -> bool {
        self.m_UsedIds.contains(&algo_id)
    }

    /// `x_AssignId(start, end)`
    fn x_assign_id(&self, start: i32, end: i32) -> Result<i32, CException> {
        self.x_find_next_valid_id_within_range(start, end)
    }

    /// `x_AssignId(start, end, use_start)`: `start` is for the algorithm with default arguments.
    fn x_assign_id_start(&self, start: i32, end: i32, use_start: bool) -> Result<i32, CException> {
        if use_start {
            if self.m_UsedIds.contains(&start) {
                NCBI_THROW!(CWriteDBException, eArgErr, "Masking algorithm with default arguments already provided");
            }
            Ok(start)
        } else {
            self.x_find_next_valid_id_within_range(start + 1, end)
        }
    }

    fn x_find_next_valid_id_within_range(&self, start: i32, stop: i32) -> Result<i32, CException> {
        for id in start..stop.min(eBlast_filter_program_max as i32) {
            if !self.m_UsedIds.contains(&id) {
                return Ok(id);
            }
        }
        NCBI_THROW!(CWriteDBException, eArgErr, format!("Too many IDs in range {start}-{stop}"));
    }

    /// Attempt to register an algorithm with a name of its own.
    pub fn add_id(&mut self, id: &string) -> Result<i32, CException> {
        if self.m_RegisteredAlgos.contains(id) {
            NCBI_THROW!(CWriteDBException, eArgErr, "Duplicate masking algorithm found.");
        }
        self.m_RegisteredAlgos.push(id.clone());
        let algo_id = self.x_assign_id(eBlast_filter_program_other as i32, eBlast_filter_program_max as i32)?;
        self.m_UsedIds.insert(algo_id);
        Ok(algo_id)
    }

    /// Attempt to register the information about a masking algorithm.
    pub fn add(&mut self, program: EBlast_filter_program, options: &string, progname: &string) -> Result<i32, CException> {
        let program = program as i32;
        let algo_descr = STR!(program.to_string(), progname, options);
        if self.m_RegisteredAlgos.contains(&algo_descr) {
            NCBI_THROW!(CWriteDBException, eArgErr, "Duplicate masking algorithm found.");
        }
        self.m_RegisteredAlgos.push(algo_descr);

        const DUST: i32 = eBlast_filter_program_dust as i32;
        const SEG: i32 = eBlast_filter_program_seg as i32;
        const WINDOWMASKER: i32 = eBlast_filter_program_windowmasker as i32;
        const REPEAT: i32 = eBlast_filter_program_repeat as i32;
        const OTHER: i32 = eBlast_filter_program_other as i32;
        const MAX: i32 = eBlast_filter_program_max as i32;
        let algo_id = match program {
            DUST => self.x_assign_id_start(program, SEG, options.is_empty())?,
            SEG => self.x_assign_id_start(program, WINDOWMASKER, options.is_empty())?,
            WINDOWMASKER => self.x_assign_id_start(program, REPEAT, options.is_empty())?,
            REPEAT => self.x_assign_id(program, OTHER)?,
            OTHER => self.x_assign_id(program, MAX)?,
            _ => NCBI_THROW!(CWriteDBException, eArgErr, format!("Invalid filtering program: {program}")),
        };
        self.m_UsedIds.insert(algo_id);
        Ok(algo_id)
    }
}
