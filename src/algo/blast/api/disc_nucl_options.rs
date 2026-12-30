//! algo/blast/api/disc_nucl_options: options of discontiguous megablast.
use super::blast_exception::CBlastException;
use super::blast_nucl_options::CBlastNucleotideOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::OPTIONS_HANDLE;
use ncbi_toolkit::NCBI_THROW;

OPTIONS_HANDLE! {
    /// Handle to the nucleotide-nucleotide options to the discontiguous BLAST algorithm.
    CDiscNucleotideOptionsHandle: CBlastNucleotideOptionsHandle {
        set_remote_program_and_service_blast3 = set_remote_program_and_service_blast3_impl,
        set_mb_lookup_table_defaults = set_mb_lookup_table_defaults_impl,
        set_mb_initial_word_options_defaults = set_mb_initial_word_options_defaults_impl,
        set_mb_gapped_extension_defaults = set_mb_gapped_extension_defaults_impl,
        set_mb_scoring_options_defaults = set_mb_scoring_options_defaults_impl,
    }
}

impl CDiscNucleotideOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastNucleotideOptionsHandle::new(locality)?);
        retval.set_defaults()?;
        retval.m_Opts.set_program(eDiscMegablast)?;
        Ok(retval)
    }

    /// Return template length
    pub fn get_template_length(&self) -> u8 {
        self.m_Opts.get_mb_template_length()
    }

    /// Set template length
    pub fn set_template_length(&self, length: u8) -> Result<(), CException> {
        self.m_Opts.set_mb_template_length(length)
    }

    /// Return template type
    pub fn get_template_type(&self) -> u8 {
        self.m_Opts.get_mb_template_type()
    }

    /// Set template type
    pub fn set_template_type(&self, r#type: u8) -> Result<(), CException> {
        self.m_Opts.set_mb_template_type(r#type)
    }

    /// Sets WordSize, 11 or 12 only
    pub fn set_word_size(&self, ws: i32) -> Result<(), CException> {
        if ws == 11 || ws == 12 {
            self.m_Opts.set_word_size(ws)
        } else {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Word size must be 11 or 12 only");
        }
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("blastn", "megablast");
        Ok(())
    }

    fn set_mb_lookup_table_defaults_impl(&self) -> Result<(), CException> {
        CBlastNucleotideOptionsHandle::set_mb_lookup_table_defaults_impl(self)?;

        // These are defaults for megablast, but not for the remote blastn/megablast service.
        let defaults_mode = self.m_Opts.get_defaults_mode();
        self.m_Opts.set_defaults_mode(false);

        self.set_template_type(0)?;
        self.set_template_length(18)?;
        self.set_word_size(BLAST_WORDSIZE_NUCL)?;

        self.m_Opts.set_defaults_mode(defaults_mode);
        Ok(())
    }

    fn set_mb_initial_word_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_x_dropoff(BLAST_UNGAPPED_X_DROPOFF_NUCL.into())?;

        let defaults_mode = self.m_Opts.get_defaults_mode();
        self.m_Opts.set_defaults_mode(false);

        self.set_window_size(BLAST_WINDOW_SIZE_DISC)?;

        self.m_Opts.set_defaults_mode(defaults_mode);
        Ok(())
    }

    fn set_mb_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        self.set_gap_x_dropoff(BLAST_GAP_X_DROPOFF_NUCL.into())?;
        self.set_gap_x_dropoff_final(BLAST_GAP_X_DROPOFF_FINAL_NUCL.into())?;
        self.set_gap_trigger(BLAST_GAP_TRIGGER_NUCL)?;
        self.set_gap_extn_algorithm(eDynProgScoreOnly)?;
        self.set_gap_traceback_algorithm(eDynProgTbck)
    }

    fn set_mb_scoring_options_defaults_impl(&self) -> Result<(), CException> {
        CBlastNucleotideOptionsHandle::set_scoring_options_defaults_impl(self)
    }

    /// Not possible for this class
    pub fn set_traditional_blastn_defaults(&self) -> Result<(), CException> {
        NCBI_THROW!(CBlastException, eNotSupported, "Blastn uses a seed extension method incompatible with discontiguous nuclotide blast");
    }
}
