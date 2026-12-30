//! algo/blast/blastinput/magicblast_args: command line arguments of Magic-BLAST.
use super::blast_args::*;
use super::blast_input_aux::*;
use super::cmdline_flags::*;
use ncbi_toolkit::STR;
use crate::algo::blast::api::blast_options::{CBlastOptions, EAPILocality};
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsHandle, options_base};
use crate::algo::blast::api::blast_types::eMapper;
use crate::algo::blast::api::magicblast_options::CMagicBlastOptionsHandle;
use crate::algo::blast::core::blast_options::BLAST_WORDSIZE_MAPPER;
use ncbi_toolkit::corelib::ncbiargs::{CArgAllow_Doubles, CArgDescriptions, CArgs, EDependency::*, EType::*};
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;

/// StdCmdLineArgs with output stream for unaligned reads
struct CMapperStdCmdLineArgs {
    base: TArgs<CStdCmdLineArgs>,
}

impl IBlastCmdLineArgs for CMapperStdCmdLineArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        self.base.borrow().set_argument_descriptions(arg_desc)?;

        arg_desc.set_current_group("General search options");
        arg_desc.add_optional_key(kArgUnalignedOutput, "output_file", "Report unaligned reads to this file", eOutputFile)?;
        arg_desc.set_dependency(kArgUnalignedOutput, eExcludes, kArgNoUnaligned);
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        self.base.borrow_mut().extract_algorithm_options(args, opt)
    }
}

/// Special generic search arguments for blastmapper
struct CMapperGenericSearchArgs {
    base: CGenericSearchArgs,
}

impl IBlastCmdLineArgs for CMapperGenericSearchArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        arg_desc.add_default_key(kArgWordSize, "int_value", "Minimum number of consecutive bases matching exactly", eInteger, BLAST_WORDSIZE_MAPPER.to_string())?;
        arg_desc.set_constraint(kArgWordSize, CArgAllowValuesGreaterThanOrEqual::new(12))?;

        // gap open penalty
        arg_desc.add_default_key(kArgGapOpen, "open_penalty", "Cost to open a gap", eInteger, "0")?;

        // gap extend penalty
        arg_desc.add_default_key(kArgGapExtend, "extend_penalty", "Cost to extend a gap", eInteger, "4")?;

        // FIXME: not sure if this one is needed
        arg_desc.set_current_group("Restrict search or results");
        arg_desc.add_default_key(kArgPercentIdentity, "float_value", "Percent identity cutoff for alignments", eDouble, "0.0")?;
        arg_desc.set_constraint(kArgPercentIdentity, CArgAllow_Doubles::new(0.0, 100.0))?;

        // strand-specific flags (mutually exclusive)
        arg_desc.add_flag(kArgFwdRev, "Strand specific reads forward/reverse", true)?;
        arg_desc.add_flag(kArgRevFwd, "Strand specific reads reverse/forward", true)?;

        arg_desc.set_dependency(kArgFwdRev, eExcludes, kArgRevFwd);
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        self.base.extract_algorithm_options(args, opt)
    }
}

/// Nucleotide args with no reward score
struct CMapperNuclArgs {
    base: CNuclArgs,
}

impl IBlastCmdLineArgs for CMapperNuclArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        // blastn mismatch penalty
        arg_desc.add_default_key(kArgMismatch, "penalty", "Penalty for a nucleotide mismatch", eInteger, "-4")?;
        arg_desc.set_constraint(kArgMismatch, CArgAllowValuesLessThanOrEqual::new(0))?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        self.base.extract_algorithm_options(args, opt)
    }
}

/// Longest intron size with non-zero defalut value
struct CMapperLargestIntronSizeArgs {
    base: CLargestIntronSizeArgs,
}

impl IBlastCmdLineArgs for CMapperLargestIntronSizeArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        // largest intron length
        arg_desc.add_default_key(kArgMaxIntronLength, "length", "Maximum allowed intron length", eInteger, "500000")?;
        arg_desc.set_constraint(kArgMaxIntronLength, CArgAllowValuesGreaterThanOrEqual::new(0))?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        self.base.extract_algorithm_options(args, opt)
    }
}

/// RemoteArgs with no option for remote
struct CMapperRemoteArgs {
    base: TArgs<CRemoteArgs>,
}

impl IBlastCmdLineArgs for CMapperRemoteArgs {
    fn set_argument_descriptions(&self, _arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        self.base.borrow_mut().extract_algorithm_options(args, opt)
    }
}

/// Program description without BLAST+ version
struct CMapperProgramDescriptionArgs {
    /// Application's name
    m_ProgName: &'static str,
    /// Application's description
    m_ProgDesc: &'static str,
}

impl IBlastCmdLineArgs for CMapperProgramDescriptionArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_usage_context(self.m_ProgName, self.m_ProgDesc, 78);
        Ok(())
    }
}

/// MT args that allow multiple threads with a FASTA subject
struct CMapperMTArgs {
    base: TArgs<CMTArgs>,
}

impl IBlastCmdLineArgs for CMapperMTArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        self.base.borrow().set_argument_descriptions(arg_desc)
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, _opt: &CBlastOptions) -> Result<(), CException> {
        let kMaxValue = get_cpu_count() as i32;
        let mut base = self.base.borrow_mut();

        if args.is_set(kArgNumThreads) {
            // use the minimum of the two: user requested number of threads and number of available CPUs for number of
            // threads
            let num_threads = args.get(kArgNumThreads)?.as_integer()?;
            if num_threads > kMaxValue {
                base.m_NumThreads = kMaxValue as usize;
                err_post(eDiag_Warning, &STR!("Number of threads was reduced to ", base.m_NumThreads.to_string(), " to match the number of available CPUs"));
            } else {
                base.m_NumThreads = num_threads as usize;
            }
        }
        Ok(())
    }
}

/// Handles command line arguments for magicblast binary
pub struct CMagicBlastAppArgs {
    base: CBlastAppArgs,
    /// `dynamic_cast<CMapperQueryOptionsArgs*>(GetQueryOptionsArgs())`
    m_MapperQueryOptsArgs: TArgs<CMapperQueryOptionsArgs>,
    /// `dynamic_cast<CMapperFormattingArgs*>(GetFormattingArgs())`
    m_MapperFormattingArgs: TArgs<CMapperFormattingArgs>,
}

fn s_new<T>(arg: T) -> TArgs<T> {
    Rc::new(RefCell::new(arg))
}

impl CMagicBlastAppArgs {
    pub fn new() -> Self {
        let mut base = CBlastAppArgs::new();
        // remove search strategy args added in parent class constructor
        base.m_Args.clear();

        base.push(CMapperProgramDescriptionArgs { m_ProgName: "magicblast", m_ProgDesc: "Short read mapper" });

        let mut db_args = CBlastDatabaseArgs::new(false, false, false, true, false);
        db_args.set_database_masking_support(true);
        base.m_BlastDbArgs = Some(base.push(db_args));

        let mut std_args = CStdCmdLineArgs::default();
        std_args.set_gzip_enabled(true);
        let std_args = s_new(std_args);
        base.push(CMapperStdCmdLineArgs { base: std_args.clone() });
        base.m_StdCmdLineArgs = Some(std_args);

        base.push(CMapperGenericSearchArgs { base: CGenericSearchArgs::new(false, false, false, false, false, false) });

        base.push(CMapperNuclArgs { base: CNuclArgs });

        let query_opts = base.push(CMapperQueryOptionsArgs::default());
        base.m_QueryOptsArgs = Some(query_opts.borrow().base.clone());

        let fmt_args = base.push(CMapperFormattingArgs::default());
        base.m_FormattingArgs = Some(fmt_args.borrow().base.clone());

        let mt_args = s_new(CMTArgs::default());
        base.push(CMapperMTArgs { base: mt_args.clone() });
        base.m_MTArgs = Some(mt_args);

        let remote_args = s_new(CRemoteArgs::default());
        base.push(CMapperRemoteArgs { base: remote_args.clone() });
        base.m_RemoteArgs = Some(remote_args);

        base.push(CDebugArgs);

        base.push(CMapperLargestIntronSizeArgs { base: CLargestIntronSizeArgs });

        base.push(CMappingArgs);

        CMagicBlastAppArgs { base, m_MapperQueryOptsArgs: query_opts, m_MapperFormattingArgs: fmt_args }
    }

    pub fn get_mapper_query_options_args(&self) -> TArgs<CMapperQueryOptionsArgs> {
        self.m_MapperQueryOptsArgs.clone()
    }

    pub fn get_mapper_formatting_args(&self) -> TArgs<CMapperFormattingArgs> {
        self.m_MapperFormattingArgs.clone()
    }

    /// Is there a separate output stream for unaligned reads
    pub fn has_unaligned_output_stream(&self) -> bool {
        self.get_unaligned_output_stream().is_some()
    }

    /// Get the output stream for unaligned reads
    pub fn get_unaligned_output_stream(&self) -> Option<CNcbiOstream> {
        self.base.m_StdCmdLineArgs.as_ref().expect("standard options").borrow().get_unaligned_output_stream()
    }
}

impl Default for CMagicBlastAppArgs {
    fn default() -> Self {
        Self::new()
    }
}

impl IBlastAppArgs for CMagicBlastAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.base
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.base
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, _args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        Ok(options_base(Arc::new(CMagicBlastOptionsHandle::new(locality)?)))
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(eMapper, false, self.base.is_remote(), true, b"", false)
    }
}
