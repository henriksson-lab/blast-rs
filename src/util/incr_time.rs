//! util/incr_time: a time that is longer at each step, for waiting between attempts.
//!
//! Left out: the parameters from a section of the registry; they come from the tree of parameters.
use crate::corelib::ncbi_config::CConfig;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;

pub struct SParam {
    pub m_ParamName: &'static str,
    pub m_ParamName2: Option<&'static str>,
    pub m_DefaultValue: f64,
}

pub struct SAllParams {
    pub m_Initial: SParam,
    pub m_Maximal: SParam,
    pub m_Multiplier: SParam,
    pub m_Increment: SParam,
}

pub struct CIncreasingTime {
    m_InitTime: f64,
    m_MaxTime: f64,
    m_Multiplier: f64,
    m_Increment: f64,
}

impl CIncreasingTime {
    pub fn new(params: &SAllParams) -> Self {
        let mut t = CIncreasingTime {
            m_InitTime: params.m_Initial.m_DefaultValue,
            m_MaxTime: params.m_Maximal.m_DefaultValue,
            m_Multiplier: params.m_Multiplier.m_DefaultValue,
            m_Increment: params.m_Increment.m_DefaultValue,
        };
        t.x_verify_params();
        t
    }

    fn x_verify_params(&mut self) {
        if self.m_InitTime < 0.0 {
            self.m_InitTime = 0.0;
        }
        if self.m_MaxTime < 0.0 {
            self.m_MaxTime = 0.0;
        }
        if self.m_Multiplier < 1.0 {
            self.m_Multiplier = 1.0;
        }
    }

    pub fn init(&mut self, conf: CConfig, params: &SAllParams) -> Result<(), CException> {
        self.m_InitTime = Self::x_get_double_param(conf, &params.m_Initial)?;
        self.m_MaxTime = Self::x_get_double_param(conf, &params.m_Maximal)?;
        self.m_Multiplier = Self::x_get_double_param(conf, &params.m_Multiplier)?;
        self.m_Increment = Self::x_get_double_param(conf, &params.m_Increment)?;
        self.x_verify_params();
        Ok(())
    }

    fn x_get_double_param(conf: CConfig, param: &SParam) -> Result<f64, CException> {
        let mut value = conf.get_string(param.m_ParamName, b"");
        if value.is_empty()
            && let Some(name2) = param.m_ParamName2
        {
            value = conf.get_string(name2, b"");
        }
        if value.is_empty() {
            return Ok(param.m_DefaultValue);
        }
        NStr::string_to_double(&value, NStr::fDecimalPosixOrLocal)
    }

    /// Return time interval that must be used on `step'
    pub fn get_time(&self, step: i32) -> f64 {
        let mut time = self.m_InitTime;
        if step > 0 {
            if (self.m_Multiplier - 1.0).abs() <= 1e-6 {
                time += step as f64 * self.m_Increment;
            } else {
                let p = self.m_Multiplier.powf(step as f64);
                time = time * p + self.m_Increment * (p - 1.0) / (self.m_Multiplier - 1.0);
            }
        }
        time.min(self.m_MaxTime).max(0.0)
    }
}
