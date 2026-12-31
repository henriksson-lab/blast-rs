//! connect/ncbi_types: timeouts and other basic types of the connection library.

/// Timeout structure
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct STimeout {
    /// seconds
    pub sec: u32,
    /// microseconds (modulo 1,000,000)
    pub usec: u32,
}

impl STimeout {
    /// `[seconds.microseconds]`, for messages
    pub(super) fn text(&self) -> String {
        format!("[{}.{:06}]", (self.usec / 1000000).wrapping_add(self.sec), self.usec % 1000000)
    }

    pub fn is_zero(&self) -> bool {
        self.sec | self.usec == 0
    }
}

/// A timeout as it is given to a connection: in the original a pointer, with two special values. Where the default makes no sense it is an
/// `Option<STimeout>`, and none is infinite.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum TTimeout {
    /// `kDefaultTimeout`
    #[default]
    Default,
    /// `kInfiniteTimeout`
    Infinite,
    Finite(STimeout),
}
pub const kDefaultTimeout: TTimeout = TTimeout::Default;
pub const kInfiniteTimeout: TTimeout = TTimeout::Infinite;

impl TTimeout {
    pub fn or(self, default: Option<STimeout>) -> Option<STimeout> {
        match self {
            TTimeout::Default => default,
            TTimeout::Infinite => None,
            TTimeout::Finite(timeout) => Some(timeout),
        }
    }
}

impl From<Option<STimeout>> for TTimeout {
    fn from(timeout: Option<STimeout>) -> Self {
        timeout.map_or(TTimeout::Infinite, TTimeout::Finite)
    }
}

impl From<STimeout> for TTimeout {
    fn from(timeout: STimeout) -> Self {
        TTimeout::Finite(timeout)
    }
}

/// Whether there is a timeout, which is 0
pub(super) fn is_zero(timeout: Option<STimeout>) -> bool {
    timeout.is_some_and(|t| t.is_zero())
}

pub type TNCBI_Size = u32;
pub type TNCBI_Time = u32;
pub const NCBI_TIME_INFINITE: TNCBI_Time = TNCBI_Time::MAX;
pub type TNCBI_BigCount = u64;
