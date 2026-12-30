//! algo/winmask/seq_masker_score: base class for the functions that give a window its score
use super::seq_masker_window::CSeqMaskerWindow;
use ncbi_toolkit::corelib::ncbiexpt::CException;

/// The window is a parameter of the methods instead of a member (`window` in the original), as it changes between them.
pub trait CSeqMaskerScore {
    /// `operator()`: the score of the current window
    fn score(&mut self, window: &CSeqMaskerWindow) -> Result<u32, CException>;

    /// Window advancement notification: the window is about to be moved by `step`
    fn pre_advance(&mut self, step: u32, window: &CSeqMaskerWindow) -> Result<(), CException>;

    /// Window advancement notification: the window has been moved by `step`
    fn post_advance(&mut self, step: u32, window: &CSeqMaskerWindow) -> Result<(), CException>;

    /// `SetWindow()`, which only sets the member and calls `Init()`: the object is going to be used for this window
    fn init(&mut self, window: &CSeqMaskerWindow) -> Result<(), CException>;
}
