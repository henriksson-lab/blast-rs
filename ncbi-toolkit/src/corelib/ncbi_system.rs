//! corelib/ncbi_system: information about the computer. Only what is used: the memory.

pub struct CSystemInfo;

impl CSystemInfo {
    /// Return the amount of physical memory available in the system; 0 on error.
    pub fn get_total_physical_memory_size() -> u64 {
        super::platform::total_physical_memory()
    }
}

pub struct CSignal;

impl CSignal {
    /// `Raise(eSignal_SEGV)`
    pub fn raise_segv() {
        super::platform::raise_segv()
    }
}
