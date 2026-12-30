//! corelib/ncbi_system: information about the computer. Only what is used: the memory.

pub struct CSystemInfo;

impl CSystemInfo {
    /// Return the amount of physical memory available in the system; 0 on error.
    pub fn get_total_physical_memory_size() -> u64 {
        let (pages, size) = unsafe { (libc::sysconf(libc::_SC_PHYS_PAGES), libc::sysconf(libc::_SC_PAGESIZE)) };
        if pages <= 0 || size <= 0 { 0 } else { pages as u64 * size as u64 }
    }
}
