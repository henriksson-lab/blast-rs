//! The structures of gapinfo.h that own their memory in the port, as NCBI's side has them.
use blast_rs::algo::blast::core::gapinfo::{EGapAlignOpType, GapPrelimEditScript};

#[repr(C)]
pub struct Block { pub edit_ops: *mut GapPrelimEditScript, pub num_ops_allocated: i32, pub num_ops: i32, pub last_op: EGapAlignOpType }
#[repr(C)]
pub struct State { pub length: i32, pub used: i32, pub state_array: *mut u8, pub next: *mut State }

pub type New = unsafe extern "C-unwind" fn() -> *mut Block;
pub type Add = unsafe extern "C-unwind" fn(*mut Block, EGapAlignOpType, i32);
pub type Free = unsafe extern "C-unwind" fn(*mut Block) -> *mut Block;

pub fn ops(b: &[GapPrelimEditScript]) -> Vec<(u32, i32)> { b.iter().map(|e| (e.op_type, e.num)).collect() }
pub unsafe fn block(b: *mut Block) -> Vec<(u32, i32)> { unsafe { ops(std::slice::from_raw_parts((*b).edit_ops, (*b).num_ops as usize)) } }

/// The edit block of jumper.h.
#[repr(C)]
pub struct JumperBlock { pub edit_ops: *mut i16, pub num_ops: i32, pub num_allocated: i32 }
pub type NewJumper = unsafe extern "C-unwind" fn(i32) -> *mut JumperBlock;
pub type FreeJumper = unsafe extern "C-unwind" fn(*mut JumperBlock) -> *mut JumperBlock;

/// The operations and their numbers in an edit script of either side: the original's arrays have no length in front, as the port's have.
#[allow(dead_code)]
pub fn script_arrays(s: &mut blast_rs::algo::blast::core::gapinfo::GapEditScript) -> (&mut [u32], &mut [i32]) {
    #[repr(C)]
    struct View { op_type: *mut u32, num: *mut i32, size: i32 }
    // Safety: the structure is the same in memory for both, and its arrays have at least `size` elements
    unsafe {
        let v = &*(&raw mut *s).cast::<View>();
        (std::slice::from_raw_parts_mut(v.op_type, v.size as usize), std::slice::from_raw_parts_mut(v.num, v.size as usize))
    }
}
