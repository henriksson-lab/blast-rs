//! include/corelib/ncbi_bswap.hpp: big-endian numbers in files.

pub struct CByteSwap;

impl CByteSwap {
    pub unsafe fn get_int2(ptr: *const u8) -> i16 {
        i16::from_be_bytes(*(ptr as *const [u8; 2]))
    }

    pub unsafe fn put_int2(ptr: *mut u8, value: i16) {
        *(ptr as *mut [u8; 2]) = value.to_be_bytes();
    }

    pub unsafe fn get_int4(ptr: *const u8) -> i32 {
        i32::from_be_bytes(*(ptr as *const [u8; 4]))
    }

    pub unsafe fn put_int4(ptr: *mut u8, value: i32) {
        *(ptr as *mut [u8; 4]) = value.to_be_bytes();
    }

    pub unsafe fn get_int8(ptr: *const u8) -> i64 {
        i64::from_be_bytes(*(ptr as *const [u8; 8]))
    }

    pub unsafe fn put_int8(ptr: *mut u8, value: i64) {
        *(ptr as *mut [u8; 8]) = value.to_be_bytes();
    }
}
