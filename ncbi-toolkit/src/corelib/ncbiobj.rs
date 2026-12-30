//! corelib/ncbiobj: what is left of `CRef` where the original has a null pointer.
use super::ncbiexpt::CException;

pub struct CCoreException;
impl CCoreException {
    pub const eCore: i32 = 0;
    pub const eNullPtr: i32 = 1;
    pub const eInvalidArg: i32 = 4;
}

/// `*ref` of a `CRef`, here an `Option`: throws if it is empty.
pub fn deref<T>(r: Option<T>) -> Result<T, CException> {
    match r {
        Some(x) => Ok(x),
        None => Err(CException::new(file!(), line!(), "CCoreException", CCoreException::eNullPtr, b"Attempt to access NULL pointer.".to_vec()).code_string("eNullPtr")),
    }
}
