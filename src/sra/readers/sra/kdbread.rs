//! sra/readers/sra/kdbread: the metadata of tables.
//!
//! Left out: `CKNameList`, which BLAST doesn't use.
use super::sdk::*;
use super::sraread::CSraException;
use super::vdbread::{CVDBTable, EMissing, eMissing_Throw};
use crate::corelib::ncbiexpt::CException;
use crate::{SRA_EXCEPTION2, SRA_THROW2, SRA_THROW3};
use std::ffi::CStr;

type R<T> = Result<T, CException>;

/// `CKMetadata`, with `CKTable`, from which it is taken
pub struct CKMetadata(CSraRef<KMetadata>);

impl CKMetadata {
    pub fn new(table: &CVDBTable) -> R<Self> {
        let ktable = CSraRef::init(|p| unsafe { VTableOpenKTableRead(table.get_pointer(), p) }).map_err(|rc| SRA_EXCEPTION2!(eInitFailed, "Cannot open KTable", rc))?;
        let meta = CSraRef::init(|p| unsafe { KTableOpenMetadataRead(ktable.get_pointer(), p) }).map_err(|rc| SRA_EXCEPTION2!(eInitFailed, "Cannot open KMetadata", rc))?;
        Ok(CKMetadata(meta))
    }
}

/// `CKMDataNode`
pub struct CKMDataNode(CSraRef<KMDataNode>);

impl CKMDataNode {
    /// None if it is missing, and that is allowed
    pub fn new(meta: &CKMetadata, node_name: &CStr, missing: EMissing) -> R<Option<Self>> {
        let node = CSraRef::init(|p| unsafe { KMetadataOpenNodeRead(meta.0.get_pointer(), p, c"%s".as_ptr(), node_name.as_ptr()) });
        Self::x_init(node, node_name, missing, "Cannot open KMDataNode")
    }

    pub fn child(parent: &CKMDataNode, node_name: &CStr, missing: EMissing) -> R<Option<Self>> {
        let node = CSraRef::init(|p| unsafe { KMDataNodeOpenNodeRead(parent.0.get_pointer(), p, c"%s".as_ptr(), node_name.as_ptr()) });
        Self::x_init(node, node_name, missing, "Cannot open child KMDataNode")
    }

    fn x_init(node: Result<CSraRef<KMDataNode>, rc_t>, node_name: &CStr, missing: EMissing, msg: &str) -> R<Option<Self>> {
        match node {
            Ok(node) => Ok(Some(CKMDataNode(node))),
            Err(rc) if GetRCObject(rc) == rcPath && GetRCState(rc) == rcNotFound => {
                if missing == eMissing_Throw {
                    SRA_THROW3!(eNotFound, msg, rc, node_name.to_bytes());
                }
                Ok(None)
            }
            Err(rc) => SRA_THROW3!(eInitFailed, msg, rc, node_name.to_bytes()),
        }
    }

    pub fn get_uint4(&self) -> R<u32> {
        let mut value = 0;
        match unsafe { KMDataNodeReadAsU32(self.0.get_pointer(), &mut value) } {
            0 => Ok(value),
            rc => SRA_THROW2!(eInitFailed, "Cannot read metadata node value", rc),
        }
    }

    pub fn get_uint8(&self) -> R<u64> {
        let mut value = 0;
        match unsafe { KMDataNodeReadAsU64(self.0.get_pointer(), &mut value) } {
            0 => Ok(value),
            rc => SRA_THROW2!(eInitFailed, "Cannot read metadata node value", rc),
        }
    }

    /// How many bytes were read, and how many remain
    pub fn try_to_get_data(&self, buffer: &mut [u8], offset: usize) -> R<(usize, usize)> {
        let mut ret = (0, 0);
        match unsafe { KMDataNodeRead(self.0.get_pointer(), offset, buffer.as_mut_ptr().cast(), buffer.len(), &mut ret.0, &mut ret.1) } {
            0 => Ok(ret),
            rc => SRA_THROW2!(eInitFailed, "Cannot read metadata node data", rc),
        }
    }

    pub fn get_data(&self, buffer: &mut [u8], offset: usize) -> R<()> {
        if self.try_to_get_data(buffer, offset)?.0 != buffer.len() {
            SRA_THROW2!(eDataError, "Cannot read all requested data from metadata node", RC_DATA_SIZE_TOO_BIG);
        }
        Ok(())
    }

    pub fn get_size(&self) -> R<usize> {
        Ok(self.try_to_get_data(&mut [], 0)?.1)
    }
}
