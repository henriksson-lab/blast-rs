//! connect/ncbi_buffer: Memory-resident FIFO storage area (to be used e.g. in I/O buffering)
use core::ffi::{c_char, c_void};
use core::ptr::null_mut;

/// default minimal chunk size, bytes
pub const BUF_DEF_CHUNK_SIZE: usize = 1024;

const fn BUF_ALIGN(s: usize) -> usize {
    (s + (size_of::<f64>() - 1)) & !(size_of::<f64>() - 1)
}

/// Buffer chunk
#[repr(C)]
pub struct SBufChunk {
    next: *mut SBufChunk,
    /// base pointer of the chunk data if to be free()'d
    base: *mut c_void,
    /// data stored in this chunk
    data: *mut c_char,
    /// # of bytes already discarded(read) from the chunk
    skip: usize,
    /// of data (including the discarded "skip" bytes)
    size: usize,
    /// total allocated size of "data" (0 if none/RO)
    extent: usize,
}

/// Buffer
#[repr(C)]
pub struct SNcbiBuf {
    /// the singly-linked list of chunks
    list: *mut SBufChunk,
    /// shortcut to the last chunk in the list
    last: *mut SBufChunk,
    /// chunk size unit
    unit: usize,
    /// total buffer size; must be consistent at all times
    size: usize,
}

/// Handle of a buffer
pub type BUF = *mut SNcbiBuf;

/// Set minimal chunk size for the buffer.
pub unsafe fn buf_set_chunk_size(buf: *mut BUF, chunk_size: usize) -> usize {
    /* create the buffer internals, if not done yet */
    if (*buf).is_null() {
        *buf = libc::malloc(size_of::<SNcbiBuf>()).cast();
        if (*buf).is_null() {
            return 0;
        }
        (**buf).last = null_mut();
        (**buf).list = null_mut();
        (**buf).size = 0;
    }

    /* and set the minimal memory chunk unit size */
    (**buf).unit = if chunk_size != 0 { BUF_ALIGN(chunk_size) } else { BUF_DEF_CHUNK_SIZE };
    (**buf).unit
}

/// Return the number of bytes stored in the buffer.
pub unsafe fn buf_size(buf: BUF) -> usize {
    if !buf.is_null() { (*buf).size } else { 0 }
}

/// Create a new buffer chunk.
/// Allocate at least "unit_size" bytes, but no less than "data_size" bytes.
/// Special case: "data_size" == 0 results in no data storage allocation.
unsafe fn s_buf_alloc_chunk(data_size: usize, unit_size: usize) -> *mut SBufChunk {
    let (chunk_size, alloc_size);
    if data_size == 0 {
        chunk_size = size_of::<SBufChunk>();
        alloc_size = 0;
    } else {
        chunk_size = BUF_ALIGN(size_of::<SBufChunk>());
        alloc_size = ((data_size + unit_size - 1) / unit_size) * unit_size;
    }
    let chunk: *mut SBufChunk = libc::malloc(chunk_size + alloc_size).cast();
    if chunk.is_null() {
        return null_mut(); /* failure */
    }

    (*chunk).next = null_mut();
    (*chunk).base = null_mut();
    (*chunk).data = if alloc_size != 0 { chunk.cast::<c_char>().add(chunk_size) } else { null_mut() };
    (*chunk).skip = 0;
    (*chunk).size = 0;
    (*chunk).extent = alloc_size;
    chunk /* success */
}

/// Append a block of data (of size "size") to the end of the buffer, without copying it.
pub unsafe fn buf_append_ex(buf: *mut BUF, base: *mut c_void, alloc_size: usize, data: *mut c_void, size: usize) -> bool {
    if size == 0 {
        if !base.is_null() {
            libc::free(base);
        }
        return true; /* success */
    }
    if data.is_null() {
        return false; /* failure */
    }

    /* init the buffer internals, if not init'd yet */
    if (*buf).is_null() && buf_set_chunk_size(buf, 0) == 0 {
        return false; /* failure */
    }

    let chunk = s_buf_alloc_chunk(0, 0);
    if chunk.is_null() {
        return false; /* failure */
    }

    (*chunk).next = null_mut();
    (*chunk).base = base;
    (*chunk).data = data.cast();
    (*chunk).size = size;
    (*chunk).extent = alloc_size;

    if !(**buf).last.is_null() {
        (*(**buf).last).next = chunk;
    } else {
        (**buf).list = chunk;
    }
    (**buf).last = chunk;
    (**buf).size += size;
    true /* success */
}

/// `BUF_AppendEx(buf, 0, 0, data, size)`
pub unsafe fn buf_append(buf: *mut BUF, data: *const c_void, size: usize) -> bool {
    buf_append_ex(buf, null_mut(), 0, data.cast_mut(), size)
}

/// Prepend a block of data (of size "size") to the beginning of the buffer, without copying it.
pub unsafe fn buf_prepend_ex(buf: *mut BUF, base: *mut c_void, alloc_size: usize, data: *mut c_void, size: usize) -> bool {
    if size == 0 {
        if !base.is_null() {
            libc::free(base);
        }
        return true; /* success */
    }
    if data.is_null() {
        return false; /* failure */
    }

    /* init the buffer internals, if not init'd yet */
    if (*buf).is_null() && buf_set_chunk_size(buf, 0) == 0 {
        return false; /* failure */
    }

    let chunk = s_buf_alloc_chunk(0, 0);
    if chunk.is_null() {
        return false; /* failure */
    }

    (*chunk).next = (**buf).list;
    (*chunk).base = base;
    (*chunk).data = data.cast();
    (*chunk).size = size;
    (*chunk).extent = alloc_size;

    if (**buf).last.is_null() {
        debug_assert!((*chunk).next.is_null());
        (**buf).last = chunk;
    }
    (**buf).list = chunk;
    (**buf).size += size;
    true /* success */
}

/// `BUF_PrependEx(buf, 0, 0, data, size)`
pub unsafe fn buf_prepend(buf: *mut BUF, data: *const c_void, size: usize) -> bool {
    buf_prepend_ex(buf, null_mut(), 0, data.cast_mut(), size)
}

/// Add new data to the end of the buffer (to be read last).
pub unsafe fn buf_write(buf: *mut BUF, src: *const c_void, mut size: usize) -> bool {
    if size == 0 {
        return true; /* success */
    }
    if src.is_null() {
        return false; /* failure */
    }

    /* init the buffer internals, if not init'd yet */
    if (*buf).is_null() && buf_set_chunk_size(buf, 0) == 0 {
        return false; /* failure */
    }

    /* find the last allocated chunk */
    let tail = (**buf).last;

    /* schedule to write to an unfilled space of the last allocated chunk */
    let mut pending;
    if !tail.is_null() && (*tail).extent > (*tail).size {
        pending = (*tail).extent - (*tail).size;
        if pending > size {
            pending = size;
        }
        size -= pending;
    } else {
        pending = 0;
    }

    /* if necessary, allocate a new chunk and write remaining data into it */
    if size != 0 {
        let next = s_buf_alloc_chunk(size, (**buf).unit);
        if next.is_null() {
            return false;
        }
        core::ptr::copy_nonoverlapping(src.cast::<c_char>().add(pending), (*next).data, size);
        (*next).size = size;
        (*next).next = null_mut();

        /* append the new chunk to the list */
        if !tail.is_null() {
            (*tail).next = next;
        } else {
            (**buf).list = next;
        }
        (**buf).last = next;
    }

    /* finish up with the pending portion of the data (from the beginning) */
    if pending != 0 {
        let dst = (*tail).data.add((*tail).size);
        if dst.cast_const().cast() != src {
            core::ptr::copy(src.cast::<c_char>(), dst, pending);
        }
        (*tail).size += pending;
    }
    (**buf).size += pending + size;
    true /* success */
}

/// Write the data to the very beginning of the buffer (to be read first).
pub unsafe fn buf_pushback(buf: *mut BUF, src: *const c_void, mut size: usize) -> bool {
    if size == 0 {
        return true; /* success */
    }
    if src.is_null() {
        return false; /* failure */
    }

    /* init the buffer internals, if not init'd yet */
    if (*buf).is_null() && buf_set_chunk_size(buf, 0) == 0 {
        return false; /* failure */
    }

    let mut head = (**buf).list;

    /* allocate and link a new chunk at the beginning of the chunk list */
    if head.is_null() || (*head).extent == 0 || size > (*head).skip {
        let skip = if !head.is_null() && (*head).extent != 0 { (*head).skip } else { 0 };
        let next = head;
        size -= skip;
        head = s_buf_alloc_chunk(size, (**buf).unit);
        if head.is_null() {
            return false; /* failure */
        }
        if skip != 0 {
            /* fill up the skip area */
            core::ptr::copy_nonoverlapping(src.cast::<c_char>().add(size), (*next).data, skip);
            (**buf).size += skip;
            (*next).skip = 0;
        }
        (*head).size = (*head).extent;
        (*head).skip = (*head).extent;
        (*head).next = next;
        if next.is_null() {
            (**buf).last = head;
        }
        (**buf).list = head;
    }

    /* write remaining data */
    (*head).skip -= size;
    let dst = (*head).data.add((*head).skip);
    if dst.cast_const().cast() != src {
        core::ptr::copy(src.cast::<c_char>(), dst, size);
    }
    (**buf).size += size;
    true /* success */
}

pub type FBUF_PeekCB = unsafe fn(cbdata: *mut c_void, buf: *const c_void, size: usize) -> usize;

/// Call "callback" (up to "size" bytes) with data from the buffer at position "pos".
pub unsafe fn buf_peek_at_cb(buf: BUF, mut pos: usize, callback: Option<FBUF_PeekCB>, cbdata: *mut c_void, size: usize) -> usize {
    if size == 0 || buf.is_null() || (*buf).size <= pos {
        return 0; /* nothing */
    }

    /* special treatment for NULL callback */
    let Some(callback) = callback else {
        let todo = (*buf).size - pos;
        return if todo < size { todo } else { size };
    };

    /* skip "pos" bytes, by fast tracking for last chunk first if possible */
    let mut chunk = (*buf).last;
    let mut todo = (*chunk).size - (*chunk).skip;
    if pos + todo < (*buf).size {
        chunk = (*buf).list;
        while !chunk.is_null() {
            todo = (*chunk).size - (*chunk).skip;
            if todo > pos {
                break;
            }
            pos -= todo;
            chunk = (*chunk).next;
        }
    } else {
        pos -= (*buf).size - todo;
    }

    /* process the data being "peeked into" */
    todo = size;
    while todo != 0 && !chunk.is_null() {
        let mut skip = (*chunk).skip + pos;
        let mut peek = (*chunk).size - skip;
        if peek > todo {
            peek = todo;
        }
        skip = callback(cbdata, (*chunk).data.add(skip).cast(), peek);
        debug_assert!(skip <= peek);
        todo -= skip;
        if skip < peek {
            break;
        }
        chunk = (*chunk).next;
        pos = 0;
    }

    size - todo
}

unsafe fn x_buf_memcpy_cb(cbdata: *mut c_void, data: *const c_void, size: usize) -> usize {
    let dst: *mut *mut c_char = cbdata.cast();
    core::ptr::copy_nonoverlapping(data.cast(), *dst, size);
    *dst = (*dst).add(size);
    size
}

/// Copy up to "size" bytes stored in the buffer at position "pos" to "dst".
pub unsafe fn buf_peek_at(buf: BUF, pos: usize, mut dst: *mut c_void, size: usize) -> usize {
    let callback: Option<FBUF_PeekCB> = if !dst.is_null() { Some(x_buf_memcpy_cb) } else { None };
    buf_peek_at_cb(buf, pos, callback, (&raw mut dst).cast(), size)
}

/// Equivalent to "BUF_PeekAt(buf, 0, data, size)".
pub unsafe fn buf_peek(buf: BUF, dst: *mut c_void, size: usize) -> usize {
    buf_peek_at(buf, 0, dst, size)
}

/// Copy up to "size" bytes stored in the buffer to "dst" (if non-NULL). Copied (or discarded) data are removed from the buffer.
pub unsafe fn buf_read(buf: BUF, dst: *mut c_void, mut size: usize) -> usize {
    let mut todo = size;

    /* first, peek to the caller's data buffer, if non-NULL */
    if !dst.is_null() {
        size = buf_peek(buf, dst, todo);
    } else if buf.is_null() || (*buf).size == 0 {
        return 0; /* nothing */
    }
    if size == 0 {
        return 0; /* nothing */
    }

    /* then safely remove the peeked data (making it "read") from the buffer */
    todo = size;

    loop {
        let head = (*buf).list;
        let avail = (*head).size - (*head).skip;
        if todo < avail {
            /* discard some of the chunk data */
            (*head).skip += todo;
            (*buf).size -= todo;
            todo = 0;
            break;
        }
        /* discard the entire chunk */
        (*buf).list = (*head).next;
        if (*buf).list.is_null() {
            (*buf).last = null_mut();
        }
        if !(*head).base.is_null() {
            libc::free((*head).base);
        }
        libc::free(head.cast());
        (*buf).size -= avail;
        todo -= avail;
        if !(todo != 0 && !(*buf).list.is_null()) {
            break;
        }
    }

    size - todo
}

/// Make the buffer empty.
pub unsafe fn buf_erase(buf: BUF) {
    if !buf.is_null() {
        while !(*buf).list.is_null() {
            let head = (*buf).list;
            (*buf).list = (*head).next;
            if !(*head).base.is_null() {
                libc::free((*head).base);
            }
            libc::free(head.cast());
        }
        (*buf).last = null_mut();
        (*buf).size = 0;
    }
}

/// Move the entire contents of "src" to the end of "dst".
pub unsafe fn buf_splice(dst: *mut BUF, src: BUF) -> bool {
    if src.is_null() || (*src).size == 0 {
        return true; /* success */
    }
    /* init the buffer internals, if not init'd yet */
    if (*dst).is_null() && buf_set_chunk_size(dst, 0) == 0 {
        return false; /* failure */
    }
    if !(**dst).last.is_null() {
        (*(**dst).last).next = (*src).list;
    } else {
        (**dst).list = (*src).list;
    }
    (**dst).last = (*src).last;
    (**dst).size += (*src).size;
    (*src).last = null_mut();
    (*src).list = null_mut();
    (*src).size = 0;
    true /* success */
}

/// Destroy all internal data; do nothing if "buf" is NULL.
pub unsafe fn buf_destroy(buf: BUF) {
    if !buf.is_null() {
        buf_erase(buf);
        libc::free(buf.cast());
    }
}

/// All data of the buffer as an allocated C string, or NULL if there are none
pub(super) unsafe fn x_buf_to_string(buf: BUF) -> *mut c_char {
    let len = buf_size(buf);
    if len == 0 {
        return null_mut();
    }
    let str: *mut c_char = libc::malloc(len + 1).cast();
    if !str.is_null() {
        if buf_read(buf, str.cast(), len) != len {
            libc::free(str.cast());
            return null_mut();
        }
        *str.add(len) = 0;
    }
    str
}
