//! connect/ncbi_buffer: Memory-resident FIFO storage area (to be used e.g. in I/O buffering)
//!
//! The original's functions fail if there is no memory; here that ends the program like everywhere in Rust, so that they have no result.
//! Left out, as nothing uses them: `BUF_Prepend()`, `BUF_PrependEx()`, `BUF_Append()`.
use std::collections::VecDeque;

/// default minimal chunk size, bytes
pub const BUF_DEF_CHUNK_SIZE: usize = 1024;

const fn BUF_ALIGN(s: usize) -> usize {
    (s + (size_of::<f64>() - 1)) & !(size_of::<f64>() - 1)
}

/// Buffer chunk
struct SBufChunk {
    /// data stored in this chunk; there can be room for more, which is filled first
    data: Vec<u8>,
    /// # of bytes already discarded(read) from the chunk
    skip: usize,
}

/// Buffer
#[derive(Default)]
pub struct BUF {
    /// the chunks, first the one that is read first
    list: VecDeque<SBufChunk>,
    /// chunk size unit; 0 if not set yet
    unit: usize,
    /// total buffer size; must be consistent at all times
    size: usize,
}

/// Set minimal chunk size for the buffer.
pub fn buf_set_chunk_size(buf: &mut BUF, chunk_size: usize) -> usize {
    buf.unit = if chunk_size != 0 { BUF_ALIGN(chunk_size) } else { BUF_DEF_CHUNK_SIZE };
    buf.unit
}

/// Return the number of bytes stored in the buffer.
pub fn buf_size(buf: &BUF) -> usize {
    buf.size
}

/// How much to allocate for "data_size" bytes
fn x_alloc_size(buf: &mut BUF, data_size: usize) -> usize {
    if buf.unit == 0 {
        buf_set_chunk_size(buf, 0);
    }
    data_size.next_multiple_of(buf.unit)
}

/// `BUF_AppendEx()`: append a block of data to the end of the buffer, without copying it. The first `skip` bytes don't belong to it.
pub fn buf_append_ex(buf: &mut BUF, data: Vec<u8>, skip: usize) {
    let size = data.len() - skip;
    if size != 0 {
        buf.list.push_back(SBufChunk { data, skip });
        buf.size += size;
    }
}

/// Add new data to the end of the buffer (to be read last).
pub fn buf_write(buf: &mut BUF, mut src: &[u8]) {
    buf.size += src.len();

    /* write to an unfilled space of the last allocated chunk */
    if let Some(tail) = buf.list.back_mut() {
        let pending = (tail.data.capacity() - tail.data.len()).min(src.len());
        tail.data.extend_from_slice(&src[..pending]);
        src = &src[pending..];
    }

    /* if necessary, allocate a new chunk and write remaining data into it */
    if !src.is_empty() {
        let mut data = Vec::with_capacity(x_alloc_size(buf, src.len()));
        data.extend_from_slice(src);
        buf.list.push_back(SBufChunk { data, skip: 0 });
    }
}

/// Write the data to the very beginning of the buffer (to be read first).
pub fn buf_pushback(buf: &mut BUF, mut src: &[u8]) {
    buf.size += src.len();

    /* fill up the skip area */
    if let Some(head) = buf.list.front_mut() {
        let skip = head.skip.min(src.len());
        let rest = src.len() - skip;
        head.data[head.skip - skip..head.skip].copy_from_slice(&src[rest..]);
        head.skip -= skip;
        src = &src[..rest];
    }

    /* allocate and link a new chunk at the beginning of the chunk list */
    if !src.is_empty() {
        let mut data = vec![0; x_alloc_size(buf, src.len())];
        let skip = data.len() - src.len();
        data[skip..].copy_from_slice(src);
        buf.list.push_front(SBufChunk { data, skip });
    }
}

/// Call "callback" (up to "size" bytes) with data from the buffer at position "pos". It returns how much it has processed; the peek ends
/// if that isn't all.
pub fn buf_peek_at_cb(buf: &BUF, mut pos: usize, callback: &mut dyn FnMut(&[u8]) -> usize, size: usize) -> usize {
    let mut todo = size;
    for chunk in &buf.list {
        if todo == 0 {
            break;
        }
        let data = &chunk.data[chunk.skip..];
        /* skip "pos" bytes */
        if data.len() <= pos {
            pos -= data.len();
            continue;
        }
        let data = &data[pos..];
        pos = 0;

        let peek = data.len().min(todo);
        let done = callback(&data[..peek]);
        debug_assert!(done <= peek);
        todo -= done;
        if done < peek {
            break;
        }
    }
    size - todo
}

/// `BUF_Peek()`: copy up to "dst.len()" bytes stored in the buffer to "dst".
pub fn buf_peek(buf: &BUF, dst: &mut [u8]) -> usize {
    let mut n = 0;
    let size = dst.len();
    let mut copy = |data: &[u8]| {
        dst[n..n + data.len()].copy_from_slice(data);
        n += data.len();
        data.len()
    };
    buf_peek_at_cb(buf, 0, &mut copy, size)
}

/// `BUF_Read()`: copy up to "dst.len()" bytes stored in the buffer to "dst". Copied data are removed from the buffer.
pub fn buf_read(buf: &mut BUF, dst: &mut [u8]) -> usize {
    let size = buf_peek(buf, dst);
    buf_discard(buf, size)
}

/// `BUF_Read()` with no destination: remove up to "size" bytes from the buffer.
pub fn buf_discard(buf: &mut BUF, size: usize) -> usize {
    let mut todo = size;
    while todo != 0
        && let Some(head) = buf.list.front_mut()
    {
        let avail = head.data.len() - head.skip;
        if todo < avail {
            /* discard some of the chunk data */
            head.skip += todo;
            buf.size -= todo;
            todo = 0;
            break;
        }
        /* discard the entire chunk */
        buf.list.pop_front();
        buf.size -= avail;
        todo -= avail;
    }
    size - todo
}

/// Make the buffer empty.
pub fn buf_erase(buf: &mut BUF) {
    buf.list.clear();
    buf.size = 0;
}

/// Move the entire contents of "src" to the end of "dst".
pub fn buf_splice(dst: &mut BUF, src: &mut BUF) {
    dst.list.append(&mut src.list);
    dst.size += core::mem::take(&mut src.size);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Random operations, compared with the same ones on a plain vector
    #[test]
    fn like_a_vector() {
        let mut state = 1u32;
        let mut below = |n: usize| {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            (state >> 8) as usize % n
        };
        for _ in 0..200 {
            let (mut buf, mut want) = (BUF::default(), Vec::<u8>::new());
            if below(2) == 0 {
                buf_set_chunk_size(&mut buf, 1 + below(40));
            }
            for _ in 0..100 {
                let data: Vec<u8> = (0..below(60)).map(|_| below(256) as u8).collect();
                match below(8) {
                    0 | 1 => {
                        buf_write(&mut buf, &data);
                        want.extend(&data);
                    }
                    2 => {
                        buf_pushback(&mut buf, &data);
                        want.splice(..0, data);
                    }
                    3 => {
                        let skip = below(data.len() + 1);
                        want.extend(&data[skip..]);
                        buf_append_ex(&mut buf, data, skip);
                    }
                    4 => {
                        let mut got = vec![0; below(100)];
                        let n = buf_read(&mut buf, &mut got);
                        assert_eq!(n, got.len().min(want.len()));
                        assert!(want.drain(..n).eq(got[..n].iter().copied()));
                    }
                    5 => {
                        let n = below(100);
                        let done = buf_discard(&mut buf, n);
                        assert_eq!(done, n.min(want.len()));
                        want.drain(..done);
                    }
                    6 => {
                        let mut other = BUF::default();
                        buf_write(&mut other, &data);
                        buf_splice(&mut buf, &mut other);
                        assert_eq!(buf_size(&other), 0);
                        want.extend(data);
                    }
                    _ => {
                        let (pos, size) = (below(80), below(80));
                        let mut got: Vec<u8> = vec![];
                        let n = buf_peek_at_cb(
                            &buf,
                            pos,
                            &mut |data| {
                                got.extend(data);
                                data.len()
                            },
                            size,
                        );
                        assert_eq!(n, got.len());
                        assert_eq!(got, want.iter().copied().skip(pos).take(size).collect::<Vec<_>>());
                    }
                }
                assert_eq!(buf_size(&buf), want.len());
            }
            let mut got = vec![0; want.len() + 5];
            let n = buf_peek(&buf, &mut got);
            assert_eq!(got[..n], want);
        }
    }
}
