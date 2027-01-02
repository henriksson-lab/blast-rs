//! Not in the original, which reads and writes arrays of numbers as their memory.
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;

/// A number that is in files as it is in memory
pub trait Word: Copy {
    const SIZE: usize = size_of::<Self>();
    fn read(bytes: &[u8]) -> Self;
    fn write(self, bytes: &mut [u8]);
}

macro_rules! WORD {
    ($t:ty) => {
        impl Word for $t {
            fn read(bytes: &[u8]) -> Self {
                Self::from_ne_bytes(bytes.try_into().expect("the bytes of a number"))
            }
            fn write(self, bytes: &mut [u8]) {
                bytes.copy_from_slice(&self.to_ne_bytes())
            }
        }
    };
}
WORD!(u16);
WORD!(u32);

/// Bytes that are copied at once, as the arrays can have hundreds of megabytes
const PART: usize = 1 << 16;

/// Fills `words`. If there aren't enough in the stream, it has failed after that.
pub fn read_words<T: Word>(stream: &mut CNcbiIstream, words: &mut [T]) {
    let mut buffer = vec![0; PART.min(words.len() * T::SIZE)];
    for part in words.chunks_mut(PART / T::SIZE) {
        let bytes = &mut buffer[..part.len() * T::SIZE];
        bytes.fill(0);
        stream.read(bytes);
        for (word, bytes) in part.iter_mut().zip(bytes.chunks_exact(T::SIZE)) {
            *word = T::read(bytes);
        }
        if stream.fail() {
            return;
        }
    }
}

/// Gives the bytes of `words` to `write`, in parts
pub fn write_words<T: Word>(words: &[T], mut write: impl FnMut(&[u8])) {
    let mut buffer = vec![0; PART.min(words.len() * T::SIZE)];
    for part in words.chunks(PART / T::SIZE) {
        let bytes = &mut buffer[..part.len() * T::SIZE];
        for (word, bytes) in part.iter().zip(bytes.chunks_exact_mut(T::SIZE)) {
            word.write(bytes);
        }
        write(bytes);
    }
}
