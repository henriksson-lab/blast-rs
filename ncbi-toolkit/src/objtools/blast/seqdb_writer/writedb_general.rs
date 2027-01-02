//! objtools/blast/seqdb_writer/writedb_general: general purpose utilities of WriteDB.
use std::collections::BTreeMap;
use std::collections::btree_map;

/// Divide by a number, rounding up to a whole integer.
pub fn s_divide_round_up(value: i32, blocksize: i32) -> i32 {
    (value + (blocksize - 1)) / blocksize
}

/// Round up to the next multiple of some number.
pub fn s_round_up(value: i32, blocksize: i32) -> i32 {
    s_divide_round_up(value, blocksize) * blocksize
}

/// Where a string is in a `CWriteDB_PackedBuffer`
#[derive(Clone, Copy)]
pub struct SPackedString {
    block: u32,
    pos: u32,
    len: u32,
}

/// Buffer that packs strings. They stay where they are until `clear()`.
pub struct CWriteDB_PackedBuffer<const ALLOCSIZE: usize> {
    m_Packed: Vec<Vec<u8>>,
}

impl<const ALLOCSIZE: usize> CWriteDB_PackedBuffer<ALLOCSIZE> {
    pub fn new() -> Self {
        CWriteDB_PackedBuffer { m_Packed: Vec::new() }
    }

    /// Add string data to the buffer. A string that doesn't fit in a block gets one of its own size.
    pub fn insert(&mut self, data: &[u8]) -> SPackedString {
        // (The original has strings that end with a NUL byte.)
        let data = data.split(|c| *c == 0).next().unwrap_or_default();
        if self.m_Packed.last().is_none_or(|back| back.len() + data.len() > back.capacity()) {
            self.x_add_block(data.len());
        }
        let block = self.m_Packed.len() - 1;
        let back = &mut self.m_Packed[block];
        let pos = back.len();
        back.extend_from_slice(data);
        SPackedString { block: block as u32, pos: pos as u32, len: data.len() as u32 }
    }

    /// The string that is there
    pub fn get(&self, string: SPackedString) -> &[u8] {
        &self.m_Packed[string.block as usize][string.pos as usize..][..string.len as usize]
    }


    /// Clear all objects from this container.
    pub fn clear(&mut self) {
        self.m_Packed = Vec::new();
    }

    fn x_add_block(&mut self, size: usize) {
        self.m_Packed.push(Vec::with_capacity(ALLOCSIZE.max(size)));
    }
}

impl<const ALLOCSIZE: usize> Default for CWriteDB_PackedBuffer<ALLOCSIZE> {
    fn default() -> Self {
        Self::new()
    }
}

/// Strings that lie in a packed buffer, which the caller gives to `insert()`.
pub struct CWriteDB_PackedStrings<const ALLOCSIZE: usize> {
    m_KeyLoc: Vec<SPackedString>,
}

impl<const ALLOCSIZE: usize> CWriteDB_PackedStrings<ALLOCSIZE> {
    pub fn new() -> Self {
        CWriteDB_PackedStrings { m_KeyLoc: Vec::new() }
    }

    pub fn insert(&mut self, buffer: &mut CWriteDB_PackedBuffer<ALLOCSIZE>, x: &[u8]) {
        self.m_KeyLoc.push(buffer.insert(x));
    }

    /// Sort all strings.
    pub fn sort(&mut self, buffer: &CWriteDB_PackedBuffer<ALLOCSIZE>) {
        self.m_KeyLoc.sort_unstable_by(|a, b| buffer.get(*a).cmp(buffer.get(*b)));
    }

    pub fn size(&self) -> i32 {
        self.m_KeyLoc.len() as i32
    }

    pub fn get_list(&self) -> &[SPackedString] {
        &self.m_KeyLoc
    }
}

impl<const ALLOCSIZE: usize> Default for CWriteDB_PackedStrings<ALLOCSIZE> {
    fn default() -> Self {
        Self::new()
    }
}

/// `CArrayString`: a string of limited size, used as a key. Its characters are compared as signed ones.
#[derive(Clone, Copy)]
pub struct CArrayString<const STR_SIZE: usize> {
    m_Data: [i8; STR_SIZE],
}

impl<const STR_SIZE: usize> CArrayString<STR_SIZE> {
    pub fn new(x: &[u8]) -> Self {
        debug_assert!(x.len() <= STR_SIZE);
        let mut m_Data = [0; STR_SIZE];
        for (d, c) in m_Data.iter_mut().zip(x) {
            *d = *c as i8;
        }
        CArrayString { m_Data }
    }

    /// Append the string to `data`.
    pub fn append_to(&self, data: &mut Vec<u8>) {
        data.extend(self.m_Data[..self.size()].iter().map(|c| *c as u8));
    }

    /// Get string size.
    pub fn size(&self) -> usize {
        self.m_Data.iter().position(|c| *c == 0).unwrap_or(STR_SIZE)
    }
}

impl<const STR_SIZE: usize> Ord for CArrayString<STR_SIZE> {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        for i in 0..STR_SIZE {
            let (ch1, ch2) = (self.m_Data[i], other.m_Data[i]);
            if ch1 != ch2 {
                return ch1.cmp(&ch2);
            }
            if ch1 == 0 && ch2 == 0 {
                break;
            }
        }
        std::cmp::Ordering::Equal
    }
}
impl<const STR_SIZE: usize> PartialOrd for CArrayString<STR_SIZE> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl<const STR_SIZE: usize> PartialEq for CArrayString<STR_SIZE> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl<const STR_SIZE: usize> Eq for CArrayString<STR_SIZE> {}

/// Size of the prefix of a string that serves as the key of its pile
const PREFIX: usize = 6;
const BLOCK: usize = 65000;

type TPacked = CWriteDB_PackedStrings<BLOCK>;
type TPackedMap = BTreeMap<CArrayString<PREFIX>, TPacked>;

/// Efficient storage and sorting of many strings: those with the same first letters are in one pile.
pub struct CWriteDB_PackedSemiTree {
    m_Size: i32,
    m_Packed: TPackedMap,
    m_Buffer: CWriteDB_PackedBuffer<BLOCK>,
}

impl CWriteDB_PackedSemiTree {
    pub fn new() -> Self {
        CWriteDB_PackedSemiTree { m_Size: 0, m_Packed: TPackedMap::new(), m_Buffer: CWriteDB_PackedBuffer::new() }
    }

    /// Insert string data into the container.
    pub fn insert(&mut self, x: &[u8]) {
        if x.len() <= PREFIX {
            let packed = self.m_Packed.entry(CArrayString::new(x)).or_default();
            packed.insert(&mut self.m_Buffer, b"");
        } else {
            let packed = self.m_Packed.entry(CArrayString::new(&x[..PREFIX])).or_default();
            packed.insert(&mut self.m_Buffer, &x[PREFIX..]);
        }
        self.m_Size += 1;
    }

    /// Sort all contained data.
    pub fn sort(&mut self) {
        for packed in self.m_Packed.values_mut() {
            packed.sort(&self.m_Buffer);
        }
    }

    /// Return the number of contained entries.
    pub fn size(&self) -> i32 {
        self.m_Size
    }

    /// `Begin()`; the end is where `get()` finds nothing.
    pub fn begin(&self) -> Iterator<'_> {
        let mut m_Rest = self.m_Packed.iter();
        let m_Pos1 = m_Rest.next();
        Iterator { m_Buffer: &self.m_Buffer, m_Rest, m_Pos1, m_Pos2: 0 }
    }

    /// Clear all owned objects.
    pub fn clear(&mut self) {
        self.m_Packed = TPackedMap::new();
        self.m_Buffer.clear();
        self.m_Size = 0;
    }
}

impl Default for CWriteDB_PackedSemiTree {
    fn default() -> Self {
        Self::new()
    }
}

/// Iterator for the packed semi tree
pub struct Iterator<'a> {
    m_Buffer: &'a CWriteDB_PackedBuffer<BLOCK>,
    m_Rest: btree_map::Iter<'a, CArrayString<PREFIX>, TPacked>,
    m_Pos1: Option<(&'a CArrayString<PREFIX>, &'a TPacked)>,
    m_Pos2: usize,
}

impl Iterator<'_> {
    /// Move to the next element.
    pub fn advance(&mut self) {
        if let Some((_, packed)) = self.m_Pos1 {
            self.m_Pos2 += 1;
            if self.m_Pos2 >= packed.size() as usize {
                self.m_Pos1 = self.m_Rest.next();
                self.m_Pos2 = 0;
            }
        }
    }

    /// Get the current element; false at the end.
    pub fn get(&self, data: &mut Vec<u8>) -> bool {
        let Some((prefix, packed)) = self.m_Pos1 else { return false };
        data.clear();
        prefix.append_to(data);
        data.extend_from_slice(self.m_Buffer.get(packed.get_list()[self.m_Pos2]));
        true
    }
}

/// Find the length of a sequence.
pub fn write_db_find_sequence_length(protein: bool, seq: &[u8]) -> i32 {
    if protein {
        return seq.len() as i32;
    }
    let wholebytes = seq.len() as i32 - 1;
    (wholebytes << 2) + (seq[wholebytes as usize] & 0x3) as i32
}
