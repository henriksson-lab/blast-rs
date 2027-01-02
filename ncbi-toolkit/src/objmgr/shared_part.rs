//! Not in the original, which has pointers into entries everywhere: parts of a shared object that keep it alive, and lists that
//! lend what is in them while they grow.
use std::any::Any;
use std::ops::Deref;
use std::ptr::NonNull;
use std::sync::{Arc, Mutex, OnceLock, PoisonError};

/// A part of an object that nobody changes, with a share of that object
pub struct CPart<T> {
    m_Part: NonNull<T>,
    m_Owner: Arc<dyn Any + Send + Sync>,
}

// Safety: it can do what `&T` and the owner can.
unsafe impl<T: Sync> Send for CPart<T> {}
unsafe impl<T: Sync> Sync for CPart<T> {}

impl<T: Send + Sync + 'static> CPart<T> {
    /// All of an object
    pub fn new(object: Arc<T>) -> Self {
        CPart { m_Part: NonNull::from(&*object), m_Owner: object }
    }
}

impl<T> CPart<T> {
    /// A part of this part, if it has it
    pub fn find<U>(&self, part: impl for<'a> FnOnce(&'a T) -> Option<&'a U>) -> Option<CPart<U>> {
        Some(CPart { m_Part: NonNull::from(part(self)?), m_Owner: self.m_Owner.clone() })
    }

    pub fn map<U>(&self, part: impl for<'a> FnOnce(&'a T) -> &'a U) -> CPart<U> {
        CPart { m_Part: NonNull::from(part(self)), m_Owner: self.m_Owner.clone() }
    }

    /// For comparisons
    pub fn address(&self) -> usize {
        self.m_Part.as_ptr() as usize
    }
}

/// `PART!(part, object => pattern = value, field)`: a field of a variant, which the object must be
macro_rules! PART {
    ($part:expr, $object:ident => $pattern:pat = $value:expr, $field:expr) => {
        $part.map(|$object| if let $pattern = $value { $field } else { unreachable!() })
    };
}
pub(super) use PART;

impl<T> CPart<Vec<T>> {
    pub fn elements(&self) -> impl Iterator<Item = CPart<T>> + '_ {
        (0..self.len()).map(|i| self.map(|list| &list[i]))
    }
}

impl<T> Deref for CPart<T> {
    type Target = T;

    fn deref(&self) -> &T {
        // Safety: `new`, `map` and `find` got the address from a reference into the owner. That is still there and was not changed, as
        // `m_Owner` is never used for anything but to keep it, and an `Arc` does not move its object.
        unsafe { self.m_Part.as_ref() }
    }
}

impl<T> Clone for CPart<T> {
    fn clone(&self) -> Self {
        CPart { m_Part: self.m_Part, m_Owner: self.m_Owner.clone() }
    }
}

/// A list that only grows, so that what is in it can be lent without a lock. Block `i` has room for `4 << i`.
pub struct CGrowingList<T> {
    m_Blocks: [OnceLock<Box<[OnceLock<T>]>>; 28],
    m_Length: Mutex<usize>,
}

impl<T> Default for CGrowingList<T> {
    fn default() -> Self {
        CGrowingList { m_Blocks: [const { OnceLock::new() }; 28], m_Length: Mutex::new(0) }
    }
}

impl<T> CGrowingList<T> {
    /// Block and place in it
    fn x_place(index: usize) -> (usize, usize) {
        let block = (index / 4 + 1).ilog2() as usize;
        (block, index - 4 * ((1 << block) - 1))
    }

    /// Its number is returned.
    pub fn push(&self, value: T) -> usize {
        let mut length = self.m_Length.lock().unwrap_or_else(PoisonError::into_inner);
        let index = *length;
        let (block, place) = Self::x_place(index);
        let block = self.m_Blocks[block].get_or_init(|| (0..4usize << block).map(|_| OnceLock::new()).collect());
        let is_free = block[place].set(value).is_ok();
        assert!(is_free);
        *length += 1;
        index
    }

    pub fn get(&self, index: usize) -> Option<&T> {
        let (block, place) = Self::x_place(index);
        self.m_Blocks.get(block)?.get()?.get(place)?.get()
    }

    pub fn iter(&self) -> impl Iterator<Item = &T> {
        (0..).map_while(|i| self.get(i))
    }

    pub fn is_empty(&self) -> bool {
        self.get(0).is_none()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parts() {
        let all = CPart::new(Arc::new(vec![(1, b"a".to_vec()), (2, b"bc".to_vec())]));
        let texts: Vec<CPart<Vec<u8>>> = all.elements().map(|x| x.map(|x| &x.1)).collect();
        assert!(all.find(|x| x.get(2)).is_none());
        let address = all[1].1.as_ptr();
        drop(all);
        let text = texts[1].clone();
        drop(texts);
        assert!(*text == b"bc" && text.as_ptr() == address);
        assert_eq!(std::thread::spawn(move || text.len()).join().unwrap(), 2);
    }

    #[test]
    fn growing() {
        let list = CGrowingList::default();
        assert!(list.is_empty());
        list.push("0".to_string());
        let first = list.get(0).unwrap();
        std::thread::scope(|s| {
            for _ in 0..4 {
                s.spawn(|| (1..500).for_each(|i| assert!(*list.get(list.push(i.to_string())).unwrap() == i.to_string())));
            }
        });
        assert!(first == "0" && list.get(1997).is_none());
        let mut all: Vec<usize> = list.iter().map(|x| x.parse().unwrap()).collect();
        all.sort();
        assert!(all.len() == 1997 && all[1..].iter().enumerate().all(|(i, x)| *x == i / 4 + 1));
    }
}
