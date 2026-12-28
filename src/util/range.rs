//! util/range: a range of positions.
//!
//! `COpenRange` and `CRange`, which differ only in their constructor, are one type here:
//! `COpenRange(from, toOpen)` is `CRange::open(from, to_open)`.
use crate::corelib::string;
use std::cmp::{max, min};

pub trait SPositionTraits: Copy + Ord + Default + std::fmt::Display {
    const MIN: Self;
    const MAX: Self;
    /// 0 or 1
    fn from_bool(one: bool) -> Self;
    fn wrapping_add(self, x: Self) -> Self;
    fn wrapping_sub(self, x: Self) -> Self;
    fn is_negative(self) -> bool;
}

macro_rules! POSITION {
    ($($t:ident)*) => {
        $(impl SPositionTraits for $t {
            const MIN: $t = $t::MIN;
            const MAX: $t = $t::MAX;
            fn from_bool(one: bool) -> $t {
                one as $t
            }
            fn wrapping_add(self, x: $t) -> $t {
                $t::wrapping_add(self, x)
            }
            fn wrapping_sub(self, x: $t) -> $t {
                $t::wrapping_sub(self, x)
            }
            #[allow(unused_comparisons)]
            fn is_negative(self) -> bool {
                self < 0
            }
        })*
    };
}
POSITION!(u32 i32 i64);

/// Order: by start, then by end.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct CRange<Position> {
    m_from: Position,
    m_to_open: Position,
}

pub type COpenRange<Position> = CRange<Position>;
pub type TSeqRange = CRange<u32>;
pub type TSignedSeqRange = CRange<i32>;

impl<P: SPositionTraits> Default for CRange<P> {
    fn default() -> Self {
        Self::get_empty()
    }
}

impl<P: SPositionTraits> CRange<P> {
    /// Constructor from an inclusive range.
    pub fn new(from: P, to: P) -> Self {
        CRange { m_from: from, m_to_open: to.wrapping_add(P::from_bool(true)) }
    }

    /// `COpenRange(from, toOpen)`
    pub fn open(from: P, to_open: P) -> Self {
        CRange { m_from: from, m_to_open: to_open }
    }

    pub fn get_from(&self) -> P {
        self.m_from
    }

    pub fn get_to_open(&self) -> P {
        self.m_to_open
    }

    pub fn get_to(&self) -> P {
        self.m_to_open.wrapping_sub(P::from_bool(true))
    }

    pub fn empty(&self) -> bool {
        self.get_to_open() <= self.get_from()
    }

    pub fn not_empty(&self) -> bool {
        self.get_to_open() > self.get_from()
    }

    pub fn get_length(&self) -> P {
        let (from, to_open) = (self.get_from(), self.get_to_open());
        if to_open <= from {
            return P::from_bool(false);
        }
        let len = to_open.wrapping_sub(from);
        if len.is_negative() { Self::get_whole_length() } else { len }
    }

    pub fn set_from(&mut self, from: P) -> &mut Self {
        self.m_from = from;
        self
    }

    pub fn set_to_open(&mut self, to_open: P) -> &mut Self {
        self.m_to_open = to_open;
        self
    }

    pub fn set_to(&mut self, to: P) -> &mut Self {
        self.set_to_open(to.wrapping_add(P::from_bool(true)))
    }

    pub fn set_open(&mut self, from: P, to_open: P) -> &mut Self {
        self.set_from(from).set_to_open(to_open)
    }

    pub fn set(&mut self, from: P, to: P) -> &mut Self {
        self.set_from(from).set_to(to)
    }

    pub fn set_length(&mut self, length: P) -> &mut Self {
        debug_assert!(!length.is_negative());
        let from = self.get_from();
        let mut to_open = from.wrapping_add(length);
        if to_open < from {
            to_open = Self::get_whole_to_open();
        }
        self.set_to_open(to_open)
    }

    pub fn set_length_down(&mut self, length: P) -> &mut Self {
        debug_assert!(!length.is_negative());
        let to_open = self.get_to_open();
        let mut from = to_open.wrapping_sub(length);
        if from > to_open {
            from = Self::get_whole_from();
        }
        self.set_from(from)
    }

    pub fn get_position_min() -> P {
        P::MIN
    }

    pub fn get_position_max() -> P {
        P::MAX
    }

    pub fn get_whole_from() -> P {
        P::MIN
    }

    pub fn get_whole_to_open() -> P {
        P::MAX
    }

    pub fn get_whole_to() -> P {
        P::MAX.wrapping_sub(P::from_bool(true))
    }

    pub fn get_whole_length() -> P {
        P::MAX
    }

    pub fn get_whole() -> Self {
        CRange { m_from: Self::get_whole_from(), m_to_open: Self::get_whole_to_open() }
    }

    pub fn is_whole_from(&self) -> bool {
        self.get_from() == Self::get_whole_from()
    }

    pub fn is_whole_to(&self) -> bool {
        self.get_to_open() == Self::get_whole_to_open()
    }

    pub fn is_whole(&self) -> bool {
        self.is_whole_from() && self.is_whole_to()
    }

    pub fn get_empty() -> Self {
        CRange { m_from: P::MAX, m_to_open: P::MAX }
    }

    pub fn intersection_with(&self, r: &Self) -> Self {
        CRange { m_from: max(self.m_from, r.m_from), m_to_open: min(self.m_to_open, r.m_to_open) }
    }

    pub fn intersect_with(&mut self, r: &Self) -> &mut Self {
        *self = self.intersection_with(r);
        self
    }

    pub fn intersecting_with(&self, r: &Self) -> bool {
        self.intersection_with(r).not_empty()
    }

    pub fn abutting_with(&self, r: &Self) -> bool {
        if self.empty() || self.is_whole() || r.empty() || r.is_whole() {
            return false;
        }
        self.get_to_open() == r.get_from() || self.get_from() == r.get_to_open()
    }

    pub fn combine_with(&mut self, r: &Self) -> &mut Self {
        *self = self.combination_with(r);
        self
    }

    pub fn combination_with(&self, r: &Self) -> Self {
        if !r.empty() {
            if !self.empty() {
                return CRange { m_from: min(self.m_from, r.m_from), m_to_open: max(self.m_to_open, r.m_to_open) };
            }
            return *r;
        }
        *self
    }

    /// `operator<<`
    pub fn to_text(&self) -> string {
        format!("{}..{}", self.get_from(), self.get_to()).into_bytes()
    }
}
