//! algo/winmask/seq_masker_window: a window that slides over a sequence, and its units
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;

/// Integer type used to represent units within a window.
pub type TUnit = u32;

/// Table used to translate from iupacna to window units: 0 for ambiguities, or the ncbi2na value plus 1
#[inline]
pub(super) fn LOOKUP(c: u8) -> u8 {
    match c {
        b'A' => 1,
        b'C' => 2,
        b'G' => 3,
        b'T' => 4,
        _ => 0,
    }
}

/// The virtual part of the window classes: a derived class has its own way to move the window.
pub trait ISeqMaskerWindow<'a> {
    /// The base class
    fn base(&self) -> &CSeqMaskerWindow<'a>;

    /// Advance the window by `step` bases
    fn advance(&mut self, step: u32) -> Result<(), CException>;

    /// `operator++`: advance by the window step
    #[inline]
    fn next(&mut self) -> Result<(), CException> {
        self.advance(self.base().step())
    }
}

pub struct CSeqMaskerWindow<'a> {
    pub(super) data: &'a CSeqVector,
    /// true, if the window is in a valid state
    pub(super) state: bool,
    pub(super) unit_size: u8,
    pub(super) unit_step: u8,
    pub(super) window_size: u8,
    pub(super) window_step: u32,
    /// Current starting position of the window
    pub(super) start: u32,
    /// Current ending position of the window
    pub(super) end: u32,
    /// Where the first unit of the window is in `units`, a ring
    pub(super) first_unit: usize,
    pub(super) units: Vec<TUnit>,
    pub(super) unit_mask: TUnit,
    /// End of the current interval
    pub(super) winend: u32,
}

impl<'a> CSeqMaskerWindow<'a> {
    pub fn new(data: &'a CSeqVector, unit_size: u8, window_size: u8, window_step: u32, unit_step: u8, winstart: u32, winend: u32) -> Result<Self, CException> {
        let mut r = CSeqMaskerWindow {
            data,
            state: false,
            unit_size,
            unit_step,
            window_size,
            window_step,
            start: 0,
            end: 0,
            first_unit: 0,
            units: vec![],
            unit_mask: if unit_size == 16 { 0xFFFFFFFF } else { ((1u64 << (unit_size << 1)) - 1) as u32 },
            winend: if winend == 0 { data.size() } else { winend },
        };
        r.units = vec![0; r.num_units() as usize];
        r.fill_window(winstart)?;
        Ok(r)
    }

    /// `operator bool`: false if the window can't be advanced any more
    #[inline]
    pub fn valid(&self) -> bool {
        self.state
    }

    /// `operator[]`
    #[inline]
    pub fn at(&self, index: u8) -> TUnit {
        let i = self.first_unit + index as usize;
        let n = self.num_units() as usize;
        self.units[if i < n { i } else { i - n }]
    }

    pub fn start(&self) -> u32 {
        self.start
    }

    pub fn end(&self) -> u32 {
        self.end
    }

    pub fn step(&self) -> u32 {
        self.window_step
    }

    pub fn unit_step(&self) -> u8 {
        self.unit_step
    }

    pub fn get_unit_size(&self) -> u8 {
        self.unit_size
    }

    /// Number of units in a window
    #[inline]
    pub fn num_units(&self) -> u8 {
        (self.window_size - self.unit_size) / self.unit_step + 1
    }

    fn fill_window(&mut self, winstart: TSeqPos) -> Result<(), CException> {
        self.first_unit = 0;
        let mut unit: TUnit = 0;
        let mut iter = 0i32;
        self.end = winstart;

        while iter < self.window_size as i32 && self.end < self.data.size() {
            let letter = LOOKUP(self.data.at(self.end)?);
            if letter == 0 {
                iter = -1;
            } else {
                unit = ((unit << 2) & self.unit_mask).wrapping_add(letter as u32 - 1);
                if iter >= self.unit_size as i32 - 1 {
                    let n = iter + 1 - self.unit_size as i32;
                    if n % self.unit_step as i32 == 0 {
                        self.units[(n / self.unit_step as i32) as usize] = unit;
                    }
                }
            }
            iter += 1;
            self.end += 1;
        }

        self.start = self.end.wrapping_sub(self.window_size as u32);
        self.end = self.end.wrapping_sub(1);
        self.state = iter == self.window_size as i32;
        Ok(())
    }
}

impl<'a> ISeqMaskerWindow<'a> for CSeqMaskerWindow<'a> {
    #[inline]
    fn base(&self) -> &CSeqMaskerWindow<'a> {
        self
    }

    fn advance(&mut self, step: u32) -> Result<(), CException> {
        if step >= self.window_size as u32 || self.unit_step > 1 {
            return self.fill_window(self.start.wrapping_add(step));
        }

        let num_units = self.num_units() as usize;
        let mut last_unit = if self.first_unit != 0 { self.first_unit - 1 } else { num_units - 1 };
        let mut unit = self.units[last_unit];
        let mut iter = 0;

        loop {
            self.end += 1;
            if !(self.end < self.winend && iter < step) {
                break;
            }
            let letter = LOOKUP(self.data.at(self.end)?);
            if letter == 0 {
                return self.fill_window(self.end);
            }

            unit = ((unit << 2) & self.unit_mask).wrapping_add(letter as u32 - 1);
            self.first_unit += 1;
            if self.first_unit == num_units {
                self.first_unit = 0;
            }
            last_unit += 1;
            if last_unit == num_units {
                last_unit = 0;
            }
            self.units[last_unit] = unit;
            iter += 1;
            self.start += 1;
        }

        self.end -= 1;
        if iter != step {
            self.state = false;
        }
        Ok(())
    }
}
