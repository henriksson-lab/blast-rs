//! objmgr/impl/seq_vector_cvt.hpp and seq_vector_cvt_gen.hpp: unpacking of sequence data.
//!
//! The original has each template twice, with and without a conversion table. Here one macro makes
//! both, `$t` being the lookup. `dst.len()` is the original's `count`.
use crate::corelib::ncbiexpt::CException;
use crate::objmgr::objmgr_exception::CSeqVectorException;
use crate::{NCBI_THROW, STR};

pub type TTable = [u8; 256];

#[cold]
pub fn throw_out_of_range_seq_inst(pos: usize) -> Result<(), CException> {
    NCBI_THROW!(CSeqVectorException, eOutOfRange, STR!("reference out of range of Seq-inst data: ", pos.to_string()))
}

macro_rules! COPY_FUNCTIONS {
    ($copy_8bit:ident, $copy_8bit_reverse:ident, $copy_4bit:ident, $copy_4bit_reverse:ident, $copy_2bit:ident, $copy_2bit_reverse:ident,
     ($($table:ident: $table_type:ty)?), $t:expr, $reverse_second_shift:literal) => {
        #[inline]
        pub fn $copy_8bit(dst: &mut [u8], src_cont: &[u8], src_pos: usize $(, $table: $table_type)?) {
            let t = $t;
            let count = dst.len();
            for (d, &c) in dst.iter_mut().zip(&src_cont[src_pos..src_pos + count]) {
                *d = t(c);
            }
        }

        #[inline]
        pub fn $copy_8bit_reverse(dst: &mut [u8], src_cont: &[u8], src_pos: usize $(, $table: $table_type)?) {
            let t = $t;
            let count = dst.len();
            for (d, &c) in dst.iter_mut().zip(src_cont[src_pos..src_pos + count].iter().rev()) {
                *d = t(c);
            }
        }

        pub fn $copy_4bit(mut dst: &mut [u8], src_cont: &[u8], src_pos: usize $(, $table: $table_type)?) {
            let t = $t;
            if dst.is_empty() {
                return;
            }
            let mut src = src_pos / 2;
            if src_pos % 2 != 0 {
                // odd base first
                let c = src_cont[src];
                src += 1;
                dst[0] = t(c & 0x0f);
                dst = &mut dst[1..];
            }
            let mut pairs = dst.chunks_exact_mut(2);
            for d in &mut pairs {
                let c = src_cont[src];
                src += 1;
                d[0] = t((c >> 4) & 0x0f);
                d[1] = t(c & 0x0f);
            }
            if let [d] = pairs.into_remainder() {
                // remaining odd base
                let c = src_cont[src];
                *d = t((c >> 4) & 0x0f);
            }
        }

        pub fn $copy_4bit_reverse(mut dst: &mut [u8], src_cont: &[u8], mut src_pos: usize $(, $table: $table_type)?) {
            let t = $t;
            if dst.is_empty() {
                return;
            }
            src_pos += dst.len();
            let mut src = src_pos / 2;
            if src_pos % 2 != 0 {
                // odd base first
                let c = src_cont[src];
                dst[0] = t((c >> 4) & 0x0f);
                dst = &mut dst[1..];
            }
            let mut pairs = dst.chunks_exact_mut(2);
            for d in &mut pairs {
                src -= 1;
                let c = src_cont[src];
                d[0] = t(c & 0x0f);
                d[1] = t((c >> 4) & 0x0f);
            }
            if let [d] = pairs.into_remainder() {
                // remaining odd base
                src -= 1;
                let c = src_cont[src];
                *d = t(c & 0x0f);
            }
        }

        pub fn $copy_2bit(mut dst: &mut [u8], src_cont: &[u8], src_pos: usize $(, $table: $table_type)?) {
            let t = $t;
            if dst.is_empty() {
                return;
            }
            let mut src = src_pos / 4;
            // odd bases first
            let first_byte_pos = src_pos % 4;
            if first_byte_pos != 0 {
                let c = src_cont[src];
                src += 1;
                if first_byte_pos <= 1 {
                    dst[0] = t((c >> 4) & 0x03);
                    dst = &mut dst[1..];
                    if dst.is_empty() {
                        return;
                    }
                }
                if first_byte_pos <= 2 {
                    dst[0] = t((c >> 2) & 0x03);
                    dst = &mut dst[1..];
                    if dst.is_empty() {
                        return;
                    }
                }
                dst[0] = t(c & 0x03);
                dst = &mut dst[1..];
            }
            let mut quads = dst.chunks_exact_mut(4);
            for d in &mut quads {
                let c3 = src_cont[src];
                src += 1;
                d[0] = t((c3 >> 6) & 0x03);
                d[1] = t((c3 >> 4) & 0x03);
                d[2] = t((c3 >> 2) & 0x03);
                d[3] = t(c3 & 0x03);
            }
            // remaining odd bases
            let rest = quads.into_remainder();
            if !rest.is_empty() {
                let c = src_cont[src];
                rest[0] = t((c >> 6) & 0x03);
                if rest.len() >= 2 {
                    rest[1] = t((c >> 4) & 0x03);
                    if rest.len() >= 3 {
                        rest[2] = t((c >> 2) & 0x03);
                    }
                }
            }
        }

        pub fn $copy_2bit_reverse(mut dst: &mut [u8], src_cont: &[u8], mut src_pos: usize $(, $table: $table_type)?) {
            let t = $t;
            if dst.is_empty() {
                return;
            }
            src_pos += dst.len();
            let mut src = src_pos / 4;
            // odd bases first
            let first_byte_pos = src_pos % 4;
            if first_byte_pos != 0 {
                let c = src_cont[src];
                if first_byte_pos >= 3 {
                    dst[0] = t((c >> 2) & 0x03);
                    dst = &mut dst[1..];
                    if dst.is_empty() {
                        return;
                    }
                }
                if first_byte_pos >= 2 {
                    dst[0] = t((c >> $reverse_second_shift) & 0x03);
                    dst = &mut dst[1..];
                    if dst.is_empty() {
                        return;
                    }
                }
                dst[0] = t((c >> 6) & 0x03);
                dst = &mut dst[1..];
            }
            let mut quads = dst.chunks_exact_mut(4);
            for d in &mut quads {
                src -= 1;
                let c0 = src_cont[src];
                d[0] = t(c0 & 0x03);
                d[1] = t((c0 >> 2) & 0x03);
                d[2] = t((c0 >> 4) & 0x03);
                d[3] = t((c0 >> 6) & 0x03);
            }
            // remaining odd bases
            let rest = quads.into_remainder();
            if !rest.is_empty() {
                src -= 1;
                let c = src_cont[src];
                rest[0] = t(c & 0x03);
                if rest.len() >= 2 {
                    rest[1] = t((c >> 2) & 0x03);
                    if rest.len() >= 3 {
                        rest[2] = t((c >> 4) & 0x03);
                    }
                }
            }
        }
    };
}

// The shift of 3 is the original's; its version with a table has 4. Reversed 2-bit data always comes
// with the table of complements, so this one is not reached through CSeqVector.
COPY_FUNCTIONS! { copy_8bit, copy_8bit_reverse, copy_4bit, copy_4bit_reverse, copy_2bit, copy_2bit_reverse, (), |c: u8| c, 3 }
COPY_FUNCTIONS! {
    copy_8bit_table, copy_8bit_table_reverse, copy_4bit_table, copy_4bit_table_reverse, copy_2bit_table, copy_2bit_table_reverse,
    (table: &TTable), |c: u8| table[c as usize], 4
}

macro_rules! COPY_ANY {
    ($name:ident, $per_byte:literal, $copy:ident, $table:ident, $reverse:ident, $table_reverse:ident) => {
        #[inline]
        pub fn $name(dst: &mut [u8], src_cont: &[u8], src_pos: usize, table: Option<&TTable>, reverse: bool) -> Result<(), CException> {
            let end_pos = src_pos.wrapping_add(dst.len());
            // The original only has the first two conditions, and reads outside its data where the third holds.
            if end_pos < src_pos || end_pos / $per_byte > src_cont.len() || (!dst.is_empty() && end_pos.div_ceil($per_byte) > src_cont.len()) {
                throw_out_of_range_seq_inst(end_pos)?;
            }
            match (table, reverse) {
                (Some(table), true) => $table_reverse(dst, src_cont, src_pos, table),
                (Some(table), false) => $table(dst, src_cont, src_pos, table),
                (None, true) => $reverse(dst, src_cont, src_pos),
                (None, false) => $copy(dst, src_cont, src_pos),
            }
            Ok(())
        }
    };
}
COPY_ANY! { copy_8bit_any, 1, copy_8bit, copy_8bit_table, copy_8bit_reverse, copy_8bit_table_reverse }
COPY_ANY! { copy_4bit_any, 2, copy_4bit, copy_4bit_table, copy_4bit_reverse, copy_4bit_table_reverse }
COPY_ANY! { copy_2bit_any, 4, copy_2bit, copy_2bit_table, copy_2bit_reverse, copy_2bit_table_reverse }
