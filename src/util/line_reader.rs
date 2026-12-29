//! util/line_reader: lightweight interface for getting lines of data with minimal memory copying.
//!
//! Left out: `CBufferedLineReader` and with it `ILineReader::New`, and the position in the stream.
use crate::corelib::ncbistre::{CNcbiIstreamRef, ncbi_getline, ncbi_getline_delims};
use crate::corelib::string;

/// Abstract base class for lightweight line-by-line reading.
pub trait ILineReader: Send {
    /// Indicates (negatively) whether there is any more input.
    fn at_eof(&mut self) -> bool;
    /// Return the next character to be read without consuming it. 0 at an empty line.
    fn peek_char(&mut self) -> u8;
    /// `operator++`: make a line available
    fn advance(&mut self);
    /// Unget current line, which must be valid.
    fn unget_line(&mut self);
    /// `operator*`: return the current line, minus its terminator.
    fn get_current_line(&self) -> &[u8];
    /// Return the current line number (counting from 1, not 0).
    fn get_line_number(&self) -> u64;
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EEOLStyle {
    /// to be detected
    eEOL_unknown = 0,
    /// bare CR (classic Mac)
    eEOL_cr = 1,
    /// bare LF (Unix et al.)
    eEOL_lf = 2,
    /// DOS/Windows
    eEOL_crlf = 3,
    /// contains both bare CRs and bare LFs
    eEOL_mixed = 4,
}
use EEOLStyle::*;

/// Simple implementation of ILineReader for i(o)streams.
pub struct CStreamLineReader {
    m_Stream: CNcbiIstreamRef,
    m_Line: string,
    m_LineNumber: u64,
    m_UngetLine: bool,
    m_AutoEOL: bool,
    m_EOLStyle: EEOLStyle,
}

impl CStreamLineReader {
    /// Open a line reader over a given stream, with the given EOL style.
    pub fn new(is: impl Into<CNcbiIstreamRef>, eol_style: EEOLStyle) -> Self {
        CStreamLineReader { m_Stream: is.into(), m_Line: string::new(), m_LineNumber: 0, m_UngetLine: false, m_AutoEOL: eol_style == eEOL_unknown, m_EOLStyle: eol_style }
    }

    fn x_advance_eol_unknown(&mut self) -> EEOLStyle {
        debug_assert!(self.m_AutoEOL);
        ncbi_getline_delims(&mut self.m_Stream, &mut self.m_Line, b"\r\n");
        self.m_Stream.unget();
        let eol = self.m_Stream.get();
        if eol == Some(b'\r') {
            self.m_EOLStyle = eEOL_cr;
        } else if eol == Some(b'\n') {
            // CR LF, or possibly bare LF
            self.m_EOLStyle = eEOL_crlf;
        }
        self.m_EOLStyle
    }

    fn x_advance_eol_simple(&mut self, eol: u8, alt_eol: u8) -> EEOLStyle {
        ncbi_getline(&mut self.m_Stream, &mut self.m_Line, eol);
        if self.m_AutoEOL
            && let Some(mut pos) = self.m_Line.iter().position(|&c| c == alt_eol)
        {
            pos += 1;
            if eol != b'\n' || pos != self.m_Line.len() {
                // an LF-only file, or a mixed one
                self.m_Stream.pushback(&self.m_Line[pos..]);
                self.m_EOLStyle = eEOL_mixed;
            }
            self.m_Line.truncate(pos - 1);
            return if self.m_EOLStyle == eEOL_mixed { self.m_EOLStyle } else { eEOL_crlf };
        } else if self.m_AutoEOL && eol == b'\r' && self.m_Stream.peek() == Some(alt_eol) {
            self.m_Stream.get();
            return eEOL_crlf;
        }
        if eol == b'\r' { eEOL_cr } else { eEOL_lf }
    }

    fn x_advance_eol_crlf(&mut self) -> EEOLStyle {
        if self.m_AutoEOL {
            let style = self.x_advance_eol_simple(b'\n', b'\r');
            if style == eEOL_mixed {
                // found an embedded CR; actually must be reading CR-delimited
                self.m_EOLStyle = eEOL_cr;
            } else if style != eEOL_crlf {
                self.m_EOLStyle = eEOL_lf;
            }
        } else {
            let mut extra = string::new();
            ncbi_getline(&mut self.m_Stream, &mut self.m_Line, b'\n');
            while !self.at_eof() && !self.m_Line.ends_with(b"\r") {
                self.m_Line.push(b'\n');
                ncbi_getline(&mut self.m_Stream, &mut extra, b'\n');
                self.m_Line.extend_from_slice(&extra);
            }
            if self.m_Line.ends_with(b"\r") {
                self.m_Line.pop();
            }
        }
        self.m_EOLStyle
    }
}

impl ILineReader for CStreamLineReader {
    fn at_eof(&mut self) -> bool {
        !self.m_UngetLine && (self.m_Stream.eof() || self.m_Stream.peek().is_none())
    }

    fn peek_char(&mut self) -> u8 {
        // If at EOF - undefined behavior
        debug_assert!(!self.at_eof());
        if self.m_UngetLine {
            return self.m_Line.first().copied().unwrap_or(0);
        }
        match self.m_Stream.peek() {
            Some(b'\n' | b'\r') => 0,
            Some(c) => c,
            None => 0xff, // (char)EOF
        }
    }

    fn unget_line(&mut self) {
        debug_assert!(!self.m_UngetLine && self.m_LineNumber != 0);
        if self.m_UngetLine || self.m_LineNumber == 0 {
            return;
        }
        self.m_LineNumber -= 1;
        self.m_UngetLine = true;
    }

    fn advance(&mut self) {
        // If at EOF - noop
        if self.at_eof() {
            self.m_Line.clear();
            return;
        }
        self.m_LineNumber += 1;
        if self.m_UngetLine {
            self.m_UngetLine = false;
            return;
        }
        match self.m_EOLStyle {
            eEOL_unknown => _ = self.x_advance_eol_unknown(),
            eEOL_cr => _ = self.x_advance_eol_simple(b'\r', b'\n'),
            eEOL_lf => _ = self.x_advance_eol_simple(b'\n', b'\r'),
            eEOL_crlf => _ = self.x_advance_eol_crlf(),
            eEOL_mixed => ncbi_getline_delims(&mut self.m_Stream, &mut self.m_Line, b"\r\n"),
        }
    }

    fn get_current_line(&self) -> &[u8] {
        debug_assert!(!self.m_UngetLine);
        // Right after constructor (m_LineNumber is 0 and UngetLine() was not run) - noop
        if self.m_UngetLine || self.m_LineNumber == 0 { b"" } else { &self.m_Line }
    }

    fn get_line_number(&self) -> u64 {
        self.m_LineNumber
    }
}

/// Simple implementation of ILineReader for regions of memory. It has the memory itself.
pub struct CMemoryLineReader {
    m_Data: string,
    m_Pos: usize,
    /// Start and end of the line; none before the first
    m_Line: Option<(usize, usize)>,
    m_LineNumber: u64,
}

impl CMemoryLineReader {
    pub fn new(data: string) -> Self {
        CMemoryLineReader { m_Data: data, m_Pos: 0, m_Line: None, m_LineNumber: 0 }
    }

    /// Whether the current line was put back.
    fn x_ungot(&self) -> bool {
        self.m_Line.is_some_and(|(begin, _)| begin == self.m_Pos)
    }
}

impl ILineReader for CMemoryLineReader {
    fn at_eof(&mut self) -> bool {
        self.m_Pos >= self.m_Data.len()
    }

    fn peek_char(&mut self) -> u8 {
        debug_assert!(!self.at_eof());
        match self.m_Line {
            Some((begin, end)) if begin == self.m_Pos && end == begin => 0,
            _ => match self.m_Data.get(self.m_Pos) {
                Some(b'\n' | b'\r') | None => 0,
                Some(&c) => c,
            },
        }
    }

    fn unget_line(&mut self) {
        debug_assert!(!self.x_ungot() && self.m_Line.is_some());
        if self.x_ungot() {
            return;
        }
        if let Some((begin, _)) = self.m_Line {
            self.m_LineNumber -= 1;
            self.m_Pos = begin;
        }
    }

    fn advance(&mut self) {
        if self.at_eof() {
            self.m_Line = None;
            return;
        }
        let end = self.m_Data.len();
        let mut p = self.m_Pos;
        if self.x_ungot() {
            p = self.m_Line.unwrap().1;
        } else {
            while p < end && self.m_Data[p] != b'\r' && self.m_Data[p] != b'\n' {
                p += 1;
            }
            self.m_Line = Some((self.m_Pos, p));
        }
        // skip over delimiters
        self.m_Pos = if p + 1 < end && self.m_Data[p] == b'\r' && self.m_Data[p + 1] == b'\n' {
            p + 2
        } else if p < end {
            p + 1
        } else {
            p // no final line break
        };
        self.m_LineNumber += 1;
    }

    fn get_current_line(&self) -> &[u8] {
        debug_assert!(!self.x_ungot());
        match self.m_Line {
            Some((begin, end)) if begin != self.m_Pos && self.m_LineNumber != 0 => &self.m_Data[begin..end],
            _ => b"",
        }
    }

    fn get_line_number(&self) -> u64 {
        self.m_LineNumber
    }
}
