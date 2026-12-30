//! objtools/readers/aln_peek_ahead: lines that can be looked at before they are read.
//!
//! `CLineInput` has no other class, so it isn't separate here.
use super::alnread::SLineInfo;
use crate::corelib::ncbistre::{CNcbiIstream, ncbi_getline};
use crate::corelib::string;
use std::collections::VecDeque;

pub struct CPeekAheadStream<'a> {
    mLineNum: i32,
    mIstr: &'a mut CNcbiIstream,
    mPeeked: VecDeque<SLineInfo>,
}

impl<'a> CPeekAheadStream<'a> {
    pub fn new(istr: &'a mut CNcbiIstream) -> Self {
        CPeekAheadStream { mLineNum: 1, mIstr: istr, mPeeked: VecDeque::new() }
    }

    pub fn peek_line(&mut self, str: &mut string) -> bool {
        ncbi_getline(self.mIstr, str, b'\n');
        if !self.mIstr.fail() {
            self.mPeeked.push_back(SLineInfo::new(str.clone(), self.mLineNum));
            self.mLineNum += 1;
            return true;
        }
        false
    }

    /// Leaves `line_num` at the end of the file.
    pub fn read_line(&mut self, str: &mut string, line_num: &mut i32) -> bool {
        if let Some(line) = self.mPeeked.pop_front() {
            *str = line.mData;
            *line_num = line.mNumLine;
            return true;
        }
        ncbi_getline(self.mIstr, str, b'\n');
        if !self.mIstr.fail() {
            *line_num = self.mLineNum;
            self.mLineNum += 1;
            return true;
        }
        false
    }
}
