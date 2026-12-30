//! `CObjectStackFrame` and what `END_OBJECT_FRAME` does: an exception on its way out of a stream gets to know what was being read.
//!
//! The original has a stack of frames all the time. Here the frames are noted when there is an error, from the inside out, and
//! `end_of_frames` does what the original does at the end of each.
use super::{CException, CSerialException};
use crate::STR;
use crate::corelib::string;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum EFrame {
    /// With the name of the type
    eFrameNamed(&'static str),
    /// A type that only names another one, for which only XML has a frame
    eFrameAlias(&'static str),
    eFrameArray,
    /// Whether the elements have a name, then there is no frame in XML
    eFrameArrayElement(bool),
    eFrameClass(&'static str),
    /// With the name of the member if it is known
    eFrameClassMember(&'static str),
    eFrameChoice(&'static str),
    eFrameChoiceVariant(&'static str),
    /// Not a frame, but `NCBI_RETHROW_SAME(e, "error while reading " + name)`
    eWhileReading(&'static str),
}
pub use EFrame::*;

impl EFrame {
    /// `GetFrameInfo()`
    fn get_frame_info(self) -> string {
        let (type_, name) = match self {
            eFrameNamed(x) | eFrameAlias(x) => ("eFrameNamed", STR!(", Object type= ", x)),
            eFrameArray => ("eFrameArray", b", Object type= ".to_vec()),
            eFrameArrayElement(_) => ("eFrameArrayElement", vec![]),
            eFrameClass(x) => ("eFrameClass", STR!(", Object type= ", x)),
            eFrameChoice(x) => ("eFrameChoice", STR!(", Object type= ", x)),
            eFrameClassMember("") => ("eFrameClassMember", vec![]),
            eFrameClassMember(x) => ("eFrameClassMember", STR!(", Member name= ", x)),
            eFrameChoiceVariant("") => ("eFrameChoiceVariant", vec![]),
            eFrameChoiceVariant(x) => ("eFrameChoiceVariant", STR!(", Member name= ", x)),
            eWhileReading(_) => ("", vec![]),
        };
        STR!(" Frame type= ", type_, name)
    }

    /// `GetFrameName()`
    fn get_frame_name(self) -> &'static str {
        match self {
            eFrameNamed(x) | eFrameAlias(x) | eFrameClassMember(x) | eFrameChoiceVariant(x) => x,
            eFrameArray | eFrameArrayElement(_) => "[]",
            _ => "",
        }
    }
}

impl CException {
    #[cold]
    pub fn frame(mut self, frame: EFrame) -> Self {
        self.m_serial.get_or_insert_default().m_frames.push(frame);
        self
    }

    /// For the reader of a class: `member` is none if it isn't reading members
    #[cold]
    pub fn class_frame(self, member: Option<&'static str>, name: &'static str) -> Self {
        match member {
            Some(member) => self.frame(eFrameClassMember(member)),
            None => self,
        }
        .frame(eFrameClass(name))
    }

    #[cold]
    pub fn choice_frame(self, variant: Option<&'static str>, name: &'static str) -> Self {
        match variant {
            Some(variant) => self.frame(eFrameChoiceVariant(variant)),
            None => self,
        }
        .frame(eFrameChoice(name))
    }

    /// Whether frames that were noted make a `CSerialException` of it
    pub(super) fn will_be_serial(&self) -> bool {
        self.is_a("CSerialException") || self.is_a("CEofException") && self.m_serial.as_ref().is_some_and(|x| !x.m_frames.is_empty())
    }

    /// `END_OBJECT_FRAME()` of all frames that were noted. `outside` is the number of frames that are left, `xml` whether the
    /// stream is one of XML, with whether each frame has no tag, and `throw_error` that of the stream.
    #[cold]
    pub fn end_of_frames(mut self, outside: usize, xml: Option<&[bool]>, throw_error: impl Fn(i32, string) -> CException) -> Self {
        let frames = self.m_serial.as_mut().map_or(vec![], |x| std::mem::take(&mut x.m_frames));
        let in_format = |frame: &EFrame| match frame {
            eFrameAlias(_) => xml.is_some(),
            eFrameArray => xml.is_none(),
            eFrameArrayElement(named) => xml.is_none() || !named,
            _ => true,
        };
        let frames: Vec<EFrame> = frames.into_iter().filter(in_format).collect();
        let is_frame = |frame: &&EFrame| !matches!(frame, eWhileReading(_));
        let mut depth = frames.iter().filter(is_frame).count() + outside;
        let mut notags = xml.unwrap_or_default().iter();
        let mut e = self;
        for frame in frames {
            if let eWhileReading(name) = frame {
                e = e.rethrow_same(file!(), line!(), STR!("error while reading ", name));
                continue;
            }
            depth -= 1;
            let notag = notags.next().is_some_and(|x| *x);
            if e.is_a("CSerialException") {
                // AddFrameInfo
                let name = if notag && matches!(frame, eFrameNamed(_) | eFrameAlias(_)) { "" } else { frame.get_frame_name() };
                let stack = &mut e.m_serial.get_or_insert_default().m_frame_stack;
                let dot = if name.is_empty() || stack.is_empty() { "" } else { "." };
                *stack = STR!(name, dot, stack);
            } else if e.is_a("CEofException") && depth >= 2 {
                // HandleEOF
                e = throw_error(CSerialException::eEOF, frame.get_frame_info());
            } else {
                e = e.rethrow_same(file!(), line!(), frame.get_frame_info());
            }
        }
        e
    }
}

/// `CIStreamBuffer::FillBuffer`: there are no more data, or if `bad` the stream failed
#[cold]
pub fn end_of_buffer(bad: bool) -> CException {
    if bad {
        return CException::new(file!(), line!(), "CIOException", crate::corelib::ncbistre::CIOException::eRead, b"read fault".to_vec()).code_string("eRead");
    }
    CException::new(file!(), line!(), "CEofException", 0, b"end of file".to_vec()).code_string("eEof")
}
