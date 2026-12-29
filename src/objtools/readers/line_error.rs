//! objtools/readers/line_error: the kinds of problems in a line.
//!
//! Left out: the message classes. They carry a problem to an `ILineErrorListener`, and BLAST never has one: then
//! the reader prints the text of a warning and throws that of an error.

pub mod ILineError {
    pub type EProblem = i32;
    pub const eProblem_UnrecognizedQualifierName: EProblem = 3;
    pub const eProblem_TooLong: EProblem = 20;
    pub const eProblem_UnexpectedNucResidues: EProblem = 21;
    pub const eProblem_UnexpectedAminoAcids: EProblem = 22;
    pub const eProblem_TooManyAmbiguousResidues: EProblem = 23;
    pub const eProblem_InvalidResidue: EProblem = 24;
    pub const eProblem_ModifierFoundButNoneExpected: EProblem = 25;
    pub const eProblem_ExtraModifierFound: EProblem = 26;
    pub const eProblem_ExpectedModifierMissing: EProblem = 27;
    pub const eProblem_NonPositiveLength: EProblem = 29;
    pub const eProblem_ParsingModifiers: EProblem = 30;
    pub const eProblem_ContradictoryModifiers: EProblem = 31;
    pub const eProblem_IgnoredResidue: EProblem = 33;
    pub const eProblem_GeneralParsingError: EProblem = 43;
}
