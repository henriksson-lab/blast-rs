use std::ops::Range;

/// The strand of a nucleotide sequence. Proteins are always `Plus`.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Strand {
    Plus,
    Minus,
}

/// What a search has found, in the order of the queries
#[derive(Clone, Debug, Default)]
pub struct SearchResults {
    /// One for each query, also for those without hits
    pub queries: Vec<QueryHits>,
    /// Remarks on the search as a whole, for example on settings
    pub warnings: Vec<String>,
}

impl IntoIterator for SearchResults {
    type Item = QueryHits;
    type IntoIter = std::vec::IntoIter<QueryHits>;
    fn into_iter(self) -> Self::IntoIter {
        self.queries.into_iter()
    }
}

impl<'a> IntoIterator for &'a SearchResults {
    type Item = &'a QueryHits;
    type IntoIter = std::slice::Iter<'a, QueryHits>;
    fn into_iter(self) -> Self::IntoIter {
        self.queries.iter()
    }
}

/// The hits of a query
#[derive(Clone, Debug)]
pub struct QueryHits {
    /// [`Sequence::id`](super::Sequence::id) of the query
    pub query_id: String,
    /// Which of the queries it is, from 0
    pub query_index: usize,
    pub query_length: usize,
    /// Best first
    pub hits: Vec<Hit>,
    /// Remarks on this query, for example why it could not be searched
    pub warnings: Vec<String>,
}

/// A sequence that is similar to the query
#[derive(Clone, Debug)]
pub struct Hit {
    /// Its id: [`Sequence::id`](super::Sequence::id), or what a database has, as column `sseqid` of the programs
    pub id: String,
    /// The id without what surrounds the accession in ids like `ref|NP_000509.1|`
    pub accession: String,
    pub description: String,
    pub length: usize,
    /// Which of the subjects it is, from 0. `None` for a database.
    pub subject_index: Option<usize>,
    /// Taxonomic ids that the database has for it
    pub taxids: Vec<u32>,
    /// The alignments, best first; at least one
    pub hsps: Vec<Hsp>,
}

/// An alignment (high-scoring segment pair).
///
/// Ranges count from 0 and don't include the end, so `&residues[hsp.query_range]` is the aligned part. They are always positions in the
/// sequence as given: of nucleotides if a nucleotide sequence is translated, and of the plus strand for a hit on the minus strand.
#[derive(Clone, Debug)]
pub struct Hsp {
    pub evalue: f64,
    pub bit_score: f64,
    pub score: i32,
    pub query_range: Range<usize>,
    pub subject_range: Range<usize>,
    pub query_strand: Strand,
    pub subject_strand: Strand,
    /// 1 to 3 or -1 to -3 if the query is translated
    pub query_frame: Option<i8>,
    /// 1 to 3 or -1 to -3 if the subject is translated
    pub subject_frame: Option<i8>,
    /// Columns of the alignment
    pub alignment_length: usize,
    pub identities: usize,
    /// Identities and similar residues; for nucleotides only identities
    pub positives: usize,
    pub gap_openings: usize,
    /// Columns with a gap
    pub gaps: usize,
    /// The query's row of the alignment, with `-` for gaps. Empty with [`Search::aligned_sequences(false)`](super::Search::aligned_sequences).
    pub aligned_query: String,
    /// The subject's row of the alignment
    pub aligned_subject: String,
}

impl Hsp {
    /// Columns with two different residues
    pub fn mismatches(&self) -> usize {
        self.alignment_length - self.identities - self.gaps
    }

    /// Identities in percent of the columns
    pub fn percent_identity(&self) -> f64 {
        if self.alignment_length == 0 { 0.0 } else { 100.0 * self.identities as f64 / self.alignment_length as f64 }
    }
}
