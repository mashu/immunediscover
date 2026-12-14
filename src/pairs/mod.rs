//! Merging the two reads of a pair into one read.
//!
//! The low-quality end of each read is cut off, the second read is
//! turned around, the overlap of the two reads is found without gaps,
//! and every base of the overlap gets the quality that follows from
//! seeing it twice (Edgar and Flyvbjerg 2015, Bioinformatics 31:3476).
//! The cut, the join, the qualities and the defaults are those of
//! `usearch -fastq_mergepairs`. The search for the overlap is not: it
//! looks at every way the reads can be laid on each other and merges a
//! pair only when one of them keeps the limits.
//!
//! * [`quality`]: quality of a base seen in both reads.
//! * [`expected`]: the expected number of errors of a read.
//! * [`overlap`]: where the two reads overlap.
//! * [`merge`]: one pair from two reads to one, or the reason it is left
//!   out.

pub mod expected;
pub mod merge;
pub mod overlap;
pub mod quality;

pub use merge::{Merged, Merger, Outcome, Report, Settings};
