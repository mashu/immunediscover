//! Merging the two reads of a pair into one read.
//!
//! The procedure and its defaults are those of `usearch -fastq_mergepairs`:
//! the low-quality end of each read is cut off, the second read is turned
//! around, the best overlap without gaps is found, and every base of the
//! overlap gets the quality that follows from seeing it twice (Edgar and
//! Flyvbjerg 2015, Bioinformatics 31:3476).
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
