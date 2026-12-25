//! Merging the two reads of a pair into one read.
//!
//! The low-quality end of each read is cut off, the second read is
//! turned around, the overlap of the two reads is found without gaps,
//! and every base of the overlap gets the quality that follows from
//! seeing it twice (Edgar and Flyvbjerg 2015, Bioinformatics 31:3476).
//!
//! The overlap is found by counting every way the reads can be laid on
//! each other, and a pair is merged only when exactly one of them keeps
//! the limits; limits that reads keep by chance are not accepted.
//!
//! * [`quality`]: quality of a base seen in both reads.
//! * [`expected`]: the expected number of errors of a read.
//! * [`limits`]: the limits an overlap must keep, and which limits say
//!   something.
//! * [`overlap`]: where the two reads overlap.
//! * [`settings`]: what decides whether and how a pair is merged.
//! * [`laid`]: two reads laid on each other, and the merged read they
//!   give.
//! * [`outcome`]: what became of a pair, and the reasons one is left out.
//! * [`merge`]: one pair from two reads to one, step by step.

pub mod expected;
pub mod laid;
pub mod limits;
pub mod merge;
pub mod outcome;
pub mod overlap;
pub mod quality;
pub mod settings;

pub use merge::Merger;
pub use outcome::{Merged, Outcome, Report};
pub use settings::Settings;
