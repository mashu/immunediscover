//! Comparing sequences.
//!
//! * [`search`]: the nearest subject of every read (the built-in
//!   aligner), with [`seeds`] (which subjects a read shares words with),
//!   [`edits`] (the fewest differences, counted without an alignment) and
//!   [`gotoh`] (the alignment that has them).
//! * [`genome`]: where sequences lie in a genome.
//! * [`banded`]: a sequence placed near a diagonal of a text.
//! * [`chance`]: how many differences a match may have before chance can
//!   explain it.

pub mod banded;
pub mod chance;
pub mod edits;
pub mod genome;
pub mod gotoh;
pub mod search;
pub mod seeds;

pub use banded::{place_near_diagonal, Placement};
