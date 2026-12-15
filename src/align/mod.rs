//! Comparing sequences.
//!
//! * [`search`]: the nearest subject of every read (the built-in
//!   aligner), with [`seeds`] (which subjects a read shares words with),
//!   [`edits`] (the least cost of a layout, counted without an alignment)
//!   and [`gotoh`] (the alignment that has it).
//! * [`genome`]: where sequences lie in a genome.
//! * [`banded`]: a sequence placed near a diagonal of a text.
//! * [`chance`]: how many differences a match may have before chance can
//!   explain it.
//!
//! Whether two letters agree is decided in one place for all of them
//! ([`crate::seq::dna::same_base`]): a base that was not read (N, or any
//! other letter) says nothing, a base agrees only with itself.

pub mod banded;
pub mod chance;
pub mod edits;
pub mod genome;
pub mod gotoh;
pub mod search;
pub mod seeds;

pub use banded::{place_near_diagonal, Placement};
