//! What the end-to-end tests share: the synthetic plate, running the
//! program, and the tables it writes read back.
//!
//! Nothing here comes from real samples: genes, alleles, donors and reads
//! are generated from a fixed seed.

// Each file of tests uses its own part of this module.
#![allow(dead_code)]

mod plate;
mod program;
mod rows;

// Not every file of tests uses every part.
#[allow(unused_imports)]
pub use {plate::*, program::*, rows::*};
