//! What the end-to-end tests share: the synthetic plate, running the
//! program, the files of a folder, the tables the program writes read
//! back as rows, made-up genes, reads and databases, and runs of a
//! command that tests of several subjects make.
//!
//! Nothing here comes from real samples: genes, alleles, donors and reads
//! are generated from a fixed seed.

// Each file of tests uses its own part of this module.
#![allow(dead_code)]

mod files;
mod genes;
mod plate;
mod program;
mod reads;
mod rows;
mod runs;

// Not every file of tests uses every part.
#[allow(unused_imports)]
pub use {files::*, genes::*, plate::*, program::*, reads::*, rows::*, runs::*};
