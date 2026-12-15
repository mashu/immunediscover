//! Sequence-level domain primitives shared by all commands.

pub mod database;
pub mod demux;
pub mod dna;
pub mod gene;
pub mod locus;
pub mod looked_for;
pub mod naming;
pub mod regions;
pub mod search;
pub mod slice;

pub use database::{load_alleles, load_database, Allele};
pub use demux::{reads_input, Reads};
pub use gene::{gene_of, name_order, GeneType};
pub use naming::{named_after, unique_name, Names};
