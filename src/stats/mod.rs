//! Statistical building blocks.

pub mod descriptive;
pub mod held;
pub mod hypergeometric;
pub mod multiple_testing;
pub mod pairing;
pub mod random;
pub mod robust;
pub mod tails;

pub use descriptive::{mean, median, sample_std};
pub use multiple_testing::benjamini_hochberg;
