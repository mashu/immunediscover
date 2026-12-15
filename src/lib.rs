//! immunediscover finds the germline alleles of immune receptor genes
//! (V, D and J) in amplicon libraries made from genomic DNA, one plate of
//! donors at a time: which known alleles every donor carries, and which
//! sequences are not in the database yet. It began as a translation of
//! `immunediscover.jl`.
//!
//! The layering is:
//!
//! * [`frame`], [`io`] — typed tables and file formats;
//! * [`distance`], [`seq`], [`align`], [`pairs`], [`stats`], [`filters`] — domain primitives and algorithms;
//! * [`commands`] — one module per CLI command, usable as a library;
//! * [`serve`] — the web app, handed out by the program itself;
//! * [`cli`] — argument parsing and dispatch.

pub mod align;
pub mod check;
pub mod cli;
pub mod columns;
pub mod commands;
pub mod distance;
pub mod error;
pub mod evidence;
pub mod filters;
pub mod frame;
pub mod io;
pub mod logging;
pub mod pairs;
pub mod platform;
pub mod seq;
#[cfg(not(target_family = "wasm"))]
pub mod serve;
pub mod stats;

pub use error::{Error, Result};
