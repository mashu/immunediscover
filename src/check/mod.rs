//! KI target-allele recovery self-check.
//!
//! The alleles of the cohort (the `_S` names of `alleles.tsv` that are
//! in the target FASTA) are held out of the database, `discover alleles`
//! is run, and the result is scored by sequence: a held-out allele is
//! found when a row shows its sequence, and a reported sequence that is
//! neither in the database nor a target is counted as another new
//! sequence.

pub mod allele_recovery;
pub mod evidence_report;
pub mod layout;
pub mod verdict;

pub use allele_recovery::{
    analyze_discovery_results, format_report, load_ki_target_alleles, load_target_alleles,
    split_fasta_by_s_suffix, GeneKind, RecoveryReport,
};
