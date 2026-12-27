//! The rows of `search exact` as they go from step to step: what one read
//! shows of an allele ([`Shown`]), the reads of a well that show the same
//! ([`Version`]), and a version counted among the rows of its donor
//! ([`CountRow`]). The tables are made of them at the end
//! ([`super::tables`]).

use crate::columns::counts::{Support, Variant};
use crate::seq::gene_of;

/// What one read shows of an allele: the well and the donor of the read,
/// the allele by its name in the database, and the values of the columns
/// of the [`Layout`](super::flanks::Layout), the bases of the allele among
/// them. Shown things are ordered by these, in this order.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Shown {
    pub well: String,
    pub donor: String,
    pub allele: String,
    pub parts: Vec<String>,
}

/// The reads of a well that show the same of an allele: one version of
/// the bases beside it.
#[derive(Debug, Clone, PartialEq)]
pub struct Version {
    pub shown: Shown,
    /// The reads that show this version (`full_count`), with those that
    /// were counted with it ([`crate::columns::flank_versions`]).
    pub full_count: i64,
    /// Mean and median of the expected errors of the reads that show
    /// exactly this version, where the reads table gives them.
    pub read_errors: Option<(f64, f64)>,
}

/// A version with what is counted of it among the rows of its donor: a
/// row of the result.
#[derive(Debug, Clone, PartialEq)]
pub struct CountRow {
    pub well: String,
    pub donor: String,
    pub gene: String,
    /// The allele, by its name in the database.
    pub allele: String,
    /// The bases of the allele as the reads show them.
    pub sequence: String,
    /// The values of the columns of the layout, as in [`Shown`].
    pub parts: Vec<String>,
    /// The reads of the allele in the well, whatever stands beside it.
    pub count: i64,
    pub full_count: i64,
    /// `count` as a share of the most of an allele of the gene in the well.
    pub ratio: f64,
    /// `full_count` as a share of the most of a version of the gene.
    pub full_ratio: f64,
    /// Whether the sequence is in the file of `--compare-fasta`; `None`
    /// without the option.
    pub in_compared_fasta: Option<bool>,
    /// The place of the version among the versions of its allele, from 1;
    /// `None` before they are ranked.
    pub flank_index: Option<i64>,
    pub read_errors: Option<(f64, f64)>,
}

impl CountRow {
    /// The row of a version before it is counted among the rows of its
    /// donor: its counts and ratios are 0 until then. `sequence_at` is
    /// where the allele stands among the parts.
    pub fn of(version: Version, sequence_at: usize) -> Self {
        let Version {
            shown,
            full_count,
            read_errors,
        } = version;
        CountRow {
            gene: gene_of(&shown.allele).to_string(),
            sequence: shown.parts.get(sequence_at).cloned().unwrap_or_default(),
            well: shown.well,
            donor: shown.donor,
            allele: shown.allele,
            parts: shown.parts,
            count: 0,
            full_count,
            ratio: 0.0,
            full_ratio: 0.0,
            in_compared_fasta: None,
            flank_index: None,
            read_errors,
        }
    }

    /// Who and what the row is, as the shared counting rules take it.
    pub fn variant(&self) -> Variant<'_> {
        Variant {
            well: &self.well,
            donor: &self.donor,
            gene: &self.gene,
            name: &self.allele,
            sequence: &self.sequence,
        }
    }

    /// The reads that place the row among the versions of its allele.
    pub fn support(&self) -> Support {
        Support {
            full_count: self.full_count,
            count: self.count,
        }
    }
}
