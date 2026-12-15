//! Turning collapsed match rows into per-allele counts and ratios.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use crate::columns::counts::CountThresholds;
use crate::columns::counts::{
    allele_counts, rank_variants, ratio_to_gene_max, sort_variants, VariantColumns,
};
use crate::commands::search::{ints, some_of, text};
use crate::error::Result;
use crate::frame::{format_float, round_digits, Column, Frame};
use crate::seq::gene_of;
use crate::{info, warn};

/// The options by which the user of a command sets the thresholds of
/// the search: their names, for what is said about the thresholds. The
/// search is shared by commands whose options are named differently, and
/// a message names the options of the command that was run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ThresholdOptions {
    /// Sets the least reads of an allele in a donor (`count`).
    pub min_count: &'static str,
    /// Sets the least `ratio`; `None` in a command without such an
    /// option.
    pub min_ratio: Option<&'static str>,
    /// Set the same two for one version of the bases next to an allele
    /// (`full_count`, `full_ratio`); `None` where the options above set
    /// them as well.
    pub min_full_count: Option<&'static str>,
    pub min_full_ratio: Option<&'static str>,
    /// Names the table that gives alleles a threshold of their own in
    /// place of the ratios; `None` in a command without one.
    pub own_thresholds: Option<&'static str>,
}

impl ThresholdOptions {
    /// A count and a ratio as the user gave them: `--min-count 5 and
    /// --min-ratio 0.1` with " and " between them. A ratio no option
    /// sets is said in words, and not at all when it is no threshold.
    fn said(
        count: (&str, i64),
        ratio: (Option<&str>, f64),
        between: &str,
        share: impl Fn(f64) -> String,
    ) -> String {
        let ratio = match ratio {
            (Some(option), value) => format!("{between}{option} {}", share(value)),
            (None, value) if value > 0.0 => {
                format!("{between}a ratio of at least {}", share(value))
            }
            (None, _) => String::new(),
        };
        format!("{} {}{ratio}", count.0, count.1)
    }

    /// The thresholds on the reads of an allele.
    fn of_allele(
        &self,
        thresholds: &CountThresholds,
        between: &str,
        share: impl Fn(f64) -> String,
    ) -> String {
        Self::said(
            (self.min_count, thresholds.min_count),
            (self.min_ratio, thresholds.min_ratio),
            between,
            share,
        )
    }

    /// The thresholds on the reads of one version of the bases next to
    /// an allele.
    fn of_version(
        &self,
        thresholds: &CountThresholds,
        between: &str,
        share: impl Fn(f64) -> String,
    ) -> String {
        Self::said(
            (
                self.min_full_count.unwrap_or(self.min_count),
                thresholds.min_full_count,
            ),
            (
                self.min_full_ratio.or(self.min_ratio),
                thresholds.min_full_ratio,
            ),
            between,
            share,
        )
    }

    /// What the log says of the thresholds before the search.
    pub fn in_force(&self, thresholds: &CountThresholds) -> String {
        let versions = if thresholds.differ_by_level() {
            format!(
                "for flank versions {}",
                self.of_version(thresholds, ", ", format_float)
            )
        } else {
            "the same for flank versions".to_string()
        };
        format!(
            "{}; {versions}",
            self.of_allele(thresholds, ", ", format_float)
        )
    }
}

/// Thresholds applied to the per-allele counts.
pub struct CountFilters<'a> {
    pub thresholds: CountThresholds,
    /// The options that set them.
    pub options: ThresholdOptions,
    /// Alleles or genes exempt from the ratio thresholds (the table of
    /// `--allele-thresholds`).
    pub allele_thresholds: &'a HashMap<String, f64>,
    /// Maximum number of flank variants reported per allele sequence.
    pub flank_variants: usize,
}

/// How `search exact` tables name donor, gene and allele.
pub const COLUMNS: VariantColumns<'static> = VariantColumns {
    well: "well",
    case: "case",
    gene: "gene",
    name: "db_name",
    sequence: "sequence",
};

/// Add `count`, `gene`, optional `isin_db`, `full_ratio` and `ratio` to the
/// collapsed rows (which already carry `full_count`).
pub fn add_counts_and_ratios(
    collapsed: &Frame,
    compared_fasta: Option<&HashSet<String>>,
) -> Result<Frame> {
    let mut frame = collapsed.clone();
    let full_count = ints(&frame, "full_count")?;

    // `count`: reads per allele sequence, regardless of flanks.
    let count = allele_counts(&frame, &COLUMNS, &full_count)?;
    frame.push_column("count", Column::from_ints(count.iter().copied()))?;

    let gene: Vec<String> = text(&frame, "db_name")?
        .iter()
        .map(|n| gene_of(n).to_string())
        .collect();
    frame.push_column("gene", Column::from_strings(gene))?;

    if let Some(known) = compared_fasta {
        info!("Adding the column in_compared_fasta");
        let labels = text(&frame, "sequence")?.into_iter().map(|s| {
            if known.contains(&s) {
                ""
            } else {
                "Novel"
            }
        });
        frame.push_column("isin_db", Column::from_strings(labels))?;
    }

    let full_ratio = ratio_to_gene_max(&frame, &COLUMNS, &full_count)?;
    let ratio = ratio_to_gene_max(&frame, &COLUMNS, &count)?;
    frame.push_column("full_ratio", Column::from_floats(full_ratio))?;
    frame.push_column("ratio", Column::from_floats(ratio))?;
    Ok(frame)
}

/// Whether a row is exempt from the ratio thresholds: its allele or its
/// gene is listed in the table that gives alleles a threshold of their
/// own (`--allele-thresholds` of `search exact`).
fn exempt(filters: &CountFilters<'_>, db_name: &str, gene: &str) -> bool {
    filters.allele_thresholds.contains_key(db_name) || filters.allele_thresholds.contains_key(gene)
}

/// What is said, once, of the alleles the ratio thresholds were not
/// applied to. Alleles are named, donors are not: a message per row and
/// donor fills the log of a run, which is passed on more readily than a
/// result table.
fn exempt_message(alleles: &BTreeSet<String>, options: &ThresholdOptions) -> String {
    let ratios = match (options.min_ratio, options.min_full_ratio) {
        (Some(ratio), Some(full_ratio)) => format!("{ratio} and {full_ratio} are"),
        (Some(ratio), None) | (None, Some(ratio)) => format!("{ratio} is"),
        (None, None) => "The thresholds on the ratios are".to_string(),
    };
    let table = match options.own_thresholds {
        Some(option) => format!("the table of {option}"),
        None => "the table of thresholds of their own".to_string(),
    };
    format!(
        "{ratios} not applied to {} allele(s) listed, by name or by gene, in {table}: {}",
        alleles.len(),
        some_of(alleles.iter().map(String::as_str))
    )
}

/// The alleles with reads enough (the thresholds on `count` and `ratio`)
/// of which no version of the neighbouring bases has reads enough (those
/// on `full_count` and `full_ratio`): they are not reported.
/// Every allele with the donors it happened in.
fn lost_at_the_neighbouring_bases(
    frame: &Frame,
    filters: &CountFilters<'_>,
) -> Result<BTreeMap<String, BTreeSet<String>>> {
    let thresholds = filters.thresholds;
    let (count, full_count) = (ints(frame, "count")?, ints(frame, "full_count")?);
    let (ratio, full_ratio) = (frame.floats("ratio")?, frame.floats("full_ratio")?);
    let (db_name, gene, case) = (
        text(frame, "db_name")?,
        text(frame, "gene")?,
        text(frame, "case")?,
    );
    let at_least = |value: Option<f64>, least: f64| value.unwrap_or(f64::NAN) >= least;
    let mut lost: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for rows in frame.group_by(&COLUMNS.allele())?.iter() {
        let first = rows[0];
        let exempt = exempt(filters, &db_name[first], &gene[first]);
        let (min_ratio, min_full_ratio) = if exempt {
            (0.0, 0.0)
        } else {
            (thresholds.min_ratio, thresholds.min_full_ratio)
        };
        let enough = count[first] >= thresholds.min_count && at_least(ratio[first], min_ratio);
        let a_version_passes = rows.iter().any(|&row| {
            full_count[row] >= thresholds.min_full_count
                && at_least(full_ratio[row], min_full_ratio)
        });
        if enough && !a_version_passes {
            lost.entry(db_name[first].clone())
                .or_default()
                .insert(case[first].clone());
        }
    }
    Ok(lost)
}

/// What is said of the alleles of [`lost_at_the_neighbouring_bases`].
/// Alleles are named, donors are counted.
fn lost_message(
    lost: &BTreeMap<String, BTreeSet<String>>,
    thresholds: &CountThresholds,
    options: &ThresholdOptions,
) -> String {
    let times: usize = lost.values().map(BTreeSet::len).sum();
    let named = lost
        .iter()
        .map(|(allele, donors)| format!("{allele} in {}", donors.len()));
    let share = |x: f64| format_float(round_digits(x, 4));
    // The options of the versions, where they have their own.
    let own: Vec<&str> = [options.min_full_count, options.min_full_ratio]
        .into_iter()
        .flatten()
        .collect();
    let remedy = match own.as_slice() {
        [] => format!("Lower {}", options.min_count),
        [one] => format!("Lower {one}"),
        _ => "Lower these two".to_string(),
    };
    format!(
        "{times} time(s) an allele passes {} in a donor but is not reported: its reads disagree on the bases next to it, and no version of them passes {}. {remedy} to report such alleles (allele and number of donors: {})",
        options.of_allele(thresholds, " and ", share),
        options.of_version(thresholds, " and ", share),
        some_of(named)
    )
}

/// Sort, apply count/ratio thresholds, and number flank variants.
pub fn filter_and_rank(frame: &Frame, filters: &CountFilters<'_>) -> Result<Frame> {
    let mut kept = sort_variants(frame, &COLUMNS)?;
    let lost = lost_at_the_neighbouring_bases(&kept, filters)?;
    if !lost.is_empty() {
        warn!(
            "{}",
            lost_message(&lost, &filters.thresholds, &filters.options)
        );
    }

    // First the flank versions, then the sequences, each level with its
    // own thresholds.
    let thresholds = filters.thresholds;
    let levels = [
        (
            "full_count",
            "full_ratio",
            thresholds.min_full_count,
            thresholds.min_full_ratio,
        ),
        ("count", "ratio", thresholds.min_count, thresholds.min_ratio),
    ];
    // The alleles the ratio thresholds were not applied to.
    let mut exempted: BTreeSet<String> = BTreeSet::new();
    for (count_column, ratio_column, min_count, min_ratio) in levels {
        let counts = ints(&kept, count_column)?;
        let ratios = kept.floats(ratio_column)?;
        let db_name = text(&kept, "db_name")?;
        let gene = text(&kept, "gene")?;
        let mask: Vec<bool> = (0..kept.nrows())
            .map(|row| {
                let least = if exempt(filters, &db_name[row], &gene[row]) {
                    exempted.insert(db_name[row].clone());
                    0.0
                } else {
                    min_ratio
                };
                counts[row] >= min_count && ratios[row].unwrap_or(f64::NAN) >= least
            })
            .collect();
        kept = kept.filter(&mask);
    }
    if !exempted.is_empty() {
        info!("{}", exempt_message(&exempted, &filters.options));
    }

    let ranked = rank_variants(&kept, &COLUMNS, filters.flank_variants)?;
    main_columns_first(&ranked)
}

/// Identification and count columns first, flanks after them.
fn main_columns_first(frame: &Frame) -> Result<Frame> {
    const MAIN: [&str; 8] = [
        "well",
        "case",
        "gene",
        "db_name",
        "count",
        "full_count",
        "ratio",
        "full_ratio",
    ];
    let mut order: Vec<String> = MAIN.iter().map(|c| c.to_string()).collect();
    order.extend(
        frame
            .names()
            .iter()
            .filter(|name| !MAIN.contains(&name.as_str()))
            .cloned(),
    );
    frame.select(&order)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The options of `search exact`.
    const EXACT: ThresholdOptions = ThresholdOptions {
        min_count: "--min-count",
        min_ratio: Some("--min-ratio"),
        min_full_count: Some("--min-full-count"),
        min_full_ratio: Some("--min-full-ratio"),
        own_thresholds: Some("--allele-thresholds"),
    };

    /// A command with one option, for the reads of an allele, as
    /// `discover dgenes` has it.
    const ONE: ThresholdOptions = ThresholdOptions {
        min_count: "--train-min-count",
        min_ratio: None,
        min_full_count: None,
        min_full_ratio: None,
        own_thresholds: None,
    };

    #[test]
    fn the_exempt_alleles_are_named_once_and_no_donor_is() {
        let alleles: BTreeSet<String> = ["IGHV1-2*02", "IGHV3-48*01", "IGHV3-48*03"]
            .iter()
            .map(|name| name.to_string())
            .collect();
        assert_eq!(
            exempt_message(&alleles, &EXACT),
            "--min-ratio and --min-full-ratio are not applied to 3 allele(s) listed, by name or by gene, in the table of --allele-thresholds: IGHV1-2*02, IGHV3-48*01, IGHV3-48*03"
        );
        // Many alleles are counted, not listed.
        let many: BTreeSet<String> = (1..=11).map(|n| format!("IGHV1-2*{n:02}")).collect();
        let message = exempt_message(&many, &EXACT);
        assert!(message.contains("11 allele(s)"), "{message}");
        assert!(message.ends_with("IGHV1-2*08, 3 more"), "{message}");
    }

    fn lost() -> BTreeMap<String, BTreeSet<String>> {
        let mut lost: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
        for donor in ["D1", "D2"] {
            lost.entry("IGHV1-2*02".to_string())
                .or_default()
                .insert(donor.to_string());
        }
        lost.entry("IGHV3-48*01".to_string())
            .or_default()
            .insert("D7".to_string());
        lost
    }

    #[test]
    fn an_allele_lost_at_the_neighbouring_bases_is_said_with_its_number_of_donors() {
        let thresholds = CountThresholds::same(5, 0.1);
        assert_eq!(
            lost_message(&lost(), &thresholds, &EXACT),
            "3 time(s) an allele passes --min-count 5 and --min-ratio 0.1 in a donor but is not reported: its reads disagree on the bases next to it, and no version of them passes --min-full-count 5 and --min-full-ratio 0.1. Lower these two to report such alleles (allele and number of donors: IGHV1-2*02 in 2, IGHV3-48*01 in 1)"
        );
    }

    /// The search is shared: every message names the options of the
    /// command that was run, and no option that command does not have.
    /// (Inside `discover dgenes` the thresholds were said under
    /// `--min-count` and `--min-ratio`, which mean something else there.)
    #[test]
    fn the_thresholds_are_said_under_the_options_of_the_command_that_was_run() {
        let same = CountThresholds::same(5, 0.1);
        assert_eq!(
            EXACT.in_force(&same),
            "--min-count 5, --min-ratio 0.1; the same for flank versions"
        );
        let own = CountThresholds::new(5, 0.1, Some(2), Some(0.3)).unwrap();
        assert_eq!(
            EXACT.in_force(&own),
            "--min-count 5, --min-ratio 0.1; for flank versions --min-full-count 2, --min-full-ratio 0.3"
        );
        // One option, and no threshold on the ratio.
        let one = CountThresholds::same(50, 0.0);
        assert_eq!(
            ONE.in_force(&one),
            "--train-min-count 50; the same for flank versions"
        );
        let said = lost_message(&lost(), &one, &ONE);
        assert_eq!(
            said,
            "3 time(s) an allele passes --train-min-count 50 in a donor but is not reported: its reads disagree on the bases next to it, and no version of them passes --train-min-count 50. Lower --train-min-count to report such alleles (allele and number of donors: IGHV1-2*02 in 2, IGHV3-48*01 in 1)"
        );
        for other in [
            "--min-count",
            "--min-ratio",
            "--min-full",
            "--allele-thresholds",
        ] {
            assert!(!said.contains(other), "{said}");
            assert!(!ONE.in_force(&one).contains(other));
        }
        // A threshold that no option sets is said in words.
        let ratio = CountThresholds::same(50, 0.25);
        assert_eq!(
            ONE.in_force(&ratio),
            "--train-min-count 50, a ratio of at least 0.25; the same for flank versions"
        );
        let alleles: BTreeSet<String> = ["IGHD1-1*01".to_string()].into_iter().collect();
        assert_eq!(
            exempt_message(&alleles, &ONE),
            "The thresholds on the ratios are not applied to 1 allele(s) listed, by name or by gene, in the table of thresholds of their own: IGHD1-1*01"
        );
    }
}
