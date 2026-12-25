//! The tables written beside the merged reads: where they are written,
//! their columns, and what they hold, made from what was counted.

use std::path::{Path, PathBuf};

use crate::error::Result;
use crate::frame::{round_digits, Column, Frame};
use crate::pairs::laid::LaidOut;
use crate::pairs::outcome::REASONS;
use crate::pairs::quality;
use crate::pairs::settings::LOWEST_PERCENT;
use crate::pairs::Settings;

use super::summary::{
    bases_in, means_in, quantile_in, AtCycle, AtLength, AtPosition, OfRead, SampledPair, Summary,
};

/// The settings of a run as a table: `setting`, the name of the option,
/// and its `value`, empty for a limit that is not set. It says what
/// the other tables were counted with.
pub fn settings_table(settings: &Settings) -> Result<Frame> {
    let named = settings.named();
    Frame::from_columns([
        (
            "setting",
            Column::from_strings(named.iter().map(|(name, _)| *name)),
        ),
        (
            "value",
            Column::from_strings(named.iter().map(|(_, value)| value.clone())),
        ),
    ])
}

/// The table of what `--min-quality` would merge goes up to this
/// quality: the highest that is written for a merged base.
pub const HIGHEST_MIN_QUALITY: usize = 42;

/// The columns of the table of sampled pairs.
pub const SAMPLED_COLUMNS: [&str; 13] = [
    "differences",
    "read",
    "outcome",
    "left_out_because",
    "overlap",
    "forward_overlap_start",
    "reverse_overlap_start",
    "forward_bases",
    "forward_qualities",
    "reverse_bases",
    "reverse_qualities",
    "merged_bases",
    "merged_qualities",
];

/// Quality characters as numbers with blanks between: `38 38 12`.
fn qualities_in_numbers(quality: &[u8]) -> String {
    let numbers: Vec<String> = quality
        .iter()
        .map(|character| quality::of(*character).to_string())
        .collect();
    numbers.join(" ")
}

/// What the table of the two reads says of one read at a cycle; the
/// names follow `forward_` or `reverse_`.
const OF_READ_COLUMNS: [&str; 12] = [
    "reads",
    "quality_mean",
    "quality_p10",
    "quality_p25",
    "quality_median",
    "quality_p75",
    "quality_p90",
    "read_twice",
    "differing",
    "differing_kept",
    "differing_lost",
    "differing_quality_mean",
];

/// The columns of the table of the two reads by cycle: `cycle`, then
/// [`OF_READ_COLUMNS`] for the forward read and for the reverse read.
pub fn reads_columns() -> Vec<String> {
    std::iter::once("read_position".to_string())
        .chain(["forward", "reverse"].into_iter().flat_map(|read| {
            OF_READ_COLUMNS
                .into_iter()
                .map(move |name| format!("{read}_{name}"))
        }))
        .collect()
}

/// The columns of the table of bases by their place in the merged read.
pub const POSITION_COLUMNS: [&str; 10] = [
    "position",
    "reads",
    "read_twice",
    "quality_mean",
    "quality_p10",
    "quality_p25",
    "quality_median",
    "quality_p75",
    "quality_p90",
    "error_probability",
];

/// The columns of the table of pairs by length of the merged read.
pub const LENGTH_COLUMNS: [&str; 8] = [
    "merged_length",
    "merged",
    "not_merged_for_differences",
    "overlap_mean",
    "differences_mean",
    "without_differences",
    "expected_errors_mean",
    "expected_errors_at_most_1",
];

/// Where the tables of a run are written: the name of the output
/// followed by an ending.
pub struct Tables {
    /// `.pairs.tsv`: what became of the pairs.
    pub pairs: PathBuf,
    /// `.settings.tsv`: the settings the pairs were merged with.
    pub settings: PathBuf,
    /// `.lengths.tsv`: the pairs by length of the merged read.
    pub lengths: PathBuf,
    /// `.qualities.tsv`: the qualities of the merged reads, base by base.
    pub qualities: PathBuf,
    /// `.two-reads.tsv`: the qualities of the two reads by cycle, and
    /// where they differ.
    pub two_reads: PathBuf,
    /// `.identities.tsv`: the pairs by how much of the overlap agrees.
    pub identities: PathBuf,
    /// `.overlaps.tsv`: the pairs by the length of the overlap.
    pub overlaps: PathBuf,
    /// `.lowest-qualities.tsv`: the pairs by the lowest quality of a
    /// base of the merged read.
    pub lowest_qualities: PathBuf,
    /// `.differences.tsv`: the pairs by the number of differing bases.
    pub differences: PathBuf,
    /// `.sampled-pairs.tsv`: a few pairs with both reads, for every
    /// number of differing bases.
    pub sampled_pairs: PathBuf,
}

pub fn table_paths(output: &Path) -> Tables {
    let with = |ending: &str| {
        let mut path = output.as_os_str().to_os_string();
        path.push(ending);
        PathBuf::from(path)
    };
    Tables {
        pairs: with(".pairs.tsv"),
        settings: with(".settings.tsv"),
        lengths: with(".lengths.tsv"),
        qualities: with(".qualities.tsv"),
        two_reads: with(".two-reads.tsv"),
        identities: with(".identities.tsv"),
        overlaps: with(".overlaps.tsv"),
        lowest_qualities: with(".lowest-qualities.tsv"),
        differences: with(".differences.tsv"),
        sampled_pairs: with(".sampled-pairs.tsv"),
    }
}

impl Summary {
    /// What became of the pairs, as a table: `outcome`, `pairs`, `share`.
    pub fn outcomes_table(&self) -> Result<Frame> {
        let mut rows = vec![("merged", self.merged())];
        for reason in &REASONS {
            let count = self.by_outcome[reason.index()];
            if count > 0 {
                rows.push((reason.in_words(), count));
            }
        }
        Frame::from_columns([
            (
                "outcome",
                Column::from_strings(rows.iter().map(|(outcome, _)| *outcome)),
            ),
            (
                "pairs",
                Column::from_ints(rows.iter().map(|(_, pairs)| *pairs as i64)),
            ),
            (
                "share",
                Column::from_floats(
                    rows.iter().map(|(_, pairs)| {
                        round_digits(*pairs as f64 / self.pairs.max(1) as f64, 4)
                    }),
                ),
            ),
        ])
    }

    /// The qualities of the merged reads, base by base
    /// ([`POSITION_COLUMNS`]): one row for every place up to the end of
    /// the longest merged read.
    pub fn qualities_table(&self) -> Result<Frame> {
        let places = &self.by_position;
        let ints = |of: &dyn Fn(&AtPosition) -> usize| {
            Column::from_ints(places.iter().map(|at| of(at) as i64))
        };
        Frame::from_columns([
            (
                "position",
                Column::from_ints((1..=places.len()).map(|place| place as i64)),
            ),
            ("reads", ints(&|at| at.reads())),
            ("read_twice", ints(&|at| at.read_twice)),
            (
                "quality_mean",
                Column::from_floats(places.iter().map(|at| round_digits(at.means().0, 2))),
            ),
            ("quality_p10", ints(&|at| at.quantile(0.1))),
            ("quality_p25", ints(&|at| at.quantile(0.25))),
            ("quality_median", ints(&|at| at.quantile(0.5))),
            ("quality_p75", ints(&|at| at.quantile(0.75))),
            ("quality_p90", ints(&|at| at.quantile(0.9))),
            (
                "error_probability",
                Column::from_floats(places.iter().map(|at| round_digits(at.means().1, 6))),
            ),
        ])
    }

    /// The two reads by cycle ([`reads_columns`]): one row for every
    /// cycle up to the last base of the longest read. The qualities of
    /// a read are empty where it has no base, and the mean quality of
    /// its differing bases where none differs.
    pub fn reads_table(&self) -> Result<Frame> {
        let cycles = &self.by_cycle;
        let mut columns = vec![Column::from_ints(
            (1..=cycles.len()).map(|cycle| cycle as i64),
        )];
        let reads: [&dyn Fn(&AtCycle) -> &OfRead; 2] = [&|at| &at.forward, &|at| &at.reverse];
        for of in reads {
            let ints = |count: &dyn Fn(&OfRead) -> usize| {
                Column::from_ints(cycles.iter().map(|at| count(of(at)) as i64))
            };
            let quantile = |share: f64| {
                Column::Int(
                    cycles
                        .iter()
                        .map(|at| {
                            let counts = &of(at).qualities;
                            (bases_in(counts) > 0).then(|| quantile_in(counts, share) as i64)
                        })
                        .collect(),
                )
            };
            columns.push(ints(&|read| bases_in(&read.qualities)));
            columns.push(Column::Float(
                cycles
                    .iter()
                    .map(|at| {
                        let counts = &of(at).qualities;
                        (bases_in(counts) > 0).then(|| round_digits(means_in(counts).0, 2))
                    })
                    .collect(),
            ));
            for share in [0.1, 0.25, 0.5, 0.75, 0.9] {
                columns.push(quantile(share));
            }
            columns.push(ints(&|read| read.read_twice));
            columns.push(ints(&|read| read.differing));
            columns.push(ints(&|read| read.kept));
            columns.push(ints(&|read| read.lost));
            columns.push(Column::Float(
                cycles
                    .iter()
                    .map(|at| {
                        let read = of(at);
                        (read.differing > 0).then(|| {
                            round_digits(read.differing_quality as f64 / read.differing as f64, 2)
                        })
                    })
                    .collect(),
            ));
        }
        Frame::from_columns(reads_columns().into_iter().zip(columns))
    }

    /// The pairs that overlap by the number of bases on which their
    /// reads differ: `differences`, the pairs `merged`, and those
    /// `not_merged_for_differences`. One row for every number that
    /// occurs.
    pub fn differences_table(&self) -> Result<Frame> {
        let rows: Vec<(usize, usize, usize)> = self
            .by_differences
            .iter()
            .enumerate()
            .filter(|(_, (merged, differing))| merged + differing > 0)
            .map(|(differences, (merged, differing))| (differences, *merged, *differing))
            .collect();
        Frame::from_columns([
            (
                "differences",
                Column::from_ints(rows.iter().map(|row| row.0 as i64)),
            ),
            (
                "merged",
                Column::from_ints(rows.iter().map(|row| row.1 as i64)),
            ),
            (
                "not_merged_for_differences",
                Column::from_ints(rows.iter().map(|row| row.2 as i64)),
            ),
        ])
    }

    /// The pairs kept as examples ([`SAMPLED_COLUMNS`]), by the number
    /// of bases on which their reads differ and then by their key. The
    /// reverse read is written turned around, so that the three reads
    /// of a row run the same way; qualities are numbers with blanks
    /// between. The places where the overlap starts count from 1.
    pub fn sampled_table(&self) -> Result<Frame> {
        let mut pairs: Vec<&SampledPair> = self.sampled.iter().flatten().collect();
        pairs.sort_by_key(|pair| (pair.placed.differences, pair.key));
        let ints = |of: &dyn Fn(&SampledPair) -> usize| {
            Column::from_ints(pairs.iter().map(|pair| of(pair) as i64))
        };
        let bases = |of: &dyn Fn(&LaidOut) -> &Vec<u8>| {
            Column::from_strings(
                pairs
                    .iter()
                    .map(|pair| String::from_utf8_lossy(of(&pair.reads)).into_owned()),
            )
        };
        let qualities = |of: &dyn Fn(&LaidOut) -> &Vec<u8>| {
            Column::from_strings(
                pairs
                    .iter()
                    .map(|pair| qualities_in_numbers(of(&pair.reads))),
            )
        };
        let columns = [
            ints(&|pair| pair.placed.differences),
            Column::from_strings(pairs.iter().map(|pair| pair.name.clone())),
            Column::from_strings(pairs.iter().map(|pair| pair.outcome.to_string())),
            Column::from_strings(pairs.iter().map(|pair| pair.left_out_because.clone())),
            ints(&|pair| pair.placed.overlap),
            ints(&|pair| pair.placed.forward_start + 1),
            ints(&|pair| pair.placed.reverse_start + 1),
            bases(&|reads| &reads.forward),
            qualities(&|reads| &reads.forward_quality),
            bases(&|reads| &reads.reverse),
            qualities(&|reads| &reads.reverse_quality),
            bases(&|reads| &reads.merged),
            qualities(&|reads| &reads.merged_quality),
        ];
        Frame::from_columns(SAMPLED_COLUMNS.into_iter().zip(columns))
    }

    /// The pairs that overlap by the length of the overlap: `overlap`,
    /// the pairs `merged`, and those `not_merged_for_differences`. One
    /// row for every length that occurs.
    pub fn overlaps_table(&self) -> Result<Frame> {
        let count = |counts: &[usize], at: usize| counts.get(at).copied().unwrap_or(0);
        let longest = self.overlaps.len().max(self.overlaps_differing.len());
        let rows: Vec<(usize, usize, usize)> = (0..longest)
            .map(|at| {
                (
                    at,
                    count(&self.overlaps, at),
                    count(&self.overlaps_differing, at),
                )
            })
            .filter(|(_, merged, differing)| merged + differing > 0)
            .collect();
        Frame::from_columns([
            (
                "overlap",
                Column::from_ints(rows.iter().map(|(overlap, _, _)| *overlap as i64)),
            ),
            (
                "merged",
                Column::from_ints(rows.iter().map(|(_, merged, _)| *merged as i64)),
            ),
            (
                "not_merged_for_differences",
                Column::from_ints(rows.iter().map(|(_, _, differing)| *differing as i64)),
            ),
        ])
    }

    /// The pairs that overlap, by how much of the overlap agrees:
    /// `min_identity`; the `pairs`, merged or left out for their
    /// differences, that agree on at least that share; those of them
    /// that were `merged`; the pairs that `would_merge` with that share
    /// as `--min-identity` and no limit on the number of differences,
    /// the other settings as they are; and the `share` of all pairs
    /// that would merge. `would_merge` is asked of every pair anew: it
    /// is below `pairs` where a limit on the merged read leaves pairs
    /// out, or where more than one overlap of a pair keeps that share.
    ///
    /// One row for every whole per cent from 1.00 down to the lowest
    /// share that can be asked for with the shortest overlap of the run
    /// ([`Summary::lowest_identity`]); what a share that is not accepted
    /// would merge is not said.
    pub fn identities_table(&self) -> Result<Frame> {
        let of = |counts: &[usize], below: usize| counts.get(below).copied().unwrap_or(0);
        let rows = 0..(101 - self.lowest_identity.clamp(LOWEST_PERCENT, 101));
        Frame::from_columns([
            (
                "min_identity",
                Column::from_floats(
                    rows.clone()
                        .map(|below| round_digits((100 - below) as f64 / 100.0, 2)),
                ),
            ),
            (
                "pairs",
                Column::from_ints(
                    rows.clone()
                        .map(|below| of(&self.by_identity, below) as i64),
                ),
            ),
            (
                "merged",
                Column::from_ints(
                    rows.clone()
                        .map(|below| of(&self.merged_by_identity, below) as i64),
                ),
            ),
            (
                "would_merge",
                Column::from_ints(
                    rows.clone()
                        .map(|below| of(&self.would_merge_by_identity, below) as i64),
                ),
            ),
            (
                "share",
                Column::from_floats(rows.map(|below| {
                    round_digits(
                        of(&self.would_merge_by_identity, below) as f64 / self.pairs.max(1) as f64,
                        4,
                    )
                })),
            ),
        ])
    }

    /// What `--min-quality` would merge, other settings as they are:
    /// `min_quality` from 0 to [`HIGHEST_MIN_QUALITY`], the `pairs`
    /// whose merged read has no base below it, and their `share` of all
    /// pairs.
    pub fn lowest_qualities_table(&self) -> Result<Frame> {
        // The pairs whose lowest quality is `quality` or more.
        let pairs = |quality: usize| -> usize { self.by_lowest_quality.iter().skip(quality).sum() };
        let rows = 0..=HIGHEST_MIN_QUALITY;
        Frame::from_columns([
            (
                "min_quality",
                Column::from_ints(rows.clone().map(|quality| quality as i64)),
            ),
            (
                "pairs",
                Column::from_ints(rows.clone().map(|quality| pairs(quality) as i64)),
            ),
            (
                "share",
                Column::from_floats(rows.map(|quality| {
                    round_digits(pairs(quality) as f64 / self.pairs.max(1) as f64, 4)
                })),
            ),
        ])
    }

    /// The pairs that overlap by length of the merged read
    /// ([`LENGTH_COLUMNS`]): one row for every length that occurs.
    pub fn lengths_table(&self) -> Result<Frame> {
        let rows: Vec<(usize, &AtLength)> = self
            .by_length
            .iter()
            .enumerate()
            .filter(|(_, at)| at.merged + at.not_merged_for_differences > 0)
            .collect();
        let counts = |of: &dyn Fn(&AtLength) -> usize| {
            Column::from_ints(rows.iter().map(|(_, at)| of(at) as i64))
        };
        // Means over the merged pairs; empty where none was merged.
        let means = |of: &dyn Fn(&AtLength) -> f64, digits: i32| {
            Column::Float(
                rows.iter()
                    .map(|(_, at)| {
                        (at.merged > 0).then(|| round_digits(of(at) / at.merged as f64, digits))
                    })
                    .collect(),
            )
        };
        Frame::from_columns([
            (
                "merged_length",
                Column::from_ints(rows.iter().map(|(length, _)| *length as i64)),
            ),
            ("merged", counts(&|at| at.merged)),
            (
                "not_merged_for_differences",
                counts(&|at| at.not_merged_for_differences),
            ),
            ("overlap_mean", means(&|at| at.overlap as f64, 1)),
            ("differences_mean", means(&|at| at.differences as f64, 2)),
            ("without_differences", counts(&|at| at.without_differences)),
            ("expected_errors_mean", means(&|at| at.expected_errors, 4)),
            (
                "expected_errors_at_most_1",
                counts(&|at| at.at_most_one_expected_error),
            ),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pairs::Merger;

    #[test]
    fn the_tables_have_the_columns_that_are_documented() {
        let summary = Summary::default();
        assert_eq!(summary.qualities_table().unwrap().names(), POSITION_COLUMNS);
        assert_eq!(summary.lengths_table().unwrap().names(), LENGTH_COLUMNS);
        assert_eq!(summary.reads_table().unwrap().names(), reads_columns());
        assert_eq!(reads_columns().len(), 25);
        assert_eq!(
            summary.identities_table().unwrap().names(),
            ["min_identity", "pairs", "merged", "would_merge", "share"]
        );
        assert_eq!(
            summary.overlaps_table().unwrap().names(),
            ["overlap", "merged", "not_merged_for_differences"]
        );
        assert_eq!(
            summary.differences_table().unwrap().names(),
            ["differences", "merged", "not_merged_for_differences"]
        );
        assert_eq!(summary.sampled_table().unwrap().names(), SAMPLED_COLUMNS);
        assert_eq!(
            summary.lowest_qualities_table().unwrap().names(),
            ["min_quality", "pairs", "share"]
        );
        // The settings by the names of their options, as they are typed.
        let settings = settings_table(&Settings::default()).unwrap();
        assert_eq!(settings.names(), ["setting", "value"]);
        let value_of = |name: &str| {
            let at = (0..settings.nrows())
                .find(|row| settings.column("setting").unwrap().get(*row).text() == name)
                .unwrap();
            let cell = settings.column("value").unwrap().get(at);
            if cell.is_missing() {
                String::new()
            } else {
                cell.text()
            }
        };
        assert_eq!(value_of("min-identity"), "0.9");
        assert_eq!(value_of("max-differences"), "");
        assert_eq!(value_of("min-overlap"), "16");
        assert_eq!(value_of("min-quality"), "");
        assert_eq!(value_of("discard-staggered"), "false");
    }

    /// The table of the shares has a row for every share that can be
    /// asked for, and none for a share that the command refuses.
    #[test]
    fn the_table_of_the_shares_ends_at_the_lowest_share_that_is_accepted() {
        let rows_with = |settings: &Settings| {
            let merger = Merger::new(settings);
            let summary = Summary {
                lowest_identity: merger.lowest_percent(),
                ..Summary::default()
            };
            let table = summary.identities_table().unwrap();
            let shares: Vec<String> = (0..table.nrows())
                .map(|row| table.column("min_identity").unwrap().get(row).text())
                .collect();
            (merger.lowest_percent(), shares)
        };
        let (lowest, shares) = rows_with(&Settings::default());
        assert_eq!(shares.len(), 101 - lowest);
        assert_eq!(shares.first().map(String::as_str), Some("1.0"));
        let last: f64 = shares.last().unwrap().parse().unwrap();
        assert_eq!((100.0 * last).round() as usize, lowest);
        // The last row is a share the command accepts; the next lower
        // one it refuses.
        let with = |percent: usize| Settings {
            min_identity: percent as f64 / 100.0,
            ..Settings::default()
        };
        assert_eq!(with(lowest).refusal(), None);
        assert!(with(lowest - 1).refusal().is_some());
        // A shorter overlap leaves fewer shares, a longer one more, and
        // none goes below one half.
        let short = Settings {
            min_overlap: 8,
            ..Settings::default()
        };
        let long = Settings {
            min_overlap: 60,
            ..Settings::default()
        };
        assert!(rows_with(&short).0 > lowest && rows_with(&long).0 < lowest);
        assert!(rows_with(&long).0 >= LOWEST_PERCENT);
        let longest = Settings {
            min_overlap: 1000,
            ..Settings::default()
        };
        assert_eq!(rows_with(&longest).1.len(), 51);
    }
}
