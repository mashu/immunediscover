//! Detect alleles that pass allele-level abundance but lose every
//! extension variant to `full_count` / `full_ratio`.
//!
//! That pattern appears when a germline sequence has enough total reads
//! (`count`) yet no single extension context reaches `-c` / `-f` — the
//! support is split across flanks (KI: `IGHV1-46*01_S9407`).

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use super::thresholds::passing_as_they_are;
use super::ALLELE_KEY;
use crate::columns::counts::CountThresholds;
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::io::path::always_gz;
use crate::io::tsv::write_tsv_gz;
use crate::logging::counted;
use crate::{info, warn};

/// One allele whose total support clears `-c`/`-f` but every extension
/// fails the same cut on `full_count` / `full_ratio`.
#[derive(Debug, Clone)]
pub struct FlankSplitAllele {
    pub well: String,
    pub donor: String,
    pub gene: String,
    pub sseqid: String,
    pub count: i64,
    pub ratio: f64,
    pub best_full_count: i64,
    pub best_full_ratio: f64,
    pub n_variants: usize,
    /// Why the best extension still fails: `full_count`, `full_ratio`, or both.
    pub reason: String,
}

/// Sequences that pass the thresholds on all their reads but of which no
/// flank version passes the thresholds on its own reads.
pub fn find_flank_split_alleles(
    clusters: &Frame,
    thresholds: &CountThresholds,
) -> Result<Vec<FlankSplitAllele>> {
    let wells = clusters.written("well")?;
    let donors = clusters.written("donor")?;
    let genes = clusters.written("gene")?;
    let subjects = clusters.written("sseqid")?;
    let full_count = clusters
        .ints("full_count")?
        .into_iter()
        .map(|v| v.unwrap_or(0))
        .collect::<Vec<_>>();
    let full_ratio = clusters
        .floats("full_ratio")?
        .into_iter()
        .map(|v| v.unwrap_or(0.0))
        .collect::<Vec<_>>();
    let count = clusters
        .ints("count")?
        .into_iter()
        .map(|v| v.unwrap_or(0))
        .collect::<Vec<_>>();
    let ratio = clusters
        .floats("ratio")?
        .into_iter()
        .map(|v| v.unwrap_or(0.0))
        .collect::<Vec<_>>();

    let reported_as_they_are = passing_as_they_are(clusters)?;
    let reported = |row: usize| reported_as_they_are.as_ref().is_some_and(|rows| rows[row]);

    // (well, donor, gene, allele_key) -> row indices
    let groups = clusters.group_by(&["well", "donor", "gene", ALLELE_KEY])?;
    let mut lost = Vec::new();
    for rows in groups.iter() {
        let first = rows[0];
        let allele_count = count[first];
        let allele_ratio = ratio[first];
        if allele_count < thresholds.min_count || allele_ratio < thresholds.min_ratio {
            continue;
        }
        if rows.iter().any(|&row| reported(row)) {
            continue;
        }
        let best_full_count = rows.iter().map(|&r| full_count[r]).max().unwrap_or(0);
        let best_full_ratio = rows
            .iter()
            .map(|&r| full_ratio[r])
            .fold(f64::NEG_INFINITY, f64::max);
        let fail_count = best_full_count < thresholds.min_full_count;
        let fail_ratio = best_full_ratio < thresholds.min_full_ratio;
        if !fail_count && !fail_ratio {
            continue;
        }
        let reason = match (fail_count, fail_ratio) {
            (true, true) => "full_count+full_ratio",
            (true, false) => "full_count",
            (false, true) => "full_ratio",
            (false, false) => unreachable!(),
        };
        // Prefer the subject id of the best-supported extension.
        let best_row = *rows
            .iter()
            .max_by(|&&a, &&b| {
                full_count[a]
                    .cmp(&full_count[b])
                    .then(full_ratio[a].total_cmp(&full_ratio[b]))
            })
            .unwrap_or(&first);
        lost.push(FlankSplitAllele {
            well: wells[first].clone(),
            donor: donors[first].clone(),
            gene: genes[first].clone(),
            sseqid: subjects[best_row].clone(),
            count: allele_count,
            ratio: allele_ratio,
            best_full_count,
            best_full_ratio,
            n_variants: rows.len(),
            reason: reason.to_string(),
        });
    }
    lost.sort_by(|a, b| {
        a.gene
            .cmp(&b.gene)
            .then(a.donor.cmp(&b.donor))
            .then(b.count.cmp(&a.count))
    });
    Ok(lost)
}

/// What the messages say of one gene: how often it happened, in how many
/// donors and with how many reads, and which alleles it concerns. No
/// donor is named: the messages of a run end up in its log, which is
/// passed on more readily than a result table. The table written beside
/// the result names every donor.
fn gene_line(gene: &str, alleles: &[&FlankSplitAllele]) -> String {
    const NAMED: usize = 6;
    let reads: i64 = alleles.iter().map(|a| a.count).sum();
    let donors: BTreeSet<&str> = alleles.iter().map(|a| a.donor.as_str()).collect();
    let mut donors_of: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
    for allele in alleles {
        donors_of
            .entry(allele.sseqid.as_str())
            .or_default()
            .insert(allele.donor.as_str());
    }
    // The alleles it happened to in most donors first.
    let mut named: Vec<(usize, &str)> = donors_of
        .iter()
        .map(|(name, donors)| (donors.len(), *name))
        .collect();
    named.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(b.1)));
    let mut list: Vec<String> = named
        .iter()
        .take(NAMED)
        .map(|(donors, name)| format!("{name} in {donors}"))
        .collect();
    if named.len() > NAMED {
        list.push(format!("{} more alleles", named.len() - NAMED));
    }
    format!(
        "{gene}: {} in {}, {} in all ({})",
        super::messages::numbered(alleles.len(), "time", "times"),
        super::messages::numbered(donors.len(), "donor", "donors"),
        super::messages::numbered(reads.max(0) as usize, "read", "reads"),
        list.join(", ")
    )
}

/// Log a gene-wise summary and write a sidecar table next to `output`.
///
/// Returns the path written, if any losses were found.
pub fn report_flank_split_losses(
    lost: &[FlankSplitAllele],
    thresholds: &CountThresholds,
    output: &Path,
) -> Result<Option<PathBuf>> {
    if lost.is_empty() {
        return Ok(None);
    }

    let mut by_gene: BTreeMap<&str, Vec<&FlankSplitAllele>> = BTreeMap::new();
    for allele in lost {
        by_gene
            .entry(allele.gene.as_str())
            .or_default()
            .push(allele);
    }

    warn!(
        "{} --min-count {} and --min-ratio {} but {} not reported: {} reads are spread over several versions of the flanks, and no version passes --min-full-count {} and --min-full-ratio {}. Lower these two to report {}",
        if lost.len() == 1 {
            "1 sequence passes".to_string()
        } else {
            format!("{} sequences pass", crate::logging::with_thousands(lost.len()))
        },
        thresholds.min_count,
        format_ratio(thresholds.min_ratio),
        if lost.len() == 1 { "is" } else { "are" },
        if lost.len() == 1 { "its" } else { "their" },
        thresholds.min_full_count,
        format_ratio(thresholds.min_full_ratio),
        if lost.len() == 1 { "it" } else { "them" },
    );
    for (gene, alleles) in &by_gene {
        warn!("  {}", gene_line(gene, alleles));
    }

    let path = flank_split_sidecar(output);
    write_tsv_gz(&path, &flank_split_frame(lost)?)?;
    info!(
        "Each of them is listed with its donor in {} ({})",
        path.display(),
        counted(lost.len(), "row", "rows")
    );
    Ok(Some(path))
}

/// Path of the flank-split sidecar for a discovery output.
pub fn flank_split_sidecar(output: &Path) -> PathBuf {
    sidecar_gz(output, "flank-split")
}

/// Path of the unfiltered (pre-abundance-filter) sidecar.
pub fn unfiltered_sidecar(output: &Path) -> PathBuf {
    sidecar_gz(output, "unfiltered")
}

pub(super) fn sidecar_gz(output: &Path, tag: &str) -> PathBuf {
    let output = always_gz(output);
    let text = output.to_string_lossy();
    let path = if let Some(stem) = text.strip_suffix(".tsv.gz") {
        format!("{stem}.{tag}.tsv.gz")
    } else if let Some(stem) = text.strip_suffix(".gz") {
        format!("{stem}.{tag}.gz")
    } else {
        format!("{text}.{tag}.tsv.gz")
    };
    PathBuf::from(path)
}

fn flank_split_frame(lost: &[FlankSplitAllele]) -> Result<Frame> {
    Frame::from_columns([
        (
            "well",
            Column::from_strings(lost.iter().map(|a| a.well.as_str())),
        ),
        (
            "donor",
            Column::from_strings(lost.iter().map(|a| a.donor.as_str())),
        ),
        (
            "gene",
            Column::from_strings(lost.iter().map(|a| a.gene.as_str())),
        ),
        (
            crate::columns::NEAREST_ALLELE,
            Column::from_strings(lost.iter().map(|a| a.sseqid.as_str())),
        ),
        ("count", Column::from_ints(lost.iter().map(|a| a.count))),
        ("ratio", Column::from_floats(lost.iter().map(|a| a.ratio))),
        (
            "best_full_count",
            Column::from_ints(lost.iter().map(|a| a.best_full_count)),
        ),
        (
            "best_full_ratio",
            Column::from_floats(lost.iter().map(|a| a.best_full_ratio)),
        ),
        (
            "n_variants",
            Column::from_ints(lost.iter().map(|a| a.n_variants as i64)),
        ),
        (
            "reason",
            Column::from_strings(lost.iter().map(|a| a.reason.as_str())),
        ),
    ])
}

fn format_ratio(x: f64) -> String {
    crate::frame::format_float(crate::frame::round_digits(x, 4))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Frame {
        // Allele A: count 24, best full_count 15 (flank-split at -c 18).
        // Allele B: count 30, best full_count 26 (kept).
        // Allele C: count 10 (fails allele-level -c 18).
        Frame::from_columns([
            ("well", Column::from_ints([3, 3, 3, 3, 3])),
            (
                "donor",
                Column::from_strings(["D1", "D1", "D1", "D1", "D1"]),
            ),
            (
                "gene",
                Column::from_strings(["IGHV1-46", "IGHV1-46", "IGHV1-46", "IGHV1-2", "IGHV1-2"]),
            ),
            (
                "sseqid",
                Column::from_strings(["A*01", "A*01", "A*01", "B*01", "C*01"]),
            ),
            (
                ALLELE_KEY,
                Column::from_strings(["seqA", "seqA", "seqA", "seqB", "seqC"]),
            ),
            ("full_count", Column::from_ints([15, 5, 4, 26, 10])),
            (
                "full_ratio",
                Column::from_floats([0.5, 0.17, 0.13, 1.0, 0.3]),
            ),
            ("count", Column::from_ints([24, 24, 24, 30, 10])),
            ("ratio", Column::from_floats([0.8, 0.8, 0.8, 1.0, 0.3])),
        ])
        .unwrap()
    }

    #[test]
    fn detects_allele_with_count_but_weak_extensions() {
        let lost = find_flank_split_alleles(&sample(), &CountThresholds::same(18, 0.083)).unwrap();
        assert_eq!(lost.len(), 1);
        assert_eq!(lost[0].gene, "IGHV1-46");
        assert_eq!(lost[0].count, 24);
        assert_eq!(lost[0].best_full_count, 15);
        assert_eq!(lost[0].n_variants, 3);
        assert_eq!(lost[0].reason, "full_count");
    }

    #[test]
    fn the_message_of_a_gene_names_alleles_and_no_donor() {
        let lost = |donor: &str, allele: &str, count: i64| FlankSplitAllele {
            well: "1".into(),
            donor: donor.into(),
            gene: "IGHV1-45".into(),
            sseqid: allele.into(),
            count,
            ratio: 1.0,
            best_full_count: 9,
            best_full_ratio: 1.0,
            n_variants: 3,
            reason: "full_count".into(),
        };
        let all = [
            lost("DONOR_A", "IGHV1-45*02", 17),
            lost("DONOR_B", "IGHV1-45*03", 19),
            lost("DONOR_C", "IGHV1-45*02", 20),
            lost("DONOR_C", "IGHV1-45*03", 4),
        ];
        let line = gene_line("IGHV1-45", &all.iter().collect::<Vec<_>>());
        assert_eq!(
            line,
            "IGHV1-45: 4 times in 3 donors, 60 reads in all (IGHV1-45*02 in 2, IGHV1-45*03 in 2)"
        );
        assert!(!line.contains("DONOR"));
    }

    #[test]
    fn no_loss_when_threshold_at_best_full_count() {
        let lost = find_flank_split_alleles(&sample(), &CountThresholds::same(15, 0.083)).unwrap();
        assert!(lost.is_empty());
    }

    #[test]
    fn a_lower_threshold_for_flank_versions_keeps_the_split_allele() {
        // 24 reads in all, the best flank version has 15.
        let thresholds = CountThresholds::new(18, 0.083, Some(10), None).unwrap();
        assert!(find_flank_split_alleles(&sample(), &thresholds)
            .unwrap()
            .is_empty());
    }

    #[test]
    fn sidecar_names() {
        assert_eq!(
            flank_split_sidecar(Path::new("out/KI-blast-V.tsv.gz")),
            PathBuf::from("out/KI-blast-V.flank-split.tsv.gz")
        );
        assert_eq!(
            unfiltered_sidecar(Path::new("out/KI-blast-V.tsv")),
            PathBuf::from("out/KI-blast-V.unfiltered.tsv.gz")
        );
    }
}
