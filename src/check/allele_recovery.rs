//! Which of the held-out alleles a run of `discover alleles` found.
//!
//! The alleles of the cohort are taken out of the database before the
//! run. One of them is found when a row of the result shows its
//! sequence: the name a row was given decides nothing, and neither does
//! the gene it was put under. A reported sequence that is neither in the
//! database nor a held-out allele of the cohort is counted as another
//! new sequence.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::Path;

use crate::columns::{ALLELE_NAME, DB_DISTANCE, SEQUENCE};
use crate::error::{Error, Result};
use crate::frame::{Frame, Value};
use crate::io::fasta::{read_fasta, write_fasta};
use crate::io::tsv::{read_table, ReadOptions};
use crate::seq::GeneType;

/// Gene segment used to select KI targets and BLAST tables.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum GeneKind {
    V,
    D,
    J,
}

impl GeneKind {
    pub fn as_str(self) -> &'static str {
        match self {
            GeneKind::V => "V",
            GeneKind::D => "D",
            GeneKind::J => "J",
        }
    }

    pub fn prefix(self) -> &'static str {
        match self {
            GeneKind::V => "IGHV",
            GeneKind::D => "IGHD",
            GeneKind::J => "IGHJ",
        }
    }

    /// The kind of gene written as everywhere in the program: V, D or J,
    /// in capital or small letters.
    pub fn parse(s: &str) -> Result<Self> {
        Ok(match s.parse::<GeneType>()? {
            GeneType::V => GeneKind::V,
            GeneType::D => GeneKind::D,
            GeneType::J => GeneKind::J,
        })
    }
}

/// Per-gene and overall recovery / false-positive summary.
#[derive(Debug, Clone)]
pub struct RecoveryReport {
    pub gene: GeneKind,
    pub target_alleles: BTreeSet<String>,
    /// Alleles of the cohort that are no targets, because the database
    /// that was searched holds their sequence under another name.
    pub in_database: BTreeSet<String>,
    pub found_targets: BTreeSet<String>,
    pub missing_targets: BTreeSet<String>,
    /// The reported sequences that are not in the database, by the names
    /// the run gave them.
    pub new_sequences: BTreeSet<String>,
    /// Those of them that are no target of the cohort.
    pub false_positives: BTreeSet<String>,
    /// Target count and found count per gene name (an allele named
    /// after two genes, with a slash, counts under both).
    pub per_gene: BTreeMap<String, GeneStats>,
}

#[derive(Debug, Clone)]
pub struct GeneStats {
    pub total_target: usize,
    pub found: usize,
    pub found_alleles: BTreeSet<String>,
    pub missing_alleles: BTreeSet<String>,
}

impl RecoveryReport {
    pub fn unique_target_count(&self) -> usize {
        self.target_alleles.len()
    }

    pub fn unique_found_count(&self) -> usize {
        self.found_targets.len()
    }

    pub fn false_positive_rate(&self) -> f64 {
        let n = self.new_sequences.len();
        if n == 0 {
            0.0
        } else {
            100.0 * self.false_positives.len() as f64 / n as f64
        }
    }

    pub fn all_recovered(&self) -> bool {
        self.missing_targets.is_empty()
    }
}

/// Strip trailing `" Novel"` and surrounding whitespace.
pub fn normalize_allele(name: &str) -> String {
    name.replace(" Novel", "").trim().to_string()
}

/// Gene names before each `*` (handles `/`-joined alleles).
pub fn extract_genes(allele_name: &str) -> BTreeSet<String> {
    let allele_name = normalize_allele(allele_name);
    let mut genes = BTreeSet::new();
    for part in allele_name.split('/') {
        let part = part.trim();
        if let Some(gene) = part.split('*').next() {
            if !gene.is_empty() {
                genes.insert(gene.to_string());
            }
        }
    }
    genes
}

/// KI `_S` (not `_F`) alleles of this gene whose cohort contains `KI`.
pub fn load_ki_target_alleles(alleles_tsv: &Path, gene: GeneKind) -> Result<HashSet<String>> {
    let frame = read_table(
        alleles_tsv,
        &ReadOptions::tsv()
            .text_column("db_name")
            .text_column("cohort"),
    )?;
    let db_names = column_as_strings(&frame, "db_name")?;
    let cohorts = column_as_strings(&frame, "cohort")?;
    let prefix = gene.prefix();
    let mut out = HashSet::new();
    for (db_name, cohort) in db_names.iter().zip(cohorts.iter()) {
        let (Some(db_name), Some(cohort)) = (db_name.as_deref(), cohort.as_deref()) else {
            continue;
        };
        if db_name.starts_with(prefix)
            && db_name.contains("_S")
            && !db_name.contains("_F")
            && cohort.contains("KI")
        {
            out.insert(normalize_allele(db_name));
        }
    }
    Ok(out)
}

/// The held-out alleles a run has to find.
#[derive(Debug, Clone, Default)]
pub struct TargetAlleles {
    pub names: BTreeSet<String>,
    /// The same names by gene.
    pub by_gene: BTreeMap<String, BTreeSet<String>>,
    /// Alleles of the cohort whose sequence stands in the database that
    /// is searched under another name as well. They are not held out of
    /// it: finding them is no discovery, and they are no targets.
    pub in_database: BTreeSet<String>,
}

/// KI targets present in both `alleles.tsv` and the target FASTA, whose
/// sequences are not in the FASTA file `database` that is searched.
pub fn load_target_alleles(
    database: &Path,
    fasta_path: &Path,
    alleles_tsv: &Path,
    gene: GeneKind,
) -> Result<TargetAlleles> {
    let ki = load_ki_target_alleles(alleles_tsv, gene)?;
    let searched: HashSet<String> = read_fasta(database)?
        .into_iter()
        .map(|record| record.sequence.to_ascii_uppercase())
        .collect();
    let mut targets = TargetAlleles::default();
    for record in read_fasta(fasta_path)? {
        let allele_name = normalize_allele(record.allele_name());
        if !ki.contains(&allele_name) {
            continue;
        }
        if searched.contains(&record.sequence.to_ascii_uppercase()) {
            targets.in_database.insert(allele_name);
            continue;
        }
        let genes = extract_genes(&allele_name);
        if genes.is_empty() {
            continue;
        }
        for g in genes {
            targets
                .by_gene
                .entry(g)
                .or_default()
                .insert(allele_name.clone());
        }
        targets.names.insert(allele_name);
    }
    Ok(targets)
}

/// Compare a table of `discover alleles` (or of `discover dgenes`) with
/// the held-out alleles of the cohort, sequence by sequence. `database`
/// is the FASTA file the run searched with.
pub fn analyze_discovery_results(
    table: &Path,
    database: &Path,
    target_fasta: &Path,
    alleles_tsv: &Path,
    gene: GeneKind,
) -> Result<RecoveryReport> {
    let TargetAlleles {
        names: target_alleles,
        by_gene: target_genes,
        in_database,
    } = load_target_alleles(database, target_fasta, alleles_tsv, gene)?;
    // The targets by their sequence. Two names for one sequence are
    // found together.
    let mut targets_with: HashMap<String, BTreeSet<String>> = HashMap::new();
    for record in read_fasta(target_fasta)? {
        let name = normalize_allele(record.allele_name());
        if target_alleles.contains(&name) {
            targets_with
                .entry(record.sequence.to_ascii_uppercase())
                .or_default()
                .insert(name);
        }
    }

    let frame = read_table(
        table,
        &ReadOptions {
            delimiter: None,
            text_columns: vec![ALLELE_NAME.into(), SEQUENCE.into()],
            ..ReadOptions::default()
        },
    )?;
    for column in [ALLELE_NAME, SEQUENCE, DB_DISTANCE] {
        if !frame.has_column(column) {
            return Err(Error::invalid(format!(
                "{}: the column '{column}' is missing. The check reads the table written by `discover alleles` or `discover dgenes`",
                table.display()
            )));
        }
    }
    let names = column_as_strings(&frame, ALLELE_NAME)?;
    let sequences = column_as_strings(&frame, SEQUENCE)?;
    let known: Vec<bool> = frame
        .column(DB_DISTANCE)?
        .iter()
        .map(|distance| distance.as_f64() == Some(0.0))
        .collect();

    let mut found_targets = BTreeSet::new();
    let mut new_sequences = BTreeSet::new();
    let mut false_positives = BTreeSet::new();
    for row in 0..frame.nrows() {
        // A row without a sequence shows nothing (flanks not cut off).
        let (Some(name), Some(sequence)) = (names[row].as_deref(), sequences[row].as_deref())
        else {
            continue;
        };
        if sequence.is_empty() {
            continue;
        }
        let name = normalize_allele(name);
        match targets_with.get(&sequence.to_ascii_uppercase()) {
            Some(targets) => {
                found_targets.extend(targets.iter().cloned());
                new_sequences.insert(name);
            }
            None if known[row] => {}
            None => {
                new_sequences.insert(name.clone());
                false_positives.insert(name);
            }
        }
    }

    let mut per_gene = BTreeMap::new();
    for (gene_name, alleles) in &target_genes {
        let found_alleles: BTreeSet<String> = alleles
            .iter()
            .filter(|a| found_targets.contains(*a))
            .cloned()
            .collect();
        let missing_alleles: BTreeSet<String> = alleles
            .iter()
            .filter(|a| !found_targets.contains(*a))
            .cloned()
            .collect();
        per_gene.insert(
            gene_name.clone(),
            GeneStats {
                total_target: alleles.len(),
                found: found_alleles.len(),
                found_alleles,
                missing_alleles,
            },
        );
    }

    let missing_targets: BTreeSet<String> =
        target_alleles.difference(&found_targets).cloned().collect();

    Ok(RecoveryReport {
        gene,
        target_alleles,
        in_database,
        found_targets,
        missing_targets,
        new_sequences,
        false_positives,
        per_gene,
    })
}

/// The report of one gene segment, to be read by a person.
pub fn format_report(report: &RecoveryReport) -> String {
    use std::fmt::Write;
    let mut out = String::new();
    let _ = writeln!(out, "{}", "=".repeat(80));
    let _ = writeln!(out, "Target Allele Recovery Report (per gene)");
    let _ = writeln!(out, "{}", "=".repeat(80));
    let _ = writeln!(
        out,
        "{:<20} {:>12} {:>15} {:>10}",
        "Gene", "Total Target", "Found", "Recovery %"
    );
    let _ = writeln!(out, "{}", "-".repeat(80));

    let mut total_target = 0usize;
    let mut total_found = 0usize;
    for (gene, stats) in &report.per_gene {
        let recovery = if stats.total_target == 0 {
            0.0
        } else {
            100.0 * stats.found as f64 / stats.total_target as f64
        };
        total_target += stats.total_target;
        total_found += stats.found;
        let _ = writeln!(
            out,
            "{:<20} {:>12} {:>15} {:>9.1}%",
            gene, stats.total_target, stats.found, recovery
        );
    }
    let overall = if total_target == 0 {
        0.0
    } else {
        100.0 * total_found as f64 / total_target as f64
    };
    let _ = writeln!(out, "{}", "-".repeat(80));
    let _ = writeln!(
        out,
        "{:<20} {:>12} {:>15} {:>9.1}%",
        "TOTAL", total_target, total_found, overall
    );
    let _ = writeln!(out, "{}", "=".repeat(80));
    if !report.in_database.is_empty() {
        let _ = writeln!(
            out,
            "No targets, because the database that was searched holds their sequence under\nanother name: {}",
            Vec::from_iter(report.in_database.iter().map(String::as_str)).join(", ")
        );
    }

    let fp_pct = report.false_positive_rate();
    let _ = writeln!(out);
    let _ = writeln!(out, "{}", "=".repeat(80));
    let _ = writeln!(out, "NEW SEQUENCES THAT ARE NO TARGETS");
    let _ = writeln!(out, "{}", "=".repeat(80));
    let _ = writeln!(
        out,
        "New sequences reported:              {}",
        report.new_sequences.len()
    );
    let _ = writeln!(
        out,
        "Target alleles found:                {}",
        report.found_targets.len()
    );
    let _ = writeln!(
        out,
        "Other new sequences (no targets):    {}",
        report.false_positives.len()
    );
    let _ = writeln!(out, "Share of the new sequences:          {fp_pct:.1}%");
    if fp_pct > 50.0 {
        let _ = writeln!(out);
        let _ = writeln!(
            out,
            "⚠ WARNING: most new sequences are no targets ({fp_pct:.1}%)"
        );
        let _ = writeln!(
            out,
            "  The thresholds may be too relaxed. Some of these sequences may be real alleles nobody knows yet."
        );
    } else if fp_pct > 20.0 {
        let _ = writeln!(out);
        let _ = writeln!(
            out,
            "⚠ NOTE: a sizeable share of the new sequences are no targets ({fp_pct:.1}%)"
        );
        let _ = writeln!(out, "  Some of them may be real alleles nobody knows yet.");
    } else {
        let _ = writeln!(out);
        let _ = writeln!(out, "✓ Few new sequences that are no targets.");
    }
    let _ = writeln!(out, "{}", "=".repeat(80));

    let _ = writeln!(out);
    let _ = writeln!(out, "{}", "=".repeat(80));
    let _ = writeln!(out, "Missing Alleles (genes with < 100% recovery)");
    let _ = writeln!(out, "{}", "=".repeat(80));
    let mut has_missing = false;
    for (gene, stats) in &report.per_gene {
        if stats.found < stats.total_target {
            has_missing = true;
            let _ = writeln!(
                out,
                "\n{gene} ({}/{} found, {} missing):",
                stats.found,
                stats.total_target,
                stats.missing_alleles.len()
            );
            for allele in &stats.missing_alleles {
                let _ = writeln!(out, "  - {allele}");
            }
        }
    }
    if !has_missing {
        let _ = writeln!(out);
        let _ = writeln!(out, "All target alleles were found!");
    }
    let _ = writeln!(out, "{}", "=".repeat(80));

    if !report.false_positives.is_empty() {
        let _ = writeln!(out);
        let _ = writeln!(out, "{}", "=".repeat(80));
        let _ = writeln!(
            out,
            "Other new sequences (no targets of the cohort), {} total:",
            report.false_positives.len()
        );
        let _ = writeln!(out, "{}", "=".repeat(80));
        for allele in &report.false_positives {
            let _ = writeln!(out, "  - {allele}");
        }
        let _ = writeln!(out, "{}", "=".repeat(80));
    }
    out
}

fn column_as_strings(frame: &Frame, name: &str) -> Result<Vec<Option<String>>> {
    let column = frame.column(name)?;
    if let Some(strs) = column.as_strs() {
        return Ok(strs.to_vec());
    }
    Ok(column
        .iter()
        .map(|v| match v {
            Value::Missing => None,
            other => Some(other.text()),
        })
        .collect())
}

/// Split a combined FASTA into origin (no `_S`) and target (has `_S`).
pub fn split_fasta_by_s_suffix(
    input: &Path,
    origin_out: &Path,
    target_out: &Path,
) -> Result<(usize, usize)> {
    let records = read_fasta(input)?;
    let mut origin: Vec<(&str, &str)> = Vec::new();
    let mut target: Vec<(&str, &str)> = Vec::new();
    for record in &records {
        if record.allele_name().contains("_S") {
            target.push((&record.description, &record.sequence));
        } else {
            origin.push((&record.description, &record.sequence));
        }
    }
    let origin_n = origin.len();
    let target_n = target.len();
    write_fasta(
        origin_out,
        origin,
        Some(crate::io::fasta::DEFAULT_LINE_WIDTH),
    )?;
    write_fasta(
        target_out,
        target,
        Some(crate::io::fasta::DEFAULT_LINE_WIDTH),
    )?;
    Ok((origin_n, target_n))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalize_strips_novel() {
        assert_eq!(
            normalize_allele("IGHV3-23*04_S7240 Novel"),
            "IGHV3-23*04_S7240"
        );
    }

    /// A check folder in small: the held-out alleles, the table of
    /// alleles and a result table with `rows` (name, sequence, distance).
    fn scored(rows: &[(&str, &str, &str)]) -> RecoveryReport {
        let dir = tempfile::tempdir().unwrap();
        let path = |name: &str| dir.path().join(name);
        std::fs::write(
            path("target.fasta"),
            ">IGHV1-1*01_S1234\nACGTACGA\n>IGHV1-2*01_S9999\nTTTTCCCC\n>IGHV1-3*01_S0001\nGGGGAAAA\n>IGHV1-4*01_S0004\nCCCCAAAA\n",
        )
        .unwrap();
        // One allele of the cohort is in the database under another name.
        std::fs::write(
            path("database.fasta"),
            ">IGHV1-1*01\nACGTACGT\n>IGHV1-4*01\nccccaaaa\n",
        )
        .unwrap();
        std::fs::write(
            path("alleles.tsv"),
            "db_name\tcohort\nIGHV1-1*01_S1234\tKI\nIGHV1-2*01_S9999\tKI\nIGHV1-3*01_S0001\tother\nIGHV1-4*01_S0004\tKI\n",
        )
        .unwrap();
        let mut table = String::from("allele_name\tsequence\tdb_distance\n");
        for (name, sequence, distance) in rows {
            table.push_str(&format!("{name}\t{sequence}\t{distance}\n"));
        }
        std::fs::write(path("found.tsv"), table).unwrap();
        analyze_discovery_results(
            &path("found.tsv"),
            &path("database.fasta"),
            &path("target.fasta"),
            &path("alleles.tsv"),
            GeneKind::V,
        )
        .unwrap()
    }

    fn names(set: &BTreeSet<String>) -> Vec<&str> {
        set.iter().map(String::as_str).collect()
    }

    #[test]
    fn a_target_is_found_by_its_sequence_whatever_the_row_is_called() {
        let report = scored(&[
            // The sequence of a target under the name of another gene.
            ("IGHV1-9*02_S7777", "acgtacga", "1"),
            // The digits of a target on another sequence: not that target.
            ("IGHV1-2*01_S9999", "TTTTCCCG", "1"),
            // A database allele, and a row without a sequence.
            ("IGHV1-1*01", "ACGTACGT", "0"),
            ("IGHV1-1*01_untrimmed", "", ""),
            // A held-out allele of another cohort is no target here.
            ("IGHV1-3*01_S0001", "GGGGAAAA", "1"),
            // An allele of the cohort that was not held out: the run
            // knew its sequence, and shows nothing by reporting it.
            ("IGHV1-4*01", "CCCCAAAA", "0"),
        ]);
        assert_eq!(names(&report.in_database), ["IGHV1-4*01_S0004"]);
        assert_eq!(report.unique_target_count(), 2);
        assert!(format_report(&report).contains("another name: IGHV1-4*01_S0004"));
        assert_eq!(names(&report.found_targets), ["IGHV1-1*01_S1234"]);
        assert_eq!(names(&report.missing_targets), ["IGHV1-2*01_S9999"]);
        assert_eq!(
            names(&report.new_sequences),
            ["IGHV1-2*01_S9999", "IGHV1-3*01_S0001", "IGHV1-9*02_S7777"]
        );
        assert_eq!(
            names(&report.false_positives),
            ["IGHV1-2*01_S9999", "IGHV1-3*01_S0001"]
        );
        assert!(!report.all_recovered());
    }

    #[test]
    fn extract_genes_handles_slash() {
        let genes = extract_genes("IGHD4-17*01/IGHD4-4*01_S0251");
        assert!(genes.contains("IGHD4-17"));
        assert!(genes.contains("IGHD4-4"));
    }
}
