//! Counts relative to a reference gene (`--reference-genes`).
//!
//! A reference is named either as a gene (`CTRL9`) or as one allele
//! (`CTRL9*01`). Names are compared exactly: the gene `IGHV3-2` does not
//! match alleles of `IGHV3-23`. A reference is something of the
//! database: a name that no allele of the database can be counted under
//! is refused before the reads are gone through ([`check`]).
//!
//! For every row two ratios are added, taken within the well of the
//! donor ([`add_reference_ratios`]):
//!
//! * `count_<gene>_ratio`: `count` over the reads of the reference in
//!   the same well (the reference allele's `count`, or the reads of the
//!   reference gene when a gene was named);
//! * `gene_count_<gene>_ratio`: `gene_count` over the `gene_count` of
//!   the gene of the reference in the same well.
//!
//! The columns are added to the rows as they stand: naming a reference
//! changes neither the rows nor their order.

use std::collections::{HashMap, HashSet};
use std::path::Path;

use super::rows::CountRow;
use super::searched::{Fate, Searched};
use crate::columns::counts::groups_of;
use crate::commands::search::some_of;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::seq::{gene_of, Allele};
use crate::{info, warn};

/// Does `db_name` belong to the reference named `reference`?
pub fn is_reference(reference: &str, db_name: &str) -> bool {
    if reference.contains('*') {
        db_name == reference
    } else {
        gene_of(db_name) == reference
    }
}

/// The names of the two columns of a reference.
pub fn columns_of(reference: &str) -> (String, String) {
    let gene = gene_of(reference);
    (
        format!("count_{gene}_ratio"),
        format!("gene_count_{gene}_ratio"),
    )
}

/// Check the references against the database, before the reads are gone
/// through.
///
/// The columns of a reference are named after its gene, so a gene is
/// named once: two references of one gene are settings that cannot
/// stand together ([`Error::settings`]), refused before anything is read.
pub fn named_once(references: &[String]) -> Result<()> {
    let mut seen: HashMap<&str, &str> = HashMap::new();
    for reference in references {
        let gene = gene_of(reference);
        if let Some(first) = seen.insert(gene, reference) {
            return Err(Error::settings(format!(
                "--reference-genes names {first} and {reference}, which both stand for the gene {gene}. The columns of a reference are named after its gene (count_{gene}_ratio), so the gene can be given once: name the gene, or one of its alleles"
            )));
        }
    }
    Ok(())
}

/// A reference that no read can be counted for is a mistake in the
/// name, not a gene without reads: it is refused, with what the database
/// holds instead.
pub fn check(
    references: &[String],
    db: &[Allele],
    searched: &Searched,
    fasta: &Path,
) -> Result<()> {
    for reference in references {
        if let Some(fault) = fault_of(reference, db, searched) {
            return Err(Error::invalid(format!(
                "--reference-genes {reference}: {fault} (database: {})",
                fasta.display()
            )));
        }
    }
    Ok(())
}

/// Why no read can be counted for `reference`, or `None` when one can.
fn fault_of(reference: &str, db: &[Allele], searched: &Searched) -> Option<String> {
    let of_reference: Vec<usize> = (0..db.len())
        .filter(|&number| is_reference(reference, &db[number].name))
        .collect();
    if of_reference
        .iter()
        .any(|&number| searched.fate(number) == Fate::Own)
    {
        return None;
    }
    let names_an_allele = reference.contains('*');
    let Some(&first) = of_reference.first() else {
        let gene = gene_of(reference);
        let of_gene: Vec<&str> = db
            .iter()
            .map(|allele| allele.name.as_str())
            .filter(|name| gene_of(name) == gene)
            .collect();
        return Some(if names_an_allele && !of_gene.is_empty() {
            format!(
                "the database holds no allele of this name. The alleles of the gene {gene} are: {}",
                some_of(of_gene)
            )
        } else {
            let mut genes: Vec<&str> = db.iter().map(|allele| gene_of(&allele.name)).collect();
            genes.dedup();
            let mut distinct = HashSet::new();
            genes.retain(|gene| distinct.insert(*gene));
            format!(
                "the database holds no {} of this name. A gene is named as the names of its alleles have it before the '*' (IGHJ6 for IGHJ6*02), an allele by its whole name. The genes of the database are: {}",
                if names_an_allele { "allele, and no gene" } else { "gene" },
                some_of(genes)
            )
        });
    };
    // In the database, but no read is counted under these names.
    Some(match (names_an_allele, searched.fate(first)) {
        (true, Fate::As(other)) => format!(
            "this allele has the sequence of {}, which stands before it in the database, and a read of the two is counted under that name. Name {} as the reference",
            db[other].name, db[other].name
        ),
        (true, _) => "this allele holds an N and is not looked for, so no read is counted for it. Name another allele of the gene, or the gene".to_string(),
        (false, _) => "no allele of this gene is counted under its own name: each holds an N and is not looked for, or has the sequence of an allele of another gene that stands before it in the database".to_string(),
    })
}

/// Sum of `count` over the distinct alleles among `rows` that satisfy
/// `select`. `count` repeats on every flank variant of an allele, so each
/// allele name is counted once.
fn allele_total<'r>(
    rows: impl Iterator<Item = &'r CountRow>,
    select: impl Fn(&str) -> bool,
) -> i64 {
    let mut seen = HashSet::new();
    rows.filter(|row| select(&row.allele) && seen.insert(row.allele.as_str()))
        .map(|row| row.count)
        .sum()
}

/// Add the two columns of the reference `reference` to `table`, the
/// table of `rows`, whose `gene_count` is given
/// ([`super::plate::Plate`]). The rows stay as they are.
///
/// In a well without the reference the ratios are undefined: they are
/// left empty and a warning is logged.
pub fn add_reference_ratios(
    table: &mut Frame,
    rows: &[CountRow],
    gene_count: &[i64],
    reference: &str,
) -> Result<()> {
    for (name, column) in reference_ratios(rows, gene_count, reference) {
        table.set_column(&name, column)?;
    }
    Ok(())
}

/// The two columns of [`add_reference_ratios`], by their names.
fn reference_ratios(
    rows: &[CountRow],
    gene_count: &[i64],
    reference: &str,
) -> [(String, Column); 2] {
    let reference_gene = gene_of(reference);
    let mut allele_ratio = vec![None; rows.len()];
    let mut gene_ratio = vec![None; rows.len()];
    // The donors with the reference, in any of their wells.
    let mut found: HashSet<&str> = HashSet::new();
    let wells = groups_of(rows.iter().map(|row| (&row.well, &row.donor)));
    for of_well in &wells {
        let reference_count = allele_total(of_well.iter().map(|&row| &rows[row]), |name| {
            is_reference(reference, name)
        });
        // The reads of the gene of the reference: `gene_count` of any of
        // its rows.
        let reference_gene_count = of_well
            .iter()
            .find(|&&row| rows[row].gene == reference_gene)
            .map_or(0, |&row| gene_count[row]);
        if reference_count > 0 {
            found.extend(of_well.iter().map(|&row| rows[row].donor.as_str()));
        }
        let relative = |value: i64, reference: i64| -> Option<f64> {
            (reference > 0).then_some(value as f64 / reference as f64)
        };
        for &row in of_well {
            allele_ratio[row] = relative(rows[row].count, reference_count);
            gene_ratio[row] = relative(gene_count[row], reference_gene_count);
        }
    }
    let donors = rows.iter().map(|row| row.donor.as_str());
    let donors = donors.collect::<HashSet<&str>>().len();
    let without = donors - found.len();
    // Said once for the plate, not once for every donor.
    info!(
        "Reference {reference}: found in {} of {donors} donors",
        found.len()
    );
    if without > 0 {
        warn!(
            "Reference {reference} was not found in {without} of {donors} donors: their counts relative to it are left empty"
        );
    }
    let (allele_column, gene_column) = columns_of(reference);
    [
        (allele_column, Column::Float(allele_ratio)),
        (gene_column, Column::Float(gene_ratio)),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Donor D1: CTRL9*01 (two flank variants), CTRL9*02, IGHV3-2*01,
    /// IGHV3-23*01; donor D2: IGHV3-23*01. `gene_count` is the reads of
    /// the gene in the well, every allele once: 40 + 10 for CTRL9.
    fn counts() -> (Vec<CountRow>, Vec<i64>) {
        let rows = [
            ("1", "D1", "CTRL9*01", 40),
            ("1", "D1", "CTRL9*01", 40),
            ("1", "D1", "CTRL9*02", 10),
            ("1", "D1", "IGHV3-2*01", 20),
            ("1", "D1", "IGHV3-23*01", 100),
            ("2", "D2", "IGHV3-23*01", 7),
        ];
        let rows = rows
            .iter()
            .map(|&(well, donor, name, count)| CountRow {
                well: well.to_string(),
                donor: donor.to_string(),
                gene: gene_of(name).to_string(),
                allele: name.to_string(),
                sequence: String::new(),
                parts: Vec::new(),
                count,
                full_count: count,
                ratio: 1.0,
                full_ratio: 1.0,
                in_compared_fasta: None,
                flank_index: Some(1),
                read_errors: None,
            })
            .collect();
        (rows, vec![50, 50, 50, 20, 100, 7])
    }

    /// The table of the rows, with their `gene_count`.
    fn table(rows: &[CountRow], gene_count: &[i64]) -> Frame {
        let text = |value: fn(&CountRow) -> &str| Column::from_strings(rows.iter().map(value));
        Frame::from_columns([
            ("well", text(|row| &row.well)),
            ("donor", text(|row| &row.donor)),
            ("db_name", text(|row| &row.allele)),
            ("gene", text(|row| &row.gene)),
            ("count", Column::from_ints(rows.iter().map(|row| row.count))),
            ("gene_count", Column::from_ints(gene_count.iter().copied())),
        ])
        .unwrap()
    }

    /// Ratios with `NAN` standing for a missing value.
    fn floats(frame: &Frame, column: &str) -> Vec<f64> {
        frame
            .floats(column)
            .unwrap()
            .iter()
            .map(|v| v.unwrap_or(f64::NAN))
            .collect()
    }

    fn with(reference: &str) -> Frame {
        let (rows, gene_count) = counts();
        let mut out = table(&rows, &gene_count);
        add_reference_ratios(&mut out, &rows, &gene_count, reference).unwrap();
        out
    }

    #[test]
    fn names_are_matched_exactly() {
        assert!(is_reference("IGHV3-2", "IGHV3-2*01"));
        assert!(!is_reference("IGHV3-2", "IGHV3-23*01"));
        assert!(is_reference("CTRL9*01", "CTRL9*01"));
        assert!(!is_reference("CTRL9*01", "CTRL9*011"));
        assert!(!is_reference("CTRL9*01", "CTRL9*02"));
    }

    #[test]
    fn gene_reference_uses_the_gene_total_once_per_allele() {
        let out = with("CTRL9");
        // CTRL9 total = 40 + 10; the second flank row of *01 is not added again.
        assert_eq!(
            floats(&out, "count_CTRL9_ratio")[..5],
            [0.8, 0.8, 0.2, 0.4, 2.0]
        );
        // The reads of each gene over the 50 reads of CTRL9.
        assert_eq!(
            floats(&out, "gene_count_CTRL9_ratio")[..5],
            [1.0, 1.0, 1.0, 0.4, 2.0]
        );
    }

    #[test]
    fn allele_reference_divides_alleles_by_the_allele_and_genes_by_the_gene() {
        let out = with("CTRL9*01");
        assert_eq!(
            floats(&out, "count_CTRL9_ratio")[..5],
            [1.0, 1.0, 0.25, 0.5, 2.5]
        );
        assert_eq!(
            floats(&out, "gene_count_CTRL9_ratio")[..5],
            [1.0, 1.0, 1.0, 0.4, 2.0]
        );
    }

    #[test]
    fn donor_without_the_reference_has_no_ratio() {
        // D2 (last row) carries no CTRL9 allele.
        let out = with("CTRL9");
        assert_eq!(out.floats("count_CTRL9_ratio").unwrap()[5], None);
        assert_eq!(out.floats("gene_count_CTRL9_ratio").unwrap()[5], None);
    }

    /// A reference adds two columns and nothing else: the rows, their
    /// order and every other column stay. (The rows came back grouped by
    /// well, and a third column repeated `gene_count` under another
    /// name.)
    #[test]
    fn a_reference_adds_its_two_columns_and_changes_nothing_else() {
        // The rows of two wells, not standing together.
        let (rows, gene_count) = counts();
        let order = [5, 0, 3, 1, 4, 2];
        let rows: Vec<CountRow> = order.iter().map(|&row| rows[row].clone()).collect();
        let gene_count: Vec<i64> = order.iter().map(|&row| gene_count[row]).collect();
        let before = table(&rows, &gene_count);
        let mut after = before.clone();
        add_reference_ratios(&mut after, &rows, &gene_count, "CTRL9").unwrap();
        let added: Vec<&String> = after
            .names()
            .iter()
            .filter(|name| !before.has_column(name))
            .collect();
        assert_eq!(added, ["count_CTRL9_ratio", "gene_count_CTRL9_ratio"]);
        for name in before.names() {
            assert_eq!(
                after.written(name).unwrap(),
                before.written(name).unwrap(),
                "column {name}"
            );
        }
        // Each row has the ratio of its own well: D2 first, without one.
        let ratios = after.floats("count_CTRL9_ratio").unwrap();
        assert_eq!(ratios[0], None);
        assert_eq!(ratios[1..], [0.8, 0.4, 0.8, 2.0, 0.2].map(Some));
    }

    fn db() -> Vec<Allele> {
        vec![
            Allele::new("IGHJ4*01", "ACGTACGTAA"),
            Allele::new("IGHJ4*02", "ACGTACGTCC"),
            Allele::new("IGHJ6*01", "TTTTGGGGCC"),
            // The sequence of IGHJ4*02 under another name, and one with
            // a base that is not known.
            Allele::new("IGHJ6*02", "ACGTACGTCC"),
            Allele::new("IGHJ9*01", "ACGNACGTAA"),
        ]
    }

    fn refused(references: &[&str]) -> String {
        let db = db();
        let searched = Searched::of(&db, crate::seq::GeneType::J).unwrap();
        let references: Vec<String> = references.iter().map(|name| name.to_string()).collect();
        check(&references, &db, &searched, Path::new("j.fasta"))
            .unwrap_err()
            .to_string()
    }

    /// A reference no read can be counted for is a mistake in its name,
    /// and is said before the reads are gone through.
    #[test]
    fn a_reference_that_the_database_does_not_hold_is_refused() {
        let db = db();
        let searched = Searched::of(&db, crate::seq::GeneType::J).unwrap();
        let fine: Vec<String> = ["IGHJ4", "IGHJ6*01"]
            .iter()
            .map(|n| n.to_string())
            .collect();
        check(&fine, &db, &searched, Path::new("j.fasta")).unwrap();

        let said = refused(&["NOPE"]);
        assert!(
            said.starts_with("--reference-genes NOPE: the database holds no gene of this name."),
            "{said}"
        );
        assert!(
            said.contains("The genes of the database are: IGHJ4, IGHJ6, IGHJ9"),
            "{said}"
        );
        assert!(said.ends_with("(database: j.fasta)"), "{said}");
        // A gene must be named whole: IGHJ is the start of three genes.
        assert!(refused(&["IGHJ"]).contains("holds no gene of this name"));
        let said = refused(&["IGHJ4*07"]);
        assert!(
            said.contains("holds no allele of this name. The alleles of the gene IGHJ4 are: IGHJ4*01, IGHJ4*02"),
            "{said}"
        );
        assert!(refused(&["IGHX1*01"]).contains("holds no allele, and no gene of this name"));
    }

    /// An allele of the database under whose name no read is counted is
    /// no reference either: its columns would be empty in every row.
    #[test]
    fn a_reference_that_is_counted_under_no_name_of_its_own_is_refused() {
        let said = refused(&["IGHJ6*02"]);
        assert!(
            said.contains("this allele has the sequence of IGHJ4*02")
                && said.contains("Name IGHJ4*02 as the reference"),
            "{said}"
        );
        let said = refused(&["IGHJ9*01"]);
        assert!(
            said.contains("this allele holds an N and is not looked for"),
            "{said}"
        );
        assert!(
            refused(&["IGHJ9"]).contains("no allele of this gene is counted under its own name")
        );
        // The gene IGHJ6 has an allele of its own to count.
        let db = db();
        let searched = Searched::of(&db, crate::seq::GeneType::J).unwrap();
        check(&["IGHJ6".to_string()], &db, &searched, Path::new("j.fasta")).unwrap();
    }

    #[test]
    fn a_gene_is_named_once() {
        let references = ["IGHJ4".to_string(), "IGHJ4*01".to_string()];
        let refused = named_once(&references).unwrap_err();
        assert!(refused.is_wrong_command_line());
        let said = refused.to_string();
        assert!(
            said.starts_with(
                "--reference-genes names IGHJ4 and IGHJ4*01, which both stand for the gene IGHJ4."
            ),
            "{said}"
        );
    }
}
