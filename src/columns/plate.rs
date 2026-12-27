//! The sequence among the other sequences and donors of the plate.
//!
//! Totals per gene and donor, shares of the donor's reads, and what is
//! usual across donors (medians). A gene that amplifies poorly in one
//! donor, or an allele present in a trace amount compared with other
//! donors, shows here.
//!
//! **Depth and share are two questions.** One well of a plate has ten
//! times the reads of another, and all its alleles have ten times as
//! many. So an allele and a gene are held against the other donors by
//! their *share* of the donor's reads, and the reads of the whole well
//! against those of the other wells by themselves. (Reads held against
//! reads mix the two: in a well with a tenth of the usual reads, an
//! allele at half its usual share would stand at a twentieth, and one of
//! two alleles would be taken for a trace.)
//!
//! **What is usual is asked of those who have it.** A well without a
//! sample and a donor without the gene can still show a few stray reads.
//! They have no part in the medians ([`crate::stats::held`]): on a plate
//! where most donors lack a gene, or most wells are empty, the median
//! would be that of the strays, and no stray would lie below it. To tell
//! who has a gene, its share is held against what a gene gives in the same
//! donor ([`genes_shared_by`]): a donor with one gene left, as some cell
//! lines have of the D genes, gives it all of the reads.

use super::counts::{first_variant_rows, VariantColumns};
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::stats::held::{OF_A_GENE, OF_A_PLATE};
use crate::stats::median;

/// Names of the columns added, in table order.
pub const COLUMNS: [&str; 11] = [
    "gene_count",
    "donor_count",
    "cross_donor_median_count",
    "cross_donor_median_gene_count",
    "cross_donor_median_allele_count",
    "allele_share_of_donor",
    "gene_share_of_donor",
    "donor_to_cross_donor_median_ratio",
    "allele_to_cross_donor_median_ratio",
    "gene_to_cross_donor_median_ratio",
    "allele_share_of_gene",
];

fn ints(frame: &Frame, name: &str) -> Result<Vec<i64>> {
    Ok(frame.ints(name)?.iter().map(|c| c.unwrap_or(0)).collect())
}

/// Per-group sum of `values` over the rows marked in `counted`.
fn sum_over(frame: &Frame, by: &[&str], counted: &[bool], values: &[i64]) -> Result<Vec<i64>> {
    Ok(frame.group_by(by)?.broadcast(|rows| {
        rows.iter()
            .filter(|&&r| counted[r])
            .map(|&r| values[r])
            .sum::<i64>()
    }))
}

/// Numbers of the rows of a table; `None` where there is none.
type Numbers = Vec<Option<f64>>;

fn numbers(counts: &[i64]) -> Numbers {
    counts.iter().map(|count| Some(*count as f64)).collect()
}

/// The median of the numbers that are known among those marked in
/// `counted`; `None` where there is none.
fn usual(rows: impl Iterator<Item = usize>, counted: &[bool], values: &Numbers) -> Option<f64> {
    let known: Vec<f64> = rows
        .filter(|&row| counted[row])
        .filter_map(|row| values[row])
        .collect();
    (!known.is_empty()).then(|| median(&known))
}

/// [`usual`] for every group of rows with the same `by`.
fn median_over(frame: &Frame, by: &[&str], counted: &[bool], values: &Numbers) -> Result<Numbers> {
    Ok(frame
        .group_by(by)?
        .broadcast(|rows| usual(rows.iter().copied(), counted, values)))
}

/// Of the rows marked in `counted`, those that have what their group of
/// rows with the same `by` is about, a gene or an allele, and do not only
/// show strays of it. A row whose amount is not known stays marked.
fn holding(frame: &Frame, by: &[&str], counted: &[bool], amounts: &Numbers) -> Result<Vec<bool>> {
    let least = frame.group_by(by)?.broadcast(|rows| {
        let known = rows.iter().filter(|&&row| counted[row]);
        OF_A_GENE.least_held(known.filter_map(|&row| amounts[row]))
    });
    Ok(counted
        .iter()
        .zip(amounts)
        .zip(least)
        .map(|((counted, amount), least)| *counted && amount.is_none_or(|amount| amount >= least))
        .collect())
}

/// Among how many genes the reads of a donor are shared out, row by row:
/// the number of genes that, each with as many reads, would give two reads
/// taken at random the same chance to be of one gene. Strays do not count
/// here, as they are hardly ever taken. `once_a_gene` marks one row for
/// each gene of a donor that is counted among its reads.
///
/// The share of a gene, times this, is what the gene gives beside the
/// others of the donor, however many these are.
fn genes_shared_by(
    frame: &Frame,
    donor: &[&str],
    once_a_gene: &[bool],
    gene_share: &Numbers,
) -> Result<Numbers> {
    Ok(frame.group_by(donor)?.broadcast(|rows| {
        let shares = rows.iter().filter(|&&row| once_a_gene[row]);
        let of_one_gene: f64 = shares
            .filter_map(|&row| gene_share[row])
            .map(|share| share * share)
            .sum();
        (of_one_gene > 0.0).then_some(1.0 / of_one_gene)
    }))
}

/// The product, row by row, where both are known.
fn products(a: &Numbers, b: &Numbers) -> Numbers {
    a.iter().zip(b).map(|(a, b)| Some((*a)? * (*b)?)).collect()
}

/// `numerator / denominator` row by row. Where there is nothing to take
/// a share of (a donor without any read of the genes that are counted,
/// a gene without a median) the value is not known: a share is a number
/// or it is not there, never infinite and never "not a number".
fn shares(numerator: &Numbers, denominator: &Numbers) -> Numbers {
    numerator
        .iter()
        .zip(denominator)
        .map(|(n, d)| Some((*n)? / d.filter(|d| *d > 0.0)?))
        .collect()
}

/// Which rows belong to the locus (allele name starts with `locus`);
/// all of them when no locus is given.
pub fn locus_rows(counts: &Frame, name: &str, locus: Option<&str>) -> Result<Vec<bool>> {
    Ok(counts
        .texts(name)?
        .iter()
        .map(|n| locus.is_none_or(|locus| n.starts_with(locus)))
        .collect())
}

/// Add the [`COLUMNS`]: totals per gene and donor, medians across donors
/// and the shares and ratios that follow from them. The table needs
/// `count` and the columns named in `columns`.
///
/// With a `locus`, the reads of a donor (`donor_count`) are those of the
/// rows whose name starts with it: the others (control genes) are not
/// counted among them. Every other column is computed for a control gene
/// as for any gene, from its own rows; its two shares of the donor's
/// reads say how its reads compare with those of the genes that are
/// counted, and are empty for a donor without any such read.
pub fn add_plate_context(
    counts: &mut Frame,
    columns: &VariantColumns<'_>,
    locus: Option<&str>,
) -> Result<()> {
    let (well, donor, gene, name) = (columns.well, columns.donor, columns.gene, columns.name);
    // `count` repeats on every flank variant of an allele: totals and
    // medians take each allele once.
    let once = first_variant_rows(counts, columns)?;
    let in_locus: Vec<bool> = locus_rows(counts, name, locus)?
        .iter()
        .zip(&once)
        .map(|(inside, first)| *inside && *first)
        .collect();
    let count = ints(counts, "count")?;

    let gene_count = sum_over(counts, &[well, donor, gene], &once, &count)?;
    let donor_count = sum_over(counts, &[well, donor], &in_locus, &count)?;

    // What is usual for a gene is taken over the donors that have it,
    // each of them once: a donor with two alleles of a gene has one
    // number of reads of the gene, not two. In the same way a donor has
    // one number of reads.
    let once_in = |by: &[&str], counted: &[bool]| -> Result<Vec<bool>> {
        let mut first = vec![false; counted.len()];
        for rows in counts.group_by(by)?.iter() {
            if let Some(&row) = rows.iter().find(|&&row| counted[row]) {
                first[row] = true;
            }
        }
        Ok(first)
    };
    let once_a_gene = once_in(&[well, donor, gene], &once)?;
    let once_a_donor = once_in(&[well, donor], &in_locus)?;
    let (reads_of_gene, reads_of_donor) = (gene_count, donor_count);
    let (count, gene_count) = (numbers(&count), numbers(&reads_of_gene));
    let donor_count = numbers(&reads_of_donor);
    let allele_share = shares(&count, &donor_count);
    let gene_share = shares(&gene_count, &donor_count);
    // Who has a sample, an allele, a gene: the others say nothing about
    // what is usual for it.
    let least_reads = OF_A_PLATE.least_held(
        (0..counts.nrows())
            .filter(|&row| once_a_donor[row])
            .filter_map(|row| donor_count[row]),
    );
    let sampled = |counted: &[bool]| -> Vec<bool> {
        counted
            .iter()
            .zip(&reads_of_donor)
            .map(|(counted, reads)| *counted && *reads as f64 >= least_reads)
            .collect()
    };
    let counted_genes: Vec<bool> = (once_a_gene.iter().zip(&in_locus))
        .map(|(first, inside)| *first && *inside)
        .collect();
    let genes = genes_shared_by(counts, &[well, donor], &counted_genes, &gene_share)?;
    let with_allele = holding(
        counts,
        &[name],
        &sampled(&once),
        &products(&allele_share, &genes),
    )?;
    let with_gene = holding(
        counts,
        &[gene],
        &sampled(&once_a_gene),
        &products(&gene_share, &genes),
    )?;
    let usual_donor_count = usual(0..counts.nrows(), &sampled(&once_a_donor), &donor_count);

    let columns: Vec<(&str, Numbers)> = vec![
        (
            "cross_donor_median_count",
            median_over(counts, &[gene], &with_allele, &count)?,
        ),
        (
            "cross_donor_median_gene_count",
            median_over(counts, &[gene], &with_gene, &gene_count)?,
        ),
        (
            "cross_donor_median_allele_count",
            median_over(counts, &[name], &with_allele, &count)?,
        ),
        ("allele_share_of_donor", allele_share.clone()),
        ("gene_share_of_donor", gene_share.clone()),
        (
            "donor_to_cross_donor_median_ratio",
            shares(&donor_count, &vec![usual_donor_count; counts.nrows()]),
        ),
        (
            "allele_to_cross_donor_median_ratio",
            shares(
                &allele_share,
                &median_over(counts, &[name], &with_allele, &allele_share)?,
            ),
        ),
        (
            "gene_to_cross_donor_median_ratio",
            shares(
                &gene_share,
                &median_over(counts, &[gene], &with_gene, &gene_share)?,
            ),
        ),
        ("allele_share_of_gene", shares(&count, &gene_count)),
    ];
    counts.push_column("gene_count", Column::from_ints(reads_of_gene))?;
    counts.push_column("donor_count", Column::from_ints(reads_of_donor))?;
    for (column, values) in columns {
        counts.push_column(column, Column::Float(values))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const NAMED: VariantColumns<'static> = VariantColumns {
        well: "well",
        donor: "donor",
        gene: "gene",
        name: "name",
        sequence: "sequence",
    };

    /// Donor D1: A*01 in two versions of its neighbouring bases (count 30
    /// on both rows), A*02 (10), B*01 (20) and the control CTRL*01 (50).
    /// Donor D2: A*01 (8) and CTRL*01 (40). Donor D3: only CTRL*01 (60).
    fn counts() -> Frame {
        let names = [
            "A*01", "A*01", "A*02", "B*01", "CTRL*01", "A*01", "CTRL*01", "CTRL*01",
        ];
        Frame::from_columns([
            ("well", Column::from_ints([1, 1, 1, 1, 1, 2, 2, 3])),
            (
                "donor",
                Column::from_strings(["D1", "D1", "D1", "D1", "D1", "D2", "D2", "D3"]),
            ),
            ("name", Column::from_strings(names)),
            (
                "sequence",
                Column::from_strings(names.map(|name| format!("sequence of {name}"))),
            ),
            (
                "gene",
                Column::from_strings(names.map(|name| name.split('*').next().unwrap().to_string())),
            ),
            ("count", Column::from_ints([30, 30, 10, 20, 50, 8, 40, 60])),
        ])
        .unwrap()
    }

    fn floats(frame: &Frame, column: &str) -> Vec<Option<f64>> {
        frame.floats(column).unwrap().to_vec()
    }

    #[test]
    fn without_a_locus_every_gene_is_counted_in_the_reads_of_a_donor() {
        let mut frame = counts();
        add_plate_context(&mut frame, &NAMED, None).unwrap();
        assert_eq!(
            frame.ints("gene_count").unwrap(),
            [40, 40, 40, 20, 50, 8, 40, 60].map(Some)
        );
        assert_eq!(
            frame.ints("donor_count").unwrap(),
            [110, 110, 110, 110, 110, 48, 48, 60].map(Some)
        );
        assert_eq!(
            floats(&frame, "allele_share_of_gene"),
            [0.75, 0.75, 0.25, 1.0, 1.0, 1.0, 1.0, 1.0].map(Some)
        );
        // The median over the donors takes an allele once per donor,
        // whatever its number of versions: 30 and 8 for A*01.
        assert_eq!(
            floats(&frame, "cross_donor_median_allele_count")[0],
            Some(19.0)
        );
        // And a gene once per donor, whatever its number of alleles
        // there: 40 in D1 (two alleles) and 8 in D2.
        assert_eq!(
            floats(&frame, "cross_donor_median_gene_count")[..3],
            [Some(24.0); 3]
        );
        // Held against the other donors are the shares: the gene has 40
        // of the 110 reads of D1 and 8 of the 48 of D2.
        let (d1, d2) = (40.0 / 110.0, 8.0 / 48.0);
        let ratios = floats(&frame, "gene_to_cross_donor_median_ratio");
        assert_eq!(ratios[0], Some(d1 / ((d1 + d2) / 2.0)));
        assert_eq!(ratios[5], Some(d2 / ((d1 + d2) / 2.0)));
        assert_eq!(floats(&frame, "gene_share_of_donor")[7], Some(1.0));
        // The donors have 110, 48 and 60 reads: 60 is usual.
        assert_eq!(
            floats(&frame, "donor_to_cross_donor_median_ratio")[4..],
            [Some(110.0 / 60.0), Some(0.8), Some(0.8), Some(1.0)]
        );
    }

    /// The plate columns of donors, one in a well, with the reads of their
    /// alleles. The letters before the star name the gene.
    fn plate_of(rows: &[(String, &str, i64)]) -> Frame {
        plate_in(rows, None)
    }

    /// The same, with the reads of a donor counted over the genes of a locus.
    fn plate_in(rows: &[(String, &str, i64)], locus: Option<&str>) -> Frame {
        let of = |value: fn(&(String, &str, i64)) -> String| {
            Column::from_strings(rows.iter().map(value).collect::<Vec<_>>())
        };
        let mut frame = Frame::from_columns([
            ("well", of(|row| row.0.clone())),
            ("donor", of(|row| row.0.clone())),
            (
                "gene",
                of(|row| row.1.split('*').next().unwrap().to_string()),
            ),
            ("name", of(|row| row.1.to_string())),
            ("sequence", of(|row| row.1.to_string())),
            ("count", Column::from_ints(rows.iter().map(|row| row.2))),
        ])
        .unwrap();
        add_plate_context(&mut frame, &NAMED, locus).unwrap();
        frame
    }

    /// How many genes a donor's reads are shared out among is told from the
    /// genes of the locus: a control gene read a hundred times as often in
    /// one donor does not make strays of that donor's own genes.
    #[test]
    fn a_control_gene_does_not_change_who_has_a_gene() {
        let mut rows: Vec<(String, &str, i64)> = Vec::new();
        let donors = [("D1", 10), ("D2", 20), ("D3", 30), ("D4", 40), ("D5", 50)];
        for (donor, reads) in donors {
            let control = if donor == "D5" { 100 * reads } else { reads };
            for (name, reads) in [("GA*01", reads), ("GB*01", reads), ("CTRL*01", control)] {
                rows.push((donor.to_string(), name, reads));
            }
        }
        let frame = plate_in(&rows, Some("G"));
        assert_eq!(
            floats(&frame, "cross_donor_median_gene_count")[..3],
            [Some(30.0), Some(30.0), Some(30.0)]
        );
        // A donor without a read of the locus: how many genes share its
        // reads is not known, and nothing is infinite.
        rows.push(("D6".to_string(), "CTRL*01", 30));
        let frame = plate_in(&rows, Some("G"));
        assert_eq!(floats(&frame, "gene_share_of_donor")[15], None);
        assert_eq!(floats(&frame, "gene_to_cross_donor_median_ratio")[15], None);
        let once = vec![true; rows.len()];
        let none = vec![None; rows.len()];
        let genes = genes_shared_by(&frame, &["donor"], &once, &none).unwrap();
        assert_eq!(genes, none);
    }

    /// A donor with a tenth of the reads of the others and the same
    /// alleles stands beside them as they do, in every column but the one
    /// for the depth.
    #[test]
    fn a_well_with_few_reads_has_the_ratios_of_the_others() {
        let mut rows: Vec<(String, &str, i64)> = Vec::new();
        for (donor, depth) in [("D1", 100), ("D2", 90), ("D3", 110), ("D4", 10)] {
            for (name, part) in [("A*01", 5), ("A*02", 5), ("B*01", 2)] {
                rows.push((donor.to_string(), name, depth * part));
            }
        }
        let frame = plate_of(&rows);
        for column in [
            "allele_to_cross_donor_median_ratio",
            "gene_to_cross_donor_median_ratio",
        ] {
            for ratio in floats(&frame, column) {
                assert!((ratio.unwrap() - 1.0).abs() < 1e-12, "{column}: {ratio:?}");
            }
        }
        assert_eq!(
            floats(&frame, "donor_to_cross_donor_median_ratio")[9..],
            [Some(10.0 / 95.0); 3]
        );
    }

    /// A plate of thirty donors with `reads` of gene A, of which five have
    /// it and the others show strays, beside two genes that all have.
    fn mostly_strays(reads: impl Fn(usize) -> i64, others: impl Fn(usize) -> i64) -> Frame {
        let mut rows: Vec<(String, &str, i64)> = Vec::new();
        for donor in 0..30 {
            rows.push((format!("D{donor}"), "A*01", reads(donor)));
            rows.push((format!("D{donor}"), "B*01", others(donor)));
            rows.push((format!("D{donor}"), "C*01", others(donor)));
        }
        plate_of(&rows)
    }

    #[test]
    fn strays_of_a_gene_that_most_donors_lack_are_not_what_is_usual_for_it() {
        let frame = mostly_strays(|donor| if donor < 5 { 1000 } else { 10 }, |_| 1000);
        for column in [
            "allele_to_cross_donor_median_ratio",
            "gene_to_cross_donor_median_ratio",
        ] {
            let ratios = floats(&frame, column);
            assert_eq!(ratios[0], Some(1.0), "{column}");
            // Before: 1, as if these donors had the gene like the others.
            assert!(ratios[3 * 7].unwrap() < 0.02, "{column}: {:?}", ratios[21]);
        }
        for column in [
            "cross_donor_median_gene_count",
            "cross_donor_median_allele_count",
        ] {
            assert_eq!(floats(&frame, column)[0], Some(1000.0), "{column}");
        }
    }

    /// Four cell lines that lost all D genes but one, whose reads are all
    /// of that one, beside 27 donors with 25 genes.
    #[test]
    fn donors_with_one_gene_left_do_not_make_strays_of_the_others() {
        let genes: Vec<String> = (0..25).map(|gene| format!("G{gene}*01")).collect();
        let mut rows: Vec<(String, &str, i64)> = Vec::new();
        for line in 0..4 {
            rows.push((format!("L{line}"), "G0*01", 2500));
            // Reads of other wells, some more of them for the genes that
            // lie beside the one that is left.
            for (stray, gene) in genes[1..6].iter().enumerate() {
                rows.push((format!("L{line}"), gene, 5 + stray as i64));
            }
        }
        for donor in 0..27 {
            for gene in &genes {
                rows.push((format!("D{donor}"), gene, 100));
            }
        }
        let frame = plate_of(&rows);
        for column in [
            "allele_to_cross_donor_median_ratio",
            "gene_to_cross_donor_median_ratio",
        ] {
            let ratios = floats(&frame, column);
            for (row, ratio) in rows.iter().zip(&ratios) {
                let ratio = ratio.unwrap();
                if row.0.starts_with('D') {
                    // Before: 0.04 for the gene the lines have left, below
                    // the 0.05 that is asked of a gene.
                    assert_eq!(ratio, 1.0, "{column}: {row:?}");
                } else {
                    assert_eq!(row.1 == "G0*01", ratio > 20.0, "{column}: {row:?}");
                    assert!(!(0.1..=20.0).contains(&ratio), "{column}: {row:?} {ratio}");
                }
            }
        }
        assert_eq!(
            floats(&frame, "cross_donor_median_gene_count")[0],
            Some(100.0)
        );
    }

    #[test]
    fn wells_without_a_sample_are_not_what_is_usual_however_many_they_are() {
        let reads = |donor: usize| if donor < 12 { 1000 } else { 30 };
        let frame = mostly_strays(reads, reads);
        let ratios = floats(&frame, "donor_to_cross_donor_median_ratio");
        assert_eq!(ratios[0], Some(1.0));
        // Before: 1, and all that stands in the empty wells was reported.
        assert_eq!(ratios[3 * 20], Some(0.03));
    }

    #[test]
    fn a_control_gene_stays_out_of_the_reads_of_the_donor_and_keeps_its_own_columns() {
        let mut frame = counts();
        add_plate_context(&mut frame, &NAMED, Some("A")).unwrap();
        // Only the alleles of the locus are the donor's reads: 30 + 10.
        assert_eq!(
            frame.ints("donor_count").unwrap(),
            [40, 40, 40, 40, 40, 8, 8, 0].map(Some)
        );
        // The control gene has its own reads and its own medians.
        assert_eq!(
            frame.ints("gene_count").unwrap(),
            [40, 40, 40, 20, 50, 8, 40, 60].map(Some)
        );
        assert_eq!(
            floats(&frame, "cross_donor_median_allele_count")[4],
            Some(50.0)
        );
        // Its reads beside those of the locus: more than all of them, and
        // five times as many in D2. The third donor has no reads of the
        // locus to hold them against.
        assert_eq!(floats(&frame, "gene_share_of_donor")[4], Some(1.25));
        assert_eq!(floats(&frame, "gene_share_of_donor")[6], Some(5.0));
        for column in [
            "allele_to_cross_donor_median_ratio",
            "gene_to_cross_donor_median_ratio",
        ] {
            let ratios = floats(&frame, column);
            assert_eq!(ratios[4], Some(1.25 / 3.125), "{column}");
            assert_eq!(ratios[6..], [Some(5.0 / 3.125), None], "{column}");
        }
        // What is usual for a donor is taken over those with reads of the
        // locus: 40 and 8.
        assert_eq!(
            floats(&frame, "donor_to_cross_donor_median_ratio")[4..],
            [
                Some(40.0 / 24.0),
                Some(8.0 / 24.0),
                Some(8.0 / 24.0),
                Some(0.0)
            ]
        );
        // A donor with reads of control genes only has no reads to take
        // a share of: the cell is empty.
        assert_eq!(floats(&frame, "gene_share_of_donor")[7], None);
        assert_eq!(floats(&frame, "allele_share_of_donor")[7], None);
        assert_eq!(floats(&frame, "allele_share_of_gene")[7], Some(1.0));
    }

    #[test]
    fn no_cell_is_infinite_or_not_a_number() {
        for locus in [None, Some("A"), Some("B"), Some("nothing starts so")] {
            let mut frame = counts();
            add_plate_context(&mut frame, &NAMED, locus).unwrap();
            for column in COLUMNS {
                for value in frame.column(column).unwrap().iter() {
                    if let Some(number) = value.as_f64() {
                        assert!(number.is_finite(), "{column} with {locus:?}: {number}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_table_without_rows_gets_the_columns() {
        let mut frame = counts().filter(&[false; 8]);
        add_plate_context(&mut frame, &NAMED, None).unwrap();
        for column in COLUMNS {
            assert!(frame.has_column(column), "{column}");
        }
        assert_eq!(frame.nrows(), 0);
    }

    #[test]
    fn a_median_that_does_not_exist_is_an_empty_cell() {
        let values = vec![Some(2.0), Some(3.0), None, Some(9.0)];
        let counted = [true, true, true, false];
        assert_eq!(usual(0..4, &counted, &values), Some(2.5));
        assert_eq!(usual(2..4, &counted, &values), None);
        // Nothing is a share of a median that does not exist, or of 0.
        assert_eq!(
            shares(
                &vec![Some(4.0), Some(4.0), Some(4.0), None],
                &vec![Some(2.0), None, Some(0.0), Some(1.0)]
            ),
            [Some(2.0), None, None, None]
        );
    }
}
