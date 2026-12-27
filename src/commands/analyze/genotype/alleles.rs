//! The alleles of every donor, as `analyze genotype` takes them from a
//! table: one entry per donor and sequence, with all its reads.
//!
//! `count` is the number of reads that show a sequence in a well,
//! whatever stands beside it. A table can hold the sequence of a well in
//! several rows, one for every version of its flanks or for every name
//! it goes by, with the same `count` in each. Such rows are one allele,
//! and its reads are taken once: the largest `count` among them. A donor
//! in two wells has the reads of both.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// What a row of the table says.
#[derive(Debug, Clone, Copy)]
pub struct Row<'a> {
    pub donor: &'a str,
    pub gene: &'a str,
    /// Empty in a table without wells.
    pub well: &'a str,
    pub name: &'a str,
    /// What tells the allele from others: its sequence, or its name in a
    /// table without sequences.
    pub identity: &'a str,
    pub reads: i64,
    /// How many copies the reads amount to, where the table says it.
    pub copies: Option<f64>,
}

/// An allele of a donor.
#[derive(Debug, Clone, PartialEq)]
pub struct Allele<'a> {
    /// The name of the row with the most reads; of several, the first by
    /// name.
    pub name: &'a str,
    /// Every name its rows give it.
    pub names: BTreeSet<&'a str>,
    /// Its reads in the donor: those of every well, each taken once.
    pub reads: i64,
    /// Its copies in the donor: the mean of its wells, of those where
    /// they are known.
    pub copies: Option<f64>,
}

/// The alleles of one gene in one donor.
#[derive(Debug, Clone, PartialEq)]
pub struct Carried<'a> {
    pub donor: &'a str,
    pub gene: &'a str,
    /// In the order of their names; those of one name in the order of
    /// their sequences.
    pub alleles: Vec<Allele<'a>>,
}

/// The alleles of every donor and gene: donors and genes in the order in
/// which the rows first name them.
pub fn alleles_of<'a>(rows: &[Row<'a>]) -> Vec<Carried<'a>> {
    let mut place: HashMap<(&str, &str), usize> = HashMap::new();
    // Per donor and gene, per allele, per well: the rows.
    type Wells<'a> = BTreeMap<&'a str, Vec<(i64, &'a str, Option<f64>)>>;
    let mut found: Vec<(&str, &str, BTreeMap<&str, Wells<'a>>)> = Vec::new();
    for row in rows {
        let at = *place.entry((row.donor, row.gene)).or_insert_with(|| {
            found.push((row.donor, row.gene, BTreeMap::new()));
            found.len() - 1
        });
        found[at]
            .2
            .entry(row.identity)
            .or_default()
            .entry(row.well)
            .or_default()
            .push((row.reads, row.name, row.copies));
    }
    found
        .into_iter()
        .map(|(donor, gene, by_identity)| {
            let mut alleles: Vec<(Allele<'a>, &str)> = by_identity
                .into_iter()
                .map(|(identity, wells)| {
                    let reads = wells
                        .values()
                        .map(|rows| rows.iter().map(|row| row.0).max().unwrap_or(0))
                        .sum();
                    let all = || wells.values().flatten();
                    let name = all()
                        .min_by_key(|(reads, name, _)| (Reverse(*reads), *name))
                        .map_or("", |(_, name, _)| *name);
                    // The rows of one well say the same of an allele.
                    let known: Vec<f64> = wells
                        .values()
                        .filter_map(|rows| rows.iter().find_map(|row| row.2))
                        .collect();
                    let allele = Allele {
                        name,
                        names: all().map(|(_, name, _)| *name).collect(),
                        reads,
                        copies: (!known.is_empty())
                            .then(|| known.iter().sum::<f64>() / known.len() as f64),
                    };
                    (allele, identity)
                })
                .collect();
            alleles.sort_by(|a, b| (a.0.name, a.1).cmp(&(b.0.name, b.1)));
            Carried {
                donor,
                gene,
                alleles: alleles.into_iter().map(|(allele, _)| allele).collect(),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row<'a>(
        donor: &'a str,
        well: &'a str,
        name: &'a str,
        identity: &'a str,
        reads: i64,
    ) -> Row<'a> {
        Row {
            donor,
            gene: "G",
            well,
            name,
            identity,
            reads,
            copies: None,
        }
    }

    fn reads<'a>(carried: &'a Carried<'_>) -> Vec<(&'a str, i64)> {
        carried
            .alleles
            .iter()
            .map(|allele| (allele.name, allele.reads))
            .collect()
    }

    #[test]
    fn the_rows_of_a_sequence_in_a_well_are_one_allele_with_its_reads_once() {
        // Two versions of the flanks: the 120 reads of the sequence
        // stand in both rows.
        let found = alleles_of(&[
            row("D1", "1", "G*02", "ACGT", 120),
            row("D1", "1", "G*02", "ACGT", 120),
            row("D1", "1", "G*01", "ACGA", 80),
        ]);
        assert_eq!(found.len(), 1);
        assert_eq!((found[0].donor, found[0].gene), ("D1", "G"));
        assert_eq!(reads(&found[0]), [("G*01", 80), ("G*02", 120)]);
    }

    #[test]
    fn a_donor_in_two_wells_has_the_reads_of_both() {
        let found = alleles_of(&[
            row("D1", "1", "G*01", "ACGA", 80),
            row("D1", "2", "G*01", "ACGA", 50),
            row("D1", "2", "G*01", "ACGA", 50),
            row("D2", "3", "G*01", "ACGA", 7),
        ]);
        assert_eq!(found.len(), 2);
        assert_eq!(reads(&found[0]), [("G*01", 130)]);
        assert_eq!(reads(&found[1]), [("G*01", 7)]);
    }

    #[test]
    fn a_sequence_under_two_names_is_one_allele() {
        // The name of the row with the most reads; of two with the same
        // reads the first by name, whichever row comes first.
        let rows = [
            row("D1", "1", "G*07", "ACGT", 60),
            row("D1", "1", "G*03", "ACGT", 60),
            row("D1", "1", "G*09", "ACGT", 10),
        ];
        let mut turned = rows;
        turned.reverse();
        for rows in [rows, turned] {
            let found = alleles_of(&rows);
            assert_eq!(reads(&found[0]), [("G*03", 60)]);
            assert_eq!(
                found[0].alleles[0].names,
                BTreeSet::from(["G*03", "G*07", "G*09"])
            );
        }
    }

    #[test]
    fn without_sequences_the_name_tells_alleles_apart() {
        let found = alleles_of(&[
            row("D1", "", "G*01", "G*01", 80),
            row("D1", "", "G*02", "G*02", 70),
            row("D1", "", "G*02", "G*02", 70),
        ]);
        assert_eq!(reads(&found[0]), [("G*01", 80), ("G*02", 70)]);
    }
}
