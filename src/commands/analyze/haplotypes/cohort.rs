//! What every donor of the cohort carries, gene by gene.
//!
//! A gene that a donor shows no allele of is one the donor may lack. That
//! can be said only of donors in whom the genes around it were looked
//! for: a table may hold the plates of two loci, and a well may have
//! failed. So the donors of a locus are those with an allele of any of
//! its genes ([`Carried::donors_with_any`]); of the others nothing is
//! known there.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::commands::analyze::results::Row;
use crate::seq::gene_of;

/// The state of a chromosome at a gene: 0 for no allele, `k` for the
/// `k`-th allele of the gene.
pub type State = u16;

/// What the donors carry of one gene.
#[derive(Debug, Clone, PartialEq)]
pub struct Gene {
    pub name: String,
    /// The alleles seen in the cohort, in the order of their names.
    pub alleles: Vec<String>,
    /// For every donor, the alleles seen, as states, in rising order.
    pub seen: Vec<Vec<State>>,
}

impl Gene {
    /// The name of a state: the allele, or nothing.
    pub fn name_of(&self, state: State) -> &str {
        (state as usize)
            .checked_sub(1)
            .and_then(|at| self.alleles.get(at))
            .map_or("", String::as_str)
    }

    /// The donors with more than two of its alleles: more than one
    /// allele on each chromosome can give.
    pub fn crowded_donors(&self) -> usize {
        self.seen.iter().filter(|seen| seen.len() > 2).count()
    }

    /// The gene with these donors only, in this order.
    pub fn of_donors(&self, donors: &[usize]) -> Gene {
        Gene {
            name: self.name.clone(),
            alleles: self.alleles.clone(),
            seen: donors.iter().map(|&at| self.seen[at].clone()).collect(),
        }
    }

    /// The gene with its donors moved: donor `at` to `places[at]`.
    pub fn with_donors_at(&self, places: &[usize]) -> Gene {
        let mut seen: Vec<Vec<State>> = vec![Vec::new(); self.seen.len()];
        for (donor, &place) in places.iter().enumerate() {
            seen[place].clone_from(&self.seen[donor]);
        }
        Gene {
            name: self.name.clone(),
            alleles: self.alleles.clone(),
            seen,
        }
    }
}

/// What every donor carries, gene by gene.
pub struct Carried {
    pub donors: Vec<String>,
    /// By the name of the gene.
    pub genes: BTreeMap<String, Gene>,
}

impl Carried {
    /// The donors (their places) that show an allele of any of `genes`.
    pub fn donors_with_any(&self, genes: &[String]) -> Vec<usize> {
        (0..self.donors.len())
            .filter(|&at| {
                genes
                    .iter()
                    .any(|gene| !self.genes[gene].seen[at].is_empty())
            })
            .collect()
    }
}

/// What every donor carries, from the rows of a table with one row per
/// donor and allele.
pub fn carried(rows: &[Row]) -> Carried {
    let donors: Vec<String> = rows
        .iter()
        .map(|row| row.donor.as_str())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .map(str::to_string)
        .collect();
    let donor_at: HashMap<&str, usize> = donors
        .iter()
        .enumerate()
        .map(|(at, donor)| (donor.as_str(), at))
        .collect();
    // By gene, its alleles in the order of their names, and the donors
    // in whom each was seen.
    let mut seen_in: BTreeMap<&str, BTreeMap<&str, BTreeSet<usize>>> = BTreeMap::new();
    for row in rows {
        seen_in
            .entry(gene_of(&row.allele))
            .or_default()
            .entry(&row.allele)
            .or_default()
            .insert(donor_at[row.donor.as_str()]);
    }
    let genes = seen_in
        .into_iter()
        .map(|(name, alleles)| {
            let mut seen = vec![Vec::new(); donors.len()];
            for (state, donors) in (1..).zip(alleles.values()) {
                for &donor in donors {
                    seen[donor].push(state);
                }
            }
            let gene = Gene {
                name: name.to_string(),
                alleles: alleles.keys().map(|allele| allele.to_string()).collect(),
                seen,
            };
            (name.to_string(), gene)
        })
        .collect();
    Carried { donors, genes }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_donor_carries_every_allele_once_however_many_rows_name_it() {
        let row = |donor: &str, allele: &str| Row {
            donor: donor.to_string(),
            allele: allele.to_string(),
            ..Row::default()
        };
        let rows = [
            row("second", "G1*02"),
            row("first", "G1*10"),
            row("second", "G1*01"),
            row("second", "G1*02"),
            row("first", "G2*01"),
        ];
        let carried = carried(&rows);
        assert_eq!(carried.donors, ["first", "second"]);
        let gene = &carried.genes["G1"];
        assert_eq!(gene.alleles, ["G1*01", "G1*02", "G1*10"]);
        assert_eq!(gene.seen, [vec![3], vec![1, 2]]);
        assert_eq!((gene.name_of(3), gene.name_of(0)), ("G1*10", ""));
        assert_eq!(carried.genes["G2"].seen, [vec![1], vec![]]);
        // Of the second donor nothing is known at a locus with G2 alone.
        assert_eq!(carried.donors_with_any(&["G2".to_string()]), [0]);
        let both = ["G1".to_string(), "G2".to_string()];
        assert_eq!(carried.donors_with_any(&both), [0, 1]);
        assert_eq!(gene.of_donors(&[1]).seen, [vec![1, 2]]);
    }
}
