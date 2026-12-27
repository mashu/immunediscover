//! Donors whose DNA comes from cells that joined their gene segments.
//!
//! The commands that say what a person has take the DNA for the person's
//! own, with both chromosomes as they were inherited. A B cell has joined
//! a V, a D and a J gene of the heavy chain, and a V and a J gene of a
//! light chain, on one chromosome or on both. What lay between the joined
//! genes is gone from that chromosome. In blood such cells are few beside
//! the others. A lymphoblastoid cell line is grown from B cells, and
//! after some weeks nearly all of its cells come from one (Ryan and
//! others, Laboratory Investigation 86, 2006,
//! doi:10.1038/labinvest.3700472): its DNA lacks genes and alleles that
//! the person has.
//!
//! What was lost on one chromosome is not seen: the donor shows one
//! allele of each gene, as one who inherited the same from both parents.
//! What was lost on both is seen, and looks like nothing that is
//! inherited: the V genes next to the D genes are missing, one after the
//! other, up to the gene that was joined. Donors with [`IN_A_ROW`] such
//! genes missing are named here. They are a sign for the whole plate, not
//! a list of the donors concerned: of the donors of a plate of cell lines
//! a fifth to two thirds show it in the V genes.

use std::collections::{BTreeMap, BTreeSet};

use crate::logging::counted;
use crate::seq::locus::along_loci;
use crate::warn;

/// Genes in a row, beginning with the one next to the join, that a donor
/// lacks. Chosen: one or two neighbouring genes are missing from both
/// chromosomes of a donor now and then, by inheritance or for want of
/// reads. With three, no donor of 23 simulated plates of blood was named,
/// six of them with few and very uneven reads, and 9 to 29 of the 46
/// donors of plates of cell lines (genes IGHV and IGLV, seeds 1 to 3 of
/// `scripts/check-genomic.py --cells line`).
const IN_A_ROW: usize = 3;
/// A gene counts when at least one in so many donors has it: what hardly
/// any donor has is not missing. Chosen: of a plate of cell lines more
/// than a third still have the gene next to the join.
const HELD_BY_ONE_IN: usize = 3;
/// Of the genes beyond those in a row, a donor lacks one in so many at
/// most: one with few reads lacks genes all over the locus. Chosen: more
/// than the genes that are often missing from a chromosome.
const BEYOND_ONE_IN: usize = 4;

/// A donor who lacks the genes next to the join.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Lacking<'a> {
    donor: &'a str,
    /// The genes, the one next to the join first.
    genes: Vec<String>,
}

/// The letter of the segment in the name of a gene: V, D or J.
fn segment(gene: &str) -> Option<u8> {
    gene.as_bytes()
        .get(3)
        .copied()
        .filter(|segment| b"VDJ".contains(segment))
}

/// The donors who lack genes next to the join. `held` are the genes that
/// were found, each with a donor who has it, in any order and as often as
/// it comes. Genes whose names do not tell their place are not looked at.
fn lacking<'a>(held: impl IntoIterator<Item = (&'a str, &'a str)>) -> Vec<Lacking<'a>> {
    let mut donors_of: BTreeMap<&str, BTreeSet<&'a str>> = BTreeMap::new();
    for (donor, gene) in held {
        donors_of.entry(gene).or_default().insert(donor);
    }
    let names: Vec<String> = donors_of.keys().map(|gene| gene.to_string()).collect();
    let mut found = Vec::new();
    for locus in along_loci(&names, None) {
        if locus.name.is_none() {
            continue;
        }
        for kind in *b"VDJ" {
            let mut genes: Vec<&String> = locus
                .genes
                .iter()
                .filter(|gene| segment(gene) == Some(kind))
                .collect();
            // V and D genes are lost from the end of the J genes on, J
            // genes from that of the V genes.
            if kind != b'J' {
                genes.reverse();
            }
            let has = |donor: &str, gene: &str| donors_of[gene].contains(donor);
            // Who has none of these genes was not looked at.
            let donors: BTreeSet<&'a str> = genes
                .iter()
                .flat_map(|gene| donors_of[gene.as_str()].iter().copied())
                .collect();
            genes.retain(|gene| donors_of[gene.as_str()].len() * HELD_BY_ONE_IN >= donors.len());
            for donor in donors {
                let in_a_row = genes.iter().take_while(|gene| !has(donor, gene)).count();
                let beyond = &genes[in_a_row..];
                let missing = beyond.iter().filter(|gene| !has(donor, gene)).count();
                if in_a_row >= IN_A_ROW
                    && !beyond.is_empty()
                    && missing * BEYOND_ONE_IN <= beyond.len()
                {
                    found.push(Lacking {
                        donor,
                        genes: genes[..in_a_row].iter().map(|g| g.to_string()).collect(),
                    });
                }
            }
        }
    }
    found
}

/// What the donors lack, one entry for every kind of gene (`IGHV`): in how
/// many donors, and the most that is missing. No donor is named, as the
/// messages of a run end up in its log; the genes a donor has are in the
/// table that the command read.
fn by_kind_of_gene(lacking: &[Lacking]) -> Vec<String> {
    let mut kinds: BTreeMap<&str, Vec<&Lacking>> = BTreeMap::new();
    for of in lacking {
        let kind = of.genes[0].get(..4).unwrap_or_default();
        kinds.entry(kind).or_default().push(of);
    }
    (kinds.into_iter())
        .filter_map(|(kind, donors)| {
            let most = donors.iter().max_by_key(|of| of.genes.len())?;
            Some(format!(
                "{kind} genes in {}, at most the {} from {} to {}",
                counted(donors.len(), "donor", "donors"),
                most.genes.len(),
                most.genes.first()?,
                most.genes.last()?,
            ))
        })
        .collect()
}

/// Warn when donors lack genes the way cells do that joined their gene
/// segments; `so` says what that means for the result of the command.
pub fn say_who_lacks_genes<'a>(held: impl IntoIterator<Item = (&'a str, &'a str)>, so: &str) {
    let lacking = lacking(held);
    if lacking.is_empty() {
        return;
    }
    let donors: BTreeSet<&str> = lacking.iter().map(|of| of.donor).collect();
    warn!(
        "{} {IN_A_ROW} or more genes in a row that other donors have, next to where gene segments are joined: {}. This is what is left of a locus in B cells, which lose the genes between those they join. If the DNA is that of a B cell line (the lymphoblastoid lines of the 1000 Genomes Project are such), {so}. The guide says more under \"DNA from cell lines\"",
        if donors.len() == 1 {
            "1 donor lacks".to_string()
        } else {
            format!("{} lack", counted(donors.len(), "donor", "donors"))
        },
        by_kind_of_gene(&lacking).join("; "),
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    const V: [&str; 9] = [
        "IGHV3-74", "IGHV1-69", "IGHV4-59", "IGHV3-48", "IGHV3-23", "IGHV1-18", "IGHV3-7",
        "IGHV1-2", "IGHV6-1",
    ];

    /// Eight donors with every gene of `genes` but those that are said to
    /// lack in one of them.
    fn plate<'a>(genes: &[&'a str], lack: &[(&'a str, &[&str])]) -> Vec<(&'a str, &'a str)> {
        let donors = ["D1", "D2", "D3", "D4", "D5", "D6", "D7", "D8"];
        let lacks = |donor: &str, gene: &str| {
            lack.iter()
                .any(|(of, genes)| *of == donor && genes.contains(&gene))
        };
        donors
            .iter()
            .flat_map(|&donor| genes.iter().map(move |&gene| (donor, gene)))
            .filter(|&(donor, gene)| !lacks(donor, gene))
            .collect()
    }

    fn found(held: &[(&str, &str)]) -> Vec<(String, usize)> {
        lacking(held.iter().copied())
            .into_iter()
            .map(|of| (of.donor.to_string(), of.genes.len()))
            .collect()
    }

    #[test]
    fn v_genes_that_lack_from_the_d_genes_on_are_a_sign() {
        let near = ["IGHV6-1", "IGHV1-2", "IGHV3-7"];
        let one = plate(&V, &[("D3", &near)]);
        assert_eq!(
            lacking(one.iter().copied()),
            [Lacking {
                donor: "D3",
                genes: near.iter().map(|gene| gene.to_string()).collect()
            }]
        );
        // Two in a row are not enough, and neither are three elsewhere.
        assert!(found(&plate(&V, &[("D3", &near[..2])])).is_empty());
        assert!(found(&plate(&V, &[("D3", &V[..3])])).is_empty());
        assert!(found(&plate(&V, &[("D3", &V[5..8])])).is_empty());
        // Whatever the order of the rows.
        let mut turned = one.clone();
        turned.reverse();
        assert_eq!(found(&turned), [("D3".to_string(), 3)]);
    }

    #[test]
    fn a_donor_who_lacks_genes_all_over_has_too_few_reads() {
        let all_over = ["IGHV6-1", "IGHV1-2", "IGHV3-7", "IGHV3-23", "IGHV4-59"];
        assert!(found(&plate(&V, &[("D3", &all_over)])).is_empty());
    }

    #[test]
    fn a_gene_hardly_any_donor_has_is_not_missing() {
        // Two of eight donors have the three genes next to the join: the
        // other six lack nothing that donors have.
        let near: &[&str] = &["IGHV6-1", "IGHV1-2", "IGHV3-7"];
        let six: Vec<(&str, &[&str])> = ["D1", "D2", "D3", "D4", "D5", "D6"]
            .into_iter()
            .map(|donor| (donor, near))
            .collect();
        assert!(found(&plate(&V, &six)).is_empty());
        // Three of eight are more than a third.
        assert_eq!(found(&plate(&V, &six[1..])).len(), 5);
    }

    #[test]
    fn d_genes_lack_from_the_j_genes_on_and_j_genes_from_the_v_genes_on() {
        let genes = [
            "IGHD1-1", "IGHD2-2", "IGHD3-3", "IGHD3-22", "IGHD4-23", "IGHD7-27", "IGHJ1", "IGHJ2",
            "IGHJ3", "IGHJ4", "IGHJ5", "IGHJ6",
        ];
        let lack: [(&str, &[&str]); 4] = [
            ("D1", &["IGHD3-22", "IGHD4-23", "IGHD7-27"]),
            ("D2", &["IGHD1-1", "IGHD2-2", "IGHD3-3"]),
            ("D3", &["IGHJ1", "IGHJ2", "IGHJ3", "IGHJ4"]),
            ("D4", &["IGHJ4", "IGHJ5", "IGHJ6"]),
        ];
        assert_eq!(
            found(&plate(&genes, &lack)),
            [("D1".to_string(), 3), ("D3".to_string(), 4)]
        );
    }

    #[test]
    fn genes_whose_names_tell_no_place_are_not_looked_at() {
        let genes = ["TRBV2", "TRBV3-1", "TRBV4-1", "TRBV5-1", "TRBV30"];
        let lack: [(&str, &[&str]); 1] = [("D1", &["TRBV30", "TRBV5-1", "TRBV4-1"])];
        assert!(found(&plate(&genes, &lack)).is_empty());
        assert!(found(&[]).is_empty());
    }
}
