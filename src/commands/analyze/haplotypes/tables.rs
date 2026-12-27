//! The tables of the command, written from the reports of the stretches.

use super::blocks::Block;
use super::cohort::State;
use super::limits::{self, Support};
use super::pairs::Together;
use super::report::{Carries, Listed, Report};
use super::same_gene::OneGene;
use crate::error::Result;
use crate::frame::{round_digits, Column, Frame};

/// The rows of a table, before it is written column by column.
struct Rows<R>(Vec<R>);

impl<R> Rows<R> {
    fn text<S: Into<String>>(&self, of: impl Fn(&R) -> S) -> Column {
        Column::from_strings(self.0.iter().map(of))
    }

    fn whole(&self, of: impl Fn(&R) -> usize) -> Column {
        Column::from_ints(self.0.iter().map(|row| of(row) as i64))
    }

    /// A whole number that not every row has.
    fn whole_if_any(&self, of: impl Fn(&R) -> Option<usize>) -> Column {
        let cells = self.0.iter().map(|row| of(row).map(|cell| cell as i64));
        Column::Int(cells.collect())
    }

    fn number(&self, of: impl Fn(&R) -> f64) -> Column {
        Column::from_floats(self.0.iter().map(of))
    }

    fn yes_or_no(&self, of: impl Fn(&R) -> bool) -> Column {
        Column::from_bools(self.0.iter().map(of))
    }
}

impl Report<'_> {
    fn locus(&self) -> &str {
        self.locus.unwrap_or("")
    }

    fn allele(&self, place: usize, state: State) -> &str {
        self.genes[place].name_of(state)
    }
}

/// One row per haplotype and gene.
pub fn haplotypes(reports: &[Report<'_>], min_chromosomes: usize) -> Result<Frame> {
    struct Row<'a> {
        of: &'a Report<'a>,
        rank: usize,
        haplotype: &'a Listed,
        place: usize,
        allele: &'a str,
    }
    let mut rows = Vec::new();
    for of in reports {
        for (rank, haplotype) in (1..).zip(&of.haplotypes) {
            rows.extend(of.alleles_of(haplotype).map(|(place, allele)| Row {
                of,
                rank,
                haplotype,
                place,
                allele,
            }));
        }
    }
    let rows = Rows(rows);
    Frame::from_columns([
        ("locus", rows.text(|row| row.of.locus())),
        ("stretch_id", rows.whole(|row| row.of.id)),
        ("stretch_genes", rows.whole(|row| row.of.genes.len())),
        (
            "stretch_accounted",
            rows.number(|row| round_digits(row.of.stretch.accounted, 3)),
        ),
        (
            "stretch_settled",
            rows.yes_or_no(|row| row.of.stretch.run.settled),
        ),
        ("haplotype_id", rows.whole(|row| row.rank)),
        (
            "chromosomes",
            rows.number(|row| row.haplotype.chromosomes.value()),
        ),
        (
            "frequency",
            rows.number(|row| round_digits(row.haplotype.frequency, 4)),
        ),
        ("donors", rows.whole(|row| row.haplotype.donors)),
        ("donors_sure", rows.whole(|row| row.haplotype.donors_sure)),
        (
            "support",
            rows.text(|row| Support::of(row.haplotype.donors_sure).word()),
        ),
        (
            "common",
            rows.yes_or_no(|row| row.haplotype.chromosomes.on_at_least(min_chromosomes)),
        ),
        ("gene", rows.text(|row| &row.of.genes[row.place].name)),
        (
            "gene_at",
            rows.whole(|row| row.of.first_gene_at + row.place),
        ),
        ("allele", rows.text(|row| row.allele)),
    ])
}

/// One row per donor and stretch: its most likely two haplotypes.
pub fn donors(reports: &[Report<'_>], names: &[String]) -> Result<Frame> {
    let rows: Vec<(usize, &Carries)> = reports
        .iter()
        .flat_map(|of| of.donors.iter().map(move |carries| (of.id, carries)))
        .collect();
    let rows = Rows(rows);
    Frame::from_columns([
        ("donor", rows.text(|(_, donor)| &names[donor.donor])),
        ("stretch_id", rows.whole(|&(id, _)| id)),
        ("haplotype_a", rows.whole(|(_, donor)| donor.listed.0 + 1)),
        ("haplotype_b", rows.whole(|(_, donor)| donor.listed.1 + 1)),
        (
            "probability",
            rows.number(|(_, donor)| donor.probability.value()),
        ),
        (
            "alleles_missed",
            rows.text(|(_, donor)| donor.missed.join(";")),
        ),
        (
            "alleles_left_out",
            rows.text(|(_, donor)| donor.left_out.join(";")),
        ),
    ])
}

/// One row for every two alleles of a stretch that lie together on a
/// chromosome.
pub fn pairs(reports: &[Report<'_>], min_chromosomes: usize) -> Result<Frame> {
    struct Row<'a> {
        of: &'a Report<'a>,
        pair: &'a Together,
        /// The chromosomes of the cohort.
        all: f64,
        comes_with: (bool, bool),
    }
    let mut rows = Vec::new();
    for of in reports {
        let all = of.stretch.run.all_chromosomes();
        rows.extend(of.pairs.iter().map(|pair| Row {
            of,
            pair,
            all,
            comes_with: pair.comes_with(all, min_chromosomes),
        }));
    }
    let rows = Rows(rows);
    let written = |chromosomes: f64| limits::chromosomes(chromosomes).value();
    Frame::from_columns([
        ("locus", rows.text(|row| row.of.locus())),
        ("stretch_id", rows.whole(|row| row.of.id)),
        (
            "gene_a",
            rows.text(|row| &row.of.genes[row.pair.genes.0].name),
        ),
        (
            "allele_a",
            rows.text(|row| row.of.allele(row.pair.genes.0, row.pair.states.0)),
        ),
        (
            "gene_b",
            rows.text(|row| &row.of.genes[row.pair.genes.1].name),
        ),
        (
            "allele_b",
            rows.text(|row| row.of.allele(row.pair.genes.1, row.pair.states.1)),
        ),
        (
            "chromosomes_a",
            rows.number(|row| written(row.pair.chromosomes.0)),
        ),
        (
            "chromosomes_b",
            rows.number(|row| written(row.pair.chromosomes.1)),
        ),
        (
            "chromosomes_both",
            rows.number(|row| row.pair.both().value()),
        ),
        (
            "chromosomes_both_expected",
            rows.number(|row| written(row.pair.expected(row.all))),
        ),
        ("a_with_b", rows.number(|row| row.pair.shares().0.value())),
        ("b_with_a", rows.number(|row| row.pair.shares().1.value())),
        ("donors_both", rows.whole_if_any(|row| row.pair.donors_both)),
        ("donors_sure", rows.whole(|row| row.pair.donors_sure)),
        ("a_comes_with_b", rows.yes_or_no(|row| row.comes_with.0)),
        ("b_comes_with_a", rows.yes_or_no(|row| row.comes_with.1)),
        (
            "support",
            rows.text(|row| Support::of(row.pair.donors_sure).word()),
        ),
    ])
}

/// One row for every allele of every block.
pub fn blocks(reports: &[Report<'_>]) -> Result<Frame> {
    struct Row<'a> {
        of: &'a Report<'a>,
        rank: usize,
        block: &'a Block,
        place: usize,
        state: State,
    }
    let mut rows = Vec::new();
    for of in reports {
        for (rank, block) in (1..).zip(&of.blocks) {
            rows.extend(block.states.iter().map(|&(place, state)| Row {
                of,
                rank,
                block,
                place,
                state,
            }));
        }
    }
    let rows = Rows(rows);
    Frame::from_columns([
        ("locus", rows.text(|row| row.of.locus())),
        ("stretch_id", rows.whole(|row| row.of.id)),
        ("block_id", rows.whole(|row| row.rank)),
        ("block_alleles", rows.whole(|row| row.block.states.len())),
        (
            "chromosomes",
            rows.number(|row| row.block.written().value()),
        ),
        ("donors_sure", rows.whole(|row| row.block.donors_sure)),
        (
            "support",
            rows.text(|row| Support::of(row.block.donors_sure).word()),
        ),
        ("gene", rows.text(|row| &row.of.genes[row.place].name)),
        (
            "gene_at",
            rows.whole(|row| row.of.first_gene_at + row.place),
        ),
        (
            "allele",
            rows.text(|row| row.of.allele(row.place, row.state)),
        ),
    ])
}

/// One row for every two alleles of one gene that are seen in the same
/// donor.
pub fn same_gene(pairs: &[OneGene<'_>]) -> Result<Frame> {
    let rows = Rows(pairs.iter().collect());
    Frame::from_columns([
        ("gene", rows.text(|pair| &pair.gene.name)),
        (
            "allele_a",
            rows.text(|pair| pair.gene.name_of(pair.states.0)),
        ),
        (
            "allele_b",
            rows.text(|pair| pair.gene.name_of(pair.states.1)),
        ),
        ("donors_a", rows.whole(|pair| pair.donors.0)),
        ("donors_b", rows.whole(|pair| pair.donors.1)),
        ("donors_both", rows.whole(|pair| pair.donors.2)),
        (
            "donors_both_expected",
            rows.number(|pair| round_digits(pair.expected, 1)),
        ),
        ("p_value", rows.number(|pair| pair.p_value)),
        ("q_value", rows.number(|pair| pair.q_value)),
        (
            "more_than_chance",
            rows.yes_or_no(|pair| pair.more_than_chance()),
        ),
    ])
}
