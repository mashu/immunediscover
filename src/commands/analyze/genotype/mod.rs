//! `analyze genotype`: approximate per-gene genotypes for every donor
//! under a diploid assumption.
//!
//! An allele of a donor is a sequence with all its reads, whatever
//! stands beside it in the reads and however many rows the table has for
//! it ([`alleles`]). A donor is a name of the column `donor`: one in two wells has the reads
//! of both.

pub mod alleles;
pub mod call;

use std::collections::HashSet;
use std::path::{Path, PathBuf};

use self::alleles::{alleles_of, Row};
use self::call::{call_genotype, GenotypeCall, Limits, Zygosity};
use super::haplotypes::cohort;
use super::haplotypes::same_gene::{clearest_of_each_gene, of_one_gene};
use super::joined::say_who_lacks_genes;
use super::results::{self, Needs, COUNT};
use crate::error::Result;
use crate::frame::{format_float, round_digits, Column, Frame};
use crate::io::fasta::read_fasta;
use crate::io::inputs::{self, Input};
use crate::io::tsv::write_tsv;
use crate::logging::{counted, some_of};
use crate::{info, warn};

/// The copies of an allele, as the search writes them; and of a gene, as
/// this command does.
const COPIES: &str = "copies";

#[derive(Debug, Clone)]
pub struct GenotypeParams {
    pub input: PathBuf,
    pub output: PathBuf,
    pub donor_column: String,
    pub allele_column: String,
    pub gene_column: String,
    pub limits: Limits,
    /// FASTA whose identifiers are flagged as novel in the output.
    pub novel_fasta: Option<PathBuf>,
}

fn load_novel_names(path: &Path) -> Result<HashSet<String>> {
    if !path.is_file() {
        return Ok(HashSet::new());
    }
    Ok(read_fasta(path)?
        .iter()
        .map(|r| r.allele_name().to_string())
        .collect())
}

/// Warn of genes two of whose alleles are in the same donors more often
/// than one allele on each chromosome gives. Of such a gene the genotypes
/// are not those of one place in the genome, however many reads there are.
fn say_which_are_two_genes(rows: &[results::Row]) {
    let cohort = cohort::carried(rows);
    let pairs = of_one_gene(cohort.genes.values());
    let often = pairs.iter().filter(|pair| pair.far_more_than_chance());
    let clearest = clearest_of_each_gene(often);
    if clearest.is_empty() {
        return;
    }
    warn!(
        "{} two alleles in the same donors more often than one allele on each chromosome brings about: {}. One of the two is probably no allele of this gene but one of another that the database lacks, or an error that comes again and again; or the gene is there twice on a chromosome. The genotypes of {} are then not to be relied on. The column `segregates` of the search is false for a sequence that nearly every donor has",
        counted(clearest.len(), "gene has", "genes have"),
        some_of(clearest.iter().map(|pair| pair.in_words()), 5),
        if clearest.len() == 1 { "this gene" } else { "these genes" },
    );
}

/// What the table is read for.
fn needs(params: &GenotypeParams) -> Needs<'_> {
    Needs {
        gene: Some(&params.gene_column),
        count: true,
        ..Needs::names(&params.donor_column, &params.allele_column)
    }
}

/// Infer genotypes for every donor and gene of a search result table.
pub fn call_genotypes(params: &GenotypeParams) -> Result<Frame> {
    let (table, read) = results::read(&params.input, &needs(params))?;
    info!(
        "The table {} has {}",
        params.input.display(),
        counted(read.len(), "row", "rows")
    );

    let novel = match &params.novel_fasta {
        Some(path) => {
            let names = load_novel_names(path)?;
            info!(
                "{} names {} (--novel-fasta)",
                path.display(),
                counted(names.len(), "novel allele", "novel alleles")
            );
            Some(names)
        }
        None => None,
    };

    // How many copies the search found the reads to amount to.
    let copies: Vec<Option<f64>> = if table.has_column(COPIES) {
        table.floats(COPIES)?
    } else {
        vec![None; read.len()]
    };
    // What tells an allele from others: its sequence, or its name where
    // the table has no sequence for it.
    let rows: Vec<Row<'_>> = read
        .iter()
        .zip(copies)
        .map(|(row, copies)| Row {
            donor: &row.donor,
            gene: &row.gene,
            well: &row.well,
            name: &row.allele,
            identity: if row.sequence.is_empty() {
                &row.allele
            } else {
                &row.sequence
            },
            reads: row.count,
            copies,
        })
        .collect();
    let carried = alleles_of(&rows);
    let found: usize = carried.iter().map(|carried| carried.alleles.len()).sum();
    info!(
        "The donors carry {} in all (every sequence of a donor once, with all its reads: the column count, taken once per well)",
        counted(found, "allele", "alleles")
    );

    let mut donors = Vec::new();
    let mut genes = Vec::new();
    let mut calls: Vec<GenotypeCall> = Vec::new();
    let mut copies_of_gene: Vec<Option<f64>> = Vec::new();
    let mut novel_flags: Vec<(Option<bool>, Option<bool>)> = Vec::new();
    let mut considered = 0;
    // Donor, gene and name where two sequences of a donor have one name.
    let mut one_name: Vec<(&str, &str, &str)> = Vec::new();
    for carried in &carried {
        let enough: Vec<_> = carried
            .alleles
            .iter()
            .filter(|allele| allele.reads >= params.limits.min_count)
            .collect();
        if enough.is_empty() {
            continue;
        }
        // The alleles stand in the order of their names.
        if let Some(pair) = enough.windows(2).find(|pair| pair[0].name == pair[1].name) {
            one_name.push((carried.donor, carried.gene, pair[0].name));
        }
        considered += enough.len();
        donors.push(carried.donor);
        genes.push(carried.gene);
        // Of a gene all of whose alleles have a number of copies.
        let copies: Option<f64> = enough.iter().map(|allele| allele.copies).sum();
        copies_of_gene.push(copies.map(|copies| round_digits(copies, 1)));
        let labelled: Vec<(String, i64)> = enough
            .iter()
            .map(|allele| (allele.name.to_string(), allele.reads))
            .collect();
        let call = call_genotype(&labelled, params.limits);
        // Whether a called allele is in --novel-fasta, under any of its
        // names; nothing where no allele is called.
        let is_novel = |called: Option<usize>| -> Option<bool> {
            let (known, at) = (novel.as_ref()?, called?);
            Some(enough[at].names.iter().any(|name| known.contains(*name)))
        };
        novel_flags.push((is_novel(call.called[0]), is_novel(call.called[1])));
        calls.push(call);
    }
    info!(
        "{considered} of them have at least {} reads (--min-count) and are considered",
        params.limits.min_count
    );
    if let Some((donor, gene, name)) = one_name.first() {
        warn!(
            "{}: in {} two different sequences have one name (first: {name} of the gene {gene} in the donor {donor}). They are two alleles, and the result shows the name twice. Give every sequence a name of its own: `fasta add-hash` names the sequences of a FASTA file by their bases",
            params.input.display(),
            counted(one_name.len(), "donor and gene", "pairs of donor and gene")
        );
    }

    let mut results = Frame::from_columns([
        ("donor", Column::from_strings(donors)),
        ("gene", Column::from_strings(genes)),
        (
            "genotype",
            Column::from_strings(calls.iter().map(|c| c.zygosity.as_str())),
        ),
        (
            "allele_1",
            Column::from_strings(calls.iter().map(|c| c.allele_1.as_str())),
        ),
        (
            "allele_2",
            Column::from_strings(calls.iter().map(|c| c.allele_2.as_str())),
        ),
        (
            "count_1",
            Column::from_ints(calls.iter().map(|c| c.count_1)),
        ),
        (
            "count_2",
            Column::from_ints(calls.iter().map(|c| c.count_2)),
        ),
        (
            "share_1",
            Column::from_floats(calls.iter().map(|c| c.share_1)),
        ),
        (
            "share_2",
            Column::from_floats(calls.iter().map(|c| c.share_2)),
        ),
        ("ratio", Column::from_floats(calls.iter().map(|c| c.ratio))),
        (
            "second_missed",
            Column::Float(calls.iter().map(|c| c.second_missed).collect()),
        ),
        (
            "total_count",
            Column::from_ints(calls.iter().map(|c| c.total_count)),
        ),
        (
            "other_alleles",
            Column::from_strings(calls.iter().map(|c| c.other_alleles.as_str())),
        ),
    ])?;
    if table.has_column(COPIES) {
        results.push_column(COPIES, Column::Float(copies_of_gene))?;
    }
    // Which alleles are new is known only from --novel-fasta.
    if novel.is_some() {
        results.push_column(
            "novel_1",
            Column::Bool(novel_flags.iter().map(|f| f.0).collect()),
        )?;
        results.push_column(
            "novel_2",
            Column::Bool(novel_flags.iter().map(|f| f.1).collect()),
        )?;
    }
    write_tsv(&params.output, &results)?;

    let total = calls.len();
    info!(
        "{} called{}",
        counted(
            total,
            "genotype of a donor and a gene is",
            "genotypes of a donor and a gene are"
        ),
        if total > 0 { ":" } else { "" }
    );
    if total > 0 {
        let of = |zygosity: Zygosity| calls.iter().filter(|c| c.zygosity == zygosity).count();
        let share = |zygosity: Zygosity| -> String {
            let n = of(zygosity);
            format!(
                "{n} ({}%)",
                format_float(round_digits(100.0 * n as f64 / total as f64, 1))
            )
        };
        info!("  - homozygous: {}", share(Zygosity::Homozygous));
        info!("  - heterozygous: {}", share(Zygosity::Heterozygous));
        info!(
            "  - more than two alleles: {}",
            share(Zygosity::MoreThanTwo)
        );
        info!("  - undecided: {}", share(Zygosity::Undecided));
        if of(Zygosity::Undecided) > 0 {
            info!(
                "    They show one allele, with so few reads that a second could have been missed with a chance above {} (--max-missed)",
                params.limits.max_missed
            );
        }
    }
    say_which_are_two_genes(&read);
    say_who_lacks_genes(
        carried.iter().map(|of| (of.donor, of.gene)),
        "a donor with one allele of a gene may have inherited two and lost one, here and in the donors that are not named, and `homozygous` says only what is in the DNA",
    );
    info!("The genotypes are written to {}", params.output.display());
    Ok(results)
}

/// Run the command.
pub fn run(params: &GenotypeParams) -> Result<()> {
    let mut inputs = vec![
        Input::table(&params.input, "alleles found per donor").columns(&[
            &params.donor_column,
            &params.allele_column,
            &params.gene_column,
            COUNT,
        ]),
    ];
    if let Some(novel) = &params.novel_fasta {
        inputs.push(Input::fasta(novel, "novel alleles of --novel-fasta").may_be_empty());
    }
    inputs::check(&inputs)?;
    inputs::check_output(&params.output, &[&params.input])?;
    call_genotypes(params).map(|_| ())
}
