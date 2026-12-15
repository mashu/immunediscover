//! `analyze genotype`: approximate per-gene genotypes for every donor
//! under a diploid assumption.
//!
//! An allele of a donor is a sequence with all its reads, whatever
//! stands beside it in the reads and however many rows the table has for
//! it ([`alleles`]). A donor is a `case`: one in two wells has the reads
//! of both.

pub mod alleles;
pub mod call;

use std::collections::HashSet;
use std::path::{Path, PathBuf};

use self::alleles::{alleles_of, Row};
use self::call::{call_genotype, GenotypeCall, Zygosity};
use crate::error::{Error, Result};
use crate::frame::{format_float, round_digits, Column, Frame};
use crate::io::fasta::read_fasta;
use crate::io::inputs::{self, Input};
use crate::io::tsv::{read_tsv, write_tsv};
use crate::logging::counted;
use crate::{info, warn};

#[derive(Debug, Clone)]
pub struct GenotypeParams {
    pub input: PathBuf,
    pub output: PathBuf,
    pub case_column: String,
    pub allele_column: String,
    pub gene_column: String,
    /// Minimum reads of an allele in a donor.
    pub mincount: i64,
    /// Minimum count relative to the major allele to be called.
    pub min_ratio: f64,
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

/// The cells of a column as text; a missing one is empty.
fn text(table: &Frame, column: &str) -> Result<Vec<String>> {
    Ok(table
        .column(column)?
        .iter()
        .map(|value| {
            if value.is_missing() {
                String::new()
            } else {
                value.text()
            }
        })
        .collect())
}

/// The reads of every row.
fn counts_of(table: &Frame, file: &Path) -> Result<Vec<i64>> {
    table
        .ints("count")?
        .iter()
        .enumerate()
        .map(|(row, count)| {
            count.ok_or_else(|| {
                Error::parse(
                    file,
                    format!(
                        "the column 'count' is empty in row {} of the table. Every row needs the number of reads of its allele",
                        row + 1
                    ),
                )
            })
        })
        .collect()
}

/// Infer genotypes for every donor and gene of a search result table.
pub fn call_genotypes(params: &GenotypeParams) -> Result<Frame> {
    let table = read_tsv(&params.input)?;
    table.require_cells(&[
        &params.case_column,
        &params.allele_column,
        &params.gene_column,
    ])?;
    info!(
        "Loaded {} from input file",
        counted(table.nrows(), "row", "rows")
    );

    let novel = match &params.novel_fasta {
        Some(path) => {
            let names = load_novel_names(path)?;
            info!(
                "Loaded {} from FASTA",
                counted(names.len(), "novel allele", "novel alleles")
            );
            Some(names)
        }
        None => None,
    };

    if !table.has_column("count") {
        // Names the file; the hint says where such a table comes from.
        return Err(Error::invalid(format!(
            "{}. This command reads the result of `{} search exact`",
            table.index_of("count").expect_err("the column is missing"),
            crate::logging::program::name()
        )));
    }
    let donors = text(&table, &params.case_column)?;
    let genes = text(&table, &params.gene_column)?;
    let names = text(&table, &params.allele_column)?;
    let counts = counts_of(&table, &params.input)?;
    let wells = if table.has_column("well") {
        text(&table, "well")?
    } else {
        vec![String::new(); table.nrows()]
    };
    // What tells an allele from others: its sequence, or its name where
    // the table has no sequence for it.
    let sequences = if table.has_column("sequence") {
        text(&table, "sequence")?
            .into_iter()
            .map(|sequence| sequence.to_ascii_uppercase())
            .collect()
    } else {
        vec![String::new(); table.nrows()]
    };
    let rows: Vec<Row<'_>> = (0..table.nrows())
        .map(|row| Row {
            donor: &donors[row],
            gene: &genes[row],
            well: &wells[row],
            name: &names[row],
            identity: if sequences[row].is_empty() {
                &names[row]
            } else {
                &sequences[row]
            },
            reads: counts[row],
        })
        .collect();
    let carried = alleles_of(&rows);
    let found: usize = carried.iter().map(|carried| carried.alleles.len()).sum();
    info!(
        "Alleles of donors: {} (every sequence of a donor once, with all its reads: the column count, taken once per well)",
        found
    );

    let mut cases = Vec::new();
    let mut genes = Vec::new();
    let mut calls: Vec<GenotypeCall> = Vec::new();
    let mut novel_flags: Vec<(bool, bool)> = Vec::new();
    let mut considered = 0;
    // Donor, gene and name where two sequences of a donor have one name.
    let mut one_name: Vec<(&str, &str, &str)> = Vec::new();
    for carried in &carried {
        let enough: Vec<_> = carried
            .alleles
            .iter()
            .filter(|allele| allele.reads >= params.mincount)
            .collect();
        if enough.is_empty() {
            continue;
        }
        // The alleles stand in the order of their names.
        if let Some(pair) = enough.windows(2).find(|pair| pair[0].name == pair[1].name) {
            one_name.push((carried.donor, carried.gene, pair[0].name));
        }
        considered += enough.len();
        cases.push(carried.donor);
        genes.push(carried.gene);
        let labelled: Vec<(String, i64)> = enough
            .iter()
            .map(|allele| (allele.name.to_string(), allele.reads))
            .collect();
        let call = call_genotype(&labelled, params.min_ratio);
        let is_novel = |position: Option<usize>| -> bool {
            match (&novel, position) {
                (Some(known), Some(i)) => enough[i].names.iter().any(|name| known.contains(*name)),
                _ => false,
            }
        };
        novel_flags.push((is_novel(call.top[0]), is_novel(call.top[1])));
        calls.push(call);
    }
    info!(
        "Of these, with at least {} reads (--min-count) and so considered: {}",
        params.mincount, considered
    );
    if let Some((donor, gene, name)) = one_name.first() {
        warn!(
            "{}: in {} two different sequences have one name (first: {name} of the gene {gene} in the donor {donor}). They are two alleles, and the result shows the name twice. Give every sequence a name of its own: `fasta add-hash` names the sequences of a FASTA file by their bases",
            params.input.display(),
            counted(one_name.len(), "donor and gene", "pairs of donor and gene")
        );
    }

    let results = Frame::from_columns([
        ("case", Column::from_strings(cases)),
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
            "total_count",
            Column::from_ints(calls.iter().map(|c| c.total_count)),
        ),
        (
            "other_alleles",
            Column::from_strings(calls.iter().map(|c| c.other_alleles.as_str())),
        ),
        (
            "novel_1",
            Column::from_bools(novel_flags.iter().map(|f| f.0)),
        ),
        (
            "novel_2",
            Column::from_bools(novel_flags.iter().map(|f| f.1)),
        ),
    ])?;
    write_tsv(&params.output, &results)?;

    let total = calls.len();
    info!("Genotypes called:");
    info!("  Total case-gene combinations: {total}");
    if total > 0 {
        let share = |zygosity: Option<Zygosity>| -> String {
            let n = calls
                .iter()
                .filter(|c| Some(c.zygosity) == zygosity)
                .count();
            format!(
                "{n} ({}%)",
                format_float(round_digits(100.0 * n as f64 / total as f64, 1))
            )
        };
        info!("  Homozygous: {}", share(Some(Zygosity::Homozygous)));
        info!("  Heterozygous: {}", share(Some(Zygosity::Heterozygous)));
        info!(
            "  More than two alleles: {}",
            share(Some(Zygosity::MoreThanTwo))
        );
    }
    info!("  Results saved to: {}", params.output.display());
    Ok(results)
}

/// Run the command.
pub fn run(params: &GenotypeParams) -> Result<()> {
    let mut inputs = vec![
        Input::table(&params.input, "alleles found per donor").columns(&[
            &params.case_column,
            &params.allele_column,
            &params.gene_column,
        ]),
    ];
    if let Some(novel) = &params.novel_fasta {
        inputs.push(Input::fasta(novel, "novel alleles of --novel-fasta").may_be_empty());
    }
    inputs::check(&inputs)?;
    inputs::check_output(&params.output, &[&params.input])?;
    info!("Calling genotypes");
    call_genotypes(params).map(|_| ())
}
