//! `fasta regions`: where the framework and complementarity-determining
//! regions of V alleles lie ([`crate::seq::regions`]).

use std::path::PathBuf;

use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::info;
use crate::io::inputs::{self, Input};
use crate::io::tsv::write_tsv;
use crate::seq::load_database;
use crate::seq::regions::{chain_of, regions_for, NAMES};

/// What `fasta regions` is asked for.
#[derive(Debug, Clone)]
pub struct RegionsParams {
    /// The FASTA file with the alleles.
    pub fasta: PathBuf,
    /// Where the table of regions is written (tab-separated).
    pub output: PathBuf,
}

/// The columns of the table: the allele, its kind of chain, the allele
/// its regions were found in, and the first and last base of every region.
pub fn columns() -> Vec<String> {
    let mut names = vec![
        "allele_name".to_string(),
        "chain".to_string(),
        "regions_found_in".to_string(),
    ];
    for region in NAMES {
        names.push(format!("{}_first", region.to_lowercase()));
        names.push(format!("{}_last", region.to_lowercase()));
    }
    names
}

/// The table of regions of the alleles `(name, sequence)`, one row per
/// allele in their order.
pub fn regions_frame(alleles: &[(&str, &[u8])]) -> Result<Frame> {
    let marked = regions_for(alleles);
    let text =
        |of: &dyn Fn(usize) -> Option<String>| Column::Str((0..alleles.len()).map(of).collect());
    let mut frame = Frame::new();
    frame.push_column("allele_name", text(&|row| Some(alleles[row].0.to_string())))?;
    frame.push_column(
        "chain",
        text(&|row| chain_of(alleles[row].0).map(str::to_string)),
    )?;
    frame.push_column(
        "regions_found_in",
        text(&|row| marked[row].as_ref().map(|found| found.found_in.to_string())),
    )?;
    for region in NAMES {
        let place = |row: usize, last: bool| -> Option<i64> {
            let found = marked[row].as_ref()?;
            let region = found.regions.iter().find(|r| r.name == region)?;
            Some(if last { region.last } else { region.first } as i64)
        };
        for (ending, last) in [("first", false), ("last", true)] {
            frame.push_column(
                format!("{}_{ending}", region.to_lowercase()),
                Column::Int((0..alleles.len()).map(|row| place(row, last)).collect()),
            )?;
        }
    }
    Ok(frame)
}

/// Write the table of regions of the alleles of `fasta` to `output`.
pub fn run(params: &RegionsParams) -> Result<()> {
    let (fasta, output) = (params.fasta.as_path(), params.output.as_path());
    inputs::check(&[Input::fasta(fasta, "alleles")])?;
    inputs::check_output(output, &[fasta])?;
    let database = load_database(fasta)?;
    // An allele is known by the first word of its line in the file.
    let alleles: Vec<(&str, &[u8])> = database
        .iter()
        .map(|allele| {
            (
                allele.name.split_whitespace().next().unwrap_or(""),
                allele.sequence.as_bytes(),
            )
        })
        .collect();
    let frame = regions_frame(&alleles)?;
    let found = frame
        .column("regions_found_in")?
        .iter()
        .filter(|value| !value.is_missing())
        .count();
    let of_a_known_chain = frame
        .column("chain")?
        .iter()
        .filter(|value| !value.is_missing())
        .count();
    write_tsv(output, &frame)?;
    info!(
        "Regions found in {found} of {} alleles ({of_a_known_chain} of a kind of chain whose regions are known); table saved in {}",
        alleles.len(),
        output.display()
    );
    Ok(())
}
