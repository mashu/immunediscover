//! `search genome`: where candidate sequences lie in a genome.
//!
//! Every candidate is looked for in the genome, in both orientations
//! ([`crate::align::genome`]). Its nearest place is written beside it:
//! chromosome, position, number of differences and of bases that were not
//! read; and with it the nearest place on any other chromosome, which says
//! how sure the first is ([`columns`]). With `--chromosome`, only the
//! candidates whose nearest place is on that chromosome are kept.
//!
//! A genome as FASTA is read as a stream, from a file or from the
//! internet, and is not stored. Of a genome as a 2bit file only stretches
//! are read: for the human assemblies that can be named, the regions that
//! hold immunoglobulin genes ([`source::Assembly::regions`]).

pub mod chromosome;
mod classes;
mod columns;
mod locate;
mod places;
pub mod source;

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use self::chromosome::{in_order, wanted_chromosome};
use self::columns::add_columns;
use self::locate::locate;
use self::source::Region;
use crate::error::{Error, Result};
use crate::frame::Column;
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{read_tsv, write_tsv, write_tsv_gz};
use crate::seq::dna::only_bases;
use crate::{info, warn};

#[derive(Debug, Clone)]
pub struct GenomeParams {
    pub tsv: PathBuf,
    pub output: PathBuf,
    /// Genomes: names of known assemblies, 2bit files, FASTA files, `-`
    /// for the standard input, or addresses.
    pub genomes: Vec<String>,
    /// Keep only the candidates whose nearest place is on this chromosome
    /// (`14`, `chr14`, `chromosome 14`).
    pub chromosome: Option<String>,
    /// Column with allele names.
    pub name_column: String,
    /// Columns concatenated into the sequence to look for.
    pub sequence_columns: Vec<String>,
    /// Regex that the header of a record of the wanted chromosome must
    /// match; one that does not is left out.
    pub tag: Option<String>,
    /// The share of the candidate's bases that must be known to be equal
    /// for a place to count: at most `1 - min_identity` of them differ or
    /// were not read.
    pub min_identity: f64,
    /// Stretches of a 2bit genome to search instead of the usual ones,
    /// written as for a genome browser.
    pub regions: Vec<String>,
}

/// `<output>.discarded.tsv` next to the result table.
fn discarded_path(output: &Path) -> PathBuf {
    let text = output.to_string_lossy();
    let base = text.strip_suffix(".gz").unwrap_or(&text);
    PathBuf::from(format!("{base}.discarded.tsv"))
}

/// Run the command. The result is gzip-compressed and written to `output`
/// with a `.gz` suffix. With `--chromosome`, the candidates that were
/// dropped are written to `<output>.discarded.tsv`, with the same columns.
pub fn run(params: &GenomeParams) -> Result<()> {
    let mut columns: Vec<&str> = vec![&params.name_column];
    columns.extend(params.sequence_columns.iter().map(String::as_str));
    inputs::check(&[Input::table(&params.tsv, "candidate alleles").columns(&columns)])?;
    // Looked at before the result is named: what lies under the name of
    // the result is no file the run reads.
    if inputs::is_fasta(&params.output) {
        // The genome given where the output belongs would be overwritten.
        return Err(Error::Inputs {
            problems: vec![format!(
                "{} (output): this is an existing FASTA file and would be overwritten. The output comes before the genome",
                params.output.display()
            )],
            misplaced: true,
        });
    }
    inputs::check_output_gz(&params.output, &[&params.tsv])?;
    if params.chromosome.is_some() {
        inputs::check_written(&discarded_path(&params.output))?;
    }
    let regions: Vec<Region> = params
        .regions
        .iter()
        .map(|text| Region::parse(text))
        .collect::<Result<_>>()?;
    let mut table = read_tsv(&params.tsv)?;
    let names = table.written(&params.name_column)?;
    let sequence_columns: Vec<&Column> = params
        .sequence_columns
        .iter()
        .map(|c| table.column(c))
        .collect::<Result<_>>()?;
    let sequences: Vec<String> = (0..table.nrows())
        .map(|row| {
            sequence_columns
                .iter()
                // A missing cell contributes nothing to the sequence.
                .map(|c| c.get(row))
                .filter(|cell| !cell.is_missing())
                .map(|cell| cell.text())
                .collect()
        })
        .collect();
    if let Some(row) = sequences.iter().position(|s| s.trim().is_empty()) {
        return Err(Error::invalid(format!(
            "{}: the candidate {} has no sequence in {} {}. Every candidate needs its bases there",
            params.tsv.display(),
            names[row],
            if params.sequence_columns.len() == 1 {
                "the column"
            } else {
                "the columns"
            },
            params.sequence_columns.join(", ")
        )));
    }

    let other_letters = sequences
        .iter()
        .filter(|sequence| !only_bases(&sequence.trim().to_ascii_uppercase()))
        .count();
    if other_letters > 0 {
        info!(
            "{other_letters} of {} candidates hold a letter other than A, C, G and T. An N says nothing: paired with a base of the genome, or where the genome holds an N, it is neither a difference nor an agreement. Any other letter is the same only as itself. A candidate of fewer than 30 bases is found only where the genome holds every one of its bases, so one with an N is found nowhere",
            sequences.len()
        );
    }

    let located = locate(params, &regions, &sequences)?;
    add_columns(&mut table, &located)?;

    // Where the candidates lie, chromosome by chromosome.
    let mut per_chromosome: BTreeMap<Option<&str>, usize> = BTreeMap::new();
    for place in located.iter().filter_map(|found| found.nearest.as_ref()) {
        *per_chromosome
            .entry(place.chromosome.as_deref())
            .or_default() += 1;
    }
    let mut per_chromosome: Vec<(Option<&str>, usize)> = per_chromosome.into_iter().collect();
    // Two names that are put at the same place keep the order of the map.
    per_chromosome.sort_by_cached_key(|(name, _)| in_order(*name));
    let nowhere = located
        .iter()
        .filter(|found| found.nearest.is_none())
        .count();
    let mut parts: Vec<String> = per_chromosome
        .iter()
        .map(|(name, count)| match name {
            Some(name) => format!("chromosome {name}: {count}"),
            None => format!("no chromosome: {count}"),
        })
        .collect();
    if nowhere > 0 {
        parts.push(format!("no place near enough: {nowhere}"));
    }
    info!(
        "{} sequences processed. Nearest place by {}",
        table.nrows(),
        parts.join(", ")
    );
    if nowhere > 0 {
        info!(
            "A candidate without a place has none in what was read of the genome. Of the known genomes only the regions with heavy-chain genes and their relatives are read; for other genes give --region, or the genome as a whole"
        );
    }
    // A place on another chromosome that is just as near.
    let ambiguous = located.iter().filter(|found| found.is_ambiguous()).count();
    if ambiguous > 0 {
        warn!(
            "{ambiguous} candidates have an equally near place on another chromosome (columns genome_other_chromosome, genome_other_position, genome_other_distance)"
        );
    }
    let partly_read = located
        .iter()
        .filter_map(|found| found.nearest.as_ref())
        .filter(|place| place.nearness.unread > 0)
        .count();
    if partly_read > 0 {
        info!(
            "Candidates whose nearest place holds bases that were not read (an N in the candidate or in the genome): {partly_read}. The column genome_unread says how many, and genome_distance counts the differences among the others"
        );
    }

    let output = always_gz(&params.output);
    let Some(wanted) = params.chromosome.as_deref().map(wanted_chromosome) else {
        write_tsv_gz(&output, &table)?;
        info!("Result saved in {}", output.display());
        return Ok(());
    };
    let mask: Vec<bool> = located.iter().map(|found| found.kept).collect();
    let kept = mask.iter().filter(|kept| **kept).count();
    info!("{kept} of them lie on chromosome {wanted} and are kept");
    write_tsv_gz(&output, &table.filter(&mask))?;
    info!("Filtered result saved in {}", output.display());
    let dropped: Vec<bool> = mask.iter().map(|kept| !kept).collect();
    let discarded_file = discarded_path(&params.output);
    write_tsv(&discarded_file, &table.filter(&dropped))?;
    info!(
        "{} discarded sequences listed in {}",
        dropped.iter().filter(|dropped| **dropped).count(),
        discarded_file.display()
    );
    Ok(())
}
