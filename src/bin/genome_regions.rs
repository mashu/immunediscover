//! Where in a genome the immunoglobulin genes lie.
//!
//! `search genome` looks for candidate alleles in the stretches of a
//! genome that hold immunoglobulin genes, and fetches only those
//! stretches from the genome file on the server. Which stretches these
//! are is worked out here, once per assembly: the whole genome is read
//! through, every place that resembles one of the known alleles is noted,
//! and places near each other are joined into regions.
//!
//! ```text
//! cargo genome-regions hg38.p14 https://.../hg38.p14.fa.gz regions.tsv web/db/kiarva/IGHV.fasta web/db/kiarva/IGHJ.fasta
//! ```
//!
//! The rows written (`assembly`, `record`, `start`, `end`, `places`; the
//! start counted from 0, the end the base after the last) are appended to
//! `src/commands/search/genome/regions.tsv`, which is built into the
//! program.

use std::collections::BTreeMap;
use std::io::Write;
use std::path::PathBuf;
use std::process::ExitCode;

use clap::Parser;

use immunediscover::align::genome::GenomeSearch;
use immunediscover::cli::validators::{count, share};
use immunediscover::commands::search::genome::source::{Origin, Source};
use immunediscover::error::{Error, Result};
use immunediscover::io::fasta::{identifier_of, read_fasta, FastaStream};
use immunediscover::logging::{error_line, streams::say};

#[derive(Debug, Parser)]
#[command(
    name = "genome-regions",
    about = "List the regions of a genome that hold immunoglobulin genes"
)]
struct Args {
    /// Name of the assembly in the table (hg38.p14, hs1, hg19.p13).
    assembly: String,
    /// The genome as FASTA: a file or an address. It is read once and not
    /// stored.
    genome: String,
    /// Where to write the regions (tab-separated, with a header).
    output: PathBuf,
    /// Known alleles to look for (FASTA); several files are pooled.
    #[arg(required = true)]
    alleles: Vec<PathBuf>,
    /// How near a place must be to an allele to count (0-1).
    #[arg(long, default_value_t = 0.8, value_parser = share, allow_negative_numbers = true)]
    min_identity: f64,
    /// Places closer than this many bases are joined into one region.
    #[arg(long, default_value_t = 200_000, value_parser = count, allow_negative_numbers = true)]
    join_within: usize,
    /// Bases added on both sides of a region.
    #[arg(long, default_value_t = 20_000, value_parser = count, allow_negative_numbers = true)]
    margin: usize,
    /// Alleles shorter than this are left out: they occur by chance.
    #[arg(long, default_value_t = 40, value_parser = count, allow_negative_numbers = true)]
    min_length: usize,
}

/// Join stretches (sorted by start) that lie within `join_within` of each
/// other, widen each region by `margin` and keep it inside the record.
/// Returns `(start, end, places)`.
fn regions_of(
    mut stretches: Vec<(usize, usize)>,
    join_within: usize,
    margin: usize,
    length: usize,
) -> Vec<(usize, usize, usize)> {
    stretches.sort_unstable();
    let mut regions: Vec<(usize, usize, usize)> = Vec::new();
    for (start, end) in stretches {
        match regions.last_mut() {
            Some(last) if start <= last.1.saturating_add(join_within) => {
                last.1 = last.1.max(end);
                last.2 += 1;
            }
            _ => regions.push((start, end, 1)),
        }
    }
    for region in &mut regions {
        region.0 = region.0.saturating_sub(margin);
        region.1 = region.1.saturating_add(margin).min(length);
    }
    regions
}

fn run(args: &Args) -> Result<()> {
    let mut sequences: Vec<String> = Vec::new();
    for path in &args.alleles {
        for record in read_fasta(path)? {
            if record.sequence.len() >= args.min_length {
                sequences.push(record.sequence.to_ascii_uppercase());
            }
        }
    }
    sequences.sort_unstable();
    sequences.dedup();
    say(&format!(
        "{} different alleles to look for",
        sequences.len()
    ));
    let texts: Vec<&str> = sequences.iter().map(String::as_str).collect();
    let search = GenomeSearch::new(&texts, args.min_identity, 1)?.keeping_every_place();

    let origin = Origin::of(&args.genome)?;
    let mut source = Source::open(&origin)?;
    let mut bases: Vec<u8> = Vec::new();
    let mut rows: Vec<(String, usize, usize, usize)> = Vec::new();
    let mut records = 0usize;
    let read = (|| -> Result<()> {
        let mut stream = FastaStream::new(&mut source.reader, origin.label());
        while let Some(header) = stream.next_record(&mut bases)? {
            search.search(records, 0, &bases);
            records += 1;
            let stretches: Vec<(usize, usize)> = search
                .every_place()
                .into_iter()
                .map(|(_, start, end)| (start, end))
                .collect();
            let name = identifier_of(&header).to_string();
            let found = regions_of(stretches, args.join_within, args.margin, bases.len());
            say(&format!(
                "{name}: {} bases, {} region(s)",
                bases.len(),
                found.len()
            ));
            for (start, end, places) in found {
                rows.push((name.clone(), start, end, places));
            }
        }
        Ok(())
    })();
    if let Err(error) = read {
        return Err(source.abandon().unwrap_or(error));
    }
    source.finish()?;

    let mut out = std::fs::File::create(&args.output).map_err(|e| Error::io(&args.output, e))?;
    writeln!(out, "assembly\trecord\tstart\tend\tplaces")?;
    let mut bases_kept: BTreeMap<&str, usize> = BTreeMap::new();
    for (record, start, end, places) in &rows {
        writeln!(out, "{}\t{record}\t{start}\t{end}\t{places}", args.assembly)?;
        *bases_kept.entry(record.as_str()).or_default() += end.saturating_sub(*start);
    }
    say(&format!(
        "{records} records read; {} regions on {} records, {} bases in all",
        rows.len(),
        bases_kept.len(),
        bases_kept.values().sum::<usize>()
    ));
    Ok(())
}

fn main() -> ExitCode {
    match run(&Args::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            say(&error_line(&format!("error: {error}")));
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn places_near_each_other_become_one_region_with_a_margin() {
        let stretches = vec![
            (5_000, 5_300),
            (900_000, 900_300),
            (5_200, 5_500),
            (150_000, 150_300),
        ];
        let regions = regions_of(stretches, 200_000, 20_000, 910_000);
        assert_eq!(regions, [(0, 170_300, 3), (880_000, 910_000, 1)]);
    }
}
