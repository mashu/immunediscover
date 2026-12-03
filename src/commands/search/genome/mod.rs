//! `search genome`: where candidate sequences lie in a genome.
//!
//! Every candidate is looked for in the genome, in both orientations
//! ([`crate::align::genome`]). Its nearest place is written beside it:
//! chromosome, position and number of differences; and with it the
//! nearest place on any other chromosome, which says how sure the first
//! is. With `--chromosome`, only the candidates whose nearest place is on
//! that chromosome are kept.
//!
//! A genome as FASTA is read as a stream, from a file or from the
//! internet, and is not stored. Of a genome as a 2bit file only stretches
//! are read: for the human assemblies that can be named, the regions that
//! hold immunoglobulin genes ([`source::Assembly::regions`]).

pub mod chromosome;
pub mod source;

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

use self::chromosome::{chromosome_of, wanted_chromosome};
use self::source::{Origin, Region, Source};
use crate::align::genome::{GenomeSearch, Place, Places};
use crate::commands::preprocess::pattern::compile;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::io::fasta::{identifier_of, FastaStream};
use crate::io::inputs::{self, Input};
use crate::io::path::always_gz;
use crate::io::tsv::{read_tsv, write_tsv, write_tsv_gz};
use crate::io::twobit::{FileRanges, Ranges, TwoBit, UrlRanges};
use crate::logging::{with_thousands, Progress};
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
    /// Regex that the header of a record must also match to count as the
    /// wanted chromosome.
    pub tag: Option<String>,
    /// A place counts when it differs from the candidate in at most
    /// `1 - min_identity` of the candidate's bases.
    pub min_identity: f64,
    /// Stretches of a 2bit genome to search instead of the usual ones,
    /// written as for a genome browser.
    pub regions: Vec<String>,
}

/// The chromosomes that are told apart; every record of a genome belongs
/// to one of them or to none.
const CHROMOSOMES: [&str; 25] = [
    "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17",
    "18", "19", "20", "21", "22", "X", "Y", "M",
];
/// Records that belong to no chromosome.
const NO_CHROMOSOME: usize = CHROMOSOMES.len();
/// Records of the wanted chromosome that `--header-pattern` leaves out.
const LEFT_OUT: usize = CHROMOSOMES.len() + 1;
const CLASSES: usize = CHROMOSOMES.len() + 2;

/// The class of records a chromosome is searched as.
fn class_of(chromosome: Option<&str>) -> usize {
    let Some(name) = chromosome else {
        return NO_CHROMOSOME;
    };
    let name = if name == "MT" { "M" } else { name };
    CHROMOSOMES
        .iter()
        .position(|known| *known == name)
        .unwrap_or(NO_CHROMOSOME)
}

/// A stretch of a genome that was searched.
#[derive(Debug, Clone)]
struct Record {
    /// Full header line, or the name of the record of a 2bit file.
    header: String,
    genome: String,
    chromosome: Option<String>,
    /// Where in the record the stretch starts, from 0.
    offset: usize,
}

impl Record {
    fn name(&self) -> &str {
        identifier_of(&self.header)
    }
}

/// A place of a candidate in a genome.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Location {
    pub genome: String,
    /// The chromosome of the record, if it belongs to one (`14`, `X`).
    pub chromosome: Option<String>,
    /// The name of the record (`chr14`, `chr14_KI270846v1_alt`).
    pub record: String,
    /// First and last base of the place in the record, counted from 1.
    pub start: usize,
    pub end: usize,
    pub minus_strand: bool,
    pub differences: usize,
    pub cigar: String,
    /// The bases of the genome at the place, written like the candidate.
    pub sequence: String,
}

impl Location {
    fn of(place: &Place, records: &[Record]) -> Self {
        let record = &records[place.record];
        let start = record.offset + place.start + 1;
        Location {
            genome: record.genome.clone(),
            chromosome: record.chromosome.clone(),
            record: record.name().to_string(),
            start,
            end: start + place.reference.len().max(1) - 1,
            minus_strand: place.minus_strand,
            differences: place.differences,
            cigar: place.cigar.clone(),
            sequence: place.reference.clone(),
        }
    }

    fn position(&self) -> String {
        format!("{}:{}", self.record, self.start)
    }
}

/// What the search found for one candidate.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Located {
    /// Its nearest place in the genome.
    pub nearest: Option<Location>,
    /// Its nearest place on any other chromosome.
    pub other: Option<Location>,
    /// With a wanted chromosome: no place off it is nearer than the one
    /// on it. Without one: a place was found.
    pub kept: bool,
}

impl Located {
    fn of(places: &Places, records: &[Record], wanted: Option<usize>) -> Self {
        // Fewest differences first; among equals the wanted chromosome,
        // then the order in which the genome was read.
        let mut found: Vec<(usize, &Place)> = places
            .iter()
            .enumerate()
            .filter_map(|(class, place)| place.as_ref().map(|place| (class, place)))
            .collect();
        found.sort_by_key(|(class, place)| {
            (
                place.differences,
                Some(*class) != wanted,
                place.record,
                place.start,
            )
        });
        let nearest = found.first().map(|(_, place)| Location::of(place, records));
        let other = found.get(1).map(|(_, place)| Location::of(place, records));
        let kept = match (wanted, found.first()) {
            (_, None) => false,
            (None, Some(_)) => true,
            (Some(wanted), Some((class, _))) => *class == wanted,
        };
        Located {
            nearest,
            other,
            kept,
        }
    }
}

/// The regions to read of a 2bit genome: those asked for; or those of
/// the assembly, if it is a known one; or every record whole.
fn regions_of<R: Ranges>(
    genome: &mut TwoBit<R>,
    origin: &Origin,
    asked: &[Region],
) -> Result<Vec<Region>> {
    let mut regions = if !asked.is_empty() {
        asked.to_vec()
    } else if let Origin::TwoBit {
        assembly: Some(assembly),
        ..
    } = origin
    {
        assembly.regions()
    } else {
        let names: Vec<String> = genome.names().map(str::to_string).collect();
        names
            .into_iter()
            .map(|record| Region {
                record,
                start: 0,
                end: usize::MAX,
            })
            .collect()
    };
    for region in &mut regions {
        region.end = region.end.min(genome.length(&region.record)?);
    }
    Ok(regions)
}

/// Look for `sequences` in every genome and tell for each where it lies.
///
/// The genomes are pooled: the nearest place is the nearest over all of
/// them. `wanted` is the chromosome the candidates should lie on, if one
/// is asked for, and `tag` what the header of a record must also match to
/// count as that chromosome. `regions` are the stretches to read of 2bit
/// genomes in place of the usual ones.
pub fn locate_sequences(
    genomes: &[String],
    sequences: &[String],
    wanted: Option<&str>,
    tag: Option<&str>,
    min_identity: f64,
    regions: &[Region],
) -> Result<Vec<Located>> {
    let tag = tag.map(compile).transpose()?;
    let wanted = wanted.map(wanted_chromosome);
    let wanted_class = wanted.as_deref().map(|name| class_of(Some(name)));
    // Equal sequences are looked for once.
    let mut number_of: HashMap<String, usize> = HashMap::new();
    let mut distinct: Vec<String> = Vec::new();
    let of_row: Vec<usize> = sequences
        .iter()
        .map(|sequence| {
            let key = sequence.trim().to_ascii_uppercase();
            *number_of.entry(key.clone()).or_insert_with(|| {
                distinct.push(key);
                distinct.len() - 1
            })
        })
        .collect();
    let texts: Vec<&str> = distinct.iter().map(String::as_str).collect();
    let search = GenomeSearch::new(&texts, min_identity, CLASSES)?;

    let mut records: Vec<Record> = Vec::new();
    let mut on_chromosome = 0usize;
    // The class of a record, and whether it counts as the wanted chromosome.
    let classed = |header: &str, chromosome: Option<&str>| -> (usize, bool) {
        let class = class_of(chromosome);
        if Some(class) != wanted_class {
            return (class, false);
        }
        if tag
            .as_ref()
            .is_none_or(|tag| tag.is_match(header).unwrap_or(false))
        {
            (class, true)
        } else {
            (LEFT_OUT, false)
        }
    };
    let mut bases: Vec<u8> = Vec::new();
    for genome in genomes {
        let origin = Origin::of(genome)?;
        let label = origin.label();
        let progress_of = || Progress::new("Searching", "Searched", "bases", 0);
        if let Origin::TwoBit {
            location, remote, ..
        } = &origin
        {
            let source: Box<dyn Ranges> = if *remote {
                Box::new(UrlRanges::new(location.clone()))
            } else {
                Box::new(FileRanges::open(Path::new(location))?)
            };
            let mut twobit = TwoBit::open(source)?;
            let wanted_regions = regions_of(&mut twobit, &origin, regions)?;
            let total: usize = wanted_regions.iter().map(|r| r.end - r.start).sum();
            info!(
                "Reading {} stretch(es) of {label}, {} bases in all, from {location}. The rest of the genome is not read.",
                wanted_regions.len(),
                with_thousands(total)
            );
            let progress = progress_of();
            for region in &wanted_regions {
                let stretch = twobit.bases(&region.record, region.start, region.end)?;
                let chromosome = chromosome_of(&region.record);
                let (class, counts) = classed(&region.record, chromosome.as_deref());
                on_chromosome += usize::from(counts);
                search.search(records.len(), class, &stretch);
                progress.add(stretch.len());
                records.push(Record {
                    header: region.record.clone(),
                    genome: label.clone(),
                    chromosome,
                    offset: region.start,
                });
            }
            progress.finish();
            if let Some((requests, bytes)) = twobit.source().fetched() {
                info!(
                    "{} bytes were fetched in {requests} requests",
                    with_thousands(bytes)
                );
            }
            continue;
        }
        if !regions.is_empty() {
            return Err(Error::invalid(format!(
                "--region reads stretches of a genome, which needs the genome as a 2bit file or one of the known genomes; {label} is read from start to end"
            )));
        }
        match &origin {
            Origin::Internet { url } => {
                info!("Reading the genome from {url}. It is searched while it arrives and not stored.")
            }
            _ => info!("Reading the genome from {label}"),
        }
        let mut source = Source::open(&origin)?;
        let progress = progress_of();
        let mut seen = 0usize;
        let read = (|| -> Result<()> {
            let mut stream = FastaStream::new(&mut source.reader, label.clone());
            while let Some(header) = stream.next_record(&mut bases)? {
                let chromosome = chromosome_of(&header);
                let (class, counts) = classed(&header, chromosome.as_deref());
                on_chromosome += usize::from(counts);
                seen += 1;
                search.search(records.len(), class, &bases);
                progress.add(bases.len());
                records.push(Record {
                    header,
                    genome: label.clone(),
                    chromosome,
                    offset: 0,
                });
            }
            Ok(())
        })();
        if let Err(error) = read {
            // A download that broke off shows as a damaged stream; the
            // reason curl gives is the better message.
            return Err(source.abandon().unwrap_or(error));
        }
        source.finish()?;
        progress.finish();
        if seen == 0 {
            return Err(Error::invalid(format!(
                "The genome from {label} holds no sequences"
            )));
        }
    }
    if let (Some(wanted), 0) = (&wanted, on_chromosome) {
        let examples: Vec<&str> = records.iter().take(3).map(|r| r.header.as_str()).collect();
        return Err(Error::invalid(format!(
            "No record of the genome belongs to chromosome {wanted}, so nothing can be said about the candidates. Its records start with: {}. Check --chromosome{}",
            examples.join(" | "),
            if tag.is_some() { " and --header-pattern" } else { "" }
        )));
    }
    match &wanted {
        Some(wanted) => info!(
            "{} genome records searched, {} of them of chromosome {wanted}",
            with_thousands(records.len()),
            with_thousands(on_chromosome)
        ),
        None => info!("{} genome records searched", with_thousands(records.len())),
    }
    let places = search.finish();
    Ok(of_row
        .iter()
        .map(|&number| Located::of(&places[number], &records, wanted_class))
        .collect())
}

/// `<output>.discarded.tsv` next to the result table.
fn discarded_path(output: &Path) -> PathBuf {
    let text = output.to_string_lossy();
    let base = text.strip_suffix(".gz").unwrap_or(&text);
    PathBuf::from(format!("{base}.discarded.tsv"))
}

/// The columns the command adds, in the order of the table.
pub const COLUMNS: [&str; 12] = [
    "genome",
    "genome_chromosome",
    "genome_record",
    "genome_start",
    "genome_end",
    "genome_strand",
    "genome_distance",
    "genome_cigar",
    "genome_sequence",
    "genome_other_chromosome",
    "genome_other_position",
    "genome_other_distance",
];

/// Write what was found beside every candidate.
fn add_columns(table: &mut Frame, located: &[Located]) -> Result<()> {
    let texts = |value: &dyn Fn(&Located) -> Option<String>| {
        Column::Str(located.iter().map(value).collect())
    };
    let numbers = |value: &dyn Fn(&Located) -> Option<usize>| {
        Column::Int(
            located
                .iter()
                .map(|found| value(found).map(|n| n as i64))
                .collect(),
        )
    };
    let nearest = |found: &Located| found.nearest.clone();
    let other = |found: &Located| found.other.clone();
    for name in COLUMNS {
        let column = match name {
            "genome" => texts(&|f| nearest(f).map(|place| place.genome)),
            "genome_chromosome" => texts(&|f| nearest(f).and_then(|place| place.chromosome)),
            "genome_record" => texts(&|f| nearest(f).map(|place| place.record)),
            "genome_start" => numbers(&|f| nearest(f).map(|place| place.start)),
            "genome_end" => numbers(&|f| nearest(f).map(|place| place.end)),
            "genome_strand" => texts(&|f| {
                nearest(f).map(|place| if place.minus_strand { "-" } else { "+" }.to_string())
            }),
            "genome_distance" => numbers(&|f| nearest(f).map(|place| place.differences)),
            "genome_cigar" => texts(&|f| nearest(f).map(|place| place.cigar)),
            "genome_sequence" => texts(&|f| nearest(f).map(|place| place.sequence)),
            "genome_other_chromosome" => texts(&|f| other(f).and_then(|place| place.chromosome)),
            "genome_other_position" => texts(&|f| other(f).map(|place| place.position())),
            _ => numbers(&|f| other(f).map(|place| place.differences)),
        };
        table.set_column(name, column)?;
    }
    Ok(())
}

/// Run the command. The result is gzip-compressed and written to `output`
/// with a `.gz` suffix. With `--chromosome`, the candidates that were
/// dropped are written to `<output>.discarded.tsv`, with the same columns.
pub fn run(params: &GenomeParams) -> Result<()> {
    let mut columns: Vec<&str> = vec![&params.name_column];
    columns.extend(params.sequence_columns.iter().map(String::as_str));
    inputs::check(&[Input::table(&params.tsv, "candidate alleles").columns(&columns)])?;
    inputs::check_output(&params.output, &[&params.tsv])?;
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
    let regions: Vec<Region> = params
        .regions
        .iter()
        .map(|text| Region::parse(text))
        .collect::<Result<_>>()?;
    info!("Genome search: where do the candidates lie?");
    let mut table = read_tsv(&params.tsv)?;
    let name_column = table.column(&params.name_column)?;
    let names: Vec<String> = name_column.iter().map(|v| v.julia_string()).collect();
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
                .map(|cell| cell.julia_string())
                .collect()
        })
        .collect();
    if let Some(row) = sequences.iter().position(|s| s.trim().is_empty()) {
        return Err(Error::invalid(format!(
            "Candidate '{}' has no sequence in column(s) {}",
            names[row],
            params.sequence_columns.join(", ")
        )));
    }

    let located = locate_sequences(
        &params.genomes,
        &sequences,
        params.chromosome.as_deref(),
        params.tag.as_deref(),
        params.min_identity,
        &regions,
    )?;
    add_columns(&mut table, &located)?;

    // Where the candidates lie, chromosome by chromosome.
    let mut per_chromosome: BTreeMap<(usize, String), usize> = BTreeMap::new();
    for place in located.iter().filter_map(|found| found.nearest.as_ref()) {
        let name = place.chromosome.clone();
        let key = (
            class_of(name.as_deref()),
            name.unwrap_or_else(|| "no chromosome".to_string()),
        );
        *per_chromosome.entry(key).or_default() += 1;
    }
    let nowhere = located
        .iter()
        .filter(|found| found.nearest.is_none())
        .count();
    let mut parts: Vec<String> = per_chromosome
        .iter()
        .map(|((class, name), count)| {
            if *class < NO_CHROMOSOME {
                format!("chromosome {name}: {count}")
            } else {
                format!("{name}: {count}")
            }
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
    let ambiguous = located
        .iter()
        .filter(|found| match (&found.nearest, &found.other) {
            (Some(nearest), Some(other)) => nearest.differences == other.differences,
            _ => false,
        })
        .count();
    if ambiguous > 0 {
        warn!(
            "{ambiguous} candidates have an equally near place on another chromosome (columns genome_other_chromosome, genome_other_position, genome_other_distance)"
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
