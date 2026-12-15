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

use fancy_regex::Regex;

use self::chromosome::{chromosome_of, compared, in_order, wanted_chromosome};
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
use crate::logging::{counted, with_thousands, Progress};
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

/// The class of the records that belong to no chromosome.
const NO_CHROMOSOME: usize = 0;
/// The class of the records of the wanted chromosome that
/// `--header-pattern` leaves out.
const LEFT_OUT: usize = 1;

/// The classes the records of a genome are searched in: the two above,
/// and one for every chromosome the genome has, made when its first
/// record is read. No list of chromosomes is built in: a genome may have
/// more of them than the human one, or call them otherwise.
struct Classes {
    /// The class of every chromosome read so far, by the name under
    /// which chromosomes are compared.
    of_chromosome: HashMap<String, usize>,
    /// The chromosome that is asked for, as it is compared.
    wanted: Option<String>,
    /// What the header of a record of that chromosome must match.
    tag: Option<Regex>,
    /// Records of the wanted chromosome: those that count, and those the
    /// pattern leaves out.
    counted: usize,
    left_out: usize,
}

impl Classes {
    fn new(wanted: Option<&str>, tag: Option<Regex>) -> Self {
        Classes {
            of_chromosome: HashMap::new(),
            wanted: wanted.map(compared),
            tag,
            counted: 0,
            left_out: 0,
        }
    }

    /// The class a record is searched in.
    fn class_of(&mut self, header: &str, chromosome: Option<&str>) -> usize {
        let Some(chromosome) = chromosome else {
            return NO_CHROMOSOME;
        };
        let name = compared(chromosome);
        let is_wanted = self.wanted.as_deref() == Some(name.as_str());
        let next = self.of_chromosome.len() + LEFT_OUT + 1;
        let class = *self.of_chromosome.entry(name).or_insert(next);
        if !is_wanted {
            return class;
        }
        let matches = self
            .tag
            .as_ref()
            .is_none_or(|tag| tag.is_match(header).unwrap_or(false));
        if matches {
            self.counted += 1;
            class
        } else {
            self.left_out += 1;
            LEFT_OUT
        }
    }

    /// The class of the wanted chromosome, if records of it were read.
    fn wanted_class(&self) -> Option<usize> {
        let wanted = self.wanted.as_deref()?;
        self.of_chromosome.get(wanted).copied()
    }
}

/// A stretch of a genome that was searched.
#[derive(Debug, Clone)]
struct Record {
    /// Full header line, or the name of the record of a 2bit file.
    header: String,
    genome: String,
    /// Which of the genomes that were given the record is of, from 0.
    genome_number: usize,
    chromosome: Option<String>,
    /// Where in the record the stretch starts, from 0.
    offset: usize,
}

/// What puts the records in the order in which equally near places are
/// preferred.
type RecordOrder = (usize, (u8, u64, String), String, usize);

impl Record {
    fn name(&self) -> &str {
        identifier_of(&self.header)
    }

    /// Where the record stands among the others when two places are
    /// equally near: the genome that was given first, then the chromosome
    /// with the lower number, then the record whose name comes first
    /// (`chr14` before `chr14_KI270846v1_alt`, `NC_` before `NT_`). The
    /// order in which a genome file holds its records plays no part.
    fn order(&self) -> RecordOrder {
        (
            self.genome_number,
            in_order(self.chromosome.as_deref()),
            self.name().to_string(),
            self.offset,
        )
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
        // then the fewest pairs with an N, then the order of the records,
        // which is told by their names.
        let mut found: Vec<(usize, &Place)> = places
            .iter()
            .enumerate()
            .filter_map(|(class, place)| place.as_ref().map(|place| (class, place)))
            .collect();
        found.sort_by_cached_key(|(class, place)| {
            (
                place.differences,
                Some(*class) != wanted,
                place.unread,
                records[place.record].order(),
                place.start,
                place.minus_strand,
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
    let whole_records = asked.is_empty()
        && !matches!(
            origin,
            Origin::TwoBit {
                assembly: Some(_),
                ..
            }
        );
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
        let length = genome.length(&region.record)?;
        // A stretch that begins after the end of its record holds no
        // base: it is not what was meant.
        if region.start >= length && !whole_records {
            return Err(Error::invalid(format!(
                "the stretch {}:{}-{} begins after the end of record {}, which has {} bases",
                region.record,
                region.start.saturating_add(1),
                region.end,
                region.record,
                with_thousands(length)
            )));
        }
        region.end = region.end.min(length);
    }
    // A record without bases has nothing to search.
    regions.retain(|region| region.start < region.end);
    Ok(regions)
}

/// Why nothing can be said about the candidates: no record that was read
/// counts as the chromosome that is asked for. The message tells what
/// the genome has in its place.
fn nothing_of_the_chromosome(
    wanted: &str,
    classes: &Classes,
    records: &[Record],
    in_stretches: bool,
) -> String {
    let mut text = format!(
        "No record of the genome belongs to chromosome {wanted}, so nothing can be said about the candidates. "
    );
    let headers = |of: &dyn Fn(&Record) -> bool| -> String {
        let examples: Vec<&str> = records
            .iter()
            .filter(|record| of(record))
            .take(3)
            .map(|record| record.header.as_str())
            .collect();
        examples.join(" | ")
    };
    if classes.left_out > 0 {
        let of_wanted = |record: &Record| {
            record.chromosome.as_deref().map(compared).as_deref() == classes.wanted.as_deref()
        };
        text.push_str(&format!(
            "--header-pattern leaves out all {} records of that chromosome; their headers start with: {}. Check --header-pattern",
            classes.left_out,
            headers(&of_wanted)
        ));
        return text;
    }
    // The chromosomes that were read, each as it was written first.
    let mut names: Vec<&str> = Vec::new();
    for name in records.iter().filter_map(|r| r.chromosome.as_deref()) {
        if !names.iter().any(|held| compared(held) == compared(name)) {
            names.push(name);
        }
    }
    names.sort_by_cached_key(|name| in_order(Some(name)));
    let without = records.iter().filter(|r| r.chromosome.is_none()).count();
    if names.is_empty() {
        text.push_str(&format!(
            "None of its {} records says which chromosome it belongs to; their headers start with: {}. Check --chromosome, and how the genome names its records (guide: Inputs, Genome)",
            records.len(),
            headers(&|_| true)
        ));
        return text;
    }
    const SHOWN: usize = 60;
    let listed = names
        .iter()
        .take(SHOWN)
        .copied()
        .collect::<Vec<_>>()
        .join(", ");
    let more = match names.len().saturating_sub(SHOWN) {
        0 => String::new(),
        more => format!(" and {more} more"),
    };
    let what = if in_stretches {
        "What was read of it has"
    } else {
        "It has"
    };
    let chromosomes = if names.len() == 1 {
        "chromosome"
    } else {
        "chromosomes"
    };
    text.push_str(&format!("{what} the {chromosomes} {listed}{more}"));
    match without {
        0 => {}
        1 => text.push_str(", and 1 record that belongs to no chromosome"),
        many => text.push_str(&format!(
            ", and {many} records that belong to no chromosome"
        )),
    }
    if in_stretches {
        text.push_str(". Of a named genome, or with --region, only stretches are read: --region names the stretch to read");
    }
    text.push_str(". Check --chromosome");
    text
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
    let mut classes = Classes::new(wanted.as_deref(), tag);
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
    let search = GenomeSearch::new(&texts, min_identity, LEFT_OUT + 1)?;

    let mut records: Vec<Record> = Vec::new();
    // Whether of some genome only stretches were read.
    let mut in_stretches = false;
    let mut bases: Vec<u8> = Vec::new();
    for (genome_number, genome) in genomes.iter().enumerate() {
        let origin = Origin::of(genome)?;
        let label = origin.label();
        let progress_of = || Progress::new("Searching", "Searched", "bases", 0);
        if let Origin::TwoBit {
            location,
            remote,
            assembly,
        } = &origin
        {
            let source: Box<dyn Ranges> = if *remote {
                Box::new(UrlRanges::new(location.clone()))
            } else {
                Box::new(FileRanges::open(Path::new(location))?)
            };
            let mut twobit = TwoBit::open(source)?;
            let wanted_regions = regions_of(&mut twobit, &origin, regions)?;
            in_stretches |= assembly.is_some() || !regions.is_empty();
            let total: usize = wanted_regions
                .iter()
                .map(|r| r.end.saturating_sub(r.start))
                .sum();
            info!(
                "Reading {} of {label}, {} bases in all, from {location}. The rest of the genome is not read.",
                counted(wanted_regions.len(), "stretch", "stretches"),
                with_thousands(total)
            );
            let progress = progress_of();
            for region in &wanted_regions {
                let stretch = twobit.bases(&region.record, region.start, region.end)?;
                let chromosome = chromosome_of(&region.record);
                let class = classes.class_of(&region.record, chromosome.as_deref());
                search.search(records.len(), class, &stretch);
                progress.add(stretch.len());
                records.push(Record {
                    header: region.record.clone(),
                    genome: label.clone(),
                    genome_number,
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
                let class = classes.class_of(&header, chromosome.as_deref());
                seen += 1;
                search.search(records.len(), class, &bases);
                progress.add(bases.len());
                records.push(Record {
                    header,
                    genome: label.clone(),
                    genome_number,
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
    // A chromosome the genome does not have is an error, not a table in
    // which no candidate is kept.
    match &wanted {
        Some(wanted) if classes.counted == 0 => {
            return Err(Error::invalid(nothing_of_the_chromosome(
                wanted,
                &classes,
                &records,
                in_stretches,
            )));
        }
        Some(wanted) => {
            let left_out = match classes.left_out {
                0 => String::new(),
                left_out => format!(
                    "; {} more of its records are left out by --header-pattern",
                    with_thousands(left_out)
                ),
            };
            info!(
                "{} genome records searched, {} of them of chromosome {wanted}{left_out}",
                with_thousands(records.len()),
                with_thousands(classes.counted)
            );
        }
        None => info!("{} genome records searched", with_thousands(records.len())),
    }
    let wanted_class = classes.wanted_class();
    let places = search.finish_by(|record| records[record].order());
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
    let name_column = table.column(&params.name_column)?;
    let names: Vec<String> = name_column.iter().map(|v| v.text()).collect();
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
