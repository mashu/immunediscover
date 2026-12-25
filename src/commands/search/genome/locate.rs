//! Where the candidates lie: the genomes are searched one after the
//! other, and for every candidate the nearest place of all is taken.

use std::collections::HashMap;
use std::path::Path;

use super::chromosome::{chromosome_of, compared, in_order, wanted_chromosome};
use super::classes::{Classes, NO_CHROMOSOME};
use super::places::{Located, Record};
use super::source::{Assembly, Origin, Region, Source};
use super::GenomeParams;
use crate::align::genome::GenomeSearch;
use crate::commands::preprocess::pattern::compile;
use crate::error::{Error, Result};
use crate::info;
use crate::io::fasta::FastaStream;
use crate::io::twobit::{FileRanges, Ranges, TwoBit, UrlRanges};
use crate::logging::{counted, some_of, with_thousands, Progress};

/// The regions to read of a 2bit genome: those `asked` for; or those of
/// the assembly, if it is a known one; or every record whole.
fn regions_of<R: Ranges>(
    genome: &mut TwoBit<R>,
    assembly: Option<&Assembly>,
    asked: &[Region],
) -> Result<Vec<Region>> {
    let whole_records = asked.is_empty() && assembly.is_none();
    let mut regions = match assembly {
        _ if !asked.is_empty() => asked.to_vec(),
        Some(assembly) => assembly.regions(),
        None => {
            let whole = |record: &str| Region {
                record: record.to_string(),
                start: 0,
                end: usize::MAX,
            };
            genome.names().map(whole).collect()
        }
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
    left_out: &[String],
    records: &[Record],
    in_stretches: bool,
) -> String {
    let mut text = format!(
        "No record of the genome belongs to chromosome {wanted}, so nothing can be said about the candidates. "
    );
    const EXAMPLES: usize = 3;
    if !left_out.is_empty() {
        text.push_str(&format!(
            "--header-pattern leaves out all {} records of that chromosome; their headers start with: {}. Check --header-pattern",
            left_out.len(),
            left_out[..left_out.len().min(EXAMPLES)].join(" | ")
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
        let headers: Vec<&str> = records
            .iter()
            .take(EXAMPLES)
            .map(|record| record.header.as_str())
            .collect();
        text.push_str(&format!(
            "None of its {} records says which chromosome it belongs to; their headers start with: {}. Check --chromosome, and how the genome names its records (guide: Inputs, Genome)",
            records.len(),
            headers.join(" | ")
        ));
        return text;
    }
    const SHOWN: usize = 60;
    let listed = some_of(names.iter(), SHOWN);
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
    text.push_str(&format!("{what} the {chromosomes} {listed}"));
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

/// The genomes while they are searched. They are pooled: the nearest
/// place of a candidate is the nearest over all of them.
struct Genomes {
    search: GenomeSearch,
    classes: Classes,
    /// The chromosome that is asked for.
    wanted: Option<String>,
    /// The stretches that were searched, by their number in the search.
    records: Vec<Record>,
    /// Whether of some genome only stretches were read.
    in_stretches: bool,
}

impl Genomes {
    fn new(sequences: &[&str], params: &GenomeParams) -> Result<Self> {
        let tag = params.tag.as_deref().map(compile).transpose()?;
        let wanted = params.chromosome.as_deref().map(wanted_chromosome);
        Ok(Genomes {
            search: GenomeSearch::new(sequences, params.min_identity, NO_CHROMOSOME + 1)?,
            classes: Classes::new(wanted.as_deref(), tag),
            wanted,
            records: Vec::new(),
            in_stretches: false,
        })
    }

    fn search_record(&mut self, record: Record, class: usize, bases: &[u8], progress: &Progress) {
        self.search.search(self.records.len(), class, bases);
        self.records.push(record);
        progress.add(bases.len());
    }

    /// Search the stretches `regions` of a 2bit genome. Nothing is read
    /// of a record that is not searched.
    fn search_stretches<R: Ranges>(
        &mut self,
        genome_number: usize,
        label: &str,
        genome: &mut TwoBit<R>,
        regions: Vec<Region>,
    ) -> Result<()> {
        let mut searched: Vec<(Region, usize)> = Vec::new();
        for region in regions {
            let chromosome = chromosome_of(&region.record);
            let class = self.classes.class_of(&region.record, chromosome.as_deref());
            searched.extend(class.map(|class| (region, class)));
        }
        let total: usize = searched
            .iter()
            .map(|(region, _)| region.end.saturating_sub(region.start))
            .sum();
        info!(
            "Reading {} of {label}, {} bases in all, from {}. The rest of the genome is not read.",
            counted(searched.len(), "stretch", "stretches"),
            with_thousands(total),
            genome.source().label()
        );
        let progress = Progress::new("Searching", "Searched", "bases", 0);
        for (region, class) in searched {
            let bases = genome.bases(&region.record, region.start, region.end)?;
            let record = Record {
                chromosome: chromosome_of(&region.record),
                header: region.record,
                genome: label.to_string(),
                genome_number,
                offset: region.start,
            };
            self.search_record(record, class, &bases, &progress);
        }
        progress.finish();
        if let Some((requests, bytes)) = genome.source().fetched() {
            info!(
                "{} bytes were fetched in {requests} requests",
                with_thousands(bytes)
            );
        }
        Ok(())
    }

    /// Search a genome that is read from start to end.
    fn search_whole(&mut self, genome_number: usize, origin: &Origin) -> Result<()> {
        let label = origin.label();
        match origin {
            Origin::Internet { url } => {
                info!("Reading the genome from {url}. It is searched while it arrives and not stored.")
            }
            _ => info!("Reading the genome from {label}"),
        }
        let mut source = Source::open(origin)?;
        let progress = Progress::new("Searching", "Searched", "bases", 0);
        let mut seen = 0usize;
        let mut bases: Vec<u8> = Vec::new();
        let read = (|| -> Result<()> {
            let mut stream = FastaStream::new(&mut source.reader, label.clone());
            while let Some(header) = stream.next_record(&mut bases)? {
                seen += 1;
                let chromosome = chromosome_of(&header);
                let Some(class) = self.classes.class_of(&header, chromosome.as_deref()) else {
                    continue;
                };
                let record = Record {
                    header,
                    genome: label.clone(),
                    genome_number,
                    chromosome,
                    offset: 0,
                };
                self.search_record(record, class, &bases, &progress);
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
        Ok(())
    }

    /// Search the genome that was given as `genome`: of a 2bit genome the
    /// regions `asked` for, or the usual ones ([`regions_of`]).
    fn search(&mut self, genome_number: usize, genome: &str, asked: &[Region]) -> Result<()> {
        let origin = Origin::of(genome)?;
        let label = origin.label();
        let Origin::TwoBit {
            location,
            remote,
            assembly,
        } = origin
        else {
            if !asked.is_empty() {
                return Err(Error::invalid(format!(
                    "--region reads stretches of a genome, which needs the genome as a 2bit file or one of the known genomes; {label} is read from start to end"
                )));
            }
            return self.search_whole(genome_number, &origin);
        };
        let ranges: Box<dyn Ranges> = if remote {
            Box::new(UrlRanges::new(location))
        } else {
            Box::new(FileRanges::open(Path::new(&location))?)
        };
        let mut twobit = TwoBit::open(ranges)?;
        let regions = regions_of(&mut twobit, assembly, asked)?;
        self.in_stretches |= assembly.is_some() || !asked.is_empty();
        self.search_stretches(genome_number, &label, &mut twobit, regions)
    }

    /// What was searched, for the log. A chromosome of which nothing was
    /// searched is an error, not a table in which no candidate is kept.
    fn what_was_searched(&self) -> Result<String> {
        let searched = format!(
            "{} genome records searched",
            with_thousands(self.records.len())
        );
        let Some(wanted) = &self.wanted else {
            return Ok(searched);
        };
        let left_out = self.classes.left_out();
        if self.classes.counted() == 0 {
            return Err(Error::invalid(nothing_of_the_chromosome(
                wanted,
                left_out,
                &self.records,
                self.in_stretches,
            )));
        }
        let of_wanted = format!(
            "{searched}, {} of them of chromosome {wanted}",
            with_thousands(self.classes.counted())
        );
        Ok(match left_out.len() {
            0 => of_wanted,
            more => format!(
                "{of_wanted}; {} more of its records are left out by --header-pattern",
                with_thousands(more)
            ),
        })
    }

    /// Where every sequence lies, in their order.
    fn located(self) -> Vec<Located> {
        let records = self.records;
        let wanted = self.classes.wanted_class();
        self.search
            .finish_by(|record| records[record].order())
            .iter()
            .map(|places| Located::of(places, &records, wanted))
            .collect()
    }
}

/// Look for `sequences` in every genome of `params` and tell for each
/// where it lies. `regions` are the stretches to read of 2bit genomes in
/// place of the usual ones.
pub(super) fn locate(
    params: &GenomeParams,
    regions: &[Region],
    sequences: &[String],
) -> Result<Vec<Located>> {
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
    let mut genomes = Genomes::new(&texts, params)?;
    for (number, genome) in params.genomes.iter().enumerate() {
        genomes.search(number, genome, regions)?;
    }
    info!("{}", genomes.what_was_searched()?);
    let located = genomes.located();
    Ok(of_row
        .into_iter()
        .map(|number| located[number].clone())
        .collect())
}
