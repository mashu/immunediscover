//! Scanning reads for exact allele matches and collapsing identical hits.

use std::collections::{BTreeMap, HashMap};

use rayon::prelude::*;

use super::border::{allowed_lengths, reaches_border, safe_quantile, MatchSpan, PerGeneExtension};
use super::flanks::{extension_flanks, rss_flanks, select_rss_fields, FlankMode, Flanks};
use crate::columns::flank_versions::{self, Counted};
use crate::columns::read_quality::ReadErrors;
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::logging::with_thousands;
use crate::seq::dna::only_bases;
use crate::seq::search::PatternSet;
use crate::seq::{gene_of, Allele, GeneType, Reads};
use crate::{info, warn};

/// How matches are located and what is extracted around them.
pub struct ScanSettings<'a> {
    pub gene: GeneType,
    pub affix: usize,
    pub mode: &'a FlankMode,
    pub border: usize,
    pub adjust_per_gene_extension: bool,
    pub adjust_percent: f64,
    /// Keep every individual match (for the `--unfiltered` diagnostic table).
    pub keep_raw: bool,
}

impl ScanSettings<'_> {
    /// With a read border: the number of bases reported on the side of
    /// the recombination signal, which must be clear of it. `None`
    /// without a border.
    fn bordered(&self) -> Option<usize> {
        (self.border > 0).then(|| self.mode.signal_side_bases(self.gene))
    }
}

/// The alleles of a database that are looked for in the reads.
///
/// Not every allele can be told in a read. One that holds a letter other
/// than A, C, G and T says nothing certain at that place, and never lies
/// unchanged in a read: it is not looked for. Alleles with the same
/// sequence are one thing to a read: it is counted once, for the first of
/// them in the database. And a place of a read is one thing: of alleles
/// that lie there one inside the other, or overlapping, the read counts
/// for one ([`PatternSet::outermost_occurrences`]).
pub struct Searched {
    patterns: PatternSet,
    /// The database allele of every pattern.
    alleles: Vec<usize>,
    /// Alleles with a letter that is no base.
    other_letters: Vec<usize>,
    /// Alleles with the sequence of an earlier one, each with the first
    /// allele of its sequence.
    same_sequence: Vec<(usize, usize)>,
}

/// At most this many names are written into one message.
const NAMED: usize = 8;

fn some_of(mut names: Vec<String>) -> String {
    let more = names.len().saturating_sub(NAMED);
    names.truncate(NAMED);
    if more > 0 {
        names.push(format!("{more} more"));
    }
    names.join(", ")
}

impl Searched {
    pub fn of(db: &[Allele]) -> Result<Self> {
        let mut first_with: HashMap<&str, usize> = HashMap::new();
        let mut alleles = Vec::new();
        let mut other_letters = Vec::new();
        let mut same_sequence = Vec::new();
        for (number, allele) in db.iter().enumerate() {
            if !only_bases(&allele.sequence) {
                other_letters.push(number);
            } else if let Some(&first) = first_with.get(allele.sequence.as_str()) {
                same_sequence.push((number, first));
            } else {
                first_with.insert(&allele.sequence, number);
                alleles.push(number);
            }
        }
        if alleles.is_empty() && !db.is_empty() {
            return Err(Error::invalid(
                "every allele of the database holds a letter other than A, C, G and T, so none of them can lie unchanged in a read. Give a database with the sequences written out",
            ));
        }
        let patterns = PatternSet::new(alleles.iter().map(|&a| db[a].sequence.as_bytes()))?;
        Ok(Searched {
            patterns,
            alleles,
            other_letters,
            same_sequence,
        })
    }

    /// What is said of the alleles that are not looked for under their
    /// own name: one line for each of the two reasons, if it applies.
    pub fn messages(&self, db: &[Allele]) -> Vec<String> {
        let mut messages = Vec::new();
        if !self.other_letters.is_empty() {
            let names = self
                .other_letters
                .iter()
                .map(|&a| db[a].name.clone())
                .collect();
            messages.push(format!(
                "{} of {} alleles are not looked for, because they hold letters other than A, C, G and T and cannot lie unchanged in a read: {}",
                self.other_letters.len(),
                db.len(),
                some_of(names)
            ));
        }
        if !self.same_sequence.is_empty() {
            let names = self
                .same_sequence
                .iter()
                .map(|&(allele, first)| format!("{} (as {})", db[allele].name, db[first].name))
                .collect();
            messages.push(format!(
                "{} of {} alleles have the sequence of an allele that stands before them in the database. A read cannot tell them apart: it is counted once, under the name of the first: {}",
                self.same_sequence.len(),
                db.len(),
                some_of(names)
            ));
        }
        messages
    }

    /// The alleles a read shows, in the order of the database, each where
    /// it lies first: `(allele, first base, last base)` counted from 1.
    ///
    /// Where an allele lies, every shorter allele that is a part of it
    /// lies as well. The read shows the longer one: a shorter allele
    /// counts only at a place where no longer allele holds it.
    fn in_read(&self, read: &str) -> impl Iterator<Item = Place> + '_ {
        self.shown_in(read).0.into_iter()
    }

    /// The alleles a read shows ([`Searched::in_read`]), and the pairs of
    /// alleles `(counted, not counted)` that overlap at a place of the
    /// read, neither inside the other: the read is one molecule there and
    /// counts for the longer of the two.
    fn shown_in(&self, read: &str) -> (Vec<Place>, Vec<Overlap>) {
        let found = self.patterns.outermost_occurrences(read);
        let shown = found
            .occurrences
            .into_iter()
            .map(|hit| (self.alleles[hit.pattern], hit.start, hit.end))
            .collect();
        let overlapped = found
            .overlapped
            .into_iter()
            .map(|(counted, not)| (self.alleles[counted], self.alleles[not]))
            .collect();
        (shown, overlapped)
    }
}

/// What is said of reads that hold two alleles overlapping at one place:
/// `pairs` are `(counted, not counted)` with the number of reads.
fn overlap_message(db: &[Allele], reads: usize, pairs: &[(Overlap, usize)]) -> String {
    let mut pairs = pairs.to_vec();
    // The pairs with the most reads first, then in the order of the database.
    pairs.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let named = pairs
        .iter()
        .map(|&((counted, not), reads)| {
            format!(
                "{} and not {} ({})",
                db[counted].name,
                db[not].name,
                if reads == 1 {
                    "1 read".to_string()
                } else {
                    format!("{} reads", with_thousands(reads))
                }
            )
        })
        .collect();
    format!(
        "{} two database sequences that overlap at one place of the read, neither inside the other. A read is one molecule there, so it is counted for one of them: the longer, or the one that begins first when they are equally long. Counted: {}. Two sequences that overlap like this are parts of one sequence, cut at different ends; a read that holds both cannot tell which it is, so check these entries of the database",
        if reads == 1 {
            "1 read holds".to_string()
        } else {
            format!("{} reads hold", with_thousands(reads))
        },
        some_of(named)
    )
}

/// Border-filter bookkeeping for one donor and gene.
#[derive(Debug, Clone, PartialEq)]
pub struct BorderRow {
    pub case: String,
    pub gene: String,
    pub matched_total: usize,
    pub accepted_total: usize,
}

impl BorderRow {
    pub fn rejected(&self) -> usize {
        self.matched_total - self.accepted_total
    }
}

/// Distinct match rows with their multiplicities.
pub struct ScanResult {
    /// One row per distinct `(well, case, db_name, flanks...)` combination,
    /// in order of first appearance, with a `full_count` column.
    pub collapsed: Frame,
    /// Every match in read order (only when requested).
    pub raw: Option<Frame>,
    pub border: Vec<BorderRow>,
}

/// `(allele, longest safe upstream extension, longest safe downstream extension)`.
type AllowedLengths = (usize, Option<usize>, Option<usize>);

/// An allele in a read: `(allele, first base, last base)`, counted from 1.
type Place = (usize, usize, usize);

/// Two alleles that overlap at a place of a read, neither inside the
/// other: `(counted, not counted)`.
type Overlap = (usize, usize);

/// One match found in a read.
struct Hit {
    allele: usize,
    flanks: Flanks,
    /// `Some(accepted)` when the border filter looked at this match.
    border_verdict: Option<bool>,
}

struct Collapser {
    columns: Vec<&'static str>,
    index: HashMap<(usize, usize, Vec<String>), usize>,
    /// `(read, allele, flank values, count)` per distinct row.
    rows: Vec<(usize, usize, Vec<String>, i64)>,
    read_keys: HashMap<(String, String), usize>,
    name_keys: HashMap<String, usize>,
    /// Expected errors of the reads counted for every row.
    read_errors: ReadErrors,
}

impl Collapser {
    fn new() -> Self {
        Collapser {
            columns: Vec::new(),
            index: HashMap::new(),
            rows: Vec::new(),
            read_keys: HashMap::new(),
            name_keys: HashMap::new(),
            read_errors: ReadErrors::default(),
        }
    }

    fn add(&mut self, table: &Reads, db: &[Allele], read: usize, hit: Hit) {
        if self.columns.is_empty() {
            self.columns = hit.flanks.iter().map(|(name, _)| *name).collect();
        }
        // Rows are identical when well, case, allele *name* and flanks agree.
        let next = self.read_keys.len();
        let read_key = *self
            .read_keys
            .entry((table.well[read].to_string(), table.case[read].to_string()))
            .or_insert(next);
        let next = self.name_keys.len();
        let name_key = *self
            .name_keys
            .entry(db[hit.allele].name.clone())
            .or_insert(next);
        let values: Vec<String> = hit.flanks.into_iter().map(|(_, value)| value).collect();
        let row = match self.index.get(&(read_key, name_key, values.clone())) {
            Some(&row) => {
                self.rows[row].3 += 1;
                row
            }
            None => {
                self.index
                    .insert((read_key, name_key, values.clone()), self.rows.len());
                self.rows.push((read, hit.allele, values, 1));
                self.rows.len() - 1
            }
        };
        let expected = table.expected_errors.as_ref().and_then(|e| e[read]);
        self.read_errors.add(row, expected);
    }
}

fn rows_to_frame(
    table: &Reads,
    db: &[Allele],
    columns: &[&'static str],
    rows: &[(usize, usize, Vec<String>, i64)],
    with_lengths: bool,
    with_counts: bool,
) -> Result<Frame> {
    let mut frame = Frame::from_columns([
        (
            "well",
            Column::from_strings(rows.iter().map(|r| &*table.well[r.0])),
        ),
        (
            "case",
            Column::from_strings(rows.iter().map(|r| &*table.case[r.0])),
        ),
        (
            "db_name",
            Column::from_strings(rows.iter().map(|r| db[r.1].name.as_str())),
        ),
    ])?;
    for (i, name) in columns.iter().enumerate() {
        frame.push_column(
            *name,
            Column::from_strings(rows.iter().map(|r| r.2[i].as_str())),
        )?;
    }
    if with_lengths {
        for (source, target) in [("prefix", "prefix_len"), ("suffix", "suffix_len")] {
            let i = columns
                .iter()
                .position(|c| *c == source)
                .expect("extension mode has prefix and suffix");
            frame.push_column(
                target,
                Column::from_ints(rows.iter().map(|r| r.2[i].len() as i64)),
            )?;
        }
    }
    if with_counts {
        frame.push_column("full_count", Column::from_ints(rows.iter().map(|r| r.3)))?;
    }
    Ok(frame)
}

/// Count the reads that show an allele with one base next to it read
/// wrongly, or not read at all, with the version of the neighbouring
/// bases they come from ([`flank_versions`]). `columns` are the parts of
/// what stands next to the allele, and the allele itself.
fn count_with_their_version(collapsed: &mut Frame, columns: &[&'static str]) -> Result<Counted> {
    let parts: Vec<Vec<String>> = columns
        .iter()
        .map(|name| {
            Ok(collapsed
                .column(name)?
                .iter()
                .map(|value| value.text())
                .collect())
        })
        .collect::<Result<_>>()?;
    let of_row =
        |row: usize| -> Vec<&str> { parts.iter().map(|part| part[row].as_str()).collect() };
    // Versions with the same reads are gone through in the order of
    // their bases.
    let texts: Vec<String> = (0..collapsed.nrows())
        .map(|row| of_row(row).join("\t"))
        .collect();
    flank_versions::count_with_their_version(
        collapsed,
        &["well", "case", "db_name"],
        &texts,
        |first, second| flank_versions::relation_of(&of_row(first), &of_row(second)),
    )
}

/// Choose per-gene extension lengths so that the requested fraction of
/// matches stays clear of the read borders.
fn calibrate(
    table: &Reads,
    db: &[Allele],
    searched: &Searched,
    settings: &ScanSettings<'_>,
    extension: usize,
) -> Result<PerGeneExtension> {
    info!(
        "Calibrating per-gene extension targeting ≥ {}% safe reads",
        (settings.adjust_percent * 100.0).round() as i64
    );
    let mut prefix: HashMap<String, Vec<usize>> = HashMap::new();
    let mut suffix: HashMap<String, Vec<usize>> = HashMap::new();
    table.for_each_portion(|_, reads| {
        let per_read: Vec<Vec<AllowedLengths>> = reads
            .par_iter()
            .map(|read| {
                searched
                    .in_read(read)
                    .map(|(allele, start, end)| {
                        let span = MatchSpan::new(start, end, read.len());
                        let (pre, suf) =
                            allowed_lengths(span, settings.gene, extension, settings.border);
                        (allele, pre, suf)
                    })
                    .collect()
            })
            .collect();
        for (allele, pre, suf) in per_read.into_iter().flatten() {
            let gene = gene_of(&db[allele].name);
            if let Some(pre) = pre {
                prefix.entry(gene.to_string()).or_default().push(pre);
            }
            if let Some(suf) = suf {
                suffix.entry(gene.to_string()).or_default().push(suf);
            }
        }
        Ok(())
    })?;
    let quantiles = |lengths: HashMap<String, Vec<usize>>| -> HashMap<String, usize> {
        lengths
            .into_iter()
            .map(|(gene, values)| {
                (
                    gene,
                    safe_quantile(&values, settings.adjust_percent, extension),
                )
            })
            .collect()
    };
    let calibrated = PerGeneExtension {
        prefix: quantiles(prefix),
        suffix: quantiles(suffix),
    };
    info!(
        "Per-gene extension calibrated for {} genes",
        calibrated.n_genes()
    );
    Ok(calibrated)
}

/// The matches of a read, and the pairs of alleles that overlap in it
/// ([`Searched::shown_in`]).
fn hits_in_read(
    read: &str,
    db: &[Allele],
    searched: &Searched,
    settings: &ScanSettings<'_>,
    calibrated: Option<&PerGeneExtension>,
) -> (Vec<Hit>, Vec<Overlap>) {
    let mut hits = Vec::new();
    let (shown, overlapped) = searched.shown_in(read);
    for (allele, start, end) in shown {
        let gene_name = gene_of(&db[allele].name);
        let span = MatchSpan::new(start, end, read.len());
        // Bases reported before and after the allele on the signal side.
        let reported = |bases: usize| match calibrated {
            Some(c) => (
                c.prefix_for(gene_name, bases),
                c.suffix_for(gene_name, bases),
            ),
            None => (bases, bases),
        };
        let border_verdict = settings.bordered().map(|bases| {
            let (pre, suf) = reported(bases);
            !reaches_border(span, settings.gene, pre, suf, settings.border)
        });
        let flanks = match settings.mode {
            FlankMode::Rss(selected) => {
                let all = rss_flanks(read, start, end, settings.gene, settings.affix);
                select_rss_fields(all, selected, settings.gene)
            }
            FlankMode::Extension(extension) => {
                let (pre, suf) = reported(*extension);
                extension_flanks(read, start, end, settings.gene, settings.affix, pre, suf)
            }
        };
        hits.push(Hit {
            allele,
            flanks,
            border_verdict,
        });
    }
    (hits, overlapped)
}

/// Find the alleles every read shows: each allele where it lies first,
/// and not where it is a part of a longer allele ([`Searched`]).
pub fn scan(table: &Reads, db: &[Allele], settings: &ScanSettings<'_>) -> Result<ScanResult> {
    let searched = Searched::of(db)?;
    for message in searched.messages(db) {
        info!("{message}");
    }
    let searched = &searched;
    // The number of bases is adjusted per gene only where it is a number
    // that was asked for (`--rss-side-bases`).
    let calibrated = match (settings.bordered(), settings.mode.extension()) {
        (Some(_), Some(extension)) if settings.adjust_per_gene_extension => {
            Some(calibrate(table, db, searched, settings, extension)?)
        }
        _ => None,
    };

    let mut collapser = Collapser::new();
    let mut raw_rows: Vec<(usize, usize, Vec<String>, i64)> = Vec::new();
    let mut border_index: HashMap<(String, String), usize> = HashMap::new();
    let mut border: Vec<BorderRow> = Vec::new();
    // Reads that hold two alleles overlapping at a place, and the pairs.
    let mut overlap_reads = 0usize;
    let mut overlaps: BTreeMap<Overlap, usize> = BTreeMap::new();

    // The reads are gone through a portion at a time; what is kept of
    // them is what is counted.
    table.for_each_portion(|offset, chunk| {
        let per_read: Vec<(Vec<Hit>, Vec<Overlap>)> = chunk
            .par_iter()
            .map(|read| hits_in_read(read, db, searched, settings, calibrated.as_ref()))
            .collect();
        for (i, (hits, overlapped)) in per_read.into_iter().enumerate() {
            let read = offset + i;
            overlap_reads += usize::from(!overlapped.is_empty());
            for pair in overlapped {
                *overlaps.entry(pair).or_insert(0) += 1;
            }
            for hit in hits {
                if let Some(accepted) = hit.border_verdict {
                    let key = (
                        table.case[read].to_string(),
                        gene_of(&db[hit.allele].name).to_string(),
                    );
                    let slot = *border_index.entry(key.clone()).or_insert_with(|| {
                        border.push(BorderRow {
                            case: key.0,
                            gene: key.1,
                            matched_total: 0,
                            accepted_total: 0,
                        });
                        border.len() - 1
                    });
                    border[slot].matched_total += 1;
                    if !accepted {
                        continue;
                    }
                    border[slot].accepted_total += 1;
                }
                if settings.keep_raw {
                    let values = hit.flanks.iter().map(|(_, v)| v.clone()).collect();
                    raw_rows.push((read, hit.allele, values, 1));
                }
                collapser.add(table, db, read, hit);
            }
        }
        Ok(())
    })?;

    if overlap_reads > 0 {
        let pairs: Vec<(Overlap, usize)> = overlaps.into_iter().collect();
        warn!("{}", overlap_message(db, overlap_reads, &pairs));
    }

    let with_lengths = settings.mode.extension().is_some();
    let mut collapsed = rows_to_frame(
        table,
        db,
        &collapser.columns,
        &collapser.rows,
        with_lengths,
        true,
    )?;
    collapser.read_errors.push_columns(&mut collapsed)?;
    // The rows stand in the order of the reads that brought them. What
    // is made of them must not depend on that order, so they are put in
    // one of their own: where two versions of the neighbouring bases have
    // the same number of reads, the bases decide which comes first.
    let mut order: Vec<&str> = vec!["well", "case", "db_name"];
    order.extend(collapser.columns.iter().copied());
    let mut collapsed = collapsed.sorted_asc(&order)?;
    let counted = count_with_their_version(&mut collapsed, &collapser.columns)?;
    if counted.unread_versions > 0 {
        info!(
            "Reads with a base next to the allele that was not read (an N), counted with the neighbouring bases they agree with: {} reads",
            with_thousands(counted.unread_reads as usize)
        );
    }
    if counted.versions > 0 {
        info!(
            "Reads with one base next to the allele read differently, counted with the neighbouring bases they come from: {} reads",
            with_thousands(counted.reads as usize)
        );
    }
    border.sort_by(|a, b| (&a.case, &a.gene).cmp(&(&b.case, &b.gene)));
    let raw = settings
        .keep_raw
        .then(|| {
            rows_to_frame(
                table,
                db,
                &collapser.columns,
                &raw_rows,
                with_lengths,
                false,
            )
        })
        .transpose()?;
    Ok(ScanResult {
        collapsed,
        raw,
        border,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn db(alleles: &[(&str, &str)]) -> Vec<Allele> {
        alleles
            .iter()
            .map(|(name, sequence)| Allele::new(*name, *sequence))
            .collect()
    }

    fn shown(searched: &Searched, db: &[Allele], read: &str) -> Vec<(String, usize, usize)> {
        searched
            .in_read(read)
            .map(|(allele, start, end)| (db[allele].name.clone(), start, end))
            .collect()
    }

    #[test]
    fn a_read_shows_the_longest_allele_at_a_place() {
        // *02 is *01 with three more bases; *03 is a part of both.
        let db = db(&[
            ("G*01", "ACGTACGGTT"),
            ("G*02", "ACGTACGGTTCAG"),
            ("G*03", "GTACGG"),
            ("H*01", "TTTTGGGG"),
        ]);
        let searched = Searched::of(&db).unwrap();
        let names = |read: &str| -> Vec<String> {
            shown(&searched, &db, read)
                .into_iter()
                .map(|hit| hit.0)
                .collect()
        };
        assert_eq!(names("CCACGTACGGTTCAGCC"), ["G*02"]);
        assert_eq!(names("CCACGTACGGTTCACC"), ["G*01"]);
        assert_eq!(names("CCGTACGGCC"), ["G*03"]);
        // Two alleles at two places of a read both count.
        assert_eq!(names("ACGTACGGTTCAGAATTTTGGGG"), ["G*02", "H*01"]);
        // The shorter allele on its own after the longer one: both.
        assert_eq!(
            shown(&searched, &db, "ACGTACGGTTCAGAAACGTACGGTTAA"),
            [("G*01".to_string(), 16, 25), ("G*02".to_string(), 1, 13)]
        );
        assert!(searched.messages(&db).is_empty());
    }

    #[test]
    fn an_allele_with_a_letter_that_is_no_base_is_not_looked_for() {
        let db = db(&[("G*01", "ACGTNCGGTT"), ("G*02", "ACGTACGGTT")]);
        let searched = Searched::of(&db).unwrap();
        // The read holds an N where the allele does: N stands for a base
        // that is not known, in either, and they are not known to agree.
        assert!(shown(&searched, &db, "CCACGTNCGGTTCC").is_empty());
        assert_eq!(shown(&searched, &db, "CCACGTACGGTTCC").len(), 1);
        let messages = searched.messages(&db);
        assert_eq!(messages.len(), 1);
        assert!(
            messages[0].starts_with("1 of 2 alleles are not looked for, because they hold letters other than A, C, G and T"),
            "{messages:?}"
        );
        assert!(messages[0].ends_with(": G*01"), "{messages:?}");
        // A database of such alleles alone has nothing to look for.
        let error = Searched::of(&db[..1]).err().unwrap().to_string();
        assert!(error.contains("every allele of the database"), "{error}");
    }

    #[test]
    fn alleles_with_one_sequence_are_counted_once_under_the_first_name() {
        let db = db(&[
            ("G*02", "ACGTACGGTT"),
            ("H*01", "TTTTGGGG"),
            ("G*01", "ACGTACGGTT"),
        ]);
        let searched = Searched::of(&db).unwrap();
        assert_eq!(
            shown(&searched, &db, "CCACGTACGGTTCC"),
            [("G*02".to_string(), 3, 12)]
        );
        let messages = searched.messages(&db);
        assert_eq!(messages.len(), 1);
        assert!(
            messages[0].contains("under the name of the first: G*01 (as G*02)"),
            "{messages:?}"
        );
    }

    fn reads(lines: &[String]) -> (tempfile::NamedTempFile, Reads) {
        let mut file = tempfile::Builder::new().suffix(".tsv").tempfile().unwrap();
        writeln!(file, "well\tcase\tname\tgenomic_sequence").unwrap();
        for (number, line) in lines.iter().enumerate() {
            writeln!(file, "{}", line.replace("NAME", &format!("r{number}"))).unwrap();
        }
        let table = Reads::open(file.path(), None).unwrap();
        (file, table)
    }

    fn scanned(lines: &[String], border: usize, mode: &FlankMode) -> ScanResult {
        let db = db(&[("V1*01", "ACGTACGGTTAACCGGTTAA")]);
        let (_file, table) = reads(lines);
        let settings = ScanSettings {
            gene: GeneType::V,
            affix: 5,
            mode,
            border,
            adjust_per_gene_extension: false,
            adjust_percent: 1.0,
            keep_raw: false,
        };
        scan(&table, &db, &settings).unwrap()
    }

    fn column(frame: &Frame, name: &str) -> Vec<String> {
        frame
            .column(name)
            .unwrap()
            .iter()
            .map(|value| value.text())
            .collect()
    }

    #[test]
    fn the_read_border_is_kept_clear_of_the_signal_parts_too() {
        let allele = "ACGTACGGTTAACCGGTTAA";
        let line = |after: &str| format!("1\tD1\tNAME\tGGGGG{allele}{after}");
        let lines = [
            line("CACAGTGTTTTTTTTTT"), // the heptamer and ten bases more
            line("CACAGTGTTT"),        // the heptamer within the last ten
            line("CACA"),              // the read ends inside the heptamer
            line(""),                  // the read ends with the allele
        ];
        let heptamer = FlankMode::Rss(vec![super::super::flanks::RssElement::Heptamer]);
        // Without a border every read counts, with what it has.
        let all = scanned(&lines, 0, &heptamer);
        assert_eq!(column(&all.collapsed, "heptamer"), ["", "CACA", "CACAGTG"]);
        assert_eq!(column(&all.collapsed, "full_count"), ["1", "1", "2"]);
        assert!(all.border.is_empty());
        // With one, only the read whose heptamer is whole and clear of it.
        let clear = scanned(&lines, 10, &heptamer);
        assert_eq!(column(&clear.collapsed, "heptamer"), ["CACAGTG"]);
        assert_eq!(column(&clear.collapsed, "full_count"), ["1"]);
        assert_eq!(
            (
                clear.border[0].matched_total,
                clear.border[0].accepted_total
            ),
            (4, 1)
        );
        // The same rule for a number of bases.
        let seven = scanned(&lines, 10, &FlankMode::Extension(7));
        assert_eq!(column(&seven.collapsed, "suffix"), ["CACAGTG"]);
        assert_eq!(seven.border[0].accepted_total, 1);
    }

    #[test]
    fn the_order_of_the_reads_does_not_decide_the_order_of_the_rows() {
        let allele = "ACGTACGGTTAACCGGTTAA";
        let line = |well: u32, after: &str| format!("{well}\tD{well}\tNAME\tGGGGG{allele}{after}");
        let mut lines = vec![
            line(2, "CACAGTGAA"),
            line(1, "CACAATGAA"),
            line(1, "CACAGTGAA"),
            line(2, "CACAATGAA"),
        ];
        let mode = FlankMode::all_rss();
        let one = scanned(&lines, 0, &mode);
        lines.reverse();
        let other = scanned(&lines, 0, &mode);
        for name in ["well", "case", "db_name", "heptamer", "full_count"] {
            assert_eq!(column(&one.collapsed, name), column(&other.collapsed, name));
        }
        assert_eq!(
            column(&one.collapsed, "heptamer"),
            ["CACAATG", "CACAGTG", "CACAATG", "CACAGTG"]
        );
    }
}
