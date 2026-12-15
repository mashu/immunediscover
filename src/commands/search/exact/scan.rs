//! Going through the reads: which alleles each of them shows, and what
//! stands next to them. Reads that show the same are one row.

use std::collections::{BTreeMap, HashMap};

use rayon::prelude::*;

use super::border::{safe_quantile, PerGeneExtension, Room};
use super::flanks::{FlankMode, GeneSides, Layout, Side};
use super::signal::{Evidence, SpacerEvidence, SpacerRule};
use crate::columns::flank_versions::{self, Counted};
use crate::columns::read_quality::ReadErrors;
use crate::commands::search::{not_looked_for, some_of, LeftOut};
use crate::error::{Error, Result};
use crate::frame::{Column, Frame};
use crate::logging::with_thousands;
use crate::seq::dna::other_letter;
use crate::seq::looked_for::LookedFor;
use crate::seq::{gene_of, Allele, GeneType, Reads};
use crate::{info, warn};

/// How matches are located and what is extracted around them.
pub struct ScanSettings<'a> {
    pub gene: GeneType,
    /// Bases reported on the side without a recombination signal.
    pub far_side_bases: usize,
    pub mode: &'a FlankMode,
    /// How the spacers of the signals are known.
    pub spacer: SpacerRule,
    /// Bases at each end of a read that what is reported on the side of
    /// the signal stays clear of; 0 for none.
    pub border: usize,
    /// With a number of bases on the side of the signal and a border:
    /// shorten the number gene by gene, so that this share of the reads
    /// of a gene stays clear of the border.
    pub adjust: Option<f64>,
    /// Keep every individual match (for the `--write-unfiltered` table).
    pub keep_raw: bool,
}

/// The alleles of a database that are looked for in the reads, each as
/// it stands there ([`LookedFor`]).
///
/// Not every allele can be told in a read. One that holds a letter other
/// than A, C, G and T says nothing certain at that place, and never lies
/// unchanged in a read: it is not looked for. Alleles with the same
/// sequence are one thing to a read: it is counted once, for the first of
/// them in the database. And a place of a read is one thing: of alleles
/// that lie there one inside the other, or overlapping, the read counts
/// for one ([`PatternSet::outermost_occurrences`]).
///
/// [`PatternSet::outermost_occurrences`]: crate::seq::search::PatternSet::outermost_occurrences
pub struct Searched {
    looked_for: LookedFor,
}

/// What becomes of an allele of the database in the search.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Fate {
    /// It is looked for, and counted under its own name.
    Own,
    /// A read that shows it is counted under the name of this allele,
    /// which has the same sequence and stands before it.
    As(usize),
    /// It is not looked for.
    NotLookedFor,
}

impl Searched {
    pub fn of(db: &[Allele]) -> Result<Self> {
        let looked_for = LookedFor::of(db.iter().map(|allele| allele.sequence.as_bytes()))?;
        if looked_for.is_empty() && !db.is_empty() {
            return Err(Error::invalid(
                "every allele of the database holds a letter other than A, C, G and T, so none of them can lie unchanged in a read. Give a database with the sequences written out",
            ));
        }
        Ok(Searched { looked_for })
    }

    /// What becomes of allele `number` of the database.
    pub fn fate(&self, number: usize) -> Fate {
        let first = self
            .looked_for
            .sequence_of(number)
            .and_then(|sequence| self.looked_for.first_of(sequence));
        match first {
            None => Fate::NotLookedFor,
            Some(first) if first == number => Fate::Own,
            Some(first) => Fate::As(first),
        }
    }

    /// What is said of the alleles that are not looked for under their
    /// own name: one line for each of the two reasons, if it applies.
    pub fn messages(&self, db: &[Allele]) -> Vec<String> {
        let mut messages: Vec<String> = not_looked_for(db, &self.looked_for, "they hold")
            .into_iter()
            .collect();
        let same_sequence: Vec<String> = db
            .iter()
            .enumerate()
            .filter_map(|(number, allele)| match self.fate(number) {
                Fate::As(first) => Some(format!("{} (as {})", allele.name, db.get(first)?.name)),
                _ => None,
            })
            .collect();
        if !same_sequence.is_empty() {
            messages.push(format!(
                "{} of {} alleles have the sequence of an allele that stands before them in the database. A read cannot tell them apart: it is counted once, under the name of the first: {}",
                same_sequence.len(),
                db.len(),
                some_of(same_sequence)
            ));
        }
        messages
    }

    /// The alleles a read shows, in the order of the database, each where
    /// it lies first: `(allele, start, end)`, the places counted from 0
    /// and the end not included.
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
        let found = self
            .looked_for
            .patterns()
            .outermost_occurrences(read.as_bytes());
        // A sequence is counted for the first allele that has it.
        let allele = |sequence: usize| self.looked_for.first_of(sequence);
        let shown = found
            .occurrences
            .into_iter()
            .filter_map(|hit| Some((allele(hit.pattern)?, hit.start, hit.end)))
            .collect();
        let overlapped = found
            .overlapped
            .into_iter()
            .filter_map(|(counted, not)| Some((allele(counted)?, allele(not)?)))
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
    let named = pairs.iter().map(|&((counted, not), reads)| {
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
    });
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
    /// with a `full_count` column. The columns are those of the settings,
    /// whatever was found: a search that finds nothing gives no rows.
    pub collapsed: Frame,
    /// Every match in read order (only when requested).
    pub raw: Option<Frame>,
    pub border: Vec<BorderRow>,
    /// What the reads show of the spacers of the genes, where the reads
    /// were asked ([`SpacerRule::FromReads`] with a part of the signal
    /// reported that lies behind the spacer).
    pub spacers: Option<SpacerEvidence>,
}

/// An allele in a read: `(allele, start, end)`, counted from 0, the end
/// not included.
type Place = (usize, usize, usize);

/// Two alleles that overlap at a place of a read, neither inside the
/// other: `(counted, not counted)`.
type Overlap = (usize, usize);

/// One match found in a read.
struct Hit {
    allele: usize,
    /// The values of the columns of the layout.
    values: Vec<String>,
    /// `Some(accepted)` when the border filter looked at this match.
    border_verdict: Option<bool>,
}

/// What a read gives.
enum InRead {
    /// It holds a letter that is neither a base nor an N, at this place,
    /// and cannot be compared.
    LeftOut(usize, char),
    /// The matches of the read, and the pairs of alleles that overlap in
    /// it ([`Searched::shown_in`]).
    Shown(Vec<Hit>, Vec<Overlap>),
}

/// `(read, allele, values of the columns, reads)` of one row.
type Row = (usize, usize, Vec<String>, i64);

struct Collapser {
    index: HashMap<(usize, usize, Vec<String>), usize>,
    rows: Vec<Row>,
    read_keys: HashMap<(String, String), usize>,
    name_keys: HashMap<String, usize>,
    /// Expected errors of the reads counted for every row.
    read_errors: ReadErrors,
}

impl Collapser {
    fn new() -> Self {
        Collapser {
            index: HashMap::new(),
            rows: Vec::new(),
            read_keys: HashMap::new(),
            name_keys: HashMap::new(),
            read_errors: ReadErrors::default(),
        }
    }

    fn add(&mut self, table: &Reads, db: &[Allele], read: usize, hit: Hit) {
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
        let key = (read_key, name_key, hit.values);
        let row = match self.index.get(&key) {
            Some(&row) => {
                self.rows[row].3 += 1;
                row
            }
            None => {
                let row = self.rows.len();
                self.rows.push((read, hit.allele, key.2.clone(), 1));
                self.index.insert(key, row);
                row
            }
        };
        let expected = table.expected_errors.as_ref().and_then(|e| e[read]);
        self.read_errors.add(row, expected);
    }
}

fn rows_to_frame(
    table: &Reads,
    db: &[Allele],
    layout: &Layout,
    rows: &[Row],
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
    fn value(row: &Row, column: usize) -> &str {
        row.2.get(column).map_or("", String::as_str)
    }
    for (column, name) in layout.columns().into_iter().enumerate() {
        frame.push_column(
            name,
            Column::from_strings(rows.iter().map(|row| value(row, column))),
        )?;
    }
    for (column, name) in layout.length_columns() {
        frame.push_column(
            name,
            Column::from_ints(rows.iter().map(|row| value(row, column).len() as i64)),
        )?;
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

/// Go through the reads once before they are counted: `seen` is what one
/// read shows of an allele at `start..end` (it gets the read, the allele
/// and the two places), `keep` takes it, read by read in their order. A
/// read that cannot be compared shows nothing, as when the reads are
/// counted.
fn first_pass<T: Send>(
    table: &Reads,
    searched: &Searched,
    seen: impl Fn(&str, usize, usize) -> T + Sync,
    mut keep: impl FnMut(usize, T),
) -> Result<()> {
    table.for_each_portion(|_, reads| {
        let per_read: Vec<Vec<(usize, T)>> = reads
            .par_iter()
            .map(|read| {
                if other_letter(read).is_some() {
                    return Vec::new();
                }
                searched
                    .in_read(read)
                    .map(|(allele, start, end)| (allele, seen(read, start, end)))
                    .collect()
            })
            .collect();
        for (allele, shown) in per_read.into_iter().flatten() {
            keep(allele, shown);
        }
        Ok(())
    })
}

/// Choose per-gene numbers of bases so that the share `share` of the
/// matches of a gene stays clear of the read borders with them.
fn calibrate(
    table: &Reads,
    db: &[Allele],
    searched: &Searched,
    settings: &ScanSettings<'_>,
    asked: usize,
    share: f64,
) -> Result<PerGeneExtension> {
    info!(
        "Calibrating per-gene extension targeting ≥ {}% safe reads",
        (share * 100.0).round() as i64
    );
    let signal = Side::with_signal(settings.gene);
    let mut before: HashMap<String, Vec<usize>> = HashMap::new();
    let mut after: HashMap<String, Vec<usize>> = HashMap::new();
    first_pass(
        table,
        searched,
        |read, start, end| Room::of(start, end, read.len()).clear_bases(asked, settings.border),
        |allele, clear| {
            let gene = gene_of(&db[allele].name);
            for (side, of_side, clear) in [
                (Side::Before, &mut before, clear.0),
                (Side::After, &mut after, clear.1),
            ] {
                if signal.contains(&side) {
                    of_side.entry(gene.to_string()).or_default().push(clear);
                }
            }
        },
    )?;
    let quantiles = |lengths: HashMap<String, Vec<usize>>| -> HashMap<String, usize> {
        lengths
            .into_iter()
            .map(|(gene, values)| (gene, safe_quantile(&values, share, asked)))
            .collect()
    };
    let calibrated = PerGeneExtension {
        before: quantiles(before),
        after: quantiles(after),
    };
    info!(
        "Per-gene extension calibrated for {} genes",
        calibrated.n_genes()
    );
    Ok(calibrated)
}

/// What the reads show of the spacers on `sides` of every gene
/// ([`super::signal`]).
fn spacer_evidence(
    table: &Reads,
    db: &[Allele],
    searched: &Searched,
    sides: &[Side],
) -> Result<SpacerEvidence> {
    let mut evidence = SpacerEvidence::default();
    first_pass(
        table,
        searched,
        |read, start, end| -> Vec<Evidence> {
            sides
                .iter()
                .map(|&side| Evidence::of(read, start, end, side))
                .collect()
        },
        |allele, shown| {
            let gene = gene_of(&db[allele].name);
            for (side, shown) in sides.iter().zip(&shown) {
                evidence.add(gene, *side, shown);
            }
        },
    )?;
    Ok(evidence)
}

/// What is known of the genes for cutting what stands next to their
/// alleles: of the genes that have something of their own, and of all
/// others.
struct Known {
    by_gene: HashMap<String, GeneSides>,
    other: GeneSides,
}

impl Known {
    fn same(sides: GeneSides) -> Self {
        Known {
            by_gene: HashMap::new(),
            other: sides,
        }
    }

    fn sides(&self, gene: &str) -> GeneSides {
        self.by_gene.get(gene).copied().unwrap_or(self.other)
    }
}

/// What one read gives ([`InRead`]).
fn hits_in_read(
    read: &str,
    db: &[Allele],
    searched: &Searched,
    layout: &Layout,
    known: &Known,
    border: usize,
) -> InRead {
    if let Some((place, letter)) = other_letter(read) {
        return InRead::LeftOut(place, letter);
    }
    let (shown, overlapped) = searched.shown_in(read);
    let hits = shown
        .into_iter()
        .map(|(allele, start, end)| {
            let sides = known.sides(gene_of(&db[allele].name));
            let border_verdict = (border > 0).then(|| {
                let (before, after) = layout.reach(&sides);
                !Room::of(start, end, read.len()).reaches_border(before, after, border)
            });
            Hit {
                allele,
                values: layout.cut(read, start, end, &sides),
                border_verdict,
            }
        })
        .collect();
    InRead::Shown(hits, overlapped)
}

/// Find the alleles every read shows: each allele where it lies first,
/// and not where it is a part of a longer allele ([`Searched`]).
pub fn scan(
    table: &Reads,
    db: &[Allele],
    searched: &Searched,
    settings: &ScanSettings<'_>,
) -> Result<ScanResult> {
    let layout = Layout::of(settings.gene, settings.mode, settings.far_side_bases);
    // What has to be known of the genes before a read can be counted:
    // the number of bases, where it is adjusted gene by gene, and the
    // spacers, where the reads are to show them and a part of the signal
    // behind the spacer is reported.
    let mut spacers = None;
    let known = match (settings.mode, settings.spacer) {
        (FlankMode::Extension(asked), _) => {
            let asked = *asked;
            let mut known = Known::same(GeneSides {
                bases: (asked, asked),
                ..GeneSides::default()
            });
            if let (Some(share), true) = (settings.adjust, settings.border > 0) {
                let chosen = calibrate(table, db, searched, settings, asked, share)?;
                let genes: Vec<&String> = chosen.before.keys().chain(chosen.after.keys()).collect();
                for gene in genes {
                    known.by_gene.insert(
                        gene.clone(),
                        GeneSides {
                            bases: chosen.bases_for(gene, asked),
                            ..GeneSides::default()
                        },
                    );
                }
            }
            known
        }
        (FlankMode::Rss(_), SpacerRule::Given(given)) => Known::same(GeneSides {
            spacers: given,
            ..GeneSides::default()
        }),
        (FlankMode::Rss(_), SpacerRule::FromReads) => {
            let mut known = Known::same(GeneSides::default());
            let sides = layout.sides_by_spacer();
            if !sides.is_empty() {
                let evidence = spacer_evidence(table, db, searched, &sides)?;
                for (gene, _, _) in evidence.iter() {
                    known.by_gene.entry(gene.to_string()).or_insert(GeneSides {
                        spacers: evidence.spacers(gene),
                        ..GeneSides::default()
                    });
                }
                spacers = Some(evidence);
            }
            known
        }
    };
    let known = &known;
    let layout = &layout;

    let mut collapser = Collapser::new();
    let mut raw_rows: Vec<Row> = Vec::new();
    let mut border_index: HashMap<(String, String), usize> = HashMap::new();
    let mut border: Vec<BorderRow> = Vec::new();
    // Reads that hold two alleles overlapping at a place, and the pairs.
    let mut overlap_reads = 0usize;
    let mut overlaps: BTreeMap<Overlap, usize> = BTreeMap::new();
    let mut left_out = LeftOut::default();

    // The reads are gone through a portion at a time; what is kept of
    // them is what is counted.
    table.for_each_portion(|offset, chunk| {
        let per_read: Vec<InRead> = chunk
            .par_iter()
            .map(|read| hits_in_read(read, db, searched, layout, known, settings.border))
            .collect();
        for (i, in_read) in per_read.into_iter().enumerate() {
            let read = offset + i;
            let (hits, overlapped) = match in_read {
                InRead::LeftOut(place, letter) => {
                    left_out.add(read, place, letter);
                    continue;
                }
                InRead::Shown(hits, overlapped) => (hits, overlapped),
            };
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
                    raw_rows.push((read, hit.allele, hit.values.clone(), 1));
                }
                collapser.add(table, db, read, hit);
            }
        }
        Ok(())
    })?;

    if let Some(message) = left_out.message(table.len()) {
        warn!("{message}");
    }
    if overlap_reads > 0 {
        let pairs: Vec<(Overlap, usize)> = overlaps.into_iter().collect();
        warn!("{}", overlap_message(db, overlap_reads, &pairs));
    }

    let columns = layout.columns();
    let mut collapsed = rows_to_frame(table, db, layout, &collapser.rows, true)?;
    collapser.read_errors.push_columns(&mut collapsed)?;
    // The rows stand in the order of the reads that brought them. What
    // is made of them must not depend on that order, so they are put in
    // one of their own: where two versions of the neighbouring bases have
    // the same number of reads, the bases decide which comes first.
    let mut order: Vec<&str> = vec!["well", "case", "db_name"];
    order.extend(columns.iter().copied());
    let mut collapsed = collapsed.sorted_asc(&order)?;
    let counted = count_with_their_version(&mut collapsed, &columns)?;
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
        .then(|| rows_to_frame(table, db, layout, &raw_rows, false))
        .transpose()?;
    Ok(ScanResult {
        collapsed,
        raw,
        border,
        spacers,
    })
}

#[cfg(test)]
mod tests {
    use super::super::flanks::{RssElement, Spacer};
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
        // The shorter allele on its own after the longer one: both. The
        // longer one takes the first 13 bases; two bases on, the shorter
        // one has its 10 bases to itself.
        assert_eq!(
            shown(&searched, &db, "ACGTACGGTTCAGAAACGTACGGTTAA"),
            [("G*01".to_string(), 15, 25), ("G*02".to_string(), 0, 13)]
        );
        assert!(searched.messages(&db).is_empty());
        assert!((0..4).all(|allele| searched.fate(allele) == Fate::Own));
    }

    #[test]
    fn an_allele_with_a_letter_that_is_no_base_is_not_looked_for() {
        let db = db(&[("G*01", "ACGTNCGGTT"), ("G*02", "ACGTACGGTT")]);
        let searched = Searched::of(&db).unwrap();
        // The read holds an N where the allele does: N stands for a base
        // that is not known, in either, and they are not known to agree.
        assert!(shown(&searched, &db, "CCACGTNCGGTTCC").is_empty());
        assert_eq!(shown(&searched, &db, "CCACGTACGGTTCC").len(), 1);
        assert_eq!(searched.fate(0), Fate::NotLookedFor);
        assert_eq!(searched.fate(1), Fate::Own);
        assert_eq!(
            searched.messages(&db),
            ["1 of 2 alleles are not looked for, because they hold letters other than A, C, G and T and cannot lie unchanged in a read: G*01"]
        );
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
        // The allele lies in the bases 3 to 12 of the read.
        assert_eq!(
            shown(&searched, &db, "CCACGTACGGTTCC"),
            [("G*02".to_string(), 2, 12)]
        );
        assert_eq!(searched.fate(0), Fate::Own);
        assert_eq!(searched.fate(2), Fate::As(0));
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

    const ALLELE: &str = "ACGTACGGTTAACCGGTTAA";

    /// A search for V alleles with five bases reported before them.
    fn scanned_for(
        alleles: &[(&str, &str)],
        lines: &[String],
        border: usize,
        mode: &FlankMode,
    ) -> ScanResult {
        let db = db(alleles);
        let (_file, table) = reads(lines);
        let settings = ScanSettings {
            gene: GeneType::V,
            far_side_bases: 5,
            mode,
            spacer: SpacerRule::FromReads,
            border,
            adjust: None,
            keep_raw: false,
        };
        scan(&table, &db, &Searched::of(&db).unwrap(), &settings).unwrap()
    }

    fn scanned(lines: &[String], border: usize, mode: &FlankMode) -> ScanResult {
        scanned_for(&[("V1*01", ALLELE)], lines, border, mode)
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
        let line = |after: &str| format!("1\tD1\tNAME\tGGGGG{ALLELE}{after}");
        let lines = [
            line("CACAGTGTTTTTTTTTT"), // the heptamer and ten bases more
            line("CACAGTGTTT"),        // the heptamer within the last ten
            line("CACA"),              // the read ends inside the heptamer
            line(""),                  // the read ends with the allele
        ];
        let heptamer = FlankMode::Rss(vec![RssElement::Heptamer]);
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
        let line = |well: u32, after: &str| format!("{well}\tD{well}\tNAME\tGGGGG{ALLELE}{after}");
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

    #[test]
    fn a_search_that_finds_nothing_has_the_columns_that_were_asked_for() {
        // No read holds the allele, or every read that does is too near
        // the border: the table has no rows, and the columns it would
        // have with rows, in both ways of saying what is reported.
        let nowhere = ["1\tD1\tNAME\tGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG".to_string()];
        let at_the_border = [format!("1\tD1\tNAME\tGGGGG{ALLELE}CACAGTGTT")];
        for (lines, border, matched) in [(&nowhere, 0, 0), (&at_the_border, 10, 1)] {
            let heptamer = scanned(lines, border, &FlankMode::Rss(vec![RssElement::Heptamer]));
            assert_eq!(heptamer.collapsed.nrows(), 0);
            for name in ["well", "case", "db_name", "prefix", "sequence", "heptamer"] {
                assert!(heptamer.collapsed.has_column(name), "{name}");
            }
            assert!(heptamer.collapsed.has_column("full_count"));
            assert!(!heptamer.collapsed.has_column("suffix"));
            let bases = scanned(lines, border, &FlankMode::Extension(7));
            assert_eq!(bases.collapsed.nrows(), 0);
            for name in [
                "well",
                "case",
                "db_name",
                "prefix",
                "sequence",
                "suffix",
                "prefix_len",
                "suffix_len",
                "full_count",
            ] {
                assert!(bases.collapsed.has_column(name), "{name}");
            }
            let seen: usize = bases.border.iter().map(|row| row.matched_total).sum();
            assert_eq!(seen, matched);
            assert!(bases.border.iter().all(|row| row.accepted_total == 0));
        }
    }

    #[test]
    fn a_read_with_a_letter_that_cannot_be_compared_is_left_out() {
        let line = |before: &str, after: &str| format!("1\tD1\tNAME\t{before}{ALLELE}{after}");
        let lines = [
            line("GGGGG", "CACAGTGTT"),
            // A letter of two bytes where the heptamer ends, one before
            // the allele, and a gap sign: none of them is a read of bases.
            line("GGGGG", "CACAGTéTT"),
            line("GGéGG", "CACAGTGTT"),
            line("GG-GG", "CACAGTGTT"),
            // A base that was not read is a letter of a read.
            line("GGGGG", "CACAGNGTT"),
        ];
        for mode in [
            FlankMode::Rss(vec![RssElement::Heptamer]),
            FlankMode::all_rss(),
            FlankMode::Extension(7),
        ] {
            let found = scanned(&lines, 0, &mode);
            // The first read, and the read with the N counted with it.
            assert_eq!(column(&found.collapsed, "full_count"), ["2"], "{mode:?}");
            assert_eq!(column(&found.collapsed, "prefix"), ["GGGGG"], "{mode:?}");
        }
    }

    #[test]
    fn the_signal_of_every_gene_is_cut_by_the_spacer_its_reads_show() {
        // Two genes in one plate: the signal of the first has a spacer of
        // 12 bases, that of the second one of 23.
        let other = "TTGACCATGACCATGACCGA";
        let signal = |spacer: usize| format!("CACAGTG{}ACAAAAACC", "T".repeat(spacer));
        let line = |allele: &str, spacer: usize| {
            format!(
                "1\tD1\tNAME\tGGGGG{allele}{}{}",
                signal(spacer),
                "G".repeat(30)
            )
        };
        let lines = [
            line(ALLELE, 12),
            line(ALLELE, 12),
            line(other, 23),
            line(other, 23),
        ];
        let found = scanned_for(
            &[("V1*01", ALLELE), ("V2*01", other)],
            &lines,
            0,
            &FlankMode::all_rss(),
        );
        assert_eq!(column(&found.collapsed, "db_name"), ["V1*01", "V2*01"]);
        assert_eq!(column(&found.collapsed, "heptamer"), ["CACAGTG"; 2]);
        assert_eq!(
            column(&found.collapsed, "spacer"),
            ["T".repeat(12), "T".repeat(23)]
        );
        assert_eq!(column(&found.collapsed, "nonamer"), ["ACAAAAACC"; 2]);
        assert_eq!(column(&found.collapsed, "full_count"), ["2", "2"]);
        let evidence = found.spacers.unwrap();
        assert_eq!(evidence.spacers("V1").after, Some(Spacer::Twelve));
        assert_eq!(evidence.spacers("V2").after, Some(Spacer::TwentyThree));
        // A V gene has no signal before it.
        assert_eq!(evidence.spacers("V1").before, None);
        // Where only the heptamer is reported, the reads are not asked.
        let heptamer = FlankMode::Rss(vec![RssElement::Heptamer]);
        assert!(scanned(&lines, 0, &heptamer).spacers.is_none());
    }
}
