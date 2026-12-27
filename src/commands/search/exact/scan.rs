//! Going through the reads: which alleles each of them shows, and what
//! stands next to them. Reads of a well that show the same are one
//! [`Version`].

use std::collections::{BTreeMap, HashMap};

use rayon::prelude::*;

use super::border::Room;
use super::flanks::{FlankMode, Layout};
use super::genes::{known_of_genes, Known};
use super::rows::{Shown, Version};
use super::searched::{self, by_chance_message, overlap_message, Overlap, Searched};
use super::signal::{SpacerEvidence, SpacerRule};
use crate::columns::counts::groups_of;
use crate::columns::flank_versions::{self, Counted};
use crate::columns::read_quality::ReadErrors;
use crate::commands::search::LeftOut;
use crate::error::Result;
use crate::logging::with_thousands;
use crate::seq::dna::other_letter;
use crate::seq::{gene_of, Allele, GeneType, Reads};
use crate::{info, warn};

/// How matches are located and what is extracted around them.
pub struct ScanSettings<'a> {
    pub gene: GeneType,
    /// Bases reported on the side without a recombination signal.
    pub far_side_bases: usize,
    /// What is reported on the side of the signal.
    pub rss_side: &'a FlankMode,
    /// How the spacers of the signals are known.
    pub spacer_bases: SpacerRule,
    /// Bases at each end of a read that what is reported on the side of
    /// the signal stays clear of; 0 for none.
    pub read_border: usize,
    /// With a number of bases on the side of the signal and a border:
    /// shorten the number gene by gene, so that this share of the reads
    /// of a gene stays clear of the border.
    pub adjust_rss_side: Option<f64>,
    /// Keep every individual match (for the `--write-unfiltered` table).
    pub keep_unfiltered: bool,
}

/// Border-filter bookkeeping for one donor and gene.
#[derive(Debug, Clone, PartialEq)]
pub struct BorderRow {
    pub donor: String,
    pub gene: String,
    pub matched_total: usize,
    pub accepted_total: usize,
}

impl BorderRow {
    pub fn rejected(&self) -> usize {
        self.matched_total - self.accepted_total
    }
}

/// What the reads show.
pub struct ScanResult {
    /// The columns of what a read shows of an allele: the parts of
    /// every [`Shown`].
    pub layout: Layout,
    /// One version per well, allele and parts, in the order of these,
    /// with the reads counted with it. A search that finds nothing gives
    /// none.
    pub versions: Vec<Version>,
    /// Every match in read order (only when requested).
    pub unfiltered: Option<Vec<Shown>>,
    pub border: Vec<BorderRow>,
    /// What the reads show of the spacers of the genes, where the reads
    /// were asked ([`SpacerRule::FromReads`] with a part of the signal
    /// reported that lies behind the spacer).
    pub spacers: Option<SpacerEvidence>,
}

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
    /// The matches of the read, and the alleles that lie in it and are not
    /// counted ([`Searched::shown_in`]).
    Shown(Vec<Hit>, searched::InRead),
}

/// What one read shows of an allele, by name.
fn shown(table: &Reads, db: &[Allele], read: usize, allele: usize, parts: Vec<String>) -> Shown {
    Shown {
        well: table.well[read].to_string(),
        donor: table.donor[read].to_string(),
        allele: db[allele].name.clone(),
        parts,
    }
}

/// `(read, allele, values of the columns, reads)` of one version: the
/// first read that showed it.
type Row = (usize, usize, Vec<String>, i64);

/// The versions in the making.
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
        // Rows are identical when well, donor, allele *name* and flanks agree.
        let next = self.read_keys.len();
        let read_key = *self
            .read_keys
            .entry((table.well[read].to_string(), table.donor[read].to_string()))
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

    /// The versions, in the order of the reads that brought them.
    fn versions(self, table: &Reads, db: &[Allele]) -> Vec<Version> {
        let read_errors = self.read_errors;
        self.rows
            .into_iter()
            .enumerate()
            .map(|(row, (read, allele, parts, reads))| Version {
                shown: shown(table, db, read, allele, parts),
                full_count: reads,
                read_errors: read_errors.of_row(row),
            })
            .collect()
    }
}

/// What the reads give, read by read.
struct Gathered {
    collapser: Collapser,
    unfiltered: Option<Vec<Shown>>,
    border_index: HashMap<(String, String), usize>,
    border: Vec<BorderRow>,
    /// Reads that hold two alleles overlapping at a place, and the pairs.
    overlap_reads: usize,
    overlaps: BTreeMap<Overlap, usize>,
    /// Reads in which an allele lies only where no gene is.
    by_chance: BTreeMap<usize, usize>,
    left_out: LeftOut,
}

impl Gathered {
    fn new(keep_unfiltered: bool) -> Self {
        Gathered {
            collapser: Collapser::new(),
            unfiltered: keep_unfiltered.then(Vec::new),
            border_index: HashMap::new(),
            border: Vec::new(),
            overlap_reads: 0,
            overlaps: BTreeMap::new(),
            by_chance: BTreeMap::new(),
            left_out: LeftOut::default(),
        }
    }

    /// Take what the read `read` gives.
    fn take(&mut self, table: &Reads, db: &[Allele], read: usize, in_read: InRead) {
        let (hits, not_counted) = match in_read {
            InRead::LeftOut(place, letter) => {
                self.left_out.add(read, place, letter);
                return;
            }
            InRead::Shown(hits, not_counted) => (hits, not_counted),
        };
        self.overlap_reads += usize::from(!not_counted.overlapped.is_empty());
        for pair in not_counted.overlapped {
            *self.overlaps.entry(pair).or_insert(0) += 1;
        }
        for allele in not_counted.by_chance {
            *self.by_chance.entry(allele).or_insert(0) += 1;
        }
        for hit in hits {
            if let Some(accepted) = hit.border_verdict {
                let gene = gene_of(&db[hit.allele].name);
                if !self.border_verdict(&table.donor[read], gene, accepted) {
                    continue;
                }
            }
            if let Some(unfiltered) = &mut self.unfiltered {
                unfiltered.push(shown(table, db, read, hit.allele, hit.values.clone()));
            }
            self.collapser.add(table, db, read, hit);
        }
    }

    /// Count a match the border filter looked at for its donor and gene;
    /// whether it is accepted.
    fn border_verdict(&mut self, donor: &str, gene: &str, accepted: bool) -> bool {
        let key = (donor.to_string(), gene.to_string());
        let border = &mut self.border;
        let slot = *self.border_index.entry(key.clone()).or_insert_with(|| {
            border.push(BorderRow {
                donor: key.0,
                gene: key.1,
                matched_total: 0,
                accepted_total: 0,
            });
            border.len() - 1
        });
        border[slot].matched_total += 1;
        border[slot].accepted_total += usize::from(accepted);
        accepted
    }

    /// Say what could not be counted as it is: reads left out, reads in
    /// which alleles overlap, and alleles that lie where no gene is.
    fn say(&self, db: &[Allele], reads: usize) {
        if let Some(message) = self.left_out.message(reads) {
            warn!("{message}");
        }
        if self.overlap_reads > 0 {
            let pairs: Vec<(Overlap, usize)> =
                self.overlaps.iter().map(|(pair, n)| (*pair, *n)).collect();
            warn!("{}", overlap_message(db, self.overlap_reads, &pairs));
        }
        if !self.by_chance.is_empty() {
            let alleles: Vec<(usize, usize)> = self
                .by_chance
                .iter()
                .map(|(allele, n)| (*allele, *n))
                .collect();
            info!("{}", by_chance_message(db, &alleles));
        }
    }
}

/// Count the reads that show an allele with one base next to it read
/// wrongly, or not read at all, with the version of the neighbouring
/// bases they come from ([`flank_versions`]).
///
/// The versions stand in the order of the reads that brought them. What
/// is made of them must not depend on that order, so they are put in
/// one of their own first: where two versions of the neighbouring bases
/// have the same number of reads, the bases decide which comes first.
fn counted_with_their_version(mut versions: Vec<Version>) -> Vec<Version> {
    versions.sort_by(|a, b| a.shown.cmp(&b.shown));
    let reads: Vec<i64> = versions.iter().map(|version| version.full_count).collect();
    let groups = groups_of(versions.iter().map(|version| {
        let shown = &version.shown;
        (&shown.well, &shown.donor, &shown.allele)
    }));
    let parts = |row: usize| -> Vec<&str> {
        versions[row]
            .shown
            .parts
            .iter()
            .map(String::as_str)
            .collect()
    };
    let texts: Vec<String> = (0..versions.len())
        .map(|row| parts(row).join("\t"))
        .collect();
    let recounted = flank_versions::recount(
        &reads,
        groups.iter().map(Vec::as_slice),
        &texts,
        |first, second| flank_versions::relation_of(&parts(first), &parts(second)),
    );
    say_counted(&recounted.counted);
    if !recounted.counted.any() {
        return versions;
    }
    versions
        .into_iter()
        .zip(recounted.full_count)
        .zip(recounted.keep)
        .filter_map(|((mut version, full_count), keep)| {
            version.full_count = full_count;
            keep.then_some(version)
        })
        .collect()
}

/// What the log says of the reads counted with another version.
fn say_counted(counted: &Counted) {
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
    let mut in_read = searched.shown_in(read);
    let hits = std::mem::take(&mut in_read.places)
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
    InRead::Shown(hits, in_read)
}

/// Find the alleles every read shows: each allele where it lies first,
/// and not where it is a part of a longer allele ([`Searched`]).
pub fn scan(
    table: &Reads,
    db: &[Allele],
    searched: &Searched,
    settings: &ScanSettings<'_>,
) -> Result<ScanResult> {
    let layout = Layout::of(settings.gene, settings.rss_side, settings.far_side_bases);
    let (known, spacers) = known_of_genes(table, db, searched, settings, &layout)?;
    let mut gathered = Gathered::new(settings.keep_unfiltered);
    // The reads are gone through a portion at a time; what is kept of
    // them is what is counted.
    table.for_each_portion(|offset, chunk| {
        let per_read: Vec<InRead> = chunk
            .par_iter()
            .map(|read| hits_in_read(read, db, searched, &layout, &known, settings.read_border))
            .collect();
        for (i, in_read) in per_read.into_iter().enumerate() {
            gathered.take(table, db, offset + i, in_read);
        }
        Ok(())
    })?;
    gathered.say(db, table.len());
    let Gathered {
        collapser,
        unfiltered,
        mut border,
        ..
    } = gathered;
    let versions = counted_with_their_version(collapser.versions(table, db));
    border.sort_by(|a, b| (&a.donor, &a.gene).cmp(&(&b.donor, &b.gene)));
    Ok(ScanResult {
        layout,
        versions,
        unfiltered,
        border,
        spacers,
    })
}

#[cfg(test)]
mod tests {
    use super::super::flanks::{RssElement, Spacer};
    use super::super::summarize::counted;
    use super::super::tables::count_table;
    use super::*;
    use crate::frame::Frame;
    use std::io::Write;

    fn db(alleles: &[(&str, &str)]) -> Vec<Allele> {
        alleles
            .iter()
            .map(|(name, sequence)| Allele::new(*name, *sequence))
            .collect()
    }

    fn reads(lines: &[String]) -> (tempfile::NamedTempFile, Reads) {
        let mut file = tempfile::Builder::new().suffix(".tsv").tempfile().unwrap();
        writeln!(file, "well\tdonor\tname\tgenomic_sequence").unwrap();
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
            rss_side: mode,
            spacer_bases: SpacerRule::FromReads,
            read_border: border,
            adjust_rss_side: None,
            keep_unfiltered: false,
        };
        scan(
            &table,
            &db,
            &Searched::of(&db, GeneType::V).unwrap(),
            &settings,
        )
        .unwrap()
    }

    fn scanned(lines: &[String], border: usize, mode: &FlankMode) -> ScanResult {
        scanned_for(&[("V1*01", ALLELE)], lines, border, mode)
    }

    /// The values of a column of the versions found, as their table
    /// has them.
    fn column(found: &ScanResult, name: &str) -> Vec<String> {
        let part = found
            .layout
            .columns()
            .iter()
            .position(|column| *column == name);
        found
            .versions
            .iter()
            .map(|version| match (name, part) {
                (_, Some(at)) => version.shown.parts[at].clone(),
                ("well", _) => version.shown.well.clone(),
                ("donor", _) => version.shown.donor.clone(),
                ("db_name", _) => version.shown.allele.clone(),
                ("full_count", _) => version.full_count.to_string(),
                _ => panic!("no column {name}"),
            })
            .collect()
    }

    /// The table of the versions found, as the search makes it.
    fn table_of(found: &ScanResult) -> Frame {
        let rows = counted(found.versions.clone(), &found.layout, None);
        count_table(&rows, &found.layout, false).unwrap()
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
        assert_eq!(column(&all, "heptamer"), ["", "CACA", "CACAGTG"]);
        assert_eq!(column(&all, "full_count"), ["1", "1", "2"]);
        assert!(all.border.is_empty());
        // With one, only the read whose heptamer is whole and clear of it.
        let clear = scanned(&lines, 10, &heptamer);
        assert_eq!(column(&clear, "heptamer"), ["CACAGTG"]);
        assert_eq!(column(&clear, "full_count"), ["1"]);
        assert_eq!(
            (
                clear.border[0].matched_total,
                clear.border[0].accepted_total
            ),
            (4, 1)
        );
        // The same rule for a number of bases.
        let seven = scanned(&lines, 10, &FlankMode::Extension(7));
        assert_eq!(column(&seven, "suffix"), ["CACAGTG"]);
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
        for name in ["well", "donor", "db_name", "heptamer", "full_count"] {
            assert_eq!(column(&one, name), column(&other, name));
        }
        assert_eq!(
            column(&one, "heptamer"),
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
            let table = table_of(&heptamer);
            assert_eq!(table.nrows(), 0);
            for name in ["well", "donor", "db_name", "prefix", "sequence", "heptamer"] {
                assert!(table.has_column(name), "{name}");
            }
            assert!(table.has_column("full_count"));
            assert!(!table.has_column("suffix"));
            let bases = scanned(lines, border, &FlankMode::Extension(7));
            let table = table_of(&bases);
            assert_eq!(table.nrows(), 0);
            for name in [
                "well",
                "donor",
                "db_name",
                "prefix",
                "sequence",
                "suffix",
                "prefix_len",
                "suffix_len",
                "full_count",
            ] {
                assert!(table.has_column(name), "{name}");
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
            assert_eq!(column(&found, "full_count"), ["2"], "{mode:?}");
            assert_eq!(column(&found, "prefix"), ["GGGGG"], "{mode:?}");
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
        assert_eq!(column(&found, "db_name"), ["V1*01", "V2*01"]);
        assert_eq!(column(&found, "heptamer"), ["CACAGTG"; 2]);
        assert_eq!(column(&found, "spacer"), ["T".repeat(12), "T".repeat(23)]);
        assert_eq!(column(&found, "nonamer"), ["ACAAAAACC"; 2]);
        assert_eq!(column(&found, "full_count"), ["2", "2"]);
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
