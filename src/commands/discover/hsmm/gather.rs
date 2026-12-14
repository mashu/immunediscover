//! The D genes found in the reads of a plate, gathered per donor and
//! sequence.
//!
//! Which sequence a read shows is decided by the gene alone: the bases
//! between the two heptamers. Everything that is said of a sequence, its
//! nearest allele, its distance from it, its gene, follows from those
//! bases and from nothing else. The signals around it, and what the
//! model made of a read, are reported for the row but decide nothing.
//!
//! Nothing here depends on the order of the reads: the same reads in
//! another order give the same table.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::sync::Arc;

use super::FLANK_COLUMNS;
use crate::columns::read_quality::ReadErrors;
use crate::distance::levenshtein;
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::seq::{Allele, Reads};

/// What stands around a D sequence in a read, and what the model says
/// about the read.
#[derive(Clone)]
pub struct Around {
    /// The six signal parts, in `FLANK_COLUMNS` order, separated by tabs.
    pub flanks: Box<str>,
    pub heptamer_logp_pre: f64,
    pub heptamer_logp_post: f64,
    pub log_path_prob: f64,
    pub log_total_prob: f64,
    pub placement_doubt: f64,
    pub signal_log_odds: f64,
}

impl Around {
    fn flank(&self, part: usize) -> &str {
        self.flanks.split('\t').nth(part).unwrap_or("")
    }

    /// Whether the place of the gene is clearer in the read of `self`
    /// than in that of `other`: less doubt about it, and of two reads
    /// with the same doubt the one the model fits better. Of the reads
    /// that show a sequence between the same signals, the clearest is the
    /// one whose numbers are reported.
    fn clearer_than(&self, other: &Around) -> bool {
        self.placement_doubt
            .total_cmp(&other.placement_doubt)
            .then(other.log_path_prob.total_cmp(&self.log_path_prob))
            .then(other.log_total_prob.total_cmp(&self.log_total_prob))
            == Ordering::Less
    }
}

/// One of the numbers the model gives for a read.
type Number = fn(&Around) -> f64;

/// One detected D segment: the read, the gene, and what is around it.
pub struct Detected {
    pub read: usize,
    pub sequence: String,
    pub around: Around,
}

/// The allele of the database a sequence is, or is nearest to: the one
/// with the fewest substituted, inserted and deleted bases beside it, and
/// of several such alleles the first of the database.
pub fn nearest_allele(sequence: &str, db: &[Allele]) -> Option<(usize, i64)> {
    let mut nearest: Option<(usize, i64)> = None;
    for (number, allele) in db.iter().enumerate() {
        let distance = levenshtein(sequence.as_bytes(), allele.sequence.as_bytes()) as i64;
        if nearest.is_none_or(|(_, least)| distance < least) {
            nearest = Some((number, distance));
            if distance == 0 {
                break;
            }
        }
    }
    nearest
}

/// One version of the signals around a sequence in a donor: the read
/// that shows it most clearly, and how many reads show it.
struct Version {
    around: Around,
    reads: u32,
}

/// One sequence in one donor.
struct Entry {
    well: Arc<str>,
    case: Arc<str>,
    sequence: String,
    count: i64,
    versions: Vec<Version>,
}

impl Entry {
    /// The signals most reads of the entry show; of versions with as
    /// many reads, the one whose bases come first in the alphabet.
    fn usual(&self) -> &Around {
        let mut usual = &self.versions[0];
        for version in &self.versions[1..] {
            let more = version.reads.cmp(&usual.reads);
            if more == Ordering::Greater
                || (more == Ordering::Equal && version.around.flanks < usual.around.flanks)
            {
                usual = version;
            }
        }
        &usual.around
    }
}

/// The detections of a plate, gathered while the reads are scanned: one
/// entry per well, donor and sequence. The signals around the sequence
/// do not make an entry: reads that show the same gene between other
/// signals, or with a misread base in a signal, are reads of the same
/// sequence. The entry is reported with the signals most of its reads
/// show.
#[derive(Default)]
pub struct Collapsed {
    number_of: HashMap<(Arc<str>, Arc<str>, String), usize>,
    entries: Vec<Entry>,
    read_errors: ReadErrors,
}

impl Collapsed {
    pub fn add(&mut self, table: &Reads, found: Detected) {
        let key = (
            table.well[found.read].clone(),
            table.case[found.read].clone(),
            found.sequence,
        );
        let expected_errors = table.expected_errors.as_ref().and_then(|e| e[found.read]);
        let entry = match self.number_of.get(&key) {
            Some(&entry) => {
                let of_entry = &mut self.entries[entry];
                of_entry.count += 1;
                match of_entry
                    .versions
                    .iter_mut()
                    .find(|version| version.around.flanks == found.around.flanks)
                {
                    Some(version) => {
                        version.reads += 1;
                        if found.around.clearer_than(&version.around) {
                            version.around = found.around;
                        }
                    }
                    None => of_entry.versions.push(Version {
                        around: found.around,
                        reads: 1,
                    }),
                }
                entry
            }
            None => {
                let entry = self.entries.len();
                self.entries.push(Entry {
                    well: key.0.clone(),
                    case: key.1.clone(),
                    sequence: key.2.clone(),
                    count: 1,
                    versions: vec![Version {
                        around: found.around,
                        reads: 1,
                    }],
                });
                self.number_of.insert(key, entry);
                entry
            }
        };
        self.read_errors.add(entry, expected_errors);
    }

    /// One row per well, donor and sequence, ordered by donor, well and
    /// sequence, with the nearest allele of `db` and the differences from
    /// it (`nearest_db`, `nearest_db_dist`).
    pub fn into_frame(self, db: &[Allele]) -> Result<Frame> {
        let entries = &self.entries;
        let usual: Vec<&Around> = entries.iter().map(Entry::usual).collect();
        // What a sequence is nearest to is worked out once for each.
        let mut nearest: HashMap<&str, Option<(usize, i64)>> = HashMap::new();
        for entry in entries {
            nearest
                .entry(entry.sequence.as_str())
                .or_insert_with(|| nearest_allele(&entry.sequence, db));
        }
        let nearest_of = |entry: &Entry| nearest[entry.sequence.as_str()];

        let mut out = Frame::from_columns([
            (
                "well",
                Column::from_strings(entries.iter().map(|entry| &*entry.well)),
            ),
            (
                "case",
                Column::from_strings(entries.iter().map(|entry| &*entry.case)),
            ),
            (
                "sequence",
                Column::from_strings(entries.iter().map(|entry| entry.sequence.as_str())),
            ),
            (
                "count",
                Column::from_ints(entries.iter().map(|entry| entry.count)),
            ),
        ])?;
        self.read_errors.push_columns(&mut out)?;
        for (part, name) in FLANK_COLUMNS.iter().enumerate() {
            out.push_column(
                *name,
                Column::from_strings(usual.iter().map(|around| around.flank(part))),
            )?;
        }
        let numbers: [(&str, Number); 6] = [
            ("heptamer_logp_pre", |around| around.heptamer_logp_pre),
            ("heptamer_logp_post", |around| around.heptamer_logp_post),
            ("log_path_prob", |around| around.log_path_prob),
            ("log_total_prob", |around| around.log_total_prob),
            ("placement_doubt", |around| around.placement_doubt),
            ("signal_log_odds", |around| around.signal_log_odds),
        ];
        for (name, of) in numbers {
            out.push_column(
                name,
                Column::from_floats(usual.iter().map(|around| of(around))),
            )?;
        }
        out.push_column(
            "nearest_db",
            Column::from_strings(
                entries.iter().map(|entry| {
                    nearest_of(entry).map_or("", |(allele, _)| db[allele].name.as_str())
                }),
            ),
        )?;
        out.push_column(
            "nearest_db_dist",
            Column::Int(
                entries
                    .iter()
                    .map(|entry| nearest_of(entry).map(|(_, distance)| distance))
                    .collect(),
            ),
        )?;
        // The entries stand in the order the reads brought them.
        out.sorted_asc(&["case", "well", "sequence"])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn detection(read: usize, sequence: &str) -> Detected {
        detection_between(read, sequence, &format!("of-read{read}"))
    }

    /// A detection with the signals named: `signals` stands in every part.
    fn detection_between(read: usize, sequence: &str, signals: &str) -> Detected {
        let flanks: [String; 6] = std::array::from_fn(|part| format!("flank{part}-{signals}"));
        Detected {
            read,
            sequence: sequence.into(),
            around: Around {
                flanks: flanks.join("\t").into(),
                heptamer_logp_pre: -1.0,
                heptamer_logp_post: -2.0,
                log_path_prob: -3.0,
                log_total_prob: -2.5,
                placement_doubt: 0.1 / (read + 1) as f64,
                signal_log_odds: read as f64,
            },
        }
    }

    fn reads(donors: &[&str]) -> (tempfile::NamedTempFile, Reads) {
        use std::io::Write;
        let mut file = tempfile::Builder::new().suffix(".tsv").tempfile().unwrap();
        writeln!(file, "well\tcase\tname\tgenomic_sequence\texpected_errors").unwrap();
        for (read, donor) in donors.iter().enumerate() {
            writeln!(file, "1\t{donor}\tr{read}\tACGTACGT\t{read}.5").unwrap();
        }
        let table = Reads::open(file.path(), None).unwrap();
        (file, table)
    }

    fn db() -> Vec<Allele> {
        vec![
            Allele::new("IGHD1-1*01", "GGTACAACTGGA"),
            Allele::new("IGHD2-2*01", "AGGATATTG"),
            // The sequence of the first allele under another name.
            Allele::new("IGHD1-1*02", "GGTACAACTGGA"),
        ]
    }

    fn text(frame: &Frame, column: &str) -> Vec<String> {
        frame
            .column(column)
            .unwrap()
            .iter()
            .map(|cell| cell.julia_string())
            .collect()
    }

    #[test]
    fn detections_are_gathered_per_donor_and_sequence() {
        let (_file, table) = reads(&["D2", "D1", "D1", "D1"]);
        let mut gathered = Collapsed::default();
        gathered.add(&table, detection(0, "GGTACAACTGGA"));
        gathered.add(&table, detection(1, "GGTACATCTGGA"));
        gathered.add(&table, detection(2, "AGGATATTG"));
        gathered.add(&table, detection(3, "GGTACATCTGGA"));
        let frame = gathered.into_frame(&db()).unwrap();
        // One row per donor and sequence, by donor and sequence.
        assert_eq!(text(&frame, "case"), ["D1", "D1", "D2"]);
        assert_eq!(
            text(&frame, "sequence"),
            ["AGGATATTG", "GGTACATCTGGA", "GGTACAACTGGA"]
        );
        assert_eq!(frame.ints("count").unwrap(), [Some(1), Some(2), Some(1)]);
        // What a sequence is nearest to follows from its bases; of two
        // alleles with the same bases the first of the database is named.
        assert_eq!(
            text(&frame, "nearest_db"),
            ["IGHD2-2*01", "IGHD1-1*01", "IGHD1-1*01"]
        );
        assert_eq!(
            frame.ints("nearest_db_dist").unwrap(),
            [Some(0), Some(1), Some(0)]
        );
        assert_eq!(
            frame.floats("expected_errors_median").unwrap(),
            [Some(2.5), Some(2.5), Some(0.5)]
        );
    }

    #[test]
    fn the_signals_do_not_make_a_sequence_and_the_usual_ones_are_reported() {
        let (_file, table) = reads(&["D1"; 5]);
        // The first read has a misread base in a signal; two other
        // versions of the signals follow, each in two reads.
        let signals = ["misread", "usual", "other", "usual", "other"];
        let gathered_in = |order: [usize; 5]| {
            let mut gathered = Collapsed::default();
            for read in order {
                gathered.add(
                    &table,
                    detection_between(read, "GGTACAACTGGA", signals[read]),
                );
            }
            gathered.into_frame(&db()).unwrap()
        };
        let frame = gathered_in([0, 1, 2, 3, 4]);
        // One sequence, whatever stands around it.
        assert_eq!(frame.nrows(), 1);
        assert_eq!(frame.ints("count").unwrap(), [Some(5)]);
        // With the signals most reads show; of two versions with as many
        // reads the one whose bases come first, and of its reads the one
        // in which the place of the gene is clearest (the last here).
        assert_eq!(text(&frame, FLANK_COLUMNS[2]), ["flank2-other"]);
        assert_eq!(frame.floats("signal_log_odds").unwrap(), [Some(4.0)]);
        // The order of the reads decides nothing.
        for order in [[4, 3, 2, 1, 0], [1, 3, 0, 2, 4], [2, 4, 1, 3, 0]] {
            assert_eq!(gathered_in(order), frame, "{order:?}");
        }
    }

    #[test]
    fn the_nearest_allele_is_the_first_with_the_fewest_differences() {
        let db = db();
        assert_eq!(nearest_allele("GGTACAACTGGA", &db), Some((0, 0)));
        assert_eq!(nearest_allele("GGTACAACTGGT", &db), Some((0, 1)));
        assert_eq!(nearest_allele("AGGATATT", &db), Some((1, 1)));
        assert_eq!(nearest_allele("ACGT", &[]), None);
    }
}
