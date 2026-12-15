//! `preprocess merge-pairs` from the command line.
//!
//! What a pair must give is worked out here by [`rule`], a second
//! implementation of the rule as the guide states it (docs/merge-pairs.md,
//! "What happens to each pair"): every way of laying the two reads on
//! each other is counted base by base, the limits are tested on each, and
//! a pair is merged when exactly one way keeps them. It shares no code
//! and no method with the program: no search, no table of qualities, no
//! shortcut. The program is held against it on the synthetic pairs of
//! `tests/data/pairs` (random fragments from a fixed seed) and on pairs
//! made up here with short overlaps, low limits, unread bases, repeats
//! and fragments shorter than the reads.

mod common;

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use common::{printed, Generator};

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/pairs")
        .join(name)
}

fn run(dir: &Path, arguments: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .current_dir(dir)
        .output()
        .expect("the program starts")
}

fn done(dir: &Path, arguments: &[&str]) -> String {
    let output = run(dir, arguments);
    let said = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "immunediscover {} failed:\n{said}",
        arguments.join(" ")
    );
    said
}

/// What the program says when it refuses `arguments` with the exit code
/// `code`: 1 for wrong input, 2 for a wrong command line.
fn refused_with(code: i32, dir: &Path, arguments: &[&str]) -> String {
    let output = run(dir, arguments);
    let said = String::from_utf8_lossy(&output.stderr).into_owned();
    assert_eq!(
        output.status.code(),
        Some(code),
        "immunediscover {} should be refused:\n{said}",
        arguments.join(" ")
    );
    assert!(said.contains("error: "), "{said}");
    said
}

fn refused(dir: &Path, arguments: &[&str]) -> String {
    refused_with(1, dir, arguments)
}

fn text(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// Reads as (name, bases, qualities).
type Records = Vec<(String, String, String)>;

/// Records of a FASTQ text as (name, bases, qualities).
fn records(fastq: &str) -> Records {
    let lines: Vec<&str> = fastq.lines().collect();
    lines
        .chunks(4)
        .map(|r| (r[0][1..].to_string(), r[1].to_string(), r[3].to_string()))
        .collect()
}

/// A pair as it stands in the two files: its name, and each read with
/// its quality line as the sequencer wrote it.
#[derive(Debug, Clone)]
struct Pair {
    name: String,
    forward: String,
    forward_quality: String,
    reverse: String,
    reverse_quality: String,
}

/// The pairs of two FASTQ files, by their names up to the first space.
fn pairs_of(first: &str, second: &str) -> Vec<Pair> {
    records(first)
        .into_iter()
        .zip(records(second))
        .map(
            |((name, forward, forward_quality), (_, reverse, reverse_quality))| Pair {
                name: name.split(' ').next().unwrap().to_string(),
                forward,
                forward_quality,
                reverse,
                reverse_quality,
            },
        )
        .collect()
}

/// Write the pairs as the two files of a run.
fn write_pairs(dir: &Path, pairs: &[Pair]) {
    let file = |read: &dyn Fn(&Pair) -> (&str, &str), number: u8| -> String {
        pairs
            .iter()
            .map(|pair| {
                let (bases, quality) = read(pair);
                format!("@{} {number}:N:0:1\n{bases}\n+\n{quality}\n", pair.name)
            })
            .collect()
    };
    let forward = file(&|pair| (&pair.forward, &pair.forward_quality), 1);
    let reverse = file(&|pair| (&pair.reverse, &pair.reverse_quality), 2);
    std::fs::write(dir.join("R1.fastq"), forward).unwrap();
    std::fs::write(dir.join("R2.fastq"), reverse).unwrap();
}

/// The rule of the guide, written from its words for these tests.
mod rule {
    /// What a run is asked for, by the options of the guide.
    #[derive(Debug, Clone)]
    pub struct Asked {
        pub tail_quality: u8,
        pub min_tail: usize,
        pub min_length: usize,
        pub min_overlap: usize,
        /// `--min-identity` as whole numbers: agreeing on at least
        /// `identity.0` of every `identity.1` bases.
        pub identity: (usize, usize),
        pub max_differences: Option<usize>,
        pub discard_staggered: bool,
        pub min_merged_length: Option<usize>,
        pub max_merged_length: Option<usize>,
        pub min_quality: Option<u8>,
        pub max_quality: u8,
    }

    impl Default for Asked {
        /// The settings as they are without options.
        fn default() -> Self {
            Asked {
                tail_quality: 2,
                min_tail: 5,
                min_length: 64,
                min_overlap: 16,
                identity: (90, 100),
                max_differences: None,
                discard_staggered: false,
                min_merged_length: None,
                max_merged_length: None,
                min_quality: None,
                max_quality: 42,
            }
        }
    }

    impl Asked {
        /// The options that ask for these settings.
        pub fn options(&self) -> Vec<String> {
            let usual = Asked::default();
            let mut options = Vec::new();
            let mut give = |name: &str, value: String| {
                options.push(format!("--{name}"));
                options.push(value);
            };
            if self.tail_quality != usual.tail_quality {
                give("tail-quality", self.tail_quality.to_string());
            }
            if self.min_tail != usual.min_tail {
                give("min-tail", self.min_tail.to_string());
            }
            if self.min_length != usual.min_length {
                give("min-length", self.min_length.to_string());
            }
            if self.min_overlap != usual.min_overlap {
                give("min-overlap", self.min_overlap.to_string());
            }
            if self.identity != usual.identity {
                let (agreeing, of) = self.identity;
                give("min-identity", format!("{}", agreeing as f64 / of as f64));
            }
            if let Some(most) = self.max_differences {
                give("max-differences", most.to_string());
            }
            if let Some(bases) = self.min_merged_length {
                give("min-merged-length", bases.to_string());
            }
            if let Some(bases) = self.max_merged_length {
                give("max-merged-length", bases.to_string());
            }
            if let Some(quality) = self.min_quality {
                give("min-quality", quality.to_string());
            }
            if self.max_quality != usual.max_quality {
                give("max-quality", self.max_quality.to_string());
            }
            if self.discard_staggered {
                options.push("--discard-staggered".to_string());
            }
            options
        }
    }

    /// What becomes of a pair.
    #[derive(Debug, Clone, PartialEq, Eq)]
    pub enum Fate {
        /// The merged read, with the places at which its two reads lay
        /// on each other and the bases at which they differed there.
        Merged {
            bases: String,
            qualities: String,
            overlap: usize,
            differences: usize,
        },
        /// More than one way keeps the limits.
        MoreThanOne,
        /// Left out for another reason.
        LeftOut,
    }

    /// A, C, G and T are bases that were read; any other letter (N) is
    /// a base that was not.
    fn is_read(base: u8) -> bool {
        matches!(base, b'A' | b'C' | b'G' | b'T')
    }

    fn quality_of(character: u8) -> u8 {
        character - b'!'
    }

    /// The probability that a base of quality `q` is wrong.
    fn wrong(q: u8) -> f64 {
        10f64.powf(-f64::from(q) / 10.0)
    }

    /// A probability as a quality: the nearest whole number, from 0 to
    /// `highest`.
    fn as_character(p: f64, highest: u8) -> char {
        let q = (-10.0 * p.log10()).round().clamp(0.0, f64::from(highest));
        (b'!' + q as u8) as char
    }

    /// Both reads show the same base: it is wrong only when both made
    /// the same error (Edgar and Flyvbjerg 2015, as the guide writes it).
    fn agreeing(q1: u8, q2: u8, highest: u8) -> char {
        let (p1, p2) = (wrong(q1), wrong(q2));
        as_character(
            (p1 * p2 / 3.0) / (1.0 - p1 - p2 + 4.0 * p1 * p2 / 3.0),
            highest,
        )
    }

    /// The reads differ: the base of the better reading is kept.
    fn differing(q1: u8, q2: u8, highest: u8) -> char {
        let (p1, p2) = (wrong(q1.max(q2)), wrong(q1.min(q2)));
        as_character(
            p1 * (1.0 - p2 / 3.0) / (p1 + p2 - 4.0 * p1 * p2 / 3.0),
            highest,
        )
    }

    /// The read without its unread end: the run of bases of
    /// `tail_quality` or lower at its end, when it has at least
    /// `min_tail` bases.
    fn without_tail(quality: &str, asked: &Asked) -> usize {
        let tail = quality
            .bytes()
            .rev()
            .take_while(|character| quality_of(*character) <= asked.tail_quality)
            .count();
        if tail > 0 && tail >= asked.min_tail {
            quality.len() - tail
        } else {
            quality.len()
        }
    }

    /// The other strand of a read, read from its own start.
    fn turned(read: &str) -> String {
        read.bytes()
            .rev()
            .map(|base| match base {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                b'T' => 'A',
                other => other as char,
            })
            .collect()
    }

    /// One way of laying the reads: the first place of each read that
    /// the other covers, and how many places they share.
    #[derive(Debug, Clone, Copy)]
    struct Way {
        forward_start: usize,
        reverse_start: usize,
        places: usize,
        compared: usize,
        differences: usize,
    }

    /// Every way of laying the forward read and the turned reverse read
    /// on each other without gaps in which they share a place, counted
    /// place by place.
    fn ways(forward: &[u8], reverse: &[u8]) -> Vec<Way> {
        let mut ways = Vec::new();
        let shifts = -(reverse.len() as i64 - 1)..forward.len() as i64;
        for shift in shifts {
            let (forward_start, reverse_start) = if shift >= 0 {
                (shift as usize, 0)
            } else {
                (0, (-shift) as usize)
            };
            let places = (forward.len() - forward_start).min(reverse.len() - reverse_start);
            let (mut compared, mut differences) = (0, 0);
            for place in 0..places {
                let (a, b) = (
                    forward[forward_start + place],
                    reverse[reverse_start + place],
                );
                if is_read(a) && is_read(b) {
                    compared += 1;
                    differences += usize::from(a != b);
                }
            }
            ways.push(Way {
                forward_start,
                reverse_start,
                places,
                compared,
                differences,
            });
        }
        ways
    }

    /// Whether a way keeps the limits on the overlap.
    fn keeps(way: &Way, asked: &Asked) -> bool {
        let (agreeing, of) = asked.identity;
        way.compared >= asked.min_overlap
            && (way.compared - way.differences) * of >= agreeing * way.compared
            && asked
                .max_differences
                .is_none_or(|most| way.differences <= most)
    }

    /// What the guide says becomes of a pair.
    pub fn merge(pair: &super::Pair, asked: &Asked) -> Fate {
        let forward_length = without_tail(&pair.forward_quality, asked);
        let reverse_length = without_tail(&pair.reverse_quality, asked);
        if forward_length < asked.min_length || reverse_length < asked.min_length {
            return Fate::LeftOut;
        }
        let forward = &pair.forward.as_bytes()[..forward_length];
        let forward_quality = &pair.forward_quality.as_bytes()[..forward_length];
        let reverse = turned(&pair.reverse[..reverse_length]);
        let reverse = reverse.as_bytes();
        let reverse_quality: Vec<u8> = pair.reverse_quality.as_bytes()[..reverse_length]
            .iter()
            .rev()
            .copied()
            .collect();

        let kept: Vec<Way> = ways(forward, reverse)
            .into_iter()
            .filter(|way| keeps(way, asked))
            .collect();
        let way = match kept.as_slice() {
            [one] => *one,
            [] => return Fate::LeftOut,
            _ => return Fate::MoreThanOne,
        };
        let staggered = way.reverse_start > 0 || way.forward_start + way.places < forward.len();
        if asked.discard_staggered && staggered {
            return Fate::LeftOut;
        }

        // The forward read up to the overlap, the overlap, the rest of
        // the reverse read.
        let mut bases = String::new();
        let mut qualities = String::new();
        for place in 0..way.forward_start {
            bases.push(forward[place] as char);
            qualities.push(forward_quality[place] as char);
        }
        for place in 0..way.places {
            let (a, qa) = (
                forward[way.forward_start + place],
                forward_quality[way.forward_start + place],
            );
            let (b, qb) = (
                reverse[way.reverse_start + place],
                reverse_quality[way.reverse_start + place],
            );
            let (q1, q2) = (quality_of(qa), quality_of(qb));
            let (base, quality) = match (is_read(a), is_read(b)) {
                (true, true) if a == b => (a, agreeing(q1, q2, asked.max_quality)),
                (true, true) => (
                    if q1 >= q2 { a } else { b },
                    differing(q1, q2, asked.max_quality),
                ),
                // An unread base says nothing: the other read decides.
                (true, false) => (a, qa as char),
                (false, true) => (b, qb as char),
                (false, false) => (a, qa.min(qb) as char),
            };
            bases.push(base as char);
            qualities.push(quality);
        }
        for place in way.reverse_start + way.places..reverse.len() {
            bases.push(reverse[place] as char);
            qualities.push(reverse_quality[place] as char);
        }

        let lowest = qualities.bytes().map(quality_of).min().unwrap_or(0);
        if asked
            .min_merged_length
            .is_some_and(|least| bases.len() < least)
            || asked
                .max_merged_length
                .is_some_and(|most| bases.len() > most)
            || asked.min_quality.is_some_and(|least| lowest < least)
        {
            return Fate::LeftOut;
        }
        Fate::Merged {
            bases,
            qualities,
            overlap: way.places,
            differences: way.differences,
        }
    }

    /// The expected number of errors of a read: the sum of the error
    /// probabilities of its bases.
    pub fn expected_errors(qualities: &str) -> f64 {
        qualities.bytes().map(|q| wrong(quality_of(q))).sum()
    }
}

/// What the program merged from `pairs` with `asked`, as (name, bases,
/// qualities), and what the rule says it must merge, with the number of
/// pairs that fit in more than one way.
fn merged_by_both(dir: &Path, pairs: &[Pair], asked: &rule::Asked) -> (Records, Records, usize) {
    let options = asked.options();
    let mut arguments = vec![
        "preprocess",
        "merge-pairs",
        "R1.fastq",
        "R2.fastq",
        "m.fastq",
        "--plain-names",
    ];
    arguments.extend(options.iter().map(String::as_str));
    done(dir, &arguments);
    let program = records(&text(&dir.join("m.fastq")));
    let mut expected = Vec::new();
    let mut more_than_one = 0;
    for pair in pairs {
        match rule::merge(pair, asked) {
            rule::Fate::Merged {
                bases, qualities, ..
            } => expected.push((pair.name.clone(), bases, qualities)),
            rule::Fate::MoreThanOne => more_than_one += 1,
            rule::Fate::LeftOut => {}
        }
    }
    // The program counts the pairs that fit in more than one way.
    let counted = text(&dir.join("m.fastq.pairs.tsv"))
        .lines()
        .find_map(|row| row.strip_prefix("more than one overlap\t"))
        .map_or(0, |rest| rest.split('\t').next().unwrap().parse().unwrap());
    assert_eq!(counted, more_than_one, "more than one overlap, {options:?}");
    (program, expected, more_than_one)
}

/// The program merges what the rule merges, base by base and quality by
/// quality.
fn same_as_the_rule(dir: &Path, pairs: &[Pair], asked: &rule::Asked) -> usize {
    let (program, expected, _) = merged_by_both(dir, pairs, asked);
    let options = asked.options();
    for (got, wanted) in program.iter().zip(&expected) {
        assert_eq!(got, wanted, "{options:?}");
    }
    assert_eq!(program.len(), expected.len(), "merged reads, {options:?}");
    program.len()
}

/// The synthetic pairs, and the settings of the run that is looked at
/// in detail: one differing base allowed, so that some pairs overlap
/// and are left out for their differences.
fn stored_pairs() -> Vec<Pair> {
    pairs_of(&text(&data("R1.fastq")), &text(&data("R2.fastq")))
}

/// The count of an outcome in a table of the outcomes; 0 when it did
/// not occur.
fn outcome_count(pairs_table: &str, outcome: &str) -> usize {
    pairs_table
        .lines()
        .find_map(|row| row.strip_prefix(&format!("{outcome}\t")))
        .map_or(0, |rest| rest.split('\t').next().unwrap().parse().unwrap())
}

#[test]
fn merged_reads_are_those_of_the_rule_base_by_base() {
    let dir = tempfile::tempdir().unwrap();
    let pairs = stored_pairs();
    assert_eq!(pairs.len(), 150);
    write_pairs(dir.path(), &pairs);
    // As they are without options, and with one differing base allowed.
    let usual = same_as_the_rule(dir.path(), &pairs, &rule::Asked::default());
    let one = rule::Asked {
        max_differences: Some(1),
        ..rule::Asked::default()
    };
    let (program, expected, more_than_one) = merged_by_both(dir.path(), &pairs, &one);
    assert_eq!(program, expected);
    assert_eq!(more_than_one, 0);
    assert!(
        program.len() < usual && program.len() > 50,
        "{}",
        program.len()
    );

    let plain = "--plain-names";
    let (limit, most) = ("--max-differences", "1");
    let (r1, r2) = ("R1.fastq", "R2.fastq");
    let said = done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            r1,
            r2,
            "merged.fastq",
            plain,
            limit,
            most,
        ],
    );
    let merged = records(&text(&dir.path().join("merged.fastq")));
    assert_eq!(merged, expected);

    // What became of the pairs, as a table beside the merged reads; the
    // pairs that overlap are those merged and those left out for their
    // differences.
    let pairs_table = text(&dir.path().join("merged.fastq.pairs.tsv"));
    assert!(
        pairs_table.starts_with("outcome\tpairs\tshare\n"),
        "{pairs_table}"
    );
    let outcomes: Vec<(String, usize, String)> = pairs_table
        .lines()
        .skip(1)
        .map(|row| {
            let cells: Vec<&str> = row.split('\t').collect();
            (
                cells[0].to_string(),
                cells[1].parse().unwrap(),
                cells[2].to_string(),
            )
        })
        .collect();
    assert_eq!(outcomes.iter().map(|(_, n, _)| n).sum::<usize>(), 150);
    assert_eq!(outcome_count(&pairs_table, "merged"), merged.len());
    let differing_pairs = outcome_count(&pairs_table, "reads differ too much");
    assert!(differing_pairs > 0);
    let overlapping = merged.len() + differing_pairs;
    for (outcome, count, share) in &outcomes {
        let exact = *count as f64 / 150.0;
        assert!(
            (share.parse::<f64>().unwrap() - exact).abs() < 0.00005,
            "{outcome}"
        );
        // The same stands in the chart.
        let line = format!("{count}  {:.1} %", 100.0 * exact);
        assert!(
            said.lines()
                .any(|l| l.trim_start().starts_with(outcome.as_str()) && l.ends_with(&line)),
            "missing {outcome} {line} in:\n{said}"
        );
    }
    for line in [
        "What became of the read pairs (150 pairs)",
        "Length of the merged reads (bases)",
    ] {
        assert!(said.contains(line), "missing \"{line}\" in:\n{said}");
    }
    assert!(
        said.contains(&format!(
            "{} merged reads written to merged.fastq",
            merged.len()
        )),
        "{said}"
    );
    // The same stands in the log of the folder.
    let log = text(&dir.path().join("immunediscover.log"));
    assert!(
        log.contains("What became of the read pairs (150 pairs)"),
        "{log}"
    );

    // The pairs that overlap, by the length of the merged read: every
    // merged pair and every pair left out for its differences is there.
    let lengths = text(&dir.path().join("merged.fastq.lengths.tsv"));
    let mut rows = lengths.lines();
    assert_eq!(
        rows.next().unwrap(),
        "merged_length\tmerged\tnot_merged_for_differences\toverlap_mean\tdifferences_mean\twithout_differences\texpected_errors_mean\texpected_errors_at_most_1"
    );
    let rows: Vec<Vec<&str>> = rows.map(|row| row.split('\t').collect()).collect();
    let sum = |column: usize| -> usize {
        rows.iter()
            .map(|row| row[column].parse::<usize>().unwrap())
            .sum()
    };
    assert_eq!((sum(1), sum(2)), (merged.len(), differing_pairs));
    for row in &rows {
        let length: usize = row[0].parse().unwrap();
        let of_length = merged
            .iter()
            .filter(|(_, sequence, _)| sequence.len() == length)
            .count();
        assert_eq!(row[1].parse::<usize>().unwrap(), of_length);
        // No merged read has more bases agreeing than it has pairs, and a
        // length without a merged pair has no means.
        assert!(row[5].parse::<usize>().unwrap() <= of_length);
        assert_eq!(row[3].is_empty(), of_length == 0);
        assert_eq!(row[6].is_empty(), of_length == 0);
    }
    // The two reads by cycle, over the pairs that overlap (those left
    // out for their differences among them).
    let reads = text(&dir.path().join("merged.fastq.two-reads.tsv"));
    let mut cycles = reads.lines();
    let names: Vec<&str> = cycles.next().unwrap().split('\t').collect();
    assert_eq!(
        names,
        immunediscover::commands::preprocess::merge_pairs::reads_columns()
    );
    let cycles: Vec<Vec<&str>> = cycles.map(|row| row.split('\t').collect()).collect();
    let column = |name: &str| names.iter().position(|other| *other == name).unwrap();
    let count = |row: &Vec<&str>, name: &str| row[column(name)].parse::<usize>().unwrap();
    // Every pair that overlaps has the first base of both reads.
    assert_eq!(count(&cycles[0], "forward_reads"), overlapping);
    assert_eq!(count(&cycles[0], "reverse_reads"), overlapping);
    for (at, cycle) in cycles.iter().enumerate() {
        assert_eq!(count(cycle, "read_position"), at + 1);
        for read in ["forward", "reverse"] {
            let of = |what: &str| cycle[column(&format!("{read}_{what}"))];
            let number = |what: &str| of(what).parse::<usize>().unwrap();
            let (bases, twice, differing) =
                (number("reads"), number("read_twice"), number("differing"));
            // A base read twice is a base of the read; reads differ only
            // there, and a difference is kept or lost once at most.
            assert!(bases <= overlapping && twice <= bases && differing <= twice);
            assert!(number("differing_kept") + number("differing_lost") <= differing);
            // The qualities stand where the read has a base, in order.
            assert_eq!(of("quality_mean").is_empty(), bases == 0);
            assert_eq!(of("quality_median").is_empty(), bases == 0);
            if bases > 0 {
                let ordered: Vec<usize> = ["p10", "p25", "median", "p75", "p90"]
                    .iter()
                    .map(|what| number(&format!("quality_{what}")))
                    .collect();
                assert!(
                    ordered.windows(2).all(|pair| pair[0] <= pair[1]),
                    "{ordered:?}"
                );
            }
            assert_eq!(of("differing_quality_mean").is_empty(), differing == 0);
        }
    }
    // Every base read twice and every difference is one of the forward
    // read and one of the reverse read; what one keeps the other loses.
    let sum = |name: &str| -> usize { cycles.iter().map(|cycle| count(cycle, name)).sum() };
    assert_eq!(sum("forward_read_twice"), sum("reverse_read_twice"));
    assert_eq!(sum("forward_differing"), sum("reverse_differing"));
    assert_eq!(sum("forward_differing_kept"), sum("reverse_differing_lost"));
    assert_eq!(sum("forward_differing_lost"), sum("reverse_differing_kept"));

    // The pairs by the length of their overlap: the same pairs.
    let overlaps = text(&dir.path().join("merged.fastq.overlaps.tsv"));
    let mut by_overlap = overlaps.lines();
    assert_eq!(
        by_overlap.next().unwrap(),
        "overlap\tmerged\tnot_merged_for_differences"
    );
    let (mut merged_pairs, mut left_out) = (0, 0);
    for row in by_overlap {
        let cells: Vec<usize> = row.split('\t').map(|cell| cell.parse().unwrap()).collect();
        assert!(cells[0] >= 16 && cells[1] + cells[2] > 0);
        merged_pairs += cells[1];
        left_out += cells[2];
    }
    assert_eq!((merged_pairs, left_out), (merged.len(), differing_pairs));

    // The same pairs by the number of bases on which their reads
    // differ: no merged pair at more than one, every pair left out at
    // more. The differences are those of the bases both reads have
    // read, and add up to what the table of the two reads counts.
    let differences = text(&dir.path().join("merged.fastq.differences.tsv"));
    let mut by_differences = differences.lines();
    assert_eq!(
        by_differences.next().unwrap(),
        "differences\tmerged\tnot_merged_for_differences"
    );
    let by_differences: Vec<Vec<usize>> = by_differences
        .map(|row| row.split('\t').map(|cell| cell.parse().unwrap()).collect())
        .collect();
    assert_eq!(
        by_differences.iter().map(|row| row[1]).sum::<usize>(),
        merged.len()
    );
    assert_eq!(
        by_differences.iter().map(|row| row[2]).sum::<usize>(),
        differing_pairs
    );
    assert!(by_differences
        .iter()
        .all(|row| (row[1] == 0 || row[0] <= 1) && (row[2] == 0 || row[0] > 1)));
    let all_differences: usize = by_differences
        .iter()
        .map(|row| row[0] * (row[1] + row[2]))
        .sum();
    assert_eq!(sum("forward_differing"), all_differences);

    // A few of these pairs are written with both reads: ten at most
    // for every number of differing bases, and all when there are fewer.
    let sampled = text(&dir.path().join("merged.fastq.sampled-pairs.tsv"));
    assert!(!sampled.contains('"'));
    let mut sampled_rows = sampled.lines();
    let names: Vec<&str> = sampled_rows.next().unwrap().split('\t').collect();
    assert_eq!(
        names,
        immunediscover::commands::preprocess::merge_pairs::SAMPLED_COLUMNS
    );
    let sampled_rows: Vec<Vec<&str>> = sampled_rows.map(|row| row.split('\t').collect()).collect();
    let cell = |row: &Vec<&str>, name: &str| -> String {
        row[names.iter().position(|other| *other == name).unwrap()].to_string()
    };
    let number = |row: &Vec<&str>, name: &str| cell(row, name).parse::<usize>().unwrap();
    for counted in &by_differences {
        let kept = sampled_rows
            .iter()
            .filter(|row| number(row, "differences") == counted[0])
            .count();
        assert_eq!(kept, (counted[1] + counted[2]).min(10), "{counted:?}");
    }
    for row in &sampled_rows {
        let (overlap, first, second) = (
            number(row, "overlap"),
            number(row, "forward_overlap_start") - 1,
            number(row, "reverse_overlap_start") - 1,
        );
        let (forward, reverse, joined) = (
            cell(row, "forward_bases"),
            cell(row, "reverse_bases"),
            cell(row, "merged_bases"),
        );
        // A quality for every base.
        for read in ["forward", "reverse", "merged"] {
            let qualities = cell(row, &format!("{read}_qualities"));
            assert_eq!(
                qualities.split(' ').count(),
                cell(row, &format!("{read}_bases")).len()
            );
            assert!(qualities
                .split(' ')
                .all(|quality| quality.parse::<u8>().unwrap() <= 42));
        }
        // The reads lie on each other as the row says: they differ at
        // as many bases of the overlap that both have read as it gives,
        // and the merged read is the forward read, the overlap and the
        // rest of the reverse.
        let read = |base: &u8| b"ACGT".contains(base);
        let differing = forward[first..first + overlap]
            .bytes()
            .zip(reverse[second..second + overlap].bytes())
            .filter(|(a, b)| read(a) && read(b) && a != b)
            .count();
        assert_eq!(differing, number(row, "differences"));
        assert_eq!(
            joined.len(),
            first + overlap + reverse.len() - second - overlap
        );
        assert!(joined.starts_with(&forward[..first]));
        assert!(joined.ends_with(&reverse[second + overlap..]));
        // A merged pair is in the output with these bases.
        let written = merged
            .iter()
            .find(|(name, _, _)| *name == cell(row, "read"));
        // A pair that was left out says which limit it misses.
        let because = cell(row, "left_out_because");
        match cell(row, "outcome").as_str() {
            "merged" => {
                assert_eq!(written.unwrap().1, joined);
                assert_eq!(because, "");
            }
            "reads differ too much" => {
                assert!(written.is_none());
                assert!(because.contains("and at most 1 is allowed."), "{because}");
            }
            other => panic!("unexpected outcome {other}"),
        }
    }

    // The qualities of the merged reads, base by base: one row per place
    // up to the end of the longest read.
    let qualities = text(&dir.path().join("merged.fastq.qualities.tsv"));
    let mut places = qualities.lines();
    assert_eq!(
        places.next().unwrap(),
        "position\treads\tread_twice\tquality_mean\tquality_p10\tquality_p25\tquality_median\tquality_p75\tquality_p90\terror_probability"
    );
    let places: Vec<Vec<f64>> = places
        .map(|row| row.split('\t').map(|cell| cell.parse().unwrap()).collect())
        .collect();
    let longest = merged.iter().map(|(_, s, _)| s.len()).max().unwrap();
    assert_eq!(places.len(), longest);
    for (at, place) in places.iter().enumerate() {
        assert_eq!(place[0] as usize, at + 1);
        // The reads long enough to have this base, counted from the file.
        let reads = merged.iter().filter(|(_, s, _)| s.len() > at).count();
        assert_eq!(place[1] as usize, reads);
        assert!(place[2] <= place[1]);
        // The qualities of that base in the file give the same median.
        let mut found: Vec<u8> = merged
            .iter()
            .filter(|(_, s, _)| s.len() > at)
            .map(|(_, _, quality)| quality.as_bytes()[at] - 33)
            .collect();
        found.sort_unstable();
        assert_eq!(place[6] as u8, found[(found.len() - 1) / 2]);
        assert!(
            place[4] <= place[5]
                && place[5] <= place[6]
                && place[6] <= place[7]
                && place[7] <= place[8]
        );
        assert!(place[9] > 0.0 && place[9] < 1.0);
    }
    // Every base of an overlap was read twice: in all, as many as the
    // overlaps of the merged pairs hold. The mean overlap of a length is
    // written to one decimal place, which is off by 0.05 at most for
    // every pair of that length.
    let twice: f64 = places.iter().map(|place| place[2]).sum();
    let overlaps: f64 = rows
        .iter()
        .filter(|row| !row[3].is_empty())
        .map(|row| row[1].parse::<f64>().unwrap() * row[3].parse::<f64>().unwrap())
        .sum();
    assert!(
        (twice - overlaps).abs() <= 0.05 * merged.len() as f64 + 1e-6,
        "{twice} {overlaps}"
    );

    // The chart says the same beside the lengths.
    assert!(
        said.contains("expected errors, ") && said.contains(" % merged"),
        "{said}"
    );

    // Without qualities: the same reads as FASTA.
    done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            r1,
            r2,
            "merged.fasta",
            plain,
            limit,
            most,
        ],
    );
    let fasta = text(&dir.path().join("merged.fasta"));
    let as_fasta: String = expected
        .iter()
        .map(|(name, bases, _)| format!(">{name}\n{bases}\n"))
        .collect();
    assert_eq!(fasta, as_fasta);

    // Compressed when the name ends in .gz.
    done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            r1,
            r2,
            "merged.fq.gz",
            plain,
            limit,
            most,
        ],
    );
    let mut unpacked = String::new();
    flate2::read::MultiGzDecoder::new(
        std::fs::File::open(dir.path().join("merged.fq.gz")).unwrap(),
    )
    .read_to_string(&mut unpacked)
    .unwrap();
    assert_eq!(records(&unpacked), expected);

    // Unless asked otherwise, the name of every merged read ends in what
    // merging found. First its expected errors: the sum of the error
    // probabilities of its bases, to four decimal places. Then the
    // places at which its two reads lay on each other and the bases at
    // which they differed there.
    done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            r1,
            r2,
            "named.fasta",
            limit,
            most,
        ],
    );
    let named = text(&dir.path().join("named.fasta"));
    let names: Vec<&str> = named.lines().filter(|l| l.starts_with('>')).collect();
    assert_eq!(names.len(), expected.len());
    let mut sums = Vec::new();
    for (name, (plain, _, quality)) in names.iter().zip(&expected) {
        let sum = rule::expected_errors(quality);
        sums.push(sum);
        let fields: Vec<&str> = name
            .strip_prefix(&format!(">{plain};"))
            .and_then(|rest| rest.strip_suffix(';'))
            .unwrap_or_else(|| panic!("unexpected name {name}"))
            .split(';')
            .collect();
        assert_eq!(fields.len(), 3, "{name}");
        let written: f64 = fields[0].strip_prefix("ee=").unwrap().parse().unwrap();
        assert!(
            (written - sum).abs() <= 0.00005 + 1e-9,
            "{name}: {written} for {sum}"
        );
        let pair = pairs.iter().find(|pair| pair.name == *plain).unwrap();
        let rule::Fate::Merged {
            overlap,
            differences,
            ..
        } = rule::merge(pair, &one)
        else {
            panic!("{plain} is merged by the rule");
        };
        assert_eq!(
            fields[1..],
            [
                format!("overlap={overlap}"),
                format!("differences={differences}")
            ],
            "{name}"
        );
    }
    let mean = sums.iter().sum::<f64>() / sums.len() as f64;
    assert!(
        said.contains(&format!(
            "Expected errors per merged read: {mean:.2} on average"
        )),
        "{mean} {said}"
    );

    // Only the first pairs.
    let said = done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            r1,
            r2,
            "first.fastq",
            "--max-reads",
            "20",
            plain,
            limit,
            most,
        ],
    );
    assert!(said.contains("(20 pairs)"), "{said}");
    let first = records(&text(&dir.path().join("first.fastq")));
    let of_first: Vec<_> = expected
        .iter()
        .filter(|(name, _, _)| pairs[..20].iter().any(|pair| pair.name == *name))
        .cloned()
        .collect();
    assert_eq!(first, of_first);
}

#[test]
fn settings_change_which_pairs_are_merged() {
    let dir = tempfile::tempdir().unwrap();
    let pairs = stored_pairs();
    write_pairs(dir.path(), &pairs);
    let (r1, r2) = ("R1.fastq", "R2.fastq");
    let with = |change: &dyn Fn(&mut rule::Asked)| {
        let mut asked = rule::Asked::default();
        change(&mut asked);
        same_as_the_rule(dir.path(), &pairs, &asked)
    };
    let merged_with = |options: &[&str]| -> usize {
        let mut arguments = vec!["preprocess", "merge-pairs", r1, r2, "m.fastq"];
        arguments.extend(options);
        done(dir.path(), &arguments);
        records(&text(&dir.path().join("m.fastq"))).len()
    };
    // Without a word about the differences, the reads must agree on
    // nine tenths of the overlap, at however many bases they differ.
    let usual = with(&|_| {});
    assert_eq!(merged_with(&["--min-identity", "0.9"]), usual);
    // A number of differing bases is a second limit.
    let strict = with(&|asked| asked.max_differences = Some(1));
    assert!(strict < usual);
    assert!(with(&|asked| asked.max_differences = Some(0)) < strict);
    // Both must hold: a number that allows everything changes nothing,
    // and a stricter share leaves out more.
    assert_eq!(with(&|asked| asked.max_differences = Some(40)), usual);
    assert!(with(&|asked| asked.identity = (99, 100)) < usual);
    // With a number of differences, a low share is a limit that
    // unrelated reads do not keep, and the number decides.
    assert_eq!(
        with(&|asked| {
            asked.max_differences = Some(1);
            asked.identity = (50, 100);
        }),
        strict
    );
    // The other limits, each as the rule has it.
    assert!(with(&|asked| asked.discard_staggered = true) < usual);
    assert!(with(&|asked| asked.min_overlap = 100) < usual);
    assert!(with(&|asked| asked.min_overlap = 10) > usual);
    assert!(with(&|asked| asked.min_merged_length = Some(200)) < usual);
    assert!(with(&|asked| asked.max_merged_length = Some(200)) < usual);
    assert!(with(&|asked| asked.min_quality = Some(20)) < usual);
    assert!(with(&|asked| asked.min_tail = 2) <= usual);
    assert_eq!(with(&|asked| asked.min_length = 151), 0);
    with(&|asked| asked.max_quality = 41);

    // What the share alone would merge is written beside the merged
    // reads, and it is what the share alone then merges.
    done(
        dir.path(),
        &["preprocess", "merge-pairs", r1, r2, "m.fastq"],
    );
    let identities = text(&dir.path().join("m.fastq.identities.tsv"));
    let mut rows = identities.lines();
    assert_eq!(
        rows.next().unwrap(),
        "min_identity\tpairs\tmerged\twould_merge\tshare"
    );
    let rows: Vec<Vec<&str>> = rows.map(|row| row.split('\t').collect()).collect();
    // Every whole per cent from 100 down to the lowest share that can
    // be asked for with an overlap of 16 bases: the one below it is
    // refused.
    let last = rows.last().unwrap()[0];
    let lowest: usize = (last.parse::<f64>().unwrap() * 100.0).round() as usize;
    assert_eq!(rows.len(), 101 - lowest);
    assert!((60..90).contains(&lowest), "{lowest}");
    assert_eq!((rows[0][0], rows[10][0]), ("1.0", "0.9"));
    done(
        dir.path(),
        &["preprocess", "merge-pairs", r1, r2, "m.fastq", "-i", last],
    );
    let below = format!("{}", (lowest - 1) as f64 / 100.0);
    let said = refused_with(
        2,
        dir.path(),
        &["preprocess", "merge-pairs", r1, r2, "m.fastq", "-i", &below],
    );
    assert!(
        said.contains(&format!("give --min-identity {last} or more")),
        "{said}"
    );
    for row in rows.iter().step_by(5).chain(rows.last()) {
        let pairs_agreeing: usize = row[1].parse().unwrap();
        let percent = (row[0].parse::<f64>().unwrap() * 100.0).round() as usize;
        assert_eq!(
            with(&|asked| asked.identity = (percent, 100)),
            pairs_agreeing,
            "--min-identity {}",
            row[0]
        );
        // No limit on the merged read: every such pair would merge.
        assert_eq!(row[3], row[1]);
        // And every pair that agrees on nine tenths was merged.
        let merged: usize = row[2].parse().unwrap();
        assert_eq!(merged, pairs_agreeing.min(usual));
        let share: f64 = row[4].parse().unwrap();
        assert!((share - pairs_agreeing as f64 / 150.0).abs() < 0.0001);
    }
    // Every pair of these that overlaps agrees on the lowest share.
    assert_eq!(rows.last().unwrap()[1], usual.to_string());
    // With a limit on the merged read, a share of the overlap merges
    // the pairs that agree on it and keep that limit too: the table
    // says so, and it is what the two options then merge.
    done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            r1,
            r2,
            "m.fastq",
            "--min-quality",
            "20",
            "--max-differences",
            "0",
        ],
    );
    let with_limit = text(&dir.path().join("m.fastq.identities.tsv"));
    let with_limit: Vec<Vec<&str>> = with_limit
        .lines()
        .skip(1)
        .map(|row| row.split('\t').collect())
        .collect();
    assert_eq!(with_limit.len(), rows.len());
    assert!(with_limit
        .iter()
        .zip(&rows)
        .all(|(limited, usual)| limited[1] == usual[1]));
    let last_limited = with_limit.last().unwrap();
    assert!(last_limited[3].parse::<usize>().unwrap() < last_limited[1].parse::<usize>().unwrap());
    for row in with_limit.iter().step_by(10) {
        assert_eq!(
            merged_with(&["--min-quality", "20", "--min-identity", row[0]]),
            row[3].parse::<usize>().unwrap(),
            "--min-quality 20 --min-identity {}",
            row[0]
        );
    }
    // What a lowest quality of the merged read would keep is written
    // beside the merged reads too, for every quality from 0 to 42, and
    // it is what that limit then merges.
    done(
        dir.path(),
        &["preprocess", "merge-pairs", r1, r2, "m.fastq"],
    );
    let lowest_qualities = text(&dir.path().join("m.fastq.lowest-qualities.tsv"));
    // The settings of the run stand beside its tables, by the names of
    // the options; a limit that was not set is empty.
    let settings = text(&dir.path().join("m.fastq.settings.tsv"));
    assert!(settings.starts_with("setting\tvalue\n"), "{settings}");
    for line in [
        "min-identity\t0.9",
        "max-differences\t",
        "min-overlap\t16",
        "min-length\t64",
        "min-quality\t",
    ] {
        assert!(
            settings.lines().any(|row| row == line),
            "{line}: {settings}"
        );
    }
    let mut rows = lowest_qualities.lines();
    assert_eq!(rows.next().unwrap(), "min_quality\tpairs\tshare");
    let rows: Vec<Vec<&str>> = rows.map(|row| row.split('\t').collect()).collect();
    assert_eq!(rows.len(), 43);
    assert_eq!(rows[0][1], usual.to_string());
    let kept: Vec<usize> = rows.iter().map(|row| row[1].parse().unwrap()).collect();
    assert!(kept.windows(2).all(|pair| pair[0] >= pair[1]), "{kept:?}");
    assert!(kept[42] < kept[0]);
    for row in rows.iter().step_by(6) {
        let quality: u8 = row[0].parse().unwrap();
        assert_eq!(
            with(&|asked| asked.min_quality = Some(quality)),
            row[1].parse::<usize>().unwrap(),
            "--min-quality {}",
            row[0]
        );
    }
    // The table is the same when the run itself had such a limit: the
    // pairs it left out for a base of low quality are counted.
    done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            r1,
            r2,
            "m.fastq",
            "--min-quality",
            "25",
        ],
    );
    assert_eq!(
        text(&dir.path().join("m.fastq.lowest-qualities.tsv")),
        lowest_qualities
    );
    assert!(text(&dir.path().join("m.fastq.settings.tsv"))
        .lines()
        .any(|row| row == "min-quality\t25"));

    // When many pairs overlap but differ too much, the run says what
    // would merge them; with the usual settings none do, and nothing
    // is said.
    let said_with = |options: &[&str]| -> String {
        let mut arguments = vec!["preprocess", "merge-pairs", r1, r2, "m.fastq"];
        arguments.extend(options);
        done(dir.path(), &arguments)
    };
    let hint = "With the share of the overlap that agrees as the only limit, these shares of all pairs would be merged: ";
    assert!(!said_with(&[]).contains(hint));
    // A number of differing bases stands in the way: without it the
    // share that is set would merge them.
    let share_of_usual = format!("{:.0} %", 100.0 * usual as f64 / 150.0);
    let offered = format!(
        "{hint}--min-identity 0.9 {share_of_usual}, --min-identity 0.8 {share_of_usual}, --min-identity 0.7 {share_of_usual}."
    );
    let strict = said_with(&["--max-differences", "0"]);
    assert!(
        strict.contains("overlap but were not merged: their reads differ at more than 0 bases or on more than 10 % of the overlap.")
            && strict.contains(&format!("{offered} Leave out --max-differences to let --min-identity decide alone, or lower --min-identity")),
        "{strict}"
    );
    // The share alone stands in the way: lower shares are offered.
    let by_share = said_with(&["--min-identity", "0.99"]);
    assert!(
        by_share.contains(&format!("{offered} Lower --min-identity to merge them")),
        "{by_share}"
    );

    // No merged quality is above the highest asked for.
    done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            r1,
            r2,
            "capped.fastq",
            "--max-quality",
            "41",
        ],
    );
    let highest = |file: &str| {
        records(&text(&dir.path().join(file)))
            .iter()
            .flat_map(|(_, _, q)| q.bytes().collect::<Vec<u8>>())
            .max()
            .unwrap()
            - 33
    };
    assert_eq!(highest("capped.fastq"), 41);
    assert_eq!(merged_with(&[]), usual);
    assert_eq!(highest("m.fastq"), 42);
}

/// Numbers that follow from a seed alone.
struct Numbers(u64);

impl Numbers {
    fn below(&mut self, bound: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 33) % bound as u64) as usize
    }

    fn one_in(&mut self, bound: usize) -> bool {
        self.below(bound) == 0
    }

    fn bases(&mut self, length: usize) -> String {
        (0..length)
            .map(|_| b"ACGT"[self.below(4)] as char)
            .collect()
    }
}

/// A read of `template` as a sequencer writes it: qualities that fall
/// towards its end, wrong bases as often as they say, now and then a
/// base that was not read (N, quality 2), and sometimes an unread end
/// of quality 2.
fn sequenced(numbers: &mut Numbers, template: &str, unread: bool) -> (String, String) {
    let tail = [0, 0, 0, 3, 5, 9][numbers.below(6)].min(template.len());
    let length = template.len();
    let mut bases = String::new();
    let mut qualities = String::new();
    for (place, base) in template.bytes().enumerate() {
        let falling = 38 - (30 * place * place) / (length * length).max(1);
        let mut quality = (falling as i64 + numbers.below(9) as i64 - 4).clamp(3, 41) as u8;
        let mut base = base;
        if place >= length - tail {
            quality = 2;
            if numbers.one_in(2) {
                base = b'N';
            }
        } else if unread && numbers.one_in(25) {
            (base, quality) = (b'N', 2);
        } else if numbers.below(1000)
            < 3 + (1000.0 * 10f64.powf(-f64::from(quality) / 10.0)) as usize
        {
            base = b"ACGT"
                [(b"ACGT".iter().position(|b| *b == base).unwrap_or(0) + 1 + numbers.below(3)) % 4];
        }
        bases.push(base as char);
        qualities.push((b'!' + quality) as char);
    }
    (bases, qualities)
}

/// Pairs of every kind the rule has to decide: overlaps of every length
/// from none to the whole read (the short ones often), fragments
/// shorter than the reads, fragments that repeat a short unit where the
/// reads end, unread bases, reads of different lengths.
fn made_up_pairs(seed: u64, count: usize) -> Vec<Pair> {
    let mut numbers = Numbers(seed);
    (0..count)
        .map(|number| {
            let forward_length = 40 + numbers.below(60);
            let reverse_length = 40 + numbers.below(60);
            let together = forward_length + reverse_length;
            let kind = numbers.below(6);
            let fragment_length = match kind {
                // Short overlaps, around every limit that is tried.
                0 | 1 => together.saturating_sub(numbers.below(40)).max(1),
                // Fragments shorter than a read.
                2 => 10 + numbers.below(forward_length.min(reverse_length)),
                // An overlap of 5 to 34 bases, inside a repeat.
                3 => together - 5 - numbers.below(30),
                _ => together.saturating_sub(numbers.below(together)).max(1),
            };
            let mut fragment = numbers.bases(fragment_length);
            if kind == 3 {
                // A unit repeated over the whole overlap and a little
                // beyond, so that both reads end inside the repeats.
                let unit_length = 1 + numbers.below(4);
                let unit = numbers.bases(unit_length);
                let start = (fragment_length - reverse_length).saturating_sub(numbers.below(6));
                let length = together - fragment_length + 1 + numbers.below(12);
                let end = (start + length).min(fragment_length);
                let repeated: String = unit.repeat(end - start).chars().take(end - start).collect();
                fragment.replace_range(start..end, &repeated);
            }
            let other_end = |numbers: &mut Numbers, read: String, length: usize| {
                let more = numbers.bases(length);
                (read + &more).chars().take(length).collect::<String>()
            };
            let forward = other_end(&mut numbers, fragment.clone(), forward_length);
            let reverse = other_end(&mut numbers, turned(&fragment), reverse_length);
            let unread = numbers.one_in(3);
            let (forward, forward_quality) = sequenced(&mut numbers, &forward, unread);
            let (reverse, reverse_quality) = sequenced(&mut numbers, &reverse, unread);
            Pair {
                name: format!("p{number}:{kind}:{fragment_length}"),
                forward,
                forward_quality,
                reverse,
                reverse_quality,
            }
        })
        .collect()
}

/// Every way of laying the reads is looked at, whatever the limits
/// that are accepted: on short overlaps, at low shares, with unread
/// bases, repeats, fragments shorter than the reads and reads shorter
/// than an overlap of the usual length, the program merges exactly the
/// pairs the rule merges, into the same reads, and counts the pairs
/// that fit in more than one way.
#[test]
fn every_way_of_laying_the_reads_is_looked_at_under_every_limit_that_is_accepted() {
    let dir = tempfile::tempdir().unwrap();
    let pairs = made_up_pairs(0x5EED_0001, 600);
    write_pairs(dir.path(), &pairs);
    let asked = |change: &dyn Fn(&mut rule::Asked)| {
        let mut asked = rule::Asked {
            min_length: 20,
            ..rule::Asked::default()
        };
        change(&mut asked);
        asked
    };
    let all = [
        asked(&|_| {}),
        asked(&|a| a.max_differences = Some(5)),
        asked(&|a| a.min_overlap = 10),
        asked(&|a| a.min_overlap = 11),
        asked(&|a| a.min_overlap = 6),
        asked(&|a| (a.min_overlap, a.identity) = (6, (1, 1))),
        asked(&|a| a.identity = (80, 100)),
        asked(&|a| a.identity = (70, 100)),
        asked(&|a| (a.min_overlap, a.identity) = (30, (60, 100))),
        asked(&|a| (a.identity, a.max_differences) = ((0, 1), Some(2))),
        asked(&|a| (a.min_overlap, a.max_differences) = (30, Some(3))),
        asked(&|a| (a.min_length, a.min_overlap) = (5, 8)),
        asked(&|a| a.discard_staggered = true),
        asked(&|a| (a.tail_quality, a.min_tail) = (10, 3)),
        asked(&|a| {
            a.min_merged_length = Some(60);
            a.max_merged_length = Some(140);
            a.min_quality = Some(15);
        }),
    ];
    let (mut merged, mut more_than_one) = (0, 0);
    for asked in &all {
        let (program, expected, more) = merged_by_both(dir.path(), &pairs, asked);
        for (got, wanted) in program.iter().zip(&expected) {
            assert_eq!(got, wanted, "{:?}", asked.options());
        }
        assert_eq!(program.len(), expected.len(), "{:?}", asked.options());
        merged += program.len();
        more_than_one += more;
    }
    // The pairs put the rule to the test: many merge, and some fit in
    // more than one way.
    assert!(merged > 15 * 200, "{merged}");
    assert!(more_than_one > 15 * 5, "{more_than_one}");
}

/// One rule for both reads: two reads merge or not by what they are,
/// not by the file they stand in.
#[test]
fn the_two_reads_follow_one_rule_whichever_file_they_stand_in() {
    let dir = tempfile::tempdir().unwrap();
    let fragment = bases(91, 30);
    let read = |bases: &str| -> (String, String) { (bases.to_string(), "I".repeat(bases.len())) };
    let pair = |name: &str, forward: &str, reverse: &str| {
        let ((forward, forward_quality), (reverse, reverse_quality)) =
            (read(forward), read(reverse));
        Pair {
            name: name.to_string(),
            forward,
            forward_quality,
            reverse,
            reverse_quality,
        }
    };
    let pairs = [
        // A forward read of 8 bases and a reverse read of 30, and the
        // other way round: the short read lies on the long one in one
        // way, on all of its bases.
        pair("short_forward", &fragment[..8], &turned(&fragment)),
        pair("short_reverse", &fragment, &turned(&fragment[22..])),
        // Both reads the same 9 or 10 bases of the fragment.
        pair("nine", &fragment[..9], &turned(&fragment[..9])),
        pair("ten", &fragment[..10], &turned(&fragment[..10])),
    ];
    write_pairs(dir.path(), &pairs);
    let asked = rule::Asked {
        min_length: 5,
        min_overlap: 8,
        ..rule::Asked::default()
    };
    let (program, expected, _) = merged_by_both(dir.path(), &pairs, &asked);
    assert_eq!(program, expected);
    let names: Vec<&str> = program.iter().map(|(name, _, _)| name.as_str()).collect();
    assert_eq!(names, ["short_forward", "short_reverse", "nine", "ten"]);
    assert_eq!(program[0].1, fragment);
    assert_eq!(program[1].1, fragment);
}

/// An unread base (N) says nothing: it is neither a difference nor a
/// base the reads share, and the merged read takes the other read's
/// base with its quality.
#[test]
fn an_unread_base_is_neither_a_difference_nor_a_shared_base() {
    let dir = tempfile::tempdir().unwrap();
    // Reads of 60 bases on a fragment of 80: they lie on each other on
    // 40 places.
    let fragment = bases(17, 80);
    let forward = fragment[..60].to_string();
    let reverse = turned(&fragment[20..]);
    let quality = |q: u8, length: usize| ((b'!' + q) as char).to_string().repeat(length);
    // Five places of the overlap unread in the forward read: 35 bases
    // are compared, every one agrees.
    let mut five = forward.clone().into_bytes();
    for place in [22, 30, 38, 46, 54] {
        five[place] = b'N';
    }
    let five = String::from_utf8(five).unwrap();
    // One N in the forward read against a base of the reverse read, both
    // of quality 30; one N in both reads at another place.
    let mut one = forward.clone().into_bytes();
    one[25] = b'N';
    one[33] = b'N';
    let one = String::from_utf8(one).unwrap();
    let mut both = reverse.clone().into_bytes();
    // Place 33 of the fragment is place 79 - 33 = 46 of the reverse read.
    both[46] = b'N';
    let both = String::from_utf8(both).unwrap();
    let pairs = [
        Pair {
            name: "five".to_string(),
            forward: five,
            forward_quality: quality(30, 60),
            reverse: reverse.clone(),
            reverse_quality: quality(30, 60),
        },
        Pair {
            name: "one".to_string(),
            forward: one,
            forward_quality: quality(30, 60),
            reverse: both,
            reverse_quality: quality(30, 60),
        },
    ];
    write_pairs(dir.path(), &pairs);
    let asked = rule::Asked {
        min_length: 20,
        ..rule::Asked::default()
    };
    let (program, expected, _) = merged_by_both(dir.path(), &pairs, &asked);
    assert_eq!(program, expected);
    assert_eq!(program.len(), 2);
    // Where one read has an N, the other read's base with its quality;
    // where both have one, an N of that quality.
    let (_, merged, qualities) = &program[1];
    assert_eq!(&merged[25..26], &fragment[25..26]);
    assert_eq!(&qualities[25..26], "?");
    assert_eq!(&merged[33..34], "N");
    assert_eq!(&qualities[33..34], "?");
    // Elsewhere in the overlap the two agreeing readings give 42.
    assert_eq!(&qualities[24..25], "K");
    // The name says how many places the reads shared and that they
    // differed nowhere.
    done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            "R1.fastq",
            "R2.fastq",
            "named.fastq",
            "--min-length",
            "20",
        ],
    );
    let named = records(&text(&dir.path().join("named.fastq")));
    assert!(
        named[0].0.ends_with(";overlap=40;differences=0;"),
        "{}",
        named[0].0
    );
    // Only 35 bases are compared in the first pair: with a shortest
    // overlap of 36 it is left out, as too short.
    let said = done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            "R1.fastq",
            "R2.fastq",
            "long.fastq",
            "--min-length",
            "20",
            "--min-overlap",
            "36",
        ],
    );
    let names: Vec<String> = records(&text(&dir.path().join("long.fastq")))
        .into_iter()
        .map(|(name, _, _)| name)
        .collect();
    assert_eq!(names.len(), 1, "{said}");
    assert!(names[0].starts_with("one;"), "{names:?}");
    assert_eq!(
        outcome_count(
            &text(&dir.path().join("long.fastq.pairs.tsv")),
            "overlap too short"
        ),
        1
    );
}

fn turned(sequence: &str) -> String {
    sequence
        .bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'A',
        })
        .collect()
}

/// A sequence without structure, different for every `seed`.
fn bases(seed: u64, length: usize) -> String {
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    (0..length)
        .map(|_| {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            b"ACGT"[(state.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 60) as usize % 4] as char
        })
        .collect()
}

fn fastq(reads: &[(String, String)]) -> String {
    reads
        .iter()
        .map(|(name, bases)| format!("@{name}\n{bases}\n+\n{}\n", "I".repeat(bases.len())))
        .collect()
}

#[test]
fn merged_reads_go_on_to_demultiplexing_with_or_without_qualities() {
    let dir = tempfile::tempdir().unwrap();
    // Two donors, ten fragments each: index, 184 bases, index. Reads of
    // 150 bases from both ends.
    let donors = [
        ("D1", "ACGTACGTAC", "TTGGCCAATT"),
        ("D2", "GGATCCGGAT", "CATGCATGCA"),
    ];
    let mut first = Vec::new();
    let mut second = Vec::new();
    let mut fragments = Vec::new();
    for (d, (_, forward_index, reverse_index)) in donors.iter().enumerate() {
        for i in 0..10 {
            let fragment = format!(
                "{forward_index}{}{reverse_index}",
                bases((d * 100 + i + 1) as u64, 184)
            );
            let name = format!("run:{d}:{i}");
            first.push((format!("{name} 1:N:0:1"), fragment[..150].to_string()));
            second.push((
                format!("{name} 2:N:0:1"),
                turned(&fragment)[..150].to_string(),
            ));
            fragments.push((name, fragment));
        }
    }
    std::fs::write(dir.path().join("plate_R1.fastq"), fastq(&first)).unwrap();
    std::fs::write(dir.path().join("plate_R2.fastq"), fastq(&second)).unwrap();
    let sheet: String = std::iter::once("forward_index\treverse_index\tcase\n".to_string())
        .chain(
            donors
                .iter()
                .map(|(case, f, r)| format!("{f}\t{r}\t{case}\n")),
        )
        .collect();
    std::fs::write(dir.path().join("indices.tsv"), sheet).unwrap();

    let plain = Some("--plain-names");
    for (merged, table, option) in [
        ("plate.fastq", "from_fastq.tsv", plain),
        ("plate.fasta.gz", "from_fasta.tsv", plain),
        ("named.fasta", "from_named.tsv", None),
        ("named.fastq", "from_named_fastq.tsv", None),
    ] {
        let mut arguments = vec![
            "preprocess",
            "merge-pairs",
            "plate_R1.fastq",
            "plate_R2.fastq",
            merged,
            "--min-length",
            "100",
        ];
        arguments.extend(option);
        done(dir.path(), &arguments);
        done(
            dir.path(),
            &[
                "preprocess",
                "demultiplex",
                merged,
                "indices.tsv",
                table,
                "-l",
                "100",
            ],
        );
    }
    let table = |name: &str| {
        let mut unpacked = String::new();
        flate2::read::MultiGzDecoder::new(
            std::fs::File::open(dir.path().join(format!("{name}.gz"))).unwrap(),
        )
        .read_to_string(&mut unpacked)
        .unwrap();
        unpacked
    };
    let from_fastq = table("from_fastq.tsv");
    // Without qualities the same reads go to the same donors; only the
    // expected errors, which follow from the qualities, are not known.
    let without_last_column = |text: &str| -> Vec<String> {
        text.lines()
            .map(|line| line.rsplit_once('\t').unwrap().0.to_string())
            .collect()
    };
    let from_fasta = table("from_fasta.tsv");
    assert_eq!(
        without_last_column(&from_fastq),
        without_last_column(&from_fasta)
    );
    // A merged read has 108 bases of quality 40, read once, and 96 read
    // twice in agreement, of quality 42: 108 x 0.0001 + 96 x 0.0000631
    // = 0.016857 expected errors, 0.0169 to four decimal places.
    assert!(from_fastq.lines().skip(1).all(|l| l.ends_with("\t0.0169")));
    assert!(from_fasta.lines().skip(1).all(|l| l.ends_with('\t')));
    // Written into the names, they come through without qualities as
    // the same number.
    let from_named = table("from_named.tsv");
    assert_eq!(from_named.lines().count(), from_fastq.lines().count());
    assert!(from_named
        .lines()
        .skip(1)
        .all(|l| l.contains(";ee=0.0169;overlap=96;differences=0;\t") && l.ends_with("\t0.0169")));
    // With qualities the name holds the number too, and the column has
    // it from the qualities.
    let from_named_fastq = table("from_named_fastq.tsv");
    assert_eq!(from_named_fastq.lines().count(), from_fastq.lines().count());
    assert!(from_named_fastq
        .lines()
        .skip(1)
        .all(|l| l.contains(";ee=0.0169;overlap=96;differences=0;\t") && l.ends_with("\t0.0169")));
    // The table of wells sums up what is known of the reads of a well:
    // how sure they are, and for merged reads how their two reads lay
    // on each other. The fragments have 204 bases and the reads 150, so
    // they share 96, without a difference.
    let wells = |name: &str| -> Vec<Vec<String>> {
        text(&dir.path().join(format!("{name}.wells.tsv")))
            .lines()
            .map(|row| row.split('\t').map(str::to_string).collect())
            .collect()
    };
    let known = wells("from_named_fastq.tsv");
    assert_eq!(
        known[0],
        immunediscover::commands::preprocess::demultiplex::WELL_COLUMNS
    );
    assert_eq!(known.len(), 3);
    for well in &known[1..] {
        assert_eq!(well[4], "10");
        assert_eq!(well[7..], ["0.0169", "96.0", "0.0", "0"]);
    }
    // From the names alone: the same expected errors.
    assert_eq!(
        wells("from_named.tsv")[1][7..],
        ["0.0169", "96.0", "0.0", "0"]
    );
    // Names as they came say nothing of the two reads; without
    // qualities nothing is known of the errors either.
    assert_eq!(wells("from_fastq.tsv")[1][7..], ["0.0169", "", "", ""]);
    assert_eq!(wells("from_fasta.tsv")[1][7..], ["", "", "", ""]);
    // Every fragment is back whole, under its name, with its donor.
    let rows: Vec<Vec<&str>> = from_fastq
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), fragments.len());
    for (name, fragment) in &fragments {
        let row = rows
            .iter()
            .find(|row| row[2] == name)
            .unwrap_or_else(|| panic!("{name} is missing"));
        assert_eq!(row[3], fragment);
        let donor = if name.starts_with("run:0:") {
            "D1"
        } else {
            "D2"
        };
        assert_eq!(row[1], donor);
    }
}

#[test]
fn files_that_do_not_belong_together_are_refused_with_the_reason() {
    let dir = tempfile::tempdir().unwrap();
    let fragment = bases(7, 200);
    let pair = |name: &str| {
        (
            (name.to_string(), fragment[..150].to_string()),
            (name.to_string(), turned(&fragment)[..150].to_string()),
        )
    };
    let (a1, a2) = pair("a");
    let (b1, b2) = pair("b");
    let (c1, _) = pair("c");
    let write =
        |name: &str, content: String| std::fs::write(dir.path().join(name), content).unwrap();
    write("R1.fastq", fastq(&[a1.clone(), b1.clone()]));
    write("R2.fastq", fastq(&[a2.clone(), b2.clone()]));
    write("R2_short.fastq", fastq(std::slice::from_ref(&a2)));
    write("R2_other.fastq", fastq(&[a2.clone(), c1.clone()]));
    write("R1.fasta", format!(">a\n{}\n", a1.1));
    write(
        "R1_bad_quality.fastq",
        format!("@a\n{}\n+\n{}\n", a1.1, "I".repeat(149) + "\u{7f}"),
    );
    let merge = |files: &[&str]| {
        let mut arguments = vec!["preprocess", "merge-pairs"];
        arguments.extend(files);
        refused(dir.path(), &arguments)
    };

    let said = merge(&["R1.fastq", "R2_short.fastq", "out.fastq"]);
    assert!(
        said.contains("R2_short.fastq: the file ends after 1 read, but R1.fastq has more"),
        "{said}"
    );
    let said = merge(&["R1.fastq", "R2_other.fastq", "out.fastq"]);
    assert!(
        said.contains("R2_other.fastq: read 2 is named 'c', but read 2 of R1.fastq is named 'b'"),
        "{said}"
    );
    assert!(said.contains("same pairs, in the same order"), "{said}");
    assert!(
        !dir.path().join("out.fastq").exists(),
        "a result that is not whole is not left behind"
    );
    let said = merge(&["R1.fastq", "R1.fastq", "out.fastq"]);
    assert!(
        said.contains("this file is given for both reads of the pairs"),
        "{said}"
    );
    let said = merge(&["R1.fasta", "R2.fastq", "out.fastq"]);
    assert!(
        said.contains("R1.fasta (first reads of the pairs (R1)): this is a FASTA file, but a FASTQ file is expected"),
        "{said}"
    );
    let said = merge(&["R1_bad_quality.fastq", "R2_short.fastq", "out.fastq"]);
    assert!(
        said.contains("R1_bad_quality.fastq: read 1: the quality line holds a character that stands for no quality"),
        "{said}"
    );

    // The ending of the output must say what to write.
    for output in ["out.txt", "out", "out.gz"] {
        let said = merge(&["R1.fastq", "R2.fastq", output]);
        assert!(
            said.contains("(output): the ending of the name decides what is written"),
            "{said}"
        );
        assert!(!dir.path().join(output).exists());
    }
    let said = merge(&["R1.fastq", "R2.fastq", "R1.fastq"]);
    assert!(said.contains("this is also an input file"), "{said}");

    // Two reads are a pair by their whole names: the same, or the same
    // up to a read number at the end. A number elsewhere is part of the
    // name: these are reads of two samples.
    write(
        "S1.fastq",
        fastq(&[("sample1_read5".to_string(), a1.1.clone())]),
    );
    write(
        "S2.fastq",
        fastq(&[("sample2_read5".to_string(), a2.1.clone())]),
    );
    let said = merge(&["S1.fastq", "S2.fastq", "out.fastq"]);
    assert!(
        said.contains("S2.fastq: read 1 is named 'sample2_read5', but read 1 of R1.fastq is named 'sample1_read5'")
            || said.contains("read 1 is named 'sample2_read5', but read 1 of S1.fastq is named 'sample1_read5'"),
        "{said}"
    );
    write("N1.fastq", fastq(&[("read5/1".to_string(), a1.1.clone())]));
    write("N2.fastq", fastq(&[("read5/2".to_string(), a2.1.clone())]));
    done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            "N1.fastq",
            "N2.fastq",
            "numbered.fastq",
        ],
    );

    // Option values that cannot stand together are a wrong command
    // line, refused before a file is opened.
    let wrong = |options: &[&str]| -> String {
        let mut arguments = vec![
            "preprocess",
            "merge-pairs",
            "R1.fastq",
            "R2.fastq",
            "out.fastq",
        ];
        arguments.extend(options);
        let said = refused_with(2, dir.path(), &arguments);
        assert!(!dir.path().join("out.fastq").exists());
        said
    };
    let said = wrong(&["--min-merged-length", "300", "--max-merged-length", "200"]);
    assert!(
        said.contains("--min-merged-length (300) is larger than --max-merged-length (200)"),
        "{said}"
    );
    // Limits that two unrelated reads keep by chance: all of 5 bases
    // agree in one way of 1024, and there are two ways for every
    // length, so that about 1 pair in 373 keeps them somewhere.
    let said = wrong(&["--min-overlap", "5"]);
    assert!(
        said.contains(
            "--min-overlap 5 with --min-identity 0.9 would merge reads that do not overlap"
        ) && said.contains("With --min-identity 0.9, give --min-overlap 6 or more"),
        "{said}"
    );
    for overlap in ["1", "2", "3", "4"] {
        wrong(&["--min-overlap", overlap]);
    }
    let said = wrong(&["--min-identity", "0.5"]);
    assert!(
        said.contains("two reads that have nothing in common keep these limits by chance"),
        "{said}"
    );
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            "R1.fastq",
            "R2.fastq",
            "out.fastq",
            "--tail-quality",
            "99",
        ],
    );
    let said = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(2));
    assert!(
        said.contains("a quality is a whole number between 0 and 93"),
        "{said}"
    );
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            "R1.fastq",
            "R2.fastq",
            "out.fastq",
            "--min-identity",
            "90",
        ],
    );
    assert!(String::from_utf8_lossy(&output.stderr).contains("outside 0 to 1"));

    // A first read without bases (as left by a trimming program) does
    // not make the file something else than FASTQ: the pair is counted
    // as too short and the others are merged.
    write(
        "R1_empty_first.fastq",
        format!("@e\n\n+\n\n{}", fastq(&[a1.clone(), b1.clone()])),
    );
    write(
        "R2_empty_first.fastq",
        format!("@e\n\n+\n\n{}", fastq(&[a2.clone(), b2.clone()])),
    );
    let said = done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            "R1_empty_first.fastq",
            "R2_empty_first.fastq",
            "trimmed.fastq",
        ],
    );
    assert!(said.contains("(3 pairs)"), "{said}");
    assert_eq!(records(&text(&dir.path().join("trimmed.fastq"))).len(), 2);

    // Two good files are merged.
    done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            "R1.fastq",
            "R2.fastq",
            "out.fastq",
        ],
    );
    let merged = records(&text(&dir.path().join("out.fastq")));
    assert_eq!(merged.len(), 2);
    assert_eq!(merged[0].1, fragment);
}

#[test]
fn few_merged_pairs_come_with_a_warning_that_names_the_reason() {
    let dir = tempfile::tempdir().unwrap();
    // Fragments of 400 bases, reads of 150: the reads never meet.
    let mut first = Vec::new();
    let mut second = Vec::new();
    for i in 0..6u64 {
        let fragment = bases(40 + i, 400);
        first.push((format!("r{i}"), fragment[..150].to_string()));
        second.push((format!("r{i}"), turned(&fragment)[..150].to_string()));
    }
    std::fs::write(dir.path().join("R1.fastq"), fastq(&first)).unwrap();
    std::fs::write(dir.path().join("R2.fastq"), fastq(&second)).unwrap();
    let said = done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            "R1.fastq",
            "R2.fastq",
            "out.fastq",
        ],
    );
    assert!(
        said.contains("warning: Only 0 % of the pairs were merged"),
        "{said}"
    );
    assert!(said.contains("no overlap found"), "{said}");
    assert!(
        said.contains("longer than the two reads together"),
        "{said}"
    );
}

const QUIET: [&str; 2] = ["--no-log", "--no-plot"];

/// Run `immunediscover <arguments>` without a log and without charts.
fn quiet(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments.iter().chain(QUIET.iter()).copied().collect();
    printed(&common::run(dir, &all))
}

fn text_of(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name))
        .unwrap_or_else(|e| panic!("{}: {e}", dir.join(name).display()))
}

/// A FASTQ of the reads `(name, sequence)`.
fn fastq_of(reads: &[(&str, String)]) -> String {
    reads
        .iter()
        .map(|(name, sequence)| format!("@{name}\n{sequence}\n+\n{}\n", "I".repeat(sequence.len())))
        .collect()
}

fn write(dir: &Path, name: &str, content: &str) {
    std::fs::write(dir.join(name), content).unwrap_or_else(|e| panic!("{name}: {e}"));
}

/// The two reads of `length` bases from the ends of every fragment, as
/// `pairs_R1.fastq` and `pairs_R2.fastq`, all of quality 40.
fn write_read_pairs(dir: &Path, length: usize, fragments: &[(&str, &str)]) {
    let first: Vec<(&str, String)> = fragments
        .iter()
        .map(|(name, fragment)| (*name, fragment[..length].to_string()))
        .collect();
    let second: Vec<(&str, String)> = fragments
        .iter()
        .map(|(name, fragment)| (*name, turned(&fragment[fragment.len() - length..])))
        .collect();
    write(dir, "pairs_R1.fastq", &fastq_of(&first));
    write(dir, "pairs_R2.fastq", &fastq_of(&second));
}

/// Merge the pairs of `write_pairs` into `merged.fastq`; what was printed.
fn merge_pairs(dir: &Path, options: &[&str]) -> String {
    let mut arguments = vec![
        "preprocess",
        "merge-pairs",
        "pairs_R1.fastq",
        "pairs_R2.fastq",
        "merged.fastq",
    ];
    arguments.extend_from_slice(options);
    quiet(dir, &arguments)
}

/// The fragment holds the same 30 bases twice, each copy where one read
/// alone reaches; the reads share 18 other bases. The copies are the
/// longest stretch on which the reads agree, and the pair was laid
/// there and left out for its differences.
#[test]
fn a_pair_is_merged_where_its_reads_overlap_whatever_the_fragment_repeats() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let mut bases = Generator(7);
    let fragment = bases.sequence(182);
    let fragment = format!(
        "{}{}{}",
        &fragment[..130],
        &fragment[20..50],
        &fragment[160..]
    );
    write_read_pairs(at, 100, &[("pair", &fragment)]);

    merge_pairs(at, &[]);
    assert_eq!(
        text_of(at, "merged.fastq.pairs.tsv"),
        "outcome\tpairs\tshare\nmerged\t1\t1.0\n"
    );
    let merged = text_of(at, "merged.fastq");
    let lines: Vec<&str> = merged.lines().collect();
    assert!(lines[0].ends_with(";overlap=18;differences=0;"), "{merged}");
    assert_eq!(lines[1], fragment);
}

/// Both reads end inside a run of the same two bases. They fit on each
/// other in several ways, two bases apart, and each way gives a merged
/// read of another length that both reads confirm. The pair was merged
/// at the longest, ten bases short of its fragment.
#[test]
fn a_pair_that_fits_in_more_than_one_way_is_left_out_and_counted() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let mut bases = Generator(11);
    let repeat = format!(
        "{}{}{}",
        bases.sequence(70),
        "AC".repeat(20),
        bases.sequence(70)
    );
    let plain = bases.sequence(180);
    write_read_pairs(at, 100, &[("plain", &plain), ("repeat", &repeat)]);

    merge_pairs(at, &[]);
    assert_eq!(
        text_of(at, "merged.fastq.pairs.tsv"),
        "outcome\tpairs\tshare\nmerged\t1\t0.5\nmore than one overlap\t1\t0.5\n"
    );
    let merged = text_of(at, "merged.fastq");
    let lines: Vec<&str> = merged.lines().collect();
    assert_eq!(lines.len(), 4, "{merged}");
    assert_eq!(lines[1], plain);
    // No limit on the differences merges it either; the pair is in none
    // of the tables of the pairs that overlap.
    let would_merge: Vec<String> = text_of(at, "merged.fastq.identities.tsv")
        .lines()
        .skip(1)
        .map(|row| row.split('\t').nth(3).unwrap().to_string())
        .collect();
    // One row for every share from 1.00 down to 0.69, the lowest that
    // the shortest overlap of 16 bases accepts.
    assert_eq!(would_merge.len(), 32);
    assert!(
        would_merge.iter().all(|pairs| pairs == "1"),
        "{would_merge:?}"
    );
    assert_eq!(
        text_of(at, "merged.fastq.overlaps.tsv"),
        "overlap\tmerged\tnot_merged_for_differences\n20\t1\t0\n"
    );
}

/// The tables of the two reads count the pairs that overlap: the merged
/// ones and those left out for their differences. A pair left out by a
/// limit on the merged read was counted in one of them and not in the
/// others.
#[test]
fn the_table_of_the_two_reads_counts_the_pairs_the_other_tables_count() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let mut bases = Generator(13);
    // Read twice from end to end, every base of the merged read is
    // surer than 40; with 50 bases that one read alone covers, it is not.
    let (whole, half) = (bases.sequence(100), bases.sequence(150));
    write_read_pairs(at, 100, &[("whole", &whole), ("half", &half)]);

    merge_pairs(at, &["--min-quality", "41"]);
    assert_eq!(
        text_of(at, "merged.fastq.pairs.tsv"),
        "outcome\tpairs\tshare\nmerged\t1\t0.5\nbase of low quality\t1\t0.5\n"
    );
    let two_reads = text_of(at, "merged.fastq.two-reads.tsv");
    let mut rows = two_reads.lines();
    let names: Vec<&str> = rows.next().unwrap().split('\t').collect();
    let first: Vec<&str> = rows.next().unwrap().split('\t').collect();
    let cell = |name: &str| first[names.iter().position(|n| *n == name).unwrap()];
    assert_eq!(
        (
            cell("read_position"),
            cell("forward_reads"),
            cell("reverse_reads")
        ),
        ("1", "1", "1")
    );
    assert_eq!(
        text_of(at, "merged.fastq.overlaps.tsv"),
        "overlap\tmerged\tnot_merged_for_differences\n100\t1\t0\n"
    );
}
