//! `preprocess merge-pairs` from the command line.
//!
//! The pairs in `tests/data/pairs` are synthetic (random fragments from a
//! fixed seed). `merged.fastq` there is what merging them must give: it was
//! computed apart from this program, from the published description of the
//! procedure (see `tests/data/pairs/reference.py`). The other tests write
//! their few reads themselves.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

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

fn refused(dir: &Path, arguments: &[&str]) -> String {
    let output = run(dir, arguments);
    let said = String::from_utf8_lossy(&output.stderr).into_owned();
    assert_eq!(
        output.status.code(),
        Some(1),
        "immunediscover {} should be refused:\n{said}",
        arguments.join(" ")
    );
    assert!(said.contains("error: "), "{said}");
    said
}

fn text(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// Records of a FASTQ text as (name, bases, qualities).
fn records(fastq: &str) -> Vec<(String, String, String)> {
    let lines: Vec<&str> = fastq.lines().collect();
    lines
        .chunks(4)
        .map(|r| (r[0][1..].to_string(), r[1].to_string(), r[3].to_string()))
        .collect()
}

#[test]
fn merged_reads_are_those_of_the_reference_base_by_base() {
    let dir = tempfile::tempdir().unwrap();
    let (r1, r2) = (data("R1.fastq"), data("R2.fastq"));
    let (r1, r2) = (r1.to_str().unwrap(), r2.to_str().unwrap());
    // The reference has the limits of usearch: it leaves out pairs that
    // differ at more than 5 bases too, and has the names of the reads
    // as they came.
    let plain = "--plain-names";
    let (limit, five) = ("--max-differences", "5");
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
            five,
        ],
    );
    let merged = text(&dir.path().join("merged.fastq"));
    let expected = text(&data("merged.fastq"));
    let (merged, expected) = (records(&merged), records(&expected));
    assert_eq!(merged.len(), expected.len(), "number of merged reads");
    for (got, wanted) in merged.iter().zip(&expected) {
        assert_eq!(got, wanted, "read {}", wanted.0);
    }

    // What became of the pairs is said, by reason.
    for line in [
        "What became of the read pairs (150 pairs)",
        "merged                 96  64.0 %",
        "no overlap found       50  33.3 %",
        "reads differ too much   4  2.7 %",
        "Length of the merged reads (bases)",
        "96 merged reads written to merged.fastq",
    ] {
        assert!(said.contains(line), "missing \"{line}\" in:\n{said}");
    }
    // The same stands in the log of the folder.
    let log = text(&dir.path().join("immunediscover.log"));
    assert!(log.contains("no overlap found       50"), "{log}");

    // And as two tables beside the merged reads. What became of the pairs:
    let pairs = text(&dir.path().join("merged.fastq.pairs.tsv"));
    assert_eq!(
        pairs,
        "outcome\tpairs\tshare\nmerged\t96\t0.64\nno overlap found\t50\t0.3333\nreads differ too much\t4\t0.0267\n"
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
    assert_eq!((sum(1), sum(2)), (96, 4));
    let merged = records(&text(&dir.path().join("merged.fastq")));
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
    // The two reads by cycle, over the hundred pairs that overlap (the
    // four left out for their differences among them).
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
    assert_eq!(count(&cycles[0], "forward_reads"), 100);
    assert_eq!(count(&cycles[0], "reverse_reads"), 100);
    for (at, cycle) in cycles.iter().enumerate() {
        assert_eq!(count(cycle, "read_position"), at + 1);
        for read in ["forward", "reverse"] {
            let of = |what: &str| cycle[column(&format!("{read}_{what}"))];
            let number = |what: &str| of(what).parse::<usize>().unwrap();
            let (bases, twice, differing) =
                (number("reads"), number("read_twice"), number("differing"));
            // A base read twice is a base of the read; reads differ only
            // there, and a difference is kept or lost once at most.
            assert!(bases <= 100 && twice <= bases && differing <= twice);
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
    // The differing bases of the merged pairs are those of the table by
    // length; the four pairs left out add theirs.
    let differing = sum("forward_differing");
    let of_merged: f64 = rows
        .iter()
        .filter(|row| !row[4].is_empty())
        .map(|row| row[4].parse::<f64>().unwrap() * row[1].parse::<f64>().unwrap())
        .sum();
    assert!(
        differing as f64 > of_merged + 4.0 * 5.0,
        "{differing} for {of_merged}"
    );
    // The pairs by the length of their overlap: the same hundred.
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
    assert_eq!((merged_pairs, left_out), (96, 4));

    // The same hundred by the number of bases on which their reads
    // differ. With the usual limits no merged pair differs at more
    // than five.
    let differences = text(&dir.path().join("merged.fastq.differences.tsv"));
    let mut by_differences = differences.lines();
    assert_eq!(
        by_differences.next().unwrap(),
        "differences\tmerged\tnot_merged_for_differences"
    );
    let by_differences: Vec<Vec<usize>> = by_differences
        .map(|row| row.split('\t').map(|cell| cell.parse().unwrap()).collect())
        .collect();
    assert_eq!(by_differences.iter().map(|row| row[1]).sum::<usize>(), 96);
    assert_eq!(by_differences.iter().map(|row| row[2]).sum::<usize>(), 4);
    assert!(by_differences.iter().all(|row| row[1] == 0 || row[0] <= 5));

    // A few of these pairs are written with both reads: ten at most
    // for every number of differing bases, and all when there are fewer.
    let sampled = text(&dir.path().join("merged.fastq.sampled-pairs.tsv"));
    assert!(!sampled.contains('"'));
    let mut pairs = sampled.lines();
    let names: Vec<&str> = pairs.next().unwrap().split('\t').collect();
    assert_eq!(
        names,
        immunediscover::commands::preprocess::merge_pairs::SAMPLED_COLUMNS
    );
    let pairs: Vec<Vec<&str>> = pairs.map(|row| row.split('\t').collect()).collect();
    let cell = |row: &Vec<&str>, name: &str| -> String {
        row[names.iter().position(|other| *other == name).unwrap()].to_string()
    };
    let number = |row: &Vec<&str>, name: &str| cell(row, name).parse::<usize>().unwrap();
    for counted in &by_differences {
        let kept = pairs
            .iter()
            .filter(|row| number(row, "differences") == counted[0])
            .count();
        assert_eq!(kept, (counted[1] + counted[2]).min(10), "{counted:?}");
    }
    for row in &pairs {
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
        // as many bases of the overlap as it gives, and the merged read
        // is the forward read, the overlap and the rest of the reverse.
        let differing = forward[first..first + overlap]
            .bytes()
            .zip(reverse[second..second + overlap].bytes())
            .filter(|(a, b)| a != b)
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
                assert!(
                    because.contains("at most 5 are allowed")
                        || because.contains("at least 90 % is asked for"),
                    "{because}"
                );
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
    // overlaps of the merged pairs hold.
    let twice: f64 = places.iter().map(|place| place[2]).sum();
    let overlaps: f64 = rows
        .iter()
        .filter(|row| !row[3].is_empty())
        .map(|row| row[1].parse::<f64>().unwrap() * row[3].parse::<f64>().unwrap())
        .sum();
    assert!(
        (twice - overlaps).abs() < 0.06 * rows.len() as f64,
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
            five,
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
            five,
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
    // merging found. First its expected errors, written as usearch
    // writes them: the sum of the error probabilities of its bases,
    // with two significant digits. Then the bases its two reads shared
    // and those on which they differed.
    done(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            r1,
            r2,
            "named.fasta",
            limit,
            five,
        ],
    );
    let named = text(&dir.path().join("named.fasta"));
    let names: Vec<&str> = named.lines().filter(|l| l.starts_with('>')).collect();
    assert_eq!(names.len(), expected.len());
    for (name, (plain, _, quality)) in names.iter().zip(&expected) {
        let sum: f64 = quality
            .bytes()
            .map(|q| 10f64.powf(-f64::from(q - 33) / 10.0))
            .sum();
        let fields: Vec<&str> = name
            .strip_prefix(&format!(">{plain};"))
            .and_then(|rest| rest.strip_suffix(';'))
            .unwrap_or_else(|| panic!("unexpected name {name}"))
            .split(';')
            .collect();
        assert_eq!(fields.len(), 3, "{name}");
        let written: f64 = fields[0].strip_prefix("ee=").unwrap().parse().unwrap();
        assert!(
            (written - sum).abs() <= 0.051 * sum,
            "{name}: {written} for {sum}"
        );
        // With a limit of 5 differing bases, as this run has.
        let overlap: usize = fields[1].strip_prefix("overlap=").unwrap().parse().unwrap();
        let differences: usize = fields[2]
            .strip_prefix("differences=")
            .unwrap()
            .parse()
            .unwrap();
        assert!((16..=150).contains(&overlap) && differences <= 5, "{name}");
    }
    assert!(
        said.contains("Expected errors per merged read: 0.05 on average"),
        "{said}"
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
            five,
        ],
    );
    assert!(said.contains("(20 pairs)"), "{said}");
    let first = records(&text(&dir.path().join("first.fastq")));
    assert_eq!(first[..], expected[..first.len()]);
}

#[test]
fn settings_change_which_pairs_are_merged() {
    let dir = tempfile::tempdir().unwrap();
    let (r1, r2) = (data("R1.fastq"), data("R2.fastq"));
    let (r1, r2) = (r1.to_str().unwrap(), r2.to_str().unwrap());
    let merged_with = |options: &[&str]| -> usize {
        let mut arguments = vec!["preprocess", "merge-pairs", r1, r2, "m.fastq"];
        arguments.extend(options);
        done(dir.path(), &arguments);
        records(&text(&dir.path().join("m.fastq"))).len()
    };
    // Without a word about the differences, the reads must agree on
    // nine tenths of the overlap, at however many bases they differ.
    let usual = merged_with(&[]);
    assert_eq!(usual, 100);
    assert_eq!(merged_with(&["--min-identity", "0.9"]), usual);
    // A number of differing bases is a second limit: with the 5 of
    // usearch, four pairs that agree on nine tenths are left out.
    let as_usearch = merged_with(&["--max-differences", "5"]);
    assert_eq!(as_usearch, usual - 4);
    assert!(merged_with(&["--max-differences", "0"]) < as_usearch);
    // Both must hold: a number that allows everything changes nothing,
    // and a stricter share leaves out more.
    assert_eq!(merged_with(&["--max-differences", "40"]), usual);
    assert!(merged_with(&["--min-identity", "0.95"]) < usual);
    assert_eq!(
        merged_with(&["--max-differences", "40", "--min-identity", "0.5"]),
        usual
    );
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
    // Every whole per cent from 100 down to 50; every fifth is tried.
    assert_eq!(rows.len(), 51);
    assert_eq!(
        (rows[0][0], rows[10][0], rows[50][0]),
        ("1.0", "0.9", "0.5")
    );
    for row in rows.iter().step_by(5) {
        let pairs: usize = row[1].parse().unwrap();
        assert_eq!(
            merged_with(&["--min-identity", row[0]]),
            pairs,
            "--min-identity {}",
            row[0]
        );
        // No limit on the merged read: every such pair would merge.
        assert_eq!(row[3], row[1]);
        // And every pair that agrees on nine tenths was merged.
        let merged: usize = row[2].parse().unwrap();
        assert_eq!(merged, pairs.min(usual));
        let share: f64 = row[4].parse().unwrap();
        assert!((share - pairs as f64 / 150.0).abs() < 0.0001);
    }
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
    assert!(with_limit
        .iter()
        .zip(&rows)
        .all(|(limited, usual)| limited[1] == usual[1]));
    assert!(
        with_limit[50][3].parse::<usize>().unwrap() < with_limit[50][1].parse::<usize>().unwrap()
    );
    for row in with_limit.iter().step_by(10) {
        assert_eq!(
            merged_with(&["--min-quality", "20", "--min-identity", row[0]]),
            row[3].parse::<usize>().unwrap(),
            "--min-quality 20 --min-identity {}",
            row[0]
        );
    }
    assert_eq!(rows[50][1], usual.to_string());
    assert!(merged_with(&["--discard-staggered"]) < usual);
    assert!(merged_with(&["--min-overlap", "100"]) < usual);
    assert!(merged_with(&["--min-merged-length", "200"]) < usual);
    assert!(merged_with(&["--max-merged-length", "200"]) < usual);
    assert!(merged_with(&["--min-quality", "20"]) < usual);
    // What a lowest quality of the merged read would keep is written
    // beside the merged reads too, for every quality from 0 to 42, and
    // it is what that limit then merges.
    done(
        dir.path(),
        &["preprocess", "merge-pairs", r1, r2, "m.fastq"],
    );
    let lowest = text(&dir.path().join("m.fastq.lowest-qualities.tsv"));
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
    let mut rows = lowest.lines();
    assert_eq!(rows.next().unwrap(), "min_quality\tpairs\tshare");
    let rows: Vec<Vec<&str>> = rows.map(|row| row.split('\t').collect()).collect();
    assert_eq!(rows.len(), 43);
    assert_eq!(rows[0][1], usual.to_string());
    let kept: Vec<usize> = rows.iter().map(|row| row[1].parse().unwrap()).collect();
    assert!(kept.windows(2).all(|pair| pair[0] >= pair[1]), "{kept:?}");
    assert!(kept[42] < kept[0]);
    for row in rows.iter().step_by(6) {
        assert_eq!(
            merged_with(&["--min-quality", row[0]]),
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
        lowest
    );
    assert!(text(&dir.path().join("m.fastq.settings.tsv"))
        .lines()
        .any(|row| row == "min-quality\t25"));
    assert_eq!(merged_with(&["--min-length", "151"]), 0);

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
    let strict = said_with(&["--max-differences", "0"]);
    assert!(
        strict.contains("overlap but were not merged: their reads differ at more than 0 bases or on more than 10 % of the overlap.")
            && strict.contains(&format!("{hint}--min-identity 0.9 67 %, --min-identity 0.8 67 %, --min-identity 0.7 67 %. Leave out --max-differences to let --min-identity decide alone, or lower --min-identity")),
        "{strict}"
    );
    // The share alone stands in the way: lower shares are offered.
    let by_share = said_with(&["--min-identity", "0.99"]);
    assert!(
        by_share.contains(&format!("{hint}--min-identity 0.9 67 %, --min-identity 0.8 67 %, --min-identity 0.7 67 %. Lower --min-identity to merge them")),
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
    assert!(from_fastq.lines().skip(1).all(|l| l.ends_with("\t0.0169")));
    assert!(from_fasta.lines().skip(1).all(|l| l.ends_with('\t')));
    // Written into the names, they come through without qualities, with
    // the two digits usearch writes.
    let from_named = table("from_named.tsv");
    assert_eq!(from_named.lines().count(), from_fastq.lines().count());
    assert!(from_named
        .lines()
        .skip(1)
        .all(|l| l.contains(";ee=0.017;overlap=96;differences=0;\t") && l.ends_with("\t0.017")));
    // With qualities the name holds the number too, and the column has
    // it from the qualities.
    let from_named_fastq = table("from_named_fastq.tsv");
    assert_eq!(from_named_fastq.lines().count(), from_fastq.lines().count());
    assert!(from_named_fastq
        .lines()
        .skip(1)
        .all(|l| l.contains(";ee=0.017;overlap=96;differences=0;\t") && l.ends_with("\t0.0169")));
    // The table of wells sums up what is known of the reads of a well:
    // how sure they are, and for merged reads how their two reads lay
    // on each other. The fragments have 204 bases and the reads 150, so
    // they share 96, without a difference.
    let wells = |name: &str| -> Vec<Vec<String>> {
        text(&dir.path().join(format!("{name}.log")))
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
    // From the names alone: the expected errors with the two digits of
    // the name.
    assert_eq!(
        wells("from_named.tsv")[1][7..],
        ["0.017", "96.0", "0.0", "0"]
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

    // Option values: two settings that contradict each other are a
    // wrong command line, like a value that is wrong in itself.
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "merge-pairs",
            "R1.fastq",
            "R2.fastq",
            "out.fastq",
            "--min-merged-length",
            "300",
            "--max-merged-length",
            "200",
        ],
    );
    let said = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(2));
    assert!(
        said.contains("--min-merged-length (300) is larger than --max-merged-length (200)"),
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
