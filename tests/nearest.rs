//! `search nearest` from the command line: what the rows say about reads
//! that lack a stretch near an end of the allele, end inside it, hold a
//! base that was not read, or come from a long database sequence.
//!
//! The reads and databases are made up here, from fixed seeds.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

mod common;
use common::*;

/// A FASTA file of records whose names and bases are made in the test.
fn write_fasta_of(path: &Path, records: &[(String, String)]) {
    let mut text = String::new();
    for (name, bases) in records {
        let _ = writeln!(text, ">{name}\n{bases}");
    }
    std::fs::write(path, text).unwrap();
}

/// The rows of `search nearest`, by read: the named columns.
fn nearest(dir: &Path, more: &[&str], names: &[&str]) -> BTreeMap<String, Vec<String>> {
    let mut arguments = vec![
        "--no-log",
        "search",
        "nearest",
        "reads.fasta",
        "db.fasta",
        "out.tsv",
        "--again",
    ];
    arguments.extend(more);
    run(dir, &arguments);
    let found = table(dir.join("out.tsv"));
    let reads = column(&found, "read");
    let columns: Vec<Vec<String>> = names.iter().map(|name| column(&found, name)).collect();
    reads
        .into_iter()
        .enumerate()
        .map(|(row, read)| (read, columns.iter().map(|c| c[row].clone()).collect()))
        .collect()
}

/// Whether the cells of a row say what is expected: numbers as numbers
/// (the table is read back, and `1.0000` is read as the number 1).
#[track_caller]
fn assert_row(found: &[String], expected: &[&str], context: &str) {
    let same = |cell: &String, wanted: &&str| match (cell.parse::<f64>(), wanted.parse::<f64>()) {
        (Ok(a), Ok(b)) => a == b,
        _ => cell == wanted,
    };
    assert!(
        found.len() == expected.len() && found.iter().zip(expected).all(|(a, b)| same(a, b)),
        "{context}: {found:?}, expected {expected:?}"
    );
}

/// The fewest differences (substituted, inserted and deleted bases)
/// with which the whole of `allele` lies somewhere in `read`, by the
/// plain table over every pair of positions.
fn fewest_differences(allele: &[u8], read: &[u8]) -> usize {
    // Bases of the read before the allele are free.
    let mut row: Vec<usize> = vec![0; read.len() + 1];
    for i in 1..=allele.len() {
        let mut next = vec![i; read.len() + 1];
        for j in 1..=read.len() {
            let pair = usize::from(allele[i - 1] != read[j - 1]);
            next[j] = (row[j - 1] + pair).min(row[j] + 1).min(next[j - 1] + 1);
        }
        row = next;
    }
    // Bases of the read after the allele are free too.
    row.into_iter().min().unwrap()
}

#[test]
fn a_stretch_missing_near_the_start_of_an_allele_counts_as_one_near_its_end() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x000A_1100_0000_0002);
    let allele = rng.sequence(300);
    let mut reads = Vec::new();
    for side in ["start", "end"] {
        for kept in 11..=20 {
            for missing in [13, 14, 15] {
                let at = if side == "start" {
                    kept
                } else {
                    300 - kept - missing
                };
                let short = format!("{}{}", &allele[..at], &allele[at + missing..]);
                let flank = 40 + rng.below(8);
                let read = format!("{}{short}{}", rng.sequence(flank), rng.sequence(50));
                reads.push((format!("{side}_{kept}_{missing}_fw"), read.clone()));
                reads.push((
                    format!("{side}_{kept}_{missing}_rc"),
                    reverse_complement(&read),
                ));
            }
        }
    }
    write_fasta_of(&dir.path().join("reads.fasta"), &reads);
    write_fasta_of(
        &dir.path().join("db.fasta"),
        &[("G*01".to_string(), allele.clone())],
    );
    // -i 0.95 allows 15 differences in 300 bases: every read keeps it.
    for identity in ["0.8", "0.95"] {
        let rows = nearest(dir.path(), &["-i", identity], &["differences", "coverage"]);
        for (name, read) in &reads {
            let forward = if name.ends_with("_rc") {
                reverse_complement(read)
            } else {
                read.clone()
            };
            let fewest = fewest_differences(allele.as_bytes(), forward.as_bytes());
            assert!(fewest <= 15, "{name}");
            let row = rows
                .get(name)
                .unwrap_or_else(|| panic!("{name} has no row at -i {identity}"));
            assert_row(
                row,
                &[fewest.to_string().as_str(), "1.0000"],
                &format!("{name} at -i {identity}"),
            );
        }
    }
}

#[test]
fn a_read_that_ends_inside_the_allele_is_judged_by_what_it_holds() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x000A_1200_0000_0002);
    let allele = rng.sequence(100);
    write_fasta_of(
        &dir.path().join("db.fasta"),
        &[("G*01".to_string(), allele.clone())],
    );
    let reads = vec![
        (
            "whole".to_string(),
            format!("{}{allele}{}", rng.sequence(30), rng.sequence(30)),
        ),
        (
            "ends_early".to_string(),
            format!("{}{}", rng.sequence(30), &allele[..95]),
        ),
        (
            "starts_late".to_string(),
            format!("{}{}", &allele[5..], rng.sequence(30)),
        ),
    ];
    write_fasta_of(&dir.path().join("reads.fasta"), &reads);
    let names = [
        "allele_start",
        "allele_end",
        "coverage",
        "differences",
        "cigar",
    ];
    let whole = ["1", "100", "1.0000", "0", "100="];
    // Five bases of the allele lie beyond the read: 95 of 100 are inside.
    // With --min-coverage 1 or 0.97 that is too little.
    for coverage in ["1", "0.97"] {
        let rows = nearest(dir.path(), &["--min-coverage", coverage], &names);
        assert_eq!(rows.keys().collect::<Vec<_>>(), ["whole"], "{coverage}");
        assert_row(&rows["whole"], &whole, coverage);
    }
    let rows = nearest(dir.path(), &["--min-coverage", "0.9"], &names);
    assert_row(&rows["whole"], &whole, "whole");
    assert_row(
        &rows["ends_early"],
        &["1", "95", "0.9500", "0", "95="],
        "ends early",
    );
    assert_row(
        &rows["starts_late"],
        &["6", "100", "0.9500", "0", "95="],
        "starts late",
    );
}

#[test]
fn a_base_that_was_not_read_is_neither_equal_nor_different() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x000A_1600_0000_0002);
    let allele = rng.sequence(120);
    write_fasta_of(
        &dir.path().join("db.fasta"),
        &[("G*01".to_string(), allele.clone())],
    );
    let held = format!("{}N{}", &allele[..70], &allele[71..]);
    let read = format!("{}{held}{}", rng.sequence(30), rng.sequence(30));
    write_fasta_of(
        &dir.path().join("reads.fasta"),
        &[
            ("forward".to_string(), read.clone()),
            ("reverse".to_string(), reverse_complement(&read)),
        ],
    );
    let names = [
        "identity",
        "differences",
        "mismatches",
        "coverage",
        "cigar",
        "sequence",
    ];
    let rows = nearest(dir.path(), &[], &names);
    // 119 bases compared, all equal; the whole allele inside the read.
    let expected = ["1.0000", "0", "0", "1.0000", "70=1M49=", held.as_str()];
    assert_row(&rows["forward"], &expected, "forward");
    assert_row(&rows["reverse"], &expected, "reverse");
}

#[test]
fn a_database_sequence_of_thousands_of_bases_is_searched_like_a_short_one() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x000A_1500_0000_0002);
    let long = rng.sequence(5_000);
    write_fasta_of(
        &dir.path().join("db.fasta"),
        &[("long".to_string(), long.clone())],
    );
    // A read of 3,000 bases of it, from base 1,001 on, with every
    // hundred-and-fiftieth base changed: twenty differences. The read
    // begins and ends inside the sequence.
    let mut read = long[1_000..4_000].to_string();
    for k in 0..20 {
        read = substitute(&read, 75 + 150 * k);
    }
    write_fasta_of(
        &dir.path().join("reads.fasta"),
        &[
            ("forward".to_string(), read.clone()),
            ("reverse".to_string(), reverse_complement(&read)),
        ],
    );
    let names = ["allele_start", "allele_end", "differences", "coverage"];
    let rows = nearest(dir.path(), &[], &names);
    // The read holds bases 1,001 to 4,000 of the sequence: 3,000 of 5,000.
    let expected = ["1001", "4000", "20", "0.6000"];
    assert_row(&rows["forward"], &expected, "forward");
    assert_row(&rows["reverse"], &expected, "reverse");
}

#[test]
fn sequences_no_read_can_match_are_named_with_the_reason() {
    let mut generator = Generator(0x9A9A);
    let whole = generator.sequence(100);
    // An N in every tenth place leaves no ten bases beside each other.
    let unread: String = (whole.chars().enumerate())
        .map(|(at, base)| if at % 10 == 9 { 'N' } else { base })
        .collect();
    let dir = tempfile::tempdir().unwrap();
    write_fasta(&dir.path().join("reads.fasta"), &[("r1", &whole)]);
    let entries = [
        ("A*01", whole.as_str()),
        ("A*02", &unread),
        ("D*01", &whole[..14]),
    ];
    let search = |entries: &[(&str, &str)]| {
        write_fasta(&dir.path().join("db.fasta"), entries);
        let command = [
            "search",
            "nearest",
            "reads.fasta",
            "db.fasta",
            "out.tsv",
            "--again",
        ];
        printed(&run(dir.path(), &command))
    };
    let said = search(&entries);
    assert!(said.contains("1 of the 3 sequences in db.fasta is not searched: a sequence of fewer than 15 bases lies in reads by chance"), "{said}");
    assert!(said.contains("1 of the 3 sequences in db.fasta is not searched: a read is held against a sequence with which it shares stretches of ten bases, and unread bases (N) leave too few of these: A*02"), "{said}");
    let said = search(&entries[..1]);
    assert!(!said.contains("not searched"), "{said}");
}
