//! `search genome` from the command line: stretches that lie beyond the
//! end of a record, damaged 2bit files, and bases the genome did not
//! read.
//!
//! The genomes and candidates are made up here, from fixed seeds.

use std::fmt::Write as _;
use std::path::Path;
use std::process::Command;

use immunediscover::io::twobit::write_twobit;

mod common;
use common::*;

fn write_candidates(path: &Path, candidates: &[(&str, &str)]) {
    let mut text = String::from("allele_name\tsequence\n");
    for (name, sequence) in candidates {
        let _ = writeln!(text, "{name}\t{sequence}");
    }
    std::fs::write(path, text).unwrap();
}

fn genome_arguments<'a>(genome: &'a str, more: &[&'a str]) -> Vec<&'a str> {
    let mut arguments = vec![
        "--no-log",
        "search",
        "genome",
        "candidates.tsv",
        "found.tsv",
        genome,
        "--no-plot",
        "--again",
    ];
    arguments.extend(more);
    arguments
}

/// The named columns of the one row of the result.
fn found(dir: &Path, names: &[&str]) -> Vec<String> {
    let found = table(dir.join("found.tsv.gz"));
    assert_eq!(found.nrows(), 1);
    names
        .iter()
        .map(|name| column(&found, name)[0].clone())
        .collect()
}

#[test]
fn a_stretch_that_begins_after_the_end_of_its_record_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x000A_1300_0000_0002);
    let record = rng.sequence(5_599);
    write_twobit(
        &dir.path().join("genome.2bit"),
        &[("chr1", record.as_bytes())],
    )
    .unwrap();
    write_candidates(
        &dir.path().join("candidates.tsv"),
        &[("planted", &record[1_000..1_200])],
    );
    let said = failed(
        dir.path(),
        &genome_arguments("genome.2bit", &["--region", "chr1:6000-7000"]),
    );
    assert!(
        said.contains(
            "the stretch chr1:6000-7000 begins after the end of record chr1, which has 5,599 bases"
        ),
        "{said}"
    );
    // One that reaches past the end is read up to the end: 4,600 bases.
    let output = run(
        dir.path(),
        &genome_arguments("genome.2bit", &["--region", "chr1:1000-7000"]),
    );
    let said = printed(&output);
    assert!(said.contains("4,600 bases in all"), "{said}");
    assert_eq!(
        found(dir.path(), &["genome_start", "genome_distance"]),
        ["1001", "0"]
    );
}

/// A 2bit file of one record `chr1` of 2,000 bases, with the numbers of
/// records and of stretches of unknown bases its head gives (none are
/// listed).
fn damaged(bases: &[u8], records: u32, unknown: u32) -> Vec<u8> {
    let mut file = Vec::new();
    for word in [0x1A41_2743u32, 0, records, 0] {
        file.extend_from_slice(&word.to_le_bytes());
    }
    file.push(4);
    file.extend_from_slice(b"chr1");
    file.extend_from_slice(&25u32.to_le_bytes());
    for word in [bases.len() as u32, unknown, 0, 0] {
        file.extend_from_slice(&word.to_le_bytes());
    }
    for four in bases.chunks(4) {
        let mut byte = 0u8;
        for (i, base) in four.iter().enumerate() {
            let two = match base {
                b'C' => 1,
                b'A' => 2,
                b'G' => 3,
                _ => 0,
            };
            byte |= two << (6 - 2 * i);
        }
        file.push(byte);
    }
    file
}

#[test]
fn a_damaged_2bit_file_is_refused_with_a_message() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x000A_1400_0000_0002);
    let record = rng.sequence(2_000);
    write_candidates(
        &dir.path().join("candidates.tsv"),
        &[("planted", &record[500..700])],
    );
    std::fs::write(
        dir.path().join("good.2bit"),
        damaged(record.as_bytes(), 1, 0),
    )
    .unwrap();
    run(dir.path(), &genome_arguments("good.2bit", &[]));
    assert_eq!(
        found(dir.path(), &["genome_start", "genome_distance"]),
        ["501", "0"]
    );
    for (file, records, unknown, message) in [
        (
            "records.2bit",
            u32::MAX,
            0,
            "not a 2bit file: its index names 4294967295 records, more than the file has room for",
        ),
        ("unknown.2bit", 1, u32::MAX, "the record chr1 is cut off"),
    ] {
        std::fs::write(
            dir.path().join(file),
            damaged(record.as_bytes(), records, unknown),
        )
        .unwrap();
        let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
            .args(genome_arguments(file, &[]))
            .current_dir(dir.path())
            .output()
            .unwrap();
        let said = printed(&output);
        assert_eq!(output.status.code(), Some(1), "{file}: {said}");
        assert!(said.contains(message), "{file}: {said}");
    }
}

#[test]
fn a_base_the_genome_did_not_read_is_no_difference() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x000A_1600_0000_0003);
    let candidate = rng.sequence(150);
    let mut record = rng.sequence(5_000).into_bytes();
    record[2_000..2_150].copy_from_slice(candidate.as_bytes());
    // The genome has an N where the candidate has its 41st base, and
    // another base where it has its 101st.
    record[2_040] = b'N';
    record[2_100] = match record[2_100] {
        b'A' => b'C',
        _ => b'A',
    };
    write_twobit(&dir.path().join("genome.2bit"), &[("chr1", &record)]).unwrap();
    write_candidates(
        &dir.path().join("candidates.tsv"),
        &[("planted", &candidate)],
    );
    run(dir.path(), &genome_arguments("genome.2bit", &[]));
    assert_eq!(
        found(
            dir.path(),
            &["genome_start", "genome_distance", "genome_cigar"]
        ),
        ["2001", "1", "40=1M59=1X49="]
    );
}
