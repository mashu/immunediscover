//! `search genome` from the command line: stretches that lie beyond the
//! end of a record, damaged 2bit files, and bases the genome did not
//! read.
//!
//! The genomes and candidates are made up here, from fixed seeds.

use std::fmt::Write as _;
use std::path::Path;
use std::process::Command;

use immunediscover::frame::Frame;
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

/// The named columns of every row.
fn rows(frame: &Frame, names: &[&str]) -> Vec<Vec<String>> {
    let columns: Vec<Vec<String>> = names.iter().map(|name| column(frame, name)).collect();
    (0..frame.nrows())
        .map(|row| columns.iter().map(|column| column[row].clone()).collect())
        .collect()
}

/// Every row of a table as text, in a fixed order.
fn sorted_rows(frame: &Frame) -> Vec<Vec<String>> {
    let names: Vec<&str> = frame.names().iter().map(String::as_str).collect();
    let mut found = rows(frame, &names);
    found.sort();
    found
}

fn texts(expected: &[&[&str]]) -> Vec<Vec<String>> {
    expected
        .iter()
        .map(|row| row.iter().map(|cell| cell.to_string()).collect())
        .collect()
}

fn write_genome(path: &Path, records: &[(&str, &str)]) {
    let mut text = String::new();
    for (header, bases) in records {
        let _ = writeln!(text, ">{header}");
        for line in bases.as_bytes().chunks(60) {
            let _ = writeln!(text, "{}", std::str::from_utf8(line).unwrap());
        }
    }
    std::fs::write(path, text).unwrap();
}

/// `length` random bases with `planted` written into them at `at`.
fn record_with(rng: &mut Generator, length: usize, at: usize, planted: &str) -> String {
    let mut bases = rng.sequence(length);
    bases.replace_range(at..at + planted.len(), planted);
    bases
}

fn substituted(sequence: &str, positions: &[usize]) -> String {
    positions.iter().fold(sequence.to_string(), |changed, &at| {
        substitute(&changed, at)
    })
}

fn reverse_complement(sequence: &str) -> String {
    sequence
        .bytes()
        .rev()
        .map(|base| match base {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => 'N',
        })
        .collect()
}

/// The fewest differences with which `sequence` lies anywhere in
/// `genome`, as written.
fn fewest_differences(sequence: &str, genome: &str) -> usize {
    let sequence = sequence.as_bytes();
    let mut column: Vec<usize> = (0..=sequence.len()).collect();
    let mut fewest = sequence.len();
    for base in genome.bytes() {
        let mut diagonal = column[0];
        column[0] = 0;
        for i in 1..=sequence.len() {
            let above = column[i];
            let pair = diagonal + usize::from(sequence[i - 1] != base);
            column[i] = pair.min(above + 1).min(column[i - 1] + 1);
            diagonal = above;
        }
        fewest = fewest.min(column[sequence.len()]);
    }
    fewest
}

/// The numbers of `=`, `X`, `I` and `D` of a CIGAR.
fn letters_of(cigar: &str) -> [usize; 4] {
    let mut found = [0; 4];
    let mut run = 0;
    for c in cigar.chars() {
        match c.to_digit(10) {
            Some(digit) => run = run * 10 + digit as usize,
            None => {
                found["=XID".find(c).unwrap()] += run;
                run = 0;
            }
        }
    }
    found
}

fn genome(dir: &Path, genome: &str, output: &str, more: &[&str]) -> String {
    let mut arguments = vec![
        "search",
        "genome",
        "candidates.tsv",
        output,
        genome,
        "--no-plot",
        "--again",
    ];
    arguments.extend(more);
    printed(&run(dir, &arguments))
}

const PLACE: [&str; 5] = [
    "allele_name",
    "genome_chromosome",
    "genome_record",
    "genome_start",
    "genome_distance",
];

const OTHER_PLACE: [&str; 3] = [
    "genome_other_chromosome",
    "genome_other_position",
    "genome_other_distance",
];

#[test]
fn an_alternate_locus_of_ensembl_belongs_to_its_chromosome() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0022_E45E_0022);
    let candidate = rng.sequence(296);
    write_candidates(&dir.path().join("candidates.tsv"), &[("new", &candidate)]);
    let near = substituted(&candidate, &[20, 200]);
    let primary = record_with(&mut rng, 9_000, 3_000, &near);
    let other = rng.sequence(9_000);
    let alternate = record_with(&mut rng, 9_000, 3_000, &candidate);
    let scaffold = rng.sequence(5_000);
    write_genome(
        &dir.path().join("ensembl.fa"),
        &[
            ("14 dna:chromosome chromosome:GRCh38:14:1:107043718:1 REF", &primary),
            ("15 dna:chromosome chromosome:GRCh38:15:1:101991189:1 REF", &other),
            (
                "CHR_HSCHR14_3_CTG1 dna:chromosome chromosome:GRCh38:CHR_HSCHR14_3_CTG1:1:107043718:1 HAP",
                &alternate,
            ),
            ("KI270728.1 dna:scaffold scaffold:GRCh38:KI270728.1:1:1872759:1 REF", &scaffold),
        ],
    );
    let said = genome(
        dir.path(),
        "ensembl.fa",
        "found.tsv",
        &["--chromosome", "14"],
    );
    assert!(
        said.contains("4 genome records searched, 2 of them of chromosome 14"),
        "{said}"
    );
    assert!(
        said.contains("1 of them lie on chromosome 14 and are kept"),
        "{said}"
    );
    let found = table(dir.path().join("found.tsv.gz"));
    assert_eq!(
        rows(&found, &PLACE),
        texts(&[&["new", "14", "CHR_HSCHR14_3_CTG1", "3001", "0"]])
    );
    // No other chromosome holds it: the place on the primary record is
    // of the same chromosome.
    assert_eq!(rows(&found, &OTHER_PLACE), texts(&[&["", "", ""]]));
    assert_eq!(table(dir.path().join("found.tsv.discarded.tsv")).nrows(), 0);
}

#[test]
fn a_chromosome_asked_for_is_that_chromosome_and_no_other() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0022_D06D_0022);
    let candidate = rng.sequence(296);
    write_candidates(&dir.path().join("candidates.tsv"), &[("new", &candidate)]);
    // A genome with more chromosomes than the human one: the candidate
    // lies unchanged on chromosome 30, and with three other bases on 26.
    let near = substituted(&candidate, &[20, 100, 200]);
    let on_26 = record_with(&mut rng, 9_000, 3_000, &near);
    let on_30 = record_with(&mut rng, 9_000, 3_000, &candidate);
    let on_8 = rng.sequence(9_000);
    write_genome(
        &dir.path().join("dog.fa"),
        &[("chr26", &on_26), ("chr30", &on_30), ("chr8", &on_8)],
    );
    let said = genome(dir.path(), "dog.fa", "found.tsv", &["--chromosome", "26"]);
    assert!(
        said.contains("3 genome records searched, 1 of them of chromosome 26"),
        "{said}"
    );
    assert!(said.contains("Nearest place by chromosome 30: 1"), "{said}");
    assert!(
        said.contains("0 of them lie on chromosome 26 and are kept"),
        "{said}"
    );
    assert_eq!(table(dir.path().join("found.tsv.gz")).nrows(), 0);
    let discarded = table(dir.path().join("found.tsv.discarded.tsv"));
    assert_eq!(
        rows(&discarded, &PLACE),
        texts(&[&["new", "30", "chr30", "3001", "0"]])
    );
    assert_eq!(
        rows(&discarded, &OTHER_PLACE),
        texts(&[&["26", "chr26:3001", "3"]])
    );
    // Asked for chromosome 30, it is kept.
    genome(
        dir.path(),
        "dog.fa",
        "thirty.tsv",
        &["--chromosome", "chr30"],
    );
    assert_eq!(table(dir.path().join("thirty.tsv.gz")).nrows(), 1);
}

#[test]
fn a_chromosome_the_genome_does_not_have_is_refused_with_those_it_has() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0022_0041_0022);
    let candidate = rng.sequence(296);
    write_candidates(&dir.path().join("candidates.tsv"), &[("new", &candidate)]);
    let on_14 = record_with(&mut rng, 9_000, 3_000, &candidate);
    let (on_15, on_2, unplaced) = (
        rng.sequence(9_000),
        rng.sequence(9_000),
        rng.sequence(5_000),
    );
    write_genome(
        &dir.path().join("genome.fa"),
        &[
            ("chr15", &on_15),
            ("chr14", &on_14),
            ("chrUn_KI270728v1", &unplaced),
            ("chr2", &on_2),
        ],
    );
    // 41 for 14.
    let refused = failed(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "found.tsv",
            "genome.fa",
            "--no-plot",
            "--chromosome",
            "41",
        ],
    );
    assert!(
        refused.contains("No record of the genome belongs to chromosome 41"),
        "{refused}"
    );
    assert!(
        refused.contains(
            "It has the chromosomes 2, 14, 15, and 1 record that belongs to no chromosome"
        ),
        "{refused}"
    );
    assert!(refused.contains("Check --chromosome"), "{refused}");
    assert!(!dir.path().join("found.tsv.gz").exists());

    // A pattern that leaves out every record of the chromosome.
    let refused = failed(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "found.tsv",
            "genome.fa",
            "--no-plot",
            "--chromosome",
            "14",
            "--header-pattern",
            "Primary Assembly",
        ],
    );
    assert!(
        refused.contains("--header-pattern leaves out all 1 records of that chromosome"),
        "{refused}"
    );
}

#[test]
fn exactly_the_share_of_differences_that_is_allowed_counts() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0018_0018_0018);
    // Twenty of a hundred bases differ, one in five: every third from
    // the 37th on. No other alignment has fewer differences.
    let changed: Vec<usize> = (0..20).map(|k| 36 + 3 * k).collect();
    let (candidate, record) = loop {
        let candidate = rng.sequence(100);
        let in_genome = substituted(&candidate, &changed);
        let record = record_with(&mut rng, 2_500, 1_000, &in_genome);
        let turned = reverse_complement(&candidate);
        if fewest_differences(&candidate, &record) == 20
            && fewest_differences(&turned, &record) >= 20
        {
            break (candidate, record);
        }
    };
    write_candidates(&dir.path().join("candidates.tsv"), &[("far", &candidate)]);
    write_genome(&dir.path().join("genome.fa"), &[("chr1", &record)]);
    genome(dir.path(), "genome.fa", "found.tsv", &["-i", "0.8"]);
    let found = table(dir.path().join("found.tsv.gz"));
    assert_eq!(
        rows(&found, &PLACE),
        texts(&[&["far", "1", "chr1", "1001", "20"]])
    );
    assert_eq!(
        letters_of(&column(&found, "genome_cigar")[0]),
        [80, 20, 0, 0]
    );
    // One difference fewer allowed, and the place does not count.
    genome(dir.path(), "genome.fa", "strict.tsv", &["-i", "0.81"]);
    let strict = table(dir.path().join("strict.tsv.gz"));
    assert_eq!(rows(&strict, &PLACE), texts(&[&["far", "", "", "", ""]]));
}

#[test]
fn the_nearest_place_of_a_short_candidate_is_found_by_one_shared_word() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0004_5EED_0004);
    // Sixty bases, as a J gene has. On chromosome 14 every tenth of the
    // first fifty differs; on chromosome 15 the first nine do.
    let candidate = rng.sequence(60);
    let near = substituted(&candidate, &[9, 19, 29, 39, 49]);
    let far = substituted(&candidate, &[0, 1, 2, 3, 4, 5, 6, 7, 8]);
    let on_14 = record_with(&mut rng, 8_000, 3_000, &near);
    let on_15 = record_with(&mut rng, 8_000, 3_000, &far);
    assert_eq!(fewest_differences(&candidate, &on_14), 5);
    assert!(fewest_differences(&candidate, &on_15) > 5);
    write_candidates(&dir.path().join("candidates.tsv"), &[("short", &candidate)]);
    write_genome(
        &dir.path().join("genome.fa"),
        &[("chr14", &on_14), ("chr15", &on_15)],
    );
    genome(
        dir.path(),
        "genome.fa",
        "found.tsv",
        &["--chromosome", "14"],
    );
    let found = table(dir.path().join("found.tsv.gz"));
    assert_eq!(
        rows(&found, &PLACE),
        texts(&[&["short", "14", "chr14", "3001", "5"]])
    );
    assert_eq!(column(&found, "genome_cigar"), ["9=1X9=1X9=1X9=1X9=1X10="]);
    assert_eq!(column(&found, "genome_other_chromosome"), ["15"]);
}

#[test]
fn a_repeat_behind_a_candidate_does_not_hide_its_place() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00CA_CACA_0001);
    // The candidate ends in twenty CA; the genome goes on with 150 more.
    let candidate = format!("{}{}", rng.sequence(200), "CA".repeat(20));
    let record = format!(
        "{}{candidate}{}{}",
        rng.sequence(3_000),
        "CA".repeat(150),
        rng.sequence(3_000)
    );
    write_candidates(
        &dir.path().join("candidates.tsv"),
        &[("repeat", &candidate)],
    );
    write_genome(&dir.path().join("genome.fa"), &[("chr1", &record)]);
    genome(dir.path(), "genome.fa", "found.tsv", &[]);
    let found = table(dir.path().join("found.tsv.gz"));
    let names = [
        "genome_record",
        "genome_start",
        "genome_end",
        "genome_strand",
        "genome_distance",
        "genome_cigar",
    ];
    assert_eq!(
        rows(&found, &names),
        texts(&[&["chr1", "3001", "3240", "+", "0", "240="]])
    );
}

#[test]
fn the_alignment_of_a_place_shows_as_many_differences_as_its_distance() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00C1_6A40_0001);
    // Candidates of several lengths, each in the genome with bases
    // changed, missing and added, on either strand.
    let mut candidates: Vec<(String, String)> = Vec::new();
    let mut records: Vec<(String, String)> = Vec::new();
    for number in 0..40 {
        let length = [120, 200, 296, 320][rng.below(4)];
        let candidate = rng.sequence(length);
        let mut in_genome = candidate.clone().into_bytes();
        for _ in 0..length / 12 {
            let at = rng.below(in_genome.len());
            match rng.below(5) {
                0 => in_genome.insert(at, b"ACGT"[rng.below(4)]),
                1 => {
                    in_genome.remove(at);
                }
                _ => in_genome[at] = b"ACGT"[rng.below(4)],
            }
        }
        let mut in_genome = String::from_utf8(in_genome).unwrap();
        if number % 2 == 1 {
            in_genome = reverse_complement(&in_genome);
        }
        records.push((
            format!("chr{}", number + 1),
            record_with(&mut rng, 3_000, 1_000, &in_genome),
        ));
        candidates.push((format!("candidate{number}"), candidate));
    }
    let named: Vec<(&str, &str)> = candidates
        .iter()
        .map(|(name, sequence)| (name.as_str(), sequence.as_str()))
        .collect();
    write_candidates(&dir.path().join("candidates.tsv"), &named);
    let named: Vec<(&str, &str)> = records
        .iter()
        .map(|(name, bases)| (name.as_str(), bases.as_str()))
        .collect();
    write_genome(&dir.path().join("genome.fa"), &named);
    genome(dir.path(), "genome.fa", "found.tsv", &[]);
    let found = table(dir.path().join("found.tsv.gz"));
    assert_eq!(found.nrows(), 40);
    let of = |name: &str| column(&found, name);
    for row in 0..40 {
        let (name, candidate) = &candidates[row];
        assert_eq!(&of("allele_name")[row], name);
        let distance: usize = of("genome_distance")[row].parse().unwrap();
        let on_genome = &of("genome_sequence")[row];
        let [equal, different, only_candidate, only_genome] = letters_of(&of("genome_cigar")[row]);
        assert_eq!(different + only_candidate + only_genome, distance, "{name}");
        assert_eq!(
            equal + different + only_candidate,
            candidate.len(),
            "{name}"
        );
        assert_eq!(equal + different + only_genome, on_genome.len(), "{name}");
        // The distance is the fewest differences there are, and the
        // bases written are those of the genome at the place.
        let whole = &records[row].1;
        let fewest = fewest_differences(candidate, whole)
            .min(fewest_differences(&reverse_complement(candidate), whole));
        assert_eq!(distance, fewest, "{name}");
        let start: usize = of("genome_start")[row].parse().unwrap();
        let end: usize = of("genome_end")[row].parse().unwrap();
        let there = &whole[start - 1..end];
        if of("genome_strand")[row] == "-" {
            assert_eq!(on_genome, &reverse_complement(there), "{name}");
        } else {
            assert_eq!(on_genome, there, "{name}");
        }
        assert_eq!(of("genome_record")[row], format!("chr{}", row + 1));
    }
}

#[test]
fn equally_near_places_are_told_apart_by_the_names_of_the_records() {
    let mut rng = Generator(0x0071_E071_E001);
    let candidate = rng.sequence(296);
    // The candidate lies unchanged on the chromosome and on an alternate
    // locus of it, and on another chromosome too.
    let primary = record_with(&mut rng, 9_000, 3_000, &candidate);
    let alternate = record_with(&mut rng, 9_000, 5_000, &candidate);
    let elsewhere = record_with(&mut rng, 9_000, 1_000, &candidate);
    let records = [
        ("chr14", primary.as_str()),
        ("chr14_KI270846v1_alt", alternate.as_str()),
        ("chr15", elsewhere.as_str()),
    ];
    let mut tables = Vec::new();
    for order in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
        let dir = tempfile::tempdir().unwrap();
        write_candidates(&dir.path().join("candidates.tsv"), &[("new", &candidate)]);
        let ordered: Vec<(&str, &str)> = order.iter().map(|&at| records[at]).collect();
        write_genome(&dir.path().join("genome.fa"), &ordered);
        let said = genome(dir.path(), "genome.fa", "found.tsv", &[]);
        assert!(
            said.contains("1 candidates have an equally near place on another chromosome"),
            "{said}"
        );
        tables.push(sorted_rows(&table(dir.path().join("found.tsv.gz"))));
        let found = table(dir.path().join("found.tsv.gz"));
        assert_eq!(
            rows(&found, &PLACE),
            texts(&[&["new", "14", "chr14", "3001", "0"]])
        );
        assert_eq!(
            rows(&found, &OTHER_PLACE),
            texts(&[&["15", "chr15:1001", "0"]])
        );
    }
    assert_eq!(tables[0], tables[1]);
    assert_eq!(tables[0], tables[2]);
}

#[test]
fn a_letter_of_a_candidate_that_was_not_read_is_no_difference_in_the_genome() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0005_6E40_0005);
    let mut candidate = rng.sequence(150).into_bytes();
    candidate[70] = b'N';
    let candidate = String::from_utf8(candidate).unwrap();
    // The genome holds the same letters, the N too: the N says nothing.
    let record = record_with(&mut rng, 5_000, 2_000, &candidate);
    write_candidates(
        &dir.path().join("candidates.tsv"),
        &[("unread", &candidate)],
    );
    write_genome(&dir.path().join("genome.fa"), &[("chr1", &record)]);
    let said = genome(dir.path(), "genome.fa", "found.tsv", &[]);
    assert!(
        said.contains("1 of 1 candidates hold a letter other than A, C, G and T"),
        "{said}"
    );
    let found = table(dir.path().join("found.tsv.gz"));
    assert_eq!(
        rows(&found, &["genome_start", "genome_distance", "genome_cigar"]),
        texts(&[&["2001", "0", "70=1M79="]])
    );
}
