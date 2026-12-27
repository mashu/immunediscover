//! `discover dgenes` from the command line: how a run ends that cannot
//! learn, or that finds nothing, and what it says of reads with unread
//! bases.

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use common::*;

/// Four known D alleles, each with its two signals: gene, nonamer,
/// spacer and heptamer before it, heptamer, spacer and nonamer after it.
const KNOWN: [(&str, [&str; 7]); 4] = [
    (
        "IGHD1-1*01",
        [
            "GGTACAACTGGAACGAC",
            "GGTTTTTGT",
            "CGCGCCACACGC",
            "CACTGTG",
            "CACAGTG",
            "AATACAGATACA",
            "TCAAAATCC",
        ],
    ),
    (
        "IGHD3-3*01",
        [
            "GTATTACGATTTTTGGAGTGGTTATTATACC",
            "TTTTTTTGG",
            "AGTAGGGCGAAT",
            "CATGGTG",
            "CACAGTG",
            "GTGTATGTTGCC",
            "ACAAAAACC",
        ],
    ),
    (
        "IGHD4-23*01",
        [
            "TGACTACGGTGGTAACTCC",
            "GGTTTTTGT",
            "TCCAGCGCTAGT",
            "CACTGTG",
            "CACAGTG",
            "TATCGTCGTAAT",
            "ACAAAAACC",
        ],
    ),
    (
        "IGHD6-13*01",
        [
            "GGGTATAGCAGCAGCTGGTAC",
            "GGTTTTTGT",
            "ACAGGTAGTCGA",
            "CACTGTG",
            "CACAGTG",
            "GTCGCACACGAG",
            "ACAAATACC",
        ],
    ),
];

/// A new D gene, read between the signals of IGHD6-13.
const NEW: &str = "GGGTATAGCTGCAGCAGGTAC";

/// A read of known allele `at` of [`KNOWN`], with `gene` between its
/// signals, and 40 random bases on either side.
fn read_of(at: usize, gene: Option<&str>) -> String {
    let mut rng = Generator(0x5EED + at as u64);
    let (left, right) = (rng.sequence(40), rng.sequence(40));
    let [known, n1, s1, h1, h2, s2, n2] = KNOWN[at].1;
    format!(
        "{left}{n1}{s1}{h1}{}{h2}{s2}{n2}{right}",
        gene.unwrap_or(known)
    )
}

/// Six donors with `copies` reads of each known allele; the last also
/// with 30 copies of `extra`.
fn write_plate(dir: &Path, copies: usize, extra: Option<&str>) {
    let mut text = String::from("well\tdonor\tname\tgenomic_sequence\n");
    let mut number = 0;
    let mut add = |donor: usize, read: &str| {
        number += 1;
        let _ = writeln!(text, "{donor}\tD{donor}\tread{number}\t{read}");
    };
    for donor in 1..=6 {
        for at in 0..KNOWN.len() {
            for _ in 0..copies {
                add(donor, &read_of(at, None));
            }
        }
    }
    if let Some(extra) = extra {
        for _ in 0..30 {
            add(6, extra);
        }
    }
    std::fs::write(dir.join("reads.tsv"), text).unwrap();
    let fasta: String = KNOWN
        .iter()
        .map(|(name, parts)| format!(">{name}\n{}\n", parts[0]))
        .collect();
    std::fs::write(dir.join("IGHD.fasta"), fasta).unwrap();
}

#[test]
fn known_alleles_with_too_few_reads_to_learn_from_end_the_run_with_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write_plate(at, 5, None);
    // Before: "No exact D matches" as a warning, exit 0, no table, and a
    // record of the run that made the next run say its results were
    // there.
    for _ in 0..2 {
        let said = failed(
            at,
            &[
                "discover",
                "dgenes",
                "reads.tsv",
                "IGHD.fasta",
                "d.tsv",
                "--no-plot",
            ],
        );
        assert!(
            said.contains(
                "The model learns the signals of D genes from the known D alleles of IGHD.fasta that lie in a well in at least --train-min-count (10) reads with the same signals, and the most is 5"
            ),
            "{said}"
        );
        assert!(
            said.contains("lower --train-min-count to 5 or less, or give more reads"),
            "{said}"
        );
        assert!(!said.contains("No exact D matches"), "{said}");
        for name in ["d.tsv.gz", "d.tsv.model.tsv", "d.tsv.run.tsv"] {
            assert!(!at.join(name).exists(), "{name}");
        }
    }
    // With a count the alleles reach, it learns and reports them.
    let said = printed(&run(
        at,
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "IGHD.fasta",
            "d.tsv",
            "--no-plot",
            "--train-min-count",
            "5",
            "--min-count",
            "5",
        ],
    ));
    assert!(
        said.contains("to learn from those with at least --train-min-count (5) reads"),
        "{said}"
    );
    assert_eq!(table(at.join("d.tsv.gz")).nrows(), 24);
}

#[test]
fn a_run_that_finds_no_d_gene_writes_the_header_of_its_table_and_says_so() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    write_plate(at, 30, None);
    run(
        at,
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "IGHD.fasta",
            "all.tsv",
            "--no-plot",
        ],
    );
    let all = table(at.join("all.tsv.gz"));
    assert_eq!(all.nrows(), 24);
    // No read reaches the signals asked for, or no sequence the reads
    // asked for. Before, a run in which no read was kept warned "No D
    // segments detected" and wrote no table.
    for (option, value, out) in [
        ("--min-signal-log-odds", "1000", "none.tsv"),
        ("--min-count", "1000", "few.tsv"),
    ] {
        let said = printed(&run(
            at,
            &[
                "discover",
                "dgenes",
                "reads.tsv",
                "IGHD.fasta",
                out,
                "--no-plot",
                option,
                value,
            ],
        ));
        assert!(
            said.contains(
                "No D gene was found in the reads that passes the thresholds: the table has its header and no rows"
            ),
            "{said}"
        );
        let empty = table(at.join(format!("{out}.gz")));
        assert_eq!(empty.nrows(), 0, "{option}");
        assert_eq!(empty.names(), all.names(), "{option}");
    }
}

#[test]
fn reads_with_an_unread_base_in_a_signal_in_which_no_gene_was_found_are_counted() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // 30 reads of a new D gene with one base not read in the spacer
    // before it, or in the one after it. They show no D gene, as the
    // guide says, and the command says in how many reads none was found.
    // Before, it said nothing of them: they were left out by a threshold
    // after a place had been found for a gene. And with the N after the
    // gene, the signal there still counted, and the reads could be taken
    // for a gene that is not there.
    let whole = read_of(3, Some(NEW));
    let before = 40 + 9 + 5;
    let after = 40 + 28 + NEW.len() + 7 + 5;
    for place in [before, after] {
        let unread = format!("{}N{}", &whole[..place], &whole[place + 1..]);
        write_plate(at, 30, Some(&unread));
        let said = printed(&run(
            at,
            &[
                "discover",
                "dgenes",
                "reads.tsv",
                "IGHD.fasta",
                "d.tsv",
                "--no-plot",
                "--again",
            ],
        ));
        assert!(
            said.contains(
                "In 30 reads that hold a letter other than A, C, G and T no D gene was found"
            ),
            "N at {place}: {said}"
        );
        // What is found is the four known alleles in every donor.
        let found = table(at.join("d.tsv.gz"));
        assert_eq!(found.nrows(), 24, "N at {place}");
        assert!(
            column(&found, "db_distance")
                .iter()
                .all(|distance| distance == "0"),
            "N at {place}"
        );
    }
    // With the signals whole the gene is found in them.
    write_plate(at, 30, Some(&whole));
    let said = printed(&run(
        at,
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "IGHD.fasta",
            "whole.tsv",
            "--no-plot",
        ],
    ));
    assert!(!said.contains("letter other than"), "{said}");
    let found = table(at.join("whole.tsv.gz"));
    let sequences = column(&found, "sequence");
    let counts = column(&found, "count");
    let new: Vec<&String> = (0..found.nrows())
        .filter(|&row| sequences[row] == NEW)
        .map(|row| &counts[row])
        .collect();
    assert_eq!(new, ["30"]);
}

#[test]
fn the_table_of_d_genes_does_not_depend_on_the_order_of_the_reads() {
    let before = "GGTTTTTGTACTGATCGATCACACTGTG";
    let after = "CACAGTGTTGACCGATGACACAAAAACC";
    // One base of the heptamer before the gene changed.
    let other_before = "GGTTTTTGTACTGATCGATCACATTGTG";
    let known = [
        ("IGHD1-1*01", "GGTATAGTGGGAGCTAC"),
        ("IGHD2-2*01", "AGGATATTGTAGTGGTGGTAGC"),
        ("IGHD3-3*01", "GTATTACTATGGTTCGGGGAGTTATTATAAC"),
    ];
    let mut reads: Vec<(usize, String, String)> = Vec::new();
    let read = |before: &str, gene: &str| {
        format!("TTTTTTCCCCCCGGGGGG{before}{gene}{after}AAACCCGGGTTTAAA")
    };
    for donor in 1..=12 {
        let name = format!("D{donor:02}");
        for (allele, gene) in known {
            if (donor, allele) == (1, "IGHD1-1*01") {
                // As many reads with one heptamer before it as with the
                // other.
                reads.extend(copies(donor, &name, &read(other_before, gene), 15));
                reads.extend(copies(donor, &name, &read(before, gene), 15));
            } else {
                reads.extend(copies(donor, &name, &read(before, gene), 30));
            }
        }
    }
    // Five reads in which a base of the gene was not read.
    reads.extend(copies(2, "D02", &read(before, "GGTATAGTNGGAGCTAC"), 5));

    let mut tables = Vec::new();
    for turned in [false, true] {
        let dir = tempfile::tempdir().unwrap();
        let database: Vec<(&str, &str)> = known.to_vec();
        write_fasta(&dir.path().join("d.fasta"), &database);
        let mut ordered = reads.clone();
        if turned {
            ordered.reverse();
        }
        write_reads(&dir.path().join("reads.tsv"), &ordered);
        let output = run(
            dir.path(),
            &[
                "discover",
                "dgenes",
                "reads.tsv",
                "d.fasta",
                "d.tsv",
                "--no-plot",
            ],
        );
        let said = printed(&output);
        assert!(
            said.contains(
                "In 5 reads that hold a letter other than A, C, G and T no D gene was found"
            ),
            "{said}"
        );
        let found = table(dir.path().join("d.tsv.gz"));
        assert_eq!(found.nrows(), 36);
        assert!(column(&found, "sequence")
            .iter()
            .all(|sequence| sequence.bytes().all(|base| b"ACGT".contains(&base))));
        // The rows as they stand in the file: their order is part of it.
        let names: Vec<&str> = found.names().iter().map(String::as_str).collect();
        tables.push(rows(&found, &names));
    }
    assert_eq!(tables[0], tables[1]);
}

/// The rows of `d.tsv.gz` of a run over `reads.tsv` and `IGHD.fasta`
/// with the usual settings, and what was said.
fn dgenes(at: &Path) -> (Vec<BTreeMap<String, String>>, String) {
    let said = quiet(
        at,
        &["discover", "dgenes", "reads.tsv", "IGHD.fasta", "d.tsv"],
    );
    (rows_of(&table(at.join("d.tsv.gz"))), said)
}

/// `gene` between its signals (nonamer, heptamer, heptamer, nonamer),
/// with made-up bases around them.
fn with_signals(number: u64, gene: &str, signals: [&str; 4]) -> String {
    with_spacers(number, gene, signals, [12, 12])
}

/// The same with spacers of so many bases before and after the gene.
fn with_spacers(
    number: u64,
    gene: &str,
    [n1, h1, h2, n2]: [&str; 4],
    [before, after]: [usize; 2],
) -> String {
    let mut rng = Generator(0xD6E1 + number);
    let mut random = |bases| rng.sequence(bases);
    let (left, s1, s2, right) = (random(40), random(before), random(after), random(40));
    format!("{left}{n1}{s1}{h1}{gene}{h2}{s2}{n2}{right}")
}

const USUAL_SIGNALS: [&str; 4] = ["GGTTTTTGT", "CACTGTG", "CACAGTG", "ACAAAAACC"];

/// A plate of so many donors with 12 reads of each of the known alleles
/// (as FASTA), all between the usual signals; the first donor also has
/// the reads in `extra`, each with its number.
fn write_donors(at: &Path, donors: usize, known: &[(&str, &str)], extra: &[(String, usize)]) {
    let mut reads = Vec::new();
    for donor in 1..=donors {
        let name = format!("D{donor}");
        for ((_, gene), number) in known.iter().zip(0..) {
            let read = with_signals(number, gene, USUAL_SIGNALS);
            reads.extend(copies(donor, &name, &read, 12));
        }
    }
    for (read, count) in extra {
        reads.extend(copies(1, "D1", read, *count));
    }
    write_reads(&at.join("reads.tsv"), &reads);
    write_fasta(&at.join("IGHD.fasta"), known);
}

/// Known D alleles of eight genes.
const EIGHT: [(&str, &str); 8] = [
    ("IGHD1-1*01", "GGTACAACTGGAACGAC"),
    ("IGHD2-2*01", "AGGATATTGTAGTAGTACCAGCTGCTATGCC"),
    ("IGHD3-3*01", "GTATTACGATTTTTGGAGTGGTTATTATACC"),
    ("IGHD4-23*01", "TGACTACGGTGGTAACTCC"),
    ("IGHD5-12*01", "GTGGATATAGTGGCTACGATTAC"),
    ("IGHD6-6*01", "GAGTATAGCAGCTCGTCC"),
    ("IGHD6-13*01", "GGGTATAGCAGCAGCTGGTAC"),
    ("IGHD7-27*01", "CTAACTGGGGA"),
];

/// A D gene that is unlike any of [`EIGHT`].
const UNKNOWN: &str = "GCTTACGGACCATTGCAAGCTGTA";

#[test]
fn a_new_gene_with_unusual_signals_is_found_however_many_donors_the_plate_has() {
    // The new gene has a base in four places of its signals that no
    // known gene has there. Before, every donor of the plate counted as
    // an example of what signals look like: on a plate of two donors the
    // reads fitted the model better than chance, on one of forty worse,
    // and the gene was gone.
    let signals = ["GGTTATTGT", "CACTGAG", "CACTGTG", "ACAAATACC"];
    let read = with_signals(100, UNKNOWN, signals);
    let mut found: Vec<(f64, String)> = Vec::new();
    for donors in [2, 40] {
        let dir = tempfile::tempdir().unwrap();
        write_donors(dir.path(), donors, &EIGHT, &[(read.clone(), 40)]);
        let (rows, _) = dgenes(dir.path());
        let of_new = rows_with(&rows, &[("sequence", UNKNOWN)]);
        assert_eq!(of_new.len(), 1, "{donors} donors");
        let model = rows_of(&table(dir.path().join("d.tsv.model.tsv")));
        found.push((
            number(of_new[0], "signal_log_odds"),
            model[0]["examples"].clone(),
        ));
    }
    let [(of_two, _), (of_forty, _)] = [&found[0], &found[1]];
    assert!((of_two - of_forty).abs() < 1e-9, "{of_two} {of_forty}");
    // The model was learned from eight genes.
    assert!(found.iter().all(|(_, examples)| examples == "8"));
}

#[test]
fn a_new_gene_is_not_held_against_the_reads_of_the_known_gene_it_is_least_unlike() {
    // The new gene has 45 reads in a donor in whom the known gene
    // nearest to it, ten bases away and more, has 250. Before, it was
    // held against those (`ratio` 0.18) and left out by the usual
    // --min-ratio of 0.2. A read of the known gene with one base wrong is
    // still held against the known gene.
    let dir = tempfile::tempdir().unwrap();
    let wrong = UNKNOWN.replacen("GCTTACG", "GCTTACC", 1);
    let mut extra = vec![
        (with_signals(100, UNKNOWN, USUAL_SIGNALS), 45),
        (with_signals(100, &wrong, USUAL_SIGNALS), 8),
    ];
    extra.extend((0..8).map(|at| {
        let known = EIGHT[at].1;
        (with_signals(at as u64, known, USUAL_SIGNALS), 250)
    }));
    write_donors(dir.path(), 1, &EIGHT, &extra);
    quiet(
        dir.path(),
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "IGHD.fasta",
            "all.tsv",
            "--min-count",
            "5",
            "--min-ratio",
            "0",
        ],
    );
    let all = rows_of(&table(dir.path().join("all.tsv.gz")));
    let ratio = |sequence: &str| number(row_with(&all, &[("sequence", sequence)]), "ratio");
    assert_eq!(ratio(UNKNOWN), 1.0);
    // A misread copy of the new gene is held against the new gene.
    assert!((ratio(&wrong) - 8.0 / 45.0).abs() < 1e-3);
    let (rows, _) = dgenes(dir.path());
    assert_eq!(rows_with(&rows, &[("sequence", UNKNOWN)]).len(), 1);
    assert_eq!(rows_with(&rows, &[("sequence", &wrong)]).len(), 0);
}

#[test]
fn known_genes_shorter_than_ten_bases_are_looked_for() {
    // The D genes of the T cell receptor delta chain. Before, genes of 10
    // to 70 bases were looked for, whatever the database held: the first
    // two were missing from the result, and nothing said so.
    let delta = [
        ("TRDD1*01", "GAAATAGT"),
        ("TRDD2*01", "CCTTCCTAC"),
        ("TRDD3*01", "ACTGGGGGATACG"),
    ];
    let dir = tempfile::tempdir().unwrap();
    write_donors(dir.path(), 3, &delta, &[]);
    let (rows, said) = dgenes(dir.path());
    for (name, gene) in delta {
        let found = rows_with(&rows, &[("allele_name", name), ("sequence", gene)]);
        assert_eq!(found.len(), 3, "{name}: {said}");
    }
    // Lengths that are given are kept to, and what they leave out is
    // said.
    let said = printed(&run(
        dir.path(),
        &[
            "discover",
            "dgenes",
            "reads.tsv",
            "IGHD.fasta",
            "ten.tsv",
            "--min-gene-length",
            "10",
        ],
    ));
    assert!(
        said.contains("2 known D alleles are shorter or longer"),
        "{said}"
    );
    let rows = rows_of(&table(dir.path().join("ten.tsv.gz")));
    assert!(rows.iter().all(|row| row["allele_name"] == "TRDD3*01"));
}

#[test]
fn a_spacer_of_23_bases_is_found_where_the_known_genes_show_one() {
    // Behind the D genes of the T cell receptor beta chain stand 23
    // bases between heptamer and nonamer. Before, 12 were looked for on
    // both sides: the nonamer reported was a piece of the spacer.
    let beta = [
        ("TRBD1*01", "GGGACAGGGGGC"),
        ("TRBD2*01", "GGGACTAGCGGGGGGG"),
    ];
    let dir = tempfile::tempdir().unwrap();
    let mut reads = Vec::new();
    for (well, donor) in [(1, "D1"), (2, "D2")] {
        for ((_, gene), number) in beta.iter().zip(0..) {
            let read = with_spacers(number, gene, USUAL_SIGNALS, [12, 23]);
            reads.extend(copies(well, donor, &read, 20));
        }
    }
    let unknown = with_spacers(100, UNKNOWN, USUAL_SIGNALS, [12, 23]);
    reads.extend(copies(1, "D1", &unknown, 20));
    write_reads(&dir.path().join("reads.tsv"), &reads);
    write_fasta(&dir.path().join("IGHD.fasta"), &beta);
    let (rows, said) = dgenes(dir.path());
    assert!(
        said.contains("to have a spacer of 12 bases before the gene and of 23 after it, as the reads of most known genes show"),
        "{said}"
    );
    assert_eq!(rows.len(), 5, "{said}");
    for row in &rows {
        assert_eq!(row["post_nonamer"], USUAL_SIGNALS[3], "{row:?}");
        assert_eq!(row["post_spacer"].len(), 23);
        assert_eq!(row["pre_spacer"].len(), 12);
    }
    let found: Vec<&str> = (rows_with(&rows, &[("donor", "D1")]).iter())
        .map(|row| row["sequence"].as_str())
        .collect();
    assert!(found.contains(&UNKNOWN) && found.contains(&beta[0].1) && found.contains(&beta[1].1));
}

#[test]
fn reads_that_end_before_the_nonamer_are_not_said_to_show_the_spacer() {
    // Reads of the T cell receptor beta chain with 30 bases behind the
    // gene. The nonamer begins 30 bases behind it: no read tells the 23
    // bases before it from 12. Before, the run said that the reads of most
    // known genes show 12.
    let beta = [
        ("TRBD1*01", "GGGACAGGGGGC"),
        ("TRBD2*01", "GGGACTAGCGGGGGGG"),
    ];
    let dir = tempfile::tempdir().unwrap();
    let mut reads = Vec::new();
    for ((_, gene), number) in beta.iter().zip(0..) {
        let read = with_spacers(number, gene, USUAL_SIGNALS, [12, 23]);
        // 40 random bases and the signal of 28 lie before the gene.
        let end = 40 + 28 + gene.len() + 30;
        reads.extend(copies(1, "D1", &read[..end], 20));
    }
    write_reads(&dir.path().join("reads.tsv"), &reads);
    write_fasta(&dir.path().join("IGHD.fasta"), &beta);
    let said = printed(&run(
        dir.path(),
        &["discover", "dgenes", "reads.tsv", "IGHD.fasta", "d.tsv"],
    ));
    assert!(
        said.contains("The reads do not show how long the spacer after the D genes is: no read holds the 39 bases after a known gene"),
        "{said}"
    );
    assert!(
        said.contains("a spacer of 12 bases before the gene and of 12 after it")
            && !said.contains("as the reads of most known genes show"),
        "{said}"
    );
    assert!(!said.contains("how long the spacer before"), "{said}");
}

#[test]
fn a_long_gene_is_reported_whole() {
    // Before, the bases of a read outside the signals and the gene
    // counted for nothing, so that a place with a short gene was better
    // than one with a long gene: a piece of the gene was reported,
    // between bases of the gene that were taken for a signal.
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x10_46);
    let long: Vec<String> = (0..12).map(|_| rng.sequence(60)).collect();
    let extra: Vec<(String, usize)> = (long.iter().zip(100..))
        .map(|(gene, number)| (with_signals(number, gene, USUAL_SIGNALS), 40))
        .collect();
    write_donors(dir.path(), 1, &EIGHT, &extra);
    let (rows, said) = dgenes(dir.path());
    assert_eq!(rows.len(), EIGHT.len() + long.len(), "{said}");
    for gene in &long {
        assert_eq!(rows_with(&rows, &[("sequence", gene)]).len(), 1);
    }
}

#[test]
fn a_read_with_the_signal_of_one_side_alone_shows_no_gene() {
    // Reads that begin within the gene, or go on into a J gene: one
    // signal is there, the usual one, and random bases for the other.
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x51DE);
    let extra: Vec<(String, usize)> = (0..20)
        .map(|at| {
            let [n1, h1, h2, n2] = USUAL_SIGNALS.map(str::to_string);
            let mut random = |bases: usize| rng.sequence(bases);
            let signals = if at % 2 == 0 {
                [n1, h1, random(7), random(9)]
            } else {
                [random(9), random(7), h2, n2]
            };
            let gene = random(24);
            let signals = [&signals[0], &signals[1], &signals[2], &signals[3]];
            (
                with_signals(100 + at, &gene, signals.map(String::as_str)),
                20,
            )
        })
        .collect();
    write_donors(dir.path(), 1, &EIGHT, &extra);
    let (rows, said) = dgenes(dir.path());
    let known: Vec<&str> = EIGHT.iter().map(|&(_, gene)| gene).collect();
    let made_up = (rows.iter())
        .filter(|row| !known.contains(&row["sequence"].as_str()))
        .count();
    assert_eq!(rows.len() - made_up, EIGHT.len());
    // Random bases look like a signal now and then.
    assert!(made_up <= 2, "{made_up} of 20: {said}");
}
