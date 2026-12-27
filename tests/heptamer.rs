//! `search heptamer` from the command line: what it reports as a new
//! sequence and where it ends one, sequences with a letter that is no
//! base, and the list of heptamers it is given.
//!
//! The reads and databases are made up here, from fixed seeds.

use std::path::Path;

mod common;

use common::*;

#[test]
fn a_database_allele_is_not_reported_a_second_time_as_a_new_sequence() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0003_4E97_0003);
    let first = without_heptamer(&mut rng, 100);
    // The second allele differs in one of the last eight bases, which
    // are not looked for: both are found in a read of either.
    let second = substitute(&first, 95);
    let before = without_heptamer(&mut rng, 30);
    let after = without_heptamer(&mut rng, 30);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("IGHV1-1*01", &first), ("IGHV1-1*02", &second)],
    );
    let mut reads = copies(1, "D01", &format!("{before}{second}{HEPTAMER}{after}"), 20);
    reads.extend(copies(
        2,
        "D02",
        &format!("{before}{first}{HEPTAMER}{after}"),
        20,
    ));
    reads.extend(copies(
        2,
        "D02",
        &format!("{before}{second}{HEPTAMER}{after}"),
        20,
    ));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let (found, _) = heptamer(dir.path(), &[]);
    let names = [
        "donor",
        "allele_name",
        "nearest_allele",
        "db_distance",
        "count",
        "gene_count",
    ];
    assert_eq!(
        rows(&found, &names),
        texts(&[
            &["D01", "IGHV1-1*02", "IGHV1-1*02", "0", "20", "20"],
            &["D02", "IGHV1-1*01", "IGHV1-1*01", "0", "20", "40"],
            &["D02", "IGHV1-1*02", "IGHV1-1*02", "0", "20", "40"],
        ])
    );
    assert_eq!(
        column(&found, "sequence"),
        [second.clone(), first.clone(), second.clone()]
    );
    // The table of reads holds every read once.
    assert_eq!(table(dir.path().join("hits.tsv.gz")).nrows(), 60);
}

#[test]
fn an_allele_is_never_reported_cut_short_for_want_of_a_heptamer() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0021_0021_0021);
    let first = without_heptamer(&mut rng, 80);
    let second = without_heptamer(&mut rng, 80);
    let before = without_heptamer(&mut rng, 30);
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("IGHV1-1*01", &first), ("IGHV2-2*01", &second)],
    );
    let mut far = |length: usize| without_heptamer(&mut rng, length);
    let mut reads = Vec::new();
    // The allele before a listed heptamer.
    reads.extend(copies(
        1,
        "D01",
        &format!("{before}{first}CACAGTG{}", far(30)),
        20,
    ));
    // The read ends with the allele.
    reads.extend(copies(1, "D01", &format!("{before}{second}"), 20));
    // A heptamer that differs in two bases from every one listed.
    reads.extend(copies(
        2,
        "D02",
        &format!("{before}{first}CTCAGTC{}", far(30)),
        20,
    ));
    // A heptamer that differs in one base, and a listed one further on.
    let between = far(25);
    let read = format!("{before}{first}CACTGTG{between}CACAGTG{}", far(10));
    reads.extend(copies(3, "D03", &read, 20));
    write_reads(&dir.path().join("reads.tsv"), &reads);

    let names = [
        "donor",
        "allele_name",
        "db_distance",
        "count",
        "heptamer",
        "sequence",
    ];
    let expected = texts(&[
        &["D01", "IGHV1-1*01", "0", "20", "CACAGTG", &first],
        &["D01", "IGHV2-2*01", "0", "20", "", &second],
        &["D02", "IGHV1-1*01", "0", "20", "", &first],
        &["D03", "IGHV1-1*01", "0", "20", "CACTGTG", &first],
    ]);
    let (found, _) = heptamer(dir.path(), &[]);
    assert_eq!(rows(&found, &names), expected);
    // With the first bases ignored the whole allele is reported all the
    // same, and they are not counted as differences.
    let (found, _) = heptamer(dir.path(), &["--ignore-start", "3"]);
    assert_eq!(rows(&found, &names), expected);
}

#[test]
fn a_sequence_with_a_letter_other_than_a_base_is_not_reported_by_the_heptamer_search() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0005_4E97_0005);
    let allele = without_heptamer(&mut rng, 80);
    let before = without_heptamer(&mut rng, 30);
    let after = without_heptamer(&mut rng, 30);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    // In five reads a base of the end, which is taken from the read, was
    // not read.
    let mut unread = allele.clone().into_bytes();
    unread[76] = b'N';
    let unread = String::from_utf8(unread).unwrap();
    let mut reads = copies(1, "D01", &format!("{before}{allele}{HEPTAMER}{after}"), 20);
    reads.extend(copies(
        1,
        "D01",
        &format!("{before}{unread}{HEPTAMER}{after}"),
        5,
    ));
    write_reads(&dir.path().join("reads.tsv"), &reads);
    let (found, said) = heptamer(dir.path(), &[]);
    assert_eq!(
        rows(&found, &["allele_name", "count", "sequence"]),
        texts(&[&["IGHV1-1*01", "20", &allele]])
    );
    assert!(
        said.contains("5 reads are not counted for a sequence, because its bases up to the heptamer hold a letter other than A, C, G and T"),
        "{said}"
    );
}

#[test]
fn a_heptamer_of_the_list_that_is_not_seven_bases_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0007_0007_0007);
    let allele = without_heptamer(&mut rng, 80);
    write_fasta(&dir.path().join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    write_reads(
        &dir.path().join("reads.tsv"),
        &copies(1, "D01", &format!("{allele}{HEPTAMER}"), 3),
    );
    std::fs::write(
        dir.path().join("list.json"),
        r#"{"IGHV": ["CACAGTG", "CACAG"]}"#,
    )
    .unwrap();
    let refused = failed(
        dir.path(),
        &[
            "search",
            "heptamer",
            "reads.tsv",
            "db.fasta",
            "hits.tsv",
            "summary.tsv",
            "--no-plot",
            "-j",
            "list.json",
        ],
    );
    assert!(refused.contains("list.json"), "{refused}");
    assert!(
        refused.contains("the heptamer 'CACAG' of IGHV is not 7 bases long"),
        "{refused}"
    );
}

/// The database of one allele of 100 bases, and `count` reads of what is
/// put behind its first `kept` bases.
fn reads_of_one_allele(dir: &Path, rng: &mut Generator, kept: usize, behind: &str) -> String {
    let allele = without_heptamer(rng, 100);
    let before = without_heptamer(rng, 30);
    write_fasta(&dir.join("db.fasta"), &[("IGHV1-1*01", &allele)]);
    write_reads(
        &dir.join("reads.tsv"),
        &copies(
            1,
            "D01",
            &format!("{before}{}{behind}", &allele[..kept]),
            20,
        ),
    );
    allele
}

const END: [&str; 4] = ["allele_name", "db_distance", "heptamer", "sequence"];

#[test]
fn a_heptamer_far_behind_an_allele_does_not_end_it() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0003_FA40_0003);
    // The heptamer of the allele differs in two bases from every listed
    // one, and 59 bases on stands a listed one by chance.
    let behind = format!(
        "CTCAGTC{}CACAGTG{}",
        without_heptamer(&mut rng, 52),
        without_heptamer(&mut rng, 20)
    );
    let allele = reads_of_one_allele(dir.path(), &mut rng, 100, &behind);
    let (found, _) = heptamer(dir.path(), &[]);
    assert_eq!(
        rows(&found, &END),
        texts(&[&["IGHV1-1*01", "0", "", &allele]])
    );
    // The last bases are not those of the database either: the read does
    // not say where the allele ends, and seven bases like a heptamer far
    // behind it do not say so.
    for far in ["CACAGTG", "CACTGTG"] {
        let behind = format!("{}{far}TTTTTTTT", without_heptamer(&mut rng, 60));
        reads_of_one_allele(dir.path(), &mut rng, 92, &behind);
        let (found, said) = heptamer(dir.path(), &[]);
        assert_eq!(found.nrows(), 0, "{far}");
        assert!(
            said.contains("20 reads hold an allele without saying where it ends"),
            "{said}"
        );
    }
}

#[test]
fn an_allele_up_to_nineteen_bases_longer_than_in_the_database_is_seen() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0003_1019_0003);
    for longer in [1, 2, 12, 19] {
        let more = without_heptamer(&mut rng, longer);
        let behind = format!("{more}CACAGTG{}", without_heptamer(&mut rng, 20));
        let allele = reads_of_one_allele(dir.path(), &mut rng, 100, &behind);
        let (found, _) = heptamer(dir.path(), &[]);
        assert_eq!(
            column(&found, "sequence"),
            [format!("{allele}{more}")],
            "{longer}"
        );
        assert_eq!(column(&found, "db_distance"), [longer.to_string()]);
        assert_eq!(column(&found, "heptamer"), ["CACAGTG"]);
    }
    // One base further out it is no longer taken for the heptamer of the
    // allele, which the read holds unchanged.
    let more = without_heptamer(&mut rng, 20);
    let behind = format!("{more}CACAGTG{}", without_heptamer(&mut rng, 20));
    let allele = reads_of_one_allele(dir.path(), &mut rng, 100, &behind);
    let (found, _) = heptamer(dir.path(), &[]);
    assert_eq!(
        rows(&found, &END),
        texts(&[&["IGHV1-1*01", "0", "", &allele]])
    );
}

#[test]
fn of_two_heptamers_that_overlap_the_one_nearer_to_the_list_ends_the_allele() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0004_CACA_0004);
    // Two bases more than the database has, then a listed heptamer. With
    // CA for them, seven bases one difference from a listed heptamer
    // (CACACAG) stand where the database has the end.
    for more in ["CA", "TG"] {
        let behind = format!("{more}CACAGTG{}", without_heptamer(&mut rng, 30));
        let allele = reads_of_one_allele(dir.path(), &mut rng, 100, &behind);
        let (found, _) = heptamer(dir.path(), &[]);
        assert_eq!(
            column(&found, "sequence"),
            [format!("{allele}{more}")],
            "{more}"
        );
        assert_eq!(
            rows(&found, &["db_distance", "heptamer"]),
            texts(&[&["2", "CACAGTG"]])
        );
    }
}

#[test]
fn a_search_that_reports_nothing_writes_tables_with_all_their_columns() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x0008_E3B7_0008);
    let behind = format!("CACAGTG{}", without_heptamer(&mut rng, 30));
    reads_of_one_allele(dir.path(), &mut rng, 100, &behind);
    let (found, _) = heptamer(dir.path(), &[]);
    let hits = table(dir.path().join("hits.tsv.gz"));
    assert_eq!((found.nrows(), hits.nrows()), (1, 20));

    // Nothing above the thresholds.
    let (none, said) = heptamer(dir.path(), &["--min-count", "21"]);
    assert_eq!(none.nrows(), 0);
    assert_eq!(none.names(), found.names());
    assert!(
        said.contains("none of those found reaches the thresholds"),
        "{said}"
    );

    // No allele in any read.
    write_fasta(
        &dir.path().join("db.fasta"),
        &[("IGHV1-1*01", &rng.sequence(100))],
    );
    let (none, said) = heptamer(dir.path(), &[]);
    assert_eq!(none.nrows(), 0);
    assert_eq!(none.names(), found.names());
    assert!(
        said.contains("no read holds an allele of db.fasta and says where it ends"),
        "{said}"
    );
    let no_hits = table(dir.path().join("hits.tsv.gz"));
    assert_eq!(no_hits.nrows(), 0);
    assert_eq!(no_hits.names(), hits.names());
}
