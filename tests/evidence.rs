//! The evidence columns from the command line: which columns
//! `--no-evidence` leaves out, and what a plate too small to say how deep
//! a well is gets instead of `copies`.
//!
//! The plate is the synthetic one of the end-to-end tests: twelve donors,
//! five genes, thirty reads for every copy.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;

use common::*;
use immunediscover::frame::Frame;

/// The names of the columns of a table.
fn names_of(dir: &Path, file: &str) -> BTreeSet<String> {
    table(dir.join(file))
        .names()
        .iter()
        .map(|name| name.to_string())
        .collect()
}

/// The text the help of `discover alleles` gives for an option, up to
/// the next option or heading.
fn help_of(option: &str) -> String {
    let dir = tempfile::tempdir().unwrap();
    let help = printed(&run(dir.path(), &["discover", "alleles", "--help"]));
    let mut lines = help.lines().skip_while(|line| line.trim() != option);
    lines.next();
    lines
        .take_while(|line| !line.trim().is_empty())
        .collect::<Vec<_>>()
        .join(" ")
}

/// The help names the columns `--no-evidence` leaves out, all of them and
/// no other. (It named eight, among them `db_distance`, which stays, and
/// `donors`, which no table has.)
#[test]
fn the_help_names_the_columns_that_no_evidence_leaves_out() {
    let (dir, _) = demultiplexed();
    let discover = |output: &str, more: &[&str]| {
        let mut arguments = vec![
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            output,
            "-g",
            "V",
            "--no-log",
            "--no-plot",
        ];
        arguments.extend(more);
        run(dir.path(), &arguments);
    };
    discover("with.tsv", &[]);
    discover("without.tsv", &["--no-evidence"]);
    let with = names_of(dir.path(), "with.tsv.gz");
    let without = names_of(dir.path(), "without.tsv.gz");
    assert!(without.is_subset(&with), "{without:?} {with:?}");
    let left_out: BTreeSet<String> = with.difference(&without).cloned().collect();
    assert_eq!(left_out.len(), 7, "{left_out:?}");

    let help = help_of("--no-evidence");
    let named: BTreeSet<String> = help
        .split_once('(')
        .and_then(|(_, rest)| rest.split_once(')'))
        .map(|(list, _)| {
            list.split(',')
                .map(|name| name.trim().to_string())
                .collect()
        })
        .unwrap_or_default();
    assert_eq!(named, left_out, "{help}");
    assert!(help.contains("seven"), "{help}");
}

/// Reads of two genes do not say how deep a well is: one copy of the one
/// and two of the other would be 1.41 and 2.83 copies. `copies` is left
/// empty in every row, and the run says why, once. (Every donor holds
/// two copies of each gene; the copies written were 1.41 or 2.83 where a
/// donor held one allele of a gene twice and the other beside a second
/// allele.)
#[test]
fn a_plate_with_two_genes_has_no_copies_and_says_why_once() {
    let (dir, plate) = demultiplexed();
    let mut database = String::new();
    for gene in &plate.genes[..2] {
        for (i, allele) in gene.alleles.iter().enumerate() {
            database.push_str(&format!(">{}*0{}\n{allele}\n", gene.name, i + 1));
        }
    }
    std::fs::write(dir.path().join("two.fasta"), database).unwrap();
    let said = printed(&run(
        dir.path(),
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "two.fasta",
            "exact.tsv",
            "-g",
            "V",
            "--no-log",
        ],
    ));
    let found = table(dir.path().join("exact.tsv.gz"));
    let genes: BTreeSet<String> = column(&found, "gene").into_iter().collect();
    assert_eq!(genes.len(), 2, "{genes:?}");
    let copies = column(&found, "copies");
    assert!(found.nrows() >= 24);
    assert!(copies.iter().all(|cell| cell.is_empty()), "{copies:?}");
    let why = "This run holds reads of 2 gene(s).";
    assert_eq!(said.matches(why).count(), 1, "{said}");
    assert!(
        said.contains("`copies`, `evidence` and `segregates` are left empty"),
        "{said}"
    );
}

/// Run a command without a log and without charts; what it printed.
fn quiet(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments
        .iter()
        .chain(["--no-log", "--no-plot"].iter())
        .copied()
        .collect();
    printed(&run(dir, &all))
}

/// A table as rows of cells by column name.
fn rows_of(frame: &Frame) -> Vec<BTreeMap<String, String>> {
    let columns: Vec<(String, Vec<String>)> = frame
        .names()
        .iter()
        .map(|name| (name.to_string(), column(frame, name)))
        .collect();
    (0..frame.nrows())
        .map(|row| {
            columns
                .iter()
                .map(|(name, cells)| (name.clone(), cells[row].clone()))
                .collect()
        })
        .collect()
}

/// The rows in which every named column holds the value beside it.
fn rows_with<'a>(
    rows: &'a [BTreeMap<String, String>],
    wanted: &[(&str, &str)],
) -> Vec<&'a BTreeMap<String, String>> {
    rows.iter()
        .filter(|row| wanted.iter().all(|(name, value)| row[*name] == *value))
        .collect()
}

/// The one row in which every named column holds the value beside it.
fn row_with<'a>(
    rows: &'a [BTreeMap<String, String>],
    wanted: &[(&str, &str)],
) -> &'a BTreeMap<String, String> {
    let found = rows_with(rows, wanted);
    assert_eq!(found.len(), 1, "rows with {wanted:?}");
    found[0]
}

fn number(row: &BTreeMap<String, String>, name: &str) -> f64 {
    row[name]
        .parse()
        .unwrap_or_else(|_| panic!("{name} is '{}', not a number", row[name]))
}

/// The reads of a plate as `preprocess demultiplex` writes them.
struct Reads {
    rows: String,
    number: usize,
}

impl Reads {
    fn new() -> Reads {
        Reads {
            rows: String::from("well\tcase\tname\tgenomic_sequence\n"),
            number: 0,
        }
    }

    fn add(&mut self, well: usize, case: &str, read: &str, count: usize) {
        for _ in 0..count {
            self.number += 1;
            let _ = writeln!(self.rows, "{well}\t{case}\tread{}\t{read}", self.number);
        }
    }

    fn write(&self, dir: &Path) {
        std::fs::write(dir.join("reads.tsv"), &self.rows).unwrap();
    }
}

/// A made-up gene: what stands before and after it in every read, and
/// its alleles.
struct Locus {
    name: String,
    before: String,
    after: String,
    alleles: Vec<String>,
}

impl Locus {
    /// A gene of 300 bases with `alleles` alleles. The second and later
    /// alleles differ from the first at three bases each, and from one
    /// another at six.
    fn made(rng: &mut Generator, name: &str, alleles: usize) -> Locus {
        let first = rng.sequence(300);
        let alleles = (0..alleles)
            .map(|number| {
                (0..3)
                    .map(|place| 40 + 70 * place + 11 * number)
                    .filter(|_| number > 0)
                    .fold(first.clone(), |allele, place| substitute(&allele, place))
            })
            .collect();
        Locus {
            name: name.to_string(),
            before: rng.sequence(30),
            after: rng.sequence(33),
            alleles,
        }
    }

    /// A read that holds `allele` of the gene.
    fn read(&self, allele: &str) -> String {
        format!("{}{allele}{HEPTAMER}{}", self.before, self.after)
    }
}

/// Write the alleles of the genes as the database.
fn write_database(dir: &Path, genes: &[Locus]) {
    let mut database = String::new();
    for gene in genes {
        for (number, allele) in gene.alleles.iter().enumerate() {
            let _ = writeln!(database, ">{}*0{}\n{allele}", gene.name, number + 1);
        }
    }
    std::fs::write(dir.join("db.fasta"), database).unwrap();
}

/// Twenty-four donors and four genes, thirty reads for every copy. The
/// allele most donors carry of the second gene is not in the database:
/// fourteen donors have it on both chromosomes, eight beside the first
/// database allele, two not at all.
#[test]
fn a_common_allele_outside_the_database_does_not_double_the_copies_of_its_gene() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00C0_91E5_0F12);
    let genes: Vec<Locus> = (1..=4)
        .map(|number| Locus::made(&mut rng, &format!("IGHV{number}-1"), 2))
        .collect();
    let new = substitute(&genes[1].alleles[0], 100);
    let mut reads = Reads::new();
    for well in 1..=24 {
        let case = format!("D{well:02}");
        for (g, gene) in genes.iter().enumerate() {
            let (first, second) = (&gene.alleles[0], &gene.alleles[1]);
            let carried = if g == 1 {
                match well {
                    1..=14 => [&new, &new],
                    15..=22 => [&new, first],
                    _ => [first, first],
                }
            } else if (well + g) % 3 == 0 {
                [first, second]
            } else {
                [first, first]
            };
            for copy in carried {
                reads.add(well, &case, &gene.read(copy), 30);
            }
        }
    }
    reads.write(dir.path());
    write_database(dir.path(), &genes);
    quiet(
        dir.path(),
        &[
            "discover",
            "alleles",
            "reads.tsv",
            "db.fasta",
            "found.tsv",
            "-g",
            "V",
        ],
    );
    let found = rows_of(&table(dir.path().join("found.tsv.gz")));
    let copies = |case: &str, sequence: &str| -> f64 {
        number(
            row_with(&found, &[("case", case), ("sequence", sequence)]),
            "copies",
        )
    };
    let known = &genes[1].alleles[0];
    // Two chromosomes with the new allele are two copies, not four.
    assert_eq!(copies("D01", &new), 2.0);
    assert_eq!(copies("D14", &new), 2.0);
    // One of each.
    assert_eq!(copies("D15", &new), 1.0);
    assert_eq!(copies("D15", known), 1.0);
    // And the donors without it hold two copies of the known allele.
    assert_eq!(copies("D23", known), 2.0);
    // The other genes are measured as before.
    assert_eq!(copies("D01", &genes[0].alleles[0]), 2.0);
    assert_eq!(copies("D03", &genes[0].alleles[1]), 1.0);
    // It is a sequence outside the database all the same.
    let row = row_with(&found, &[("case", "D01"), ("sequence", &new)]);
    assert_eq!(row["db_distance"], "1");
    assert_eq!(row["gene"], "IGHV2-1");
}

/// Ten wells with two genes at sixty reads, and an eleventh that is all
/// but empty: two reads of the allele every other well holds.
#[test]
fn a_few_stray_reads_in_a_nearly_empty_well_are_no_copy_and_no_carrier() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x57A7_0B5E_ED01);
    // Three genes: how deep a well is takes three.
    let genes: Vec<Locus> = (1..=3)
        .map(|number| Locus::made(&mut rng, &format!("IGHV{number}-1"), 1))
        .collect();
    let mut reads = Reads::new();
    for well in 1..=10 {
        for gene in &genes {
            reads.add(
                well,
                &format!("D{well:02}"),
                &gene.read(&gene.alleles[0]),
                60,
            );
        }
    }
    reads.add(11, "D11", &genes[0].read(&genes[0].alleles[0]), 2);
    reads.write(dir.path());
    write_database(dir.path(), &genes);
    // Every limit of reporting is taken away, so that the two reads are
    // in the table.
    quiet(
        dir.path(),
        &[
            "search",
            "exact",
            "reads.tsv",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
            "--min-count",
            "1",
            "--min-ratio",
            "0",
            "--min-allele-median-ratio",
            "0",
            "--min-gene-median-ratio",
            "0",
        ],
    );
    let found = rows_of(&table(dir.path().join("exact.tsv.gz")));
    let stray = row_with(&found, &[("case", "D11")]);
    assert_eq!(stray["count"], "2");
    assert_eq!(stray["copies"], "", "two reads are no measure of a copy");
    // Eleven donors show the allele, ten carry it.
    assert_eq!(stray["donors_seen"], "11");
    assert_eq!(stray["carriers"], "10");
    let full = row_with(&found, &[("case", "D01"), ("gene", "IGHV1-1")]);
    assert_eq!(number(full, "copies"), 2.0);
    assert_eq!(full["carriers"], "10");
}

/// `search exact` on a plate of `deep` donors with three genes at sixty
/// reads and `shallow` donors with eight reads of each gene. Every donor
/// holds the one allele of the first and third gene; the first six carry
/// a second allele of the second gene beside its first. What was
/// printed, and the rows.
fn plate_with_shallow_wells(
    deep: usize,
    shallow: usize,
) -> (String, Vec<BTreeMap<String, String>>) {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x57A7_0B5E_ED02);
    let genes = [
        Locus::made(&mut rng, "IGHV1-1", 1),
        Locus::made(&mut rng, "IGHV2-1", 2),
        Locus::made(&mut rng, "IGHV3-1", 1),
    ];
    let mut reads = Reads::new();
    for well in 1..=deep + shallow {
        let case = format!("D{well:02}");
        let depth = if well <= deep { 60 } else { 8 };
        reads.add(well, &case, &genes[0].read(&genes[0].alleles[0]), depth);
        reads.add(well, &case, &genes[2].read(&genes[2].alleles[0]), depth);
        if well <= 6 {
            reads.add(well, &case, &genes[1].read(&genes[1].alleles[0]), depth / 2);
            reads.add(well, &case, &genes[1].read(&genes[1].alleles[1]), depth / 2);
        } else {
            reads.add(well, &case, &genes[1].read(&genes[1].alleles[0]), depth);
        }
    }
    reads.write(dir.path());
    write_database(dir.path(), &genes);
    let said = quiet(
        dir.path(),
        &[
            "search",
            "exact",
            "reads.tsv",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
            "--min-count",
            "1",
            "--min-ratio",
            "0",
            "--min-allele-median-ratio",
            "0",
            "--min-gene-median-ratio",
            "0",
        ],
    );
    (said, rows_of(&table(dir.path().join("exact.tsv.gz"))))
}

/// A donor whose well is too shallow to say what one copy gives is not
/// counted in `carriers`. It is then not one of the donors either that
/// nearly all have to carry a sequence. (It was: 24 carriers of 27
/// donors are fewer than nine in ten, so an allele that every donor
/// holds was said to segregate. On the example plate, where 14 of 94
/// wells are shallow, every row had `segregates` true.)
#[test]
fn an_allele_that_every_donor_holds_does_not_segregate_because_some_wells_are_shallow() {
    let (said, found) = plate_with_shallow_wells(24, 3);
    assert!(said.contains("3 of 27 wells have too few reads"), "{said}");
    for case in ["D01", "D12", "D25"] {
        let everywhere = row_with(&found, &[("case", case), ("gene", "IGHV1-1")]);
        assert_eq!(everywhere["donors_seen"], "27", "{case}");
        assert_eq!(everywhere["carriers"], "24", "{case}");
        assert_eq!(everywhere["segregates"], "false", "{case}");
    }
    let shallow = row_with(&found, &[("case", "D25"), ("gene", "IGHV1-1")]);
    assert_eq!(shallow["copies"], "");
    // An allele that six of the donors carry segregates as before.
    let rare = row_with(&found, &[("case", "D01"), ("allele_name", "IGHV2-1*02")]);
    assert_eq!(rare["carriers"], "6");
    assert_eq!(rare["segregates"], "true");

    // Nine donors that can be told say nothing about segregation, as
    // nine donors do, however many shallow wells stand beside them.
    let (said, found) = plate_with_shallow_wells(9, 3);
    assert!(
        said.contains(
            "Only 9 of the 12 donors of this run have a well with reads enough to say what one \
             copy of a gene gives: `segregates` is left empty"
        ),
        "{said}"
    );
    assert!(found.iter().all(|row| row["segregates"].is_empty()));
}

/// Twelve donors in thirteen wells, four genes: the first donor is in
/// two of the wells, and is the only one with an allele that is not in
/// the database.
#[test]
fn a_donor_in_two_wells_is_seen_once_and_carries_once() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x7170_3E11_5AFE);
    let genes: Vec<Locus> = (1..=4)
        .map(|number| Locus::made(&mut rng, &format!("IGHV{number}-1"), 1))
        .collect();
    let new = substitute(&genes[0].alleles[0], 100);
    let mut reads = Reads::new();
    for well in 1..=13 {
        // Wells 1 and 2 hold the first donor.
        let donor = if well == 1 { 1 } else { well - 1 };
        let case = format!("D{donor:02}");
        // Thirty reads for a copy: the first donor has the known allele
        // of the first gene on one chromosome and the new one on the
        // other, everybody else the known allele on both.
        if donor == 1 {
            reads.add(well, &case, &genes[0].read(&genes[0].alleles[0]), 30);
            reads.add(well, &case, &genes[0].read(&new), 30);
        } else {
            reads.add(well, &case, &genes[0].read(&genes[0].alleles[0]), 60);
        }
        for gene in &genes[1..] {
            reads.add(well, &case, &gene.read(&gene.alleles[0]), 60);
        }
    }
    reads.write(dir.path());
    write_database(dir.path(), &genes);
    quiet(
        dir.path(),
        &[
            "discover",
            "alleles",
            "reads.tsv",
            "db.fasta",
            "found.tsv",
            "-g",
            "V",
        ],
    );
    let found = rows_of(&table(dir.path().join("found.tsv.gz")));
    let of_new = rows_with(&found, &[("sequence", &new)]);
    assert_eq!(of_new.len(), 2, "one row for each well of the donor");
    for row in of_new {
        assert_eq!(row["case"], "D01");
        // One donor, whatever the number of its wells.
        assert_eq!(row["donors_seen"], "1");
        assert_eq!(row["carriers"], "1");
        // The amount is that of the well: one copy beside one copy of
        // the known allele.
        assert_eq!(number(row, "copies"), 1.0);
    }
    // The known allele is in twelve donors, not in thirteen.
    for row in rows_with(&found, &[("sequence", &genes[0].alleles[0])]) {
        assert_eq!(row["donors_seen"], "12");
        assert_eq!(row["carriers"], "12");
    }
}

/// Twelve donors, one gene with four alleles in the database:
///
/// * `*02` is rare: four donors carry it, with 36 reads;
/// * `*01` is common: the same four carry it beside `*02` (30 reads),
///   four more carry nothing else (60 reads);
/// * `*04` is in the four donors with `*02` and nowhere else, always
///   with half the reads of `*02`;
/// * `*03` is what the last four donors carry.
#[test]
fn a_sequence_does_not_segregate_only_when_it_is_found_nowhere_without_the_other() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5E69_0A7E_5001);
    let mut gene = Locus::made(&mut rng, "IGHV1-1", 3);
    // One base from the rare allele.
    let follower = substitute(&gene.alleles[1], 200);
    gene.alleles.push(follower);
    let other = Locus::made(&mut rng, "IGHV2-1", 1);
    // A third gene: how deep a well is takes three.
    let third = Locus::made(&mut rng, "IGHV3-1", 1);
    let mut reads = Reads::new();
    for donor in 1..=12 {
        let case = format!("D{donor:02}");
        let carried: &[(usize, usize)] = match donor {
            1..=4 => &[(1, 36), (0, 30), (3, 18)],
            5..=8 => &[(0, 60)],
            _ => &[(2, 60)],
        };
        for &(allele, count) in carried {
            reads.add(donor, &case, &gene.read(&gene.alleles[allele]), count);
        }
        reads.add(donor, &case, &other.read(&other.alleles[0]), 60);
        reads.add(donor, &case, &third.read(&third.alleles[0]), 60);
    }
    reads.write(dir.path());
    write_database(dir.path(), &[gene, other, third]);
    quiet(
        dir.path(),
        &[
            "search",
            "exact",
            "reads.tsv",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
        ],
    );
    let found = rows_of(&table(dir.path().join("exact.tsv.gz")));
    let segregates = |case: &str, allele: &str| -> String {
        row_with(&found, &[("case", case), ("allele_name", allele)])["segregates"].clone()
    };
    for case in ["D01", "D02", "D03", "D04"] {
        // The common allele has the same share of the rare one in all
        // four donors, but four other donors carry it without the rare
        // one: it is an allele of its own.
        assert_eq!(segregates(case, "IGHV1-1*01"), "true", "{case}");
        assert_eq!(segregates(case, "IGHV1-1*02"), "true", "{case}");
        // The one that is only ever found beside the rare allele, at
        // the same share of it, is not shown to be one.
        assert_eq!(segregates(case, "IGHV1-1*04"), "false", "{case}");
    }
    assert_eq!(segregates("D05", "IGHV1-1*01"), "true");
    assert_eq!(segregates("D09", "IGHV1-1*03"), "true");
    // The gene every donor carries does not segregate.
    assert_eq!(segregates("D01", "IGHV2-1*01"), "false");
    let common = row_with(&found, &[("case", "D01"), ("allele_name", "IGHV1-1*01")]);
    assert_eq!(
        (common["donors_seen"].as_str(), common["carriers"].as_str()),
        ("8", "8")
    );
}
