//! What the evidence columns and the `analyze` commands say of wells,
//! donors and rows, and what `discover alleles` makes of the flanks of
//! its alleles, from the command line.
//!
//! Every test here is a made-up plate or table on which one thing is
//! known: how many copies a donor holds, how many donors there are, how
//! often a base was copied wrong. A well is measured by itself, a donor
//! (a `case`) is counted once however many wells or rows it has, and the
//! order of the rows decides nothing.

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use common::*;
use immunediscover::frame::Frame;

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

// ---------------------------------------------------------------------
// Copies
// ---------------------------------------------------------------------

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

// ---------------------------------------------------------------------
// Wells and donors
// ---------------------------------------------------------------------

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

/// The plate of `tests/spill.rs`, with one donor more in two wells:
/// eight donors and `west` in a well each, `east` in wells 10 and 12.
/// Eight donors and `east` carry the first allele of every gene, `west`
/// the second. Nine reads of every allele of `west` are in well 10.
#[test]
fn spill_over_is_a_matter_of_the_well_not_of_the_donor() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5EED_0FA5_B112);
    let genes: Vec<Locus> = (1..=8)
        .map(|number| {
            let mut gene = Locus::made(&mut rng, &format!("IGHV{number}-1"), 1);
            let second = substitute(&gene.alleles[0], 100 + number);
            gene.alleles.push(second);
            gene
        })
        .collect();
    let wells: Vec<(usize, String)> = (1..=8)
        .map(|well| (well, format!("D{well:02}")))
        .chain([
            (9, "west".to_string()),
            (10, "east".to_string()),
            (12, "east".to_string()),
        ])
        .collect();
    let mut reads = Reads::new();
    for gene in &genes {
        for (well, case) in &wells {
            let own = usize::from(case == "west");
            reads.add(*well, case, &gene.read(&gene.alleles[own]), 60);
            if *well == 10 {
                reads.add(*well, case, &gene.read(&gene.alleles[1]), 9);
            }
        }
    }
    reads.write(dir.path());
    write_database(dir.path(), &genes);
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
            "--spill-output",
            "rests-on.tsv",
        ],
    );
    let found = rows_of(&table(dir.path().join("exact.tsv.gz")));
    // The well with the reads of `west` is marked, and says where they
    // could have come from.
    let marked = rows_with(&found, &[("well", "10")]);
    assert_eq!(marked.len(), 16, "eight alleles of its own, eight of west");
    for row in &marked {
        assert_eq!(row["case"], "east");
        assert_eq!(row["donor_possible_spill"], "true");
        assert_eq!(row["donor_spill_from"], "west");
        assert_eq!(row["donor_alleles_few_reads"], "8");
        let foreign = row["allele_name"].ends_with("*02");
        assert_eq!(row["allele_few_reads"], foreign.to_string());
        assert_eq!(row["spill_from"], if foreign { "west" } else { "" });
    }
    // The other well of the same donor holds none of these reads: it is
    // not marked because of its neighbour.
    let clean = rows_with(&found, &[("well", "12")]);
    assert_eq!(clean.len(), 8);
    for row in &clean {
        assert_eq!(row["case"], "east");
        assert_eq!(row["donor_possible_spill"], "false");
        assert_eq!(row["donor_alleles_few_reads"], "0");
        assert_eq!(row["allele_few_reads"], "false");
        assert_eq!(row["donor_spill_from"], "");
        assert_eq!(row["count"], "60");
    }
    // Nobody else is marked.
    for row in found.iter().filter(|row| row["case"] != "east") {
        assert_eq!(row["donor_possible_spill"], "false", "{}", row["case"]);
    }
    // What the mark rests on names the two wells.
    let rests_on = rows_of(&table(dir.path().join("rests-on.tsv.gz")));
    assert_eq!(rests_on.len(), 8);
    for row in &rests_on {
        assert_eq!(
            (row["well"].as_str(), row["other_well"].as_str()),
            ("10", "9")
        );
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

// ---------------------------------------------------------------------
// analyze chimera
// ---------------------------------------------------------------------

/// `sequence` with other bases at `places`.
fn changed(sequence: &str, places: &[usize]) -> String {
    let mut bases = sequence.as_bytes().to_vec();
    for &place in places {
        bases[place] = if bases[place] == b'A' { b'C' } else { b'A' };
    }
    String::from_utf8(bases).unwrap()
}

/// Two alleles of 120 bases that differ at six bases, three near either
/// end, and the start of the first joined to the end of the second.
fn two_alleles_and_their_join() -> [String; 3] {
    let first = "ACGTTGCA".repeat(15);
    let second = changed(&first, &[5, 14, 23, 84, 94, 112]);
    let join = format!("{}{}", &first[..60], &second[60..]);
    [first, second, join]
}

/// Rows of a table of sequences per donor.
struct Sequences {
    rows: String,
}

impl Sequences {
    fn new() -> Sequences {
        Sequences {
            rows: String::from("well\tcase\tgene\tallele_name\tsequence\tcount\n"),
        }
    }

    fn add(&mut self, well: usize, case: &str, name: &str, sequence: &str, count: usize) {
        let gene = name.split('*').next().unwrap();
        let _ = writeln!(
            self.rows,
            "{well}\t{case}\t{gene}\t{name}\t{sequence}\t{count}"
        );
    }

    /// The same rows, the last first.
    fn turned(&self) -> String {
        let mut lines: Vec<&str> = self.rows.lines().collect();
        lines[1..].reverse();
        lines.join("\n") + "\n"
    }
}

/// Run `analyze chimera` on `rows`; the judged table.
fn judged(dir: &Path, name: &str, rows: &str, more: &[&str]) -> Vec<BTreeMap<String, String>> {
    std::fs::write(dir.join(format!("{name}.tsv")), rows).unwrap();
    let (input, output) = (format!("{name}.tsv"), format!("{name}-judged.tsv"));
    let mut arguments = vec!["analyze", "chimera", input.as_str(), output.as_str()];
    arguments.extend(more);
    quiet(dir, &arguments);
    rows_of(&table(dir.join(format!("{name}-judged.tsv.gz"))))
}

#[test]
fn the_rows_of_a_sequence_in_a_well_are_one_sequence_of_one_donor() {
    let dir = tempfile::tempdir().unwrap();
    let [first, second, join] = two_alleles_and_their_join();
    // Three donors with the two alleles and their join. The first has
    // the join in three rows, as with three versions of its flanks.
    let mut found = Sequences::new();
    for donor in 1..=3 {
        let case = format!("D{donor}");
        found.add(donor, &case, "IGHV9-1*01", &first, 500);
        found.add(donor, &case, "IGHV9-1*02", &second, 400);
        found.add(donor, &case, "IGHV9-1*01_S1", &join, 20);
    }
    found.add(1, "D1", "IGHV9-1*01_S1", &join, 20);
    found.add(1, "D1", "IGHV9-1*01_S1", &join, 20);
    let rows = judged(dir.path(), "rows", &found.rows, &[]);
    let of_join = rows_with(&rows, &[("sequence", &join)]);
    assert_eq!(of_join.len(), 5);
    for row in of_join {
        assert_eq!(row["chimera"], "yes");
        assert_eq!(row["chimera_in_donor"], "yes");
        // Three donors have it, not five.
        assert_eq!(row["chimera_donors"], "3");
        assert_eq!(row["chimera_other_donors"], "0");
        assert_eq!(number(row, "chimera_parent_ratio"), 0.05);
        assert_eq!(
            (row["chimera_start"].as_str(), row["chimera_end"].as_str()),
            ("IGHV9-1*01", "IGHV9-1*02")
        );
    }

    // An allele in two rows, and a copy of it with three bases left
    // out: the copy starts like the allele and ends like it, but that
    // is one sequence, not two it could be joined from.
    let shorter = format!("{}{}", &first[..57], &first[60..]);
    let mut twice = Sequences::new();
    twice.add(1, "D1", "IGHV9-1*01", &first, 500);
    twice.add(1, "D1", "IGHV9-1*01", &first, 500);
    twice.add(1, "D1", "IGHV9-1*01_S2", &shorter, 20);
    let rows = judged(dir.path(), "twice", &twice.rows, &[]);
    let copy = row_with(&rows, &[("sequence", &shorter)]);
    assert_eq!(copy["chimera"], "no");
    assert_eq!(copy["chimera_donors"], "0");
    assert_eq!(
        (copy["chimera_start"].as_str(), copy["chimera_end"].as_str()),
        ("", "")
    );
}

#[test]
fn chimeras_are_looked_for_in_the_well_and_counted_by_donor() {
    let dir = tempfile::tempdir().unwrap();
    let [first, second, join] = two_alleles_and_their_join();
    // The first donor is in two wells; both hold the two alleles and
    // their join.
    let mut found = Sequences::new();
    for (well, case) in [(1, "D1"), (2, "D1"), (3, "D2"), (4, "D3")] {
        found.add(well, case, "IGHV9-1*01", &first, 500);
        found.add(well, case, "IGHV9-1*02", &second, 400);
        found.add(well, case, "IGHV9-1*01_S1", &join, 20);
    }
    let rows = judged(dir.path(), "wells", &found.rows, &[]);
    for row in rows_with(&rows, &[("sequence", &join)]) {
        assert_eq!(row["chimera"], "yes");
        assert_eq!(row["chimera_donors"], "3", "three donors in four wells");
        assert_eq!(row["chimera_other_donors"], "0");
    }
    // The alleles are joined from nothing, whichever well of the donor
    // is looked at.
    for row in rows_with(&rows, &[("sequence", &first)]) {
        assert_eq!(row["chimera"], "no");
        assert_eq!(row["chimera_donors"], "0");
    }

    // One well of a donor holds the join without the two alleles: it
    // was not made there, so it exists on its own.
    let mut alone = Sequences::new();
    alone.add(1, "D1", "IGHV9-1*01", &first, 500);
    alone.add(1, "D1", "IGHV9-1*02", &second, 400);
    alone.add(1, "D1", "IGHV9-1*01_S1", &join, 20);
    alone.add(2, "D1", "IGHV9-1*01_S1", &join, 30);
    let rows = judged(dir.path(), "alone", &alone.rows, &[]);
    let beside = row_with(&rows, &[("sequence", &join), ("well", "1")]);
    let without = row_with(&rows, &[("sequence", &join), ("well", "2")]);
    for row in [beside, without] {
        assert_eq!(row["chimera"], "no");
        assert_eq!(row["chimera_donors"], "0");
        assert_eq!(row["chimera_other_donors"], "1");
        assert!(
            row["chimera_reason"]
                .starts_with("Its donor has it in a well without two sequences with more reads"),
            "{}",
            row["chimera_reason"]
        );
    }
    // What holds in each well is said beside it.
    assert_eq!(beside["chimera_in_donor"], "yes");
    assert_eq!(without["chimera_in_donor"], "no");
}

#[test]
fn the_order_of_the_rows_does_not_decide_what_a_sequence_is_joined_from() {
    let dir = tempfile::tempdir().unwrap();
    let [first, second, join] = two_alleles_and_their_join();
    // A third allele that ends like the second, with as many reads: the
    // join ends like either of them.
    let third = changed(&second, &[8]);
    let mut found = Sequences::new();
    for donor in 1..=2 {
        let case = format!("D{donor}");
        found.add(donor, &case, "IGHV9-1*01", &first, 500);
        found.add(donor, &case, "IGHV9-1*03", &third, 400);
        found.add(donor, &case, "IGHV9-1*02", &second, 400);
        found.add(donor, &case, "IGHV9-1*01_S1", &join, 20);
    }
    let as_given = judged(dir.path(), "given", &found.rows, &[]);
    let turned = judged(dir.path(), "turned", &found.turned(), &[]);
    assert_eq!(as_given.len(), turned.len());
    for row in &as_given {
        let other = row_with(
            &turned,
            &[("well", &row["well"]), ("allele_name", &row["allele_name"])],
        );
        assert_eq!(row, other);
    }
    // Of two that fit equally far and have the same reads, the first by
    // name.
    for rows in [&as_given, &turned] {
        for row in rows_with(rows, &[("sequence", &join)]) {
            assert_eq!(row["chimera_start"], "IGHV9-1*01");
            assert_eq!(row["chimera_end"], "IGHV9-1*02");
        }
    }
}

#[test]
fn the_reads_of_a_sequence_in_another_well_are_counted_once() {
    let dir = tempfile::tempdir().unwrap();
    let [first, ..] = two_alleles_and_their_join();
    std::fs::write(
        dir.path().join("indices.tsv"),
        "forward_index\treverse_index\tcase\nAAAA\tCCCC\tD1\nGGGG\tTTTT\tD2\nACAC\tGTGT\tD3\n",
    )
    .unwrap();
    // Well 1 holds 40 reads of the sequence, in three rows; well 3 holds
    // 100, well 2 holds 10.
    let mut found = Sequences::new();
    for _ in 0..3 {
        found.add(1, "D1", "IGHV9-1*01", &first, 40);
    }
    found.add(2, "D2", "IGHV9-1*01", &first, 10);
    found.add(3, "D3", "IGHV9-1*01", &first, 100);
    let rows = judged(
        dir.path(),
        "wells",
        &found.rows,
        &["--indices", "indices.tsv"],
    );
    let few = row_with(&rows, &[("well", "2")]);
    assert_eq!(few["plate_wells"], "3");
    // Ten times its reads are 100: well 3 has them, well 1 with its 40
    // has not, however many rows say so.
    assert_eq!(few["plate_wells_with_more"], "1");
    for row in rows_with(&rows, &[("well", "1")]) {
        assert_eq!(row["plate_wells"], "3");
        assert_eq!(row["plate_wells_with_more"], "0");
    }
}

/// A number between 0 and 1.
fn uniform(rng: &mut Generator) -> f64 {
    (rng.next() >> 11) as f64 / (1u64 << 53) as f64
}

/// A count that follows the Poisson distribution with this mean.
fn poisson(rng: &mut Generator, mean: f64) -> usize {
    let limit = (-mean).exp();
    let (mut count, mut product) = (0, uniform(rng));
    while product > limit {
        product *= uniform(rng);
        count += 1;
    }
    count
}

/// A plate on which one wrong base in a thousand reads of a sequence
/// is made at every place, for each of the three other bases: forty
/// donors, six genes of 300 bases with 100 to 3000 reads. Only the
/// copies that pass the limits of reporting are in the table: at least
/// five reads, and at least `min_ratio` of the reads of the allele.
fn plate_with_copying_errors(min_ratio: f64) -> String {
    const ONE_WRONG_BASE: f64 = 0.002;
    let mut rng = Generator(0xE220_22A7_E5ED);
    let genes: Vec<String> = (0..6).map(|_| rng.sequence(300)).collect();
    let depths = [100.0, 300.0, 600.0, 1200.0, 2000.0, 3000.0];
    let mut found = Sequences::new();
    for donor in 1..=40 {
        let case = format!("D{donor:02}");
        for (g, (allele, depth)) in genes.iter().zip(depths).enumerate() {
            let reads = (depth * (0.7 + 0.6 * uniform(&mut rng))) as usize;
            found.add(donor, &case, &format!("IGHV{}-1*01", g + 1), allele, reads);
            for place in 0..allele.len() {
                for base in "ACGT"
                    .bytes()
                    .filter(|base| *base != allele.as_bytes()[place])
                {
                    let copies = poisson(&mut rng, reads as f64 * ONE_WRONG_BASE);
                    if copies >= 5 && copies as f64 >= min_ratio * reads as f64 {
                        let mut copy = allele.clone().into_bytes();
                        copy[place] = base;
                        found.add(
                            donor,
                            &case,
                            &format!("IGHV{}-1*01_S{place}{}", g + 1, base as char),
                            std::str::from_utf8(&copy).unwrap(),
                            copies,
                        );
                    }
                }
            }
        }
    }
    found.rows
}

#[test]
fn the_error_rate_of_the_plate_allows_for_the_share_a_sequence_needs_to_be_reported() {
    let dir = tempfile::tempdir().unwrap();
    // Three wrong bases can stand at a place.
    let truth = 3.0 * 0.002 / (1.0 + 3.0 * 0.002);
    // A copy of an allele with 3000 reads needs fifteen reads to be in
    // this table, not five: the copies that are there are the ones
    // chance made large.
    let rows = plate_with_copying_errors(0.005);
    assert!(rows.lines().count() > 500, "the plate has copies");
    std::fs::write(dir.path().join("found.tsv"), &rows).unwrap();
    let said = quiet(
        dir.path(),
        &[
            "analyze",
            "chimera",
            "found.tsv",
            "judged.tsv",
            "--error-rate-from-plate",
        ],
    );
    assert!(said.contains("Error rate of the plate: 0."), "{said}");
    let judged = rows_of(&table(dir.path().join("judged.tsv.gz")));
    let measured = number(&judged[0], "chimera_error_rate");
    assert!(
        (measured / truth - 1.0).abs() < 0.15,
        "measured {measured}, true {truth}"
    );
    assert!(judged
        .iter()
        .all(|row| row["chimera_error_rate"] == judged[0]["chimera_error_rate"]));
}

#[test]
fn a_table_that_does_not_show_its_limits_gives_no_error_rate() {
    let dir = tempfile::tempdir().unwrap();
    let [first, second, join] = two_alleles_and_their_join();
    let rows = |header: &str, more: &str| -> String {
        let mut rows = format!("well\tcase\tallele_name\tsequence\tcount{header}\n");
        for (name, sequence, count) in [
            ("IGHV9-1*01", &first, 500),
            ("IGHV9-1*02", &second, 400),
            ("IGHV9-1*01_S1", &join, 20),
        ] {
            let _ = writeln!(rows, "1\tD1\t{name}\t{sequence}\t{count}{more}");
        }
        rows
    };
    let measure = |name: &str| -> [String; 5] {
        [
            "analyze",
            "chimera",
            name,
            "judged.tsv",
            "--error-rate-from-plate",
        ]
        .map(str::to_string)
    };
    let refused = |name: &str| -> String {
        let arguments = measure(name);
        let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
        failed(dir.path(), &[&arguments[..], &["--no-log"]].concat())
    };

    // Made with --absorb-errors: the copies with one error were counted
    // with the sequences they are copies of.
    std::fs::write(
        dir.path().join("absorbed.tsv"),
        rows("\tgene\tabsorbed_reads", "\tIGHV9-1\t3"),
    )
    .unwrap();
    let said = refused("absorbed.tsv");
    assert!(
        said.contains("absorbed.tsv")
            && said.contains("the error rate of the plate cannot be measured on this table")
            && said.contains("It has the column 'absorbed_reads', so it was made with --absorb-errors")
            && said.contains("Make the table with `discover alleles` without --absorb-errors, or run without --error-rate-from-plate"),
        "{said}"
    );

    // Neither the share of every sequence nor its gene.
    std::fs::write(dir.path().join("bare.tsv"), rows("", "")).unwrap();
    let said = refused("bare.tsv");
    assert!(
        said.contains("bare.tsv")
            && said.contains("It has neither the column 'ratio' nor the column 'gene'")
            && said.contains("or run without --error-rate-from-plate"),
        "{said}"
    );
    // No donor is named in what is said.
    assert!(!said.contains("D1"), "{said}");

    // Without the measurement both tables are judged as any other.
    for name in ["absorbed.tsv", "bare.tsv"] {
        quiet(dir.path(), &["analyze", "chimera", name, "plain.tsv"]);
        let plain = rows_of(&table(dir.path().join("plain.tsv.gz")));
        assert_eq!(row_with(&plain, &[("sequence", &join)])["chimera"], "yes");
    }
}

// ---------------------------------------------------------------------
// analyze genotype
// ---------------------------------------------------------------------

/// Run `analyze genotype` on `rows`; the genotypes.
fn genotypes(dir: &Path, name: &str, rows: &str) -> Vec<BTreeMap<String, String>> {
    std::fs::write(dir.join(format!("{name}.tsv")), rows).unwrap();
    let (input, output) = (format!("{name}.tsv"), format!("{name}-genotypes.tsv"));
    quiet(dir, &["analyze", "genotype", &input, &output]);
    rows_of(&table(dir.join(output)))
}

#[test]
fn an_allele_with_two_versions_of_its_flanks_is_one_allele_with_all_its_reads() {
    let dir = tempfile::tempdir().unwrap();
    // The first donor has 120 reads of the allele: 100 with one version
    // of the bases before it, 20 with another. `count` says 120 in both
    // rows.
    let as_search_writes_it = "well\tcase\tgene\tallele_name\tsequence\tcount\tratio\tfull_count\tfull_ratio\tflank_index\tprefix\theptamer\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\t1.0\t100\t1.0\t1\tAAAAAAAAAAAAA\tCACAGTG\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\t1.0\t20\t0.2\t2\tAAAAAAAAAAAAC\tCACAGTG\n\
2\tD2\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t100\t1.0\t100\t1.0\t1\tAAAAAAAAAAAAA\tCACAGTG\n";
    // The same without the reads per version of the flanks, and with
    // nothing but the four columns the command asks for.
    let without_full = "well\tcase\tgene\tallele_name\tsequence\tcount\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\n\
2\tD2\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t100\n";
    let bare = "case\tgene\tallele_name\tcount\n\
D1\tIGHV1-2\tIGHV1-2*02\t120\n\
D1\tIGHV1-2\tIGHV1-2*02\t120\n\
D2\tIGHV1-2\tIGHV1-2*02\t100\n";
    for (name, rows) in [
        ("search", as_search_writes_it),
        ("without-full", without_full),
        ("bare", bare),
    ] {
        let called = genotypes(dir.path(), name, rows);
        assert_eq!(called.len(), 2, "{name}");
        for (case, reads) in [("D1", "120"), ("D2", "100")] {
            let row = row_with(&called, &[("case", case)]);
            assert_eq!(row["genotype"], "homozygous", "{name} {case}");
            // The name is the one of the table: nothing is added to it.
            assert_eq!(row["allele_1"], "IGHV1-2*02", "{name} {case}");
            assert_eq!(row["allele_2"], "", "{name} {case}");
            assert_eq!(row["count_1"], reads, "{name} {case}");
            assert_eq!(row["count_2"], "0", "{name} {case}");
            assert_eq!(row["total_count"], reads, "{name} {case}");
        }
    }
}

/// Two sequences of a donor that the table gives one name are two
/// alleles, and the result can only show the name twice: the command
/// says so. (It said nothing, and the donor read `heterozygous` with the
/// same allele twice.)
#[test]
fn two_sequences_of_a_donor_under_one_name_are_said() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let rows = "well\tcase\tgene\tallele_name\tsequence\tcount\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t120\n\
1\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGA\t80\n\
2\tD2\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t100\n\
2\tD2\tIGHV1-2\tIGHV1-2*04\tACGTACGA\t90\n";
    std::fs::write(at.join("named.tsv"), rows).unwrap();
    let said = quiet(at, &["analyze", "genotype", "named.tsv", "called.tsv"]);
    assert!(
        said.contains("named.tsv: in 1 donor and gene two different sequences have one name (first: IGHV1-2*02 of the gene IGHV1-2 in the donor D1)"),
        "{said}"
    );
    let called = rows_of(&table(at.join("called.tsv")));
    let row = row_with(&called, &[("case", "D1")]);
    assert_eq!(row["genotype"], "heterozygous");
    assert_eq!(
        (row["allele_1"].as_str(), row["allele_2"].as_str()),
        ("IGHV1-2*02", "IGHV1-2*02")
    );
    assert_eq!(
        (row["count_1"].as_str(), row["count_2"].as_str()),
        ("120", "80")
    );
    // Names of their own: nothing to say.
    let row = row_with(&called, &[("case", "D2")]);
    assert_eq!(
        (row["allele_1"].as_str(), row["allele_2"].as_str()),
        ("IGHV1-2*02", "IGHV1-2*04")
    );
    std::fs::write(
        at.join("own.tsv"),
        rows.replace("IGHV1-2*02\tACGTACGA", "IGHV1-2*03\tACGTACGA"),
    )
    .unwrap();
    let said = quiet(at, &["analyze", "genotype", "own.tsv", "own-called.tsv"]);
    assert!(!said.contains("have one name"), "{said}");
}

#[test]
fn a_donor_in_two_wells_is_genotyped_on_the_reads_of_both() {
    let dir = tempfile::tempdir().unwrap();
    // The second allele is only seen in the second well, the third has
    // three reads in each: six in the donor.
    let rows = "well\tcase\tgene\tallele_name\tsequence\tcount\n\
1\tD1\tIGHV1-2\tIGHV1-2*01\tACGTACGA\t80\n\
1\tD1\tIGHV1-2\tIGHV1-2*03\tACGTACGC\t3\n\
2\tD1\tIGHV1-2\tIGHV1-2*01\tACGTACGA\t50\n\
2\tD1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t40\n\
2\tD1\tIGHV1-2\tIGHV1-2*03\tACGTACGC\t3\n\
3\tD2\tIGHV1-2\tIGHV1-2*01\tACGTACGA\t70\n";
    let called = genotypes(dir.path(), "wells", rows);
    assert_eq!(called.len(), 2, "one row for a donor and gene");
    let row = row_with(&called, &[("case", "D1")]);
    assert_eq!(row["genotype"], "heterozygous");
    assert_eq!(
        (row["allele_1"].as_str(), row["allele_2"].as_str()),
        ("IGHV1-2*01", "IGHV1-2*02")
    );
    assert_eq!(
        (row["count_1"].as_str(), row["count_2"].as_str()),
        ("130", "40")
    );
    // Six reads in the donor reach --min-count, three in a well would not.
    assert_eq!(row["other_alleles"], "IGHV1-2*03");
    assert_eq!(row["total_count"], "176");
    let other = row_with(&called, &[("case", "D2")]);
    assert_eq!(
        (other["genotype"].as_str(), other["count_1"].as_str()),
        ("homozygous", "70")
    );
}

#[test]
fn alleles_with_the_same_reads_are_ranked_by_name_whatever_the_order_of_the_rows() {
    let dir = tempfile::tempdir().unwrap();
    let header = "case\tgene\tallele_name\tsequence\tcount\n";
    let lines = [
        "D1\tIGHV1-2\tIGHV1-2*04\tACGTACGG\t60",
        "D1\tIGHV1-2\tIGHV1-2*02\tACGTACGT\t60",
        "D1\tIGHV1-2\tIGHV1-2*06\tACGTACTT\t60",
        "D1\tIGHV1-3\tIGHV1-3*01\tTTGTACGA\t9",
    ];
    let table_of = |order: &[usize]| -> String {
        let mut rows = header.to_string();
        for &line in order {
            rows += lines[line];
            rows.push('\n');
        }
        rows
    };
    let mut seen = Vec::new();
    for (name, order) in [
        ("given", [0, 1, 2, 3]),
        ("turned", [3, 2, 1, 0]),
        ("mixed", [2, 0, 3, 1]),
    ] {
        let called = genotypes(dir.path(), name, &table_of(&order));
        let row = row_with(&called, &[("gene", "IGHV1-2")]);
        assert_eq!(row["genotype"], "more than two alleles", "{name}");
        assert_eq!(
            (
                row["allele_1"].as_str(),
                row["allele_2"].as_str(),
                row["other_alleles"].as_str()
            ),
            ("IGHV1-2*02", "IGHV1-2*04", "IGHV1-2*06"),
            "{name}"
        );
        // The same rows, whatever the order: only their own order follows
        // that of the table.
        let mut rows = called.clone();
        rows.sort();
        seen.push(rows);
    }
    assert_eq!(seen[0], seen[1]);
    assert_eq!(seen[0], seen[2]);
}

#[test]
fn a_row_without_its_number_of_reads_is_named() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(
        dir.path().join("found.tsv"),
        "case\tgene\tallele_name\tcount\nD1\tIGHV1-2\tIGHV1-2*01\t80\nD1\tIGHV1-2\tIGHV1-2*02\t\n",
    )
    .unwrap();
    let said = failed(
        dir.path(),
        &[
            "analyze",
            "genotype",
            "found.tsv",
            "genotypes.tsv",
            "--no-log",
        ],
    );
    assert!(
        said.contains("found.tsv")
            && said.contains("line 3 has nothing in the column count")
            && said.contains("Every row needs its number of reads"),
        "{said}"
    );
    // The donor is not named.
    assert!(!said.contains("D1"), "{said}");
}

#[test]
fn a_row_without_its_donor_or_its_allele_is_refused_and_no_donor_is_made_up() {
    let dir = tempfile::tempdir().unwrap();
    let header = "well\tcase\tgene\tallele_name\tsequence\tcount";
    let whole = "1\tD1\tIGHV1-2\tIGHV1-2*01\tACGTACGTACGTACGTACGT\t80";
    for (row, column) in [
        ("1\t\tIGHV1-2\tIGHV1-2*02\tACGTACGTACGTACGAACGT\t70", "case"),
        ("1\tD1\tIGHV1-2\t\tACGTACGTACGTACGAACGT\t70", "allele_name"),
    ] {
        std::fs::write(
            dir.path().join("found.tsv"),
            format!("{header}\n{whole}\n{row}\n"),
        )
        .unwrap();
        for command in ["genotype", "haplotypes", "chimera"] {
            let said = failed(
                dir.path(),
                &["analyze", command, "found.tsv", "result.tsv", "--no-log"],
            );
            assert!(
                said.contains(&format!(
                    "found.tsv: line 3 has nothing in the column {column}"
                )),
                "analyze {command}: {said}"
            );
            // An empty cell is never a donor or an allele called "missing".
            assert!(!said.contains("missing"), "{said}");
            assert!(!dir.path().join("result.tsv").exists());
            assert!(!dir.path().join("result.tsv.gz").exists());
        }
    }
}

// ---------------------------------------------------------------------
// analyze haplotypes
// ---------------------------------------------------------------------

/// A cohort as a table of donors and alleles: every donor with the
/// alleles of its two chromosomes.
fn cohort_of(donors: &[[&[&str]; 2]]) -> String {
    let mut rows = String::from("case\tallele_name\n");
    for (number, chromosomes) in donors.iter().enumerate() {
        let mut carried: Vec<&str> = chromosomes.iter().flat_map(|c| c.iter().copied()).collect();
        carried.sort_unstable();
        carried.dedup();
        for allele in carried {
            let _ = writeln!(rows, "D{number:02}\t{allele}");
        }
    }
    rows
}

#[test]
fn the_frequency_of_a_haplotype_is_its_share_of_the_chromosomes() {
    let dir = tempfile::tempdir().unwrap();
    // Two neighbouring genes on forty donors: two versions of the
    // chromosome are common, four are rare.
    let common: [&[&str]; 2] = [&["IGHV1-3*01", "IGHV1-2*01"], &["IGHV1-3*02", "IGHV1-2*02"]];
    let rare: [&[&str]; 4] = [
        &["IGHV1-3*03", "IGHV1-2*01"],
        &["IGHV1-3*01", "IGHV1-2*03"],
        &["IGHV1-3*04", "IGHV1-2*04"],
        &["IGHV1-3*02", "IGHV1-2*05"],
    ];
    let donors: Vec<[&[&str]; 2]> = (0..40)
        .map(|donor| {
            let first = common[donor % 2];
            let second = match donor {
                0..=2 => rare[0],
                3..=4 => rare[1],
                5..=6 => rare[2],
                7 => rare[3],
                _ => common[(donor / 2) % 2],
            };
            [first, second]
        })
        .collect();
    std::fs::write(dir.path().join("alleles.tsv"), cohort_of(&donors)).unwrap();
    quiet(
        dir.path(),
        &["analyze", "haplotypes", "alleles.tsv", "haplotypes.tsv"],
    );
    let haplotypes = rows_of(&table(dir.path().join("haplotypes.tsv")));
    let of_two: Vec<_> = rows_with(&haplotypes, &[("stretch_genes", "2")]);
    assert!(!of_two.is_empty(), "the two genes are one stretch");
    let mut all = 0.0;
    let mut counted = Vec::new();
    for row in &haplotypes {
        // Eighty chromosomes. `chromosomes` is written to one decimal,
        // `frequency` to four.
        let (chromosomes, frequency) = (number(row, "chromosomes"), number(row, "frequency"));
        assert!(
            (frequency - chromosomes / 80.0).abs() <= 0.05 / 80.0 + 0.00006,
            "{chromosomes} chromosomes of 80, frequency {frequency}"
        );
        if row["stretch_genes"] == "2" && !counted.contains(&row["haplotype_id"]) {
            counted.push(row["haplotype_id"].clone());
            all += frequency;
        }
    }
    // The haplotypes of a stretch are all its chromosomes or fewer.
    assert!(all <= 1.0 + 1e-3, "{all}");
    assert!(all > 0.9, "{all}");
}

#[test]
fn no_more_donors_are_sure_of_two_alleles_on_one_chromosome_than_show_both() {
    let dir = tempfile::tempdir().unwrap();
    // Forty donors and two versions of the chromosome. Three donors
    // show the first allele of the one gene and not the first allele of
    // the other.
    let first: &[&str] = &["IGHV1-3*01", "IGHV1-2*01"];
    let second: &[&str] = &["IGHV1-3*02", "IGHV1-2*02"];
    let broken: &[&str] = &["IGHV1-3*01", "IGHV1-2*02"];
    let donors: Vec<[&[&str]; 2]> = (0..40)
        .map(|donor| match donor {
            0..=16 => [first, second],
            17..=26 => [first, first],
            27..=36 => [second, second],
            _ => [second, broken],
        })
        .collect();
    std::fs::write(dir.path().join("alleles.tsv"), cohort_of(&donors)).unwrap();
    quiet(
        dir.path(),
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "haplotypes.tsv",
            "--pairs-output",
            "pairs.tsv",
        ],
    );
    let pairs = rows_of(&table(dir.path().join("pairs.tsv")));
    let pair = row_with(
        &pairs,
        &[("allele_a", "IGHV1-3*01"), ("allele_b", "IGHV1-2*01")],
    );
    // Seventeen donors with both versions and ten with the first twice.
    assert_eq!(pair["donors_both"], "27");
    assert_eq!(pair["donors_sure"], "27");
    let mut seen = 0;
    for row in pairs.iter().filter(|row| !row["donors_both"].is_empty()) {
        seen += 1;
        assert!(
            number(row, "donors_sure") <= number(row, "donors_both"),
            "{} and {}: {} sure of {}",
            row["allele_a"],
            row["allele_b"],
            row["donors_sure"],
            row["donors_both"]
        );
    }
    assert!(seen >= 2, "{seen} pairs of alleles");
}

#[test]
fn the_genes_of_the_heavy_chain_stand_as_on_the_chromosome() {
    let dir = tempfile::tempdir().unwrap();
    // The block that is there twice on a chromosome, and its
    // neighbours, named in another order.
    let genes = [
        "IGHV1-69",
        "IGHV1-58",
        "IGHV2-70D",
        "IGHV1-69D",
        "IGHV3-72",
        "IGHV1-69-2",
        "IGHV2-70",
    ];
    let mut rows = String::from("case\tallele_name\n");
    for donor in 0..6 {
        for gene in genes {
            let _ = writeln!(rows, "D{donor}\t{gene}*0{}", 1 + donor % 2);
        }
    }
    std::fs::write(dir.path().join("alleles.tsv"), rows).unwrap();
    quiet(
        dir.path(),
        &["analyze", "haplotypes", "alleles.tsv", "haplotypes.tsv"],
    );
    let haplotypes = rows_of(&table(dir.path().join("haplotypes.tsv")));
    let mut placed: Vec<(usize, String)> = haplotypes
        .iter()
        .map(|row| (number(row, "gene_at") as usize, row["gene"].clone()))
        .collect();
    placed.sort();
    placed.dedup();
    let order: Vec<&str> = placed.iter().map(|(_, gene)| gene.as_str()).collect();
    // From the far end of the locus towards the D genes.
    assert_eq!(
        order,
        [
            "IGHV3-72",
            "IGHV2-70",
            "IGHV1-69D",
            "IGHV1-69-2",
            "IGHV2-70D",
            "IGHV1-69",
            "IGHV1-58"
        ]
    );
}

#[test]
fn the_names_of_t_cell_receptor_genes_give_them_no_place() {
    let dir = tempfile::tempdir().unwrap();
    // Two genes that come in two versions together, and one that has
    // nothing to do with them.
    let mut rows = String::from("case\tallele_name\n");
    for donor in 0..40 {
        let versions = [donor % 2, (donor / 2) % 2];
        let mut carried: Vec<String> = versions
            .iter()
            .flat_map(|version| {
                [
                    format!("TRBV6-2*0{}", version + 1),
                    format!("TRBV6-3*0{}", version + 1),
                ]
            })
            .collect();
        // Each chromosome has an allele of the third gene of its own.
        carried.push(format!("TRBV7-9*0{}", 1 + (donor / 4) % 2));
        carried.push(format!("TRBV7-9*0{}", 1 + (donor / 8) % 2));
        carried.sort();
        carried.dedup();
        for allele in carried {
            let _ = writeln!(rows, "D{donor:02}\t{allele}");
        }
    }
    std::fs::write(dir.path().join("alleles.tsv"), rows).unwrap();
    let said = quiet(
        dir.path(),
        &["analyze", "haplotypes", "alleles.tsv", "alone.tsv"],
    );
    // Their numbers are not their places: nothing is made of them.
    assert!(
        said.contains("Genes whose place is not known: 3 (TRBV6-2, TRBV6-3, TRBV7-9). Each stands alone; --gene-order gives their order"),
        "{said}"
    );
    assert!(
        said.contains("Stretches of two genes or more: none"),
        "{said}"
    );
    let alone = rows_of(&table(dir.path().join("alone.tsv")));
    assert!(alone.iter().all(|row| row["stretch_genes"] == "1"));

    // With their order from a file the two that go together are found.
    std::fs::write(dir.path().join("order.txt"), "TRBV6-2\nTRBV6-3\nTRBV7-9\n").unwrap();
    let said = quiet(
        dir.path(),
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "ordered.tsv",
            "--gene-order",
            "order.txt",
        ],
    );
    assert!(
        said.contains("Stretches of two genes or more: 1, of 2 to 2 genes"),
        "{said}"
    );
    assert!(!said.contains("Genes whose place is not known"), "{said}");
}

// ---------------------------------------------------------------------
// Tables of older versions
// ---------------------------------------------------------------------

/// A sequence with a letter that is no base, and one in small letters:
/// older tables can hold both.
#[test]
fn sequences_with_other_letters_than_the_four_bases_are_read() {
    let dir = tempfile::tempdir().unwrap();
    let [first, second, join] = two_alleles_and_their_join();
    let unread = format!("{}N{}", &first[..30], &first[31..]);
    let mut found = Sequences::new();
    for donor in 1..=3 {
        let case = format!("D{donor}");
        found.add(donor, &case, "IGHV9-1*01", &first, 500);
        found.add(donor, &case, "IGHV9-1*02", &second, 400);
        found.add(donor, &case, "IGHV9-1*01_S1", &join, 20);
        found.add(donor, &case, "IGHV9-1*01_S2", &unread, 12);
    }
    // The allele once more in small letters: the same sequence.
    found.add(1, "D1", "IGHV9-1*01", &first.to_lowercase(), 500);
    let rows = judged(dir.path(), "letters", &found.rows, &[]);
    for row in rows_with(&rows, &[("allele_name", "IGHV9-1*01_S1")]) {
        assert_eq!(row["chimera"], "yes");
        assert_eq!(row["chimera_donors"], "3");
    }
    for row in rows_with(&rows, &[("allele_name", "IGHV9-1*01")]) {
        assert_eq!(row["chimera"], "no");
        assert_eq!(row["chimera_donors"], "0");
    }
    // The one with the unread base is a copy of the first allele, not a
    // join of two.
    for row in rows_with(&rows, &[("allele_name", "IGHV9-1*01_S2")]) {
        assert_ne!(row["chimera"], "yes");
    }
    // The genotypes take the two rows of the allele as one allele.
    let called = genotypes(dir.path(), "letters-genotype", &found.rows);
    let row = row_with(&called, &[("case", "D1")]);
    assert_eq!(row["genotype"], "heterozygous");
    assert_eq!(
        (row["count_1"].as_str(), row["count_2"].as_str()),
        ("500", "400")
    );
    quiet(
        dir.path(),
        &[
            "analyze",
            "haplotypes",
            "letters.tsv",
            "letters-haplotypes.tsv",
        ],
    );
    assert!(dir.path().join("letters-haplotypes.tsv").is_file());
}

// ---------------------------------------------------------------------
// The versions of the flanks
// ---------------------------------------------------------------------

/// Twelve donors with three genes. The first donor carries a second
/// allele of the first gene in seven reads: four agree on the flanks,
/// three were read wrongly there, each at another base.
#[test]
fn reads_with_one_wrong_base_in_their_flanks_count_with_the_others() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00F1_A9C5_0002);
    let genes: Vec<Locus> = (1..=3)
        .map(|number| Locus::made(&mut rng, &format!("IGHV{number}-1"), 2))
        .collect();
    let mut reads = Reads::new();
    for well in 1..=12 {
        let case = format!("D{well:02}");
        for gene in &genes {
            reads.add(well, &case, &gene.read(&gene.alleles[0]), 30);
        }
    }
    let gene = &genes[0];
    let second = &gene.alleles[1];
    reads.add(1, "D01", &gene.read(second), 4);
    for (before, after) in [
        (substitute(&gene.before, 12), gene.after.clone()),
        (substitute(&gene.before, 27), gene.after.clone()),
        (gene.before.clone(), substitute(&gene.after, 5)),
    ] {
        let read = format!("{before}{second}{HEPTAMER}{after}");
        reads.add(1, "D01", &read, 1);
    }
    reads.write(dir.path());
    write_database(dir.path(), &genes);
    let said = quiet(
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
    let row = row_with(&found, &[("case", "D01"), ("sequence", second)]);
    assert_eq!(row["allele_name"], "IGHV1-1*02");
    // Seven reads show the allele, and seven show it in these flanks.
    assert_eq!(
        (row["count"].as_str(), row["full_count"].as_str()),
        ("7", "7")
    );
    assert!(
        said.contains("counted with the flanks they come from: 3 reads"),
        "{said}"
    );
    // No allele is lost for reads spread over versions of the flanks.
    assert!(!dir.path().join("found.flank-split.tsv.gz").exists());
}

/// The same plate, with a cycle that failed: of the sixteen reads that
/// show the second allele in the first donor, six were not read at one
/// base of the flank before it. (They were a version of the flanks of
/// their own, with six reads, and the flanks of the allele had ten.)
#[test]
fn reads_with_a_base_of_their_flanks_that_was_not_read_count_with_the_others() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00F1_A9C5_004E);
    let genes: Vec<Locus> = (1..=3)
        .map(|number| Locus::made(&mut rng, &format!("IGHV{number}-1"), 2))
        .collect();
    let mut reads = Reads::new();
    for well in 1..=12 {
        let case = format!("D{well:02}");
        for gene in &genes {
            reads.add(well, &case, &gene.read(&gene.alleles[0]), 30);
        }
    }
    let gene = &genes[0];
    let second = &gene.alleles[1];
    reads.add(1, "D01", &gene.read(second), 10);
    let mut before = gene.before.clone().into_bytes();
    before[27] = b'N';
    let before = String::from_utf8(before).unwrap();
    let read = format!("{before}{second}{HEPTAMER}{}", gene.after);
    reads.add(1, "D01", &read, 6);
    reads.write(dir.path());
    write_database(dir.path(), &genes);
    let said = quiet(
        dir.path(),
        &[
            "discover",
            "alleles",
            "reads.tsv",
            "db.fasta",
            "found.tsv",
            "-g",
            "V",
            "--flank-variants",
            "5",
        ],
    );
    let found = rows_of(&table(dir.path().join("found.tsv.gz")));
    let of_allele: Vec<&BTreeMap<String, String>> = found
        .iter()
        .filter(|row| row["case"] == "D01" && &row["sequence"] == second)
        .collect();
    assert_eq!(of_allele.len(), 1, "one version of the flanks");
    let row = of_allele[0];
    assert_eq!(row["allele_name"], "IGHV1-1*02");
    assert_eq!(
        (row["count"].as_str(), row["full_count"].as_str()),
        ("16", "16")
    );
    assert!(
        said.contains("that was not read (an N), counted with the flanks they agree with: 6 reads"),
        "{said}"
    );
    assert!(
        found.iter().all(|row| ["prefix", "suffix", "sequence"]
            .iter()
            .all(|column| !row.get(*column).is_some_and(|cell| cell.contains('N')))),
        "no flank of the table holds an N"
    );
}

/// Twelve donors with three genes. The first donor also carries the
/// second allele of the first gene in six reads, and shows the first
/// allele in 150 reads that begin with it: the flank before the allele
/// cannot be cut off these.
#[test]
fn rows_kept_for_a_look_change_no_row_of_a_sequence() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00F1_A9C5_0003);
    let genes: Vec<Locus> = (1..=3)
        .map(|number| Locus::made(&mut rng, &format!("IGHV{number}-1"), 2))
        .collect();
    let mut reads = Reads::new();
    for well in 1..=12 {
        let case = format!("D{well:02}");
        for gene in &genes {
            reads.add(well, &case, &gene.read(&gene.alleles[0]), 30);
        }
    }
    let gene = &genes[0];
    reads.add(1, "D01", &gene.read(&gene.alleles[1]), 6);
    let begins_with_it = format!("{}{HEPTAMER}{}", gene.alleles[0], gene.after);
    reads.add(1, "D01", &begins_with_it, 150);
    reads.write(dir.path());
    write_database(dir.path(), &genes);

    let run = |output: &str, more: &[&str]| -> (String, Vec<BTreeMap<String, String>>) {
        let mut arguments = vec![
            "discover",
            "alleles",
            "reads.tsv",
            "db.fasta",
            output,
            "-g",
            "V",
        ];
        arguments.extend(more);
        let said = quiet(dir.path(), &arguments);
        let rows = rows_of(&table(dir.path().join(format!("{output}.gz"))));
        (said, rows)
    };
    let (said, sequences) = run("found.tsv", &[]);
    assert!(
        said.contains("could not be cut off; they are not reported"),
        "{said}"
    );
    // The second allele is compared with the sequence of the gene that
    // has most reads, not with reads that show no sequence.
    let second = row_with(
        &sequences,
        &[("case", "D01"), ("allele_name", "IGHV1-1*02")],
    );
    assert_eq!(
        (second["count"].as_str(), second["ratio"].as_str()),
        ("6", "0.2")
    );

    let (said, kept) = run("kept.tsv", &["--keep-untrimmed"]);
    assert!(
        said.contains("those with at least 5 reads (--min-count, --min-full-count): 1."),
        "{said}"
    );
    // The rows of the sequences, cell for cell and in their order; under
    // them the row that was kept.
    assert_eq!(kept.len(), sequences.len() + 1);
    assert_eq!(&kept[..sequences.len()], &sequences[..]);
    let last = &kept[sequences.len()];
    assert_eq!(last["allele_name"], "IGHV1-1*01_untrimmed");
    assert_eq!(last["nearest_allele"], "IGHV1-1*01");
    assert_eq!(
        (last["case"].as_str(), last["count"].as_str()),
        ("D01", "150")
    );
    for empty in [
        "sequence",
        "db_distance",
        "ratio",
        "full_ratio",
        "gene_count",
        "copies",
        "evidence",
        "carriers",
    ] {
        assert_eq!(last[empty], "", "{empty}");
    }
}

// ---------------------------------------------------------------------
// A database that is far from the donors
// ---------------------------------------------------------------------

/// Twelve donors with three genes, thirty reads of each. What the donors
/// carry of the first gene is in no allele of the database.
struct FarFromTheDonors {
    dir: tempfile::TempDir,
    /// The sequence the donors carry of the first gene.
    carried: String,
}

impl FarFromTheDonors {
    /// The sequence of the first gene differs from its first allele in
    /// five bases in a row at each of `places` places, and from its
    /// second allele in three more.
    fn with(seed: u64, places: usize) -> FarFromTheDonors {
        let dir = tempfile::tempdir().unwrap();
        let mut rng = Generator(seed);
        let genes: Vec<Locus> = (1..=3)
            .map(|number| Locus::made(&mut rng, &format!("IGHV{number}-1"), 2))
            .collect();
        let carried = (0..places)
            .flat_map(|place| (0..5).map(move |base| 20 + 280 / places * place + base))
            .fold(genes[0].alleles[0].clone(), |sequence, at| {
                substitute(&sequence, at)
            });
        let mut reads = Reads::new();
        for well in 1..=12 {
            let case = format!("D{well:02}");
            reads.add(well, &case, &genes[0].read(&carried), 30);
            for gene in &genes[1..] {
                reads.add(well, &case, &gene.read(&gene.alleles[0]), 30);
            }
        }
        reads.write(dir.path());
        write_database(dir.path(), &genes);
        FarFromTheDonors { dir, carried }
    }

    /// What `discover alleles` says and reports with these options. A
    /// sequence may be as far from the database as the donors are.
    fn discover(&self, output: &str, more: &[&str]) -> (String, Vec<BTreeMap<String, String>>) {
        let mut arguments = vec![
            "discover",
            "alleles",
            "reads.tsv",
            "db.fasta",
            output,
            "-g",
            "V",
            "--max-distance",
            "60",
        ];
        arguments.extend(more);
        let said = quiet(self.dir.path(), &arguments);
        let rows = rows_of(&table(self.dir.path().join(format!("{output}.gz"))));
        (said, rows)
    }

    /// The donors in which the sequence of the first gene is reported.
    fn donors_with_it(&self, rows: &[BTreeMap<String, String>]) -> usize {
        rows_with(rows, &[("sequence", &self.carried)]).len()
    }
}

const FLANKS_OF_ANOTHER_GENE: &str = "12 of them were matched to alleles that have the flanks of another gene, because the reads gave no allele of their gene flanks of its own: IGHV1-1*01. Such flanks need not fit the reads. If the donors carry alleles of these genes that the database lacks, a database nearer to the donors gives the genes flanks of their own, and so does --flank-max-distance if their reads are within one difference in 10 bases of an allele (an allele under 22 bases learns its flanks only from reads that hold it unchanged).";
const MORE_THAN_IS_LOOKED_FOR: &str = "--flank-max-distance 1000 is more than is looked for. A read that holds no allele unchanged counts for an allele with at most one difference in 10 of its bases: 30 for IGHV1-1*01 (alleles held to fewer differences than 1000: 2).";

/// The sequence the donors carry of the first gene differs from the
/// nearest allele in 20 of its 300 bases: more than one difference in 20
/// bases, fewer than one in 10.
#[test]
fn a_gene_no_read_holds_unchanged_is_found_as_far_as_it_is_looked_for() {
    let plate = FarFromTheDonors::with(0x00F1_A9C5_0004, 4);

    // Nothing asked for: reads within 15 differences count, these do not.
    // The gene has the flanks of another gene, and the run says what
    // follows from that and what helps.
    let (said, found) = plate.discover("found.tsv", &[]);
    assert!(said.contains(FLANKS_OF_ANOTHER_GENE), "{said}");
    assert!(!said.contains("is more than is looked for"), "{said}");
    assert_eq!(plate.donors_with_it(&found), 0);
    // The gene is named when the flanks are learned, with how far its
    // reads were looked for: reads of a short gene that do not fit the
    // flanks of another gene are matched nowhere, and nothing later in
    // the run could name it.
    assert!(
        said.contains("1 gene of which no read shows an allele, unchanged or with the differences in brackets at most, takes the flanks of another gene: IGHV1-1 (15). "),
        "{said}"
    );
    assert_eq!(
        rows_with(&found, &[("allele_name", "IGHV2-1*01")]).len(),
        12
    );

    // Asked for: the reads give the gene its flanks, and the sequence is
    // reported in every donor.
    let (said, near) = plate.discover("near.tsv", &["--flank-max-distance", "25"]);
    assert!(
        said.contains("have the flanks of the reads nearest to them (360 reads)"),
        "{said}"
    );
    assert!(!said.contains("the flanks of another gene"), "{said}");
    assert!(!said.contains("could not be cut off"), "{said}");
    assert_eq!(plate.donors_with_it(&near), 12);

    // One difference in 10 bases is as far as is looked for: 30 here.
    let (said, most) = plate.discover("most.tsv", &["--flank-max-distance", "30"]);
    assert!(!said.contains("is more than is looked for"), "{said}");
    assert_eq!(most, near);

    // More is not looked for. The run says so and gives what 30 gives.
    let (said, more) = plate.discover("more.tsv", &["--flank-max-distance", "1000"]);
    assert!(said.contains(MORE_THAN_IS_LOOKED_FOR), "{said}");
    assert_eq!(more, most);
}

/// The sequence the donors carry of the first gene differs from the
/// nearest allele in 40 of its 300 bases: more than is looked for.
#[test]
fn a_gene_further_from_the_database_than_is_looked_for_is_named() {
    let plate = FarFromTheDonors::with(0x00F1_A9C5_0005, 8);
    let (said, found) = plate.discover("found.tsv", &["--flank-max-distance", "1000"]);
    assert!(said.contains(MORE_THAN_IS_LOOKED_FOR), "{said}");
    assert!(said.contains(FLANKS_OF_ANOTHER_GENE), "{said}");
    assert_eq!(plate.donors_with_it(&found), 0);
    // The other genes are reported as they are.
    for known in ["IGHV2-1*01", "IGHV3-1*01"] {
        assert_eq!(rows_with(&found, &[("allele_name", known)]).len(), 12);
    }
}

// ---------------------------------------------------------------------
// Reads without bases beside the genes
// ---------------------------------------------------------------------

/// What `discover alleles` is asked for on the reads and the database of
/// `dir`, with further options.
fn discovery<'a>(output: &'a str, more: &[&'a str]) -> Vec<&'a str> {
    let mut arguments = vec![
        "discover",
        "alleles",
        "reads.tsv",
        "db.fasta",
        output,
        "-g",
        "V",
    ];
    arguments.extend(more);
    arguments
}

/// Six donors with two genes, thirty reads of every allele they carry. A
/// read is the allele and nothing else: the reads were cut to the gene.
#[test]
fn reads_that_were_cut_to_the_gene_are_searched_as_they_are_when_that_is_asked_for() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00F1_A9C5_0006);
    let genes: Vec<Locus> = (1..=2)
        .map(|number| Locus::made(&mut rng, &format!("IGHV{number}-1"), 2))
        .collect();
    let mut reads = Reads::new();
    for well in 1..=6 {
        let case = format!("D{well:02}");
        for gene in &genes {
            reads.add(well, &case, &gene.alleles[0], 30);
        }
        // Every second donor carries the other allele of the first gene
        // as well.
        if well % 2 == 0 {
            reads.add(well, &case, &genes[0].alleles[1], 30);
        }
    }
    reads.write(dir.path());
    write_database(dir.path(), &genes);

    // Nothing asked for. No read shows a base beside an allele, so no
    // allele has flanks and none is searched. The run says what the
    // reads do show, and what to ask for.
    let mut arguments = discovery("found.tsv", &["--no-log", "--no-plot"]);
    let said = failed(dir.path(), &arguments);
    assert!(
        said.contains(
            "No allele of db.fasta can be searched. Reads hold 3 alleles unchanged, but the reads that hold one of them do not agree on the bases beside it: no 3 of them show the same bases there (the reads end at the allele, or every read has other bases there). So these reads gave no flanks: IGHV1-1*01 (180 reads), IGHV2-1*01 (180 reads), IGHV1-1*02 (90 reads). An allele is searched together with the bases beside it, so that it is not found by chance. If the reads of reads.tsv have no bases beside the genes that are the same in every read (reads cut to the gene), search the alleles as they are: --flank-before 0 --flank-after 0"
        ),
        "{said}"
    );
    // The reads and the alleles do belong together.
    assert!(!said.contains("gene type, species"), "{said}");
    assert!(!dir.path().join("found.tsv.gz").exists());

    // Asked for: every allele in the donors that carry it, with all its
    // reads.
    arguments.extend(["--flank-before", "0", "--flank-after", "0"]);
    run(dir.path(), &arguments);
    let found = rows_of(&table(dir.path().join("found.tsv.gz")));
    for (allele, donors) in [("IGHV1-1*01", 6), ("IGHV1-1*02", 3), ("IGHV2-1*01", 6)] {
        let rows = rows_with(&found, &[("allele_name", allele)]);
        assert_eq!(rows.len(), donors, "{allele}");
        for row in rows {
            assert_eq!(
                (row["count"].as_str(), row["db_distance"].as_str()),
                ("30", "0")
            );
        }
    }
    assert_eq!(found.len(), 15);
}

/// Six donors with three genes. The reads of the first gene hold its
/// allele unchanged, every read between bases of its own; the reads of
/// the other genes have the flanks of their genes.
#[test]
fn a_gene_whose_reads_agree_on_no_flanks_is_named_with_what_helps() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x00F1_A9C5_0007);
    let genes: Vec<Locus> = (1..=3)
        .map(|number| Locus::made(&mut rng, &format!("IGHV{number}-1"), 2))
        .collect();
    let mut reads = Reads::new();
    for well in 1..=6 {
        let case = format!("D{well:02}");
        for _ in 0..30 {
            let read = format!(
                "{}{}{}",
                rng.sequence(30),
                genes[0].alleles[0],
                rng.sequence(40)
            );
            reads.add(well, &case, &read, 1);
        }
        for gene in &genes[1..] {
            reads.add(well, &case, &gene.read(&gene.alleles[0]), 30);
        }
    }
    reads.write(dir.path());
    write_database(dir.path(), &genes);

    let said = quiet(dir.path(), &discovery("found.tsv", &[]));
    // When the flanks are learned: the reads hold the allele, and how
    // many do.
    assert!(
        said.contains(
            "Reads hold 1 allele unchanged, but the reads that hold it do not agree on the bases beside it: no 3 of them show the same bases there (the reads end at the allele, or every read has other bases there). So these reads gave no flanks: IGHV1-1*01 (180 reads). Such an allele takes the flanks of the allele of another gene that is nearest to it, which need not fit its reads"
        ),
        "{said}"
    );
    // When the flanks cannot be cut off: why, and what helps. A database
    // nearer to the donors would not: the donors carry the allele. (How
    // many of the 180 reads it is said of is a matter of chance: a flank
    // of another gene fits one read in a hundred well enough.)
    assert!(
        said.contains(
            " of them hold an allele unchanged that has the flanks of another gene: IGHV1-1*01. Its own reads gave it none, because fewer than 3 reads that hold it show the same bases beside it (the reads end at the allele, or every read has other bases there). If the reads have no bases beside these genes that are the same in every read (reads cut to the gene), search the alleles as they are, in a run of their own: --flank-before 0 --flank-after 0 --min-edge 0 (a read that was cut to the gene ends where the allele ends, so --min-edge has to be 0)."
        ),
        "{said}"
    );
    assert!(!said.contains("database nearer to the donors"), "{said}");
    // The other genes are reported as they are.
    let found = rows_of(&table(dir.path().join("found.tsv.gz")));
    for known in ["IGHV2-1*01", "IGHV3-1*01"] {
        assert_eq!(rows_with(&found, &[("allele_name", known)]).len(), 6);
    }
    assert_eq!(found.len(), 12);

    // In a run of its own, as it is: the allele in every donor.
    std::fs::write(
        dir.path().join("db.fasta"),
        format!(">IGHV1-1*01\n{}\n", genes[0].alleles[0]),
    )
    .unwrap();
    run(
        dir.path(),
        &discovery(
            "alone.tsv",
            &[
                "--flank-before",
                "0",
                "--flank-after",
                "0",
                "--no-log",
                "--no-plot",
            ],
        ),
    );
    let alone = rows_of(&table(dir.path().join("alone.tsv.gz")));
    assert_eq!(alone.len(), 6);
    for row in &alone {
        assert_eq!(
            (row["allele_name"].as_str(), row["count"].as_str()),
            ("IGHV1-1*01", "30")
        );
    }
}
