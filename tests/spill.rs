//! `search exact` says which donors may hold reads of another well.
//!
//! A made-up plate: ten donors and eight genes. Eight donors and `east`
//! carry the first allele of every gene; `west` carries the second.
//! Then some reads of `west` are put into the well of `east`.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use immunediscover::frame::Frame;

mod common;
use common::*;

const GENES: usize = 8;
const READS: usize = 60;

/// The database and the reads, as `preprocess demultiplex` writes them.
/// `spilled[g]` reads of the allele of `west` of gene `g` are in the
/// well of `east`.
fn plate(dir: &Path, spilled: [usize; GENES]) {
    let mut rng = Generator(0x5EED_0FA5_B111);
    let mut database = String::new();
    let mut reads = String::from("well\tcase\tname\tgenomic_sequence\texpected_errors\n");
    let mut number = 0;
    let donors: Vec<String> = (1..=8)
        .map(|n| format!("D{n:02}"))
        .chain(["east".to_string(), "west".to_string()])
        .collect();
    for (g, &from_west) in spilled.iter().enumerate() {
        let (before, after) = (rng.sequence(30), rng.sequence(30));
        let first = rng.sequence(290);
        let second = substitute(&first, 100 + g);
        let _ = writeln!(
            database,
            ">IGHV{}-1*01\n{first}\n>IGHV{}-1*02\n{second}",
            g + 1,
            g + 1
        );
        for (well, donor) in donors.iter().enumerate() {
            let own = if donor == "west" { &second } else { &first };
            let foreign = if donor == "east" { from_west } else { 0 };
            for (allele, count) in [(own, READS), (&second, foreign)] {
                for _ in 0..count {
                    number += 1;
                    let _ = writeln!(
                        reads,
                        "{}\t{donor}\tread{number}\t{before}{allele}{HEPTAMER}{after}\t0.5",
                        well + 1
                    );
                }
            }
        }
    }
    std::fs::write(dir.join("db.fasta"), database).unwrap();
    std::fs::write(dir.join("reads.tsv"), reads).unwrap();
}

fn searched(dir: &Path) -> (immunediscover::frame::Frame, String) {
    let output = run(
        dir,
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
    (table(dir.join("exact.tsv.gz")), printed(&output))
}

const ADDED: [&str; 8] = [
    "allele_few_reads",
    "donor_alleles_few_reads",
    "plate_alleles_few_reads_limit",
    "donor_possible_spill",
    "donor_spill_from",
    "donor_spill_alleles",
    "spill_from",
    "spill_from_count",
];

#[test]
fn a_donor_with_the_alleles_of_another_well_in_few_reads_is_marked() {
    let dir = tempfile::tempdir().unwrap();
    // Nine reads of an allele beside sixty are reported as an allele of
    // the donor (more than a tenth); four are not.
    plate(dir.path(), [9, 9, 9, 9, 4, 4, 4, 4]);
    let (result, said) = searched(dir.path());
    let of = |name: &str| column(&result, name);
    let (cases, alleles) = (of("case"), of("allele_name"));
    let rows = |case: &str| -> Vec<usize> {
        (0..result.nrows())
            .filter(|&row| cases[row] == case)
            .collect()
    };

    // `east` has eight alleles with few reads, also those that are not
    // reported, and `west` carries every one of them.
    let east = rows("east");
    assert_eq!(
        east.len(),
        12,
        "eight of its own and the four that are reported"
    );
    for &row in &east {
        assert_eq!(of("donor_alleles_few_reads")[row], "8");
        // Nine of the ten donors have none: any donor with one stands out.
        assert_eq!(of("plate_alleles_few_reads_limit")[row], "0.0");
        assert_eq!(of("donor_possible_spill")[row], "true");
        assert_eq!(of("donor_spill_from")[row], "west");
        assert_eq!(of("donor_spill_alleles")[row], "8");
        let foreign = alleles[row].ends_with("*02");
        assert_eq!(
            of("allele_few_reads")[row],
            foreign.to_string(),
            "{}",
            alleles[row]
        );
        assert_eq!(of("spill_from")[row], if foreign { "west" } else { "" });
        assert_eq!(
            of("spill_from_count")[row],
            if foreign {
                READS.to_string()
            } else {
                String::new()
            }
        );
        assert_eq!(of("count")[row], if foreign { "9" } else { "60" });
    }
    // Nobody else is marked, the well the reads came from least of all.
    for row in (0..result.nrows()).filter(|row| !east.contains(row)) {
        assert_eq!(of("donor_alleles_few_reads")[row], "0", "{}", cases[row]);
        for name in ["donor_possible_spill", "allele_few_reads"] {
            assert_eq!(of(name)[row], "false", "{name} of {}", cases[row]);
        }
        for name in [
            "donor_spill_from",
            "donor_spill_alleles",
            "spill_from",
            "spill_from_count",
        ] {
            assert_eq!(of(name)[row], "", "{name} of {}", cases[row]);
        }
    }
    // What the mark rests on: the eight alleles, with their reads here
    // and in the well of `west`, the only donor that carries them.
    let rests = table(dir.path().join("rests-on.tsv.gz"));
    assert_eq!(rests.nrows(), 8);
    let on = |name: &str| column(&rests, name);
    assert!(on("case").iter().all(|case| case == "east"));
    assert!(on("other_case").iter().all(|case| case == "west"));
    assert_eq!(on("count"), ["9", "9", "9", "9", "4", "4", "4", "4"]);
    assert_eq!(on("other_count"), ["60"; 8]);
    assert_eq!(
        on("reported"),
        ["true", "true", "true", "true", "false", "false", "false", "false"]
    );
    // 60 of the 480 reads of `west`; 9 and 4 of the 532 of `east`.
    assert_eq!(on("other_reads_share"), ["0.125"; 8]);
    assert_eq!(on("reads_share")[0], "0.016917");
    assert_eq!(
        [on("share_times")[0].as_str(), on("share_times")[4].as_str()],
        ["7.39", "16.62"]
    );
    assert_eq!(on("accounts"), ["true"; 8]);
    assert_eq!(on("is_spill_from"), ["true"; 8]);
    // The reads of `west` would bring its eight alleles, and all are here.
    assert_eq!(on("other_foreign_alleles"), ["8"; 8]);
    assert_eq!(on("other_foreign_alleles_found"), ["8"; 8]);

    assert!(
        said.contains("Donors that may hold reads of another well: 1.")
            && said.contains("east (8 alleles with few reads, 8 of them are alleles of west)"),
        "{said}"
    );
}

#[test]
fn a_plate_without_reads_of_other_wells_marks_nobody_and_keeps_its_rows() {
    let dir = tempfile::tempdir().unwrap();
    plate(dir.path(), [0; GENES]);
    let (clean, said) = searched(dir.path());
    assert!(column(&clean, "donor_possible_spill")
        .iter()
        .all(|mark| mark == "false"));
    assert!(column(&clean, "donor_alleles_few_reads")
        .iter()
        .all(|count| count == "0"));
    assert!(!said.contains("may hold reads of another well"), "{said}");
    // No donor has an allele with few reads: the table has its columns and no row.
    let rests = table(dir.path().join("rests-on.tsv.gz"));
    assert_eq!(rests.nrows(), 0);
    assert_eq!(
        rests.names(),
        immunediscover::columns::spill::EVIDENCE_COLUMNS
    );

    // The columns stand together, and change nothing in the others:
    // with reads of another well, the other donors keep their alleles
    // with their reads.
    let names = clean.names();
    let at = names.iter().position(|name| name == ADDED[0]).unwrap();
    assert_eq!(names[at..at + ADDED.len()], ADDED);
    let other = tempfile::tempdir().unwrap();
    plate(other.path(), [9, 9, 9, 9, 4, 4, 4, 4]);
    let (spilled, _) = searched(other.path());
    assert_eq!(spilled.names(), names);
    let lines = |frame: &immunediscover::frame::Frame| -> Vec<String> {
        let kept: Vec<Vec<String>> = ["case", "allele_name", "count", "ratio"]
            .iter()
            .map(|name| column(frame, name))
            .collect();
        (0..frame.nrows())
            .filter(|&row| kept[0][row] != "east")
            .map(|row| {
                kept.iter()
                    .map(|column| column[row].as_str())
                    .collect::<Vec<_>>()
                    .join("\t")
            })
            .collect()
    };
    assert_eq!(lines(&clean), lines(&spilled));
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
