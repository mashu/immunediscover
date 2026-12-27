//! `search exact` says which donors may hold reads of another well.
//!
//! A made-up plate: ten donors and eight genes. Eight donors and `east`
//! carry the first allele of every gene; `west` carries the second.
//! Then some reads of `west` are put into the well of `east`.

use std::fmt::Write as _;
use std::path::Path;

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
    let mut reads = String::from("well\tdonor\tname\tgenomic_sequence\texpected_errors\n");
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
    "donor_spill_log10_ratio",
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
    let (donors, alleles) = (of("donor"), of("allele_name"));
    let rows = |donor: &str| -> Vec<usize> {
        (0..result.nrows())
            .filter(|&row| donors[row] == donor)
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
        // No other donor has few reads of any of the eight: with reads of
        // `west` that `east` has all of them is far likelier.
        let ratio: f64 = of("donor_spill_log10_ratio")[row].parse().unwrap();
        assert!(ratio > 6.0, "{ratio}");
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
    // Nobody else is marked, the well the reads came from least of all:
    // what any other well would bring to it, it lacks.
    for row in (0..result.nrows()).filter(|row| !east.contains(row)) {
        assert_eq!(of("donor_alleles_few_reads")[row], "0", "{}", donors[row]);
        let ratio: f64 = of("donor_spill_log10_ratio")[row].parse().unwrap();
        assert!(ratio < 0.0, "{ratio} of {}", donors[row]);
        for name in ["donor_possible_spill", "allele_few_reads"] {
            assert_eq!(of(name)[row], "false", "{name} of {}", donors[row]);
        }
        for name in [
            "donor_spill_from",
            "donor_spill_alleles",
            "spill_from",
            "spill_from_count",
        ] {
            assert_eq!(of(name)[row], "", "{name} of {}", donors[row]);
        }
    }
    // What the mark rests on: the eight alleles, with their reads here
    // and in the well of `west`, the only donor that carries them.
    let rests = table(dir.path().join("rests-on.tsv.gz"));
    assert_eq!(rests.nrows(), 8);
    let on = |name: &str| column(&rests, name);
    assert!(on("donor").iter().all(|donor| donor == "east"));
    assert!(on("other_donor").iter().all(|donor| donor == "west"));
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
    assert_eq!(on("is_spill_from"), ["true"; 8]);
    // Eight other wells do not carry the allele, and none has it in few
    // reads: half a well of nine.
    assert_eq!(on("few_reads_elsewhere"), ["0.0556"; 8]);
    // The reads of `west` would bring its eight alleles, and all are here.
    assert_eq!(on("other_foreign_alleles"), ["8"; 8]);
    assert_eq!(on("other_foreign_alleles_found"), ["8"; 8]);
    assert_eq!(
        on("other_log10_ratio")[0],
        of("donor_spill_log10_ratio")[east[0]]
    );

    assert!(
        said.contains("Donors that may hold reads of another well: 1.")
            && said.contains("east (8 alleles with few reads, 8 of them are alleles of west;"),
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
        let kept: Vec<Vec<String>> = ["donor", "allele_name", "count", "ratio"]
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
        for (well, donor) in &wells {
            let own = usize::from(donor == "west");
            reads.add(*well, donor, &gene.read(&gene.alleles[own]), 60);
            if *well == 10 {
                reads.add(*well, donor, &gene.read(&gene.alleles[1]), 9);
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
        assert_eq!(row["donor"], "east");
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
        assert_eq!(row["donor"], "east");
        assert_eq!(row["donor_possible_spill"], "false");
        assert_eq!(row["donor_alleles_few_reads"], "0");
        assert_eq!(row["allele_few_reads"], "false");
        assert_eq!(row["donor_spill_from"], "");
        assert_eq!(row["count"], "60");
    }
    // Nobody else is marked.
    for row in found.iter().filter(|row| row["donor"] != "east") {
        assert_eq!(row["donor_possible_spill"], "false", "{}", row["donor"]);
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

/// Every donor sits in a well of its own, D01 in the first, and has
/// `reads(well, gene, allele)` reads of every allele of every gene.
/// Returns the wells that are marked, each with the donors that are named
/// for it.
fn marked(
    [donors, genes]: [usize; 2],
    reads: impl Fn(usize, usize, usize) -> usize,
) -> Vec<(String, String)> {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Generator(0x5EED_0FA5_B113);
    let genes: Vec<Locus> = (1..=genes)
        .map(|number| {
            let mut gene = Locus::made(&mut rng, &format!("IGHV{number}-1"), 1);
            gene.alleles.push(substitute(&gene.alleles[0], 100));
            gene
        })
        .collect();
    let mut all = Reads::new();
    for well in 1..=donors {
        for (number, gene) in genes.iter().enumerate() {
            for (at, allele) in gene.alleles.iter().enumerate() {
                let count = reads(well, number + 1, at + 1);
                all.add(well, &format!("D{well:02}"), &gene.read(allele), count);
            }
        }
    }
    all.write(dir.path());
    write_database(dir.path(), &genes);
    let (found, _) = searched(dir.path());
    let mut marked: Vec<(String, String)> = rows_of(&found)
        .into_iter()
        .filter(|row| row["donor_possible_spill"] == "true")
        .map(|row| (row["donor"].clone(), row["donor_spill_from"].clone()))
        .collect();
    marked.dedup();
    marked
}

/// The mark once asked whether a well lies outside the range of the plate.
/// Where most of the wells had received reads, they were the range.
#[test]
fn wells_are_marked_also_where_most_of_the_plate_received_reads() {
    // D01 carries the second allele of every gene. A few of its reads are
    // in the wells of D02 to D15.
    let found = marked([24, 24], |well, _, allele| match (well, allele) {
        (1, 2) | (2.., 1) => 40,
        (2..=15, 2) => 5,
        _ => 0,
    });
    let received: Vec<(String, String)> = (2..=15)
        .map(|well| (format!("D{well:02}"), "D01".to_string()))
        .collect();
    assert_eq!(found, received);
}

/// An allele that had few reads in five wells and many in none but one was
/// once taken for an allele that is read poorly.
#[test]
fn an_allele_of_one_donor_that_was_carried_into_five_wells_marks_the_five() {
    let found = marked([24, 8], |well, _, allele| match (well, allele) {
        (1, 2) | (2.., 1) => 40,
        (3..=7, 2) => 6,
        _ => 0,
    });
    let received: Vec<(String, String)> = (3..=7)
        .map(|well| (format!("D{well:02}"), "D01".to_string()))
        .collect();
    assert_eq!(found, received);
}

/// D01 has sixty times the reads of the others, and two percent of them
/// come from the whole plate, as when indices hop. So it shows the alleles
/// that D02 alone carries, a few reads of each, and once was said to hold
/// reads of the well of D02.
#[test]
fn a_well_with_many_reads_that_shows_what_hops_over_the_plate_is_not_marked() {
    let found = marked([12, 6], |well, _, allele| match (well, allele) {
        (1, 1) => 2750,
        (1, 2) => 5,
        (2, 2) | (3.., 1) => 40,
        _ => 0,
    });
    assert_eq!(found, []);
}

#[test]
fn alleles_read_poorly_all_over_the_plate_mark_no_well() {
    // D01 carries the second allele of every gene; half of the others have
    // few reads of it, every one of other genes.
    let found = marked([24, 12], |well, gene, allele| match (well, allele) {
        (1, 2) | (2.., 1) => 40,
        (2.., 2) if (well + gene) % 2 == 0 => 5,
        _ => 0,
    });
    assert_eq!(found, []);
}
