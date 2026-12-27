//! `discover alleles` from the command line, on made-up plates: entries
//! of the database that are pieces of longer entries, reads cut to the
//! gene, the edges of a read, letters that are no bases, reads that hold
//! two genes, and what a run that reuses stored flanks says and uses.
//!
//! Every read is built from known parts (bases before the gene, the gene,
//! bases after it), so what the table must say follows from how the
//! plate was made.

mod common;

use std::collections::BTreeMap;
use std::path::Path;

use common::*;

/// A gene as the reads show it: the bases before it, its bases, the
/// bases after it.
struct Gene {
    before: String,
    bases: String,
    after: String,
}

impl Gene {
    fn new(generator: &mut Generator, length: usize) -> Gene {
        Gene {
            before: generator.sequence(40),
            bases: generator.sequence(length),
            after: generator.sequence(40),
        }
    }

    /// A read of the gene that holds `bases` in its place.
    fn read(&self, bases: &str) -> String {
        format!("ACGTAC{}{bases}{}TGCATG", self.before, self.after)
    }
}

/// `bases` with another base at `position` (from 0), and how
/// `db_differences` writes that change (positions from 1).
fn changed(bases: &str, position: usize) -> (String, String) {
    let old = bases.as_bytes()[position];
    let new = match old {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    let mut changed = bases.as_bytes().to_vec();
    changed[position] = new;
    (
        String::from_utf8(changed).unwrap(),
        format!("{}{}>{}", position + 1, old as char, new as char),
    )
}

/// The table of reads: `copies` reads of every (well, donor, read).
fn write_plate(dir: &Path, reads: &[(usize, &str, String, usize)]) {
    let mut text = String::from("well\tdonor\tname\tgenomic_sequence\n");
    let mut number = 0;
    for (well, donor, read, copies) in reads {
        for _ in 0..*copies {
            number += 1;
            text.push_str(&format!("{well}\t{donor}\tr{number}\t{read}\n"));
        }
    }
    std::fs::write(dir.join("reads.tsv"), text).unwrap();
}

fn write_db(dir: &Path, entries: &[(&str, &str)]) {
    let text: String = entries
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(dir.join("db.fasta"), text).unwrap();
}

/// Run `discover alleles reads.tsv db.fasta <output>` with `options`, and
/// return what it printed.
fn discover(dir: &Path, output: &str, options: &[&str]) -> String {
    let mut arguments = vec![
        "--no-log",
        "--no-plot",
        "discover",
        "alleles",
        "reads.tsv",
        "db.fasta",
        output,
    ];
    arguments.extend(options);
    printed(&run(dir, &arguments))
}

/// The rows of a result: donor, allele_name, nearest_allele,
/// db_distance, db_differences, count, db_length.
fn rows(dir: &Path, output: &str) -> Vec<[String; 7]> {
    let found = table(dir.join(format!("{output}.gz")));
    let cells = |name: &str| column(&found, name);
    let columns = [
        "donor",
        "allele_name",
        "nearest_allele",
        "db_distance",
        "db_differences",
        "count",
        "db_length",
    ]
    .map(cells);
    (0..found.nrows())
        .map(|row| std::array::from_fn(|at| columns[at][row].clone()))
        .collect()
}

fn row(cells: [&str; 7]) -> [String; 7] {
    cells.map(str::to_string)
}

/// A new allele of gene A, a sequence the database does not hold: its
/// name is that of its nearest allele with `_S` and digits.
fn is_new_of(found: &[String; 7], nearest: &str) -> bool {
    found[1].starts_with(&format!("{nearest}_S")) && found[1].len() > nearest.len() + 2
}

/// The cases of an entry that is a piece of a longer entry of its gene.
/// Gene A has 120 bases; the database holds A*01 whole and A*02, a piece
/// of it. Two donors, 30 reads of gene A and 30 of gene B each.
/// `--min-length 60` lets a row as short as the piece through, so that
/// no length limit hides what the piece would do.
#[test]
fn a_piece_of_a_longer_entry_of_its_gene_hides_no_allele() {
    let mut generator = Generator(0x5eed_0001);
    let (a, b) = (
        Gene::new(&mut generator, 120),
        Gene::new(&mut generator, 120),
    );
    // (what the case is, the piece, what it lacks as the run says it, the
    // allele of gene A in D1 and in D2, the differences of the new allele)
    let (new_at_6, at_6) = changed(&a.bases, 5);
    let (new_at_116, at_116) = changed(&a.bases, 115);
    let (new_at_60, at_60) = changed(&a.bases, 59);
    // A partial record of another allele: it differs from A*01 at base
    // 50, and the donors carry that allele whole.
    let (other_allele, at_50) = changed(&a.bases, 49);
    let cases: [(&str, &str, &str, &str, &str, &str); 6] = [
        (
            "the piece lacks the first 10 bases; the new base is the 6th",
            &a.bases[10..],
            "A*02 lies in A*01 and lacks 10 bases before its first base",
            &new_at_6,
            &new_at_6,
            &at_6,
        ),
        (
            "the piece lacks the last 10 bases; the new base is the 116th",
            &a.bases[..110],
            "A*02 lies in A*01 and lacks 10 bases after its last base",
            &new_at_116,
            &new_at_116,
            &at_116,
        ),
        (
            "the piece lacks 10 bases on both sides",
            &a.bases[10..110],
            "A*02 lies in A*01 and lacks 10 bases before its first base and 10 after its last",
            &new_at_6,
            &new_at_6,
            &at_6,
        ),
        (
            "D1 carries A*01 whole, D2 the new allele",
            &a.bases[10..],
            "A*02 lies in A*01 and lacks 10 bases before its first base",
            &a.bases,
            &new_at_6,
            &at_6,
        ),
        (
            "the new base lies in the part both entries have",
            &a.bases[10..],
            "A*02 lies in A*01 and lacks 10 bases before its first base",
            &new_at_60,
            &new_at_60,
            &at_60,
        ),
        (
            "the piece is a partial record of another allele",
            &other_allele[10..],
            "A*02 lies in A*01, with 1 difference, and lacks 10 bases before its first base",
            &other_allele,
            &other_allele,
            &at_50,
        ),
    ];
    for (case, piece, said_of_it, in_d1, in_d2, differences) in cases {
        let reads = [
            (1, "D1", a.read(in_d1), 30),
            (1, "D1", b.read(&b.bases), 30),
            (2, "D2", a.read(in_d2), 30),
            (2, "D2", b.read(&b.bases), 30),
        ];
        let with_piece = tempfile::tempdir().unwrap();
        write_plate(with_piece.path(), &reads);
        write_db(
            with_piece.path(),
            &[("A*01", &a.bases), ("A*02", piece), ("B*01", &b.bases)],
        );
        let said = discover(with_piece.path(), "out.tsv", &["--min-length", "60"]);
        assert!(
            said.contains(&format!(
                "warning: 1 entry of db.fasta is a piece of a longer entry of its gene: {said_of_it}. "
            )),
            "{case}:\n{said}"
        );
        let found = rows(with_piece.path(), "out.tsv");
        // Gene A over its whole length, in both donors: the allele the
        // donor carries, as the database holds it or as a new allele.
        let of_a: Vec<&[String; 7]> = found.iter().filter(|r| r[2] == "A*01").collect();
        assert_eq!(of_a.len(), 2, "{case}: {found:?}");
        for (found, carried) in of_a.iter().zip([in_d1, in_d2]) {
            assert_eq!(found[5], "30", "{case}: {found:?}");
            assert_eq!(found[6], "120", "{case}: {found:?}");
            if carried == a.bases {
                assert_eq!(found[1], "A*01", "{case}: {found:?}");
                assert_eq!(found[3], "0", "{case}: {found:?}");
            } else {
                assert!(is_new_of(found, "A*01"), "{case}: {found:?}");
                assert_eq!(found[3], "1", "{case}: {found:?}");
                assert_eq!(found[4], differences, "{case}: {found:?}");
            }
        }
        assert!(
            found.iter().all(|r| r[1] != "A*02"),
            "{case}: no donor carries the piece: {found:?}"
        );
        assert_eq!(found.len(), 4, "{case}: {found:?}");

        // The same reads without the piece: the same table.
        let without = tempfile::tempdir().unwrap();
        write_plate(without.path(), &reads);
        write_db(without.path(), &[("A*01", &a.bases), ("B*01", &b.bases)]);
        let said = discover(without.path(), "out.tsv", &["--min-length", "60"]);
        assert!(!said.contains("piece"), "{case}:\n{said}");
        assert_eq!(rows(without.path(), "out.tsv"), found, "{case}");
    }

    // A run that searches the alleles as they are: the piece lies in the
    // reads of the new allele unchanged, the whole allele with one
    // difference; the reads still count for the whole gene.
    let reads = [
        (1, "D1", a.read(&new_at_6), 30),
        (1, "D1", b.read(&b.bases), 30),
    ];
    let as_they_are = [
        "--min-length",
        "60",
        "--flank-before",
        "0",
        "--flank-after",
        "0",
    ];
    let mut tables = Vec::new();
    for database in [
        vec![
            ("A*01", a.bases.as_str()),
            ("A*02", &a.bases[10..]),
            ("B*01", &b.bases),
        ],
        vec![("A*01", a.bases.as_str()), ("B*01", &b.bases)],
    ] {
        let dir = tempfile::tempdir().unwrap();
        write_plate(dir.path(), &reads);
        write_db(dir.path(), &database);
        discover(dir.path(), "out.tsv", &as_they_are);
        tables.push(rows(dir.path(), "out.tsv"));
    }
    assert_eq!(tables[0], tables[1]);
    assert!(is_new_of(&tables[0][0], "A*01"), "{tables:?}");
    assert_eq!(tables[0][0][4], at_6);
}

/// A read that holds a piece and no more of the gene, the bases beside
/// the gene right next to it, holds the piece: it is named after it.
#[test]
fn a_read_that_holds_a_piece_and_no_more_of_the_gene_is_named_after_it() {
    let mut generator = Generator(0x5eed_000a);
    let (a, b) = (
        Gene::new(&mut generator, 120),
        Gene::new(&mut generator, 120),
    );
    let dir = tempfile::tempdir().unwrap();
    write_plate(
        dir.path(),
        &[
            (1, "D1", a.read(&a.bases), 30),
            (1, "D1", b.read(&b.bases), 30),
            (2, "D2", a.read(&a.bases[10..]), 30),
            (2, "D2", b.read(&b.bases), 30),
        ],
    );
    write_db(
        dir.path(),
        &[
            ("A*01", &a.bases),
            ("A*02", &a.bases[10..]),
            ("B*01", &b.bases),
        ],
    );
    discover(dir.path(), "out.tsv", &["--min-length", "60"]);
    assert_eq!(
        rows(dir.path(), "out.tsv"),
        [
            row(["D1", "A*01", "A*01", "0", "", "30", "120"]),
            row(["D1", "B*01", "B*01", "0", "", "30", "120"]),
            row(["D2", "A*02", "A*02", "0", "", "30", "110"]),
            row(["D2", "B*01", "B*01", "0", "", "30", "120"]),
        ]
    );
}

/// The case of the guide's example plate: a V gene of 296 bases, a
/// database entry with its first 140 bases, and a new allele whose
/// difference lies at base 152, which nine of twelve donors carry. With
/// the preset for V genes the piece would fall to the length limit.
#[test]
fn a_new_allele_beyond_the_end_of_a_piece_is_reported_in_every_donor_that_carries_it() {
    let mut generator = Generator(0x5eed_0002);
    let (v, other) = (
        Gene::new(&mut generator, 296),
        Gene::new(&mut generator, 296),
    );
    let (new, at_152) = changed(&v.bases, 151);
    let donors: Vec<String> = (1..=12).map(|d| format!("D{d:02}")).collect();
    let mut reads = Vec::new();
    for (well, donor) in donors.iter().enumerate() {
        let carried = if well < 9 { &new } else { &v.bases };
        reads.push((well + 1, donor.as_str(), v.read(carried), 30));
        reads.push((well + 1, donor.as_str(), other.read(&other.bases), 30));
    }
    let dir = tempfile::tempdir().unwrap();
    write_plate(dir.path(), &reads);
    write_db(
        dir.path(),
        &[
            ("IGHV1-2*02", &v.bases),
            ("IGHV1-2*98", &v.bases[..140]),
            ("IGHV3-1*01", &other.bases),
        ],
    );
    let said = discover(dir.path(), "out.tsv", &["-g", "V"]);
    assert!(
        said.contains("IGHV1-2*98 lies in IGHV1-2*02 and lacks 156 bases after its last base"),
        "{said}"
    );
    let found = rows(dir.path(), "out.tsv");
    let new_rows: Vec<&[String; 7]> = found.iter().filter(|r| r[3] == "1").collect();
    assert_eq!(new_rows.len(), 9, "{found:?}");
    for found in &new_rows {
        assert!(is_new_of(found, "IGHV1-2*02"), "{found:?}");
        assert_eq!(found[4], at_152);
        assert_eq!(found[6], "296");
    }
    // One name for the nine.
    assert!(new_rows.iter().all(|r| r[1] == new_rows[0][1]));
    let whole: Vec<&String> = found
        .iter()
        .filter(|r| r[1] == "IGHV1-2*02")
        .map(|r| &r[0])
        .collect();
    assert_eq!(whole, ["D10", "D11", "D12"]);
    assert!(found.iter().all(|r| r[1] != "IGHV1-2*98"));
}

/// A gene whose entries all end at the same place has nothing to show
/// that it goes on: its entry is taken as it is, and what the reads show
/// beyond it are its flanks.
#[test]
fn a_gene_with_partial_entries_only_is_taken_as_it_is() {
    let mut generator = Generator(0x5eed_0003);
    let (a, b) = (
        Gene::new(&mut generator, 120),
        Gene::new(&mut generator, 120),
    );
    let dir = tempfile::tempdir().unwrap();
    write_plate(
        dir.path(),
        &[
            (1, "D1", a.read(&a.bases), 30),
            (1, "D1", b.read(&b.bases), 30),
        ],
    );
    write_db(dir.path(), &[("A*02", &a.bases[10..]), ("B*01", &b.bases)]);
    let said = discover(dir.path(), "out.tsv", &["--min-length", "60"]);
    assert!(!said.contains("piece"), "{said}");
    assert_eq!(
        rows(dir.path(), "out.tsv"),
        [
            row(["D1", "A*02", "A*02", "0", "", "30", "110"]),
            row(["D1", "B*01", "B*01", "0", "", "30", "120"]),
        ]
    );
}

/// Two D genes in reads that were cut to the gene: nothing beside them
/// to learn flanks from. The run stops before any read is assigned and
/// names a command line that works.
#[test]
fn reads_cut_to_the_gene_are_named_with_a_run_that_works() {
    let mut generator = Generator(0x5eed_0004);
    let (d1, d2) = (generator.sequence(31), generator.sequence(24));
    let mut reads = Vec::new();
    for (well, donor) in [(1, "K1"), (2, "K2")] {
        reads.push((well, donor, d1.clone(), 30));
        reads.push((well, donor, d2.clone(), 30));
    }
    let dir = tempfile::tempdir().unwrap();
    write_plate(dir.path(), &reads);
    write_db(dir.path(), &[("D1*01", &d1), ("D2*01", &d2)]);
    let refused = failed(
        dir.path(),
        &[
            "--no-log",
            "--no-plot",
            "discover",
            "alleles",
            "reads.tsv",
            "db.fasta",
            "out.tsv",
            "-g",
            "D",
        ],
    );
    let proposed = "--flank-before 0 --flank-after 0 --min-edge 0";
    assert!(refused.contains(proposed), "{refused}");
    assert!(!refused.contains("with the built-in aligner"), "{refused}");
    // What it proposes gives the two alleles in both donors.
    let options: Vec<&str> = ["-g", "D"].into_iter().chain(proposed.split(' ')).collect();
    discover(dir.path(), "out.tsv", &options);
    let found: Vec<[String; 2]> = rows(dir.path(), "out.tsv")
        .into_iter()
        .map(|r| [format!("{} {}", r[0], r[1]), r[5].clone()])
        .collect();
    assert_eq!(
        found,
        [
            ["K1 D1*01", "30"],
            ["K1 D2*01", "30"],
            ["K2 D1*01", "30"],
            ["K2 D2*01", "30"],
        ]
        .map(|r| r.map(str::to_string))
    );
    // Without --min-edge 0 the preset's 10 bases leave no read, and the
    // run says that this is why its table is empty.
    let said = discover(
        dir.path(),
        "edge.tsv",
        &["-g", "D", "--flank-before", "0", "--flank-after", "0"],
    );
    assert!(
        said.contains("warning: --min-edge 10 leaves none of the 120 matches: no read has 10 bases beyond both ends of the allele it holds."),
        "{said}"
    );
    assert!(rows(dir.path(), "edge.tsv").is_empty());
}

/// `--min-edge` counts the bases between the allele and each end of the
/// read. Every read: 46 bases, the allele, 46 bases (the 40 bases beside
/// the gene and six more); the flanks are 20 bases.
#[test]
fn the_edge_of_a_read_is_counted_from_the_allele() {
    let mut generator = Generator(0x5eed_0005);
    let (a, b) = (
        Gene::new(&mut generator, 120),
        Gene::new(&mut generator, 120),
    );
    let dir = tempfile::tempdir().unwrap();
    write_plate(
        dir.path(),
        &[
            (1, "D1", a.read(&a.bases), 30),
            (1, "D1", b.read(&b.bases), 30),
        ],
    );
    write_db(dir.path(), &[("A*01", &a.bases), ("B*01", &b.bases)]);
    for (edge, reported) in [("26", 2), ("27", 2), ("46", 2), ("47", 0)] {
        let output = format!("edge{edge}.tsv");
        let said = discover(
            dir.path(),
            &output,
            &["--min-length", "60", "--min-edge", edge],
        );
        assert_eq!(rows(dir.path(), &output).len(), reported, "{edge}:\n{said}");
        assert_eq!(
            said.contains(&format!("warning: --min-edge {edge} leaves none")),
            reported == 0,
            "{edge}:\n{said}"
        );
    }
}

/// A read that holds a letter that is no base is left out, whichever
/// strand it is written on; an entry of the database with such a letter
/// is refused.
#[test]
fn a_letter_that_is_no_base_is_treated_alike_on_both_strands() {
    let mut generator = Generator(0x5eed_0006);
    let (a, b) = (
        Gene::new(&mut generator, 120),
        Gene::new(&mut generator, 120),
    );
    let good = a.read(&a.bases);
    // A '-' in the flank, and an 'X' in the allele.
    for (letter, place) in [('-', 20), ('X', 100)] {
        let mut odd = good.clone();
        odd.replace_range(place..place + 1, &letter.to_string());
        for (strand, odd) in [
            ("as given", odd.clone()),
            ("other strand", reverse_complement(&odd)),
        ] {
            let dir = tempfile::tempdir().unwrap();
            write_plate(
                dir.path(),
                &[
                    (1, "D1", good.clone(), 30),
                    (1, "D1", odd, 1),
                    (1, "D1", b.read(&b.bases), 30),
                ],
            );
            write_db(dir.path(), &[("A*01", &a.bases), ("B*01", &b.bases)]);
            let said = discover(dir.path(), "out.tsv", &["--min-length", "60"]);
            assert!(
                said.contains(
                    "reads.tsv: 1 of 61 reads holds a letter that is no base and was left out. "
                ),
                "{letter} {strand}:\n{said}"
            );
            assert!(
                said.contains(&format!(
                    "It is read 'r31' on line 32, which holds '{letter}'"
                )),
                "{letter} {strand}:\n{said}"
            );
            assert_eq!(
                rows(dir.path(), "out.tsv"),
                [
                    row(["D1", "A*01", "A*01", "0", "", "30", "120"]),
                    row(["D1", "B*01", "B*01", "0", "", "30", "120"]),
                ],
                "{letter} {strand}"
            );
        }
    }
    let dir = tempfile::tempdir().unwrap();
    write_plate(dir.path(), &[(1, "D1", good.clone(), 30)]);
    let mut odd = a.bases.clone();
    odd.replace_range(60..61, "R");
    write_db(dir.path(), &[("A*01", &odd), ("B*01", &b.bases)]);
    let refused = failed(
        dir.path(),
        &[
            "--no-log",
            "--no-plot",
            "discover",
            "alleles",
            "reads.tsv",
            "db.fasta",
            "out.tsv",
        ],
    );
    assert!(
        refused.contains(
            "db.fasta: line 1: the sequence of the allele 'A*01' holds 'R' (its letter 61), which is no base."
        ),
        "{refused}"
    );
}

/// D1's reads hold gene A and then gene B, each with the bases beside it
/// (one molecule from one gene to the next): both genes count, as in
/// `search exact`.
#[test]
fn a_read_that_holds_two_genes_counts_for_both() {
    let mut generator = Generator(0x5eed_0007);
    let genes: Vec<Gene> = (0..3).map(|_| Gene::new(&mut generator, 120)).collect();
    let read = |gene: usize| genes[gene].read(&genes[gene].bases);
    for (first, second) in [(0, 1), (1, 0)] {
        let dir = tempfile::tempdir().unwrap();
        let both = format!("{}GGGGCCCCAAAATTTT{}", read(first), read(second));
        write_plate(
            dir.path(),
            &[
                (1, "D1", both, 30),
                (1, "D1", read(2), 30),
                (2, "D2", read(0), 30),
                (2, "D2", read(1), 30),
                (2, "D2", read(2), 30),
            ],
        );
        write_db(
            dir.path(),
            &[
                ("A*01", &genes[0].bases),
                ("B*01", &genes[1].bases),
                ("C*01", &genes[2].bases),
            ],
        );
        discover(dir.path(), "out.tsv", &["--min-length", "60"]);
        let found: Vec<[String; 7]> = rows(dir.path(), "out.tsv");
        let expected: Vec<[String; 7]> = ["D1", "D2"]
            .into_iter()
            .flat_map(|donor| {
                ["A*01", "B*01", "C*01"]
                    .map(|allele| row([donor, allele, allele, "0", "", "30", "120"]))
            })
            .collect();
        assert_eq!(found, expected, "{first} then {second}");
    }
}

/// A second run on the same reads and alleles takes the stored flanks,
/// and says what the run that learned them said.
#[test]
fn a_run_that_reuses_the_flanks_says_what_their_learning_said() {
    let mut generator = Generator(0x5eed_0008);
    let genes: Vec<Gene> = (0..3).map(|_| Gene::new(&mut generator, 120)).collect();
    let short = generator.sequence(12);
    let read = |gene: usize| genes[gene].read(&genes[gene].bases);
    let dir = tempfile::tempdir().unwrap();
    write_plate(
        dir.path(),
        &[
            (1, "D1", read(0), 30),
            (1, "D1", read(1), 30),
            (2, "D2", read(0), 30),
            (2, "D2", read(1), 30),
            // Gene C in reads cut to the gene: they agree on no flanks.
            (1, "D1", genes[2].bases.clone(), 30),
        ],
    );
    write_db(
        dir.path(),
        &[
            ("A*01", &genes[0].bases),
            ("B*01", &genes[1].bases),
            ("C*01", &genes[2].bases),
            ("D9*01", &short),
        ],
    );
    // What is said about the flanks, and every warning.
    let about_flanks = |said: &str| -> Vec<String> {
        said.lines()
            .filter(|line| {
                line.starts_with("warning") || line.starts_with("Flanks:") || line.starts_with("  ")
            })
            // Not the settings in effect, which differ.
            .filter(|line| !line.starts_with("  --") && !line.starts_with("  reads "))
            .filter(|line| !line.contains("donor"))
            .map(str::to_string)
            .collect()
    };
    let first = discover(dir.path(), "first.tsv", &["--min-length", "60"]);
    assert!(
        !first.contains("Using the flanks an earlier run learned"),
        "{first}"
    );
    let second = discover(
        dir.path(),
        "second.tsv",
        &["--min-length", "60", "--min-count", "4"],
    );
    assert!(
        second.contains("Using the flanks an earlier run learned"),
        "{second}"
    );
    let learned = about_flanks(&first);
    assert!(
        learned.iter().any(|line| line.contains("C*01 (30 reads)")),
        "{first}"
    );
    assert!(
        learned
            .iter()
            .any(|line| line.contains("take the flanks of another gene: C (6), D9 (0).")),
        "{first}"
    );
    let said_again = about_flanks(&second);
    for line in &learned {
        assert!(
            said_again.contains(line),
            "{line}\nnot said again:\n{second}"
        );
    }
    // Without flanks D9*01, of 12 bases, lies in reads by chance and is
    // not searched; a run that reuses this search database says so too.
    let as_they_are = [
        "--flank-before",
        "0",
        "--flank-after",
        "0",
        "--min-length",
        "10",
    ];
    let first = discover(dir.path(), "bare1.tsv", &as_they_are);
    let too_short = "warning: 1 allele is not searched: it is so short that it lies in reads by chance, and without flanks it cannot be told from chance: D9*01.";
    assert!(first.contains(too_short), "{first}");
    let second = discover(dir.path(), "bare2.tsv", &as_they_are);
    assert!(
        second.contains("Using the flanks an earlier run learned"),
        "{second}"
    );
    assert!(second.contains(too_short), "{second}");
}

/// The stored flanks belong to what the reads hold: other reads under the
/// same name, of the same size and with the same time of last change,
/// are learned anew.
#[test]
fn stored_flanks_are_used_only_for_the_reads_they_were_learned_from() {
    let mut generator = Generator(0x5eed_0009);
    let (a, b) = (
        Gene::new(&mut generator, 120),
        Gene::new(&mut generator, 120),
    );
    // Gene A between other bases on the second plate.
    let elsewhere = Gene {
        before: generator.sequence(40),
        bases: a.bases.clone(),
        after: generator.sequence(40),
    };
    let dir = tempfile::tempdir().unwrap();
    write_db(dir.path(), &[("A*01", &a.bases), ("B*01", &b.bases)]);
    write_plate(
        dir.path(),
        &[
            (1, "D1", a.read(&a.bases), 30),
            (1, "D1", b.read(&b.bases), 30),
        ],
    );
    let path = dir.path().join("reads.tsv");
    let written = std::fs::metadata(&path).unwrap();
    discover(dir.path(), "plate1.tsv", &["--min-length", "60"]);
    write_plate(
        dir.path(),
        &[
            (1, "D1", elsewhere.read(&a.bases), 30),
            (1, "D1", b.read(&b.bases), 30),
        ],
    );
    std::fs::File::options()
        .write(true)
        .open(&path)
        .unwrap()
        .set_modified(written.modified().unwrap())
        .unwrap();
    let again = std::fs::metadata(&path).unwrap();
    assert_eq!(
        (again.len(), again.modified().unwrap()),
        (written.len(), written.modified().unwrap())
    );
    let said = discover(dir.path(), "plate2.tsv", &["--min-length", "60"]);
    assert!(
        !said.contains("Using the flanks an earlier run learned"),
        "{said}"
    );
    assert_eq!(
        rows(dir.path(), "plate2.tsv"),
        [
            row(["D1", "A*01", "A*01", "0", "", "30", "120"]),
            row(["D1", "B*01", "B*01", "0", "", "30", "120"]),
        ]
    );
}

/// What an earlier run stored is used only while it holds what was
/// written: a file that was cut short since, or changed, is named and
/// made anew, and the result is the one of the first run.
#[test]
fn a_damaged_file_of_the_work_folder_is_named_and_made_anew() {
    let mut generator = Generator(0x5eed_000a);
    let genes = [
        Gene::new(&mut generator, 120),
        Gene::new(&mut generator, 120),
    ];
    let dir = tempfile::tempdir().unwrap();
    write_db(
        dir.path(),
        &[("A*01", &genes[0].bases), ("B*01", &genes[1].bases)],
    );
    let reads = genes.each_ref().map(|gene| gene.read(&gene.bases));
    write_plate(
        dir.path(),
        &[
            (1, "D1", reads[0].clone(), 30),
            (1, "D1", reads[1].clone(), 30),
        ],
    );
    let options = ["--min-length", "60"];
    discover(dir.path(), "first.tsv", &options);
    let expected = rows(dir.path(), "first.tsv");
    assert_eq!(expected.len(), 2);

    let stored = |name: &str| {
        let runs = dir.path().join(".immunediscover/alleles");
        let run = std::fs::read_dir(runs).unwrap().next().unwrap().unwrap();
        run.path().join(name)
    };
    // The search database without its last sequence; the table of the
    // flanks without its last row; a word of a stored message changed.
    let without_last = |text: &str, lines: usize| {
        let kept: Vec<&str> = text.lines().collect();
        kept[..kept.len() - lines].join("\n") + "\n"
    };
    type Damage<'a> = &'a dyn Fn(&str) -> String;
    let damages: [(&str, Damage); 3] = [
        ("db-with-flanks.fasta", &|text| without_last(text, 2)),
        ("db.flanks.tsv", &|text| without_last(text, 1)),
        ("db.flanks.said.tsv", &|text| {
            text.replace("alleles", "reads")
        }),
    ];
    for (number, (name, damage)) in damages.into_iter().enumerate() {
        let (again, used) = (format!("again{number}.tsv"), format!("used{number}.tsv"));
        let path = stored(name);
        let text = std::fs::read_to_string(&path).unwrap();
        assert_ne!(damage(&text), text, "{name}");
        std::fs::write(&path, damage(&text)).unwrap();
        let said = discover(dir.path(), &again, &options);
        assert!(
            said.contains(&format!("{name} no longer holds what was written to it")),
            "{said}"
        );
        assert!(
            !said.contains("Using the flanks an earlier run learned"),
            "{said}"
        );
        assert_eq!(rows(dir.path(), &again), expected, "{name}");
        assert_eq!(std::fs::read_to_string(&path).unwrap(), text, "{name}");
        // The files are whole again, and used.
        let said = discover(dir.path(), &used, &options);
        assert!(
            said.contains("Using the flanks an earlier run learned"),
            "{said}"
        );
    }
}

/// One base more or one fewer at an end of an allele, where the flank
/// beside it shows the same base: the read alone does not say whether the
/// flank or the allele differs. It is reported as a sequence of its own,
/// at the first base of the allele as at the last.
#[test]
fn a_base_more_or_fewer_is_reported_at_both_ends_of_an_allele() {
    let mut generator = Generator(0x5eed_000c);
    let mut gene = Gene::new(&mut generator, 120);
    // The flanks and the allele meet in GG and CC.
    gene.before.replace_range(37.., "TAG");
    gene.after.replace_range(..3, "CAT");
    gene.bases.replace_range(..2, "GA");
    gene.bases.replace_range(118.., "AC");
    let known = gene.bases.clone();
    let carried = [
        ("D1", format!("G{known}")),
        ("D2", format!("{known}C")),
        ("D3", known[1..].to_string()),
        ("D4", known[..119].to_string()),
    ];
    let dir = tempfile::tempdir().unwrap();
    let mut reads = vec![(5, "D5", gene.read(&known), 60)];
    for (well, (donor, sequence)) in carried.iter().enumerate() {
        reads.push((well + 1, donor, gene.read(&known), 40));
        reads.push((well + 1, donor, gene.read(sequence), 40));
    }
    write_plate(dir.path(), &reads);
    write_db(dir.path(), &[("A*01", &known)]);
    discover(dir.path(), "out.tsv", &["--min-length", "60"]);
    let found = table(dir.path().join("out.tsv.gz"));
    let (donors, sequences) = (column(&found, "donor"), column(&found, "sequence"));
    let counts = column(&found, "count");
    for (donor, sequence) in &carried {
        let of_donor: BTreeMap<&str, &str> = (0..found.nrows())
            .filter(|&row| donors[row] == *donor)
            .map(|row| (sequences[row].as_str(), counts[row].as_str()))
            .collect();
        let expected = BTreeMap::from([(known.as_str(), "40"), (sequence.as_str(), "40")]);
        assert_eq!(of_donor, expected, "{donor}");
    }
}

/// A base of a flank that was not read is no difference: the read counts
/// for the allele it holds, however short the allele is and however many
/// differences chance leaves it.
#[test]
fn a_base_of_a_flank_that_was_not_read_is_no_difference() {
    let mut generator = Generator(0x5eed_000d);
    let gene = Gene::new(&mut generator, 20);
    let other = changed(&changed(&gene.bases, 6).0, 13).0;
    // The same read with four letters N in either flank.
    let unread = |read: &str| {
        let mut bases = read.as_bytes().to_vec();
        for at in [36, 38, 40, 42, 69, 71, 73, 75] {
            bases[at] = b'N';
        }
        String::from_utf8(bases).unwrap()
    };
    let read = gene.read(&other);
    let dir = tempfile::tempdir().unwrap();
    write_plate(
        dir.path(),
        &[
            (1, "D1", gene.read(&gene.bases), 40),
            (2, "D2", read.clone(), 20),
            (2, "D2", unread(&read), 10),
        ],
    );
    write_db(dir.path(), &[("A*01", &gene.bases)]);
    let options = [
        "--flank-before",
        "12",
        "--flank-after",
        "12",
        "--min-length",
        "10",
        "--min-flank-identity",
        "0.5",
    ];
    discover(dir.path(), "out.tsv", &options);
    let found = table(dir.path().join("out.tsv.gz"));
    assert_eq!(column(&found, "sequence"), [gene.bases, other]);
    assert_eq!(column(&found, "count"), ["40", "30"]);
}

/// `--absorb-errors` finds more and loses nothing: an allele that passes
/// `--min-ratio` on the reads as they are is reported also when the
/// allele beside it is given reads back and the ratio falls below it.
#[test]
fn giving_reads_with_an_error_back_loses_no_allele() {
    let mut generator = Generator(0x5eed_000b);
    let gene = Gene::new(&mut generator, 120);
    // The second allele differs from the first in three bases.
    let second = [30, 60, 90]
        .iter()
        .fold(gene.bases.clone(), |bases, &at| changed(&bases, at).0);
    // A third allele that only passes with its reads given back.
    let third = [20, 50, 80]
        .iter()
        .fold(gene.bases.clone(), |bases, &at| changed(&bases, at).0);
    let mut reads = vec![
        (1, "D1", gene.read(&gene.bases), 100),
        (1, "D1", gene.read(&second), 21),
        (1, "D1", gene.read(&third), 19),
    ];
    // Reads with one error each: of the first allele 20, of the third 8.
    for (bases, errors) in [(&gene.bases, 20), (&third, 8)] {
        for error in 0..errors {
            reads.push((1, "D1", gene.read(&changed(bases, 3 + 5 * error).0), 1));
        }
    }
    let dir = tempfile::tempdir().unwrap();
    write_plate(dir.path(), &reads);
    write_db(
        dir.path(),
        &[("A*01", &gene.bases), ("A*02", &second), ("A*03", &third)],
    );
    let options = [
        "--min-length",
        "60",
        "--min-count",
        "5",
        "--min-ratio",
        "0.2",
    ];
    discover(dir.path(), "plain.tsv", &options);
    assert_eq!(
        rows(dir.path(), "plain.tsv"),
        [
            row(["D1", "A*01", "A*01", "0", "", "100", "120"]),
            row(["D1", "A*02", "A*02", "0", "", "21", "120"]),
        ]
    );
    let with_reads_given_back = [&options[..], &["--absorb-errors"]].concat();
    let said = discover(dir.path(), "absorbed.tsv", &with_reads_given_back);
    assert_eq!(
        rows(dir.path(), "absorbed.tsv"),
        [
            row(["D1", "A*01", "A*01", "0", "", "120", "120"]),
            row(["D1", "A*02", "A*02", "0", "", "21", "120"]),
            row(["D1", "A*03", "A*03", "0", "", "27", "120"]),
        ]
    );
    assert!(
        said.contains("Kept because the reads pass the thresholds as they are, although with the reads given back they do not: 1 row"),
        "{said}"
    );
    // A2 is reported, so it is not listed as lost to its flanks.
    assert!(!said.contains("spread over several versions"), "{said}");
}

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
        let donor = format!("D{well:02}");
        for gene in &genes {
            reads.add(well, &donor, &gene.read(&gene.alleles[0]), 30);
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
    let row = row_with(&found, &[("donor", "D01"), ("sequence", second)]);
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
        let donor = format!("D{well:02}");
        for gene in &genes {
            reads.add(well, &donor, &gene.read(&gene.alleles[0]), 30);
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
        .filter(|row| row["donor"] == "D01" && &row["sequence"] == second)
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
        let donor = format!("D{well:02}");
        for gene in &genes {
            reads.add(well, &donor, &gene.read(&gene.alleles[0]), 30);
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
        &[("donor", "D01"), ("allele_name", "IGHV1-1*02")],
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
        (last["donor"].as_str(), last["count"].as_str()),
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
            let donor = format!("D{well:02}");
            reads.add(well, &donor, &genes[0].read(&carried), 30);
            for gene in &genes[1..] {
                reads.add(well, &donor, &gene.read(&gene.alleles[0]), 30);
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
        let donor = format!("D{well:02}");
        for gene in &genes {
            reads.add(well, &donor, &gene.alleles[0], 30);
        }
        // Every second donor carries the other allele of the first gene
        // as well.
        if well % 2 == 0 {
            reads.add(well, &donor, &genes[0].alleles[1], 30);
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
        let donor = format!("D{well:02}");
        for _ in 0..30 {
            let read = format!(
                "{}{}{}",
                rng.sequence(30),
                genes[0].alleles[0],
                rng.sequence(40)
            );
            reads.add(well, &donor, &read, 1);
        }
        for gene in &genes[1..] {
            reads.add(well, &donor, &gene.read(&gene.alleles[0]), 30);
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

/// Three genes whose flanks begin alike behind them, as the recombination
/// signals of a locus do: the first of 90 bases, and what the test asks
/// about it.
fn genes_with_one_signal(generator: &mut Generator) -> Vec<Gene> {
    let mut genes: Vec<Gene> = (0..3).map(|_| Gene::new(generator, 90)).collect();
    for gene in &mut genes {
        gene.after.replace_range(..7, "CACAGTG");
    }
    genes[0].bases.replace_range(83.., "GTCATGA");
    genes
}

/// The sequences of a gene that a donor is reported with, each with its
/// reads.
fn sequences_of(dir: &Path, output: &str, gene: &str, donor: &str) -> BTreeMap<String, String> {
    let found = table(dir.join(output));
    let (donors, genes) = (column(&found, "donor"), column(&found, "gene"));
    let (sequences, counts) = (column(&found, "sequence"), column(&found, "count"));
    (0..found.nrows())
        .filter(|&row| donors[row] == donor && genes[row] == gene)
        .map(|row| (sequences[row].clone(), counts[row].clone()))
        .collect()
}

/// A new allele that is one base longer than a known one holds the known
/// one unchanged. Its reads say nothing about where the known allele
/// ends, and it is reported as it is, also where nearly every donor
/// carries it.
#[test]
fn a_longer_allele_is_not_cut_to_the_known_one_it_holds() {
    let mut generator = Generator(0x5eed_000e);
    let genes = genes_with_one_signal(&mut generator);
    let known = genes[0].bases.clone();
    let longer = format!("{known}T");
    let dir = tempfile::tempdir().unwrap();
    let mut reads = Vec::new();
    let donors = ["D1", "D2", "D3", "D4", "D5"];
    for (well, donor) in donors.iter().enumerate() {
        for other in &genes[1..] {
            reads.push((well + 1, *donor, other.read(&other.bases), 40));
        }
        let second = if *donor == "D1" { &known } else { &longer };
        reads.push((well + 1, donor, genes[0].read(second), 40));
        reads.push((well + 1, donor, genes[0].read(&longer), 40));
    }
    write_plate(dir.path(), &reads);
    write_db(
        dir.path(),
        &[
            ("A*01", &known),
            ("B*01", &genes[1].bases),
            ("C*01", &genes[2].bases),
        ],
    );
    let said = discover(dir.path(), "out.tsv", &["--min-length", "60"]);
    let of = |donor: &str| sequences_of(dir.path(), "out.tsv.gz", "A", donor);
    let counted = |sequence: &str, reads: &str| (sequence.to_string(), reads.to_string());
    assert_eq!(
        of("D1"),
        BTreeMap::from([counted(&known, "40"), counted(&longer, "40")])
    );
    for donor in &donors[1..] {
        assert_eq!(of(donor), BTreeMap::from([counted(&longer, "80")]));
    }
    // The run says which gene ended in two places, and what told it
    // which of them is the end.
    assert!(
        said.contains("A ends in two places by its reads: after the last base of its alleles stands CACAGTG in 40 reads and T + CACAGTG in 360 reads. T is taken for a base of the gene (a read with it holds a longer sequence, and is reported with it): the flanks of 2 other genes begin with CACAGTG too"),
        "{said}"
    );
}

/// A new allele that holds a known one of its gene which no donor
/// carries: the other alleles of the gene show where it ends.
#[test]
fn an_allele_that_no_donor_carries_is_not_found_in_a_longer_new_one() {
    let mut generator = Generator(0x5eed_000f);
    let genes = genes_with_one_signal(&mut generator);
    // The gene ends in GTCATGA. The new allele ends in GTCAGGA, and the
    // database has an entry that ends in GTCAGG.
    let carried = genes[0].bases.clone();
    let new = format!("{}GTCAGGA", &carried[..83]);
    let contained = new[..89].to_string();
    let dir = tempfile::tempdir().unwrap();
    let mut reads = vec![(1, "D1", genes[0].read(&new), 40)];
    reads.push((1, "D1", genes[0].read(&carried), 40));
    for well in 2..5 {
        reads.push((well, "D2", genes[0].read(&carried), 80));
    }
    write_plate(dir.path(), &reads);
    write_db(dir.path(), &[("A*01", &carried), ("A*02", &contained)]);
    discover(dir.path(), "out.tsv", &["--min-length", "60"]);
    let of_donor = sequences_of(dir.path(), "out.tsv.gz", "A", "D1");
    let expected = [&carried, &new].map(|sequence| (sequence.clone(), "40".to_string()));
    assert_eq!(of_donor, BTreeMap::from(expected));
}

/// A gene whose reads end in two places, with no other gene that would
/// tell which is its end: the run takes what most reads show, and warns.
#[test]
fn a_gene_whose_end_nothing_tells_is_named_with_the_choice_that_was_made() {
    let mut generator = Generator(0x5eed_0010);
    let genes = genes_with_one_signal(&mut generator);
    let known = genes[0].bases.clone();
    let dir = tempfile::tempdir().unwrap();
    let reads = [
        (1, "D1", genes[0].read(&known), 40),
        (2, "D2", genes[0].read(&format!("{known}T")), 80),
        (3, "D3", genes[0].read(&format!("{known}T")), 80),
    ];
    write_plate(dir.path(), &reads);
    write_db(dir.path(), &[("A*01", &known)]);
    let warning = "A ends in two places by its reads: after the last base of its alleles stands CACAGTG in 40 reads and T + CACAGTG in 160 reads. T is taken for a base of the flank (a read with it is reported without it), because more reads show it so: no other gene tells where this one ends, and its alleles in the database do not. If that is wrong, its sequences are reported with 1 base too few. An entry of the database that goes to the end of the gene decides it";
    let options = ["--min-length", "60"];
    let said = discover(dir.path(), "out.tsv", &options);
    assert!(said.contains(warning), "{said}");
    // A run that takes the flanks from the first one says it again.
    let said = discover(dir.path(), "again.tsv", &options);
    assert!(said.contains(warning), "{said}");
    // The database holds the longer sequence too: it decides.
    let longer = format!("{known}T");
    write_db(dir.path(), &[("A*01", &known), ("A*02", &longer)]);
    let said = discover(dir.path(), "decided.tsv", &options);
    assert!(!said.contains("ends in two places"), "{said}");
    let of = |donor: &str| sequences_of(dir.path(), "decided.tsv.gz", "A", donor);
    assert_eq!(of("D1"), BTreeMap::from([(known, "40".to_string())]));
    assert_eq!(of("D2"), BTreeMap::from([(longer, "80".to_string())]));
}

/// J genes: behind each stands a splice site of its own, so no other gene
/// tells where one ends. A new allele has the last base of `*01` twice, and
/// most reads show it. Both alleles of the database end before the splice
/// site, and that decides. Before, the number of reads did: the new allele
/// was reported as `*01`, and `*01` and `*02` each as a new allele, a base
/// short.
#[test]
fn the_alleles_of_the_database_choose_the_end_where_no_other_gene_does() {
    let mut generator = Generator(0x5eed_0013);
    let mut genes: Vec<Gene> = (0..3).map(|_| Gene::new(&mut generator, 60)).collect();
    for (gene, splice_site) in genes.iter_mut().zip(["GTAAGATG", "GTGAGTCC", "GTATGCTA"]) {
        gene.bases.replace_range(59.., "G");
        gene.after.replace_range(..8, splice_site);
    }
    let first = genes[0].bases.clone();
    let (second, _) = changed(&first, 20);
    let new = format!("{first}G");
    let donors = [
        ("D1", [&new, &new]),
        ("D2", [&new, &new]),
        ("D3", [&new, &second]),
        ("D4", [&first, &second]),
        ("D5", [&new, &first]),
    ];
    let mut reads = Vec::new();
    for (well, (donor, alleles)) in donors.iter().enumerate() {
        for gene in &genes[1..] {
            reads.push((well + 1, *donor, gene.read(&gene.bases), 80));
        }
        for allele in alleles {
            reads.push((well + 1, donor, genes[0].read(allele), 40));
        }
    }
    let dir = tempfile::tempdir().unwrap();
    write_plate(dir.path(), &reads);
    write_db(
        dir.path(),
        &[
            ("IGHJ1*01", &first),
            ("IGHJ1*02", &second),
            ("IGHJ2*01", &genes[1].bases),
            ("IGHJ3*01", &genes[2].bases),
        ],
    );
    let said = discover(dir.path(), "out.tsv", &["--min-length", "40"]);
    for (donor, alleles) in donors {
        let mut carried: BTreeMap<String, usize> = BTreeMap::new();
        for allele in alleles {
            *carried.entry(allele.clone()).or_default() += 40;
        }
        let carried: BTreeMap<String, String> = (carried.into_iter())
            .map(|(sequence, reads)| (sequence, reads.to_string()))
            .collect();
        assert_eq!(
            sequences_of(dir.path(), "out.tsv.gz", "IGHJ1", donor),
            carried,
            "{donor}: {said}"
        );
    }
    assert!(
        said.contains("IGHJ1 ends in two places by its reads: after the last base of its alleles stands GTAAGAT in 160 reads and G + GTAAGAT in 240 reads. G is taken for a base of the gene (a read with it holds a longer sequence, and is reported with it): the flank begins so beside 2 alleles of the gene in the database, and otherwise beside 1"),
        "{said}"
    );
}

/// A gene of which every donor carries an allele that is longer than the
/// one of the database: the reads show no other end of the gene, but the
/// flanks of the other genes say that it goes on. The gene is taken as
/// the database has it, and that is said.
#[test]
fn a_gene_that_goes_on_in_every_donor_is_named() {
    let mut generator = Generator(0x5eed_0012);
    let genes = genes_with_one_signal(&mut generator);
    let known = genes[0].bases.clone();
    let dir = tempfile::tempdir().unwrap();
    let reads = [
        (1, "D1", genes[0].read(&format!("{known}GA")), 80),
        (1, "D1", genes[1].read(&genes[1].bases), 80),
        (1, "D1", genes[2].read(&genes[2].bases), 80),
    ];
    write_plate(dir.path(), &reads);
    write_db(
        dir.path(),
        &[
            ("A*01", &known),
            ("B*01", &genes[1].bases),
            ("C*01", &genes[2].bases),
        ],
    );
    let said = discover(dir.path(), "out.tsv", &["--min-length", "60"]);
    assert!(
        said.contains("A may go on beyond its alleles in the database: after the last base of its alleles stands GA + CACAGTG in 80 reads, and the flanks of 2 other genes begin with CACAGTG. GA are taken for bases of the flank (a read with them is reported without them), because no donor shows the gene without them"),
        "{said}"
    );
    assert_eq!(
        sequences_of(dir.path(), "out.tsv.gz", "A", "D1"),
        BTreeMap::from([(known, "80".to_string())])
    );
}

/// A short allele that one error makes of another sequence is found in
/// the one donor that carries both, however many donors carry only the
/// other.
#[test]
fn a_rare_short_allele_does_not_take_its_gene_from_the_other_donors() {
    let mut generator = Generator(0x5eed_0011);
    let gene = Gene::new(&mut generator, 17);
    let new = changed(&gene.bases, 8).0;
    let donors: Vec<String> = (1..=60).map(|donor| format!("D{donor}")).collect();
    let mut reads = vec![(1, donors[0].as_str(), gene.read(&gene.bases), 40)];
    for (well, donor) in donors.iter().enumerate() {
        let copies = if well == 0 { 40 } else { 80 };
        reads.push((well + 1, donor, gene.read(&new), copies));
    }
    let dir = tempfile::tempdir().unwrap();
    write_plate(dir.path(), &reads);
    write_db(dir.path(), &[("A*01", &gene.bases)]);
    let options = [
        "--min-length",
        "10",
        "--flank-before",
        "40",
        "--flank-after",
        "40",
    ];
    discover(dir.path(), "out.tsv", &options);
    let of = |donor: &str| sequences_of(dir.path(), "out.tsv.gz", "A", donor);
    let known = (gene.bases.clone(), "40".to_string());
    assert_eq!(
        of("D1"),
        BTreeMap::from([known, (new.clone(), "40".to_string())])
    );
    for donor in &donors[1..] {
        assert_eq!(of(donor), BTreeMap::from([(new.clone(), "80".to_string())]));
    }
}

#[test]
fn an_allele_with_an_unread_base_is_the_nearest_of_what_fits_it() {
    // A*02 has an N where A*01 has a base, and differs from it elsewhere
    // too. Before, a read of A*02 was compared with A*01 alone and
    // reported as a new allele of it.
    let mut generator = Generator(0x4E4E);
    let gene = Gene::new(&mut generator, 120);
    let (second, _) = changed(&gene.bases, 30);
    let (second, _) = changed(&second, 31);
    let unread = format!("{}N{}", &second[..80], &second[81..]);
    let dir = tempfile::tempdir().unwrap();
    write_db(
        dir.path(),
        &[("IGHV1-1*01", &gene.bases), ("IGHV1-1*02", &unread)],
    );
    write_plate(
        dir.path(),
        &[
            (1, "D1", gene.read(&gene.bases), 30),
            (2, "D2", gene.read(&second), 30),
        ],
    );
    let said = discover(dir.path(), "out.tsv", &["--min-length", "60"]);
    let found = rows(dir.path(), "out.tsv");
    assert_eq!(found.len(), 2, "{found:?}");
    let of_second = found.iter().find(|row| row[0] == "D2").unwrap();
    assert!(is_new_of(of_second, "IGHV1-1*02"), "{of_second:?}");
    assert_eq!(of_second[2..4], ["IGHV1-1*02", "0"]);
    assert!(
        said.contains(&format!(
            "agrees with its nearest allele at every base the database tells of that allele, which holds bases that were not read (N): {}",
            of_second[1]
        )),
        "{said}"
    );
}

#[test]
fn a_gene_whose_only_allele_has_an_unread_base_is_found() {
    // Every read differs from the entry nowhere but in the base the
    // database does not tell. The piece of the entry with that base lies in
    // no read. Before, that was taken for a difference, the reads for
    // nearer than they could be, and the gene was gone.
    let mut generator = Generator(0x4E4F);
    let genes: Vec<Gene> = (0..3).map(|_| Gene::new(&mut generator, 120)).collect();
    let known = &genes[0].bases;
    let mut reads = Vec::new();
    for (well, donor) in [(1, "D1"), (2, "D2"), (3, "D3")] {
        reads.extend((genes.iter()).map(|gene| (well, donor, gene.read(&gene.bases), 40)));
    }
    for at in [0, 4, 60, 119] {
        let unread = format!("{}N{}", &known[..at], &known[at + 1..]);
        let dir = tempfile::tempdir().unwrap();
        write_plate(dir.path(), &reads);
        write_db(
            dir.path(),
            &[
                ("IGHV1-1*01", &unread),
                ("IGHV2-2*01", &genes[1].bases),
                ("IGHV3-3*01", &genes[2].bases),
            ],
        );
        let said = discover(dir.path(), "out.tsv", &["--min-length", "60"]);
        for donor in ["D1", "D2", "D3"] {
            assert_eq!(
                sequences_of(dir.path(), "out.tsv.gz", "IGHV1-1", donor),
                BTreeMap::from([(known.clone(), "40".to_string())]),
                "N at {at}: {said}"
            );
        }
    }
}

#[test]
fn a_run_without_flanks_says_what_it_does_not_see() {
    // The allele has a base more at its end: without flanks the reads
    // are cut where the known allele ends.
    let mut generator = Generator(0xF1A5);
    let gene = Gene::new(&mut generator, 120);
    let more = match gene.after.as_bytes()[0] {
        b'A' => "C",
        _ => "A",
    };
    let longer = format!("{}{more}", gene.bases);
    let dir = tempfile::tempdir().unwrap();
    write_db(dir.path(), &[("IGHV1-1*01", &gene.bases)]);
    write_plate(
        dir.path(),
        &[
            (1, "D1", gene.read(&longer), 30),
            (2, "D2", gene.read(&gene.bases), 40),
        ],
    );
    let warning = "Without flanks the reads do not show where a gene begins and ends";
    let without = ["--flank-before", "0", "--flank-after", "0"];
    let said = discover(
        dir.path(),
        "without.tsv",
        &[&["--min-length", "60"], &without[..]].concat(),
    );
    assert!(said.contains(warning), "{said}");
    let found = rows(dir.path(), "without.tsv");
    assert!(found.iter().all(|row| row[1] == "IGHV1-1*01"), "{found:?}");
    let said = discover(dir.path(), "with.tsv", &["--min-length", "60"]);
    assert!(!said.contains(warning), "{said}");
    let found = rows(dir.path(), "with.tsv");
    let of_first = found.iter().find(|row| row[0] == "D1").unwrap();
    assert!(is_new_of(of_first, "IGHV1-1*01"), "{of_first:?}");
}

/// Two genes that differ in one base, with other bases around them. The
/// donors carry new alleles of the second that are, by their own bases,
/// as near to the first gene or nearer to it.
#[test]
fn a_new_allele_is_of_the_gene_it_lies_in_up_to_the_genotype() {
    let mut generator = Generator(0x91ACE);
    let first = Gene::new(&mut generator, 120);
    let mut second = Gene::new(&mut generator, 120);
    second.bases = changed(&first.bases, 60).0;
    // A third base where the two genes differ, and the first gene with
    // one change elsewhere.
    let as_near = changed(&second.bases, 60).0;
    let nearer = changed(&first.bases, 30).0;
    let dir = tempfile::tempdir().unwrap();
    write_db(
        dir.path(),
        &[("IGHV1-1*01", &first.bases), ("IGHV2-2*01", &second.bases)],
    );
    let mut reads = Vec::new();
    for (well, donor, new) in [
        (1, "D1", &as_near),
        (2, "D2", &as_near),
        (3, "D3", &nearer),
        (4, "D4", &nearer),
    ] {
        reads.push((well, donor, first.read(&first.bases), 40));
        reads.push((well, donor, second.read(&second.bases), 40));
        reads.push((well, donor, second.read(new), 40));
    }
    write_plate(dir.path(), &reads);
    discover(dir.path(), "novel.tsv", &["--min-length", "60"]);
    let found = rows(dir.path(), "novel.tsv");
    for (donor, differences) in [("D1", "1"), ("D2", "1"), ("D3", "2"), ("D4", "2")] {
        let new: Vec<_> = found
            .iter()
            .filter(|row| row[0] == donor && is_new_of(row, "IGHV2-2*01"))
            .collect();
        assert_eq!(new.len(), 1, "{donor}: {found:?}");
        assert_eq!((&*new[0][3], &*new[0][5]), (differences, "40"), "{donor}");
    }
    assert_eq!(found.len(), 12, "{found:?}");

    for arguments in [
        &[
            "table",
            "to-fasta",
            "novel.tsv.gz",
            "novel.fasta",
            "--not-in",
            "db.fasta",
        ][..],
        &["fasta", "merge", "db.fasta", "novel.fasta", "plus.fasta"],
        &[
            "search",
            "exact",
            "reads.tsv",
            "plus.fasta",
            "exact.tsv",
            "-g",
            "V",
        ],
        &["analyze", "genotype", "exact.tsv.gz", "genotypes.tsv"],
    ] {
        quiet(dir.path(), arguments);
    }
    let called = table(dir.path().join("genotypes.tsv"));
    let mut called = common::rows(&called, &["gene", "genotype"]);
    called.sort();
    called.dedup();
    assert_eq!(
        called,
        [["IGHV1-1", "homozygous"], ["IGHV2-2", "heterozygous"]]
    );
}
