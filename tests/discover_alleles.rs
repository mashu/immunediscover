//! `discover alleles` from the command line, on made-up plates: entries
//! of the database that are pieces of longer entries, reads cut to the
//! gene, the edges of a read, letters that are no bases, reads that hold
//! two genes, and what a run that reuses stored flanks says and uses.
//!
//! Every read is built from known parts (bases before the gene, the gene,
//! bases after it), so what the table must say follows from how the
//! plate was made.

mod common;

use std::path::Path;

use common::{column, failed, printed, run, table, Generator};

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

fn reverse_complement(bases: &str) -> String {
    bases
        .bytes()
        .rev()
        .map(|base| match base {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            other => other as char,
        })
        .collect()
}

/// The table of reads: `copies` reads of every (well, donor, read).
fn write_reads(dir: &Path, reads: &[(usize, &str, String, usize)]) {
    let mut text = String::from("well\tcase\tname\tgenomic_sequence\n");
    let mut number = 0;
    for (well, donor, read, copies) in reads {
        for _ in 0..*copies {
            number += 1;
            text.push_str(&format!("{well}\t{donor}\tr{number}\t{read}\n"));
        }
    }
    std::fs::write(dir.join("reads.tsv"), text).unwrap();
}

fn write_fasta(dir: &Path, entries: &[(&str, &str)]) {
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
        "case",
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
        write_reads(with_piece.path(), &reads);
        write_fasta(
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
        write_reads(without.path(), &reads);
        write_fasta(without.path(), &[("A*01", &a.bases), ("B*01", &b.bases)]);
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
        write_reads(dir.path(), &reads);
        write_fasta(dir.path(), &database);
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
    write_reads(
        dir.path(),
        &[
            (1, "D1", a.read(&a.bases), 30),
            (1, "D1", b.read(&b.bases), 30),
            (2, "D2", a.read(&a.bases[10..]), 30),
            (2, "D2", b.read(&b.bases), 30),
        ],
    );
    write_fasta(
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
    write_reads(dir.path(), &reads);
    write_fasta(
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
    write_reads(
        dir.path(),
        &[
            (1, "D1", a.read(&a.bases), 30),
            (1, "D1", b.read(&b.bases), 30),
        ],
    );
    write_fasta(dir.path(), &[("A*02", &a.bases[10..]), ("B*01", &b.bases)]);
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
    write_reads(dir.path(), &reads);
    write_fasta(dir.path(), &[("D1*01", &d1), ("D2*01", &d2)]);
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
    assert!(!refused.contains("Built-in aligner"), "{refused}");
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
    write_reads(
        dir.path(),
        &[
            (1, "D1", a.read(&a.bases), 30),
            (1, "D1", b.read(&b.bases), 30),
        ],
    );
    write_fasta(dir.path(), &[("A*01", &a.bases), ("B*01", &b.bases)]);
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
            write_reads(
                dir.path(),
                &[
                    (1, "D1", good.clone(), 30),
                    (1, "D1", odd, 1),
                    (1, "D1", b.read(&b.bases), 30),
                ],
            );
            write_fasta(dir.path(), &[("A*01", &a.bases), ("B*01", &b.bases)]);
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
    write_reads(dir.path(), &[(1, "D1", good.clone(), 30)]);
    let mut odd = a.bases.clone();
    odd.replace_range(60..61, "R");
    write_fasta(dir.path(), &[("A*01", &odd), ("B*01", &b.bases)]);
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
        write_reads(
            dir.path(),
            &[
                (1, "D1", both, 30),
                (1, "D1", read(2), 30),
                (2, "D2", read(0), 30),
                (2, "D2", read(1), 30),
                (2, "D2", read(2), 30),
            ],
        );
        write_fasta(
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
    write_reads(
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
    write_fasta(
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
    write_fasta(dir.path(), &[("A*01", &a.bases), ("B*01", &b.bases)]);
    write_reads(
        dir.path(),
        &[
            (1, "D1", a.read(&a.bases), 30),
            (1, "D1", b.read(&b.bases), 30),
        ],
    );
    let path = dir.path().join("reads.tsv");
    let written = std::fs::metadata(&path).unwrap();
    discover(dir.path(), "plate1.tsv", &["--min-length", "60"]);
    write_reads(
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
