//! `analyze chimera` from the command line: what the answers rest on,
//! and the table it is given.

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use common::*;

/// `sequence` with the bases at `places` changed.
fn changed(sequence: &str, places: &[usize]) -> String {
    let mut bases = sequence.as_bytes().to_vec();
    for &at in places {
        bases[at] = match bases[at] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    String::from_utf8(bases).unwrap()
}

/// The rows of the result whose `allele_name` is `name`, as
/// `(chimera, chimera_in_donor, chimera_probability)`.
fn answers(path: &Path, name: &str) -> Vec<(String, String, String)> {
    let result = table(path.to_path_buf());
    let names = column(&result, "allele_name");
    let chimera = column(&result, "chimera");
    let in_donor = column(&result, "chimera_in_donor");
    let probability = column(&result, "chimera_probability");
    (0..names.len())
        .filter(|&row| names[row] == name)
        .map(|row| {
            (
                chimera[row].clone(),
                in_donor[row].clone(),
                probability[row].clone(),
            )
        })
        .collect()
}

/// 296 random bases (Python's `random.Random(11)`).
const ALLELE: &str = "TTTCCTCATGCAATTCAAAACCATGTCCGTAATGTAGGCGAAATAGTAAACCATTTTACGGAGGATACCAAATTCCTCCTTATTCAGGACCTAACCTGAGGTAAACCAGGTCTCTCCGCCCCCTTATAAAAGCTGTTGCACCTAGCCAAGTTCAACGGCAGCTGCAATGGAAATAGGCAATGACGGATATATATTAAAAAGTGTTTTAAGATACATTGAGGCCCGTTCGTGCTCCTCGCCCTGAAGCATTGCTTTGTGAAGAGGGACTTCAGCCAATAGACCTGCATACCGGCTCA";

#[test]
fn a_sequence_a_single_base_from_one_of_its_two_is_unclear_however_far_apart_its_bases_lie() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // Four genes whose two alleles differ at two bases, 16, 100, 180 and
    // 260 bases apart. The join of the two between these bases is a
    // single base from each: one copying error in either gives it too.
    // Before, the two that lie far apart were `yes`: the probability of
    // the model rises with the distance (0.55 and 0.64 here).
    let mut rows = String::from("well\tdonor\tallele_name\tsequence\tcount\n");
    for (gene, (first, second)) in [(140, 156), (100, 200), (60, 240), (20, 280)]
        .into_iter()
        .enumerate()
    {
        let gene = gene + 1;
        let other = changed(ALLELE, &[first, second]);
        let middle = (first + second) / 2;
        let join = format!("{}{}", &ALLELE[..middle], &other[middle..]);
        for donor in 0..3 {
            let well = 10 * gene + donor;
            rows += &format!("{well}\tD{well}\tG{gene}*01\t{ALLELE}\t500\n");
            rows += &format!("{well}\tD{well}\tG{gene}*02\t{other}\t400\n");
            rows += &format!("{well}\tD{well}\tG{gene}*01_S{gene}\t{join}\t20\n");
        }
    }
    std::fs::write(at.join("found.tsv"), rows).unwrap();
    quiet(at, &["analyze", "chimera", "found.tsv", "judged.tsv"]);
    for gene in 1..=4 {
        let found = answers(&at.join("judged.tsv.gz"), &format!("G{gene}*01_S{gene}"));
        assert_eq!(found.len(), 3, "G{gene}");
        for (chimera, in_donor, _) in &found {
            assert_eq!(chimera, "unclear", "G{gene}");
            assert_eq!(in_donor, "unclear", "G{gene}");
        }
    }
    // The answer is still `yes` for a join with three bases of each.
    let other = changed(ALLELE, &[30, 60, 90, 200, 230, 260]);
    let join = format!("{}{}", &ALLELE[..148], &other[148..]);
    let mut rows = String::from("well\tdonor\tallele_name\tsequence\tcount\n");
    for donor in 0..3 {
        rows += &format!("{donor}\tD{donor}\tG*01\t{ALLELE}\t500\n");
        rows += &format!("{donor}\tD{donor}\tG*02\t{other}\t400\n");
        rows += &format!("{donor}\tD{donor}\tG*01_S1\t{join}\t20\n");
    }
    std::fs::write(at.join("three.tsv"), rows).unwrap();
    quiet(at, &["analyze", "chimera", "three.tsv", "three-judged.tsv"]);
    let found = answers(&at.join("three-judged.tsv.gz"), "G*01_S1");
    assert!(
        found
            .iter()
            .all(|(chimera, in_donor, _)| chimera == "yes" && in_donor == "yes"),
        "{found:?}"
    );
}

/// 200 random bases (Python's `random.Random(21)`).
const READ_ALLELE: &str = "CTTGTCTCCAAGTACCCATTTAGTAGACAAATCGTTCCATCACCAATTCGCTGGTTGTTGAACTATACGACCGGGGCACACTGCACTCAGTTCCCATTTAGAGGATCCTAGCCTAGCTACGCGTTTGCGCATCAGGCTGTCCCATACATCAAGCGGTTCCCCTCAAATTATCCGGACTCGGTAAGGGCAGCGAGTAAATA";

#[test]
fn a_base_that_was_not_read_in_a_sequence_of_the_well_says_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // A clear join of G*01 and G*02, three bases of each, in a well that
    // also holds the join itself with one base not read (G*03, more
    // reads). G*03 explains the join as well as the two together do,
    // which leaves a chimera unlikely. The probability worked out apart
    // from the program (the model of CHMMera written out in Python) is
    // 0.00114 when the N says nothing, and 0.0203 when it counts as a
    // wrong base, which the program wrote before.
    let other = changed(READ_ALLELE, &[20, 40, 60, 140, 160, 180]);
    let join = format!("{}{}", &READ_ALLELE[..100], &other[100..]);
    let unread = format!("{}N{}", &join[..120], &join[121..]);
    let rows = format!(
        "well\tdonor\tallele_name\tsequence\tcount\n\
         1\tD1\tG*01\t{READ_ALLELE}\t500\n\
         1\tD1\tG*02\t{other}\t400\n\
         1\tD1\tG*03\t{unread}\t300\n\
         1\tD1\tG*01_S1\t{join}\t20\n"
    );
    std::fs::write(at.join("found.tsv"), rows).unwrap();
    quiet(at, &["analyze", "chimera", "found.tsv", "judged.tsv"]);
    let found = answers(&at.join("judged.tsv.gz"), "G*01_S1");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].2, "0.0011", "{found:?}");
    assert_eq!(found[0].0, "unclear", "{found:?}");
}

/// 120 random bases (Python's `random.Random(3)`).
const SHORT_ALLELE: &str = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTGGGATGATCAGTGGGTAAAGG";

/// A well with G*01, G*02 (six bases apart) and their join, three bases
/// of each, with these counts and wells; a second donor has G*01.
fn plate(counts: [&str; 4], wells: [&str; 4]) -> String {
    let other = changed(SHORT_ALLELE, &[10, 20, 30, 90, 100, 110]);
    let join = format!("{}{}", &SHORT_ALLELE[..60], &other[60..]);
    format!(
        "well\tdonor\tgene\tallele_name\tsequence\tcount\n\
         {}\tD1\tG\tG*01\t{SHORT_ALLELE}\t{}\n\
         {}\tD1\tG\tG*02\t{other}\t{}\n\
         {}\tD1\tG\tG*01_S1\t{join}\t{}\n\
         {}\tD2\tG\tG*01\t{SHORT_ALLELE}\t{}\n",
        wells[0], counts[0], wells[1], counts[1], wells[2], counts[2], wells[3], counts[3]
    )
}

const SHEET: &str = "forward_index\treverse_index\tdonor\nACGTAC\tTTGGCC\tD1\nACGTAC\tGGCCAA\tD2\n";

#[test]
fn a_count_that_is_no_whole_number_is_refused_before_anything_is_done() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // Before, an empty cell or text was 0 reads without a word, and the
    // join was answered `no`.
    for (cell, what) in [
        ("", "has nothing in the column count"),
        (
            "many",
            "has 'many' in the column count, which is not a whole number",
        ),
        (
            "20.9",
            "has '20.9' in the column count, which is not a whole number",
        ),
        (
            "-3",
            "has '-3' in the column count, which is not a whole number",
        ),
    ] {
        std::fs::write(
            at.join("found.tsv"),
            plate([cell, "400", "20", "30"], ["1", "1", "1", "2"]),
        )
        .unwrap();
        let said = refused(at, &["analyze", "chimera", "found.tsv", "judged.tsv"]);
        assert!(said.contains("found.tsv: line 2 "), "{cell:?}: {said}");
        assert!(said.contains(what), "{cell:?}: {said}");
        assert!(!said.contains("different sequences"), "{cell:?}: {said}");
        assert!(!at.join("judged.tsv.gz").exists(), "{cell:?}");
    }
    // A whole number written with a fraction of nought is one.
    std::fs::write(
        at.join("found.tsv"),
        plate(["500.0", "400.0", "20.0", "30.0"], ["1", "1", "1", "2"]),
    )
    .unwrap();
    quiet(at, &["analyze", "chimera", "found.tsv", "judged.tsv"]);
    let found = answers(&at.join("judged.tsv.gz"), "G*01_S1");
    assert_eq!(found[0].0, "yes", "{found:?}");
}

#[test]
fn with_an_index_sheet_the_wells_are_read_once_and_before_anything_is_done() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::write(at.join("indices.tsv"), SHEET).unwrap();
    // Wells that are names, not rows of the sheet: refused before the
    // sequences are judged. Before, the command judged and reported
    // every sequence and then failed without naming the file.
    std::fs::write(
        at.join("found.tsv"),
        plate(["500", "400", "20", "30"], ["A1", "A1", "A1", "A2"]),
    )
    .unwrap();
    let said = refused(
        at,
        &[
            "analyze",
            "chimera",
            "found.tsv",
            "judged.tsv",
            "--indices",
            "indices.tsv",
        ],
    );
    assert!(
        said.contains("found.tsv: line 2 has 'A1' in the column well, which is not a whole number"),
        "{said}"
    );
    assert!(!said.contains("different sequences"), "{said}");
    assert!(!at.join("judged.tsv.gz").exists());
    // Counts written as 500.0 are read as with no sheet. Before, the
    // sheet made the command fail on them after all the work.
    std::fs::write(
        at.join("found.tsv"),
        plate(["500.0", "400.0", "20.0", "30.0"], ["1", "1", "1", "2"]),
    )
    .unwrap();
    let said = quiet(
        at,
        &[
            "analyze",
            "chimera",
            "found.tsv",
            "judged.tsv",
            "--indices",
            "indices.tsv",
        ],
    );
    assert!(said.contains("Reads from other wells: of 4 rows"), "{said}");
    let found = answers(&at.join("judged.tsv.gz"), "G*01_S1");
    assert_eq!(found[0].0, "yes", "{found:?}");
}

/// `sequence` with other bases at `places`: C for an A, A for any other.
fn with_other_bases(sequence: &str, places: &[usize]) -> String {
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
    let second = with_other_bases(&first, &[5, 14, 23, 84, 94, 112]);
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
            rows: String::from("well\tdonor\tgene\tallele_name\tsequence\tcount\n"),
        }
    }

    fn add(&mut self, well: usize, donor: &str, name: &str, sequence: &str, count: usize) {
        let gene = name.split('*').next().unwrap();
        let _ = writeln!(
            self.rows,
            "{well}\t{donor}\t{gene}\t{name}\t{sequence}\t{count}"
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
        let donor_name = format!("D{donor}");
        found.add(donor, &donor_name, "IGHV9-1*01", &first, 500);
        found.add(donor, &donor_name, "IGHV9-1*02", &second, 400);
        found.add(donor, &donor_name, "IGHV9-1*01_S1", &join, 20);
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
    for (well, donor) in [(1, "D1"), (2, "D1"), (3, "D2"), (4, "D3")] {
        found.add(well, donor, "IGHV9-1*01", &first, 500);
        found.add(well, donor, "IGHV9-1*02", &second, 400);
        found.add(well, donor, "IGHV9-1*01_S1", &join, 20);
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
    let third = with_other_bases(&second, &[8]);
    let mut found = Sequences::new();
    for donor in 1..=2 {
        let donor_name = format!("D{donor}");
        found.add(donor, &donor_name, "IGHV9-1*01", &first, 500);
        found.add(donor, &donor_name, "IGHV9-1*03", &third, 400);
        found.add(donor, &donor_name, "IGHV9-1*02", &second, 400);
        found.add(donor, &donor_name, "IGHV9-1*01_S1", &join, 20);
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
        "forward_index\treverse_index\tdonor\nAAAA\tCCCC\tD1\nGGGG\tTTTT\tD2\nACAC\tGTGT\tD3\n",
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
        let donor_name = format!("D{donor:02}");
        for (g, (allele, depth)) in genes.iter().zip(depths).enumerate() {
            let reads = (depth * (0.7 + 0.6 * uniform(&mut rng))) as usize;
            found.add(
                donor,
                &donor_name,
                &format!("IGHV{}-1*01", g + 1),
                allele,
                reads,
            );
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
                            &donor_name,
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
fn chimeras_of_two_alleles_that_are_nearly_alike_are_no_copying_errors() {
    let dir = tempfile::tempdir().unwrap();
    let truth = 3.0 * 0.002 / (1.0 + 3.0 * 0.002);
    // Beside the copies with one error, every well holds two alleles that
    // differ at three bases, and both of the chimeras of them that differ
    // from the first at one base, with 60 reads each: twenty times what an
    // error at that base would have.
    let mut found = Sequences {
        rows: plate_with_copying_errors(0.005),
    };
    let first = Generator(0xA11E_1E50).sequence(300);
    let second = changed(&first, &[60, 150, 240]);
    for donor in 1..=40 {
        let donor_name = format!("D{donor:02}");
        for (name, sequence, reads) in [
            ("IGHV8-1*01", &first, 1500),
            ("IGHV8-1*02", &second, 1400),
            ("IGHV8-1*01_S1", &changed(&first, &[60]), 60),
            ("IGHV8-1*01_S2", &changed(&first, &[240]), 60),
        ] {
            found.add(donor, &donor_name, name, sequence, reads);
        }
    }
    let rows = judged(
        dir.path(),
        "found",
        &found.rows,
        &["--error-rate-from-plate"],
    );
    // Before, the chimeras were measured on as errors.
    let measured = number(&rows[0], "chimera_error_rate");
    assert!(
        (measured / truth - 1.0).abs() < 0.15,
        "measured {measured}, true {truth}"
    );
    for row in rows_with(&rows, &[("allele_name", "IGHV8-1*01_S1")]) {
        assert_eq!(row["chimera_start"], "IGHV8-1*02", "{row:?}");
        assert_eq!(row["chimera_end"], "IGHV8-1*01", "{row:?}");
    }
}

#[test]
fn the_sheet_of_another_plate_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::write(at.join("indices.tsv"), SHEET).unwrap();
    let rows = plate(["500", "400", "20", "30"], ["1", "1", "1", "2"]);
    for (donor, wells, why) in [
        // The donor of well 2 is another one than in the sheet: the wells
        // of a second plate, numbered from 1 as well.
        (
            "P2_D2",
            "2",
            "found.tsv: well 2 has donor P2_D2, and the index sheet indices.tsv names donor D2 for that well",
        ),
        (
            "D2",
            "3",
            "found.tsv: well 3 has donor D2, and the index sheet indices.tsv has only 2 wells",
        ),
    ] {
        let rows = rows.replace("\n2\tD2\t", &format!("\n{wells}\t{donor}\t"));
        std::fs::write(at.join("found.tsv"), rows).unwrap();
        let arguments = ["analyze", "chimera", "found.tsv", "judged.tsv"];
        let said = refused(at, &[&arguments[..], &["--indices", "indices.tsv"]].concat());
        assert!(said.contains(why), "{said}");
        assert!(!at.join("judged.tsv.gz").exists());
    }
}

#[test]
fn a_table_that_does_not_show_its_limits_gives_no_error_rate() {
    let dir = tempfile::tempdir().unwrap();
    let [first, second, join] = two_alleles_and_their_join();
    let rows = |header: &str, more: &str| -> String {
        let mut rows = format!("well\tdonor\tallele_name\tsequence\tcount{header}\n");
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

/// A sequence with a letter that is no base, and one in small letters:
/// older tables can hold both.
#[test]
fn sequences_with_other_letters_than_the_four_bases_are_read() {
    let dir = tempfile::tempdir().unwrap();
    let [first, second, join] = two_alleles_and_their_join();
    let unread = format!("{}N{}", &first[..30], &first[31..]);
    let mut found = Sequences::new();
    for donor in 1..=3 {
        let donor_name = format!("D{donor}");
        found.add(donor, &donor_name, "IGHV9-1*01", &first, 500);
        found.add(donor, &donor_name, "IGHV9-1*02", &second, 400);
        found.add(donor, &donor_name, "IGHV9-1*01_S1", &join, 20);
        found.add(donor, &donor_name, "IGHV9-1*01_S2", &unread, 12);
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
    let row = row_with(&called, &[("donor", "D1")]);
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

#[test]
fn a_chimera_is_not_taken_for_what_another_chimera_was_made_from() {
    // A donor with an allele of one gene and both alleles of another,
    // which differ at three bases near the end. Copying changes over from
    // the first gene to either allele alike, so the well holds both
    // chimeras. The one with fewer reads begins like the other one for
    // longer than like the allele both begin with. Before, that made the
    // other chimera one of the two it was joined from: it had 30 reads
    // beside 35, as much as an allele, and was answered `no`.
    let dir = tempfile::tempdir().unwrap();
    let first = changed(ALLELE, &[30, 60, 90, 160, 230, 250]);
    let second = changed(&first, &[200, 210, 220]);
    let join = |end: &str| format!("{}{}", &ALLELE[..148], &end[148..]);
    let mut found = Sequences::new();
    for donor in 1..=3 {
        let donor_name = format!("D{donor}");
        found.add(donor, &donor_name, "IGHV1-2*01", ALLELE, 1000);
        found.add(donor, &donor_name, "IGHV1-3*01", &first, 800);
        found.add(donor, &donor_name, "IGHV1-3*02", &second, 850);
        found.add(donor, &donor_name, "IGHV1-3*01_S1", &join(&first), 30);
        found.add(donor, &donor_name, "IGHV1-3*02_S2", &join(&second), 35);
    }
    let rows = judged(dir.path(), "both", &found.rows, &[]);
    for (name, end) in [
        ("IGHV1-3*01_S1", "IGHV1-3*01"),
        ("IGHV1-3*02_S2", "IGHV1-3*02"),
    ] {
        for row in rows_with(&rows, &[("allele_name", name)]) {
            assert_eq!(row["chimera_start"], "IGHV1-2*01", "{name}");
            assert_eq!(row["chimera_end"], end, "{name}");
            assert_eq!(row["chimera"], "yes", "{name}: {}", row["chimera_reason"]);
        }
    }
}

/// Ten donors in the wells 1 to 10 with two alleles and 60 reads of
/// their join, and a donor in another well with `stray` reads of the
/// join and neither allele: what is answered for the join, and why.
fn with_a_stray(well: usize, stray: usize, sheet: Option<&str>) -> (String, String) {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let other = changed(ALLELE, &[30, 60, 90, 200, 230, 260]);
    let join = format!("{}{}", &ALLELE[..148], &other[148..]);
    let mut found = Sequences::new();
    for donor in 1..=10 {
        let donor_name = format!("D{donor}");
        found.add(donor, &donor_name, "IGHV1-2*01", ALLELE, 1000);
        found.add(donor, &donor_name, "IGHV1-2*02", &other, 800);
        found.add(donor, &donor_name, "IGHV1-2*01_S1", &join, 60);
    }
    let donor_name = format!("D{well}");
    found.add(well, &donor_name, "IGHV1-2*01_S1", &join, stray);
    let mut options = Vec::new();
    if let Some(sheet) = sheet {
        std::fs::write(at.join("indices.tsv"), sheet).unwrap();
        options = vec!["--indices", "indices.tsv"];
    }
    let rows = judged(at, "stray", &found.rows, &options);
    let row = &rows_with(&rows, &[("allele_name", "IGHV1-2*01_S1"), ("well", "1")])[0];
    (row["chimera"].clone(), row["chimera_reason"].clone())
}

#[test]
fn a_few_reads_of_a_chimera_in_another_well_do_not_make_it_an_allele() {
    // The sheet of a plate whose twelve columns have a forward index each
    // and whose rows have a reverse index each.
    let sheet = |unique: bool| {
        let mut rng = Generator(0x5EE7);
        let forward: Vec<String> = (0..96).map(|_| rng.sequence(12)).collect();
        let reverse: Vec<String> = (0..96).map(|_| rng.sequence(12)).collect();
        let mut text = String::from("forward_index\treverse_index\tdonor\n");
        for well in 0..96 {
            let (f, r) = if unique {
                (well, well)
            } else {
                (well % 12, well / 12)
            };
            let _ = writeln!(text, "{}\t{}\tD{}", forward[f], reverse[r], well + 1);
        }
        text
    };
    let (shared, unique) = (sheet(false), sheet(true));
    // Five reads in a well that shares its reverse index with the ten:
    // they can have come from there. Before, this one donor made the
    // answer `no`, with and without the sheet.
    let (answer, reason) = with_a_stray(12, 5, Some(&shared));
    assert_eq!(answer, "yes", "{reason}");
    assert!(
        reason.contains("1 donor more has it without two such sequences"),
        "{reason}"
    );
    // Without the sheet it cannot be told, and that is what is said.
    let (answer, reason) = with_a_stray(12, 5, None);
    assert_eq!(answer, "unclear", "{reason}");
    assert!(reason.contains("(--indices)"), "{reason}");
    // In a well far from the ten that shares no index with them, the
    // reads are its own.
    let (answer, reason) = with_a_stray(60, 5, Some(&unique));
    assert_eq!(answer, "no", "{reason}");
    // And so are more than a tenth of what the others have.
    for sheet in [Some(&*shared), None] {
        let (answer, reason) = with_a_stray(12, 20, sheet);
        assert_eq!(answer, "no", "{reason}");
    }
}
