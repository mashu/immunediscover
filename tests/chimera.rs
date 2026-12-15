//! `analyze chimera` from the command line: what the answers rest on,
//! and the table it is given.

mod common;

use std::path::Path;

use common::{column, failed, printed, run, table};

fn quiet(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments
        .iter()
        .chain(["--no-log", "--no-plot"].iter())
        .copied()
        .collect();
    printed(&run(dir, &all))
}

fn refused(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments
        .iter()
        .chain(["--no-log", "--no-plot"].iter())
        .copied()
        .collect();
    failed(dir, &all)
}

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
    let mut rows = String::from("well\tcase\tallele_name\tsequence\tcount\n");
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
    let mut rows = String::from("well\tcase\tallele_name\tsequence\tcount\n");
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
        "well\tcase\tallele_name\tsequence\tcount\n\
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
        "well\tcase\tgene\tallele_name\tsequence\tcount\n\
         {}\tD1\tG\tG*01\t{SHORT_ALLELE}\t{}\n\
         {}\tD1\tG\tG*02\t{other}\t{}\n\
         {}\tD1\tG\tG*01_S1\t{join}\t{}\n\
         {}\tD2\tG\tG*01\t{SHORT_ALLELE}\t{}\n",
        wells[0], counts[0], wells[1], counts[1], wells[2], counts[2], wells[3], counts[3]
    )
}

const SHEET: &str = "forward_index\treverse_index\tcase\nACGTAC\tTTGGCC\tD1\nACGTAC\tGGCCAA\tD2\n";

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
