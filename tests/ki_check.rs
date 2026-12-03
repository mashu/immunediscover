//! The KI check (`ki-check`) on a check folder made up for the test.
//!
//! The folder has the layout of `ImmuneDiscover-IGH-2026-Check`, filled
//! with the synthetic plate: database alleles, and alleles held out of the
//! database that discovery has to find again. Nothing comes from real
//! samples.

use std::fmt::Write as _;
use std::path::Path;
use std::process::{Command, Output};

use immunediscover::seq::unique_name;

mod common;
use common::*;

const V_READS: &str = "data/KI/KI_IMD_IGHV_old38-42.demultiplexed.combined.tsv.gz";
const DJ_READS: &str = "data/KI/KI_IMD_IGHDJ_old38-42.demultiplexed.combined.tsv.gz";
const V_FASTA: &str = "data/db/KI+1KGP-IGHV-SHORT.fasta";
const D_FASTA: &str = "data/db/KI+1KGP-IGHD-SHORT.fasta";
const J_FASTA: &str = "data/db/KI+1KGP-IGHJ-SHORT.fasta";
const ALLELES: &str = "data/db/alleles.tsv";

/// One gene segment of the made-up D and J plate: known alleles, and one
/// allele outside the database carried by four donors.
struct Segment {
    known: Vec<(String, String)>,
    /// Name (with its `_S` number) and sequence of the held-out allele.
    held_out: (String, String),
    before: String,
    after: String,
}

impl Segment {
    fn fasta(&self) -> String {
        let mut text = String::new();
        for (name, bases) in self.known.iter().chain([&self.held_out]) {
            let _ = writeln!(text, ">{name}\n{bases}");
        }
        text
    }

    /// Thirty reads per allele and donor; donors 1 to 4 carry the
    /// held-out allele as well.
    fn reads(&self, table: &mut String, number: &mut usize) {
        for donor in 1..=12 {
            let carried = self
                .known
                .iter()
                .map(|(_, bases)| bases)
                .chain((donor <= 4).then_some(&self.held_out.1));
            for bases in carried {
                for _ in 0..30 {
                    *number += 1;
                    let _ = writeln!(
                        table,
                        "{donor}\tD{donor:02}\tr{number}\t{}{bases}{}",
                        self.before, self.after
                    );
                }
            }
        }
    }
}

fn d_segment() -> Segment {
    let nearest = "GGTATAGTGGGAGCTAC";
    let held_out = "GGTATAGTGGGAGGTAC";
    Segment {
        known: vec![
            ("IGHD1-1*01".into(), nearest.into()),
            ("IGHD2-2*01".into(), "AGGATATTGTAGTGGTGGTAGC".into()),
            (
                "IGHD3-3*01".into(),
                "GTATTACTATGGTTCGGGGAGTTATTATAAC".into(),
            ),
        ],
        held_out: (unique_name("IGHD1-1*01", held_out), held_out.into()),
        before: "TTTTTTCCCCCCGGGGGGGGTTTTTGTACTGATCGATCACACTGTG".into(),
        after: "CACAGTGTTGACCGATGACACAAAAACCAAACCCGGGTTTAAA".into(),
    }
}

fn j_segment() -> Segment {
    let mut generator = Generator(0x1B87_3593_CC9E_2D51);
    let known: Vec<(String, String)> = (1..=3)
        .map(|j| (format!("IGHJ{j}*01"), generator.sequence(52)))
        .collect();
    let held_out = substitute(&known[1].1, 20);
    Segment {
        held_out: (unique_name(&known[1].0, &held_out), held_out),
        known,
        before: generator.sequence(40),
        after: generator.sequence(40),
    }
}

/// A check folder; returns the names of the held-out alleles (V, D, J).
fn check_folder(root: &Path) -> [String; 3] {
    let (plate_dir, plate) = demultiplexed();
    for folder in ["data/KI", "data/db"] {
        std::fs::create_dir_all(root.join(folder)).unwrap();
    }
    std::fs::copy(plate_dir.path().join("demux.tsv.gz"), root.join(V_READS)).unwrap();
    let held_out_v = unique_name(
        &format!("{}*01", plate.genes[NOVEL_GENE].name),
        &plate.novel,
    );
    let mut v_fasta = std::fs::read_to_string(plate_dir.path().join("db.fasta")).unwrap();
    let _ = writeln!(v_fasta, ">{held_out_v}\n{}", plate.novel);
    std::fs::write(root.join(V_FASTA), v_fasta).unwrap();

    let (d, j) = (d_segment(), j_segment());
    let mut reads = String::from("well\tcase\tname\tgenomic_sequence\n");
    let mut number = 0;
    d.reads(&mut reads, &mut number);
    j.reads(&mut reads, &mut number);
    // The program reads plain and compressed tables alike, by content.
    std::fs::write(root.join(DJ_READS), reads).unwrap();
    std::fs::write(root.join(D_FASTA), d.fasta()).unwrap();
    std::fs::write(root.join(J_FASTA), j.fasta()).unwrap();

    let held_out = [held_out_v, d.held_out.0, j.held_out.0];
    let mut alleles = String::from("db_name\tcohort\n");
    for name in &held_out {
        let _ = writeln!(alleles, "{name}\tKI");
    }
    std::fs::write(root.join(ALLELES), alleles).unwrap();
    held_out
}

/// Run `ki-check` from an empty folder of its own.
fn ki_check(
    arguments: &[&str],
    folder_in_environment: Option<&Path>,
) -> (Output, tempfile::TempDir) {
    let started_in = tempfile::tempdir().unwrap();
    let mut command = Command::new(env!("CARGO_BIN_EXE_ki-check"));
    command
        .args(arguments)
        .current_dir(started_in.path())
        .env_remove("KI_CHECK_ROOT");
    if let Some(folder) = folder_in_environment {
        command.env("KI_CHECK_ROOT", folder);
    }
    (command.output().expect("ki-check starts"), started_in)
}

/// The row of a gene segment in the table of the verdict.
fn row(text: &str, segment: &str) -> Vec<String> {
    text.lines()
        .skip_while(|line| !line.starts_with("Segment"))
        .find(|line| line.split_whitespace().next() == Some(segment))
        .unwrap_or_else(|| panic!("no row for {segment} in:\n{text}"))
        .split_whitespace()
        .take(5)
        .map(str::to_string)
        .collect()
}

#[test]
fn the_held_out_alleles_of_v_d_and_j_are_found_again() {
    let folder = tempfile::tempdir().unwrap();
    let held_out = check_folder(folder.path());
    let root = folder.path().to_str().unwrap();

    let (output, started_in) = ki_check(&[root], None);
    let text = printed(&output);
    assert!(output.status.success(), "{text}");
    for segment in ["V", "D", "J"] {
        // Targets, recovered, missed, other new sequences.
        assert_eq!(row(&text, segment), [segment, "1", "1", "0", "0"], "{text}");
    }
    assert!(
        text.contains("All 3 target alleles were recovered.\n\nPASS"),
        "{text}"
    );
    assert!(
        text.contains("reads assigned by the built-in aligner"),
        "{text}"
    );

    // Everything is written in the check folder, nothing where the
    // command was started.
    let results = folder.path().join("analysis_results_rs");
    for name in [
        "KI-alleles-V.tsv.gz",
        "KI-alleles-D.tsv.gz",
        "KI-alleles-J.tsv.gz",
        "analysis-V.txt",
        "analysis-D.txt",
        "analysis-J.txt",
        "final_report.txt",
        "work",
    ] {
        assert!(results.join(name).exists(), "{name}");
    }
    assert_eq!(std::fs::read_dir(started_in.path()).unwrap().count(), 0);
    let report = std::fs::read_to_string(results.join("final_report.txt")).unwrap();
    assert!(report.contains("PASS"), "{report}");
    // The result tables name the held-out alleles as the database would.
    for (segment, name) in ["V", "D", "J"].iter().zip(&held_out) {
        let found = table(results.join(format!("KI-alleles-{segment}.tsv.gz")));
        assert!(column(&found, "allele_name").contains(name), "{name}");
    }

    // The folder can be named once in the environment, and the tables of
    // a run can be scored again without discovery.
    let (output, _) = ki_check(&["--skip-discover"], Some(folder.path()));
    let text = printed(&output);
    assert!(output.status.success(), "{text}");
    assert!(text.contains("KI check of the result tables in"), "{text}");
    assert!(
        text.contains("All 3 target alleles were recovered."),
        "{text}"
    );

    // The report on the evidence columns reads the unfiltered table that
    // discovery writes for it.
    let (output, _) = ki_check(&[root, "--genes", "V", "--evidence"], None);
    let text = printed(&output);
    assert!(output.status.success(), "{text}");
    assert!(results.join("evidence-V.txt").is_file(), "{text}");
    assert!(results.join("KI-alleles-V.unfiltered.tsv.gz").is_file());
    // It says what the plate shows of joins, and names no donor.
    let report = std::fs::read_to_string(results.join("evidence-V.txt")).unwrap();
    assert!(
        report.contains("== Sequences that could be two sequences joined"),
        "{report}"
    );
    assert!(
        report.contains("of the reads its two sequences allow"),
        "{report}"
    );
    if std::env::var_os("SHOW_REPORT").is_some() {
        println!("{report}");
    }

    // The legacy assignment by BLAST is checked the same way, in a folder
    // of its own.
    if !blastn_available() {
        eprintln!("check with BLAST skipped: blastn is not on the PATH");
        return;
    }
    let other = folder.path().join("with_blast");
    let (output, _) = ki_check(
        &[
            root,
            "--assign-with",
            "blast",
            "--out-dir",
            other.to_str().unwrap(),
        ],
        None,
    );
    let text = printed(&output);
    assert!(output.status.success(), "{text}");
    assert!(text.contains("reads assigned by BLAST"), "{text}");
    assert!(
        text.contains("All 3 target alleles were recovered.\n\nPASS"),
        "{text}"
    );
    assert!(other.join("KI-alleles-J.tsv.gz").is_file());
}

#[test]
fn a_held_out_allele_that_is_not_found_fails_the_check_and_is_named() {
    let folder = tempfile::tempdir().unwrap();
    check_folder(folder.path());
    let root = folder.path().to_str().unwrap();
    // An allele of the cohort that no donor of the plate carries.
    let absent_bases = Generator(0x5851_F42D_4C95_7F2D).sequence(300);
    let absent = unique_name("IGHV4-1*01", &absent_bases);
    let add = |file: &str, text: String| {
        let path = folder.path().join(file);
        let mut all = std::fs::read_to_string(&path).unwrap();
        all.push_str(&text);
        std::fs::write(path, all).unwrap();
    };
    add(V_FASTA, format!(">{absent}\n{absent_bases}\n"));
    add(ALLELES, format!("{absent}\tKI\n"));

    let (output, _) = ki_check(&[root, "--genes", "V"], None);
    let text = printed(&output);
    assert!(!output.status.success(), "{text}");
    assert_eq!(row(&text, "V"), ["V", "2", "1", "1", "0"], "{text}");
    assert!(
        text.contains(&format!(
            "1 of 2 target alleles was not recovered:\n  V  {absent}\n\nFAIL: 1 of 2 target alleles was not recovered."
        )),
        "{text}"
    );

    // Misses can be allowed; the allele is still named.
    let (output, _) = ki_check(
        &[root, "--genes", "V", "--skip-discover", "--allow-misses"],
        None,
    );
    let text = printed(&output);
    assert!(output.status.success(), "{text}");
    assert!(text.contains(&format!("  V  {absent}\n\nPASS")), "{text}");
}

#[test]
fn what_is_missing_is_said_before_anything_runs() {
    let (output, _) = ki_check(&[], None);
    assert!(!output.status.success());
    assert!(
        printed(&output).contains("export KI_CHECK_ROOT="),
        "{}",
        printed(&output)
    );

    let folder = tempfile::tempdir().unwrap();
    check_folder(folder.path());
    std::fs::remove_file(folder.path().join(DJ_READS)).unwrap();
    std::fs::remove_file(folder.path().join(ALLELES)).unwrap();
    let (output, _) = ki_check(&[folder.path().to_str().unwrap()], None);
    let text = printed(&output);
    assert!(!output.status.success());
    assert!(
        text.contains(&format!(
            "The KI check needs files that are not in {}:\n  {ALLELES}\n  {DJ_READS}\n",
            folder.path().canonicalize().unwrap().display()
        )),
        "{text}"
    );
    // Nothing was run, nothing was written.
    assert!(!folder.path().join("analysis_results_rs").exists());
    // Without D and J their reads are not needed.
    assert!(!text.contains("discover alleles"));
}
