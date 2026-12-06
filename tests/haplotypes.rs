//! `analyze haplotypes` from the command line, on a cohort whose
//! chromosomes are known.

mod common;

use std::path::Path;

use common::{column, printed, run, table};

fn quiet(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments
        .iter()
        .chain(["--no-log", "--no-plot"].iter())
        .copied()
        .collect();
    printed(&run(dir, &all))
}

/// Sixty-three donors. Two neighbouring genes come in three versions of
/// the chromosome: `*01` with `*01`, `*02` with `*02`, and `*03` on a
/// chromosome that lacks the second gene. Every pair of versions is in
/// seven donors. Two more genes have two alleles each that have nothing
/// to do with them or with each other.
fn cohort() -> String {
    let versions = [
        ("IGHV1-30*01", Some("IGHV1-20*01")),
        ("IGHV1-30*02", Some("IGHV1-20*02")),
        ("IGHV1-30*03", None),
    ];
    let mut rows = String::from("case\tallele_name\tcount\n");
    for donor in 0..63 {
        let mut carried: Vec<String> = Vec::new();
        for version in [donor % 3, (donor / 3) % 3] {
            let (first, second) = versions[version];
            carried.push(first.to_string());
            carried.extend(second.map(str::to_string));
        }
        carried.push(format!("IGHV1-10*0{}", 1 + (donor / 9) % 2));
        carried.push(format!("IGHV1-10*0{}", 1 + (donor / 9 + donor) % 2));
        carried.push(format!("IGHV1-2*0{}", 1 + (donor / 5) % 2));
        carried.push(format!("IGHV1-2*0{}", 1 + (donor / 2) % 2));
        carried.sort();
        carried.dedup();
        for allele in carried {
            rows += &format!("D{donor:02}\t{allele}\t20\n");
        }
    }
    rows
}

#[test]
fn the_versions_of_a_stretch_are_found_with_their_chromosomes() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::write(at.join("alleles.tsv"), cohort()).unwrap();
    let said = quiet(
        at,
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "haplotypes.tsv",
            "--donors-output",
            "donors.tsv",
        ],
    );
    assert!(
        said.contains("Loaded 315 rows: 63 donors, 4 genes, 9 alleles")
            || said.contains("63 donors, 4 genes, 9 alleles"),
        "{said}"
    );
    assert!(
        said.contains("Stretches of two genes or more: 1, of 2 to 2 genes, with 2 of the 4 genes. Haplotypes on 4 chromosomes or more: 3"),
        "{said}"
    );
    let haplotypes = table(at.join("haplotypes.tsv"));
    assert_eq!(
        haplotypes.names(),
        [
            "locus",
            "stretch_id",
            "stretch_genes",
            "stretch_accounted",
            "haplotype_id",
            "chromosomes",
            "frequency",
            "donors",
            "donors_sure",
            "support",
            "common",
            "gene",
            "gene_at",
            "allele"
        ]
    );
    let cell = |name: &str, row: usize| column(&haplotypes, name)[row].clone();
    let rows: Vec<usize> = (0..haplotypes.nrows()).collect();
    // The genes stand as their names place them, from the far end.
    let mut genes: Vec<(String, String, String)> = rows
        .iter()
        .map(|&row| {
            (
                cell("gene_at", row),
                cell("gene", row),
                cell("stretch_id", row),
            )
        })
        .collect();
    genes.sort();
    genes.dedup();
    assert_eq!(
        genes,
        [
            ("1", "IGHV1-30", "1"),
            ("2", "IGHV1-20", "1"),
            ("3", "IGHV1-10", "2"),
            ("4", "IGHV1-2", "3")
        ]
        .map(|(at, gene, stretch)| (at.to_string(), gene.to_string(), stretch.to_string()))
    );
    // The stretch of two genes: its haplotypes, each on a third of the
    // 126 chromosomes. A haplotype is written gene by gene.
    let of_stretch: Vec<usize> = rows
        .iter()
        .copied()
        .filter(|&row| cell("stretch_id", row) == "1" && cell("common", row) == "true")
        .collect();
    let mut versions: Vec<(String, String)> = Vec::new();
    for id in ["1", "2", "3"] {
        let of: Vec<usize> = of_stretch
            .iter()
            .copied()
            .filter(|&row| cell("haplotype_id", row) == id)
            .collect();
        assert_eq!(of.len(), 2, "haplotype {id}");
        assert_eq!(cell("locus", of[0]), "IGH");
        assert_eq!(cell("stretch_genes", of[0]), "2");
        let chromosomes: f64 = cell("chromosomes", of[0]).parse().unwrap();
        assert!((chromosomes - 42.0).abs() < 2.0, "{chromosomes}");
        let frequency: f64 = cell("frequency", of[0]).parse().unwrap();
        assert!((frequency - 1.0 / 3.0).abs() < 0.02, "{frequency}");
        // Every donor's two versions are told apart here: its pair is sure.
        assert_eq!(cell("donors", of[0]), "35");
        assert_eq!(cell("donors_sure", of[0]), "35");
        assert_eq!(cell("support", of[0]), "strong");
        versions.push((cell("allele", of[0]), cell("allele", of[1])));
    }
    versions.sort();
    assert_eq!(
        versions,
        [
            ("IGHV1-30*01", "IGHV1-20*01"),
            ("IGHV1-30*02", "IGHV1-20*02"),
            // The chromosome without the second gene: no allele there.
            ("IGHV1-30*03", "")
        ]
        .map(|(first, second)| (first.to_string(), second.to_string()))
    );
    let accounted: f64 = cell("stretch_accounted", of_stretch[0]).parse().unwrap();
    assert!(accounted > 0.98, "{accounted}");

    // Every donor has its two haplotypes in every stretch.
    let donors = table(at.join("donors.tsv"));
    assert_eq!(
        donors.names(),
        [
            "case",
            "stretch_id",
            "haplotype_a",
            "haplotype_b",
            "probability",
            "alleles_missed",
            "alleles_left_out"
        ]
    );
    assert_eq!(donors.nrows(), 63 * 3);
    let id_of = |first: &str| -> String {
        let row = of_stretch
            .iter()
            .copied()
            .find(|&row| cell("allele", row) == first)
            .unwrap();
        cell("haplotype_id", row)
    };
    let pair_of = |case: &str| -> (String, String, f64) {
        let row = (0..donors.nrows())
            .find(|&row| {
                column(&donors, "case")[row] == case && column(&donors, "stretch_id")[row] == "1"
            })
            .unwrap();
        (
            column(&donors, "haplotype_a")[row].clone(),
            column(&donors, "haplotype_b")[row].clone(),
            column(&donors, "probability")[row].parse().unwrap(),
        )
    };
    // Donor 1 has the first and the second version, donor 0 the first twice.
    let mut expected = [id_of("IGHV1-30*01"), id_of("IGHV1-30*02")];
    expected.sort();
    let (a, b, probability) = pair_of("D01");
    assert_eq!([a, b], expected);
    assert!(probability > 0.95);
    let (a, b, _) = pair_of("D00");
    assert_eq!(
        [a.as_str(), b.as_str()],
        [id_of("IGHV1-30*01"), id_of("IGHV1-30*01")]
    );
    assert!(column(&donors, "alleles_missed")
        .iter()
        .all(String::is_empty));
}

#[test]
fn the_order_of_the_genes_can_come_from_a_file() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // The same cohort under names that tell no place.
    let renamed = cohort()
        .replace("IGHV1-30", "alpha")
        .replace("IGHV1-20", "beta")
        .replace("IGHV1-10", "gamma")
        .replace("IGHV1-2*", "delta*");
    std::fs::write(at.join("alleles.tsv"), renamed).unwrap();
    let said = quiet(at, &["analyze", "haplotypes", "alleles.tsv", "alone.tsv"]);
    assert!(
        said.contains("Genes whose place is not known: 4 (alpha, beta, delta, gamma)"),
        "{said}"
    );
    assert!(
        said.contains("Stretches of two genes or more: none"),
        "{said}"
    );
    let alone = table(at.join("alone.tsv"));
    assert!(column(&alone, "locus").iter().all(String::is_empty));
    assert!(column(&alone, "stretch_genes")
        .iter()
        .all(|genes| genes == "1"));

    // gamma stands between the two that go together: one stretch of
    // three would have to hold it, and it has nothing to do with them.
    std::fs::write(
        at.join("order.txt"),
        "# made up\ndelta\nalpha\nbeta\ngamma\n",
    )
    .unwrap();
    let said = quiet(
        at,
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
    let ordered = table(at.join("ordered.tsv"));
    let mut placed: Vec<(String, String, String)> = (0..ordered.nrows())
        .map(|row| {
            (
                column(&ordered, "gene_at")[row].clone(),
                column(&ordered, "gene")[row].clone(),
                column(&ordered, "locus")[row].clone(),
            )
        })
        .collect();
    placed.sort();
    placed.dedup();
    assert_eq!(
        placed,
        [
            ("1", "delta", "locus"),
            ("2", "alpha", "locus"),
            ("3", "beta", "locus"),
            ("4", "gamma", "locus")
        ]
        .map(|(at, gene, locus)| (at.to_string(), gene.to_string(), locus.to_string()))
    );
    let together: Vec<String> = (0..ordered.nrows())
        .filter(|&row| column(&ordered, "stretch_genes")[row] == "2")
        .map(|row| column(&ordered, "gene")[row].clone())
        .collect();
    assert!(together
        .iter()
        .all(|gene| gene == "alpha" || gene == "beta"));
    assert!(!together.is_empty());

    // A file that names no gene, and a table without the columns, are refused.
    std::fs::write(at.join("empty.txt"), "# nothing\n\n").unwrap();
    let refused = common::failed(
        at,
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "no.tsv",
            "--gene-order",
            "empty.txt",
            "--no-log",
        ],
    );
    assert!(
        refused.contains("names no genes") || refused.contains("empty"),
        "{refused}"
    );
    std::fs::write(at.join("other.tsv"), "donor\tallele\nD1\tA*01\n").unwrap();
    let refused = common::failed(
        at,
        &["analyze", "haplotypes", "other.tsv", "no.tsv", "--no-log"],
    );
    assert!(refused.contains("case"), "{refused}");
}

/// The row of a table with these values in these columns.
fn row_with(frame: &immunediscover::frame::Frame, wanted: &[(&str, &str)]) -> Option<usize> {
    (0..frame.nrows()).find(|&row| {
        wanted
            .iter()
            .all(|(name, value)| column(frame, name)[row] == *value)
    })
}

#[test]
fn two_alleles_at_a_time_on_how_many_chromosomes_they_lie_together() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::write(at.join("alleles.tsv"), cohort()).unwrap();
    let said = quiet(
        at,
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "haplotypes.tsv",
            "--pairs-output",
            "pairs.tsv",
            "--same-gene-output",
            "same-gene.tsv",
            "--blocks-output",
            "blocks.tsv",
        ],
    );
    // The blocks: each version of the two genes that go together, one
    // row per allele. The third version is a block with no allele of
    // the second gene.
    assert!(
        said.contains("Blocks of alleles that are inherited together, on 4 chromosomes or more: 3"),
        "{said}"
    );
    let blocks = table(at.join("blocks.tsv"));
    assert_eq!(
        blocks.names(),
        [
            "locus",
            "stretch_id",
            "block_id",
            "block_alleles",
            "chromosomes",
            "donors_sure",
            "support",
            "gene",
            "gene_at",
            "allele"
        ]
    );
    assert_eq!(blocks.nrows(), 6);
    let mut found: Vec<(String, String)> = (0..3)
        .map(|block| {
            let (first, second) = (2 * block, 2 * block + 1);
            assert_eq!(column(&blocks, "block_id")[first], (block + 1).to_string());
            assert_eq!(column(&blocks, "block_id")[second], (block + 1).to_string());
            assert_eq!(column(&blocks, "block_alleles")[first], "2");
            assert_eq!(column(&blocks, "gene")[first], "IGHV1-30");
            assert_eq!(column(&blocks, "gene")[second], "IGHV1-20");
            let chromosomes: f64 = column(&blocks, "chromosomes")[first].parse().unwrap();
            assert!((chromosomes - 42.0).abs() < 2.0, "{chromosomes}");
            assert_eq!(column(&blocks, "donors_sure")[first], "35");
            assert_eq!(column(&blocks, "support")[first], "strong");
            (
                column(&blocks, "allele")[first].clone(),
                column(&blocks, "allele")[second].clone(),
            )
        })
        .collect();
    found.sort();
    assert_eq!(
        found,
        [
            ("IGHV1-30*01".to_string(), "IGHV1-20*01".to_string()),
            ("IGHV1-30*02".to_string(), "IGHV1-20*02".to_string()),
            ("IGHV1-30*03".to_string(), String::new()),
        ]
    );
    let pairs = table(at.join("pairs.tsv"));
    assert_eq!(
        pairs.names(),
        [
            "locus",
            "stretch_id",
            "gene_a",
            "allele_a",
            "gene_b",
            "allele_b",
            "chromosomes_a",
            "chromosomes_b",
            "chromosomes_both",
            "chromosomes_both_expected",
            "a_with_b",
            "b_with_a",
            "donors_both",
            "donors_sure",
            "a_comes_with_b",
            "b_comes_with_a",
            "support"
        ]
    );
    let number = |name: &str, row: usize| -> f64 { column(&pairs, name)[row].parse().unwrap() };
    // Only the genes of a stretch of two or more: the two that go together.
    assert_eq!(pairs.nrows(), 3);
    assert!(column(&pairs, "stretch_id").iter().all(|id| id == "1"));
    assert!(column(&pairs, "gene_a")
        .iter()
        .all(|gene| gene == "IGHV1-30"));
    assert!(column(&pairs, "gene_b")
        .iter()
        .all(|gene| gene == "IGHV1-20"));
    for (first, second) in [
        ("IGHV1-30*01", "IGHV1-20*01"),
        ("IGHV1-30*02", "IGHV1-20*02"),
    ] {
        let row = row_with(&pairs, &[("allele_a", first), ("allele_b", second)]).unwrap();
        // Each on a third of the 126 chromosomes, always with the other.
        assert!((number("chromosomes_a", row) - 42.0).abs() < 2.0);
        assert!((number("chromosomes_both", row) - 42.0).abs() < 2.0);
        // A third of a third, if they had nothing to do with each other.
        assert!((number("chromosomes_both_expected", row) - 14.0).abs() < 1.5);
        assert!(number("a_with_b", row) > 0.97 && number("b_with_a", row) > 0.97);
        // 35 donors show both, and in all of them they are on one chromosome.
        assert_eq!(column(&pairs, "donors_both")[row], "35");
        assert_eq!(column(&pairs, "donors_sure")[row], "35");
        // Each comes with the other, and many donors are sure of it.
        assert_eq!(column(&pairs, "a_comes_with_b")[row], "true");
        assert_eq!(column(&pairs, "b_comes_with_a")[row], "true");
        assert_eq!(column(&pairs, "support")[row], "strong");
    }
    // The third version has no allele of the second gene: that is not seen in a donor.
    let none = row_with(&pairs, &[("allele_a", "IGHV1-30*03"), ("allele_b", "")]).unwrap();
    assert!(number("a_with_b", none) > 0.97);
    assert_eq!(column(&pairs, "donors_both")[none], "");
    assert_eq!(column(&pairs, "donors_sure")[none], "35");
    // The third version comes with the gene being absent; a chromosome
    // without the gene is the third version.
    assert_eq!(column(&pairs, "a_comes_with_b")[none], "true");
    assert_eq!(column(&pairs, "b_comes_with_a")[none], "true");

    // Two alleles of a gene on the two chromosomes of a donor are what is
    // expected: every such pair is listed, none as more than chance.
    let same = table(at.join("same-gene.tsv"));
    assert_eq!(
        same.names(),
        [
            "gene",
            "allele_a",
            "allele_b",
            "donors_a",
            "donors_b",
            "donors_both",
            "donors_both_expected",
            "p_value",
            "q_value",
            "more_than_chance"
        ]
    );
    let row = row_with(
        &same,
        &[("allele_a", "IGHV1-30*01"), ("allele_b", "IGHV1-30*02")],
    )
    .unwrap();
    assert_eq!(column(&same, "gene")[row], "IGHV1-30");
    assert_eq!(column(&same, "donors_a")[row], "35");
    assert_eq!(column(&same, "donors_both")[row], "14");
    assert!(column(&same, "more_than_chance")
        .iter()
        .all(|said| said == "false"));
    assert!(
        !said.contains("Two alleles of one gene in the same donors"),
        "{said}"
    );

    // A sequence that is no allele: seen in nearly every donor with the
    // allele it is a copy of.
    let mut with_copy = cohort();
    for donor in 0..63 {
        if (donor % 3 == 0 || (donor / 3) % 3 == 0) && donor % 10 != 0 {
            with_copy += &format!("D{donor:02}\tIGHV1-30*01_S1234\t3\n");
        }
    }
    std::fs::write(at.join("with-copy.tsv"), with_copy).unwrap();
    let said = quiet(
        at,
        &[
            "analyze",
            "haplotypes",
            "with-copy.tsv",
            "copy.tsv",
            "--same-gene-output",
            "copy-same-gene.tsv",
        ],
    );
    assert!(
        said.contains("Two alleles of one gene in the same donors more often than chance brings about: 1 pairs, the clearest IGHV1-30*01 and IGHV1-30*01_S1234 (30 of the 30 donors with the rarer one have both)"),
        "{said}"
    );
    assert!(
        said.contains("More than two alleles of a gene in a donor: 1 genes, the most in IGHV1-30"),
        "{said}"
    );
    let same = table(at.join("copy-same-gene.tsv"));
    let row = row_with(
        &same,
        &[
            ("allele_a", "IGHV1-30*01"),
            ("allele_b", "IGHV1-30*01_S1234"),
        ],
    )
    .unwrap();
    assert_eq!(column(&same, "donors_a")[row], "35");
    assert_eq!(column(&same, "donors_b")[row], "30");
    assert_eq!(column(&same, "donors_both")[row], "30");
    assert_eq!(column(&same, "more_than_chance")[row], "true");
    let q: f64 = column(&same, "q_value")[row].parse().unwrap();
    assert!(q < 1e-6, "{q}");
    assert_eq!(
        column(&same, "more_than_chance")
            .iter()
            .filter(|said| *said == "true")
            .count(),
        1
    );
}

#[test]
fn what_counts_as_common_and_as_missed_can_be_set() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    // The cohort under other column names.
    std::fs::write(
        at.join("alleles.tsv"),
        cohort().replace("case\tallele_name", "donor\tallele"),
    )
    .unwrap();
    quiet(
        at,
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "strict.tsv",
            "--case-column",
            "donor",
            "--allele-column",
            "allele",
            "--min-chromosomes",
            "50",
            "--missed",
            "0",
        ],
    );
    // Every version of the two genes that go together is on 42
    // chromosomes: none is common from 50.
    let strict = table(at.join("strict.tsv"));
    let versions: Vec<usize> = (0..strict.nrows())
        .filter(|&row| column(&strict, "stretch_genes")[row] == "2")
        .collect();
    assert_eq!(versions.len(), 6);
    for &row in &versions {
        assert_eq!(column(&strict, "common")[row], "false");
        assert_eq!(column(&strict, "stretch_accounted")[row], "0.0");
    }
    // The haplotypes of the donors are written all the same.
    assert!(row_with(&strict, &[("allele", "IGHV1-30*03"), ("donors", "35")]).is_some());

    // A result is not written over a table it is made from, nor two results into one file.
    for arguments in [
        &["analyze", "haplotypes", "alleles.tsv", "alleles.tsv"][..],
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "out.tsv",
            "--case-column",
            "donor",
            "--allele-column",
            "allele",
            "--donors-output",
            "same.tsv",
            "--pairs-output",
            "same.tsv",
        ][..],
    ] {
        let mut all = arguments.to_vec();
        all.push("--no-log");
        common::failed(at, &all);
    }
    assert!(!at.join("out.tsv").exists());
}
