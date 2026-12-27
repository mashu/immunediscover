//! `analyze haplotypes` from the command line, on a cohort whose
//! chromosomes are known.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;

use common::*;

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
    let mut rows = String::from("donor\tallele_name\tcount\n");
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
            "stretch_settled",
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
    // Every fit settled.
    assert!(rows
        .iter()
        .all(|&row| cell("stretch_settled", row) == "true"));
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
            "donor",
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
    let pair_of = |donor: &str| -> (String, String, f64) {
        let row = (0..donors.nrows())
            .find(|&row| {
                column(&donors, "donor")[row] == donor && column(&donors, "stretch_id")[row] == "1"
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
    assert!(refused.contains("donor"), "{refused}");
}

/// A made-up cohort of 48 donors and 8 genes whose names tell no
/// place. A chromosome is one of five ancestral ones at its beginning and
/// one of them from the fifth gene on, now and then from another gene; it
/// lacks a gene now and then, and an allele of a donor is not seen now
/// and then. The table, and the genes in their order.
fn mosaics(seed: u64) -> (String, Vec<String>) {
    let mut rng = common::Generator(seed);
    let genes: Vec<String> = (1..=8).map(|at| format!("gene{at:02}")).collect();
    let ancestors: Vec<Vec<usize>> = (0..5)
        .map(|_| {
            (0..genes.len())
                .map(|_| match rng.below(25) {
                    0 => 0,
                    1..=12 => 1,
                    13..=20 => 2,
                    _ => 3,
                })
                .collect()
        })
        .collect();
    let mut rows = String::from("donor\tallele_name\n");
    for donor in 0..48 {
        let mut pair = Vec::new();
        for _ in 0..2 {
            let mut states = ancestors[rng.below(5)].clone();
            let at = match rng.below(5) {
                0 => 1 + rng.below(genes.len() - 1),
                _ => 4,
            };
            states[at..].clone_from_slice(&ancestors[rng.below(5)][at..]);
            pair.push(states);
        }
        for (gene, name) in genes.iter().enumerate() {
            let mut shown: Vec<usize> = pair
                .iter()
                .map(|states| states[gene])
                .filter(|&state| state != 0 && rng.below(30) != 0)
                .collect();
            shown.sort_unstable();
            shown.dedup();
            for state in shown {
                rows += &format!("D{donor:02}\t{name}*0{state}\n");
            }
        }
    }
    (rows, genes)
}

/// The cells of these columns in a row.
fn cells(frame: &immunediscover::frame::Frame, row: usize, names: &[&str]) -> Vec<String> {
    names
        .iter()
        .map(|name| column(frame, name)[row].clone())
        .collect()
}

/// A haplotype or a block as the alleles it is made of: gene and allele.
type Alleles = BTreeSet<(String, String)>;
/// A stretch as its genes, in the order of their names.
type Genes = Vec<String>;
/// What a table says in some of its columns, cell by cell.
type Cells = Vec<String>;
/// A donor in a stretch: the donor, the stretch, its two haplotypes, and
/// how likely they are with the alleles missed and left out.
type OfDonor = (String, Genes, Vec<Alleles>, Cells);

/// What the four tables of a run say, with nothing in it that goes by
/// the order in which the genes are listed: no numbers of stretches,
/// haplotypes, blocks or places, and what is said of two alleles said of
/// the two in the order of their names.
#[derive(Debug, PartialEq)]
struct Said {
    /// Stretch by stretch: every haplotype with what the table says of it.
    haplotypes: BTreeMap<Genes, BTreeMap<Alleles, Cells>>,
    donors: BTreeSet<OfDonor>,
    blocks: BTreeSet<(Genes, Alleles, Cells)>,
    /// Two alleles at a time: what is said of each, the stretch, and
    /// what is said of the two together.
    pairs: BTreeSet<Vec<Cells>>,
}

fn said_by(at: &Path, order: &str, name: &str) -> Said {
    let file = |kind: &str| format!("{name}.{kind}.tsv");
    quiet(
        at,
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            &file("haplotypes"),
            "--gene-order",
            order,
            "--donors-output",
            &file("donors"),
            "--blocks-output",
            &file("blocks"),
            "--pairs-output",
            &file("pairs"),
        ],
    );
    let haplotypes = table(at.join(file("haplotypes")));
    // The genes of every stretch, and the alleles of every haplotype.
    let mut genes_of: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut alleles_of: BTreeMap<(String, String), Alleles> = BTreeMap::new();
    let mut about: BTreeMap<(String, String), Vec<String>> = BTreeMap::new();
    for row in 0..haplotypes.nrows() {
        let key = cells(&haplotypes, row, &["stretch_id", "haplotype_id"]);
        let key = (key[0].clone(), key[1].clone());
        let gene = cells(&haplotypes, row, &["gene", "allele"]);
        genes_of
            .entry(key.0.clone())
            .or_default()
            .insert(gene[0].clone());
        alleles_of
            .entry(key.clone())
            .or_default()
            .insert((gene[0].clone(), gene[1].clone()));
        about.insert(
            key,
            cells(
                &haplotypes,
                row,
                &[
                    "locus",
                    "stretch_genes",
                    "stretch_accounted",
                    "chromosomes",
                    "frequency",
                    "donors",
                    "donors_sure",
                    "support",
                    "common",
                ],
            ),
        );
    }
    let stretch = |id: &str| -> Vec<String> { genes_of[id].iter().cloned().collect() };
    let mut by_stretch: BTreeMap<Vec<String>, BTreeMap<Alleles, Vec<String>>> = BTreeMap::new();
    for (key, about) in &about {
        by_stretch
            .entry(stretch(&key.0))
            .or_default()
            .insert(alleles_of[key].clone(), about.clone());
    }
    let donors = table(at.join(file("donors")));
    let listed = |cell: &str| -> Vec<String> {
        let mut names: Vec<String> = cell
            .split(';')
            .filter(|name| !name.is_empty())
            .map(str::to_string)
            .collect();
        names.sort();
        names
    };
    let of_donors = (0..donors.nrows())
        .map(|row| {
            let row = cells(
                &donors,
                row,
                &[
                    "donor",
                    "stretch_id",
                    "haplotype_a",
                    "haplotype_b",
                    "probability",
                    "alleles_missed",
                    "alleles_left_out",
                ],
            );
            let mut pair = vec![
                alleles_of[&(row[1].clone(), row[2].clone())].clone(),
                alleles_of[&(row[1].clone(), row[3].clone())].clone(),
            ];
            pair.sort();
            let mut rest = vec![row[4].clone()];
            rest.push(listed(&row[5]).join(";"));
            rest.push(listed(&row[6]).join(";"));
            (row[0].clone(), stretch(&row[1]), pair, rest)
        })
        .collect();
    let blocks = table(at.join(file("blocks")));
    let mut of_block: BTreeMap<(String, String), (Alleles, Vec<String>)> = BTreeMap::new();
    for row in 0..blocks.nrows() {
        let key = cells(&blocks, row, &["stretch_id", "block_id"]);
        let gene = cells(&blocks, row, &["gene", "allele"]);
        let block = of_block
            .entry((key[0].clone(), key[1].clone()))
            .or_default();
        block.0.insert((gene[0].clone(), gene[1].clone()));
        block.1 = cells(
            &blocks,
            row,
            &[
                "locus",
                "block_alleles",
                "chromosomes",
                "donors_sure",
                "support",
            ],
        );
    }
    let of_blocks = of_block
        .into_iter()
        .map(|((id, _), (alleles, about))| (stretch(&id), alleles, about))
        .collect();
    let pairs = table(at.join(file("pairs")));
    let of_pairs = (0..pairs.nrows())
        .map(|row| {
            let one = |a: &str, b: &str| {
                cells(
                    &pairs,
                    row,
                    &[
                        &format!("gene_{a}"),
                        &format!("allele_{a}"),
                        &format!("chromosomes_{a}"),
                        &format!("{a}_with_{b}"),
                        &format!("{a}_comes_with_{b}"),
                    ],
                )
            };
            let mut two = vec![one("a", "b"), one("b", "a")];
            two.sort();
            two.push(stretch(&column(&pairs, "stretch_id")[row]));
            two.push(cells(
                &pairs,
                row,
                &[
                    "locus",
                    "chromosomes_both",
                    "chromosomes_both_expected",
                    "donors_both",
                    "donors_sure",
                    "support",
                ],
            ));
            two
        })
        .collect();
    Said {
        haplotypes: by_stretch,
        donors: of_donors,
        blocks: of_blocks,
        pairs: of_pairs,
    }
}

#[test]
fn the_end_of_the_locus_the_genes_are_listed_from_decides_nothing() {
    for seed in [1, 2, 3] {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let (rows, genes) = mosaics(seed);
        std::fs::write(at.join("alleles.tsv"), rows).unwrap();
        std::fs::write(at.join("one.txt"), genes.join("\n") + "\n").unwrap();
        let turned: Vec<&str> = genes.iter().rev().map(String::as_str).collect();
        std::fs::write(at.join("other.txt"), turned.join("\n") + "\n").unwrap();
        let (one, other) = (
            said_by(at, "one.txt", "one"),
            said_by(at, "other.txt", "other"),
        );
        // There is something to compare: more than one stretch, some of
        // several genes, with haplotypes, blocks and pairs.
        assert!(one.haplotypes.len() > 1);
        assert!(one.haplotypes.keys().any(|genes| genes.len() > 1));
        assert!(!one.blocks.is_empty() && !one.pairs.is_empty());
        assert_eq!(one.donors.len(), 48 * one.haplotypes.len());
        assert_eq!(one, other);
        // The places follow the list: the first gene of the one is the last
        // of the other.
        let place = |name: &str, gene: &str| -> String {
            let haplotypes = table(at.join(format!("{name}.haplotypes.tsv")));
            let row = row_index(&haplotypes, &[("gene", gene)]).expect("the gene is listed");
            column(&haplotypes, "gene_at")[row].clone()
        };
        assert_eq!(place("one", "gene01"), "1");
        assert_eq!(place("other", "gene01"), "8");
    }
}

/// The row of a table with these values in these columns.
fn row_index(frame: &immunediscover::frame::Frame, wanted: &[(&str, &str)]) -> Option<usize> {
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
        let row = row_index(&pairs, &[("allele_a", first), ("allele_b", second)]).unwrap();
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
    let none = row_index(&pairs, &[("allele_a", "IGHV1-30*03"), ("allele_b", "")]).unwrap();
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
    let row = row_index(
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
    let row = row_index(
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
        cohort().replace("donor\tallele_name", "donor\tallele"),
    )
    .unwrap();
    quiet(
        at,
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "strict.tsv",
            "--donor-column",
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
    assert!(row_index(&strict, &[("allele", "IGHV1-30*03"), ("donors", "35")]).is_some());

    // A result is not written over a table it is made from, nor two results into one file.
    for arguments in [
        &["analyze", "haplotypes", "alleles.tsv", "alleles.tsv"][..],
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "out.tsv",
            "--donor-column",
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

/// Donors that show these alleles, one row each, and the order of the
/// genes they belong to.
fn shown(at: &Path, donors: &[(&str, Vec<String>)], genes: usize) {
    let mut rows = String::from("donor\tallele_name\n");
    for (donor, alleles) in donors {
        for allele in alleles {
            rows += &format!("{donor}\t{allele}\n");
        }
    }
    std::fs::write(at.join("alleles.tsv"), rows).unwrap();
    let order: Vec<String> = (1..=genes).map(|gene| format!("gene{gene:02}")).collect();
    std::fs::write(at.join("order.txt"), order.join("\n") + "\n").unwrap();
}

#[test]
fn a_haplotype_on_as_many_chromosomes_as_the_limit_is_common() {
    // Four donors show the first and the second allele of every gene,
    // twenty nothing but the second: the four carry the haplotype of the
    // first alleles on one chromosome each, four in all. At
    // --min-chromosomes 4 it is common, and with two genes or more its
    // alleles are a block and come with each other, whatever the number
    // of genes. No allele is missed, so none of the twenty can have one
    // of the first alleles unseen.
    for genes in 1..=4 {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let all = |allele: usize| -> Vec<String> {
            (1..=genes)
                .map(|gene| format!("gene{gene:02}*0{allele}"))
                .collect()
        };
        let names: Vec<String> = (10..34).map(|donor| format!("D{donor}")).collect();
        let donors: Vec<(&str, Vec<String>)> = names
            .iter()
            .enumerate()
            .map(|(donor, name)| {
                let mut shows = all(2);
                if donor < 4 {
                    shows.extend(all(1));
                }
                (name.as_str(), shows)
            })
            .collect();
        shown(at, &donors, genes);
        let mut arguments = vec![
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "haplotypes.tsv",
            "--missed",
            "0",
            "--blocks-output",
            "blocks.tsv",
            "--pairs-output",
            "pairs.tsv",
        ];
        // One gene needs no order (a file of one line is a header).
        if genes > 1 {
            arguments.extend(["--gene-order", "order.txt"]);
        }
        let said = quiet(at, &arguments);
        let haplotypes = table(at.join("haplotypes.tsv"));
        let row = row_index(&haplotypes, &[("gene", "gene01"), ("allele", "gene01*01")])
            .expect("the haplotype is written");
        assert_eq!(
            cells(
                &haplotypes,
                row,
                &["stretch_genes", "chromosomes", "common"]
            ),
            [genes.to_string().as_str(), "4.0", "true"],
            "{genes} genes: {said}"
        );
        if genes > 1 {
            let blocks = table(at.join("blocks.tsv"));
            let block = row_index(&blocks, &[("allele", "gene01*01")]).expect("a block");
            assert_eq!(
                cells(&blocks, block, &["block_alleles", "chromosomes"]),
                [genes.to_string().as_str(), "4.0"],
                "{genes} genes"
            );
            let pairs = table(at.join("pairs.tsv"));
            let pair = row_index(
                &pairs,
                &[("allele_a", "gene01*01"), ("allele_b", "gene02*01")],
            )
            .expect("the two lie together");
            assert_eq!(
                cells(
                    &pairs,
                    pair,
                    &["chromosomes_both", "a_comes_with_b", "b_comes_with_a"]
                ),
                ["4.0", "true", "true"],
                "{genes} genes"
            );
        }
    }
}

#[test]
fn the_names_of_the_donors_decide_nothing() {
    // Four donors: one shows only gene01*03, one only gene02*03, two
    // both. Every way of naming them gives the same tables.
    let alleles = [
        vec!["gene01*03".to_string()],
        vec!["gene02*03".to_string()],
        vec!["gene01*03".to_string(), "gene02*03".to_string()],
        vec!["gene01*03".to_string(), "gene02*03".to_string()],
    ];
    let mut tables: Vec<String> = Vec::new();
    for names in [
        ["D1", "D2", "D3", "D4"],
        ["D1", "D3", "D2", "D4"],
        ["D4", "D1", "D2", "D3"],
        ["D3", "D4", "D1", "D2"],
    ] {
        let dir = tempfile::tempdir().unwrap();
        let at = dir.path();
        let donors: Vec<(&str, Vec<String>)> =
            names.iter().copied().zip(alleles.iter().cloned()).collect();
        shown(at, &donors, 2);
        quiet(
            at,
            &[
                "analyze",
                "haplotypes",
                "alleles.tsv",
                "haplotypes.tsv",
                "--gene-order",
                "order.txt",
            ],
        );
        tables.push(std::fs::read_to_string(at.join("haplotypes.tsv")).unwrap());
    }
    assert!(tables.iter().all(|one| *one == tables[0]), "{tables:#?}");
    // Four donors are too few to say which chromosome lacks which gene.
    assert!(!tables[0].contains("strong"), "{}", tables[0]);

    // Cohorts of mosaics, with the donors named the other way round, so
    // that they sort in the other order: the same tables, donor for donor.
    let other_name = |name: &str| -> String {
        let number: usize = name[1..].parse().unwrap();
        format!("Z{:02}", 99 - number)
    };
    for seed in [1, 2] {
        let (rows, genes) = mosaics(seed);
        let renamed: String = rows
            .lines()
            .map(|line| match line.strip_prefix('D') {
                Some(_) => {
                    let (donor, allele) = line.split_once('\t').unwrap();
                    format!("{}\t{allele}\n", other_name(donor))
                }
                None => format!("{line}\n"),
            })
            .collect();
        let [mut said, other] = [rows, renamed].map(|rows| {
            let dir = tempfile::tempdir().unwrap();
            let at = dir.path();
            std::fs::write(at.join("alleles.tsv"), rows).unwrap();
            std::fs::write(at.join("order.txt"), genes.join("\n") + "\n").unwrap();
            said_by(at, "order.txt", "run")
        });
        assert!(said.haplotypes.keys().any(|genes| genes.len() > 1));
        said.donors = said
            .donors
            .into_iter()
            .map(|(donor, genes, haplotypes, cells)| (other_name(&donor), genes, haplotypes, cells))
            .collect();
        assert_eq!(said, other);
    }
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

/// A cohort as a table of donors and alleles: every donor with the
/// alleles of its two chromosomes.
fn cohort_of(donors: &[[&[&str]; 2]]) -> String {
    let mut rows = String::from("donor\tallele_name\n");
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
    let mut rows = String::from("donor\tallele_name\n");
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
    let mut rows = String::from("donor\tallele_name\n");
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

/// Sixty donors of whom the heavy chain was read and sixty of whom the
/// kappa chain was, in one table: what the heavy chain of the first looks
/// like does not depend on the second, who are not taken to lack all its
/// genes.
#[test]
fn donors_in_whom_a_locus_was_not_looked_at_say_nothing_of_it() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let heavy: [&[&str]; 2] = [&["IGHV1-3*01", "IGHV1-2*01"], &["IGHV1-3*02", "IGHV1-2*02"]];
    let donors: Vec<[&[&str]; 2]> = (0..60)
        .map(|donor| [heavy[donor % 2], heavy[(donor / 2) % 2]])
        .collect();
    let alone = cohort_of(&donors);
    let mut both = alone.clone();
    for donor in 0..60 {
        let _ = writeln!(both, "K{donor:02}\tIGKV1-5*0{}", 1 + donor % 2);
    }
    std::fs::write(at.join("alone.tsv"), alone).unwrap();
    std::fs::write(at.join("both.tsv"), both).unwrap();
    let run = |name: &str| {
        let (input, output, donors) = (
            format!("{name}.tsv"),
            format!("{name}-haplotypes.tsv"),
            format!("{name}-donors.tsv"),
        );
        let said = quiet(
            at,
            &[
                "analyze",
                "haplotypes",
                &input,
                &output,
                "--donors-output",
                &donors,
            ],
        );
        let mut heavy = rows_of(&table(at.join(output)));
        heavy.retain(|row| row["locus"] == "IGH");
        (said, heavy, rows_of(&table(at.join(donors))))
    };
    let (said_alone, haplotypes_alone, _) = run("alone");
    let (said, haplotypes, donors) = run("both");
    assert_eq!(haplotypes, haplotypes_alone);
    // Sixty donors have 120 chromosomes, and all have both genes.
    assert!(haplotypes.iter().all(|row| !row["allele"].is_empty()));
    let all: f64 = rows_with(&haplotypes, &[("gene", "IGHV1-3")])
        .iter()
        .map(|row| number(row, "chromosomes"))
        .sum();
    assert!((all - 120.0).abs() < 0.5, "{all}");
    // Every donor has a pair of haplotypes where something was seen of
    // it, and nowhere else.
    let stretches = |of: char| -> BTreeSet<String> {
        donors
            .iter()
            .filter(|row| row["donor"].starts_with(of))
            .map(|row| row["stretch_id"].clone())
            .collect()
    };
    assert_eq!((stretches('D').len(), stretches('K').len()), (1, 1));
    assert_ne!(stretches('D'), stretches('K'));
    assert_eq!(donors.len(), 120);
    assert!(
        said.contains("Left out of the haplotypes of IGH: 60 of 120 donors, in whom none of these genes was found (K00, K01, K02, K03, K04"),
        "{said}"
    );
    assert!(
        said.contains("Left out of the haplotypes of IGK: 60 of 120 donors"),
        "{said}"
    );
    assert!(!said_alone.contains("Left out"), "{said_alone}");
}

#[test]
fn a_file_that_gives_the_order_of_a_single_gene_is_read() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    std::fs::write(at.join("alleles.tsv"), "donor\tallele_name\nD1\talpha*01\n").unwrap();
    std::fs::write(at.join("order.txt"), "alpha\n").unwrap();
    // Before, its one line was taken for the names of the columns of a
    // table without rows.
    quiet(
        at,
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "haplotypes.tsv",
            "--gene-order",
            "order.txt",
        ],
    );
    let found = rows_of(&table(at.join("haplotypes.tsv")));
    assert_eq!(found.len(), 1);
    assert_eq!(found[0]["locus"], "locus");
}

/// The haplotypes of a stretch as its table has them: by number, the
/// alleles of its genes, "" where there is none.
fn haplotypes_of(at: &Path) -> BTreeMap<String, Vec<String>> {
    let mut found: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for row in rows_of(&table(at.join("haplotypes.tsv"))) {
        assert_eq!(row["stretch_id"], "1", "one stretch");
        found
            .entry(row["haplotype_id"].clone())
            .or_default()
            .push(row["allele"].clone());
    }
    found
}

/// What the table of the donors says of one: its two haplotypes, in the
/// order of their alleles, and the row.
fn told_of(at: &Path, donor: &str) -> ([Vec<String>; 2], BTreeMap<String, String>) {
    let haplotypes = haplotypes_of(at);
    let rows = rows_of(&table(at.join("donors.tsv")));
    let row = row_with(&rows, &[("donor", donor)]).clone();
    let mut two = [&row["haplotype_a"], &row["haplotype_b"]].map(|id| haplotypes[id].clone());
    two.sort();
    (two, row)
}

/// Run the command on donors that show these alleles, with the table of
/// the donors.
fn haplotypes_with_donors(at: &Path, donors: &[(&str, Vec<String>)], genes: usize) {
    shown(at, donors, genes);
    quiet(
        at,
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "haplotypes.tsv",
            "--gene-order",
            "order.txt",
            "--donors-output",
            "donors.tsv",
        ],
    );
}

#[test]
fn a_haplotype_that_a_single_donor_has_is_not_explained_away_by_missed_alleles() {
    // Two versions of a chromosome of twelve genes, and one donor with
    // the first and one that is the second for six genes and the first
    // for the others. Every allele is seen. Before, a haplotype without
    // a second donor was not possible: the donor was given the two usual
    // versions with a probability of 1, and six alleles missed.
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let allele = |gene: usize, version: usize| format!("gene{gene:02}*{version:02}");
    let version = |version: usize| (1..=12).map(move |gene| allele(gene, version));
    let joined: Vec<String> = (1..=12)
        .map(|gene| allele(gene, if gene <= 6 { 2 } else { 1 }))
        .collect();
    let names: Vec<String> = (10..58).map(|donor| format!("D{donor}")).collect();
    let mut donors: Vec<(&str, Vec<String>)> = names
        .iter()
        .enumerate()
        .map(|(donor, name)| {
            let shows = match donor {
                0..=11 => version(1).collect(),
                12..=35 => version(1).chain(version(2)).collect(),
                _ => version(2).collect(),
            };
            (name.as_str(), shows)
        })
        .collect();
    donors.push((
        "single",
        version(1)
            .chain((1..=6).map(|gene| allele(gene, 2)))
            .collect(),
    ));
    haplotypes_with_donors(at, &donors, 12);
    let (two, row) = told_of(at, "single");
    assert_eq!(two, [version(1).collect(), joined], "{row:?}");
    assert_eq!(row["alleles_missed"], "");
}

#[test]
fn a_donor_whose_alleles_have_two_likely_explanations_is_not_sure() {
    // As above with four genes, and a donor who does not show the second
    // allele of the last two: they were missed, or it has a haplotype of
    // its own. Neither is much the likelier. Before, the donor had both
    // usual versions with a probability of 1.
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let version = |version: usize| (1..=4).map(move |gene| format!("gene{gene:02}*{version:02}"));
    let names: Vec<String> = (10..50).map(|donor| format!("D{donor}")).collect();
    let mut donors: Vec<(&str, Vec<String>)> = names
        .iter()
        .enumerate()
        .map(|(donor, name)| {
            let shows = match donor {
                0..=9 => version(1).collect(),
                10..=29 => version(1).chain(version(2)).collect(),
                _ => version(2).collect(),
            };
            (name.as_str(), shows)
        })
        .collect();
    donors.push(("open", version(1).chain(version(2).take(2)).collect()));
    haplotypes_with_donors(at, &donors, 4);
    let (_, row) = told_of(at, "open");
    assert!(number(&row, "probability") < 0.9, "{row:?}");
}

#[test]
fn a_donor_who_shows_nothing_of_a_gene_that_all_others_have_does_not_lack_it() {
    // Forty donors with two versions of a chromosome of two genes; one
    // with both versions shows nothing of the second gene. That both of
    // its alleles were missed was not among what a donor can have, so it
    // was given a haplotype without the gene, which nobody else has.
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let of = |alleles: &[&str]| alleles.iter().map(|allele| allele.to_string()).collect();
    let names: Vec<String> = (10..49).map(|donor| format!("D{donor}")).collect();
    let mut donors: Vec<(&str, Vec<String>)> = names
        .iter()
        .enumerate()
        .map(|(donor, name)| {
            let shows = match donor {
                0..=9 => of(&["gene01*01", "gene02*01"]),
                10..=28 => of(&["gene01*01", "gene01*02", "gene02*01", "gene02*02"]),
                _ => of(&["gene01*02", "gene02*02"]),
            };
            (name.as_str(), shows)
        })
        .collect();
    donors.push(("silent", of(&["gene01*01", "gene01*02"])));
    haplotypes_with_donors(at, &donors, 2);
    let (two, row) = told_of(at, "silent");
    assert_eq!(
        two,
        [
            of(&["gene01*01", "gene02*01"]),
            of(&["gene01*02", "gene02*02"])
        ]
    );
    assert_eq!(row["alleles_missed"], "gene02*01;gene02*02");
}

/// The row of `--same-gene-output` for the two alleles of a gene in a
/// cohort in which so many donors show the first, both, the second, and
/// neither.
fn two_of_one_gene(
    first: usize,
    both: usize,
    second: usize,
    neither: usize,
) -> BTreeMap<String, String> {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let (a, b) = ("gene01*01".to_string(), "gene01*02".to_string());
    let of_each = [
        (first, vec![a.clone()]),
        (both, vec![a, b.clone()]),
        (second, vec![b]),
        (neither, vec![]),
    ];
    let names: Vec<String> = (0..first + both + second + neither)
        .map(|donor| format!("D{donor:03}"))
        .collect();
    let shows = of_each
        .into_iter()
        .flat_map(|(donors, shows)| std::iter::repeat_n(shows, donors));
    let donors: Vec<(&str, Vec<String>)> = names
        .iter()
        .map(String::as_str)
        .zip(shows)
        .map(|(name, mut shows)| {
            // Another gene, which every donor shows.
            shows.push("gene02*01".to_string());
            (name, shows)
        })
        .collect();
    shown(at, &donors, 2);
    quiet(
        at,
        &[
            "analyze",
            "haplotypes",
            "alleles.tsv",
            "haplotypes.tsv",
            "--same-gene-output",
            "same-gene.tsv",
        ],
    );
    let rows = rows_of(&table(at.join("same-gene.tsv")));
    row_with(&rows, &[("gene", "gene01")]).clone()
}

#[test]
fn wells_in_which_a_gene_failed_do_not_put_its_alleles_in_the_same_donors() {
    // Two alleles with half of the chromosomes each, in the proportions
    // chance gives: 18 donors with the one, 36 with both, 18 with the
    // other. In 24 more wells the gene failed. Before, these counted as
    // donors with neither allele, and the two were found together more
    // often than chance brings about (p = 0.017).
    let row = two_of_one_gene(18, 36, 18, 24);
    assert_eq!(row["more_than_chance"], "false", "{row:?}");
    let expected = number(&row, "donors_both_expected");
    assert!((expected - 72.0 * 72.0 / 143.0).abs() < 0.06, "{row:?}");
    assert!(number(&row, "p_value") > 0.5, "{row:?}");
    // The failed wells change nothing.
    assert_eq!(two_of_one_gene(18, 36, 18, 0), row);
    // Two that ride together are still found.
    let row = two_of_one_gene(6, 60, 6, 24);
    assert_eq!(row["more_than_chance"], "true", "{row:?}");
}
