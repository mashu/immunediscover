//! End-to-end runs of the command-line program on a small synthetic plate.
//!
//! Nothing here comes from real samples: genes, alleles, donors and reads
//! are generated from a fixed seed. The plate is small enough for the whole
//! file to run in a few seconds.
//!
//! `discover alleles` assigns the reads with its built-in aligner; that is
//! tested everywhere. `--assign-with blast` needs BLAST+: without `blastn`
//! on the `PATH` those parts are skipped, unless
//! `IMMUNEDISCOVER_REQUIRE_BLAST` is set (as in CI), in which case a
//! missing `blastn` fails the test.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use immunediscover::frame::Frame;
use immunediscover::io::tsv::read_tsv;

const DONORS: usize = 12;
const GENES: usize = 5;
const READS_PER_COPY: usize = 30;
/// The donors carrying the allele that is missing from the database.
const NOVEL_CARRIERS: [usize; 3] = [0, 3, 6];
const NOVEL_GENE: usize = 1;
const HEPTAMER: &str = "CACAGTG";

/// Small deterministic generator (xorshift64*), so that the plate is the
/// same on every machine without depending on a random number crate.
struct Generator(u64);

impl Generator {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    fn sequence(&mut self, length: usize) -> String {
        (0..length)
            .map(|_| b"ACGT"[self.below(4)] as char)
            .collect()
    }
}

fn substitute(sequence: &str, position: usize) -> String {
    let mut bytes = sequence.as_bytes().to_vec();
    bytes[position] = match bytes[position] {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    String::from_utf8(bytes).expect("nucleotides")
}

struct Gene {
    name: String,
    /// Bases before the gene in every read of it.
    upstream: String,
    /// Bases after the heptamer.
    downstream: String,
    alleles: [String; 2],
}

/// The synthetic plate and what is true about it.
struct Plate {
    genes: Vec<Gene>,
    novel: String,
    /// `(forward index, reverse index, case)` per well.
    indices: Vec<(String, String, String)>,
    /// `[donor][gene]`: the sequences on the two chromosomes.
    genotypes: Vec<Vec<[String; 2]>>,
    reads: Vec<String>,
}

impl Plate {
    fn generate() -> Plate {
        let mut rng = Generator(0x9E37_79B9_7F4A_7C15);
        let genes: Vec<Gene> = (0..GENES)
            .map(|g| {
                let first = rng.sequence(300);
                let second = [60, 150, 240]
                    .iter()
                    .fold(first.clone(), |s, p| substitute(&s, *p));
                Gene {
                    name: format!("IGHV{}-1", g + 1),
                    upstream: rng.sequence(30),
                    downstream: rng.sequence(40),
                    alleles: [first, second],
                }
            })
            .collect();
        // One difference from the first allele of one gene.
        let novel = substitute(&genes[NOVEL_GENE].alleles[0], 100);
        let indices: Vec<(String, String, String)> = (0..DONORS)
            .map(|d| (rng.sequence(12), rng.sequence(12), format!("D{:02}", d + 1)))
            .collect();
        let genotypes: Vec<Vec<[String; 2]>> = (0..DONORS)
            .map(|d| {
                (0..GENES)
                    .map(|g| {
                        let [first, second] = genes[g].alleles.clone();
                        if g == NOVEL_GENE && NOVEL_CARRIERS.contains(&d) {
                            [first, novel.clone()]
                        } else {
                            match (d + g) % 3 {
                                0 => [first, second],
                                1 => [first.clone(), first],
                                _ => [second.clone(), second],
                            }
                        }
                    })
                    .collect()
            })
            .collect();
        let mut reads = Vec::new();
        for (d, (forward, reverse, _)) in indices.iter().enumerate() {
            for (g, gene) in genes.iter().enumerate() {
                let read = |allele: &str| {
                    format!(
                        "{forward}{}{allele}{HEPTAMER}{}{reverse}",
                        gene.upstream, gene.downstream
                    )
                };
                for copy in &genotypes[d][g] {
                    reads.extend((0..READS_PER_COPY).map(|_| read(copy)));
                    // Two reads with a sequencing error each.
                    for _ in 0..2 {
                        reads.push(read(&substitute(copy, 5 + rng.below(290))));
                    }
                }
            }
        }
        Plate {
            genes,
            novel,
            indices,
            genotypes,
            reads,
        }
    }

    fn write(&self, dir: &Path) {
        let mut fastq = String::new();
        for (i, read) in self.reads.iter().enumerate() {
            let _ = writeln!(fastq, "@read{i}\n{read}\n+\n{}", "I".repeat(read.len()));
        }
        std::fs::write(dir.join("plate.fastq"), fastq).unwrap();
        let mut sheet = String::from("forward_index\treverse_index\tcase\n");
        for (forward, reverse, case) in &self.indices {
            let _ = writeln!(sheet, "{forward}\t{reverse}\t{case}");
        }
        std::fs::write(dir.join("indices.tsv"), sheet).unwrap();
        let mut database = String::new();
        for gene in &self.genes {
            for (i, allele) in gene.alleles.iter().enumerate() {
                let _ = writeln!(database, ">{}*0{}\n{allele}", gene.name, i + 1);
            }
        }
        std::fs::write(dir.join("db.fasta"), database).unwrap();
    }

    fn allele_name(&self, gene: usize, sequence: &str) -> Option<String> {
        let allele = self.genes[gene]
            .alleles
            .iter()
            .position(|a| a == sequence)?;
        Some(format!("{}*0{}", self.genes[gene].name, allele + 1))
    }
}

fn run(dir: &Path, arguments: &[&str]) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .current_dir(dir)
        .output()
        .expect("the program starts");
    assert!(
        output.status.success(),
        "immunediscover {} failed:\n{}{}",
        arguments.join(" "),
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn printed(output: &Output) -> String {
    format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    )
}

fn column(frame: &Frame, name: &str) -> Vec<String> {
    frame
        .column(name)
        .unwrap_or_else(|_| panic!("column {name} is missing"))
        .iter()
        .map(|v| {
            if v.is_missing() {
                String::new()
            } else {
                v.julia_string()
            }
        })
        .collect()
}

fn table(path: PathBuf) -> Frame {
    read_tsv(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The plate, demultiplexed in a fresh directory.
fn demultiplexed() -> (tempfile::TempDir, Plate) {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "demux.tsv",
        ],
    );
    (dir, plate)
}

fn blastn_available() -> bool {
    let found = Command::new("blastn").arg("-version").output().is_ok();
    if !found && std::env::var_os("IMMUNEDISCOVER_REQUIRE_BLAST").is_some() {
        panic!("blastn is required for this run (IMMUNEDISCOVER_REQUIRE_BLAST) but was not found");
    }
    found
}

#[test]
fn every_read_goes_to_its_donor() {
    let (dir, plate) = demultiplexed();
    let demux = table(dir.path().join("demux.tsv.gz"));
    assert_eq!(demux.nrows(), plate.reads.len());
    let mut per_case: BTreeMap<String, usize> = BTreeMap::new();
    for case in column(&demux, "case") {
        *per_case.entry(case).or_default() += 1;
    }
    assert_eq!(per_case.len(), DONORS);
    let per_donor = plate.reads.len() / DONORS;
    assert!(per_case.values().all(|n| *n == per_donor), "{per_case:?}");
    // Wells are numbered by the rows of the index sheet.
    let wells: BTreeSet<String> = column(&demux, "well").into_iter().collect();
    assert_eq!(wells.len(), DONORS);
    // Every read carries a pair of indices: no file of unassigned reads.
    assert!(!dir.path().join("demux.tsv.unassigned.fastq.gz").exists());
}

/// Reads of a FASTQ text, as (name, bases).
fn fastq_reads(text: &str) -> Vec<(String, String)> {
    let lines: Vec<&str> = text.lines().collect();
    lines
        .chunks(4)
        .map(|record| (record[0][1..].to_string(), record[1].to_string()))
        .collect()
}

fn unpacked(path: PathBuf) -> String {
    use std::io::Read;
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(&path).expect("the file exists"))
        .read_to_string(&mut text)
        .unwrap();
    text
}

/// Reads of a library with an array index: 2 bases, the array index, 24
/// bases, and then the read as the index sheet describes it.
#[test]
fn an_array_index_before_the_forward_index_is_asked_for_and_found() {
    const ARRAY_INDEX: &str = "TTGACCA";
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    let reads = fastq_reads(&std::fs::read_to_string(dir.path().join("plate.fastq")).unwrap());
    let spacer = "ACGTTGCAAGGCTTAACCGGTACC"; // 24 bases
    let mut text = String::new();
    for (i, (name, bases)) in reads.iter().enumerate() {
        // Every tenth read carries the array index one base too late, and
        // every tenth another array index: these are not of this array.
        let lead = match i % 10 {
            0 => format!("GTA{ARRAY_INDEX}{}", &spacer[1..]),
            1 => format!("GTCCAGTTA{spacer}"),
            _ => format!("GT{ARRAY_INDEX}{spacer}"),
        };
        let read = format!("{lead}{bases}");
        text.push_str(&format!("@{name}\n{read}\n+\n{}\n", "I".repeat(read.len())));
    }
    std::fs::write(dir.path().join("array.fastq"), text).unwrap();
    let demultiplex = |output: &str, options: &[&str]| -> (Frame, String) {
        let mut arguments = vec![
            "preprocess",
            "demultiplex",
            "array.fastq",
            "indices.tsv",
            output,
        ];
        arguments.extend(options);
        let said = printed(&run(dir.path(), &arguments));
        (table(dir.path().join(format!("{output}.gz"))), said)
    };

    let (with_array, _) = demultiplex("array.tsv", &["--forward-array-index", ARRAY_INDEX]);
    let expected: Vec<&(String, String)> = reads
        .iter()
        .enumerate()
        .filter(|(i, _)| i % 10 > 1)
        .map(|(_, read)| read)
        .collect();
    assert_eq!(with_array.nrows(), expected.len());
    let plain = table(demultiplexed_table(&dir));
    let donor_of: std::collections::HashMap<String, String> = column(&plain, "name")
        .into_iter()
        .zip(column(&plain, "case"))
        .collect();
    let names = column(&with_array, "name");
    let cases = column(&with_array, "case");
    let sequences = column(&with_array, "genomic_sequence");
    for (row, (name, bases)) in expected.iter().enumerate() {
        assert_eq!(&names[row], name);
        assert_eq!(cases[row], donor_of[name.as_str()], "donor of {name}");
        // The read is kept whole, with what stands before the index.
        assert!(sequences[row].ends_with(bases.as_str()));
        assert_eq!(
            sequences[row].len(),
            bases.len() + 2 + ARRAY_INDEX.len() + 24
        );
    }

    // Without the option the reads do not start with a forward index, and
    // with another array index none is of that array.
    let (without, said) = demultiplex("plain.tsv", &[]);
    assert_eq!(without.nrows(), 0);
    assert!(
        said.contains("warning: No read was given to a donor."),
        "{said}"
    );
    let (other, _) = demultiplex("other.tsv", &["--forward-array-index", "CCAGTTA"]);
    assert_eq!(other.nrows(), reads.len() / 10);
}

/// The plate of `dir` demultiplexed as it is, for comparison.
fn demultiplexed_table(dir: &tempfile::TempDir) -> PathBuf {
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "reference.tsv",
        ],
    );
    dir.path().join("reference.tsv.gz")
}

#[test]
fn expected_errors_are_a_column_and_can_limit_the_reads() {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    let reads = fastq_reads(&std::fs::read_to_string(dir.path().join("plate.fastq")).unwrap());
    // Qualities by read: all Q 40; or the last 30 bases Q 10 (3 expected
    // errors more); or the last 10 bases Q 20 (0.1 more).
    let quality = |i: usize, length: usize| -> String {
        let (poor, mark) = match i % 3 {
            0 => (0, 'I'),
            1 => (30, '+'),
            _ => (10, '5'),
        };
        format!(
            "{}{}",
            "I".repeat(length - poor),
            mark.to_string().repeat(poor)
        )
    };
    let expected = |i: usize, length: usize| -> f64 {
        let (poor, p) = match i % 3 {
            0 => (0, 0.0),
            1 => (30, 0.1),
            _ => (10, 0.01),
        };
        (length - poor) as f64 * 1e-4 + poor as f64 * p
    };
    let text: String = reads
        .iter()
        .enumerate()
        .map(|(i, (name, bases))| format!("@{name}\n{bases}\n+\n{}\n", quality(i, bases.len())))
        .collect();
    std::fs::write(dir.path().join("graded.fastq"), text).unwrap();

    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "graded.fastq",
            "indices.tsv",
            "graded.tsv",
        ],
    );
    let graded = table(dir.path().join("graded.tsv.gz"));
    assert_eq!(graded.nrows(), reads.len());
    let errors = column(&graded, "expected_errors");
    for (i, (_, bases)) in reads.iter().enumerate() {
        let got: f64 = errors[i].parse().unwrap();
        assert!(
            (got - expected(i, bases.len())).abs() < 6e-5,
            "read {i}: {got} for {}",
            expected(i, bases.len())
        );
    }

    // At most one expected error: the reads with the poor end are left
    // out, and the report says how many.
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "graded.fastq",
            "indices.tsv",
            "good.tsv",
            "--max-expected-errors",
            "1",
        ],
    );
    let said = printed(&output);
    let good = table(dir.path().join("good.tsv.gz"));
    let left_out = reads.len() / 3;
    assert_eq!(good.nrows(), reads.len() - left_out);
    assert!(
        said.contains("carry a pair of indices but have more than 1 expected errors (--max-expected-errors) and are left out"),
        "{said}"
    );
    assert!(column(&good, "expected_errors")
        .iter()
        .all(|e| e.parse::<f64>().unwrap() <= 1.0));

    // The table with the new column is read by the next steps as before.
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "good.tsv.gz",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
        ],
    );
    assert!(table(dir.path().join("exact.tsv.gz")).nrows() > 0);

    // Reads without qualities and without the number in their names have
    // an empty column, and cannot be limited by it.
    let fasta: String = reads
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(dir.path().join("plain.fasta"), fasta).unwrap();
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "plain.fasta",
            "indices.tsv",
            "plain.tsv",
        ],
    );
    let plain = table(dir.path().join("plain.tsv.gz"));
    assert!(column(&plain, "expected_errors")
        .iter()
        .all(String::is_empty));
    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args([
            "preprocess",
            "demultiplex",
            "plain.fasta",
            "indices.tsv",
            "refused.tsv",
            "--max-expected-errors",
            "1",
        ])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(
        printed(&refused).contains("--max-expected-errors needs the expected errors of every read, but this read has no qualities and no `ee=` in its name"),
        "{}",
        printed(&refused)
    );

    // With the number in the names (as usearch and merge-pairs write it)
    // it is taken from there.
    let annotated: String = reads
        .iter()
        .enumerate()
        .map(|(i, (name, bases))| {
            format!(
                ">{name};ee={};\n{bases}\n",
                if i % 2 == 0 { "0.25" } else { "2.5" }
            )
        })
        .collect();
    std::fs::write(dir.path().join("annotated.fasta"), annotated).unwrap();
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "annotated.fasta",
            "indices.tsv",
            "annotated.tsv",
            "--max-expected-errors",
            "1",
        ],
    );
    let annotated = table(dir.path().join("annotated.tsv.gz"));
    assert_eq!(annotated.nrows(), reads.len() / 2);
    assert!(column(&annotated, "expected_errors")
        .iter()
        .all(|e| e == "0.25"));
}

/// The expected errors of the reads follow them into the tables of
/// alleles: here every donor is read with its own quality, so that every
/// row of a donor must show that donor's value.
#[test]
fn the_expected_errors_of_its_reads_stand_with_every_allele() {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    let reads = fastq_reads(&std::fs::read_to_string(dir.path().join("plate.fastq")).unwrap());
    let plain = table(demultiplexed_table(&dir));
    let donor_of: std::collections::HashMap<String, String> = column(&plain, "name")
        .into_iter()
        .zip(column(&plain, "case"))
        .collect();
    // Donor D01 is read well throughout; D02 has 10 bases of Q 10 at the
    // end of every read (1 expected error), D03 has 20, and so on.
    let number_of = |donor: &str| -> usize { donor[1..].parse::<usize>().unwrap() - 1 };
    let text: String = reads
        .iter()
        .map(|(name, bases)| {
            let poor = 10 * number_of(&donor_of[name]);
            format!(
                "@{name}\n{bases}\n+\n{}{}\n",
                "I".repeat(bases.len() - poor),
                "+".repeat(poor)
            )
        })
        .collect();
    std::fs::write(dir.path().join("graded.fastq"), text).unwrap();
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "graded.fastq",
            "indices.tsv",
            "graded.tsv",
        ],
    );
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "graded.tsv.gz",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
        ],
    );
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "graded.tsv.gz",
            "db.fasta",
            "novel.tsv",
            "-g",
            "V",
        ],
    );

    for (name, with_novel) in [("exact.tsv.gz", false), ("novel.tsv.gz", true)] {
        let result = table(dir.path().join(name));
        assert!(result.nrows() > 0);
        // The two columns close the table.
        let names = result.names();
        assert_eq!(
            names[names.len() - 2..],
            ["expected_errors_mean", "expected_errors_median"],
            "{name}"
        );
        let cases = column(&result, "case");
        let means = column(&result, "expected_errors_mean");
        let medians = column(&result, "expected_errors_median");
        for row in 0..result.nrows() {
            let wanted = number_of(&cases[row]) as f64;
            for value in [&means[row], &medians[row]] {
                let value: f64 = value.parse().unwrap();
                // The good bases add a few hundredths.
                assert!(
                    value >= wanted && value < wanted + 0.06,
                    "{name}, row {row} of {}: {value}",
                    cases[row]
                );
            }
        }
        if with_novel {
            // Sequences that are not in the database have them as well.
            let alleles = column(&result, "allele_name");
            assert!(alleles.iter().any(|allele| allele.contains("_S")));
        }
    }

    // A reads table without the column (made by hand, or by an earlier
    // version) gives empty columns, and the same alleles.
    run(
        dir.path(),
        &[
            "table",
            "select",
            "graded.tsv.gz",
            "bare.tsv",
            "-c",
            "well,case,name,genomic_sequence",
        ],
    );
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "bare.tsv.gz",
            "db.fasta",
            "bare_exact.tsv",
            "-g",
            "V",
        ],
    );
    let with = table(dir.path().join("exact.tsv.gz"));
    let without = table(dir.path().join("bare_exact.tsv.gz"));
    assert_eq!(with.nrows(), without.nrows());
    assert_eq!(
        column(&with, "allele_name"),
        column(&without, "allele_name")
    );
    assert_eq!(column(&with, "count"), column(&without, "count"));
    for name in ["expected_errors_mean", "expected_errors_median"] {
        assert!(
            column(&without, name).iter().all(String::is_empty),
            "{name}"
        );
    }
}

/// What two commands say about the same allele in the same donor is the
/// same number under the same name, and their tables are laid out alike.
#[test]
fn commands_agree_on_the_columns_they_share() {
    let (dir, _) = demultiplexed();
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
        ],
    );
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "alleles.tsv",
            "-g",
            "V",
        ],
    );
    let exact = table(dir.path().join("exact.tsv.gz"));
    let alleles = table(dir.path().join("alleles.tsv.gz"));

    // The same order of the kinds of columns: identity, counts, the
    // command's own, plate, evidence, read quality.
    let position = |frame: &Frame, name: &str| {
        frame
            .names()
            .iter()
            .position(|n| n == name)
            .unwrap_or_else(|| panic!("{name} is missing"))
    };
    for frame in [&exact, &alleles] {
        let order: Vec<usize> = [
            "well",
            "case",
            "gene",
            "allele_name",
            "sequence",
            "count",
            "ratio",
            "full_count",
            "full_ratio",
            "flank_index",
            "gene_count",
            "allele_freq",
            "copies",
            "carriers",
            "expected_errors_mean",
            "expected_errors_median",
        ]
        .iter()
        .map(|name| position(frame, name))
        .collect();
        assert!(order.windows(2).all(|pair| pair[0] < pair[1]), "{order:?}");
        assert_eq!(*order.last().unwrap(), frame.ncols() - 1);
    }
    // Only the command that sees sequences outside the database can say
    // how they relate to it and how likely an artifact is.
    for name in ["nearest_allele", "db_distance", "evidence", "relation"] {
        assert!(
            alleles.has_column(name) && !exact.has_column(name),
            "{name}"
        );
    }

    // Every known allele of every donor: the same numbers in both tables.
    let key = |frame: &Frame| -> Vec<(String, String)> {
        column(frame, "case")
            .into_iter()
            .zip(column(frame, "allele_name"))
            .collect()
    };
    let rows_of_alleles: std::collections::HashMap<(String, String), usize> = key(&alleles)
        .into_iter()
        .enumerate()
        .map(|(row, key)| (key, row))
        .collect();
    let mut compared = 0;
    for (row, donor_and_allele) in key(&exact).into_iter().enumerate() {
        let other = rows_of_alleles[&donor_and_allele];
        for name in [
            "gene",
            "sequence",
            "count",
            "ratio",
            "full_count",
            "full_ratio",
            "copies",
            "donors",
            "carriers",
            "segregates",
            "expected_errors_mean",
            "expected_errors_median",
        ] {
            assert_eq!(
                column(&exact, name)[row],
                column(&alleles, name)[other],
                "{name} of {donor_and_allele:?}"
            );
        }
        compared += 1;
    }
    assert!(compared > 20, "{compared} alleles compared");
}

/// The heptamer search keeps the donors and writes the same kind of
/// table as the other commands, with the same numbers where they share a
/// column.
#[test]
fn the_heptamer_search_reports_per_donor_with_the_shared_columns() {
    let (dir, _) = demultiplexed();
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
        ],
    );
    run(
        dir.path(),
        &[
            "search",
            "heptamer",
            "demux.tsv.gz",
            "db.fasta",
            "hits.tsv",
            "summary.tsv",
        ],
    );
    let exact = table(dir.path().join("exact.tsv.gz"));
    let summary = table(dir.path().join("summary.tsv"));
    let hits = table(dir.path().join("hits.tsv.gz"));
    for name in ["well", "case", "nearest_allele", "sequence", "heptamer"] {
        assert!(hits.has_column(name), "{name} in the table of reads");
    }
    // One row per donor and allele, as in the exact search.
    assert_eq!(summary.nrows(), exact.nrows());
    let key = |frame: &Frame| -> Vec<(String, String)> {
        column(frame, "case")
            .into_iter()
            .zip(column(frame, "allele_name"))
            .collect()
    };
    let rows_of_exact: std::collections::HashMap<(String, String), usize> = key(&exact)
        .into_iter()
        .enumerate()
        .map(|(row, key)| (key, row))
        .collect();
    for (row, donor_and_allele) in key(&summary).into_iter().enumerate() {
        let other = rows_of_exact[&donor_and_allele];
        for name in [
            "well",
            "gene",
            "sequence",
            "count",
            "ratio",
            "full_count",
            "full_ratio",
            "heptamer",
            "gene_count",
            "copies",
            "donors",
            "carriers",
            "segregates",
            "expected_errors_median",
        ] {
            assert_eq!(
                column(&summary, name)[row],
                column(&exact, name)[other],
                "{name} of {donor_and_allele:?}"
            );
        }
    }
    // Every allele ends as the database says: nothing is new here.
    assert!(column(&summary, "db_distance").iter().all(|d| d == "0"));
    assert_eq!(
        column(&summary, "allele_name"),
        column(&summary, "nearest_allele")
    );
    assert!(column(&summary, "ratio_within_allele")
        .iter()
        .all(|r| r == "1.0"));

    // A threshold named as elsewhere acts as elsewhere: no sequence has
    // more reads than the best of its gene.
    run(
        dir.path(),
        &[
            "search",
            "heptamer",
            "demux.tsv.gz",
            "db.fasta",
            "hits2.tsv",
            "none.tsv",
            "--min-count",
            "100000",
        ],
    );
    assert_eq!(
        std::fs::read_to_string(dir.path().join("none.tsv"))
            .unwrap()
            .lines()
            .count(),
        1
    );
}

/// D genes between their recombination signals, in a reads table written
/// by hand: twelve donors with three known D genes each, four of them
/// with a D gene that is not in the database.
#[test]
fn d_genes_are_reported_in_the_table_every_command_writes() {
    let dir = tempfile::tempdir().unwrap();
    let before = "GGTTTTTGTACTGATCGATCACACTGTG";
    let after = "CACAGTGTTGACCGATGACACAAAAACC";
    let known = [
        ("IGHD1-1*01", "GGTATAGTGGGAGCTAC"),
        ("IGHD2-2*01", "AGGATATTGTAGTGGTGGTAGC"),
        ("IGHD3-3*01", "GTATTACTATGGTTCGGGGAGTTATTATAAC"),
    ];
    let unknown = "GGTATAGTGGGAGGTAC"; // one base from IGHD1-1*01
    let database: String = known
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(dir.path().join("d.fasta"), database).unwrap();
    let mut reads = String::from("well\tcase\tname\tgenomic_sequence\texpected_errors\n");
    let mut number = 0;
    let mut add = |donor: usize, gene: &str, expected_errors: f64| {
        for _ in 0..30 {
            number += 1;
            reads.push_str(&format!(
                "{donor}\tD{donor:02}\tr{number}\tTTTTTTCCCCCCGGGGGG{before}{gene}{after}AAACCCGGGTTTAAA\t{expected_errors}\n"
            ));
        }
    };
    for donor in 1..=12 {
        for (_, gene) in known {
            add(donor, gene, 0.25);
        }
        if donor <= 4 {
            add(donor, unknown, 0.75);
        }
    }
    std::fs::write(dir.path().join("reads.tsv"), reads).unwrap();

    run(
        dir.path(),
        &["discover", "dgenes", "reads.tsv", "d.fasta", "d.tsv"],
    );
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "reads.tsv",
            "d.fasta",
            "exact.tsv",
            "-g",
            "D",
        ],
    );
    let found = table(dir.path().join("d.tsv.gz"));
    let exact = table(dir.path().join("exact.tsv.gz"));
    assert_eq!(found.nrows(), 12 * 3 + 4);

    // The table starts and ends like every table of sequences, and says
    // "in the database" by the distance, not by columns of its own.
    let names = found.names();
    assert_eq!(
        names[..9],
        [
            "well",
            "case",
            "gene",
            "allele_name",
            "nearest_allele",
            "sequence",
            "db_distance",
            "count",
            "ratio"
        ]
    );
    assert_eq!(
        names[names.len() - 2..],
        ["expected_errors_mean", "expected_errors_median"]
    );
    for name in [
        "confidence",
        "pre_heptamer",
        "gene_count",
        "copies",
        "evidence",
        "relation",
        "donors",
        "carriers",
        "segregates",
    ] {
        assert!(found.has_column(name), "{name}");
    }
    for gone in [
        "isin_db",
        "db_name",
        "nearest_db",
        "nearest_db_dist",
        "posterior_prob",
    ] {
        assert!(!found.has_column(gone), "{gone}");
    }

    // The D gene that is not in the database: named after its nearest
    // allele, one difference away, in four donors, read less well.
    let alleles = column(&found, "allele_name");
    let new_rows: Vec<usize> = (0..found.nrows())
        .filter(|&row| alleles[row].contains("_S"))
        .collect();
    assert_eq!(new_rows.len(), 4);
    for &row in &new_rows {
        assert!(alleles[row].starts_with("IGHD1-1*01_S"), "{}", alleles[row]);
        assert_eq!(column(&found, "nearest_allele")[row], "IGHD1-1*01");
        assert_eq!(column(&found, "sequence")[row], unknown);
        assert_eq!(column(&found, "db_distance")[row], "1");
        assert_eq!(column(&found, "count")[row], "30");
        assert_eq!(column(&found, "donors")[row], "4");
        assert_eq!(column(&found, "segregates")[row], "true");
        assert_eq!(column(&found, "expected_errors_median")[row], "0.75");
    }

    // For the known D genes the columns shared with `search exact` hold
    // the same numbers.
    let key = |frame: &Frame| -> Vec<(String, String)> {
        column(frame, "case")
            .into_iter()
            .zip(column(frame, "allele_name"))
            .collect()
    };
    let rows_of_found: std::collections::HashMap<(String, String), usize> = key(&found)
        .into_iter()
        .enumerate()
        .map(|(row, key)| (key, row))
        .collect();
    assert_eq!(exact.nrows(), 36);
    for (row, donor_and_allele) in key(&exact).into_iter().enumerate() {
        let other = rows_of_found[&donor_and_allele];
        for name in [
            "gene",
            "sequence",
            "count",
            "copies",
            "donors",
            "carriers",
            "segregates",
            "expected_errors_mean",
            "expected_errors_median",
        ] {
            assert_eq!(
                column(&exact, name)[row],
                column(&found, name)[other],
                "{name} of {donor_and_allele:?}"
            );
        }
    }
}

#[test]
fn reads_without_a_pair_of_indices_are_counted_and_kept() {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    let reads = fastq_reads(&std::fs::read_to_string(dir.path().join("plate.fastq")).unwrap());
    let fastq = |reads: &[(String, String)]| -> String {
        reads
            .iter()
            .map(|(name, bases)| format!("@{name}\n{bases}\n+\n{}\n", "I".repeat(bases.len())))
            .collect()
    };

    // Thirty reads that are turned around, twenty that are something
    // else, and five that carry their indices but are too short.
    let mut with_strays = reads.clone();
    for (i, (name, bases)) in reads.iter().take(30).enumerate() {
        with_strays.push((format!("turned{i} of {name}"), reverse_complement(bases)));
    }
    for i in 0..20 {
        with_strays.push((format!("stray{i}"), "ACGGTCA".repeat(40 + i)));
    }
    for (i, (_, bases)) in reads.iter().take(5).enumerate() {
        let short = format!("{}{}", &bases[..40], &bases[bases.len() - 40..]);
        with_strays.push((format!("short{i}"), short));
    }
    std::fs::write(dir.path().join("strays.fastq"), fastq(&with_strays)).unwrap();

    let output = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "strays.fastq",
            "indices.tsv",
            "strays.tsv",
        ],
    );
    let said = printed(&output);
    assert_eq!((with_strays.len(), reads.len()), (3895, 3840));
    for line in [
        "Reads: 3,895; given to a donor: 3,840 (98.6 %)".to_string(),
        "  - 5 (".to_string(),
        "carry a pair of indices but are shorter than 200 bases (--min-length) and are left out"
            .to_string(),
        "  - 50 (".to_string(),
        "carry no pair of indices of the sheet; they are written to strays.tsv.unassigned.fastq.gz"
            .to_string(),
        "warning: Of the first 50 reads without a pair of indices, 30 (60 %) carry one when read in the other direction. The library holds fragments in both directions".to_string(),
    ] {
        assert!(said.contains(&line), "missing \"{line}\" in:\n{said}");
    }
    // The table holds the same reads as without the strays.
    assert_eq!(table(dir.path().join("strays.tsv.gz")).nrows(), reads.len());
    // The file holds the fifty reads, whole and under their names.
    let kept = fastq_reads(&unpacked(dir.path().join("strays.tsv.unassigned.fastq.gz")));
    assert_eq!(kept.len(), 50);
    assert_eq!(kept[..], with_strays[reads.len()..reads.len() + 50]);

    // Reads without qualities are kept as FASTA; the file of the run
    // before, which no longer belongs to the result, is gone.
    let fasta: String = with_strays
        .iter()
        .map(|(name, bases)| format!(">{name}\n{bases}\n"))
        .collect();
    std::fs::write(dir.path().join("strays.fasta"), fasta).unwrap();
    run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "strays.fasta",
            "indices.tsv",
            "strays.tsv",
        ],
    );
    assert!(!dir.path().join("strays.tsv.unassigned.fastq.gz").exists());
    let kept = unpacked(dir.path().join("strays.tsv.unassigned.fasta.gz"));
    assert_eq!(kept.matches('>').count(), 50);
    assert!(kept.starts_with(">turned0 of "), "{kept}");

    // On request the reads are only counted.
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "strays.fastq",
            "indices.tsv",
            "counted.tsv",
            "--no-unassigned",
        ],
    );
    let said = printed(&output);
    assert!(
        said.contains("carry no pair of indices of the sheet\n"),
        "{said}"
    );
    assert!(!dir.path().join("counted.tsv.unassigned.fastq.gz").exists());

    // Reads that all lie the other way: the files of the pairs were
    // probably swapped.
    let turned: Vec<(String, String)> = reads
        .iter()
        .map(|(name, bases)| (name.clone(), reverse_complement(bases)))
        .collect();
    std::fs::write(dir.path().join("turned.fastq"), fastq(&turned)).unwrap();
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "turned.fastq",
            "indices.tsv",
            "turned.tsv",
        ],
    );
    let said = printed(&output);
    assert!(
        said.contains("Nearly all reads of the run lie this way: the two files may have been given to `preprocess merge-pairs` in the wrong order"),
        "{said}"
    );

    // Reads that carry nothing known: the index sheet is the first suspect.
    let unknown: Vec<(String, String)> = (0..40)
        .map(|i| (format!("u{i}"), "ACGGTCA".repeat(40 + i)))
        .collect();
    std::fs::write(dir.path().join("unknown.fastq"), fastq(&unknown)).unwrap();
    let output = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "unknown.fastq",
            "indices.tsv",
            "unknown.tsv",
        ],
    );
    let said = printed(&output);
    assert!(
        said.contains("warning: More than half of the reads carry no pair of indices of the sheet. Check the index sequences"),
        "{said}"
    );
}

/// The charts of the run, as they are written where no terminal is: the
/// title and one line of numbers per bar. On a terminal the same numbers
/// are drawn as bars.
#[test]
fn the_charts_show_reads_per_donor_per_gene_and_what_thresholds_leave() {
    let (dir, plate) = demultiplexed();
    let per_donor = plate.reads.len() / DONORS;

    let demultiplex = run(
        dir.path(),
        &[
            "preprocess",
            "demultiplex",
            "plate.fastq",
            "indices.tsv",
            "again.tsv",
        ],
    );
    let said = String::from_utf8_lossy(&demultiplex.stderr).into_owned();
    assert!(
        said.contains(&format!("Reads per donor ({DONORS} donors, ")),
        "{said}"
    );
    let bars: Vec<&str> = said
        .lines()
        .skip_while(|line| !line.starts_with("Reads per donor"))
        .skip(1)
        .take_while(|line| !line.trim().is_empty())
        .collect();
    assert_eq!(bars.len(), DONORS, "one line per donor: {said}");
    assert!(bars
        .iter()
        .all(|line| line.trim_end().ends_with(&per_donor.to_string())));
    assert!(demultiplex.stdout.is_empty(), "charts are not results");

    let exact = [
        "search",
        "exact",
        "demux.tsv.gz",
        "db.fasta",
        "genes.tsv",
        "-g",
        "V",
    ];
    let said = String::from_utf8_lossy(&run(dir.path(), &exact).stderr).into_owned();
    assert!(
        said.contains("Reads per gene, all donors together ("),
        "{said}"
    );
    assert!(said.contains(&format!("of {DONORS} donors")), "{said}");

    // Switched off, the chart is not on the screen but still in the log.
    let quiet: Vec<&str> = exact.iter().copied().chain(["--no-plot"]).collect();
    let said = String::from_utf8_lossy(&run(dir.path(), &quiet).stderr).into_owned();
    assert!(!said.contains("Reads per gene"), "{said}");
    let log = std::fs::read_to_string(dir.path().join("immunediscover.log")).unwrap();
    assert_eq!(
        log.matches("Reads per gene, all donors together").count(),
        2
    );

    let discover = run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "charted.tsv",
            "-g",
            "V",
            "--assign-with",
            "builtin",
        ],
    );
    let said = String::from_utf8_lossy(&discover.stderr).into_owned();
    let chart: Vec<&str> = said
        .lines()
        .skip_while(|line| !line.starts_with("Left after each threshold"))
        .take_while(|line| !line.trim().is_empty())
        .collect();
    assert!(chart[1].trim_start().starts_with("found "), "{said}");
    for threshold in [
        "after --min-full-count",
        "after --min-full-ratio",
        "after --min-count",
        "after --min-ratio",
        "after --min-length",
        "after cutting off the flanks",
        "after --max-distance",
    ] {
        assert!(
            chart
                .iter()
                .any(|line| line.trim_start().starts_with(threshold)),
            "{threshold}: {said}"
        );
    }
    assert!(
        said.contains(&format!("Reported in {DONORS} donors: ")),
        "{said}"
    );
    assert!(
        said.contains("sequences that are not in the database"),
        "{said}"
    );
}

#[test]
fn known_alleles_are_found_with_their_reads_and_genotypes_follow() {
    let (dir, plate) = demultiplexed();
    run(
        dir.path(),
        &[
            "search",
            "exact",
            "demux.tsv.gz",
            "db.fasta",
            "exact.tsv",
            "-g",
            "V",
            "--no-plot",
        ],
    );
    let exact = table(dir.path().join("exact.tsv.gz"));
    let found: BTreeMap<(String, String), i64> = column(&exact, "case")
        .into_iter()
        .zip(column(&exact, "allele_name"))
        .zip(column(&exact, "count"))
        .map(|((case, allele), count)| ((case, allele), count.parse().unwrap()))
        .collect();
    // What the genotypes say: reads per database allele and donor. Reads
    // with an error do not contain the allele and are not counted.
    let mut expected: BTreeMap<(String, String), i64> = BTreeMap::new();
    for (d, donor) in plate.genotypes.iter().enumerate() {
        for (g, copies) in donor.iter().enumerate() {
            for copy in copies {
                if let Some(name) = plate.allele_name(g, copy) {
                    *expected
                        .entry((plate.indices[d].2.clone(), name))
                        .or_default() += READS_PER_COPY as i64;
                }
            }
        }
    }
    assert_eq!(found, expected);
    let heptamers: BTreeSet<String> = column(&exact, "heptamer").into_iter().collect();
    assert_eq!(heptamers, BTreeSet::from([HEPTAMER.to_string()]));

    run(
        dir.path(),
        &["analyze", "haplotype", "exact.tsv.gz", "genotypes.tsv"],
    );
    let path = ["genotypes.tsv", "genotypes.tsv.gz"]
        .iter()
        .map(|name| dir.path().join(name))
        .find(|path| path.is_file())
        .expect("the genotype table was written");
    let genotypes = table(path);
    let called: BTreeMap<(String, String), String> = column(&genotypes, "case")
        .into_iter()
        .zip(column(&genotypes, "gene"))
        .zip(column(&genotypes, "genotype"))
        .collect();
    for (d, donor) in plate.genotypes.iter().enumerate() {
        for (g, copies) in donor.iter().enumerate() {
            // Only database alleles are visible to the exact search.
            let known: BTreeSet<String> = copies
                .iter()
                .filter_map(|c| plate.allele_name(g, c))
                .collect();
            let expected = if known.len() == 2 {
                "heterozygous"
            } else {
                "homozygous"
            };
            let key = (plate.indices[d].2.clone(), plate.genes[g].name.clone());
            assert_eq!(
                called.get(&key).map(String::as_str),
                Some(expected),
                "{key:?}"
            );
        }
    }
}

/// What `discover alleles` must report for the plate, whichever aligner
/// compared the reads with the database.
fn check_discovery(plate: &Plate, result: &Frame) {
    let names = column(result, "allele_name");
    let cases = column(result, "case");
    let sequences = column(result, "sequence");
    let new: Vec<usize> = (0..result.nrows())
        .filter(|r| names[*r].contains("_S"))
        .collect();
    // The new allele in its three carriers, and nothing else that is new.
    let carriers: BTreeSet<&str> = new.iter().map(|r| cases[*r].as_str()).collect();
    let expected: BTreeSet<&str> = NOVEL_CARRIERS
        .iter()
        .map(|d| plate.indices[*d].2.as_str())
        .collect();
    assert_eq!(carriers, expected);
    assert_eq!(new.len(), NOVEL_CARRIERS.len());
    let nearest = format!("{}*01_S", plate.genes[NOVEL_GENE].name);
    for row in &new {
        assert_eq!(sequences[*row], plate.novel);
        assert!(names[*row].starts_with(&nearest), "{}", names[*row]);
    }
    // Every database allele of every donor is reported under its own name.
    let reported: BTreeSet<(&str, &str)> = (0..result.nrows())
        .map(|r| (cases[r].as_str(), names[r].as_str()))
        .collect();
    for (d, donor) in plate.genotypes.iter().enumerate() {
        for (g, copies) in donor.iter().enumerate() {
            for name in copies.iter().filter_map(|c| plate.allele_name(g, c)) {
                let key = (plate.indices[d].2.as_str(), name.as_str());
                assert!(reported.contains(&key), "{key:?} is missing");
            }
        }
    }

    // The evidence columns of the new allele.
    let number = |name: &str, row: usize| -> f64 {
        column(result, name)[row]
            .parse()
            .unwrap_or_else(|_| panic!("{name} is empty in row {row}"))
    };
    for row in &new {
        assert_eq!(number("db_distance", *row), 1.0);
        assert_eq!(number("carriers", *row), NOVEL_CARRIERS.len() as f64);
        let copies = number("copies", *row);
        assert!((0.7..1.4).contains(&copies), "copies {copies}");
        assert!(number("evidence", *row) > 0.0);
        assert_eq!(column(result, "segregates")[*row], "true");
    }
}

#[test]
fn blast_discovers_the_allele_missing_from_the_database_and_keeps_its_search() {
    if !blastn_available() {
        eprintln!("skipped: blastn is not on the PATH");
        return;
    }
    let (dir, plate) = demultiplexed();
    let discover = [
        "discover",
        "alleles",
        "demux.tsv.gz",
        "db.fasta",
        "novel.tsv",
        "-g",
        "V",
        "--assign-with",
        "blast",
    ];
    let first = run(dir.path(), &discover);
    // BLAST is the legacy way; whoever asks for it is told so.
    assert!(
        printed(&first).contains(
            "warning: Assigning the reads with BLAST is the legacy way, kept to repeat analyses that were made with it"
        ),
        "{}",
        printed(&first)
    );
    assert!(!printed(&first).contains("Skipping BLASTn"));
    let result_path = dir.path().join("novel.tsv.gz");
    check_discovery(&plate, &table(result_path.clone()));

    // A second run reuses the search and gives the same table.
    let before = std::fs::read(&result_path).unwrap();
    let second = run(dir.path(), &discover);
    assert!(printed(&second).contains("Skipping BLASTn"));
    assert_eq!(std::fs::read(&result_path).unwrap(), before);

    // Another database on the same reads has its own intermediate files
    // and leaves the first run's search in place.
    let database = std::fs::read_to_string(dir.path().join("db.fasta")).unwrap();
    let half: String = database
        .lines()
        .take(2 * GENES)
        .map(|l| format!("{l}\n"))
        .collect();
    std::fs::write(dir.path().join("half.fasta"), half).unwrap();
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "half.fasta",
            "half.tsv",
            "-g",
            "V",
            "--assign-with",
            "blast",
        ],
    );
    let run_directories = std::fs::read_dir(dir.path().join(".immunediscover/blast"))
        .unwrap()
        .count();
    assert_eq!(run_directories, 2);
    let third = run(dir.path(), &discover);
    assert!(printed(&third).contains("Skipping BLASTn"));

    // Export of the new allele: one record, found in three donors.
    run(
        dir.path(),
        &[
            "table",
            "to-fasta",
            "novel.tsv.gz",
            "novel.fasta",
            "--name-column",
            "allele_name",
            "--sequence-column",
            "sequence",
            "--name-pattern",
            "_S",
            "--min-cases",
            "2",
        ],
    );
    let exported = std::fs::read_to_string(dir.path().join("novel.fasta")).unwrap();
    assert_eq!(exported.matches('>').count(), 1);
    assert!(exported.replace('\n', "").ends_with(&plate.novel));
}

/// Rows of a discovery table as (case, sequence, name, reads), sorted.
fn discovered(result: &Frame) -> Vec<(String, String, String, String)> {
    let mut rows: Vec<_> = column(result, "case")
        .into_iter()
        .zip(column(result, "sequence"))
        .zip(column(result, "allele_name"))
        .zip(column(result, "count"))
        .map(|(((case, sequence), name), count)| (case, sequence, name, count))
        .collect();
    rows.sort();
    rows
}

#[test]
fn the_allele_missing_from_the_database_is_discovered() {
    let (dir, plate) = demultiplexed();
    // Nothing is said about the aligner: the built-in one is used.
    let output = run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "builtin.tsv",
            "-g",
            "V",
        ],
    );
    assert!(printed(&output).contains("Built-in aligner"));
    // The time the alignment took and its speed are reported.
    assert!(printed(&output).contains("reads per second"));
    // The presets are applied, but nothing of BLAST is used or reported.
    assert!(printed(&output).contains("Applying V preset --min-length"));
    for word in ["blastn", "megablast", "preset args", "legacy"] {
        assert!(!printed(&output).contains(word), "{word} in the log");
    }
    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args([
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "refused.tsv",
            "--blast-args",
            "-task blastn",
        ])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(printed(&refused).contains(
        "--blast-args sets options of blastn, but the reads are assigned by the built-in aligner. Add --assign-with blast"
    ));

    let builtin = table(dir.path().join("builtin.tsv.gz"));
    check_discovery(&plate, &builtin);

    // A stricter aligner gives the same alleles here, where every read is
    // near one; its option belongs to the built-in aligner alone.
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "strict.tsv",
            "-g",
            "V",
            "--min-identity",
            "0.9",
        ],
    );
    let strict = table(dir.path().join("strict.tsv.gz"));
    assert_eq!(discovered(&strict), discovered(&builtin));
    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args([
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "refused.tsv",
            "--assign-with",
            "blast",
            "--min-identity",
            "0.9",
        ])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(printed(&refused).contains("--min-identity is an option of the built-in aligner"));

    if !blastn_available() {
        eprintln!("comparison with BLAST skipped: blastn is not on the PATH");
        return;
    }
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "db.fasta",
            "blast.tsv",
            "-g",
            "V",
            "--assign-with",
            "blast",
        ],
    );
    let blast = table(dir.path().join("blast.tsv.gz"));
    assert_eq!(discovered(&builtin), discovered(&blast));
}

#[test]
fn a_difference_at_the_first_base_of_an_allele_is_not_clipped() {
    let (dir, plate) = demultiplexed();
    // A database whose third gene starts with another base than the
    // alleles of the plate: every allele of that gene is new, and differs
    // from the database exactly where a local alignment would stop early.
    let gene = 2;
    let mut database = String::new();
    for (g, known) in plate.genes.iter().enumerate() {
        let allele = &known.alleles[0];
        let sequence = if g == gene {
            substitute(allele, 0)
        } else {
            allele.clone()
        };
        let _ = writeln!(database, ">{}*01\n{sequence}", known.name);
    }
    std::fs::write(dir.path().join("changed.fasta"), database).unwrap();
    // No surrounding bases: the first base of the allele is the first
    // base that is compared.
    run(
        dir.path(),
        &[
            "discover",
            "alleles",
            "demux.tsv.gz",
            "changed.fasta",
            "ends.tsv",
            "-g",
            "V",
            "--flank-before",
            "0",
            "--flank-after",
            "0",
            "--assign-with",
            "builtin",
        ],
    );
    let result = table(dir.path().join("ends.tsv.gz"));
    let rows = discovered(&result);
    let prefix = format!("{}*01_S", plate.genes[gene].name);
    for (d, donor) in plate.genotypes.iter().enumerate() {
        let case = &plate.indices[d].2;
        let copies: BTreeSet<&String> = donor[gene].iter().collect();
        for copy in copies {
            let found = rows
                .iter()
                .find(|(c, sequence, _, _)| c == case && sequence == copy);
            let (_, _, name, _) = found.unwrap_or_else(|| panic!("{case}: allele not found whole"));
            assert!(name.starts_with(&prefix), "{name}");
        }
    }
}

#[test]
fn align_names_the_allele_of_every_read() {
    let (dir, plate) = demultiplexed();
    run(
        dir.path(),
        &[
            "search",
            "nearest",
            "demux.tsv.gz",
            "db.fasta",
            "hits.tsv.gz",
        ],
    );
    let hits = table(dir.path().join("hits.tsv.gz"));
    assert_eq!(hits.nrows(), plate.reads.len());
    let cases = column(&hits, "case");
    let alleles = column(&hits, "allele");
    let differences = column(&hits, "differences");
    let sequences = column(&hits, "sequence");
    let coverage = column(&hits, "coverage");
    assert!(coverage.iter().all(|c| c == "1.0"), "every allele is whole");

    // Reads per donor and allele that match it exactly.
    let mut exact: BTreeMap<(&str, &str), usize> = BTreeMap::new();
    for row in 0..hits.nrows() {
        if differences[row] == "0" {
            *exact
                .entry((cases[row].as_str(), alleles[row].as_str()))
                .or_default() += 1;
        }
    }
    let mut expected: BTreeMap<(&str, String), usize> = BTreeMap::new();
    for (d, donor) in plate.genotypes.iter().enumerate() {
        for (g, copies) in donor.iter().enumerate() {
            for name in copies.iter().filter_map(|c| plate.allele_name(g, c)) {
                *expected
                    .entry((plate.indices[d].2.as_str(), name))
                    .or_default() += READS_PER_COPY;
            }
        }
    }
    for ((case, name), reads) in &expected {
        // A read with a sequencing error may happen to equal the other
        // allele of the gene; never fewer than the error-free reads.
        let found = exact.get(&(*case, name.as_str())).copied().unwrap_or(0);
        assert!(found >= *reads, "{case} {name}: {found} of {reads}");
    }

    // Reads of the new allele: one difference from its nearest allele,
    // and the sequence that is reported is the new allele itself.
    let nearest = format!("{}*01", plate.genes[NOVEL_GENE].name);
    let carriers: BTreeSet<&str> = NOVEL_CARRIERS
        .iter()
        .map(|d| plate.indices[*d].2.as_str())
        .collect();
    let of_novel = (0..hits.nrows())
        .filter(|&row| sequences[row] == plate.novel)
        .inspect(|&row| {
            assert_eq!(alleles[row], nearest);
            assert_eq!(differences[row], "1");
            assert!(carriers.contains(cases[row].as_str()));
        })
        .count();
    assert!(of_novel >= NOVEL_CARRIERS.len() * READS_PER_COPY);

    // The same matches in the layout of BLAST.
    run(
        dir.path(),
        &[
            "search",
            "nearest",
            "demux.tsv.gz",
            "db.fasta",
            "hits.blast",
            "--format",
            "blast",
        ],
    );
    let text = std::fs::read_to_string(dir.path().join("hits.blast")).unwrap();
    assert_eq!(text.lines().count(), plate.reads.len());
    assert!(text.lines().all(|line| line.split('\t').count() == 12));
}

fn reverse_complement(sequence: &str) -> String {
    sequence
        .bytes()
        .rev()
        .map(|base| match base {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'A',
        })
        .collect()
}

/// `text` with `insert` written over it from `at`.
fn written_over(text: &str, at: usize, insert: &str) -> String {
    format!("{}{insert}{}", &text[..at], &text[at + insert.len()..])
}

/// A small genome and candidates of every kind, written to `dir`.
///
/// Chromosome 14 holds one gene as written and one turned around;
/// chromosome 15 holds a distant relative of a third gene. `headers` are
/// the header lines of chromosomes 1, 14 and 15.
fn genome_and_candidates(dir: &Path, headers: [&str; 3]) -> [String; 3] {
    let mut generator = Generator(0x6E0E_5EA2_C4A7_11D3);
    let genes: [String; 3] = std::array::from_fn(|_| generator.sequence(300));
    let mut relative = genes[2].clone();
    for at in (7..300).step_by(15) {
        relative = substitute(&relative, at);
    }
    let chromosome_1 = generator.sequence(30_000);
    let chromosome_14 = written_over(&generator.sequence(40_000), 10_000, &genes[0]);
    let chromosome_14 = written_over(&chromosome_14, 25_000, &reverse_complement(&genes[1]));
    let chromosome_15 = written_over(&generator.sequence(30_000), 5_000, &relative);
    // Lower case marks repeats in some genome files and means nothing.
    let chromosome_14 = written_over(
        &chromosome_14,
        10_050,
        &chromosome_14[10_050..10_150].to_lowercase(),
    );
    let mut genome = String::new();
    for (header, bases) in headers
        .iter()
        .zip([&chromosome_1, &chromosome_14, &chromosome_15])
    {
        let _ = writeln!(genome, ">{header}");
        for line in bases.as_bytes().chunks(60) {
            let _ = writeln!(genome, "{}", std::str::from_utf8(line).unwrap());
        }
    }
    std::fs::write(dir.join("genome.fa"), genome).unwrap();

    let new_allele = substitute(&substitute(&genes[0], 120), 200);
    let candidates = [
        ("known", genes[0].clone()),
        ("new", new_allele),
        ("turned", genes[1].clone()),
        ("elsewhere", genes[2].clone()),
        ("nowhere", generator.sequence(300)),
    ];
    let mut text = String::from("allele_name\tsequence\n");
    for (name, sequence) in &candidates {
        let _ = writeln!(text, "{name}\t{sequence}");
    }
    std::fs::write(dir.join("candidates.tsv"), text).unwrap();
    genes
}

/// What `search genome` must report for the genome above, whose
/// chromosome 14 record is called `name`.
fn check_genome_result(dir: &Path, output: &str, name: &str, genes: &[String; 3]) {
    let kept = table(dir.join(format!("{output}.gz")));
    assert_eq!(column(&kept, "allele_name"), ["known", "new", "turned"]);
    assert_eq!(
        column(&kept, "position"),
        [
            format!("{name}:10000"),
            format!("{name}:10000"),
            format!("{name}:25000")
        ]
    );
    assert_eq!(column(&kept, "edit_distance"), ["0", "2", "0"]);
    assert_eq!(column(&kept, "orientation"), ["+", "+", "-"]);
    assert_eq!(column(&kept, "cigar"), ["300=", "120=1X79=1X99=", "300="]);
    // The genome at the place, written like the candidate and in upper case.
    assert_eq!(
        column(&kept, "ref_sequence"),
        [genes[0].clone(), genes[0].clone(), genes[1].clone()]
    );

    let discarded = table(dir.join(format!("{output}.discarded.tsv")));
    assert_eq!(column(&discarded, "name"), ["elsewhere", "nowhere"]);
    assert_eq!(column(&discarded, "edit_distance")[0], "20");
    assert!(column(&discarded, "position")[0].ends_with(":5000"));
    assert_eq!(column(&discarded, "description")[1], "no place near enough");
}

#[test]
fn candidates_are_kept_when_they_lie_on_the_right_chromosome() {
    let dir = tempfile::tempdir().unwrap();
    // Names as UCSC writes them.
    let genes = genome_and_candidates(dir.path(), ["chr1", "chr14", "chr15"]);
    let output = run(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "kept.tsv",
            "genome.fa",
        ],
    );
    assert!(printed(&output).contains("5 sequences processed, 3 lie on chromosome 14"));
    assert!(printed(&output).contains("bases per second"));
    check_genome_result(dir.path(), "kept.tsv", "chr14", &genes);

    // The same genome gzipped, under the name of the command this one
    // replaces, and asked for chromosome 15: only its candidate is kept.
    let text = std::fs::read(dir.path().join("genome.fa")).unwrap();
    let mut encoder = flate2::write::GzEncoder::new(
        std::fs::File::create(dir.path().join("genome.fa.gz")).unwrap(),
        flate2::Compression::fast(),
    );
    std::io::Write::write_all(&mut encoder, &text).unwrap();
    encoder.finish().unwrap();
    run(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "fifteen.tsv",
            "genome.fa.gz",
            "-c",
            "chr15",
        ],
    );
    let kept = table(dir.path().join("fifteen.tsv.gz"));
    assert_eq!(column(&kept, "allele_name"), ["elsewhere"]);
    assert_eq!(column(&kept, "edit_distance"), ["20"]);
    // Where the other candidates lie is told in the list of the dropped.
    let discarded = table(dir.path().join("fifteen.tsv.discarded.tsv"));
    assert_eq!(
        column(&discarded, "name"),
        ["known", "new", "turned", "nowhere"]
    );
    assert_eq!(column(&discarded, "position")[0], "chr14:10000");

    // A chromosome the genome does not have is an error, not an empty table.
    let refused = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args([
            "search",
            "genome",
            "candidates.tsv",
            "none.tsv",
            "genome.fa",
        ])
        .args(["-c", "22"])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(printed(&refused).contains("No record of the genome belongs to chromosome 22"));
}

#[test]
fn genomes_with_descriptions_and_from_a_stream_give_the_same_answer() {
    let dir = tempfile::tempdir().unwrap();
    // Headers as NCBI writes them; chromosome 1 must not pass for 14.
    let genes = genome_and_candidates(
        dir.path(),
        [
            "NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14 Primary Assembly",
            "NC_000014.9 Homo sapiens chromosome 14, GRCh38.p14 Primary Assembly",
            "NC_000015.10 Homo sapiens chromosome 15, GRCh38.p14 Primary Assembly",
        ],
    );
    run(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "kept.tsv",
            "genome.fa",
            "-c",
            "chromosome 14",
            "--header-pattern",
            "Primary Assembly|alternate locus",
        ],
    );
    check_genome_result(dir.path(), "kept.tsv", "NC_000014.9", &genes);

    // From the standard input.
    let genome = std::fs::File::open(dir.path().join("genome.fa")).unwrap();
    let piped = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(["search", "genome", "candidates.tsv", "piped.tsv", "-"])
        .current_dir(dir.path())
        .stdin(genome)
        .output()
        .unwrap();
    assert!(piped.status.success(), "{}", printed(&piped));
    check_genome_result(dir.path(), "piped.tsv", "NC_000014.9", &genes);

    // From an address, as a genome on a server is read. `curl` fetches
    // it; a file address needs no network.
    let has_curl = Command::new("curl")
        .arg("--version")
        .output()
        .is_ok_and(|out| out.status.success());
    if !has_curl {
        eprintln!("reading from an address skipped: curl is not on the PATH");
        return;
    }
    let address = format!("file://{}", dir.path().join("genome.fa").display());
    let output = run(
        dir.path(),
        &[
            "search",
            "genome",
            "candidates.tsv",
            "fetched.tsv",
            &address,
        ],
    );
    assert!(printed(&output).contains("not stored"));
    check_genome_result(dir.path(), "fetched.tsv", "NC_000014.9", &genes);
    // A download that fails is said to have failed.
    let missing = format!("file://{}", dir.path().join("missing.fa").display());
    let failed = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(["search", "genome", "candidates.tsv", "failed.tsv", &missing])
        .current_dir(dir.path())
        .output()
        .unwrap();
    assert!(!failed.status.success());
    assert!(printed(&failed).contains("curl"), "{}", printed(&failed));
}
