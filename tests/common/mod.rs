//! The synthetic plate and the helpers the end-to-end tests share.
//!
//! Nothing here comes from real samples: genes, alleles, donors and reads
//! are generated from a fixed seed.

// Each file of tests uses its own part of this module.
#![allow(dead_code)]

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use immunediscover::frame::Frame;
use immunediscover::io::tsv::read_tsv;

pub const DONORS: usize = 12;
pub const GENES: usize = 5;
pub const READS_PER_COPY: usize = 30;
/// The donors carrying the allele that is missing from the database.
pub const NOVEL_CARRIERS: [usize; 3] = [0, 3, 6];
pub const NOVEL_GENE: usize = 1;
pub const HEPTAMER: &str = "CACAGTG";

/// Small deterministic generator (xorshift64*), so that the plate is the
/// same on every machine without depending on a random number crate.
pub struct Generator(pub u64);

impl Generator {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    pub fn sequence(&mut self, length: usize) -> String {
        (0..length)
            .map(|_| b"ACGT"[self.below(4)] as char)
            .collect()
    }
}

pub fn substitute(sequence: &str, position: usize) -> String {
    let mut bytes = sequence.as_bytes().to_vec();
    bytes[position] = match bytes[position] {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    String::from_utf8(bytes).expect("nucleotides")
}

pub struct Gene {
    pub name: String,
    /// Bases before the gene in every read of it.
    pub upstream: String,
    /// Bases after the heptamer.
    pub downstream: String,
    pub alleles: [String; 2],
}

/// The synthetic plate and what is true about it.
pub struct Plate {
    pub genes: Vec<Gene>,
    pub novel: String,
    /// `(forward index, reverse index, case)` per well.
    pub indices: Vec<(String, String, String)>,
    /// `[donor][gene]`: the sequences on the two chromosomes.
    pub genotypes: Vec<Vec<[String; 2]>>,
    pub reads: Vec<String>,
}

impl Plate {
    pub fn generate() -> Plate {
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

    pub fn write(&self, dir: &Path) {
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

    pub fn allele_name(&self, gene: usize, sequence: &str) -> Option<String> {
        let allele = self.genes[gene]
            .alleles
            .iter()
            .position(|a| a == sequence)?;
        Some(format!("{}*0{}", self.genes[gene].name, allele + 1))
    }
}

pub fn run(dir: &Path, arguments: &[&str]) -> Output {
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

/// Run a command that has to fail, and return what it printed.
pub fn failed(dir: &Path, arguments: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_immunediscover"))
        .args(arguments)
        .current_dir(dir)
        .output()
        .expect("the program starts");
    assert!(
        !output.status.success(),
        "immunediscover {} was expected to fail:\n{}",
        arguments.join(" "),
        printed(&output)
    );
    printed(&output)
}

pub fn printed(output: &Output) -> String {
    format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    )
}

pub fn column(frame: &Frame, name: &str) -> Vec<String> {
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

pub fn table(path: PathBuf) -> Frame {
    read_tsv(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The plate, demultiplexed in a fresh directory.
pub fn demultiplexed() -> (tempfile::TempDir, Plate) {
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

pub fn blastn_available() -> bool {
    let found = Command::new("blastn").arg("-version").output().is_ok();
    if !found && std::env::var_os("IMMUNEDISCOVER_REQUIRE_BLAST").is_some() {
        panic!("blastn is required for this run (IMMUNEDISCOVER_REQUIRE_BLAST) but was not found");
    }
    found
}
