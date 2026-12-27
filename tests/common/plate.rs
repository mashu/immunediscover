//! The synthetic plate: twelve donors, five genes and the reads of their
//! alleles, and what is true about it.

use std::fmt::Write as _;
use std::path::Path;

use super::program::run;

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
    /// `(forward index, reverse index, donor)` per well.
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
        let mut sheet = String::from("forward_index\treverse_index\tdonor\n");
        for (forward, reverse, donor) in &self.indices {
            let _ = writeln!(sheet, "{forward}\t{reverse}\t{donor}");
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

/// The plate, written into a fresh directory.
pub fn plate_folder() -> (tempfile::TempDir, Plate) {
    let dir = tempfile::tempdir().unwrap();
    let plate = Plate::generate();
    plate.write(dir.path());
    (dir, plate)
}
