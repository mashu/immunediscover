//! Evidence that a sequence seen in a donor is a real germline allele.
//!
//! A read count alone says little: it has to be compared with what a real
//! allele would give in this well and with what artifacts give on this
//! plate. This module turns the sequences of a table into one
//! [`Observation`] per sequence and well and attaches that comparison to
//! it, in this order ([`assess`]):
//!
//! 1. [`amplification`]: genomic DNA carries every gene in the same
//!    number of copies, so the reads of a gene in a well are (amount of
//!    DNA) x (primer efficiency) x copies. Fitting the first two over the
//!    plate gives every sequence a **dosage** in copies. [`complement`]
//!    finds the sequences outside the database that count with their gene,
//!    and [`chromosomes`] the genes that most donors hold only once.
//! 2. [`parents`]: the nearest more abundant sequence of the same gene in
//!    the same well is what the sequence could be a copy of
//!    ([`kinds::Kind`] names the relation).
//! 3. [`plate`]: how the sequence behaves across the donors of the plate.
//! 4. [`artifact_rate`]: the evidence itself. How far do the reads of the
//!    more abundant sequence account for this one, and among the sequences
//!    of the plate that are like it and hold about its dosage, which share
//!    is expected to be artifacts?
//! 5. [`recurrence`]: for a variant most donors show at a low, steady
//!    ratio to its parent, whether this donor holds more of it than a
//!    fluctuation explains. It can only lower the evidence.
//!
//! A sample is measured per well, and results stay per well: the rest of
//! the plate is only used to learn rates and distributions. A donor is a
//! name of the column `donor`: where donors are counted or compared, the
//! wells of one donor are one donor ([`wells`]).
//!
//! What the evidence measures is whether a sequence is present in a well
//! in a copy-like amount. It does not say which gene the sequence belongs
//! to: a sequence at the same level in every donor, or in more than two
//! copies, may be as real as any and still come from another locus (see
//! `ubiquitous`).

pub mod amplification;
pub mod artifact_rate;
pub mod chromosomes;
pub mod complement;
pub mod kinds;
pub mod observations;
pub mod parents;
pub mod plate;
pub mod recurrence;
pub mod wells;

pub use amplification::Amplification;
pub use artifact_rate::ArtifactRate;
pub use kinds::Kind;
pub use observations::{from_clusters, read_clusters};
pub use recurrence::Recurrence;
pub use wells::Wells;

/// One sequence in one well, summed over its extension variants.
#[derive(Debug, Clone)]
pub struct Observation {
    /// Index of the well (well + donor) on the plate. Which donor the well
    /// holds is told by [`Wells`].
    pub well: usize,
    pub gene: String,
    /// Database allele of the best BLAST hit.
    pub nearest: String,
    pub sequence: String,
    /// Reads with this sequence in any extension context.
    pub count: u64,
    /// Reads of its best-supported extension variant.
    pub best_full_count: u64,
    pub best_full_ratio: f64,
    /// `count` relative to the best sequence of the gene in the well.
    pub ratio: f64,
    /// Differences from `nearest`; 0 for a database allele.
    pub db_distance: u64,
    pub evidence: Evidence,
}

impl Observation {
    pub fn is_database_allele(&self) -> bool {
        self.db_distance == 0
    }
}

/// The two more abundant sequences a sequence could be joined from
/// (indices into the observations), and where: the bases up to
/// `last_of_head` fit the head alone, those from `first_of_tail` on the
/// tail alone (counted from 1); the bases between fit both.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Join {
    pub head: usize,
    pub tail: usize,
    pub last_of_head: usize,
    pub first_of_tail: usize,
}

/// Something more abundant in the same well that a sequence could be a
/// copy of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Source {
    /// The relation of the sequence to it.
    pub kind: Kind,
    /// Its reads; for a join of two, those of the less abundant of the
    /// two: a join needs both.
    pub reads: u64,
}

/// What the models say about an [`Observation`]. `None` where a quantity
/// could not be computed.
#[derive(Debug, Clone, Default)]
pub struct Evidence {
    /// Reads one copy of the gene is expected to give in this well.
    pub per_copy_reads: Option<f64>,
    /// Estimated copies: 1 is one chromosome's worth of reads.
    pub dosage: Option<f64>,
    /// The more abundant sequence it could be a copy of (index into the
    /// observations), and the differences from it.
    pub parent: Option<(usize, usize)>,
    /// Everything it could be a copy of: the more abundant sequences of
    /// its gene in the well that were examined, and the two of a join.
    pub sources: Vec<Source>,
    /// Starts like one more abundant sequence of the well, ends like another.
    pub join_of_two: bool,
    /// The two it starts and ends like, and where they join.
    pub join: Option<Join>,
    /// Donors on the plate holding a copy-like amount of the sequence in
    /// one of their wells.
    pub carriers: usize,
    /// Those of them that are not the donor of this well.
    pub other_carriers: usize,
    /// Donors on the plate in which the sequence is seen at all.
    pub donors_seen: usize,
    /// Share of the other donors holding its parent in which its ratio to
    /// the parent is the same as here (within a factor of three).
    pub steady: Option<f64>,
    /// Share of the other donors carrying it that hold its parent too;
    /// `None` where no other donor carries it.
    pub with_parent: Option<f64>,
    /// Whether the plate has donors enough in whom the gene can be told
    /// to say that the sequence segregates, or that it does not.
    pub segregation_told: bool,
    /// It does not segregate in this cohort: carried by at least
    /// [`plate::UBIQUITOUS_SHARE`] of the donors that can be told, or following its parent:
    /// at the same ratio to it in that share of the other donors that hold
    /// the parent, and carried by no more than the rest without it.
    pub ubiquitous: bool,
    /// The highest ratio to the parent that more than half of the other
    /// donors holding the parent reach: 0 where most of them do not show
    /// the sequence at all.
    pub recurrent_ratio: Option<f64>,
    /// Evidence: -log10 of the share of artifacts expected among the
    /// sequences of the plate that are like this one and hold about its
    /// dosage (2 = one in a hundred). 0 where artifacts are as common as
    /// candidates; `None` where the well is too shallow for the gene.
    pub score: Option<f64>,
}

impl Evidence {
    /// Whether most of the other donors holding the parent show the
    /// sequence too: whatever it is, it did not arise by chance in this
    /// donor.
    pub fn recurs(&self) -> bool {
        self.recurrent_ratio.is_some_and(|ratio| ratio > 0.0)
    }

    /// The relation to the more abundant sequences of the gene in the
    /// well, as the column `relation` words it.
    pub fn kind(&self) -> Kind {
        match self.parent {
            _ if self.join_of_two => Kind::JoinOfTwo,
            None => Kind::NoParent,
            Some((_, differences)) => Kind::at(differences),
        }
    }

    /// What the relation says the sequence could be a copy of: of the
    /// sources of its kind, the one with the most reads. `None` at the
    /// top of the gene.
    pub fn source(&self) -> Option<Source> {
        let kind = self.kind();
        self.sources
            .iter()
            .filter(|source| source.kind == kind)
            .max_by_key(|source| source.reads)
            .copied()
    }
}

/// The models fitted on a plate.
#[derive(Debug, Clone)]
pub struct Models {
    pub amplification: Amplification,
    pub artifact_rate: ArtifactRate,
    pub recurrence: Recurrence,
}

/// Fit the plate models and fill in the evidence of every observation.
/// `wells` says which donor every well of the observations holds.
pub fn assess(observations: &mut [Observation], wells: &Wells) -> Models {
    let amplification = Amplification::fit(observations, wells);
    amplification.set_dosage(observations);
    parents::assign(observations);
    let told = amplification.donors_told(wells);
    plate::set_context(observations, wells, |gene| {
        told.get(gene).copied().unwrap_or(0)
    });
    let artifact_rate = ArtifactRate::fit(observations);
    artifact_rate.set_scores(observations);
    let recurrence = Recurrence::fit(observations);
    recurrence.limit_scores(observations);
    Models {
        amplification,
        artifact_rate,
        recurrence,
    }
}

#[cfg(test)]
pub(crate) mod testing {
    use super::{Evidence, Observation};

    /// Chance for the simulations of the tests: the same numbers on every
    /// run and every machine (the generator SplitMix64).
    pub struct Dice(u64);

    impl Dice {
        pub fn new(seed: u64) -> Self {
            Dice(seed)
        }

        /// A number from 0 up to, not including, 1.
        pub fn uniform(&mut self) -> f64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
        }

        /// A Poisson count: the events of a unit of time when they come
        /// at `mean` per unit, counted by multiplying uniform numbers
        /// until the product falls below e^-mean.
        pub fn poisson(&mut self, mean: f64) -> u64 {
            let (limit, mut product, mut count) = ((-mean).exp(), self.uniform(), 0);
            while product > limit {
                product *= self.uniform();
                count += 1;
            }
            count
        }
    }

    /// A sequence of `length` bases drawn at random.
    pub fn bases(dice: &mut Dice, length: usize) -> String {
        (0..length)
            .map(|_| ['A', 'C', 'G', 'T'][(dice.uniform() * 4.0) as usize % 4])
            .collect()
    }

    /// `sequence` with another base at `place`.
    pub fn changed(sequence: &str, place: usize) -> String {
        let next = |base: u8| match base {
            b'A' => 'C',
            b'C' => 'G',
            b'G' => 'T',
            _ => 'A',
        };
        sequence
            .bytes()
            .enumerate()
            .map(|(at, base)| {
                if at == place {
                    next(base)
                } else {
                    base as char
                }
            })
            .collect()
    }

    /// The reads of a made-up plate, by well, gene and sequence.
    #[derive(Default, Clone)]
    pub struct Reads(pub std::collections::BTreeMap<(usize, String, String), u64>);

    impl Reads {
        /// Reads of a sequence of a gene in a well: a Poisson count around
        /// `mean`, every base of every read copied wrong with probability
        /// `error_rate` (into one of the three other bases, by chance).
        pub fn add(
            &mut self,
            dice: &mut Dice,
            (well, gene): (usize, &str),
            sequence: &str,
            mean: f64,
            error_rate: f64,
        ) {
            for _ in 0..dice.poisson(mean) {
                let read: String = sequence
                    .chars()
                    .map(|base| {
                        if dice.uniform() >= error_rate {
                            return base;
                        }
                        let others: Vec<char> = ['A', 'C', 'G', 'T']
                            .into_iter()
                            .filter(|b| *b != base)
                            .collect();
                        others[(dice.uniform() * 3.0) as usize % 3]
                    })
                    .collect();
                *self.0.entry((well, gene.to_string(), read)).or_insert(0) += 1;
            }
        }

        /// One observation per sequence and well; the sequences in
        /// `database` are database alleles, the others one difference
        /// from one.
        pub fn observations(&self, database: &[String]) -> Vec<Observation> {
            self.0
                .iter()
                .map(|((well, gene, sequence), count)| {
                    let mut o = observation(*well, gene, sequence, *count);
                    o.db_distance = u64::from(!database.contains(sequence));
                    o
                })
                .collect()
        }
    }

    /// A database allele observed `count` times in a well.
    pub fn observation(well: usize, gene: &str, sequence: &str, count: u64) -> Observation {
        Observation {
            well,
            gene: gene.to_string(),
            nearest: format!("{gene}*01"),
            sequence: sequence.to_string(),
            count,
            best_full_count: count,
            best_full_ratio: 1.0,
            ratio: 1.0,
            db_distance: 0,
            evidence: Evidence::default(),
        }
    }
}
