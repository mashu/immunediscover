//! What reads show around an allele, and in which donors.

use std::collections::HashMap;

use crate::commands::discover::alleles::plate::Donor;

/// The bases around one occurrence of an allele, written like the allele.
/// Both sides run *outwards*: `before` starts with the base next to the
/// first base of the allele, `after` with the base next to its last.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Context {
    pub before: Box<[u8]>,
    pub after: Box<[u8]>,
}

impl Context {
    /// `prefix` and `suffix` as they stand in a read, around the allele.
    pub fn around(prefix: &str, suffix: &str) -> Self {
        Context {
            before: prefix.bytes().rev().collect(),
            after: suffix.bytes().collect(),
        }
    }

    /// The bases on one side, outwards.
    pub fn on(&self, side: Side) -> &[u8] {
        match side {
            Side::Before => &self.before,
            Side::After => &self.after,
        }
    }
}

/// A side of an allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Side {
    Before,
    After,
}

impl Side {
    pub const BOTH: [Side; 2] = [Side::Before, Side::After];
}

/// How many reads of which donors show each context of an allele.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Contexts {
    /// Of every context the donors that show it, each once.
    seen: HashMap<Context, Vec<(Donor, u32)>>,
}

impl Contexts {
    pub fn add(&mut self, context: Context, donor: Donor, reads: u32) {
        let donors = self.seen.entry(context).or_default();
        // The reads of a donor mostly follow one another in the table.
        match donors.iter_mut().rev().find(|(held, _)| *held == donor) {
            Some((_, held)) => *held += reads,
            None => donors.push((donor, reads)),
        }
    }

    pub fn add_all(&mut self, others: &Contexts) {
        for (context, donor, reads) in others.by_donor() {
            self.add(context.clone(), donor, reads);
        }
    }

    /// Every context with the reads that show it.
    pub fn iter(&self) -> impl Iterator<Item = (&Context, u32)> {
        self.seen
            .iter()
            .map(|(context, donors)| (context, donors.iter().map(|&(_, reads)| reads).sum()))
    }

    /// Every context with its reads in every donor that shows it.
    pub fn by_donor(&self) -> impl Iterator<Item = (&Context, Donor, u32)> {
        self.seen.iter().flat_map(|(context, donors)| {
            donors
                .iter()
                .map(move |&(donor, reads)| (context, donor, reads))
        })
    }

    /// The reads in all.
    pub fn reads(&self) -> u64 {
        self.iter().map(|(_, reads)| u64::from(reads)).sum()
    }

    /// The reads of every donor in the contexts for which `counts` holds.
    pub fn reads_of_donors(&self, counts: impl Fn(&Context) -> bool) -> HashMap<Donor, u64> {
        let mut of_donor: HashMap<Donor, u64> = HashMap::new();
        for (context, donors) in &self.seen {
            if counts(context) {
                for &(donor, reads) in donors {
                    *of_donor.entry(donor).or_default() += u64::from(reads);
                }
            }
        }
        of_donor
    }

    /// The contexts for which `kept` holds.
    pub fn filtered(&self, kept: impl Fn(&Context) -> bool) -> Contexts {
        Contexts {
            seen: (self.seen.iter())
                .filter(|(context, _)| kept(context))
                .map(|(context, donors)| (context.clone(), donors.clone()))
                .collect(),
        }
    }
}
