//! Could a well hold reads of another well?
//!
//! Reads that end up in the wrong well bring the alleles of that well
//! with them, in small numbers. Most of them are too few to be reported
//! as alleles of the donor; some are enough, and the donor then seems to
//! carry two alleles of genes of which it has one, or three where it has
//! two. Either way they are in the reads: alleles with far fewer reads
//! than the main allele of their gene in the well.
//!
//! Every well has some of these. An allele can be read poorly, and a
//! read now and then lands in a well it does not belong to. A well that
//! received reads of one other well has many, and they are the alleles
//! that well carries. So three steps, each of them a count:
//!
//! 1. An allele has **few reads** in a well when it has at least
//!    [`MIN_READS`] and less than [`FEW`] of the reads of the allele of
//!    the same gene with the most. All alleles found count here, also
//!    those with too few reads to be reported. An allele that has few
//!    reads in most of the wells that have it ([`READ_POORLY_FROM`] or
//!    more) is left out: it is read poorly wherever it is.
//! 2. A well has **clearly more** such alleles than the others when it
//!    has at least [`MIN_ALLELES`] and lies outside the range of the
//!    plate: above the upper quartile by more than one and a half times
//!    the distance between the quartiles.
//! 3. For such a well the well is looked for that **accounts for** most
//!    of them: it carries the allele as a main allele of its own (not
//!    with few reads), in a share of its reads at least [`MUCH_MORE`]
//!    times the share here. Shares, not reads: a well with many reads
//!    has more of everything.
//!    When one well accounts for half of them or more, and for at
//!    least [`MIN_ALLELES`], the well is marked. Of two wells that
//!    account for as many, the one is named of whose own alleles fewer
//!    are missing here (a well that gave some of its reads gave some of
//!    every allele), and then the one whose reads stand in the more
//!    even proportion to the reads here. A further well is named when
//!    it does the same for the alleles that are left.
//!
//! This finds a well in which up to about a third of the reads are those
//! of another. With more, the alleles of the other well no longer have
//! few reads beside the donor's own, and the two cannot be told apart
//! this way.
//!
//! All of this is a matter of wells. A donor that sits in two wells is
//! looked at well by well: reads of another well in one of them say
//! nothing of the other. The wells of one donor carry the same alleles,
//! so they cannot be told apart this way either: an allele that the
//! donor carries as a main allele in another of its wells is the donor's
//! own here too, however few reads it has, and a well of the same donor
//! is never looked at as the well the reads came from.
//!
//! Nothing is taken out of the table. The mark is a reason to look at the
//! well.
//!
//! What a mark rests on can be written beside the table ([`evidence`]):
//! every allele with few reads of every well, with the wells that carry
//! it as a main allele and its share of the reads here and there. It
//! shows how far the well that is named stands out from the others.

use std::collections::{BTreeMap, HashMap, HashSet};

use super::counts::VariantColumns;
use crate::error::Result;
use crate::frame::{round_digits, Column, Frame};

/// Names of the columns added, in table order.
pub const COLUMNS: [&str; 8] = [
    "allele_few_reads",
    "donor_alleles_few_reads",
    "plate_alleles_few_reads_limit",
    "donor_possible_spill",
    "donor_spill_from",
    "donor_spill_alleles",
    "spill_from",
    "spill_from_count",
];

/// An allele counts from this many reads in a well.
pub const MIN_READS: i64 = 3;
/// An allele has few reads with less than this share of the reads of the
/// allele of its gene with the most in the well.
pub const FEW: f64 = 0.5;
/// A well is looked at from this many alleles with few reads, and a
/// well accounts for it from this many of them. Fewer are found in a
/// well without any reads of another: an allele that is read poorly in
/// one donor is often an allele that another donor carries.
pub const MIN_ALLELES: usize = 5;
/// An allele is said to be read poorly from this many wells that have
/// it, when it has few reads in most of them.
pub const READ_POORLY_FROM: usize = 5;
/// Another well holds "much more" of an allele when the allele has this
/// many times the share of the reads there that it has here.
pub const MUCH_MORE: f64 = 3.0;

/// An allele in a well. `well` is empty for a table that does not say
/// where its donors sit: every donor is then one well.
#[derive(Debug, Clone, PartialEq)]
pub struct Seen {
    pub well: String,
    pub case: String,
    pub gene: String,
    pub allele: String,
    pub count: i64,
}

/// A well that accounts for alleles of another, with those alleles. The
/// well is named by its donor ([`named`]).
pub type From = (String, Vec<String>);

/// What is made of the well of a donor.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Donor {
    /// Its alleles with few reads, by name.
    pub few: Vec<String>,
    /// Above this many alleles with few reads a well has far more than
    /// the other wells of the plate. The same for every well.
    pub limit: f64,
    /// The wells that account for them, the one that accounts for most
    /// first, each with the alleles it accounts for. Empty: the well is
    /// not marked.
    pub from: Vec<From>,
}

/// How a well is named where donors are named: by its donor, and, for a
/// donor that sits in more than one well, with the well.
pub fn named(well: &str, case: &str, wells_of_donor: usize) -> String {
    if wells_of_donor > 1 {
        format!("{case} (well {well})")
    } else {
        case.to_string()
    }
}

impl Donor {
    /// The well may hold reads of another well.
    pub fn possible_spill(&self) -> bool {
        !self.from.is_empty()
    }

    /// The well that accounts for an allele of this one, as it is named.
    pub fn from_of(&self, allele: &str) -> Option<&str> {
        self.from
            .iter()
            .find(|(_, alleles)| alleles.iter().any(|held| held == allele))
            .map(|(from, _)| from.as_str())
    }
}

/// The value below which `share` of the sorted values lie (nearest rank).
fn at_share(sorted: &[usize], share: f64) -> usize {
    if sorted.is_empty() {
        return 0;
    }
    let rank = (share * sorted.len() as f64).ceil() as usize;
    sorted[rank.clamp(1, sorted.len()) - 1]
}

/// Above this many alleles with few reads a well lies outside the range
/// of the plate.
fn range_of(numbers: &[usize]) -> f64 {
    let mut sorted = numbers.to_vec();
    sorted.sort_unstable();
    let (lower, upper) = (
        at_share(&sorted, 0.25) as f64,
        at_share(&sorted, 0.75) as f64,
    );
    upper + 1.5 * (upper - lower)
}

/// The alleles of a well: allele -> (gene, reads).
type Alleles<'a> = BTreeMap<&'a str, (&'a str, i64)>;

/// The reads of every allele in every well, and of the allele of every
/// gene with the most. What is called `donor` below is the number of a
/// well: the well of a donor.
struct Plate<'a> {
    /// The wells, as well and case, in the order of their names.
    wells: Vec<(&'a str, &'a str)>,
    /// How every well is named ([`named`]).
    donors: Vec<String>,
    /// For every well: the number of its donor.
    donor_of: Vec<usize>,
    /// For every well: its alleles.
    alleles: Vec<Alleles<'a>>,
    /// For every well: gene -> the reads of its allele with the most.
    most: Vec<HashMap<&'a str, i64>>,
    /// For every well: the reads of all its alleles together.
    all: Vec<i64>,
}

impl<'a> Plate<'a> {
    /// An allele that is given more than once for a well (once for
    /// everything that stands beside it in the reads) is one allele, with
    /// the most reads it is given with.
    ///
    /// The wells are kept in the order of their names, so that the order
    /// of the rows decides nothing, not even between two wells that
    /// account for another equally well.
    fn of(seen: &'a [Seen]) -> Self {
        let mut by_well: BTreeMap<(&str, &str), Alleles<'a>> = BTreeMap::new();
        for row in seen {
            let entry = by_well
                .entry((row.well.as_str(), row.case.as_str()))
                .or_default()
                .entry(row.allele.as_str())
                .or_insert((row.gene.as_str(), row.count));
            if (row.count, row.gene.as_str()) > (entry.1, entry.0) {
                *entry = (row.gene.as_str(), row.count);
            }
        }
        let (wells, alleles): (Vec<(&str, &str)>, Vec<Alleles<'a>>) = by_well.into_iter().unzip();
        let most = alleles
            .iter()
            .map(|alleles| {
                let mut most: HashMap<&str, i64> = HashMap::new();
                for &(gene, count) in alleles.values() {
                    let entry = most.entry(gene).or_insert(0);
                    *entry = (*entry).max(count);
                }
                most
            })
            .collect();
        let all = alleles
            .iter()
            .map(|alleles| alleles.values().map(|&(_, count)| count).sum())
            .collect();
        let mut numbers: HashMap<&str, usize> = HashMap::new();
        let donor_of: Vec<usize> = wells
            .iter()
            .map(|(_, case)| {
                let next = numbers.len();
                *numbers.entry(case).or_insert(next)
            })
            .collect();
        let mut wells_of = vec![0usize; numbers.len()];
        for donor in &donor_of {
            wells_of[*donor] += 1;
        }
        let donors = wells
            .iter()
            .zip(&donor_of)
            .map(|((well, case), donor)| named(well, case, wells_of[*donor]))
            .collect();
        Plate {
            wells,
            donors,
            donor_of,
            alleles,
            most,
            all,
        }
    }

    /// Two wells of one donor.
    fn same_donor(&self, well: usize, other: usize) -> bool {
        self.donor_of[well] == self.donor_of[other]
    }

    /// The allele is a main allele of the donor in another of its wells:
    /// the donor's own, however few reads it has here.
    fn own_elsewhere(&self, well: usize, allele: &str) -> bool {
        (0..self.wells.len())
            .any(|other| other != well && self.same_donor(well, other) && self.main(other, allele))
    }

    /// The alleles of every well that have few reads there, are not read
    /// poorly wherever they are, and are not the donor's own in another
    /// of its wells.
    fn few_of_every_well(&self, poorly: &HashSet<&str>) -> Vec<Vec<&'a str>> {
        (0..self.wells.len())
            .map(|well| {
                self.alleles[well]
                    .keys()
                    .copied()
                    .filter(|allele| {
                        self.few(well, allele)
                            && !poorly.contains(allele)
                            && !self.own_elsewhere(well, allele)
                    })
                    .collect()
            })
            .collect()
    }

    fn reads(&self, donor: usize, allele: &str) -> i64 {
        self.alleles[donor]
            .get(allele)
            .map_or(0, |&(_, count)| count)
    }

    /// The share of the reads of a well that show an allele. Shares, not
    /// reads, are held against each other between wells: a well with
    /// many reads has more of everything.
    fn share(&self, donor: usize, allele: &str) -> f64 {
        if self.all[donor] == 0 {
            return 0.0;
        }
        self.reads(donor, allele) as f64 / self.all[donor] as f64
    }

    /// The allele has few reads beside the main allele of its gene.
    fn few(&self, donor: usize, allele: &str) -> bool {
        match self.alleles[donor].get(allele) {
            Some(&(gene, count)) => {
                count >= MIN_READS && (count as f64) < FEW * self.most[donor][gene] as f64
            }
            None => false,
        }
    }

    /// The allele is a main allele of the well: there, and not with few reads.
    fn main(&self, donor: usize, allele: &str) -> bool {
        match self.alleles[donor].get(allele) {
            Some(&(gene, count)) => {
                count >= MIN_READS && (count as f64) >= FEW * self.most[donor][gene] as f64
            }
            None => false,
        }
    }

    /// How unevenly the reads of `alleles` in `donor` stand to those in
    /// `other`: the spread of the logarithm of their proportion.
    fn uneven(&self, donor: usize, other: usize, alleles: &[&str]) -> f64 {
        let shares: Vec<f64> = alleles
            .iter()
            .map(|allele| (self.share(donor, allele) / self.share(other, allele)).ln())
            .collect();
        if shares.len() < 2 {
            return 0.0;
        }
        let mean = shares.iter().sum::<f64>() / shares.len() as f64;
        (shares
            .iter()
            .map(|share| (share - mean).powi(2))
            .sum::<f64>()
            / shares.len() as f64)
            .sqrt()
    }

    /// The alleles that have few reads in most of the wells that have
    /// them: read poorly wherever they are, which says nothing of any
    /// one well.
    fn read_poorly(&self) -> HashSet<&'a str> {
        let mut have: HashMap<&str, (usize, usize)> = HashMap::new();
        for donor in 0..self.wells.len() {
            for (&allele, &(_, count)) in &self.alleles[donor] {
                if count >= MIN_READS {
                    let entry = have.entry(allele).or_insert((0, 0));
                    entry.0 += 1;
                    entry.1 += usize::from(self.few(donor, allele));
                }
            }
        }
        have.into_iter()
            .filter(|&(_, (all, few))| all >= READ_POORLY_FROM && 2 * few > all)
            .map(|(allele, _)| allele)
            .collect()
    }

    /// The alleles the reads of `other` would bring to `donor`: the main
    /// alleles of `other` that are not main alleles of `donor`. How many
    /// there are, and how many of them `donor` has with few reads.
    fn foreign(&self, donor: usize, other: usize, poorly: &HashSet<&str>) -> (usize, usize) {
        let foreign: Vec<&str> = self.alleles[other]
            .keys()
            .copied()
            .filter(|allele| {
                self.main(other, allele) && !self.main(donor, allele) && !poorly.contains(allele)
            })
            .collect();
        let found = foreign
            .iter()
            .filter(|allele| self.few(donor, allele))
            .count();
        (foreign.len(), found)
    }

    /// Of `left`, the alleles of `donor` that the well of `other` accounts for.
    fn accounted(&self, donor: usize, other: usize, left: &[&'a str]) -> Vec<&'a str> {
        left.iter()
            .copied()
            .filter(|allele| {
                self.main(other, allele)
                    && self.share(other, allele) >= MUCH_MORE * self.share(donor, allele)
            })
            .collect()
    }
}

/// What is made of every well, by the name of its donor ([`named`]: a
/// donor in one well is named as it is, a donor in several with the
/// well). `seen` is every allele found in every well, also those with
/// too few reads to be reported.
pub fn told(seen: &[Seen]) -> BTreeMap<String, Donor> {
    let plate = Plate::of(seen);
    let poorly = plate.read_poorly();
    let few = plate.few_of_every_well(&poorly);
    let range = range_of(&few.iter().map(Vec::len).collect::<Vec<_>>());
    let mut told = BTreeMap::new();
    for (donor, few) in few.iter().enumerate() {
        let mut from: Vec<From> = Vec::new();
        if few.len() >= MIN_ALLELES && few.len() as f64 > range {
            let mut left: Vec<&str> = few.clone();
            loop {
                // The well that accounts for most of what is left. Of two
                // that account for as many, the one of whose own alleles
                // fewer are missing here: a well that gave some of its
                // reads gave some of every allele. Then the one whose
                // reads stand in the more even proportion to the reads
                // here: every allele gave about the same share.
                let best = (0..plate.wells.len())
                    .filter(|&other| !plate.same_donor(donor, other))
                    .map(|other| {
                        let held = plate.accounted(donor, other, &left);
                        let uneven = plate.uneven(donor, other, &held);
                        let (foreign, found) = plate.foreign(donor, other, &poorly);
                        (held, foreign - found, uneven, other)
                    })
                    .max_by(|x, y| {
                        x.0.len()
                            .cmp(&y.0.len())
                            .then_with(|| y.1.cmp(&x.1))
                            .then_with(|| y.2.total_cmp(&x.2))
                            .then_with(|| y.3.cmp(&x.3))
                    });
                let Some((held, _, _, other)) = best else {
                    break;
                };
                let enough = 2 * held.len() >= left.len() && held.len() >= MIN_ALLELES;
                if !enough {
                    break;
                }
                left.retain(|allele| !held.contains(allele));
                from.push((
                    plate.donors[other].clone(),
                    held.iter().map(|allele| allele.to_string()).collect(),
                ));
                if left.is_empty() {
                    break;
                }
            }
        }
        told.insert(
            plate.donors[donor].clone(),
            Donor {
                few: few.iter().map(|allele| allele.to_string()).collect(),
                limit: range,
                from,
            },
        );
    }
    told
}

/// Names of the columns of the table of [`evidence`], in table order.
pub const EVIDENCE_COLUMNS: [&str; 17] = [
    "well",
    "case",
    "gene",
    "allele_name",
    "count",
    "ratio",
    "reads_share",
    "reported",
    "other_well",
    "other_case",
    "other_count",
    "other_reads_share",
    "share_times",
    "accounts",
    "is_spill_from",
    "other_foreign_alleles",
    "other_foreign_alleles_found",
];

/// What the marks rest on, as a table: a row for every allele with few
/// reads of a well and every well of another donor that carries the
/// allele as a main allele, with the reads and the share of the reads
/// here and there. An allele that no other donor carries has one row,
/// with nothing in the columns of the other well. `told` is what
/// [`told`] made of `seen`; `reported` holds the donors and alleles that
/// are in the table of the command (for a donor in several wells: in
/// any of them).
///
/// Of the rows of an allele, the well in which it has the largest share
/// beside its share here comes first. The last two columns say of the
/// other well, the same in each of its rows for a well: how many main
/// alleles it has that are not main alleles here (the alleles its reads
/// would bring), and how many of those are here with few reads.
pub fn evidence(
    seen: &[Seen],
    told: &BTreeMap<String, Donor>,
    reported: &HashSet<(String, String)>,
) -> Result<Frame> {
    let plate = Plate::of(seen);
    let index: HashMap<&str, usize> = plate
        .donors
        .iter()
        .enumerate()
        .map(|(at, donor)| (donor.as_str(), at))
        .collect();
    let (mut wells, mut other_wells) = (Vec::new(), Vec::new());
    let (mut cases, mut genes, mut alleles) = (Vec::new(), Vec::new(), Vec::new());
    let (mut counts, mut ratios, mut shares, mut in_table) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut others, mut other_counts, mut other_shares) = (Vec::new(), Vec::new(), Vec::new());
    let (mut times, mut accounts, mut named) = (Vec::new(), Vec::new(), Vec::new());
    let (mut foreign, mut foreign_found) = (Vec::new(), Vec::new());
    let poorly = plate.read_poorly();
    for (name, made) in told {
        let Some(&donor) = index.get(name.as_str()) else {
            continue;
        };
        let (well, case) = plate.wells[donor];
        for allele in &made.few {
            let Some(&(gene, count)) = plate.alleles[donor].get(allele.as_str()) else {
                continue;
            };
            let share = plate.share(donor, allele);
            let mut carriers: Vec<(f64, usize)> = (0..plate.wells.len())
                .filter(|&other| !plate.same_donor(donor, other) && plate.main(other, allele))
                .map(|other| (plate.share(other, allele) / share, other))
                .collect();
            carriers.sort_by(|x, y| y.0.total_cmp(&x.0).then_with(|| x.1.cmp(&y.1)));
            let rows: Vec<Option<(f64, usize)>> = if carriers.is_empty() {
                vec![None]
            } else {
                carriers.into_iter().map(Some).collect()
            };
            for other in rows {
                wells.push(well.to_string());
                other_wells.push(other.map(|(_, other)| plate.wells[other].0.to_string()));
                cases.push(case.to_string());
                genes.push(gene.to_string());
                alleles.push(allele.clone());
                counts.push(count);
                ratios.push(round_digits(
                    count as f64 / plate.most[donor][gene] as f64,
                    4,
                ));
                shares.push(round_digits(share, 6));
                in_table.push(reported.contains(&(case.to_string(), allele.clone())));
                others.push(other.map(|(_, other)| plate.wells[other].1.to_string()));
                other_counts.push(other.map(|(_, other)| plate.reads(other, allele)));
                other_shares
                    .push(other.map(|(_, other)| round_digits(plate.share(other, allele), 6)));
                times.push(other.map(|(times, _)| round_digits(times, 2)));
                accounts.push(other.map(|(times, _)| times >= MUCH_MORE));
                named.push(
                    other.map(|(_, other)| {
                        made.from_of(allele) == Some(plate.donors[other].as_str())
                    }),
                );
                let brought = other.map(|(_, other)| plate.foreign(donor, other, &poorly));
                foreign.push(brought.map(|(all, _)| all as i64));
                foreign_found.push(brought.map(|(_, found)| found as i64));
            }
        }
    }
    let columns = [
        Column::from_strings(wells),
        Column::from_strings(cases),
        Column::from_strings(genes),
        Column::from_strings(alleles),
        Column::from_ints(counts),
        Column::from_floats(ratios),
        Column::from_floats(shares),
        Column::from_bools(in_table),
        Column::Str(other_wells),
        Column::Str(others),
        Column::Int(other_counts),
        Column::Float(other_shares),
        Column::Float(times),
        Column::Bool(accounts),
        Column::Bool(named),
        Column::Int(foreign),
        Column::Int(foreign_found),
    ];
    Frame::from_columns(EVIDENCE_COLUMNS.into_iter().zip(columns))
}

/// The wells of the rows of a table, as text; empty where the table
/// does not say in which well a donor sits.
fn wells_of(frame: &Frame, names: &VariantColumns<'_>) -> Result<Vec<String>> {
    if !frame.has_column(names.well) {
        return Ok(vec![String::new(); frame.nrows()]);
    }
    Ok(frame
        .column(names.well)?
        .iter()
        .map(|cell| {
            if cell.is_missing() {
                String::new()
            } else {
                cell.julia_string()
            }
        })
        .collect())
}

/// The alleles of a table by well and donor, as [`told`] takes them.
pub fn seen_in(frame: &Frame, names: &VariantColumns<'_>, count: &str) -> Result<Vec<Seen>> {
    let text = |name: &str| -> Result<Vec<String>> {
        Ok(frame
            .strs(name)?
            .iter()
            .map(|cell| cell.clone().unwrap_or_default())
            .collect())
    };
    let wells = wells_of(frame, names)?;
    let (cases, genes, alleles) = (text(names.case)?, text(names.gene)?, text(names.name)?);
    let counts = frame.ints(count)?;
    Ok((0..frame.nrows())
        .map(|row| Seen {
            well: wells[row].clone(),
            case: cases[row].clone(),
            gene: genes[row].clone(),
            allele: alleles[row].clone(),
            count: counts[row].unwrap_or(0),
        })
        .collect())
}

/// Add the columns ([`COLUMNS`]) to a table of alleles per well and
/// donor. `found` is every allele found in every well before the
/// thresholds, with its reads; the table holds those of them that are
/// reported. A row is told what is made of its well. Returns what is
/// made of every well, by the name of its donor ([`named`]).
pub fn add_spill_columns(
    frame: &mut Frame,
    found: &[Seen],
    names: &VariantColumns<'_>,
) -> Result<BTreeMap<String, Donor>> {
    let told = told(found);
    let plate = Plate::of(found);
    let name_of: HashMap<(&str, &str), &str> = plate
        .wells
        .iter()
        .zip(&plate.donors)
        .map(|(key, name)| (*key, name.as_str()))
        .collect();
    let reads: HashMap<(&str, &str), i64> = (0..plate.wells.len())
        .flat_map(|well| {
            let name = plate.donors[well].as_str();
            plate.alleles[well]
                .iter()
                .map(move |(allele, (_, count))| ((name, *allele), *count))
        })
        .collect();
    let text = |name: &str| -> Result<Vec<String>> {
        Ok(frame
            .strs(name)?
            .iter()
            .map(|cell| cell.clone().unwrap_or_default())
            .collect())
    };
    let wells = wells_of(frame, names)?;
    let (cases, alleles) = (text(names.case)?, text(names.name)?);
    let nobody = Donor::default();
    let donor = |row: usize| {
        name_of
            .get(&(wells[row].as_str(), cases[row].as_str()))
            .and_then(|name| told.get(*name))
            .unwrap_or(&nobody)
    };
    let rows = 0..frame.nrows();
    let listed = |row: usize, of: &dyn Fn(&From) -> String| -> String {
        donor(row).from.iter().map(of).collect::<Vec<_>>().join(";")
    };
    let columns = [
        Column::from_bools(
            rows.clone()
                .map(|row| donor(row).few.contains(&alleles[row])),
        ),
        Column::from_ints(rows.clone().map(|row| donor(row).few.len() as i64)),
        Column::from_floats(rows.clone().map(|row| round_digits(donor(row).limit, 2))),
        Column::from_bools(rows.clone().map(|row| donor(row).possible_spill())),
        Column::from_strings(rows.clone().map(|row| listed(row, &|from| from.0.clone()))),
        Column::from_strings(
            rows.clone()
                .map(|row| listed(row, &|from| from.1.len().to_string())),
        ),
        Column::from_strings(
            rows.clone()
                .map(|row| donor(row).from_of(&alleles[row]).unwrap_or("").to_string()),
        ),
        Column::Int(
            rows.map(|row| {
                donor(row)
                    .from_of(&alleles[row])
                    .and_then(|from| reads.get(&(from, alleles[row].as_str())).copied())
            })
            .collect(),
        ),
    ];
    for (name, column) in COLUMNS.iter().zip(columns) {
        frame.push_column(*name, column)?;
    }
    Ok(told)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn one(donor: usize, gene: usize, allele: usize, count: i64) -> Seen {
        Seen {
            well: String::new(),
            case: format!("D{donor:02}"),
            gene: format!("G{gene:02}"),
            allele: format!("G{gene:02}*{allele:02}"),
            count,
        }
    }

    /// A plate of `donors` donors with twelve genes. Every donor has
    /// allele 01 of every gene; every fifth donor has allele 02 of one
    /// gene as well, a gene of its own, and every seventh a few reads of
    /// allele 05 of one gene.
    fn plate(donors: usize) -> Vec<Seen> {
        let mut seen = Vec::new();
        for donor in 0..donors {
            for gene in 0..12 {
                seen.push(one(donor, gene, 1, 100));
                if donor % 5 == 0 && gene == (donor / 5) % 12 {
                    seen.push(one(donor, gene, 2, 90));
                }
                if donor % 7 == 0 && gene == (donor / 7) % 12 {
                    seen.push(one(donor, gene, 5, 6));
                }
            }
        }
        seen
    }

    #[test]
    fn a_plate_where_donors_differ_as_donors_do_has_no_mark() {
        let told = told(&plate(40));
        // A second allele with about as many reads as the first is the
        // donor's own; one with a few reads is an allele with few reads.
        assert!(told["D05"].few.is_empty());
        assert_eq!(told["D07"].few, ["G01*05"]);
        // One such allele in a donor is no reason for a mark.
        assert!(told.values().all(|donor| !donor.possible_spill()));
        assert_eq!(told.len(), 40);
    }

    #[test]
    fn a_donor_with_many_alleles_of_another_well_in_few_reads_is_marked() {
        let mut seen = plate(40);
        // D08 carries allele 03 of six genes, as nobody else does.
        // A tenth of its reads ended up in D20.
        for gene in 0..6 {
            seen.push(one(8, gene, 3, 100));
            seen.push(one(20, gene, 3, 10));
        }
        // Two reads of an allele are too few to count.
        seen.push(one(20, 9, 4, 2));
        let told = told(&seen);
        let marked = &told["D20"];
        assert_eq!(marked.few.len(), 6);
        assert!(marked.possible_spill());
        assert_eq!(marked.from.len(), 1);
        assert_eq!(marked.from[0].0, "D08");
        assert_eq!(marked.from[0].1.len(), 6);
        assert_eq!(marked.from_of("G03*03"), Some("D08"));
        assert_eq!(marked.from_of("G04*02"), None);
        // In the well they come from the alleles have as many reads as
        // the others: none has few, and it has no mark.
        assert!(told["D08"].few.is_empty() && !told["D08"].possible_spill());
        assert_eq!(
            told.values().filter(|donor| donor.possible_spill()).count(),
            1
        );
    }

    #[test]
    fn many_alleles_with_few_reads_that_no_well_carries_are_no_spill() {
        let mut seen = plate(40);
        // Six alleles with few reads that nobody carries: read poorly,
        // or errors, not reads of another well.
        for gene in 0..6 {
            seen.push(one(20, gene, 6, 12));
        }
        let told = told(&seen);
        assert_eq!(told["D20"].few.len(), 6);
        assert!(told.values().all(|donor| !donor.possible_spill()));
        // Nor when another donor has them with few reads too,
        for gene in 0..6 {
            seen.push(one(9, gene, 6, 40));
        }
        assert!(super::told(&seen)
            .values()
            .all(|donor| !donor.possible_spill()));
        // or carries them with about as many reads as there are here.
        let mut seen = plate(40);
        for gene in 0..6 {
            seen.push(one(20, gene, 6, 45));
            seen.push(one(9, gene, 6, 100));
        }
        assert!(super::told(&seen)
            .values()
            .all(|donor| !donor.possible_spill()));
    }

    #[test]
    fn two_wells_can_each_account_for_a_part() {
        let mut seen = plate(40);
        for gene in 0..6 {
            seen.push(one(8, gene, 3, 100));
            seen.push(one(21, gene, 3, 12));
        }
        for gene in 6..11 {
            seen.push(one(9, gene, 4, 100));
            seen.push(one(21, gene, 4, 11));
        }
        let told = told(&seen);
        let marked = &told["D21"];
        // The well that accounts for more comes first.
        assert_eq!(
            marked
                .from
                .iter()
                .map(|(from, alleles)| (from.as_str(), alleles.len()))
                .collect::<Vec<_>>(),
            [("D08", 6), ("D09", 5)]
        );
        assert_eq!(marked.from_of("G07*04"), Some("D09"));
        // Four alleles of a further well are too few to name it.
        let mut seen = plate(40);
        for gene in 0..6 {
            seen.push(one(8, gene, 3, 100));
            seen.push(one(21, gene, 3, 12));
        }
        for gene in 6..10 {
            seen.push(one(9, gene, 4, 100));
            seen.push(one(21, gene, 4, 11));
        }
        let told = super::told(&seen);
        // Ten of the two wells, and the one the plate gives this donor.
        assert_eq!(told["D21"].few.len(), 11);
        assert_eq!(told["D21"].from.len(), 1);
        assert_eq!(told["D21"].from_of("G07*04"), None);
    }

    #[test]
    fn an_allele_given_twice_is_one_allele() {
        let mut seen = plate(40);
        for gene in 0..6 {
            seen.push(one(8, gene, 3, 100));
            seen.push(one(20, gene, 3, 10));
            // Once more, for other bases beside it, with fewer reads.
            seen.push(one(20, gene, 3, 4));
        }
        let told = told(&seen);
        assert_eq!(told["D20"].few.len(), 6);
        assert_eq!(told["D20"].from[0].1.len(), 6);
    }

    #[test]
    fn the_order_of_the_rows_decides_nothing() {
        let mut seen = plate(40);
        // D08 and D09 carry the same six alleles in the same reads: each
        // accounts for the alleles in D20 as well as the other.
        for gene in 0..6 {
            seen.push(one(9, gene, 3, 100));
            seen.push(one(8, gene, 3, 100));
            seen.push(one(20, gene, 3, 10));
        }
        let forward = told(&seen);
        let table = evidence(&seen, &forward, &HashSet::new()).unwrap();
        // Between the two the name decides, not which was read first.
        assert_eq!(forward["D20"].from[0].0, "D08");
        seen.reverse();
        let backward = told(&seen);
        assert_eq!(forward, backward);
        let again = evidence(&seen, &backward, &HashSet::new()).unwrap();
        for name in EVIDENCE_COLUMNS {
            assert_eq!(table.column(name).unwrap(), again.column(name).unwrap());
        }
    }

    #[test]
    fn the_columns_are_added_to_the_alleles_that_are_reported() {
        let mut found = plate(40);
        for gene in 0..6 {
            found.push(one(8, gene, 3, 100));
            found.push(one(20, gene, 3, if gene < 2 { 20 } else { 8 }));
        }
        // Reported: of D08 and D20 the alleles with twenty reads or more.
        let reported: Vec<&Seen> = found
            .iter()
            .filter(|row| (row.case == "D08" || row.case == "D20") && row.count >= 20)
            .collect();
        let mut frame = Frame::from_columns([
            (
                "case",
                Column::from_strings(reported.iter().map(|row| row.case.as_str())),
            ),
            (
                "gene",
                Column::from_strings(reported.iter().map(|row| row.gene.as_str())),
            ),
            (
                "db_name",
                Column::from_strings(reported.iter().map(|row| row.allele.as_str())),
            ),
            (
                "count",
                Column::from_ints(reported.iter().map(|row| row.count)),
            ),
        ])
        .unwrap();
        let names = VariantColumns {
            well: "well",
            case: "case",
            gene: "gene",
            name: "db_name",
            sequence: "sequence",
        };
        assert_eq!(
            seen_in(&frame, &names, "count").unwrap().len(),
            reported.len()
        );
        let told = add_spill_columns(&mut frame, &found, &names).unwrap();
        assert!(told["D20"].possible_spill());
        assert_eq!(&frame.names()[4..], COLUMNS);
        let cell = |name: &str, case: &str, allele: &str| -> String {
            let row = (0..frame.nrows())
                .find(|&row| {
                    frame.strs("case").unwrap()[row].as_deref() == Some(case)
                        && frame.strs("db_name").unwrap()[row].as_deref() == Some(allele)
                })
                .unwrap();
            let value = frame.column(name).unwrap().iter().nth(row).unwrap();
            if value.is_missing() {
                String::new()
            } else {
                value.julia_string()
            }
        };
        // A reported allele of the other well: few reads, and where from.
        assert_eq!(cell("allele_few_reads", "D20", "G00*03"), "true");
        assert_eq!(cell("spill_from", "D20", "G00*03"), "D08");
        assert_eq!(cell("spill_from_count", "D20", "G00*03"), "100");
        // The donor's own allele: neither.
        assert_eq!(cell("allele_few_reads", "D20", "G00*01"), "false");
        assert_eq!(cell("spill_from", "D20", "G00*01"), "");
        assert_eq!(cell("spill_from_count", "D20", "G00*01"), "");
        // What is said of the donor counts the alleles that are not
        // reported too: six with few reads, all six in D08.
        for allele in ["G00*01", "G00*03"] {
            assert_eq!(cell("donor_alleles_few_reads", "D20", allele), "6");
            assert_eq!(cell("donor_possible_spill", "D20", allele), "true");
            assert_eq!(cell("donor_spill_from", "D20", allele), "D08");
            assert_eq!(cell("donor_spill_alleles", "D20", allele), "6");
        }
        assert_eq!(cell("donor_possible_spill", "D08", "G00*03"), "false");
        assert_eq!(cell("donor_spill_from", "D08", "G00*03"), "");
        assert_eq!(cell("donor_alleles_few_reads", "D08", "G00*03"), "0");
    }

    /// The table of what a mark rests on has a row for every allele with
    /// few reads and every donor that carries it as a main allele.
    #[test]
    fn what_a_mark_rests_on_is_a_row_for_every_donor_that_carries_the_allele() {
        // Thirty donors with allele 01 of twelve genes. Donor 3 carries
        // allele 03 of genes 0 to 5; donor 4 carries it of genes 0 and 1,
        // with half the reads, and allele 06 of gene 7. Donor 9 has few
        // reads of every allele 03, and of allele 04 of gene 6, which
        // nobody carries.
        let mut seen: Vec<Seen> = (0..30)
            .flat_map(|donor| (0..12).map(move |gene| one(donor, gene, 1, 100)))
            .collect();
        for gene in 0..6 {
            seen.push(one(3, gene, 3, 100));
            seen.push(one(9, gene, 3, 8));
        }
        for gene in 0..2 {
            seen.push(one(4, gene, 3, 50));
        }
        seen.push(one(4, 7, 6, 100));
        seen.push(one(9, 6, 4, 8));
        let told = told(&seen);
        assert_eq!(
            told["D09"].from,
            [("D03".to_string(), told["D09"].few[..6].to_vec())]
        );
        let reported: HashSet<(String, String)> =
            [("D09".to_string(), "G00*03".to_string())].into();
        let table = evidence(&seen, &told, &reported).unwrap();
        assert_eq!(table.names(), EVIDENCE_COLUMNS);
        let text = |name: &str| -> Vec<String> {
            table
                .column(name)
                .unwrap()
                .iter()
                .map(|cell| {
                    if cell.is_missing() {
                        String::new()
                    } else {
                        cell.julia_string()
                    }
                })
                .collect()
        };
        // Only donor 9 has alleles with few reads: two rows for each of
        // the two alleles that two donors carry, one for the others.
        assert!(text("case").iter().all(|case| case == "D09"));
        assert_eq!(
            text("allele_name"),
            [
                "G00*03", "G00*03", "G01*03", "G01*03", "G02*03", "G03*03", "G04*03", "G05*03",
                "G06*04"
            ]
        );
        // The donor with the larger share beside the share here first.
        assert_eq!(
            text("other_case"),
            ["D03", "D04", "D03", "D04", "D03", "D03", "D03", "D03", ""]
        );
        assert_eq!(text("count"), ["8"; 9]);
        assert_eq!(text("ratio"), ["0.08"; 9]);
        assert_eq!(
            text("other_count"),
            ["100", "50", "100", "50", "100", "100", "100", "100", ""]
        );
        // Donor 9 has 1256 reads, donor 3 has 1800, donor 4 has 1400.
        assert_eq!(text("reads_share")[0], "0.006369");
        assert_eq!(text("other_reads_share")[..2], ["0.055556", "0.035714"]);
        assert_eq!(text("share_times")[..2], ["8.72", "5.61"]);
        assert_eq!(text("share_times")[8], "");
        assert_eq!(
            text("accounts"),
            ["true", "true", "true", "true", "true", "true", "true", "true", ""]
        );
        // Donor 4 accounts for two alleles too, and is not the well named.
        assert_eq!(
            text("is_spill_from"),
            ["true", "false", "true", "false", "true", "true", "true", "true", ""]
        );
        assert_eq!(
            text("reported"),
            ["true", "true", "false", "false", "false", "false", "false", "false", "false"]
        );
        // The reads of donor 3 would bring six alleles, and all six are
        // here; those of donor 4 three, and its allele of gene 7 is not.
        let brought: Vec<String> = text("other_foreign_alleles")
            .iter()
            .zip(text("other_foreign_alleles_found"))
            .map(|(all, found)| format!("{found}/{all}"))
            .collect();
        assert_eq!(
            brought,
            ["6/6", "2/3", "6/6", "2/3", "6/6", "6/6", "6/6", "6/6", "/"]
        );
    }

    /// Two wells account for the same alleles. The one that has further
    /// alleles of its own, of which the donor shows nothing, is the less
    /// likely origin.
    #[test]
    fn of_two_wells_the_one_with_fewer_of_its_alleles_missing_is_named() {
        let mut seen: Vec<Seen> = (0..30)
            .flat_map(|donor| (0..12).map(move |gene| one(donor, gene, 1, 100)))
            .collect();
        for gene in 0..6 {
            seen.push(one(2, gene, 3, 100));
            seen.push(one(5, gene, 3, 100));
            seen.push(one(9, gene, 3, 8));
        }
        // Donor 2, which comes first, has four more alleles; donor 9 has none of them.
        for gene in 6..10 {
            seen.push(one(2, gene, 7, 100));
        }
        let told = told(&seen);
        assert_eq!(told["D09"].from.len(), 1);
        assert_eq!(told["D09"].from[0].0, "D05");
    }

    /// As [`one`], in a well that is named.
    fn in_well(well: &str, donor: usize, gene: usize, allele: usize, count: i64) -> Seen {
        Seen {
            well: well.to_string(),
            ..one(donor, gene, allele, count)
        }
    }

    /// A plate of forty donors, a well each, as [`plate`], with the wells
    /// named by their numbers. Donor 20 sits in a second well, "b", with
    /// the same alleles.
    fn plate_with_a_second_well() -> Vec<Seen> {
        let mut seen: Vec<Seen> = plate(40)
            .into_iter()
            .map(|row| Seen {
                well: row.case[1..].to_string(),
                ..row
            })
            .collect();
        let second: Vec<Seen> = seen
            .iter()
            .filter(|row| row.case == "D20")
            .map(|row| Seen {
                well: "b".to_string(),
                ..row.clone()
            })
            .collect();
        seen.extend(second);
        seen
    }

    #[test]
    fn of_two_wells_of_a_donor_only_the_one_with_reads_of_another_well_is_marked() {
        let mut seen = plate_with_a_second_well();
        // D08 carries allele 03 of six genes. A tenth of its reads ended
        // up in the first well of D20, none in the second.
        for gene in 0..6 {
            seen.push(in_well("08", 8, gene, 3, 100));
            seen.push(in_well("20", 20, gene, 3, 10));
        }
        let told = told(&seen);
        // A donor in two wells is named with the well, the others as before.
        assert_eq!(told.len(), 41);
        let (first, second) = (&told["D20 (well 20)"], &told["D20 (well b)"]);
        assert!(first.possible_spill());
        assert_eq!(first.few.len(), 6);
        assert_eq!(first.from[0].0, "D08");
        assert!(!second.possible_spill());
        assert!(second.few.is_empty());
        assert_eq!(
            told.values().filter(|well| well.possible_spill()).count(),
            1
        );
        // Taken for one well, as a table without wells gives them, the
        // donor is marked as a whole.
        let merged: Vec<Seen> = seen
            .iter()
            .map(|row| Seen {
                well: String::new(),
                ..row.clone()
            })
            .collect();
        assert!(super::told(&merged)["D20"].possible_spill());
    }

    #[test]
    fn what_a_donor_carries_in_its_other_well_is_its_own() {
        let mut seen = plate_with_a_second_well();
        // D20 carries allele 03 of six genes. In its second well they
        // are read poorly: few reads, but the donor's own.
        for gene in 0..6 {
            seen.push(in_well("20", 20, gene, 3, 100));
            seen.push(in_well("b", 20, gene, 3, 10));
        }
        let told = told(&seen);
        assert!(told["D20 (well b)"].few.is_empty());
        assert!(told.values().all(|well| !well.possible_spill()));
        // In the well of another donor the same reads are a reason to
        // mark it, and the well they came from is named as it is known:
        // by the donor and, as the donor sits in two wells, the well.
        for gene in 0..6 {
            seen.push(in_well("09", 9, gene, 3, 10));
        }
        let told = super::told(&seen);
        assert!(told["D09"].possible_spill());
        assert_eq!(told["D09"].from[0].0, "D20 (well 20)");
        assert!(!told["D20 (well b)"].possible_spill());
    }

    #[test]
    fn the_rows_of_a_well_are_told_what_is_made_of_that_well() {
        let mut found = plate_with_a_second_well();
        for gene in 0..6 {
            found.push(in_well("08", 8, gene, 3, 100));
            found.push(in_well("20", 20, gene, 3, 20));
        }
        // Reported: everything D20 has with twenty reads or more.
        let reported: Vec<&Seen> = found
            .iter()
            .filter(|row| row.case == "D20" && row.count >= 20)
            .collect();
        let column =
            |of: &dyn Fn(&Seen) -> String| Column::from_strings(reported.iter().map(|row| of(row)));
        let mut frame = Frame::from_columns([
            ("well", column(&|row| row.well.clone())),
            ("case", column(&|row| row.case.clone())),
            ("gene", column(&|row| row.gene.clone())),
            ("db_name", column(&|row| row.allele.clone())),
            (
                "count",
                Column::from_ints(reported.iter().map(|row| row.count)),
            ),
        ])
        .unwrap();
        let names = VariantColumns {
            well: "well",
            case: "case",
            gene: "gene",
            name: "db_name",
            sequence: "sequence",
        };
        // The table gives its rows as they were found: with their wells.
        assert_eq!(seen_in(&frame, &names, "count").unwrap()[0], *reported[0]);
        add_spill_columns(&mut frame, &found, &names).unwrap();
        // Thirteen alleles of its own in either well, six more in the first.
        assert_eq!(frame.nrows(), 13 + 6 + 13);
        let first: Vec<bool> = frame
            .strs("well")
            .unwrap()
            .iter()
            .map(|well| well.as_deref() == Some("20"))
            .collect();
        assert_eq!(
            *frame.column("donor_possible_spill").unwrap(),
            Column::from_bools(first.iter().copied())
        );
        assert_eq!(
            *frame.column("donor_spill_from").unwrap(),
            Column::from_strings(first.iter().map(|first| if *first { "D08" } else { "" }))
        );
        assert_eq!(
            frame.ints("donor_alleles_few_reads").unwrap(),
            first
                .iter()
                .map(|first| Some(if *first { 6 } else { 0 }))
                .collect::<Vec<_>>()
        );
        // What the mark rests on names the wells: six rows for the six
        // alleles of the first well of D20, each with the well of D08.
        let told = super::told(&found);
        let table = evidence(&found, &told, &HashSet::new()).unwrap();
        assert_eq!(table.names(), EVIDENCE_COLUMNS);
        let text = |name: &str| -> Vec<String> {
            table
                .strs(name)
                .unwrap()
                .iter()
                .map(|cell| cell.clone().unwrap_or_default())
                .collect()
        };
        let of_donor: Vec<usize> = (0..table.nrows())
            .filter(|row| text("case")[*row] == "D20")
            .collect();
        assert_eq!(of_donor.len(), 6);
        for row in of_donor {
            assert_eq!(text("well")[row], "20");
            assert_eq!(text("other_well")[row], "08");
            assert_eq!(text("other_case")[row], "D08");
        }
    }

    #[test]
    fn what_lies_outside_the_range_of_the_plate() {
        assert_eq!(at_share(&[1, 1, 1, 1, 2], 0.75), 1);
        assert_eq!(at_share(&[2], 0.75), 2);
        assert_eq!(at_share(&[], 0.75), 0);
        // Quartiles 0 and 2: outside from above 5.
        assert_eq!(range_of(&[0, 0, 0, 1, 1, 2, 2, 2]), 5.0);
        assert_eq!(range_of(&[0, 0, 0, 0]), 0.0);
        assert!(told(&[]).is_empty());
    }
}
