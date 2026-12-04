//! Framework and complementarity-determining regions of V alleles, found
//! in the allele itself.
//!
//! Every variable domain has three residues that hold it together: a
//! cysteine in each of its two sheets, joined by a disulphide bond, and a
//! tryptophan packed against that bond. The regions lie at fixed distances
//! from them, so they can be found by reading the allele in codons from
//! its first base and counting from these residues. Nothing is aligned to
//! a numbered template and no gap is put into a sequence.
//!
//! The boundaries are the structural ones of North, Lehmann and Dunbrack
//! (J Mol Biol 406:228, 2011):
//!
//! ```text
//! FR1    up to and including the first cysteine
//! CDR1   between the first cysteine and the tryptophan
//! FR2    the tryptophan and the 13 residues after it
//! CDR2   from there to FR3
//! FR3    a number of residues that is the same for a kind of chain,
//!        ending with the second cysteine
//! CDR3   after the second cysteine
//! ```
//!
//! What differs between kinds of chain is where the residues are looked
//! for and how long FR3 is ([`Rules`]). A kind of chain is listed once its
//! numbers were held against alleles of that kind.

use std::cmp::Ordering;
use std::ops::RangeInclusive;

use super::gene_of;

/// The regions, in their order along the allele.
pub const NAMES: [&str; 6] = ["FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3"];

/// Where the three residues stand and how long FR3 is, for one kind of
/// chain. Places are residues counted from 1.
#[derive(Debug, Clone)]
pub struct Rules {
    /// The first cysteine stands at one of these places.
    first_cys: RangeInclusive<usize>,
    /// The tryptophan follows the first cysteine at this distance, and one
    /// of these residues follows it.
    trp_after_cys: RangeInclusive<usize>,
    after_trp: &'static [u8],
    /// The second cysteine follows the tryptophan at this distance.
    cys_after_trp: RangeInclusive<usize>,
    /// Residues of FR2, the tryptophan included.
    fr2: usize,
    /// Residues of FR3, the second cysteine included.
    fr3: usize,
    /// Seven residues into FR3 stands a residue followed by one of the
    /// first set and one of the second (Arg-Val-Thr, Arg-Phe-Thr, ...). An
    /// allele that lost or gained residues in FR3 is told by them, so that
    /// the end of its CDR2 stays where it is.
    landmark_into: usize,
    landmark_then: [&'static [u8]; 2],
    /// The fewest and the most residues of CDR1 and of CDR2.
    cdr1: RangeInclusive<usize>,
    cdr2: RangeInclusive<usize>,
}

/// Heavy chain. Checked on the 561 IGHV alleles of KIARVA 1.0.0: found in
/// 544, with CDR1 of 13 to 15 and CDR2 of 9 to 12 residues; the others
/// have one of the residues changed or a shifted reading frame.
const IGH: Rules = Rules {
    first_cys: 20..=24,
    trp_after_cys: 13..=18,
    after_trp: b"VIAF",
    cys_after_trp: 55..=68,
    fr2: 14,
    fr3: 37,
    landmark_into: 7,
    landmark_then: [b"VFLI", b"TV"],
    cdr1: 11..=17,
    cdr2: 7..=14,
};

/// The kind of chain of a V allele by its name (`IGHV1-69*01` gives
/// `IGH`), when regions are known for it.
pub fn chain_of(name: &str) -> Option<&'static str> {
    let upper = name.to_ascii_uppercase();
    upper.starts_with("IGHV").then_some("IGH")
}

fn rules_of(chain: &str) -> Option<&'static Rules> {
    (chain == "IGH").then_some(&IGH)
}

/// The amino acid of a codon as one letter, `*` for a stop; `None` for
/// anything but three of A, C, G, T.
pub fn amino_acid(codon: &[u8]) -> Option<u8> {
    const BASES: &[u8; 4] = b"TCAG";
    // The standard code, with the bases of a codon in the order T, C, A, G.
    const CODE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    if codon.len() != 3 {
        return None;
    }
    let mut at = 0;
    for base in codon {
        let number = BASES
            .iter()
            .position(|known| *known == base.to_ascii_uppercase())?;
        at = at * 4 + number;
    }
    Some(CODE[at])
}

/// A sequence read in codons from its first base, one letter per residue
/// (`X` for a codon that is none).
pub fn translate(sequence: &[u8]) -> Vec<u8> {
    sequence
        .chunks_exact(3)
        .map(|codon| amino_acid(codon).unwrap_or(b'X'))
        .collect()
}

/// The three residues the regions are counted from, as places from 1.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Anchors {
    pub cys1: usize,
    pub trp: usize,
    pub cys2: usize,
}

/// The three residues of a protein, or `None` when one is not where the
/// kind of chain has it.
pub fn anchors_of(protein: &[u8], rules: &Rules) -> Option<Anchors> {
    let at = |place: usize| -> u8 {
        if place >= 1 {
            protein.get(place - 1).copied().unwrap_or(0)
        } else {
            0
        }
    };
    let places = |range: &RangeInclusive<usize>, offset: usize| -> Vec<usize> {
        (range.start() + offset..=(range.end() + offset).min(protein.len())).collect()
    };
    let cys1 = places(&rules.first_cys, 0)
        .into_iter()
        .find(|&place| at(place) == b'C')?;
    // A tryptophan may also stand in CDR1; the one that starts FR2 is the last.
    let trp = places(&rules.trp_after_cys, cys1)
        .into_iter()
        .rfind(|&place| at(place) == b'W' && rules.after_trp.contains(&at(place + 1)))?;
    let cysteines: Vec<usize> = places(&rules.cys_after_trp, trp)
        .into_iter()
        .filter(|&place| at(place) == b'C')
        .collect();
    // The second cysteine follows a tyrosine, rarely a phenylalanine or histidine.
    let cys2 = cysteines
        .iter()
        .copied()
        .rfind(|&place| b"YFH".contains(&at(place - 1)))
        .or(cysteines.last().copied())?;
    Some(Anchors { cys1, trp, cys2 })
}

/// One region of an allele: its name, and its first and last base,
/// counted from 1.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Region {
    pub name: &'static str,
    pub first: usize,
    pub last: usize,
}

/// The regions of a V allele. `None` when the three residues are not
/// found in it, more than one stop stands between them, or a region would
/// be longer or shorter than any of its kind.
pub fn regions_of(sequence: &[u8], chain: &str) -> Option<Vec<Region>> {
    let rules = rules_of(chain)?;
    if sequence.is_empty() {
        return None;
    }
    let protein = translate(sequence);
    let Anchors { cys1, trp, cys2 } = anchors_of(&protein, rules)?;
    // One stop may be a single changed base. With more, the reading frame
    // is lost, and what stands at the places is there by chance.
    if protein[cys1..cys2].iter().filter(|&&r| r == b'*').count() > 1 {
        return None;
    }
    // The residues early in FR3 say where it starts in an allele whose FR3
    // is longer or shorter than usual.
    let marked = |start: i64| -> bool {
        rules.landmark_then.iter().enumerate().all(|(i, set)| {
            let place = start - 1 + rules.landmark_into as i64 + 1 + i as i64;
            usize::try_from(place)
                .ok()
                .and_then(|place| protein.get(place))
                .is_some_and(|residue| set.contains(residue))
        })
    };
    let mut fr3 = cys2 as i64 - rules.fr3 as i64 + 1;
    if !marked(fr3) {
        if let Some(by) = [1, -1, 2, -2, 3, -3]
            .into_iter()
            .find(|by| marked(fr3 + by))
        {
            fr3 += by;
        }
    }
    let fr2_end = trp + rules.fr2 - 1;
    let cdr1 = trp - cys1 - 1;
    let cdr2 = fr3 - fr2_end as i64 - 1;
    if !rules.cdr1.contains(&cdr1) || cdr2 < 0 || !rules.cdr2.contains(&(cdr2 as usize)) {
        return None;
    }
    let fr3 = fr3 as usize;
    // In residues: the first and the last of each region; CDR3 runs to the
    // end of the allele.
    let residues = [
        (1, cys1),
        (cys1 + 1, trp - 1),
        (trp, fr2_end),
        (fr2_end + 1, fr3 - 1),
        (fr3, cys2),
        (cys2 + 1, usize::MAX / 3),
    ];
    Some(
        NAMES
            .iter()
            .zip(residues)
            .map(|(name, (from, to))| Region {
                name,
                first: 3 * (from - 1) + 1,
                last: (3 * to).min(sequence.len()),
            })
            .filter(|region| region.first <= region.last)
            .collect(),
    )
}

/// Names in the order a person reads them: runs of digits by their number
/// (`IGHV1-2` before `IGHV1-18`).
fn by_name(a: &str, b: &str) -> Ordering {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if a[i].is_ascii_digit() && b[j].is_ascii_digit() {
            let run = |text: &[u8], from: usize| {
                let end = from
                    + text[from..]
                        .iter()
                        .take_while(|c| c.is_ascii_digit())
                        .count();
                (
                    text[from..end].iter().fold(0u64, |n, c| {
                        n.saturating_mul(10).saturating_add(u64::from(c - b'0'))
                    }),
                    end,
                )
            };
            let ((x, next_i), (y, next_j)) = (run(a, i), run(b, j));
            if x != y {
                return x.cmp(&y);
            }
            (i, j) = (next_i, next_j);
        } else {
            let (x, y) = (a[i].to_ascii_lowercase(), b[j].to_ascii_lowercase());
            if x != y {
                return x.cmp(&y);
            }
            (i, j) = (i + 1, j + 1);
        }
    }
    (a.len() - i).cmp(&(b.len() - j))
}

/// The regions to mark an allele with, and the allele they were found in.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Marked<'a> {
    pub regions: Vec<Region>,
    pub found_in: &'a str,
}

/// The regions of every allele of `alleles` (name and sequence), in their
/// order: those found in the allele itself or, when it lacks one of the
/// three residues, in another allele of its gene with as many bases (the
/// first by name). Alleles of a gene of one length differ in single bases,
/// so their regions lie at the same places. `None` for an allele when
/// neither gives regions, or none are known for its kind of chain.
pub fn regions_for<'a>(alleles: &[(&'a str, &'a [u8])]) -> Vec<Option<Marked<'a>>> {
    let own: Vec<Option<Vec<Region>>> = alleles
        .iter()
        .map(|(name, sequence)| chain_of(name).and_then(|chain| regions_of(sequence, chain)))
        .collect();
    alleles
        .iter()
        .enumerate()
        .map(|(number, (name, sequence))| {
            chain_of(name)?;
            if let Some(regions) = &own[number] {
                return Some(Marked {
                    regions: regions.clone(),
                    found_in: name,
                });
            }
            let mut others: Vec<usize> = (0..alleles.len())
                .filter(|&other| {
                    alleles[other].0 != *name
                        && gene_of(alleles[other].0) == gene_of(name)
                        && alleles[other].1.len() == sequence.len()
                        && own[other].is_some()
                })
                .collect();
            others.sort_by(|&a, &b| by_name(alleles[a].0, alleles[b].0));
            let other = *others.first()?;
            Some(Marked {
                regions: own[other].clone()?,
                found_in: alleles[other].0,
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// IGHV1-2*02 of KIARVA 1.0.0.
    const IGHV1_2: &str = "CAGGTGCAGCTGGTGCAGTCTGGGGCTGAGGTGAAGAAGCCTGGGGCCTCAGTGAAGGTCTCCTGCAAGGCTTCTGGATACACCTTCACCGGCTACTATATGCACTGGGTGCGACAGGCCCCTGGACAAGGGCTTGAGTGGATGGGATGGATCAACCCTAACAGTGGTGGCACAAACTATGCACAGAAGTTTCAGGGCAGGGTCACCATGACCAGGGACACGTCCATCAGCACAGCCTACATGGAGCTGAGCAGGCTGAGATCTGACGACACGGCCGTGTATTACTGTGCGAGAGA";

    #[test]
    fn codons_are_read_with_the_standard_code() {
        assert_eq!(amino_acid(b"ATG"), Some(b'M'));
        assert_eq!(amino_acid(b"tgg"), Some(b'W'));
        assert_eq!(amino_acid(b"TAA"), Some(b'*'));
        assert_eq!(amino_acid(b"TGT"), Some(b'C'));
        assert_eq!(amino_acid(b"ANG"), None);
        assert_eq!(amino_acid(b"AT"), None);
        assert_eq!(translate(b"CAGGTGCAGNNNTG"), b"QVQX");
    }

    #[test]
    fn regions_are_counted_from_the_two_cysteines_and_the_tryptophan() {
        let protein = translate(IGHV1_2.as_bytes());
        let anchors = anchors_of(&protein, &IGH).unwrap();
        assert_eq!(
            anchors,
            Anchors {
                cys1: 22,
                trp: 36,
                cys2: 96
            }
        );
        let regions = regions_of(IGHV1_2.as_bytes(), "IGH").unwrap();
        let said: Vec<(&str, usize, usize)> =
            regions.iter().map(|r| (r.name, r.first, r.last)).collect();
        assert_eq!(
            said,
            [
                ("FR1", 1, 66),
                ("CDR1", 67, 105),
                ("FR2", 106, 147),
                ("CDR2", 148, 177),
                ("FR3", 178, 288),
                ("CDR3", 289, IGHV1_2.len()),
            ]
        );
        // The regions follow each other without a gap.
        for pair in regions.windows(2) {
            assert_eq!(pair[0].last + 1, pair[1].first);
        }
        // No cysteine where the first one stands: no regions.
        let mut changed = IGHV1_2.as_bytes().to_vec();
        changed[3 * 21 + 1] = b'C'; // TGC to TCC, a serine
        assert_eq!(regions_of(&changed, "IGH"), None);
        // Another kind of chain: none are known.
        assert_eq!(regions_of(IGHV1_2.as_bytes(), "IGK"), None);
        assert_eq!(chain_of("IGHV1-2*02"), Some("IGH"));
        assert_eq!(chain_of("IGKV1-5*01"), None);
        assert_eq!(chain_of("IGHD1-1*01"), None);
    }

    #[test]
    fn an_allele_without_its_residues_takes_the_regions_of_one_of_its_gene() {
        let mut changed = IGHV1_2.as_bytes().to_vec();
        changed[3 * 21 + 1] = b'C';
        let shorter = &IGHV1_2.as_bytes()[..IGHV1_2.len() - 3];
        let alleles: Vec<(&str, &[u8])> = vec![
            ("IGHV1-2*10", IGHV1_2.as_bytes()),
            ("IGHV1-2*02", IGHV1_2.as_bytes()),
            ("IGHV1-2*05", &changed),
            ("IGHV1-3*01", &changed),
            ("IGHV1-2*06", shorter),
            ("IGKV1-5*01", IGHV1_2.as_bytes()),
        ];
        let marked = regions_for(&alleles);
        assert_eq!(marked[0].as_ref().unwrap().found_in, "IGHV1-2*10");
        // The first by name of the gene with as many bases: *02 before *10.
        let borrowed = marked[2].as_ref().unwrap();
        assert_eq!(borrowed.found_in, "IGHV1-2*02");
        assert_eq!(borrowed.regions, marked[1].as_ref().unwrap().regions);
        // No other allele of its gene; another length finds its own; a
        // kind of chain without rules.
        assert_eq!(marked[3], None);
        assert_eq!(marked[4].as_ref().unwrap().found_in, "IGHV1-2*06");
        assert_eq!(marked[5], None);
    }

    #[test]
    fn names_are_ordered_as_a_person_reads_them() {
        let mut names = vec!["IGHV1-18*01", "IGHV1-2*10", "IGHV1-2*02", "IGHV1-2*02_S1"];
        names.sort_by(|a, b| by_name(a, b));
        assert_eq!(
            names,
            ["IGHV1-2*02", "IGHV1-2*02_S1", "IGHV1-2*10", "IGHV1-18*01"]
        );
    }
}
