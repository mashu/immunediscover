//! `fasta diff` and `fasta add-hash`.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use md5::{Digest, Md5};

use super::keyed_set::KeyedSet;
use crate::error::{Error, Result};
use crate::info;
use crate::io::fasta::{note_names_by_field, read_fasta};
use crate::io::inputs::{self, Input};
use crate::logging::streams::print_line;
use crate::seq::naming::sequence_hash;
use crate::seq::{load_alleles, named_after, Allele, Names};

/// Load a FASTA as a sequence-keyed set of names. A sequence that the
/// file has under several names is compared under the first of them,
/// and the others are said.
pub fn sequence_set(path: &Path) -> Result<KeyedSet> {
    let mut set = KeyedSet::new();
    for allele in load_alleles(path)? {
        match set.get(&allele.sequence) {
            Some(first) if first != allele.name => info!(
                "{}: {} has the same sequence as {first} and is compared under that name",
                path.display(),
                allele.name
            ),
            _ => {}
        }
        set.insert(allele.sequence, allele.name);
    }
    Ok(set)
}

/// Compare every pair of FASTA files by sequence content and print the
/// sizes of union, intersection and both differences (with allele names).
pub fn diff(paths: &[PathBuf]) -> Result<()> {
    let inputs: Vec<Input> = paths
        .iter()
        .map(|path| Input::fasta(path, "FASTA file to compare").may_be_empty())
        .collect();
    inputs::check(&inputs)?;
    let sets: Vec<KeyedSet> = paths
        .iter()
        .map(|p| sequence_set(p))
        .collect::<Result<_>>()?;
    for i in 0..sets.len() {
        for j in (i + 1)..sets.len() {
            print_line(&format!(
                "Comparing {} vs {}",
                paths[i].display(),
                paths[j].display()
            ))?;
            print_line(&format!("Union: {}", sets[i].union(&sets[j]).len()))?;
            print_line(&format!(
                "Intersection: {}",
                sets[i].intersection(&sets[j]).len()
            ))?;
            for (a, b) in [(i, j), (j, i)] {
                let only = sets[a].difference(&sets[b]);
                let names: Vec<&str> = only.iter().map(|(_, name)| name).collect();
                print_line(&format!(
                    "Difference ({}): \n{}",
                    names.len(),
                    names.join("\n")
                ))?;
            }
        }
    }
    Ok(())
}

/// The numbers of digits a name can end in ([`Names`] tries them in
/// this order).
const DIGITS: [usize; 5] = [4, 6, 8, 12, 16];

/// Whether `name` already ends in `_S` and the digits that stand for
/// `sequence`: the name a sequence has when it was named by this program.
fn is_named_after_its_sequence(name: &str, sequence: &str) -> bool {
    let base = named_after(name);
    DIGITS.iter().any(|digits| {
        name.len() == base.len() + 2 + digits
            && name[base.len() + 1..] == sequence_hash(sequence, *digits)
    })
}

/// The name of `sequence` after `base`, with the fewest digits that give
/// a name no other sequence has in `used`.
fn free_name(base: &str, sequence: &str, used: &HashMap<String, String>) -> String {
    DIGITS
        .iter()
        .map(|digits| format!("{base}_{}", sequence_hash(sequence, *digits)))
        .find(|name| used.get(name).is_none_or(|holder| holder == sequence))
        .unwrap_or_else(|| {
            // Sixteen digits of two sequences agreeing is not something
            // to plan for; the whole sum cannot be mistaken.
            let sum: String = Md5::digest(sequence.as_bytes())
                .iter()
                .map(|byte| format!("{byte:02x}"))
                .collect();
            format!("{base}_S{sum}")
        })
}

/// The names of the records `(name, sequence)` of a file, in their
/// order: every name is the name the record has without its digits,
/// followed by `_S` and digits that stand for the sequence.
///
/// * A record that is already named after its sequence keeps its name.
/// * Two different sequences never get one name: where the four digits
///   of two sequences of one name agree, the second gets more digits
///   ([`Names`]). Which is the second is decided by the sequences, not
///   by the order of the records.
/// * A record keeps the name it is named after, also when its sequence
///   stands in the file under another name.
pub fn hash_names(records: &[(String, String)]) -> Vec<String> {
    let mut order: Vec<usize> = (0..records.len()).collect();
    order.sort_by(|&a, &b| {
        records[a]
            .1
            .cmp(&records[b].1)
            .then(records[a].0.cmp(&records[b].0))
    });
    // Every name in use, with its sequence.
    let mut used: HashMap<String, String> = HashMap::new();
    let mut names: Vec<Option<String>> = vec![None; records.len()];
    // The records that have their names already.
    let mut kept: Vec<Allele> = Vec::new();
    for &at in &order {
        let (name, sequence) = &records[at];
        if is_named_after_its_sequence(name, sequence)
            && used.get(name).is_none_or(|holder| holder == sequence)
        {
            used.insert(name.clone(), sequence.clone());
            kept.push(Allele::new(name.as_str(), sequence.as_str()));
            names[at] = Some(name.clone());
        }
    }
    let mut namer = Names::of_database(&kept);
    for &at in &order {
        if names[at].is_some() {
            continue;
        }
        let (name, sequence) = &records[at];
        let base = named_after(name);
        let mut given = namer.name(name, sequence);
        // A sequence that stands in the file under another name as well
        // is still named after its own, and no name is given twice.
        if named_after(&given) != base || used.get(&given).is_some_and(|holder| holder != sequence)
        {
            given = free_name(base, sequence, &used);
        }
        used.insert(given.clone(), sequence.clone());
        names[at] = Some(given);
    }
    names.into_iter().map(Option::unwrap_or_default).collect()
}

/// Print the FASTA with every record named after its sequence: the name
/// of the allele in the header line ([`crate::io::fasta::allele_name_of`])
/// followed by `_S` and digits that stand for the sequence. What follows
/// the name in the header line is kept after the new name; of a header
/// made of fields, the whole header.
pub fn hash(path: &Path) -> Result<()> {
    inputs::check(&[Input::fasta(path, "FASTA file").may_be_empty()])?;
    info!("Hashing alleles");
    let records = read_fasta(path)?;
    note_names_by_field(path, &records);
    for (number, record) in records.iter().enumerate() {
        let fault = if record.allele_name().is_empty() {
            "has no name. Every sequence needs one, written after '>' (for example >IGHV1-69*01)"
        } else if record.sequence.is_empty() {
            "has a name but no sequence. Remove the record or give it its sequence"
        } else {
            continue;
        };
        return Err(Error::parse(path, format!("record {} {fault}", number + 1)));
    }
    let named: Vec<(String, String)> = records
        .iter()
        .map(|record| (record.allele_name().to_string(), record.sequence.clone()))
        .collect();
    // Everything is known before the first line is printed: a fault
    // leaves no half of a file behind.
    let names = hash_names(&named);
    for (record, name) in records.iter().zip(&names) {
        let rest = record.allele_comment().trim();
        if rest.is_empty() {
            print_line(&format!(">{name}\n{}", record.sequence))?;
        } else {
            print_line(&format!(">{name} {rest}\n{}", record.sequence))?;
        }
    }
    let changed = names
        .iter()
        .zip(&named)
        .filter(|(new, (old, _))| *new != old)
        .count();
    info!(
        "{} records: {changed} named after their sequences, {} had such a name already",
        records.len(),
        records.len() - changed
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::unique_name;

    fn records(pairs: &[(&str, &str)]) -> Vec<(String, String)> {
        pairs
            .iter()
            .map(|(name, sequence)| (name.to_string(), sequence.to_string()))
            .collect()
    }

    /// Two different sequences whose four digits are the same.
    fn two_sequences_with_the_same_digits() -> (String, String) {
        let mut seen: HashMap<String, String> = HashMap::new();
        for number in 0..100_000u32 {
            let sequence: String = (0..12)
                .map(|at| ['A', 'C', 'G', 'T'][((number >> (2 * at)) & 3) as usize])
                .collect();
            let digits = sequence_hash(&sequence, 4);
            if let Some(other) = seen.get(&digits) {
                return (other.clone(), sequence);
            }
            seen.insert(digits, sequence);
        }
        unreachable!("100 000 sequences share 10 000 numbers");
    }

    #[test]
    fn a_record_is_named_after_its_name_and_its_sequence() {
        let names = hash_names(&records(&[
            ("IGHV1-2*02", "ACGT"),
            ("IGHV1-NL_1*01", "ACGT"),
            ("IGHV3_OR16-9*01_S0042", "GATTACA"),
        ]));
        // The digits of an earlier name are replaced, an underscore that
        // belongs to the name of the gene stays.
        assert_eq!(
            names,
            [
                "IGHV1-2*02_S1086",
                "IGHV1-NL_1*01_S1086",
                "IGHV3_OR16-9*01_S5291"
            ]
        );
        // Named again, every record keeps its name.
        let again: Vec<(String, String)> = names
            .iter()
            .cloned()
            .zip(["ACGT", "ACGT", "GATTACA"].map(String::from))
            .collect();
        assert_eq!(hash_names(&again), names);
    }

    /// Two sequences that draw the same four digits get two names, the
    /// same two whatever the order of the records; named again, both
    /// keep them. (Both had the name with four digits.)
    #[test]
    fn two_sequences_never_get_one_name() {
        let (first, second) = two_sequences_with_the_same_digits();
        assert_eq!(unique_name("A*01", &first), unique_name("A*01", &second));
        let forward = hash_names(&records(&[("A*01", &first), ("A*01", &second)]));
        let backward = hash_names(&records(&[("A*01", &second), ("A*01", &first)]));
        assert_ne!(forward[0], forward[1]);
        assert_eq!(forward[0], backward[1]);
        assert_eq!(forward[1], backward[0]);
        assert!(forward.contains(&unique_name("A*01", &first)));
        let named = [
            (forward[0].clone(), first.clone()),
            (forward[1].clone(), second.clone()),
        ];
        assert_eq!(hash_names(&named), forward);
        // A record that has the short name already keeps it: the other
        // sequence gets the longer one, whichever it is.
        let short = unique_name("A*01", &first);
        for (holder, other) in [(&first, &second), (&second, &first)] {
            let names = hash_names(&records(&[("A*01", other), (short.as_str(), holder)]));
            assert_eq!(names[1], short);
            assert_ne!(names[0], short);
            assert!(names[0].starts_with("A*01_S"));
        }
    }

    /// One sequence under two names stays under two names: each record
    /// is named after its own, also beside a record that is named after
    /// its sequence already.
    #[test]
    fn a_record_keeps_the_name_it_is_named_after() {
        let names = hash_names(&records(&[
            ("IGHV3-23*01_S1086", "ACGT"),
            ("IGHV3-23D*01", "ACGT"),
            ("IGHV3-23*01", "ACGT"),
        ]));
        assert_eq!(
            names,
            [
                "IGHV3-23*01_S1086",
                "IGHV3-23D*01_S1086",
                "IGHV3-23*01_S1086"
            ]
        );
    }
}
