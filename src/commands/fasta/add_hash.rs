//! `fasta add-hash`: name every record of a FASTA file after its
//! sequence.
//!
//! The name of a record becomes the name of its allele, without `_S` and
//! digits it may end in, followed by `_S` and digits that stand for the
//! sequence: the name a sequence gets when the program finds it
//! ([`crate::seq::naming`]). The result is printed.

use std::collections::HashMap;
use std::path::PathBuf;

use super::records;
use crate::error::Result;
use crate::info;
use crate::io::fasta::note_names_by_field;
use crate::io::inputs::{self, Input};
use crate::logging::counted;
use crate::seq::naming::{sequence_hash, DIGITS};
use crate::seq::{named_after, Allele, Names};

/// What `fasta add-hash` is asked for.
#[derive(Debug, Clone)]
pub struct AddHashParams {
    /// The FASTA file whose records are named; the result is printed.
    pub fasta: PathBuf,
}

/// Whether `name` already ends in `_S` and the digits that stand for
/// `sequence`: the name a sequence has when it was named by this program.
fn is_named_after_its_sequence(name: &str, sequence: &str) -> bool {
    name.strip_prefix(named_after(name))
        .and_then(|rest| rest.strip_prefix('_'))
        .is_some_and(|digits| {
            DIGITS
                .iter()
                .any(|count| digits == sequence_hash(sequence, *count))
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
fn hash_names(records: &[(String, String)]) -> Vec<String> {
    // By sequence, and by name for one sequence: the order of the
    // records decides nothing.
    let mut order: Vec<(&str, &str, usize)> = records
        .iter()
        .enumerate()
        .map(|(at, (name, sequence))| (sequence.as_str(), name.as_str(), at))
        .collect();
    order.sort_unstable();
    let mut names: Vec<Option<String>> = vec![None; records.len()];
    // The records that have their names already, by the name they are
    // named after. A name is kept by one sequence.
    let mut holder: HashMap<&str, &str> = HashMap::new();
    let mut kept: HashMap<&str, Vec<Allele>> = HashMap::new();
    for &(sequence, name, at) in &order {
        if is_named_after_its_sequence(name, sequence)
            && *holder.entry(name).or_insert(sequence) == sequence
        {
            kept.entry(named_after(name))
                .or_default()
                .push(Allele::new(name, sequence));
            if let Some(given) = names.get_mut(at) {
                *given = Some(name.to_string());
            }
        }
    }
    // The other records are named among the records they share the name
    // with: a name with digits belongs to the name it is named after, so
    // no two of these groups can give the same name.
    let mut namers: HashMap<&str, Names> = kept
        .into_iter()
        .map(|(after, alleles)| (after, Names::of_database(&alleles)))
        .collect();
    for &(sequence, name, at) in &order {
        if let Some(given @ None) = names.get_mut(at) {
            *given = Some(
                namers
                    .entry(named_after(name))
                    .or_default()
                    .name(name, sequence),
            );
        }
    }
    names.into_iter().map(Option::unwrap_or_default).collect()
}

/// Print the FASTA file with every record named after its sequence. What
/// follows the name in the header line is kept after the new name; of a
/// header made of fields, the whole header.
pub fn run(params: &AddHashParams) -> Result<()> {
    let path = params.fasta.as_path();
    inputs::check(&[Input::fasta(path, "FASTA file").may_be_empty()])?;
    let records = records::read(path)?;
    note_names_by_field(path, &records);
    let named: Vec<(String, String)> = records
        .iter()
        .map(|record| (record.allele_name().to_string(), record.sequence.clone()))
        .collect();
    let names = hash_names(&named);
    let headers: Vec<String> = records
        .iter()
        .zip(&names)
        .map(|(record, name)| records::header(name, record.allele_comment().trim()))
        .collect();
    // Everything is known before the first line is printed: a fault
    // leaves no half of a file behind.
    records::print(&records::text(
        headers
            .iter()
            .zip(&records)
            .map(|(header, record)| (header.as_str(), record.sequence.as_str())),
    )?)?;
    let changed = names
        .iter()
        .zip(&named)
        .filter(|(new, (old, _))| *new != old)
        .count();
    info!(
        "{}: {changed} named after their sequences, {} had such a name already",
        counted(records.len(), "record", "records"),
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

    /// The name of `sequence` after `name`, with the usual four digits.
    fn after(name: &str, sequence: &str) -> String {
        format!("{name}_{}", sequence_hash(sequence, 4))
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
    fn a_name_that_ends_in_the_digits_of_its_sequence_is_known() {
        for digits in DIGITS {
            let name = format!("A*01_{}", sequence_hash("ACGT", digits));
            assert!(is_named_after_its_sequence(&name, "ACGT"), "{name}");
            assert!(!is_named_after_its_sequence(&name, "ACGA"), "{name}");
        }
        assert!(!is_named_after_its_sequence("A*01", "ACGT"));
        assert!(!is_named_after_its_sequence("A*01_S", "ACGT"));
        assert!(!is_named_after_its_sequence("A*01_S12", "ACGT"));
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
                after("IGHV1-2*02", "ACGT"),
                after("IGHV1-NL_1*01", "ACGT"),
                after("IGHV3_OR16-9*01", "GATTACA"),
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
    /// keep them.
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
        // Two records that both have the short name, for two sequences:
        // one keeps it, the other gets more digits.
        let both = hash_names(&records(&[
            (short.as_str(), &first),
            (short.as_str(), &second),
        ]));
        assert_ne!(both[0], both[1]);
        assert!(both.contains(&short));
    }

    /// One sequence under two names stays under two names: each record
    /// is named after its own, also beside a record that is named after
    /// its sequence already.
    #[test]
    fn a_record_keeps_the_name_it_is_named_after() {
        let kept = after("IGHV3-23*01", "ACGT");
        let names = hash_names(&records(&[
            (kept.as_str(), "ACGT"),
            ("IGHV3-23D*01", "ACGT"),
            ("IGHV3-23*01", "ACGT"),
        ]));
        assert_eq!(
            names,
            [kept.clone(), after("IGHV3-23D*01", "ACGT"), kept.clone(),]
        );
        // A name that ends in the digits of another name is a name of
        // its own, and stays one.
        let nested = hash_names(&records(&[("Y_S12_S34", "ACGT"), ("Y", "ACGT")]));
        assert_eq!(nested, [after("Y_S12", "ACGT"), after("Y", "ACGT")]);
    }
}
