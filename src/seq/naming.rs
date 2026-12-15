//! Names of sequences. A database allele keeps its name. A sequence that
//! is not in the database is named after its nearest allele, followed by
//! `_S` and digits that stand for the sequence (`IGHV1-2*02_S1234`).
//!
//! The digits are few, so two different sequences can draw the same
//! ones. [`Names`] is where names are given: it knows the names that are
//! in use and never gives one name to two sequences.

use std::collections::HashMap;

use md5::{Digest, Md5};

use super::database::Allele;

/// Number of decimal digits in a sequence hash suffix.
pub const HASH_DIGITS: usize = 4;

/// The numbers of digits tried for a name, in this order: the usual
/// four, and more of them only when the shorter name already belongs to
/// another sequence.
pub const DIGITS: [usize; 5] = [HASH_DIGITS, 6, 8, 12, 16];

/// `S` followed by a zero-padded decimal number derived from the last
/// `digits` hex characters of the sequence's MD5.
pub fn sequence_hash(sequence: &str, digits: usize) -> String {
    let digest = Md5::digest(sequence.as_bytes());
    let hex: String = digest.iter().map(|b| format!("{b:02x}")).collect();
    let tail = &hex[hex.len() - digits..];
    let value = u64::from_str_radix(tail, 16).expect("md5 hex digits are valid hex");
    let reduced = value % 10u64.pow(digits as u32);
    format!("S{reduced:0digits$}")
}

/// The allele a found allele is named after: its name without the `_S`
/// and digits at its end (`IGHV1-2*02` for `IGHV1-2*02_S1234`). A name
/// without them is its own, whatever else it holds: `IGHV1-NL_1*01` and
/// `IGHV3_OR16-9*01` are named after no other allele.
pub fn named_after(name: &str) -> &str {
    match name.rfind("_S") {
        Some(at) if at > 0 && is_digits(&name[at + 2..]) => &name[..at],
        _ => name,
    }
}

fn is_digits(text: &str) -> bool {
    !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit())
}

/// The usual name of a sequence that is not in the database: the name of
/// the allele it is named after ([`named_after`]), followed by `_` and
/// the sequence hash. [`Names`] gives this name unless another sequence
/// holds it already.
pub fn unique_name(name: &str, sequence: &str) -> String {
    name_with(name, sequence, HASH_DIGITS)
}

fn name_with(name: &str, sequence: &str, digits: usize) -> String {
    format!("{}_{}", named_after(name), sequence_hash(sequence, digits))
}

/// The names of the sequences of one run.
///
/// * A sequence that is in the database has the name of the first allele
///   with that sequence.
/// * Any other sequence is named after its nearest allele
///   ([`unique_name`]). If that name already belongs to another sequence,
///   of the database or named before, the sequence gets more digits, so
///   that one name always stands for one sequence.
#[derive(Debug, Clone, Default)]
pub struct Names {
    /// Sequence of a database allele to the name of the first such allele.
    known: HashMap<String, String>,
    /// Every name in use, with its sequence.
    taken: HashMap<String, String>,
}

impl Names {
    /// The names of a database. Of alleles with one sequence the first
    /// gives the name; of alleles with one name the first keeps it.
    pub fn of_database(db: &[Allele]) -> Self {
        let mut names = Names::default();
        for allele in db {
            names
                .known
                .entry(allele.sequence.clone())
                .or_insert_with(|| allele.name.clone());
            names
                .taken
                .entry(allele.name.clone())
                .or_insert_with(|| allele.sequence.clone());
        }
        names
    }

    /// The database name of a sequence that is in the database.
    pub fn known(&self, sequence: &str) -> Option<&str> {
        self.known.get(sequence).map(String::as_str)
    }

    /// The name of `sequence`, whose nearest allele is `nearest`.
    ///
    /// Asked again for the same sequence, it gives the same name. Which
    /// of two sequences that draw the same digits keeps the short name
    /// depends on which is named first: use [`Names::name_all`] for the
    /// sequences of a table, so that the order of its rows decides
    /// nothing.
    pub fn name(&mut self, nearest: &str, sequence: &str) -> String {
        if let Some(name) = self.known.get(sequence) {
            return name.clone();
        }
        for digits in DIGITS {
            let candidate = name_with(nearest, sequence, digits);
            match self.taken.get(&candidate) {
                Some(holder) if holder == sequence => return candidate,
                Some(_) => continue,
                None => {
                    self.taken.insert(candidate.clone(), sequence.to_string());
                    return candidate;
                }
            }
        }
        // Sixteen digits of two different sequences agreeing is not
        // something to plan for; the whole sum cannot be mistaken.
        let digest = Md5::digest(sequence.as_bytes());
        let hex: String = digest.iter().map(|b| format!("{b:02x}")).collect();
        let name = format!("{}_S{hex}", named_after(nearest));
        self.taken.insert(name.clone(), sequence.to_string());
        name
    }

    /// The names of the rows of a table, each given as the nearest allele
    /// and the sequence. Sequences are named in the order of their bases,
    /// not of the rows, so the same table in another order gets the same
    /// names.
    pub fn name_all<'a>(
        &mut self,
        rows: impl IntoIterator<Item = (&'a str, &'a str)>,
    ) -> Vec<String> {
        let rows: Vec<(&str, &str)> = rows.into_iter().collect();
        let mut order: Vec<usize> = (0..rows.len()).collect();
        order.sort_by(|&a, &b| rows[a].1.cmp(rows[b].1).then(rows[a].0.cmp(rows[b].0)));
        let mut names = vec![String::new(); rows.len()];
        for row in order {
            names[row] = self.name(rows[row].0, rows[row].1);
        }
        names
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // The names that databases already carry (KIARVA, earlier results):
    // a sequence must keep the name it has there.
    #[test]
    fn a_sequence_has_the_name_it_has_in_the_databases() {
        assert_eq!(sequence_hash("ACGT", 4), "S1086");
        assert_eq!(sequence_hash("", 4), "S7022");
        assert_eq!(sequence_hash("GATTACA", 4), "S5291");
    }

    #[test]
    fn unique_name_replaces_existing_suffix() {
        assert_eq!(unique_name("IGHV1-2*02_S1234", "ACGT"), "IGHV1-2*02_S1086");
    }

    #[test]
    fn only_the_digits_of_an_earlier_name_are_cut_off() {
        assert_eq!(named_after("IGHV1-2*02_S1234"), "IGHV1-2*02");
        assert_eq!(named_after("IGHV1-2*02"), "IGHV1-2*02");
        // Underscores that belong to the name of the gene stay.
        assert_eq!(named_after("IGHV1-NL_1*01"), "IGHV1-NL_1*01");
        assert_eq!(named_after("IGHV3_OR16-9*01"), "IGHV3_OR16-9*01");
        assert_eq!(named_after("IGHV3_OR16-9*01_S0042"), "IGHV3_OR16-9*01");
        assert_eq!(unique_name("IGHV1-NL_1*01", "ACGT"), "IGHV1-NL_1*01_S1086");
        // `_S` without digits, or with something else, is part of the name.
        assert_eq!(named_after("GENE_S"), "GENE_S");
        assert_eq!(named_after("GENE_SHORT*01"), "GENE_SHORT*01");
        assert_eq!(named_after("_S12"), "_S12");
    }

    /// Two different sequences whose four digits are the same, found by
    /// trying: with 10 000 possible numbers a few hundred sequences are
    /// enough.
    fn two_sequences_with_the_same_digits() -> (String, String) {
        let mut seen: HashMap<String, String> = HashMap::new();
        for number in 0..100_000u32 {
            let sequence: String = (0..12)
                .map(|at| ['A', 'C', 'G', 'T'][((number >> (2 * at)) & 3) as usize])
                .collect();
            let digits = sequence_hash(&sequence, HASH_DIGITS);
            if let Some(other) = seen.get(&digits) {
                return (other.clone(), sequence);
            }
            seen.insert(digits, sequence);
        }
        unreachable!("100 000 sequences share 10 000 numbers");
    }

    #[test]
    fn a_database_sequence_keeps_its_database_name() {
        let db = [
            Allele::new("IGHV1-2*02", "ACGT"),
            Allele::new("IGHV1-2*04", "ACGA"),
            // The same sequence under a second name: the first names it.
            Allele::new("IGHV1-3*01", "ACGT"),
        ];
        let mut names = Names::of_database(&db);
        assert_eq!(names.known("ACGT"), Some("IGHV1-2*02"));
        assert_eq!(names.known("AAAA"), None);
        // Whatever allele the search held it against.
        assert_eq!(names.name("IGHV1-2*04", "ACGT"), "IGHV1-2*02");
        assert_eq!(
            names.name("IGHV1-2*04", "ACGG"),
            unique_name("IGHV1-2*04", "ACGG")
        );
    }

    #[test]
    fn one_name_is_never_given_to_two_sequences() {
        let (first, second) = two_sequences_with_the_same_digits();
        assert_eq!(
            unique_name("IGHV1-2*02", &first),
            unique_name("IGHV1-2*02", &second)
        );

        // Against a name of the database: the allele keeps it.
        let taken = unique_name("IGHV1-2*02", &first);
        let db = [
            Allele::new("IGHV1-2*02", "ACGT"),
            Allele::new(taken.clone(), first.clone()),
        ];
        let mut names = Names::of_database(&db);
        assert_eq!(names.name("IGHV1-2*02", &first), taken);
        let longer = names.name("IGHV1-2*02", &second);
        assert_ne!(longer, taken);
        assert_eq!(
            longer,
            format!("IGHV1-2*02_{}", sequence_hash(&second, 6)),
            "the next number of digits"
        );
        // The same answer when asked again.
        assert_eq!(names.name("IGHV1-2*02", &second), longer);

        // Two new sequences: both are named, differently, and the order
        // of the rows decides nothing.
        let db = [Allele::new("IGHV1-2*02", "ACGT")];
        let one_way = Names::of_database(&db).name_all([
            ("IGHV1-2*02", first.as_str()),
            ("IGHV1-2*02", second.as_str()),
            ("IGHV1-2*02", first.as_str()),
        ]);
        let other_way = Names::of_database(&db).name_all([
            ("IGHV1-2*02", second.as_str()),
            ("IGHV1-2*02", first.as_str()),
        ]);
        assert_ne!(one_way[0], one_way[1]);
        assert_eq!(one_way[0], one_way[2]);
        assert_eq!(one_way[0], other_way[1]);
        assert_eq!(one_way[1], other_way[0]);
        // A sequence named after another allele is free to use the digits.
        let mut names = Names::of_database(&db);
        assert_eq!(
            names.name("IGHV1-2*02", &first),
            unique_name("IGHV1-2*02", &first)
        );
        assert_eq!(
            names.name("IGHV1-3*01", &second),
            unique_name("IGHV1-3*01", &second)
        );
    }
}
