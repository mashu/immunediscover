//! `fasta diff`: compare FASTA files by their sequences.
//!
//! Two files are compared by the sequences they hold. The names are
//! shown and decide nothing: a sequence of both files is one sequence,
//! whatever each file calls it. A sequence that one file holds under
//! several names is compared under the first of them.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use super::records;
use crate::error::Result;
use crate::info;
use crate::io::inputs::{self, Input};
use crate::logging::counted;
use crate::seq::Allele;

/// The sequences of a FASTA file: each once, under the first name the
/// file gives it, in the order of the file.
#[derive(Debug)]
struct Sequences {
    /// The file, as it was named.
    file: String,
    /// Name and sequence of every different sequence.
    alleles: Vec<Allele>,
    /// Where the allele of a sequence stands.
    by_sequence: HashMap<String, usize>,
}

impl Sequences {
    /// The different sequences among `alleles`, the records of `file`.
    /// What the file holds a second time is said.
    fn of(file: &str, alleles: Vec<Allele>) -> Self {
        let mut sequences = Sequences {
            file: file.to_string(),
            alleles: Vec::new(),
            by_sequence: HashMap::new(),
        };
        for allele in alleles {
            match sequences.name_of(&allele.sequence) {
                Some(first) if first != allele.name => info!(
                    "{file}: {} has the same sequence as {first} and is compared under that name",
                    allele.name
                ),
                Some(_) => {}
                None => {
                    sequences
                        .by_sequence
                        .insert(allele.sequence.clone(), sequences.alleles.len());
                    sequences.alleles.push(allele);
                }
            }
        }
        sequences
    }

    fn read(path: &Path) -> Result<Self> {
        Ok(Self::of(
            &path.display().to_string(),
            records::alleles(path)?,
        ))
    }

    /// The name the file gives `sequence`, if it holds it.
    fn name_of(&self, sequence: &str) -> Option<&str> {
        self.by_sequence
            .get(sequence)
            .and_then(|at| self.alleles.get(*at))
            .map(|allele| allele.name.as_str())
    }
}

/// What two files hold of each other's sequences.
#[derive(Debug, PartialEq, Eq)]
struct Comparison<'a> {
    first: &'a str,
    second: &'a str,
    /// The sequences of both files: the name each has in the first file
    /// and in the second.
    in_both: Vec<(&'a str, &'a str)>,
    /// The names of the sequences that only the first file holds.
    only_first: Vec<&'a str>,
    /// The names of the sequences that only the second file holds.
    only_second: Vec<&'a str>,
}

impl<'a> Comparison<'a> {
    fn of(first: &'a Sequences, second: &'a Sequences) -> Self {
        let mut in_both = Vec::new();
        let mut only_first = Vec::new();
        for allele in &first.alleles {
            match second.name_of(&allele.sequence) {
                Some(there) => in_both.push((allele.name.as_str(), there)),
                None => only_first.push(allele.name.as_str()),
            }
        }
        let only_second = second
            .alleles
            .iter()
            .filter(|allele| first.name_of(&allele.sequence).is_none())
            .map(|allele| allele.name.as_str())
            .collect();
        Comparison {
            first: &first.file,
            second: &second.file,
            in_both,
            only_first,
            only_second,
        }
    }

    /// The comparison as it is printed.
    fn in_words(&self) -> String {
        let sequences = |number: usize| counted(number, "sequence", "sequences");
        let mut lines = vec![
            format!(
                "Comparing {} and {} by their sequences",
                self.first, self.second
            ),
            format!(
                "  {} in the two files together",
                counted(
                    self.in_both.len() + self.only_first.len() + self.only_second.len(),
                    "different sequence",
                    "different sequences"
                )
            ),
            format!("  {} in both files", sequences(self.in_both.len())),
        ];
        for (file, names) in [
            (self.first, &self.only_first),
            (self.second, &self.only_second),
        ] {
            lines.push(format!(
                "  {} only in {file}{}",
                sequences(names.len()),
                if names.is_empty() { "" } else { ":" }
            ));
            lines.extend(names.iter().map(|name| format!("    {name}")));
        }
        let renamed: Vec<&(&str, &str)> = self
            .in_both
            .iter()
            .filter(|(here, there)| here != there)
            .collect();
        if !renamed.is_empty() {
            lines.push(format!(
                "  {} of both files {} two names:",
                sequences(renamed.len()),
                if renamed.len() == 1 { "has" } else { "have" }
            ));
            lines.extend(renamed.iter().map(|(here, there)| {
                format!("    {here} in {}, {there} in {}", self.first, self.second)
            }));
        }
        let mut text = lines.join("\n");
        text.push('\n');
        text
    }
}

/// Compare every two of the FASTA files by their sequences and print
/// what they share and what only one of them holds.
pub fn diff(paths: &[PathBuf]) -> Result<()> {
    let inputs: Vec<Input> = paths
        .iter()
        .map(|path| Input::fasta(path, "FASTA file to compare").may_be_empty())
        .collect();
    inputs::check(&inputs)?;
    let files: Vec<Sequences> = paths
        .iter()
        .map(|path| Sequences::read(path))
        .collect::<Result<_>>()?;
    // Everything is known before the first line is printed.
    let mut report = String::new();
    for (at, first) in files.iter().enumerate() {
        for second in files.iter().skip(at + 1) {
            report.push_str(&Comparison::of(first, second).in_words());
        }
    }
    records::print(&report)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sequences(file: &str, records: &[(&str, &str)]) -> Sequences {
        Sequences::of(
            file,
            records
                .iter()
                .map(|(name, sequence)| Allele::new(*name, *sequence))
                .collect(),
        )
    }

    /// Two files of three sequences each, two of them in both, one of
    /// those under another name. Counted by hand: four different
    /// sequences together.
    #[test]
    fn files_are_compared_by_their_sequences_and_not_by_their_names() {
        let old = sequences(
            "old.fasta",
            &[("A*01", "ACGT"), ("B*01", "GGGG"), ("C*01", "TTTT")],
        );
        let new = sequences(
            "new.fasta",
            &[("B*01", "GGGG"), ("D*01", "CCCC"), ("A*01_new", "ACGT")],
        );
        let found = Comparison::of(&old, &new);
        assert_eq!(found.in_both, [("A*01", "A*01_new"), ("B*01", "B*01")]);
        assert_eq!(found.only_first, ["C*01"]);
        assert_eq!(found.only_second, ["D*01"]);
        assert_eq!(
            found.in_words(),
            "Comparing old.fasta and new.fasta by their sequences\n\
             \x20 4 different sequences in the two files together\n\
             \x20 2 sequences in both files\n\
             \x20 1 sequence only in old.fasta:\n\
             \x20   C*01\n\
             \x20 1 sequence only in new.fasta:\n\
             \x20   D*01\n\
             \x20 1 sequence of both files has two names:\n\
             \x20   A*01 in old.fasta, A*01_new in new.fasta\n"
        );
        // Turned round, the same is found from the other side.
        let turned = Comparison::of(&new, &old);
        assert_eq!(turned.in_both, [("B*01", "B*01"), ("A*01_new", "A*01")]);
        assert_eq!(turned.only_first, found.only_second);
        assert_eq!(turned.only_second, found.only_first);
    }

    /// A sequence that a file holds twice is one sequence, under its
    /// first name; a name that stands for two sequences is two.
    #[test]
    fn a_sequence_is_counted_once_in_a_file() {
        let twice = sequences(
            "twice.fasta",
            &[("A*01", "ACGT"), ("A*02", "ACGT"), ("A*01", "ACGA")],
        );
        assert_eq!(twice.alleles.len(), 2);
        assert_eq!(twice.name_of("ACGT"), Some("A*01"));
        assert_eq!(twice.name_of("ACGA"), Some("A*01"));
        assert_eq!(twice.name_of("AAAA"), None);
    }

    /// A file without sequences shares nothing, and all of the other
    /// file is only there.
    #[test]
    fn a_file_without_sequences_is_compared_as_that() {
        let none = sequences("none.fasta", &[]);
        let some = sequences("some.fasta", &[("A*01", "ACGT")]);
        let found = Comparison::of(&none, &some);
        assert!(found.in_both.is_empty() && found.only_first.is_empty());
        assert_eq!(found.only_second, ["A*01"]);
        assert_eq!(
            found.in_words(),
            "Comparing none.fasta and some.fasta by their sequences\n\
             \x20 1 different sequence in the two files together\n\
             \x20 0 sequences in both files\n\
             \x20 0 sequences only in none.fasta\n\
             \x20 1 sequence only in some.fasta:\n\
             \x20   A*01\n"
        );
    }
}
