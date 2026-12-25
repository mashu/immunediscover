//! The classes in which the records of a genome are searched.

use std::collections::HashMap;

use fancy_regex::Regex;

use super::chromosome::compared;

/// The class of the records that belong to no chromosome.
pub(super) const NO_CHROMOSOME: usize = 0;

/// One class for the records without a chromosome, and one for every
/// chromosome the genome has, made when its first record is read: of
/// every class the nearest place is found. No list of chromosomes is
/// built in: a genome may have more of them than the human one, or call
/// them otherwise.
pub(super) struct Classes {
    /// The class of every chromosome searched so far, by the name under
    /// which chromosomes are compared.
    of_chromosome: HashMap<String, usize>,
    /// The chromosome that is asked for, as it is compared.
    wanted: Option<String>,
    /// What the header of a record of that chromosome must match
    /// (`--header-pattern`).
    tag: Option<Regex>,
    /// Records of the wanted chromosome that are searched.
    counted: usize,
    /// The headers of those the pattern leaves out.
    left_out: Vec<String>,
}

impl Classes {
    pub(super) fn new(wanted: Option<&str>, tag: Option<Regex>) -> Self {
        Classes {
            of_chromosome: HashMap::new(),
            wanted: wanted.map(compared),
            tag,
            counted: 0,
            left_out: Vec::new(),
        }
    }

    /// The class a record is searched in; `None` for a record of the
    /// wanted chromosome that the pattern leaves out. Such a record is
    /// not searched: what it holds says nothing about the chromosome, and
    /// it is no other chromosome either.
    pub(super) fn class_of(&mut self, header: &str, chromosome: Option<&str>) -> Option<usize> {
        let Some(chromosome) = chromosome else {
            return Some(NO_CHROMOSOME);
        };
        let name = compared(chromosome);
        if self.wanted.as_deref() == Some(name.as_str()) {
            let matches = |tag: &Regex| tag.is_match(header).unwrap_or(false);
            if !self.tag.as_ref().is_none_or(matches) {
                self.left_out.push(header.to_string());
                return None;
            }
            self.counted += 1;
        }
        let next = NO_CHROMOSOME + 1 + self.of_chromosome.len();
        Some(*self.of_chromosome.entry(name).or_insert(next))
    }

    /// The class of the wanted chromosome, if records of it are searched.
    pub(super) fn wanted_class(&self) -> Option<usize> {
        let wanted = self.wanted.as_deref()?;
        self.of_chromosome.get(wanted).copied()
    }

    /// Records of the wanted chromosome that are searched.
    pub(super) fn counted(&self) -> usize {
        self.counted
    }

    /// The headers of the records of the wanted chromosome that the
    /// pattern leaves out, as they were read.
    pub(super) fn left_out(&self) -> &[String] {
        &self.left_out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_record_the_pattern_leaves_out_has_no_class_and_is_counted() {
        let tag = Regex::new("Primary").unwrap();
        let mut classes = Classes::new(Some("14"), Some(tag));
        assert_eq!(classes.class_of("scaffold", None), Some(NO_CHROMOSOME));
        assert_eq!(classes.class_of("14 patch", Some("14")), None);
        assert_eq!(classes.wanted_class(), None);
        // The pattern is for the wanted chromosome alone.
        assert_eq!(classes.class_of("15 patch", Some("15")), Some(1));
        assert_eq!(classes.class_of("14 Primary", Some("14")), Some(2));
        assert_eq!(classes.class_of("15 Primary", Some("15")), Some(1));
        assert_eq!(classes.wanted_class(), Some(2));
        assert_eq!((classes.counted(), classes.left_out().len()), (1, 1));
        assert_eq!(classes.left_out(), ["14 patch"]);
    }

    #[test]
    fn without_a_wanted_chromosome_every_record_has_a_class() {
        let mut classes = Classes::new(None, None);
        assert_eq!(classes.class_of("chr14", Some("14")), Some(1));
        assert_eq!(classes.class_of("chr14_alt", Some("14")), Some(1));
        assert_eq!((classes.wanted_class(), classes.counted()), (None, 0));
    }
}
