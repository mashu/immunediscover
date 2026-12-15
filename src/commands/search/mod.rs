//! Searches against known reference alleles.

pub mod exact;
pub mod genome;
pub mod heptamer;
pub mod nearest;

use crate::error::Result;
use crate::frame::Frame;
use crate::logging::with_thousands;
use crate::seq::looked_for::LookedFor;
use crate::seq::Allele;

/// At most this many names are written into one message.
pub(crate) const NAMED: usize = 8;

/// The first of `names` and how many more there are: what a message says
/// of things that may be many.
pub(crate) fn some_of<S: Into<String>>(names: impl IntoIterator<Item = S>) -> String {
    let mut names = names.into_iter();
    let mut said: Vec<String> = names.by_ref().take(NAMED).map(Into::into).collect();
    let more = names.count();
    if more > 0 {
        said.push(format!("{more} more"));
    }
    said.join(", ")
}

/// A column of text, with an empty text where a cell is empty.
pub(crate) fn text(frame: &Frame, name: &str) -> Result<Vec<String>> {
    Ok(frame
        .strs(name)?
        .iter()
        .map(|cell| cell.clone().unwrap_or_default())
        .collect())
}

/// A column of whole numbers, with 0 where a cell is empty.
pub(crate) fn ints(frame: &Frame, name: &str) -> Result<Vec<i64>> {
    Ok(frame
        .ints(name)?
        .iter()
        .map(|cell| cell.unwrap_or(0))
        .collect())
}

/// What is said of the alleles of `db` that are not looked for
/// ([`LookedFor`]); `holds` names what of them holds the letter ("they
/// hold", or the part that a command looks for). `None` when every allele
/// is looked for.
pub(crate) fn not_looked_for(db: &[Allele], looked_for: &LookedFor, holds: &str) -> Option<String> {
    let names: Vec<&str> = looked_for
        .not_looked_for()
        .filter_map(|allele| db.get(allele))
        .map(|allele| allele.name.as_str())
        .collect();
    if names.is_empty() {
        return None;
    }
    Some(format!(
        "{} of {} alleles are not looked for, because {holds} letters other than A, C, G and T and cannot lie unchanged in a read: {}",
        names.len(),
        db.len(),
        some_of(names)
    ))
}

/// The reads that cannot be compared with an allele: those that hold a
/// letter which is neither a base nor an N ([`crate::seq::dna`]). Such a
/// letter stands for nothing that was read, so the read is left out of
/// the search, by `search exact` and `search heptamer` alike, and the
/// reads left out are counted and said once.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct LeftOut {
    reads: usize,
    /// The first of them in the table: its number among the reads, the
    /// place of the letter in it (from 0) and the letter.
    first: Option<(usize, usize, char)>,
}

impl LeftOut {
    /// Note that read number `read` holds `letter` at `place`.
    pub(crate) fn add(&mut self, read: usize, place: usize, letter: char) {
        self.reads += 1;
        if self.first.is_none_or(|(first, _, _)| read < first) {
            self.first = Some((read, place, letter));
        }
    }

    /// What is said of them, among `of` reads; `None` when there are none.
    pub(crate) fn message(&self, of: usize) -> Option<String> {
        let (_, place, letter) = self.first?;
        Some(format!(
            "{} of {} reads hold a letter that is neither a base (A, C, G, T) nor an N, and are left out: such a read cannot be compared with an allele. The first of them holds '{letter}' as letter {} of its sequence",
            with_thousands(self.reads),
            with_thousands(of),
            with_thousands(place + 1)
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn many_names_are_begun_and_counted() {
        assert_eq!(some_of(["a", "b"]), "a, b");
        let many: Vec<String> = (1..=11).map(|n| format!("g{n}")).collect();
        assert_eq!(some_of(many), "g1, g2, g3, g4, g5, g6, g7, g8, 3 more");
        assert_eq!(some_of(Vec::<String>::new()), "");
    }

    #[test]
    fn the_reads_left_out_are_counted_and_the_first_is_shown() {
        let mut left_out = LeftOut::default();
        assert_eq!(left_out.message(10), None);
        // Whatever the order they are noted in, the first of the table
        // is the one that is shown.
        left_out.add(7, 0, '.');
        left_out.add(2, 56, 'é');
        left_out.add(1234, 3, 'R');
        assert_eq!(
            left_out.message(5000).unwrap(),
            "3 of 5,000 reads hold a letter that is neither a base (A, C, G, T) nor an N, and are left out: such a read cannot be compared with an allele. The first of them holds 'é' as letter 57 of its sequence"
        );
    }
}
