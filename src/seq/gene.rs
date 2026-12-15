//! Gene segment types and allele-name conventions.

use std::cmp::Ordering;
use std::fmt;
use std::str::FromStr;

use crate::error::Error;

/// Immunoglobulin / T-cell receptor gene segment type.
///
/// The segment type decides where recombination signal sequences sit
/// relative to the coding sequence, which every flank-related routine
/// dispatches on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum GeneType {
    V,
    D,
    J,
}

impl GeneType {
    pub fn as_str(self) -> &'static str {
        match self {
            GeneType::V => "V",
            GeneType::D => "D",
            GeneType::J => "J",
        }
    }

    /// Infer the segment type from an allele or gene name.
    ///
    /// In a name of the usual form the letter after the locus says it:
    /// `IGHV1-2*02` is V, `IGHD3-10` is D and `TRDJ1` is J, although the
    /// locus of the last one is written with a D. In any other name the
    /// first of the letters `V`, `D` and `J` decides.
    pub fn from_name(name: &str) -> Option<GeneType> {
        let of = |letter: u8| match letter {
            b'V' => Some(GeneType::V),
            b'D' => Some(GeneType::D),
            b'J' => Some(GeneType::J),
            _ => None,
        };
        let bytes = name.as_bytes();
        let locus = bytes.windows(4).find(|word| {
            matches!(
                (word[0], word[1], word[2]),
                (b'I', b'G', b'H' | b'K' | b'L') | (b'T', b'R', b'A' | b'B' | b'G' | b'D')
            )
        });
        match locus {
            Some(word) => of(word[3]),
            None => bytes.iter().find_map(|&letter| of(letter)),
        }
    }
}

impl fmt::Display for GeneType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

impl FromStr for GeneType {
    type Err = Error;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.to_ascii_uppercase().as_str() {
            "V" => Ok(GeneType::V),
            "D" => Ok(GeneType::D),
            "J" => Ok(GeneType::J),
            _ => Err(Error::invalid("the gene type is V, D or J")),
        }
    }
}

/// Gene part of an allele name: everything before the first `*`.
pub fn gene_of(allele: &str) -> &str {
    allele.split('*').next().unwrap_or(allele)
}

/// The order in which a person reads names of genes and alleles.
///
/// A name is read as runs of digits and runs of other characters, and two
/// names are compared run by run. Two runs of digits are compared by the
/// number they write, so `IGHV1-2` comes before `IGHV1-18` and `IGHD2-2`
/// before `IGHD10-1`; any other two runs as text, character by character.
/// A name that is the beginning of another comes before it. Names left
/// equal by this differ only in zeros before a number (`IGHJ06`,
/// `IGHJ6`): they are ordered as text, so that two names are equal only
/// when they are the same name.
pub fn name_order(a: &str, b: &str) -> Ordering {
    let (mut left, mut right) = (runs(a), runs(b));
    loop {
        match (left.next(), right.next()) {
            (None, None) => return a.cmp(b),
            (None, Some(_)) => return Ordering::Less,
            (Some(_), None) => return Ordering::Greater,
            (Some(x), Some(y)) => {
                let order = match (number_of(x), number_of(y)) {
                    (Some(x), Some(y)) => x.len().cmp(&y.len()).then_with(|| x.cmp(y)),
                    _ => x.cmp(y),
                };
                if order != Ordering::Equal {
                    return order;
                }
            }
        }
    }
}

/// The runs of a name: each the longest stretch of digits, or of
/// characters that are no digits.
fn runs(name: &str) -> impl Iterator<Item = &str> {
    let mut rest = name;
    std::iter::from_fn(move || {
        let digits = rest.starts_with(|c: char| c.is_ascii_digit());
        let end = rest
            .find(|c: char| c.is_ascii_digit() != digits)
            .unwrap_or(rest.len());
        let (run, tail) = rest.split_at(end);
        rest = tail;
        (!run.is_empty()).then_some(run)
    })
}

/// The digits of a run of digits without the zeros before them, which
/// compare as the number does when the shorter is the smaller; `None`
/// for a run of other characters.
fn number_of(run: &str) -> Option<&str> {
    run.starts_with(|c: char| c.is_ascii_digit())
        .then(|| run.trim_start_matches('0'))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Names sorted by [`name_order`].
    fn ordered<'a>(names: &[&'a str]) -> Vec<&'a str> {
        let mut names = names.to_vec();
        names.sort_by(|a, b| name_order(a, b));
        names
    }

    #[test]
    fn numbers_in_names_are_ordered_by_their_value() {
        assert_eq!(
            ordered(&[
                "IGHV1-18",
                "IGHV3-9",
                "IGHV1-2",
                "IGHV10-1",
                "IGHV3-30-3",
                "IGHV3-30",
            ]),
            [
                "IGHV1-2",
                "IGHV1-18",
                "IGHV3-9",
                "IGHV3-30",
                "IGHV3-30-3",
                "IGHV10-1"
            ]
        );
        assert_eq!(
            ordered(&["IGHV1-18*01", "IGHV1-2*10", "IGHV1-2*02", "IGHV1-2*02_S1"]),
            ["IGHV1-2*02", "IGHV1-2*02_S1", "IGHV1-2*10", "IGHV1-18*01"]
        );
        assert_eq!(ordered(&["IGHD10-1", "IGHD2-2"]), ["IGHD2-2", "IGHD10-1"]);
        // A number of more digits than any whole number of the machine
        // holds is still read by its value.
        assert_eq!(
            ordered(&["G123456789012345678901", "G99999999999999999999"]),
            ["G99999999999999999999", "G123456789012345678901"]
        );
    }

    #[test]
    fn other_characters_are_compared_as_text_and_a_beginning_comes_first() {
        // Text by its characters: upper case before lower case, and a
        // hyphen before a letter.
        assert_eq!(
            ordered(&["IGHVb", "IGHVB", "IGHV-1"]),
            ["IGHV-1", "IGHVB", "IGHVb"]
        );
        // A run of text that is the beginning of another comes first,
        // whatever follows it: "IGKV" before "IGKV-".
        assert_eq!(ordered(&["IGKV-1", "IGKV1"]), ["IGKV1", "IGKV-1"]);
        // A name that is the beginning of another.
        assert_eq!(
            ordered(&["IGHV1-69D", "IGHV1-69"]),
            ["IGHV1-69", "IGHV1-69D"]
        );
        assert_eq!(
            ordered(&["IGHV1-2*02_S1", "IGHV1-2*02"]),
            ["IGHV1-2*02", "IGHV1-2*02_S1"]
        );
    }

    #[test]
    fn only_the_same_name_is_equal() {
        assert_eq!(name_order("IGHJ6", "IGHJ6"), Ordering::Equal);
        assert_eq!(name_order("", ""), Ordering::Equal);
        // The same number with zeros before it: ordered as text, in
        // whichever order the names come.
        assert_eq!(name_order("IGHJ06", "IGHJ6"), Ordering::Less);
        assert_eq!(name_order("IGHJ6", "IGHJ06"), Ordering::Greater);
        assert_eq!(
            ordered(&["IGHJ6", "IGHJ06", "IGHJ5"]),
            ["IGHJ5", "IGHJ06", "IGHJ6"]
        );
        assert_eq!(name_order("", "A"), Ordering::Less);
    }

    #[test]
    fn gene_is_prefix_before_star() {
        assert_eq!(gene_of("IGHV1-2*02"), "IGHV1-2");
        assert_eq!(gene_of("IGHV1-2*02_S1234"), "IGHV1-2");
        assert_eq!(gene_of("noallele"), "noallele");
    }

    #[test]
    fn the_letter_after_the_locus_says_the_type() {
        assert_eq!(GeneType::from_name("IGHV1-2"), Some(GeneType::V));
        assert_eq!(GeneType::from_name("IGHD3-10"), Some(GeneType::D));
        assert_eq!(GeneType::from_name("IGHJ4"), Some(GeneType::J));
        assert_eq!(GeneType::from_name("TRAC"), None);
        // The locus of the delta chain is written with a D.
        assert_eq!(GeneType::from_name("TRDC"), None);
        assert_eq!(GeneType::from_name("TRDJ1*01"), Some(GeneType::J));
        assert_eq!(GeneType::from_name("TRDV2"), Some(GeneType::V));
        assert_eq!(GeneType::from_name("TRDD3"), Some(GeneType::D));
        // A D in the name of a V gene, and a species before the locus.
        assert_eq!(GeneType::from_name("IGHV3-64D*06"), Some(GeneType::V));
        assert_eq!(GeneType::from_name("IGKV1D-39"), Some(GeneType::V));
        assert_eq!(GeneType::from_name("Mmul_IGHJ4"), Some(GeneType::J));
    }

    #[test]
    fn in_other_names_the_first_of_the_three_letters_decides() {
        assert_eq!(GeneType::from_name("VH3-23"), Some(GeneType::V));
        assert_eq!(GeneType::from_name("DH3-10"), Some(GeneType::D));
        assert_eq!(GeneType::from_name("JH4"), Some(GeneType::J));
        assert_eq!(GeneType::from_name("JH4_variant"), Some(GeneType::J));
        assert_eq!(GeneType::from_name("abc"), None);
    }
}
