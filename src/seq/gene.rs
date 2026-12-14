//! Gene segment types and allele-name conventions.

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

#[cfg(test)]
mod tests {
    use super::*;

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
