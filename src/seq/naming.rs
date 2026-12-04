//! Content-derived allele names (`_Sxxxx` suffixes).

use md5::{Digest, Md5};

/// Number of decimal digits in a sequence hash suffix.
pub const HASH_DIGITS: usize = 4;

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

/// The allele a found allele is named after: its name up to the first
/// underscore (`IGHV1-2*02` for `IGHV1-2*02_S1234`). A name without an
/// underscore is its own.
pub fn named_after(name: &str) -> &str {
    name.split('_').next().unwrap_or(name)
}

/// Name for a novel allele: the name of the allele it is named after
/// ([`named_after`]), followed by `_` and the sequence hash.
pub fn unique_name(name: &str, sequence: &str) -> String {
    format!(
        "{}_{}",
        named_after(name),
        sequence_hash(sequence, HASH_DIGITS)
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    // Reference values produced by immunediscover.jl `Data.sequence_hash`.
    #[test]
    fn hash_matches_julia() {
        assert_eq!(sequence_hash("ACGT", 4), "S1086");
        assert_eq!(sequence_hash("", 4), "S7022");
        assert_eq!(sequence_hash("GATTACA", 4), "S5291");
    }

    #[test]
    fn unique_name_replaces_existing_suffix() {
        assert_eq!(unique_name("IGHV1-2*02_S1234", "ACGT"), "IGHV1-2*02_S1086");
        assert_eq!(unique_name("A_B_C", "ACGT"), "A_S1086");
    }
}
