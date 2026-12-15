//! Downstream analyses of search and discovery results.

pub mod chimera;
pub mod chimera_errors;
pub mod chimera_hmm;
pub mod chimera_plate;
pub mod genotype;
pub mod haplotypes;
pub mod results;
pub mod wells;
pub mod written;

/// Whether two bases are the same: `None` when either is not A, C, G or
/// T. A base that was not read (N, or any other letter) says nothing: it
/// is neither a difference nor an agreement. Small and capital letters
/// are the same base.
fn same_base(a: u8, b: u8) -> Option<bool> {
    let known = |base: u8| matches!(base, b'A' | b'C' | b'G' | b'T');
    let (a, b) = (a.to_ascii_uppercase(), b.to_ascii_uppercase());
    (known(a) && known(b)).then_some(a == b)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_unread_base_is_neither_the_same_nor_another() {
        assert_eq!(same_base(b'A', b'A'), Some(true));
        assert_eq!(same_base(b'a', b'A'), Some(true));
        assert_eq!(same_base(b'A', b'C'), Some(false));
        for unread in *b"NnR-." {
            assert_eq!(same_base(unread, b'A'), None);
            assert_eq!(same_base(b'T', unread), None);
            assert_eq!(same_base(unread, unread), None);
        }
    }
}
