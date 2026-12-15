//! What a sequence could be a copy of.

use super::Observation;

/// A sequence in a well, by its relation to the more abundant sequences
/// of the same gene in that well. Every kind has its own artifacts, and
/// its own rate of them.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Kind {
    /// One difference from the nearest more abundant sequence.
    OneDifference,
    /// Two differences from it.
    TwoDifferences,
    /// Three differences from it.
    ThreeDifferences,
    /// Four or more differences from the nearest more abundant sequence.
    Far,
    /// Starts like one more abundant sequence and ends like another.
    JoinOfTwo,
    /// The most abundant sequence of its gene in the well.
    NoParent,
}

impl Kind {
    /// Every kind, in the order of [`Kind::index`].
    pub const ALL: [Kind; 6] = [
        Kind::OneDifference,
        Kind::TwoDifferences,
        Kind::ThreeDifferences,
        Kind::Far,
        Kind::JoinOfTwo,
        Kind::NoParent,
    ];

    /// The relation of an observation to its parent.
    pub fn of(o: &Observation) -> Kind {
        o.evidence.kind()
    }

    /// The relation to a more abundant sequence so many differences away.
    pub fn at(differences: usize) -> Kind {
        match differences {
            1 => Kind::OneDifference,
            2 => Kind::TwoDifferences,
            3 => Kind::ThreeDifferences,
            _ => Kind::Far,
        }
    }

    /// Place of the kind in [`Kind::ALL`].
    pub fn index(self) -> usize {
        self as usize
    }

    /// The kind as the column `relation` words it.
    pub fn label(self) -> &'static str {
        match self {
            Kind::OneDifference => "1 difference",
            Kind::TwoDifferences => "2 differences",
            Kind::ThreeDifferences => "3 differences",
            Kind::Far => "4+ differences",
            Kind::JoinOfTwo => "join of two",
            Kind::NoParent => "top of gene",
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::testing::observation;

    #[test]
    fn kinds() {
        let mut o = observation(0, "A", "x", 10);
        o.evidence.parent = Some((0, 2));
        assert_eq!(Kind::of(&o), Kind::TwoDifferences);
        o.evidence.parent = Some((0, 7));
        assert_eq!(Kind::of(&o), Kind::Far);
        o.evidence.join_of_two = true;
        assert_eq!(Kind::of(&o), Kind::JoinOfTwo);
        o.evidence.join_of_two = false;
        o.evidence.parent = None;
        assert_eq!(Kind::of(&o), Kind::NoParent);
    }

    #[test]
    fn every_kind_stands_at_its_index() {
        for (i, kind) in Kind::ALL.iter().enumerate() {
            assert_eq!(kind.index(), i);
        }
    }
}
