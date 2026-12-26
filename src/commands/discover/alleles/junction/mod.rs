//! Where a gene ends and its flank begins.
//!
//! Every sequence that is reported is cut out of a read at two places,
//! the *junctions* of its gene with the flank before it and the flank
//! after it. An entry of the database ends somewhere, but that the gene
//! ends there too is not said by the entry alone: an allele may be one
//! base longer than the one the database holds, and an entry may be a
//! part of its gene.
//!
//! **The rule: a gene goes on for as long as something shows that it
//! does.** It is asked in three places, and answered alike:
//!
//! * **By the database** ([`pieces`]). A longer entry of a gene shows
//!   that the gene goes on where a shorter one ends.
//! * **By the reads** ([`Junctions`]). Where the flank begins is the same
//!   in all alleles of a gene. Reads that hold an entry unchanged and
//!   have further bases before that place are reads of a longer
//!   sequence. They teach the entry no flanks. Where a flank begins
//!   with the last bases of an entry, a read of a shorter sequence holds
//!   the entry unchanged; its flank is taken from where it begins.
//! * **By the read that is cut** ([`super::trim`]). A base that allele
//!   and flank could both claim is the allele's.

pub mod pieces;
mod reads;
mod shift;
mod starts;

pub use self::reads::{Decided, Junctions, TwoEnds};
pub use self::starts::{Start, Starts};

/// The fewest bases that say where a sequence lies in another, or where
/// a flank begins. Derived: fewer agree by chance too often; seven bases
/// are the same at a given place of two unrelated sequences once in
/// 16,384 times.
pub const TELLING_BASES: usize = 7;

/// The most bases before or after the end of an entry in which the
/// beginning of the flank is looked for. Derived: with one more the whole
/// beginning could lie in the entry, and the bases beside it would have
/// no say. By chance [`TELLING_BASES`] are met in one of these places
/// once in some thousand genes.
pub const MOST_BASES_OFF: usize = TELLING_BASES - 1;
