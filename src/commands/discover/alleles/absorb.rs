//! Reads that show a sequence with one more difference, counted with it
//! (`--absorb-errors`).
//!
//! Reads are grouped when they are identical. A sequencing error anywhere
//! in a read puts it into a group of its own, so a sequence carried by a
//! donor is surrounded by rare sequences one difference away from it: its
//! own reads, each with an error at another place. Here these reads are
//! given back to the sequence they come from.
//!
//! Within a donor and gene, a group is taken into a more abundant group
//! when its sequence (with flanks) is one substitution, one inserted or
//! one deleted base away from it, and it is either a single read or at
//! most a small share ([`AbsorbSettings::max_share`]) of the group it
//! goes to. A second allele one base from the first has many times that
//! share and stays what it is. Of several groups to go to, the most
//! abundant takes it. A group that was taken in takes in no others, so
//! nothing more than one difference away is ever counted with a sequence.
//!
//! A group that stands for something is never taken into another
//! sequence, however few its reads: one whose sequence, flanks cut off,
//! is an allele of the database, or passes the thresholds in another
//! donor of the run. Such reads are a trace of that allele, not an error
//! of its neighbour. Reads that show the same sequence as the group they
//! go to and differ only in the flanks are not held back by this.

use rayon::prelude::*;

use super::assign::add_full_ratio;
use crate::error::Result;
use crate::frame::{Column, Frame};

/// Row-level working columns, replaced by allele-level ones of the same
/// names once the counts per allele are known.
pub const ABSORBED_READS: &str = "absorbed_reads";
pub const ABSORBED_SEQUENCES: &str = "absorbed_sequences";

/// The share used unless `--absorb-max-share` says otherwise.
pub const DEFAULT_ABSORB_SHARE: f64 = 0.01;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AbsorbSettings {
    /// Largest number of reads of a group that is taken in, as a share of
    /// the group it goes to. A single read is always taken in.
    pub max_share: f64,
}

/// The one difference between a sequence and a read one edit away.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Difference {
    /// Position in the sequence, from 1. An inserted base stands before
    /// this position.
    pub position: usize,
    /// `A>G` for a substitution, `-A` for a base the read lacks, `+A`
    /// for a base the read has in addition.
    pub change: String,
}

/// The difference between `centre` and `other` if they are exactly one
/// substitution, insertion or deletion apart.
pub fn one_difference(centre: &[u8], other: &[u8]) -> Option<Difference> {
    let first = centre.iter().zip(other).position(|(a, b)| a != b);
    let base = |b: u8| (b as char).to_ascii_uppercase();
    match (centre.len() as i64 - other.len() as i64, first) {
        (0, Some(at)) => (centre[at + 1..] == other[at + 1..]).then(|| Difference {
            position: at + 1,
            change: format!("{}>{}", base(centre[at]), base(other[at])),
        }),
        // The read lacks a base.
        (1, at) => {
            let at = at.unwrap_or(other.len());
            (centre[at + 1..] == other[at..]).then(|| Difference {
                position: at + 1,
                change: format!("-{}", base(centre[at])),
            })
        }
        // The read has a base in addition.
        (-1, at) => {
            let at = at.unwrap_or(centre.len());
            (centre[at..] == other[at + 1..]).then(|| Difference {
                position: at + 1,
                change: format!("+{}", base(other[at])),
            })
        }
        _ => None,
    }
}

/// A group of identical reads of one donor and gene.
#[derive(Debug, Clone, Copy)]
pub struct Group<'a> {
    /// The sequence with flanks.
    pub sequence: &'a str,
    pub reads: i64,
    /// The sequence with the flanks cut off (empty when that failed).
    pub core: &'a str,
    /// The core is an allele of the database, or stands by itself in
    /// another donor: it is not taken into another sequence.
    pub stands: bool,
}

/// What becomes of a group.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Fate {
    /// It stays as it is.
    Stays,
    /// It would have been taken into another sequence, but stands for
    /// something itself.
    Spared,
    /// Its reads are counted with this group, from which it differs so.
    Taken(usize, Difference),
}

/// For the groups of one donor and gene: what becomes of each.
pub fn satellites(groups: &[Group<'_>], max_share: f64) -> Vec<Fate> {
    let mut order: Vec<usize> = (0..groups.len()).collect();
    order.sort_by(|&a, &b| {
        groups[b]
            .reads
            .cmp(&groups[a].reads)
            .then(groups[a].sequence.cmp(groups[b].sequence))
    });
    let mut fates = vec![Fate::Stays; groups.len()];
    for (rank, &small) in order.iter().enumerate() {
        let (sequence, reads) = (groups[small].sequence, groups[small].reads);
        for &large in &order[..rank] {
            let (centre, centre_reads) = (groups[large].sequence, groups[large].reads);
            if centre_reads <= reads {
                break;
            }
            // A hair more, so that a share that is met exactly counts as met.
            let allowed = (max_share * centre_reads as f64 + 1e-9).max(1.0);
            if reads as f64 > allowed {
                // Every group further down has fewer reads still.
                break;
            }
            if matches!(fates[large], Fate::Taken(..)) || centre.len().abs_diff(sequence.len()) > 1
            {
                continue;
            }
            if let Some(difference) = one_difference(centre.as_bytes(), sequence.as_bytes()) {
                if groups[small].stands && groups[small].core != groups[large].core {
                    // A trace of another allele. A smaller group with the
                    // same sequence in other flanks may still take it.
                    fates[small] = Fate::Spared;
                    continue;
                }
                fates[small] = Fate::Taken(large, difference);
                break;
            }
        }
    }
    fates
}

/// A group taken in: its row, the row it goes to, and the difference.
type Move = (usize, usize, Difference);

/// Where the trimmed sequence lies in the sequence with flanks (0-based
/// start), if it can be told.
fn core_start(with_flanks: &str, core: &str) -> Option<usize> {
    if core.is_empty() {
        return None;
    }
    with_flanks.find(core)
}

/// Give the reads of groups one difference away to the group they come
/// from: `full_count` of the receiving rows grows, the rows taken in are
/// removed, `full_ratio` is worked out anew, and the row-level columns
/// [`ABSORBED_READS`] (reads received) and [`ABSORBED_SEQUENCES`] (groups received)
/// are added.
///
/// `stands` says for every row whether its sequence stands for something
/// itself (see [`Group::stands`]).
///
/// Returns the table of what was taken in, one row per group (donor,
/// gene, the receiving sequence, the read sequence, its reads and the
/// difference), and the number of groups that were spared.
pub fn absorb_errors(
    clusters: &mut Frame,
    settings: &AbsorbSettings,
    stands: &[bool],
) -> Result<(Frame, usize)> {
    let text = |name: &str| -> Result<Vec<String>> {
        Ok(clusters
            .column(name)?
            .iter()
            .map(|v| v.julia_string())
            .collect())
    };
    let (wells, cases, genes) = (text("well")?, text("case")?, text("gene")?);
    let (segments, cores, nearest) = (text("qseq")?, text("aln_qseq")?, text("sseqid")?);
    let reads: Vec<i64> = clusters
        .ints("full_count")?
        .iter()
        .map(|c| c.unwrap_or(0))
        .collect();

    let groups = clusters.group_by(&["well", "case", "gene"])?;
    let per_group: Vec<(Vec<Move>, usize)> = groups
        .iter()
        .collect::<Vec<_>>()
        .par_iter()
        .map(|rows| {
            let items: Vec<Group<'_>> = rows
                .iter()
                .map(|&r| Group {
                    sequence: segments[r].as_str(),
                    reads: reads[r],
                    core: cores[r].as_str(),
                    stands: stands[r],
                })
                .collect();
            let fates = satellites(&items, settings.max_share);
            let spared = fates.iter().filter(|f| **f == Fate::Spared).count();
            let taken = fates
                .into_iter()
                .enumerate()
                .filter_map(|(small, fate)| match fate {
                    Fate::Taken(large, d) => Some((rows[small], rows[large], d)),
                    _ => None,
                })
                .collect();
            (taken, spared)
        })
        .collect();
    let spared: usize = per_group.iter().map(|g| g.1).sum();

    let mut full_count = reads.clone();
    let mut received = vec![0i64; reads.len()];
    let mut received_groups = vec![0i64; reads.len()];
    let mut keep = vec![true; reads.len()];
    let mut taken: Vec<Move> = per_group.into_iter().flat_map(|g| g.0).collect();
    taken.sort_by_key(|a| (a.1, a.2.position, a.0));
    for (small, large, _) in &taken {
        full_count[*large] += reads[*small];
        received[*large] += reads[*small];
        received_groups[*large] += 1;
        keep[*small] = false;
    }

    let in_core = |&(_, large, ref difference): &Move| -> Option<i64> {
        let start = core_start(&segments[large], &cores[large])?;
        let at = difference.position.checked_sub(start + 1)?;
        (at < cores[large].len()).then_some(at as i64 + 1)
    };
    let absorbed = Frame::from_columns([
        (
            "well",
            Column::from_strings(taken.iter().map(|t| wells[t.1].as_str())),
        ),
        (
            "case",
            Column::from_strings(taken.iter().map(|t| cases[t.1].as_str())),
        ),
        (
            "gene",
            Column::from_strings(taken.iter().map(|t| genes[t.1].as_str())),
        ),
        (
            "nearest_allele",
            Column::from_strings(taken.iter().map(|t| nearest[t.1].as_str())),
        ),
        (
            "sequence",
            Column::from_strings(taken.iter().map(|t| cores[t.1].as_str())),
        ),
        (
            "sequence_with_flanks",
            Column::from_strings(taken.iter().map(|t| segments[t.1].as_str())),
        ),
        (
            "exact_reads",
            Column::from_ints(taken.iter().map(|t| reads[t.1])),
        ),
        (
            "read_sequence",
            Column::from_strings(taken.iter().map(|t| segments[t.0].as_str())),
        ),
        ("reads", Column::from_ints(taken.iter().map(|t| reads[t.0]))),
        (
            "change",
            Column::from_strings(taken.iter().map(|t| t.2.change.as_str())),
        ),
        (
            "position_with_flanks",
            Column::from_ints(taken.iter().map(|t| t.2.position as i64)),
        ),
        ("position", Column::Int(taken.iter().map(in_core).collect())),
    ])?;

    clusters.set_column("full_count", Column::from_ints(full_count))?;
    clusters.set_column(ABSORBED_READS, Column::from_ints(received))?;
    clusters.set_column(ABSORBED_SEQUENCES, Column::from_ints(received_groups))?;
    *clusters = clusters.filter(&keep);
    add_full_ratio(clusters)?;
    Ok((absorbed, spared))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn difference(centre: &str, other: &str) -> Option<(usize, String)> {
        one_difference(centre.as_bytes(), other.as_bytes()).map(|d| (d.position, d.change))
    }

    #[test]
    fn one_difference_is_named_with_its_place() {
        assert_eq!(difference("GATTACA", "GATCACA"), Some((4, "T>C".into())));
        assert_eq!(difference("GATTACA", "GATTACT"), Some((7, "A>T".into())));
        // A base the read lacks, a base it has in addition; also at the end.
        assert_eq!(difference("GATTACA", "GATACA"), Some((4, "-T".into())));
        assert_eq!(difference("GATTACA", "GATTAC"), Some((7, "-A".into())));
        assert_eq!(difference("GATTACA", "GATTGACA"), Some((5, "+G".into())));
        assert_eq!(difference("GATTACA", "GATTACAC"), Some((8, "+C".into())));
        // The same, two differences, or lengths two apart: none.
        assert_eq!(difference("GATTACA", "GATTACA"), None);
        assert_eq!(difference("GATTACA", "GACTACT"), None);
        assert_eq!(difference("GATTACA", "GTTACT"), None);
        assert_eq!(difference("GATTACA", "GATTA"), None);
    }

    /// Groups that stand for nothing: sequence and reads.
    fn plain<'a>(groups: &[(&'a str, i64)]) -> Vec<Group<'a>> {
        groups
            .iter()
            .map(|&(sequence, reads)| Group {
                sequence,
                reads,
                core: sequence,
                stands: false,
            })
            .collect()
    }

    /// The group every group is taken into, if any.
    fn taken_into(fates: &[Fate]) -> Vec<Option<usize>> {
        fates
            .iter()
            .map(|fate| match fate {
                Fate::Taken(large, _) => Some(*large),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn single_reads_one_difference_away_go_to_the_sequence_they_come_from() {
        // An allele with 4 reads and three reads with one error each; a
        // read two differences away stays.
        let groups = plain(&[
            ("GATTACAGATTACA", 4),
            ("GATTACAGATTACC", 1),
            ("GTTTACAGATTACA", 1),
            ("GATTACAGATACA", 1),
            ("GTTTACAGATTACC", 1),
        ]);
        let fates = satellites(&groups, 0.01);
        assert_eq!(taken_into(&fates), [None, Some(0), Some(0), Some(0), None]);
        assert!(matches!(&fates[3], Fate::Taken(0, d) if d.change == "-T"));
    }

    #[test]
    fn a_second_allele_one_base_away_stays() {
        // 300 reads of one allele, 150 of another one base away, and a
        // sequence with 4 reads (more than 1% of 300): none is taken in.
        // 3 reads are 1% of 300 and go to it.
        let groups = plain(&[
            ("GATTACAGATTACA", 300),
            ("GATTACAGATTACC", 150),
            ("GATTACAGATTACG", 4),
            ("GATTACAGATTACT", 3),
        ]);
        assert_eq!(
            taken_into(&satellites(&groups, 0.01)),
            [None, None, None, Some(0)]
        );
        // With a larger share the sequence with 4 reads goes as well.
        assert_eq!(
            taken_into(&satellites(&groups, 0.02)),
            [None, None, Some(0), Some(0)]
        );
    }

    #[test]
    fn the_most_abundant_sequence_takes_a_read_and_nothing_is_passed_on() {
        // The single read is one base from both alleles: the larger takes it.
        let groups = plain(&[("AAAAT", 40), ("AAAAC", 10), ("AAAAG", 1)]);
        assert_eq!(taken_into(&satellites(&groups, 0.01))[2], Some(0));
        // B is taken into A; C is one base from B but two from A and stays.
        let groups = plain(&[("AAAAAA", 500), ("AAAAAC", 2), ("AAAACC", 1)]);
        assert_eq!(
            taken_into(&satellites(&groups, 0.01)),
            [None, Some(0), None]
        );
        // Equal counts never take each other in.
        let groups = plain(&[("AAAAT", 1), ("AAAAC", 1)]);
        assert!(satellites(&groups, 0.01).iter().all(|f| *f == Fate::Stays));
    }

    #[test]
    fn reads_of_a_known_allele_are_not_taken_into_its_neighbour() {
        // 300 reads of one allele (GATTACA in flanks TT…GG). Beside it:
        // one read of an allele of the database one base away, one read
        // of the first allele with an error in a flank, and one read
        // with an error that makes no known allele.
        let group = |sequence, reads, core, stands| Group {
            sequence,
            reads,
            core,
            stands,
        };
        let groups = [
            group("TTGATTACAGG", 300, "GATTACA", true),
            group("TTGATCACAGG", 1, "GATCACA", true),
            group("TAGATTACAGG", 1, "GATTACA", true),
            group("TTGATGACAGG", 1, "GATGACA", false),
        ];
        let fates = satellites(&groups, 0.01);
        // The known neighbour is spared; the error in the flank shows the
        // same allele and goes to it, as does the error that is no allele.
        assert_eq!(fates[1], Fate::Spared);
        assert_eq!(taken_into(&fates), [None, None, Some(0), Some(0)]);
    }

    #[test]
    fn reads_are_given_back_and_listed() {
        // Donor D1: the allele GATTACA in flanks (AA…CC) with 4 reads, one
        // read with an error inside the allele, one with an error in a
        // flank. Donor D2: the same error read, with nothing to go to.
        let mut clusters = Frame::from_columns([
            ("well", Column::from_ints([1, 1, 1, 2])),
            ("case", Column::from_strings(["D1", "D1", "D1", "D2"])),
            ("gene", Column::from_strings(["G"; 4])),
            ("sseqid", Column::from_strings(["G*01"; 4])),
            (
                "qseq",
                Column::from_strings(["AAGATTACACC", "AAGATCACACC", "ATGATTACACC", "AAGATCACACC"]),
            ),
            (
                "aln_qseq",
                Column::from_strings(["GATTACA", "GATCACA", "GATTACA", "GATCACA"]),
            ),
            ("full_count", Column::from_ints([4, 1, 1, 1])),
            ("full_ratio", Column::from_floats([1.0, 0.25, 0.25, 1.0])),
        ])
        .unwrap();
        let (taken, spared) = absorb_errors(
            &mut clusters,
            &AbsorbSettings { max_share: 0.01 },
            &[false; 4],
        )
        .unwrap();
        assert_eq!(spared, 0);
        // The two reads of D1 went to the allele; D2 is as it was.
        assert_eq!(clusters.nrows(), 2);
        assert_eq!(clusters.ints("full_count").unwrap(), [Some(6), Some(1)]);
        assert_eq!(clusters.ints(ABSORBED_READS).unwrap(), [Some(2), Some(0)]);
        assert_eq!(
            clusters.ints(ABSORBED_SEQUENCES).unwrap(),
            [Some(2), Some(0)]
        );
        assert_eq!(
            clusters.floats("full_ratio").unwrap(),
            [Some(1.0), Some(1.0)]
        );
        // What was taken in, by its place: the flank first (no place in
        // the allele), then the fourth base of the allele.
        assert_eq!(taken.nrows(), 2);
        assert_eq!(
            taken.strs("change").unwrap(),
            [Some("A>T".to_string()), Some("T>C".to_string())]
        );
        assert_eq!(
            taken.ints("position_with_flanks").unwrap(),
            [Some(2), Some(6)]
        );
        assert_eq!(taken.ints("position").unwrap(), [None, Some(4)]);
        assert_eq!(taken.ints("exact_reads").unwrap(), [Some(4), Some(4)]);
        assert_eq!(
            taken.strs("sequence").unwrap()[0].as_deref(),
            Some("GATTACA")
        );
    }
}
