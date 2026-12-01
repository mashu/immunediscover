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

use rayon::prelude::*;

use super::assign::add_full_ratio;
use crate::error::Result;
use crate::frame::{Column, Frame};

/// Row-level working columns, replaced by allele-level ones of the same
/// names once the counts per allele are known.
pub const ABSORBED: &str = "absorbed";
pub const SATELLITES: &str = "satellites";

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

/// For the groups of one donor and gene (`sequence`, reads): which group
/// each is taken into, if any, and by which difference.
pub fn satellites(groups: &[(&str, i64)], max_share: f64) -> Vec<Option<(usize, Difference)>> {
    let mut order: Vec<usize> = (0..groups.len()).collect();
    order.sort_by(|&a, &b| {
        groups[b]
            .1
            .cmp(&groups[a].1)
            .then(groups[a].0.cmp(groups[b].0))
    });
    let mut taken: Vec<Option<(usize, Difference)>> = vec![None; groups.len()];
    for (rank, &small) in order.iter().enumerate() {
        let (sequence, reads) = groups[small];
        for &large in &order[..rank] {
            let (centre, centre_reads) = groups[large];
            if centre_reads <= reads {
                break;
            }
            // A hair more, so that a share that is met exactly counts as met.
            let allowed = (max_share * centre_reads as f64 + 1e-9).max(1.0);
            if reads as f64 > allowed {
                // Every group further down has fewer reads still.
                break;
            }
            if taken[large].is_some() || centre.len().abs_diff(sequence.len()) > 1 {
                continue;
            }
            if let Some(difference) = one_difference(centre.as_bytes(), sequence.as_bytes()) {
                taken[small] = Some((large, difference));
                break;
            }
        }
    }
    taken
}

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
/// [`ABSORBED`] (reads received) and [`SATELLITES`] (groups received)
/// are added.
///
/// Returns the table of what was taken in, one row per group: donor,
/// gene, the receiving sequence, the read sequence, its reads and the
/// difference.
pub fn absorb_errors(clusters: &mut Frame, settings: &AbsorbSettings) -> Result<Frame> {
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
    let per_group: Vec<Vec<(usize, usize, Difference)>> = groups
        .iter()
        .collect::<Vec<_>>()
        .par_iter()
        .map(|rows| {
            let items: Vec<(&str, i64)> = rows
                .iter()
                .map(|&r| (segments[r].as_str(), reads[r]))
                .collect();
            satellites(&items, settings.max_share)
                .into_iter()
                .enumerate()
                .filter_map(|(small, to)| to.map(|(large, d)| (rows[small], rows[large], d)))
                .collect()
        })
        .collect();

    let mut full_count = reads.clone();
    let mut received = vec![0i64; reads.len()];
    let mut received_groups = vec![0i64; reads.len()];
    let mut keep = vec![true; reads.len()];
    let mut taken: Vec<(usize, usize, Difference)> = per_group.into_iter().flatten().collect();
    taken.sort_by_key(|a| (a.1, a.2.position, a.0));
    for (small, large, _) in &taken {
        full_count[*large] += reads[*small];
        received[*large] += reads[*small];
        received_groups[*large] += 1;
        keep[*small] = false;
    }

    let in_core = |&(_, large, ref difference): &(usize, usize, Difference)| -> Option<i64> {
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
    clusters.set_column(ABSORBED, Column::from_ints(received))?;
    clusters.set_column(SATELLITES, Column::from_ints(received_groups))?;
    *clusters = clusters.filter(&keep);
    add_full_ratio(clusters)?;
    Ok(absorbed)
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

    #[test]
    fn single_reads_one_difference_away_go_to_the_sequence_they_come_from() {
        // An allele with 4 reads and three reads with one error each; a
        // read two differences away stays.
        let groups = [
            ("GATTACAGATTACA", 4),
            ("GATTACAGATTACC", 1),
            ("GTTTACAGATTACA", 1),
            ("GATTACAGATACA", 1),
            ("GTTTACAGATTACC", 1),
        ];
        let taken = satellites(&groups, 0.01);
        assert_eq!(
            taken
                .iter()
                .map(|t| t.as_ref().map(|t| t.0))
                .collect::<Vec<_>>(),
            [None, Some(0), Some(0), Some(0), None]
        );
        assert_eq!(taken[3].as_ref().unwrap().1.change, "-T");
    }

    #[test]
    fn a_second_allele_one_base_away_stays() {
        // 300 reads of one allele, 150 of another one base away, and a
        // sequence with 4 reads (more than 1% of 300): none is taken in.
        // 3 reads are 1% of 300 and go to it.
        let groups = [
            ("GATTACAGATTACA", 300),
            ("GATTACAGATTACC", 150),
            ("GATTACAGATTACG", 4),
            ("GATTACAGATTACT", 3),
        ];
        let taken: Vec<Option<usize>> = satellites(&groups, 0.01)
            .into_iter()
            .map(|t| t.map(|t| t.0))
            .collect();
        assert_eq!(taken, [None, None, None, Some(0)]);
        // With a larger share the sequence with 4 reads goes as well.
        let taken: Vec<Option<usize>> = satellites(&groups, 0.02)
            .into_iter()
            .map(|t| t.map(|t| t.0))
            .collect();
        assert_eq!(taken, [None, None, Some(0), Some(0)]);
    }

    #[test]
    fn the_most_abundant_sequence_takes_a_read_and_nothing_is_passed_on() {
        // The single read is one base from both alleles: the larger takes it.
        let groups = [("AAAAT", 40), ("AAAAC", 10), ("AAAAG", 1)];
        let taken = satellites(&groups, 0.01);
        assert_eq!(taken[2].as_ref().map(|t| t.0), Some(0));
        // B is taken into A; C is one base from B but two from A and stays.
        let groups = [("AAAAAA", 500), ("AAAAAC", 2), ("AAAACC", 1)];
        let taken: Vec<Option<usize>> = satellites(&groups, 0.01)
            .into_iter()
            .map(|t| t.map(|t| t.0))
            .collect();
        assert_eq!(taken, [None, Some(0), None]);
        // Equal counts never take each other in.
        let groups = [("AAAAT", 1), ("AAAAC", 1)];
        assert!(satellites(&groups, 0.01).iter().all(Option::is_none));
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
        let taken = absorb_errors(&mut clusters, &AbsorbSettings { max_share: 0.01 }).unwrap();
        // The two reads of D1 went to the allele; D2 is as it was.
        assert_eq!(clusters.nrows(), 2);
        assert_eq!(clusters.ints("full_count").unwrap(), [Some(6), Some(1)]);
        assert_eq!(clusters.ints(ABSORBED).unwrap(), [Some(2), Some(0)]);
        assert_eq!(clusters.ints(SATELLITES).unwrap(), [Some(2), Some(0)]);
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
