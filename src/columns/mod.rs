//! The columns of the tables of sequences, and the one place where the
//! shared ones are computed.
//!
//! Every command that reports sequences per donor (`search exact`,
//! `search heptamer`, `discover alleles`, `discover dgenes`) writes a
//! table built from four kinds of columns:
//!
//! 1. **Identity**: what the row is ([`IDENTITY`]). The same names with
//!    the same meaning in every table.
//! 2. **Shared statistics**: computed here, in one way, wherever a table
//!    holds reads of a sequence in a donor:
//!    [`counts`] (`count`, `ratio`, `full_count`, `full_ratio`,
//!    `flank_index`), [`flank_versions`] (which reads are one version of
//!    the bases next to a sequence), [`plate`] (the sequence among the other sequences
//!    and donors of the plate), [`spill`] (whether a donor may hold
//!    reads of another well) and [`evidence`] (copies, carriers, how
//!    likely an artifact is).
//! 3. **Propagated**: carried along from the reads ([`read_quality`]).
//! 4. **Command-specific**: what only one method can say (recombination
//!    signals, what a model makes of a read, details of an alignment). These
//!    stay in the command.
//!
//! A command computes its table with whatever working names suit it and
//! hands it to [`published`], which gives the columns their public names
//! and puts them in the order every table has: identity, counts, the
//! command's own columns, plate, evidence, read quality.

pub mod counts;
pub mod evidence;
pub mod flank_versions;
pub mod plate;
pub mod read_quality;
pub mod spill;

use crate::error::Result;
use crate::frame::Frame;

pub const WELL: &str = "well";
/// The donor. Text in every table ([`DONOR_COLUMN`](crate::io::tsv::DONOR_COLUMN)).
pub const CASE: &str = crate::io::tsv::DONOR_COLUMN;
pub const GENE: &str = "gene";
/// Name of the sequence: the name of the database allele it is, or the
/// name of the nearest one followed by `_S` and digits that stand for the
/// sequence.
pub const ALLELE_NAME: &str = "allele_name";
/// The nearest allele of the database.
pub const NEAREST_ALLELE: &str = "nearest_allele";
/// The sequence itself, without what surrounds it in the reads.
pub const SEQUENCE: &str = "sequence";
/// Differences between the sequence and [`NEAREST_ALLELE`]; 0 for a
/// sequence that is in the database.
pub const DB_DISTANCE: &str = "db_distance";

/// Where the sequence differs from [`NEAREST_ALLELE`], by position in
/// that allele: the bases [`DB_DISTANCE`] counts, written as variants are
/// in the literature (`152C>T;160delA`). Empty for a sequence that is in
/// the database.
pub const DB_DIFFERENCES: &str = "db_differences";

/// Where the sequence differs from the allele that [`NEAREST_ALLELE`] is
/// named after, written as [`DB_DIFFERENCES`]: for a nearest allele
/// `IGHV1-2*02_S1234`, one that was itself found, the differences from
/// `IGHV1-2*02`. Empty when the nearest allele is named after no other, or
/// when that other is not among the alleles the command was given.
pub const NAMED_AFTER_DIFFERENCES: &str = "named_after_differences";

/// The identity columns, in table order. A table has those that apply.
pub const IDENTITY: [&str; 9] = [
    WELL,
    CASE,
    GENE,
    ALLELE_NAME,
    NEAREST_ALLELE,
    SEQUENCE,
    DB_DISTANCE,
    DB_DIFFERENCES,
    NAMED_AFTER_DIFFERENCES,
];

/// The table in the order every table of sequences has: identity, counts,
/// the columns of the command (in the order the command made them),
/// plate, reads of another well, evidence, read quality.
pub fn arranged(frame: &Frame) -> Result<Frame> {
    let first: Vec<&str> = IDENTITY
        .iter()
        .chain(&counts::COLUMNS)
        .copied()
        .filter(|name| frame.has_column(name))
        .collect();
    let last: Vec<&str> = plate::COLUMNS
        .iter()
        .chain(&spill::COLUMNS)
        .chain(&evidence::COLUMNS)
        .chain(&read_quality::READ_ERROR_COLUMNS)
        .copied()
        .collect();
    let mut order = first.clone();
    order.extend(
        frame
            .names()
            .iter()
            .map(String::as_str)
            .filter(|name| !first.contains(name) && !last.contains(name)),
    );
    order.extend(last.iter().filter(|name| frame.has_column(name)));
    frame.select(&order)
}

/// A working table as it is written: `renames` gives working names their
/// public ones, `dropped` are working columns that are not written, and
/// the columns are [`arranged`].
pub fn published(frame: &Frame, renames: &[(&str, &str)], dropped: &[&str]) -> Result<Frame> {
    let kept: Vec<&str> = frame
        .names()
        .iter()
        .map(String::as_str)
        .filter(|name| !dropped.contains(name))
        .collect();
    let mut table = frame.select(&kept)?;
    for (from, to) in renames {
        if table.has_column(from) {
            table.rename(from, *to)?;
        }
    }
    arranged(&table)
}

/// Add [`DB_DIFFERENCES`] and [`NAMED_AFTER_DIFFERENCES`] to a table that has [`NEAREST_ALLELE`],
/// [`SEQUENCE`] and [`DB_DISTANCE`] under the names `nearest`, `sequence`
/// and `distance`; `alleles` gives the sequence of an allele by its name.
/// A row without a distance, or whose allele is not known, gets none.
///
/// The differences are those of [`crate::distance::differences`], whose
/// bases are as many as the Levenshtein distance. Where the distance of
/// a row is another number the table contradicts itself; that is a fault
/// of the program, and a warning says so.
pub fn add_differences(
    table: &mut Frame,
    alleles: &[(&str, &str)],
    (nearest, sequence, distance): (&str, &str, &str),
) -> Result<()> {
    // An allele is known by its whole name and by the first word of it.
    let mut by_name: std::collections::HashMap<&str, &str> = std::collections::HashMap::new();
    for (name, bases) in alleles {
        by_name.entry(name).or_insert(bases);
        if let Some(word) = name.split_whitespace().next() {
            by_name.entry(word).or_insert(bases);
        }
    }
    let alleles = &by_name;
    let names = table.column(nearest)?.clone();
    let sequences = table.column(sequence)?.clone();
    let distances = table.ints(distance)?.to_vec();
    let mut contradicted = 0;
    let mut texts: Vec<Option<String>> = Vec::with_capacity(distances.len());
    let mut from_named: Vec<Option<String>> = Vec::with_capacity(distances.len());
    // The differences of a sequence from the allele its nearest allele is
    // named after, when that is another allele and it is known.
    let from_the_named = |nearest: &str, bases: &str| -> Option<String> {
        let word = nearest.split_whitespace().next()?;
        let named = crate::seq::named_after(word);
        let known = alleles.get(named).filter(|_| named != word)?;
        let text = crate::distance::differences_text(known.as_bytes(), bases.as_bytes());
        (!text.is_empty()).then_some(text)
    };
    for ((name, bases), distance) in names.iter().zip(sequences.iter()).zip(distances) {
        let known = (!name.is_missing())
            .then(|| name.text())
            .and_then(|name| alleles.get(name.as_str()).copied());
        let (Some(known), Some(distance), false) = (known, distance, bases.is_missing()) else {
            texts.push(None);
            from_named.push(None);
            continue;
        };
        if distance < 0 {
            texts.push(None);
            from_named.push(None);
            continue;
        }
        let bases = bases.text();
        from_named.push(from_the_named(&name.text(), &bases));
        let found = crate::distance::differences(known.as_bytes(), bases.as_bytes());
        let listed: usize = found.iter().map(crate::distance::Difference::bases).sum();
        if listed as i64 != distance {
            contradicted += 1;
        }
        let text: Vec<String> = found.iter().map(ToString::to_string).collect();
        texts.push((!text.is_empty()).then(|| text.join(";")));
    }
    for (name, values) in [
        (DB_DIFFERENCES, texts),
        (NAMED_AFTER_DIFFERENCES, from_named),
    ] {
        let column = crate::frame::Column::Str(values);
        if table.has_column(name) {
            table.set_column(name, column)?;
        } else {
            table.push_column(name, column)?;
        }
    }
    if contradicted > 0 {
        crate::warn!(
            "In {contradicted} rows {DB_DIFFERENCES} lists another number of bases than {DB_DISTANCE} counts. This is a fault of the program: please report it"
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::Column;

    fn table(names: &[&str]) -> Frame {
        Frame::from_columns(names.iter().map(|name| (*name, Column::from_ints([1])))).unwrap()
    }

    #[test]
    fn every_table_has_its_columns_in_the_same_order() {
        let working = table(&[
            "expected_errors_mean",
            "copies",
            "signal_log_odds",
            "ratio",
            "case",
            "gene_count",
            "sequence",
            "count",
            "well",
            "heptamer",
            "allele_name",
        ]);
        assert_eq!(
            arranged(&working).unwrap().names(),
            [
                "well",
                "case",
                "allele_name",
                "sequence",
                "count",
                "ratio",
                "signal_log_odds",
                "heptamer",
                "gene_count",
                "copies",
                "expected_errors_mean",
            ]
        );
    }

    #[test]
    fn differences_from_the_nearest_allele_and_from_the_one_it_is_named_after() {
        let alleles = [
            ("IGHV1-2*02 the allele of the database", "ACGTACGTAC"),
            ("IGHV1-2*02_S0001", "ACGTTCGTAC"),
            ("IGHV3-3*01_S0002", "GGGGCCCC"),
        ];
        let text = |values: &[&str]| Column::from_strings(values.iter().copied());
        let mut table = Frame::from_columns([
            (
                "nearest",
                text(&[
                    "IGHV1-2*02",
                    "IGHV1-2*02",
                    "IGHV1-2*02_S0001",
                    "IGHV3-3*01_S0002",
                    "IGHV9-9*01",
                    "IGHV1-2*02",
                ]),
            ),
            (
                "bases",
                text(&[
                    "ACGTACGTAC",
                    "ACGTACGTAG",
                    "ACGTTCGTAG",
                    "GGGGCCCA",
                    "ACGT",
                    "ACGTACGTAC",
                ]),
            ),
            (
                "distance",
                Column::Int(vec![Some(0), Some(1), Some(1), Some(1), Some(2), Some(-1)]),
            ),
        ])
        .unwrap();
        add_differences(&mut table, &alleles, ("nearest", "bases", "distance")).unwrap();
        let cells = |name: &str| -> Vec<String> {
            table
                .column(name)
                .unwrap()
                .iter()
                .map(|v| {
                    if v.is_missing() {
                        String::new()
                    } else {
                        v.text()
                    }
                })
                .collect()
        };
        // In the database; one base from it; one base from a found allele;
        // an allele named after one that was not given; an allele that is
        // not known; a row whose flanks could not be cut off.
        assert_eq!(
            cells(DB_DIFFERENCES),
            ["", "10C>G", "10C>G", "8C>A", "", ""]
        );
        // Only the third has a nearest allele named after another that is
        // known: from that one it differs at two bases.
        assert_eq!(
            cells(NAMED_AFTER_DIFFERENCES),
            ["", "", "5A>T;10C>G", "", "", ""]
        );
    }

    #[test]
    fn working_names_become_public_ones() {
        let working = table(&["case", "sseqid", "scratch", "aln_qseq", "well"]);
        let written = published(
            &working,
            &[
                ("sseqid", NEAREST_ALLELE),
                ("aln_qseq", SEQUENCE),
                ("absent", "never"),
            ],
            &["scratch"],
        )
        .unwrap();
        assert_eq!(
            written.names(),
            ["well", "case", "nearest_allele", "sequence"]
        );
    }
}
