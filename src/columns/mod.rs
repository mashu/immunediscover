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
//!    `flank_index`), [`plate`] (the sequence among the other sequences
//!    and donors of the plate) and [`evidence`] (copies, carriers, how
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
pub mod plate;
pub mod read_quality;

use crate::error::Result;
use crate::frame::Frame;

pub const WELL: &str = "well";
pub const CASE: &str = "case";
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

/// The identity columns, in table order. A table has those that apply.
pub const IDENTITY: [&str; 8] = [
    WELL,
    CASE,
    GENE,
    ALLELE_NAME,
    NEAREST_ALLELE,
    SEQUENCE,
    DB_DISTANCE,
    DB_DIFFERENCES,
];

/// The table in the order every table of sequences has: identity, counts,
/// the columns of the command (in the order the command made them),
/// plate, evidence, read quality.
pub fn arranged(frame: &Frame) -> Result<Frame> {
    let first: Vec<&str> = IDENTITY
        .iter()
        .chain(&counts::COLUMNS)
        .copied()
        .filter(|name| frame.has_column(name))
        .collect();
    let last: Vec<&str> = plate::COLUMNS
        .iter()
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

/// Add [`DB_DIFFERENCES`] to a table that has [`NEAREST_ALLELE`],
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
    for ((name, bases), distance) in names.iter().zip(sequences.iter()).zip(distances) {
        let known = (!name.is_missing())
            .then(|| name.julia_string())
            .and_then(|name| alleles.get(name.as_str()).copied());
        let (Some(known), Some(distance), false) = (known, distance, bases.is_missing()) else {
            texts.push(None);
            continue;
        };
        if distance < 0 {
            texts.push(None);
            continue;
        }
        let found = crate::distance::differences(known.as_bytes(), bases.julia_string().as_bytes());
        let listed: usize = found.iter().map(crate::distance::Difference::bases).sum();
        if listed as i64 != distance {
            contradicted += 1;
        }
        let text: Vec<String> = found.iter().map(ToString::to_string).collect();
        texts.push((!text.is_empty()).then(|| text.join(";")));
    }
    let column = crate::frame::Column::Str(texts);
    if table.has_column(DB_DIFFERENCES) {
        table.set_column(DB_DIFFERENCES, column)?;
    } else {
        table.push_column(DB_DIFFERENCES, column)?;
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
