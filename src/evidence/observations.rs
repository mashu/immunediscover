//! Building observations from a table: one per sequence and well.
//!
//! Two kinds of table are read. The cluster table of `discover alleles`
//! (the working table of a run, or the written `*.unfiltered.tsv.gz`)
//! holds one row per flank version of a sequence, and the reads of the
//! versions add up ([`from_clusters`]). A table of found sequences
//! repeats the reads of a sequence on every row of it
//! ([`Observations`], [`Reads::Repeated`]). Wells, donors and the name of
//! a sequence are settled in one place for both.

use std::collections::HashMap;
use std::path::Path;

use super::{Evidence, Observation, Wells};
use crate::error::Result;
use crate::frame::Frame;
use crate::io::tsv::{read_table, ReadOptions};
use crate::seq::gene_of;

/// How a well is keyed: by its well and the case (the donor) it holds.
/// Two wells with the same case hold the same donor.
pub type Donor = (String, String);

/// How a cluster table names the nearest database allele, the sequence
/// and its distance from that allele.
#[derive(Debug, Clone, Copy)]
pub struct ClusterColumns<'a> {
    pub nearest: &'a str,
    pub sequence: &'a str,
    pub distance: &'a str,
}

/// The names `discover alleles` works with before its table is written.
pub const WORKING: ClusterColumns<'static> = ClusterColumns {
    nearest: "sseqid",
    sequence: "aln_qseq",
    distance: "aln_mismatch",
};

/// A column as text, a missing cell as empty text.
pub fn text_of(table: &Frame, name: &str) -> Result<Vec<String>> {
    Ok(table
        .column(name)?
        .iter()
        .map(|v| {
            if v.is_missing() {
                String::new()
            } else {
                v.text()
            }
        })
        .collect())
}

/// What the rows of one sequence in one well say about its reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reads {
    /// Every row holds the reads of one flank version: they add up.
    OfVersion,
    /// Every row repeats the reads of the sequence: the largest stands.
    Repeated,
}

/// One row of a table, as an observation takes it.
#[derive(Debug, Clone, Copy)]
pub struct Row<'a> {
    pub well: &'a str,
    pub case: &'a str,
    pub gene: &'a str,
    /// The database allele the row names the sequence after.
    pub nearest: &'a str,
    pub sequence: &'a str,
    /// Reads of the sequence, as [`Reads`] says.
    pub reads: u64,
    /// Reads of the flank version of the row, and their share.
    pub full_count: u64,
    pub full_ratio: f64,
    pub ratio: f64,
    /// Differences from `nearest`.
    pub db_distance: u64,
}

/// The observations of a table in the making: rows go in one by one.
pub struct Observations<'a> {
    reads: Reads,
    wells: HashMap<(&'a str, &'a str), usize>,
    donors: Vec<Donor>,
    index: HashMap<(usize, &'a str), usize>,
    observations: Vec<Observation>,
    /// Per observation: its reads under every name (allele and gene).
    reads_by_name: Vec<HashMap<(&'a str, &'a str), u64>>,
}

impl<'a> Observations<'a> {
    pub fn new(reads: Reads) -> Self {
        Observations {
            reads,
            wells: HashMap::new(),
            donors: Vec::new(),
            index: HashMap::new(),
            observations: Vec::new(),
            reads_by_name: Vec::new(),
        }
    }

    /// Take one row. A row without a sequence is left out.
    pub fn add(&mut self, row: Row<'a>) {
        if row.sequence.is_empty() {
            return;
        }
        let well = *self.wells.entry((row.well, row.case)).or_insert_with(|| {
            self.donors
                .push((row.well.to_string(), row.case.to_string()));
            self.donors.len() - 1
        });
        let i = *self.index.entry((well, row.sequence)).or_insert_with(|| {
            self.observations.push(Observation {
                well,
                gene: String::new(),
                nearest: String::new(),
                sequence: row.sequence.to_string(),
                count: 0,
                best_full_count: 0,
                best_full_ratio: 0.0,
                ratio: 0.0,
                db_distance: row.db_distance,
                evidence: Evidence::default(),
            });
            self.reads_by_name.push(HashMap::new());
            self.observations.len() - 1
        });
        let o = &mut self.observations[i];
        let under_name = self.reads_by_name[i]
            .entry((row.nearest, row.gene))
            .or_insert(0);
        match self.reads {
            Reads::OfVersion => {
                o.count += row.reads;
                *under_name += row.reads;
            }
            Reads::Repeated => {
                o.count = o.count.max(row.reads);
                *under_name = (*under_name).max(row.reads);
            }
        }
        o.best_full_count = o.best_full_count.max(row.full_count);
        o.best_full_ratio = o.best_full_ratio.max(row.full_ratio);
        o.ratio = o.ratio.max(row.ratio);
        o.db_distance = o.db_distance.min(row.db_distance);
    }

    /// The observations, and well and case of every well in the order of
    /// the well numbers of the observations.
    ///
    /// A sequence has one name, and so one gene, on the whole plate: the
    /// one under which it has the most reads, the first by name among
    /// equals. Named well by well, a sequence two genes share would move
    /// between them and put its reads into a different gene's total in
    /// every well. A table of one run names a sequence once; an older
    /// one, or one put together from several runs, may not.
    pub fn finish(mut self) -> (Vec<Observation>, Vec<Donor>) {
        let mut on_plate: HashMap<&str, HashMap<(&str, &str), u64>> = HashMap::new();
        for (o, by_name) in self.observations.iter().zip(&self.reads_by_name) {
            let of_sequence = on_plate.entry(o.sequence.as_str()).or_default();
            for (name, reads) in by_name {
                *of_sequence.entry(*name).or_insert(0) += reads;
            }
        }
        let named: Vec<Option<(String, String)>> = self
            .observations
            .iter()
            .map(|o| {
                on_plate
                    .get(o.sequence.as_str())?
                    .iter()
                    .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
                    .map(|((nearest, gene), _)| (nearest.to_string(), gene.to_string()))
            })
            .collect();
        for (o, named) in self.observations.iter_mut().zip(named) {
            if let Some((nearest, gene)) = named {
                o.nearest = nearest;
                o.gene = gene;
            }
        }
        (self.observations, self.donors)
    }
}

/// Read a written cluster table (the `*.unfiltered.tsv.gz` of `discover
/// alleles`), whose columns are named as `columns` says, and collapse it
/// to one observation per sequence and well. Returns the observations
/// and the wells with their donors.
pub fn read_clusters(
    path: &Path,
    columns: &ClusterColumns<'_>,
) -> Result<(Vec<Observation>, Wells)> {
    let options = ["well", "case", columns.nearest, columns.sequence]
        .iter()
        .fold(ReadOptions::tsv(), |options, column| {
            options.text_column(column)
        });
    from_clusters(&read_table(path, &options)?, columns)
}

/// Collapse clusters (one row per extension variant) to one observation
/// per trimmed sequence and well. Clusters whose trimming failed carry no
/// sequence and are left out.
pub fn from_clusters(
    clusters: &Frame,
    columns: &ClusterColumns<'_>,
) -> Result<(Vec<Observation>, Wells)> {
    let (observations, keys) = from_clusters_with_donors(clusters, columns)?;
    Ok((observations, Wells::of(&keys)))
}

/// As [`from_clusters`], with the well and case of every well, in the
/// order of the well numbers of the observations.
pub fn from_clusters_with_donors(
    clusters: &Frame,
    columns: &ClusterColumns<'_>,
) -> Result<(Vec<Observation>, Vec<Donor>)> {
    let (wells, cases, hits, sequences) = (
        text_of(clusters, "well")?,
        text_of(clusters, "case")?,
        text_of(clusters, columns.nearest)?,
        text_of(clusters, columns.sequence)?,
    );
    let full_counts = clusters.ints("full_count")?;
    let distances = clusters.ints(columns.distance)?;
    let full_ratios = clusters.floats("full_ratio")?;
    let ratios = clusters.floats("ratio")?;
    let mut observations = Observations::new(Reads::OfVersion);
    for row in 0..clusters.nrows() {
        let full = full_counts[row].unwrap_or(0).max(0) as u64;
        observations.add(Row {
            well: &wells[row],
            case: &cases[row],
            gene: gene_of(&hits[row]),
            nearest: &hits[row],
            sequence: &sequences[row],
            reads: full,
            full_count: full,
            full_ratio: full_ratios[row].unwrap_or(0.0),
            ratio: ratios[row].unwrap_or(0.0),
            db_distance: distances[row].unwrap_or(0).max(0) as u64,
        });
    }
    Ok(observations.finish())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::Column;

    #[test]
    fn variants_collapse_to_one_observation_per_sequence_and_well() {
        let clusters = Frame::from_columns([
            ("well", Column::from_ints([1, 1, 1, 2, 1])),
            ("case", Column::from_strings(["D1", "D1", "D1", "D2", "D1"])),
            (
                "sseqid",
                Column::from_strings(["A*01", "A*01", "A*02", "A*01", "A*01"]),
            ),
            ("full_count", Column::from_ints([7, 3, 5, 4, 9])),
            ("full_ratio", Column::from_floats([1.0, 0.4, 0.7, 1.0, 1.0])),
            ("ratio", Column::from_floats([1.0, 1.0, 0.5, 1.0, 0.9])),
            (
                "aln_qseq",
                Column::from_strings(["ACGT", "ACGT", "ACGT", "ACGT", ""]),
            ),
            ("aln_mismatch", Column::from_ints([0, 0, 1, 0, -1])),
        ])
        .unwrap();
        let (observations, wells) = from_clusters(&clusters, &WORKING).unwrap();
        assert_eq!((wells.len(), wells.donors()), (2, 2));
        assert_eq!(observations.len(), 2); // the failed cluster is left out
        let first = &observations[0];
        assert_eq!((first.count, first.best_full_count), (15, 7));
        assert_eq!(first.nearest, "A*01"); // 10 reads under A*01, 5 under A*02
        assert_eq!(first.gene, "A");
        assert!(first.is_database_allele());
        assert_eq!(observations[1].count, 4);
    }

    #[test]
    fn a_sequence_keeps_one_gene_on_the_whole_plate() {
        // Donor 2 has the sequence under gene B, donors 1 and 3 under gene
        // A, with more reads altogether.
        let clusters = Frame::from_columns([
            ("well", Column::from_ints([1, 2, 3])),
            ("case", Column::from_strings(["D1", "D2", "D3"])),
            ("sseqid", Column::from_strings(["A*01", "B*01", "A*01"])),
            ("full_count", Column::from_ints([6, 8, 5])),
            ("full_ratio", Column::from_floats([1.0, 1.0, 1.0])),
            ("ratio", Column::from_floats([1.0, 1.0, 1.0])),
            ("aln_qseq", Column::from_strings(["ACGT", "ACGT", "ACGT"])),
            ("aln_mismatch", Column::from_ints([1, 1, 1])),
        ])
        .unwrap();
        let (observations, _) = from_clusters(&clusters, &WORKING).unwrap();
        assert!(observations
            .iter()
            .all(|o| o.gene == "A" && o.nearest == "A*01"));
    }
}
