//! `search nearest`: the nearest database sequence of every read.
//!
//! Reads come from a FASTA file or from the table written by
//! `preprocess demultiplex`; the database is a FASTA file of alleles.
//! Every read is compared with the database in both orientations
//! ([`crate::align::search`]) and its best match is written as one row.
//!
//! A match that chance alone could give is no match
//! ([`crate::align::chance`]): a sequence of fewer than 15 bases is not
//! searched and is named in a warning, and a short sequence matches only
//! with as few differences as chance does not produce.

use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};

use crate::align::gotoh::Scoring;
use crate::align::search::{Database, Hit, Hits, Settings};
use crate::error::{Error, Result};
use crate::io::compress;
use crate::io::fasta::{note_names_by_field, read_fasta, read_work_fasta, FastaRecord};
use crate::io::inputs::{self, Input};
use crate::io::tsv::{read_table, ReadOptions};
use crate::logging::{some_of, with_thousands};
use crate::seq::demux::{check_complete, repeated_message, MetReads};
use crate::{info, warn};

/// Layout of the output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    /// Named columns, one row per matched read.
    Table,
    /// The twelve columns of `blastn -outfmt 6`, without a header.
    Blast,
}

/// Parameters of the `search nearest` command.
#[derive(Debug, Clone)]
pub struct NearestParams {
    /// Reads: FASTA, or a table with the columns `name` and
    /// `genomic_sequence`.
    pub reads: PathBuf,
    /// Database sequences (FASTA).
    pub database: PathBuf,
    pub output: PathBuf,
    pub format: OutputFormat,
    pub settings: Settings,
}

/// Columns of the table format, after `well` and `donor` when the reads
/// come from a demultiplexed table.
pub const COLUMNS: [&str; 18] = [
    "read",
    "allele",
    "strand",
    "identity",
    "differences",
    "mismatches",
    "gap_bases",
    "gaps",
    "score",
    "read_start",
    "read_end",
    "read_length",
    "allele_start",
    "allele_end",
    "allele_length",
    "coverage",
    "cigar",
    "sequence",
];

/// Statistical parameters of gapped `blastn` alignments with the default
/// scores (match 2, mismatch -3, gap 5 + 2 per base), as printed by BLAST.
const LAMBDA: f64 = 0.625;
const K: f64 = 0.41;

/// BLAST's bit score of a raw score.
pub fn bit_score(score: i32) -> f64 {
    (LAMBDA * f64::from(score) - K.ln()) / std::f64::consts::LN_2
}

/// Expected number of chance alignments with at least this score between
/// a read and a database of the given sizes. BLAST shortens both lengths
/// a little before multiplying; this value is therefore slightly larger.
pub fn e_value(score: i32, read_length: usize, database_length: usize) -> f64 {
    K * read_length as f64 * database_length as f64 * (-LAMBDA * f64::from(score)).exp()
}

/// The reads of an input file.
#[derive(Debug, Default)]
pub struct Reads {
    pub names: Vec<String>,
    pub sequences: Vec<String>,
    /// Donor of every read (`well`, `donor`), for a demultiplexed table.
    pub donors: Option<Vec<(String, String)>>,
}

/// Read a FASTA file or a demultiplexed table; which one is decided by
/// the first character of the content.
pub fn read_reads(path: &Path) -> Result<Reads> {
    let mut reader = compress::open_maybe_gzip(path)?;
    let is_fasta = reader
        .fill_buf()
        .map_err(|e| Error::io(path, e))?
        .iter()
        .find(|b| !b.is_ascii_whitespace())
        .is_some_and(|&b| b == b'>');
    drop(reader);
    if is_fasta {
        // Sequences given as FASTA are named as the alleles of a
        // database are, so that one file has the same names wherever
        // it is given.
        let records = read_fasta(path)?;
        note_names_by_field(path, &records);
        return Ok(Reads {
            names: records
                .iter()
                .map(|r| r.allele_name().to_string())
                .collect(),
            sequences: records.into_iter().map(|r| r.sequence).collect(),
            donors: None,
        });
    }
    let options = ReadOptions::tsv()
        .text_column("well")
        .text_column("donor")
        .text_column("name")
        .text_column("genomic_sequence");
    let mut table = read_table(path, &options)?;
    for column in ["name", "genomic_sequence"] {
        if !table.has_column(column) {
            return Err(Error::invalid(format!(
                "{} is neither a FASTA file nor a table of reads: column '{column}' is missing",
                path.display()
            )));
        }
    }
    // A read has a name and bases, and counts once: a row that repeats
    // an earlier row is the same read, and two reads under one name are
    // refused, as in every command.
    let with_donors = table.has_column("well") && table.has_column_as_named_now("donor")?;
    let cells = |column: &str| -> Result<&[Option<String>]> { table.strs(column) };
    let (names, bases) = (cells("name")?, cells("genomic_sequence")?);
    let nothing: Vec<Option<String>> = vec![Some("-".to_string()); names.len()];
    let (wells, donors) = if with_donors {
        (cells("well")?, cells("donor")?)
    } else {
        (nothing.as_slice(), nothing.as_slice())
    };
    check_complete(path, 0, [wells, donors, names, bases])?;
    let again = MetReads::default().meet_rows(path, 0, [wells, donors, names, bases])?;
    let first_of_name: Vec<usize> = (0..again.len()).filter(|&row| !again[row]).collect();
    if first_of_name.len() < table.nrows() {
        let rows = table.nrows();
        warn!(
            "{}",
            repeated_message(path, rows - first_of_name.len(), rows)
        );
        table = table.take(&first_of_name);
    }
    let text = |name: &str| table.texts(name);
    let donors = if with_donors {
        Some(text("well")?.into_iter().zip(text("donor")?).collect())
    } else {
        None
    };
    Ok(Reads {
        names: text("name")?,
        sequences: text("genomic_sequence")?,
        donors,
    })
}

/// Load a FASTA file as a search database; sequences are named as the
/// alleles of a database are ([`crate::io::fasta::allele_name_of`]).
pub fn load_database(path: &Path) -> Result<Database> {
    database_of(path, read_fasta(path)?)
}

/// [`load_database`] for a FASTA file a run keeps in its work folder,
/// which is no input of the run.
pub fn load_work_database(path: &Path) -> Result<Database> {
    database_of(path, read_work_fasta(path)?)
}

fn database_of(path: &Path, records: Vec<FastaRecord>) -> Result<Database> {
    note_names_by_field(path, &records);
    Database::new(
        records
            .iter()
            .map(|r| (r.allele_name().to_string(), r.sequence.as_str())),
    )
    .map_err(|e| Error::invalid(format!("{}: {e}", path.display())))
}

/// The values of one row of the table format, in the order of [`COLUMNS`].
fn table_row(name: &str, read: &str, hit: &Hit, database: &Database) -> Vec<String> {
    let subject = database.subject(hit.subject);
    let (start, end) = hit.read_range();
    let path = &hit.path;
    vec![
        name.to_string(),
        subject.name.clone(),
        if hit.minus_strand { "-" } else { "+" }.to_string(),
        format!("{:.4}", hit.identity()),
        path.differences().to_string(),
        path.mismatches().to_string(),
        path.gap_bases().to_string(),
        path.gap_openings().to_string(),
        path.score.to_string(),
        (start + 1).to_string(),
        end.to_string(),
        hit.read_length.to_string(),
        (path.subject_start + 1).to_string(),
        path.subject_end.to_string(),
        subject.sequence.len().to_string(),
        format!(
            "{:.4}",
            hit.subject_span() as f64 / subject.sequence.len() as f64
        ),
        path.cigar(),
        hit.segment(read),
    ]
}

/// The values of one row of the BLAST format.
fn blast_row(name: &str, hit: &Hit, database: &Database, database_length: usize) -> Vec<String> {
    let subject = database.subject(hit.subject);
    let (start, end) = hit.read_range();
    let path = &hit.path;
    // On the other strand BLAST counts the subject positions downwards.
    let (subject_start, subject_end) = if hit.minus_strand {
        (path.subject_end, path.subject_start + 1)
    } else {
        (path.subject_start + 1, path.subject_end)
    };
    vec![
        name.to_string(),
        subject.name.clone(),
        format!("{:.3}", 100.0 * hit.identity()),
        path.columns().to_string(),
        path.mismatches().to_string(),
        path.gap_openings().to_string(),
        (start + 1).to_string(),
        end.to_string(),
        subject_start.to_string(),
        subject_end.to_string(),
        format!(
            "{:.2e}",
            e_value(path.score, hit.read_length, database_length)
        ),
        format!("{:.1}", bit_score(path.score)),
    ]
}

/// Write the matches of `reads`.
fn write_hits(
    path: &Path,
    reads: &Reads,
    hits: &Hits,
    database: &Database,
    format: OutputFormat,
) -> Result<()> {
    let gzip = path.to_string_lossy().ends_with(".gz");
    let mut out = compress::create(path, gzip)?;
    let failed = |e| Error::io(path, e);
    if format == OutputFormat::Table {
        let donor_columns = reads.donors.as_ref().map(|_| "well\tdonor\t");
        writeln!(
            out,
            "{}{}",
            donor_columns.unwrap_or_default(),
            COLUMNS.join("\t")
        )
        .map_err(failed)?;
    }
    let database_length: usize = database.subjects().iter().map(|s| s.sequence.len()).sum();
    for (number, name) in reads.names.iter().enumerate() {
        let Some(hit) = hits.get(number) else {
            continue;
        };
        let row = match format {
            OutputFormat::Table => {
                if let Some(donors) = &reads.donors {
                    let (well, donor) = &donors[number];
                    write!(out, "{well}\t{donor}\t").map_err(failed)?;
                }
                table_row(name, &reads.sequences[number], hit, database)
            }
            OutputFormat::Blast => blast_row(name, hit, database, database_length),
        };
        writeln!(out, "{}", row.join("\t")).map_err(failed)?;
    }
    out.finish()
}

/// Name the sequences that no read can match, with the reason; an error
/// if none is left.
fn say_what_is_not_searched(database: &Database, path: &Path) -> Result<()> {
    const LISTED: usize = 8;
    let of = database.subjects().len();
    let unsearched = [
        (
            database.never_matched(),
            "a sequence of fewer than 15 bases lies in reads by chance, also where it has nothing to do with them",
            ". Search short sequences together with the bases around them (`discover alleles` learns them from the reads)",
        ),
        (
            database.without_words(),
            "a read is held against a sequence with which it shares stretches of ten bases, and unread bases (N) leave too few of these",
            "",
        ),
    ];
    if unsearched
        .iter()
        .map(|(left_out, ..)| left_out.len())
        .sum::<usize>()
        == of
    {
        let reasons: Vec<String> = (unsearched.iter())
            .filter(|(left_out, ..)| !left_out.is_empty())
            .map(|(_, why, instead)| format!("{why}{instead}"))
            .collect();
        return Err(Error::invalid(format!(
            "{}: none of the {of} sequences can be searched: {}",
            path.display(),
            reasons.join(". And ")
        )));
    }
    for (left_out, why, _) in unsearched {
        if left_out.is_empty() {
            continue;
        }
        warn!(
            "{} of the {of} sequences in {} {} not searched: {why}: {}",
            left_out.len(),
            path.display(),
            if left_out.len() == 1 { "is" } else { "are" },
            some_of(left_out.iter().map(|subject| subject.name.as_str()), LISTED)
        );
    }
    Ok(())
}

/// Run the command.
pub fn run(params: &NearestParams) -> Result<()> {
    let settings = &params.settings;
    if !settings.scoring.is_valid() {
        return Err(Error::invalid(
            "Scores must be: match 1 to 1000, mismatch 1 to 1000, gap opening 0 to 1000, gap extension 1 to 1000. They only weigh one alignment against another, which small numbers do as well as large ones",
        ));
    }
    if params.format == OutputFormat::Blast && settings.scoring != Scoring::default() {
        return Err(Error::settings(
            "The BLAST format holds bit scores and E-values, which are only defined for the default scores. Use the table format with other scores.",
        ));
    }
    let reads_role = "reads, as FASTA or as the table of `preprocess demultiplex`";
    let reads = if inputs::is_fasta(&params.reads) {
        Input::fasta(&params.reads, reads_role)
    } else {
        Input::table(&params.reads, reads_role).columns(&["name", "genomic_sequence"])
    };
    inputs::check(&[
        reads,
        Input::fasta(&params.database, "sequences to look for"),
    ])?;
    inputs::check_output(&params.output, &[&params.reads, &params.database])?;
    let database = load_database(&params.database)?;
    say_what_is_not_searched(&database, &params.database)?;
    let reads = read_reads(&params.reads)?;
    info!(
        "Aligning {} reads from {} to {} sequences from {} ({} groups of nearly equal sequences)",
        with_thousands(reads.sequences.len()),
        params.reads.display(),
        with_thousands(database.subjects().len()),
        params.database.display(),
        with_thousands(database.groups())
    );
    let sequences: Vec<&str> = reads.sequences.iter().map(String::as_str).collect();
    let hits = database.search(&sequences, settings);
    info!(
        "{} of {} reads matched an allele ({} distinct read sequences)",
        with_thousands(hits.matched()),
        with_thousands(hits.len()),
        with_thousands(hits.distinct())
    );
    write_hits(&params.output, &reads, &hits, &database, params.format)?;
    info!(
        "The nearest alleles of the reads are written to {}",
        params.output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::dna::reverse_complement;

    const GENE: &str = "ACGGTCATTGCAGGCTTAACGTTAGCCATGCAAGTCCGATAGGCTTAACCGGATTACAGGT";
    const OTHER: &str = "TTGACCGTAAGGCTAGCTAGGATCCGATCGGATTCGAGCTAGGCTAACGATCGATTTGCA";

    fn write(path: &Path, text: &str) {
        std::fs::write(path, text).unwrap();
    }

    fn rows(path: &Path) -> Vec<Vec<String>> {
        compress::read_to_string(path)
            .unwrap()
            .lines()
            .map(|line| line.split('\t').map(str::to_string).collect())
            .collect()
    }

    fn params(dir: &Path, reads: &str, format: OutputFormat) -> NearestParams {
        NearestParams {
            reads: dir.join(reads),
            database: dir.join("alleles.fasta"),
            output: dir.join("hits.tsv"),
            format,
            settings: Settings::default(),
        }
    }

    #[test]
    fn sequences_too_short_to_tell_from_chance_are_not_searched() {
        let dir = tempfile::tempdir().unwrap();
        // Eleven bases, as the shortest D gene of man has.
        let tiny = &GENE[20..31];
        write(
            &dir.path().join("alleles.fasta"),
            &format!(">IGHD7-27*01\n{tiny}\n>IGHV1-1*01\n{GENE}\n"),
        );
        // A read that holds the eleven bases and nothing else of the
        // gene, and a read of the gene.
        write(
            &dir.path().join("reads.fasta"),
            &format!(">chance\nGGGGGGGTTTTTT{tiny}CCCCCCCAAAAAAA\n>gene\nTTT{GENE}AAA\n"),
        );
        let params = params(dir.path(), "reads.fasta", OutputFormat::Table);
        run(&params).unwrap();
        let found = rows(&params.output);
        assert_eq!(found.len(), 2, "{found:?}");
        assert_eq!(&found[1][..2], ["gene", "IGHV1-1*01"]);

        // With nothing but such sequences there is nothing to search.
        write(
            &dir.path().join("alleles.fasta"),
            &format!(">IGHD7-27*01\n{tiny}\n"),
        );
        std::fs::remove_file(&params.output).unwrap();
        let refused = run(&params).unwrap_err().to_string();
        assert!(
            refused.contains("none of the 1 sequences can be searched"),
            "{refused}"
        );
        assert!(refused.contains("fewer than 15 bases"), "{refused}");
    }

    #[test]
    fn a_table_of_reads_is_read_as_every_command_reads_it() {
        let dir = tempfile::tempdir().unwrap();
        write(
            &dir.path().join("alleles.fasta"),
            &format!(">IGHV1-1*01\n{GENE}\n"),
        );
        let header = "well\tdonor\tname\tgenomic_sequence";
        // The second row repeats the name of the first: one read. The
        // donor 007 keeps its zeros.
        write(
            &dir.path().join("reads.tsv"),
            &format!("{header}\n1\t007\tr1\tAA{GENE}TT\n1\t007\tr1\tAA{GENE}TT\n1\t007\tr2\tCC{GENE}GG\n"),
        );
        let params = params(dir.path(), "reads.tsv", OutputFormat::Table);
        run(&params).unwrap();
        let found = rows(&params.output);
        let reads: Vec<&[String]> = found[1..].iter().map(|row| &row[..3]).collect();
        assert_eq!(reads, [["1", "007", "r1"], ["1", "007", "r2"]]);

        // A row without a name, a donor or bases is refused.
        for (row, said) in [
            (
                format!("1\t007\t\tAA{GENE}TT"),
                "has no name in the column name",
            ),
            (
                format!("1\t\tr3\tAA{GENE}TT"),
                "has no donor in the column donor",
            ),
            (
                "1\t007\tr3\t".to_string(),
                "has no sequence in the column genomic_sequence",
            ),
        ] {
            write(
                &dir.path().join("reads.tsv"),
                &format!("{header}\n1\t007\tr1\tAA{GENE}TT\n{row}\n"),
            );
            std::fs::remove_file(&params.output).ok();
            let refused = run(&params).unwrap_err().to_string();
            assert!(refused.contains("line 3"), "{refused}");
            assert!(refused.contains(said), "{refused}");
        }
    }

    #[test]
    fn fasta_reads_give_one_row_per_matched_read() {
        let dir = tempfile::tempdir().unwrap();
        write(
            &dir.path().join("alleles.fasta"),
            &format!(">IGHV1-1*01 first\n{GENE}\n>IGHV2-1*01\n{OTHER}\n"),
        );
        // One read of the second gene with a mismatch, turned around; one
        // read of nothing.
        let mut changed = OTHER.to_string();
        changed.replace_range(20..21, "T");
        let read = reverse_complement(&format!("GGGGGGG{changed}CCCC")).unwrap();
        write(
            &dir.path().join("reads.fasta"),
            &format!(
                ">r1 comment\n{read}\n>r2\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n"
            ),
        );
        run(&params(dir.path(), "reads.fasta", OutputFormat::Table)).unwrap();
        let rows = rows(&dir.path().join("hits.tsv"));
        assert_eq!(rows[0], COLUMNS);
        assert_eq!(rows.len(), 2);
        let value = |column: &str| {
            let at = COLUMNS.iter().position(|c| *c == column).unwrap();
            rows[1][at].as_str()
        };
        assert_eq!(value("read"), "r1");
        assert_eq!(value("allele"), "IGHV2-1*01");
        assert_eq!(value("strand"), "-");
        assert_eq!(value("differences"), "1");
        assert_eq!(value("identity"), "0.9833");
        assert_eq!((value("read_start"), value("read_end")), ("5", "64"));
        assert_eq!((value("allele_start"), value("allele_end")), ("1", "60"));
        assert_eq!(value("coverage"), "1.0000");
        assert_eq!(value("cigar"), "20=1X39=");
        assert_eq!(value("sequence"), changed);
    }

    #[test]
    fn a_demultiplexed_table_keeps_well_and_donor() {
        let dir = tempfile::tempdir().unwrap();
        write(
            &dir.path().join("alleles.fasta"),
            &format!(">IGHV1-1*01\n{GENE}\n"),
        );
        write(
            &dir.path().join("reads.tsv"),
            &format!("well\tdonor\tname\tgenomic_sequence\n3\tD7\tr1\tTTTT{GENE}AAAA\n"),
        );
        run(&params(dir.path(), "reads.tsv", OutputFormat::Table)).unwrap();
        let rows = rows(&dir.path().join("hits.tsv"));
        assert_eq!(&rows[0][..3], ["well", "donor", "read"]);
        assert_eq!(&rows[1][..5], ["3", "D7", "r1", "IGHV1-1*01", "+"]);
    }

    #[test]
    fn the_blast_format_has_twelve_columns_and_counts_down_on_the_other_strand() {
        let dir = tempfile::tempdir().unwrap();
        write(
            &dir.path().join("alleles.fasta"),
            &format!(">IGHV1-1*01\n{GENE}\n"),
        );
        let read = reverse_complement(&format!("TTTT{GENE}AAAA")).unwrap();
        write(&dir.path().join("reads.fasta"), &format!(">r1\n{read}\n"));
        run(&params(dir.path(), "reads.fasta", OutputFormat::Blast)).unwrap();
        let rows = rows(&dir.path().join("hits.tsv"));
        assert_eq!(rows.len(), 1);
        assert_eq!(
            &rows[0][..10],
            [
                "r1",
                "IGHV1-1*01",
                "100.000",
                "61",
                "0",
                "0",
                "5",
                "65",
                "61",
                "1"
            ]
        );
        // Raw score 122 is 111.3 bits with BLAST's parameters.
        assert_eq!(rows[0][11], "111.3");
    }

    #[test]
    fn other_scores_cannot_be_written_as_blast() {
        let dir = tempfile::tempdir().unwrap();
        let mut params = params(dir.path(), "reads.fasta", OutputFormat::Blast);
        params.settings.scoring.matched = 1;
        assert!(run(&params).is_err());
    }

    #[test]
    fn a_table_without_reads_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        write(&dir.path().join("reads.tsv"), "a\tb\n1\t2\n");
        assert!(read_reads(&dir.path().join("reads.tsv")).is_err());
    }
}
