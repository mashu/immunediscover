//! Running NCBI BLAST+ (`blastn`, `makeblastdb`).

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Instant;

use super::matches::{Best, Match};
use super::AssignSettings;
use crate::align::search::Fit;
use crate::commands::discover::alleles::messages::numbered;
use crate::commands::discover::alleles::workdir::WorkLayout;
use crate::error::{Error, Result};
use crate::frame::Frame;
use crate::info;
use crate::io::compress;
use crate::io::path::stem_before_first_dot;
use crate::io::tsv::{read_work_table, ReadOptions};
use crate::logging::with_thousands;
use std::io::Write;

use crate::commands::discover::alleles::workdir::{all_current, content_of, Fingerprint};

/// Columns requested from `blastn -outfmt 6`, in order.
pub const COLUMNS: [&str; 19] = [
    "qseqid", "sseqid", "pident", "nident", "length", "mismatch", "gapopen", "qcovs", "qcovhsp",
    "qstart", "qend", "sstart", "send", "qlen", "slen", "evalue", "bitscore", "sstrand", "qseq",
];

/// Supported `blastn` versions (inclusive).
pub const MIN_VERSION: (u32, u32, u32) = (2, 15, 0);
pub const MAX_VERSION: (u32, u32, u32) = (2, 17, 0);

fn parse_version(output: &str) -> Option<(u32, u32, u32)> {
    let rest = output.split("blastn:").nth(1)?.trim_start();
    let token: String = rest
        .chars()
        .take_while(|c| c.is_ascii_digit() || *c == '.')
        .collect();
    let mut parts = token.split('.').map(|p| p.parse::<u32>());
    Some((
        parts.next()?.ok()?,
        parts.next()?.ok()?,
        parts.next()?.ok()?,
    ))
}

/// Check that `blastn` is installed and within the supported version range.
pub fn verify_blastn_version() -> Result<()> {
    // Asked at the start of a run and again before the search; the
    // program is looked up once.
    static VERIFIED: std::sync::OnceLock<()> = std::sync::OnceLock::new();
    if VERIFIED.get().is_some() {
        return Ok(());
    }
    let version = |v: (u32, u32, u32)| format!("{}.{}.{}", v.0, v.1, v.2);
    let install_hint = format!(
        "Install BLAST (version {} to {}), or leave out `--assign-with blast`: the built-in aligner then assigns the reads and needs no other program",
        version(MIN_VERSION),
        version(MAX_VERSION)
    );
    let output = Command::new("blastn")
        .arg("-version")
        .output()
        .map_err(|_| {
            Error::tool(
                "blastn",
                format!("the program was not found. {install_hint}"),
            )
        })?;
    let current = parse_version(&String::from_utf8_lossy(&output.stdout)).ok_or_else(|| {
        Error::tool(
            "blastn",
            format!("its version could not be read. {install_hint}"),
        )
    })?;
    if current < MIN_VERSION || current > MAX_VERSION {
        return Err(Error::tool(
            "blastn",
            format!(
                "version {} is installed, which is outside the supported range ({} to {}). {install_hint}",
                version(current),
                version(MIN_VERSION),
                version(MAX_VERSION)
            ),
        ));
    }
    info!(
        "blastn {} is installed, a version this program works with",
        version(current)
    );
    let _ = VERIFIED.set(());
    Ok(())
}

/// Path (without extension) of the BLAST database for `fasta`, building it
/// with `makeblastdb` when missing or older than the FASTA.
pub fn ensure_blast_db(fasta: &Path) -> Result<PathBuf> {
    let db = fasta
        .parent()
        .unwrap_or_else(|| Path::new(""))
        .join(stem_before_first_dot(fasta));
    let mut index = db.as_os_str().to_os_string();
    index.push(".nin");
    // Built from exactly this FASTA? File times are not trusted: they are
    // too coarse on some file systems to tell two quick runs apart.
    let index = PathBuf::from(index);
    let fingerprint = Fingerprint::of(&[content_of(fasta)?]);
    if all_current(&fingerprint, &[&index])? {
        info!("Using existing BLAST database {}", db.display());
        return Ok(db);
    }
    info!(
        "Building BLAST database from {} (enables multithreaded blastn)",
        fasta.display()
    );
    let status = Command::new("makeblastdb")
        .arg("-in")
        .arg(fasta)
        .args(["-dbtype", "nucl", "-parse_seqids", "-out"])
        .arg(&db)
        .status()
        .map_err(|e| Error::tool("makeblastdb", format!("could not be started: {e}")))?;
    if !status.success() {
        return Err(Error::tool("makeblastdb", format!("exited with {status}")));
    }
    fingerprint.record(&index)?;
    Ok(db)
}

/// Thread count for `blastn`: `BLAST_NUM_THREADS` if set, else all CPUs.
pub fn blastn_threads() -> Result<usize> {
    match std::env::var("BLAST_NUM_THREADS") {
        Ok(value) if !value.trim().is_empty() => match value.trim().parse::<i64>() {
            Ok(n) if n >= 1 => Ok(n as usize),
            Ok(n) => Err(Error::invalid(format!(
                "BLAST_NUM_THREADS must be a whole number of 1 or more, not {n}"
            ))),
            Err(_) => Err(Error::invalid(format!(
                "BLAST_NUM_THREADS must be a whole number of 1 or more, not '{}'",
                value.trim()
            ))),
        },
        _ => Ok(std::thread::available_parallelism().map_or(1, |n| n.get())),
    }
}

/// NCBI tools take single-dash long options; accept GNU-style `--task` too.
fn normalise_option(token: &str) -> String {
    match token.strip_prefix("--") {
        Some(rest) if !rest.is_empty() && !rest.starts_with('-') => format!("-{rest}"),
        _ => token.to_string(),
    }
}

/// Run `blastn`, streaming the tabular result gzip-compressed to `output_gz`.
pub fn blastn(query: &Path, database: &Path, output_gz: &Path, extra_args: &str) -> Result<()> {
    if !output_gz.to_string_lossy().ends_with(".gz") {
        return Err(Error::invalid(format!(
            "The file for the results of blastn must end in .gz: {}",
            output_gz.display()
        )));
    }
    let threads = blastn_threads()?;
    let started = Instant::now();
    let mut child = Command::new("blastn")
        .arg("-num_threads")
        .arg(threads.to_string())
        .arg("-query")
        .arg(query)
        .arg("-db")
        .arg(database)
        .args(["-out", "-", "-outfmt"])
        .arg(format!("6 {}", COLUMNS.join(" ")))
        .args(extra_args.split_whitespace().map(normalise_option))
        .stdout(Stdio::piped())
        .spawn()
        .map_err(|e| Error::tool("blastn", format!("could not be started: {e}")))?;
    let mut stdout = child.stdout.take().expect("stdout was requested as a pipe");
    let copied = compress::create_work_file(output_gz, true).and_then(|mut sink| {
        std::io::copy(&mut stdout, &mut sink).map_err(|e| Error::io(output_gz, e))?;
        Ok(sink)
    });
    // An output that is not finished leaves nothing behind.
    let sink = match copied {
        Ok(sink) => sink,
        Err(error) => {
            // The result cannot be written (disk full?): do not leave
            // blastn running.
            let _ = child.kill();
            let _ = child.wait();
            return Err(error);
        }
    };
    let status = child
        .wait()
        .map_err(|e| Error::tool("blastn", e.to_string()))?;
    if !status.success() {
        return Err(Error::tool("blastn", format!("exited with {status}")));
    }
    sink.finish()?;
    info!(
        "BLASTn completed in {:.2} seconds (blastn num_threads={threads}, streamed to gzip)",
        started.elapsed().as_secs_f64()
    );
    Ok(())
}

pub(super) fn write_query_fasta(path: &Path, reads: &Frame) -> Result<()> {
    let unique = reads
        .select(&["well", "donor", "name", "genomic_sequence"])?
        .unique();
    let mut out = compress::create_work_file(path, false)?;
    for row in 0..unique.nrows() {
        let cell = |column: &str| -> Result<String> { Ok(unique.value(row, column)?.text()) };
        writeln!(
            out,
            ">{} {} {}\n{}",
            cell("name")?,
            cell("well")?,
            cell("donor")?,
            cell("genomic_sequence")?
        )
        .map_err(|e| Error::io(path, e))?;
    }
    out.finish()
}

/// The rows of the hits that count, queries in group order: of every
/// read the best hit, then the best of those that lie at another place
/// of the read, and so on (a read can hold more than one gene, and each
/// place counts, as with the built-in aligner, [`super::places`]). Two
/// hits lie at one place when they share a base of the read. "Best" is
/// the highest (pident, qcovhsp, qcovs, bitscore), the first hit among
/// equals.
pub(super) fn best_hits(hits: &Frame) -> Result<Vec<usize>> {
    let keys = [
        numbers(hits, "pident")?,
        numbers(hits, "qcovhsp")?,
        numbers(hits, "qcovs")?,
        numbers(hits, "bitscore")?,
    ];
    let order = |a: usize, b: usize| {
        keys.iter()
            .map(|k| k[b].total_cmp(&k[a]))
            .find(|o| o.is_ne())
            .unwrap_or(std::cmp::Ordering::Equal)
    };
    // The bases of the read a hit covers.
    let (first, last) = (numbers(hits, "qstart")?, numbers(hits, "qend")?);
    let range = |row: usize| {
        let (a, b) = (first[row], last[row]);
        (a.min(b), a.max(b))
    };
    let mut chosen = Vec::new();
    for rows in hits.group_by(&["qseqid"])?.iter() {
        let mut ranked = rows.to_vec();
        // Stable: of equally good hits the first stays first.
        ranked.sort_by(|&a, &b| order(a, b));
        let mut taken: Vec<(f64, f64)> = Vec::new();
        for row in ranked {
            let (from, to) = range(row);
            if taken.iter().all(|&(a, b)| to < a || from > b) {
                taken.push((from, to));
                chosen.push(row);
            }
        }
    }
    Ok(chosen)
}

fn numbers(frame: &Frame, column: &str) -> Result<Vec<f64>> {
    frame
        .floats(column)?
        .into_iter()
        .map(|v| {
            v.ok_or_else(|| Error::invalid(format!("BLAST column {column} has an empty value")))
        })
        .collect()
}

/// The hits of blastn as matches: positions counted from 0, and the
/// bases of the database sequence from its first whatever the strand
/// (blastn counts them from 1, and downwards on the other strand).
pub(super) fn matches_of_hits(hits: &Frame) -> Result<Vec<Match>> {
    let whole = |column: &str| -> Result<Vec<usize>> {
        Ok(numbers(hits, column)?
            .into_iter()
            .map(|v| v.max(0.0) as usize)
            .collect())
    };
    let (reads, subjects) = (hits.written("qseqid")?, hits.written("sseqid")?);
    let strands = hits.written("sstrand")?;
    let (first_base, last_base) = (whole("qstart")?, whole("qend")?);
    let (subject_first, subject_last) = (whole("sstart")?, whole("send")?);
    let subject_length = whole("slen")?;
    let (columns, identical) = (whole("length")?, whole("nident")?);
    Ok((0..hits.nrows())
        .map(|hit| {
            let from = subject_first[hit].min(subject_last[hit]).saturating_sub(1);
            let to = subject_first[hit].max(subject_last[hit]);
            Match {
                read: reads[hit].clone(),
                searched: subjects[hit].clone(),
                minus_strand: strands[hit] == "minus",
                read_bases: (first_base[hit].saturating_sub(1), last_base[hit]),
                searched_bases: (from, to),
                // blastn takes a pair with an N for a mismatch and does
                // not say how many there are.
                fit: Fit {
                    length: subject_length[hit],
                    beyond: subject_length[hit].saturating_sub(to - from),
                    unread: 0,
                    differences: columns[hit].saturating_sub(identical[hit]),
                },
            }
        })
        .collect())
}

/// Best BLAST hit of every read: run `blastn` (or reuse its cached result)
/// and keep the best row per read, as matches and as the rows of blastn
/// (columns as in [`COLUMNS`]).
pub(super) fn blast_best_hits(
    input_tsv: &Path,
    reads: &Frame,
    database_fasta: &Path,
    layout: &WorkLayout,
    blast_args: &str,
    settings: &AssignSettings,
) -> Result<Best> {
    verify_blastn_version()?;
    // The cached hits depend on the reads, the database and the arguments.
    let fingerprint = Fingerprint::of(&[
        content_of(input_tsv)?,
        content_of(database_fasta)?,
        blast_args.to_string(),
    ]);
    let cached = layout.hits.is_file();
    let current = all_current(&fingerprint, &[&layout.hits])?;
    if cached && settings.ignore_cache {
        info!(
            "The results of blastn in {} are not used again (--ignore-cache); blastn runs again",
            layout.hits.display()
        );
    } else if cached && !current {
        info!(
            "The results of blastn in {} are not those of these reads, alleles and --blast-args with this version of the program; blastn runs again",
            layout.hits.display()
        );
    }
    if current && !settings.ignore_cache {
        info!(
            "BLASTn results already exist {}. Skipping BLASTn.",
            layout.hits.display()
        );
    } else {
        info!("Running BLASTn. This may take a while.");
        let database = ensure_blast_db(database_fasta)?;
        // The reads are written out only when BLAST is going to read them,
        // and the result takes its place only once it is complete.
        write_query_fasta(&layout.query_fasta, reads)?;
        let partial = layout.run_dir.join("hits.partial.blast.gz");
        let searched = blastn(&layout.query_fasta, &database, &partial, blast_args);
        let _ = std::fs::remove_file(&layout.query_fasta);
        searched?;
        std::fs::rename(&partial, &layout.hits).map_err(|e| Error::io(&layout.hits, e))?;
        fingerprint.record(&layout.hits)?;
    }

    let hits = read_work_table(&layout.hits, &ReadOptions::tsv().header(&COLUMNS))?;
    info!(
        "blastn found {} in {}",
        numbered(hits.nrows(), "match", "matches"),
        layout.hits.display()
    );
    if hits.nrows() == 0 {
        return Err(Error::invalid(
            "BLAST found no read that resembles an allele of the database. Check that the reads and the database belong together (gene type, species) and, if given, the settings of --blast-args",
        ));
    }
    let best = hits.take(&best_hits(&hits)?);
    info!(
        "Of them, the best matches of every read: {}",
        with_thousands(best.nrows())
    );
    Ok(Best {
        matches: matches_of_hits(&best)?,
        table: Some(best),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frame::Column;

    #[test]
    fn of_the_blast_hits_of_a_read_the_best_at_every_place_counts() {
        let hits = Frame::from_columns([
            (
                "qseqid",
                Column::from_strings(["r1", "r1", "r1", "r1", "r2"]),
            ),
            (
                "pident",
                Column::from_floats([99.0, 100.0, 98.0, 97.0, 90.0]),
            ),
            (
                "qcovhsp",
                Column::from_floats([50.0, 50.0, 40.0, 10.0, 80.0]),
            ),
            ("qcovs", Column::from_floats([50.0, 50.0, 40.0, 10.0, 80.0])),
            (
                "bitscore",
                Column::from_floats([200.0, 210.0, 180.0, 30.0, 150.0]),
            ),
            ("qstart", Column::from_ints([11, 12, 191, 140, 5])),
            ("qend", Column::from_ints([140, 140, 310, 150, 90])),
        ])
        .unwrap();
        // r1: row 1 is the best, row 0 lies at its place, row 2 at
        // another, row 3 overlaps row 1. r2: its one hit.
        assert_eq!(best_hits(&hits).unwrap(), [1, 2, 4]);
    }

    #[test]
    fn version_parsing_and_option_normalisation() {
        assert_eq!(
            parse_version("blastn: 2.17.0+\n Package: blast 2.17.0"),
            Some((2, 17, 0))
        );
        assert_eq!(parse_version("garbage"), None);
        assert_eq!(normalise_option("--task"), "-task");
        assert_eq!(normalise_option("-task"), "-task");
        assert_eq!(normalise_option("---x"), "---x");
        assert_eq!(normalise_option("megablast"), "megablast");
    }
}
