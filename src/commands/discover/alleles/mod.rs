//! `discover alleles`: the alleles of the donors of a plate, known and new.
//!
//! 1. Every allele of the database is given flanks: the bases the reads
//!    show around it ([`flanks`]). No allele is searched by itself. An
//!    entry that is a piece of a longer entry of its gene ([`pieces`])
//!    does not say where the gene ends: it learns no flanks, and a read
//!    that holds it and goes on as the gene is matched to the longer
//!    entries.
//! 2. Every read is matched to the allele with flanks it is nearest to
//!    ([`assign`]). Reads of a donor that show the same matched part are
//!    one row.
//! 3. The flanks are cut off again ([`trim`]), and the sequence that is
//!    left is looked up in the database by itself ([`identity`]): what a
//!    sequence is does not depend on the flanks it stood in.
//! 4. Rows that cannot be reported, whatever their reads, are removed:
//!    flanks that could not be cut off, a letter that is no base, a
//!    sequence too far from every allele, a pseudogene, a sequence too
//!    short. The reads of the others are counted per sequence and donor,
//!    and relative to the sequence with most reads of the gene. Rows
//!    whose flanks could not be cut off can be written under the
//!    sequences for a look (`--keep-untrimmed`); they change no cell of
//!    the rows above them.
//! 5. What passes the thresholds is named ([`crate::seq::Names`]) and
//!    written with the evidence for it.

pub mod absorb;
pub mod assign;
pub mod candidates;
pub mod count;
pub mod cut;
pub mod flank_split;
pub mod flanks;
pub mod identity;
pub mod messages;
pub mod params;
pub mod pieces;
pub mod plate;
pub mod report;
pub mod said;
pub mod searched;
pub mod trim;
pub mod workdir;

pub use self::absorb::{AbsorbSettings, DEFAULT_ABSORB_SHARE};
pub use self::assign::{Aligner, AssignSettings, DEFAULT_BUILTIN_IDENTITY};
use self::candidates::keep_candidates;
use self::count::{
    add_allele_counts, add_full_ratio, count_reads_with_one_error, count_with_their_flanks,
    rank_clusters,
};
use self::cut::{cut_and_identify, Fate};
pub use self::flanks::versions::VersionSettings;
use self::flanks::Subject;
use self::identity::Library;
use self::messages::{report_what_was_found, thresholds_chart, warn_if_short, LEGACY_BLAST};
pub use self::params::{AllelesParams, DEFAULT_FLANK_SHARE, DEFAULT_FLANK_VARIATION};
use self::plate::{Plate, ReadsHeld};
use self::report::{allele_names, kept_for_a_look, under, untrimmed_rows, written, REPORTED};
use self::searched::{pieces_of, searched_sequences};
use self::workdir::{RunLock, WorkLayout};
use crate::columns;
use crate::error::{Error, Result};
use crate::evidence::observations::{from_clusters_with_donors, WORKING};
use crate::filters::{GermlineFilter, MinStringLength, MinThreshold};
use crate::frame::{Column, Frame};
use crate::io::path::always_gz;
use crate::io::tsv::write_tsv_gz;
use crate::logging::with_thousands;
use crate::seq::load_database;
use crate::{info, warn};
use std::path::Path;

/// Working column: the sequence that identifies a row's allele. The
/// sequence without flanks, or the matched part where the flanks could
/// not be cut off (such rows stay on their own).
const ALLELE_KEY: &str = "__allele";

/// Working column: where the sequence starts in the matched part (0: at
/// its first base).
pub(super) const CORE_START: &str = "__core_start";

/// Working column: the base of the sequence of the search database at
/// which the match starts (0: its first).
pub(super) const MATCHED_FROM: &str = "__matched_from";

/// The working columns that are not written.
const WORKING_COLUMNS: [&str; 3] = [ALLELE_KEY, CORE_START, MATCHED_FROM];

/// The fewest bases that say where a sequence lies in another. Fewer
/// agree by chance too often: seven bases are the same at a given place
/// of two unrelated sequences once in 16,384 times.
const TELLING_BASES: usize = 7;

pub fn run(params: &AllelesParams) -> Result<()> {
    params.check_inputs()?;
    info!(
        "Finding the alleles of the donors in the reads of {}, assigned to the alleles by {}",
        params.input.display(),
        params.aligner.label()
    );
    if matches!(params.aligner, Aligner::Blast { .. }) {
        warn!("{LEGACY_BLAST}");
    }
    let layout = work_layout(params)?;
    // Held until the run ends: a second run on the same reads and
    // database would write the same intermediate files.
    let _lock = RunLock::acquire(&layout.run_dir)?;
    let library = open_library(params)?;
    let (subjects, mut clusters) = matched_rows(params, &library, &layout)?;

    let found = clusters.nrows();
    let fates = cut_and_identify(&mut clusters, &library, &subjects, params)?;
    // Matched parts whose flanks could not be cut off are no sequences:
    // nothing is counted with them or compared with them. With
    // --keep-untrimmed they are written under the sequences, for a look.
    let untrimmed = match params.keep_untrimmed {
        true => {
            let failed: Vec<bool> = fates.iter().map(|fate| *fate == Fate::Untrimmed).collect();
            Some(untrimmed_rows(&clusters.filter(&failed), &library)?)
        }
        false => None,
    };
    let mut steps = keep_candidates(&mut clusters, &fates, params)?;
    drop(fates);
    let all_clusters = count_candidates(&mut clusters, params)?;

    let output = always_gz(&params.output);
    // Sequences that pass --min-count and --min-ratio but of which every
    // flank version fails --min-full-count or --min-full-ratio (their
    // reads are spread over several versions of the flanks).
    let flank_split = flank_split::find_flank_split_alleles(&clusters, &params.thresholds)?;
    flank_split::report_flank_split_losses(&flank_split, &params.thresholds, &output)?;
    if params.write_unfiltered {
        write_unfiltered(&clusters, untrimmed.as_ref(), &library, &output)?;
    }
    steps.extend(thresholds_on_reads(params).apply_step_by_step(&mut clusters)?);
    thresholds_chart(found, &steps).show();

    let clusters = reported_rows(&clusters, &library, all_clusters.as_ref(), params)?;
    let clusters = match &untrimmed {
        Some(untrimmed) => with_kept_for_a_look(&clusters, untrimmed, params)?,
        None => clusters,
    };
    let clusters = written(&clusters, &library)?;
    info!(
        "The sequences that were found are written to {}",
        output.display()
    );
    write_tsv_gz(&output, &clusters)
}

/// The folders of the run in the work directory, made if they are not
/// there.
fn work_layout(params: &AllelesParams) -> Result<WorkLayout> {
    let work_dir = workdir::resolve_work_dir(&params.work_dir)?;
    std::fs::create_dir_all(&work_dir).map_err(|e| Error::io(&work_dir, e))?;
    info!(
        "Work directory (caches, intermediates): {}",
        work_dir.display()
    );
    let layout = WorkLayout::new(
        &work_dir,
        &params.input,
        &params.fasta,
        params.pseudogenes.as_deref(),
    )?;
    layout.create_directories()?;
    Ok(layout)
}

/// The alleles of the database and the pseudogenes, if given.
fn open_library(params: &AllelesParams) -> Result<Library> {
    let pseudogenes = match &params.pseudogenes {
        Some(path) => load_database(path)?,
        None => Vec::new(),
    };
    Library::new(
        pseudogenes,
        load_database(&params.fasta)?,
        params.pseudogenes.as_deref(),
        &params.fasta,
    )
}

/// The sequences of the search database, and the reads matched to them,
/// one row per matched part and donor ([`assign::match_and_group`]).
fn matched_rows(
    params: &AllelesParams,
    library: &Library,
    layout: &WorkLayout,
) -> Result<(Vec<Subject>, Frame)> {
    let held = ReadsHeld::of(params);
    let mut plate: Option<Plate> = None;
    warn_if_short("--flank-before", params.flank_before);
    warn_if_short("--flank-after", params.flank_after);

    let pieces = pieces_of(params, library, layout)?;
    let subjects = searched_sequences(params, library, &pieces, layout, held, &mut plate)?;
    let plate = match plate {
        Some(plate) => plate,
        None => held.open(&params.input)?,
    };
    let clusters = assign::match_and_group(
        &params.input,
        &plate,
        &layout.database_fasta,
        layout,
        &AssignSettings {
            aligner: params.aligner.clone(),
            min_edge: params.min_edge,
            flanks: subjects
                .iter()
                .map(|subject| {
                    let lengths = (subject.prefix.len(), subject.suffix.len());
                    (subject.name.clone(), lengths)
                })
                .collect(),
            min_coverage: params.min_coverage,
            write_unfiltered: params.write_unfiltered,
            ignore_cache: params.ignore_cache,
        },
    )?;
    Ok((subjects, clusters))
}

/// The reads of every candidate counted: per sequence and donor, relative
/// to the sequence of the gene with most reads, and per version of the
/// flanks (with `--absorb-errors` also the reads with one error). Returns
/// the candidates as they were before they were counted per version of
/// the flanks, to learn the evidence from (`--evidence`).
fn count_candidates(clusters: &mut Frame, params: &AllelesParams) -> Result<Option<Frame>> {
    // Counted and compared among what can be reported: a row that was
    // removed above is no sequence of the gene, however many reads it has.
    add_allele_counts(clusters)?;
    add_full_ratio(clusters)?;
    // The evidence is learned from every sequence the run saw, and from
    // the reads as they are: a read counts for what it shows.
    let all_clusters = params.evidence.then(|| clusters.clone());
    count_with_their_flanks(clusters)?;
    if let Some(settings) = &params.absorb {
        count_reads_with_one_error(
            clusters,
            settings,
            &params.thresholds,
            &always_gz(&params.output),
        )?;
    }
    Ok(all_clusters)
}

/// The rows before the thresholds on reads (`--write-unfiltered`).
fn write_unfiltered(
    clusters: &Frame,
    untrimmed: Option<&Frame>,
    library: &Library,
    output: &Path,
) -> Result<()> {
    let unfiltered = flank_split::unfiltered_sidecar(output);
    let export = match untrimmed {
        Some(untrimmed) => written(&under(clusters, untrimmed)?, library)?,
        None => written(clusters, library)?,
    };
    write_tsv_gz(&unfiltered, &export)?;
    info!(
        "The rows before the thresholds on reads (--write-unfiltered) are written to {}",
        unfiltered.display()
    );
    Ok(())
}

/// The thresholds on the reads of a row and of its sequence, and on the
/// length of the matched part.
fn thresholds_on_reads(params: &AllelesParams) -> GermlineFilter<'_> {
    GermlineFilter::new()
        .with(MinThreshold::new(
            "full_count",
            params.thresholds.min_full_count as f64,
            "--min-full-count",
        ))
        .with(MinThreshold::new(
            "full_ratio",
            params.thresholds.min_full_ratio,
            "--min-full-ratio",
        ))
        // The same thresholds at allele level, as in `search exact`.
        .with(MinThreshold::new(
            "count",
            params.thresholds.min_count as f64,
            "--min-count",
        ))
        .with(MinThreshold::new(
            "ratio",
            params.thresholds.min_ratio,
            "--min-ratio",
        ))
        .with(MinStringLength::new(
            "qseq",
            params.min_length,
            "--min-length",
        ))
}

/// The rows that passed, in order, named, among the sequences of the
/// other donors, and with the evidence for them (`--evidence`).
fn reported_rows(
    clusters: &Frame,
    library: &Library,
    all_clusters: Option<&Frame>,
    params: &AllelesParams,
) -> Result<Frame> {
    let mut clusters = rank_clusters(clusters, params.flank_variants)?;
    let names = allele_names(&clusters, library)?;
    report_what_was_found(&names, clusters.strs("case")?, library.alleles());
    clusters.set_column("allele_name", Column::from_strings(names))?;
    // The reported sequences among those of the other donors.
    columns::plate::add_plate_context(&mut clusters, &REPORTED, None)?;
    if let Some(all_clusters) = all_clusters {
        info!(
            "Adding evidence columns: {}",
            columns::evidence::COLUMNS.join(", ")
        );
        let (observations, donors) = from_clusters_with_donors(all_clusters, &WORKING)?;
        columns::evidence::add_evidence_columns(
            &mut clusters,
            observations,
            &donors,
            WORKING.sequence,
            &columns::evidence::COLUMNS,
        )?;
    }
    Ok(clusters)
}

/// The rows with, under them, the rows whose flanks could not be cut off
/// and that have reads enough for a look (`--keep-untrimmed`).
fn with_kept_for_a_look(
    clusters: &Frame,
    untrimmed: &Frame,
    params: &AllelesParams,
) -> Result<Frame> {
    let kept = kept_for_a_look(untrimmed, &params.thresholds)?;
    info!(
        "Kept for a look (--keep-untrimmed), of the rows whose flanks could not be cut off, those with at least {} reads (--min-count, --min-full-count): {}. They stand under the sequences, named after the allele their reads were matched to with _untrimmed, and without `sequence`, `db_distance` and ratios",
        params
            .thresholds
            .min_count
            .max(params.thresholds.min_full_count),
        with_thousands(kept.nrows())
    );
    under(clusters, &kept)
}

#[cfg(test)]
mod tests {
    use std::path::{Path, PathBuf};

    use super::flanks::Subject;
    use super::*;
    use crate::columns::counts::CountThresholds;
    use crate::frame::Frame;
    use crate::seq::Allele;

    /// Donor D1, allele A*01: the same sequence in three versions of its
    /// flanks (6, 3 and 2 reads), a second sequence (4 reads), and two
    /// rows whose flanks could not be cut off.
    fn clusters() -> Frame {
        Frame::from_columns([
            ("well", Column::from_ints([1; 6])),
            ("case", Column::from_strings(["D1"; 6])),
            ("sseqid", Column::from_strings(["A*01"; 6])),
            (
                "qseq",
                Column::from_strings([
                    "ttACGTcc", "ttACGTca", "tgACGTcc", "ttACGAcc", "xxxx", "yyyy",
                ]),
            ),
            ("full_count", Column::from_ints([3, 6, 2, 4, 5, 1])),
            ("gene", Column::from_strings(["A"; 6])),
            (
                "aln_qseq",
                Column::from_strings(["ACGT", "ACGT", "ACGT", "ACGA", "", ""]),
            ),
            ("aln_mismatch", Column::from_ints([0, 0, 0, 1, -1, -1])),
        ])
        .unwrap()
    }

    #[test]
    fn count_is_the_total_of_a_sequence_over_its_flank_versions() {
        let mut frame = clusters();
        add_allele_counts(&mut frame).unwrap();
        // Rows without a sequence are not pooled.
        assert_eq!(
            frame.ints("count").unwrap(),
            [11, 11, 11, 4, 5, 1].map(Some)
        );
        let ratio: Vec<f64> = frame
            .floats("ratio")
            .unwrap()
            .iter()
            .map(|r| r.unwrap())
            .collect();
        assert_eq!(ratio[0], 1.0);
        assert_eq!(ratio[3], 4.0 / 11.0);
    }

    #[test]
    fn the_flank_version_with_most_reads_stands_for_the_sequence() {
        let mut frame = clusters();
        add_allele_counts(&mut frame).unwrap();
        let best = rank_clusters(&frame, 1).unwrap();
        assert!(!best.has_column(ALLELE_KEY));
        let segments = best.strs("qseq").unwrap();
        let segments: Vec<&str> = segments.iter().map(|s| s.as_deref().unwrap()).collect();
        // One row per sequence: ACGA, ACGT (its version of 6 reads), and
        // the two rows without a sequence, each on its own.
        assert_eq!(segments, ["ttACGAcc", "ttACGTca", "xxxx", "yyyy"]);
        assert_eq!(best.ints("flank_index").unwrap(), [Some(1); 4]);
        let all = rank_clusters(&frame, 10).unwrap();
        assert_eq!(all.nrows(), 6);
        assert_eq!(
            all.ints("flank_index").unwrap(),
            [1, 1, 2, 3, 1, 1].map(Some)
        );
    }

    fn library() -> Library {
        Library::new(
            vec![Allele::new("P*01", "TTTTGGGGCCCCAAAATTTTGGGG")],
            vec![
                Allele::new("A*01", "ACGTACGTACGTACGTACGTACGT"),
                Allele::new("A*02", "ACGTACGTACGAACGTACGTACGT"),
                Allele::new("B*01", "TTGCAGGCCATACGGATCTTAAGC"),
            ],
            Some(Path::new("pseudo.fasta")),
            Path::new("db.fasta"),
        )
        .unwrap()
    }

    fn params() -> AllelesParams {
        AllelesParams {
            input: PathBuf::from("reads.tsv.gz"),
            fasta: PathBuf::from("db.fasta"),
            output: PathBuf::from("out.tsv.gz"),
            pseudogenes: Some(PathBuf::from("pseudo.fasta")),
            thresholds: CountThresholds::same(1, 0.0),
            min_coverage: 0.1,
            max_distance: 3,
            min_length: 1,
            min_edge: 0,
            aligner: Aligner::Builtin { min_identity: 0.7 },
            ignore_cache: false,
            flank_before: 6,
            flank_after: 6,
            flank_max_distance: None,
            flank_versions: VersionSettings {
                max_variation: DEFAULT_FLANK_VARIATION,
                min_share: DEFAULT_FLANK_SHARE,
            },
            borrowed_flanks: true,
            min_flank_identity: 0.75,
            keep_untrimmed: false,
            min_relative_length: 0.9,
            flank_variants: 1,
            write_unfiltered: false,
            evidence: false,
            absorb: None,
            work_dir: String::new(),
        }
    }

    fn subject(allele: &str, number: usize, prefix: &str, suffix: &str) -> Subject {
        Subject {
            name: format!("{allele}.f{number}"),
            allele: allele.to_string(),
            prefix: prefix.to_string(),
            suffix: suffix.to_string(),
            reads: 9,
            source: flanks::Source::Reads,
        }
    }

    /// Rows of one donor, each given as the sequence of the search
    /// database it was matched to, its matched part and its reads.
    fn matched(rows: &[(&str, &str, i64)]) -> Frame {
        Frame::from_columns([
            ("well", Column::from_ints(rows.iter().map(|_| 1))),
            ("case", Column::from_strings(rows.iter().map(|_| "D1"))),
            ("sseqid", Column::from_strings(rows.iter().map(|r| r.0))),
            ("qseq", Column::from_strings(rows.iter().map(|r| r.1))),
            (MATCHED_FROM, Column::from_ints(rows.iter().map(|_| 0))),
            ("full_count", Column::from_ints(rows.iter().map(|r| r.2))),
        ])
        .unwrap()
    }

    #[test]
    fn what_a_sequence_is_does_not_depend_on_the_flanks_it_stood_in() {
        let library = library();
        let subjects = [
            subject("A*01", 1, "GGATCCGGAT", "CTGCAGCTGC"),
            subject("A*02", 1, "GGTTCCGGAT", "CTCCAGCTGC"),
            subject("B*01", 1, "CCATGGCCAT", "GAATTCGAAT"),
            subject("P*01", 1, "CATATGCATA", "GTCGACGTCG"),
        ];
        let (a1, a2) = ("ACGTACGTACGTACGTACGTACGT", "ACGTACGTACGAACGTACGTACGT");
        // One base from A*01 and two from A*02.
        let new = "ACGTACCTACGTACGTACGTACGT";
        let in_a1 = |sequence: &str| format!("GGATCCGGAT{sequence}CTGCAGCTGC");
        let in_a2 = |sequence: &str| format!("GGTTCCGGAT{sequence}CTCCAGCTGC");
        let in_b1 = |sequence: &str| format!("CCATGGCCAT{sequence}GAATTCGAAT");
        let rows = [
            // A*02 in the flanks most reads of A*01 show.
            ("A*01.f1", in_a1(a2), 30),
            ("A*02.f1", in_a2(a2), 40),
            // A new sequence, matched to either allele.
            ("A*01.f1", in_a1(new), 7),
            ("A*02.f1", in_a2(new), 5),
            ("A*01.f1", in_a1(a1), 50),
            // Flanks that are not those of the allele.
            ("A*01.f1", format!("TTTTTTTTTT{a1}AAAAAAAAAA"), 9),
            // A base that was not read, and a pseudogene.
            ("A*01.f1", in_a1(&a1.replacen("GTA", "GNA", 1)), 3),
            (
                "P*01.f1",
                "CATATGCATATTTTGGGGCCCCAAAATTTTGGGGGTCGACGTCG".to_string(),
                8,
            ),
            // B*01 without its last three bases: near enough, too short.
            ("B*01.f1", in_b1("TTGCAGGCCATACGGATCTTA"), 2),
            // Something like B*01 that is far from every allele.
            ("B*01.f1", in_b1("TTGCAAAAAAAAAACGGATCTTAAGC"), 6),
        ];
        let rows: Vec<(&str, &str, i64)> = rows.iter().map(|r| (r.0, r.1.as_str(), r.2)).collect();
        let mut frame = matched(&rows);
        let params = params();
        let fates = cut_and_identify(&mut frame, &library, &subjects, &params).unwrap();
        assert_eq!(
            fates,
            [
                Fate::Found,
                Fate::Found,
                Fate::Found,
                Fate::Found,
                Fate::Found,
                Fate::Untrimmed,
                Fate::NoBase,
                Fate::Pseudogene,
                Fate::Found,
                Fate::Far,
            ]
        );
        let steps = keep_candidates(&mut frame, &fates, &params).unwrap();
        assert_eq!(
            steps,
            [
                ("cutting off the flanks".to_string(), 9),
                ("only A, C, G and T".to_string(), 8),
                ("--max-distance".to_string(), 7),
                ("--pseudogenes".to_string(), 6),
                ("--min-relative-length".to_string(), 5),
            ]
        );
        add_allele_counts(&mut frame).unwrap();
        add_full_ratio(&mut frame).unwrap();
        let text = |name: &str| -> Vec<String> {
            frame
                .column(name)
                .unwrap()
                .iter()
                .map(|v| v.text())
                .collect()
        };
        assert_eq!(text("sseqid"), ["A*02", "A*02", "A*01", "A*01", "A*01"]);
        assert_eq!(text("gene"), ["A"; 5]);
        assert_eq!(text("aln_qseq"), [a2, a2, new, new, a1]);
        assert_eq!(
            frame.ints("aln_mismatch").unwrap(),
            [0, 0, 1, 1, 0].map(Some)
        );
        // The reads of a sequence are counted together, whatever flanks
        // it stood in, and compared with the sequence of most reads.
        assert_eq!(frame.ints("count").unwrap(), [70, 70, 12, 12, 50].map(Some));
        assert_eq!(frame.floats("ratio").unwrap()[4], Some(50.0 / 70.0));
        assert_eq!(frame.floats("full_ratio").unwrap()[0], Some(30.0 / 50.0));
        // The differences of the matched part from what it was matched to.
        assert_eq!(frame.ints("mismatch").unwrap(), [1, 0, 1, 2, 0].map(Some));
        assert_eq!(frame.ints(CORE_START).unwrap(), [Some(10); 5]);

        let names = allele_names(&frame, &library).unwrap();
        assert_eq!(names[0], "A*02");
        assert_eq!(names[1], "A*02");
        assert_eq!(names[2], names[3]);
        assert!(names[2].starts_with("A*01_S"), "{}", names[2]);
        assert_eq!(names[4], "A*01");
    }

    /// Two donors' worth of one situation: the allele in its flanks (50
    /// reads) and in other surroundings that cannot be cut off (9 and 2
    /// reads).
    fn with_other_surroundings() -> (Library, [Subject; 1], Frame) {
        let a1 = "ACGTACGTACGTACGTACGTACGT";
        let rows = [
            ("A*01.f1", format!("GGATCC{a1}CTGCAG"), 50),
            ("A*01.f1", format!("TTTTTT{a1}AAAAAA"), 9),
            ("A*01.f1", format!("CCCCCC{a1}GGGGGG"), 2),
        ];
        let rows: Vec<(&str, &str, i64)> = rows.iter().map(|r| (r.0, r.1.as_str(), r.2)).collect();
        (
            library(),
            [subject("A*01", 1, "GGATCC", "CTGCAG")],
            matched(&rows),
        )
    }

    #[test]
    fn rows_without_a_sequence_are_no_candidates() {
        let (library, subjects, mut frame) = with_other_surroundings();
        for keep_untrimmed in [false, true] {
            let params = AllelesParams {
                keep_untrimmed,
                ..params()
            };
            let mut candidates = frame.clone();
            let fates = cut_and_identify(&mut candidates, &library, &subjects, &params).unwrap();
            assert_eq!(fates, [Fate::Found, Fate::Untrimmed, Fate::Untrimmed]);
            keep_candidates(&mut candidates, &fates, &params).unwrap();
            assert_eq!(candidates.nrows(), 1, "--keep-untrimmed {keep_untrimmed}");
            assert_eq!(candidates.ints("aln_mismatch").unwrap(), [Some(0)]);
        }
        // What the candidates are counted and compared with is the same.
        let fates = cut_and_identify(&mut frame, &library, &subjects, &params()).unwrap();
        keep_candidates(&mut frame, &fates, &params()).unwrap();
        add_allele_counts(&mut frame).unwrap();
        assert_eq!(frame.ints("count").unwrap(), [Some(50)]);
        assert_eq!(frame.floats("ratio").unwrap(), [Some(1.0)]);
    }

    #[test]
    fn rows_kept_for_a_look_stand_under_the_sequences_and_change_none() {
        let (library, subjects, mut frame) = with_other_surroundings();
        let fates = cut_and_identify(&mut frame, &library, &subjects, &params()).unwrap();
        let failed: Vec<bool> = fates.iter().map(|f| *f == Fate::Untrimmed).collect();
        let untrimmed = untrimmed_rows(&frame.filter(&failed), &library).unwrap();
        assert_eq!(untrimmed.nrows(), 2);
        assert_eq!(
            untrimmed.strs("allele_name").unwrap(),
            [
                Some("A*01_untrimmed".to_string()),
                Some("A*01_untrimmed".to_string())
            ]
        );
        assert_eq!(untrimmed.ints("count").unwrap(), [Some(9), Some(2)]);
        assert_eq!(untrimmed.floats("ratio").unwrap(), [None, None]);
        assert_eq!(untrimmed.floats("full_ratio").unwrap(), [None, None]);

        // Of them, those with the reads that are asked of a sequence.
        let thresholds = CountThresholds::same(5, 0.1);
        let kept = kept_for_a_look(&untrimmed, &thresholds).unwrap();
        assert_eq!(kept.ints("full_count").unwrap(), [Some(9)]);

        // The sequences as a run without the flag has them.
        keep_candidates(&mut frame, &fates, &params()).unwrap();
        add_allele_counts(&mut frame).unwrap();
        add_full_ratio(&mut frame).unwrap();
        let mut sequences = rank_clusters(&frame, 1).unwrap();
        let names = allele_names(&sequences, &library).unwrap();
        sequences
            .set_column("allele_name", Column::from_strings(names))
            .unwrap();
        // A column only the sequences have: empty in the rows below.
        sequences
            .push_column("copies", Column::from_floats([2.0]))
            .unwrap();
        let alone = written(&sequences, &library).unwrap();
        let table = written(&under(&sequences, &kept).unwrap(), &library).unwrap();
        assert_eq!(table.nrows(), 2);
        assert_eq!(table.names(), alone.names());
        for name in alone.names() {
            assert_eq!(
                table.column(name).unwrap().get(0).text(),
                alone.column(name).unwrap().get(0).text(),
                "{name}"
            );
        }
        assert_eq!(
            table.strs("allele_name").unwrap()[1].as_deref(),
            Some("A*01_untrimmed")
        );
        assert_eq!(table.ints(columns::DB_DISTANCE).unwrap(), [Some(0), None]);
        assert_eq!(table.floats("ratio").unwrap(), [Some(1.0), None]);
        assert_eq!(table.floats("copies").unwrap(), [Some(2.0), None]);
        assert_eq!(
            table.strs(columns::SEQUENCE).unwrap()[1]
                .as_deref()
                .unwrap_or(""),
            ""
        );
        assert!(!table.has_column(CORE_START) && !table.has_column(MATCHED_FROM));
    }
}
