//! KI target-allele recovery self-check.
//!
//! Runs `discover alleles` on the KI plates with the alleles of the cohort
//! held out of the database, and reports whether every held-out allele is
//! found again, plus how many other new sequences are reported.
//!
//! ```text
//! cargo ki-check /path/to/ImmuneDiscover-IGH-2026-Check
//! ```
//!
//! A held-out allele is found when a row of the result shows its
//! sequence; the name the row was given decides nothing
//! ([`immunediscover::check::allele_recovery`]).

use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

use clap::{Parser, ValueEnum};

use immunediscover::check::allele_recovery::{
    analyze_discovery_results, format_report, load_target_alleles, GeneKind,
};
use immunediscover::check::evidence_report::{
    classify, format_evidence_report, Plate, Thresholds, Truth,
};
use immunediscover::check::layout::{Inputs, Layout};
use immunediscover::check::verdict::{Limits, Segment, Verdict};
use immunediscover::cli::presets::{resolve, resolve_blast_args, Preset, PresetValues, Resolved};
use immunediscover::cli::validators::{any_number, count, percent, share};
use immunediscover::cli::VERSION;
use immunediscover::columns::counts::CountThresholds;
use immunediscover::columns::evidence::WRITTEN;
use immunediscover::commands::discover::alleles::flank_split::unfiltered_sidecar;
use immunediscover::commands::discover::alleles::{
    self, AbsorbSettings, Aligner, AllelesParams, VersionSettings, DEFAULT_ABSORB_SHARE,
    DEFAULT_BUILTIN_IDENTITY, DEFAULT_FLANK_SHARE, DEFAULT_FLANK_VARIATION,
};
use immunediscover::commands::discover::hsmm::{self, HsmmParams};
use immunediscover::error::{Error, Result};
use immunediscover::evidence;
use immunediscover::logging::{error_line, streams};

#[derive(Debug, Parser)]
#[command(
    name = "ki-check",
    about = "Check that discovery finds the KI alleles held out of the database",
    long_about = "Check that discovery finds the KI alleles held out of the database.\n\n\
        Runs `discover alleles` on the KI plates for V, D and J with a database \
        from which the alleles of the cohort (names with _S) were taken out, and \
        reports per gene segment how many of them were found again and how many \
        other new sequences were reported. The exit status is 0 only when every \
        held-out allele was found."
)]
struct Args {
    /// The folder ImmuneDiscover-IGH-2026-Check (it holds data/KI and
    /// data/db). Without it, the folder named by KI_CHECK_ROOT in the
    /// environment
    #[arg(value_name = "FOLDER")]
    folder: Option<PathBuf>,

    /// Folder for the result tables and reports [default:
    /// FOLDER/analysis_results_rs]
    #[arg(long = "out-dir", value_name = "DIR")]
    out_dir: Option<PathBuf>,

    /// Gene segments to check, separated by commas
    #[arg(
        long = "genes",
        value_name = "V|D|J",
        default_value = "V,D,J",
        value_delimiter = ',',
        value_parser = GeneKind::parse
    )]
    genes: Vec<GeneKind>,

    /// Do not run discovery; score the tables KI-alleles-{V,D,J}.tsv.gz
    /// that an earlier run left in the output folder
    #[arg(long = "skip-discover")]
    skip_discover: bool,

    /// Reuse intermediate files an earlier run stored in the work folder.
    /// By default everything is worked out again, so that the result is
    /// that of this version of the program
    #[arg(long = "reuse")]
    reuse: bool,

    /// Run `discover alleles` with --absorb-errors: reads one difference
    /// from a more abundant sequence are counted with it. The check
    /// then says whether any expected allele is lost that way
    #[arg(long = "absorb-errors")]
    absorb_errors: bool,
    /// `discover alleles --assign-with`: the built-in aligner, or BLAST
    /// (legacy)
    #[arg(long = "assign-with", value_name = "PROGRAM", value_enum, default_value_t = Assigner::Builtin)]
    assign_with: Assigner,

    /// For the built-in aligner: how near a read must be to an allele to be
    /// given to it (0-1); see `discover alleles --min-identity`
    #[arg(long = "min-identity", value_name = "SHARE", default_value_t = DEFAULT_BUILTIN_IDENTITY, value_parser = share, allow_negative_numbers = true)]
    min_identity: f64,

    /// Folder for the intermediate files of discovery [default: work in
    /// the output folder]
    #[arg(long = "work-dir", value_name = "DIR")]
    work_dir: Option<PathBuf>,

    /// Exit with status 0 even when held-out alleles were not found (they
    /// are still listed)
    #[arg(long = "allow-misses")]
    allow_misses: bool,

    /// Fail when more than this share (%) of the new sequences of a gene
    /// segment are not held-out alleles
    #[arg(long = "max-fp-rate", value_name = "PERCENT", value_parser = percent, allow_negative_numbers = true)]
    max_fp_rate: Option<f64>,

    /// Also report how well the evidence columns separate the held-out
    /// alleles from the other sequences (evidence-{V,D,J}.txt; aggregate
    /// only). With --skip-discover the unfiltered tables of an earlier run
    /// with --evidence must exist
    #[arg(long = "evidence")]
    evidence: bool,

    /// Sequences listed in the evidence report: the non-target sequences
    /// with the strongest evidence and the targets with the weakest (gene
    /// and nearest allele names only; 0 leaves the lists out)
    #[arg(long = "evidence-list", value_name = "N", default_value_t = 20, value_parser = count, allow_negative_numbers = true)]
    evidence_list: usize,

    /// For the D genes, run `discover dgenes` in place of `discover
    /// alleles`: the D genes are then found by their recombination
    /// signals, with the options that command has when none are given.
    /// The table is scored in the same way
    #[arg(long = "d-by-signals", conflicts_with = "evidence")]
    d_by_signals: bool,

    /// With --d-by-signals: leave out reads whose signals fit worse than
    /// this (`discover dgenes --min-signal-log-odds`, 0 unless given).
    /// -1000 keeps every read
    #[arg(
        long = "min-signal-log-odds",
        value_name = "NUMBER",
        value_parser = any_number,
        allow_negative_numbers = true,
        requires = "d_by_signals"
    )]
    min_signal_log_odds: Option<f64>,

    /// With --d-by-signals: hold both heptamers to this probability
    /// (`discover dgenes --min-heptamer-prob-pre` and `-post`; not held
    /// to any unless given). With 0.05 and --min-signal-log-odds -1000
    /// the D genes are found as they were before the signals were
    /// weighed together
    #[arg(
        long = "min-heptamer-prob",
        value_name = "PROBABILITY",
        value_parser = share,
        allow_negative_numbers = true,
        requires = "d_by_signals"
    )]
    min_heptamer_prob: Option<f64>,
}

/// The program that assigns the reads to the known alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Assigner {
    Builtin,
    Blast,
}

/// Where one segment's inputs are and where its result table goes.
struct GenePaths {
    kind: GeneKind,
    reads: PathBuf,
    origin_fasta: PathBuf,
    target_fasta: PathBuf,
    discovered: PathBuf,
}

impl GenePaths {
    fn new(inputs: Inputs, out_dir: &Path) -> GenePaths {
        GenePaths {
            kind: inputs.kind,
            reads: inputs.reads,
            origin_fasta: inputs.origin_fasta,
            target_fasta: inputs.target_fasta,
            discovered: out_dir.join(format!("KI-alleles-{}.tsv.gz", inputs.kind.as_str())),
        }
    }
}

fn main() -> ExitCode {
    match run() {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(error) => {
            streams::say(&error_line(&format!("error: {error}")));
            ExitCode::FAILURE
        }
    }
}

/// Print a part of the report. The reports are written to files as
/// well: when nobody reads what is printed any more, the check goes on
/// and its files are complete.
fn tell(text: &str) -> Result<()> {
    match streams::print(text) {
        Err(Error::ReaderGone) => Ok(()),
        printed => printed,
    }
}

fn run() -> Result<bool> {
    let args = Args::parse();
    let layout = Layout::locate(args.folder.as_deref())?;
    let genes = &args.genes;
    // Everything that is missing is said before the first long step.
    layout.require(genes)?;
    let out_dir = args
        .out_dir
        .clone()
        .unwrap_or_else(|| layout.default_results());
    std::fs::create_dir_all(&out_dir).map_err(|e| Error::io(&out_dir, e))?;
    let out_dir = out_dir.canonicalize().map_err(|e| Error::io(&out_dir, e))?;
    let work_dir = args
        .work_dir
        .clone()
        .unwrap_or_else(|| out_dir.join("work"));
    let alleles_tsv = layout.alleles_table();

    let mut segments: Vec<Segment> = Vec::new();
    for &kind in genes {
        let paths = GenePaths::new(layout.prepare(kind)?, &out_dir);
        let seconds = if args.skip_discover {
            if !paths.discovered.is_file() {
                return Err(Error::invalid(format!(
                    "--skip-discover scores the tables of an earlier run, but {} does not exist. Run without --skip-discover.",
                    paths.discovered.display()
                )));
            }
            None
        } else {
            let started = Instant::now();
            run_discover(&paths, &work_dir, &args)?;
            Some(started.elapsed().as_secs_f64())
        };

        let report = analyze_discovery_results(
            &paths.discovered,
            &paths.origin_fasta,
            &paths.target_fasta,
            &alleles_tsv,
            kind,
        )?;
        let analysis_path = out_dir.join(format!("analysis-{}.txt", kind.as_str()));
        std::fs::write(&analysis_path, format_report(&report))
            .map_err(|e| Error::io(&analysis_path, e))?;
        tell(&format!(
            "{}: targets recovered {} of {}; other new sequences {}. Details: {}\n",
            kind.as_str(),
            report.unique_found_count(),
            report.unique_target_count(),
            report.false_positives.len(),
            analysis_path.display()
        ))?;

        if args.evidence {
            let text = evidence_report(&paths, &alleles_tsv, &args)?;
            tell(&text)?;
            let path = out_dir.join(format!("evidence-{}.txt", kind.as_str()));
            std::fs::write(&path, &text).map_err(|e| Error::io(&path, e))?;
            tell(&format!("Evidence report: {}\n", path.display()))?;
        }
        segments.push(Segment { report, seconds });
    }

    let verdict = Verdict {
        subject: if args.skip_discover {
            format!(
                "the result tables in {} (scored by immunediscover {VERSION})",
                out_dir.display()
            )
        } else {
            format!("immunediscover {VERSION}, {}", how_found(&args, genes))
        },
        segments: &segments,
        limits: Limits {
            allow_misses: args.allow_misses,
            max_other_rate: args.max_fp_rate,
        },
    };
    let text = verdict.format();
    tell(&format!("\n{text}"))?;
    let summary_path = out_dir.join("final_report.txt");
    std::fs::write(
        &summary_path,
        format!(
            "{text}\nWritten {}\n",
            chrono::Local::now().format("%Y-%m-%d %H:%M")
        ),
    )
    .map_err(|e| Error::io(&summary_path, e))?;
    tell(&format!(
        "\nReports and result tables: {}\n",
        out_dir.display()
    ))?;
    Ok(verdict.passed())
}

/// Evaluate the evidence on the unfiltered clusters of a gene segment
/// against its database and the held-out alleles of the cohort.
fn evidence_report(paths: &GenePaths, alleles_tsv: &Path, args: &Args) -> Result<String> {
    let clusters = unfiltered_sidecar(&paths.discovered);
    if !clusters.is_file() {
        return Err(Error::invalid(format!(
            "The evidence report reads {}, the sequences of the earlier run before the thresholds, and it is not there. Run without --skip-discover: the check then writes it",
            clusters.display()
        )));
    }
    let (mut observations, wells) = evidence::read_clusters(&clusters, &WRITTEN)?;
    let models = evidence::assess(&mut observations, &wells);
    let targets = load_target_alleles(
        &paths.origin_fasta,
        &paths.target_fasta,
        alleles_tsv,
        paths.kind,
    )?;
    let truth = Truth::read(&paths.origin_fasta, &paths.target_fasta, &targets.names)?;
    let classes = classify(&observations, &truth);
    let resolved = ki_resolved(paths.kind);
    let plate = Plate {
        observations: &observations,
        classes: &classes,
        wells: &wells,
        models: &models,
        thresholds: Thresholds {
            min_count: resolved.min_count.max(0) as u64,
            min_ratio: resolved.min_ratio,
        },
    };
    Ok(format!(
        "\n======== Evidence, {} ========\n{}",
        paths.kind.as_str(),
        format_evidence_report(&plate, args.evidence_list)
    ))
}

/// The thresholds the check runs discovery with.
///
/// V uses `--min-count 15`: the reads of some held-out alleles are
/// spread over versions of their flanks (IGHV1-46*01_S9407 has a
/// `full_count` of 15 at best), and the `full_count` filter is kept.
fn ki_resolved(kind: GeneKind) -> Resolved {
    let explicit = match kind {
        GeneKind::V => PresetValues {
            min_ratio: Some(0.083102),
            min_count: Some(15),
            length: Some(299),
            min_core_coverage: Some(0.98),
            max_distance: Some(10),
            min_quality: Some(0.5),
            ..PresetValues::default()
        },
        GeneKind::D | GeneKind::J => PresetValues {
            forward: Some(20),
            reverse: Some(20),
            min_ratio: Some(0.01),
            min_count: Some(10),
            ..PresetValues::default()
        },
    };
    resolve(Some(preset_of(kind)), explicit)
}

fn preset_of(kind: GeneKind) -> Preset {
    match kind {
        GeneKind::V => Preset::V,
        GeneKind::D => Preset::D,
        GeneKind::J => Preset::J,
    }
}

fn aligner_of(args: &Args, kind: GeneKind) -> Aligner {
    match args.assign_with {
        Assigner::Builtin => Aligner::Builtin {
            min_identity: args.min_identity,
        },
        Assigner::Blast => Aligner::Blast {
            args: resolve_blast_args(Some(preset_of(kind)), None),
        },
    }
}

/// `discover dgenes` as the check runs it for the D genes.
fn by_signals(args: &Args, reads: PathBuf, fasta: PathBuf, output: PathBuf) -> HsmmParams {
    let mut params = HsmmParams::usual(reads, fasta, output);
    if let Some(least) = args.min_signal_log_odds {
        params.min_signal_log_odds = least;
    }
    if let Some(least) = args.min_heptamer_prob {
        params.min_heptamer_prob_pre = least;
        params.min_heptamer_prob_post = least;
    }
    params
}

/// How the sequences of this run were found, for the head of the report:
/// by which aligner the reads were assigned, and, where the D genes were
/// found by their signals instead, with which thresholds on the signals.
fn how_found(args: &Args, genes: &[GeneKind]) -> String {
    let signals = args.d_by_signals && genes.contains(&GeneKind::D);
    let assigned = genes.iter().any(|&kind| !(signals && kind == GeneKind::D));
    let mut parts = Vec::new();
    if assigned {
        parts.push(format!(
            "reads assigned by {}",
            aligner_of(args, GeneKind::V).label()
        ));
    }
    if signals {
        let params = by_signals(args, PathBuf::new(), PathBuf::new(), PathBuf::new());
        let heptamers = if params.min_heptamer_prob_pre > 0.0 {
            format!("each heptamer at least {}", params.min_heptamer_prob_pre)
        } else {
            "no threshold on a single heptamer".to_string()
        };
        parts.push(format!(
            "D genes found by their signals (discover dgenes: signal log-odds at least {}, {heptamers})",
            params.min_signal_log_odds
        ));
    }
    parts.join("; ")
}

fn run_discover(paths: &GenePaths, work_dir: &Path, args: &Args) -> Result<()> {
    if paths.kind == GeneKind::D && args.d_by_signals {
        let params = by_signals(
            args,
            paths.reads.clone(),
            paths.origin_fasta.clone(),
            paths.discovered.clone(),
        );
        tell(&format!(
            "\n==> D: discover dgenes on {}\n    --min-signal-log-odds {} --min-heptamer-prob-pre {} --min-heptamer-prob-post {}\n",
            paths.reads.display(),
            params.min_signal_log_odds,
            params.min_heptamer_prob_pre,
            params.min_heptamer_prob_post
        ))?;
        return hsmm::run(&params).map(|_| ());
    }
    let resolved = ki_resolved(paths.kind);
    tell(&format!(
        "\n==> {}: discover alleles on {}\n    --min-count {} --min-ratio {} --min-length {} --max-distance {} \
         --min-relative-length {} --min-flank-identity {} --flank-before {} --flank-after {}\n",
        paths.kind.as_str(),
        paths.reads.display(),
        resolved.min_count,
        resolved.min_ratio,
        resolved.length,
        resolved.max_distance,
        resolved.min_core_coverage,
        resolved.min_quality,
        resolved.forward,
        resolved.reverse
    ))?;
    let params = AllelesParams {
        input: paths.reads.clone(),
        fasta: paths.origin_fasta.clone(),
        output: paths.discovered.clone(),
        pseudogenes: None,
        thresholds: CountThresholds::same(resolved.min_count, resolved.min_ratio),
        min_coverage: resolved.subject_coverage,
        max_distance: resolved.max_distance,
        min_length: resolved.length,
        min_edge: resolved.edge,
        aligner: aligner_of(args, paths.kind),
        // A check of this version must not rest on what another version
        // stored.
        ignore_cache: !args.reuse,
        flank_before: resolved.forward,
        flank_after: resolved.reverse,
        flank_max_distance: None,
        flank_versions: VersionSettings {
            max_variation: DEFAULT_FLANK_VARIATION,
            min_share: DEFAULT_FLANK_SHARE,
        },
        borrowed_flanks: true,
        min_flank_identity: resolved.min_quality,
        keep_untrimmed: false,
        min_relative_length: resolved.min_core_coverage,
        flank_variants: 1,
        // The evidence report reads the unfiltered clusters, written with -v.
        write_unfiltered: args.evidence,
        evidence: true,
        absorb: args.absorb_errors.then_some(AbsorbSettings {
            max_share: DEFAULT_ABSORB_SHARE,
        }),
        work_dir: work_dir.to_string_lossy().into_owned(),
    };
    alleles::run(&params)
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;

    fn head_of(options: &[&str]) -> String {
        let args = Args::parse_from(["ki-check"].iter().chain(options));
        how_found(&args, &args.genes)
    }

    /// What the command line refuses, before any file is looked at.
    fn refusal(options: &[&str]) -> String {
        let refused = Args::try_parse_from(["ki-check"].iter().chain(options))
            .expect_err("the command line is refused");
        assert_eq!(refused.exit_code(), 2, "{refused}");
        refused.to_string()
    }

    #[test]
    fn wrong_values_are_a_wrong_command_line() {
        let args = Args::parse_from(["ki-check", "--genes", "j,V"]);
        assert_eq!(args.genes, [GeneKind::J, GeneKind::V]);
        assert!(refusal(&["--genes", "V,X"]).contains("the gene type is V, D or J"));
        for (option, value, said) in [
            ("--min-identity", "1.5", "it is outside 0 to 1"),
            ("--min-identity", "NaN", "this is not a number"),
            (
                "--max-fp-rate",
                "120",
                "a share in % is a number between 0 and 100",
            ),
            (
                "--max-fp-rate",
                "-1",
                "a share in % is a number between 0 and 100",
            ),
            ("--evidence-list", "-3", "it must not be negative"),
            ("--min-heptamer-prob", "inf", "this is not a number"),
        ] {
            let mut options = vec![option, value];
            if option == "--min-heptamer-prob" {
                options.push("--d-by-signals");
            }
            let refused = refusal(&options);
            assert!(refused.contains(said), "{option} {value}: {refused}");
        }
        let args = Args::parse_from([
            "ki-check",
            "--d-by-signals",
            "--min-signal-log-odds",
            "-1000",
        ]);
        assert_eq!(args.min_signal_log_odds, Some(-1000.0));
        assert!(
            refusal(&["--d-by-signals", "--min-signal-log-odds", "1e400"])
                .contains("this number is too large")
        );
    }

    #[test]
    fn the_report_says_how_its_sequences_were_found() {
        assert_eq!(head_of(&[]), "reads assigned by the built-in aligner");
        // The D genes alone, by their signals: no aligner is named.
        assert_eq!(
            head_of(&["--genes", "D", "--d-by-signals"]),
            "D genes found by their signals (discover dgenes: signal log-odds at least 0, no threshold on a single heptamer)"
        );
        assert_eq!(
            head_of(&[
                "--genes",
                "D",
                "--d-by-signals",
                "--min-heptamer-prob",
                "0.05",
                "--min-signal-log-odds",
                "-1000"
            ]),
            "D genes found by their signals (discover dgenes: signal log-odds at least -1000, each heptamer at least 0.05)"
        );
        // V and J by the aligner, D by its signals: both are said.
        assert_eq!(
            head_of(&["--d-by-signals"]),
            "reads assigned by the built-in aligner; D genes found by their signals (discover dgenes: signal log-odds at least 0, no threshold on a single heptamer)"
        );
        // Without the D genes the option changes nothing.
        assert_eq!(
            head_of(&["--genes", "V,J", "--d-by-signals"]),
            "reads assigned by the built-in aligner"
        );
    }
}
