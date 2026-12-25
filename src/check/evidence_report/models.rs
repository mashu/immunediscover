//! What was read, what the plate-level models learned, and the resulting
//! evidence scale.

use std::collections::HashSet;
use std::fmt::Write as _;

use super::{number, Class, Plate};
use crate::evidence::artifact_rate::{DeclineOf, ARTIFACT_ONLY, MIN_COPY_READS};
use crate::evidence::recurrence::MAX_ARTIFACT_RATIO;
use crate::evidence::{Kind, Observation};
use crate::stats::robust::{mad, quantile};

fn distinct(items: &[&Observation]) -> usize {
    items
        .iter()
        .map(|o| o.sequence.as_str())
        .collect::<HashSet<_>>()
        .len()
}

pub(super) fn write_input(out: &mut String, plate: &Plate) {
    let min_count = plate.thresholds.min_count;
    let _ = writeln!(out, "== Input");
    let _ = writeln!(
        out,
        "wells (well + case): {}   donors (case): {}   genes: {}   sequence-in-well rows: {}",
        plate.wells.len(),
        plate.wells.donors(),
        plate.models.amplification.genes.len(),
        plate.observations.len()
    );
    for class in Class::ALL {
        let items: Vec<&Observation> = plate.of_class(class).collect();
        let _ = writeln!(
            out,
            "  {:<12} rows {:7}   distinct sequences {:6}   rows with >= {min_count} reads {:6}",
            class.label(),
            items.len(),
            distinct(&items),
            items.iter().filter(|o| o.count >= min_count).count()
        );
    }
    let shallow = plate
        .observations
        .iter()
        .filter(|o| o.evidence.score.is_none())
        .count();
    let _ = writeln!(
        out,
        "rows not assessed (gene too shallow in the well, or its depth not told: fewer than {MIN_COPY_READS} reads expected per copy): {shallow}"
    );
}

pub(super) fn write_amplification(out: &mut String, plate: &Plate) {
    let log2 = std::f64::consts::LN_2;
    let min_count = plate.thresholds.min_count;
    let amplification = &plate.models.amplification;
    let _ = writeln!(
        out,
        "\n== Amplification model: log(reads of gene in well) = well + gene"
    );
    let residuals = &amplification.residuals;
    let _ = writeln!(
        out,
        "cells fitted {}   residual spread (robust SD, log2) {:.2}   5%..95% residual (log2) {:.2} .. {:.2}",
        residuals.len(),
        mad(residuals) / log2,
        quantile(residuals, 0.05) / log2,
        quantile(residuals, 0.95) / log2
    );
    let finite =
        |values: &[f64]| -> Vec<f64> { values.iter().copied().filter(|v| !v.is_nan()).collect() };
    let (genes, donors) = (finite(&amplification.gene), finite(&amplification.well));
    let _ = writeln!(
        out,
        "primer efficiency between genes (log2, 5%..95%): {:.2} .. {:.2}   well depth (log2, 5%..95%): {:.2} .. {:.2}",
        quantile(&genes, 0.05) / log2,
        quantile(&genes, 0.95) / log2,
        quantile(&donors, 0.05) / log2,
        quantile(&donors, 0.95) / log2
    );
    let _ = writeln!(
        out,
        "estimated copies (dosage) by class, rows with >= {min_count} reads:"
    );
    let _ = writeln!(
        out,
        "  class            n      5%    25%    50%    75%    95%   share in 0.5-2.8"
    );
    for class in Class::ALL {
        let dosage: Vec<f64> = plate
            .of_class(class)
            .filter(|o| o.count >= min_count)
            .filter_map(|o| o.evidence.dosage)
            .collect();
        if dosage.is_empty() {
            continue;
        }
        let in_range = dosage.iter().filter(|d| (0.5..=2.8).contains(*d)).count();
        let _ = writeln!(
            out,
            "  {:<12} {:5}  {} {} {} {} {}   {:.2}",
            class.label(),
            dosage.len(),
            number(quantile(&dosage, 0.05)),
            number(quantile(&dosage, 0.25)),
            number(quantile(&dosage, 0.5)),
            number(quantile(&dosage, 0.75)),
            number(quantile(&dosage, 0.95)),
            in_range as f64 / dosage.len() as f64
        );
    }
}

/// Genes whose unit is not the default of two copies fitted on database
/// alleles.
pub(super) fn write_gene_units(out: &mut String, plate: &Plate) {
    let amplification = &plate.models.amplification;
    let named = |keep: &dyn Fn(usize) -> bool| -> String {
        let names: Vec<String> = (0..amplification.genes.len())
            .filter(|g| keep(*g))
            .map(|g| {
                if amplification.copies[g] > 2.0 {
                    format!("{} ({})", amplification.genes[g], amplification.copies[g])
                } else {
                    amplification.genes[g].clone()
                }
            })
            .collect();
        if names.is_empty() {
            "none".to_string()
        } else {
            names.join(", ")
        }
    };
    let fitted = |g: usize| !amplification.gene[g].is_nan();
    let _ = writeln!(out, "\n== The unit of one copy, by gene");
    let _ = writeln!(
        out,
        "more than two copies in most donors (copies): {}",
        named(&|g| amplification.copies[g] > 2.0)
    );
    let _ = writeln!(
        out,
        "one copy in most donors holding the gene (missing on many chromosomes): {}",
        named(&|g| amplification.copies[g] < 2.0)
    );
    let _ = writeln!(
        out,
        "no allele in enough donors, fitted on all main sequences: {}",
        named(&|g| fitted(g) && !amplification.from_database[g])
    );
    let _ = writeln!(
        out,
        "with sequences outside the database counted as alleles (they take the place of the database alleles): {}",
        named(&|g| amplification.added[g] > 0)
    );
    let _ = writeln!(
        out,
        "in too few donors to tell what one copy gives (no copies): {}",
        named(&|g| !fitted(g))
    );
}

/// The errors of reads, and the recurrent artifacts.
pub(super) fn write_errors(out: &mut String, plate: &Plate) {
    let observations = plate.observations;
    let model = &plate.models.artifact_rate;
    let _ = writeln!(out, "\n== Errors of reads on this plate");
    let _ = writeln!(
        out,
        "  kind (vs. more abundant sequence)  rate per read into one sequence   error sequences measured"
    );
    for kind in Kind::ALL.into_iter().filter(|kind| *kind != Kind::NoParent) {
        let errors = model.errors(kind);
        let _ = writeln!(
            out,
            "  {:<33}  {:>31.3e}   {:>24}",
            kind.label(),
            errors.rate,
            errors.rows
        );
    }
    let recurring: Vec<&Observation> = observations
        .iter()
        .filter(|o| o.evidence.parent.is_some() && !o.is_database_allele())
        .filter(|o| {
            o.evidence
                .recurrent_ratio
                .is_some_and(|r| r > 0.0 && r <= MAX_ARTIFACT_RATIO)
        })
        .collect();
    let ratios: Vec<f64> = recurring
        .iter()
        .filter_map(|o| o.evidence.recurrent_ratio)
        .collect();
    let _ = writeln!(
        out,
        "recurrent variants (same variant of the same parent in more than half of the other donors, at most 10% of it): {} rows, {} distinct, usual ratio to parent 25%..75%: {} .. {}",
        recurring.len(),
        distinct(&recurring),
        number(quantile(&ratios, 0.25)),
        number(quantile(&ratios, 0.75)),
    );
    let _ = writeln!(
        out,
        "recurrent artifacts (usual ratio at most {:.2}% of the parent, three spreads above the middle of the variants that recur): {} rows, ratio varies between donors by a factor of {:.2} (1 SD); a row is judged against its own usual ratio",
        100.0 * plate.models.recurrence.highest_ratio,
        plate.models.recurrence.rows,
        plate.models.recurrence.spread.exp()
    );
}

const SCALE_DOSAGES: [f64; 4] = [0.3, 0.5, 1.0, 2.0];

pub(super) fn write_evidence_scale(out: &mut String, plate: &Plate) {
    let model = &plate.models.artifact_rate;
    let tail = model.tail();
    let _ = writeln!(
        out,
        "\n== Evidence: -log10 of the share of artifacts expected among the sequences around the same dosage that errors of reads do not explain (1 = one in ten, 2 = one in a hundred)"
    );
    let _ = writeln!(
        out,
        "artifacts counted in two windows of half a decade below {ARTIFACT_ONLY} copies, among sequences private to one donor and absent from most others, each with the share errors of reads do not explain; their decline is continued upwards"
    );
    let (private, all) = model.candidates();
    let _ = writeln!(
        out,
        "  artifacts: lower {:.1}  upper {:.1}   thinning per half decade {:.3} {}   expected above {ARTIFACT_ONLY}: {}  0.6: {}  2: {}   candidates: private {:.1}  all {:.1}",
        tail.windows[0],
        tail.windows[1],
        tail.decline,
        match tail.decline_of {
            DeclineOf::Unexplained => "",
            DeclineOf::AllArtifacts => "(of all artifacts)",
            DeclineOf::Doubling => "(too few artifacts: doubling)",
        },
        number(tail.expected(ARTIFACT_ONLY)),
        number(tail.expected(0.6)),
        number(tail.expected(2.0)),
        private,
        all,
    );
    for (label, is_private) in [("private", true), ("shared", false)] {
        let _ = write!(
            out,
            "  evidence of a sequence errors of reads do not explain, {label}, at"
        );
        for dosage in SCALE_DOSAGES {
            let _ = write!(out, "  {dosage}: {:.2}", model.evidence(is_private, dosage));
        }
        let _ = writeln!(out);
    }
}
