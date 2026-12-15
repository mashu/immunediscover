//! What `search exact` says, apart from what it does.

use std::collections::BTreeMap;
use std::path::Path;

use super::flanks::{Side, Spacer};
use super::scan::BorderRow;
use super::signal::SpacerEvidence;
use super::{ExactSearchSettings, Nothing};
use crate::columns;
use crate::commands::search::some_of;
use crate::error::{Error, Result};
use crate::frame::round_digits;
use crate::seq::Allele;
use crate::{info, warn};

pub(super) fn log_border_statistics(border: &[BorderRow]) {
    if border.is_empty() {
        return;
    }
    let matched: usize = border.iter().map(|r| r.matched_total).sum();
    let rejected: usize = border.iter().map(BorderRow::rejected).sum();
    let percent = if matched > 0 {
        round_digits(100.0 * rejected as f64 / matched as f64, 2)
    } else {
        0.0
    };
    info!(
        "Border filter rejected {rejected} of {matched} potential matches ({}%)",
        crate::frame::format_float(percent)
    );
}

/// What `search exact` says when nothing is reported: an error where no
/// place was counted at all, with what its user can check or change,
/// and a warning where alleles were counted and the thresholds left
/// none, which is a result.
pub(super) fn say_nothing(nothing: Nothing, settings: &ExactSearchSettings) -> Result<()> {
    let said = nothing.said(settings);
    match nothing {
        Nothing::InNoRead => Err(Error::invalid(format!(
            "{said}. Check that the reads and the database belong together (gene type, species), and that the reads are written in the direction of the database: an allele is looked for as it stands there, not as its reverse complement. `discover alleles` also finds alleles that differ from the database"
        ))),
        Nothing::BehindTheBorder { .. } => Err(Error::invalid(format!(
            "{said}. Give a smaller --read-border, report fewer bases beside the allele (--rss, --rss-side-bases), or have them shortened per gene (--rss-side-bases with --adjust-rss-side)"
        ))),
        Nothing::BelowTheThresholds { .. } => {
            warn!("No allele is reported, and the table has no rows: {said}");
            Ok(())
        }
    }
}

/// What is said of the spacers the reads show ([`signal`]): how many
/// genes have which, and, as a warning, the genes whose spacer is not
/// known, with what follows for them.
pub(super) fn spacer_messages(evidence: &SpacerEvidence, table: &Path) -> (String, Option<String>) {
    let of_side = |side: Side| -> Option<String> {
        let genes = |length: Option<Spacer>| {
            evidence
                .with(length)
                .iter()
                .filter(|(_, on)| *on == side)
                .count()
        };
        let (twelve, twenty_three, unknown) = (
            genes(Some(Spacer::Twelve)),
            genes(Some(Spacer::TwentyThree)),
            genes(None),
        );
        (twelve + twenty_three + unknown > 0).then(|| {
            format!(
                "{} the gene 12 bases for {twelve} genes, 23 bases for {twenty_three}, not known for {unknown}",
                side.as_str()
            )
        })
    };
    let sides: Vec<String> = Side::BOTH.into_iter().filter_map(of_side).collect();
    let shown = format!(
        "The spacer of the recombination signal, as the reads show it (behind which of 12 and 23 bases a nonamer lies): {}. The evidence for every gene is in {}",
        sides.join("; "),
        table.display()
    );
    let unknown = evidence.with(None);
    let not_known = (!unknown.is_empty()).then(|| {
        let named = unknown
            .iter()
            .map(|(gene, side)| format!("{gene} ({} the gene)", side.as_str()));
        format!(
            "The length of the spacer is not known for {} of {} signals: {}. Their reads show a nonamer behind neither 12 nor 23 bases, or behind both, or end before it. The spacer and the nonamer of these signals are left empty, and --read-border keeps clear what is reported of them. --spacer-bases gives the length for every gene",
            unknown.len(),
            evidence.iter().count(),
            some_of(named)
        )
    });
    (shown, not_known)
}

/// Say which donors may hold reads of another well, if any.
pub(super) fn say_possible_spill(donors: &BTreeMap<String, columns::spill::Donor>) {
    let told: Vec<String> = donors
        .iter()
        .filter(|(_, donor)| donor.possible_spill())
        .map(|(case, donor)| {
            let from: Vec<String> = donor
                .from
                .iter()
                .map(|(from, alleles)| format!("{} of them are alleles of {from}", alleles.len()))
                .collect();
            format!(
                "{case} ({} alleles with few reads, {})",
                donor.few.len(),
                from.join(", ")
            )
        })
        .collect();
    if told.is_empty() {
        return;
    }
    warn!(
        "Donors that may hold reads of another well: {}. Each has far more alleles with few reads than the other donors, and most of them are alleles that one other donor carries: {}",
        told.len(),
        told.join("; ")
    );
}

/// What `--gene-prefix` means for a database: an error when no allele
/// name starts with it (every row would be a control gene, and no donor
/// would have reads to take shares of), and otherwise what is said of the
/// alleles outside it, if there are any.
pub(super) fn gene_prefix_message(
    prefix: &str,
    db: &[Allele],
    fasta: &Path,
) -> Result<Option<String>> {
    let outside: Vec<&str> = db
        .iter()
        .map(|allele| allele.name.as_str())
        .filter(|name| !name.starts_with(prefix))
        .collect();
    if outside.len() == db.len() {
        return Err(Error::invalid(format!(
            "--gene-prefix {prefix}: none of the {} allele names in {} starts with '{prefix}' (the first is '{}'). The option names the genes whose reads are a donor's reads, as opposed to control genes. Give the text their names start with, or leave the option out to count every gene",
            db.len(),
            fasta.display(),
            outside.first().copied().unwrap_or_default()
        )));
    }
    if outside.is_empty() {
        return Ok(None);
    }
    Ok(Some(format!(
        "--gene-prefix {prefix}: {} of {} alleles have names that start otherwise and are taken for control genes ({}). They are reported like the others, but their reads are not counted among the reads of a donor (case_count), and --min-allele-median-ratio and --min-gene-median-ratio are not applied to them",
        outside.len(),
        db.len(),
        some_of(outside.iter().copied())
    )))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::search::exact::signal::Evidence;

    #[test]
    fn the_spacers_the_reads_show_are_said_and_those_they_do_not_show_are_named() {
        // A read that shows a nonamer behind 23 bases after the gene.
        let with_23 = format!("GGCCGGCCGGCCCACAGTG{}ACAAAAACC", "G".repeat(23));
        let shows = Evidence::of(&with_23, 0, 12, Side::After);
        let nothing = Evidence::of("GGCCGGCCGGCCCACAGTG", 0, 12, Side::After);
        let mut evidence = SpacerEvidence::default();
        evidence.add("IGHV1-2", Side::After, &shows);
        evidence.add("IGHV3-9", Side::After, &shows);
        let (shown, not_known) = spacer_messages(&evidence, Path::new("exact.tsv.spacer.tsv"));
        assert_eq!(
            shown,
            "The spacer of the recombination signal, as the reads show it (behind which of 12 and 23 bases a nonamer lies): after the gene 12 bases for 0 genes, 23 bases for 2, not known for 0. The evidence for every gene is in exact.tsv.spacer.tsv"
        );
        assert_eq!(not_known, None);
        evidence.add("IGHV7-81", Side::After, &nothing);
        let (shown, not_known) = spacer_messages(&evidence, Path::new("exact.tsv.spacer.tsv"));
        assert!(shown.contains("23 bases for 2, not known for 1"), "{shown}");
        let not_known = not_known.unwrap();
        assert!(
            not_known.starts_with("The length of the spacer is not known for 1 of 3 signals: IGHV7-81 (after the gene)."),
            "{not_known}"
        );
        assert!(
            not_known.ends_with("--spacer-bases gives the length for every gene"),
            "{not_known}"
        );
    }
}
