//! What `discover alleles` says about its run.

pub mod flanks;
pub mod untrimmed;

use std::collections::HashSet;

use super::assign::AssignSettings;
use super::junction::TELLING_BASES;
use crate::align::search::Database;
use crate::error::{Error, Result};
use crate::logging::chart::{Bar, Bars};
use crate::logging::{some_of, with_thousands};
use crate::seq::Allele;
use crate::{info, warn};

pub(super) fn warn_if_short(option: &str, flank: usize) {
    if flank > 0 && flank < TELLING_BASES {
        warn!("{option} {flank}: a flank of fewer than {TELLING_BASES} bases says little about where an allele lies, and may let chance matches through");
    }
}

/// The first `most` of `names` with `between` between them, and how many
/// more there are: a list in a message stays short.
pub(super) fn first_names<S: AsRef<str>>(names: &[S], most: usize, between: &str) -> String {
    let mut text = names
        .iter()
        .take(most)
        .map(AsRef::as_ref)
        .collect::<Vec<_>>()
        .join(between);
    if names.len() > most {
        text.push_str(&format!(" and {} more", names.len() - most));
    }
    text
}

/// A number with what it counts, the number written as the other
/// numbers of the messages are: `1 allele`, `1,204 alleles`.
pub(super) fn numbered(number: usize, one: &str, many: &str) -> String {
    format!(
        "{} {}",
        with_thousands(number),
        if number == 1 { one } else { many }
    )
}

/// What is said of the alleles that are not searched because they, with
/// what flanks they have, are so short that they lie in reads by chance.
pub(super) fn too_short_message(alleles: &[&str], with_flanks: bool) -> String {
    let one = alleles.len() == 1;
    let (it, lies) = if one { ("it", "lies") } else { ("they", "lie") };
    let what = format!(
        "{} not searched: {it} {} so short that {it} {lies} in reads by chance",
        if one {
            "1 allele is".to_string()
        } else {
            format!("{} alleles are", with_thousands(alleles.len()))
        },
        if one { "is" } else { "are" },
    );
    let names = some_of(alleles, 8);
    if with_flanks {
        format!(
            "{what}, and the reads show too little around {}: {names}",
            if one { "it" } else { "them" }
        )
    } else {
        format!(
            "{what}, and without flanks {it} cannot be told from chance: {names}. Such an allele can only be searched with its flanks (--flank-before and --flank-after above 0), in reads that show the bases beside the gene"
        )
    }
}

/// Said whenever the reads are assigned by BLAST.
pub const LEGACY_BLAST: &str = "Assigning the reads with BLAST is the legacy way, kept to repeat analyses that were made with it. BLAST may stop before the end of an allele and its flanks; a read whose match stops early is then cut where the match stops. The built-in aligner compares every allele from its first to its last base; leave out --assign-with blast to use it";

/// One line on the result: how many of the reported sequences are known
/// alleles and how many are not in the database.
pub(super) fn report_what_was_found(names: &[String], cases: &[Option<String>], db: &[Allele]) {
    let known_names: HashSet<&str> = db.iter().map(|allele| allele.name.as_str()).collect();
    let reported: HashSet<&str> = names.iter().map(String::as_str).collect();
    let known = reported
        .iter()
        .filter(|name| known_names.contains(*name))
        .count();
    let donors: HashSet<&str> = cases.iter().flatten().map(String::as_str).collect();
    info!(
        "{}",
        what_was_found(donors.len(), known, reported.len() - known, names.len())
    );
}

/// The line on the result, in words that fit one as well as many.
pub(super) fn what_was_found(donors: usize, known: usize, new: usize, rows: usize) -> String {
    format!(
        "Reported in {}: {} and {} ({})",
        numbered(donors, "donor", "donors"),
        numbered(known, "known allele", "known alleles"),
        numbered(
            new,
            "sequence that is not in the database",
            "sequences that are not in the database"
        ),
        numbered(rows, "row", "rows"),
    )
}

/// What every threshold leaves of the sequences found, as a chart: the
/// bar of a threshold is what is left after it, the note what it
/// removed. It shows at a glance which setting costs candidates.
pub(super) fn thresholds_chart(found: usize, kept: &[(String, usize)]) -> Bars {
    let mut bars = vec![Bar::new("found", found)];
    let mut before = found;
    for (label, left) in kept {
        let removed = before - left;
        let bar = Bar::new(format!("after {label}"), *left);
        bars.push(if removed > 0 {
            bar.note(format!("{} removed", with_thousands(removed)))
        } else {
            bar
        });
        before = *left;
    }
    Bars::new(
        "Left after each threshold (rows: a sequence with its flanks in one donor)",
        bars,
    )
}

pub(super) fn say_what_is_aligned(reads: usize, database: &Database, min_identity: f64) {
    info!(
        "Aligning {} reads against {} sequences ({} groups of nearly equal sequences) with the built-in aligner; a read may differ from its allele in up to {:.0}% of the bases",
        with_thousands(reads),
        with_thousands(database.subjects().len()),
        with_thousands(database.groups()),
        100.0 * (1.0 - min_identity)
    );
}

pub(super) fn say_what_matched(matched: usize, reads: usize, distinct: usize) -> Result<()> {
    info!(
        "{} of {} matched an allele with the built-in aligner ({})",
        with_thousands(matched),
        numbered(reads, "read", "reads"),
        numbered(
            distinct,
            "distinct read sequence",
            "distinct read sequences"
        )
    );
    if matched == 0 {
        return Err(Error::invalid(
            "no read resembles an allele of the database. Check that the reads and the database belong together (gene type, species)",
        ));
    }
    Ok(())
}

/// Say what the filters on single matches leave, and, as a warning,
/// which of them leaves none: the table of the run is then empty, and
/// this is the reason.
pub(super) fn say_what_the_filters_leave(
    places: usize,
    kept: [usize; 3],
    settings: &AssignSettings,
) {
    let matches = |number: usize| {
        format!(
            "{} {}",
            with_thousands(number),
            if number == 1 { "match" } else { "matches" }
        )
    };
    info!(
        "Matches with at least {} bases between the allele and each end of the read (--min-edge): {} of {}",
        settings.min_edge,
        with_thousands(kept[0]),
        matches(places)
    );
    info!(
        "Matches that cover at least {} of their sequence of the search database (--min-coverage): {}",
        crate::frame::format_float(settings.min_coverage),
        with_thousands(kept[1])
    );
    info!(
        "Matches that chance alone could not give: {}",
        with_thousands(kept[2])
    );
    let edge = settings.min_edge;
    let none_left = if places > 0 && kept[0] == 0 {
        format!(
            "--min-edge {edge} leaves none of the {}: no read has {edge} bases beyond both ends of the allele it holds. A read that was cut to the gene ends where the allele ends, and has none; for such reads run with --min-edge 0",
            matches(places)
        )
    } else if kept[0] > 0 && kept[1] == 0 {
        format!(
            "--min-coverage {} leaves none of the {}: every match covers less of its allele and flanks. Lower --min-coverage, or check that the reads hold the genes of the database",
            crate::frame::format_float(settings.min_coverage),
            matches(kept[0])
        )
    } else if kept[1] > 0 && kept[2] == 0 {
        format!(
            "Every one of the {} is one that chance alone could give: too few bases of an allele and its flanks, or too many differences in them. Check that the reads hold the genes of the database",
            matches(kept[1])
        )
    } else {
        return;
    };
    warn!("{none_left}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_line_on_the_result_fits_one_as_well_as_many() {
        assert_eq!(
            what_was_found(92, 11, 1, 867),
            "Reported in 92 donors: 11 known alleles and 1 sequence that is not in the database (867 rows)"
        );
        assert_eq!(
            what_was_found(1, 1, 0, 1),
            "Reported in 1 donor: 1 known allele and 0 sequences that are not in the database (1 row)"
        );
        assert_eq!(
            what_was_found(90, 48, 9, 2290),
            "Reported in 90 donors: 48 known alleles and 9 sequences that are not in the database (2,290 rows)"
        );
    }
}
