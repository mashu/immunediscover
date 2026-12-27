//! What the step that learns the flanks says about them.

use std::collections::{BTreeMap, HashMap};

use super::numbered;
use crate::align::chance::ChanceLimits;
use crate::commands::discover::alleles::flanks::contexts::Side;
use crate::commands::discover::alleles::flanks::versions::MIN_READS;
use crate::commands::discover::alleles::flanks::*;
use crate::commands::discover::alleles::junction::{Decided, TwoEnds};
use crate::commands::discover::alleles::said::Note;
use crate::logging::{some_of, with_thousands};
use crate::seq::{gene_of, Allele};

/// The first names of a list, for a message.
pub(crate) fn names(alleles: &[String]) -> String {
    some_of(alleles, 8)
}

/// What there is to say when reads are looked for with fewer differences
/// than were asked for, because the search would not end: for the
/// alleles that need reads near them and are held to one difference in
/// [`FEWEST_BASES_PER_DIFFERENCE`] bases.
pub(crate) fn what_is_not_looked_for(
    db: &[Allele],
    wanted: &[bool],
    chance: &[Option<usize>],
    settings: &ExtensionSettings,
) -> Option<Note> {
    let asked = settings.max_distance?;
    let held: Vec<usize> = (0..db.len())
        .filter(|&a| wanted[a] && held_back(db[a].sequence.len(), Some(asked), chance[a]))
        .collect();
    // The longest of them, and of equally long ones the first.
    let longest = *held
        .iter()
        .max_by_key(|&&a| (db[a].sequence.len(), std::cmp::Reverse(a)))?;
    Some(Note::warning(format!(
        "--flank-max-distance {asked} is more than is looked for. A read that holds no allele unchanged counts for an allele with at most one difference in {FEWEST_BASES_PER_DIFFERENCE} of its bases: {} for {} (alleles held to fewer differences than {asked}: {}). Looking for more would take hours. If the reads of a gene are further from all its alleles than that, the gene takes the flanks of another gene and its reads are named below among those whose flanks could not be cut off: it needs a database that is nearer to the donors",
        db[longest].sequence.len() / FEWEST_BASES_PER_DIFFERENCE,
        db[longest].name,
        with_thousands(held.len()),
    )))
}

/// What there is to say about how the alleles came by their flanks.
pub(crate) fn what_was_learned(
    db: &[Allele],
    flanks: &Flanks,
    near_reads: usize,
    settings: &ExtensionSettings,
) -> Vec<Note> {
    let mut notes = how_the_alleles_came_by_flanks(db, flanks, near_reads);
    if Counted::of(flanks).count(Source::Relative) > 0 {
        notes.push(genes_with_flanks_of_another_gene(db, flanks, settings));
    }
    // When nothing can be searched the run ends, and says this then.
    if !flanks.no_agreement.is_empty() && !flanks.subjects.is_empty() {
        notes.push(without_agreement_note(flanks, settings));
    }
    if !flanks.errors_of_others.is_empty() {
        notes.push(errors_of_others_note(flanks));
    }
    if !flanks.left_out.is_empty() {
        notes.push(left_out_note(flanks, settings));
    }
    notes.extend(flanks.two_ends.iter().map(two_ends_note));
    notes
}

/// The alleles with flanks, by where their flanks come from, and the
/// further versions of the flanks.
struct Counted {
    alleles: HashMap<Source, usize>,
    versions: usize,
}

impl Counted {
    fn of(flanks: &Flanks) -> Counted {
        let mut alleles: HashMap<Source, usize> = HashMap::new();
        let mut versions = 0usize;
        for subject in &flanks.subjects {
            if subject.name.ends_with(".f1") {
                *alleles.entry(subject.source).or_default() += 1;
            } else {
                versions += 1;
            }
        }
        Counted { alleles, versions }
    }

    fn count(&self, source: Source) -> usize {
        self.alleles.get(&source).copied().unwrap_or(0)
    }
}

/// How many alleles came by their flanks in each way.
fn how_the_alleles_came_by_flanks(db: &[Allele], flanks: &Flanks, near_reads: usize) -> Vec<Note> {
    let mut notes: Vec<Note> = Vec::new();
    let counted = Counted::of(flanks);
    let versions = counted.versions;
    let count = |source: Source| counted.count(source);
    let own = count(Source::Reads);
    notes.push(Note::info(format!(
        "Flanks: {} of {} {} in the reads unchanged and {} the flanks the reads show",
        with_thousands(own),
        numbered(db.len(), "allele", "alleles"),
        if own == 1 { "is" } else { "are" },
        if own == 1 { "has" } else { "have" },
    )));
    if versions > 0 {
        notes.push(Note::info(format!(
            "  {} of the flanks {} searched as well (other bases around the same allele in part of its reads)",
            numbered(versions, "further version", "further versions"),
            if versions == 1 { "is" } else { "are" },
        )));
    }
    let near = count(Source::NearReads) + count(Source::GeneNearReads);
    if near > 0 {
        notes.push(Note::info(format!(
            "  {} of genes that no read holds unchanged {} ({})",
            numbered(near, "allele", "alleles"),
            if near == 1 {
                "has the flanks of the reads nearest to it"
            } else {
                "have the flanks of the reads nearest to them"
            },
            numbered(near_reads, "read", "reads")
        )));
    }
    let (gene, relative) = (count(Source::Gene), count(Source::Relative));
    if gene + relative > 0 {
        notes.push(Note::info(format!(
            "  {} that the reads gave no flanks {}, {} those of the allele nearest to them",
            numbered(gene, "allele", "alleles"),
            if gene == 1 {
                "takes those of the other alleles of its gene"
            } else {
                "take those of the other alleles of their gene"
            },
            with_thousands(relative)
        )));
    }
    notes
}

/// The genes whose alleles take the flanks of the allele of another
/// gene nearest to them, each with the most differences at which their
/// reads were looked for.
fn genes_with_flanks_of_another_gene(
    db: &[Allele],
    flanks: &Flanks,
    settings: &ExtensionSettings,
) -> Note {
    // The genes are named: a gene of the plate that is among them is
    // one whose reads were not found, and nothing else would say so
    // where the reads of a short gene do not fit the flanks of
    // another gene at all.
    let lengths: HashMap<&str, usize> = db
        .iter()
        .map(|allele| (allele.name.as_str(), allele.sequence.len()))
        .collect();
    let mut limits = ChanceLimits::default();
    let mut looked_for: BTreeMap<&str, usize> = BTreeMap::new();
    for subject in &flanks.subjects {
        if subject.source != Source::Relative {
            continue;
        }
        let length = lengths.get(subject.allele.as_str()).copied().unwrap_or(0);
        let differences = tolerance_of(length, settings.max_distance, limits.of(length));
        let most = looked_for.entry(gene_of(&subject.allele)).or_insert(0);
        *most = (*most).max(differences);
    }
    let listed: Vec<String> = looked_for
        .iter()
        .map(|(gene, differences)| format!("{gene} ({differences})"))
        .collect();
    Note::info(format!(
        "  {} of which no read shows an allele, unchanged or with the differences in brackets at most, {} the flanks of another gene: {}. A gene that is not on the plate is rightly among them. A gene that is on the plate, in alleles further from the database than that, is found only where the flanks of the other gene fit its reads, and a short gene (D) then not at all: --flank-max-distance looks for reads with more differences",
        numbered(looked_for.len(), "gene", "genes"),
        if looked_for.len() == 1 { "takes" } else { "take" },
        names(&listed)
    ))
}

/// The alleles whose reads agree on no bases beside them, and what
/// becomes of them.
fn without_agreement_note(flanks: &Flanks, settings: &ExtensionSettings) -> Note {
    let then = if settings.lend {
        "Such an allele takes the flanks of the allele of another gene that is nearest to it, which need not fit its reads: the reads are matched, and those whose flanks cannot be cut off are counted below."
    } else {
        "Such an allele is not searched (--no-borrowed-flanks)."
    };
    Note::warning(format!(
        "{} {then} If the reads have no bases beside the gene that are the same in every read (reads cut to the gene), search such alleles as they are, in a run of their own: {AS_THEY_ARE}",
        no_agreement_message(&flanks.no_agreement)
    ))
}

/// The watched alleles whose reads were taken for reads of another
/// sequence with an error.
fn errors_of_others_note(flanks: &Flanks) -> Note {
    let one = flanks.errors_of_others.len() == 1;
    Note::info(format!(
        "  The reads that hold {} unchanged are far fewer than reads that show a sequence one base away in the same place. They were taken for those reads with a sequencing error and not used: {}",
        if one { "this short allele" } else { "these short alleles" },
        names(&flanks.errors_of_others)
    ))
}

/// A gene that ends in two places by its reads, which of them was taken
/// and why. Where nothing but the number of reads decided it is a
/// warning, and says what follows if the choice is wrong.
fn two_ends_note(ends: &TwoEnds) -> Note {
    let TwoEnds {
        gene,
        side,
        flank,
        between,
        between_is_gene,
        ..
    } = ends;
    let (place, after_between) = match side {
        Side::Before => ("before the first base", format!("{flank} + {between}")),
        Side::After => ("after the last base", format!("{between} + {flank}")),
    };
    let reads = |number: u64| numbered(number as usize, "read", "reads");
    let genes = |number: u64| numbered(number as usize, "other gene", "other genes");
    let seen = format!(
        "{gene} ends in two places by its reads: {place} of its alleles stands {flank} in {} and {after_between} in {}",
        reads(ends.at_once),
        reads(ends.after_between),
    );
    let (are, them) = match between.len() {
        1 => ("is taken for a base", "it"),
        _ => ("are taken for bases", "them"),
    };
    let taken = match between_is_gene {
        true => format!("{between} {are} of the gene (a read with {them} holds a longer sequence, and is reported with {them})"),
        false => format!("{between} {are} of the flank (a read with {them} is reported without {them})"),
    };
    let if_wrong = format!(
        "If that is wrong, its sequences are reported with {} too {}. An entry of the database that goes to the end of the gene decides it",
        numbered(between.len(), "base", "bases"),
        if *between_is_gene { "many" } else { "few" },
    );
    match ends.decided {
        Decided::ByGenes(alike) => Note::info(format!(
            "  {seen}. {taken}: the flanks of {} begin with {} too",
            genes(alike),
            ends.begins,
        )),
        Decided::ByEntry(alike) => Note::info(format!(
            "  {gene} ends before {between} in the {} beside its alleles, as a shorter entry of it in the database does: the flanks of {} begin with {} too. So {between} {are} of the flank",
            reads(ends.at_once),
            genes(alike),
            ends.begins,
        )),
        Decided::ByAlleles { here, there } => Note::info(format!(
            "  {seen}. {taken}: the flank begins so beside {} of the gene in the database, and otherwise beside {there}. No other gene tells where this one ends",
            numbered(here, "allele", "alleles"),
        )),
        Decided::ByReads => Note::warning(format!(
            "{seen}. {taken}, because more reads show it so: no other gene tells where this one ends, and its alleles in the database do not. {if_wrong}",
        )),
        Decided::AgainstGenes(alike) if *between_is_gene => Note::warning(format!(
            "{gene} may end before the end of its alleles in the database: they end {} {between}, with which the flanks of {} begin ({flank}), and {} {} show no flank between. {taken}, because no donor and no shorter entry of the database shows the gene without {them}. {if_wrong}",
            match side { Side::Before => "at their first base with", Side::After => "with" },
            genes(alike),
            reads(ends.at_once),
            if ends.at_once == 1 { "that holds one does" } else { "that hold one do" },
        )),
        Decided::AgainstGenes(alike) => Note::warning(format!(
            "{gene} may go on beyond its alleles in the database: {place} of its alleles stands {after_between} in {}, and the flanks of {} begin with {flank}. {taken}, because no donor shows the gene without {them}. {if_wrong}",
            reads(ends.after_between),
            genes(alike),
        )),
    }
}

/// The alleles that are not searched, and why.
fn left_out_note(flanks: &Flanks, settings: &ExtensionSettings) -> Note {
    let one = flanks.left_out.len() == 1;
    let it = if one { "it" } else { "them" };
    let why = if settings.lend {
        format!("the reads gave {it} no flanks, and no allele has flanks to lend {it}")
    } else {
        format!("the reads gave {it} no flanks, and --no-borrowed-flanks keeps {it} from taking the flanks of other alleles")
    };
    Note::info(format!(
        "  {} {} not searched ({why}): {}",
        numbered(flanks.left_out.len(), "allele", "alleles"),
        if one { "is" } else { "are" },
        names(&flanks.left_out)
    ))
}

/// The options of a run that searches the alleles as they are, as every
/// message proposes them for reads that were cut to the gene. Such a
/// read ends where the allele ends, so the run cannot ask for bases
/// between the two (`--min-edge`, which the preset for D genes sets).
pub const AS_THEY_ARE: &str = "--flank-before 0 --flank-after 0 --min-edge 0 (a read that was cut to the gene ends where the allele ends, so --min-edge has to be 0)";

/// What the reads show of the alleles of `no_agreement`: that at least
/// [`MIN_READS`] reads hold each of them unchanged, and that these reads
/// do not agree on the bases beside it. The alleles with most reads are
/// named first.
pub fn no_agreement_message(no_agreement: &[(String, usize)]) -> String {
    let mut ordered: Vec<&(String, usize)> = no_agreement.iter().collect();
    ordered.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let listed: Vec<String> = ordered
        .iter()
        .map(|(name, reads)| format!("{name} ({})", numbered(*reads, "read", "reads")))
        .collect();
    let (alleles, hold) = match no_agreement.len() {
        1 => ("1 allele".to_string(), "it"),
        several => (
            format!("{} alleles", with_thousands(several)),
            "one of them",
        ),
    };
    format!(
        "Reads hold {alleles} unchanged, but the reads that hold {hold} do not agree on the bases beside it: no {MIN_READS} of them show the same bases there (the reads end at the allele, or every read has other bases there). So these reads gave no flanks: {}.",
        names(&listed),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The flanks of alleles: name in the search database, and source.
    fn learned(subjects: &[(&str, Source)]) -> Flanks {
        let subjects = subjects.iter().map(|&(name, source)| Subject {
            name: name.to_string(),
            allele: name[..name.len() - 3].to_string(),
            prefix: "ACGT".to_string(),
            suffix: "ACGT".to_string(),
            reads: 30,
            source,
        });
        Flanks {
            subjects: subjects.collect(),
            left_out: Vec::new(),
            errors_of_others: Vec::new(),
            no_agreement: Vec::new(),
            two_ends: Vec::new(),
            notes: Vec::new(),
        }
    }

    #[test]
    fn further_versions_are_counted_apart_from_the_alleles_and_none_is_not_said() {
        let db = [
            Allele::new("G1*01", "ACGTACGT"),
            Allele::new("G1*02", "ACGTACGA"),
        ];
        let said = |subjects: &[(&str, Source)]| -> Vec<String> {
            how_the_alleles_came_by_flanks(&db, &learned(subjects), 0)
                .into_iter()
                .map(|note| note.text)
                .collect()
        };
        let one =
            "Flanks: 1 of 2 alleles is in the reads unchanged and has the flanks the reads show";
        assert_eq!(said(&[("G1*01.f1", Source::Reads)]), [one]);
        assert_eq!(
            said(&[("G1*01.f1", Source::Reads), ("G1*01.f2", Source::Reads)]),
            [
                one,
                "  1 further version of the flanks is searched as well (other bases around the same allele in part of its reads)"
            ]
        );
    }
}
