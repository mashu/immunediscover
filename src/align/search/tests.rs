//! Tests of the search.

use super::*;
use crate::align::chance::chance_limit;
use crate::align::edits::share_of;
use crate::align::seeds::WordIndex;
use crate::logging::Progress;
use crate::seq::dna::reverse_complement;

struct Dice(u64);

impl Dice {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, limit: usize) -> usize {
        (self.next() % limit as u64) as usize
    }

    fn sequence(&mut self, length: usize) -> String {
        (0..length)
            .map(|_| b"ACGT"[self.below(4)] as char)
            .collect()
    }

    fn substituted(&mut self, sequence: &str, at: &[usize]) -> String {
        let mut bytes = sequence.as_bytes().to_vec();
        for &position in at {
            bytes[position] = match bytes[position] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        String::from_utf8(bytes).unwrap()
    }
}

/// Five genes of 300 bases with three alleles each, one or two
/// substitutions apart.
fn alleles(dice: &mut Dice) -> Vec<(String, String)> {
    let length = 300;
    let mut alleles = Vec::new();
    for gene in 1..=5 {
        let first = dice.sequence(length);
        let second = dice.substituted(&first, &[length / 5]);
        let third = dice.substituted(&first, &[length / 5, 2 * length / 3]);
        for (number, sequence) in [first, second, third].into_iter().enumerate() {
            alleles.push((format!("IGHV{gene}-1*0{}", number + 1), sequence));
        }
    }
    alleles
}

fn read_of(dice: &mut Dice, allele: &str) -> String {
    let (before, after) = (20 + dice.below(60), 20 + dice.below(60));
    format!("{}{allele}{}", dice.sequence(before), dice.sequence(after))
}

/// Families of genes a tenth apart, each gene with alleles a few
/// substitutions apart and one allele that lacks two bases: what makes
/// real databases hard.
fn families(dice: &mut Dice) -> Vec<(String, String)> {
    let mut alleles = Vec::new();
    for family in 1..=3 {
        let ancestor = dice.sequence(150);
        for gene in 1..=3 {
            let mut first = ancestor.clone();
            for _ in 0..15 {
                let at = dice.below(first.len());
                first = dice.substituted(&first, &[at]);
            }
            let mut sequences = vec![first.clone()];
            for _ in 0..5 {
                let mut allele = first.clone();
                for _ in 0..1 + dice.below(3) {
                    let at = dice.below(allele.len());
                    allele = dice.substituted(&allele, &[at]);
                }
                sequences.push(allele);
            }
            let mut shorter = first.clone();
            let at = 20 + dice.below(100);
            shorter.replace_range(at..at + 2, "");
            sequences.push(shorter);
            for (number, sequence) in sequences.into_iter().enumerate() {
                alleles.push((format!("IGHV{family}-{gene}*0{}", number + 1), sequence));
            }
        }
    }
    alleles
}

fn database_of(alleles: &[(String, String)]) -> Database {
    Database::new(alleles.iter().map(|(n, s)| (n.as_str(), s))).unwrap()
}

/// Whether two letters are the same base, written out: an N says
/// nothing, a letter is the same as itself whatever its case.
fn same(a: u8, b: u8) -> Option<bool> {
    let (a, b) = (a.to_ascii_uppercase(), b.to_ascii_uppercase());
    if a == b'N' || b == b'N' {
        None
    } else {
        Some(a == b)
    }
}

/// What a difference and a base beyond the read cost with the scores of
/// `settings`: what two equal bases score more than two different ones,
/// and what two equal bases score.
fn costs_of(settings: &Settings) -> (i64, i64) {
    let scoring = &settings.scoring;
    (
        i64::from(scoring.matched - scoring.mismatched),
        i64::from(scoring.matched),
    )
}

/// Least cost of laying `subject` on `read` by the plain dynamic
/// programme over every cell, and the fewest subject bases left beyond
/// the read at that cost. A pair with an N costs nothing.
fn least_cost(subject: &[u8], read: &[u8], (difference, beyond): (i64, i64)) -> (i64, usize) {
    let (m, n) = (subject.len(), read.len());
    // (cost, bases beyond the start of the read)
    let mut row: Vec<(i64, usize)> = vec![(0, 0); n + 1];
    let mut least = (i64::MAX, 0);
    for i in 1..=m {
        // Bases of the subject lie beyond the read only where the read
        // ends: before its first base, or after its last.
        let mut next = vec![(i64::MAX / 4, 0); n + 1];
        next[0] = (beyond * i as i64, i).min((row[0].0 + difference, row[0].1));
        for j in 1..=n {
            let pair = match same(subject[i - 1], read[j - 1]) {
                Some(false) => difference,
                _ => 0,
            };
            next[j] = [
                (row[j - 1].0 + pair, row[j - 1].1),
                (row[j].0 + difference, row[j].1),
                // A base of the read without a partner, never before the
                // first base of the subject.
                (next[j - 1].0 + difference, next[j - 1].1),
            ]
            .into_iter()
            .min()
            .unwrap();
        }
        row = next;
        // The rest of the subject beyond the end of the read.
        let rest = m - i;
        least = least.min((row[n].0 + beyond * rest as i64, row[n].1 + rest));
    }
    // At least one base of the subject lies inside the read.
    least.min(*row[1..].iter().min().unwrap())
}

/// A subject laid on a read: its number, whether on the read turned,
/// its differences and its bases beyond the read.
type Laid = (usize, bool, usize, usize);

/// The nearest subject by the plain programme over every subject and
/// both orientations. Nearest is the least cost per base; of equally
/// near subjects the longer, then the first, then the read as written.
fn reference(database: &Database, read: &str, settings: &Settings) -> Laid {
    let costs = costs_of(settings);
    let forward = read.as_bytes().to_vec();
    let reverse = reverse_complement(read).unwrap().into_bytes();
    let mut nearest: Option<((i64, i64), Laid)> = None;
    for (number, subject) in database.subjects().iter().enumerate() {
        for (minus_strand, oriented) in [(false, &forward), (true, &reverse)] {
            let (cost, beyond) = least_cost(&subject.sequence, oriented, costs);
            let length = subject.sequence.len() as i64;
            let nearer = nearest.as_ref().is_none_or(|((held, held_length), _)| {
                (cost * held_length, -length) < (held * length, -held_length)
            });
            if nearer {
                let differences = ((cost - beyond as i64 * costs.1) / costs.0) as usize;
                nearest = Some(((cost, length), (number, minus_strand, differences, beyond)));
            }
        }
    }
    nearest.unwrap().1
}

/// Check that the columns of a hit say the truth about the two
/// sequences, and that its numbers are those of its columns.
fn assert_consistent(hit: &Hit, database: &Database, read: &str) {
    let subject = &database.subject(hit.subject).sequence;
    let oriented = if hit.minus_strand {
        reverse_complement(read).unwrap()
    } else {
        read.to_string()
    };
    let oriented = oriented.as_bytes();
    let (mut i, mut j) = (hit.path.subject_start, hit.path.read_start);
    for op in &hit.path.ops {
        match op {
            Op::Match => assert_eq!(same(subject[i], oriented[j]), Some(true)),
            Op::Mismatch => assert_eq!(same(subject[i], oriented[j]), Some(false)),
            Op::Unread => assert_eq!(same(subject[i], oriented[j]), None),
            _ => {}
        }
        i += usize::from(*op != Op::Insertion);
        j += usize::from(*op != Op::Deletion);
    }
    assert_eq!((i, j), (hit.path.subject_end, hit.path.read_end));
    // A subject is left out only where the read ends.
    assert!(hit.path.subject_start == 0 || hit.path.read_start == 0);
    assert!(hit.path.subject_end == subject.len() || hit.path.read_end == oriented.len());
}

#[test]
fn every_read_finds_its_allele_on_either_strand() {
    let mut dice = Dice(0xA5A5_5A5A_1234_5678);
    let alleles = alleles(&mut dice);
    let database = database_of(&alleles);
    let mut scratch = Scratch::default();
    let settings = Settings::default();
    for (number, (_, allele)) in alleles.iter().enumerate() {
        let read = read_of(&mut dice, allele);
        let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
        assert_eq!(hit.subject, number);
        assert!(!hit.minus_strand);
        assert_eq!(hit.path.differences(), 0);
        let (start, end) = hit.read_range();
        assert_eq!(&read[start..end], allele);

        let turned = reverse_complement(&read).unwrap();
        let hit = database.best_hit(&turned, &settings, &mut scratch).unwrap();
        assert_eq!(hit.subject, number);
        assert!(hit.minus_strand);
        let (start, end) = hit.read_range();
        assert_eq!(reverse_complement(&turned[start..end]).unwrap(), *allele);
    }
}

#[test]
fn a_read_between_two_alleles_goes_to_the_nearer_one() {
    let mut dice = Dice(0x0123_4567_89AB_CDEF);
    let alleles = alleles(&mut dice);
    let database = database_of(&alleles);
    // The third allele of the second gene, with one new substitution.
    let novel = dice.substituted(&alleles[5].1, &[120]);
    let read = read_of(&mut dice, &novel);
    let hit = database
        .best_hit(&read, &Settings::default(), &mut Scratch::default())
        .unwrap();
    assert_eq!(database.subject(hit.subject).name, "IGHV2-1*03");
    assert_eq!(hit.path.mismatches(), 1);
    assert_eq!(hit.path.cigar(), "120=1X179=");
}

#[test]
fn equally_near_alleles_are_decided_by_database_order() {
    let mut dice = Dice(0x1111_2222_3333_4444);
    let alleles = alleles(&mut dice);
    let database = database_of(&alleles);
    // Half way between the second and the third allele of a gene: the
    // read has neither the base of *02 nor that of *03 at position 200.
    let mut bytes = alleles[1].1.as_bytes().to_vec();
    let (second, third) = (bytes[200], alleles[2].1.as_bytes()[200]);
    bytes[200] = *b"ACGT"
        .iter()
        .find(|&&b| b != second && b != third)
        .unwrap();
    let read = read_of(&mut dice, std::str::from_utf8(&bytes).unwrap());
    let hit = database
        .best_hit(&read, &Settings::default(), &mut Scratch::default())
        .unwrap();
    assert_eq!(database.subject(hit.subject).name, "IGHV1-1*02");
}

/// A read of `allele` with random changes: substitutions, a base too
/// many or too few, an N, a stretch missing, also at the very ends; the
/// gene at the end of the read, near it or far inside, and some reads
/// stopping inside the gene.
fn changed_read(dice: &mut Dice, allele: &str, round: usize) -> String {
    let mut sequence = allele.to_string();
    // Substitutions: none, a few, or so many that nothing matches.
    let changes = [0, 0, 1, 1, 2, 3, 5, 12, 30][dice.below(9)];
    for _ in 0..changes {
        let at = dice.below(sequence.len());
        sequence = dice.substituted(&sequence, &[at]);
    }
    match dice.below(10) {
        0 => {
            let at = dice.below(sequence.len() + 1);
            sequence.insert(at, b"ACGT"[dice.below(4)] as char);
        }
        1 => {
            let at = dice.below(sequence.len() - 2);
            let length = 1 + dice.below(2);
            sequence.replace_range(at..at + length, "");
        }
        2 => {
            let at = dice.below(sequence.len());
            sequence.replace_range(at..at + 1, "N");
        }
        3 => {
            // A stretch missing near one end.
            let length = 5 + dice.below(15);
            let from_end = dice.below(25);
            let at = if dice.below(2) == 0 {
                from_end
            } else {
                sequence.len() - from_end - length
            };
            sequence.replace_range(at..at + length, "");
        }
        _ => {}
    }
    let margins = [0, 1, 2, 5, 13, 40];
    let (left, right) = (dice.below(margins.len()), dice.below(margins.len()));
    let before = dice.sequence(margins[left]);
    let after = dice.sequence(margins[right]);
    let mut read = format!("{before}{sequence}{after}");
    match dice.below(10) {
        0 => read.truncate(read.len() - after.len() - 1 - dice.below(60)),
        1 => {
            read.drain(..before.len() + 1 + dice.below(60));
        }
        _ => {}
    }
    if round.is_multiple_of(2) {
        read = reverse_complement(&read).unwrap();
    }
    read
}

#[test]
fn the_nearest_allele_is_the_one_the_plain_programme_finds() {
    let mut dice = Dice(0x600D_F00D_0BAD_CAFE);
    let alleles = families(&mut dice);
    let database = database_of(&alleles);
    // The alleles of a gene share a group; the shorter one stands alone.
    assert_eq!(database.groups(), 18);
    let rounds: usize = std::env::var("IMMUNEDISCOVER_STRESS")
        .ok()
        .and_then(|text| text.parse().ok())
        .unwrap_or(60);
    let settings = Settings {
        min_identity: 0.8,
        min_coverage: 0.5,
        ..Settings::default()
    };
    let mut scratch = Scratch::default();
    let mut checked = 0;
    for round in 0..rounds {
        let (_, allele) = &alleles[dice.below(alleles.len())];
        let read = changed_read(&mut dice, allele, round);
        let found = database.best_hit(&read, &settings, &mut scratch);
        if let Some(hit) = &found {
            assert_consistent(hit, &database, &read);
        }
        // Far from every allele (more than one difference in ten bases
        // of what the read holds of it) few words are shared and the
        // nearest allele may be missed; at the limits of `settings` it is
        // the limits that decide. Well inside both, the search must name
        // the nearest allele.
        let (subject, minus_strand, differences, beyond) = reference(&database, &read, &settings);
        let length = database.subject(subject).sequence.len();
        let unread = read.bytes().filter(|&letter| letter == b'N').count();
        if 5 * beyond > 2 * length || 10 * differences > length - beyond - unread {
            continue;
        }
        checked += 1;
        let hit = found.unwrap_or_else(|| panic!("round {round}: no match for {read}"));
        let name = |number: usize| database.subject(number).name.as_str();
        let context = format!(
            "round {round}: {differences} differences, {beyond} beyond, read {read}, found {} {}",
            name(hit.subject),
            hit.path.cigar()
        );
        // The nearest allele, exactly, whether it lies whole inside the
        // read or the read ends inside it; and the alignment shows the
        // differences and the bases beyond that make it the nearest.
        assert_eq!(
            (name(hit.subject), hit.minus_strand),
            (name(subject), minus_strand),
            "{context}"
        );
        let (difference, beyond_cost) = costs_of(&settings);
        let shown = difference * hit.path.differences() as i64
            + beyond_cost * (length - hit.subject_span()) as i64;
        let least = differences as i64 * difference + beyond as i64 * beyond_cost;
        assert_eq!(shown, least, "{context}");
        // The limits are kept by what is shown.
        assert!(hit.identity() >= settings.min_identity, "{context}");
        assert!(
            hit.subject_span() as f64 >= settings.min_coverage * length as f64,
            "{context}"
        );
    }
    assert!(checked * 2 > rounds, "{checked} of {rounds}");
}

#[test]
fn how_alleles_are_grouped_does_not_change_what_is_found() {
    // The groups of the index only spare work: with none, with the usual
    // ones and with groups of alleles forty bases apart, every read gets
    // the same row.
    let mut dice = Dice(0x0000_6A0B_0000_0001);
    let alleles = families(&mut dice);
    let databases: Vec<Database> = [0, WordIndex::RADIUS, 40]
        .into_iter()
        .map(|radius| {
            Database::with_radius(alleles.iter().map(|(n, s)| (n.as_str(), s)), radius).unwrap()
        })
        .collect();
    assert!(databases[0].groups() > databases[1].groups());
    assert!(databases[1].groups() > databases[2].groups());
    let reads: Vec<String> = (0..120)
        .map(|round| {
            let (_, allele) = &alleles[dice.below(alleles.len())];
            changed_read(&mut dice, allele, round)
        })
        .collect();
    let reads: Vec<&str> = reads.iter().map(String::as_str).collect();
    for settings in [
        Settings::default(),
        Settings {
            min_identity: 0.7,
            min_coverage: 0.2,
            ..Settings::default()
        },
    ] {
        let found: Vec<Hits> = databases
            .iter()
            .map(|database| database.search(&reads, &settings))
            .collect();
        assert!(found[0].matched() > 40);
        for read in 0..reads.len() {
            assert_eq!(found[0].get(read), found[1].get(read), "read {read}");
            assert_eq!(found[0].get(read), found[2].get(read), "read {read}");
        }
    }
}

#[test]
fn a_stretch_missing_near_either_end_of_the_allele_is_counted_as_it_is() {
    let mut dice = Dice(0x000A_1100_0000_0001);
    let allele = dice.sequence(300);
    let mut scratch = Scratch::default();
    let costs = costs_of(&Settings::default());
    for side in ["start", "end"] {
        for kept in 11..=20 {
            for missing in [13, 14, 15] {
                let at = if side == "start" {
                    kept
                } else {
                    300 - kept - missing
                };
                let short = format!("{}{}", &allele[..at], &allele[at + missing..]);
                // A second allele: the allele without those bases, with
                // sixteen substitutions. The read lacks fifteen bases of
                // the first allele (at most 15 differences in 300 bases,
                // a cost of 75 per 300) and differs from the second in
                // sixteen places (80 per 285): the first allele is
                // nearer.
                let places: Vec<usize> = (0..16).map(|k| 40 + k * 14).collect();
                let other = dice.substituted(&short, &places);
                let database =
                    Database::new([("A*01", allele.as_str()), ("B*01", other.as_str())]).unwrap();
                let flank = 40 + dice.below(8);
                let read = format!("{}{short}{}", dice.sequence(flank), dice.sequence(50));
                let context = format!("{missing} bases missing {kept} from the {side}");
                for minus_strand in [false, true] {
                    let read = if minus_strand {
                        reverse_complement(&read).unwrap()
                    } else {
                        read.clone()
                    };
                    let oriented = if minus_strand {
                        reverse_complement(&read).unwrap()
                    } else {
                        read.clone()
                    };
                    let (least, beyond) = least_cost(allele.as_bytes(), oriented.as_bytes(), costs);
                    assert!(least <= 75 && beyond == 0, "{context}");
                    // -i 0.95 allows 15 differences in 300 bases.
                    for min_identity in [0.8, 0.95] {
                        let settings = Settings {
                            min_identity,
                            ..Settings::default()
                        };
                        let hit = database
                            .best_hit(&read, &settings, &mut scratch)
                            .unwrap_or_else(|| panic!("{context}: no row at {min_identity}"));
                        assert_eq!(database.subject(hit.subject).name, "A*01", "{context}");
                        assert_eq!(hit.minus_strand, minus_strand, "{context}");
                        assert_eq!(
                            costs.0 * hit.path.differences() as i64,
                            least,
                            "{context}: {}",
                            hit.path.cigar()
                        );
                        assert_eq!(hit.subject_span(), 300, "{context}");
                        assert_consistent(&hit, &database, &read);
                    }
                }
            }
        }
    }
}

#[test]
fn a_read_that_ends_inside_the_allele_holds_only_what_it_holds() {
    let mut dice = Dice(0x000A_1200_0000_0001);
    let allele = dice.sequence(100);
    let database = Database::new([("G*01", allele.as_str())]).unwrap();
    let mut scratch = Scratch::default();
    let whole = format!("{}{allele}{}", dice.sequence(30), dice.sequence(30));
    let ends_early = format!("{}{}", dice.sequence(30), &allele[..95]);
    let starts_late = format!("{}{}", &allele[5..], dice.sequence(30));
    for min_coverage in [1.0, 0.97, 0.9] {
        let settings = Settings {
            min_identity: 0.9,
            min_coverage,
            ..Settings::default()
        };
        let hit = database.best_hit(&whole, &settings, &mut scratch).unwrap();
        assert_eq!((hit.subject_span(), hit.path.cigar()), (100, "100=".into()));
        // Five of the hundred bases lie beyond the read: what costs
        // least. Five deleted bases would cost more, and are not shown
        // to make the read pass.
        for read in [&ends_early, &starts_late] {
            let found = database.best_hit(read, &settings, &mut scratch);
            if min_coverage > 0.95 {
                assert_eq!(found, None, "{min_coverage}");
            } else {
                let hit = found.unwrap();
                assert_eq!((hit.subject_span(), hit.path.cigar()), (95, "95=".into()));
            }
        }
    }
    // Two differences cost as much as five bases beyond the read. The
    // read holds the whole allele with two substitutions, and its end
    // is the end of the read: the alignment that costs least has the
    // two substitutions, and the read passes whatever coverage is
    // asked for.
    let changed = dice.substituted(&allele, &[97, 98]);
    let read = format!("{}{changed}", dice.sequence(30));
    for min_coverage in [1.0, 0.9] {
        let settings = Settings {
            min_identity: 0.9,
            min_coverage,
            ..Settings::default()
        };
        let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
        assert_eq!(hit.subject_span(), 100);
        assert_eq!(hit.path.cigar(), "97=2X1=");
    }
}

#[test]
fn a_base_that_was_not_read_says_nothing() {
    let mut dice = Dice(0x00AB_CDEF_0BAD_1DEA);
    let allele = dice.sequence(120);
    // The second allele has N where the first has a base.
    let with_n = format!("{}N{}", &allele[..70], &allele[71..]);
    let database =
        Database::new([("gene*01", allele.as_str()), ("gene*02", with_n.as_str())]).unwrap();
    let mut scratch = Scratch::default();
    let settings = Settings::default();
    let (before, after) = (dice.sequence(30), dice.sequence(30));
    // A read with N at that place is no difference from either allele:
    // the two are equally near, and the first is named. The pair with
    // the N is neither equal nor different.
    let read = format!("{before}{with_n}{after}");
    for read in [
        read.clone(),
        reverse_complement(&read).unwrap(),
        read.to_lowercase(),
    ] {
        let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
        assert_eq!(database.subject(hit.subject).name, "gene*01");
        assert_eq!(hit.path.cigar(), "70=1M49=");
        assert_eq!((hit.path.differences(), hit.path.unread()), (0, 1));
        // 119 bases are compared, all equal; the allele is covered.
        assert_eq!(hit.identity(), 1.0);
        assert_eq!(hit.subject_span(), 120);
    }
    // The base of the first allele: that allele lies in the read.
    let read = format!("{before}{allele}{after}");
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!((hit.subject, hit.path.cigar()), (0, "120=".into()));
    // Another base: one difference from the first allele, none from the
    // second, which is nearer.
    let other = dice.substituted(&allele, &[70]);
    let read = format!("{before}{other}{after}");
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!((hit.subject, hit.path.cigar()), (1, "70=1M49=".into()));
    // Any other letter is a letter like a base: the same only as itself.
    let read = format!("{before}{}R{}{after}", &allele[..70], &allele[71..]);
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!((hit.subject, hit.path.cigar()), (1, "70=1M49=".into()));
    let database = Database::new([("gene*01", allele.as_str())]).unwrap();
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!(hit.path.cigar(), "70=1X49=");
}

#[test]
fn bases_that_were_not_read_leave_fewer_bases_to_judge_by() {
    let mut dice = Dice(0x00AB_CDEF_0BAD_1DEB);
    let allele = dice.sequence(100);
    let database = Database::new([("gene*01", allele.as_str())]).unwrap();
    let mut scratch = Scratch::default();
    let settings = Settings {
        min_identity: 0.9,
        ..Settings::default()
    };
    // Ten substitutions in a hundred bases are one in ten. With twenty of
    // the other bases not read, ten differences in eighty compared bases
    // are more than one in ten; nine in eighty are not. The bases that
    // were not read still lie inside the read: the coverage is whole.
    let substituted: Vec<usize> = (0..10).map(|k| 5 + 9 * k).collect();
    let unread: Vec<usize> = (0..20).map(|k| 4 + 3 * k).collect();
    assert!(unread.iter().all(|at| !substituted.contains(at)));
    let read_with = |dice: &mut Dice, substitutions: usize, unread: &[usize]| {
        let mut bytes = dice
            .substituted(&allele, &substituted[..substitutions])
            .into_bytes();
        for &at in unread {
            bytes[at] = b'N';
        }
        let read = String::from_utf8(bytes).unwrap();
        format!("{}{read}{}", dice.sequence(40), dice.sequence(40))
    };
    let read = read_with(&mut dice, 10, &[]);
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!(hit.path.differences(), 10);
    let read = read_with(&mut dice, 10, &unread);
    assert_eq!(database.best_hit(&read, &settings, &mut scratch), None);
    let read = read_with(&mut dice, 8, &unread);
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!((hit.path.differences(), hit.path.unread()), (8, 20));
    assert_eq!(hit.identity(), 72.0 / 80.0);
    assert_eq!(hit.subject_span(), 100);
}

#[test]
fn a_sequence_that_chance_finds_unchanged_matches_nothing() {
    let mut dice = Dice(0x0C4A_4CE0_0000_0001);
    let (tiny, short) = (dice.sequence(14), dice.sequence(15));
    let database = Database::new([("tiny", &tiny), ("short", &short)]).unwrap();
    let named: Vec<&str> = database
        .never_matched()
        .iter()
        .map(|subject| subject.name.as_str())
        .collect();
    assert_eq!(named, ["tiny"]);
    let mut scratch = Scratch::default();
    let settings = Settings {
        min_identity: 0.5,
        ..Settings::default()
    };
    // Fourteen bases lie in reads by chance: unchanged, on either strand,
    // they are no match.
    let read = format!("{}{tiny}{}", dice.sequence(40), dice.sequence(40));
    assert_eq!(database.best_hit(&read, &settings, &mut scratch), None);
    let turned = reverse_complement(&read).unwrap();
    assert_eq!(database.best_hit(&turned, &settings, &mut scratch), None);
    // Fifteen do not, as long as none of them differs.
    let read = format!("{}{short}{}", dice.sequence(40), dice.sequence(40));
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!((hit.subject, hit.path.differences()), (1, 0));
    let changed = dice.substituted(&short, &[7]);
    let read = format!("{}{changed}{}", dice.sequence(40), dice.sequence(40));
    assert_eq!(database.best_hit(&read, &settings, &mut scratch), None);
    // Nor as long as one of them was not read: fifteen bases are what
    // chance does not give, fourteen are what it gives.
    let unread = format!("{}N{}", &short[..7], &short[8..]);
    let read = format!("{}{unread}{}", dice.sequence(40), dice.sequence(40));
    assert_eq!(database.best_hit(&read, &settings, &mut scratch), None);
}

#[test]
fn a_short_sequence_may_differ_as_little_as_chance_does_not_produce() {
    let mut dice = Dice(0x0C4A_4CE0_0000_0002);
    // Twenty bases: one difference is evidence, two are chance, although
    // the identity asked for would let four pass.
    let allele = dice.sequence(20);
    assert_eq!(chance_limit(20), Some(1));
    let database = Database::new([("short", &allele)]).unwrap();
    let mut scratch = Scratch::default();
    let settings = Settings {
        min_identity: 0.8,
        ..Settings::default()
    };
    let (before, after) = (dice.sequence(50), dice.sequence(50));
    let with = |changed: &str| format!("{before}{changed}{after}");
    let one = dice.substituted(&allele, &[9]);
    let hit = database
        .best_hit(&with(&one), &settings, &mut scratch)
        .unwrap();
    assert_eq!(hit.path.differences(), 1);
    let two = dice.substituted(&allele, &[4, 13]);
    assert_eq!(
        database.best_hit(&with(&two), &settings, &mut scratch),
        None
    );
    // The same where the read ends inside the allele: the bases that lie
    // in the read are what counts. Sixteen unchanged bases are evidence,
    // sixteen with a difference are not.
    let settings = Settings {
        min_coverage: 0.5,
        ..settings
    };
    let read = format!("{before}{}", &allele[..16]);
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!((hit.subject_span(), hit.path.differences()), (16, 0));
    let read = format!("{before}{}", &one[..16]);
    assert_eq!(database.best_hit(&read, &settings, &mut scratch), None);
}

#[test]
fn a_match_that_chance_gives_does_not_hide_the_allele_of_the_read() {
    let mut dice = Dice(0x0C4A_4CE0_0000_0003);
    let (short, long) = (dice.sequence(20), dice.sequence(300));
    let database = Database::new([("short", &short), ("long", &long)]).unwrap();
    let mut scratch = Scratch::default();
    let settings = Settings {
        min_identity: 0.8,
        min_coverage: 0.5,
        ..Settings::default()
    };
    // The read ends in the middle of the long allele, and before it lie
    // the twenty bases of the short one with two of them changed: per
    // base that costs less than half an allele beyond the read, but it
    // is what chance gives.
    let chance_match = dice.substituted(&short, &[5, 14]);
    let read = format!(
        "{}{chance_match}{}{}",
        dice.sequence(30),
        dice.sequence(30),
        &long[..160]
    );
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!(database.subject(hit.subject).name, "long");
    assert_eq!((hit.subject_span(), hit.path.differences()), (160, 0));
}

#[test]
fn a_short_allele_is_found_whatever_way_its_differences_are_spread() {
    let mut dice = Dice(0x0C4A_4CE0_0000_0004);
    // Thirty-six bases with every ninth changed share no word of ten
    // bases with the read; fifty-eight with every eighth neither.
    for (length, every) in [(36usize, 9usize), (58, 8)] {
        let allele = dice.sequence(length);
        let database = Database::new([("allele", &allele)]).unwrap();
        let places: Vec<usize> = (every - 1..length).step_by(every).collect();
        let changed = dice.substituted(&allele, &places);
        assert!(places.len() <= chance_limit(length).unwrap());
        let read = format!("{}{changed}{}", dice.sequence(45), dice.sequence(45));
        let settings = Settings {
            min_identity: 0.8,
            ..Settings::default()
        };
        let mut scratch = Scratch::default();
        for read in [read.clone(), reverse_complement(&read).unwrap()] {
            let hit = database
                .best_hit(&read, &settings, &mut scratch)
                .unwrap_or_else(|| panic!("{length} bases, {} differences", places.len()));
            assert_eq!(hit.path.differences(), places.len());
            assert_eq!(hit.subject_span(), length);
        }
    }
}

#[test]
fn an_allele_that_lies_unchanged_in_the_read_is_named_at_once() {
    let mut dice = Dice(0x0DDB_A11A_D5EE_D5ED);
    let gene = dice.sequence(120);
    let part = gene[10..90].to_string();
    let other = dice.sequence(120);
    let with_n = format!("{}N{}", &other[..60], &other[61..]);
    let database = Database::new([
        ("part", part.as_str()),
        ("gene*01", gene.as_str()),
        ("gene*02", gene.as_str()),
        ("other", with_n.as_str()),
    ])
    .unwrap();
    let scoring = Scoring::default();
    let settings = Settings::default();
    let mut scratch = Scratch::default();

    // The longest allele that fits wins, then the first of the database.
    let read = format!("{}{gene}{}", dice.sequence(33), dice.sequence(21));
    let hit = database
        .unchanged_subject(read.as_bytes(), &scoring)
        .unwrap();
    assert_eq!(database.subject(hit.subject).name, "gene*01");
    assert_eq!((hit.read_range(), hit.minus_strand), ((33, 153), false));
    assert_eq!(hit.path.cigar(), "120=");
    assert_eq!(database.best_hit(&read, &settings, &mut scratch), Some(hit));

    // On the other strand, with the position in the read as written.
    let turned = reverse_complement(&read).unwrap();
    let hit = database
        .unchanged_subject(turned.as_bytes(), &scoring)
        .unwrap();
    assert_eq!(database.subject(hit.subject).name, "gene*01");
    assert_eq!((hit.read_range(), hit.minus_strand), ((21, 141), true));
    assert_eq!(hit.segment(&turned), gene);

    // Only the shorter allele lies in this read unchanged. The allele
    // with the N is longer, and might cost nothing too: it is not named
    // at once. The search names the shorter allele.
    let read = format!("{}{part}{}", dice.sequence(15), dice.sequence(15));
    assert!(database
        .unchanged_subject(read.as_bytes(), &scoring)
        .is_none());
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!(database.subject(hit.subject).name, "part");
    assert_eq!(
        (hit.read_range(), hit.path.cigar()),
        ((15, 95), "80=".into())
    );
    // Without it, the shorter allele is named at once.
    let plain = Database::new([("part", part.as_str()), ("gene*01", gene.as_str())]).unwrap();
    let hit = plain.unchanged_subject(read.as_bytes(), &scoring).unwrap();
    assert_eq!(plain.subject(hit.subject).name, "part");
    // An allele with another letter that is no base costs nothing only
    // where the read holds that letter: it does not stand in the way.
    let with_r = format!("{}R{}", &other[..60], &other[61..]);
    let database_r = Database::new([("part", part.as_str()), ("other", with_r.as_str())]).unwrap();
    let hit = database_r
        .unchanged_subject(read.as_bytes(), &scoring)
        .unwrap();
    assert_eq!(database_r.subject(hit.subject).name, "part");
    let read_r = format!("{}{with_r}{}", dice.sequence(15), dice.sequence(15));
    assert!(database_r
        .unchanged_subject(read_r.as_bytes(), &scoring)
        .is_none());
    let hit = database_r
        .best_hit(&read_r, &settings, &mut scratch)
        .unwrap();
    assert_eq!((hit.subject, hit.path.cigar()), (1, "120=".into()));

    // A read with a difference is not named here, and not lost: the
    // search that follows finds its allele.
    let changed = dice.substituted(&gene, &[50]);
    let read = format!("{}{changed}{}", dice.sequence(33), dice.sequence(21));
    assert!(database
        .unchanged_subject(read.as_bytes(), &scoring)
        .is_none());
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!(database.subject(hit.subject).name, "gene*01");
    assert_eq!(hit.path.cigar(), "50=1X69=");

    // An allele with a base that was not read is not seen here: the
    // search finds it, without a difference.
    let read = format!("{}{with_n}{}", dice.sequence(20), dice.sequence(20));
    assert!(database
        .unchanged_subject(read.as_bytes(), &scoring)
        .is_none());
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!(database.subject(hit.subject).name, "other");
    assert_eq!(hit.path.cigar(), "60=1M59=");
    // Nor is a read with such a base, which is no difference to any
    // allele: here the gene lies in it unchanged.
    let read = format!("{}N{gene}{}", dice.sequence(20), dice.sequence(20));
    assert!(database
        .unchanged_subject(read.as_bytes(), &scoring)
        .is_none());
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!(database.subject(hit.subject).name, "gene*01");
    assert_eq!(
        (hit.read_range(), hit.path.cigar()),
        ((21, 141), "120=".into())
    );
}

#[test]
fn a_read_with_a_long_inserted_stretch_still_finds_its_allele() {
    let mut dice = Dice(0x05EE_D0F1_DEA5);
    let alleles = alleles(&mut dice);
    let database = database_of(&alleles);
    // 20 bases that the allele lacks, in its middle.
    let allele = &alleles[4].1;
    let inserted = format!("{}{}{}", &allele[..150], dice.sequence(20), &allele[150..]);
    let read = read_of(&mut dice, &inserted);
    let settings = Settings::default();
    let hit = database
        .best_hit(&read, &settings, &mut Scratch::default())
        .unwrap();
    assert_eq!(hit.subject, 4);
    assert_eq!(hit.path.cigar(), "150=20I150=");
}

#[test]
fn short_subjects_are_found_without_shared_words() {
    // D genes: shorter than three words, one differing in one base.
    let database = Database::new([
        ("IGHD1*01", "GGTATAACTGGAACGAC"),
        ("IGHD2*01", "AGGATATTGTAGTGGTGGT"),
        ("IGHD2*02", "AGGATATTGTACTGGTGGT"),
    ])
    .unwrap();
    let mut dice = Dice(99);
    let read = format!(
        "{}AGGATATTGTACTGGTGGT{}",
        dice.sequence(150),
        dice.sequence(150)
    );
    let settings = Settings::default();
    let hit = database
        .best_hit(&read, &settings, &mut Scratch::default())
        .unwrap();
    assert_eq!(database.subject(hit.subject).name, "IGHD2*02");
    assert_eq!(hit.read_range(), (150, 169));
    let turned = reverse_complement(&read).unwrap();
    let hit = database
        .best_hit(&turned, &settings, &mut Scratch::default())
        .unwrap();
    assert!(hit.minus_strand);
    assert_eq!(hit.read_range(), (150, 169));
}

#[test]
fn segments_are_written_like_the_subject_and_like_the_read() {
    let database =
        Database::new([("gene", "ACGGTCATTGCAGGCTTAACGTTAGCCATGCAAGTCCGATAGGC")]).unwrap();
    // The read lacks the two bases GG of the gene and lies on the other
    // strand.
    let forward = "ttttttACGGTCATTGCACTTAACGTTAGCCATGCAAGTCCGATAGGCaaaaa";
    let read = reverse_complement(forward).unwrap().to_lowercase();
    let hit = database
        .best_hit(&read, &Settings::default(), &mut Scratch::default())
        .unwrap();
    assert!(hit.minus_strand);
    assert_eq!(hit.path.cigar(), "12=2D30=");
    assert_eq!(
        hit.segment(&read),
        "ACGGTCATTGCACTTAACGTTAGCCATGCAAGTCCGATAGGC"
    );
    assert_eq!(
        hit.gapped_segment(&read),
        "ACGGTCATTGCA--CTTAACGTTAGCCATGCAAGTCCGATAGGC"
    );
    assert_eq!(
        hit.gapped_read(&read),
        "GCCTATCGGACTTGCATGGCTAACGTTAAG--TGCAATGACCGT"
    );
    assert_eq!(hit.read_range(), (5, 47));
}

#[test]
fn unrelated_reads_have_no_match() {
    let mut dice = Dice(0x5555_AAAA_5555_AAAA);
    let alleles = alleles(&mut dice);
    let database = database_of(&alleles);
    let read = dice.sequence(400);
    assert!(database
        .best_hit(&read, &Settings::default(), &mut Scratch::default())
        .is_none());
}

#[test]
fn equal_reads_are_aligned_once_and_all_get_the_hit() {
    let mut dice = Dice(0x0F0F_F0F0_0F0F_F0F0);
    let alleles = alleles(&mut dice);
    let database = database_of(&alleles);
    let read = read_of(&mut dice, &alleles[7].1);
    let other = dice.sequence(300);
    let reads = [read.as_str(), other.as_str(), read.as_str()];
    let hits = database.search(&reads, &Settings::default());
    assert_eq!((hits.len(), hits.distinct(), hits.matched()), (3, 2, 2));
    assert_eq!(hits.get(0).unwrap().subject, 7);
    assert!(hits.get(1).is_none());
    assert_eq!(hits.get(0), hits.get(2));
}

#[test]
fn reads_searched_in_portions_get_the_hits_of_one_search() {
    let mut dice = Dice(0x1357_9BDF_2468_ACE0);
    let alleles = alleles(&mut dice);
    let database = database_of(&alleles);
    // Some reads come once, some in several portions, some not at all.
    let distinct: Vec<String> = (0..12)
        .map(|number| match number % 4 {
            3 => dice.sequence(350),
            _ => read_of(&mut dice, &alleles[number].1),
        })
        .collect();
    let reads: Vec<&str> = (0..40)
        .map(|read| distinct[(read * 7) % 12].as_str())
        .collect();
    let settings = Settings::default();
    let at_once = database.search(&reads, &settings);

    let progress = Progress::new("Aligning", "Aligned", "reads", reads.len());
    let mut known = Remembered::default();
    let mut read = 0;
    for portion in reads.chunks(9) {
        let hits = database.search_portion(portion, &settings, &progress, &mut known);
        assert_eq!(hits.len(), portion.len());
        for within in 0..portion.len() {
            assert_eq!(hits.get(within), at_once.get(read));
            read += 1;
        }
    }
    assert_eq!(known.distinct(), at_once.distinct());
    // All of them were few enough to be kept at first sight.
    assert_eq!(known.kept(), 12);
}

#[test]
fn an_empty_database_is_refused() {
    assert!(Database::new(Vec::<(String, String)>::new()).is_err());
    assert!(Database::new([("empty", "")]).is_err());
    let long = "A".repeat(LONGEST_SUBJECT + 1);
    assert!(Database::new([("long", long.as_str())]).is_err());
}

#[test]
fn short_alleles_are_judged_by_their_fewest_differences() {
    // 28 bases, too short to be found by words. The read lacks two
    // single bases of the second allele, eight bases apart: two
    // differences. The first allele is three substitutions from what the
    // read holds.
    let allele = "AGCATATTGTGGTGGTGACTGCTATTCC";
    let mut held = allele.to_string();
    held.remove(18);
    held.remove(9);
    let mut dice = Dice(0x5EED_0D21);
    let other = dice.substituted(&held, &[3, 12, 21]);
    let database =
        Database::new([("IGHD9-9*01", other.as_str()), ("IGHD2-21*02", allele)]).unwrap();
    let read = format!("{}{held}{}", dice.sequence(120), dice.sequence(120));
    let mut scratch = Scratch::default();
    // 0.85 allows both alleles (three differences in 26 bases, four in
    // 28): the nearer one is named, though it stands second. 0.9 allows
    // two differences in 28 bases, and only that allele.
    for min_identity in [0.85, 0.9] {
        let settings = Settings {
            min_identity,
            min_coverage: 1.0,
            ..Settings::default()
        };
        for read in [read.clone(), reverse_complement(&read).unwrap()] {
            let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
            assert_eq!(database.subject(hit.subject).name, "IGHD2-21*02");
            assert_eq!(hit.path.differences(), 2, "{}", hit.path.cigar());
            assert_eq!(hit.subject_span(), allele.len());
            assert_consistent(&hit, &database, &read);
        }
    }
    // With no difference allowed there is no match.
    let exact = Settings {
        min_identity: 0.97,
        min_coverage: 1.0,
        ..Settings::default()
    };
    assert!(database.best_hit(&read, &exact, &mut scratch).is_none());
}

#[test]
fn the_limit_of_differences_is_not_cut_short_by_rounding() {
    let mut dice = Dice(0x0123_F00D_BEEF_4567);
    let allele = dice.sequence(300);
    let database = Database::new([("IGHV1-1*01", allele.as_str())]).unwrap();
    let mut scratch = Scratch::default();
    let settings = Settings {
        min_identity: 0.9,
        ..Settings::default()
    };
    // Thirty substitutions in 300 bases are one in ten. They lie in one
    // half of the allele, so that the other half is found by its words.
    let places: Vec<usize> = (0..31).map(|k| 3 + 5 * k).collect();
    let thirty = dice.substituted(&allele, &places[..30]);
    let read = read_of(&mut dice, &thirty);
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!(hit.path.differences(), 30);
    assert!(hit.identity() >= settings.min_identity);
    // Thirty-one are more.
    let more = dice.substituted(&allele, &places);
    let read = read_of(&mut dice, &more);
    assert!(database.best_hit(&read, &settings, &mut scratch).is_none());
}

#[test]
fn a_read_that_ends_inside_an_allele_may_differ_in_proportion() {
    let mut dice = Dice(0x0FED_CBA9_8765_4321);
    let allele = dice.sequence(300);
    let database = Database::new([("IGHV1-1*01", allele.as_str())]).unwrap();
    let mut scratch = Scratch::default();
    let settings = Settings {
        min_identity: 0.9,
        min_coverage: 0.3,
        ..Settings::default()
    };
    // The read ends 120 bases into the allele. One difference in ten
    // bases allows 12 differences for these 120 bases, not the 30 that
    // the whole allele would be allowed.
    let read_with = |dice: &mut Dice, substitutions: usize| {
        let places: Vec<usize> = (0..substitutions).map(|k| 5 + 6 * k).collect();
        let part = dice.substituted(&allele[..120], &places);
        format!("{}{part}", dice.sequence(80))
    };
    let read = read_with(&mut dice, 12);
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!((hit.path.differences(), hit.subject_span()), (12, 120));
    assert!(hit.identity() >= settings.min_identity);
    let read = read_with(&mut dice, 13);
    assert!(database.best_hit(&read, &settings, &mut scratch).is_none());
    // The same at the other end of the read, on the other strand.
    let part = dice.substituted(
        &allele[180..],
        &[7, 13, 19, 25, 31, 37, 43, 49, 55, 61, 67, 73, 79],
    );
    let read = reverse_complement(&format!("{part}{}", dice.sequence(80))).unwrap();
    assert!(database.best_hit(&read, &settings, &mut scratch).is_none());
    let part = dice.substituted(
        &allele[180..],
        &[7, 13, 19, 25, 31, 37, 43, 49, 55, 61, 67, 73],
    );
    let read = reverse_complement(&format!("{part}{}", dice.sequence(80))).unwrap();
    let hit = database.best_hit(&read, &settings, &mut scratch).unwrap();
    assert_eq!((hit.path.differences(), hit.subject_span()), (12, 120));
    assert!(hit.minus_strand);
}

#[test]
fn what_is_shown_keeps_the_limits() {
    // Reads of every kind: whatever is matched, the alignment that is
    // reported has no more differences than `min_identity` allows for
    // the bases of the allele inside the read that were compared, and
    // holds as much of the allele as `min_coverage` asks for.
    let mut dice = Dice(0x7E57_0FA1_1C0D_E5ED);
    let alleles = families(&mut dice);
    let database = database_of(&alleles);
    let mut scratch = Scratch::default();
    let mut matched = 0;
    for round in 0..400 {
        let settings = Settings {
            min_identity: [0.7, 0.8, 0.9, 0.95][round % 4],
            min_coverage: [0.1, 0.5, 1.0][round % 3],
            ..Settings::default()
        };
        let (_, allele) = &alleles[dice.below(alleles.len())];
        let mut sequence = allele.clone();
        for _ in 0..dice.below(50) {
            let at = dice.below(sequence.len());
            match dice.below(7) {
                0 => sequence.insert(at, b"ACGT"[dice.below(4)] as char),
                1 => {
                    sequence.remove(at);
                }
                2 => sequence.replace_range(at..at + 1, "N"),
                _ => sequence = dice.substituted(&sequence, &[at]),
            }
        }
        let mut read = format!("{}{sequence}{}", dice.sequence(30), dice.sequence(30));
        match dice.below(4) {
            0 => read.truncate(40 + dice.below(read.len() - 40)),
            1 => {
                read.drain(..dice.below(read.len() - 40));
            }
            _ => {}
        }
        let Some(hit) = database.best_hit(&read, &settings, &mut scratch) else {
            continue;
        };
        matched += 1;
        assert_consistent(&hit, &database, &read);
        let length = database.subject(hit.subject).sequence.len();
        let inside = hit.subject_span();
        let compared = inside - hit.path.unread();
        let context = format!("round {round}: {} of {length}, {read}", hit.path.cigar());
        assert!(
            hit.path.differences() <= share_of(1.0 - settings.min_identity, compared),
            "{context}"
        );
        assert!(hit.identity() >= settings.min_identity, "{context}");
        assert!(
            length - inside <= share_of(1.0 - settings.min_coverage, length),
            "{context}"
        );
    }
    assert!(matched > 100, "{matched}");
}
