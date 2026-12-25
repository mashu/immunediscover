//! One gene as the model sees it: the pairs of states each donor can
//! have there, and how common each state is.

use super::cohort::{Gene, State};

/// Two states of a gene, one for each chromosome of a donor, with the
/// chance of seeing what was seen of a donor who has them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Reading {
    pub states: (State, State),
    pub chance: f64,
}

/// The pairs of states a donor can have at a gene with this many
/// alleles, when this was seen of it and an allele that is there is not
/// seen with the chance `missed`. The lower state stands first.
pub fn readings(seen: &[State], alleles: usize, missed: f64) -> Vec<Reading> {
    let shown = 1.0 - missed;
    let reading = |x: State, y: State, chance: f64| Reading {
        states: (x.min(y), x.max(y)),
        chance,
    };
    let every = 1..=alleles as State;
    let mut possible = match *seen {
        // Nothing seen: no allele on either chromosome, one that was
        // missed beside none, or two that were both missed. The same
        // allele on both chromosomes is missed as two are.
        [] => {
            let mut possible = vec![reading(0, 0, 1.0)];
            possible.extend(every.clone().map(|a| reading(0, a, missed)));
            possible.extend(
                every
                    .clone()
                    .flat_map(|a| (a..=alleles as State).map(move |b| (a, b)))
                    .map(|(a, b)| reading(a, b, missed * missed)),
            );
            possible
        }
        // One allele: on both chromosomes, on one beside none, or beside
        // another allele that was missed.
        [a] => {
            let mut possible = vec![reading(a, a, 1.0 - missed * missed), reading(0, a, shown)];
            possible.extend(
                every
                    .filter(|&b| b != a)
                    .map(|b| reading(a, b, missed * shown)),
            );
            possible
        }
        // Two alleles: one on each chromosome. More than two cannot be,
        // with one allele on a chromosome: any two of them are taken to
        // be the two.
        _ => seen
            .iter()
            .enumerate()
            .flat_map(|(at, &a)| seen[at + 1..].iter().map(move |&b| (a, b)))
            .map(|(a, b)| reading(a, b, shown * shown))
            .collect(),
    };
    if possible.iter().any(|reading| reading.chance > 0.0) {
        possible.retain(|reading| reading.chance > 0.0);
    } else {
        // Alleles that are always missed were seen: the setting does not
        // fit the table, and nothing tells the readings apart.
        for reading in &mut possible {
            reading.chance = 1.0;
        }
    }
    possible
}

/// A gene with what the model needs to know of it.
#[derive(Debug, Clone)]
pub struct Site {
    /// For every donor, the pairs of states it can have.
    pub readings: Vec<Vec<Reading>>,
    /// The share of the chromosomes with each state: what a chromosome
    /// carries here as far as the gene by itself tells.
    pub shares: Vec<f64>,
    /// For every donor, a number that two donors have in common when the
    /// same was seen of both.
    pub shows: Vec<usize>,
}

/// Every state is counted as if this many chromosomes more carried it
/// than do, so that no state has a share of nought. Chosen: half a
/// chromosome is what Jeffreys' prior adds to every count.
const ADDED: f64 = 0.5;

/// The shares have settled when a round moves the chromosomes of no
/// state by more than this. Chosen: far below the tenth of a chromosome
/// that a table shows.
const SETTLED: f64 = 1e-6;

/// Rounds after which the shares are taken as they are. Chosen: far more
/// than are needed; it only makes sure that the rounds end.
const ROUNDS: usize = 10_000;

impl Site {
    pub fn of(gene: &Gene, missed: f64) -> Site {
        let readings: Vec<Vec<Reading>> = gene
            .seen
            .iter()
            .map(|seen| readings(seen, gene.alleles.len(), missed))
            .collect();
        let mut kinds: Vec<&[State]> = gene.seen.iter().map(Vec::as_slice).collect();
        kinds.sort_unstable();
        kinds.dedup();
        let shows = gene
            .seen
            .iter()
            .map(|seen| {
                kinds
                    .binary_search(&seen.as_slice())
                    .expect("what a donor shows is among what the donors show")
            })
            .collect();
        Site {
            shares: shares(&readings, gene.alleles.len() + 1),
            readings,
            shows,
        }
    }

    /// How many states a chromosome can have here.
    pub fn states(&self) -> usize {
        self.shares.len()
    }
}

/// The shares of the chromosomes with each of so many states under which
/// the donors most likely show what they do (the EM algorithm).
fn shares(readings: &[Vec<Reading>], states: usize) -> Vec<f64> {
    let all = 2.0 * readings.len() as f64 + ADDED * states as f64;
    let mut shares = vec![1.0 / states as f64; states];
    for _ in 0..ROUNDS {
        let mut chromosomes = vec![ADDED; states];
        for possible in readings {
            let weight = |reading: &Reading| {
                let (x, y) = reading.states;
                let ways = if x == y { 1.0 } else { 2.0 };
                ways * reading.chance * shares[x as usize] * shares[y as usize]
            };
            let total: f64 = possible.iter().map(weight).sum();
            for reading in possible {
                let part = weight(reading) / total;
                chromosomes[reading.states.0 as usize] += part;
                chromosomes[reading.states.1 as usize] += part;
            }
        }
        let moved = chromosomes
            .iter()
            .zip(&shares)
            .fold(0.0, |most: f64, (now, share)| {
                most.max((now - share * all).abs())
            });
        for (share, chromosomes) in shares.iter_mut().zip(chromosomes) {
            *share = chromosomes / all;
        }
        if moved <= SETTLED {
            break;
        }
    }
    shares
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_a_donor_shows_fits_these_pairs_of_states() {
        let of = |seen: &[State], alleles: usize, missed: f64| -> Vec<((State, State), f64)> {
            readings(seen, alleles, missed)
                .iter()
                .map(|reading| {
                    let chance = (reading.chance * 1e9).round() / 1e9;
                    (reading.states, chance)
                })
                .collect()
        };
        assert_eq!(of(&[1, 2], 3, 0.1), [((1, 2), 0.81)]);
        assert_eq!(
            of(&[2], 3, 0.1),
            [
                ((2, 2), 0.99),
                ((0, 2), 0.9),
                ((1, 2), 0.09),
                ((2, 3), 0.09)
            ]
        );
        // Nothing seen: no allele, one that was missed, or two that were:
        // the same on both chromosomes or one on each.
        assert_eq!(
            of(&[], 2, 0.1),
            [
                ((0, 0), 1.0),
                ((0, 1), 0.1),
                ((0, 2), 0.1),
                ((1, 1), 0.01),
                ((1, 2), 0.01),
                ((2, 2), 0.01)
            ]
        );
        // Three alleles: any two of them.
        assert_eq!(of(&[1, 2, 3], 3, 0.1).len(), 3);
        // Nothing is ever missed: only what was seen.
        assert_eq!(of(&[2], 3, 0.0), [((2, 2), 1.0), ((0, 2), 1.0)]);
        assert_eq!(of(&[], 3, 0.0), [((0, 0), 1.0)]);
        // Everything is always missed, and yet an allele was seen: the
        // donor has pairs, none better than another.
        assert_eq!(of(&[1, 2], 2, 1.0), [((1, 2), 1.0)]);
        assert_eq!(of(&[2], 2, 1.0).len(), 3);
    }

    #[test]
    fn a_donor_who_shows_nothing_of_a_gene_that_all_others_have_does_not_make_it_a_gene_some_lack()
    {
        // Ninety-six donors and a gene with seven alleles. All but one
        // donor show two of them; of the last both were missed.
        let mut seen: Vec<Vec<State>> = (0..95)
            .map(|donor: State| {
                let (one, further) = (donor % 7, 1 + donor / 7 % 6);
                let mut two = vec![1 + one, 1 + (one + further) % 7];
                two.sort_unstable();
                two
            })
            .collect();
        seen.push(Vec::new());
        let gene = Gene {
            name: "A".to_string(),
            alleles: (1..=7).map(|k| format!("A*0{k}")).collect(),
            seen,
        };
        // Beside the half a chromosome that is added to every state,
        // less than half of one of the 192 is without the gene.
        let site = Site::of(&gene, 0.03);
        let all = 192.0 + 0.5 * 8.0;
        assert!(site.shares[0] * all < 1.0, "{:?}", site.shares);
        assert!((site.shares.iter().sum::<f64>() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn donors_of_whom_the_same_was_seen_are_told_apart_from_others() {
        let gene = Gene {
            name: "A".to_string(),
            alleles: vec!["A*01".to_string(), "A*02".to_string()],
            seen: vec![vec![1], vec![1, 2], vec![], vec![1], vec![2]],
        };
        let shows = Site::of(&gene, 0.03).shows;
        assert_eq!(shows[0], shows[3]);
        assert_eq!(
            shows
                .iter()
                .collect::<std::collections::BTreeSet<_>>()
                .len(),
            4
        );
    }
}
