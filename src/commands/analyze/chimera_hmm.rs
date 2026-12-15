//! How likely the bases of a sequence are those of a chimera of other
//! sequences: a hidden Markov model.
//!
//! This is a port of the model of CHMMera.jl (its "Baum-Welch" variant,
//! the default there), by Chernyshev, Stålmarck, Corcoran, Karlsson
//! Hedestam and Murrell: "Detection of PCR chimeras in adaptive immune
//! receptor repertoire sequences", Bioinformatics 41(11), btaf576, 2025.
//!
//! The sequence is read base by base as a copy of one of the reference
//! sequences. At every base the copy either goes on along the same
//! reference or changes to another one; a base that differs from the
//! reference is a mutation. How often each reference is copied with a
//! mutation is estimated from the sequence itself, in one round. The
//! result is the probability that the copy changed reference at least
//! once: that the sequence is a chimera.
//!
//! What a single changed base costs is weighed against what a change of
//! reference costs. A sequence that is one base from a reference is
//! explained about as well by a mutation as by a change of reference; one
//! that has several bases of one reference followed by several of another
//! is explained far better by a change.
//!
//! Differences from CHMMera.jl: the references here are not an alignment
//! of one length. A reference of another length than the sequence is laid
//! against it twice, flush with its start and flush with its end, so that
//! the start of one gene joined to the end of a longer or shorter one is
//! a single change of reference. With references of the length of the
//! sequence the model is that of CHMMera.jl. A base that is not A, C, G
//! or T says nothing here, in the sequence or in a reference.
//!
//! The mutation rates can also be given instead of estimated
//! ([`Mutation::Given`]): one rate for every reference, the error rate
//! measured on the plate. That is not part of CHMMera.jl.
//!
//! Bases that are missing or added are not part of the model: a sequence
//! that is a reference without some bases in the middle reads as a
//! chimera. `analyze chimera` asks for the probability only of sequences
//! that are, base for base, the start of one sequence and the end of
//! another.
//!
//! CHMMera.jl is distributed under the MIT License:
//!
//! Copyright (c) 2023 aronStalmarck <aron.stalmarck@gmail.com> and
//! contributors
//!
//! Permission is hereby granted, free of charge, to any person obtaining
//! a copy of this software and associated documentation files (the
//! "Software"), to deal in the Software without restriction, including
//! without limitation the rights to use, copy, modify, merge, publish,
//! distribute, sublicense, and/or sell copies of the Software, and to
//! permit persons to whom the Software is furnished to do so, subject to
//! the following conditions:
//!
//! The above copyright notice and this permission notice shall be
//! included in all copies or substantial portions of the Software.
//!
//! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
//! EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//! MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
//! IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
//! CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
//! TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//! SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

use crate::seq::dna::same_base;

/// The values CHMMera.jl starts from.
pub const PRIOR: f64 = 0.02;
pub const BASE_MUTATION: f64 = 0.05;
/// Counts added before the mutation rate of a reference is estimated.
const MUTATED_BEFORE: f64 = 2.0;
const SAME_BEFORE: f64 = 10.0;

/// Where the mutation rates of the references come from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Mutation {
    /// As in CHMMera.jl: every reference starts with this rate, and its
    /// rate is then estimated once from the sequence itself.
    Estimated(f64),
    /// One rate for every reference, taken as it is: the share of the
    /// bases that a copy has wrong, measured elsewhere.
    Given(f64),
}

/// A reference laid against the sequence: base `t` of the sequence
/// stands over base `t + shift` of the reference.
struct State<'a> {
    reference: &'a [u8],
    shift: isize,
}

impl State<'_> {
    /// Whether the reference has the base `base` under base `at` of the
    /// sequence: `None` when the base of the sequence or that of the
    /// reference was not read, which says nothing. Past the ends of the
    /// reference nothing is the same.
    fn same(&self, at: usize, base: u8) -> Option<bool> {
        let place = usize::try_from(at as isize + self.shift).ok();
        match place.and_then(|place| self.reference.get(place)) {
            Some(&reference) => same_base(base, reference),
            // Any read base differs from no base.
            None => same_base(base, base).map(|_| false),
        }
    }
}

/// The chance of every base of the sequence under every state: one row
/// per base.
fn emissions(sequence: &[u8], states: &[State<'_>], mutation: &[f64]) -> Vec<Vec<f64>> {
    sequence
        .iter()
        .enumerate()
        .map(|(at, &base)| {
            states
                .iter()
                .zip(mutation)
                .map(|(state, &rate)| match state.same(at, base) {
                    None => 1.0,
                    Some(true) => 1.0 - rate,
                    Some(false) => rate / 3.0,
                })
                .collect()
        })
        .collect()
}

/// The mutation rate of every state, estimated once from the sequence
/// as CHMMera.jl does: forward, backward, and the share of mismatches
/// under each state, with `from` as the rate to start with.
fn estimated(
    sequence: &[u8],
    states: &[State<'_>],
    from: f64,
    start: f64,
    stay: f64,
    change: f64,
) -> Vec<f64> {
    // One round of estimating how often each state is copied with a
    // mutation: forward, backward, and the share of mismatches under it.
    let count = states.len();
    let length = sequence.len();
    let mut mutation = vec![from; count];
    let b = emissions(sequence, states, &mutation);
    let mut alpha: Vec<Vec<f64>> = vec![b[0].iter().map(|chance| start * chance).collect()];
    let mut scale = vec![1.0f64; length];
    for t in 0..length - 1 {
        let all: f64 = alpha[t].iter().sum();
        let mut next: Vec<f64> = (0..count)
            .map(|j| ((all - alpha[t][j]) * change + alpha[t][j] * stay) * b[t + 1][j])
            .collect();
        scale[t + 1] = 1.0 / next.iter().sum::<f64>();
        for value in next.iter_mut() {
            *value *= scale[t + 1];
        }
        alpha.push(next);
    }
    let mut beta = vec![vec![0.0f64; count]; length];
    beta[length - 1] = vec![scale[length - 1]; count];
    for t in (0..length - 1).rev() {
        let onward: Vec<f64> = (0..count).map(|j| beta[t + 1][j] * b[t + 1][j]).collect();
        let all: f64 = onward.iter().sum();
        for i in 0..count {
            beta[t][i] = (change * (all - onward[i]) + stay * onward[i]) * scale[t];
        }
    }
    let mut mutated = vec![MUTATED_BEFORE; count];
    let mut same = vec![SAME_BEFORE; count];
    for (t, &base) in sequence.iter().enumerate() {
        let all: f64 = (0..count).map(|i| alpha[t][i] * beta[t][i]).sum();
        for (i, state) in states.iter().enumerate() {
            let weight = alpha[t][i] * beta[t][i] / all;
            match state.same(t, base) {
                Some(true) => same[i] += weight,
                Some(false) => mutated[i] += weight,
                None => {}
            }
        }
    }
    for i in 0..count {
        mutation[i] = mutated[i] / (mutated[i] + same[i]);
    }
    mutation
}

/// The probability that `sequence` is a chimera of `references`: that a
/// copy of it changed from one reference to another at least once.
/// `prior` is the probability of that before the bases are looked at,
/// `mutation` says where the mutation rates come from. With fewer than
/// two references there is nothing to change between, and the
/// probability is 0. Sequences are upper-case bases.
pub fn chimera_probability(
    sequence: &[u8],
    references: &[&[u8]],
    prior: f64,
    mutation: Mutation,
) -> f64 {
    let length = sequence.len();
    if references.len() < 2 || length == 0 {
        return 0.0;
    }
    let mut states: Vec<State<'_>> = Vec::new();
    for reference in references {
        states.push(State {
            reference,
            shift: 0,
        });
        if reference.len() != length {
            states.push(State {
                reference,
                shift: reference.len() as isize - length as isize,
            });
        }
    }
    let count = states.len();
    let switch = prior / length as f64;
    let stay = 1.0 - switch;
    let change = switch / (count - 1) as f64;
    let start = 1.0 / count as f64;

    let mutation = match mutation {
        Mutation::Given(rate) => vec![rate; count],
        Mutation::Estimated(from) => estimated(sequence, &states, from, start, stay, change),
    };

    // Forward once more, keeping apart the copies that never changed
    // reference and those that did.
    let b = emissions(sequence, &states, &mutation);
    let mut never: Vec<f64> = b[0].iter().map(|chance| start * chance).collect();
    let mut changed = vec![0.0f64; count];
    for chances in &b[1..] {
        let all: f64 = never.iter().sum::<f64>() + changed.iter().sum::<f64>();
        let mut total = 0.0;
        for j in 0..count {
            let here = never[j] + changed[j];
            changed[j] = ((all - here) * change + changed[j] * stay) * chances[j];
            never[j] = never[j] * stay * chances[j];
            total += never[j] + changed[j];
        }
        for j in 0..count {
            never[j] /= total;
            changed[j] /= total;
        }
    }
    let with_change: f64 = changed.iter().sum();
    with_change / (never.iter().sum::<f64>() + with_change)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(sequence: &str, references: &[&str]) -> f64 {
        let references: Vec<&[u8]> = references.iter().map(|r| r.as_bytes()).collect();
        chimera_probability(
            sequence.as_bytes(),
            &references,
            PRIOR,
            Mutation::Estimated(BASE_MUTATION),
        )
    }

    #[test]
    fn an_unread_base_in_a_reference_says_nothing() {
        // Two references that differ at bases 3 and 26 of 30, and their
        // join. An unread base says nothing wherever it stands: in every
        // reference at a place, as in the sequence at that place. Both
        // leave the place out of the estimate of the mutation rates and
        // out of the weighing, so the two give the same probability.
        let first = "ACGTACGTACGTACGTACGTACGTACGTAC";
        let second = "ACTTACGTACGTACGTACGTACGTAAGTAC";
        let join = "ACGTACGTACGTACGTACGTACGTAAGTAC";
        let unread = |text: &str, at: &[usize]| -> String {
            text.char_indices()
                .map(|(place, base)| if at.contains(&place) { 'N' } else { base })
                .collect()
        };
        let places = [10, 11, 12, 13, 14, 15, 16, 17];
        let in_references = of(join, &[&unread(first, &places), &unread(second, &places)]);
        let in_sequence = of(&unread(join, &places), &[first, second]);
        assert!(
            (in_references - in_sequence).abs() < 1e-12,
            "{in_references} against {in_sequence}"
        );
        // Unread bases in one reference only, where the other is like the
        // sequence: they count neither for nor against it, and the join
        // stays as likely a chimera as without them, within the effect of
        // the bases that are left to estimate the rate of that reference.
        let read = of(join, &[first, second]);
        assert!(in_references > 0.0 && read > 0.0);
    }

    #[test]
    fn the_example_of_chmmera() {
        // The two references and two sequences of the README of
        // CHMMera.jl: the first sequence is a chimera, the second is not.
        // The numbers are those the published source gives when it is
        // followed line by line (the README, of an earlier state of the
        // model, prints 0.9957 and 0.0586).
        let references = ["ACGTACGTACGT", "ACCACCACCAAT"];
        assert!((of("ACGTACACCAAT", &references) - 0.9803892191253195).abs() < 1e-12);
        assert!((of("ACCACCACCAGT", &references) - 0.038225053651507974).abs() < 1e-12);
        // And those of its tests: far below and far above one half.
        let references = ["AAAAAA", "CCCCCC"];
        assert!(of("AAAAAA", &references) < 0.1);
        assert!(of("CCCAAA", &references) > 0.9);
    }

    /// Two alleles of 300 bases that differ at the given places.
    fn alleles(places: &[usize]) -> (String, String) {
        let mut state = 99u64;
        let first: Vec<u8> = (0..300)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state % 4) as usize]
            })
            .collect();
        let mut second = first.clone();
        for &place in places {
            second[place] = match first[place] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        (
            String::from_utf8(first).unwrap(),
            String::from_utf8(second).unwrap(),
        )
    }

    #[test]
    fn several_bases_of_each_say_chimera_and_one_base_does_not_decide() {
        // Three bases of the one, then three of the other: a change of
        // reference explains it far better than six changed bases.
        let (first, second) = alleles(&[20, 40, 60, 240, 260, 280]);
        let joined = format!("{}{}", &first[..150], &second[150..]);
        assert!(of(&joined, &[&first, &second]) > 0.99);
        // The alleles themselves are no chimeras.
        assert!(of(&first, &[&first, &second]) < 0.01);
        // Alleles that differ at two places: their join is one base from
        // either, and a single changed base explains it as well.
        let (first, second) = alleles(&[60, 240]);
        let joined = format!("{}{}", &first[..150], &second[150..]);
        let unsure = of(&joined, &[&first, &second]);
        assert!(unsure > 0.1 && unsure < 0.9, "{unsure}");
        // One reference: nothing to change between.
        assert_eq!(of(&joined, &[&first]), 0.0);
    }

    #[test]
    fn references_of_other_lengths_are_laid_at_both_ends() {
        let (first, other) = alleles(&[]);
        // A second gene: other bases, and nine bases longer at its start.
        let second: String = other
            .bytes()
            .enumerate()
            .map(|(at, base)| {
                if at % 7 == 0 && !(140..160).contains(&at) {
                    match base {
                        b'A' => 'G',
                        b'C' => 'T',
                        b'G' => 'A',
                        _ => 'C',
                    }
                } else {
                    base as char
                }
            })
            .collect();
        let longer = format!("ACGTACGTA{second}");
        // The start of the first gene, the end of the longer one.
        let joined = format!("{}{}", &first[..150], &second[150..]);
        assert!(of(&joined, &[&first, &longer]) > 0.99);
    }

    /// The cases of `scripts/compare-chimera-with-chmmera.jl`, which
    /// runs CHMMera.jl on the same sequences and compares. A change of
    /// a number here is a change of the method: run the script.
    #[test]
    fn the_numbers_the_comparison_with_chmmera_expects() {
        let first = "ACGTTGCA".repeat(12);
        let change = |sequence: &str, places: &[usize]| -> String {
            let mut bases = sequence.as_bytes().to_vec();
            for &place in places {
                bases[place] = if bases[place] == b'A' { b'C' } else { b'A' };
            }
            String::from_utf8(bases).unwrap()
        };
        let second = change(&first, &[5, 14, 23, 60, 70, 88]);
        let third = change(&first, &[30, 40]);
        // Three bases of each; one base of the second; the first itself.
        let join = format!("{}{}", &first[..48], &second[48..]);
        let near = change(&first, &[88]);
        let expected = [
            (&join, 0.9996164523715904, 0.999160238940934),
            (&near, 0.06853158350692849, 0.03138264785171032),
            (&first, 0.0015185830857804938, 0.0019573876247264517),
        ];
        for (query, two, three) in expected {
            assert!((of(query, &[&first, &second]) - two).abs() < 1e-12);
            assert!((of(query, &[&first, &second, &third]) - three).abs() < 1e-12);
        }
        let six = ["AAAAAA", "CCCCCC"];
        assert!((of("AAAAAA", &six) - 0.0004487375633620994).abs() < 1e-12);
        assert!((of("CCCAAA", &six) - 0.9297915682129402).abs() < 1e-12);
    }

    #[test]
    fn a_given_rate_is_taken_as_it_is() {
        let (first, second) = alleles(&[60, 240]);
        // One base from either allele.
        let joined = format!("{}{}", &first[..150], &second[150..]);
        let with = |rate: f64| {
            chimera_probability(
                joined.as_bytes(),
                &[first.as_bytes(), second.as_bytes()],
                PRIOR,
                Mutation::Given(rate),
            )
        };
        // The rarer a wrong base, the less it explains, and the more
        // likely a join is.
        assert!(with(0.0001) > with(0.001));
        assert!(with(0.001) > with(0.01));
        assert!(with(0.0001) > 0.9);
        assert!(with(0.05) < 0.5);
        // The alleles themselves stay what they are at any rate.
        let own = chimera_probability(
            first.as_bytes(),
            &[first.as_bytes(), second.as_bytes()],
            PRIOR,
            Mutation::Given(0.0001),
        );
        assert!(own < 0.05);
    }
}
