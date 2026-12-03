//! Sequences that could be two sequences joined: what the plate says of
//! joins, and whether the reads tell them from alleles.

use std::collections::HashSet;
use std::fmt::Write as _;

use super::{number, Class, Plate};
use crate::evidence::joins::{MIN_SEQUENCES, USUAL_RATE};
use crate::evidence::plate::COPY_LIKE;
use crate::evidence::Observation;
use crate::stats::robust::quantile;

/// From this many times likelier on, a row is said to be one or the other.
const DECIDED: f64 = 2.0;

fn sequences(items: &[&Observation]) -> usize {
    items
        .iter()
        .map(|o| o.sequence.as_str())
        .collect::<HashSet<_>>()
        .len()
}

/// One line per class for a set of rows.
fn write_classes(out: &mut String, plate: &Plate, keep: &dyn Fn(&Observation) -> bool) {
    let _ = writeln!(
        out,
        "  class         rows  sequences   log-odds: allele (<= -{DECIDED})  open  join (>= {DECIDED})  not assessed   reads over expected 25%..75%   copy-like rows called join   sequences held as an allele elsewhere"
    );
    let mut any = false;
    for class in Class::ALL {
        let items: Vec<&Observation> = plate
            .of_class(class)
            .filter(|o| o.evidence.join.is_some() && keep(o))
            .collect();
        if items.is_empty() {
            continue;
        }
        any = true;
        let count = |f: &dyn Fn(&Observation) -> bool| items.iter().filter(|o| f(o)).count();
        let odds = |f: &dyn Fn(f64) -> bool| count(&|o| o.evidence.join_log_odds.is_some_and(f));
        let over: Vec<f64> = items
            .iter()
            .filter_map(|o| {
                o.evidence
                    .join_expected
                    .filter(|e| *e > 0.0)
                    .map(|e| o.count as f64 / e)
            })
            .collect();
        let elsewhere: Vec<&Observation> = items
            .iter()
            .copied()
            .filter(|o| o.evidence.carriers_not_joined > 0)
            .collect();
        let _ = writeln!(
            out,
            "  {:<12} {:5}  {:9}   {:27}  {:4}  {:12}  {:12}   {} .. {}                {:26}   {:37}",
            class.label(),
            items.len(),
            sequences(&items),
            odds(&|x| x <= -DECIDED),
            odds(&|x| x > -DECIDED && x < DECIDED),
            odds(&|x| x >= DECIDED),
            count(&|o| o.evidence.join_log_odds.is_none()),
            number(quantile(&over, 0.25)),
            number(quantile(&over, 0.75)),
            count(&|o| {
                o.evidence.dosage.is_some_and(|d| d >= COPY_LIKE)
                    && o.evidence.join_log_odds.is_some_and(|x| x >= DECIDED)
            }),
            sequences(&elsewhere),
        );
    }
    if !any {
        let _ = writeln!(out, "  none");
    }
}

pub(super) fn write_joins(out: &mut String, plate: &Plate) {
    let joins = &plate.models.joins;
    let _ = writeln!(
        out,
        "\n== Sequences that could be two sequences joined (relation join of two): the beginning of one more abundant sequence of the gene in the donor and the end of another, base for base"
    );
    let _ = writeln!(
        out,
        "a join gives {:.2}% of the reads its two sequences allow (a x b / (a + b) reads, times the share of the sequence the join can lie in){}",
        100.0 * joins.rate,
        if joins.learned_from > 0 {
            format!(
                ": learned from {} sequences, counting the donors with both in which it was not seen; between sequences it varies by a factor of {:.2} (1 SD)",
                joins.learned_from,
                joins.noise.exp()
            )
        } else {
            format!(
                ": the usual value of {:.0}%, the plate having fewer than {MIN_SEQUENCES} sequences to learn it from",
                100.0 * USUAL_RATE
            )
        }
    );
    let _ = writeln!(
        out,
        "log-odds: log10 of how many times likelier the reads are for a join than for an allele of one or two copies; 0 where neither explains them. A held-out allele should not be called a join where it holds a copy-like amount (at least {COPY_LIKE} copies)."
    );
    let _ = writeln!(
        out,
        "rows passing {} (what is reported today)",
        plate.thresholds.label()
    );
    write_classes(out, plate, &|o| plate.thresholds.passes(o));
    let _ = writeln!(out, "all rows with at least 3 reads");
    write_classes(out, plate, &|o| o.count >= 3);
}
