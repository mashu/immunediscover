// The rule by which `search exact` marks possible spill-over
// (src/columns/spill/), as the page says it in words. Its numbers are
// written here once, beside the names the program gives them, and every
// sentence of the page that says the rule is made from them: a change
// of the rule is a change of these numbers, together with the program.

/**
 * The numbers of the rule:
 *
 *   reads  an allele counts from this many reads in a well (`MIN_READS`)
 *   few    an allele has few reads below this share of the reads of the
 *          main allele of its gene (`FEW`)
 *   limit  a well is marked when it is ten to this power times likelier
 *          with reads of one other well than without (`LIMIT`); on a plate
 *          of more than 100 wells it takes more
 */
export const RULE = { reads: 3, few: 0.5, limit: 4 };

const ONES = ['zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten'];

/** A number of the rule as a sentence says it: 3 "three", 0.5 "half", 1.5 "one and a half"; others in digits. */
export function inWords(number) {
  const whole = Math.trunc(number);
  if (number < 0 || whole > 10) return String(number);
  if (number === whole) return ONES[whole];
  if (number - whole === 0.5) return whole === 0 ? 'half' : `${ONES[whole]} and a half`;
  return String(number);
}
