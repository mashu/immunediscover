// The rule by which `search exact` marks possible spill-over
// (src/columns/spill.rs), as the page says it in words. Its numbers are
// written here once, beside the names the program gives them, and every
// sentence of the page that says the rule is made from them: a change
// of the rule is a change of these numbers, together with the program.

/**
 * The numbers of the rule:
 *
 *   reads     an allele counts from this many reads in a well (`MIN_READS`)
 *   few       an allele has few reads below this share of the reads of
 *             the main allele of its gene (`FEW`)
 *   alleles   a well is looked at, and a well accounts for it, from this
 *             many alleles with few reads (`MIN_ALLELES`)
 *   times     another well holds much more of an allele when the allele
 *             has this many times the share of the reads there (`MUCH_MORE`)
 *   fence     a donor stands out above the median of the plate by this
 *             many times the distance from the lower quartile to the median
 *   accounts  the share of the alleles with few reads one well must
 *             account for
 */
export const RULE = { reads: 3, few: 0.5, alleles: 5, times: 3, fence: 4, accounts: 0.5 };

const ONES = ['zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten'];

/** A number of the rule as a sentence says it: 3 "three", 0.5 "half", 1.5 "one and a half"; others in digits. */
export function inWords(number) {
  const whole = Math.trunc(number);
  if (number < 0 || whole > 10) return String(number);
  if (number === whole) return ONES[whole];
  if (number - whole === 0.5) return whole === 0 ? 'half' : `${ONES[whole]} and a half`;
  return String(number);
}
