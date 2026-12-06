// The summary of "Haplotypes": every stretch of neighbouring genes with
// the versions of it that the chromosomes of the cohort carry, what lies
// on the chromosomes with an allele that is chosen, and the alleles of
// one gene that are seen in the same donors.

import { fill, h } from './dom.js';
import { explained, th } from './explain.js';
import { allelesByGene, besideOf, sameGeneOf, stretchesOf, togetherOf } from './haplotypes.js';
import { withThousands } from './tables.js';

const GUIDE = 'https://mashu.github.io/immunediscover/commands/#analyze-haplotypes';

const plural = (count, word) => `${withThousands(count)} ${word}${count === 1 ? '' : 's'}`;
const share = (value) => `${Math.round(value * 100)}%`;
const one = (number) => number.toFixed(1);
const tiny = (number) => (number === null ? '' : number < 0.001 ? number.toExponential(1) : number.toFixed(3));

const MEANING = {
  chromosomes: 'How many chromosomes of the cohort carry this haplotype. Every donor has two chromosomes. Where a donor can be read in more than one way, its two chromosomes are shared out between the haplotypes it may carry, by how likely each is. That is why the number is not always whole.',
  donors: 'Donors whose most likely pair of haplotypes includes this one. “Sure” counts those for whom that pair has a probability of 90% or more. A haplotype that no donor is sure to carry rests only on donors who can be read in more than one way.',
  none: 'No allele of this gene on the chromosome: either the gene is missing from it, or none of its alleles was found.',
};

/** Which allele is chosen in which stretch, kept while the same result is shown. */
let kept = { table: null, chosen: new Map() };

function howItIsWorkedOut() {
  return h('div', { class: 'explain' },
    h('p', {}, 'A donor has two chromosomes, and the reads do not say which allele sits on which. Take a donor with two alleles of one gene and two of its neighbour: there are two ways to pair them up, and this donor alone cannot tell us which is right.'),
    h('p', {}, 'Other donors can. A donor with a single allele of each gene can only be read one way, so donors like this show which combinations really occur and how common each is. That knowledge then settles the unclear donors: a pairing that needs two common combinations is far more likely than one that needs two rare ones. The steps are repeated, counting the combinations and reading the donors again, until the numbers stop changing.'),
    h('dl', {},
      h('div', {}, h('dt', {}, 'Chromosomes'), h('dd', {}, 'Each donor gives its two chromosomes to the haplotypes it may carry, in proportion to how likely each reading is. Added up over all donors, this is the number of chromosomes with a haplotype.')),
      h('div', {}, h('dt', {}, 'Sure donors'), h('dd', {}, 'A donor is sure when one reading has a probability of 90% or more. A haplotype with several sure donors rests on people who really carry it.')),
      h('div', {}, h('dt', {}, 'Where a stretch ends'), h('dd', {}, 'A stretch continues for as long as a few haplotypes cover nearly all chromosomes. It ends where the next gene would multiply them, because its alleles combine freely with those before it.'))),
    h('p', {}, 'A haplotype on many chromosomes that several donors are sure to carry can be relied on. One on a handful of chromosomes with no sure donor is a guess. ',
      h('a', { href: GUIDE, target: '_blank', rel: 'noopener' }, 'More in the guide'), '.'));
}

/** What lies on the chromosomes with the allele chosen in a stretch. */
function besidePanel(stretch, pairs, chosen) {
  if (pairs.length === 0) return null;
  if (!chosen) return h('p', { class: 'help beside-hint' }, 'Choose an allele to see what lies on the same chromosome.');
  const beside = besideOf(pairs, stretch, chosen.gene, chosen.allele);
  const name = chosen.allele === '' ? `no allele of ${chosen.gene}` : chosen.allele;
  if (!beside) return h('p', { class: 'help beside-hint' }, `Nothing is known to lie with ${name}.`);
  return h('div', { class: 'beside' },
    h('h4', {}, `On the ${one(beside.chromosomes)} chromosomes with ${name}`),
    h('div', { class: 'table-scroll' }, h('table', { class: 'data beside-table' },
      h('thead', {}, h('tr', {},
        h('th', {}, 'Gene'),
        h('th', {}, 'Allele on the same chromosome'),
        th('Chromosomes', 'The chromosomes that carry both, out of those that carry the chosen allele.', { class: 'n' }),
        th('Share', 'The same as a share of the chromosomes with the chosen allele. The mark on the bar is where it would end if the two alleles had nothing to do with each other: a bar that runs well past the mark means the two are inherited together, a bar that stops at it means they are not.'),
        th('If unrelated', 'How many chromosomes would carry both if the two alleles had nothing to do with each other. When far more are found than this, the two are inherited together.', { class: 'n' }),
        th('Donors', 'Donors in whom both alleles are seen, and in how many of them the two are sure to sit on the same chromosome, not one on each (a probability of 90% or more).'))),
      h('tbody', {}, beside.genes.map((gene) => gene.alleles.map((other, at) => h('tr', { class: at === 0 ? 'first-of-gene' : null },
        h('td', { class: 'gene-name' }, at === 0 ? gene.gene : ''),
        h('td', {}, other.allele === '' ? h('span', { class: 'pill none' }, 'none') : h('span', { class: 'pill' }, other.allele)),
        h('td', { class: 'n' }, `${one(other.both)} of ${one(beside.chromosomes)}`),
        h('td', { class: 'share-cell' },
          h('span', { class: 'bar-track' },
            h('i', { class: 'bar series-known', style: `width:${Math.round(other.share * 100)}%` }),
            // The mark: where the bar would end if the two had nothing to do with each other.
            other.expected === null ? null : h('i', { class: 'chance', style: `left:${Math.min(100, Math.round((other.expected / beside.chromosomes) * 100))}%` })),
          h('span', { class: 'share' }, share(other.share))),
        h('td', { class: 'n' }, other.expected === null ? '' : one(other.expected)),
        h('td', { class: 'sure' }, other.donorsBoth === null ? `${other.donorsSure} sure` : [String(other.donorsBoth), h('small', {}, `${other.donorsSure} sure`)]))))))));
}

/** One stretch: its genes as columns, a common haplotype per row. */
function stretchBlock(stretch, pairs) {
  const common = stretch.haplotypes.filter((haplotype) => haplotype.common);
  const ranks = allelesByGene(stretch);
  const most = Math.max(1, ...common.map((haplotype) => haplotype.chromosomes));
  const others = stretch.haplotypes.length - common.length;
  const body = h('div', {});
  const draw = () => {
    const chosen = kept.chosen.get(stretch.id) ?? null;
    const at = chosen ? stretch.genes.indexOf(chosen.gene) : -1;
    const choose = (gene, allele) => {
      const same = chosen && chosen.gene === gene && chosen.allele === allele;
      if (same) kept.chosen.delete(stretch.id);
      else kept.chosen.set(stretch.id, { gene, allele });
      draw();
    };
    // The most carried allele of a gene is plain; the others are told apart by a tint.
    const pill = (gene, allele, rank) => {
      const look = allele === '' ? 'pill none' : `pill version-${Math.min(rank, 4)}`;
      const text = allele === '' ? 'none' : allele;
      if (pairs.length === 0) return allele === '' ? explained(h('span', { class: look }, text), MEANING.none) : h('span', { class: look }, text);
      return h('button', {
        type: 'button', class: look, title: allele === '' ? MEANING.none : null,
        'aria-pressed': String(Boolean(chosen && chosen.gene === gene && chosen.allele === allele)),
        onclick: () => choose(gene, allele),
      }, text);
    };
    fill(body,
      h('div', { class: 'table-scroll' }, h('table', { class: 'data haplotypes' },
        h('thead', {}, h('tr', {},
          h('th', { class: 'n' }, explained(h('span', {}, 'Chromosomes'), MEANING.chromosomes)),
          h('th', {}, explained(h('span', {}, 'Donors'), MEANING.donors)),
          stretch.genes.map((gene) => h('th', { class: 'gene' }, gene)))),
        h('tbody', {}, common.map((haplotype) => h('tr', { class: chosen && haplotype.alleles[at] !== chosen.allele ? 'without' : null },
          h('td', { class: 'n amount' }, h('i', { class: 'bar series-known', style: `width:${Math.max(3, Math.round((haplotype.chromosomes / most) * 64))}px` }), h('span', {}, one(haplotype.chromosomes))),
          h('td', { class: 'sure' }, String(haplotype.donors), h('small', {}, `${haplotype.donorsSure} sure`)),
          haplotype.alleles.map((allele, place) => h('td', { class: 'gene' },
            pill(stretch.genes[place], allele, ranks[place].filter((other) => other !== '').indexOf(allele))))))))),
      besidePanel(stretch, pairs, chosen));
  };
  draw();
  return h('figure', { class: 'chart-block stretch' },
    h('figcaption', {},
      h('div', {}, h('h3', {}, `${stretch.genes[0]} to ${stretch.genes.at(-1)}`)),
      h('p', {}, `${plural(stretch.genes.length, 'gene')}. ${plural(common.length, 'haplotype')} ${common.length === 1 ? 'accounts' : 'account'} for ${share(stretch.accounted)} of the chromosomes${others > 0 ? `; ${others} rarer ${others === 1 ? 'one is' : 'ones are'} not shown` : ''}.`)),
    body);
}

/** Two alleles of one gene that keep turning up in the same donors. */
function sameGeneBlock(pairs) {
  const often = pairs.filter((pair) => pair.often);
  if (often.length === 0) return null;
  return h('figure', { class: 'chart-block same-gene' },
    h('figcaption', {}, h('div', {}, h('h3', {}, 'Two alleles of one gene in the same donors')),
      h('p', {}, 'A chromosome is taken to carry one allele of a gene. When two alleles of the same gene keep turning up in the same donors, either the gene is present twice on a chromosome, or one of the two is not a real allele: a copy of the other with an error, or a sequence from another gene. The haplotypes around such a gene are less reliable. If one of the two is doubtful, exclude it in the step that found it and estimate the haplotypes again.')),
    h('div', { class: 'table-scroll' }, h('table', { class: 'data pairs' },
      h('thead', {}, h('tr', {},
        h('th', {}, 'Pair'),
        th('Donors with the first', 'Donors in whom the first allele of the pair is seen.', { class: 'n' }),
        th('with the second', 'Donors in whom the second allele of the pair is seen.', { class: 'n' }),
        th('with both', 'Donors in whom both are seen.', { class: 'n' }),
        th('both by chance', 'How many donors would have both if the two alleles had nothing to do with each other.', { class: 'n' }),
        th('q-value', 'How likely so many shared donors are by chance alone, made stricter for the number of pairs compared. Pairs up to 0.05 are listed.', { class: 'n' }))),
      h('tbody', {}, often.map((pair) => h('tr', {},
        h('td', {}, h('span', { class: 'allele' }, pair.a), h('span', { class: 'and' }, 'with'), h('span', { class: 'allele' }, pair.b)),
        h('td', { class: 'n' }, pair.donorsA ?? ''), h('td', { class: 'n' }, pair.donorsB ?? ''), h('td', { class: 'n' }, pair.both ?? ''),
        h('td', { class: 'n' }, pair.expected === null ? '' : one(pair.expected)),
        h('td', { class: 'n' }, tiny(pair.q))))))));
}

/**
 * `table` is what `analyze haplotypes` wrote; `pairs` and `sameGene` are
 * its tables of the alleles that lie together two at a time and of the
 * alleles of one gene in the same donors, or `null` where it wrote none.
 * Returns the summary of the step.
 */
export function haplotypesView({ table, pairs = null, sameGene = null }) {
  if (kept.table !== table) kept = { table, chosen: new Map() };
  const stretches = stretchesOf(table);
  const together = pairs ? togetherOf(pairs) : [];
  const long = stretches.filter((stretch) => stretch.genes.length > 1);
  const alone = stretches.filter((stretch) => stretch.genes.length === 1);
  const genes = stretches.reduce((sum, stretch) => sum + stretch.genes.length, 0);
  const figure = (name, value, note) => h('div', {}, h('dt', {}, name), h('dd', {}, value), note ? h('p', {}, note) : null);
  const commonIn = (list) => list.reduce((sum, stretch) => sum + stretch.haplotypes.filter((haplotype) => haplotype.common).length, 0);
  const loci = [...new Set(long.map((stretch) => stretch.locus))];
  const help = h('div', { class: 'explain-box', hidden: true }, howItIsWorkedOut());
  return h('div', { class: 'haplotypes-view' },
    h('dl', { class: 'figures large' },
      figure('Stretches', String(long.length), 'of two genes or more'),
      figure('Genes in them', String(genes - alone.length), `of ${genes}`),
      figure('Haplotypes', String(commonIn(long)), 'on enough chromosomes to count')),
    long.length === 0
      ? h('p', { class: 'empty' }, 'No neighbouring genes are inherited together in this cohort: every gene stands alone.')
      : [
          h('div', { class: 'lead-row' },
            h('p', { class: 'lead' }, 'Genes that sit close together on a chromosome are usually passed on as one piece. Each table below is one such piece, called a stretch. Each row is one version of it found in the cohort, a haplotype: the alleles that travel together on the same chromosome, and how many chromosomes carry them.'),
            h('button', {
              type: 'button', class: 'chip', 'aria-expanded': 'false', 'aria-label': 'How this is worked out',
              onclick: (event) => {
                help.hidden = !help.hidden;
                event.currentTarget.setAttribute('aria-expanded', String(!help.hidden));
              },
            }, '?')),
          help,
          loci.map((locus) => [
            loci.length > 1 || locus === null ? h('h3', { class: 'locus-name' }, locus ?? 'Genes without a known place') : null,
            long.filter((stretch) => stretch.locus === locus).map((stretch) => stretchBlock(stretch, together)),
          ]),
        ],
    alone.length > 0
      ? h('p', { class: 'help' }, `${alone.length === 1 ? 'One gene stands' : `${alone.length} genes stand`} alone: ${alone.map((stretch) => stretch.genes[0]).join(', ')}.`)
      : null,
    sameGene ? sameGeneBlock(sameGeneOf(sameGene)) : null);
}
