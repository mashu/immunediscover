// The summary of "Haplotypes". For every stretch of neighbouring genes:
// its blocks, alleles that are inherited together, with how well the
// donors support each; the whole haplotypes that the chromosomes of the
// cohort carry; and what lies on the chromosomes with an allele that is
// chosen. Below the stretches, the alleles of one gene that are seen in
// the same donors.

import { fill, h } from './dom.js';
import { explained, th } from './explain.js';
import { allelesByGene, besideOf, blocksOf, sameGeneOf, stretchesOf, togetherOf } from './haplotypes.js';
import { withThousands } from './tables.js';

const GUIDE = 'https://mashu.github.io/immunediscover/commands/#analyze-haplotypes';

const plural = (count, word) => `${withThousands(count)} ${word}${count === 1 ? '' : 's'}`;
const share = (value) => `${Math.round(value * 100)}%`;
const one = (number) => number.toFixed(1);
const tiny = (number) => (number === null ? '' : number < 0.001 ? number.toExponential(1) : number.toFixed(3));

const MEANING = {
  chromosomes: 'How many chromosomes of the cohort carry this. Every donor has two. Where a donor can be read in more than one way, its two chromosomes are shared out between what it may carry, by how likely each is, so the number is not always whole.',
  none: 'No allele of this gene on the chromosome: either the gene is missing from it, or none of its alleles was found.',
  any: 'Any allele of this gene: the block says nothing about it.',
  block: 'A block is a set of alleles of different genes that are inherited together. It is built from one allele and every allele that comes with it: at least 9 in 10 of the chromosomes with the one carry the other, and at most 4 in 10 of the chromosomes without it do. Alleles that all come with one another are one block.',
};

/** How often what has this support was real in cohorts that were simulated, so that the truth is known. */
const WAS_REAL = {
  block: 'more than 99 in 100 blocks with strong support were real, 16 of 17 with moderate support, and 2 of 5 with weak support',
  haplotype: '99 in 100 haplotypes with strong support were real, 30 of 31 with moderate support, and 7 in 10 with weak support',
};
const SURE_OF = {
  block: (count) => `In ${plural(count, 'donor')}, one chromosome is sure to carry all the alleles of this block`,
  haplotype: (count) => `${plural(count, 'donor')} ${count === 1 ? 'is' : 'are'} sure to carry this haplotype`,
  pair: (count) => `In ${plural(count, 'donor')}, the two alleles are sure to sit on the same chromosome, not one on each`,
};

/** What the support of a block, a haplotype or a pair of alleles rests on, in words. */
function supportMeaning(kind, donorsSure) {
  return `${SURE_OF[kind](donorsSure)}: the probability is 90% or more. Support is strong from 5 such donors, moderate for 3 or 4, and weak for fewer.${WAS_REAL[kind] ? ` In simulated cohorts, where the truth is known, ${WAS_REAL[kind]}.` : ''}`;
}

const SUPPORT = { strong: ['Strong', 3], moderate: ['Moderate', 2], weak: ['Weak', 1] };

/** Support as three dots, a word and the number of donors it rests on; what that means is told on hover. */
function supportMark(kind, support, donorsSure) {
  const [word, dots] = SUPPORT[support] ?? ['', 0];
  if (!word) return null;
  return explained(h('span', { class: `support ${support}` },
    h('span', { class: 'dots', 'aria-hidden': 'true' }, [0, 1, 2].map((at) => h('i', { class: at < dots ? 'on' : null }))),
    h('span', { class: 'word' }, word),
    h('span', { class: 'value' }, plural(donorsSure, 'donor'))), supportMeaning(kind, donorsSure));
}

/** How many blocks of a stretch are shown before the rest is asked for. */
const FIRST_BLOCKS = 6;

/** Which allele is chosen in which stretch, kept while the same result is shown. */
let kept = { table: null, chosen: new Map(), allBlocks: new Set(), whole: new Set() };

function howItIsWorkedOut() {
  return h('div', { class: 'explain' },
    h('p', {}, 'The numbers come from a model of how the data arise, in three steps:'),
    h('ol', {},
      h('li', {}, h('strong', {}, 'The cohort has a pool of haplotypes. '), 'Over a stretch, the chromosomes of a population are copies of a limited number of haplotypes. A chromosome carries one that others carry as well, or now and then a new one.'),
      h('li', {}, h('strong', {}, 'Each donor draws two chromosomes from the pool, '), 'one from each parent.'),
      h('li', {}, h('strong', {}, 'Each allele on them is found, or now and then missed, '), 'for example in a well with few reads.')),
    h('p', {}, 'The alleles of a donor do not say which sits on which chromosome, so the model reasons back. Donors who can be read in one way only show which haplotypes are in the pool and how common each is. That settles the donors who can be read in two ways: a reading that needs two common haplotypes is far more probable than one that needs two rare ones. A donor with two readings that are about as probable is sure of neither.'),
    h('dl', {},
      h('div', {}, h('dt', {}, 'Chromosomes'), h('dd', {}, 'Each donor gives its two chromosomes to the haplotypes it may carry, in proportion to how probable each reading is. Added up over all donors, this is the number of chromosomes with a haplotype or a block.')),
      h('div', {}, h('dt', {}, 'Blocks'), h('dd', {}, 'A haplotype says what a chromosome carries at every gene of a stretch. A block is the part that holds: a few alleles that are inherited together, whatever the chromosome carries at the other genes.')),
      h('div', {}, h('dt', {}, 'Support'), h('dd', {}, 'A donor is sure when one reading has a probability of 90% or more. Support counts these donors: strong from 5, moderate for 3 or 4, weak for fewer. It is a count of the people a block rests on, not a probability that the block is real.')),
      h('div', {}, h('dt', {}, 'Where a stretch ends'), h('dd', {}, 'A stretch continues for as long as one pool of a few haplotypes explains its genes. It ends where the next gene combines freely with those before it, so that one pool would need every combination.'))),
    h('p', {}, h('a', { href: GUIDE, target: '_blank', rel: 'noopener' }, 'The model in full, with an example'), '.'));
}

/** What lies on the chromosomes with the allele chosen in a stretch. */
function besidePanel(stretch, pairs, chosen) {
  if (pairs.length === 0 || !chosen) return null;
  const beside = besideOf(pairs, stretch, chosen.gene, chosen.allele);
  const name = chosen.allele === '' ? `no allele of ${chosen.gene}` : chosen.allele;
  if (!beside) return h('p', { class: 'help beside-hint' }, `Nothing is known to lie with ${name}.`);
  return h('div', { class: 'beside' },
    h('h4', {}, `On the ${one(beside.chromosomes)} chromosomes with ${name}`),
    h('div', { class: 'table-scroll' }, h('table', { class: 'data beside-table' },
      h('thead', {}, h('tr', {},
        h('th', {}, 'Gene'),
        h('th', {}, 'Allele on the same chromosome'),
        th('Chromosomes', 'The chromosomes that carry both, out of those that carry the chosen allele. Chromosomes are counted as the model divides the alleles of every donor over its two chromosomes; a donor for whom two ways are possible counts in part for each, so the numbers need not be whole.', { class: 'n' }),
        th('Share', 'The same as a share of the chromosomes with the chosen allele. The mark on the bar is where it would end if the two alleles had nothing to do with each other: a bar that runs well past the mark means the two are inherited together, a bar that stops at it means they are not.'),
        th('If unrelated', 'How many chromosomes would carry both if the two alleles had nothing to do with each other: the chromosomes with the one, times the share of all chromosomes that carry the other. When far more are found than this, the two are inherited together.', { class: 'n' }),
        h('th', {}, 'Support'))),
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
        h('td', {}, supportMark('pair', other.support, other.donorsSure)))))))));
}

/** One stretch: its blocks, then the whole haplotypes, each with the genes of the stretch as columns. */
function stretchBlock(stretch, pairs, blocks) {
  const common = stretch.haplotypes.filter((haplotype) => haplotype.common);
  const ranks = allelesByGene(stretch);
  const most = Math.max(1, ...common.map((haplotype) => haplotype.chromosomes), ...blocks.map((block) => block.chromosomes));
  const others = stretch.haplotypes.length - common.length;
  // The most carried allele of a gene is plain; the others are told apart by a tint.
  const lookOf = (gene, allele) => {
    if (allele === '') return 'pill none';
    const rank = (ranks[stretch.genes.indexOf(gene)] ?? []).filter((other) => other !== '').indexOf(allele);
    return rank === 0 ? 'pill usual' : `pill version-${rank < 0 ? 4 : Math.min(rank, 4)}`;
  };
  const body = h('div', {});
  const draw = () => {
    const chosen = kept.chosen.get(stretch.id) ?? null;
    const at = chosen ? stretch.genes.indexOf(chosen.gene) : -1;
    const isChosen = (gene, allele) => Boolean(chosen && chosen.gene === gene && chosen.allele === allele);
    const choose = (gene, allele) => {
      if (isChosen(gene, allele)) kept.chosen.delete(stretch.id);
      else kept.chosen.set(stretch.id, { gene, allele });
      draw();
    };
    const pill = (gene, allele) => {
      const look = lookOf(gene, allele);
      const text = allele === '' ? 'none' : allele;
      if (pairs.length === 0) return allele === '' ? explained(h('span', { class: look }, text), MEANING.none) : h('span', { class: look }, text);
      return h('button', {
        type: 'button', class: look, title: allele === '' ? MEANING.none : 'Show what is on the chromosomes with it',
        'aria-pressed': String(isChosen(gene, allele)), onclick: () => choose(gene, allele),
      }, text);
    };
    const amount = (chromosomes) => h('td', { class: 'n amount' },
      h('i', { class: 'bar series-known', style: `width:${Math.max(3, Math.round((chromosomes / most) * 64))}px` }), h('span', {}, one(chromosomes)));
    const head = () => h('thead', {}, h('tr', {},
      h('th', { class: 'n' }, explained(h('span', {}, 'Chromosomes'), MEANING.chromosomes)),
      h('th', {}, 'Support'),
      stretch.genes.map((gene) => h('th', { class: 'gene' }, gene))));
    const all = kept.allBlocks.has(stretch.id);
    const shown = all ? blocks : blocks.slice(0, FIRST_BLOCKS);
    const whole = h('details', { class: 'whole', open: kept.whole.has(stretch.id) ? '' : null },
      h('summary', {}, `Whole haplotypes (${common.length})`),
      h('p', { class: 'help' }, `What the chromosomes carry at every gene of the stretch. ${plural(common.length, 'haplotype')} ${common.length === 1 ? 'accounts' : 'account'} for ${share(stretch.accounted)} of the chromosomes${others > 0 ? `; ${others} rarer ${others === 1 ? 'one is' : 'ones are'} not shown` : ''}.`),
      h('div', { class: 'table-scroll' }, h('table', { class: 'data haplotypes' },
        head(),
        h('tbody', {}, common.map((haplotype) => h('tr', { class: chosen && haplotype.alleles[at] !== chosen.allele ? 'without' : null },
          amount(haplotype.chromosomes),
          h('td', {}, supportMark('haplotype', haplotype.support, haplotype.donorsSure)),
          haplotype.alleles.map((allele, place) => h('td', { class: 'gene' }, pill(stretch.genes[place], allele)))))))));
    whole.addEventListener('toggle', () => {
      if (whole.open) kept.whole.add(stretch.id);
      else kept.whole.delete(stretch.id);
    });
    fill(body,
      blocks.length === 0
        ? h('p', { class: 'help' }, 'No alleles of this stretch are inherited together as a block: the alleles of its genes combine in many ways.')
        : [
            h('div', { class: 'table-scroll' }, h('table', { class: 'data haplotypes blocks' },
              head(),
              h('tbody', {}, shown.map((block) => {
                const of = new Map(block.alleles.map((entry) => [entry.gene, entry.allele]));
                return h('tr', { class: chosen && of.has(chosen.gene) && of.get(chosen.gene) !== chosen.allele ? 'without' : null },
                  amount(block.chromosomes),
                  h('td', {}, supportMark('block', block.support, block.donorsSure)),
                  stretch.genes.map((gene) => h('td', { class: 'gene' }, of.has(gene) ? pill(gene, of.get(gene)) : h('span', { class: 'any', title: MEANING.any }, '·'))));
              })))),
            blocks.length > FIRST_BLOCKS
              ? h('button', { type: 'button', class: 'quiet more-blocks', onclick: () => { if (all) kept.allBlocks.delete(stretch.id); else kept.allBlocks.add(stretch.id); draw(); } },
                all ? `Show the first ${FIRST_BLOCKS}` : `Show all ${blocks.length} blocks`)
              : null,
          ],
      whole,
      besidePanel(stretch, pairs, chosen));
  };
  draw();
  return h('figure', { class: 'chart-block stretch' },
    h('figcaption', {},
      h('div', {}, h('h3', {}, `${stretch.genes[0]} to ${stretch.genes.at(-1)}`)),
      h('p', {}, `${plural(stretch.genes.length, 'gene')}, ${plural(blocks.length, 'block')}.`)),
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
        th('both by chance', 'How many donors would have both if the two alleles had nothing to do with each other: if every chromosome carried one allele of the gene, and the chromosomes were paired at random, two to a donor. Donors in whom no allele of the gene is seen are left out.', { class: 'n' }),
        th('q-value', 'How likely so many shared donors are by chance alone. The chance is that of this many donors with both, or more, when the chromosomes that carry the two alleles are paired at random, two to a donor; it is then made stricter for the number of pairs compared (Benjamini-Hochberg). Pairs up to 0.05 are listed.', { class: 'n' }))),
      h('tbody', {}, often.map((pair) => h('tr', {},
        h('td', {}, h('span', { class: 'allele' }, pair.a), h('span', { class: 'and' }, 'with'), h('span', { class: 'allele' }, pair.b)),
        h('td', { class: 'n' }, pair.donorsA ?? ''), h('td', { class: 'n' }, pair.donorsB ?? ''), h('td', { class: 'n' }, pair.both ?? ''),
        h('td', { class: 'n' }, pair.expected === null ? '' : one(pair.expected)),
        h('td', { class: 'n' }, tiny(pair.q))))))));
}

/**
 * `table` is what `analyze haplotypes` wrote; `blocks`, `pairs` and
 * `sameGene` are its tables of the blocks, of the alleles that lie
 * together two at a time and of the alleles of one gene in the same
 * donors, or `null` where it wrote none. Returns the summary of the step.
 */
export function haplotypesView({ table, blocks = null, pairs = null, sameGene = null }) {
  if (kept.table !== table) kept = { table, chosen: new Map(), allBlocks: new Set(), whole: new Set() };
  const blocksOfStretch = blocks ? blocksOf(blocks) : new Map();
  const stretches = stretchesOf(table);
  const together = pairs ? togetherOf(pairs) : [];
  const long = stretches.filter((stretch) => stretch.genes.length > 1);
  const alone = stretches.filter((stretch) => stretch.genes.length === 1);
  const genes = stretches.reduce((sum, stretch) => sum + stretch.genes.length, 0);
  const figure = (name, value, note) => h('div', {}, h('dt', {}, name), h('dd', {}, value), note ? h('p', {}, note) : null);
  const blocksIn = [...blocksOfStretch.values()].reduce((sum, list) => sum + list.length, 0);
  const loci = [...new Set(long.map((stretch) => stretch.locus))];
  const help = h('div', { class: 'explain-box', hidden: true }, howItIsWorkedOut());
  return h('div', { class: 'haplotypes-view' },
    h('dl', { class: 'figures large' },
      figure('Stretches', String(long.length), 'of two genes or more'),
      figure('Genes in them', String(genes - alone.length), `of ${genes}`),
      figure('Blocks', String(blocksIn), 'alleles inherited together')),
    long.length === 0
      ? h('p', { class: 'empty' }, 'No neighbouring genes are inherited together in this cohort: every gene stands alone.')
      : [
          h('div', { class: 'lead-row' },
            h('p', { class: 'lead' }, 'Genes that sit close together on a chromosome are usually passed on as one piece, called a stretch here. Each row below is a ', explained(h('span', {}, 'block'), MEANING.block), ': alleles of a stretch that are inherited together, with the number of chromosomes that carry them and how well your donors support it.'),
            h('button', {
              type: 'button', class: 'chip', 'aria-expanded': 'false', 'aria-label': 'How this is worked out',
              onclick: (event) => {
                help.hidden = !help.hidden;
                event.currentTarget.setAttribute('aria-expanded', String(!help.hidden));
              },
            }, '?')),
          help,
          h('p', { class: 'legend' },
            h('span', {}, h('span', { class: 'pill usual' }, 'allele'), 'the most common allele of a gene'),
            h('span', {}, h('span', { class: 'pill version-1' }, 'allele'), h('span', { class: 'pill version-2' }, 'allele'), h('span', { class: 'pill version-3' }, 'allele'), 'its other alleles, each in a colour of its own'),
            h('span', {}, h('span', { class: 'pill none' }, 'none'), 'no allele of the gene on the chromosome'),
            h('span', {}, h('span', { class: 'any' }, '·'), 'any allele: the block says nothing about this gene')),
          loci.map((locus) => [
            loci.length > 1 || locus === null ? h('h3', { class: 'locus-name' }, locus ?? 'Genes without a known place') : null,
            long.filter((stretch) => stretch.locus === locus).map((stretch) => stretchBlock(stretch, together, blocksOfStretch.get(stretch.id) ?? [])),
          ]),
        ],
    alone.length > 0
      ? h('p', { class: 'help' }, `${alone.length === 1 ? 'One gene stands' : `${alone.length} genes stand`} alone: ${alone.map((stretch) => stretch.genes[0]).join(', ')}.`)
      : null,
    sameGene ? sameGeneBlock(sameGeneOf(sameGene)) : null);
}
