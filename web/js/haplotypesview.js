// The summary of "Haplotypes": every stretch of neighbouring genes with
// the versions of it that the chromosomes of the cohort carry.

import { h } from './dom.js';
import { explained } from './explain.js';
import { allelesByGene, stretchesOf } from './haplotypes.js';
import { withThousands } from './tables.js';

const plural = (count, word) => `${withThousands(count)} ${word}${count === 1 ? '' : 's'}`;
const share = (value) => `${Math.round(value * 100)}%`;

const MEANING = {
  chromosomes: 'The chromosomes of the cohort expected to carry this haplotype. Every donor has two; which of a donor’s alleles lie on which chromosome is worked out from all donors together, so the number need not be whole.',
  donors: 'Donors whose most likely two haplotypes include this one. “Sure”: those of them for whom these two are at least nine times as likely as all others together. A haplotype that no donor is sure to carry rests on donors whose two chromosomes are told apart only by what is common in the cohort.',
  none: 'No allele of this gene on the chromosome: the gene is not there, or none of its alleles was found.',
};

/** One stretch: its genes as columns, a common haplotype per row. */
function stretchTable(stretch) {
  const common = stretch.haplotypes.filter((haplotype) => haplotype.common);
  const ranks = allelesByGene(stretch);
  const most = Math.max(1, ...common.map((haplotype) => haplotype.chromosomes));
  const others = stretch.haplotypes.length - common.length;
  return h('figure', { class: 'chart-block stretch' },
    h('figcaption', {},
      h('div', {}, h('h3', {}, `${stretch.genes[0]} to ${stretch.genes.at(-1)}`)),
      h('p', {}, `${plural(stretch.genes.length, 'gene')}. ${plural(common.length, 'haplotype')} account for ${share(stretch.accounted)} of the chromosomes${others > 0 ? `; ${others} rarer ${others === 1 ? 'one is' : 'ones are'} not shown` : ''}.`)),
    h('div', { class: 'table-scroll' }, h('table', { class: 'data haplotypes' },
      h('thead', {}, h('tr', {},
        h('th', { class: 'n' }, explained(h('span', {}, 'Chromosomes'), MEANING.chromosomes)),
        h('th', {}, explained(h('span', {}, 'Donors'), MEANING.donors)),
        stretch.genes.map((gene) => h('th', { class: 'gene' }, gene)))),
      h('tbody', {}, common.map((haplotype) => h('tr', {},
        h('td', { class: 'n amount' }, h('i', { class: 'bar series-known', style: `width:${Math.max(3, Math.round((haplotype.chromosomes / most) * 64))}px` }), h('span', {}, haplotype.chromosomes.toFixed(1))),
        h('td', { class: 'sure' }, String(haplotype.donors), h('small', {}, `${haplotype.donorsSure} sure`)),
        haplotype.alleles.map((allele, at) => h('td', { class: 'gene' },
          allele === ''
            ? explained(h('span', { class: 'pill none' }, 'none'), MEANING.none)
            // The most carried allele of a gene is plain; the others are told apart by a tint.
            : h('span', { class: `pill version-${Math.min(ranks[at].filter((other) => other !== '').indexOf(allele), 4)}` }, allele)))))))));
}

/**
 * `table` is what `analyze haplotypes` wrote. Returns the summary of the
 * step.
 */
export function haplotypesView(table) {
  const stretches = stretchesOf(table);
  const long = stretches.filter((stretch) => stretch.genes.length > 1);
  const alone = stretches.filter((stretch) => stretch.genes.length === 1);
  const genes = stretches.reduce((sum, stretch) => sum + stretch.genes.length, 0);
  const figure = (name, value, note) => h('div', {}, h('dt', {}, name), h('dd', {}, value), note ? h('p', {}, note) : null);
  const commonIn = (list) => list.reduce((sum, stretch) => sum + stretch.haplotypes.filter((haplotype) => haplotype.common).length, 0);
  const loci = [...new Set(long.map((stretch) => stretch.locus))];
  return h('div', { class: 'haplotypes-view' },
    h('dl', { class: 'figures large' },
      figure('Stretches', String(long.length), 'of two genes or more'),
      figure('Genes in them', String(genes - alone.length), `of ${genes}`),
      figure('Haplotypes', String(commonIn(long)), 'on enough chromosomes to count')),
    long.length === 0
      ? h('p', { class: 'empty' }, 'No two neighbouring genes come in a few versions together. Every gene stands alone.')
      : [
          h('p', { class: 'lead' }, 'A stretch is a run of neighbouring genes that is inherited in one piece. Every row is one version of it: the alleles that lie on one chromosome.'),
          loci.map((locus) => [
            loci.length > 1 || locus === null ? h('h3', { class: 'locus-name' }, locus ?? 'Genes without a known place') : null,
            long.filter((stretch) => stretch.locus === locus).map(stretchTable),
          ]),
        ],
    alone.length > 0
      ? h('p', { class: 'help' }, `${alone.length === 1 ? 'One gene stands' : `${alone.length} genes stand`} alone: ${alone.map((stretch) => stretch.genes[0]).join(', ')}.`)
      : null);
}
