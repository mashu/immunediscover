// The view of alleles that are carried together: groups of them laid out
// along the locus, one row per group, and for the chosen group the donors
// that carry it and the pairs that hold it together.

import { h, fill, tip } from './dom.js';
import { explained as explain, th } from './explain.js';
import { alongLoci, segmentName } from './locus.js';
import { geneOf } from './regions.js';
import { donorsOf, groupsOf } from './together.js';

const GUIDE = 'https://mashu.github.io/immunediscover/web-app/#alleles-carried-together';

/** What was chosen in the view, kept while the same result is shown. */
let kept = { pairs: null };

const short = (allele) => allele.slice(geneOf(allele).length) || allele;
const two = (number) => number.toFixed(2);
const few = (number) => (number >= 10 ? Math.round(number).toString() : number.toFixed(1));
const tiny = (number) => (number === null ? '' : number < 0.001 ? number.toExponential(1) : number.toFixed(3));
const plural = (count, word) => `${count} ${word}${count === 1 ? '' : 's'}`;

/** The name of an allele, with the mark of one that is not in the database. */
function alleleName(allele, fresh, text = allele) {
  return h('span', { class: 'allele' }, fresh.has(allele) ? h('span', { class: 'tag-new' }, h('i', { 'aria-hidden': 'true' })) : null, text);
}

function explained() {
  return h('div', { class: 'explain' },
    h('p', {}, 'Two alleles go together when the donors that carry one mostly carry the other as well. Genes that lie close on a chromosome are inherited in one piece, so their alleles go together; a group of such alleles is a candidate for a stretch of chromosome that many donors share.'),
    h('dl', {},
      h('div', {}, h('dt', {}, 'How strongly'), h('dd', {}, 'The correlation between two alleles over the donors (', h('code', {}, 'phi'), ' in the table). 1: always in the same donors. 0: together no more often than chance brings about. Below 0: they avoid each other, as two alleles of one gene do.')),
      h('div', {}, h('dt', {}, 'By chance'), h('dd', {}, 'With few donors, two rare alleles land in the same donors now and then without any reason. The table gives the probability of that for every pair, adjusted for the number of pairs compared (', h('code', {}, 'q_value'), '). Pairs above the q-value set in the form hold no group together.')),
      h('div', {}, h('dt', {}, 'Strength of a group'), h('dd', {}, 'The mean correlation over all pairs of its alleles. In a group near 1 every allele comes with every other; a lower value means a chain, in which the first and the last allele are seldom together.'))),
    h('p', {}, 'A group is a candidate, not a proof. A donor has two chromosomes and the reads do not tell them apart, so a donor who carries all alleles of a group may have them on different chromosomes. The common version of a stretch forms a group as well, since its alleles are missing together in the donors with two copies of the other version. Donors with few reads lack alleles of many genes at once, and related donors share whole chromosomes: both look like alleles going together. ',
      h('a', { href: GUIDE, target: '_blank', rel: 'noopener' }, 'More in the guide'), '.'));
}

/**
 * The columns of the locus view: the genes with an allele in a group, in
 * the order of the locus, and between them how many genes were left out.
 */
function columnsOf(groups, everyGene, order) {
  const used = new Set(groups.flatMap((group) => group.alleles.map(geneOf)));
  const columns = [];
  for (const { locus, genes } of alongLoci(everyGene, order)) {
    let last = null;
    for (const entry of genes) {
      if (!used.has(entry.gene)) continue;
      const between = last === null ? 0 : entry.at - last.at - 1;
      if (between > 0 && locus !== null) columns.push({ skipped: between, locus, segment: entry.segment === last.segment ? entry.segment : null });
      columns.push({ gene: entry.gene, locus, segment: entry.segment });
      last = entry;
    }
  }
  return columns;
}

/**
 * The choice of where the order of the genes comes from: their names, or
 * one of the files that were added. `geneOrder` is `{ files, chosen,
 * order, choose }`; with a file chosen, a line says how many genes of the
 * table it places.
 */
function orderControl(geneOrder, everyGene) {
  const placed = geneOrder.order ? everyGene.filter((gene) => geneOrder.order.has(gene)).length : 0;
  const note = !geneOrder.chosen ? null
    : placed === 0 ? `${geneOrder.chosen} names none of the ${everyGene.length} genes of this table: nothing is laid along a locus. A file for the order has one gene per line.`
        : placed < everyGene.length ? `${geneOrder.chosen} places ${placed} of the ${everyGene.length} genes; the others come last.` : null;
  return h('div', { class: 'control gene-order' },
    h('label', { for: 'gene-order' }, 'Order of the genes'),
    h('select', { id: 'gene-order', onchange: (event) => geneOrder.choose(event.currentTarget.value) },
      h('option', { value: '', selected: !geneOrder.chosen }, 'from their names'),
      geneOrder.files.map((path) => h('option', { value: path, selected: path === geneOrder.chosen }, `from ${path}`))),
    geneOrder.files.length === 0 ? h('p', { class: 'help' }, 'For a species whose gene names do not tell their place: add a text file with one gene per line, in their order along the chromosome, and choose it here.') : null,
    note ? h('p', { class: 'help' }, note) : null);
}

/** The loci a group has alleles in. */
const lociOf = (group, columns) => [...new Set(columns.filter((column) => column.gene && group.alleles.some((allele) => geneOf(allele) === column.gene)).map((column) => column.locus))];

function tracks({ groups, columns, carriers, selected, choose }) {
  // Bands over the genes: the locus and the kind of gene.
  const bands = [];
  for (const column of columns) {
    const name = column.locus === null ? 'Place not known' : `${column.locus} ${segmentName(column.segment)}`.trim();
    const last = bands[bands.length - 1];
    if (last && last.locus === column.locus && (column.segment === null || last.segment === column.segment)) last.span += 1;
    else bands.push({ locus: column.locus, segment: column.segment, name, span: 1 });
  }
  const head = h('thead', {},
    h('tr', { class: 'bands' }, explain(h('th', { class: 'group-head', rowspan: 2, scope: 'col' }, 'Group', h('span', {}, 'strength')),
      'Alleles joined by pairs that go together. The strength of a group is the mean over all pairs of its alleles of how strongly a pair goes together: 1 when every donor carries all of them or none.'),
      bands.map((band) => h('th', { colspan: band.span, scope: 'colgroup' }, h('span', {}, band.name)))),
    h('tr', { class: 'genes' }, columns.map((column) => (column.gene
      ? h('th', { scope: 'col' }, column.gene)
      : tip.on(h('th', { class: 'skipped', tabindex: 0, 'aria-label': `${plural(column.skipped, 'gene')} between, without an allele in a group` }, '···'), () => [h('strong', {}, plural(column.skipped, 'gene')), h('span', {}, 'lie between, with no allele in a group')])))));

  const rows = groups.map((group, index) => {
    const donors = donorsOf(group, carriers);
    const linked = new Set(group.links.map((pair) => `${pair.a}\t${pair.b}`));
    const direct = (xs, ys) => xs.some((x) => ys.some((y) => linked.has(`${x}\t${y}`) || linked.has(`${y}\t${x}`)));
    const cells = columns.map((column) => (column.gene ? group.alleles.filter((allele) => geneOf(allele) === column.gene) : []));
    const filled = cells.map((alleles, at) => (alleles.length > 0 ? at : -1)).filter((at) => at >= 0);
    // The line from one allele to the next: drawn through, or dashed when
    // the two are joined only by way of other alleles of the group.
    const line = new Array(columns.length).fill(null);
    for (let k = 0; k + 1 < filled.length; k += 1) {
      const [from, to] = [filled[k], filled[k + 1]];
      const kind = columns[from].locus !== columns[to].locus ? 'far' : direct(cells[from], cells[to]) ? 'held' : 'loose';
      line[from] = { ...line[from], out: kind };
      line[to] = { ...line[to], in: kind };
      for (let at = from + 1; at < to; at += 1) line[at] = { in: kind, out: kind };
    }
    const label = h('button', { type: 'button', class: 'group-label', 'aria-pressed': String(index === selected), onclick: () => choose(index) },
      h('strong', {}, `Group ${index + 1}`),
      h('span', {}, `${plural(group.alleles.length, 'allele')}, all in ${plural(donors.all, 'donor')}`),
      h('span', { class: 'strength' }, h('span', { class: 'bar-track', 'aria-hidden': 'true' }, h('i', { class: 'bar series-known', style: `width:${Math.max(0, Math.min(1, group.strength)) * 100}%` })), two(group.strength)));
    return h('tr', { class: index === selected ? 'chosen' : null },
      h('th', { scope: 'row' }, label),
      cells.map((alleles, at) => h('td', { class: [line[at]?.in ? `in-${line[at].in}` : '', line[at]?.out ? `out-${line[at].out}` : '', columns[at].gene ? '' : 'skipped'].filter(Boolean).join(' ') || null },
        alleles.map((allele) => tip.on(h('span', { class: `pill${carriers.fresh.has(allele) ? ' new' : ''}`, tabindex: 0 }, short(allele)), () => {
          const strongest = group.pairs.find((pair) => (pair.a === allele || pair.b === allele) && pair.joins);
          return [
            h('strong', {}, allele),
            h('span', {}, `${carriers.fresh.has(allele) ? 'Not in the database. ' : ''}Carried by ${plural(carriers.of.get(allele)?.size ?? 0, 'donor')}.`),
            strongest ? h('span', {}, `Goes with ${strongest.a === allele ? strongest.b : strongest.a} most strongly: ${two(strongest.phi)}.`) : null,
          ];
        })))));
  });
  return h('div', { class: 'locus-scroll', tabindex: 0, role: 'region', 'aria-label': 'Groups of alleles along the locus' },
    h('table', { class: 'locus' }, head, h('tbody', {}, rows)));
}

/** Who carries which allele of a group: one column per donor. */
function donorMatrix(group, donors, carriers, order) {
  const alleles = [...group.alleles].sort((a, b) => order.get(geneOf(a)) - order.get(geneOf(b)) || a.localeCompare(b, 'en', { numeric: true }));
  const columns = `max-content repeat(${donors.rows.length}, 11px)`;
  const spans = [[donors.all, `all ${alleles.length} alleles`], [donors.some, 'some of them']].filter(([count]) => count > 0);
  return h('div', { class: 'matrix-scroll' },
    h('div', { class: 'matrix', style: `grid-template-columns:${columns}` },
      h('span', {}),
      // The words above a block of donors, as far as the block has room for them.
      spans.map(([count, words]) => h('span', { class: 'matrix-span', style: `grid-column:span ${count}`, title: `${plural(count, 'donor')} with ${words}` },
        [`${count} with ${words}`, `${count} with ${words.split(' ')[0]}`, String(count)].find((text, at) => at === 2 || text.length * 6.2 < count * 13))),
      alleles.flatMap((allele) => [
        h('span', { class: 'matrix-name' }, alleleName(allele, carriers.fresh)),
        ...donors.rows.map((row) => tip.on(h('i', { class: row.carried.has(allele) ? (carriers.fresh.has(allele) ? 'on new' : 'on') : 'off' }),
          () => [h('strong', {}, row.donor), h('span', {}, `${row.carried.has(allele) ? 'carries' : 'does not carry'} ${allele}`), h('span', {}, `${row.carried.size} of the ${alleles.length} alleles of the group`)])),
      ])));
}

function pairTable(group, carriers) {
  return h('div', { class: 'table-scroll' }, h('table', { class: 'data pairs' },
    h('thead', {}, h('tr', {},
      th('Pair', 'Two alleles of the group. A greyed pair does not hold by itself at the strength chosen above; its alleles are in the group by way of others.'),
      th('Donors with the first', 'Donors that carry the first allele of the pair.', { class: 'n' }),
      th('with the second', 'Donors that carry the second allele of the pair.', { class: 'n' }),
      th('with both', 'Donors that carry both alleles.', { class: 'n' }),
      th('both by chance', 'How many donors would carry both if the two alleles had nothing to do with each other: the share of donors with the first, times the share with the second, times all donors.', { class: 'n' }),
      th('How strongly', 'From -1 to 1 (the phi coefficient). 1: every donor carries both or neither. 0: together as often as chance brings about. Below 0: they avoid each other, as two alleles of one gene on the two chromosomes do.', { class: 'n' }),
      h('th', {}),
      th('q-value', 'How likely so many shared donors are by chance alone, made stricter for the number of pairs that were compared. Small means the pair is not there by chance; pairs up to 0.05 count as holding.', { class: 'n' }))),
    h('tbody', {}, group.pairs.map((pair) => {
      const held = pair.joins;
      return h('tr', { class: held ? null : 'not-held' },
        h('td', {}, alleleName(pair.a, carriers.fresh), h('span', { class: 'and' }, 'with'), alleleName(pair.b, carriers.fresh)),
        h('td', { class: 'n' }, pair.donorsA ?? ''), h('td', { class: 'n' }, pair.donorsB ?? ''), h('td', { class: 'n' }, pair.both ?? ''),
        h('td', { class: 'n' }, pair.expected === null ? '' : few(pair.expected)),
        h('td', { class: 'n' }, two(pair.phi)),
        h('td', { class: 'share-cell' }, h('span', { class: 'bar-track' }, h('i', { class: `bar series-${held ? 'known' : 'other'}`, style: `width:${Math.max(0, pair.phi) * 100}%` }))),
        h('td', { class: 'n' }, tiny(pair.q)));
    }))));
}

function detail({ group, index, carriers, columns }) {
  const donors = donorsOf(group, carriers);
  const none = carriers.donors.size - donors.rows.length;
  const order = new Map(columns.filter((column) => column.gene).map((column, at) => [column.gene, at]));
  const loci = lociOf(group, columns).filter((locus) => locus !== null);
  const weak = group.pairs.filter((pair) => !pair.joins).length + (group.alleles.length * (group.alleles.length - 1)) / 2 - group.pairs.length;
  return h('section', { class: 'group-detail' },
    h('h3', {}, `Group ${index + 1}`),
    h('p', { class: 'lead' }, `${plural(donors.all, 'donor')} of ${carriers.donors.size} carry all ${group.alleles.length} alleles, ${donors.some} carry some of them and ${none} none.`),
    loci.length > 1 ? h('p', { class: 'note' }, `The alleles of this group lie in different loci (${loci.join(' and ')}), on different chromosomes: they are not one stretch of chromosome. Donors who are related, or of one origin, share alleles in this way.`) : null,
    h('figure', { class: 'chart-block' },
      h('figcaption', {}, h('div', {}, h('h4', {}, 'The donors that carry it')), h('p', {}, 'A column per donor with any allele of the group, those with most of them first. A filled square: the donor carries the allele.')),
      donorMatrix(group, donors, carriers, order)),
    h('figure', { class: 'chart-block' },
      h('figcaption', {}, h('div', {}, h('h4', {}, 'The pairs of its alleles')), h('p', {}, `"Both by chance" is the number of donors that would carry both alleles if the two had nothing to do with each other.${weak > 0 ? ' Pairs in grey do not hold by themselves: these alleles are in the group by way of the others.' : ''}`)),
      pairTable(group, carriers)));
}

/**
 * The view. `pairs` are the pairs of the result table, `carriers` who
 * carries what (from the table the step read).
 */
export function togetherView({ pairs, carriers, geneOrder = null }) {
  if (kept.pairs !== pairs) kept = { pairs, order: 'strongest', selected: 0 };
  if (pairs.length === 0) return h('p', { class: 'empty' }, 'No two alleles share a donor: there is nothing to compare. The step needs a table with several donors.');

  const everyAllele = new Set([...pairs.flatMap((pair) => [pair.a, pair.b]), ...carriers.of.keys()]);
  const everyGene = [...new Set([...everyAllele].map(geneOf))];
  const compared = new Set(pairs.flatMap((pair) => [pair.a, pair.b])).size;

  const figures = h('dl', { class: 'figures large' });
  const body = h('div', {});
  const help = h('div', { class: 'explain-box', hidden: true }, explained());
  const figure = (name, value, note) => h('div', {}, h('dt', {}, name), h('dd', {}, value), note ? h('p', {}, note) : null);

  const draw = () => {
    const groups = groupsOf(pairs);
    const columns = columnsOf(groups, everyGene, geneOrder?.order ?? null);
    const place = new Map(columns.filter((column) => column.gene).map((column, at) => [column.gene, at]));
    const firstPlace = (group) => Math.min(...group.alleles.map((allele) => place.get(geneOf(allele)) ?? Infinity));
    if (kept.order === 'largest') groups.sort((a, b) => b.alleles.length - a.alleles.length || b.strength - a.strength);
    if (kept.order === 'locus') groups.sort((a, b) => firstPlace(a) - firstPlace(b) || b.strength - a.strength);
    kept.selected = Math.min(kept.selected, Math.max(0, groups.length - 1));
    const held = pairs.filter((pair) => pair.joins).length;
    fill(figures,
      figure('Donors', String(carriers.donors.size)),
      figure('Alleles compared', String(compared), `${pairs.length} pairs share a donor`),
      figure('Pairs that go together', String(held), 'they hold the groups together'),
      figure('Groups', String(groups.length), groups.length > 0 ? `of ${Math.min(...groups.map((g) => g.alleles.length))} to ${Math.max(...groups.map((g) => g.alleles.length))} alleles` : null));
    if (groups.length === 0) {
      fill(body, h('p', { class: 'empty' }, pairs[0].group === undefined
        ? 'The table does not name groups: it was written by an earlier version of the program. Run the step again.'
        : 'No alleles go together as strongly as the step asked for. In the form above, lower the strength or raise the q-value, and run the step again; with few donors hardly any pair has a small q-value.'));
      return;
    }
    const choose = (index) => {
      kept.selected = index;
      draw();
    };
    // Where the locus was scrolled to stays; a group chosen out of sight is brought into it.
    const scrolledTo = body.querySelector('.locus-scroll')?.scrollLeft ?? 0;
    fill(body,
      h('figure', { class: 'chart-block' },
        h('figcaption', {},
          h('div', {}, h('h3', {}, 'Groups along the locus'),
            h('ul', { class: 'chart-legend' },
              h('li', {}, h('i', { class: 'line-key held', 'aria-hidden': 'true' }), 'go together'),
              h('li', {}, h('i', { class: 'line-key loose', 'aria-hidden': 'true' }), 'only by way of the others'),
              carriers.fresh.size > 0 ? h('li', {}, h('i', { class: 'swatch series-new', 'aria-hidden': 'true' }), 'not in the database') : null)),
          h('p', {}, `Every row is a group of alleles carried by the same donors. Genes stand from left to right as they lie on the chromosome, ${geneOrder?.order ? `in the order of ${geneOrder.chosen}` : 'as far as their names tell'}; genes without an allele in a group are left out. Select a group to see its donors.`)),
        tracks({ groups, columns, carriers, selected: kept.selected, choose })),
      detail({ group: groups[kept.selected], index: kept.selected, carriers, columns }));
    const scroll = body.querySelector('.locus-scroll');
    const pills = [...scroll.querySelectorAll('tr.chosen .pill')];
    const label = scroll.querySelector('tbody th').offsetWidth;
    const table = scroll.querySelector('table').getBoundingClientRect();
    const [first, last] = [pills[0], pills[pills.length - 1]].map((pill) => pill.parentElement.getBoundingClientRect());
    const [from, to] = [first.left - table.left, last.right - table.left];
    const inSight = from >= scrolledTo + label && Math.min(to, from + scroll.clientWidth - label) <= scrolledTo + scroll.clientWidth;
    scroll.scrollLeft = inSight ? scrolledTo : from - label - 24;
  };

  const orders = [['strongest', 'Strongest'], ['largest', 'Largest'], ['locus', 'Along the locus']];
  const controls = h('div', { class: 'together-controls' },
    h('p', { class: 'help grouped-by' }, 'To group more strictly or more loosely, change the strength or the q-value in the form above and run the step again.'),
    h('div', { class: 'control' },
      h('span', { id: 'together-order' }, 'First'),
      h('div', { class: 'segments', role: 'radiogroup', 'aria-labelledby': 'together-order' }, orders.map(([id, label]) =>
        h('label', {}, h('input', { type: 'radio', name: 'together-order', checked: kept.order === id, onchange: () => { kept.order = id; kept.selected = 0; draw(); } }), h('span', {}, label))))),
    geneOrder ? orderControl(geneOrder, everyGene) : null,
    h('button', {
      type: 'button', class: 'chip', 'aria-expanded': 'false', 'aria-label': 'How to read this',
      onclick: (event) => {
        help.hidden = !help.hidden;
        event.currentTarget.setAttribute('aria-expanded', String(!help.hidden));
      },
    }, '?'));

  draw();
  return h('div', { class: 'summary together' }, figures, controls, help, body);
}
