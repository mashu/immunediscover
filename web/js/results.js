// What a step shows when it has run: a summary with charts, the tables it
// wrote, and the messages of the program.

import { DOTS_UP_TO, bars, columns, legend, median, spread } from './charts.js';
import { align, described, withoutFoundSuffix } from './align.js';
import { h, fill, tip } from './dom.js';
import { isNew, totals } from './platemodel.js';
import { numberOf, readTable, records, textOf, withThousands } from './tables.js';

const figure = (name, value, note) => h('div', {}, h('dt', {}, name), h('dd', {}, value), note ? h('p', {}, note) : null);

/** Summary of demultiplexing: how the reads are spread over the wells. */
function readsSummary(model) {
  const plate = totals(model);
  const wells = [...model.wells.values()].filter((well) => well.reads !== undefined);
  if (wells.length === 0) return null;
  const low = new Set(plate.low.map((well) => well.well));
  const sorted = [...wells].sort((a, b) => b.reads - a.reads);
  return h('div', { class: 'summary' },
    h('dl', { class: 'figures large' },
      figure('Reads given to donors', withThousands(plate.reads)),
      figure('Wells with reads', `${wells.length - plate.empty} of ${wells.length}`),
      figure('Usual reads per well', plate.typical === null ? 'none' : withThousands(plate.typical), 'the median'),
      figure('Wells with few reads', String(plate.low.length), plate.low.length > 0 ? plate.low.map((well) => well.place.name).join(', ') : null)),
    h('figure', { class: 'chart-block' },
      h('figcaption', {}, h('div', {}, h('h3', {}, 'Reads per well')), h('p', {}, 'Wells from most to fewest reads. A well with less than a tenth of the usual number probably failed; its results will be weak.')),
      columns(sorted.map((well) => ({ label: `${well.place.name}  ${well.donor ?? ''}`, value: well.reads, flagged: low.has(well.well) })), { unit: 'reads', flagNote: 'Few reads: the well probably failed' })));
}

/** Summary of a table of alleles per donor. */
function allelesSummary(table, { withNew, database }) {
  const rows = records(table, ['case', 'gene', 'allele_name', 'nearest_allele', 'sequence', 'db_distance', 'count', 'evidence', 'relation', 'donors', 'expected_errors_median']);
  if (rows.length === 0) return h('p', { class: 'empty' }, 'The table has no rows: nothing passed the thresholds.');
  const alleles = new Map();
  for (const row of rows) {
    let allele = alleles.get(row.allele_name);
    if (!allele) {
      allele = { name: row.allele_name, gene: row.gene, isNew: isNew(row), nearest: row.nearest_allele, sequence: row.sequence, distance: numberOf(row.db_distance), carriers: new Set(), reads: [], relations: new Map(), donors: numberOf(row.donors) };
      alleles.set(row.allele_name, allele);
    }
    // The relation is judged in every donor on its own.
    if (row.relation) allele.relations.set(row.relation, (allele.relations.get(row.relation) ?? 0) + 1);
    allele.carriers.add(row.case);
    allele.reads.push({ label: row.case, value: numberOf(row.count) ?? 0 });
  }
  const donors = new Set(rows.map((row) => row.case)).size;
  const list = [...alleles.values()].sort((a, b) => a.gene.localeCompare(b.gene, 'en', { numeric: true }) || a.name.localeCompare(b.name, 'en', { numeric: true }));
  const fresh = list.filter((allele) => allele.isNew);
  // Reads of a sequence in the donors that carry it: the median, and from
  // the lowest to the highest when they differ.
  const readsOf = (allele) => {
    const values = allele.reads.map((item) => item.value);
    const middle = median(values);
    const [low, high] = [Math.min(...values), Math.max(...values)];
    return h('span', { class: 'reads-range' },
      h('strong', {}, Number.isInteger(middle) ? withThousands(middle) : middle.toFixed(1)),
      low === high ? null : h('span', {}, `${withThousands(low)} to ${withThousands(high)}`));
  };
  // One scale for the reads of every row, so that rows and tables compare.
  const mostReads = Math.max(1, ...list.flatMap((allele) => allele.reads.map((item) => item.value)));
  const howReadsAreDrawn = `For up to ${DOTS_UP_TO} donors a dot each; for more, a box over the middle half of the donors with lines out to the lowest and the highest. The tick is the median.`;
  const shortName = (allele) => (allele.name.startsWith(`${allele.gene}*`) ? allele.name.slice(allele.gene.length) : allele.name);

  // Every allele: how many donors carry it, and how many reads it has in them.
  let gene = null;
  const everyAllele = h('figure', { class: 'chart-block' },
    h('figcaption', {},
      h('div', {}, h('h3', {}, 'Every allele: its donors and its reads'), fresh.length > 0 ? legend([{ series: 'known', label: 'In the database' }, { series: 'new', label: 'Not in the database' }]) : null),
      h('p', {}, `Reads are counted per donor that carries the allele: the median, the lowest and the highest. ${howReadsAreDrawn}`)),
    h('div', { class: 'table-scroll' }, h('table', { class: 'data alleles' },
      h('thead', {}, h('tr', {}, h('th', {}, 'Allele'), h('th', { class: 'n' }, 'Donors'), h('th', {}, `of ${donors}`), h('th', { class: 'n' }, 'Reads in a donor'), h('th', {}, 'Every donor'))),
      h('tbody', {}, list.flatMap((allele) => {
        const series = allele.isNew ? 'new' : 'known';
        const row = h('tr', {},
          h('td', {}, h('span', { class: 'allele', title: allele.name }, shortName(allele)), allele.isNew ? h('span', { class: 'tag-new' }, h('i', { 'aria-hidden': 'true' }), 'new') : null),
          h('td', { class: 'n' }, allele.carriers.size),
          h('td', { class: 'share-cell' }, h('span', { class: 'bar-track' }, h('i', { class: `bar series-${series}`, style: `width:${(100 * allele.carriers.size) / donors}%` }))),
          h('td', { class: 'n' }, readsOf(allele)),
          h('td', { class: 'spread-cell' }, spread(allele.reads, { unit: 'reads', highest: mostReads, series })));
        if (allele.gene === gene) return [row];
        gene = allele.gene;
        return [h('tr', { class: 'gene-row' }, h('th', { colspan: 5, scope: 'rowgroup' }, gene)), row];
      })))));

  const columns = 7;
  const explained = h('tr', { class: 'explain-row', hidden: true }, h('td', { colspan: columns }, relationExplained()));
  const newTable = fresh.length === 0 ? null : h('figure', { class: 'chart-block' },
    h('figcaption', {}, h('div', {}, h('h3', {}, 'Sequences that are not in the database')), h('p', {}, 'Candidates for new alleles. One carried by several donors, with as many reads as the known alleles beside it, is the more convincing. Reads are counted per donor that carries the sequence: the median, the lowest and the highest. Select a name to see where the sequence differs from the database.')),
    h('div', { class: 'table-scroll' }, h('table', { class: 'data' },
      h('thead', {}, h('tr', {}, h('th', {}, 'Name'), h('th', {}, 'Nearest known allele'), h('th', { class: 'n' }, 'Differences'), h('th', { class: 'n' }, 'Donors'), h('th', { class: 'n' }, 'Reads in a donor'), h('th', {}, 'Every donor'),
        h('th', { class: 'with-chip' }, 'Relation', h('button', {
          type: 'button', class: 'chip', 'aria-expanded': 'false', 'aria-label': 'What the relation means',
          onclick: (event) => {
            explained.hidden = !explained.hidden;
            event.currentTarget.setAttribute('aria-expanded', String(!explained.hidden));
          },
        }, '?')))),
      h('tbody', {}, explained, fresh.sort((a, b) => b.carriers.size - a.carriers.size).flatMap((allele) => {
        const detail = h('tr', { class: 'detail-row', hidden: true }, h('td', { colspan: columns }));
        const opener = h('button', {
          type: 'button', class: 'opener', 'aria-expanded': 'false', title: 'Show where it differs from the database',
          onclick: () => {
            detail.hidden = !detail.hidden;
            opener.setAttribute('aria-expanded', String(!detail.hidden));
            // Worked out when asked for.
            if (!detail.hidden && !detail.firstChild.hasChildNodes()) fill(detail.firstChild, differencesOf(allele, database));
          },
        }, h('i', { class: 'chevron', 'aria-hidden': 'true' }), h('span', { class: 'tag-new' }, h('i', { 'aria-hidden': 'true' })), allele.name);
        return [h('tr', {},
          h('td', {}, opener),
          h('td', {}, allele.nearest ?? ''),
          h('td', { class: 'n' }, allele.distance ?? ''),
          h('td', { class: 'n' }, allele.carriers.size),
          h('td', { class: 'n' }, readsOf(allele)),
          h('td', { class: 'spread-cell' }, spread(allele.reads, { unit: 'reads', highest: mostReads, series: 'new' })),
          h('td', {}, relationsOf(allele))), detail];
      })))));

  return h('div', { class: 'summary' },
    h('dl', { class: 'figures large' },
      figure('Donors with alleles', withThousands(donors)),
      figure('Genes', withThousands(new Set(list.map((a) => a.gene)).size)),
      figure('Known alleles found', withThousands(list.length - fresh.length)),
      withNew ? figure('New sequences', withThousands(fresh.length), fresh.length > 0 ? `in ${new Set(fresh.flatMap((a) => [...a.carriers])).size} donors` : null) : null),
    newTable,
    everyAllele);
}

/** What each value of `relation` says, in the words of the guide. */
const RELATIONS = {
  'top of gene': 'No other sequence of the gene has more reads in the donor. It cannot be an error copied from a stronger sequence. An allele usually stands here in donors that carry it on both chromosomes, or as the stronger of two.',
  '1 difference': 'A sequence of the same gene with more reads in the donor is one difference away. An error made while copying or reading that sequence looks like this; so does a second allele beside a stronger one.',
  '2 differences': 'A sequence of the same gene with more reads in the donor is two differences away. Errors this far from their source are rarer than single ones; a second allele beside a stronger one looks the same.',
  '3 differences': 'A sequence of the same gene with more reads in the donor is three differences away. Errors this far from their source are rare; a second allele beside a stronger one looks the same.',
  '4+ differences': 'The nearest sequence of the gene with more reads in the donor is four or more differences away: too far to be a simple error of it.',
  chimera: 'Starts like one sequence of the gene with more reads in the donor and ends like another. Such joins arise when the fragments are amplified.',
};

/** The explanation behind the question mark of the relation column. */
function relationExplained() {
  return h('div', { class: 'explain' },
    h('p', {}, 'The relation is worked out in every donor on its own: how the sequence stands beside the other sequences of the same gene there. It says which kind of error the sequence could be, not that it is one. How unlikely an error is, given the reads, is the column ', h('code', {}, 'evidence'), ' of the result table (under Tables); ', h('a', { href: 'https://mashu.github.io/immunediscover/evidence/', target: '_blank', rel: 'noopener' }, 'the guide explains how it is worked out'), '.'),
    h('dl', {}, Object.entries(RELATIONS).map(([name, meaning]) => h('div', {}, h('dt', {}, name), h('dd', {}, meaning)))),
    h('p', {}, 'The number after a relation is the number of donors in which the sequence stands that way.'));
}

/** The relations of a sequence over its donors, the most frequent first. */
function relationsOf(allele) {
  const sorted = [...allele.relations].sort((a, b) => b[1] - a[1]);
  if (sorted.length === 0) return '';
  return h('span', { class: 'relations' }, sorted.map(([name, donors]) =>
    tip.on(h('span', { class: 'relation', tabindex: 0 }, name, h('small', {}, String(donors))), () => [
      h('strong', {}, `${name}, in ${donors} donor${donors === 1 ? '' : 's'}`),
      h('span', {}, RELATIONS[name] ?? ''),
    ])));
}

const LINE = 60;

/** Two aligned sequences in lines of sixty, the differences marked. */
function alignmentOf(name, other, alignment) {
  const label = Math.min(26, Math.max(name.length, other.length));
  const cut = (text) => (text.length > label ? `${text.slice(0, label - 1)}…` : text.padEnd(label));
  const blocks = [];
  let position = 0;
  for (let start = 0; start < alignment.reference.length; start += LINE) {
    const top = alignment.reference.slice(start, start + LINE);
    const bottom = alignment.other.slice(start, start + LINE);
    // The ruler counts the bases of the database allele.
    let ruler = '';
    let count = position;
    for (let column = 0; column < top.length; column++) {
      if (top[column] !== '-') count += 1;
      if (column % 10 === 0 && top[column] !== '-') {
        ruler = ruler.padEnd(column) + String(count);
      }
    }
    const marked = (text, against, sameAs) => [...text].map((base, column) =>
      (base === against[column] ? (sameAs ?? base) : h('mark', {}, base)));
    blocks.push(h('div', { class: 'alignment-block' },
      h('div', { class: 'ruler' }, ' '.repeat(label + 2), ruler),
      h('div', {}, cut(name), '  ', marked(top, bottom)),
      h('div', {}, cut(other), '  ', marked(bottom, top, '.'))));
    position = count;
  }
  return h('pre', { class: 'alignment', tabindex: 0, 'aria-label': `Alignment of ${other} with ${name}` }, blocks);
}

/** Where a new sequence differs from the database: from its nearest allele, and from the allele that one was found beside. */
function differencesOf(allele, database) {
  if (!allele.sequence) return h('p', { class: 'help' }, 'The table holds no sequence for this row (its flanks could not be cut off).');
  if (!database) return h('p', { class: 'help' }, 'To see where the sequence differs, the page needs the known alleles this step was run with: add that FASTA file and choose it as "Known alleles" in the form above.');
  const against = [allele.nearest, withoutFoundSuffix(allele.nearest ?? '')]
    .filter((name, i, all) => name && all.indexOf(name) === i && database.has(name));
  if (against.length === 0) return h('p', { class: 'help' }, `The allele ${allele.nearest} is not in the FASTA file chosen as "Known alleles" in the form above.`);
  return h('div', { class: 'differences' }, against.map((name) => {
    const alignment = align(database.get(name), allele.sequence);
    const n = alignment.differences.length;
    return h('section', {},
      h('h4', {}, n === 0 ? `The same as ${name}` : `${n} difference${n === 1 ? '' : 's'} from ${name}`),
      n === 0 ? null : h('ul', {}, alignment.differences.map((difference) => h('li', {}, described(difference)))),
      alignmentOf(name, allele.name, alignment),
      h('p', { class: 'help' }, `Positions count the bases of ${name} from its first base. A dot is a base that is the same.`));
  }));
}

/** Summary of the genotypes: per gene, how many donors carry one allele or two. */
function genotypeSummary(table) {
  const rows = records(table, ['case', 'gene', 'genotype']);
  if (rows.length === 0) return h('p', { class: 'empty' }, 'The table has no rows.');
  const genes = new Map();
  const kinds = new Map();
  for (const row of rows) {
    if (!genes.has(row.gene)) genes.set(row.gene, new Map());
    const counts = genes.get(row.gene);
    counts.set(row.genotype, (counts.get(row.genotype) ?? 0) + 1);
    kinds.set(row.genotype, (kinds.get(row.genotype) ?? 0) + 1);
  }
  const series = { homozygous: 'known', heterozygous: 'third' };
  const order = ['homozygous', 'heterozygous', ...[...kinds.keys()].filter((kind) => !(kind in series))];
  const donors = new Set(rows.map((row) => row.case)).size;
  return h('div', { class: 'summary' },
    h('dl', { class: 'figures large' },
      figure('Donors', withThousands(donors)),
      figure('Genes', withThousands(genes.size)),
      figure('Heterozygous', `${Math.round((100 * (kinds.get('heterozygous') ?? 0)) / rows.length)}%`, 'of all donor and gene pairs')),
    h('figure', { class: 'chart-block' },
      h('figcaption', {}, h('div', {}, h('h3', {}, 'Genotypes per gene'), legend(order.filter((kind) => kinds.has(kind)).map((kind) => ({ series: series[kind] ?? 'other', label: kind.charAt(0).toUpperCase() + kind.slice(1) }))))),
      h('div', { class: 'tall-scroll' }, bars([...genes].sort(([a], [b]) => a.localeCompare(b, 'en', { numeric: true })).map(([gene, counts]) => ({
        label: gene,
        segments: order.filter((kind) => counts.has(kind)).map((kind) => ({ series: series[kind] ?? 'other', value: counts.get(kind), label: kind })),
      })), { unit: 'donors', highest: donors }))));
}

/** The summary of a step, from the tables it wrote. `tables` reads a table by path. */
export async function summaryOf(stepId, { model, resultPath, table, database }) {
  const path = resultPath(stepId);
  if (stepId === 'demultiplex') return readsSummary(model);
  if (!path) return null;
  if (stepId === 'exact') return allelesSummary(await table(path), { withNew: false });
  if (stepId === 'alleles') return allelesSummary(await table(path), { withNew: true, database: await database() });
  if (stepId === 'genotype') return genotypeSummary(await table(path));
  return null;
}

const PREVIEW_ROWS = 300;
const LONG = 28;

/** The first rows of a table, or the first lines of another text file. */
export async function preview(path, blob) {
  const name = path.toLowerCase().replace(/\.gz$/, '');
  if (!/\.(tsv|txt|log|csv)$/.test(name)) {
    const head = (await textOf(blob.slice(0, 256 * 1024)).catch(() => '')).split('\n').slice(0, 60).join('\n');
    return h('pre', { class: 'text-preview' }, head || 'This file cannot be shown as text here; it can be downloaded.');
  }
  const table = await readTable(blob, { limit: PREVIEW_ROWS });
  if (table.columns.length < 2) {
    return h('pre', { class: 'text-preview' }, [table.columns.join('\t'), ...table.rows.map((row) => row.join('\t'))].join('\n'));
  }
  const numeric = table.columns.map((_, i) => table.rows.length > 0 && table.rows.every((row) => row[i] === '' || row[i] === undefined || numberOf(row[i]) !== null));
  const body = h('tbody', {});
  const draw = (rows) => fill(body, rows.map((row) => h('tr', {}, row.map((cell, i) => {
    const long = cell.length > LONG && !numeric[i];
    // Long fractions are shortened for reading; the file keeps every digit.
    const fraction = numeric[i] && /\.\d{5,}/.test(cell);
    return h('td', { class: numeric[i] ? 'n' : long ? 'long' : null, title: long || fraction ? cell : null },
      long ? `${cell.slice(0, LONG)}…` : fraction ? Number(cell).toFixed(4) : cell);
  }))));
  let sorted = { column: -1, down: false };
  const head = h('tr', {}, table.columns.map((column, i) => h('th', { class: numeric[i] ? 'n' : null },
    h('button', {
      type: 'button',
      onclick: (event) => {
        sorted = { column: i, down: sorted.column === i ? !sorted.down : numeric[i] };
        const rows = [...table.rows].sort((a, b) => {
          const order = numeric[i] ? (numberOf(a[i]) ?? -Infinity) - (numberOf(b[i]) ?? -Infinity) : (a[i] ?? '').localeCompare(b[i] ?? '', 'en', { numeric: true });
          return sorted.down ? -order : order;
        });
        for (const th of head.children) th.removeAttribute('aria-sort');
        event.currentTarget.parentElement.setAttribute('aria-sort', sorted.down ? 'descending' : 'ascending');
        draw(rows);
      },
    }, column))));
  draw(table.rows);
  return h('div', {},
    h('p', { class: 'help' }, table.complete
      ? `${withThousands(table.rows.length)} rows, ${table.columns.length} columns. Select a column name to sort.`
      : `The first ${PREVIEW_ROWS} rows of a longer table, ${table.columns.length} columns. Download the file for all of it.`),
    h('div', { class: 'table-scroll' }, h('table', { class: 'data' }, h('thead', {}, head), body)));
}

/** The messages of the program, as a terminal would show them. */
export function messages(screen) {
  return h('pre', { class: 'messages', tabindex: 0, 'aria-label': 'Messages of the program' },
    screen.all().map((line) => h('span', { class: 'line' }, line.map((piece) => (piece.style ? h('span', { class: piece.style.split(' ').map((s) => `t-${s}`).join(' ') }, piece.text) : piece.text)), '\n')));
}
