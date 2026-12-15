// Where a new sequence differs from an allele of the database, drawn:
// the allele as a bar with its regions and a pin at every difference, the
// differences in a table with what they do to the protein, a close-up of
// the bases around each, and the whole alignment for who wants it.

import { alignedTo, namedAfter } from './align.js';
import { h, tip } from './dom.js';
import { explained, th } from './explain.js';
import { UNKNOWN, proteinCells } from './protein.js';
import { chainKnown, codonAt, regionAt, regionsFor } from './regions.js';

const CELL = 13;
const PER_LINE = 60;
const AROUND = 18;

/** What stands in every column of an alignment. */
function columnsOf(alignment, regions) {
  const columns = [];
  let position = 0;
  let region = null;
  for (let column = 0; column < alignment.reference.length; column++) {
    const top = alignment.reference[column];
    const bottom = alignment.other[column];
    if (top !== '-') position += 1;
    // Bases the allele does not have (an insertion) belong to the region around them.
    region = (top !== '-' ? regionAt(regions, position) : null) ?? region;
    columns.push({ top, bottom, position: top === '-' ? null : position, region, differs: top !== bottom });
  }
  return columns;
}

/** The allele as a bar: regions, a scale, and a pin at every difference. */
function overview(length, regions, differences) {
  const width = 1000;
  const pad = 10;
  const x = (position) => pad + ((width - 2 * pad) * (position - 0.5)) / length;
  const edge = (position) => pad + ((width - 2 * pad) * position) / length;
  const top = 30;
  const tall = 22;
  const parts = regions ?? [];
  const step = length > 600 ? 100 : 50;
  const scale = [1];
  for (let at = step; at <= length; at += step) scale.push(at);
  let lastLabel = -Infinity;
  return h('svg', { class: 'chart allele-bar', viewBox: `0 0 ${width} 84`, role: 'img', 'aria-label': `The allele, ${length} bases, with ${differences.length} difference${differences.length === 1 ? '' : 's'}` },
    h('rect', { class: 'bar-ground', x: pad, y: top, width: width - 2 * pad, height: tall, rx: 5 }),
    parts.map((part) => {
      const from = edge(part.from - 1);
      const to = edge(part.to);
      return h('g', {},
        h('rect', { class: part.cdr ? 'region cdr' : 'region fr', x: from + 1, y: top, width: Math.max(1, to - from - 2), height: tall, rx: 3 }),
        to - from > 40 ? h('text', { class: part.cdr ? 'region-name on-cdr' : 'region-name', x: (from + to) / 2, y: top + tall / 2 + 4, 'text-anchor': 'middle' }, part.name) : null);
    }),
    scale.map((at) => h('g', {},
      h('line', { class: 'axis', x1: x(at), x2: x(at), y1: top + tall + 3, y2: top + tall + 8 }),
      h('text', { class: 'tick', x: x(at), y: top + tall + 21, 'text-anchor': 'middle' }, String(at)))),
    differences.map((difference) => {
      const at = x(Math.max(1, difference.position));
      const labelled = at - lastLabel > 34;
      if (labelled) lastLabel = at;
      const pin = h('g', { class: 'mark pin', tabindex: 0 },
        h('rect', { class: 'hit', x: at - 9, y: 0, width: 18, height: top + tall }),
        h('line', { class: 'pin-line', x1: at, x2: at, y1: 16, y2: top + tall }),
        h('circle', { class: 'dot series-new', cx: at, cy: 14, r: 5 }),
        labelled ? h('text', { class: 'pin-label', x: at, y: 7, 'text-anchor': 'middle' }, String(difference.position)) : null);
      tip.on(pin, () => [h('strong', {}, placeOf(difference)), h('span', {}, changeOf(difference))]);
      return pin;
    }));
}

const placeOf = (difference) => {
  if (difference.kind === 'insertion') return `after position ${difference.position}`;
  if (difference.kind === 'deletion' && difference.from.length > 1) return `positions ${difference.position} to ${difference.position + difference.from.length - 1}`;
  return `position ${difference.position}`;
};

const changeOf = (difference) => {
  if (difference.kind === 'substitution') return `${difference.from} changed to ${difference.to}`;
  const bases = difference.kind === 'deletion' ? difference.from : difference.to;
  return `${bases} ${difference.kind === 'deletion' ? 'missing' : 'added'}${bases.length > 1 ? ` (${bases.length} bases)` : ''}`;
};

/**
 * The differences as a table: where, in which region, what, and what it
 * does to the protein. The last is told where the reading frame is known
 * (`regions`), and of the differences together: those that change one
 * stretch of the protein share one cell.
 */
function differenceTable(alignment, regions) {
  const cells = regions ? proteinCells(alignment) : null;
  const protein = (cell) => h('td', { class: 'protein', rowspan: cell.rows > 1 ? String(cell.rows) : null },
    cell.text, cell.codons ? [' ', h('span', { class: 'codons' }, cell.codons)] : null);
  return h('table', { class: 'difference-table' },
    h('thead', {}, h('tr', {},
      th('Where', 'The place of the difference, counted in bases of the known allele from its first base.'),
      regions ? th('Region', 'The framework region (FR) or complementarity-determining region (CDR) the place lies in, and its codon counted from the first base. The CDRs are the loops that touch the antigen; the frameworks hold them. The regions are found from the two conserved cysteines and the tryptophan of the allele.') : null,
      th('Change', 'The base of the known allele and the base of the new sequence, or the bases that are missing or added.'),
      regions ? th('Protein', `What the differences do to the protein. The new sequence, with all its differences, is read in codons from its first base, as the known allele is, and the amino acids of the two are compared. Differences in one codon are one change and share a cell, with the codon before and after. "Stays" means another codon for the same amino acid. Bases that are added or missing, in a number that is no multiple of three, shift the reading frame: every codon behind them is read differently, until other such bases restore the frame or the sequence ends, and all differences in that stretch share a cell. A stop is named where the new sequence has one. ${UNKNOWN} stands for a codon with a letter that is no single base.`) : null)),
    h('tbody', {}, alignment.differences.map((difference, index) => {
      const at = Math.max(1, difference.position);
      const region = regionAt(regions, at);
      return h('tr', {},
        h('td', {}, placeOf(difference)),
        regions ? h('td', {}, region ? explained(h('span', { class: `region-tag plain${region.cdr ? ' cdr' : ''}` }, region.name), `${region.name} of this allele: bases ${region.from} to ${region.to}, codons ${codonAt(region.from)} to ${codonAt(region.to)}.`) : '', h('span', { class: 'codon' }, `codon ${codonAt(at)}`)) : null,
        h('td', {}, difference.kind === 'substitution'
          ? h('span', { class: 'change' }, h('b', {}, difference.from), h('i', { 'aria-label': 'changed to' }), h('b', { class: 'new' }, difference.to))
          : changeOf(difference)),
        cells?.[index] ? protein(cells[index]) : null);
    })));
}

/** A stretch of the alignment as lines of cells: a scale, the regions, and the two sequences. */
function lines(columns, from, to, names) {
  const blocks = [];
  for (let start = from; start < to; start += PER_LINE) {
    const part = columns.slice(start, Math.min(to, start + PER_LINE));
    // The regions of this line, as stretches of its columns.
    const bands = [];
    for (const column of part) {
      const last = bands[bands.length - 1];
      if (last && last.region === column.region) last.count += 1;
      else bands.push({ region: column.region, count: 1 });
    }
    const anyRegion = bands.some((band) => band.region);
    blocks.push(h('div', { class: 'aln-line' },
      h('div', { class: 'aln-names' },
        h('span', { class: 'aln-pad' }),
        anyRegion ? h('span', { class: 'aln-pad band' }) : null,
        names.map((name) => h('span', { title: name }, name))),
      h('div', { class: 'aln-cells' },
        h('div', { class: 'aln-ruler' }, part.map((column) => h('span', {}, column.position && column.position % 10 === 0 ? h('i', {}, String(column.position)) : null))),
        anyRegion ? h('div', { class: 'aln-band' }, bands.map((band) =>
          h('span', { class: band.region ? (band.region.cdr ? 'cdr' : 'fr') : 'none', style: `width:${band.count * CELL}px` }, band.region && band.count >= 4 ? band.region.name : ''))) : null,
        h('div', { class: 'aln-seq' }, part.map((column) => h('span', { class: cell(column, column.top) }, column.top === '-' ? '–' : column.top))),
        h('div', { class: 'aln-seq other' }, part.map((column) => h('span', { class: cell(column, column.bottom) }, column.bottom === '-' ? '–' : column.bottom))))));
  }
  return blocks;
}

const cell = (column, base) => [column.region?.cdr ? 'in-cdr' : '', column.differs ? 'differs' : '', base === '-' ? 'gap' : ''].filter(Boolean).join(' ') || null;

/** The stretches of columns to show close up: around every difference, joined where they meet. */
function closeUps(columns) {
  const spans = [];
  columns.forEach((column, index) => {
    if (!column.differs) return;
    const from = Math.max(0, index - AROUND);
    const to = Math.min(columns.length, index + AROUND + 1);
    const last = spans[spans.length - 1];
    if (last && from <= last.to) last.to = to;
    else spans.push({ from, to });
  });
  return spans;
}

/** How the regions of an allele were found, or why none are marked. */
function regionsNote(name, placed, regionsOfAlleles) {
  if (placed) {
    return `Regions are those of North and colleagues (2011), counted from the two conserved cysteines and the tryptophan of ${placed.by}${placed.by === name ? '' : `, an allele of the same gene with as many bases: ${name} lacks one of the three, or has a stop between them`}. Codons count from the first base.`;
  }
  return chainKnown(name, regionsOfAlleles)
    ? `No regions are marked: the two conserved cysteines and the tryptophan were not found in ${name} where a V allele has them.`
    : null;
}

/** A new sequence against one allele of the database; `differences` is the cell of the table that says where they differ. */
function comparison(name, reference, differences, allele, regionsOfAlleles) {
  const alignment = alignedTo(reference, differences, allele.sequence);
  if (!alignment) {
    return h('p', { class: 'help' }, `The differences in the table do not lead from ${name}, as it stands in the FASTA file chosen as "Known alleles", to the sequence of this row: the step was run with another file.`);
  }
  const placed = regionsFor(name, regionsOfAlleles);
  const regions = placed?.regions ?? null;
  const columns = columnsOf(alignment, regions);
  const count = alignment.differences.length;
  const names = [name, allele.name];
  return h('section', { class: 'comparison' },
    h('h4', {}, count === 0 ? `The same as ${name}` : `${count} difference${count === 1 ? '' : 's'} from ${name}`),
    overview(reference.length, regions, alignment.differences),
    count > 0 ? differenceTable(alignment, regions) : null,
    closeUps(columns).map((span) => h('div', { class: 'alignment close-up' }, lines(columns, span.from, span.to, names))),
    h('details', { class: 'whole' },
      h('summary', {}, 'The whole alignment'),
      h('div', { class: 'alignment' }, lines(columns, 0, columns.length, names))),
    h('p', { class: 'help' }, `Positions count the bases of ${name} from its first base. `, regionsNote(name, placed, regionsOfAlleles)));
}

/**
 * Where a new sequence differs from its nearest allele of the database
 * (`allele.differences`, the column `db_differences`) and, when that
 * allele is itself a found one, from the allele it is named after
 * (`allele.namedAfterDifferences`, the column `named_after_differences`).
 *
 * `known` are the alleles of the FASTA file the step was run with
 * (`knownAlleles` of fasta.js: their sequences by name, or why there are
 * none): the bases that do not differ are shown from it. `regions` are
 * the framework and complementarity-determining regions of those alleles
 * (what `regionsRead` of regions.js gives), marked where the table has
 * them; without it none are marked.
 */
export function differencesOf(allele, { known, regions = null }) {
  const database = known.alleles;
  if (!allele.sequence) return h('p', { class: 'help' }, 'The table holds no sequence for this row (its flanks could not be cut off).');
  if (allele.differences === undefined) return h('p', { class: 'help' }, 'The table has no column db_differences. Run the step again: the program writes into that column where a sequence differs from its nearest allele.');
  if (!database) return h('p', { class: 'help' }, known.why ?? 'To see where the sequence differs, the page needs the known alleles this step was run with: add that FASTA file and choose it as "Known alleles" in the form above.');
  if (!database.has(allele.nearest)) return h('p', { class: 'help' }, `The allele ${allele.nearest} is not in the FASTA file chosen as "Known alleles" in the form above.`);
  const named = namedAfter(allele.nearest);
  return h('div', { class: 'differences' },
    comparison(allele.nearest, database.get(allele.nearest), allele.differences, allele, regions),
    allele.namedAfterDifferences && database.has(named)
      ? comparison(named, database.get(named), allele.namedAfterDifferences, allele, regions)
      : null);
}
