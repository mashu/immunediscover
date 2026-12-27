// Reads that were counted with a sequence although they differ from it at
// one place (`discover alleles --absorb-errors`): where along the
// sequence those places lie.
//
// Sequencing errors fall anywhere, so their places are scattered and each
// holds a read or two. Many reads at one and the same place are something
// else: an allele of its own, or an error that is made again and again.

import { h, tip } from './dom.js';
import { numberOf, records, withThousands } from './tables.js';

/**
 * What was taken in, by the sequence it went to:
 * `Map(sequence -> [{ donor, position, change, reads }])`. `position` is
 * the place in the sequence, or `null` for a place in the flanks.
 */
export function absorbedOf(table) {
  const bySequence = new Map();
  for (const row of records(table, ['donor', 'sequence', 'reads', 'change', 'position'])) {
    if (!row.sequence) continue;
    if (!bySequence.has(row.sequence)) bySequence.set(row.sequence, []);
    bySequence.get(row.sequence).push({ donor: row.donor, position: numberOf(row.position), change: row.change, reads: numberOf(row.reads) ?? 0 });
  }
  return bySequence;
}

/** The places of one sequence: `[{ position, reads, donors, changes }]`, in order. */
export function placesOf(entries) {
  const places = new Map();
  for (const entry of entries) {
    if (entry.position === null) continue;
    if (!places.has(entry.position)) places.set(entry.position, { position: entry.position, reads: 0, donors: new Set(), changes: new Map() });
    const place = places.get(entry.position);
    place.reads += entry.reads;
    place.donors.add(entry.donor);
    place.changes.set(entry.change, (place.changes.get(entry.change) ?? 0) + entry.reads);
  }
  return [...places.values()].sort((a, b) => a.position - b.position);
}

/** The drawing and its sentence for one sequence; `exact` is the number of reads that show it as it is. */
export function absorbedView(allele, entries, exact) {
  if (!entries || entries.length === 0) return null;
  const places = placesOf(entries);
  const inFlanks = entries.filter((entry) => entry.position === null).reduce((sum, entry) => sum + entry.reads, 0);
  const taken = entries.reduce((sum, entry) => sum + entry.reads, 0);
  const length = allele.sequence.length;
  const most = Math.max(1, ...places.map((place) => place.reads));
  const [width, height, left, top] = [760, 74, 8, 8];
  const x = (position) => left + ((position - 0.5) / length) * (width - 2 * left);
  const base = top + height - 22;
  const marks = places.map((place) => {
    const tall = Math.max(5, (place.reads / most) * (base - top));
    const mark = h('g', { class: 'mark', tabindex: 0 },
      h('rect', { class: 'hit', x: x(place.position) - 4, y: top, width: 8, height: base - top + 6 }),
      h('line', { class: 'stem', x1: x(place.position), x2: x(place.position), y1: base, y2: base - tall }));
    return tip.on(mark, () => [
      h('strong', {}, `Position ${place.position}`),
      h('span', {}, `${withThousands(place.reads)} read${place.reads === 1 ? '' : 's'} in ${place.donors.size} donor${place.donors.size === 1 ? '' : 's'}`),
      h('span', {}, [...place.changes].sort((a, b) => b[1] - a[1]).map(([change, reads]) => `${change} (${reads})`).join(', ')),
    ]);
  });
  // A place with far more reads than the others is worth a second look.
  const usual = places.map((place) => place.reads).sort((a, b) => a - b)[Math.floor(places.length / 2)] ?? 0;
  const piled = places.filter((place) => place.reads >= Math.max(4, 4 * usual));
  return h('div', { class: 'absorbed' },
    h('h4', {}, 'Reads with one more difference, counted with it'),
    h('p', {}, `${withThousands(exact)} reads show the sequence as it is; ${withThousands(taken)} more show it with one further difference, at ${places.length} place${places.length === 1 ? '' : 's'} along the sequence${inFlanks > 0 ? ` and ${withThousands(inFlanks)} in the flanks` : ''}. Every line is a place; its height, the reads that differ there.`),
    h('svg', { class: 'chart absorbed-places', viewBox: `0 0 ${width} ${height}`, role: 'img', 'aria-label': `Places of the further differences along the ${length} bases of the sequence` },
      h('rect', { class: 'bar-ground', x: left, y: base, width: width - 2 * left, height: 6, rx: 3 }),
      marks,
      h('text', { class: 'tick', x: left, y: height - 2 }, '1'),
      h('text', { class: 'tick', x: width - left, y: height - 2, 'text-anchor': 'end' }, String(length))),
    h('p', { class: 'help' }, piled.length > 0
      ? `Position${piled.length === 1 ? '' : 's'} ${piled.map((place) => place.position).join(', ')} hold${piled.length === 1 ? 's' : ''} far more reads than the others. Errors of reading are scattered; reads piled at one place may be another sequence, or an error made over and over.`
      : 'The places are scattered and none holds many reads: what errors of reading look like.'));
}
