// Pairs of the run, read by read: the pairs by the number of bases on
// which their two reads differ, and for the number that is picked a few
// pairs as the program laid them on each other and merged them. The
// pairs, their layout and the merged reads come from the tables that
// `preprocess merge-pairs` writes; nothing is merged here.

import { h, tip } from './dom.js';
import { agreementOf, columnsOf } from './merge.js';
import { withThousands } from './tables.js';

const percent = (part, whole) => {
  if (!(whole > 0)) return '';
  const value = (100 * part) / whole;
  return `${value.toFixed(value >= 9.95 || value === 0 ? 0 : value >= 0.095 ? 1 : 2)} %`;
};

/** A quality as a chance: wrong 1 time in so many. */
const oneIn = (quality) => {
  const times = 10 ** (quality / 10);
  return `1 time in ${times < 10 ? times.toFixed(1) : withThousands(Math.round(times))}`;
};

/** The chance that a base of a quality is wrong, as a number: 0.0025 for quality 26. */
const chance = (quality) => {
  const p = 10 ** (-quality / 10);
  return p >= 0.995 ? '1' : p.toPrecision(2).replace(/e-(\d+)$/, ' × 10^−$1');
};

/** The program keeps this many pairs for a number of differing bases, and takes the pairs with this many or more together. */
const KEPT = 10;
const TOGETHER_FROM = 50;
/** A base of the merged read under this quality is unsure: wrong in more than 1 case in 100. */
const SURE = 20;
const TOP_QUALITY = 42;

/**
 * The numbers of differing bases to choose from: one for every number
 * up to where nearly all pairs lie, and one for all above it.
 * `[{ name, said, merged, leftOut, holds }]`: `name` stands under the
 * bar, `said` names the group in a sentence, `holds(pair)` says whether
 * a sampled pair belongs to it.
 */
function groupsByDifferences(byDifferences) {
  let seen = 0;
  const nearlyAll = byDifferences.rows.find((row) => (seen += row.merged + row.leftOut) >= 0.995 * byDifferences.pairs)?.differences ?? 0;
  const last = Math.min(TOGETHER_FROM - 1, Math.max(10, nearlyAll));
  const groups = Array.from({ length: last + 1 }, (_, differences) => ({
    name: String(differences), merged: 0, leftOut: 0,
    said: differences === 0 ? 'No differing base' : differences === 1 ? '1 differing base' : `${differences} differing bases`,
    holds: (pair) => pair.differences === differences,
  }));
  const more = { name: `${last + 1}+`, said: `${last + 1} or more differing bases`, merged: 0, leftOut: 0, holds: (pair) => pair.differences > last };
  for (const row of byDifferences.rows) {
    const group = row.differences <= last ? groups[row.differences] : more;
    group.merged += row.merged;
    group.leftOut += row.leftOut;
  }
  return more.merged + more.leftOut > 0 ? [...groups, more] : groups;
}

/**
 * The shares of the overlap that agree, to choose from: one for every
 * whole per cent from 100 down to where nearly all pairs lie, and one
 * for all below. As `groupsByDifferences` gives them. `identities` are
 * as `identitiesOf` reads them, `byDifferences` gives all pairs that
 * overlap and those of them that were merged, and the groups reach
 * down to `least` per cent at the least.
 */
function groupsByIdentity(identities, byDifferences, least) {
  const rows = [...identities].sort((a, b) => b.identity - a.identity);
  const mergedPairs = byDifferences.rows.reduce((sum, row) => sum + row.merged, 0);
  const nearlyAll = rows.find((row) => row.pairs >= 0.995 * byDifferences.pairs) ?? rows[rows.length - 1];
  const lowest = Math.round(100 * rows[rows.length - 1].identity);
  const last = Math.max(lowest, Math.min(Math.round(100 * nearlyAll.identity), least));
  const groups = rows.filter((row) => Math.round(100 * row.identity) >= last).map((row, at) => {
    const share = Math.round(100 * row.identity);
    // The pairs that agree on exactly this many per cent: those with it or more, less those with more.
    const [both, merged] = [row.pairs - (rows[at - 1]?.pairs ?? 0), row.merged - (rows[at - 1]?.merged ?? 0)];
    return { name: String(share), said: share === 100 ? 'The reads agree on all of the overlap' : `The reads agree on ${share} % of the overlap`, merged, leftOut: both - merged, holds: (pair) => agreementOf(pair) === share };
  });
  const reached = rows.find((row) => Math.round(100 * row.identity) === last);
  const under = { name: `<${last}`, said: `The reads agree on less than ${last} % of the overlap`, merged: mergedPairs - reached.merged, leftOut: byDifferences.pairs - reached.pairs - (mergedPairs - reached.merged), holds: (pair) => agreementOf(pair) < last };
  return under.merged + under.leftOut > 0 ? [...groups, under] : groups;
}

/** Up to ten of the sampled pairs of a group, spread over the group. */
function pairsOf(group, sampled) {
  const all = sampled.filter(group.holds);
  if (all.length <= KEPT) return all;
  return Array.from({ length: KEPT }, (_, at) => all[Math.floor((at * all.length) / KEPT)]);
}

// ------------------------------------------------- pairs by differences

/**
 * The chart to choose a group of pairs on. `mark` is the limit of the
 * run, when it had one: `{ after, label }`, the place of the last
 * group within it and what to write beside the line. `title` stands
 * under the axis; `choose(at)` is called with the place of a group.
 */
function chooser(groups, pairs, mark, title, choose) {
  const [width, height, left, right, top, base] = [1000, 170, 46, 104, 14, 128];
  const step = (width - left - right) / groups.length;
  const most = Math.max(...groups.map((group) => group.merged + group.leftOut));
  const tall = (count) => (count > 0 ? Math.max(1.5, ((base - top) * count) / most) : 0);
  const middle = (at) => left + step * (at + 0.5);
  const thick = Math.max(3, Math.min(34, step - 4));
  const handle = h('g', { class: 'handle' }, h('line', { y1: top - 8, y2: base + 4 }), h('path', { d: `M-6 ${top - 12}h12l-6 7z` }));
  const bars = groups.map((group, at) => {
    const [merged, leftOut] = [tall(group.merged), tall(group.leftOut)];
    return h('g', { class: 'by-differences' },
      h('rect', { class: 'hit', x: left + step * at, y: 0, width: step, height: base + 22 }),
      merged > 0 ? h('rect', { class: 'merged', x: middle(at) - thick / 2, y: base - merged, width: thick, height: merged, rx: 2 }) : null,
      // The pairs left out stand on top of the merged ones, a gap between.
      leftOut > 0 ? h('rect', { class: 'left-out', x: middle(at) - thick / 2, y: base - merged - leftOut - (merged > 0 ? 2 : 0), width: thick, height: leftOut, rx: 2 }) : null);
  });
  const every = groups.length > 26 ? 5 : groups.length > 14 ? 2 : 1;
  // Lines at round shares of the pairs, three at most.
  const round = [0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.25, 0.5].find((share) => most / pairs / share <= 3) ?? 0.5;
  const shareTicks = [1, 2, 3].map((times) => times * round * pairs).filter((count) => count <= most * 1.001);
  const svg = h('svg', { class: 'limit-svg examples-svg', viewBox: `0 0 ${width} ${height}`, role: 'img', 'aria-label': `${title}: the pairs from ${groups[0].name} to ${groups[groups.length - 1].name}` },
    shareTicks.map((count) => h('g', {},
      h('line', { class: 'grid', x1: left, x2: width - right, y1: base - tall(count), y2: base - tall(count) }),
      h('text', { class: 'tick', x: left - 8, y: base - tall(count) + 4, 'text-anchor': 'end' }, percent(count, pairs).replace('.0 %', ' %')))),
    bars,
    h('line', { class: 'axis', x1: left, x2: width - right, y1: base, y2: base }),
    groups.map((group, at) => (at % every === 0 || at === groups.length - 1 ? h('text', { class: 'tick', x: middle(at), y: base + 17, 'text-anchor': 'middle' }, group.name) : null)),
    // The limit of the run, between the last group within it and the first beyond.
    mark && mark.after < groups.length - 1 ? h('g', {},
      h('line', { class: 'now', x1: left + step * (mark.after + 1), x2: left + step * (mark.after + 1), y1: top - 4, y2: base }),
      h('text', { class: 'tick meaning', x: left + step * (mark.after + 1) + 6, y: top + 4 }, mark.label)) : null,
    h('text', { class: 'axis-title', x: (left + width - right) / 2, y: height - 6, 'text-anchor': 'middle' }, title),
    h('text', { class: 'tick meaning', x: width - right + 8, y: base - 18 }, 'share of the pairs'),
    h('text', { class: 'tick meaning', x: width - right + 8, y: base - 5 }, 'that overlap'),
    handle);
  const pick = (event) => {
    if (event.type === 'pointermove' && event.buttons === 0) return;
    const box = svg.getBoundingClientRect();
    const across = ((event.clientX - box.left) / box.width) * width;
    choose(Math.min(groups.length - 1, Math.max(0, Math.floor((across - left) / step))));
  };
  svg.addEventListener('pointerdown', pick);
  svg.addEventListener('pointermove', pick);
  const show = (at) => {
    handle.setAttribute('transform', `translate(${middle(at).toFixed(1)} 0)`);
    bars.forEach((bar, other) => bar.classList.toggle('chosen', other === at));
  };
  return { svg, show, inset: [(100 * left) / width, (100 * right) / width] };
}

// ------------------------------------------------------ one pair, laid out

const LABELS = 64;
const ROWS = { ruler: 11, forwardBars: [16, 32], forward: 45, reverse: 61, reverseBars: [66, 82], merged: 103, mergedBars: [108, 124] };
const TALL = 130;

/** The outcome of a pair as a mark and a word. */
const outcomeTag = (pair) => (pair.outcome === 'merged'
  ? h('span', { class: 'outcome-tag merged' }, h('i', { 'aria-hidden': 'true' }, '✓'), 'merged')
  : h('span', { class: 'outcome-tag left-out' }, h('i', { 'aria-hidden': 'true' }, '✕'), 'not merged'));

/**
 * One pair as an alignment: R1, R2 turned around, and the merged read,
 * a base to a column, each with the quality of every base as a bar.
 * `whole` shows the reads from end to end; otherwise the overlap with a
 * few bases either side.
 */
function pairBlock(pair, whole, wide) {
  const lay = columnsOf(pair);
  const [from, to] = whole ? [0, lay.columns] : [Math.max(0, lay.overlap[0] - 6), Math.min(lay.columns, lay.overlap[1] + 6)];
  const count = to - from;
  const x = (column) => (column - from) * wide;
  const width = count * wide;
  const reads = [
    { name: 'forward', label: 'R1', read: pair.forward, at: lay.forwardAt, letters: ROWS.forward, bars: ROWS.forwardBars, up: true },
    { name: 'reverse', label: 'R2', read: pair.reverse, at: lay.reverseAt, letters: ROWS.reverse, bars: ROWS.reverseBars, up: false },
    { name: 'merged', label: 'Merged', read: pair.merged, at: lay.mergedAt, letters: ROWS.merged, bars: ROWS.mergedBars, up: false },
  ];
  // The part of a read that is shown: its first column there, and its bases.
  const shown = (of) => {
    const [first, last] = [Math.max(from, of.at), Math.min(to, of.at + of.read.bases.length)];
    return { first, last, bases: last > first ? of.read.bases.slice(first - of.at, last - of.at) : '' };
  };
  const bars = (of) => {
    const { first, last } = shown(of);
    const [top, bottom] = of.bars;
    let path = '';
    for (let column = first; column < last; column += 1) {
      const high = Math.max(1, ((bottom - top) * Math.min(TOP_QUALITY, of.read.qualities[column - of.at] ?? 0)) / TOP_QUALITY);
      path += `M${(x(column) + 0.75).toFixed(2)} ${of.up ? bottom - high : top}h${(wide - 1.5).toFixed(2)}v${high.toFixed(2)}h${(-(wide - 1.5)).toFixed(2)}z`;
    }
    const sure = of.up ? bottom - ((bottom - top) * SURE) / TOP_QUALITY : top + ((bottom - top) * SURE) / TOP_QUALITY;
    return [
      h('path', { class: `quality ${of.name}`, d: path }),
      last > first ? h('line', { class: 'sure', x1: x(first), x2: x(last), y1: sure, y2: sure }) : null,
    ];
  };
  const letters = (of) => {
    const { first, last, bases } = shown(of);
    return last > first ? h('text', { class: 'bases', x: x(first) + 0.5, y: of.letters, textLength: ((last - first) * wide - 1).toFixed(1), lengthAdjust: 'spacing' }, bases) : null;
  };
  const differing = lay.differing.filter((difference) => difference.column >= from && difference.column < to);
  const letterAt = (of, column, kind) => h('text', { class: `bases ${kind}`, x: x(column) + wide / 2, y: of.letters, 'text-anchor': 'middle' }, of.read.bases[column - of.at]);
  const [bothFrom, bothTo] = [Math.max(from, lay.overlap[0]), Math.min(to, lay.overlap[1])];
  // The bases of the merged read are counted along the top.
  const ruler = [];
  for (let base = 10 * Math.ceil((from - lay.mergedAt + 1) / 10); base <= to - lay.mergedAt; base += 10) {
    if (base < 1 || base > pair.merged.bases.length) continue;
    const column = lay.mergedAt + base - 1;
    // A number that would be cut off at an end is left out.
    if (x(column) < 10 || x(column) > width - 14) continue;
    ruler.push(h('line', { class: 'axis', x1: x(column) + wide / 2, x2: x(column) + wide / 2, y1: 13, y2: 16 }), h('text', { class: 'tick', x: x(column) + wide / 2, y: ROWS.ruler, 'text-anchor': 'middle' }, String(base)));
  }
  const marks = h('rect', { class: 'pointed', y: 14, width: wide, height: TALL - 16, visibility: 'hidden' });
  const svg = h('svg', { class: 'example-svg', width: Math.ceil(width), height: TALL, viewBox: `0 0 ${Math.ceil(width)} ${TALL}`, role: 'img', 'aria-label': `The two reads of ${pair.read} and the merged read, base ${from - lay.mergedAt + 1} to ${to - lay.mergedAt} of the merged read: they differ at ${pair.differences} of ${pair.overlap} bases of the overlap` },
    bothTo > bothFrom ? h('rect', { class: 'both', x: x(bothFrom), y: 14, width: x(bothTo) - x(bothFrom), height: TALL - 16, rx: 3 }) : null,
    ruler,
    reads.map(bars),
    reads.map(letters),
    differing.map((difference) => h('g', {},
      h('rect', { class: 'differ', x: x(difference.column), y: ROWS.forward - 11, width: wide, height: ROWS.reverse - ROWS.forward + 14, rx: 1.5 }),
      h('rect', { class: 'differ', x: x(difference.column), y: ROWS.merged - 11, width: wide, height: 14, rx: 1.5 }),
      letterAt(reads[0], difference.column, difference.kept === 'forward' ? 'kept' : 'lost'),
      letterAt(reads[1], difference.column, difference.kept === 'reverse' ? 'kept' : 'lost'),
      letterAt(reads[2], difference.column, (pair.merged.qualities[difference.column - lay.mergedAt] ?? 0) < SURE ? 'kept unsure' : 'kept'))),
    marks);

  // A note beside the pointed base: what each read shows there, and
  // how the base and the quality of the merged read follow from it.
  const baseOf = (of, column) => (column >= of.at && column < of.at + of.read.bases.length ? { base: of.read.bases[column - of.at], quality: of.read.qualities[column - of.at], place: column - of.at + 1 } : null);
  const point = (event) => {
    const box = svg.getBoundingClientRect();
    const column = from + Math.min(count - 1, Math.max(0, Math.floor(((event.clientX - box.left) / box.width) * count)));
    marks.setAttribute('x', x(column));
    marks.setAttribute('visibility', 'visible');
    const [first, second, joined] = reads.map((of) => baseOf(of, column));
    const difference = lay.differing.find((other) => other.column === column);
    const row = (name, label, of, place) => h('tr', { class: name },
      h('th', {}, label), h('td', {}, of ? `base ${place}` : ''), h('td', { class: 'base' }, of ? of.base : 'no base'),
      h('td', {}, of ? `quality ${of.quality}` : ''), h('td', { class: 'chance' }, of ? `wrong ${oneIn(of.quality)}` : ''));
    const table = h('table', { class: 'base-note' }, h('tbody', {},
      // The reverse read is shown turned around: its bases count from the other end.
      row('forward', 'R1', first, first?.place),
      row('reverse', 'R2', second, second ? pair.reverse.bases.length - second.place + 1 : null),
      row('merged', 'Merged', joined, joined?.place)));
    if (difference) {
      // The reads disagree, so one of them is wrong. How often it is the
      // kept base is what the quality of the merged base says.
      const [kept, other] = difference.kept === 'reverse' ? [second, first] : [first, second];
      const [keptName, otherName] = difference.kept === 'reverse' ? ['R2', 'R1'] : ['R1', 'R2'];
      const wrong = 10 ** (-joined.quality / 10);
      // The two shares are written with the same digits, so that they add up to 100.
      const small = wrong >= 0.995 ? '100' : (100 * wrong).toPrecision(2).replace(/(\.\d*?)0+$/, '$1').replace(/\.$/, '');
      const digits = (small.split('.')[1] ?? '').length;
      const share = (part) => `${part === wrong ? small : (100 - Number(small)).toFixed(digits)}\u00a0%`;
      tip.show(marks, table,
        h('p', { class: 'kept' }, h('b', {}, `${kept.base} of ${keptName} is kept`), kept.quality === other.quality ? ': the qualities are equal, and R1 then goes first.' : `: the higher quality, ${kept.quality} against ${other.quality}.`),
        h('p', { class: 'odds-name' }, 'The reads disagree, so one is wrong. Which one?'),
        h('div', { class: `odds ${difference.kept}`, role: 'img', 'aria-label': `${otherName} is the wrong one in ${share(1 - wrong)} of such cases, ${keptName} in ${share(wrong)}` },
          h('i', { class: 'other', style: `flex:${(1 - wrong).toFixed(5)} 1 0` }), h('i', { class: 'kept', style: `flex:${wrong.toFixed(5)} 1 0` })),
        h('p', { class: `odds-said ${difference.kept}` },
          h('em', { class: 'other' }, `${otherName} is wrong: ${share(1 - wrong)}`),
          h('em', { class: 'kept' }, `${keptName} is wrong: ${share(wrong)}`)),
        // The steps from the two qualities to the new one. A quality Q stands for the chance 10^(−Q/10) that the base is wrong.
        h('dl', { class: 'worked' },
          h('dt', {}, 'p₁'), h('dd', {}, `chance that ${keptName}'s ${kept.base} is wrong, from its quality ${kept.quality} at this base: 10^(−${kept.quality}/10) = `, h('b', {}, chance(kept.quality))),
          h('dt', {}, 'p₂'), h('dd', {}, `chance that ${otherName}'s ${other.base} is wrong, from its quality ${other.quality} at this base: 10^(−${other.quality}/10) = `, h('b', {}, chance(other.quality))),
          h('dt', {}, 'p'), h('dd', {}, `chance that the kept ${kept.base} is wrong, now that the reads disagree: `, h('code', {}, 'p₁(1 − p₂/3) / (p₁ + p₂ − 4p₁p₂/3)'), ' ≈ ', h('b', {}, chance(joined.quality))),
          h('dt', {}, 'Q'), h('dd', {}, 'quality of the merged base: −10 · log₁₀(p) = ', h('b', {}, String(joined.quality)), joined.quality < SURE ? `, under ${SURE} and therefore unsure` : '')));
      return;
    }
    const why = first && second && joined
      ? [h('p', {}, h('b', {}, `Both reads show ${joined.base}.`), ` The merged base is wrong only if both reads made the same error, so its quality rises from ${first.quality} and ${second.quality} to `, h('b', {}, String(joined.quality)), joined.quality >= TOP_QUALITY ? ', the highest that is written.' : '.'),
        h('dl', { class: 'worked' },
          h('dt', {}, 'p₁'), h('dd', {}, `chance that R1's ${first.base} is wrong, from its quality ${first.quality} at this base: 10^(−${first.quality}/10) = `, h('b', {}, chance(first.quality))),
          h('dt', {}, 'p₂'), h('dd', {}, `chance that R2's ${second.base} is wrong, from its quality ${second.quality} at this base: 10^(−${second.quality}/10) = `, h('b', {}, chance(second.quality))),
          h('dt', {}, 'p'), h('dd', {}, `chance that the merged ${joined.base} is wrong: `, h('code', {}, '(p₁p₂/3) / (1 − p₁ − p₂ + 4p₁p₂/3)'), joined.quality >= TOP_QUALITY ? `, below what quality ${TOP_QUALITY} stands for` : [' ≈ ', h('b', {}, chance(joined.quality))]),
          h('dt', {}, 'Q'), h('dd', {}, 'quality of the merged base: −10 · log₁₀(p)', joined.quality >= TOP_QUALITY ? `, written as ${TOP_QUALITY} at most` : [' = ', h('b', {}, String(joined.quality))]))]
      : [h('p', {}, joined ? `Only ${first ? 'R1' : 'R2'} has this base. It goes into the merged read as it is.` : 'This base lies outside the merged read: the read runs past the start of the other.')];
    tip.show(marks, table, ...why);
  };
  const leave = () => { marks.setAttribute('visibility', 'hidden'); tip.hide(); };
  svg.addEventListener('pointermove', point);
  svg.addEventListener('pointerdown', point);
  svg.addEventListener('pointerleave', leave);

  const agree = pair.overlap > 0 ? ((100 * (pair.overlap - pair.differences)) / pair.overlap).toFixed(1) : null;
  const scroller = h('div', { class: 'example-scroll', tabindex: 0, role: 'group', 'aria-label': `Reads of ${pair.read}; scroll sideways for more bases` }, svg);
  scroller.addEventListener('scroll', leave);
  // The whole reads open at the overlap.
  if (whole) requestAnimationFrame(() => { scroller.scrollLeft = Math.max(0, x(lay.overlap[0]) - 80); });
  return h('article', { class: 'pair-example' },
    h('header', {},
      h('code', { title: pair.read }, pair.read),
      h('span', {}, `overlap ${pair.overlap} bases`),
      h('span', {}, pair.differences === 0 ? 'the reads agree at every base' : `${pair.differences} differ${agree === null ? '' : `: ${agree} % agree`}`),
      outcomeTag(pair)),
    h('div', { class: 'example-rows' },
      h('div', { class: 'example-labels', style: `width:${LABELS}px;height:${TALL}px`, 'aria-hidden': 'true' },
        reads.map((of) => h('span', { class: of.name, style: `top:${of.letters - 12}px` }, of.label))),
      scroller),
    // Which limit a pair that was left out misses, as the program says it.
    pair.because ? h('p', { class: 'example-why' }, h('b', {}, 'Not merged. '), pair.because.replaceAll(' %', '\u00a0%')) : null);
}

// ------------------------------------------------------------ the section

/**
 * The part of the summary of the merge step that shows pairs read by
 * read. `byDifferences` and `sampled` are as `merge.js` reads them;
 * `used` says how the run was set (`{ identity, differences }`).
 * Returns null without sampled pairs.
 */
export function pairExamples({ byDifferences, sampled, used, identities = [] }) {
  if (!byDifferences || byDifferences.pairs === 0 || sampled.length === 0) return null;
  const identity = used.identity ?? 0.9;
  // The pairs can be counted by the share of the overlap that agrees
  // when the run says how many of them were merged, and by the number
  // of differing bases always.
  const ways = {
    identity: identities.length > 1 && identities.every((row) => row.merged !== null && row.merged !== undefined) ? {
      label: 'By share that agrees',
      groups: groupsByIdentity(identities, byDifferences, Math.round(100 * identity) - 4),
      title: 'Share of the overlap on which the two reads agree, in per cent',
      lead: 'The bars count the pairs by the share of their overlap on which the two reads agree, which is what “Min identity” limits.',
      none: 'No pair of the run agrees on this share of its overlap.',
      // The limit stands after the last per cent that is enough.
      mark: (groups) => ({ after: groups.findIndex((group) => group.name === String(Math.round(100 * identity))), label: `this run: at least ${Math.round(100 * identity)} %` }),
    } : null,
    differences: {
      label: 'By differing bases',
      groups: groupsByDifferences(byDifferences),
      title: 'Bases of the overlap on which the two reads differ',
      lead: 'The bars count the pairs by the number of bases on which their two reads differ, which is what “Max differences” limits.',
      none: 'No pair of the run differs at this many bases.',
      mark: () => (used.differences === null ? null : { after: used.differences, label: `this run: at most ${used.differences}` }),
    },
  };
  // The measure that the run was limited by comes first.
  const state = { way: ways.identity && used.differences === null ? 'identity' : 'differences', at: 0, whole: false };
  const said = h('p', { class: 'limit-said' });
  const list = h('div', { class: 'pair-examples' });
  const lead = h('p', {});
  const plot = h('div', { class: 'pair-chart' });
  const slide = h('div', { class: 'limit-slide' });
  let chart = null;
  let slider = null;

  const draw = () => {
    const way = ways[state.way];
    const group = way.groups[state.at];
    const pairs = pairsOf(group, sampled);
    const all = group.merged + group.leftOut;
    said.replaceChildren(...[
      h('b', {}, group.said), `: ${withThousands(all)} ${all === 1 ? 'pair' : 'pairs'}`,
      ...(all > 0 ? [` (${percent(all, byDifferences.pairs)} of those that overlap), `, h('b', {}, withThousands(group.merged)), ' merged and ', h('b', {}, withThousands(group.leftOut)), ' left out.'] : ['.']),
      pairs.length === 0 ? '' : pairs.length < all ? ` ${pairs.length} of them, picked by chance:` : pairs.length === 1 ? ' Here it is:' : ` All ${pairs.length}:`]);
    // A base is as wide as the letters need; the overlap alone is squeezed a little to fit.
    list.replaceChildren(...(pairs.length === 0 ? [h('p', { class: 'empty' }, all === 0 ? way.none : 'None of these pairs is among those the program kept to show.')] : pairs.map((pair) => pairBlock(pair, state.whole, 7.5))));
  };
  const set = (at) => {
    state.at = at;
    slider.value = String(at);
    chart.show(at);
    draw();
  };
  // The chart of one way of counting, opened at its first group that is not the best and has pairs.
  const open = () => {
    const way = ways[state.way];
    chart = chooser(way.groups, byDifferences.pairs, way.mark(way.groups), way.title, (at) => { if (at !== state.at) set(at); });
    slider = h('input', { type: 'range', min: 0, max: way.groups.length - 1, step: 1, 'aria-label': way.title });
    slider.addEventListener('input', () => set(Number(slider.value)));
    lead.textContent = `${way.lead} Choose a bar, on the chart or with the slider, to see pairs of the run from it as the program laid them on each other and merged them.`;
    plot.replaceChildren(chart.svg);
    slide.style.padding = `0 ${chart.inset[1]}% 0 ${chart.inset[0]}%`;
    slide.replaceChildren(slider);
    set(Math.max(0, way.groups.findIndex((group, at) => at > 0 && group.merged + group.leftOut > 0)));
  };
  const segments = (label, choices, chosen, choose) => {
    const buttons = choices.map(([text, value]) => {
      const button = h('button', { type: 'button', 'aria-pressed': String(chosen() === value) }, text);
      button.addEventListener('click', () => {
        if (chosen() === value) return;
        choose(value);
        buttons.forEach((other) => other.setAttribute('aria-pressed', String(other === button)));
      });
      return button;
    });
    return h('div', { class: 'segments', role: 'group', 'aria-label': label }, buttons);
  };
  open();

  return h('section', { class: 'pair-card examples' },
    h('header', {},
      h('div', {},
        h('h3', {}, 'Pairs of this run, base by base'),
        lead),
      h('div', { class: 'pair-controls' },
        ways.identity ? segments('How the pairs are counted', [[ways.identity.label, 'identity'], [ways.differences.label, 'differences']], () => state.way, (way) => { state.way = way; open(); }) : null,
        segments('How much of the reads to show', [['Overlap', false], ['Whole reads', true]], () => state.whole, (whole) => { state.whole = whole; draw(); }))),
    h('ul', { class: 'pair-key' },
      h('li', {}, h('i', { class: 'key pairs-merged', 'aria-hidden': 'true' }), h('b', {}, 'Merged')),
      h('li', {}, h('i', { class: 'key pairs-left-out', 'aria-hidden': 'true' }), h('b', {}, 'Left out'), ' for their differences, stacked on the merged pairs')),
    plot,
    slide,
    h('div', { class: 'limit-choice' }, said),
    h('ul', { class: 'pair-key examples-key', 'aria-label': 'How a pair is drawn' },
      h('li', {}, h('i', { class: 'key shade', 'aria-hidden': 'true' }), h('b', {}, 'Shaded'), ' the overlap: both reads have the base'),
      h('li', {}, h('i', { class: 'key differ', 'aria-hidden': 'true' }, 'A'), h('b', {}, 'Marked'), ' the reads differ; the base in bold is kept'),
      h('li', {}, h('i', { class: 'key lost', 'aria-hidden': 'true' }, 'C'), h('b', {}, 'Red'), ' the base that is not kept'),
      h('li', {}, h('i', { class: 'key unsure', 'aria-hidden': 'true' }, 'A'), h('b', {}, 'Underlined'), ` a merged base that stays unsure (quality under ${SURE})`),
      h('li', {}, h('i', { class: 'key bars', 'aria-hidden': 'true' }), h('b', {}, 'Bars'), ` the quality of each base, from 0 to ${TOP_QUALITY}; the line marks ${SURE}`),
      h('li', {}, h('b', {}, 'R2'), ' is shown turned around, so that it reads the same way as R1'),
      h('li', {}, 'Point at a base for its qualities and how the merged base follows from them')),
    list);
}
