// The view of `discover dgenes`: the model the reads were searched with,
// drawn as its chain of parts with what was learned for each, and the D
// sequences found, laid against it.

import { align } from './align.js';
import { differencesOf } from './differences.js';
import { BASES, PARTS, SIGNAL_PARTS, besideKnown, information, likelyLengths, shareOf, signalDifferences } from './dmodel.js';
import { fill, h, tip } from './dom.js';
import { explained as explain, th } from './explain.js';
import { withThousands } from './tables.js';

const GUIDE = 'https://mashu.github.io/immunediscover/web-app/#the-model-of-d-genes';

// Measures of the drawing, in its own units.
const COLUMN = 17;
const BETWEEN = 20;
const GENE = 196;
const AXIS = 40;
const STATES = { top: 30, height: 46 };
const LOGO = { top: 112, height: 100 };
const LETTER = 22;
const CAP = 0.71 * LETTER;

const percent = (share) => `${share >= 0.995 ? 100 : share < 0.005 ? '<1' : Math.round(share * 100)}%`;

/** One position of a signal as stacked letters, the most frequent on top; each as tall as its share of the information. */
function logoColumn(shares, x, name, position) {
  const bits = information(shares);
  let y = LOGO.top + LOGO.height;
  const letters = BASES.map((base, at) => ({ base, height: (shares[at] * bits * LOGO.height) / 2 }))
    .sort((a, b) => a.height - b.height)
    .map((letter) => {
      const drawn = letter.height < 1.2 ? null : h('text', {
        class: `base base-${letter.base}`, 'text-anchor': 'middle', 'font-size': LETTER,
        textLength: COLUMN - 3, lengthAdjust: 'spacingAndGlyphs',
        transform: `translate(${x + COLUMN / 2} ${y}) scale(1 ${letter.height / CAP})`,
      }, letter.base);
      y -= letter.height;
      return drawn;
    });
  const hit = h('rect', { class: 'hit', x, y: LOGO.top, width: COLUMN, height: LOGO.height + 16, tabindex: 0 });
  tip.on(hit, () => [
    h('strong', {}, `${name}, position ${position}`),
    ...BASES.map((base, at) => ({ base, share: shares[at] })).sort((a, b) => b.share - a.share)
      .map(({ base, share }) => h('span', {}, h('i', { class: `swatch base-${base}` }), `${base}  ${percent(share)}`)),
    h('span', {}, `${bits.toFixed(2)} of 2 bits`),
  ]);
  return h('g', {}, letters, h('text', { class: 'position', x: x + COLUMN / 2, y: LOGO.top + LOGO.height + 13, 'text-anchor': 'middle' }, position), hit);
}

/** What was learned for the gene: any bases, and how long. */
function genePanel(model, x) {
  const lengths = model.lengths;
  const most = Math.max(...lengths.map((entry) => entry.probability));
  const shown = lengths.filter((entry) => entry.probability >= most / 100);
  const [from, to] = [shown[0].length, shown[shown.length - 1].length];
  const span = Math.max(1, to - from + 1);
  const plot = { left: x + 8, width: GENE - 16, top: LOGO.top + 58, height: LOGO.height - 58 };
  const step = plot.width / span;
  const bars = shown.map((entry) => {
    const height = Math.max(1.5, (entry.probability / most) * plot.height);
    const bar = h('rect', {
      class: 'length-bar', tabindex: 0, x: plot.left + (entry.length - from) * step + 0.5, y: plot.top + plot.height - height,
      width: Math.max(1, step - 1), height, rx: Math.min(2, step / 3),
    });
    return tip.on(bar, () => [h('strong', {}, `${entry.length} bases`), h('span', {}, `${percent(entry.probability)} of the known D genes the model learned from`)]);
  });
  // The shares of the bases: one thin bar, in four pieces.
  let at = x + 8;
  const shares = BASES.map((base, i) => {
    const width = model.gene[i] * (GENE - 16);
    const piece = h('rect', { class: `base-${base}`, x: at + 0.5, y: LOGO.top + 13, width: Math.max(0, width - 1), height: 8, tabindex: 0 });
    tip.on(piece, () => [h('strong', {}, `${base}  ${percent(model.gene[i])}`), h('span', {}, 'of the bases inside the known D genes')]);
    const label = width > 26 ? h('text', { class: 'position', x: at + width / 2, y: LOGO.top + 33, 'text-anchor': 'middle' }, `${base} ${percent(model.gene[i])}`) : null;
    at += width;
    return [piece, label];
  });
  return h('g', {},
    h('text', { class: 'panel-title', x: x + 8, y: LOGO.top + 7 }, 'Any bases, in these shares'),
    shares,
    h('text', { class: 'panel-title', x: x + 8, y: LOGO.top + 52 }, 'As long as the known genes'),
    h('line', { class: 'axis', x1: plot.left, x2: plot.left + plot.width, y1: plot.top + plot.height + 0.5, y2: plot.top + plot.height + 0.5 }),
    bars,
    h('text', { class: 'position', x: plot.left, y: plot.top + plot.height + 13 }, from),
    h('text', { class: 'position', x: plot.left + plot.width, y: plot.top + plot.height + 13, 'text-anchor': 'end' }, `${to} bases`));
}

/** The chain of the model with what was learned for every part. */
function chain(model) {
  const likely = likelyLengths(model.lengths);
  const marks = [];
  let x = AXIS;
  PARTS.forEach((part, index) => {
    const positions = part.side ? model.signals.get(part.id) : null;
    const width = positions ? positions.length * COLUMN : GENE;
    const middle = STATES.top + STATES.height / 2;
    // The part as a state of the chain.
    marks.push(h('rect', { class: `state${part.side ? '' : ' gene'}`, x: x + 0.5, y: STATES.top + 0.5, width: width - 1, height: STATES.height, rx: 9 }));
    marks.push(h('text', { class: 'state-name', x: x + width / 2, y: middle - 2, 'text-anchor': 'middle' }, part.name));
    marks.push(h('text', { class: 'state-note', x: x + width / 2, y: middle + 14, 'text-anchor': 'middle' },
      positions ? `${positions.length} bases` : likely ? `${likely.from} to ${likely.to} bases` : 'any length'));
    if (!part.side) {
      // The gene is the one part that lasts as long as it likes.
      const [left, right] = [x + width / 2 - 26, x + width / 2 + 26];
      marks.push(h('path', { class: 'arrow', d: `M${right} ${STATES.top} C${right + 10} ${STATES.top - 26} ${left - 10} ${STATES.top - 26} ${left} ${STATES.top - 3}` }));
      marks.push(h('polygon', { class: 'arrow-head', points: `${left - 4.5},${STATES.top - 8} ${left + 4.5},${STATES.top - 8} ${left},${STATES.top}` }));
    }
    if (index < PARTS.length - 1) {
      marks.push(h('line', { class: 'arrow', x1: x + width + 2, x2: x + width + BETWEEN - 7, y1: middle, y2: middle }));
      marks.push(h('polygon', { class: 'arrow-head', points: `${x + width + BETWEEN - 8},${middle - 4.5} ${x + width + BETWEEN - 8},${middle + 4.5} ${x + width + BETWEEN - 1},${middle}` }));
    }
    // What was learned for it.
    marks.push(h('line', { class: 'axis', x1: x, x2: x + width, y1: LOGO.top + LOGO.height + 0.5, y2: LOGO.top + LOGO.height + 0.5 }));
    if (positions) positions.forEach((shares, at) => marks.push(logoColumn(shares, x + at * COLUMN, `${part.name} ${part.side} the gene`, at + 1)));
    else marks.push(genePanel(model, x));
    x += width + BETWEEN;
  });
  const width = x - BETWEEN + 6;
  const ticks = [0, 1, 2].map((bits) => {
    const y = LOGO.top + LOGO.height - (bits * LOGO.height) / 2;
    return [h('line', { class: 'grid', x1: AXIS - 6, x2: AXIS - 2, y1: y + 0.5, y2: y + 0.5 }), h('text', { class: 'position', x: AXIS - 9, y: y + 4, 'text-anchor': 'end' }, bits)];
  });
  return h('div', { class: 'model-scroll', tabindex: 0, role: 'region', 'aria-label': 'The model of a D gene and its signals' },
    h('svg', { class: 'model', viewBox: `0 0 ${width} ${LOGO.top + LOGO.height + 22}`, style: `min-width:${Math.round(width * 0.72)}px`, role: 'img', 'aria-label': 'The parts of the model in a row: nonamer, spacer, heptamer, the D gene, heptamer, spacer, nonamer. Under each signal part, the bases learned for every position.' },
      h('text', { class: 'position', x: 4, y: LOGO.top - 8 }, 'bits'), ticks, marks));
}

/**
 * A signal part of a found sequence. In a heptamer or nonamer every base
 * is marked by how usual it is there; a spacer is written as it is, for
 * every gene has its own.
 */
function against(model, part, text) {
  if (part.name === 'Spacer') return h('span', { class: 'signal-part spacer', title: `Spacer ${part.side} the gene: twelve bases that differ from gene to gene` }, text ?? '');
  return h('span', { class: 'signal-part' }, [...(text ?? '')].map((base, position) => {
    const share = shareOf(model, part.id, position, base);
    const kind = model.signals.size === 0 ? 'usual' : share === null ? 'rare' : share >= 0.5 ? 'usual' : share >= 0.1 ? 'seen' : 'rare';
    return h('b', { class: kind, title: `${part.name} ${part.side} the gene, position ${position + 1}: ${base} stands here in ${share === null ? 'none' : percent(share)} of the examples` }, base);
  }));
}

/** The bases of a D sequence; of a new one, those its nearest known allele does not have are marked. */
function geneBases(entry, database) {
  const known = entry.isNew ? database?.get(entry.nearest) : null;
  if (!known || !entry.sequence) return entry.sequence;
  return besideKnown(align(known, entry.sequence)).map((run) => {
    if (!run.differs) return run.bases;
    const title = run.missing ? `${run.bases} of ${entry.nearest} is missing here`
      : run.known ? `${run.known} in ${entry.nearest}, ${run.bases} here` : `${run.bases} is added here`;
    return h('b', { class: run.missing ? 'differs missing' : 'differs', title }, run.missing ? '–' : run.bases);
  });
}

/** What the signals around a new sequence say about where it lies: beside those of its nearest known allele. */
function signalsBeside(entry, found) {
  const known = found.find((other) => other.name === entry.nearest);
  if (!known) return null;
  const differing = signalDifferences(entry.flanks, known.flanks);
  return differing === 0
    ? `On this plate it stands between the same signals as ${entry.nearest}, spacers included, as another allele of that gene does.`
    : `Its signals differ from those of ${entry.nearest} on this plate in ${differing} of 56 bases${differing > 6 ? ': it may belong to another gene' : ''}.`;
}

const SIGNALS_MEAN = 'The log-odds of the signals: how many times better a read fits the two heptamers and two nonamers of the model than bases drawn at random, as a power of ten. 0 is as well as random bases, 12 a million million times better. The spacers and the gene itself do not count, so a new gene is not held against the known ones. The median over the donors.';

/** A power of ten in words a reader can weigh. */
function timesBetter(logOdds) {
  if (logOdds <= 0) return 'no better';
  if (logOdds < 6) return `about ${Math.round(10 ** logOdds).toLocaleString('en')} times better`;
  return `about 10 to the power of ${Math.round(logOdds)} times better`;
}

function foundTable(model, found, database) {
  const side = (which) => SIGNAL_PARTS.filter((part) => part.side === which);
  const columns = 7;
  /** The name of a sequence; of a new one a button that opens what it differs in. */
  const named = (entry, detail) => {
    if (!entry.isNew) return h('span', { class: 'allele' }, entry.name);
    const opener = h('button', {
      type: 'button', class: 'opener', 'aria-expanded': 'false', title: 'Show where it differs from the nearest known allele',
      onclick: () => {
        detail.hidden = !detail.hidden;
        opener.setAttribute('aria-expanded', String(!detail.hidden));
        // Worked out when asked for.
        if (!detail.hidden && !detail.firstChild.hasChildNodes()) {
          const beside = signalsBeside(entry, found);
          fill(detail.firstChild,
            differencesOf(entry, { database }),
            h('p', { class: 'help' }, 'The name and the number of differences come from these bases alone: the gene between the two heptamers. ', beside));
        }
      },
    }, h('i', { class: 'chevron', 'aria-hidden': 'true' }), h('span', { class: 'tag-new' }, h('i', { 'aria-hidden': 'true' })), entry.name);
    return opener;
  };
  return h('div', { class: 'table-scroll' }, h('table', { class: 'data found-d' },
    h('thead', {}, h('tr', {},
      th('Sequence', 'The D allele the sequence is, by its name in the database. A sequence that is not in the database is marked with an orange dot and named after its nearest known allele: _S and four digits worked out from the bases of the gene. What stands around the gene has no part in the name. Select such a name to see the sequence beside that allele.'),
      th('Donors', 'Donors in which the sequence was found between its signals and passed the thresholds of the step.', { class: 'n' }),
      th('Reads', 'Reads that show the sequence in a donor that carries it: the median over those donors.', { class: 'n' }),
      th('Signals', SIGNALS_MEAN, { class: 'n' }),
      th('Nonamer, spacer, heptamer', 'The recombination signal in front of the gene, as most reads of the sequence show it. A base of the nonamer or heptamer is marked by how usual it is at its place in the model: point at it for the share. The signals serve to find the gene; a base that differs in them does not make a sequence new.'),
      th('D gene', 'The bases between the two heptamers. They alone decide which sequence it is. In a sequence that is not in the database, the bases its nearest known allele does not have are marked in orange.'),
      th('Heptamer, spacer, nonamer', 'The recombination signal behind the gene, as most reads of the sequence show it.'))),
    h('tbody', {}, found.flatMap((entry) => {
      const detail = entry.isNew ? h('tr', { class: 'detail-row', hidden: true }, h('td', { colspan: columns })) : null;
      return [h('tr', {},
      h('td', {}, named(entry, detail),
        entry.isNew && entry.nearest ? h('small', {}, `${entry.distance} difference${entry.distance === 1 ? '' : 's'} from ${entry.nearest}`) : null),
      h('td', { class: 'n' }, entry.donors),
      h('td', { class: 'n' }, entry.reads === null ? '' : withThousands(entry.reads)),
      explain(h('td', { class: 'n plain' }, entry.signals === null ? '' : entry.signals.toFixed(1)), entry.signals === null ? null : () => `The signals fit ${timesBetter(entry.signals)} than random bases.${entry.doubt === null ? '' : ` Where the gene lies in a read is ${entry.doubt < 0.01 ? 'not in doubt' : 'in some doubt'}: other places have a share of ${entry.doubt === 0 ? '0' : entry.doubt.toExponential(0)}.`}`),
      h('td', { class: 'signal' }, side('before').map((part) => against(model, part, entry.flanks[part.id]))),
      h('td', { class: 'gene-bases' }, geneBases(entry, database)),
      h('td', { class: 'signal' }, side('after').map((part) => against(model, part, entry.flanks[part.id])))), detail];
    }))));
}

function explained() {
  return h('div', { class: 'explain' },
    h('p', {}, 'A D gene is short and has little to hold on to, but it stands between two recombination signals: before it a nonamer, a spacer of twelve bases and a heptamer, after it the same in reverse order. The model is this row of seven parts. A read is searched for the place where the whole row fits best; what lies in the middle is the gene, whatever its bases. That is how a D gene unlike any known one is found.'),
    h('dl', {},
      h('div', {}, h('dt', {}, 'The letters'), h('dd', {}, 'For every position of a signal the model has counted the bases in the reads of the known D alleles. A tall letter stands there nearly always; small letters stacked mean that the position varies. The height of a stack is what the position tells, in bits: 2 when one base always stands there, 0 when all four are equally frequent.')),
      h('div', {}, h('dt', {}, 'The gene'), h('dd', {}, 'Inside the gene the model expects no particular bases, only their overall shares, and a length: the bars show how many of the known D genes have each length.')),
      h('div', {}, h('dt', {}, 'Signals'), h('dd', {}, SIGNALS_MEAN))),
    h('p', {}, 'The signals serve to find a gene; which sequence it is, and whether it is new, is read from the gene alone. The model knows only what the known D alleles of this plate show, and positions that happen to agree in the few known genes look more certain than they are. A D gene with another base at such a position gets lower log-odds and is still found, as long as its signals together fit better than random bases. ',
      h('a', { href: GUIDE, target: '_blank', rel: 'noopener' }, 'More in the guide'), '.'));
}

/**
 * The view. `model` is the learned model (`modelOf`), `found` the D
 * sequences of the result (`foundOf`), `database` the known D alleles
 * the step was run with, by name, to lay new sequences beside.
 */
export function dModelView({ model, found, database = null }) {
  const fresh = found.filter((entry) => entry.isNew);
  const figure = (name, value, note) => h('div', {}, h('dt', {}, name), h('dd', {}, value), note ? h('p', {}, note) : null);
  const help = h('div', { class: 'explain-box', hidden: true }, explained());
  const likely = model ? likelyLengths(model.lengths) : null;
  return h('div', { class: 'summary d-model' },
    h('dl', { class: 'figures large' },
      model ? figure('Learned from', withThousands(model.examples ?? 0), 'known D alleles with their signals, as the donors show them') : null,
      figure('Known D alleles found', String(found.length - fresh.length)),
      figure('New D sequences', String(fresh.length), fresh.length > 0 ? `in ${fresh.reduce((most, entry) => Math.max(most, entry.donors), 0)} donors at most` : null),
      likely ? figure('Length of a D gene', `${likely.from} to ${likely.to}`, 'bases, in the known genes') : null),
    model ? h('figure', { class: 'chart-block' },
      h('figcaption', {},
        h('div', {}, h('h3', {}, 'What the reads are searched with'),
          h('ul', { class: 'chart-legend' }, BASES.map((base) => h('li', {}, h('i', { class: `swatch base-${base}`, 'aria-hidden': 'true' }), base))),
          h('button', {
            type: 'button', class: 'chip', 'aria-expanded': 'false', 'aria-label': 'How to read this',
            onclick: (event) => {
              help.hidden = !help.hidden;
              event.currentTarget.setAttribute('aria-expanded', String(!help.hidden));
            },
          }, '?')),
        h('p', {}, 'The model as it was learned from the known D alleles of this plate: a row of seven parts that a read has to pass through from left to right. Tall letters are bases that nearly always stand at a position of a signal; the gene in the middle may hold any bases and lasts as long as the bars say.')),
      help,
      chain(model)) : h('p', { class: 'help' }, 'The table with the model this run learned is not among the files of the page, so the model cannot be drawn.'),
    found.length === 0 ? h('p', { class: 'empty' }, 'No D sequence passed the thresholds.') : h('figure', { class: 'chart-block' },
      h('figcaption', {},
        h('div', {}, h('h3', {}, 'The D sequences found, against the model'),
          model ? h('ul', { class: 'chart-legend' },
            h('li', {}, h('b', { class: 'key differs' }, 'A'), 'in the gene: not in the nearest known allele'),
            h('li', {}, h('b', { class: 'key seen' }, 'A'), 'in a signal: seen in some known genes'),
            h('li', {}, h('b', { class: 'key rare' }, 'A'), 'in a signal: hardly ever seen')) : null),
        h('p', {}, 'Every sequence with the signals found on both sides of it. Which sequence it is, and whether it is new, is decided by the D gene alone: the bases between the two heptamers, compared with the known alleles. The signals serve to find the gene and may differ from the usual ones. ',
          fresh.length > 0 ? 'Select a new sequence to see it beside its nearest known allele. ' : null,
          'Reads and the log-odds of the signals are medians over the donors of a sequence.')),
      foundTable(model ?? { signals: new Map() }, found, database)));
}
