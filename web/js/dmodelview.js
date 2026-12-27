// The view of `discover dgenes`: the model the reads were searched with,
// drawn as its chain of parts with what was learned for each, and the D
// sequences found, laid against it.

import { alignedTo } from './align.js';
import { differencesOf } from './differences.js';
import { BASES, PARTS, SIGNAL_PARTS, besideKnown, information, knownLengths, shareOf, signalDifferences, signalPositions } from './dmodel.js';
import { fill, h, tip } from './dom.js';
import { spread } from './charts.js';
import { explained as explain, th } from './explain.js';
import { withThousands } from './tables.js';

const GUIDE = 'https://mashu.github.io/immunediscover/web-app/#the-model-of-d-genes';

// Measures of the drawing, in its own units.
const COLUMN = 17;
const BETWEEN = 20;
const GENE = 196;
const AXIS = 62;
const END = 58;
const STATES = { top: 30, height: 46 };
const LOGO = { top: 112, height: 100 };
const LETTER = 22;
const CAP = 0.71 * LETTER;

const percent = (share) => `${share >= 0.995 ? 100 : share < 0.005 ? '<1' : Math.round(share * 100)}%`;

/** What the height of a letter shows. */
const HEIGHTS = {
  information: { name: 'Information', axis: 'bits', ticks: [0, 1, 2], top: 2, says: 'A stack is as high as the position is certain, in bits: 2 when one base always stands there, 0 when all four are equally frequent. Within a stack every letter has its share.' },
  probability: { name: 'Probability', axis: 'probability', ticks: [0, 0.5, 1], top: 1, says: 'Every stack is as high as 1, and a letter as high as the probability of its base at that position: the emission probabilities, as they are.' },
};

/**
 * One position of a signal as stacked letters, the most frequent on top.
 * `mode` is what a letter's height shows (`HEIGHTS`); `examples` the
 * number of known D genes the shares were counted in.
 */
function logoColumn(shares, x, name, position, { mode, examples }) {
  const bits = information(shares);
  let y = LOGO.top + LOGO.height;
  const tall = (share) => (mode === 'probability' ? share * LOGO.height : (share * bits * LOGO.height) / 2);
  const letters = BASES.map((base, at) => ({ base, height: tall(shares[at]) }))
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
    h('span', {}, 'Probability of each base here:'),
    ...BASES.map((base, at) => ({ base, share: shares[at] })).sort((a, b) => b.share - a.share)
      .map(({ base, share }) => h('span', {}, h('i', { class: `swatch base-${base}` }), `${base}  ${percent(share)}`)),
    h('span', {}, `${bits.toFixed(2)} of 2 bits`),
    examples ? h('span', {}, `Counted in ${withThousands(examples)} known D genes`) : null,
  ]);
  return h('g', {}, letters, h('text', { class: 'position', x: x + COLUMN / 2, y: LOGO.top + LOGO.height + 13, 'text-anchor': 'middle' }, position), hit);
}

/** What was learned for the gene: any bases, and how long. */
function genePanel(model, x) {
  const { entries: shown, from, to } = knownLengths(model.lengths);
  const most = Math.max(...shown.map((entry) => entry.probability));
  const span = Math.max(1, to - from + 1);
  const plot = { left: x + 8, width: GENE - 16, top: LOGO.top + 58, height: LOGO.height - 58 };
  const step = plot.width / span;
  const bars = shown.map((entry) => {
    const height = Math.max(1.5, (entry.probability / most) * plot.height);
    const bar = h('rect', {
      class: 'length-bar', tabindex: 0, x: plot.left + (entry.length - from) * step + 0.5, y: plot.top + plot.height - height,
      width: Math.max(1, step - 1), height, rx: Math.min(2, step / 3),
    });
    return tip.on(bar, () => [h('strong', {}, `${entry.length} bases`), h('span', {}, `${percent(entry.probability)}: counted from the known D genes, with a tenth of one added for every length that is tried`)]);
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
    h('text', { class: 'panel-title', x: x + 8, y: LOGO.top + 7 }, 'Any base, with these probabilities'),
    shares,
    h('text', { class: 'panel-title', x: x + 8, y: LOGO.top + 52 }, 'Probability of each length'),
    h('line', { class: 'axis', x1: plot.left, x2: plot.left + plot.width, y1: plot.top + plot.height + 0.5, y2: plot.top + plot.height + 0.5 }),
    bars,
    h('text', { class: 'position', x: plot.left, y: plot.top + plot.height + 13 }, from),
    h('text', { class: 'position', x: plot.left + plot.width, y: plot.top + plot.height + 13, 'text-anchor': 'end' }, `${to} bases`));
}

/** What a part of the chain is and what was estimated for it, for its note. */
function partNote(part, positions, model, known) {
  const examples = withThousands(model.examples ?? 0);
  if (!part.side) {
    return [
      h('strong', {}, 'The D gene'),
      h('span', {}, 'Any base, with the same four probabilities at every place: the shares of the bases inside the known genes (its emission probabilities).'),
      h('span', {}, `The known genes have ${known ? `${known.from} to ${known.to}` : 'any number of'} bases. How likely each length is was counted from them: the bars below (its duration probabilities). Lengths that none of them has are tried too, as unlikely ones.`),
    ];
  }
  return [
    h('strong', {}, `${part.name} ${part.side} the gene`),
    h('span', {}, `Lasts exactly ${positions.length} bases; nothing is estimated about that.`),
    h('span', {}, `Each of them has its own probability for A, C, G and T (the emission probabilities, drawn below): how often the ${examples} known D genes have that base there. A gene counts once, however many donors carry it, and genes with nearly the same signals, copies of one gene, count once together. A little is added to every count: a base that no known gene has is rare, not impossible.`),
    part.name === 'Spacer'
      ? h('span', {}, 'The bases of a spacer count for where the gene lies in a read. They do not count for whether a read holds a D gene at all: there only heptamers and nonamers are weighed, this many bases apart.')
      : h('span', {}, 'Counts both for where the gene lies in a read and for whether the read holds a D gene at all.'),
  ];
}

/** The chain of the model with what was learned for every part. `mode` is what the height of a letter shows. */
function chain(model, mode = 'information') {
  const known = knownLengths(model.lengths);
  const heights = HEIGHTS[mode];
  const marks = [];
  const middle = STATES.top + STATES.height / 2;
  /** An arrow from one part to the next with its probability, and a note. */
  const transition = (from, to, label, note) => {
    marks.push(h('line', { class: 'arrow', x1: from + 2, x2: to - 7, y1: middle, y2: middle }));
    marks.push(h('polygon', { class: 'arrow-head', points: `${to - 8},${middle - 4.5} ${to - 8},${middle + 4.5} ${to - 1},${middle}` }));
    marks.push(h('text', { class: 'transition', x: (from + to) / 2 - 2, y: middle - 7, 'text-anchor': 'middle' }, label));
    const hit = h('rect', { class: 'hit', x: from, y: STATES.top, width: to - from, height: STATES.height, tabindex: 0 });
    marks.push(tip.on(hit, () => note));
  };
  // Where the row begins: at any base of the read.
  transition(4, AXIS, 'any place', [
    h('strong', {}, 'Where the row begins'),
    h('span', {}, 'At any base of the read: every place is tried, each as likely as any other. The bases before the first nonamer count as random ones.'),
  ]);
  let x = AXIS;
  PARTS.forEach((part, index) => {
    const positions = part.side ? model.signals.get(part.id) : null;
    const width = positions ? positions.length * COLUMN : GENE;
    // The part as a state of the chain.
    marks.push(h('rect', { class: `state${part.side ? '' : ' gene'}`, x: x + 0.5, y: STATES.top + 0.5, width: width - 1, height: STATES.height, rx: 9 }));
    marks.push(h('text', { class: 'state-name', x: x + width / 2, y: middle - 2, 'text-anchor': 'middle' }, part.name));
    marks.push(h('text', { class: 'state-note', x: x + width / 2, y: middle + 14, 'text-anchor': 'middle' },
      positions ? `${positions.length} bases` : known ? `${known.from} to ${known.to} bases` : 'any length'));
    marks.push(tip.on(h('rect', { class: 'hit', x: x + 0.5, y: STATES.top + 0.5, width: width - 1, height: STATES.height, rx: 9, tabindex: 0 }), () => partNote(part, positions, model, known)));
    if (!part.side) {
      // The gene is the one part that lasts as long as it likes.
      const [left, right] = [x + width / 2 - 26, x + width / 2 + 26];
      marks.push(h('path', { class: 'arrow', d: `M${right} ${STATES.top} C${right + 10} ${STATES.top - 26} ${left - 10} ${STATES.top - 26} ${left} ${STATES.top - 3}` }));
      marks.push(h('polygon', { class: 'arrow-head', points: `${left - 4.5},${STATES.top - 8} ${left + 4.5},${STATES.top - 8} ${left},${STATES.top}` }));
      marks.push(h('text', { class: 'transition', x: right + 16, y: STATES.top - 9 }, 'one base more, while its length lasts'));
      marks.push(tip.on(h('rect', { class: 'hit', x: left - 12, y: 2, width: right - left + 24, height: STATES.top - 3, tabindex: 0 }), () => [
        h('strong', {}, 'The gene goes on'),
        h('span', {}, 'The only part with a length of its own choosing. The model does not decide base by base whether to stop: it gives every length a probability, counted from the lengths of the known genes (the bars below), and tries each.'),
      ]));
    }
    if (index < PARTS.length - 1) {
      const next = PARTS[index + 1];
      const name = (of) => (of.side ? `${of.name.toLowerCase()} ${of.side} the gene` : 'gene');
      transition(x + width, x + width + BETWEEN, '1', [
        h('strong', {}, `From the ${name(part)} to the ${name(next)}`),
        h('span', {}, 'Always: probability 1. The order of the parts is given, not estimated.'),
      ]);
    }
    // What was learned for it.
    marks.push(h('line', { class: 'axis', x1: x, x2: x + width, y1: LOGO.top + LOGO.height + 0.5, y2: LOGO.top + LOGO.height + 0.5 }));
    if (positions) positions.forEach((shares, at) => marks.push(logoColumn(shares, x + at * COLUMN, `${part.name} ${part.side} the gene`, at + 1, { mode, examples: model.examples })));
    else marks.push(genePanel(model, x));
    x += width + BETWEEN;
  });
  // Where it ends: what follows in the read is left alone.
  x -= BETWEEN;
  transition(x, x + END - 4, 'the rest', [
    h('strong', {}, 'Where the row ends'),
    h('span', {}, 'After the last nonamer. What follows in the read counts as random bases, so that a long gene and a short one are held against each other fairly.'),
  ]);
  const width = x + END;
  const ticks = heights.ticks.map((value) => {
    const y = LOGO.top + LOGO.height - (value * LOGO.height) / heights.top;
    return [h('line', { class: 'grid', x1: AXIS - 6, x2: AXIS - 2, y1: y + 0.5, y2: y + 0.5 }), h('text', { class: 'position', x: AXIS - 9, y: y + 4, 'text-anchor': 'end' }, value)];
  });
  return h('div', { class: 'model-scroll', tabindex: 0, role: 'region', 'aria-label': 'The model of a D gene and its signals' },
    h('svg', { class: 'model', viewBox: `0 0 ${width} ${LOGO.top + LOGO.height + 22}`, style: `min-width:${Math.round(width * 0.72)}px`, role: 'img', 'aria-label': 'The parts of the model in a row: nonamer, spacer, heptamer, the D gene, heptamer, spacer, nonamer, each always followed by the next. Under each signal part, the probability of every base at every position.' },
      h('text', { class: 'position', x: 4, y: LOGO.top - 8 }, heights.axis), ticks, marks));
}

/**
 * A signal part of a found sequence. In a heptamer or nonamer every base
 * is marked by how usual it is there; a spacer is written as it is, for
 * every gene has its own.
 */
function against(model, part, text) {
  if (part.name === 'Spacer') return h('span', { class: 'signal-part spacer', title: `Spacer ${part.side} the gene: bases that differ from gene to gene` }, text ?? '');
  return h('span', { class: 'signal-part' }, [...(text ?? '')].map((base, position) => {
    const share = shareOf(model, part.id, position, base);
    const kind = model.signals.size === 0 ? 'usual' : share === null ? 'rare' : share >= 0.5 ? 'usual' : share >= 0.1 ? 'seen' : 'rare';
    return h('b', { class: kind, title: `${part.name} ${part.side} the gene, position ${position + 1}: ${base} stands here in ${share === null ? 'none' : percent(share)} of the known D genes` }, base);
  }));
}

/** The bases of a D sequence; of a new one, those its nearest known allele does not have are marked. */
function geneBases(entry, alleles) {
  const known = entry.isNew ? alleles?.get(entry.nearest) : null;
  const beside = known ? alignedTo(known, entry.differences, entry.sequence) : null;
  if (!beside) return entry.sequence;
  return besideKnown(beside).map((run) => {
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
  const { differing, of } = signalDifferences(entry.flanks, known.flanks);
  return differing === 0
    ? `On this plate it stands between the same signals as ${entry.nearest}, spacers included, as another allele of that gene does.`
    : `Its signals differ from those of ${entry.nearest} on this plate in ${differing} of ${of} bases${differing > 6 ? ': it may belong to another gene' : ''}.`;
}

const SIGNALS_MEAN = 'The log-odds of the signals: how many times better a read fits the two heptamers and two nonamers of the model than bases drawn at random, as a power of ten. 0 is as well as random bases, 12 a million million times better. The spacers and the gene itself do not count, so a new gene is not held against the known ones. The median over the donors.';

/** A power of ten in words a reader can weigh. */
function timesBetter(logOdds) {
  if (logOdds <= 0) return 'no better';
  if (logOdds < 6) return `about ${Math.round(10 ** logOdds).toLocaleString('en')} times better`;
  return `about 10 to the power of ${Math.round(logOdds)} times better`;
}

function foundTable(model, found, known) {
  const side = (which) => SIGNAL_PARTS.filter((part) => part.side === which);
  const columns = 8;
  // One scale for the reads of every row, so that the rows compare.
  const mostReads = Math.max(1, ...found.flatMap((entry) => entry.perDonor.map((item) => item.value)));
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
            differencesOf(entry, { known }),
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
      th('Reads', 'Reads that show the sequence in a donor that carries it: the median over those donors. The lowest and the highest stand in the note of the line beside it.', { class: 'n' }),
      th('Every donor', 'The reads in every donor that carries it, on one scale for the whole table. Up to 12 donors are a dot each: point at one for the donor and its reads. More are drawn as a box over the middle half with lines to the lowest and the highest. The tick is the median. A new sequence with as many reads as the known alleles beside it is the more convincing.'),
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
      h('td', { class: 'spread-cell' }, entry.perDonor.length > 0 ? spread(entry.perDonor, { unit: 'reads', highest: mostReads, series: entry.isNew ? 'new' : 'known', width: 130 }) : null),
      explain(h('td', { class: 'n plain' }, entry.signals === null ? '' : entry.signals.toFixed(1)), entry.signals === null ? null : () => `The signals fit ${timesBetter(entry.signals)} than random bases.${entry.doubt === null ? '' : ` Where the gene lies in a read is ${entry.doubt < 0.01 ? 'not in doubt' : 'in some doubt'}: other places have a share of ${entry.doubt === 0 ? '0' : entry.doubt.toExponential(0)}.`}`),
      h('td', { class: 'signal' }, side('before').map((part) => against(model, part, entry.flanks[part.id]))),
      h('td', { class: 'gene-bases' }, geneBases(entry, known.alleles)),
      h('td', { class: 'signal' }, side('after').map((part) => against(model, part, entry.flanks[part.id])))), detail];
    }))));
}

/** What the drawing of `model` (null without one) shows, in words. */
function explained(model) {
  return h('div', { class: 'explain' },
    h('p', {}, 'A D gene is short and has little to hold on to, but it stands between two recombination signals: before it a nonamer, a spacer and a heptamer, after it the same in reverse order. A spacer has 12 bases or 23, on each side as the known genes of the plate show. The model is this row of seven parts. A read is searched for the place where the whole row fits best; what lies in the middle is the gene, whatever its bases. That is how a D gene unlike any known one is found.'),
    h('dl', {},
      h('div', {}, h('dt', {}, 'The letters'), h('dd', {}, 'For every position of a signal the model has counted the bases in the reads of the known D alleles. A tall letter stands there nearly always; small letters stacked mean that the position varies. The height of a stack is what the position tells, in bits: 2 when one base always stands there, 0 when all four are equally frequent.')),
      h('div', {}, h('dt', {}, 'The gene'), h('dd', {}, 'Inside the gene the model expects no particular bases, only their overall shares, and a length: the bars show how many of the known D genes have each length.')),
      h('div', {}, h('dt', {}, 'The arrows'), h('dd', {}, 'Each part is always followed by the next: every arrow has probability 1, and the signal parts have fixed lengths. The row may begin at any base of a read.')),
      h('div', {}, h('dt', {}, 'What is estimated'), h('dd', {}, `Three things, all counted in the known D alleles of the plate with their signals: the probability of each base at each of the ${model ? `${signalPositions(model)} ` : ''}positions of the signals, the probability of each base inside a gene, and the probability of each length of a gene.`)),
      h('div', {}, h('dt', {}, 'What is used for what'), h('dd', {}, 'Where the gene lies in a read is decided by the whole row: nonamers, spacers, heptamers, and the length and bases of the gene. Whether a read holds a D gene at all is decided by the heptamers and nonamers alone, a spacer apart, and each of the two signals must fit better than random bases do; the bases of the spacers and of the gene differ from gene to gene and would hold a gene the model has not seen against the known ones.')),
      h('div', {}, h('dt', {}, 'Signals'), h('dd', {}, SIGNALS_MEAN))),
    h('p', {}, 'The signals serve to find a gene; which sequence it is, and whether it is new, is read from the gene alone. The model knows only what the known D alleles of this plate show, and positions that happen to agree in the few known genes look more certain than they are. A D gene with another base at such a position gets lower log-odds and is still found, as long as its signals together fit better than random bases. ',
      h('a', { href: GUIDE, target: '_blank', rel: 'noopener' }, 'More in the guide'), '.'));
}

/**
 * The view. `model` is the learned model (`modelOf`), `found` the D
 * sequences of the result (`foundOf`), `known` the known D alleles the
 * step was run with, to lay new sequences beside (`knownAlleles` of
 * fasta.js).
 */
export function dModelView({ model, found, known = { alleles: null, why: null } }) {
  const fresh = found.filter((entry) => entry.isNew);
  const figure = (name, value, note) => h('div', {}, h('dt', {}, name), h('dd', {}, value), note ? h('p', {}, note) : null);
  const help = h('div', { class: 'explain-box', hidden: true }, explained(model));
  const lengths = model ? knownLengths(model.lengths) : null;
  // The drawing of the model, with the height of a letter as chosen.
  const drawing = h('div', {}, model ? chain(model, 'information') : null);
  const heightNote = h('span', {}, HEIGHTS.information.says);
  const choice = Object.entries(HEIGHTS).map(([mode, heights]) => h('button', {
    type: 'button', 'aria-pressed': String(mode === 'information'),
    onclick: (event) => {
      for (const button of choice) button.setAttribute('aria-pressed', String(button === event.currentTarget));
      fill(drawing, chain(model, mode));
      heightNote.textContent = heights.says;
    },
  }, heights.name));
  return h('div', { class: 'summary d-model' },
    h('dl', { class: 'figures large' },
      model ? figure('Learned from', withThousands(model.examples ?? 0), 'known D genes with their signals; copies of one gene count once together') : null,
      figure('Known D alleles found', String(found.length - fresh.length)),
      figure('New D sequences', String(fresh.length), fresh.length > 0 ? `in ${fresh.reduce((most, entry) => Math.max(most, entry.donors), 0)} donors at most` : null),
      lengths ? figure('Length of a D gene', `${lengths.from} to ${lengths.to}`, 'bases, in the known genes') : null),
    model ? h('figure', { class: 'chart-block' },
      h('figcaption', {},
        h('div', {}, h('h3', {}, 'What the reads are searched with'),
          h('ul', { class: 'chart-legend' }, BASES.map((base) => h('li', {}, h('i', { class: `swatch base-${base}`, 'aria-hidden': 'true' }), base))),
          h('div', { class: 'choice', role: 'group', 'aria-label': 'What the height of a letter shows' }, h('span', {}, 'Height of a letter'), choice),
          h('button', {
            type: 'button', class: 'chip', 'aria-expanded': 'false', 'aria-label': 'How to read this',
            onclick: (event) => {
              help.hidden = !help.hidden;
              event.currentTarget.setAttribute('aria-expanded', String(!help.hidden));
            },
          }, '?')),
        h('p', {}, 'The model as it was learned from the known D alleles of this plate: a row of seven parts that a read passes through from left to right, each always followed by the next. Under a signal part stand the bases it expects at every position; the gene in the middle may hold any bases and lasts as long as the bars say. Point at a part, an arrow, a letter or a bar for what it is and how it was estimated. ', heightNote)),
      help,
      drawing) : h('p', { class: 'help' }, 'The table with the model this run learned is not among the files of the page, so the model cannot be drawn.'),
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
      foundTable(model ?? { signals: new Map() }, found, known)));
}
