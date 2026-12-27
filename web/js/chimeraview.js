// The summary of the step that judges chimeras: one answer per sequence,
// and, when a sequence is opened, what the answer rests on.

import { between, errorRateOf, joinOf, judgedOf } from './chimera.js';
import { h, fill } from './dom.js';
import { includedHead, rowTick } from './excludedview.js';
import { explained, th } from './explain.js';
import { onPlate } from './onplateview.js';
import { onePerWell } from './alleletable.js';
import { isNew } from './platemodel.js';
import { numberOf, records, withThousands } from './tables.js';

/** How an answer is written, and what it means. */
const ANSWERS = {
  yes: ['Chimera', 'Every donor that has this sequence also has the two sequences it could be joined from, with more reads; the sequence has only a small share of their reads; and it has bases of both that copying errors do not explain. That is what a chimera looks like.'],
  unclear: ['Unclear', 'Every donor that has this sequence also has the two sequences it could be joined from, but one thing is missing. Either it has more reads beside them than a chimera usually reaches and fewer than an allele usually has; or it is so close to one of the two that a copying error gives the same sequence, and its bases cannot tell which it is.'],
  no: ['Not a chimera', 'Either the sequence is never the start of one sequence joined to the end of another; or a donor has it without the two it could be joined from; or it has as many reads as they have.'],
};
const ORDER = { yes: 0, unclear: 1, no: 2 };

/** A probability in words: nothing is ever 0 % or 100 % sure. */
const chance = (probability) => (probability === null ? '' : probability > 0.99 ? 'over 99 %' : probability < 0.01 ? 'under 1 %' : `${(100 * probability).toFixed(0)} %`);
const percent = (share) => (share === null ? '' : `${(100 * share) >= 10 ? (100 * share).toFixed(0) : (100 * share).toFixed(1)} %`);
const figure = (name, value, note, meaning) => h('div', {}, explained(h('dt', {}, name), meaning), h('dd', {}, value), note ? h('p', {}, note) : null);
const answerTag = (answer) => explained(h('span', { class: `answer ${answer}` }, ANSWERS[answer][0]), ANSWERS[answer][1]);

/** The sequence as a bar: the part of the one, the part where both fit, the part of the other. */
function bar(entry, join, laid) {
  const part = (kind, bases, title) => (bases > 0 ? h('span', { class: `part ${kind}`, style: `flex:${bases} 1 0`, title }) : null);
  return h('div', { class: 'join-bar', role: 'img', 'aria-label': `Bases 1 to ${join.lastOfStart} as ${entry.start}, bases ${join.firstOfEnd} to ${join.length} as ${entry.end}` },
    part('start', join.lastOfStart, `Bases 1 to ${join.lastOfStart}: only ${entry.start} has these`),
    part('both', join.overlap, `Bases ${join.lastOfStart + 1} to ${join.firstOfEnd - 1}: the two are alike here`),
    part('end', join.length - join.firstOfEnd + 1, `Bases ${join.firstOfEnd} to ${join.length}: only ${entry.end} has these`),
    (laid?.telling ?? []).map((place) => h('i', {
      class: `mark ${place.like}`, style: `left:${(((place.position - 0.5) / join.length) * 100).toFixed(3)}%`,
      title: `Base ${place.position}: ${place.start} in ${entry.start}, ${place.end} in ${entry.end}, ${place.here} in this sequence`,
    })));
}

/** Every place where the two differ, with the base each has and the base of the sequence. */
function tellingTable(entry, laid) {
  const SHOWN = 40;
  const base = (value, kind) => h('td', { class: `base ${kind}` }, value);
  return h('table', { class: 'difference-table join-table' },
    h('thead', {}, h('tr', {},
      th('Base', 'The position in the sequence, counted from 1. Only the positions where the two sequences differ from each other are listed: everywhere else a base could come from either of them.'),
      h('th', {}, h('i', { class: 'swatch start', 'aria-hidden': 'true' }), entry.start),
      h('th', {}, entry.name),
      h('th', {}, h('i', { class: 'swatch end', 'aria-hidden': 'true' }), entry.end),
      h('th', {}, 'This sequence has the base of'))),
    h('tbody', {}, laid.telling.slice(0, SHOWN).map((place) => h('tr', {},
      h('td', {}, place.position),
      base(place.start, place.like === 'start' ? 'start' : ''),
      base(place.here, place.like),
      base(place.end, place.like === 'end' ? 'end' : ''),
      h('td', {}, place.like === 'start' ? entry.start : place.like === 'end' ? entry.end : 'neither')))),
    laid.telling.length > SHOWN ? h('p', { class: 'help' }, `and ${laid.telling.length - SHOWN} more positions`) : null);
}

/** What the bases say: the probability of a chimera, and why it is high or low. */
function basesSay(entry, laid, errors) {
  if (entry.probability === null) return null;
  const [fromStart, fromEnd] = laid ? [laid.fromStart.length, laid.fromEnd.length] : [null, null];
  const [near, nearer] = fromStart === null ? [null, null] : fromStart <= fromEnd ? [fromStart, entry.start] : [fromEnd, entry.end];
  const copying = (count) => (count === 1 ? 'One copying error' : `${count} copying errors`);
  return h('p', { class: 'plain bases-say' },
    h('strong', {}, `From its bases alone, the probability that this is a chimera is ${chance(entry.probability)}. `),
    entry.probability >= 0.5
      ? 'A copying error puts a wrong base somewhere now and then. It does not put, at several places, exactly the bases that another sequence of the donor has there. A copy that began on one sequence and was finished on the other explains these bases better.'
      : near !== null && near <= 3
        ? `This sequence differs from ${nearer} at only ${near} base${near === 1 ? '' : 's'}. ${copying(near)} in ${nearer} give${near === 1 ? 's' : ''} the same sequence, so the bases cannot tell a chimera from a copying error. The donors and the reads below say more.`
        : 'Copying errors in one sequence of the donor explain these bases as well as a join of two sequences does. The donors and the reads below say more.',
    ' The probability is computed with the model of CHMMera, which weighs a join of two sequences against copying errors in one. The sequences that have more reads in the same donor are what it can be joined from.',
    errors.rate !== null ? ` How often a base is copied wrong was measured on this plate: ${percent(errors.rate)} of the bases.` : '');
}

/** What is shown when a sequence is opened. */
function detailOf(entry, { readsIn, saidOf, model, errors, limit }) {
  const join = entry.start ? joinOf(entry) : null;
  const laid = join ? between(entry) : null;
  const byReads = [...entry.rows].sort((a, b) => b.reads - a.reads);
  const wellName = (row) => (row.well !== null ? model?.wells.get(row.well)?.place.name ?? '' : '');
  return h('div', { class: 'chimera-detail' },
    h('p', { class: 'join-lead' }, answerTag(entry.answer), ' ', entry.reason),

    h('h5', {}, '1. How the sequence is put together'),
    join
      ? [
        h('p', { class: 'plain' },
          `From its first base to base ${join.lastOfStart}, this sequence is identical to ${entry.start}. From base ${join.firstOfEnd} to its last base, it is identical to ${entry.end}. `,
          join.overlap > 0
            ? `In the ${join.overlap} bases between (${join.lastOfStart + 1} to ${join.firstOfEnd - 1}), ${entry.start} and ${entry.end} are the same, so the change from one to the other happened somewhere in that stretch.`
            : 'The change from one to the other lies exactly between these two bases.'),
        bar(entry, join, laid),
        h('ul', { class: 'chart-legend join-legend' },
          h('li', {}, h('i', { class: 'swatch start', 'aria-hidden': 'true' }), `as ${entry.start}`),
          join.overlap > 0 ? h('li', {}, h('i', { class: 'swatch both', 'aria-hidden': 'true' }), 'the two are alike') : null,
          h('li', {}, h('i', { class: 'swatch end', 'aria-hidden': 'true' }), `as ${entry.end}`),
          laid ? h('li', {}, h('i', { class: 'mark-key', 'aria-hidden': 'true' }), 'a position where the two differ') : null),
        laid ? [
          h('p', { class: 'plain' },
            `${entry.start} and ${entry.end} differ from each other at ${laid.telling.length} position${laid.telling.length === 1 ? '' : 's'}. This sequence has the base of ${entry.start} at ${laid.fromEnd.length} of them and the base of ${entry.end} at ${laid.fromStart.length}.`),
          tellingTable(entry, laid)] : null,
        basesSay(entry, laid, errors)]
      : entry.start ? h('p', { class: 'plain' }, 'The table does not say where the join lies: it has no columns chimera_overlap_first and chimera_overlap_last. Run the step "Chimeras" again.') : null,

    h('h5', {}, '2. The donors that have it'),
    h('p', { class: 'plain' },
      `A chimera is made in a well from two sequences that are there. So every donor with a chimera must also have its two sequences, and with more reads than the chimera. `,
      entry.otherDonors === 0
        ? `That is the case in ${entry.donors === 1 ? 'the one donor' : `all ${entry.donors} donors`} that ${entry.donors === 1 ? 'has' : 'have'} this sequence.`
        : `${entry.otherDonors} of the ${entry.donors + entry.otherDonors} donors with this sequence ${entry.otherDonors === 1 ? 'does' : 'do'} not have two such sequences. There it cannot be a chimera, so the sequence exists on its own. In the other ${entry.donors} it may still be a chimera; the last column says so donor by donor.`),
    h('div', { class: 'table-scroll chimera-donors' }, h('table', { class: 'difference-table join-table' },
      h('thead', {}, h('tr', {},
        th('Donor', 'The donor, and its well on the plate where that is known.'),
        th('Reads of this sequence', 'Reads of the sequence in this donor.', { class: 'n' }),
        th(entry.start, `Reads of ${entry.start}, the sequence it starts like, in the same donor. “none” where it is not reported there.`, { class: 'n' }),
        th(entry.end, `Reads of ${entry.end}, the sequence it ends like, in the same donor. “none” where it is not reported there.`, { class: 'n' }),
        th('Beside the rarer of the two', 'The reads of this sequence divided by the reads of whichever of the two has fewer. A chimera is made from the two, so it has a small share of them; a real allele has about as many reads as other alleles.', { class: 'n' }),
        th('A chimera in this donor?', 'Yes when both sequences are there with more reads, this sequence has a small share of the rarer one, and its bases say chimera. No when one of the two is missing or has fewer reads than this sequence, or when this sequence has as many reads as they have. Unclear otherwise.'))),
      h('tbody', {}, byReads.map((row) => {
        const [first, second] = [readsIn(entry.start, row), readsIn(entry.end, row)];
        // Only where both have more reads can it be made from them.
        const rarer = first !== null && second !== null && Math.min(first, second) > row.reads ? Math.min(first, second) : null;
        return h('tr', {},
          h('td', {}, row.donor, wellName(row) ? h('span', { class: 'well-name' }, ` ${wellName(row)}`) : null),
          h('td', { class: 'n here' }, withThousands(row.reads)),
          h('td', { class: `n${first === null ? ' absent' : ''}` }, first === null ? 'none' : withThousands(first)),
          h('td', { class: `n${second === null ? ' absent' : ''}` }, second === null ? 'none' : withThousands(second)),
          h('td', { class: `n${rarer ? '' : ' absent'}` }, rarer ? percent(row.reads / rarer) : first !== null && second !== null ? 'has more reads than one of them' : 'one of the two is missing'),
          h('td', {}, h('span', { class: `answer small ${row.here}` }, row.here === 'yes' ? 'yes' : row.here === 'unclear' ? 'unclear' : 'no')));
      })))),

    h('h5', {}, '3. How many reads it has'),
    h('p', { class: 'plain' },
      entry.ratio === null ? '' : `In the donors that have both sequences, this sequence has ${percent(entry.ratio)} of the reads of the rarer of the two (the median over those donors). `,
      'Chimeras are by-products: they have a small share of the reads of the sequences they are made from. A real allele has about as many reads as the other alleles of the donor. ',
      limit === null ? '' : `Up to ${percent(limit)} fits a chimera here, ${percent(2 * limit)} or more does not, and what lies between is called unclear; the step has an option for this limit.`),

    onPlate({ name: entry.name }, { model, readsIn: (name, well) => readsIn(name, { well }), saidOf, beside: [entry.start, entry.end] }));
}

/**
 * The summary of `analyze chimera`; `model` is the plate, `limit` the
 * share of the reads of the rarer sequence that the run let a chimera
 * have (`--max-parent-ratio`), or null. All else is read from the table.
 */
export function chimeraSummary(table, { model, exclusion = null, limit = null }) {
  const rows = onePerWell(records(table, ['flank_index', 'well', 'donor', 'allele_name', 'nearest_allele', 'db_distance', 'sequence', 'count', 'chimera', 'chimera_reason', 'chimera_in_donor', 'chimera_start', 'chimera_end', 'chimera_overlap', 'chimera_overlap_first', 'chimera_overlap_last', 'chimera_start_differences', 'chimera_end_differences', 'plate_wells_with_more', 'plate_reads_could_come_from', 'plate_nearest_well_with_more', 'chimera_donors', 'chimera_other_donors', 'chimera_parent_ratio', 'chimera_probability']));
  if (rows.length === 0) return h('p', { class: 'empty' }, 'The table has no rows.');
  const judged = judgedOf(rows, isNew);
  const errors = errorRateOf(table);
  const count = (answer) => judged.filter((entry) => entry.answer === answer).length;
  // The reads of a named sequence in the donor of a row.
  const reads = new Map();
  for (const row of rows) reads.set(`${row.allele_name}\t${row.well ?? ''}\t${row.donor}`, numberOf(row.count));
  const donorOfWell = new Map(rows.map((row) => [numberOf(row.well), row.donor]));
  const readsIn = (name, row) => reads.get(`${name}\t${row.well ?? ''}\t${row.donor ?? donorOfWell.get(row.well) ?? ''}`) ?? null;
  // What the table says of a named sequence in a well: could its reads have come from another well?
  const said = new Map(rows.map((row) => [`${row.allele_name}\t${row.well ?? ''}`, { withMore: row.plate_wells_with_more === '' ? null : row.plate_wells_with_more, cameFrom: row.plate_reads_could_come_from, nearest: row.plate_nearest_well_with_more }]));
  const saidOf = (name, well) => said.get(`${name}\t${well}`);

  // What could be joined from two others, in at least one donor.
  const candidates = judged.filter((entry) => entry.start).sort((a, b) => ORDER[a.answer] - ORDER[b.answer] || Number(b.isNew) - Number(a.isNew) || a.name.localeCompare(b.name, 'en', { numeric: true }));
  const columns = exclusion ? 9 : 8;
  const tableOf = (entries) => h('div', { class: 'table-scroll' }, h('table', { class: 'data chimera-table' },
      h('thead', {}, h('tr', {},
        th('Sequence', 'The sequence, by its name in the table. An orange dot marks one that is not in the database. Select the name to see what the answer rests on.'),
        th('Is it a chimera?', 'One answer for the sequence, from all donors of the plate. It is a chimera when, in its donors, it begins as one sequence with more reads and ends as another, no donor has it without those two, it has a small share of their reads, and its bases make a chimera more likely than a copying error. Point at an answer for what decided it.'),
        th('Starts like', 'The sequence with more reads in the donor whose beginning this sequence has.'),
        th('Ends like', 'The sequence with more reads in the donor whose end this sequence has.'),
        th('Donors with both', 'Donors that have this sequence together with the two it could be joined from, both with more reads. Only there can it be a chimera.', { class: 'n' }),
        th('Donors without', 'Donors that have this sequence without two such sequences. One is enough to show that the sequence exists on its own.', { class: 'n' }),
        th('Reads beside the rarer of the two', 'The reads of this sequence as a share of the reads of whichever of the two has fewer: the median over the donors with both. Small for a chimera, near 100 % for an allele.', { class: 'n' }),
        th('Chimera, from its bases', 'The probability that the sequence is a chimera, from its bases alone (model of CHMMera). High when it has several bases of each of the two sequences. Low when it is one or two bases from one of them: a copying error gives the same sequence, and the bases cannot tell.', { class: 'n' }),
        includedHead(exclusion, 'alleles', entries.map((entry) => entry.name)))),
      h('tbody', {}, entries.flatMap((entry) => {
        const detail = h('tr', { class: 'detail-row', hidden: true }, h('td', { colspan: columns }));
        const opener = h('button', {
          type: 'button', class: 'opener', 'aria-expanded': 'false', title: 'Show what the answer rests on',
          onclick: () => {
            detail.hidden = !detail.hidden;
            opener.setAttribute('aria-expanded', String(!detail.hidden));
            if (!detail.hidden && !detail.firstChild.hasChildNodes()) fill(detail.firstChild, detailOf(entry, { readsIn, saidOf, model, errors, limit }));
          },
        }, h('i', { class: 'chevron', 'aria-hidden': 'true' }), entry.isNew ? h('span', { class: 'tag-new' }, h('i', { 'aria-hidden': 'true' })) : null, entry.name);
        return [h('tr', { class: exclusion?.isOut('alleles', entry.name) ? 'out' : null },
          h('td', {}, opener),
          h('td', {}, answerTag(entry.answer)),
          h('td', {}, entry.start),
          h('td', {}, entry.end),
          h('td', { class: 'n' }, entry.donors),
          h('td', { class: `n${entry.otherDonors > 0 ? ' here' : ''}` }, entry.otherDonors),
          h('td', { class: 'n' }, percent(entry.ratio)),
          h('td', { class: 'n' }, chance(entry.probability)),
          exclusion ? h('td', { class: 'tick-cell' }, rowTick(exclusion, 'alleles', entry.name)) : null), detail];
      }))));

  // What is a chimera or unclear is shown; what only is built like one,
  // and is none, is folded under it.
  const shown = candidates.filter((entry) => entry.answer !== 'no');
  const none = candidates.filter((entry) => entry.answer === 'no');
  const list = [
    shown.length > 0 ? tableOf(shown)
      : h('p', { class: 'empty' }, candidates.length === 0
        ? 'No sequence of the table is the start of one sequence joined to the end of another. There is nothing that could be a chimera.'
        : 'No sequence of the table is a chimera, and none is unclear.'),
    none.length > 0 ? h('details', { class: 'whole' },
      h('summary', {}, `${none.length} sequence${none.length === 1 ? ' is' : 's are'} built like a chimera in some donor, but ${none.length === 1 ? 'is' : 'are'} none`),
      h('p', { class: 'help' }, 'Each of these is, in at least one donor, the start of one sequence joined to the end of another. Alleles of one gene share most of their bases, so this is common among real alleles. They are not chimeras because a donor has them without the two sequences, or because they have as many reads as the two.'),
      tableOf(none)) : null,
  ];
  return h('div', { class: 'summary' },
    h('dl', { class: 'figures large' },
      figure('Sequences judged', withThousands(judged.length), null, 'Different sequences of the table. Each gets one answer, from all its donors.'),
      figure('Chimeras', withThousands(count('yes')), null, ANSWERS.yes[1]),
      figure('Unclear', withThousands(count('unclear')), null, ANSWERS.unclear[1]),
      figure('Not chimeras', withThousands(count('no')), `${judged.filter((entry) => !entry.start).length} of them are never a join of two others`, ANSWERS.no[1]),
      errors.asked ? figure('Error rate of the plate', errors.rate !== null ? percent(errors.rate) : 'not measured',
        errors.rate !== null ? 'of the bases of a copy are wrong' : 'too few copies with one error: the rates of CHMMera were used',
        'How often a base is copied or read wrong on this plate. It is measured on the sequences that differ at one base from a sequence with more reads in the same donor, and the model takes it as its mutation rate: the rarer a wrong base, the more a single base of another sequence speaks for a chimera. Without the option, the rates are those CHMMera estimates for each sequence.') : null),
    h('figure', { class: 'chart-block' },
      h('figcaption', {},
        h('div', {}, h('h3', {}, 'Sequences that could be chimeras')),
        h('p', {}, 'While the DNA of a well is copied, a copy of one sequence is sometimes finished on another sequence. The result starts like the first and ends like the second: a chimera. It is not carried by the donor.'),
        h('p', {}, 'The answer for a sequence rests on three things. It must be the start of one sequence joined to the end of another, with bases of both that copying errors do not explain. Every donor that has it must also have those two, with more reads. And it must have few reads beside them. Select a sequence to see each of the three.')),
      list));
}
