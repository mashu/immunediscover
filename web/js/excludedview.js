// The tab "Excluded" of a step: its donors and alleles, each with a tick.
// Unticked ones are left out of what the step passes on.

import { h } from './dom.js';
import { placeOf } from './platemodel.js';
import { sizeOf, withThousands } from './tables.js';

const plural = (count, word) => `${withThousands(count)} ${word}${count === 1 ? '' : 's'}`;

/** "2 donors and 1 allele". */
export function countsText(choice) {
  return [choice.donors.length > 0 ? plural(choice.donors.length, 'donor') : null, choice.alleles.length > 0 ? plural(choice.alleles.length, 'allele') : null].filter(Boolean).join(' and ');
}

/**
 * A tick for one donor or allele: ticked while it is passed on.
 * `toggle(kind, name, out)` is asked to exclude it or bring it back.
 */
export function tickFor(kind, name, isOut, toggle, { label = null, note = null, isNew = false } = {}) {
  const input = h('input', { type: 'checkbox', checked: !isOut, onchange: () => toggle(kind, name, !input.checked) });
  return h('label', { class: `tick${isOut ? ' out' : ''}`, 'data-name': name, title: isOut ? `${name}: excluded. Tick to bring it back.` : `${name}: untick to exclude it from the next steps.` },
    input,
    h('span', { class: 'tick-name' }, label ?? name, isNew ? h('i', { class: 'tick-new', 'aria-label': 'not in the database' }) : null),
    note ? h('small', {}, note) : null);
}

/**
 * A tick in a row of a table of a summary: ticked while the donor or
 * allele of the row is included. `exclusion` is `{ isOut(kind, name),
 * toggle(kind, name, out) }`; without it there is no tick.
 */
export function rowTick(exclusion, kind, name) {
  if (!exclusion) return null;
  const input = h('input', {
    type: 'checkbox', class: 'row-tick', checked: !exclusion.isOut(kind, name),
    'aria-label': `Include ${name} in the next steps`, title: 'Untick to exclude it from the steps that follow',
    onchange: () => {
      exclusion.toggle(kind, name, !input.checked);
      input.closest('tr')?.classList.toggle('out', !input.checked);
    },
  });
  return input;
}

/** What the column of these ticks is called, and what it means. */
export const INCLUDED = ['Included', 'Ticked: the rows of this sequence go on to the steps that follow. Untick it to exclude the sequence, in every donor: its rows are moved to a table of their own, and the tab “Excluded” lists what is excluded and brings it back.'];

/**
 * `view`:
 *   step      `{ name }` of the step
 *   choice    `{ donors, alleles }`: the names excluded (excluded.js)
 *   list      `{ donors, alleles }` of the result (excluded.js); `reads`
 *             says that the rows of a donor are its reads
 *   written   what the program said when it last sorted the rows:
 *             `{ rows, out, included, absent }`, `{ error }`, or null
 *   writing   whether it is sorting them now
 *   files     the two tables: `[{ path, blob, what }]`
 *   late      the later steps that were run before this changed: `[{ id, name }]`
 *   filter    the text typed to find an allele
 *   toggle(kind, name, out), bringBack(), runLate(), download(path, blob), setFilter(text)
 *   icon()    the mark of a download
 */
export function excludedView(view) {
  const { choice, list } = view;
  const out = { donors: new Set(choice.donors), alleles: new Set(choice.alleles) };
  const any = choice.donors.length + choice.alleles.length > 0;

  const donorTick = (donor) => tickFor('donors', donor.name, out.donors.has(donor.name), view.toggle, {
    note: [donor.well ? placeOf(donor.well).name : null, donor.rows === null ? null : list.reads ? plural(donor.rows, 'read') : plural(donor.rows, 'row')].filter(Boolean).join(' · '),
  });
  const alleleTick = (allele) => tickFor('alleles', allele.name, out.alleles.has(allele.name), view.toggle, {
    note: allele.donors === null ? null : plural(allele.donors, 'donor'), isNew: allele.isNew,
  });
  // A name that is excluded but not in this result can still be brought back.
  const absent = (kind, known) => choice[kind].filter((name) => !known.some((entry) => entry.name === name));
  const absentDonors = absent('donors', list.donors).map((name) => ({ name, well: null, rows: null }));
  const absentAlleles = absent('alleles', list.alleles).map((name) => ({ name, donors: null, isNew: false }));

  const status = () => {
    if (!any) return null;
    const { written } = view;
    const rows = written && !written.error ? `${withThousands(written.out)} of ${plural(written.rows, 'row')} of this result` : null;
    return h('div', { class: 'excluded-now', 'aria-live': 'polite' },
      h('p', { class: 'excluded-count' },
        h('strong', {}, `${countsText(choice)} excluded`),
        view.writing ? h('span', { class: 'working' }, 'sorting the rows…') : rows ? h('span', {}, rows) : null,
        h('button', { type: 'button', class: 'quiet', onclick: view.bringBack }, 'Bring all back')),
      written?.error ? h('p', { class: 'excluded-error' }, written.error) : null,
      view.files.length > 0
        ? h('ul', { class: 'excluded-files' }, view.files.map((file) => h('li', {},
            h('button', { type: 'button', class: 'download', title: `Download ${file.path}`, onclick: () => view.download(file.path, file.blob) },
              view.icon(), h('span', {}, file.path), h('small', {}, sizeOf(file.blob.size))),
            h('span', {}, file.what))))
        : null,
      view.late.length > 0
        ? h('p', { class: 'excluded-late' },
            h('span', {}, `Out of date, because what ${view.late.length === 1 ? 'it reads' : 'they read'} has changed: ${view.late.map((step) => step.name).join(', ')}.`),
            h('button', { type: 'button', onclick: view.runLate }, view.late.length === 1 ? 'Run it again' : `Run the ${view.late.length} steps again`))
        : null);
  };

  const section = (title, entries, absentEntries, tick, { extra = null, wide = false } = {}) => {
    if (entries.length + absentEntries.length === 0) return null;
    return h('section', { class: 'tick-section' },
      h('div', { class: 'tick-head' }, h('h4', {}, title, h('small', {}, withThousands(entries.length))), extra),
      h('div', { class: `tick-grid${wide ? ' wide' : ''}` }, entries.map(tick), absentEntries.map((entry) => {
        const drawn = tick(entry);
        drawn.querySelector('small')?.remove();
        drawn.append(h('small', {}, 'not in this result'));
        return drawn;
      })));
  };

  // Many alleles: a box to find one by a part of its name.
  const wanted = (view.filter ?? '').trim().toLowerCase();
  const alleles = wanted ? list.alleles.filter((allele) => allele.name.toLowerCase().includes(wanted)) : list.alleles;
  const find = list.alleles.length > 24
    ? h('input', { type: 'text', class: 'tick-find', placeholder: 'Find an allele', 'aria-label': 'Find an allele by a part of its name', value: view.filter ?? '', oninput: (event) => view.setFilter(event.currentTarget.value) })
    : null;

  return h('div', { class: 'excluded-view' },
    h('p', { class: 'lead' },
      `Untick a donor or an allele to leave it out of the steps that follow “${view.step.name}”. Its rows are moved to a table of their own, and the steps after this one read the table without them. Tick it again to bring it back: the result of the step itself stays whole.`),
    status(),
    section('Donors', list.donors, absentDonors, donorTick),
    section('Alleles', alleles, wanted ? [] : absentAlleles, alleleTick, { extra: find, wide: true }),
    wanted && alleles.length === 0 ? h('p', { class: 'empty' }, `No allele of this result has “${view.filter.trim()}” in its name.`) : null);
}
