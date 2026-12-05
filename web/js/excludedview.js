// The tab "Excluded" of a step: its donors as the wells of a plate and its
// alleles as a list, each a tick. What is unticked is left out of what the
// step passes on.

import { h, tip } from './dom.js';
import { COLUMNS, ROWS, placeOf } from './platemodel.js';
import { shade } from './plateview.js';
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
 *   list      `{ donors, alleles }` of the result (excluded.js); a donor
 *             may come with its `reads` on the plate, and `reads` of the
 *             list says that the rows of a donor are its reads
 *   written   what the program said when it last sorted the rows:
 *             `{ rows, out, included, absent }`, `{ error }`, or null
 *   writing   whether it is sorting them now
 *   files     the two tables: `[{ path, blob, what }]`
 *   late      the later steps that were run before this changed: `[{ id, name }]`
 *   find      the text typed to find a donor or an allele by its name: `{ donors, alleles }`
 *   toggle(kind, name, out), toggleAll(kind, names, out), bringBack(), runLate(),
 *   download(path, blob), setFind(kind, text)
 *   icon()    the mark of a download
 */
export function excludedView(view) {
  const { choice, list } = view;
  const out = { donors: new Set(choice.donors), alleles: new Set(choice.alleles) };
  const any = choice.donors.length + choice.alleles.length > 0;

  // What is known of a donor besides its name: its well, its reads, its rows in this result.
  const aboutDonor = (donor) => [
    donor.well ? placeOf(donor.well).name : null,
    list.reads || donor.reads === undefined || donor.reads === null ? null : plural(donor.reads, 'read'),
    donor.rows === null ? null : list.reads ? plural(donor.rows, 'read') : plural(donor.rows, 'row'),
  ].filter(Boolean);
  const donorTick = (donor) => tickFor('donors', donor.name, out.donors.has(donor.name), view.toggle, { note: aboutDonor(donor).join(' · ') });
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

  // The donors are the wells of a plate: they are drawn as one, shaded by
  // their reads, so that a well that gave little is seen at once. A well
  // is a tick. The donors that are excluded are listed beside the plate by
  // name; a donor whose well is not known has a tick in that list.
  const donorsSection = () => {
    if (list.donors.length + absentDonors.length === 0) return null;
    const placed = list.donors.filter((donor) => donor.well);
    if (placed.length === 0) return section('Donors', list.donors, absentDonors, donorTick);
    const amount = (donor) => donor.reads ?? donor.rows ?? 0;
    const most = Math.max(1, ...placed.map(amount));
    const plates = new Map();
    for (const donor of placed) {
      const place = placeOf(donor.well);
      if (!plates.has(place.plate)) plates.set(place.plate, new Map());
      plates.get(place.plate).set(place.row * COLUMNS + place.column, donor);
    }
    // A donor is found by a part of its name: its well is ringed, and the
    // donors that were found are listed by name, to exclude one or all.
    const sought = (view.find?.donors ?? '').trim().toLowerCase();
    const isFound = (donor) => sought !== '' && donor.name.toLowerCase().includes(sought);
    const found = list.donors.filter(isFound);
    const wellOf = (donor) => {
      const isOut = out.donors.has(donor.name);
      const input = h('input', {
        type: 'checkbox', checked: !isOut,
        'aria-label': `${donor.name}, ${aboutDonor(donor).join(', ')}: ${isOut ? 'excluded' : 'included'}`,
        onchange: () => view.toggle('donors', donor.name, !input.checked),
      });
      tip.on(input, () => [h('strong', {}, donor.name), h('span', {}, aboutDonor(donor).join(' · ')), h('span', {}, isOut ? 'Excluded. Select to bring it back.' : 'Select to exclude this donor.')]);
      return h('label', { class: `well-tick${isOut ? ' out' : ''}${isFound(donor) ? ' found' : sought ? ' other' : ''}`, 'data-name': donor.name }, input, h('i', { style: isOut ? null : `background:${shade(amount(donor) / most)}` }));
    };
    const plateOf = ([plate, wells]) => h('div', { class: 'tick-plate', role: 'group', 'aria-label': `Plate ${plate + 1}` },
      plates.size > 1 ? h('p', { class: 'tick-plate-name' }, `Plate ${plate + 1}`) : null,
      h('div', { class: 'tick-plate-grid' },
        h('span'), Array.from({ length: COLUMNS }, (_, column) => h('span', {}, String(column + 1))),
        Array.from({ length: ROWS }, (_, row) => [
          h('span', {}, 'ABCDEFGH'[row]),
          Array.from({ length: COLUMNS }, (_, column) => (wells.has(row * COLUMNS + column) ? wellOf(wells.get(row * COLUMNS + column)) : h('i', { class: 'well-none' }))),
        ])));
    const unplaced = list.donors.filter((donor) => !donor.well);
    const outNow = placed.filter((donor) => out.donors.has(donor.name));
    const beside = [...outNow, ...unplaced, ...absentDonors];
    const findBox = h('input', { type: 'text', class: 'tick-find', 'data-find': 'donors', placeholder: 'Find a donor by name', 'aria-label': 'Find donors by a part of their name', value: view.find?.donors ?? '', oninput: (event) => view.setFind('donors', event.currentTarget.value) });
    const foundIn = found.filter((donor) => !out.donors.has(donor.name));
    const listed = sought
      ? [
          h('p', { class: 'tick-found' },
            h('span', {}, found.length === 0 ? `No donor of this result has “${view.find.donors.trim()}” in its name.` : `${plural(found.length, 'donor')} with “${view.find.donors.trim()}” in the name`),
            found.length === 0 ? null
              : foundIn.length > 0 ? h('button', { type: 'button', onclick: () => view.toggleAll('donors', foundIn.map((donor) => donor.name), true) }, foundIn.length === 1 ? 'Exclude it' : `Exclude the ${foundIn.length}`)
              : h('button', { type: 'button', onclick: () => view.toggleAll('donors', found.map((donor) => donor.name), false) }, found.length === 1 ? 'Bring it back' : `Bring the ${found.length} back`)),
          found.length > 0 ? h('div', { class: 'tick-grid one scroll' }, found.map(donorTick)) : null,
        ]
      : beside.length > 0
        ? h('div', { class: 'tick-grid one scroll' }, outNow.map(donorTick), unplaced.map(donorTick), absentDonors.map((donor) => {
            const drawn = donorTick(donor);
            drawn.append(h('small', {}, 'not in this result'));
            return drawn;
          }))
        : null;
    const shadedBy = list.reads || placed.some((donor) => donor.reads !== undefined && donor.reads !== null) ? 'reads' : 'rows in this result';
    return h('section', { class: 'tick-section' },
      h('div', { class: 'tick-head' }, h('h4', {}, 'Donors', h('small', {}, withThousands(list.donors.length))), findBox),
      h('div', { class: 'tick-donors' },
        h('div', { class: 'tick-plates' }, [...plates].sort(([a], [b]) => a - b).map(plateOf)),
        h('div', { class: 'tick-beside' },
          h('p', { class: 'help' }, `Every well is a donor: select a well to exclude it, and again to bring it back. Point at a well for the name of its donor, or find donors by their name. The wells are shaded by their ${shadedBy}: a pale well has few.`),
          listed)));
  };

  // Many alleles: a box to find one by a part of its name.
  const wanted = (view.find?.alleles ?? '').trim().toLowerCase();
  const alleles = wanted ? list.alleles.filter((allele) => allele.name.toLowerCase().includes(wanted)) : list.alleles;
  const find = list.alleles.length > 24
    ? h('input', { type: 'text', class: 'tick-find', 'data-find': 'alleles', placeholder: 'Find an allele by name', 'aria-label': 'Find alleles by a part of their name', value: view.find?.alleles ?? '', oninput: (event) => view.setFind('alleles', event.currentTarget.value) })
    : null;

  return h('div', { class: 'excluded-view' },
    h('p', { class: 'lead' },
      `A donor or an allele that is excluded here is left out of the steps that follow “${view.step.name}”. Its rows are moved to a table of their own, and the steps after this one read the table without them. It can be brought back at any time: the result of the step itself stays whole.`),
    status(),
    donorsSection(),
    section('Alleles', alleles, wanted ? [] : absentAlleles, alleleTick, { extra: find, wide: true }),
    wanted && alleles.length === 0 ? h('p', { class: 'empty' }, `No allele of this result has “${view.find.alleles.trim()}” in its name.`) : null);
}
