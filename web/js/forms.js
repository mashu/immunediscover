// The form of a command, drawn from the program's own description of it.
//
// Files to read come first, then the few options most people set, then
// everything else folded under "More options", in the groups the help of
// the program uses.

import { genomeLabel, isBuiltIn, isGenome } from './database.js';
import { h, rich } from './dom.js';
import { download } from './files.js';
import { HANDLED_BY_THE_PAGE } from './pipeline.js';
import { choicesOf, firstSentence, labelOf, roleOf } from './spec.js';
import { sizeOf } from './tables.js';

let serial = 0;

/**
 * `context`:
 *   command   the command, as the program describes it
 *   step      what the page knows about the step, if it is one (pipeline.js)
 *   values    argument id -> value; changed in place
 *   files     the visible files, `{ path, blob, from }`
 *   changed() called after every change
 *   addFile() asks the user for a file; resolves with its path or null
 */
export function form(context) {
  const { command, step } = context;
  const shown = command.arguments.filter(
    (argument) => !HANDLED_BY_THE_PAGE.has(argument.long) && !(step?.leaveOut ?? []).includes(argument.long),
  );
  const roles = new Map(shown.map((argument) => [argument, roleOf(argument)]));
  const positional = shown.filter((argument) => argument.kind === 'positional');
  const options = shown.filter((argument) => argument.kind !== 'positional');
  const main = (step?.main ?? []).map((long) => options.find((argument) => argument.long === long)).filter(Boolean);
  const rest = options.filter((argument) => !main.includes(argument));

  const field = (argument) => FIELDS[roles.get(argument)](argument, context);
  const reads = positional.filter((argument) => roles.get(argument) !== 'result');
  const writes = positional.filter((argument) => roles.get(argument) === 'result');

  const groups = new Map();
  for (const argument of rest) {
    const heading = argument.heading ?? 'Other';
    if (!groups.has(heading)) groups.set(heading, []);
    groups.get(heading).push(argument);
  }
  const more =
    rest.length === 0
      ? null
      : h(
          'details',
          { class: 'more', open: !step && rest.length <= 6 },
          h('summary', {}, step ? 'More options' : 'Options', h('span', { class: 'count' }, String(rest.length))),
          [...groups].map(([heading, group]) =>
            h(
              'fieldset',
              { class: 'group' },
              groups.size > 1 || heading !== 'Other' ? h('legend', {}, heading) : null,
              h('div', { class: 'fields' }, group.map(field)),
            ),
          ),
        );

  return h(
    'form',
    { class: 'command-form', onsubmit: (event) => event.preventDefault(), autocomplete: 'off' },
    reads.length > 0 ? h('div', { class: 'fields wide' }, reads.map(field)) : null,
    main.length > 0 ? h('div', { class: 'fields' }, main.map(field)) : null,
    more,
    writes.length > 0
      ? h('div', { class: 'fields wide writes' }, writes.map(field))
      : null,
  );
}

/** Label, control and help of one argument. */
function wrap(argument, context, control, { label, id } = {}) {
  const help = argument.help ?? '';
  const long = argument.long_help && argument.long_help.trim() !== help.trim() ? argument.long_help : null;
  const short = firstSentence(help);
  const hasMore = Boolean(long) || short.length < help.replace(/\s+/g, ' ').trim().length;
  const full = h('p', { class: 'help full', hidden: true }, rich(long ?? help));
  const title = label ?? context.step?.inputs?.[argument.id]?.label ?? context.step?.labels?.[argument.long] ?? labelOf(argument);
  // An empty file of this kind, to fill in.
  const template = context.step?.inputs?.[argument.id]?.template;
  return h(
    'div',
    { class: `field ${roleOf(argument)}` },
    h(
      'div',
      { class: 'field-head' },
      id ? h('label', { for: id }, title) : h('span', { class: 'label', id: `${control.id}-label` }, title),
      template
        ? h('button', { type: 'button', class: 'link template', onclick: () => download(template.name, new Blob([template.text()], { type: 'text/tab-separated-values' })) }, template.label)
        : null,
    ),
    control,
    template ? h('p', { class: 'help' }, template.note) : null,
    h(
      'p',
      { class: 'help' },
      rich(short),
      hasMore
        ? h(
            'button',
            {
              type: 'button',
              class: 'link',
              'aria-expanded': 'false',
              onclick: (event) => {
                full.hidden = !full.hidden;
                event.currentTarget.textContent = full.hidden ? 'More' : 'Less';
                event.currentTarget.setAttribute('aria-expanded', String(!full.hidden));
              },
            },
            'More',
          )
        : null,
      argument.long ? h('code', { class: 'flag' }, `--${argument.long}`) : null,
    ),
    full,
  );
}

/** Names of files that can hold reads. */
const READS_FILE = /\.(fastq|fq|fasta|fa|fna)(\.gz)?$/i;

const defaultOf = (argument) => (argument.default.length > 0 ? argument.default.join(' ') : null);

const FIELDS = {
  /** A file to read: one of the files of the page, or a new one. */
  input(argument, context) {
    const id = `f${++serial}`;
    // A step may take one file where the command takes several.
    const many = argument.many && !context.step?.inputs?.[argument.id]?.single;
    // Further reads of a plate: files of reads only, and not the file
    // that is already chosen as the reads of the plate.
    const moreReads = many && argument.value_name === 'READS';
    const elsewhere = new Set(Object.entries(context.values).filter(([id, value]) => id !== argument.id && typeof value === 'string').map(([, value]) => value));
    const offered = context.files
      // A genome at UCSC is offered where a genome is asked for, nowhere else.
      .filter((file) => !isGenome(file) || argument.id === 'genome')
      .filter((file) => !moreReads || (READS_FILE.test(file.path) && !isBuiltIn(file) && !elsewhere.has(file.path)));
    if (moreReads && Array.isArray(context.values[argument.id])) {
      const kept = context.values[argument.id].filter((path) => offered.some((file) => file.path === path));
      context.values[argument.id] = kept.length > 0 ? kept : undefined;
    }
    // Choosing other reads of the plate changes what can be further reads.
    const othersFollow = !many && context.command.arguments.some((other) => other.many && other.value_name === 'READS');
    const current = context.values[argument.id];
    const chosen = new Set(many ? (current ?? []) : current ? [current] : []);
    const ADD = '\u0000add';
    const select = h(
      'select',
      {
        id,
        multiple: many,
        size: many ? Math.min(6, Math.max(2, offered.length)) : null,
        hidden: moreReads && offered.length === 0,
        onchange: async () => {
          if (!many && select.value === ADD) {
            const path = await context.addFile();
            if (path) context.values[argument.id] = path;
            context.changed({ redraw: true });
            return;
          }
          const marked = [...select.selectedOptions].map((option) => option.value);
          context.values[argument.id] = many ? (marked.length > 0 ? marked : undefined) : select.value || undefined;
          context.picked?.add(argument.id);
          context.changed({ redraw: othersFollow });
        },
      },
      // A ticked step before this one may write the file: then nothing has to be chosen.
      many ? null : h('option', { value: '' }, context.writtenBy?.(argument) ? `What “${context.writtenBy(argument)}” will write` : argument.required ? 'Choose a file' : 'None'),
      offered.map((file) =>
        h('option', { value: file.path, selected: chosen.has(file.path) }, isGenome(file)
          ? `${genomeLabel(file.path)}  (at UCSC; only the regions with immunoglobulin genes are fetched)`
          : `${file.path}  (${isBuiltIn(file) ? 'comes with the page' : sizeOf(file.blob.size)})`),
      ),
      many ? null : h('option', { value: ADD }, 'Add a file from this computer…'),
    );
    if (!moreReads) return wrap(argument, context, select, { id });
    // Several files are marked in the list; a file that is not on the
    // page yet is added from here.
    const add = h('button', {
      type: 'button',
      class: 'link',
      onclick: async () => {
        const path = await context.addFile();
        if (path && READS_FILE.test(path)) context.values[argument.id] = [...new Set([...(context.values[argument.id] ?? []), path])];
        context.changed({ redraw: true });
      },
    }, 'Add a file from this computer…');
    const control = h('div', { class: 'several-files', id: `${id}-box` },
      select,
      offered.length === 0 ? h('p', { class: 'help none-yet' }, 'No other file of reads is on the page.') : offered.length > 1 ? h('p', { class: 'help' }, 'Mark several with Ctrl or Cmd held down.') : null,
      add);
    return wrap(argument, context, control, { id });
  },

  /** The name of a file the command writes. */
  result(argument, context) {
    const id = `f${++serial}`;
    const input = h('input', {
      id,
      type: 'text',
      spellcheck: false,
      value: context.values[argument.id] ?? '',
      oninput: () => {
        context.values[argument.id] = input.value;
        context.changed();
      },
    });
    return wrap(argument, context, input, { id, label: argument.kind === 'positional' && argument.value_name === 'OUTPUT' ? 'Name of the result' : undefined });
  },

  number(argument, context) {
    return FIELDS.text(argument, context, 'decimal');
  },

  text(argument, context, inputmode = null) {
    const id = `f${++serial}`;
    const standard = defaultOf(argument);
    const input = h('input', {
      id,
      type: 'text',
      inputmode,
      spellcheck: false,
      placeholder: context.usual?.(argument) ?? context.step?.unset?.[argument.long] ?? (standard !== null && standard !== '' ? standard : 'not set'),
      value: context.values[argument.id] ?? '',
      oninput: () => {
        context.values[argument.id] = input.value;
        check();
        context.changed();
      },
    });
    // A step may say what can be typed into a field and which values are
    // often chosen: the field then says when a value cannot be right,
    // and offers the usual ones to pick.
    const typed = context.step?.typed?.[argument.long];
    const wrong = h('p', { class: 'help wrong', role: 'alert', hidden: true });
    const check = () => {
      if (!typed?.whole) return;
      const [low, high] = typed.whole;
      const value = input.value.trim();
      const fits = value === '' || (/^\d+$/.test(value) && Number(value) >= low && Number(value) <= high);
      input.setAttribute('aria-invalid', String(!fits));
      wrong.hidden = fits;
      wrong.textContent = fits ? '' : `A whole number from ${low} to ${high}.`;
    };
    if (!typed) return wrap(argument, context, input, { id });
    const often = typed.often ? h('p', { class: 'often' }, 'Often chosen: ',
      typed.often.map(([value, meaning]) => h('button', { type: 'button', class: 'often-value', title: meaning, 'aria-label': `${value}: ${meaning}`, onclick: () => { input.value = value; input.dispatchEvent(new Event('input', { bubbles: true })); } }, value))) : null;
    check();
    return wrap(argument, context, h('div', { class: 'typed' }, input, wrong, often), { id });
  },

  /**
   * An option that may be left out, left to the program (`auto`), or
   * given a value: three buttons, and a field for the value.
   */
  optional(argument, context) {
    const name = `f${++serial}`;
    const words = context.step?.inputs?.[argument.id]?.words ?? context.step?.optional_words?.[argument.long] ?? ['Not used', 'Find it out', 'Enter it'];
    const current = context.values[argument.id];
    let mode = current === undefined || current === '' ? 'off' : String(current).toLowerCase() === 'auto' ? 'auto' : 'own';
    const input = h('input', {
      type: 'text',
      spellcheck: false,
      class: 'own-value',
      'aria-label': `${labelOf(argument)}: your own value`,
      placeholder: argument.value_name ? argument.value_name.toLowerCase() : '',
      value: mode === 'own' ? current : '',
      hidden: mode !== 'own',
      oninput: () => {
        context.values[argument.id] = input.value.trim() === '' ? undefined : input.value.trim();
        context.changed();
      },
    });
    const pick = (chosen) => {
      mode = chosen;
      input.hidden = mode !== 'own';
      context.values[argument.id] = mode === 'off' ? undefined : mode === 'auto' ? 'auto' : input.value.trim() || undefined;
      if (mode === 'own') input.focus();
      context.changed();
    };
    const group = h(
      'div',
      { class: 'segments', role: 'radiogroup', id: name, 'aria-labelledby': `${name}-label` },
      [['off', words[0]], ['auto', words[1]], ['own', words[2]]].map(([value, label]) =>
        h('label', {}, h('input', { type: 'radio', name, value, checked: mode === value, onchange: () => pick(value) }), h('span', {}, label))),
    );
    const control = h('div', { class: 'optional-value', id: name }, group, input);
    group.removeAttribute('id');
    return wrap(argument, context, control);
  },

  /** One of a few values: buttons side by side, or a list when there are many. */
  choice(argument, context) {
    const choices = choicesOf(argument);
    const standard = defaultOf(argument);
    const current = () => context.values[argument.id] || standard;
    if (choices.length > 4) {
      const id = `f${++serial}`;
      const select = h(
        'select',
        {
          id,
          onchange: () => {
            context.values[argument.id] = select.value === standard ? undefined : select.value;
            context.changed();
          },
        },
        standard === null ? h('option', { value: '' }, 'not set') : null,
        choices.map((choice) => h('option', { value: choice.name, selected: choice.name === current() }, choice.name)),
      );
      return wrap(argument, context, select, { id });
    }
    const name = `f${++serial}`;
    const group = h(
      'div',
      { class: 'segments', role: 'radiogroup', id: name, 'aria-labelledby': `${name}-label` },
      choices.map((choice) => {
        const radio = h('input', {
          type: 'radio',
          name,
          value: choice.name,
          checked: choice.name === current(),
          // A choice without a default can be taken back.
          onclick: () => {
            if (standard === null && context.values[argument.id] === choice.name) {
              radio.checked = false;
              context.values[argument.id] = undefined;
            } else {
              context.values[argument.id] = choice.name === standard ? undefined : choice.name;
            }
            // Other fields may show what this choice sets for them.
            context.changed({ redraw: context.step?.usualValues?.option === argument.long });
          },
        });
        return h('label', { title: choice.help ?? null }, radio, h('span', {}, choice.name));
      }),
    );
    return wrap(argument, context, group);
  },

  switch(argument, context) {
    const id = `f${++serial}`;
    const box = h('input', {
      id,
      type: 'checkbox',
      role: 'switch',
      checked: context.values[argument.id] === true,
      onchange: () => {
        context.values[argument.id] = box.checked ? true : undefined;
        context.changed();
      },
    });
    const help = argument.help ?? '';
    const long = argument.long_help && argument.long_help.trim() !== help.trim() ? argument.long_help : null;
    return h(
      'div',
      { class: 'field switch' },
      h('label', { for: id, class: 'switch-line' }, box, h('span', { class: 'track', 'aria-hidden': 'true' }), h('span', {}, rich(firstSentence(help) || labelOf(argument)))),
      h('p', { class: 'help' }, long ? rich(long) : null, h('code', { class: 'flag' }, `--${argument.long}`)),
    );
  },
};
