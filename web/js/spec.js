// The commands of the program, as the program itself describes them
// (`immunediscover describe`), and how a filled-in form becomes a command
// line. Nothing about a particular command is written down here: what the
// page offers follows the program.

const FILE_ARGUMENTS = new Set([
  'READS', 'FASTQ', 'ALLELES', 'INDICES', 'R1', 'R2', 'TABLE', 'LEFT', 'RIGHT', 'FASTA', 'CANDIDATES', 'GENOME', 'INPUTS',
]);
const RESULT_ARGUMENTS = new Set(['OUTPUT', 'SUMMARY']);
const FILE_OPTIONS = new Set(['FASTA', 'TABLE', 'FILE', 'FASTQ']);
const NUMBERS = new Set([
  'N', 'BASES', 'SHARE', 'Q', 'E', 'COST', 'SCORE', 'RATIO', 'DIFFERENCES', 'DONORS', 'NUMBER', 'ALLELES', 'PERCENT',
]);

/** The words of a command as one name: "discover alleles". */
export const commandName = (command) => command.path.join(' ');

export function findCommand(spec, name) {
  return spec.commands.find((command) => commandName(command) === name);
}

/** The values an argument can take, where they are a fixed set. */
export function choicesOf(argument) {
  if (argument.values.length > 0) return argument.values.map((value) => ({ name: value.name, help: value.help }));
  if (argument.value_name && argument.value_name.includes('|')) {
    return argument.value_name.split('|').map((name) => ({ name, help: null }));
  }
  return [];
}

/**
 * What kind of thing an argument asks for:
 * `input` (a file to read), `result` (the name of a file to write),
 * `choice`, `optional`, `switch`, `number` or `text`.
 */
export function roleOf(argument) {
  if (argument.kind === 'flag') return 'switch';
  if (argument.kind === 'positional') {
    if (RESULT_ARGUMENTS.has(argument.value_name)) return 'result';
    if (FILE_ARGUMENTS.has(argument.value_name)) return 'input';
  } else {
    if (argument.long && argument.long.endsWith('-output')) return 'result';
    if (FILE_OPTIONS.has(argument.value_name)) return 'input';
  }
  // An option that may stand without a value: off, found out by the
  // program (`auto`), or a value of your own.
  if (argument.optional_value) return 'optional';
  if (choicesOf(argument).length > 0) return 'choice';
  if (NUMBERS.has(argument.value_name)) return 'number';
  return 'text';
}

/** The first sentence of a help text, for the line under a field. */
export function firstSentence(help) {
  if (!help) return '';
  const flat = help.replace(/\s+/g, ' ').trim();
  // A full stop ends a sentence, unless it stands in brackets ("[default: 0.1]").
  let depth = 0;
  for (let i = 0; i < flat.length; i++) {
    if (flat[i] === '(' || flat[i] === '[') depth += 1;
    else if (flat[i] === ')' || flat[i] === ']') depth = Math.max(0, depth - 1);
    else if (flat[i] === '.' && depth === 0 && (i + 1 === flat.length || flat[i + 1] === ' ')) return flat.slice(0, i + 1);
  }
  return flat;
}

/** A label for people from an option name: "min-count" gives "Min count". */
export function labelOf(argument) {
  const name = argument.long ?? argument.value_name ?? argument.id;
  const words = name.replace(/[-_]/g, ' ').toLowerCase();
  return words.charAt(0).toUpperCase() + words.slice(1);
}

const filled = (value) => (Array.isArray(value) ? value.length > 0 : value !== undefined && value !== null && String(value).trim() !== '');

/** Whether the program would take a word for an option: it begins with a minus. */
const likeAnOption = (word) => word.startsWith('-');

/**
 * The words of an option and its values. A value that begins with a
 * minus would be taken for another option: then every value is joined
 * to the option with `=`, the option once for each (`--donors=-5
 * --donors=D2`), which the program takes as the same list.
 */
export function optionWords(long, values) {
  return values.some(likeAnOption) ? values.map((value) => `--${long}=${value}`) : [`--${long}`, ...values];
}

/**
 * The command line for a command and the values of its form.
 * `values` maps argument ids to what was entered: a string, `true` for a
 * switch that is on, or a list for an argument that takes several values.
 * Returns the arguments and the labels of what is still missing.
 *
 * The values without an option come first. When one of them begins with
 * a minus, they come last instead, after `--`, from which on the program
 * takes no word for an option.
 */
export function commandLine(command, values) {
  const [given, options] = [[], []];
  const missing = [];
  const several = (value) => (Array.isArray(value) ? value : String(value).trim().split(/\s+/));
  for (const argument of command.arguments.filter((a) => a.kind === 'positional')) {
    const value = values[argument.id];
    if (!filled(value)) {
      if (argument.required) missing.push(argument);
      continue;
    }
    if (argument.many) given.push(...several(value));
    else given.push(String(value).trim());
  }
  for (const argument of command.arguments.filter((a) => a.kind !== 'positional')) {
    const value = values[argument.id];
    if (argument.kind === 'flag') {
      if (value === true) options.push(`--${argument.long}`);
    } else if (filled(value)) {
      options.push(...optionWords(argument.long, argument.many ? several(value) : [String(value).trim()]));
    }
  }
  const args = given.some(likeAnOption) ? [...command.path, ...options, '--', ...given] : [...command.path, ...given, ...options];
  return { args, missing };
}

/**
 * A command line as it would be typed in a terminal. A word with
 * anything but letters, digits and `_-+=.,:/@%` is quoted, `*` too: a
 * shell would look for files of that pattern.
 */
export function typed(args) {
  const quoted = args.map((arg) => (/^[A-Za-z0-9_\-+=.,:\/@%]+$/.test(arg) ? arg : `'${arg.replaceAll("'", "'\\''")}'`));
  return ['immunediscover', ...quoted].join(' ');
}
