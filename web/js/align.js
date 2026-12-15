// Where two sequences differ.
//
// The program lays a new sequence beside its nearest allele of the
// database and writes what differs into the column `db_differences`, by
// position in that allele: `152C>T` (another base), `160delA` or
// `160_162delACG` (bases missing), `152_153insGG` (bases added after a
// position). The column `named_after_differences` holds the same for the
// allele the nearest one is named after. Here such a cell is read, and
// the two sequences are written one above the other with gaps.

/**
 * The differences of a cell of `db_differences`, in the order of the
 * cell: `[{ kind, position, from, to }]` with `kind` one of
 * `'substitution'`, `'deletion'`, `'insertion'`. `position` is the place
 * in the reference of the changed or first missing base, counted from 1;
 * for an insertion, the place after which the bases stand. Returns null
 * for a cell that is not written as the program writes it.
 */
export function differencesOf(cell) {
  const found = [];
  for (const part of (cell ?? '').split(';')) {
    if (part === '') continue;
    let match = /^(\d+)([A-Za-z])>([A-Za-z])$/.exec(part);
    if (match) {
      found.push({ kind: 'substitution', position: Number(match[1]), from: match[2], to: match[3] });
      continue;
    }
    match = /^(\d+)(?:_(\d+))?del([A-Za-z]+)$/.exec(part);
    if (match && Number(match[2] ?? match[1]) - Number(match[1]) + 1 === match[3].length) {
      found.push({ kind: 'deletion', position: Number(match[1]), from: match[3], to: '' });
      continue;
    }
    match = /^(\d+)_(\d+)ins([A-Za-z]+)$/.exec(part);
    if (match && Number(match[2]) === Number(match[1]) + 1) {
      found.push({ kind: 'insertion', position: Number(match[1]), from: '', to: match[3] });
      continue;
    }
    return null;
  }
  return found;
}

/**
 * `reference` and the sequence that differs from it as `cell` says (a
 * cell of `db_differences`), one above the other.
 * Returns `{ reference, other, differences, distance }`: the two with `-`
 * where the other has a base more, the differences of the cell, each with
 * the `column` of the two rows where it starts and its `length` in
 * columns, and `distance`, the number of bases that differ. Returns null
 * when the cell does not fit the reference: it was written for another
 * sequence.
 */
export function laidBeside(reference, cell) {
  const listed = differencesOf(cell);
  if (!listed) return null;
  const known = reference.toUpperCase();
  let [top, bottom, at, distance] = ['', '', 0, 0];
  const differences = [];
  for (const difference of listed) {
    const upTo = difference.kind === 'insertion' ? difference.position : difference.position - 1;
    if (upTo < at || upTo > known.length) return null;
    top += known.slice(at, upTo);
    bottom += known.slice(at, upTo);
    at = upTo;
    const column = top.length;
    if (difference.kind === 'insertion') {
      top += '-'.repeat(difference.to.length);
      bottom += difference.to;
    } else {
      const length = difference.from.length;
      if (known.slice(at, at + length) !== difference.from.toUpperCase()) return null;
      top += known.slice(at, at + length);
      bottom += difference.kind === 'deletion' ? '-'.repeat(length) : difference.to;
      at += length;
    }
    const length = top.length - column;
    distance += length;
    differences.push({ ...difference, column, length });
  }
  top += known.slice(at);
  bottom += known.slice(at);
  return { reference: top, other: bottom, differences, distance };
}

/**
 * The alignment of a row of a table: `laidBeside` for the reference and
 * the cell of the row, when the reference with these differences is the
 * `sequence` of the row, as it is for every row the program writes.
 * Returns null otherwise: the cell fits the reference in the bases it
 * names, and still was written for another sequence of that name.
 */
export function alignedTo(reference, cell, sequence) {
  const alignment = laidBeside(reference, cell);
  if (!alignment || typeof sequence !== 'string') return null;
  return alignment.other.replaceAll('-', '').toUpperCase() === sequence.toUpperCase() ? alignment : null;
}

/** A difference in words: "position 152: C to T". */
export function described(difference) {
  const bases = (text) => (text.length === 1 ? text : `${text} (${text.length} bases)`);
  if (difference.kind === 'substitution') return `position ${difference.position}: ${difference.from} to ${difference.to}`;
  if (difference.kind === 'deletion') {
    const end = difference.position + difference.from.length - 1;
    return difference.from.length === 1
      ? `position ${difference.position}: ${difference.from} is missing`
      : `positions ${difference.position} to ${end}: ${bases(difference.from)} are missing`;
  }
  return `after position ${difference.position}: ${bases(difference.to)} added`;
}

/** The name of the allele a found allele is named after: "IGHV1-2*02_S5145" gives "IGHV1-2*02". */
export function namedAfter(name) {
  return name.split('_')[0];
}
