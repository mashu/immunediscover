// Where two sequences differ.
//
// A new sequence is laid beside an allele of the database so that as few
// positions as possible differ (substitutions, insertions and deletions
// count one each, as in `db_distance`). What comes out is the two
// sequences with gaps, and the list of differences by position in the
// allele of the database.

/**
 * Align `reference` and `other` end to end.
 * Returns `{ reference, other, differences, distance }`: the two with `-`
 * where the other has a base more, and for every difference
 * `{ position, kind, from, to }`. `position` counts the bases of the
 * reference from 1; an insertion stands after that position.
 */
export function align(reference, other) {
  const a = reference.toUpperCase();
  const b = other.toUpperCase();
  const width = b.length + 1;
  const cost = new Uint32Array((a.length + 1) * width);
  for (let j = 0; j <= b.length; j++) cost[j] = j;
  for (let i = 1; i <= a.length; i++) {
    cost[i * width] = i;
    for (let j = 1; j <= b.length; j++) {
      const same = a[i - 1] === b[j - 1] ? 0 : 1;
      cost[i * width + j] = Math.min(
        cost[(i - 1) * width + j - 1] + same,
        cost[(i - 1) * width + j] + 1,
        cost[i * width + j - 1] + 1,
      );
    }
  }

  // Back from the end; where two ways cost the same, a substitution
  // before a gap, so that single changes read as single changes.
  let i = a.length;
  let j = b.length;
  const top = [];
  const bottom = [];
  while (i > 0 || j > 0) {
    const here = cost[i * width + j];
    if (i > 0 && j > 0 && here === cost[(i - 1) * width + j - 1] + (a[i - 1] === b[j - 1] ? 0 : 1)) {
      top.push(a[--i]);
      bottom.push(b[--j]);
    } else if (i > 0 && here === cost[(i - 1) * width + j] + 1) {
      top.push(a[--i]);
      bottom.push('-');
    } else {
      top.push('-');
      bottom.push(b[--j]);
    }
  }
  top.reverse();
  bottom.reverse();

  const differences = [];
  let position = 0;
  for (let column = 0; column < top.length; column++) {
    if (top[column] !== '-') position += 1;
    if (top[column] === bottom[column]) continue;
    const kind = top[column] === '-' ? 'insertion' : bottom[column] === '-' ? 'deletion' : 'substitution';
    const last = differences[differences.length - 1];
    // Neighbouring gaps are one insertion or deletion of several bases.
    if (last && last.kind === kind && kind !== 'substitution' && last.column + last.length === column) {
      last.length += 1;
      if (kind === 'insertion') last.to += bottom[column];
      else last.from += top[column];
      continue;
    }
    differences.push({
      position: kind === 'insertion' ? position : position,
      kind,
      from: kind === 'insertion' ? '' : top[column],
      to: kind === 'deletion' ? '' : bottom[column],
      column,
      length: 1,
    });
  }
  return { reference: top.join(''), other: bottom.join(''), differences, distance: cost[a.length * width + b.length] };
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

/** The name of an allele without the `_S` and digits of one that was found: "IGHV1-2*01_S5145" gives "IGHV1-2*01". */
export function withoutFoundSuffix(name) {
  return name.replace(/_S\d+$/, '');
}
