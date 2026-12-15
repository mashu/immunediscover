// What the differences of a new sequence do to the protein (protein.js):
// said of the two sequences, never of one difference alone.

import assert from 'node:assert/strict';
import { test } from 'node:test';

import { alignedTo, laidBeside } from '../js/align.js';
import { UNKNOWN, proteinCells, proteinChanges, proteinSaid } from '../js/protein.js';
import { aminoAcid } from '../js/regions.js';

// Five codons: Glu, Val, Gln, Leu, Val.
const KNOWN = 'GAGGTGCAACTGGTG';

const changesOf = (reference, cell) => proteinChanges(laidBeside(reference, cell));
const saidOf = (reference, cell) => proteinChanges(laidBeside(reference, cell)).map((change) => proteinSaid(change).text);

test('two changed bases in one codon are one change of the protein, and no stop is named that the sequence does not have', () => {
  // Bases 7 and 9 of the third codon: CAA (Gln) is TAT (Tyr) in the new sequence.
  // Read one at a time they would be TAA, a stop, and CAT, His: neither is there.
  const alignment = laidBeside(KNOWN, '7C>T;9A>T');
  assert.equal(alignment.other, 'GAGGTGTATCTGGTG');
  assert.deepEqual(proteinChanges(alignment), [
    { differences: [0, 1], codon: 3, from: ['Gln'], to: ['Tyr'], bases: ['CAA', 'TAT'], shifted: false, open: false, stop: null },
  ]);
  // One cell for the two rows of the table.
  assert.deepEqual(proteinCells(alignment), [{ rows: 2, text: 'Gln to Tyr', codons: 'CAA to TAT' }, null]);
});

test('a changed base is read in the codon of the new sequence', () => {
  // Each of the two alone does what the page used to say of both.
  assert.deepEqual(proteinCells(laidBeside(KNOWN, '7C>T')), [{ rows: 1, text: 'Gln becomes a stop', codons: 'CAA to TAA' }]);
  assert.equal(changesOf(KNOWN, '7C>T')[0].stop, 3);
  assert.deepEqual(proteinCells(laidBeside(KNOWN, '9A>T')), [{ rows: 1, text: 'Gln to His', codons: 'CAA to CAT' }]);
  // Another codon for the same amino acid.
  assert.deepEqual(proteinCells(laidBeside(KNOWN, '9A>G')), [{ rows: 1, text: 'Gln stays', codons: 'CAA to CAG' }]);
  // Two codons, two changes, each with its row.
  assert.deepEqual(proteinCells(laidBeside(KNOWN, '2A>C;14T>C')), [
    { rows: 1, text: 'Glu to Ala', codons: 'GAG to GCG' },
    { rows: 1, text: 'Val to Ala', codons: 'GTG to GCG' },
  ]);
  // A stop of the known allele that the new sequence does not have.
  assert.deepEqual(saidOf('GAGTAACAA', '5A>T'), ['the stop becomes Leu']);
  assert.deepEqual(saidOf('GAGTAACAA', '6A>G'), ['the stop stays']);
});

test('a base that is added shifts the reading frame of every difference behind it', () => {
  // One A after base 3: GAG AGT GCA GCT GGT G. The change at base 9 is
  // not "Gln stays", as it would be in the frame of the known allele.
  const alignment = laidBeside(KNOWN, '3_4insA;9A>G');
  assert.equal(alignment.other.replaceAll('-', ''), 'GAGAGTGCAGCTGGTG');
  assert.deepEqual(proteinChanges(alignment), [{
    differences: [0, 1], codon: 2, from: ['Val', 'Gln', 'Leu', 'Val'], to: ['Ser', 'Ala', 'Ala', 'Gly'],
    bases: ['GTGCAACTGGTG', 'AGTGCAGCTGGTG'], shifted: true, open: true, stop: null,
  }]);
  assert.deepEqual(proteinCells(alignment), [
    { rows: 2, text: 'shifts the reading frame from codon 2 to the end of the sequence: Val-Gln-Leu-Val becomes Ser-Ala-Ala-Gly', codons: null },
    null,
  ]);
});

test('a shifted reading frame ends where bases that are missing or added restore it', () => {
  // One A after base 3 and base 10 missing: GAG AGT GCA ATG GTG.
  // Codons 2 to 4 are read differently, the fifth is Val as before.
  const alignment = laidBeside(KNOWN, '3_4insA;10delC;14T>C');
  assert.equal(alignment.other.replaceAll('-', ''), 'GAGAGTGCAATGGCG');
  assert.deepEqual(proteinChanges(alignment), [
    { differences: [0, 1], codon: 2, from: ['Val', 'Gln', 'Leu'], to: ['Ser', 'Ala', 'Met'], bases: ['GTGCAACTG', 'AGTGCAATG'], shifted: true, open: false, stop: null },
    { differences: [2], codon: 5, from: ['Val'], to: ['Ala'], bases: ['GTG', 'GCG'], shifted: false, open: false, stop: null },
  ]);
  assert.deepEqual(proteinCells(alignment), [
    { rows: 2, text: 'shifts the reading frame from codon 2 to codon 4, after which it is restored: Val-Gln-Leu becomes Ser-Ala-Met', codons: null },
    null,
    { rows: 1, text: 'Val to Ala', codons: 'GTG to GCG' },
  ]);
});

test('a stop is named where the shifted frame of the new sequence has one', () => {
  // Met Asp Ser Phe; with a C after base 3: ATG CGA TAG CTT C.
  const alignment = laidBeside('ATGGATAGCTTC', '3_4insC');
  assert.equal(alignment.other.replaceAll('-', ''), 'ATGCGATAGCTTC');
  assert.deepEqual(proteinChanges(alignment), [{
    differences: [0], codon: 2, from: ['Asp', 'Ser', 'Phe'], to: ['Arg', 'stop', 'Leu'],
    bases: ['GATAGCTTC', 'CGATAGCTTC'], shifted: true, open: true, stop: 3,
  }]);
  assert.deepEqual(saidOf('ATGGATAGCTTC', '3_4insC'), [
    'shifts the reading frame from codon 2 to the end of the sequence: Asp-Ser-Phe becomes Arg-stop-Leu; codon 3 of the new sequence is a stop',
  ]);
  // The same bases read in the frame of the known allele have no stop, and none is named.
  assert.deepEqual(saidOf('ATGGATAGCTTC', '4G>C'), ['Asp to His']);
});

test('bases added or missing in threes add or remove amino acids, and shift nothing', () => {
  // A whole codon missing.
  assert.deepEqual(changesOf(KNOWN, '4_6delGTG'), [
    { differences: [0], codon: 2, from: ['Val'], to: [], bases: ['GTG', ''], shifted: false, open: false, stop: null },
  ]);
  assert.deepEqual(saidOf(KNOWN, '4_6delGTG'), ['Val is missing']);
  assert.deepEqual(saidOf(KNOWN, '4_9delGTGCAA'), ['Val-Gln are missing']);
  // Three bases missing across two codons: GTG CAA is GAA.
  assert.deepEqual(changesOf(KNOWN, '5_7delTGC'), [
    { differences: [0], codon: 2, from: ['Val', 'Gln'], to: ['Glu'], bases: ['GTGCAA', 'GAA'], shifted: false, open: false, stop: null },
  ]);
  assert.deepEqual(saidOf(KNOWN, '5_7delTGC'), ['Val-Gln becomes Glu (one amino acid fewer)']);
  // Three bases added within a codon: GTG is GTT TTG.
  assert.deepEqual(saidOf(KNOWN, '4_5insTTT'), ['Val becomes Val-Leu (one amino acid more)']);
  // A codon added between two codons, before the first, and after the last.
  assert.deepEqual(changesOf(KNOWN, '3_4insTTT'), [
    { differences: [0], codon: 2, from: [], to: ['Phe'], bases: ['', 'TTT'], shifted: false, open: false, stop: null },
  ]);
  assert.deepEqual(saidOf(KNOWN, '3_4insTTT'), ['Phe is added after codon 1']);
  assert.deepEqual(saidOf(KNOWN, '0_1insTTTCCC'), ['Phe-Pro are added before codon 1']);
  assert.deepEqual(saidOf(KNOWN, '15_16insTTT'), ['Phe is added after codon 5']);
  assert.deepEqual(saidOf(KNOWN, '3_4insTAA'), ['a stop is added after codon 1']);
  assert.equal(changesOf(KNOWN, '3_4insTAA')[0].stop, 2);
  // A codon added, and a base changed in the codon behind it, are two changes.
  assert.deepEqual(saidOf(KNOWN, '3_4insTTT;5T>C'), ['Phe is added after codon 1', 'Val to Ala']);
  // More amino acids than can be read at a glance are counted.
  const long = 'GAG' + 'GTGCAACTG'.repeat(4);
  assert.deepEqual(saidOf(long, `4_30del${long.slice(3, 30)}`), ['9 amino acids are missing']);
});

test('the last bases of an allele, which are no whole codon, change no amino acid', () => {
  // Sixteen bases: five codons and one base.
  assert.deepEqual(changesOf(`${KNOWN}A`, '16A>C'), [
    { differences: [0], codon: 6, from: [], to: [], bases: ['A', 'C'], shifted: false, open: false, stop: null },
  ]);
  assert.deepEqual(saidOf(`${KNOWN}A`, '16A>C'), ['changes no amino acid: it lies in the last bases, which are no whole codon']);
  // The last base missing: the fifth codon is not whole any more, and no base is read in another frame.
  assert.deepEqual(changesOf(KNOWN, '15delG'), [
    { differences: [0], codon: 5, from: ['Val'], to: [], bases: ['GTG', 'GT'], shifted: false, open: false, stop: null },
  ]);
  assert.deepEqual(saidOf(KNOWN, '15delG'), ['Val is missing']);
  // Two bases added behind the last base make a whole codon of it: ATT.
  assert.deepEqual(saidOf(`${KNOWN}A`, '16_17insTT'), ['Ile is added after codon 5']);
  // A base missing before the last codon shifts the frame to the end: GAG GTG CAA CTG TG.
  assert.deepEqual(saidOf(KNOWN, '13delG'), ['shifts the reading frame from codon 5 to the end of the sequence: Val becomes no amino acid']);
});

test('a codon with a letter that is no single base has no amino acid the page could name', () => {
  assert.deepEqual(proteinCells(laidBeside('GAGNTGCAA', '5T>C')), [
    { rows: 1, text: 'is not told: the codon has a letter that is no single base', codons: 'NTG to NCG' },
  ]);
  // With an A after base 3: GAG ANT GCA A.
  assert.deepEqual(changesOf('GAGNTGCAA', '3_4insA')[0].to, [UNKNOWN, 'Ala']);
});

// The standard genetic code as it is printed in every table of it: the
// amino acids of TTT, TTC, TTA, TTG, TCT, ... with the bases in the
// order T, C, A, G, one letter each, `*` for a stop.
const STANDARD = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
const THREE_LETTERS = {
  A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile',
  L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'stop',
};
const standard = (codon) => {
  const at = [...codon].map((base) => 'TCAG'.indexOf(base));
  return at.includes(-1) ? null : THREE_LETTERS[STANDARD[16 * at[0] + 4 * at[1] + at[2]]];
};
const proteinOf = (bases) => {
  const acids = [];
  for (let at = 0; at + 3 <= bases.length; at += 3) acids.push(standard(bases.slice(at, at + 3)));
  return acids;
};

test('every codon has the amino acid of the standard genetic code', () => {
  let codons = 0;
  for (const first of 'TCAG') {
    for (const second of 'TCAG') {
      for (const third of 'TCAG') {
        const codon = first + second + third;
        assert.equal(aminoAcid(codon), standard(codon), codon);
        assert.equal(aminoAcid(codon.toLowerCase()), standard(codon), codon);
        codons += 1;
      }
    }
  }
  assert.equal(codons, 64);
  assert.equal(aminoAcid('ATG'), 'Met');
  assert.equal(aminoAcid('TGG'), 'Trp');
  assert.deepEqual(['TAA', 'TAG', 'TGA'].map(aminoAcid), ['stop', 'stop', 'stop']);
  assert.equal(aminoAcid('ANG'), null);
  assert.equal(aminoAcid('AT'), null);
});

// Numbers that look drawn at random and are the same in every run.
function drawer(seed) {
  let state = seed >>> 0;
  return (below) => {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
    return Math.floor((state / 4294967296) * below);
  };
}

/**
 * A known sequence and a new one made from it by changes at places drawn
 * at random: the cell as the program writes it, the new sequence, and
 * which base of the known one became which base of the new one.
 */
function drawn(draw, kinds) {
  const bases = 'ACGT';
  const some = (count) => Array.from({ length: count }, () => bases[draw(4)]).join('');
  const reference = some(6 + draw(40));
  const [parts, pairs] = [[], []];
  let carried = '';
  let at = 0;
  while (at < reference.length) {
    const kind = draw(6) === 0 ? kinds[draw(kinds.length)] : 'same';
    if (kind === 'substitution') {
      const to = bases[(bases.indexOf(reference[at]) + 1 + draw(3)) % 4];
      parts.push(`${at + 1}${reference[at]}>${to}`);
      pairs.push([at, carried.length]);
      carried += to;
      at += 1;
    } else if (kind === 'deletion') {
      const length = Math.min(1 + draw(4), reference.length - at);
      parts.push(length === 1 ? `${at + 1}del${reference[at]}` : `${at + 1}_${at + length}del${reference.slice(at, at + length)}`);
      at += length;
    } else {
      if (kind === 'insertion') {
        const added = some(1 + draw(4));
        parts.push(`${at}_${at + 1}ins${added}`);
        carried += added;
      }
      pairs.push([at, carried.length]);
      carried += reference[at];
      at += 1;
    }
  }
  return { reference, cell: parts.join(';'), carried, pairs };
}

test('the changes, made in the amino acids of the known allele, give the amino acids of the new sequence', () => {
  const draw = drawer(20261214);
  let [cases, shifts, restored, joined] = [0, 0, 0, 0];
  for (let round = 0; round < 4000; round += 1) {
    const onlyBases = round % 4 === 0;
    const { reference, cell, carried, pairs } = drawn(draw, onlyBases ? ['substitution'] : ['substitution', 'deletion', 'insertion']);
    const alignment = alignedTo(reference, cell, carried);
    assert.ok(alignment, `${reference} ${cell}`);
    const changes = proteinChanges(alignment);
    const about = `${reference} with ${cell}: ${JSON.stringify(changes)}`;
    // Every difference belongs to one change, in the order of the cell.
    assert.deepEqual(changes.flatMap((change) => change.differences), alignment.differences.map((_, index) => index), about);

    // The amino acids of the two sequences, read apart from the page, each from its first base.
    const [before, after] = [proteinOf(reference), proteinOf(carried)];
    const made = [];
    let [next, basesMore] = [0, 0];
    changes.forEach((change, index) => {
      const first = 3 * (change.codon - 1);
      const firstNew = first + basesMore;
      assert.ok(change.codon - 1 >= next, about);
      made.push(...before.slice(next, change.codon - 1), ...change.to);
      next = change.codon - 1 + change.from.length;
      assert.deepEqual(change.from, proteinOf(reference.slice(first, first + change.bases[0].length)), about);
      assert.equal(reference.slice(first, first + change.bases[0].length), change.bases[0], about);
      assert.equal(carried.slice(firstNew, firstNew + change.bases[1].length), change.bases[1], about);
      // A stop is named where the new sequence has one, and nowhere else.
      const stop = change.to.indexOf('stop');
      assert.equal(change.stop, stop < 0 ? null : firstNew / 3 + 1 + stop, about);
      if (change.stop !== null) assert.equal(after[change.stop - 1], 'stop', about);
      // The frame shifts where a base of both sequences is read at another place of its codon.
      const inside = pairs.filter(([known]) => known >= first && known < first + change.bases[0].length);
      const shifted = inside.some(([known, carriedAt]) => (known - carriedAt) % 3 !== 0);
      assert.equal(change.shifted, shifted, about);
      const last = index === changes.length - 1 && first + change.bases[0].length === reference.length;
      assert.equal(change.open, last && shifted && (reference.length - carried.length) % 3 !== 0, about);
      // Changed bases alone never reach beyond their codon.
      if (onlyBases) {
        assert.ok(change.from.length <= 1 && change.to.length === change.from.length && !change.shifted, about);
        for (const at of change.differences) assert.equal(Math.ceil(alignment.differences[at].position / 3), change.codon, about);
      }
      basesMore += change.bases[1].length - change.bases[0].length;
      shifts += change.open ? 1 : 0;
      restored += change.shifted && !change.open ? 1 : 0;
      joined += change.differences.length > 1 ? 1 : 0;
      // And all of it can be said.
      assert.equal(typeof proteinSaid(change).text, 'string', about);
    });
    // Outside the changes no base is read in another frame.
    const covered = (known) => changes.some((change) => known >= 3 * (change.codon - 1) && known < 3 * (change.codon - 1) + change.bases[0].length);
    for (const [known, carriedAt] of pairs) if (!covered(known)) assert.ok((known - carriedAt) % 3 === 0, about);
    made.push(...before.slice(next));
    assert.deepEqual(made, after, about);
    cases += 1;
  }
  // The cases drawn hold what the test is about.
  assert.equal(cases, 4000);
  assert.ok(shifts > 300 && restored > 100 && joined > 500, `${shifts} ${restored} ${joined}`);
});

test('an alignment is drawn only when it leads to the sequence of its row', () => {
  // The cell fits both known sequences in the base it names; only the first leads to the sequence of the row.
  assert.equal(alignedTo('ACGTACGTAC', '2C>G', 'AGGTACGTAC').other, 'AGGTACGTAC');
  assert.equal(laidBeside('ACGTACGTAA', '2C>G').other, 'AGGTACGTAA');
  assert.equal(alignedTo('ACGTACGTAA', '2C>G', 'AGGTACGTAC'), null);
  // Gaps are no bases, and the case of the letters does not matter.
  assert.equal(alignedTo('ACGTACGTAC', '5delA;7_8insTT', 'acgtcgttTAC').other, 'ACGT-CGTTTAC');
  // A cell that does not fit, and a row without a sequence.
  assert.equal(alignedTo('ACGTACGTAC', '5C>T', 'ACGTTCGTAC'), null);
  assert.equal(alignedTo('ACGTACGTAC', '', undefined), null);
  assert.equal(alignedTo('ACGTACGTAC', '', 'ACGTACGTAC').distance, 0);
});
