// What a step shows when it has run: a summary with charts, the tables it
// wrote, and the messages of the program.

import { absorbedOf, absorbedView } from './absorbedview.js';
import { DOTS_UP_TO, bars, columns, legend, median, spread } from './charts.js';
import { chimeraSummary } from './chimeraview.js';
import { mergeSummary } from './mergeview.js';
import { differencesOf } from './differences.js';
import { foundOf, modelOf } from './dmodel.js';
import { dModelView } from './dmodelview.js';
import { h, fill, rich, tip } from './dom.js';
import { includedHead, rowTick } from './excludedview.js';
import { differencesInWords, isAsNearElsewhere, isUnchanged, sequencesOf } from './genomeplaces.js';
import { haplotypesView } from './haplotypesview.js';
import { isNew, totals } from './platemodel.js';
import { BESIDE } from './runs.js';
import { readIndex } from './bgzf.js';
import { TableRefused, notRead, numberOf, numericColumns, readTable, records, rowsFrom, shortened, sizeOf, textOf, withThousands } from './tables.js';
import { onePerDonor } from './alleletable.js';
import { COLUMN_MEANING } from './columns.js';
import { explained as explain, th } from './explain.js';

/** A figure of a summary; `meaning` says how it was counted. */
const figure = (name, value, note, meaning) => h('div', {}, explain(h('dt', {}, name), meaning), h('dd', {}, value), note ? h('p', {}, note) : null);

/** Summary of demultiplexing: how the reads are spread over the wells. */
/**
 * What a run found out about the array index of the plate, from the
 * table it wrote: `{ used, share, others }`, or null when it did not look.
 */
export function arrayIndexOf(table) {
  const rows = table ? records(table, ['file', 'array_index', 'reads', 'share', 'used']) : [];
  if (rows.length === 0) return null;
  // With several files of reads the step looked at each: one entry per file.
  const files = [...new Set(rows.map((row) => row.file))];
  const ofFile = (file) => {
    const own = rows.filter((row) => row.file === file);
    const used = own.find((row) => row.used === 'yes') ?? own[0];
    return {
      file: file ?? null,
      used: used.array_index,
      share: numberOf(used.share),
      others: own.filter((row) => row !== used && (numberOf(row.reads) ?? 0) > 0).map((row) => ({ index: row.array_index, share: numberOf(row.share) })),
    };
  };
  const [first, ...more] = files.map(ofFile);
  return { ...first, more };
}

function readsSummary(model, found = null) {
  const array = arrayIndexOf(found);
  const percent = (share) => `${share === null ? '' : (100 * share).toFixed(share >= 0.0995 ? 0 : 1)} %`;
  const arrayFigure = array === null ? null : figure(
    'Array index',
    array.more.some((other) => other.used !== array.used) ? 'differs by file' : array.used === 'none' ? 'none' : array.used,
    array.more.length > 0 ? [array, ...array.more].map((one) => `${one.file}: ${one.used === 'none' ? 'none' : one.used} (${percent(one.share)} of its sampled reads)`).join('; ') : [
      array.used === 'none' ? `${percent(array.share)} of the sampled reads start with the forward index of a well` : `found out from the reads: ${percent(array.share)} of the sampled reads have it`,
      array.others.length > 0 ? `also seen: ${array.others.slice(0, 4).map((other) => `${other.index === 'none' ? 'no array index' : other.index} ${percent(other.share)}`).join(', ')}` : null,
    ].filter(Boolean).join('; '),
    'Some libraries carry a further index before the forward index of the well: the array index. The step looked at a sample of the reads to find out whether they have one, and used the most common. Reads with another array index are not given to a donor. To set it yourself, choose “Enter its sequence” or “No array index” in the form.');
  const plate = totals(model);
  const wells = [...model.wells.values()].filter((well) => well.reads !== undefined);
  if (wells.length === 0) return null;
  const low = new Set(plate.low.map((well) => well.well));
  const sorted = [...wells].sort((a, b) => b.reads - a.reads);
  return h('div', { class: 'summary' },
    h('dl', { class: 'figures large' },
      figure('Reads given to donors', withThousands(plate.reads), null, 'Reads that carry the two indices of a well of the sheet and are long enough. What became of the other reads stands in the messages.'),
      figure('Wells with reads', `${wells.length - plate.empty} of ${wells.length}`, null, 'Wells of the index sheet that were given at least one read.'),
      figure('Usual reads per well', plate.typical === null ? 'none' : withThousands(plate.typical), 'the median', 'Half of the wells with reads have more reads than this, half have fewer. Wells are held against this number, not against the mean, so that a few very large wells do not shift it.'),
      figure('Wells with few reads', String(plate.low.length), plate.low.length > 0 ? plate.low.map((well) => well.place.name).join(', ') : null, 'Wells with less than a tenth of the usual number of reads. They probably failed: alleles are missed in them, and what is found rests on few reads.'),
      arrayFigure),
    h('figure', { class: 'chart-block' },
      h('figcaption', {}, h('div', {}, h('h3', {}, 'Reads per well')), h('p', {}, 'Wells from most to fewest reads. A well with less than a tenth of the usual number probably failed; its results will be weak.')),
      columns(sorted.map((well) => ({ label: `${well.place.name}  ${well.donor ?? ''}`, value: well.reads, flagged: low.has(well.well) })), { unit: 'reads', flagNote: 'Few reads: the well probably failed' })));
}

/** Summary of a table of alleles per donor. */
function allelesSummary(table, { withNew, known = { alleles: null, why: null }, regions = null, absorbed = new Map(), exclusion = null }) {
  const rows = onePerDonor(records(table, ['well', 'donor', 'gene', 'allele_name', 'nearest_allele', 'sequence', 'db_distance', 'db_differences', 'named_after_differences', 'flank_index', 'count', 'absorbed_reads', 'relation']));
  if (rows.length === 0) return h('p', { class: 'empty' }, 'The table has no rows: nothing passed the thresholds.');
  const alleles = new Map();
  for (const row of rows) {
    let allele = alleles.get(row.allele_name);
    if (!allele) {
      allele = { name: row.allele_name, gene: row.gene, isNew: isNew(row), nearest: row.nearest_allele, sequence: row.sequence, distance: numberOf(row.db_distance), differences: row.db_differences, namedAfterDifferences: row.named_after_differences, carriers: new Set(), reads: [], exact: 0, relations: new Map(), rows: [] };
      alleles.set(row.allele_name, allele);
    }
    // The relation is judged in every donor on its own.
    if (row.relation) allele.relations.set(row.relation, (allele.relations.get(row.relation) ?? 0) + 1);
    allele.carriers.add(row.donor);
    allele.rows.push(row);
    allele.reads.push({ label: row.donor, value: numberOf(row.count) ?? 0 });
    allele.exact += (numberOf(row.count) ?? 0) - (numberOf(row.absorbed_reads) ?? 0);
  }
  const donors = new Set(rows.map((row) => row.donor)).size;
  const list = [...alleles.values()].sort((a, b) => a.gene.localeCompare(b.gene, 'en', { numeric: true }) || a.name.localeCompare(b.name, 'en', { numeric: true }));
  const fresh = list.filter((allele) => allele.isNew);
  // Reads of a sequence in the donors that carry it: the median, and from
  // the lowest to the highest when they differ.
  const readsOf = (allele) => {
    const values = allele.reads.map((item) => item.value);
    const middle = median(values);
    const [low, high] = [Math.min(...values), Math.max(...values)];
    return h('span', { class: 'reads-range' },
      h('strong', {}, Number.isInteger(middle) ? withThousands(middle) : middle.toFixed(1)),
      low === high ? null : h('span', {}, `${withThousands(low)} to ${withThousands(high)}`));
  };
  // One scale for the reads of every row, so that rows and tables compare.
  const mostReads = Math.max(1, ...list.flatMap((allele) => allele.reads.map((item) => item.value)));
  const howReadsAreDrawn = `For up to ${DOTS_UP_TO} donors a dot each; for more, a box over the middle half of the donors with lines out to the lowest and the highest. The tick is the median.`;
  const shortName = (allele) => (allele.name.startsWith(`${allele.gene}*`) ? allele.name.slice(allele.gene.length) : allele.name);

  // A tick in every row: unticked, the allele is excluded from what the step passes on.
  // Above them one tick for all the rows of the table.
  const headFor = (alleles) => includedHead(exclusion, 'alleles', alleles.map((allele) => allele.name));
  const includedCell = (allele) => (exclusion ? h('td', { class: 'tick-cell' }, rowTick(exclusion, 'alleles', allele.name)) : null);
  const outClass = (allele) => (exclusion?.isOut('alleles', allele.name) ? 'out' : null);

  // Every allele: how many donors carry it, and how many reads it has in them.
  let gene = null;
  const everyAllele = h('figure', { class: 'chart-block' },
    h('figcaption', {},
      h('div', {}, h('h3', {}, 'Every allele: its donors and its reads'), fresh.length > 0 ? legend([{ series: 'known', label: 'In the database' }, { series: 'new', label: 'Not in the database' }]) : null),
      h('p', {}, `Reads are counted per donor that carries the allele: the median, the lowest and the highest. ${howReadsAreDrawn}`)),
    h('div', { class: 'table-scroll' }, h('table', { class: 'data alleles' },
      h('thead', {}, h('tr', {}, th('Allele', MEANING.allele), th('Donors', MEANING.donors, { class: 'n' }), th(`of ${donors}`, `The donors that carry the allele as a share of the ${donors} donors with any allele in this table.`), th('Reads in a donor', MEANING.reads, { class: 'n' }), th('Every donor', MEANING.everyDonor), headFor(list))),
      h('tbody', {}, list.flatMap((allele) => {
        const series = allele.isNew ? 'new' : 'known';
        const row = h('tr', { class: outClass(allele) },
          h('td', {}, h('span', { class: 'allele', title: allele.name }, shortName(allele)), allele.isNew ? h('span', { class: 'tag-new' }, h('i', { 'aria-hidden': 'true' }), 'new') : null),
          h('td', { class: 'n' }, allele.carriers.size),
          h('td', { class: 'share-cell' }, h('span', { class: 'bar-track' }, h('i', { class: `bar series-${series}`, style: `width:${(100 * allele.carriers.size) / donors}%` }))),
          h('td', { class: 'n' }, readsOf(allele)),
          h('td', { class: 'spread-cell' }, spread(allele.reads, { unit: 'reads', highest: mostReads, series })),
          includedCell(allele));
        if (allele.gene === gene) return [row];
        gene = allele.gene;
        return [h('tr', { class: 'gene-row' }, h('th', { colspan: exclusion ? 6 : 5, scope: 'rowgroup' }, gene)), row];
      })))));

  const columns = exclusion ? 8 : 7;
  const explained = h('tr', { class: 'explain-row', hidden: true }, h('td', { colspan: columns }, relationExplained()));
  const newTable = fresh.length === 0 ? null : h('figure', { class: 'chart-block' },
    h('figcaption', {}, h('div', {}, h('h3', {}, 'Sequences that are not in the database')), h('p', {}, 'Candidates for new alleles. One carried by several donors, with as many reads as the known alleles beside it, is the more convincing. Reads are counted per donor that carries the sequence: the median, the lowest and the highest. Select a name to see where the sequence differs from the database.')),
    h('div', { class: 'table-scroll' }, h('table', { class: 'data' },
      h('thead', {}, h('tr', {}, th('Name', MEANING.newName), th('Nearest known allele', MEANING.nearest), th('Differences', MEANING.differences, { class: 'n' }), th('Donors', MEANING.donors, { class: 'n' }), th('Reads in a donor', MEANING.reads, { class: 'n' }), th('Every donor', MEANING.everyDonor),
        h('th', { class: 'with-chip' }, 'Relation', h('button', {
          type: 'button', class: 'chip', 'aria-expanded': 'false', 'aria-label': 'What the relation means',
          onclick: (event) => {
            explained.hidden = !explained.hidden;
            event.currentTarget.setAttribute('aria-expanded', String(!explained.hidden));
          },
        }, '?')), headFor(fresh))),
      h('tbody', {}, explained, fresh.sort((a, b) => b.carriers.size - a.carriers.size).flatMap((allele) => {
        const detail = h('tr', { class: 'detail-row', hidden: true }, h('td', { colspan: columns }));
        const opener = h('button', {
          type: 'button', class: 'opener', 'aria-expanded': 'false', title: 'Show where it differs from the database',
          onclick: () => {
            detail.hidden = !detail.hidden;
            opener.setAttribute('aria-expanded', String(!detail.hidden));
            // Worked out when asked for.
            if (!detail.hidden && !detail.firstChild.hasChildNodes()) {
              fill(detail.firstChild, differencesOf(allele, { known, regions }), absorbedView(allele, absorbed.get(allele.sequence), allele.exact));
            }
          },
        }, h('i', { class: 'chevron', 'aria-hidden': 'true' }), h('span', { class: 'tag-new' }, h('i', { 'aria-hidden': 'true' })), allele.name);
        return [h('tr', { class: outClass(allele) },
          h('td', {}, opener),
          h('td', {}, allele.nearest ?? ''),
          h('td', { class: 'n' }, allele.distance ?? ''),
          h('td', { class: 'n' }, allele.carriers.size),
          h('td', { class: 'n' }, readsOf(allele)),
          h('td', { class: 'spread-cell' }, spread(allele.reads, { unit: 'reads', highest: mostReads, series: 'new' })),
          h('td', {}, relationsOf(allele)), includedCell(allele)), detail];
      })))));

  return h('div', { class: 'summary' },
    h('dl', { class: 'figures large' },
      figure('Donors with alleles', withThousands(donors), null, 'Donors with at least one row in the table: at least one sequence passed the thresholds of the step.'),
      figure('Genes', withThousands(new Set(list.map((a) => a.gene)).size), null, 'Genes with an allele in at least one donor. The gene is the part of an allele name before the star: IGHV1-69 in IGHV1-69*01.'),
      figure('Known alleles found', withThousands(list.length - fresh.length), null, 'Different alleles of the database that are reported in at least one donor.'),
      withNew ? figure('New sequences', withThousands(fresh.length), fresh.length > 0 ? `in ${new Set(fresh.flatMap((a) => [...a.carriers])).size} donors` : null, 'Different sequences that are reported and are not in the database, whatever their names: candidates for new alleles.') : null),
    newTable,
    everyAllele);
}

/** What the columns of the tables of alleles hold. */
const MEANING = {
  allele: 'The alleles of a gene under its name; only the part after the star is written. An orange dot marks a sequence that is not in the database.',
  donors: 'Donors in which the sequence is reported: it passed the thresholds of the step there.',
  reads: 'Reads that show the sequence in a donor that carries it. In bold the median over those donors, after it the lowest and the highest.',
  everyDonor: 'The reads in every donor that carries it, on one scale for the whole page. Up to 12 donors are a dot each; more are drawn as a box over the middle half with lines to the lowest and the highest. The tick is the median.',
  newName: 'The name the program gives a sequence that is not in the database: its nearest known allele, then _S and four digits worked out from the sequence. The same sequence gets the same name in every run.',
  nearest: 'The allele of the database with the fewest differences from the sequence.',
  differences: 'Bases that differ from the nearest known allele: changed, missing or added.',
};

/** What each value of `relation` says, in the words of the guide. */
const RELATIONS = {
  'top of gene': 'No other sequence of the gene has more reads in the donor. It cannot be an error copied from a stronger sequence. An allele usually stands here in donors that carry it on both chromosomes, or as the stronger of two.',
  '1 difference': 'A sequence of the same gene with more reads in the donor is one difference away. An error made while copying or reading that sequence looks like this; so does a second allele beside a stronger one.',
  '2 differences': 'A sequence of the same gene with more reads in the donor is two differences away. Errors this far from their source are rarer than single ones; a second allele beside a stronger one looks the same.',
  '3 differences': 'A sequence of the same gene with more reads in the donor is three differences away. Errors this far from their source are rare; a second allele beside a stronger one looks the same.',
  '4+ differences': 'The nearest sequence of the gene with more reads in the donor is four or more differences away: too far to be a simple error of it.',
  'join of two': 'Starts like one sequence of the gene with more reads in the donor and ends like another, base for base. A chimera made while the DNA was copied looks like this, and so does an allele that combines the bases of two others. The step “Chimeras” says which of the two it is.',
};

/** The explanation behind the question mark of the relation column. */
function relationExplained() {
  return h('div', { class: 'explain' },
    h('p', {}, 'The relation is worked out in every donor on its own: how the sequence stands beside the other sequences of the same gene there. It says which kind of error the sequence could be, not that it is one. How unlikely an error is, given the reads, is the column ', h('code', {}, 'evidence'), ' of the result table (under Tables); ', h('a', { href: 'https://mashu.github.io/immunediscover/evidence/', target: '_blank', rel: 'noopener' }, 'the guide explains how it is worked out'), '.'),
    h('dl', {}, Object.entries(RELATIONS).map(([name, meaning]) => h('div', {}, h('dt', {}, name), h('dd', {}, meaning)))),
    h('p', {}, 'The number after a relation is the number of donors in which the sequence stands that way.'));
}

/** The relations of a sequence over its donors, the most frequent first. */
function relationsOf(allele) {
  const sorted = [...allele.relations].sort((a, b) => b[1] - a[1]);
  if (sorted.length === 0) return '';
  return h('span', { class: 'relations' }, sorted.map(([name, donors]) =>
    tip.on(h('span', { class: 'relation', tabindex: 0 }, name, h('small', {}, String(donors))), () => [
      h('strong', {}, `${name}, in ${donors} donor${donors === 1 ? '' : 's'}`),
      h('span', {}, RELATIONS[name] ?? ''),
    ])));
}

/**
 * The share of heterozygous genes among the pairs of donor and gene of a
 * table of genotypes, `counts` of every kind of call, in words:
 * `{ share, of }`. The pairs with too few reads to tell (`undecided`) are
 * among all pairs. Two alleles that are seen settle a pair on any number
 * of reads, and one that is not seen does so only on many: of the
 * settled pairs alone too many would be heterozygous.
 */
export function heterozygousShare(counts) {
  const all = [...counts.values()].reduce((sum, count) => sum + count, 0);
  const share = `${Math.round((100 * (counts.get('heterozygous') ?? 0)) / all)}%`;
  return (counts.get('undecided') ?? 0) > 0
    ? { share: `${share} or more`, of: 'of all donor and gene pairs, the undecided among them' }
    : { share, of: 'of all donor and gene pairs' };
}

/** Summary of the genotypes: per gene, how many donors carry one allele or two, or cannot be told. */
function genotypeSummary(table) {
  const rows = records(table, ['donor', 'gene', 'genotype']);
  if (rows.length === 0) return h('p', { class: 'empty' }, 'The table has no rows.');
  const genes = new Map();
  const kinds = new Map();
  for (const row of rows) {
    if (!genes.has(row.gene)) genes.set(row.gene, new Map());
    const counts = genes.get(row.gene);
    counts.set(row.genotype, (counts.get(row.genotype) ?? 0) + 1);
    kinds.set(row.genotype, (kinds.get(row.genotype) ?? 0) + 1);
  }
  const series = { homozygous: 'known', heterozygous: 'third', undecided: 'open' };
  const order = ['homozygous', 'heterozygous', ...[...kinds.keys()].filter((kind) => !(kind in series)), 'undecided'];
  const undecided = kinds.get('undecided') ?? 0;
  const heterozygous = heterozygousShare(kinds);
  const donors = new Set(rows.map((row) => row.donor)).size;
  return h('div', { class: 'summary' },
    h('dl', { class: 'figures large' },
      figure('Donors', withThousands(donors), null, 'Donors with a genotype for at least one gene.'),
      figure('Genes', withThousands(genes.size), null, 'Genes with a genotype in at least one donor.'),
      figure('Heterozygous', heterozygous.share, heterozygous.of, 'Of every gene in every donor: the share in which two different alleles were found. With one allele the gene is called homozygous; the second copy may also be missing or not amplified.'),
      undecided > 0 ? figure('Undecided', withThousands(undecided), `of ${withThousands(rows.length)} donor and gene pairs`, 'Donors in whom one allele of the gene was found, on so few reads that a second one could easily have been missed. They are not called homozygous, and some of them may be heterozygous. More reads of the donor would tell.') : null),
    h('figure', { class: 'chart-block' },
      h('figcaption', {}, h('div', {}, h('h3', {}, 'Genotypes per gene'), legend(order.filter((kind) => kinds.has(kind)).map((kind) => ({ series: series[kind] ?? 'other', label: kind.charAt(0).toUpperCase() + kind.slice(1) }))))),
      h('div', { class: 'tall-scroll' }, bars([...genes].sort(([a], [b]) => a.localeCompare(b, 'en', { numeric: true })).map(([gene, counts]) => ({
        label: gene,
        segments: order.filter((kind) => counts.has(kind)).map((kind) => ({ series: series[kind] ?? 'other', value: counts.get(kind), label: kind })),
      })), { unit: 'donors', highest: donors }))));
}

/** A position on a record, in millions of bases: "106.12 Mb". */
const megabases = (position) => `${(position / 1e6).toFixed(2)} Mb`;

/**
 * Summary of the sequences located on a genome: how many lie on which
 * chromosome, where along each record, and a table of the places.
 */
function genomeSummary(table) {
  const all = sequencesOf(table);
  if (all.length === 0) return h('p', { class: 'empty' }, 'The table has no rows.');
  const placed = all.filter((sequence) => sequence.record);
  const fresh = all.filter((sequence) => sequence.isNew);
  const genome = placed[0]?.genome ?? 'the genome';
  const chromosomeOf = (sequence) => (sequence.chromosome ? `chromosome ${sequence.chromosome}` : sequence.record);
  const perChromosome = new Map();
  for (const sequence of placed) perChromosome.set(chromosomeOf(sequence), (perChromosome.get(chromosomeOf(sequence)) ?? 0) + 1);
  const ranked = [...perChromosome].sort((a, b) => b[1] - a[1]);
  const [main, mainCount] = ranked[0] ?? [null, 0];
  const whereElse = ranked.slice(1).map(([name, count]) => `${count} on ${name}`).join(', ');
  const twice = placed.filter(isAsNearElsewhere);
  const partlyRead = placed.filter((sequence) => sequence.unread > 0);
  const unchanged = placed.filter(isUnchanged);

  // ------------------------------------------------------------ along the records
  const perRecord = new Map();
  for (const sequence of placed) {
    if (!perRecord.has(sequence.record)) perRecord.set(sequence.record, []);
    perRecord.get(sequence.record).push(sequence);
  }
  const WIDTH = 940;
  const [LEFT, RIGHT, ROW] = [10, 10, 62];
  const strips = [...perRecord].sort((a, b) => b[1].length - a[1].length);
  const picture = h('svg', { class: 'genome-strips', viewBox: `0 0 ${WIDTH} ${strips.length * ROW + 6}`, role: 'img', 'aria-label': `Where the sequences lie on the records of ${genome}` },
    strips.map(([record, here], at) => {
      const top = at * ROW;
      const [low, high] = [Math.min(...here.map((s) => s.start)), Math.max(...here.map((s) => s.end))];
      // A margin, and never a stretch of no length.
      const span = Math.max(high - low, 1000);
      const [from, to] = [low - span * 0.02, high + span * 0.02];
      const x = (position) => LEFT + ((position - from) / (to - from)) * (WIDTH - LEFT - RIGHT);
      // New sequences are drawn last, over the known ones.
      const ordered = [...here].sort((a, b) => Number(a.isNew) - Number(b.isNew));
      return h('g', {},
        h('text', { class: 'strip-name', x: LEFT, y: top + 16 }, record),
        h('text', { class: 'strip-count', x: WIDTH - RIGHT, y: top + 16, 'text-anchor': 'end' }, `${here.length} sequence${here.length === 1 ? '' : 's'}, ${megabases(low)} to ${megabases(high)}`),
        h('line', { class: 'strip-axis', x1: LEFT, x2: WIDTH - RIGHT, y1: top + 46, y2: top + 46 }),
        ordered.map((sequence) => tip.on(h('rect', {
          class: `strip-mark ${sequence.isNew ? 'new' : 'known'}`, tabindex: sequence.isNew ? 0 : null,
          x: x((sequence.start + sequence.end) / 2) - 1.5, y: top + (sequence.isNew ? 24 : 32), width: 3, height: sequence.isNew ? 22 : 14, rx: 1.5,
        }), () => [
          h('strong', {}, sequence.name),
          h('span', {}, `${sequence.record}:${withThousands(sequence.start)}-${withThousands(sequence.end)}, strand ${sequence.strand}`),
          h('span', {}, isUnchanged(sequence) ? 'the genome holds it unchanged' : `${differencesInWords(sequence)} at this place`),
        ])));
    }));

  // ------------------------------------------------------------ the places
  const placeTable = (list) => h('div', { class: 'table-scroll' }, h('table', { class: 'data' },
    h('thead', {}, h('tr', {},
      th('Name', 'The sequence, by the name it has in the table that was located.'),
      th('Chromosome', 'The chromosome of its nearest place in the genome. Empty when no place is near enough in the regions that were read.'),
      th('Place', 'The record of the genome, and the first and the last base of the place on it, counted from 1: what a genome browser takes. A record is mostly the chromosome itself; an alternate haplotype or a patch has its own name.'),
      th('Strand', '+ when the sequence lies on the record as written, - when its reverse complement does.'),
      th('Differences', 'Bases that differ between the sequence and the genome at that place: changed, missing or added. 0 means the genome holds the sequence unchanged, unless some bases were not read. A gene the genome does not hold is matched to its nearest relative, with more differences.', { class: 'n' }),
      partlyRead.length > 0 ? th('Not read', 'Bases of which nothing can be said, because the genome or the sequence has an N there. Had they been read, there could be more differences.', { class: 'n' }) : null,
      th('Nearest place on another chromosome', 'How sure the place is: the nearest place anywhere else, with its differences. The more differences there than at the place itself, the surer. Empty when no other chromosome has a place near enough.'))),
    h('tbody', {}, list.map((sequence) => h('tr', {},
      h('td', {}, sequence.isNew ? h('span', { class: 'tag-new' }, h('i', { 'aria-hidden': 'true' })) : null, sequence.name),
      h('td', {}, sequence.chromosome ?? ''),
      h('td', { class: sequence.record ? 'place' : 'absent' }, sequence.record ? `${sequence.record}:${withThousands(sequence.start)}-${withThousands(sequence.end)}` : 'no place near enough'),
      h('td', {}, sequence.strand),
      h('td', { class: 'n' }, sequence.distance ?? ''),
      partlyRead.length > 0 ? h('td', { class: 'n' }, sequence.record ? sequence.unread : '') : null,
      h('td', { class: isAsNearElsewhere(sequence) ? 'near' : '' },
        sequence.other ? `${sequence.other.position}, ${differencesInWords(sequence.other)}` : ''))))));
  const byPlace = (a, b) => (a.record ?? '~').localeCompare(b.record ?? '~', 'en', { numeric: true }) || (a.start ?? 0) - (b.start ?? 0);
  const known = all.filter((sequence) => !sequence.isNew).sort(byPlace);

  return h('div', { class: 'summary' },
    h('dl', { class: 'figures large' },
      figure('Sequences', withThousands(all.length), fresh.length > 0 ? `${fresh.length} not in the database` : null, 'Different sequences of the table, by name. A sequence is looked for once, in however many donors it was found.'),
      figure('With a place', `${placed.length} of ${all.length}`, placed.length < all.length ? 'the others have none near enough' : null, `Sequences for which ${genome} has a place within the identity asked for, in the regions that were read. Of the genomes at UCSC those are the regions with heavy-chain genes and their relatives.`),
      main ? figure(`On ${main}`, withThousands(mainCount), whereElse || null, 'Where the nearest places lie. Sequences of the heavy chain belong on chromosome 14; a place on chromosome 15 or 16 is a relative of a heavy-chain gene outside the locus.') : null,
      figure('Unchanged in the genome', withThousands(unchanged.length), fresh.length > 0 ? `${unchanged.filter((sequence) => sequence.isNew).length} of the new sequences` : null, 'Sequences the genome holds base for base, every one of them read. A new sequence among them is not in the database of alleles but is in this genome.')),
    twice.length > 0 ? h('p', { class: 'note' }, `${twice.length} sequence${twice.length === 1 ? ' has' : 's have'} an equally near place on another chromosome: which of the two the reads come from cannot be told from the sequence.`) : null,
    partlyRead.length > 0 ? h('p', { class: 'note' }, `The place of ${partlyRead.length} sequence${partlyRead.length === 1 ? '' : 's'} holds bases that were not read (N): nothing is known of them, and there could be more differences than are shown.`) : null,
    placed.length > 0 ? h('figure', { class: 'chart-block' },
      h('figcaption', {},
        h('div', {}, h('h3', {}, `Along ${genome}`), fresh.length > 0 ? legend([{ series: 'known', label: 'In the database' }, { series: 'new', label: 'Not in the database' }]) : null),
        h('p', {}, 'Every sequence is a mark at its nearest place, record by record; each record is drawn from its first to its last place. Point at a mark for the sequence and its position.')),
      picture) : null,
    fresh.length > 0 ? h('figure', { class: 'chart-block' },
      h('figcaption', {}, h('div', {}, h('h3', {}, 'Where the new sequences lie')), h('p', {}, 'The nearest place of every sequence that is not in the database. A new allele of a gene lies where the gene lies, a few differences from the genome.')),
      placeTable(fresh.sort(byPlace))) : null,
    known.length > 0 ? h('details', { class: 'whole' }, h('summary', {}, `The ${known.length} known alleles and their places`), placeTable(known)) : null);
}

/**
 * The summary of a step, from the tables it wrote. `table` reads a table
 * by its path, and `beside` a table the step wrote beside its result, by
 * the ending that says what it holds (`BESIDE`).
 */
export async function summaryOf(stepId, { model, resultPath, writtenFor, table, beside, values, setting, database, regions = async () => null, exclusion = null, again = null }) {
  const path = resultPath(stepId);
  if (stepId === 'demultiplex') {
    // What the step found out about an array index is written beside its result.
    const found = path ? await beside(BESIDE.arrayIndices) : null;
    return readsSummary(model, found);
  }
  if (!path) return null;
  if (stepId === 'exact') return allelesSummary(await table(path), { withNew: false, exclusion });
  if (stepId === 'alleles') {
    // With --absorb-errors, the reads counted with a sequence are listed beside the result.
    const taken = absorbedOf(await beside(BESIDE.absorbed));
    return allelesSummary(await table(path), { withNew: true, known: await database(), regions: await regions(), absorbed: taken, exclusion });
  }
  if (stepId === 'merge') return mergeSummary(await beside(BESIDE.pairs), await beside(BESIDE.lengths), await beside(BESIDE.qualities), await beside(BESIDE.twoReads), await beside(BESIDE.identities), await beside(BESIDE.overlaps), {
    byDifferences: await beside(BESIDE.differences), sampledPairs: await beside(BESIDE.sampledPairs), lowestQualities: await beside(BESIDE.lowestQualities), settings: await beside(BESIDE.settings),
    // How the run was set, and a way to run it again with the share of the overlap alone.
    used: { identity: numberOf(values?.min_identity), differences: numberOf(values?.max_differences), quality: numberOf(values?.min_quality) },
    again,
  });
  if (stepId === 'chimera') return chimeraSummary(await table(path), { model, exclusion, limit: numberOf(setting('max-parent-ratio')) });
  if (stepId === 'genotype') return genotypeSummary(await table(path));
  if (stepId === 'genome') return genomeSummary(await table(path));
  if (stepId === 'dgenes') {
    // The model the run learned is written beside its result.
    const model = modelOf(await beside(BESIDE.model));
    return dModelView({ model, found: foundOf(await table(path)), known: await database() });
  }
  if (stepId === 'haplotypes') {
    // The tables the step wrote beside its result, where it wrote them.
    const written = async (id) => {
      const read = await table(writtenFor(id));
      return read && read.columns.length > 0 ? read : null;
    };
    return haplotypesView({ table: await table(path), blocks: await written('blocks_output'), pairs: await written('pairs_output'), sameGene: await written('same_gene_output') });
  }
  return null;
}

const PREVIEW_ROWS = 300;
const LONG = 28;

/**
 * The first rows of a table, or the first lines of another text file.
 * With the index of a table written as blocked gzip (`index`, the blob of
 * its `.gzi` file), any part of a long table can be shown.
 */
export async function preview(path, blob, index = null) {
  if (path.endsWith('.gzi')) {
    return h('p', { class: 'help' }, `The index of ${path.slice(0, -4)}: where its blocks start. With it, any part of the table can be read without unpacking what stands before; the page uses it to show rows from anywhere in the table.`);
  }
  const name = path.toLowerCase().replace(/\.gz$/, '');
  // A log is text, not a table: its lines are not held to the rules of a table.
  if (!/\.(tsv|txt|csv)$/.test(name)) {
    const head = (await textOf(blob.slice(0, 256 * 1024)).catch(() => '')).split('\n').slice(0, 60).join('\n');
    return h('pre', { class: 'text-preview' }, head || 'This file cannot be shown as text here; it can be downloaded.');
  }
  let table = null;
  try {
    table = await readTable(blob, { limit: PREVIEW_ROWS });
  } catch (error) {
    // A table the program refuses is not shown either, and the reason is the program's.
    const why = error instanceof TableRefused ? error.message : `it ${notRead(error)}`;
    return h('p', { class: 'help' }, `This table cannot be shown here: ${why}. It can be downloaded.`);
  }
  if (table.columns.length < 2) {
    return h('pre', { class: 'text-preview' }, [table.columns.join('\t'), ...table.rows.map((row) => row.join('\t'))].join('\n'));
  }
  const numeric = numericColumns(table);
  const body = h('tbody', {});
  const draw = (rows) => fill(body, rows.map((row) => h('tr', {}, row.map((cell, i) => {
    const long = cell.length > LONG && !numeric[i];
    // Long fractions are shortened for reading; the file keeps every digit.
    const fraction = numeric[i] && /\.\d{5,}/.test(cell);
    return h('td', { class: numeric[i] ? 'n' : long ? 'long' : null, title: long || fraction ? cell : null },
      long ? `${cell.slice(0, LONG)}…` : fraction ? shortened(numberOf(cell)) : cell);
  }))));
  let sorted = { column: -1, down: false };
  // The columns of a table of sequences mean the same in every such table.
  const ofSequences = table.columns.includes('allele_name');
  const meaningOf = (column) => (ofSequences && COLUMN_MEANING[column] ? () => rich(COLUMN_MEANING[column]) : null);
  const head = h('tr', {}, table.columns.map((column, i) => h('th', { class: numeric[i] ? 'n' : null },
    explain(h('button', {
      type: 'button',
      onclick: (event) => {
        sorted = { column: i, down: sorted.column === i ? !sorted.down : numeric[i] };
        const rows = [...table.rows].sort((a, b) => {
          const order = numeric[i] ? (numberOf(a[i]) ?? -Infinity) - (numberOf(b[i]) ?? -Infinity) : (a[i] ?? '').localeCompare(b[i] ?? '', 'en', { numeric: true });
          return sorted.down ? -order : order;
        });
        for (const th of head.children) th.removeAttribute('aria-sort');
        event.currentTarget.parentElement.setAttribute('aria-sort', sorted.down ? 'descending' : 'ascending');
        draw(rows);
      },
    }, column), meaningOf(column), column))));
  draw(table.rows);
  const note = h('p', { class: 'help' }, table.complete
    ? `${withThousands(table.rows.length)} rows, ${table.columns.length} columns. Select a column name to sort${ofSequences ? '; point at it for what the column holds' : ''}.`
    : `The first ${PREVIEW_ROWS} rows of a longer table, ${table.columns.length} columns. Download the file for all of it.`);
  // A long table with an index: any part of it can be fetched.
  let place = null;
  if (!table.complete && index) {
    const starts = readIndex(await index.arrayBuffer());
    const length = starts[starts.length - 1].inText;
    const slider = h('input', {
      type: 'range', id: 'table-place', min: '0', max: '1000', step: '1', value: '0',
      onchange: async (event) => {
        const share = Number(event.currentTarget.value) / 1000;
        table.rows = share === 0 ? (await readTable(blob, { limit: PREVIEW_ROWS })).rows : await rowsFrom(blob, starts, Math.floor(share * length), PREVIEW_ROWS, table.columns);
        for (const th of head.children) th.removeAttribute('aria-sort');
        draw(table.rows);
        note.textContent = share === 0
          ? `The first ${PREVIEW_ROWS} rows of a longer table, ${table.columns.length} columns.`
          : `${withThousands(table.rows.length)} rows from about ${(100 * share).toFixed(1)} % into the table, ${table.columns.length} columns.`;
      },
    });
    place = h('div', { class: 'table-place' }, h('label', { for: 'table-place' }, 'Where in the table'), slider,
      h('span', { class: 'help' }, `The table is about ${sizeOf(length)} unpacked; its index lets the page fetch any part of it.`));
  }
  return h('div', {}, note, place,
    h('div', { class: 'table-scroll' }, h('table', { class: 'data' }, h('thead', {}, head), body)));
}

/** The messages of the program, as a terminal would show them. */
export function messages(screen) {
  return h('pre', { class: 'messages', tabindex: 0, 'aria-label': 'Messages of the program' },
    screen.all().map((line) => h('span', { class: 'line' }, line.map((piece) => (piece.style ? h('span', { class: piece.style.split(' ').map((s) => `t-${s}`).join(' ') }, piece.text) : piece.text)), '\n')));
}
