// The steps of the usual work, in order, and how they hang together.
//
// Everything about a command (its options, their help and defaults) comes
// from the program. Written down here is only what the program cannot
// know: which steps follow each other, which result of one step is the
// input of the next, which few options most people set, and how to say it
// all to someone who has not used the command line.

/**
 * step.inputs[ARGUMENT]:
 *   from      steps whose result is the usual input, best first
 *   kinds     the kinds of file it reads (`kindOf` in files.js): only
 *             such a file is ever suggested
 *   looksLike patterns for file names that fit, best first, to suggest one
 *   notLike   patterns for file names that hold other genes, never suggested
 *   builtIn   patterns for the built-in alleles to suggest when no file of
 *             your own fits (database.js)
 *   byGene    for a step with the option --gene: the same input for the
 *             genes that are chosen there (V, D or J)
 *   label     what to call it
 *   template  an empty file of this kind to download and fill in:
 *             `{ label, name, text(), note }`
 * step.results[ARGUMENT]: the name the result gets
 * step.beside[OPTION]: the name a table gets that the step writes beside
 *            its result, by the option that names it
 * step.usualValues: the command that lists what the step uses when a field
 *            is left empty, and the option that chooses among its columns
 * step.main: the options shown before "More options"
 * step.set:  values the page fills in to start with
 * step.optional_words: for an option that may stand alone, by its long
 *            name: what to call leaving it out, leaving it to the
 *            program, and giving a value
 */

import { sheetTemplate } from './platemodel.js';
// File names that tell which alleles a FASTA file holds: "IGHV.fasta",
// "TRBD.fa". A file of V alleles is the first choice for the steps that
// work on V genes by default; any FASTA file is the second.
const KNOWN_V = /(IG|TR)[A-Z]?V[^a-z]/i;
const KNOWN_D = /(IG|TR)[A-Z]?D[^a-z]/i;
const KNOWN_J = /(IG|TR)[A-Z]?J[^a-z]/i;
// One of the two files of a paired-end run, as the instrument names them: "…_R1_001.fastq.gz".
const PAIRED = /_R[12][._]/i;
const ANY_FASTA = /\.(fasta|fa|fna)(\.gz)?$/i;
// The kinds of file an input reads (files.js): reads come as FASTQ or
// FASTA, known alleles as FASTA, everything else as a table.
const READS = ['reads', 'sequences'];
const KNOWN = { V: KNOWN_V, D: KNOWN_D, J: KNOWN_J };
/**
 * The known alleles a step reads when it works on V, D or J genes: a
 * FASTA file named for those genes first, any other FASTA second, never
 * one named for other genes; without a file of your own, the alleles of
 * the page for those genes.
 */
function knownAlleles(gene) {
  const genes = KNOWN[gene] ? gene : 'V';
  return {
    label: 'Known alleles',
    kinds: ['sequences'],
    looksLike: [KNOWN[genes], ANY_FASTA],
    notLike: Object.entries(KNOWN).filter(([other]) => other !== genes).map(([, pattern]) => pattern),
    builtIn: [KNOWN[genes]],
  };
}
const ALLELES = ['sequences'];
// The table of alleles goes from step to step: "Chimeras" and "Locate on
// the genome" write it again with their columns added. A step that reads
// the alleles takes the table of the last of them that was run, so that
// what was excluded on the way stays out.
const AFTER_ALLELES = ['genome', 'chimera', 'alleles', 'exact'];
const TABLE = ['table'];

export const STEPS = [
  {
    id: 'merge',
    command: 'preprocess merge-pairs',
    name: 'Merge read pairs',
    verb: 'Merge pairs',
    summary: 'For paired-end runs: join the two reads of every fragment into one. Skip this step when your reads are already merged.',
    optional: 'only for paired-end runs',
    inputs: {
      forward: { label: 'Forward reads (R1)', kinds: READS, looksLike: [/(_R1|_1)[._].*f(ast)?q|R1.*\.f(ast)?q/i] },
      reverse: { label: 'Reverse reads (R2)', kinds: READS, looksLike: [/(_R2|_2)[._].*f(ast)?q|R2.*\.f(ast)?q/i] },
    },
    results: { output: 'merged.fastq.gz' },
    main: ['min-identity', 'max-differences', 'min-overlap', 'min-quality'],
    // What an empty field stands for.
    unset: { 'max-differences': 'no limit', 'min-quality': 'no limit' },
    // What may be typed, and values that are often chosen, each with what it means.
    typed: {
      'min-quality': { whole: [0, 42], often: [['10', 'no base that is wrong more than 1 time in 10'], ['20', 'no base that is wrong more than 1 time in 100'], ['30', 'no base that is wrong more than 1 time in 1,000']] },
    },
  },
  {
    id: 'demultiplex',
    command: 'preprocess demultiplex',
    name: 'Split reads into donors',
    verb: 'Split into donors',
    summary: 'Every read starts and ends with the index of its well. This step reads them and gives each read to its donor.',
    inputs: {
      // The two files of a paired-end run are merged first: neither is the reads of the plate.
      reads: { label: 'Reads of the plate', from: ['merge'], kinds: READS, looksLike: [/\.(fastq|fq)(\.gz)?$/i, /reads|merged/i], notLike: [PAIRED] },
      indices: {
        label: 'Index sheet',
        kinds: TABLE,
        looksLike: [/ind(ex|ices)|barcode|sheet/i],
        template: {
          label: 'Download a template',
          name: 'index-sheet.tsv',
          text: sheetTemplate,
          note: 'The template has a row for every well of a plate, along its rows: A1 to A12, then B1 to B12. Write the two indices of every well into its row and the name of its donor in place of the name of the well. Leave the row of a well that is not used as it is: without indices it takes no reads, and the wells after it keep their places.',
        },
      },
    },
    results: { output: 'reads-by-donor.tsv' },
    labels: { 'more-reads': 'More reads of the same plate' },
    main: ['more-reads', 'forward-array-index', 'min-length', 'max-expected-errors'],
    // Whether the reads have an array index before the forward index is
    // found out from the reads unless it is said.
    set: { 'forward-array-index': 'auto' },
    optional_words: { 'forward-array-index': ['No array index', 'Find it out from the reads', 'Enter its sequence'] },
  },
  {
    id: 'exact',
    command: 'search exact',
    name: 'Count known alleles',
    verb: 'Count known alleles',
    summary: 'Look for every allele of your database in the reads of every donor, and count the reads that carry it.',
    inputs: {
      tsv: { label: 'Reads by donor', from: ['demultiplex'], kinds: TABLE, looksLike: [/demu|by-donor/i] },
      fasta: { ...knownAlleles('V'), byGene: knownAlleles },
    },
    results: { output: 'known-alleles.tsv' },
    beside: { 'spill-output': 'known-alleles-spill-over.tsv' },
    main: ['gene', 'min-count', 'min-ratio'],
  },
  {
    id: 'alleles',
    command: 'discover alleles',
    name: 'Find new alleles',
    verb: 'Find new alleles',
    summary: 'Align the reads to the known alleles and collect the sequences that differ from them: candidates for alleles that are not in the database.',
    inputs: {
      input: { label: 'Reads by donor', from: ['demultiplex'], kinds: TABLE, looksLike: [/demu|by-donor/i] },
      fasta: { ...knownAlleles('V'), byGene: knownAlleles },
    },
    results: { output: 'alleles.tsv' },
    main: ['gene', 'min-count', 'min-ratio', 'max-distance'],
    set: { gene: 'V' },
    usualValues: { command: ['discover', 'alleles', '--show-presets'], option: 'gene' },
    // BLAST is another program, which a browser cannot start; and where
    // intermediate files go is the page's business.
    leaveOut: ['assign-with', 'blast-args', 'work-dir', 'show-presets'],
  },
  {
    id: 'chimera',
    command: 'analyze chimera',
    name: 'Chimeras',
    verb: 'Tell chimeras apart',
    summary: 'While the DNA of a well is copied, a copy of one sequence is sometimes finished on another. The result starts like the first and ends like the second, and can be taken for a new allele. This step gives every sequence one answer: a chimera, not a chimera, or unclear.',
    optional: 'which sequences are chimeras',
    inputs: {
      // The new alleles when they were looked for, else the known ones that were counted.
      input: { label: 'Sequences per donor', from: ['alleles', 'exact'], kinds: TABLE, looksLike: [/allele/i] },
      // With the sheet the step also says whether the reads of a well could have come from another well.
      indices: { label: 'Index sheet', kinds: TABLE, looksLike: [/ind(ex|ices)|barcode|sheet/i] },
    },
    results: { output: 'chimeras.tsv' },
    main: ['indices', 'max-parent-ratio', 'min-overlap', 'error-rate-from-plate'],
  },
  {
    id: 'dgenes',
    command: 'discover dgenes',
    name: 'Find D genes',
    verb: 'Find D genes',
    summary: 'D genes are too short to be found by comparing reads with known alleles. This step learns what the recombination signals on both sides of the known D genes look like, and finds D genes, known and new, by these signals.',
    optional: 'for D genes: by their signals',
    inputs: {
      tsv: { label: 'Reads by donor', from: ['demultiplex'], kinds: TABLE, looksLike: [/demu|by-donor/i] },
      fasta: { label: 'Known D alleles', kinds: ALLELES, looksLike: [KNOWN_D], builtIn: [KNOWN_D] },
    },
    results: { output: 'd-genes.tsv' },
    main: ['min-signal-log-odds', 'min-count', 'min-ratio'],
  },
  {
    id: 'genome',
    command: 'search genome',
    name: 'Locate on the genome',
    verb: 'Locate on the genome',
    summary: 'Look for every sequence in the human genome and write its nearest place beside it: chromosome, position and differences. Only the regions that hold immunoglobulin genes are fetched from the genome at UCSC, a megabyte or less; your sequences stay on this computer.',
    optional: 'where the sequences lie',
    inputs: {
      // The table of the chimera step holds the alleles with its answers
      // added: taken when there is one, so that the columns come together.
      // Without new alleles, the known ones that were counted are located.
      tsv: { label: 'Sequences to locate', from: ['chimera', 'alleles', 'exact'], kinds: TABLE, looksLike: [/allele/i] },
      genome: { label: 'Genome', single: true, looksLike: [/\.2bit$/i, /genom.*\.(fa|fasta|fna)(\.gz)?$/i], builtIn: [/^hg38\.p14\.2bit$/] },
    },
    results: { output: 'located.tsv' },
    main: ['chromosome'],
  },
  {
    id: 'genotype',
    command: 'analyze genotype',
    name: 'Genotype donors',
    verb: 'Genotype donors',
    summary: 'From the alleles found, decide for every donor and gene whether one allele or two are carried.',
    inputs: {
      input: { label: 'Alleles per donor', from: AFTER_ALLELES, kinds: TABLE, looksLike: [/allele/i] },
    },
    results: { output: 'genotypes.tsv' },
    labels: { 'max-missed': 'Chance that a second allele was missed, at most' },
    main: ['min-count', 'min-ratio', 'max-missed'],
  },
  {
    id: 'haplotypes',
    command: 'analyze haplotypes',
    name: 'Haplotypes',
    verb: 'Estimate haplotypes',
    summary: 'Work out which alleles of neighbouring genes are inherited together on one chromosome, and how many chromosomes of the cohort carry each combination.',
    inputs: {
      input: { label: 'Alleles per donor', from: AFTER_ALLELES, kinds: TABLE, looksLike: [/allele/i] },
      gene_order: { label: 'Order of the genes', kinds: TABLE, looksLike: [/gene.?order/i] },
    },
    results: { output: 'haplotypes.tsv' },
    // Written beside the haplotypes: the blocks, the two haplotypes of
    // every donor, the alleles that lie together two at a time, and the
    // alleles of one gene seen in the same donors.
    beside: { 'blocks-output': 'haplotypes-blocks.tsv', 'donors-output': 'haplotypes-of-donors.tsv', 'pairs-output': 'haplotypes-pairs.tsv', 'same-gene-output': 'haplotypes-same-gene.tsv' },
    labels: { 'min-chromosomes': 'A haplotype counts from this many chromosomes', missed: 'Chance that an allele of a donor is not seen' },
    main: ['gene-order', 'min-chromosomes', 'missed'],
  },
];

/** Commands the page does not offer, and why. */
export const NOT_IN_A_BROWSER = {
  completions: 'Completion of commands is for a terminal.',
};

/** What to tell about commands that work differently in a browser. */
export const NOTES = {
  'search genome':
    'In the browser, choose one of the genomes at UCSC from the list, or a genome file you added. The names grch38, t2t and grch37 are for the command line, where another program does the fetching.',
  'discover alleles': null,
};

/** Options no form shows: the page takes care of them. */
export const HANDLED_BY_THE_PAGE = new Set(['log', 'no-log', 'no-plot', 'color']);

export const stepById = (id) => STEPS.find((step) => step.id === id);

/**
 * What the files of a step are listed under. An analysis that was kept
 * can hold files of a step the page no longer has: they stay with it.
 */
export const GONE = 'A step the page no longer has';
/** The name of the step with this id, or `GONE`. */
export const stepNameOf = (id) => stepById(id)?.name ?? GONE;
/** The command of the step with this id, or `null` for a step the page no longer has. */
export const stepCommandOf = (id) => stepById(id)?.command ?? null;
