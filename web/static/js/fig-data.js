// What the figures for print show, worked out from the tables of the run:
// which alleles a figure is about, where their genes lie, the regions of
// a V gene, the differences of a set of alleles, and how the figures name
// what they show.

import { regionsOf } from './alignment.js?v=BUILD';
import { isIncluded } from './choice.js?v=BUILD';
import { frequencies } from './populations.js?v=BUILD';
import { CONFIRM } from './limit.js?v=BUILD';
import { BLANK, VERDICT, figure, keys } from './print.js?v=BUILD';
import { isCandidate, state } from './state.js?v=BUILD';
import { given, parseBlock } from './tsv.js?v=BUILD';
import { sortGenes } from './words.js?v=BUILD';

/** The sets of alleles a figure can be about. */
export const SETS = [
  ['all', 'All alleles'],
  ['candidates', 'Candidates'],
  ['trusted', 'Trusted alleles'],
  ['final', 'Alleles in the final table'],
];

export function chosenAlleles(set, gene = '') {
  const pick = {
    all: () => true,
    candidates: (a) => isCandidate(a),
    trusted: (a) => !isCandidate(a),
    final: (a) => isIncluded(a),
  }[set] || (() => true);
  return state.alleles.filter((a) => pick(a) && (!gene || a.gene === gene));
}

/** The verdict of an allele as the overview counts it: supported by
 *  frequency (alone or together with the haplotype check), supported by
 *  the haplotype check alone, or its verdict. */
export const groupOf = (allele) => (allele.verdict === 'supported' ? (allele.supported_by === 'haplotype' ? 'haplotype' : 'frequency') : allele.verdict);

/** The groups of the overview in the order of the bars, with their
 *  names and colours; a hatched group is drawn in stripes of its colour. */
export const GROUPS = [
  ['frequency', 'supported by frequency', VERDICT.supported, false],
  ['haplotype', 'supported by haplotype only', VERDICT.supported, true],
  ['matches_reference', 'matches the reference', VERDICT.matches_reference, false],
  ['inconclusive', 'inconclusive', VERDICT.inconclusive, false],
  ['needs_confirmation', 'needs confirmation', VERDICT.needs_confirmation, false],
  ['not_assessed', 'not assessed', VERDICT.not_assessed, false],
  ['not_placed', 'not placed', VERDICT.not_placed, true],
].map(([id, name, colour, hatched]) => ({ id, name, colour, hatched }));

/** How a group of the overview is filled, and its key in a legend. */
export const groupFill = (group, paint) => (group.hatched ? paint.hatch(group.colour) : group.colour);
export const groupKey = (group, paint) => (group.hatched ? keys.hatch(group.colour, paint) : keys.box(group.colour));

/** The verdict of one judged base, in the words and colours of the
 *  figures. */
export const BASE_VERDICTS = [
  ['supported', 'supported'],
  ['inconclusive', 'inconclusive'],
  ['needs_confirmation', 'needs confirmation'],
  ['not_assessed', 'not assessed'],
].map(([id, name]) => ({ id, name, colour: VERDICT[id] }));

export const verdictColour = (verdict) => VERDICT[verdict] || BLANK;

/** Where a gene lies, from the head of its alignment block:
 *  { build, contig, start, end, strand }, or null for a gene that no
 *  allele was placed on. */
export function genePlace(gene) {
  const block = state.alignments.get(gene);
  const head = block && block.match(/^>\S+\s+(\S+)\s+(\S+):(\d+)-(\d+)\s+strand\s+([+-])/);
  return head ? { build: head[1], contig: head[2], start: Number(head[3]), end: Number(head[4]), strand: head[5] } : null;
}

/** Genes in chromosome order: those of the main build first, then those
 *  of the other build, each by contig and position; genes without a
 *  place last, by name. With `how` 'name', by name alone. */
export function orderGenes(genes, how = 'position') {
  if (how === 'name') return [...genes].sort(sortGenes);
  const key = (gene) => {
    const p = genePlace(gene);
    return p ? [p.build === state.build ? 0 : 1, p.build, p.contig.padStart(6, '0'), p.start] : [2, '', '', 0];
  };
  return [...genes].sort((a, b) => {
    const [x, y] = [key(a), key(b)];
    for (let i = 0; i < x.length; i += 1) if (x[i] !== y[i]) return x[i] < y[i] ? -1 : 1;
    return sortGenes(a, b);
  });
}

/** A gene as the figures draw it: its place, its length in bases, the
 *  number of a genome position counted along the gene, and for a heavy-
 *  chain V gene its framework and complementarity-determining regions as
 *  [name, first base, last base]. */
export function geneLayout(gene) {
  const place = genePlace(gene);
  if (!place) return null;
  const block = parseBlock(state.alignments.get(gene));
  const ends = place.strand === '-' ? [place.end, place.start] : [place.start, place.end];
  const [first, last] = ends.map((pos) => block.positions.indexOf(pos));
  const found = /^IGHV/.test(gene) && first >= 0 && last >= 0 ? regionsOf(block.rows.get('reference') || '', first, last) : null;
  return {
    ...place,
    length: place.end - place.start + 1,
    base: (pos) => (place.strand === '-' ? place.end - pos + 1 : pos - place.start + 1),
    regions: (found || []).map(([name, from, to]) => [name, from - first + 1, Math.min(to, last) - first + 1]),
  };
}

const COMPLEMENT = { A: 'T', C: 'G', G: 'C', T: 'A', '-': '-' };
/** Bases as the gene reads them (the tables write the forward strand). */
export const inGene = (bases, strand) => (strand === '-' ? [...bases].reverse().map((b) => COMPLEMENT[b] || b).join('') : bases);

/** The differences of `alleles`, each once: the row of variants.tsv of the
 *  first allele that has it, the alleles that have it, and the highest
 *  frequency any population shows for it. */
export function differencesOf(alleles) {
  const found = new Map();
  for (const allele of alleles) {
    for (const v of state.variants.get(allele.allele_name) || []) {
      const key = [v.build, v.contig, v.genome_pos, v.reference_bases, v.query_variant].join('|');
      if (!found.has(key)) found.set(key, { v, alleles: [], highest: Math.max(0, ...frequencies(v).map((f) => f.af)) });
      found.get(key).alleles.push(allele.allele_name);
    }
  }
  return [...found.values()];
}

/** A difference as a short name in the gene's own direction, such as
 *  G112A, with its rsID where it has one. */
export function differenceName(v, layout) {
  const base = layout ? layout.base(Number(v.genome_pos)) : Number(v.genome_pos);
  const strand = layout ? layout.strand : '+';
  const change = `${inGene(v.reference_bases, strand)}${base}${inGene(v.query_variant, strand) || '-'}`;
  return change;
}

export const scoreOf = (row) => (given(row.score) ? Number(row.score) : NaN);

/** The two limits of the verdict, as the figures draw them. */
export const limits = () => [[state.limit, `supported from ${state.limit}`], [CONFIRM, `needs confirmation up to ${CONFIRM}`]];

/** The version of the program, as the page shows it. */
export const versionWords = () => (document.getElementById('version')?.textContent || 'igpop').trim();

/** The datasets the run read, by title, for the captions. */
export function datasetWords(build = state.build) {
  const titles = [...(state.datasets.get(build) || new Map()).values()].map((d) => d.title);
  return titles.length ? titles.join('; ') : 'the datasets of the run';
}

/** How many of `alleles` are candidates and how many trusted, in words. */
export function setWords(alleles) {
  const candidates = alleles.filter(isCandidate).length;
  const n = alleles.length;
  const s = n === 1 ? '' : 's';
  if (candidates === n) return `${n} candidate allele${s}`;
  if (candidates === 0) return `${n} trusted allele${s}`;
  return `${n} allele${s} (${candidates} candidate${candidates === 1 ? '' : 's'}, ${n - candidates} trusted)`;
}

/** A frequency as text, such as 0.3% or 12%. */
export const share = (x) => (x >= 0.995 ? '100%' : x >= 0.1 ? `${Math.round(100 * x)}%` : `${Number((100 * x).toPrecision(1))}%`);


/** What a figure gives when there is nothing to draw: its title alone,
 *  an empty table, and why, shown above it. */
export function nothing(width, smallest, letter, title, why) {
  return { picture: figure({ width, smallest, letter, title, body: () => 0 }), table: [[]], caption: '', warning: why };
}
