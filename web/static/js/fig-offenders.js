// Figure: the alleles to look at. One row per allele that did not pass (or
// that has any unsupported base), gene by gene or the worst first: its
// verdict, its weakest score on a common scale, a square for each of its
// differences coloured by verdict, and the bases that are not supported,
// each with its change, rsID, what the population data show and its score.
// The phased-chromosome check says whether the whole sequence could rescue
// it.

import { BASE_VERDICTS, datasetWords, differenceName, geneLayout, inGene, limits, orderGenes, setWords, verdictColour, versionWords } from './fig-data.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { GRID, INK, SOFT, axisBottom, crossedCircle, figure, keys, logScale, middleY, round, scoreRange, sparseTicks, text, textWidth, tickNumber } from './print.js?v=BUILD';
import { state } from './state.js?v=BUILD';
import { given } from './tsv.js?v=BUILD';

const FAILED = ['inconclusive', 'needs_confirmation', 'not_assessed'];
const SHOWN = { never_observed: 'never seen', single_observation: 'seen once', rare_in_every_population: 'rare everywhere', common_not_demonstrated: 'not shown to reach 1%', no_population_data: 'no data' };
const PHASED = { found_exact: 'found', found_with_extra: 'only with more', not_found: 'not found', incomplete: 'partly testable', untestable: 'not testable', not_checked: 'not checked' };
const SQUARES = 14;

export const offendersFigure = {
  id: 'offenders',
  name: 'Alleles to look at',
  about: 'The alleles that did not pass, with their unsupported bases and why.',
  genes: 'any',
  options: [
    { id: 'which', label: 'Rows', choices: [['failed', 'alleles that did not pass'], ['unsupported', 'every allele with an unsupported base']] },
    { id: 'order', label: 'Order', choices: [['gene', 'gene by gene, the worst first'], ['worst', 'the worst first']] },
    { id: 'most', label: 'How many', choices: [['all', 'all of them'], ['20', 'the 20 worst'], ['40', 'the 40 worst']] },
  ],
  title: (alleles, gene, options) => `${options.which === 'failed' ? 'Alleles that did not pass' : 'Alleles with unsupported bases'}${gene ? ` of ${gene}` : ''}${options.most === 'all' ? '' : `: the ${options.most} with the weakest support`}`,
  draw,
};

const unsupportedBases = (allele) => [
  ...(state.variants.get(allele.allele_name) || []).filter((v) => v.verdict !== 'supported'),
  ...(state.reference.get(allele.allele_name) || []).filter((r) => r.verdict !== 'supported'),
];
const isReference = (row) => row.carries === 'reference';
/** Every difference supported, yet the phased panel, which has all of
 *  them, has this exact combination on no chromosome. */
const unpaired = (allele) => allele.filters === 'sequence_not_in_panel';
/** Whether the whole sequence lies on phased chromosomes, in a few words:
 *  on how many, where it was found. */
const phasedWords = (allele) => (allele.hap_status === 'found_exact' && given(allele.hap_exact) ? `found on ${allele.hap_exact}` : PHASED[allele.hap_status] || '');
const weakest = (allele) => (given(allele.min_score) ? Number(allele.min_score) : Infinity);
const severity = { needs_confirmation: 0, inconclusive: 1, not_assessed: 2, supported: 3 };
const worse = (a, b) => weakest(a) - weakest(b) || severity[a.verdict] - severity[b.verdict] || a.allele_name.localeCompare(b.allele_name, 'en', { numeric: true });

/** A judged base as the figure writes it: the change in the gene's own
 *  direction (or the reference base it keeps), its rsID, what the data
 *  show, and its score. */
function baseWords(row, layout) {
  const where = layout ? layout.base(Number(row.genome_pos)) : row.aln_pos;
  const change = isReference(row) ? `${inGene(row.reference_bases, layout?.strand)}${where} kept` : differenceName(row, layout);
  return {
    change,
    rest: [given(row.rsid) ? row.rsid : '', SHOWN[row.data_show] || '', given(row.score) ? String(Number(Number(row.score).toPrecision(2))) : 'no score'].filter(Boolean).join(' '),
  };
}

function draw({ alleles: chosen, gene, width, smallest, letter, title, options }) {
  const placed = chosen.filter((a) => a.verdict !== 'not_placed');
  const candidates = placed.filter((a) => (options.which === 'failed' ? FAILED.includes(a.verdict) : unsupportedBases(a).length > 0));
  const picked = options.most === 'all' ? candidates : [...candidates].sort(worse).slice(0, Number(options.most));
  const genes = orderGenes([...new Set(picked.map((a) => a.gene))]);
  // Rows: a head for each gene, then its alleles, worst first; or all
  // alleles worst first, each with its gene in its name.
  const rows = options.order === 'gene'
    ? genes.flatMap((g) => [{ head: g, of: picked.filter((a) => a.gene === g).length, all: placed.filter((a) => a.gene === g).length }, ...picked.filter((a) => a.gene === g).sort(worse).map((a) => ({ allele: a }))])
    : [...picked].sort(worse).map((a) => ({ allele: a }));
  const layouts = new Map(genes.map((g) => [g, geneLayout(g)]));
  const [LOW, HIGH] = scoreRange(picked.map(weakest), state.limit);
  const usedVerdicts = new Set(picked.flatMap((a) => (state.variants.get(a.allele_name) || []).map((v) => v.verdict)));
  const keptReference = picked.some((a) => (state.reference.get(a.allele_name) || []).some((r) => r.verdict !== 'supported'));
  let warning = picked.length ? '' : 'No allele of this set is in the figure.';

  const picture = figure({
    width, smallest, letter, title,
    label: `Table of ${picked.length} alleles with their weakest score, their differences and the bases that are not supported`,
    legend: [
      ...BASE_VERDICTS.filter((v) => usedVerdicts.has(v.id)).map((v) => ({ key: keys.box(v.colour), name: `difference, ${v.name}` })),
      keptReference ? { key: keys.outline(verdictColour('inconclusive')), name: 'reference base, not supported' } : null,
      picked.some(unpaired) ? { key: keys.crossed(INK), name: 'every difference supported, the exact sequence on no phased chromosome' } : null,
      { key: keys.dash(SOFT), name: `limits of the verdict (${state.limit} and 0.1)` },
    ],
    body: (g, inner, paint, type) => {
      if (!picked.length) return 0;
      const row = type.tick * 1.5;
      const nameWidth = Math.max(...picked.map((a) => textWidth(a.allele_name, type.tick))) + 6;
      const square = Math.min(row * 0.62, 6);
      const scoreWidth = Math.min(110, Math.max(64, inner * 0.17));
      const phasedWidth = Math.max(...[...Object.values(PHASED), ...picked.map(phasedWords)].map((w) => textWidth(w, type.tick))) + 6;
      // Room after the squares for "+n" and the struck-through circle.
      const plus = textWidth('+99', type.tick) + 2;
      const more = plus + square + 4;
      const fixed = nameWidth + scoreWidth + 8;
      // What fits, from left to right: the squares, the phased check, the
      // list of bases. A narrow figure shows fewer squares and drops the rest.
      const withPhased = fixed + SQUARES * (square + 1) + more + 6 + phasedWidth <= inner;
      const shownSquares = withPhased ? SQUARES : Math.max(4, Math.floor((inner - fixed - more) / (square + 1)));
      const squaresWidth = shownSquares * (square + 1) + more;
      const listX = fixed + squaresWidth + 6 + phasedWidth + 4;
      const listWidth = inner - listX;
      const withList = withPhased && listWidth >= 90;
      if (!withPhased) warning = 'The figure is too narrow for the phased check and the list of bases: choose a wider figure to see them.';
      else if (!withList) warning = 'The figure is too narrow to list the bases: choose a wider figure to see them.';
      const [s0, s1] = [nameWidth, nameWidth + scoreWidth];
      const q0 = s1 + 8;
      const p0 = q0 + squaresWidth + 6;
      // The heads of the columns.
      const headY = type.tick;
      g.append(text(s0, headY, 'Weakest score', type.tick, { fill: SOFT }));
      g.append(text(q0, headY, 'Differences', type.tick, { fill: SOFT }));
      if (withPhased) g.append(text(p0, headY, 'Phased', type.tick, { fill: SOFT }));
      if (withList) g.append(text(listX, headY, 'Bases not supported: change, rsID, data, score', type.tick, { fill: SOFT }));
      const top = headY + 4;
      const bottom = top + rows.length * row;
      const scale = logScale(LOW, HIGH, s0 + 3, s1 - 3);
      for (const t of scale.ticks) g.append(svg('line', { x1: round(scale(t)), x2: round(scale(t)), y1: round(top), y2: round(bottom), stroke: GRID, 'stroke-width': 0.5 }));
      for (const [score] of limits()) g.append(svg('line', { x1: round(scale(score)), x2: round(scale(score)), y1: round(top), y2: round(bottom), stroke: SOFT, 'stroke-width': 0.6, 'stroke-dasharray': '2.5 2' }));

      rows.forEach((r, i) => {
        const y = top + i * row;
        const middle = y + row / 2;
        if (r.head) {
          g.append(svg('rect', { x: 0, y: round(y + 0.5), width: round(inner), height: round(row - 1), fill: '#f2f2f2' }));
          g.append(text(2, middleY(middle, type.tick), r.head, type.tick, { weight: 'bold' }));
          g.append(text(2 + textWidth(r.head, type.tick, true) + 5, middleY(middle, type.tick), `${r.of} of ${r.all} alleles`, type.tick, { fill: SOFT }));
          return;
        }
        const a = r.allele;
        const layout = layouts.get(a.gene) || geneLayout(a.gene);
        g.append(text(nameWidth - 6, middleY(middle, type.tick), a.allele_name, type.tick, { anchor: 'end' }));
        if (Number.isFinite(weakest(a))) g.append(svg('circle', { cx: round(scale(weakest(a))), cy: round(middle), r: Math.min(2.2, row / 4), fill: verdictColour(a.verdict) }));
        // A square for every difference, in the order of the gene; then a
        // framed square for every reference base that is not supported.
        const differences = [...(state.variants.get(a.allele_name) || [])].sort((x, z) => (layout ? layout.base(Number(x.genome_pos)) - layout.base(Number(z.genome_pos)) : 0));
        const kept = (state.reference.get(a.allele_name) || []).filter((ref) => ref.verdict !== 'supported');
        const marks = [...differences.map((v) => [v, false]), ...kept.map((ref) => [ref, true])];
        marks.slice(0, shownSquares).forEach(([base, reference], k) => {
          const x = q0 + k * (square + 1);
          g.append(svg('rect', reference
            ? { x: round(x + 0.5), y: round(middle - square / 2 + 0.5), width: round(square - 1), height: round(square - 1), fill: '#ffffff', stroke: verdictColour(base.verdict), 'stroke-width': 1 }
            : { x: round(x), y: round(middle - square / 2), width: round(square), height: round(square), fill: verdictColour(base.verdict) }));
        });
        const overflow = marks.length > shownSquares;
        if (overflow) g.append(text(q0 + shownSquares * (square + 1) + 1, middleY(middle, type.tick), `+${marks.length - shownSquares}`, type.tick, { fill: SOFT }));
        // Why an allele whose bases are all supported did not pass.
        if (unpaired(a)) {
          const after = q0 + Math.min(marks.length, shownSquares) * (square + 1) + (overflow ? plus : 0) + square / 2 + 2;
          g.append(crossedCircle(after, middle, square / 2, INK));
        }
        if (withPhased) g.append(text(p0, middleY(middle, type.tick), phasedWords(a), type.tick, { fill: a.hap_status === 'found_exact' ? INK : SOFT }));
        if (withList) {
          // The bases that are not supported, as many as fit the line.
          let x = listX;
          if (unpaired(a)) {
            const words = 'every base supported, the exact sequence on no phased chromosome';
            g.append(text(listX, middleY(middle, type.tick), textWidth(words, type.tick) <= listWidth ? words : 'exact sequence on no phased chromosome', type.tick));
            return;
          }
          const words = unsupportedBases(a).map((base) => baseWords(base, layout));
          for (let k = 0; k < words.length; k += 1) {
            const { change, rest } = words[k];
            const wide = textWidth(change, type.tick) + 3 + textWidth(rest, type.tick) + 10;
            const left = words.length - k - 1;
            if (x + wide > inner - (left ? textWidth(`+${left}`, type.tick) + 4 : 0)) {
              g.append(text(x, middleY(middle, type.tick), `+${words.length - k}`, type.tick, { fill: SOFT }));
              break;
            }
            g.append(text(x, middleY(middle, type.tick), change, type.tick));
            g.append(text(x + textWidth(change, type.tick) + 3, middleY(middle, type.tick), rest, type.tick, { fill: SOFT }));
            x += wide;
          }
        }
      });
      const below = axisBottom(g, scale, { y: bottom + 1, from: s0 + 3, to: s1 - 3, ticks: sparseTicks(scale, s1 - s0, type.tick), label: tickNumber, size: type.tick });
      return bottom + 1 + below;
    },
  });

  const table = [['allele_name', 'gene', 'verdict', 'min_score', 'n_variants', 'unsupported_differences', 'unsupported_reference_bases', 'hap_status', 'filters', 'bases_not_supported'],
    ...rows.filter((r) => r.allele).map(({ allele: a }) => {
      const layout = layouts.get(a.gene);
      const bases = unsupportedBases(a);
      return [a.allele_name, a.gene, a.verdict, a.min_score, a.n_variants, bases.filter((b) => !isReference(b)).length, bases.filter(isReference).length, a.hap_status, a.filters,
        bases.map((b) => { const w = baseWords(b, layout); return `${w.change} ${w.rest}`; }).join('; ')];
    })];
  const caption = `${options.which === 'failed' ? 'Alleles that did not pass' : 'Alleles with at least one base that is not supported by itself'}: ${setWords(picked)}${gene ? ` of ${gene}` : ''}${options.most === 'all' ? '' : `, the ${picked.length} with the weakest support of ${candidates.length}`}${options.order === 'gene' ? ', gene by gene (with how many of the gene\'s alleles are shown), the weakest first' : ', the weakest first'}. `
    + `For each allele: the weakest score among the bases it is judged by, with the limits of the verdict (supported from ${state.limit}, needs confirmation up to 0.1); a square for each difference from the reference genome in the order of the gene, coloured by its verdict, and a framed square for each reference base that is not supported where another allele of the gene differs; whether its whole sequence was found on phased chromosomes, and on how many ("partly testable" or "not testable" when some or all of its differences are not sites of the phased panel); `
    + `${picked.some(unpaired) ? 'a struck-through circle after the squares marks an allele whose differences are each supported, but whose exact sequence (its differences and no other variant of the panel) lies on none of the phased chromosomes, although the panel has every one of its differences; ' : ''}`
    + 'and the bases that are not supported, each by its change (reference base, number in the gene, allele\'s base, read along the gene; "kept" for a reference base), its rsID, what the population data show and its score. '
    + `Judged with ${versionWords()} against ${datasetWords()}.`;
  return { picture, table, caption, warning };
}
