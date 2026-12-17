// Figure: evidence against novelty. Every allele is a point: across, how
// many differences from the reference genome it has; up, the weakest score
// among the bases it is judged by. The two limits of the verdict are drawn
// across, so that a new allele with many differences that all hold up
// stands apart from one that rests on a single weak base.

import { BASE_VERDICTS, datasetWords, limits, setWords, verdictColour, versionWords } from './fig-data.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { shuffler } from './score.js?v=BUILD';
import { INK, SOFT, VERDICT, axisBottom, axisLeft, axisLeftWidth, figure, keys, levelLine, levelName, linearScale, logScale, round, scoreRange, text, tickNumber } from './print.js?v=BUILD';
import { state } from './state.js?v=BUILD';
import { given } from './tsv.js?v=BUILD';

export const evidenceFigure = {
  id: 'evidence',
  name: 'Evidence and novelty',
  about: 'Each allele by its number of differences and its weakest score.',
  genes: 'any',
  options: [
    { id: 'spread', label: 'Points', choices: [['spread', 'spread out sideways'], ['exact', 'at their exact number']] },
  ],
  title: (alleles, gene) => `Weakest score of ${alleles.length} alleles${gene ? ` of ${gene}` : ''} against their number of differences`,
  draw,
};

const VERDICT_ORDER = ['supported', 'matches_reference', 'inconclusive', 'needs_confirmation', 'not_assessed'];
const VERDICT_NAMES = { ...Object.fromEntries(BASE_VERDICTS.map((v) => [v.id, v.name])), matches_reference: 'matches the reference' };

function draw({ alleles, gene, width, smallest, letter, title, options }) {
  const scored = alleles.filter((a) => given(a.min_score) && given(a.n_variants));
  const left = alleles.length - scored.length;
  const most = Math.max(1, ...scored.map((a) => Number(a.n_variants)));
  const shown = VERDICT_ORDER.filter((v) => scored.some((a) => a.verdict === v));
  const onlyHaplotype = (a) => a.verdict === 'supported' && a.supported_by === 'haplotype';
  const byHaplotype = scored.some(onlyHaplotype);
  const [LOW, HIGH] = scoreRange(scored.map((a) => Number(a.min_score)), state.limit);
  const random = shuffler(4242);

  const picture = figure({
    width, smallest, letter, title,
    label: `Scatter plot of ${scored.length} alleles: number of differences from the reference against the weakest score`,
    legend: [
      ...shown.map((v) => ({ key: keys.dot(VERDICT[v]), name: `${VERDICT_NAMES[v]} (${scored.filter((a) => a.verdict === v).length})` })),
      byHaplotype ? { key: keys.ring(INK), name: 'supported by haplotype only' } : null,
    ],
    body: (g, inner, paint, type) => {
      const height = Math.max(150, Math.min(320, inner * 0.62));
      const ticks = logScale(LOW, HIGH, 0, 1).ticks;
      const labelWidth = axisLeftWidth(ticks.map(tickNumber), type.tick, type.base);
      const [x0, x1, y0, y1] = [labelWidth + 2, inner - 2, type.tick * 1.6, height];
      const xs = linearScale(-0.6, most + 0.6, x0, x1, Math.min(most + 1, 10));
      xs.ticks = xs.ticks.filter((t) => Number.isInteger(t) && t >= 0);
      const ys = logScale(LOW, HIGH, y1, y0);
      axisLeft(g, ys, { x: x0, from: y0, to: y1, size: type.tick, name: 'Weakest score (log scale)', nameSize: type.base, grid: [x0, x1] });
      const below = axisBottom(g, xs, { y: y1, from: x0, to: x1, size: type.tick, name: 'Differences from the reference genome', nameSize: type.base });
      for (const [score] of limits()) levelLine(g, ys(score), x0, x1);
      g.append(text(x0, y0 - 4, '↑ better supported', type.tick, { fill: SOFT }));
      const r = width < 100 ? 1.5 : 1.9;
      // The weakest alleles last, so that they lie on top.
      const order = [...scored].sort((a, b) => Number(b.min_score) - Number(a.min_score));
      for (const allele of order) {
        const spread = options.spread === 'spread' ? (random() - 0.5) * 0.6 : 0;
        const [cx, cy] = [xs(Number(allele.n_variants) + spread), ys(Number(allele.min_score))];
        const dot = svg('circle', { cx: round(cx), cy: round(cy), r, fill: verdictColour(allele.verdict), 'fill-opacity': 0.85, stroke: '#ffffff', 'stroke-width': 0.3 });
        dot.append(svg('title', {}, `${allele.allele_name}: ${allele.n_variants} differences, weakest score ${allele.min_score}`));
        g.append(dot);
        if (onlyHaplotype(allele)) g.append(svg('circle', { cx: round(cx), cy: round(cy), r: r + 0.9, fill: 'none', stroke: INK, 'stroke-width': 0.5 }));
      }
      for (const [score, name] of limits()) levelName(g, ys(score), x1, name, type.tick);
      return y1 + below;
    },
  });

  const table = [['allele_name', 'gene', 'verdict', 'supported_by', 'n_variants', 'min_score', 'min_score_base'],
    ...scored.map((a) => [a.allele_name, a.gene, a.verdict, a.supported_by, a.n_variants, a.min_score, a.min_score_base])];
  const caption = `${setWords(scored)}${gene ? ` of ${gene}` : ''}, each a point at its number of differences from the reference genome and the weakest score among the bases it is judged by: its differences, and the reference bases it has where another allele of its gene differs. `
    + `The score says how many times more typical a base's population support is of real variants than of arbitrary changes; an allele is only as well supported as its weakest base. Dashed lines: supported from a score of ${state.limit}, needs confirmation up to 0.1. `
    + `${byHaplotype ? 'A ring marks an allele supported by haplotype only: one of its bases is too rare to pass, but its exact sequence, with two or more differences, lies on phased chromosomes of at least two people. ' : ''}${options.spread === 'spread' ? 'Points are spread out sideways around their number so that they hide each other less. ' : ''}`
    + `Judged with ${versionWords()} against ${datasetWords()}.${left ? ` ${left} allele${left === 1 ? ' has' : 's have'} no score and ${left === 1 ? 'is' : 'are'} not shown.` : ''}`;
  return { picture, table, caption };
}
