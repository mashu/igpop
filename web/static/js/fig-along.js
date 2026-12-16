// Figure: the differences along the gene. Every difference of the alleles,
// once, at its base of the gene, with its score upright on a stem from a
// score of 1: above, its support speaks for a real variant; below,
// against. The regions of a V gene are shaded behind. With all genes
// together, each difference stands at its base counted in its own gene,
// which shows whether weak differences gather at the ends of the sequences.

import { BASE_VERDICTS, datasetWords, differenceName, differencesOf, geneLayout, limits, scoreOf, setWords, verdictColour, versionWords } from './fig-data.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { RULE, axisBottom, axisLeft, axisLeftWidth, figure, keys, levelLine, levelName, linearScale, logScale, middleY, round, scoreRange, text, textWidth, tickNumber } from './print.js?v=BUILD';
import { state } from './state.js?v=BUILD';

export const alongFigure = {
  id: 'along',
  name: 'Differences along the gene',
  about: 'Each difference at its base of the gene, by score.',
  genes: 'any',
  needs: (gene) => Boolean(geneLayout(gene)),
  options: [],
  title: (alleles, gene) => (gene ? `Score of the differences of ${alleles.length} alleles along ${gene}` : `Score of the differences of ${alleles.length} alleles, by base of their gene`),
  draw,
};

function draw({ alleles, gene, width, smallest, letter, title }) {
  const layouts = new Map();
  const layoutOf = (name) => {
    if (!layouts.has(name)) layouts.set(name, geneLayout(name));
    return layouts.get(name);
  };
  const all = differencesOf(alleles).filter((d) => layoutOf(d.v.gene));
  const differences = all.filter((d) => Number.isFinite(scoreOf(d.v)));
  const unscored = all.length - differences.length;
  const single = gene ? layoutOf(gene) : null;
  const length = single ? single.length : Math.max(1, ...[...layouts.values()].filter(Boolean).map((l) => l.length));
  const baseOf = (d) => layoutOf(d.v.gene).base(Number(d.v.genome_pos));
  const shown = BASE_VERDICTS.filter((v) => differences.some((d) => d.v.verdict === v.id));
  const [LOW, HIGH] = scoreRange(differences.map((d) => scoreOf(d.v)), state.limit);

  const picture = figure({
    width, smallest, letter, title,
    label: `The scores of ${differences.length} differences by their base in the gene`,
    legend: [
      ...shown.map((v) => ({ key: keys.dot(v.colour), name: `${v.name} (${differences.filter((d) => d.v.verdict === v.id).length})` })),
      single?.regions.length ? { key: keys.box('#e6e6e6'), name: 'CDR' } : null,
    ],
    body: (g, inner, paint, type) => {
      const height = Math.max(110, Math.min(230, inner * 0.45));
      const ys0 = logScale(LOW, HIGH, 0, 1);
      const labelWidth = axisLeftWidth(ys0.ticks.map(tickNumber), type.tick, type.base);
      const top = single?.regions.length ? type.tick * 1.6 : 2;
      const [x0, x1, y0, y1] = [labelWidth + 2, inner - 2, top, top + height];
      const xs = linearScale(0, length + 1, x0, x1, Math.max(3, Math.round((x1 - x0) / 45)));
      xs.ticks = xs.ticks.filter((t) => t >= 1 || t === 0).map((t) => (t === 0 ? 1 : t));
      const ys = logScale(LOW, HIGH, y1, y0);
      // The regions behind, named above the plot where they fit.
      for (const [name, a, b] of single?.regions || []) {
        const [left, right] = [xs(a - 0.5), xs(b + 0.5)];
        if (name.startsWith('CDR')) g.append(svg('rect', { x: round(left), y: round(y0), width: round(right - left), height: round(y1 - y0), fill: '#e6e6e6' }));
        if (textWidth(name, type.tick) < right - left) g.append(text((left + right) / 2, middleY(top / 2, type.tick), name, type.tick, { anchor: 'middle' }));
      }
      axisLeft(g, ys, { x: x0, from: y0, to: y1, size: type.tick, name: 'Score (log scale)', nameSize: type.base, grid: [x0, x1] });
      g.append(svg('line', { x1: round(x0), x2: round(x1), y1: round(ys(1)), y2: round(ys(1)), stroke: RULE, 'stroke-width': 0.5 }));
      for (const [score] of limits()) levelLine(g, ys(score), x0, x1);
      const r = width < 100 ? 1.4 : 1.7;
      const order = [...differences].sort((a, b) => Math.abs(Math.log(scoreOf(a.v))) - Math.abs(Math.log(scoreOf(b.v))));
      for (const d of order) {
        const [cx, cy] = [xs(baseOf(d)), ys(scoreOf(d.v))];
        const colour = verdictColour(d.v.verdict);
        if (single) g.append(svg('line', { x1: round(cx), x2: round(cx), y1: round(ys(1)), y2: round(cy), stroke: colour, 'stroke-width': 0.6 }));
        const dot = svg('circle', { cx: round(cx), cy: round(cy), r, fill: colour, 'fill-opacity': single ? 1 : 0.8, stroke: '#ffffff', 'stroke-width': 0.25 });
        dot.append(svg('title', {}, `${d.v.gene} ${differenceName(d.v, layoutOf(d.v.gene))}: score ${d.v.score}, in ${d.alleles.length} allele${d.alleles.length === 1 ? '' : 's'}`));
        g.append(dot);
      }
      for (const [score, name] of limits()) levelName(g, ys(score), x1, name, type.tick);
      const below = axisBottom(g, xs, { y: y1, from: x0, to: x1, size: type.tick, name: single ? `Base of ${gene}` : 'Base of the gene, counted in each gene', nameSize: type.base });
      return y1 + below;
    },
  });

  const table = [['gene', 'base', 'change', 'rsid', 'genome_pos', 'verdict', 'score', 'alleles'],
    ...differences.map((d) => [d.v.gene, baseOf(d), differenceName(d.v, layoutOf(d.v.gene)), d.v.rsid, d.v.genome_pos, d.v.verdict, d.v.score, d.alleles.join(',')])];
  const caption = `The ${differences.length} distinct differences from the reference genome of ${setWords(alleles)}${gene ? ` of ${gene}` : ''}, each once at its base of the gene${gene ? '' : ' (counted from the first base of its own gene, so that the genes line up at their start)'}, with its score upright: how many times more typical its population support is of real variants than of arbitrary changes. `
    + `${single ? 'Each stem starts at a score of 1, where the support is as typical of one as of the other. ' : ''}`
    + `Dashed lines: supported from a score of ${state.limit}, needs confirmation up to 0.1.`
    + `${single?.regions.length ? ' Grey bands: the complementarity-determining regions, placed from the conserved cysteines and tryptophan; they can be off by a codon.' : ''}`
    + ` Judged with ${versionWords()} against ${datasetWords(single?.build || state.build)}.`
    + `${unscored ? ` ${unscored} difference${unscored === 1 ? ' has' : 's have'} no score and ${unscored === 1 ? 'is' : 'are'} not shown.` : ''}`;
  return { picture, table, caption };
}
