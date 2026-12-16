// Figure: the differences across the locus. Every difference of the
// alleles, once, at its place on the chromosome, with its score upright;
// the genes as a track below, named where there is room. It shows whether
// weak differences gather in some genes or stretches of the locus.

import { BASE_VERDICTS, datasetWords, differencesOf, genePlace, limits, scoreOf, setWords, verdictColour, versionWords } from './fig-data.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { RULE, axisBottom, axisLeft, axisLeftWidth, figure, keys, levelLine, levelName, linearScale, logScale, round, scoreRange, text, textWidth, tickNumber } from './print.js?v=BUILD';
import { state } from './state.js?v=BUILD';

export const locusFigure = {
  id: 'locus',
  name: 'Differences across the locus',
  about: 'Each difference at its place on the chromosome, by score.',
  genes: 'none',
  options: [],
  title: (alleles) => `Score of the differences of ${alleles.length} alleles across the locus`,
  draw,
};

/** The build and contig most of the alleles' genes lie on. */
function mainPlace(alleles) {
  const count = new Map();
  for (const a of alleles) {
    const p = genePlace(a.gene);
    if (p && p.build === state.build) count.set(p.contig, (count.get(p.contig) || 0) + 1);
  }
  const contig = [...count].sort((x, y) => y[1] - x[1])[0]?.[0];
  return contig ? { build: state.build, contig } : null;
}

function draw({ alleles, width, smallest, letter, title }) {
  const place = mainPlace(alleles);
  const onIt = (gene) => {
    const p = genePlace(gene);
    return place && p && p.build === place.build && p.contig === place.contig;
  };
  const all = differencesOf(alleles);
  const differences = all.filter((d) => onIt(d.v.gene) && Number.isFinite(scoreOf(d.v)));
  const genes = [...new Set(alleles.map((a) => a.gene))].filter(onIt).map((gene) => ({ gene, ...genePlace(gene) })).sort((a, b) => a.start - b.start);
  const elsewhere = alleles.filter((a) => !onIt(a.gene)).length;
  const unscored = all.filter((d) => onIt(d.v.gene) && !Number.isFinite(scoreOf(d.v))).length;
  const shown = BASE_VERDICTS.filter((v) => differences.some((d) => d.v.verdict === v.id));
  const [from, to] = genes.length ? [genes[0].start, genes[genes.length - 1].end] : [0, 1];
  const pad = (to - from) * 0.015;
  const [LOW, HIGH] = scoreRange(differences.map((d) => scoreOf(d.v)), state.limit);

  const picture = figure({
    width, smallest, letter, title,
    label: `The scores of ${differences.length} differences along ${place ? place.contig : 'the chromosome'}`,
    legend: [
      ...shown.map((v) => ({ key: keys.dot(v.colour), name: `${v.name} (${differences.filter((d) => d.v.verdict === v.id).length})` })),
    ],
    body: (g, inner, paint, type) => {
      const height = Math.max(110, Math.min(220, inner * 0.42));
      const ticks = logScale(LOW, HIGH, 0, 1).ticks;
      const labelWidth = axisLeftWidth(ticks.map(tickNumber), type.tick, type.base);
      const [x0, x1, y0, y1] = [labelWidth + 2, inner - 2, 2, height];
      const mb = linearScale((from - pad) / 1e6, (to + pad) / 1e6, x0, x1, Math.max(3, Math.round((x1 - x0) / 60)));
      const xs = (pos) => mb(pos / 1e6);
      const ys = logScale(LOW, HIGH, y1, y0);
      axisLeft(g, ys, { x: x0, from: y0, to: y1, size: type.tick, name: 'Score (log scale)', nameSize: type.base, grid: [x0, x1] });
      for (const [score] of limits()) levelLine(g, ys(score), x0, x1);
      const r = width < 100 ? 1.2 : 1.5;
      const order = [...differences].sort((a, b) => scoreOf(b.v) - scoreOf(a.v));
      for (const d of order) {
        const dot = svg('circle', { cx: round(xs(Number(d.v.genome_pos))), cy: round(ys(scoreOf(d.v))), r, fill: verdictColour(d.v.verdict), 'fill-opacity': 0.85, stroke: '#ffffff', 'stroke-width': 0.25 });
        dot.append(svg('title', {}, `${d.v.gene} ${d.v.reference_bases}>${d.v.query_variant} at ${d.v.genome_pos}: score ${d.v.score}`));
        g.append(dot);
      }
      for (const [score, name] of limits()) levelName(g, ys(score), x1, name, type.tick);
      const below = axisBottom(g, mb, { y: y1, from: x0, to: x1, size: type.tick, label: (v) => tickNumber(Number(v.toFixed(2))), name: `Position on ${place ? `${place.contig}, ${place.build}` : 'the chromosome'} (Mb)`, nameSize: type.base });
      // The genes below the scale: a mark each on a line, and their names
      // where they do not run into each other.
      const track = y1 + below + 6;
      g.append(svg('line', { x1: round(x0), x2: round(x1), y1: round(track), y2: round(track), stroke: RULE, 'stroke-width': 0.4 }));
      let last = -Infinity;
      let deepest = 0;
      for (const gene of genes) {
        const [a, b] = [xs(gene.start), xs(gene.end)];
        g.append(svg('rect', { x: round(a), y: round(track - 2.5), width: round(Math.max(0.7, b - a)), height: 5, fill: RULE }));
        const at = (a + b) / 2;
        if (at - last >= type.tick * 1.15) {
          g.append(text(at + type.tick * 0.35, track + 4.5, gene.gene, type.tick, { anchor: 'end', rotate: -90 }));
          deepest = Math.max(deepest, textWidth(gene.gene, type.tick));
          last = at;
        }
      }
      return track + 4.5 + deepest;
    },
  });

  const table = [['gene', 'build', 'contig', 'genome_pos', 'reference_bases', 'query_variant', 'rsid', 'verdict', 'score', 'alleles'],
    ...differences.map((d) => [d.v.gene, d.v.build, d.v.contig, d.v.genome_pos, d.v.reference_bases, d.v.query_variant, d.v.rsid, d.v.verdict, d.v.score, d.alleles.join(',')])];
  const caption = `The ${differences.length} distinct differences from the reference genome of ${setWords(alleles)}, each once at its position on ${place ? `${place.contig} (${place.build})` : 'the chromosome'}, with its score upright: how many times more typical its population support is of real variants than of arbitrary changes. `
    + `Dashed lines: supported from a score of ${state.limit}, needs confirmation up to 0.1. The genes of the alleles are marked below the plot and named where there is room. `
    + `Judged with ${versionWords()} against ${datasetWords()}.`
    + `${unscored ? ` ${unscored} difference${unscored === 1 ? ' has' : 's have'} no score and ${unscored === 1 ? 'is' : 'are'} not shown.` : ''}`
    + `${elsewhere ? ` ${elsewhere} allele${elsewhere === 1 ? ' lies' : 's lie'} on another build or contig, or ${elsewhere === 1 ? 'was' : 'were'} not placed, and ${elsewhere === 1 ? 'is' : 'are'} not shown.` : ''}`;
  return { picture, table, caption };
}
