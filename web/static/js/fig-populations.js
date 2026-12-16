// Figure: how often people carry each difference of the alleles of one
// gene. A row per difference; a column per group of people of each
// dataset, or per ancestry with the highest frequency of its groups. The
// colour of a cell is the frequency on a log scale; a cell of a group that
// looked and never saw the difference is framed white, one of a group that
// says nothing about it is hatched. At the right, the verdict and
// score of each difference.

import { BASE_VERDICTS, differenceName, differencesOf, geneLayout, nothing, setWords, verdictColour, versionWords } from './fig-data.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { datasetsOf, populations } from './populations.js?v=BUILD';
import { ANCESTRY, ANCESTRY_NAMES, RULE, figure, keys, middleY, ramp, rampKey, round, text, textWidth } from './print.js?v=BUILD';
import { state } from './state.js?v=BUILD';
import { given } from './tsv.js?v=BUILD';

export const populationsFigure = {
  id: 'populations',
  name: 'Differences in populations',
  about: 'How often each group of people carries each difference of a gene.',
  genes: 'one',
  needs: (gene) => Boolean(geneLayout(gene)),
  options: [
    { id: 'columns', label: 'Columns', choices: [['groups', 'every group of every dataset'], ['ancestry', 'by ancestry: its most frequent group']] },
    { id: 'datasets', label: 'Datasets', choices: [['direct', 'those read directly'], ['all', 'also the studies relayed by dbSNP']] },
  ],
  title: (alleles, gene) => `Frequency of the differences of ${alleles.length} alleles of ${gene} in human populations`,
  draw,
};

const ORDER = ['european', 'african', 'east_asian', 'south_asian', 'middle_eastern', 'american', 'other'];
const LOWEST = 1e-4;
const tOf = (af) => (Math.log10(Math.max(LOWEST, af)) - Math.log10(LOWEST)) / -Math.log10(LOWEST);
export const frequencyColour = (af) => ramp(tOf(af));
export const frequencyKey = (size) => rampKey([[0, '0.01%'], [0.5, '1%'], [1, '100%']], (t) => ramp(t), 'Frequency (log scale)', size, 84);

/** The columns of the figure: [{ dataset, title, groups: [{ name, title, ancestry }] }]
 *  for every group, or one block of ancestries. */
function columnsOf(build, options) {
  const datasets = datasetsOf(build).filter((d) => options.datasets === 'all' || !d.estimated);
  if (options.columns === 'groups') {
    return datasets.map((d) => ({ dataset: d.name, title: d.title, groups: [...d.groups].filter(([, g]) => g.used).map(([name, g]) => ({ name, title: g.title, ancestry: g.ancestry, dataset: d })) })).filter((d) => d.groups.length);
  }
  const present = new Set(datasets.flatMap((d) => [...d.groups.values()].filter((g) => g.used).map((g) => (ANCESTRY[g.ancestry] ? g.ancestry : 'other'))));
  return [{ dataset: '', title: '', groups: ORDER.filter((a) => present.has(a)).map((a) => ({ name: a, title: ANCESTRY_NAMES[a], ancestry: a })) }];
}

/** The frequency of a difference in one column: { af, seen } with af NaN
 *  where the column says nothing about it. */
function frequencyIn(v, column, options, datasets) {
  const from = populations(v).filter((p) => datasets.has(p.source));
  if (options.columns === 'groups') {
    const row = from.find((p) => p.source === column.dataset.title)?.rows.find((r) => r.name === column.title);
    return row && row.an > 0 ? { af: row.ac / row.an, seen: row.ac > 0 } : { af: NaN, seen: false };
  }
  const rows = from.flatMap((p) => p.rows).filter((r) => (ANCESTRY[r.ancestry] ? r.ancestry : 'other') === column.name && r.an > 0);
  if (!rows.length) return { af: NaN, seen: false };
  const af = Math.max(...rows.map((r) => r.ac / r.an));
  return { af, seen: af > 0 };
}

function draw({ alleles, gene, width, smallest, letter, title, options }) {
  const layout = geneLayout(gene);
  const differences = differencesOf(alleles).sort((a, b) => layout.base(Number(a.v.genome_pos)) - layout.base(Number(b.v.genome_pos)));
  const blocks = columnsOf(layout.build, options);
  const columns = blocks.flatMap((b) => b.groups);
  const datasets = new Set(datasetsOf(layout.build).filter((d) => options.datasets === 'all' || !d.estimated).map((d) => d.title));
  const values = differences.map((d) => columns.map((c) => frequencyIn(d.v, c, options, datasets)));
  const shown = BASE_VERDICTS.filter((v) => differences.some((d) => d.v.verdict === v.id));
  const label = (d) => `${differenceName(d.v, layout)}${given(d.v.rsid) ? `  ${d.v.rsid}` : ''}`;
  if (!differences.length || !columns.length) return nothing(width, smallest, letter, title, 'None of these alleles differs from the reference genome in this gene.');
  let warning = '';

  const picture = figure({
    width, smallest, letter, title,
    label: `Heat map of the frequency of ${differences.length} differences of ${gene} in ${columns.length} groups of people`,
    legend: (paint) => [
      { key: frequencyKey(smallest + 1) },
      { key: keys.outline('#bfbfbf'), name: 'not seen' },
      { key: keys.hatch('#bfbfbf', paint), name: 'no data' },
      ...shown.map((v) => ({ key: keys.box(v.colour), name: v.name })),
    ],
    body: (g, inner, paint, type) => {
      const labelWidth = Math.max(...differences.map((d) => textWidth(label(d), type.tick))) + 4;
      const scoreWidth = textWidth('score 100', type.tick) + 10;
      const gap = 3;
      const free = inner - labelWidth - scoreWidth - gap * (blocks.length - 1);
      const cw = Math.min(16, free / Math.max(1, columns.length));
      if (cw < type.tick * 1.1) warning = 'The names of the groups do not fit at this width: choose a wider figure, or the columns by ancestry.';
      const ch = type.tick * 1.35;
      // The heads of the columns: the dataset, the names of its groups
      // upright, and the colour of their ancestry.
      const xOf = [];
      let x = labelWidth;
      for (const block of blocks) {
        for (let k = 0; k < block.groups.length; k += 1) xOf.push(x + k * cw);
        x += block.groups.length * cw + gap;
      }
      let y = 0;
      const named = blocks.some((b) => b.title);
      if (named) {
        let k = 0;
        for (const block of blocks) {
          const [a, b] = [xOf[k], xOf[k] + cw * block.groups.length];
          const words = [block.title, block.dataset.replace(/_/g, ' ')].find((w) => textWidth(w, type.tick) <= b - a + 1);
          block.short = !words;
          if (words) g.append(text((a + b) / 2, type.tick, words, type.tick, { anchor: 'middle' }));
          g.append(svg('line', { x1: round(a + 0.5), x2: round(b - 0.5), y1: round(type.tick + 2.5), y2: round(type.tick + 2.5), stroke: RULE, 'stroke-width': 0.5 }));
          k += block.groups.length;
        }
        y = type.tick + 5;
      }
      const names = [];
      for (const block of blocks) for (const column of block.groups) names.push(block.short ? `${block.dataset.replace(/_.*/, '')}: ${column.title}` : column.title);
      const deepest = Math.max(...names.map((n) => textWidth(n, type.tick)));
      names.forEach((name, k) => {
        if (cw >= type.tick * 1.1 || k % Math.ceil((type.tick * 1.1) / cw) === 0) g.append(text(xOf[k] + cw / 2 + type.tick * 0.35, y + deepest, name, type.tick, { rotate: -90 }));
      });
      y += deepest + 2;
      columns.forEach((column, k) => g.append(svg('rect', { x: round(xOf[k] + 0.3), y: round(y), width: round(cw - 0.6), height: 3, fill: ANCESTRY[column.ancestry] || ANCESTRY.other })));
      y += 5;
      const top = y;
      differences.forEach((d, i) => {
        const cy = top + i * ch;
        g.append(text(labelWidth - 3, middleY(cy + ch / 2, type.tick), label(d), type.tick, { anchor: 'end' }));
        values[i].forEach((value, k) => {
          const box = { x: round(xOf[k] + 0.3), y: round(cy + 0.3), width: round(cw - 0.6), height: round(ch - 0.6) };
          if (!Number.isFinite(value.af)) g.append(svg('rect', { ...box, fill: paint.hatch('#bfbfbf') }));
          else if (!value.seen) g.append(svg('rect', { ...box, x: round(xOf[k] + 0.6), y: round(cy + 0.6), width: round(cw - 1.2), height: round(ch - 1.2), fill: '#ffffff', stroke: '#bfbfbf', 'stroke-width': 0.5 }));
          else {
            const cell = svg('rect', { ...box, fill: frequencyColour(value.af) });
            cell.append(svg('title', {}, `${label(d)} in ${columns[k].title}: ${(100 * value.af).toPrecision(2)}%`));
            g.append(cell);
          }
        });
        const right = xOf[xOf.length - 1] + cw + 4;
        g.append(svg('rect', { x: round(right), y: round(cy + ch / 2 - 2.6), width: 5.2, height: 5.2, fill: verdictColour(d.v.verdict) }));
        if (given(d.v.score)) g.append(text(right + 7, middleY(cy + ch / 2, type.tick), Number(d.v.score) >= 10 ? Number(d.v.score).toFixed(0) : Number(d.v.score).toPrecision(2), type.tick));
      });
      const right = xOf[xOf.length - 1] + cw + 4;
      g.append(text(right, top - 2, 'Score', type.tick));
      return top + differences.length * ch;
    },
  });

  const table = [['change', 'rsid', 'genome_pos', 'verdict', 'score', ...columns.map((c) => (c.dataset ? `${c.dataset.name}:${c.name}` : c.name))],
    ...differences.map((d, i) => [differenceName(d.v, layout), d.v.rsid, d.v.genome_pos, d.v.verdict, d.v.score,
      ...values[i].map((v) => (Number.isFinite(v.af) ? v.af.toPrecision(3) : 'NA'))])];
  const caption = `Frequency of the ${differences.length} distinct differences from the reference genome of ${setWords(alleles)} of ${gene} `
    + `${options.columns === 'groups' ? 'in each group of people of each dataset' : 'by ancestry: in each column, the highest frequency among the groups of that ancestry'}, on a log scale. `
    + 'A framed white cell: the group was examined at the position and nobody carried the difference; a hatched cell: the dataset says nothing about it there. '
    + `Differences are named by the reference base, its number in the gene on ${layout.build} and the allele's base, read along the gene. `
    + `At the right, the verdict of each difference and its score (supported from ${state.limit}). `
    + `Datasets: ${[...datasets].join('; ')}${options.datasets === 'all' ? '; frequencies of studies relayed by dbSNP are reported as frequencies only' : ''}. Judged with ${versionWords()}.`;
  return { picture, table, caption, warning };
}
