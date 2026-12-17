// Figure: the verdicts of the alleles, gene by gene. One bar per gene,
// split by verdict, with the number of alleles at its end; genes in
// chromosome order or by name, in one or more columns side by side.

import { GROUPS, datasetWords, genePlace, groupFill, groupKey, groupOf, orderGenes, setWords, versionWords } from './fig-data.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { axisBottom, figure, linearScale, middleY, round, text, textWidth } from './print.js?v=BUILD';
import { state } from './state.js?v=BUILD';

export const verdictsFigure = {
  id: 'verdicts',
  name: 'Verdicts by gene',
  about: 'How many alleles of each gene have each verdict.',
  genes: 'none',
  options: [
    { id: 'order', label: 'Genes', choices: [['position', 'in chromosome order'], ['name', 'by name']] },
    { id: 'columns', label: 'Columns', choices: [['auto', 'to fit the width'], ['1', 'one'], ['2', 'two'], ['3', 'three'], ['4', 'four']] },
  ],
  title: (alleles) => `Verdicts of ${alleles.length} alleles, by gene`,
  draw,
};

function draw({ alleles, width, smallest, letter, title, options }) {
  const genes = orderGenes([...new Set(alleles.map((a) => a.gene))], options.order);
  const counts = new Map(genes.map((g) => [g, Object.fromEntries(GROUPS.map((group) => [group.id, 0]))]));
  for (const allele of alleles) counts.get(allele.gene)[groupOf(allele)] += 1;
  const totals = Object.fromEntries(GROUPS.map((group) => [group.id, alleles.filter((a) => groupOf(a) === group.id).length]));
  const shown = GROUPS.filter((group) => totals[group.id] > 0);
  const columns = Math.max(1, Math.min(options.columns === 'auto' ? (width < 100 ? 1 : width < 150 ? 2 : 3) : Number(options.columns), Math.ceil(genes.length / 6)));
  const perColumn = Math.ceil(genes.length / columns);
  const most = Math.max(1, ...genes.map((g) => Object.values(counts.get(g)).reduce((a, b) => a + b, 0)));

  const picture = figure({
    width, smallest, letter, title,
    label: `Bar chart: the verdicts of ${alleles.length} alleles in ${genes.length} genes`,
    legend: (paint) => shown.map((group) => ({ key: groupKey(group, paint), name: `${group.name} (${totals[group.id]})` })),
    body: (g, inner, paint, type) => {
      const gap = 10;
      const colWidth = (inner - gap * (columns - 1)) / columns;
      const nameWidth = Math.max(...genes.map((gene) => textWidth(gene, type.tick))) + 4;
      const countWidth = textWidth(String(most), type.tick) + 3;
      const row = type.tick * 1.45;
      const bar = row * 0.7;
      const height = perColumn * row;
      let below = 0;
      for (let c = 0; c < columns; c += 1) {
        const x0 = c * (colWidth + gap);
        const [left, right] = [x0 + nameWidth, x0 + colWidth - countWidth];
        const scale = linearScale(0, most, left, right, Math.max(2, Math.round((right - left) / 40)));
        // The scale first, so that its grid lies under the bars.
        below = Math.max(below, axisBottom(g, scale, { y: height + 2, from: left, to: right, size: type.tick, grid: [0, height] }));
        genes.slice(c * perColumn, (c + 1) * perColumn).forEach((gene, i) => {
          const middle = i * row + row / 2;
          g.append(text(left - 3, middleY(middle, type.tick), gene, type.tick, { anchor: 'end' }));
          let at = 0;
          for (const group of shown) {
            const n = counts.get(gene)[group.id];
            if (!n) continue;
            const [a, b] = [scale(at), scale(at + n)];
            g.append(svg('rect', { x: round(a), y: round(middle - bar / 2), width: round(Math.max(0.3, b - a - 0.4)), height: round(bar), fill: groupFill(group, paint) }));
            at += n;
          }
          g.append(text(scale(at) + 2, middleY(middle, type.tick), String(at), type.tick));
        });
      }
      g.append(text(inner / 2, height + 2 + below + type.base, 'Alleles', type.base, { anchor: 'middle' }));
      return height + 2 + below + type.base * 1.3;
    },
  });

  const table = [['gene', 'build', ...GROUPS.map((group) => group.id), 'total'],
    ...genes.map((gene) => {
      const n = counts.get(gene);
      return [gene, genePlace(gene)?.build || '.', ...GROUPS.map((group) => n[group.id]), GROUPS.reduce((sum, group) => sum + n[group.id], 0)];
    })];
  const other = genes.filter((gene) => genePlace(gene) && genePlace(gene).build !== state.build).length;
  const caption = `Verdicts of ${setWords(alleles)} in ${genes.length} genes, judged with ${versionWords()} against ${datasetWords()}. `
    + 'Each bar counts the alleles of one gene by verdict. An allele is supported by frequency when every base it is judged by (its differences from the reference genome, and its reference bases where another allele of its gene differs) '
    + `is common in some population or has a score of at least ${state.limit}. It is supported by haplotype only when exactly one of its bases is too rare to pass, but its exact sequence, with two or more differences, lies on phased chromosomes of at least two people, more often than an arbitrary change of a real sequence would. `
    + (options.order === 'name' ? 'Genes are ordered by name.' : `Genes are in chromosome order on ${state.build}${other ? `; the ${other} genes judged on the other build follow` : ''}.`);
  return { picture, table, caption };
}
