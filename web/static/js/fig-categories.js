// Figure: the differences of each gene by category, a column of bars for
// each category. Every bar starts from the baseline of its own column, so
// that a category can be compared from gene to gene without reading the
// parts of a stacked bar. The categories are the verdicts of the
// differences, or what the population data show about them.

import { BASE_VERDICTS, datasetWords, differencesOf, genePlace, orderGenes, setWords, versionWords } from './fig-data.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { VERDICT, axisBottom, figure, linearScale, middleY, ramp, round, text, textWidth, wrap } from './print.js?v=BUILD';
import { state } from './state.js?v=BUILD';

// What the data show about a difference, from the strongest evidence to
// none, in one hue from dark to light; no data in grey.
const SHOWN = [
  ['common', 'shown to reach 1%', (v) => v.class === 'common'],
  ['common_not_demonstrated', 'frequent, not shown to reach 1%', (v) => v.data_show === 'common_not_demonstrated'],
  ['rare_in_every_population', 'rare in every population', (v) => v.data_show === 'rare_in_every_population'],
  ['single_observation', 'seen once', (v) => v.data_show === 'single_observation'],
  ['never_observed', 'never seen', (v) => v.data_show === 'never_observed'],
  ['no_population_data', 'no population data', (v) => v.data_show === 'no_population_data' || v.class === 'not_assessed'],
].map(([id, name, test], k, all) => ({ id, name, test, colour: id === 'no_population_data' ? VERDICT.not_assessed : ramp(0.95 - (0.7 * k) / (all.length - 2), '#a9c8ef', '#16407d') }));

const VERDICTS = BASE_VERDICTS.map((v) => ({ id: v.id, name: v.name, colour: v.colour, test: (d) => d.verdict === v.id }));

export const categoriesFigure = {
  id: 'categories',
  name: 'Differences per gene, by category',
  about: 'How many differences of each gene fall in each verdict, or in each kind of population evidence.',
  genes: 'none',
  options: [
    { id: 'by', label: 'Categories', choices: [['verdict', 'verdict of the difference'], ['data', 'what the population data show']] },
    { id: 'count', label: 'Count', choices: [['distinct', 'each difference once'], ['alleles', 'once for every allele that has it']] },
    { id: 'scale', label: 'Scale', choices: [['shared', 'the same for every column'], ['own', 'each column its own']] },
    { id: 'order', label: 'Genes', choices: [['position', 'in chromosome order'], ['name', 'by name']] },
  ],
  title: (alleles, gene, options) => `${options.count === 'alleles' ? 'Differences' : 'Distinct differences'} of ${alleles.length} alleles, by ${options.by === 'data' ? 'population evidence' : 'verdict'} and gene`,
  draw,
};

function draw({ alleles, width, smallest, letter, title, options }) {
  const all = options.by === 'data' ? SHOWN : VERDICTS;
  // Each counted difference with its gene: once, or once per allele.
  const rows = options.count === 'alleles'
    ? alleles.flatMap((a) => state.variants.get(a.allele_name) || [])
    : differencesOf(alleles).map((d) => d.v);
  const genes = orderGenes([...new Set(rows.map((v) => v.gene))], options.order);
  const categories = all.filter((c) => rows.some(c.test));
  const columns = [{ id: 'all', name: 'all differences', colour: '#595959', test: () => true }, ...categories];
  const counts = new Map(genes.map((gene) => [gene, columns.map(() => 0)]));
  for (const v of rows) columns.forEach((c, k) => { if (c.test(v)) counts.get(v.gene)[k] += 1; });
  const totals = columns.map((_, k) => genes.reduce((sum, gene) => sum + counts.get(gene)[k], 0));
  const most = columns.map((_, k) => Math.max(1, ...genes.map((gene) => counts.get(gene)[k])));
  const shared = Math.max(...most.slice(1), 1);
  const word = options.count === 'alleles' ? 'differences' : 'distinct differences';

  const picture = figure({
    width, smallest, letter, title,
    label: `Bar charts: the ${word} of ${genes.length} genes by ${options.by === 'data' ? 'population evidence' : 'verdict'}`,
    body: (g, inner, paint, type) => {
      const nameWidth = Math.max(...genes.map((gene) => textWidth(gene, type.tick))) + 4;
      const gap = 8;
      const colWidth = (inner - nameWidth - gap * (columns.length - 1)) / columns.length;
      const row = type.tick * 1.45;
      const bar = row * 0.66;
      // The heads of the columns: the category, and how many in all.
      const heads = columns.map((c, k) => [...wrap(c.name, type.tick, colWidth), `(${totals[k]})`]);
      const headLines = Math.max(...heads.map((h) => h.length));
      heads.forEach((lines, k) => {
        const x = nameWidth + k * (colWidth + gap);
        lines.forEach((line, i) => g.append(text(x, type.tick * (1 + i * 1.2) + (headLines - lines.length) * type.tick * 1.2, line, type.tick)));
        g.append(svg('rect', { x: round(x), y: round(headLines * type.tick * 1.2 + 2), width: round(colWidth), height: 2, fill: columns[k].colour }));
      });
      const top = headLines * type.tick * 1.2 + 7;
      const height = genes.length * row;
      let below = 0;
      columns.forEach((c, k) => {
        const x = nameWidth + k * (colWidth + gap);
        const room = colWidth - textWidth(String(most[k]), type.tick) - 3;
        const scale = linearScale(0, k === 0 || options.scale === 'own' ? most[k] : shared, x, x + room, Math.max(2, Math.round(room / 28)));
        scale.ticks = scale.ticks.filter((t) => Number.isInteger(t));
        below = Math.max(below, axisBottom(g, scale, { y: top + height + 1, from: x, to: x + room, size: type.tick, grid: [top, top + height] }));
        genes.forEach((gene, i) => {
          const n = counts.get(gene)[k];
          const middle = top + i * row + row / 2;
          if (!n) return;
          const right = scale(n);
          const box = svg('rect', { x: round(x), y: round(middle - bar / 2), width: round(Math.max(0.6, right - x)), height: round(bar), fill: c.colour });
          box.append(svg('title', {}, `${gene}: ${n} ${c.name}`));
          g.append(box);
          g.append(text(right + 2, middleY(middle, type.tick), String(n), type.tick));
        });
      });
      genes.forEach((gene, i) => g.append(text(nameWidth - 4, middleY(top + i * row + row / 2, type.tick), gene, type.tick, { anchor: 'end' })));
      g.append(text(nameWidth + (inner - nameWidth) / 2, top + height + 1 + below + type.base, options.count === 'alleles' ? 'Differences (counted once for every allele)' : 'Distinct differences', type.base, { anchor: 'middle' }));
      return top + height + 1 + below + type.base * 1.3;
    },
  });

  const table = [['gene', 'build', ...columns.map((c) => c.id)], ...genes.map((gene) => [gene, genePlace(gene)?.build || '.', ...counts.get(gene)]), ['all genes', '.', ...totals]];
  const meaning = options.by === 'data'
    ? 'Categories: shown to reach 1% (an exact binomial test in some population, Bonferroni-corrected, or dbSNP\'s COMMON flag); frequent but not shown to reach 1%; rare in every population; seen only once; never seen by any dataset that examines every position; no population data for the position. '
    : `Categories: the verdict of each difference (supported from a score of ${state.limit}, needs confirmation up to 0.1, inconclusive between; not assessed where no population data could be read). `;
  const caption = `The ${word} from the reference genome of ${setWords(alleles)}, in the ${genes.length} genes where they have any, counted by category, with a column of bars for each category and the first column for all of them. `
    + `${options.count === 'alleles' ? 'A difference is counted once for every allele that has it. ' : 'A difference shared by several alleles of a gene is counted once. '}`
    + meaning
    + `${options.scale === 'own' ? 'Each column has its own scale. ' : 'The category columns share one scale; the first has its own. '}`
    + `${options.order === 'name' ? 'Genes are ordered by name. ' : `Genes are in chromosome order on ${state.build}, those judged on the other build last. `}`
    + `Judged with ${versionWords()} against ${datasetWords()}.`;
  return { picture, table, caption };
}

