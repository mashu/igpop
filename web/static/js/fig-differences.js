// Figures: how many differences from the reference genome the alleles
// have, or how many of them are not supported by themselves. Above, the
// alleles of the set by that number, split by verdict; below, the same
// columns gene by gene, as a grid with the number of alleles in each cell.
// The columns of the two line up, so that a gene can be read against the
// whole set.

import { GROUPS, datasetWords, genePlace, groupFill, groupKey, groupOf, orderGenes, setWords, versionWords } from './fig-data.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { INK, RULE, axisLeft, axisLeftWidth, figure, linearScale, middleY, onDark, ramp, rampKey, round, text, textWidth } from './print.js?v=BUILD';
import { state } from './state.js?v=BUILD';

const SHOW = { id: 'show', label: 'Show', choices: [['both', 'all alleles and each gene'], ['all', 'all alleles only'], ['genes', 'each gene only']] };
const ORDER = { id: 'order', label: 'Genes', choices: [['position', 'in chromosome order'], ['name', 'by name']] };
const placed = (alleles) => alleles.filter((a) => a.verdict !== 'not_placed');
const differencesOfAllele = (a) => state.variants.get(a.allele_name) || [];

export const differencesFigure = {
  id: 'differences',
  name: 'Differences per allele',
  about: 'Alleles by their number of differences from the reference, in all and gene by gene.',
  genes: 'none',
  options: [
    SHOW,
    { id: 'kind', label: 'Count', choices: [['all', 'every difference'], ['SNV', 'single-base differences only']] },
    { id: 'tail', label: 'Columns', choices: [['auto', 'one per number, up to 15'], ['10', 'one per number, up to 10'], ['5', 'one per number, up to 5']] },
    ORDER,
  ],
  title: (alleles, gene, options) => `Number of ${options.kind === 'SNV' ? 'single-base differences' : 'differences'} from the reference genome of ${placed(alleles).length} alleles`,
  draw: (args) => draw(args, false),
};

export const unsupportedFigure = {
  id: 'unsupported',
  name: 'Unsupported differences per allele',
  about: 'Alleles by how many of their differences are not supported by themselves.',
  genes: 'none',
  options: [
    SHOW,
    { id: 'tail', label: 'Columns', choices: [['5', 'up to 5 or more'], ['10', 'up to 10 or more'], ['auto', 'one per number, up to 15']] },
    ORDER,
  ],
  title: (alleles) => `Unsupported differences of ${placed(alleles).filter((a) => differencesOfAllele(a).length).length} alleles`,
  draw: (args) => draw(args, true),
};

const GREY = (t) => ramp(t, '#d6d6d6', '#262626');

function draw({ alleles: chosen, width, smallest, letter, title, options }, unsupported) {
  // Counting unsupported differences, an allele without differences has
  // none to count: it is left out, as on the Alleles tab.
  const alleles = placed(chosen).filter((a) => !unsupported || differencesOfAllele(a).length);
  const unplaced = chosen.length - placed(chosen).length;
  const identical = unsupported ? placed(chosen).length - alleles.length : 0;
  const countOf = (a) => differencesOfAllele(a).filter((v) => (unsupported ? v.verdict !== 'supported' : options.kind !== 'SNV' || v.type === 'SNV')).length;
  const counts = new Map(alleles.map((a) => [a.allele_name, countOf(a)]));
  const most = Math.max(0, ...counts.values());
  // A fixed number of columns pools everything from the last one on; with
  // "up to 15", the columns end at the largest number.
  const cap = options.tail === 'auto' ? Math.min(most, 15) : Number(options.tail);
  const pooled = options.tail === 'auto' ? most > cap : true;
  const columns = Array.from({ length: cap + 1 }, (_, k) => k);
  const columnOf = (a) => Math.min(cap, counts.get(a.allele_name));
  const columnName = (k) => (pooled && k === cap ? `${k}+` : String(k));
  const genes = orderGenes([...new Set(alleles.map((a) => a.gene))], options.order);
  const grid = new Map(genes.map((g) => [g, columns.map(() => 0)]));
  for (const a of alleles) grid.get(a.gene)[columnOf(a)] += 1;
  const stacks = columns.map((k) => Object.fromEntries(GROUPS.map((group) => [group.id, alleles.filter((a) => columnOf(a) === k && groupOf(a) === group.id).length])));
  const heights = stacks.map((s) => Object.values(s).reduce((x, y) => x + y, 0));
  const shown = GROUPS.filter((group) => alleles.some((a) => groupOf(a) === group.id));
  const busiest = Math.max(1, ...[...grid.values()].flat());
  const shade = (n) => GREY(Math.log(1 + n) / Math.log(1 + busiest));
  const showAll = options.show !== 'genes';
  const showGenes = options.show !== 'all';
  const kind = unsupported ? 'unsupported differences' : options.kind === 'SNV' ? 'single-base differences' : 'differences';
  const median = (values) => {
    const sorted = [...values].sort((a, b) => a - b);
    const m = Math.floor(sorted.length / 2);
    return sorted.length ? (sorted.length % 2 ? sorted[m] : (sorted[m - 1] + sorted[m]) / 2) : NaN;
  };

  const picture = figure({
    width, smallest, letter, title,
    label: `Alleles by their number of ${kind}${showGenes ? ', in all and gene by gene' : ''}`,
    legend: (paint) => [
      ...(showAll ? shown.map((group) => ({ key: groupKey(group, paint), name: group.name })) : []),
      showGenes ? { key: rampKey([[0, '1'], [1, String(busiest)]], GREY, 'Alleles of the gene', smallest + 1, 60) } : null,
    ],
    body: (g, inner, paint, type) => {
      const nameWidth = showGenes ? Math.max(...genes.map((gene) => textWidth(gene, type.tick))) + 4 : 0;
      const histogramHeight = Math.max(70, Math.min(140, inner * 0.3));
      // Room above the tallest bar for its number.
      const headroom = type.tick * 1.5;
      const ys = linearScale(0, Math.max(...heights, 1), headroom + histogramHeight, headroom, 4);
      const axisWidth = showAll ? axisLeftWidth(ys.ticks.map(String), type.tick, type.base) : 0;
      const x0 = Math.max(nameWidth, axisWidth) + 2;
      const totalWidth = showGenes ? Math.max(textWidth('Alleles', type.tick), ...genes.map((gene) => textWidth(String(grid.get(gene).reduce((a, b) => a + b, 0)), type.tick))) + 6 : 0;
      const cw = Math.min(32, (inner - x0 - totalWidth) / columns.length);
      const ch = type.tick * 1.4;
      let y = 0;

      // All alleles: one stacked bar per number of differences.
      if (showAll) {
        const written = [];
        axisLeft(g, ys, { x: x0, from: headroom, to: headroom + histogramHeight, size: type.tick, name: 'Alleles', nameSize: type.base, grid: [x0, x0 + cw * columns.length] });
        columns.forEach((k) => {
          let stacked = 0;
          for (const group of shown) {
            const n = stacks[k][group.id];
            if (!n) continue;
            const [top, bottom] = [ys(stacked + n), ys(stacked)];
            g.append(svg('rect', { x: round(x0 + k * cw + cw * 0.12), y: round(top), width: round(cw * 0.76), height: round(Math.max(0.3, bottom - top - 0.3)), fill: groupFill(group, paint) }));
            stacked += n;
          }
          // The number of a bar over it, unless it would run into one
          // already written.
          const words = String(heights[k]);
          const [half, at, base] = [textWidth(words, type.tick) / 2, x0 + k * cw + cw / 2, ys(heights[k]) - 2];
          const clash = written.some((w) => Math.abs(w.at - at) < w.half + half + 1 && Math.abs(w.base - base) < type.tick);
          if (heights[k] && !clash && at + half <= x0 + cw * columns.length + totalWidth) {
            g.append(text(at, base, words, type.tick, { anchor: 'middle' }));
            written.push({ at, half, base });
          }
        });
        g.append(svg('line', { x1: round(x0), x2: round(x0 + cw * columns.length), y1: round(headroom + histogramHeight), y2: round(headroom + histogramHeight), stroke: RULE, 'stroke-width': 0.5 }));
        y = headroom + histogramHeight + 2;
      }

      // The numbers of differences, shared by both parts.
      columns.forEach((k) => g.append(text(x0 + k * cw + cw / 2, y + type.tick, columnName(k), type.tick, { anchor: 'middle' })));
      g.append(text(x0 + (cw * columns.length) / 2, y + type.tick * 1.3 + type.base, unsupported ? 'Unsupported differences in the allele' : `${kind[0].toUpperCase()}${kind.slice(1)} from the reference genome`, type.base, { anchor: 'middle' }));
      y += type.tick * 1.3 + type.base * 1.5;

      // Each gene: a row of cells with the number of its alleles.
      if (showGenes) {
        y += 2;
        g.append(text(x0 + cw * columns.length + 4, y - 2, 'Alleles', type.tick));
        genes.forEach((gene, i) => {
          const cy = y + i * ch;
          g.append(text(x0 - 3, middleY(cy + ch / 2, type.tick), gene, type.tick, { anchor: 'end' }));
          // A faint line under every row, to follow it across.
          g.append(svg('line', { x1: round(x0), x2: round(x0 + cw * columns.length), y1: round(cy + ch), y2: round(cy + ch), stroke: '#ececec', 'stroke-width': 0.4 }));
          const row = grid.get(gene);
          row.forEach((n, k) => {
            const box = { x: round(x0 + k * cw + 0.3), y: round(cy + 0.3), width: round(cw - 0.6), height: round(ch - 0.6) };
            if (!n) return;
            const fill = shade(n);
            g.append(svg('rect', { ...box, fill }));
            if (textWidth(String(n), type.tick) <= cw - 1) g.append(text(x0 + k * cw + cw / 2, middleY(cy + ch / 2, type.tick), String(n), type.tick, { anchor: 'middle', fill: onDark(fill) ? '#ffffff' : INK }));
          });
          g.append(text(x0 + cw * columns.length + 4, middleY(cy + ch / 2, type.tick), String(row.reduce((a, b) => a + b, 0)), type.tick));
        });
        y += genes.length * ch;
      }
      return y;
    },
  });

  const table = [['gene', 'build', 'alleles', 'median', ...columns.map(columnName)],
    ...genes.map((gene) => {
      const values = alleles.filter((a) => a.gene === gene).map((a) => counts.get(a.allele_name));
      return [gene, genePlace(gene)?.build || '.', values.length, median(values), ...grid.get(gene)];
    }),
    ['all genes', '.', alleles.length, median([...counts.values()]), ...heights]];
  const what = unsupported
    ? `Alleles by the number of their differences from the reference genome that are not supported by themselves: neither shown to be common nor scoring at least ${state.limit}. `
      + `${setWords(alleles)} in ${genes.length} genes with at least one difference (median ${median([...counts.values()])}). `
    : `Number of ${kind} from the reference genome of ${setWords(alleles)} in ${genes.length} genes (median ${median([...counts.values()])}). `;
  const caption = what
    + `${showAll ? `Above: all these alleles by their number of ${kind}, each bar split by the verdict of the alleles. ` : ''}`
    + `${unsupported && showAll ? 'An allele with unsupported differences can still be supported, when its exact sequence was found on phased chromosomes. ' : ''}`
    + `${showGenes ? `${showAll ? 'Below' : 'Rows'}: the alleles of each gene in the same columns, with their number in each cell and in all at the right; the darker a cell, the more alleles. ` : ''}`
    + `${pooled ? `The last column pools the alleles with ${cap} or more. ` : ''}`
    + `${unsupported ? 'Reference bases an allele is judged by are not counted here. ' : options.kind === 'SNV' ? 'Insertions and deletions are not counted. ' : 'An insertion or a deletion counts as one difference. '}`
    + 'Bases an allele does not reach at its ends are not counted as differences. '
    + `${showGenes ? (options.order === 'name' ? 'Genes are ordered by name. ' : `Genes are in chromosome order on ${state.build}, those judged on the other build last. `) : ''}`
    + `Judged with ${versionWords()} against ${datasetWords()}.`
    + `${identical ? ` ${identical} allele${identical === 1 ? ' has' : 's have'} no difference from the reference genome and ${identical === 1 ? 'is' : 'are'} not shown.` : ''}`
    + `${unplaced ? ` ${unplaced} allele${unplaced === 1 ? ' was' : 's were'} not placed on a gene and ${unplaced === 1 ? 'is' : 'are'} not counted.` : ''}`;
  return { picture, table, caption };
}
