// Figure: the alleles of one gene against its variable positions. A row
// per allele, with the tree that joins the most alike first at its left;
// a column per position where an allele differs from the reference
// genome, under the regions of the gene and the highest frequency any
// population shows for a difference there. A cell holds the allele's base,
// coloured by its verdict; a dot is the reference base. At the right, the
// weakest score of each allele.

import { BASE_VERDICTS, datasetWords, geneLayout, inGene, limits, nothing, setWords, verdictColour, versionWords } from './fig-data.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { frequencies } from './populations.js?v=BUILD';
import { GRID, INK, RULE, SOFT, axisBottom, figure, keys, logScale, middleY, onDark, round, scoreRange, sparseTicks, text, textWidth, tickNumber, tickShare } from './print.js?v=BUILD';
import { state } from './state.js?v=BUILD';
import { distances, tree } from './tree.js?v=BUILD';
import { given } from './tsv.js?v=BUILD';

export const matrixFigure = {
  id: 'matrix',
  name: 'Alleles and positions',
  about: 'The alleles of a gene at each of its variable positions.',
  genes: 'one',
  needs: (gene) => Boolean(state.genes.get(gene)?.order.length),
  options: [
    { id: 'order', label: 'Alleles', choices: [['tree', 'by likeness, with the tree'], ['name', 'by name']] },
    { id: 'columns', label: 'Positions', choices: [['differ', 'where a shown allele differs'], ['all', 'every variable position of the gene']] },
  ],
  title: (alleles, gene) => `${alleles.length} alleles of ${gene} at its variable positions`,
  draw,
};

const isReference = (cell) => cell.carries === 'reference';

function draw({ alleles: chosen, gene: name, width, smallest, letter, title, options }) {
  const gene = state.genes.get(name);
  const layout = geneLayout(name);
  const alleles = chosen.filter((a) => gene.cells.has(a.allele_name));
  const sites = gene.order.filter((site) => options.columns === 'all'
    || alleles.some((a) => { const cell = gene.cells.get(a.allele_name).get(site.pos); return cell && !isReference(cell); }));
  const shape = options.order === 'tree' && alleles.length > 2 ? tree(distances(name, alleles)) : null;
  const rows = shape ? shape.order.map((i) => alleles[i]) : alleles;
  const numberOf = (site) => (layout ? layout.base(site.pos) : site.number);
  const regionOf = (site) => (layout?.regions || []).find(([, a, b]) => numberOf(site) >= a && numberOf(site) <= b)?.[0] || '';
  // The highest frequency any population shows for a difference of the
  // shown alleles at each position.
  const highest = sites.map((site) => Math.max(0, ...alleles.map((a) => gene.cells.get(a.allele_name).get(site.pos))
    .filter((cell) => cell && !isReference(cell)).flatMap((cell) => frequencies(cell).map((f) => f.af))));
  const cellOf = (allele, site) => gene.cells.get(allele.allele_name).get(site.pos);
  const used = new Set();
  let unsupportedReference = '';
  let uncovered = false;
  for (const a of rows) {
    for (const site of sites) {
      const cell = cellOf(a, site);
      if (!cell) uncovered = true;
      else if (!isReference(cell)) used.add(cell.verdict);
      else if (cell.verdict !== 'supported') unsupportedReference ||= cell.verdict;
    }
  }
  const onlyHaplotype = (a) => a.verdict === 'supported' && a.supported_by === 'haplotype';
  const byHaplotype = rows.some(onlyHaplotype);
  const [LOW, HIGH] = scoreRange(rows.map((a) => Number(a.min_score)), state.limit);

  if (!rows.length || !sites.length) return nothing(width, smallest, letter, title, 'None of these alleles differs from the reference genome in this gene.');
  const picture = figure({
    width, smallest, letter, title,
    label: `Grid of ${rows.length} alleles of ${name} at ${sites.length} variable positions`,
    legend: [
      ...BASE_VERDICTS.filter((v) => used.has(v.id)).map((v) => ({ key: keys.box(v.colour), name: `difference, ${v.name}` })),
      { key: keys.glyph('·', smallest + 3, '#8c8c8c'), name: 'reference base' },
      unsupportedReference ? { key: keys.outline(verdictColour(unsupportedReference)), name: 'reference base not supported' } : null,
      uncovered ? { key: keys.outline('#d0d0d0'), name: 'not covered by the allele' } : null,
      byHaplotype ? { key: keys.ring(INK), name: 'supported by haplotype only' } : null,
      { key: keys.dash(SOFT), name: `limits of the verdict (${state.limit} and 0.1)` },
      ...(layout?.regions.length ? [{ key: keys.box('#d9d9d9'), name: 'CDR' }, { key: keys.box('#f2f2f2', '#bfbfbf'), name: 'FR' }] : []),
    ],
    body: (g, inner, paint, type) => {
      const treeWidth = shape ? Math.min(40, inner * 0.08) : 0;
      const nameWidth = Math.max(...rows.map((a) => textWidth(a.allele_name, type.tick))) + 4;
      const scoreWidth = Math.min(120, Math.max(60, inner * 0.18));
      const gap = 6;
      const free = inner - treeWidth - nameWidth - gap - scoreWidth;
      const cw = Math.max(2, Math.min(16, free / Math.max(1, sites.length)));
      const ch = Math.max(type.tick * 1.3, Math.min(cw, 10));
      const letters = cw >= type.tick * 0.75;
      const x0 = treeWidth + nameWidth;
      const cellsRight = x0 + cw * sites.length;
      // Above the cells, from the top: the regions, the highest frequency,
      // the numbers of the positions.
      let y = 0;
      if (layout?.regions.length) {
        const band = type.tick * 1.5;
        let start = 0;
        for (let k = 1; k <= sites.length; k += 1) {
          if (k < sites.length && regionOf(sites[k]) === regionOf(sites[start])) continue;
          const region = regionOf(sites[start]);
          const [a, b] = [x0 + start * cw, x0 + k * cw];
          if (region) {
            const cdr = region.startsWith('CDR');
            g.append(svg('rect', { x: round(a + 0.3), y: 0, width: round(b - a - 0.6), height: round(band - 2), fill: cdr ? '#d9d9d9' : '#f2f2f2' }));
            if (textWidth(region, type.tick) <= b - a - 1) g.append(text((a + b) / 2, middleY((band - 2) / 2, type.tick), region, type.tick, { anchor: 'middle' }));
          }
          start = k;
        }
        y = band;
      }
      const barHeight = type.tick * 2.6;
      const bars = logScale(1e-4, 1, y + barHeight, y);
      for (const t of [1e-4, 1e-2, 1]) {
        g.append(svg('line', { x1: round(x0 - 2), x2: round(cellsRight), y1: round(bars(t)), y2: round(bars(t)), stroke: GRID, 'stroke-width': 0.5 }));
        g.append(text(x0 - 3, middleY(bars(t), type.tick), tickShare(t), type.tick, { anchor: 'end' }));
      }
      sites.forEach((site, k) => {
        if (highest[k] > 0) g.append(svg('rect', { x: round(x0 + k * cw + cw * 0.2), y: round(bars(Math.max(1e-4, highest[k]))), width: round(cw * 0.6), height: round(y + barHeight - bars(Math.max(1e-4, highest[k]))), fill: RULE }));
      });
      g.append(text(x0 - 3 - textWidth('100%', type.tick) - 3, middleY(y + barHeight / 2, type.tick), 'Highest frequency', type.tick, { anchor: 'end', fill: SOFT }));
      y += barHeight + 3;
      const numberHeight = Math.max(...sites.map((site) => textWidth(String(numberOf(site)), type.tick)));
      // A number for every column where they fit side by side, else for
      // every second or third.
      const every = Math.max(1, Math.ceil((type.tick * 1.1) / cw));
      sites.forEach((site, k) => {
        if (k % every === 0) g.append(text(x0 + k * cw + cw / 2 + type.tick * 0.35, y + numberHeight, String(numberOf(site)), type.tick, { anchor: 'start', rotate: -90 }));
      });
      g.append(text(x0 - 3, y + numberHeight, layout ? 'Base of the gene' : 'Base of the allele', type.tick, { anchor: 'end', fill: SOFT }));
      y += numberHeight + 3;
      const top = y;

      // The cells.
      rows.forEach((allele, i) => {
        const cy = top + i * ch;
        g.append(text(x0 - 3, middleY(cy + ch / 2, type.tick), allele.allele_name, type.tick, { anchor: 'end' }));
        sites.forEach((site, k) => {
          const cell = cellOf(allele, site);
          const cx = x0 + k * cw;
          if (!cell) {
            g.append(svg('rect', { x: round(cx + 0.4), y: round(cy + 0.4), width: round(cw - 0.8), height: round(ch - 0.8), fill: 'none', stroke: '#d0d0d0', 'stroke-width': 0.4 }));
          } else if (isReference(cell)) {
            if (cell.verdict !== 'supported') g.append(svg('rect', { x: round(cx + 0.6), y: round(cy + 0.6), width: round(cw - 1.2), height: round(ch - 1.2), fill: 'none', stroke: verdictColour(cell.verdict), 'stroke-width': 0.9 }));
            g.append(svg('circle', { cx: round(cx + cw / 2), cy: round(cy + ch / 2), r: round(Math.min(0.7, cw / 5)), fill: '#8c8c8c' }));
          } else {
            const fill = verdictColour(cell.verdict);
            const box = svg('rect', { x: round(cx + 0.25), y: round(cy + 0.25), width: round(cw - 0.5), height: round(ch - 0.5), fill });
            box.append(svg('title', {}, `${allele.allele_name}: ${cell.reference_bases}>${cell.query_variant} at ${cell.genome_pos}, ${cell.verdict}${given(cell.score) ? `, score ${cell.score}` : ''}`));
            g.append(box);
            if (letters) g.append(text(cx + cw / 2, middleY(cy + ch / 2, type.tick), inGene(cell.query_variant, gene.strand) || '-', type.tick, { anchor: 'middle', fill: onDark(fill) ? '#ffffff' : INK }));
          }
        });
      });
      const bottom = top + rows.length * ch;

      // The tree, from its root at the left to the leaves at the names.
      if (shape) {
        for (const [ax, ay, bx, by] of shape.lines) {
          g.append(svg('line', { x1: round(ax * (treeWidth - 3)), x2: round(bx * (treeWidth - 3)), y1: round(top + ay * ch), y2: round(top + by * ch), stroke: RULE, 'stroke-width': 0.5, 'stroke-linecap': 'square' }));
        }
      }

      // The weakest score of each allele.
      const [s0, s1] = [cellsRight + gap + 4, Math.min(inner - 2, cellsRight + gap + scoreWidth)];
      const scale = logScale(LOW, HIGH, s0, s1);
      for (const t of scale.ticks) g.append(svg('line', { x1: round(scale(t)), x2: round(scale(t)), y1: round(top), y2: round(bottom), stroke: GRID, 'stroke-width': 0.5 }));
      for (const [score] of limits()) g.append(svg('line', { x1: round(scale(score)), x2: round(scale(score)), y1: round(top), y2: round(bottom), stroke: SOFT, 'stroke-width': 0.6, 'stroke-dasharray': '2.5 2' }));
      rows.forEach((allele, i) => {
        if (!given(allele.min_score)) return;
        const [cx, cy] = [scale(Number(allele.min_score)), top + i * ch + ch / 2];
        g.append(svg('circle', { cx: round(cx), cy: round(cy), r: Math.min(1.9, ch / 3), fill: verdictColour(allele.verdict) }));
        if (onlyHaplotype(allele)) g.append(svg('circle', { cx: round(cx), cy: round(cy), r: Math.min(1.9, ch / 3) + 0.8, fill: 'none', stroke: INK, 'stroke-width': 0.45 }));
      });
      const ticks = sparseTicks(scale, s1 - s0, type.tick);
      const below = axisBottom(g, scale, { y: bottom + 2, from: s0, to: s1, ticks, label: tickNumber, size: type.tick, name: 'Weakest score', nameSize: type.small });
      return bottom + 2 + below;
    },
  });

  const table = [['allele_name', 'verdict', 'min_score', ...sites.map((site) => `${numberOf(site)}:${site.pos}`)],
    ...rows.map((a) => [a.allele_name, a.verdict, a.min_score, ...sites.map((site) => {
      const cell = cellOf(a, site);
      return !cell ? '' : isReference(cell) ? `=${cell.verdict === 'supported' ? '' : `:${cell.verdict}`}` : `${inGene(cell.query_variant, gene.strand)}:${cell.verdict}`;
    })])];
  const caption = `${setWords(rows)} of ${name} at ${sites.length} ${options.columns === 'all' ? 'variable positions of the gene' : 'positions where one of them differs from the reference genome'}${layout ? `, numbered from the first base of the gene on ${layout.build}` : ''}. `
    + 'A filled cell is a difference, with the allele\'s base, coloured by its verdict; a dot is the reference base, framed where that base is not supported at this position. '
    + `${layout?.regions.length ? 'The regions above the grid are the framework (FR) and complementarity-determining (CDR) regions, placed from the conserved cysteines and tryptophan; they can be off by a codon. ' : ''}`
    + 'The bars give the highest frequency any population shows for a difference at the position (log scale). '
    + `At the right, the weakest score among the bases each allele is judged by, with the limits of the verdict (${state.limit} and 0.1) dashed. `
    + `${shape ? 'The tree joins the alleles that differ at the fewest of these positions first (average linkage). ' : ''}`
    + `Judged with ${versionWords()} against ${datasetWords(layout?.build || state.build)}.`;
  return { picture, table, caption };
}
