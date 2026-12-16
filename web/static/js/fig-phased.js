// Figure: alleles whose whole sequence was found on phased chromosomes of
// the 1000 Genomes panel, and how often in each of its five continental
// groups. A row per allele, coloured by frequency on a log scale, with the
// number of chromosomes in each cell where there is room. At the right,
// how many chromosomes carry the allele in all.

import { datasetWords, orderGenes, setWords, versionWords } from './fig-data.js?v=BUILD';
import { frequencyColour, frequencyKey } from './fig-populations.js?v=BUILD';
import { svg } from './dom.js?v=BUILD';
import { ANCESTRY, INK, figure, keys, middleY, onDark, round, text, textWidth } from './print.js?v=BUILD';
import { given } from './tsv.js?v=BUILD';

const GROUPS = [['AFR', 'African', 'african'], ['AMR', 'American', 'american'], ['EAS', 'East Asian', 'east_asian'], ['EUR', 'European', 'european'], ['SAS', 'South Asian', 'south_asian']];

const found = (allele) => allele.hap_status === 'found_exact' && Number(allele.hap_exact) > 0;

export const phasedFigure = {
  id: 'phased',
  name: 'Alleles on phased chromosomes',
  about: 'How often each continental group carries the whole sequence of an allele.',
  genes: 'any',
  options: [
    { id: 'rows', label: 'Rows', choices: [['found', 'every allele found'], ['haplotype', 'only those supported by haplotype only']] },
  ],
  title: (alleles, gene) => `Alleles${gene ? ` of ${gene}` : ''} found on phased chromosomes, by continental group`,
  draw,
};

/** Carriers and chromosomes in a group, from a cell such as "12/1006". */
function count(cell) {
  const match = given(cell) && String(cell).match(/^(\d+)\/(\d+)$/);
  return match ? { ac: Number(match[1]), an: Number(match[2]) } : null;
}

function draw({ alleles: chosen, gene, width, smallest, letter, title, options }) {
  const genes = orderGenes([...new Set(chosen.map((a) => a.gene))]);
  const alleles = chosen.filter(found)
    .filter((a) => options.rows === 'found' || (a.verdict === 'supported' && a.supported_by === 'haplotype'))
    .sort((a, b) => genes.indexOf(a.gene) - genes.indexOf(b.gene) || a.allele_name.localeCompare(b.allele_name, 'en', { numeric: true }));
  let warning = alleles.length ? '' : 'None of these alleles was found on phased chromosomes.';

  const picture = figure({
    width, smallest, letter, title,
    label: `Heat map of ${alleles.length} alleles by continental group`,
    legend: [{ key: frequencyKey(smallest + 1) }, { key: keys.outline('#bfbfbf'), name: 'not found' }],
    body: (g, inner, paint, type) => {
      if (!alleles.length) return 0;
      const nameWidth = Math.max(...alleles.map((a) => textWidth(a.allele_name, type.tick))) + 4;
      const totalWidth = textWidth('9999 of 5196', type.tick) + 8;
      const cw = Math.min(42, (inner - nameWidth - totalWidth) / GROUPS.length);
      const ch = type.tick * 1.35;
      const numbers = cw >= textWidth('9999', type.tick) + 3;
      if (cw < type.tick * 1.2) warning = 'The figure is too narrow for its columns: choose a wider figure.';
      const x0 = nameWidth;
      const names = GROUPS.every(([, name]) => textWidth(name, type.tick) <= cw - 2);
      GROUPS.forEach(([code, name, ancestry], k) => {
        const x = x0 + k * cw;
        g.append(text(x + cw / 2, type.tick, names ? name : code, type.tick, { anchor: 'middle' }));
        g.append(svg('rect', { x: round(x + 0.3), y: round(type.tick + 2), width: round(cw - 0.6), height: 3, fill: ANCESTRY[ancestry] }));
      });
      const top = type.tick + 7;
      g.append(text(x0 + GROUPS.length * cw + 6, type.tick, 'Chromosomes', type.tick));
      alleles.forEach((allele, i) => {
        const cy = top + i * ch;
        g.append(text(x0 - 3, middleY(cy + ch / 2, type.tick), allele.allele_name, type.tick, { anchor: 'end' }));
        GROUPS.forEach(([code, name], k) => {
          const c = count(allele[`hap_exact_${code}`]);
          const x = x0 + k * cw;
          if (!c || !c.ac) {
            g.append(svg('rect', { x: round(x + 0.6), y: round(cy + 0.6), width: round(cw - 1.2), height: round(ch - 1.2), fill: '#ffffff', stroke: '#bfbfbf', 'stroke-width': 0.5 }));
            return;
          }
          const fill = frequencyColour(c.ac / c.an);
          const cell = svg('rect', { x: round(x + 0.3), y: round(cy + 0.3), width: round(cw - 0.6), height: round(ch - 0.6), fill });
          cell.append(svg('title', {}, `${allele.allele_name} in ${name}: ${c.ac} of ${c.an} chromosomes`));
          g.append(cell);
          if (numbers) g.append(text(x + cw / 2, middleY(cy + ch / 2, type.tick), String(c.ac), type.tick, { anchor: 'middle', fill: onDark(fill) ? '#ffffff' : INK }));
        });
        g.append(text(x0 + GROUPS.length * cw + 6, middleY(cy + ch / 2, type.tick), `${allele.hap_exact} of ${allele.hap_total}`, type.tick));
      });
      return top + alleles.length * ch;
    },
  });

  const table = [['allele_name', 'gene', 'verdict', 'supported_by', 'hap_exact', 'hap_total', ...GROUPS.map(([code]) => `hap_exact_${code}`), 'hap_exact_pop_heterogeneity_p'],
    ...alleles.map((a) => [a.allele_name, a.gene, a.verdict, a.supported_by, a.hap_exact, a.hap_total, ...GROUPS.map(([code]) => a[`hap_exact_${code}`]), a.hap_exact_pop_heterogeneity_p])];
  const caption = `${setWords(alleles)}${gene ? ` of ${gene}` : ''} whose exact sequence, with all its differences and no further variant of the panel inside it, lies on phased chromosomes of the 1000 Genomes panel. `
    + 'Colour: the share of chromosomes of each continental group that carry it (log scale); number: how many chromosomes. A framed white cell: no chromosome of the group carries it. Groups: AFR African, AMR American, EAS East Asian, EUR European, SAS South Asian. '
    + `${options.rows === 'haplotype' ? 'Only alleles that frequency alone does not support are shown. ' : ''}`
    + `Judged with ${versionWords()} against ${datasetWords()}.`;
  return { picture, table, caption, warning };
}
