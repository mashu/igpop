// The tab of figures for print: a figure chosen from a list, the alleles
// and gene it shows, its size and type, a preview on white paper, and the
// files to save: the picture as SVG or PNG, the numbers behind it as a
// table, and a caption to start from.

import { $, download, el, hint } from './dom.js?v=BUILD';
import { SETS, chosenAlleles, orderGenes } from './fig-data.js?v=BUILD';
import { alongFigure } from './fig-along.js?v=BUILD';
import { categoriesFigure } from './fig-categories.js?v=BUILD';
import { differencesFigure, unsupportedFigure } from './fig-differences.js?v=BUILD';
import { evidenceFigure } from './fig-evidence.js?v=BUILD';
import { offendersFigure } from './fig-offenders.js?v=BUILD';
import { locusFigure } from './fig-locus.js?v=BUILD';
import { matrixFigure } from './fig-matrix.js?v=BUILD';
import { phasedFigure } from './fig-phased.js?v=BUILD';
import { populationsFigure } from './fig-populations.js?v=BUILD';
import { scoreFigure } from './fig-score.js?v=BUILD';
import { verdictsFigure } from './fig-verdicts.js?v=BUILD';
import { MM, pngFile, svgFile } from './print.js?v=BUILD';
import { on, state } from './state.js?v=BUILD';

// In the order a paper would show them: the set, its genes, the evidence.
const FIGURES = [verdictsFigure, differencesFigure, unsupportedFigure, offendersFigure, categoriesFigure, evidenceFigure, locusFigure, matrixFigure, alongFigure, populationsFigure, phasedFigure, scoreFigure];

const WIDTHS = [['89', 'one column, 89 mm'], ['120', 'one and a half columns, 120 mm'], ['183', 'full page width, 183 mm']];
const TYPES = [['7', '7 to 9 pt'], ['8', '8 to 10 pt'], ['6', '6 to 8 pt (below what most journals accept)']];

// What was chosen, kept while the page is open: for every figure its own
// options and, once edited, its own title.
const chosen = { figure: FIGURES[0].id, set: 'all', gene: '', width: '89', smallest: '7', letter: '', titles: {}, options: {} };
let drawn = null;

/** The figures this run can draw. */
const available = () => FIGURES.filter((f) => !f.available || f.available());
const figureOf = (id) => available().find((f) => f.id === id) || available()[0];

/** The options of a figure as chosen, each its first choice until changed. */
function optionsOf(figure) {
  chosen.options[figure.id] ||= Object.fromEntries((figure.options || []).map((o) => [o.id, o.choices[0][0]]));
  return chosen.options[figure.id];
}

/** The genes a figure can be drawn for, in chromosome order. */
function genesFor(figure) {
  const genes = orderGenes([...new Set(chosenAlleles(chosen.set).map((a) => a.gene))]);
  return figure.needs ? genes.filter((gene) => figure.needs(gene)) : genes;
}

const select = (label, value, choices, change) => el('label', { 'data-name': label }, label,
  el('select', { onchange: (event) => change(event.target.value) },
    choices.map(([v, name]) => el('option', { value: v, text: name, selected: v === value ? true : null }))));

/** A file name of letters, digits and dashes only. */
const fileName = (...parts) => parts.filter(Boolean).join('_').replace(/[^A-Za-z0-9._-]+/g, '-');

function controls(figure, genes) {
  const options = optionsOf(figure);
  const titleBox = el('input', { type: 'text', value: chosen.titles[figure.id] ?? drawn?.autoTitle ?? '', 'aria-label': 'Title of the figure', placeholder: 'no title' });
  titleBox.addEventListener('change', () => { chosen.titles[figure.id] = titleBox.value; renderFigures(); });
  const letterBox = el('input', { type: 'text', value: chosen.letter, size: 2, maxlength: 2, 'aria-label': 'Panel letter', placeholder: 'a' });
  letterBox.addEventListener('change', () => { chosen.letter = letterBox.value.trim(); renderFigures(); });
  return el('div', { class: 'fig-options' },
    select('Alleles', chosen.set, SETS, (v) => { chosen.set = v; renderFigures(); }),
    figure.genes === 'none' ? null : select('Gene', chosen.gene, [...(figure.genes === 'any' ? [['', 'all genes']] : []), ...genes.map((g) => [g, g])], (v) => { chosen.gene = v; renderFigures(); }),
    (figure.options || []).map((o) => select(o.label, options[o.id], o.choices, (v) => { options[o.id] = v; renderFigures(); })),
    select('Width', chosen.width, WIDTHS, (v) => { chosen.width = v; renderFigures(); }),
    select('Type', chosen.smallest, TYPES, (v) => { chosen.smallest = v; renderFigures(); }),
    el('label', { class: 'fig-title', 'data-name': 'Title' }, 'Title', titleBox),
    el('label', { 'data-name': 'Panel letter' }, 'Panel letter', letterBox));
}

/** The figures as a compact list of names; what the chosen one shows
 *  stands under the list. */
function picker(figure) {
  return el('div', { class: 'fig-pick-wrap' },
    el('div', { class: 'fig-pick', role: 'group', 'aria-label': 'Figure' },
      available().map((f) => el('button', {
        type: 'button', 'aria-pressed': String(f.id === figure.id), title: f.about, text: f.name,
        onclick: () => { chosen.figure = f.id; renderFigures(); },
      }))),
    el('p', { class: 'fig-about muted', text: figure.about }));
}

async function save(kind) {
  if (!drawn) return;
  const name = fileName(state.prefix, drawn.figure.id, drawn.gene);
  if (kind === 'svg') download(`${name}.svg`, new Blob([svgFile(drawn.picture)], { type: 'image/svg+xml' }));
  else if (kind === 'tsv') download(`${name}.tsv`, `${drawn.table.map((row) => row.join('\t')).join('\n')}\n`);
  else download(`${name}_${kind}dpi.png`, await pngFile(drawn.picture, Number(kind)));
}

/** Draw the chosen figure into the tab. */
export function renderFigures() {
  const view = $('view-figures');
  if (!view || !state.alleles.length) return;
  const figure = figureOf(chosen.figure);
  const genes = genesFor(figure);
  if (figure.genes === 'one' && !genes.includes(chosen.gene)) chosen.gene = genes[0] || '';
  if (figure.genes === 'any' && chosen.gene && !genes.includes(chosen.gene)) chosen.gene = '';
  const gene = figure.genes === 'none' ? '' : chosen.gene;
  // A figure of one gene shows nothing without one.
  const alleles = figure.genes === 'one' && !gene ? [] : chosenAlleles(chosen.set, gene);
  const autoTitle = alleles.length ? figure.title(alleles, gene, optionsOf(figure)) : '';
  drawn = { figure, gene, autoTitle };
  const stage = el('div', { class: 'fig-stage' });
  if (!alleles.length) {
    stage.append(el('p', { class: 'muted', text: 'No allele of this set is in the figure. Choose another set of alleles or another gene.' }));
  } else {
    const result = figure.draw({
      alleles, gene, width: Number(chosen.width), smallest: Number(chosen.smallest), letter: chosen.letter,
      title: chosen.titles[figure.id] ?? autoTitle, options: optionsOf(figure),
    });
    Object.assign(drawn, result);
    const high = Number(result.picture.dataset.height);
    result.picture.style.maxWidth = `${(2.2 * Number(chosen.width) * MM * 96) / 72}px`;
    const copy = el('button', { type: 'button', class: 'link', text: 'Copy' });
    copy.addEventListener('click', () => navigator.clipboard?.writeText(result.caption).then(() => { copy.textContent = 'Copied'; }));
    stage.append(
      el('p', { class: 'fig-size muted', text: `${chosen.width} × ${Math.round(high)} mm, type ${chosen.smallest} to ${Number(chosen.smallest) + 2} pt. Shown enlarged; saved at this size.` }),
      ...(result.warning ? [el('p', { class: 'notice fig-warning', text: result.warning })] : []),
      el('div', { class: 'fig-paper' }, result.picture),
      el('div', { class: 'fig-save' },
        el('button', { type: 'button', class: 'primary', text: 'Save as SVG', onclick: () => save('svg') }),
        el('button', { type: 'button', class: 'ghost', text: 'PNG, 300 dpi', onclick: () => save('300') }),
        el('button', { type: 'button', class: 'ghost', text: 'PNG, 600 dpi', onclick: () => save('600') }),
        el('button', { type: 'button', class: 'ghost', text: 'Numbers (TSV)', onclick: () => save('tsv') })),
      el('details', { class: 'fig-caption' }, el('summary', { text: 'A caption to start from' }), el('p', { text: result.caption }), copy));
  }
  view.replaceChildren(
    el('div', { class: 'fig-head' },
      el('h3', { text: 'Figures for print' }),
      hint('About these figures', el('span', { class: 'help-text' },
        el('span', { text: 'Each figure is drawn for a journal page: white, sized in millimetres, with type in points and its legend inside, in colours that stay apart for readers with colour blindness. What you see is what is saved.' }),
        el('span', { text: 'SVG keeps every line and letter editable in Inkscape, Illustrator or Affinity, and converts to PDF or EPS there. PNG carries its resolution for journals that ask for pixels. The table holds the numbers behind the figure, to draw it again elsewhere.' }),
        el('span', { text: 'The figures follow the verdict limit and the final table as they are set on the Alleles tab.' })))),
    el('div', { class: 'fig-layout' },
      el('aside', { class: 'fig-controls' }, picker(figure), controls(figure, genes)),
      stage));
}

export function wireFigures() {
  $('tab-figures').addEventListener('click', renderFigures);
  const visible = () => !$('view-figures').hidden;
  for (const event of ['results', 'verdicts', 'choice']) on(event, () => visible() && renderFigures());
}
