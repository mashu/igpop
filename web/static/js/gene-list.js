// The gene list: where it comes from (built in, found by sequence, or the
// user's own), the genome picture of it, and the list itself, shown and
// edited.

import { $, download, el, hint, plural } from './dom.js?v=BUILD';
import { genomePicture } from './genome.js?v=BUILD';
import { applyFound, findGenes, renderFound, searching, waiting } from './locate.js?v=BUILD';
import { askCheck, geneListText, geneRows, keepNames, names, parseGeneList } from './names.js?v=BUILD';
import { sortGenes } from './words.js?v=BUILD';

/** The locus on display in the picture, kept between drawings. */
const view = { focus: null };

const buildName = () => ($('opt-build').value === '37' ? 'GRCh37' : 'GRCh38');

/** Use the gene list of `source`: the built-in one, a search, or the user's
 *  own (which starts as a copy of the list in use). */
function useSource(source) {
  if (source === 'builtin') {
    Object.assign(names, { rows: null, source: 'builtin', origin: {} });
  } else if (source === 'own' && names.source !== 'own') {
    Object.assign(names, { rows: geneRows().map((r) => ({ ...r })), source: 'own', origin: {} });
  } else if (source === 'search') {
    if (!names.found) {
      findGenes(renderGeneList);
      return;
    }
    names.source = 'search';
    applyFound();
    renderGeneList();
    return;
  }
  keepNames();
  renderGeneList();
  askCheck();
}

/** The three sources of a gene list, as choices. */
function renderSources() {
  const rows = geneRows();
  const option = (value, title, detail, ...extra) => el('div', { class: `source-option${names.source === value ? ' on' : ''}` },
    el('label', {},
      el('input', { type: 'radio', name: 'gene-source', value, checked: names.source === value, onchange: () => useSource(value) }),
      el('span', { class: 'source-text' }, el('b', { text: title }), el('small', { class: 'muted', text: detail }))),
    ...extra);
  const presets = names.tables ? el('small', { class: 'source-extra muted' }, 'Save a built-in list: ',
    Object.keys(names.tables.presets).flatMap((locus, i) => [i ? ' · ' : '', el('button', { type: 'button', class: 'link', text: locus,
      onclick: () => download(`igpop_${locus.replace('/', '_')}_genes.tsv`, names.tables.presets[locus]) })])) : null;
  const search = el('button', { type: 'button', class: 'ghost', disabled: searching.busy || !names.pending, text: names.found ? 'Search again' : 'Find the genes',
    onclick: () => findGenes(renderGeneList) });
  return [
    option('builtin', 'Built-in list', names.builtin.label ? `${names.builtin.label}, chosen by the names of your genes` : 'chosen by the names of your genes', presets),
    option('search', 'Find by sequence', 'each gene is looked for in its locus; where its place is not clear, you choose', el('span', { class: 'source-extra' }, search, ' ',
      hint('How genes are found', el('span', { class: 'help-text' },
        el('span', { text: 'The alleles of each gene are compared with the receptor locus that the gene name points to (IGH, IGK, IGL, TRA/TRD, TRB or TRG), on both strands, and the gene goes where they fit with the fewest differences.' }),
        el('span', { text: 'Where two or more places fit about equally well (a duplicated gene), where the gene is so short that a match is expected by chance (many D genes), or where nothing fits closely, igpop does not guess: it lists the places and you choose.' }),
        el('span', { text: 'The loci are downloaded once, a few megabytes, and searched in this browser.' }))))),
    option('own', 'Your own list', names.source === 'own' ? `${plural(new Set(rows.map((r) => r.gene)).size, 'gene')}; load a file or edit the list below` : 'load a file, or edit the list below',
      el('span', { class: 'source-extra' }, el('button', { type: 'button', class: 'ghost', text: 'Load a list', onclick: () => $('gene-file').click() }))),
  ];
}

export function renderGeneList() {
  const rows = geneRows();
  $('gene-source').replaceChildren(...renderSources());
  $('gene-found').replaceChildren(renderFound() || '');
  $('gene-picture').replaceChildren(genomePicture(buildName(), view, renderGeneList) || '');
  const open = names.source === 'search' ? waiting() : 0;
  $('tab-check-genes').textContent = open ? `Gene list (${open} to choose)` : 'Gene list';
  const genes = plural(new Set(rows.map((r) => r.gene)).size, 'gene');
  $('gene-editor-state').textContent = names.source === 'search' ? `found by sequence, ${genes}` : names.rows ? `your own, ${genes}` : `built-in, ${genes}`;
  $('gene-reset').hidden = !names.rows;
  const wanted = $('gene-filter').value.trim().toLowerCase();
  const shown = rows.map((row, i) => ({ row, i })).filter(({ row }) => !wanted || row.gene.toLowerCase().includes(wanted))
    .sort((a, b) => sortGenes(a.row.gene, b.row.gene) || a.row.build.localeCompare(b.row.build));
  $('gene-table').replaceChildren(
    el('thead', {}, el('tr', {}, ...['Gene', 'Build', 'Contig', 'First base', 'Last base', 'Strand', ''].map((h) => el('th', { scope: 'col', text: h })))),
    el('tbody', {}, shown.map(({ row, i }) => el('tr', {},
      el('th', { scope: 'row', text: row.gene }),
      el('td', { text: row.build }), el('td', { text: row.contig }),
      el('td', { class: 'num', text: row.start.toLocaleString('en') }), el('td', { class: 'num', text: row.end.toLocaleString('en') }),
      el('td', { text: row.strand === '.' ? 'either' : row.strand }),
      el('td', {}, el('button', { type: 'button', class: 'link', 'aria-label': `Remove ${row.gene} on ${row.build}`, text: 'remove', onclick: () => setGeneList(rows.filter((_, k) => k !== i)) }))))));
}

/** Use `rows` as the gene list (null = the built-in one) and check again. */
function setGeneList(rows) {
  Object.assign(names, { rows, source: rows ? 'own' : 'builtin', origin: {} });
  keepNames();
  renderGeneList();
  askCheck();
}

export function wireGeneList() {
  $('gene-filter').addEventListener('input', renderGeneList);
  $('gene-reset').addEventListener('click', () => setGeneList(null));
  $('gene-upload').addEventListener('click', () => $('gene-file').click());
  $('opt-build').addEventListener('change', renderGeneList);
  $('gene-file').addEventListener('change', async () => {
    const file = $('gene-file').files[0];
    $('gene-file').value = '';
    if (!file) return;
    try {
      setGeneList(parseGeneList(await file.text()));
      $('check-error').hidden = true;
    } catch (error) {
      $('check-error').textContent = `${file.name}: ${error.message}`;
      $('check-error').hidden = false;
    }
  });
  $('gene-download').addEventListener('click', () => {
    const link = el('a', { href: URL.createObjectURL(new Blob([`${geneListText(geneRows())}\n`], { type: 'text/tab-separated-values' })), download: 'igpop_gene_list.tsv' });
    link.click();
    URL.revokeObjectURL(link.href);
  });
  $('gene-add').addEventListener('submit', (event) => {
    event.preventDefault();
    const form = new FormData(event.target);
    const row = { gene: form.get('gene').trim(), build: form.get('build'), contig: form.get('contig').trim(), start: Number(form.get('start')), end: Number(form.get('end')), strand: form.get('strand') };
    const rows = geneRows();
    if (row.end < row.start) {
      $('check-error').textContent = 'The last base of a gene cannot lie before its first base.';
      $('check-error').hidden = false;
      return;
    }
    if (rows.some((r) => r.gene === row.gene && r.build === row.build)) {
      $('check-error').textContent = `${row.gene} is already in the list for ${row.build}. Remove it first to change it.`;
      $('check-error').hidden = false;
      return;
    }
    $('check-error').hidden = true;
    setGeneList([...rows, row]);
    event.target.reset();
  });
}

